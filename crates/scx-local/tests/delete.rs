// Written for solidcorex. Apache-2.0.
//! `delete_faces` (research 78 LO5): a boss, a pocket, a through hole, a chamfer and a
//! frustum's top deleted, each held to its closed-form volume and to the check, run twice
//! for the same record bytes; and the gaps that cannot close refused by name.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use std::collections::BTreeSet;
use std::sync::Arc;

use common::{class, doc, mm, plain, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Done;
use scx_brep::op::PlainCx;
use scx_brep::{Brep, FaceId};
use scx_check::Class;
use scx_local::{
    DeleteRefusal, DeleteUnsupported, Deleted, LocalCause, LocalError, LocalRefusal, NoClosure,
    delete_faces, delete_faces_within, replace_faces,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut scx_brep::op::Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn delete(b: &Brep, faces: &[FaceId]) -> Result<Done<Deleted>, LocalError> {
    with_cx(|cx| delete_faces(b, faces, cx))
}

/// Deletes, then holds the result to the check, its volume and a second run's bytes.
fn healed(b: &Brep, faces: &[FaceId], want: f64) -> Done<Deleted> {
    let done = delete(b, faces).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = delete(b, faces).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

fn block_at(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

/// The faces whose boxes lie inside `within`.
fn faces_in(b: &Brep, within: Extent3d) -> Vec<FaceId> {
    b.faces()
        .filter(|f| f.bounding_box().unwrap().is_contained_by(&within, 1e-3))
        .map(scx_brep::Face::id)
        .collect()
}

fn ext(lo: [f64; 3], hi: [f64; 3]) -> Extent3d {
    Extent3d::hull([
        Point3::new(lo[0], lo[1], lo[2]),
        Point3::new(hi[0], hi[1], hi[2]),
    ])
    .unwrap()
}

fn polygon(pts: &[[f64; 2]]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn extrude(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    h: f64,
) -> scx_make::Made<scx_make::ExtrudeFaces> {
    let region = Region::new(outer, holes, doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

#[test]
fn a_boss_deleted_gives_the_block_back() {
    let block = block_at([0.0; 3], [10.0; 3]);
    let boss = block_at([3.0, 3.0, 5.0], [4.0, 4.0, 8.0]);
    let body = combine(&block, &boss, BooleanOp::Union);
    close(vol(&body), 1000.0 + 16.0 * 3.0);
    let gone = faces_in(&body, ext([3.0, 3.0, 10.0], [7.0, 7.0, 13.0]));
    assert_eq!(gone.len(), 5);
    let done = healed(&body, &gone, 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    // A loop drop computes nothing.
    assert_eq!(done.report.work, 0);
}

#[test]
fn a_pocket_deleted_closes() {
    let block = block_at([0.0; 3], [10.0; 3]);
    let cut = block_at([3.0, 3.0, 6.0], [4.0, 4.0, 9.0]);
    let body = combine(&block, &cut, BooleanOp::Subtract);
    close(vol(&body), 1000.0 - 16.0 * 4.0);
    let gone = faces_in(&body, ext([3.0, 3.0, 6.0], [7.0, 7.0, 10.0]));
    assert_eq!(gone.len(), 5);
    let done = healed(&body, &gone, 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    assert_eq!(done.report.work, 0);
}

#[test]
fn a_through_hole_deleted_closes() {
    let hole = vec![Segment::circle(Point2::new(5.0, 5.0), 2.0, Sense::Reversed)];
    let m = extrude(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
        vec![hole],
        10.0,
    );
    let s = &m.faces;
    close(vol(&m.body), 1000.0 - core::f64::consts::PI * 40.0);
    let done = healed(&m.body, &s.walls[1], 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
}

#[test]
fn a_chamfer_deleted_meets_at_the_corner_edge() {
    let m = extrude(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 8.0],
            [8.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
        10.0,
    );
    close(vol(&m.body), 1000.0 - 2.0 * 10.0);
    let chamfer = m.faces.walls[0][2];
    let done = healed(&m.body, &[chamfer], 1000.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    // The new edge: x = 10, y = 10, from z = 0 to z = 10.
    let corner = done.body.edges().any(|e| {
        let [a, b] = e.ends().map(|v| done.body.vertex(v).unwrap().point());
        let on = |p: Point3| (p.x - 10.0).abs() < 1e-12 && (p.y - 10.0).abs() < 1e-12;
        on(a) && on(b) && (a.z - b.z).abs() > 10.0 - 1e-12
    });
    assert!(corner);
    // The pair of walls: two spoke hits and their section; the caps: one spoke hit misses. Then
    // whether the walls' closure runs through a place where the caps meet (row PF10921): one
    // spoke hit for each of its two ends, and both miss, the caps being parallel.
    assert_eq!(done.report.work, 6);

    metered(&m.body, &[chamfer], &done);
}

/// Two clipped corners meet at the midpoint of the top edge.
/// Their gaps are closed separately, drawing on the same budget.
#[test]
fn two_corners_meeting_at_a_vertex_share_the_allowance() {
    let mut body = block_at([0.; 3], [10.; 3]);
    for x in [-1., 1.] {
        let f = Frame::new(
            Point3::new(5., 0., 10.),
            Vec3::new(x, -1., 1.),
            Vec3::new(1., x, 0.),
        )
        .unwrap();
        let plane = Surface::Plane(Plane::new(f));
        let cut = with_cx(|cx| scx_boolean::split(&body, &scx_boolean::Tool::Surface(&plane), cx))
            .unwrap();
        body = cut.done.body.part(&cut.back, &doc()).unwrap().0;
    }
    let corners: Vec<_> = body
        .faces()
        .filter(|f| f.uses().count() == 3)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(corners.len(), 2);
    let done = healed(&body, &corners, 1000.);
    metered(&body, &corners, &done);
}

fn metered(body: &Brep, faces: &[FaceId], done: &Done<Deleted>) {
    // The report counts intersections. A caller sharing a budget also
    // pays for the work of fitting the new boundaries on the faces.
    let run =
        |budget: &mut Budget| with_cx(|cx| cx.metered(budget, |cx| delete_faces(body, faces, cx)));
    let mut full = Budget::unlimited();
    let measured = run(&mut full).unwrap();
    assert!(full.used() > 0);
    assert_eq!(measured.report.work, done.report.work);
    let mut exact = Budget::new(full.used());
    let again = run(&mut exact).unwrap();
    assert_eq!(exact.used(), full.used());
    assert!(again.body.same_content(&done.body));
    assert_eq!(again.changes, done.changes);
    let mut short = Budget::new(full.used() - 1);
    assert!(
        run(&mut short).is_err(),
        "spent {} with {} allowed",
        short.used(),
        short.limit()
    );
    assert!(short.used() > short.limit());
}

/// A triangular prism with its walls tilted to meet at `apex`, so its top is a frustum's.
fn frustum(apex: Point3) -> (Brep, FaceId) {
    let base = [[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]];
    let m = extrude(polygon(&base), vec![], 2.0);
    let mut with = Vec::new();
    for (i, &w) in m.faces.walls[0].iter().enumerate() {
        let (a, b) = (base[i], base[(i + 1) % 3]);
        let a = Point3::new(a[0], a[1], 0.0);
        let b = Point3::new(b[0], b[1], 0.0);
        let n = (b - a).cross(apex - a);
        let f = Frame::new(a, n, b - a).unwrap();
        with.push((w, Surface::Plane(Plane::new(f))));
    }
    let tilted = with_cx(|cx| replace_faces(&m.body, &with, cx))
        .unwrap()
        .body;
    (tilted, m.faces.end)
}

#[test]
fn a_frustum_top_deleted_closes_at_the_apex() {
    let (body, top) = frustum(Point3::new(2.0, 2.0, 6.0));
    let done = healed(&body, &[top], 50.0 * 6.0 / 3.0);
    assert_eq!(counts(&done.body), [4, 6, 4]);
    let apex = done
        .body
        .vertices()
        .any(|v| v.point().distance(Point3::new(2.0, 2.0, 6.0)) < 1e-12);
    assert!(apex);
    // One spoke's hit with the third wall.
    assert_eq!(done.report.work, 1);
}

/// Five even walls leaning in 1 in 2 from 5 off the axis to 2 off it, 6 up, where they would meet
/// at 10; the top on `net` where one is given, else on its plane.
fn five_walls(net: Option<NurbsSurface<3>>) -> (Brep, FaceId) {
    let step = std::f64::consts::TAU / 5.0;
    let ring = |r: f64, z: f64| {
        (0..5_u8).map(move |k| {
            let (s, c) = scx_num::fmath::sin_cos(step * f64::from(k));
            let r = r / scx_num::fmath::cos(step / 2.0);
            Point3::new(r * c, r * s, z)
        })
    };
    let points: Vec<_> = ring(5.0, 0.0).chain(ring(2.0, 6.0)).collect();
    let mut rings: Vec<Vec<usize>> = vec![(0..5).rev().collect(), (5..10).collect()];
    rings.extend((0..5).map(|k| vec![k, (k + 1) % 5, (k + 1) % 5 + 5, k + 5]));
    let body = with_cx(|cx| scx_make::polyhedron(&points, &rings, cx))
        .unwrap()
        .body;
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.0))
        .unwrap()
        .id();
    let Some(net) = net else { return (body, top) };
    let mut d = body.edit();
    d.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.write_pcurves_fitting(
        top,
        &doc(),
        scx_brep::op::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let body = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    (body, top)
}

/// A sheet 6 up, level but for its last row of control points, `lift` over the rest: quadratic
/// along x from -3, going `long` for each unit of its parameter, which ends at `end`, the last
/// inner knot `2^-23` of that short of it; linear along y.
fn nearly_level(long: f64, end: f64, lift: f64) -> NurbsSurface<3> {
    let c = end * (1.0 - 1.0 / 8_388_608.0);
    let rows = [
        (0.0, 0.0),
        (0.5 * c, 0.0),
        (0.5 * (end + c), 0.0),
        (end, lift),
    ];
    let points = rows
        .iter()
        .flat_map(|&(u, h)| [-4.0, 4.0].map(|y| [long * u - 3.0, y, 6.0 + h]))
        .collect();
    let knots = |k: &[f64], p| KnotVector::new(p, k.to_vec()).unwrap();
    NurbsSurface::new(
        knots(&[0.0, 0.0, 0.0, c, end, end, end], 2),
        knots(&[0.0, 0.0, 1.0, 1.0], 1),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

/// A lid of five edges on a level net comes off to the point its walls meet in, as one on a plane
/// does (row `PF7500`): a third of the foot times 10.
#[test]
fn a_lid_on_a_flat_net_over_five_walls_closes_as_on_a_plane() {
    let want = 125.0 * scx_num::fmath::tan(std::f64::consts::PI / 5.0) * 10.0 / 3.0;
    for net in [None, Some(nearly_level(6.0, 1.0, 0.0))] {
        let (body, top) = five_walls(net);
        let done = healed(&body, &[top], want);
        assert_eq!(counts(&done.body), [6, 10, 6]);
        let apex = Point3::new(0.0, 0.0, 10.0);
        assert!(
            done.body
                .vertices()
                .any(|v| v.point().distance(apex) < 1e-9)
        );
    }
}

/// A net whose control points are all within a thousandth of the zone of one plane is that plane
/// over its own parameters alone. Its last row 6e-9 up, it stands under 1e-8 off it there. A
/// millionth of its length further, half a zone, which a finished body may hold, its last span has
/// gone on over eight times its own length, and stands 5e-7 off: a face that reaches so far is not
/// read as flat.
#[test]
fn a_face_that_runs_on_past_the_end_of_a_flat_net_is_not_read_as_flat() {
    let corner = 2.0 / scx_num::fmath::cos(std::f64::consts::PI / 5.0);
    // the lid's corner on +x stands at 1 + 1e-6
    let long = (corner + 3.0) / (1.0 + 1e-6);
    let (body, top) = five_walls(Some(nearly_level(long, 1.0 + 1.0 / 64.0, 6e-9)));
    let (_, n) = body.face(top).unwrap().outward_flat().unwrap();
    assert!((n - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-6, "{n:?}");
    // the same lid, its loop where it was, on the net that ends at 1
    let mut d = body.edit();
    d.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(nearly_level(long, 1.0, 6e-9)));
    let body = d.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    let lid = body.face(top).unwrap();
    let last = lid.surface().point(Point2::new(1.0 + 1e-6, 0.5));
    assert!(last.z > 6.0 + 4e-7, "{last:?}");
    assert_eq!((lid.net_cover(), lid.outward_flat()), (None, None));
}

#[test]
/// Four walls that never meet, all holding the vertical lines under a top whose normal is
/// vertical: the pin's `NotEnclosed` (its `a_box_face_is_refused_as_not_enclosed`, PF1228).
fn a_box_top_is_refused_as_its_walls_never_meet() {
    let block = block_at([0.0; 3], [10.0; 3]);
    let top = faces_in(&block, ext([0.0, 0.0, 10.0], [10.0, 10.0, 10.0]));
    let err = delete(&block, &top).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: top,
            why: NoClosure::NotEnclosed,
        }))
    );
}

#[test]
fn a_prism_top_over_three_parallel_walls_is_refused() {
    let m = extrude(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [0.0, 10.0]]),
        vec![],
        2.0,
    );
    let err = delete(&m.body, &[m.faces.end]).unwrap_err();
    assert!(matches!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why: NoClosure::NotEnclosed,
            ..
        }))
    ));
}

/// An L prism's top deleted (PF1245): six walls all hold the vertical lines, and the
/// top's normal is vertical, so they never enclose the gap, however far they run on. This is
/// the pin's `NotEnclosed`, decided before any closure is tried.
#[test]
fn an_l_prism_top_over_six_vertical_walls_is_not_enclosed() {
    let m = extrude(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
        2.0,
    );
    let err = delete(&m.body, &[m.faces.end]).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: vec![m.faces.end],
            why: NoClosure::NotEnclosed,
        }))
    );
}

/// A block with one chamfered vertical edge, its top deleted (PF1245): five walls, the
/// chamfer among them, hold the vertical lines, so the gap is refused as not enclosed.
#[test]
fn a_chamfered_block_top_over_five_walls_is_not_enclosed() {
    let m = extrude(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 8.0],
            [8.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
        20.0,
    );
    let err = delete(&m.body, &[m.faces.end]).unwrap_err();
    assert!(matches!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why: NoClosure::NotEnclosed,
            ..
        }))
    ));
}

/// A frame (a square block with a square hole through it) whose top is deleted (PF1228):
/// two gap cycles, no band closes them, and the pin builds a patch per loop. The outer
/// loop's four walls hold the vertical lines and the top's normal is vertical, so that loop
/// never closes and the delete is refused as not enclosed (the pin's `open_piece_limit`),
/// not as mixed loops.
#[test]
fn a_frame_top_over_walls_round_two_loops_is_not_enclosed() {
    let m = extrude(
        polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
        vec![polygon(&[[3.0, 3.0], [3.0, 7.0], [7.0, 7.0], [7.0, 3.0]])],
        2.0,
    );
    let err = delete(&m.body, &[m.faces.end]).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: vec![m.faces.end],
            why: NoClosure::NotEnclosed,
        }))
    );
}

/// The faces of `b` on a cylinder.
fn cylinder_faces(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect()
}

/// A 10 x 10 x 10 block with a cylinder boss of radius 2 and height 3 on its top's middle.
fn bossed() -> Brep {
    let block = block_at([0.0; 3], [10.0; 3]);
    let f = Frame::new(
        Point3::new(5.0, 5.0, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = scx_make::cylinder(&f, mm(2.0), mm(3.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    combine(&block, &boss, BooleanOp::Union)
}

fn not_enclosed(b: &Brep, faces: &[FaceId]) {
    let err = delete(b, faces).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
                why: NoClosure::NotEnclosed,
                ..
            }))
        ),
        "{err:?}"
    );
}

/// The top of an extruded rounded rectangle, between two of its rounds (PF1566, the
/// section proof): the end caps are planes square to the extrusion, and the section half way
/// along it meets the two rounds' circles, apart, one crossing of the gap's cycle on each.
/// The rounds never meet, however far they run on: the pin's `NotEnclosed`
/// (`single_face_filleted_box_0`'s shape).
#[test]
fn a_top_between_two_rounds_and_two_end_caps_is_not_enclosed() {
    let m = extrude(rounded(20.0, 14.0, 2.0), vec![], 10.0);
    let top = m.faces.walls[0][4];
    not_enclosed(&m.body, &[top]);
    // A side wall, between the two rounds at its ends, 10 apart with radius 2.
    not_enclosed(&m.body, &[m.faces.walls[0][2]]);
}

/// A block's top taken off with its boss (PF1566): the four walls are planes holding the
/// vertical lines and the top's outer loop winds round them, so no patch on them closes it.
/// The deleted faces are not all planes (the boss's wall), so the plane-cap proof does not
/// judge it; the walls' own proof does (`single_loop_outer_defillet_2`'s shape).
#[test]
fn a_top_taken_off_with_its_boss_is_not_enclosed() {
    let b = bossed();
    let mut gone = faces_in(&b, ext([0.0, 0.0, 10.0], [10.0, 10.0, 13.0]));
    gone.sort();
    assert_eq!(gone.len(), 3, "the top, the boss's wall and its top");
    not_enclosed(&b, &gone);
}

/// A boss's wall taken off (PF1228 test gap, `prism::lone_plane`): two cycles, the foot
/// circle on the block's top and the boss's top disc's whole outer loop. The pin patches each
/// loop from its one face, and the disc's patch is its plane grown less the disc, open off
/// the loop: `NotEnclosed` (it was scx's `OuterBoundary` before PF1566).
#[test]
fn a_boss_wall_alone_is_not_enclosed_as_its_top_disc_lone() {
    let b = bossed();
    let wall = cylinder_faces(&b);
    assert_eq!(wall.len(), 1);
    not_enclosed(&b, &wall);
}

#[test]
fn bad_input_is_refused() {
    let block = block_at([0.0; 3], [10.0; 3]);
    assert_eq!(
        delete(&block, &[]).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFaces)
    );
    let all: Vec<FaceId> = block.faces().map(scx_brep::Face::id).collect();
    assert_eq!(
        delete(&block, &all).unwrap_err(),
        LocalError::Refused(LocalRefusal::EveryFace)
    );
}

/// The rounded rectangle `l x h` with corners of radius `r`, counter-clockwise.
fn rounded(l: f64, h: f64, r: f64) -> Vec<Segment> {
    let p = Point2::new;
    let ccw = Sense::Forward;
    vec![
        Segment::line(p(r, 0.0), p(l - r, 0.0)),
        Segment::arc(p(l - r, r), p(l - r, 0.0), p(l, r), ccw),
        Segment::line(p(l, r), p(l, h - r)),
        Segment::arc(p(l - r, h - r), p(l, h - r), p(l - r, h), ccw),
        Segment::line(p(l - r, h), p(r, h)),
        Segment::arc(p(r, h - r), p(r, h), p(0.0, h - r), ccw),
        Segment::line(p(0.0, h - r), p(0.0, r)),
        Segment::arc(p(r, r), p(0.0, r), p(r, 0.0), ccw),
    ]
}

#[test]
fn every_corner_round_deleted_gives_the_box() {
    // Research 74 §93 (CO14): each side is a spoke of the two gaps at its ends, each claimed
    // at its other end; the four corners close to the 20 x 14 x 10 box.
    let m = extrude(rounded(20.0, 14.0, 2.0), vec![], 10.0);
    let rounds: Vec<FaceId> = m.faces.walls[0]
        .iter()
        .copied()
        .skip(1)
        .step_by(2)
        .collect();
    assert_eq!(rounds.len(), 4);
    let done = healed(&m.body, &rounds, 2800.0);
    assert_eq!(counts(&done.body), [6, 12, 8]);
    // One round alone still closes, as before.
    healed(&m.body, &rounds[..1], 2680.0 + 30.0 * std::f64::consts::PI);
}

/// A 26 x 19 x 8 block with the edge at (26, 19) rounded by 3, and that round. The wall at x = 26
/// is held as a flat net that goes `over` past the wall's ends, along y as `u` grows or against it
/// (`back`), at the pace of `(u + fold)^2`: continued below `u = -fold` it turns back over itself,
/// in its own plane.
fn round_beside_a_net_that_turns_back(fold: f64, over: f64, back: bool) -> (Brep, FaceId) {
    let p = Point2::new;
    let m = extrude(
        vec![
            Segment::line(p(0.0, 0.0), p(26.0, 0.0)),
            Segment::line(p(26.0, 0.0), p(26.0, 16.0)),
            Segment::arc(p(23.0, 16.0), p(26.0, 16.0), p(23.0, 19.0), Sense::Forward),
            Segment::line(p(23.0, 19.0), p(0.0, 19.0)),
            Segment::line(p(0.0, 19.0), p(0.0, 0.0)),
        ],
        vec![],
        8.0,
    );
    let (wall, round) = (m.faces.walls[0][1], m.faces.walls[0][2]);
    // (u + f)^2 - f^2 over (1 + f)^2 - f^2, by its Bezier points
    let middle = fold / (1.0 + 2.0 * fold);
    let y = |s: f64| (19.0 + 2.0 * over) * if back { 1.0 - s } else { s } - over;
    let z = |v: f64| 8.0 * if back { 1.0 - v } else { v };
    let points = [0.0, middle, 1.0]
        .iter()
        .flat_map(|&s| [0.0, 1.0].map(|v| [26.0, y(s), z(v)]))
        .collect();
    let knots = |k: &[f64], p| KnotVector::new(p, k.to_vec()).unwrap();
    let net = NurbsSurface::new(
        knots(&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2),
        knots(&[0.0, 0.0, 1.0, 1.0], 1),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let mut d = m.body.edit();
    d.face_mut(wall).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.write_pcurves_fitting(
        wall,
        &doc(),
        scx_brep::op::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (d.finish(&doc()).map_err(|u| u.cause).unwrap().0, round)
}

/// The continued wall lies over its far end a second time, where an edge stays.
#[test]
fn an_edge_that_stays_on_a_wall_that_turns_back_keeps_its_place() {
    for (fold, over) in [(0.75, 8.0), (0.8, 4.5), (0.8, 6.0), (0.8, 8.0)] {
        let (body, round) = round_beside_a_net_that_turns_back(fold, over, false);
        let done = healed(&body, &[round], 3952.0);
        assert_eq!(counts(&done.body), [6, 12, 8]);
    }
}

/// The continued wall lies a second time over the corner the round leaves, where the new edge is.
#[test]
fn a_new_edge_on_a_wall_that_turns_back_goes_on_from_its_neighbour() {
    for (fold, over) in [(0.75, 8.0), (0.8, 4.5), (0.8, 6.0), (0.8, 8.0)] {
        let (body, round) = round_beside_a_net_that_turns_back(fold, over, true);
        let done = healed(&body, &[round], 3952.0);
        assert_eq!(counts(&done.body), [6, 12, 8]);
    }
}

/// A 40 x 20 x 10 block with a V notch (`tip` deep, its far side at `y = shift`) cut through
/// its front, and the notch's two walls.
fn notched(tip: f64, shift: f64) -> (Brep, Vec<FaceId>) {
    let m = extrude(
        polygon(&[
            [0.0, 0.0],
            [14.0, 0.0],
            [20.0, tip],
            [26.0, shift],
            [40.0, shift],
            [40.0, 20.0],
            [0.0, 20.0],
        ]),
        vec![],
        10.0,
    );
    let walls = vec![m.faces.walls[0][1], m.faces.walls[0][2]];
    (m.body, walls)
}

#[test]
fn a_v_notch_deleted_fuses_the_front_into_one_face() {
    // The front's two pieces are one plane (LO12): the top and the bottom run straight on
    // across the notch and the two pieces become one face.
    let (body, walls) = notched(6.0, 0.0);
    close(vol(&body), 8000.0 - 0.5 * 12.0 * 6.0 * 10.0);
    let done = healed(&body, &walls, 8000.0);
    assert_eq!(done.body.faces().len(), 6);
}

/// A cylinder of radius `r` from `z` on, `h` high, its axis upright at (`x`, 0) and its seam `seam`
/// degrees round.
fn upright(x: f64, r: f64, [z, h]: [f64; 2], seam: f64) -> Brep {
    let (sin, cos) = scx_num::fmath::sin_cos(seam.to_radians());
    let f = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::new(cos, sin, 0.0)).unwrap();
    scx_make::cylinder(&f, mm(r), mm(h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// The faces of `b` that stand wholly or in part strictly between the heights `lo` and `hi`, or lie flat there,
/// and are not on a cylinder of radius `r`.
fn across(b: &Brep, [lo, hi]: [f64; 2], r: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| {
            let on = f.bounding_box().unwrap();
            on.max().z > lo
                && on.min().z < hi
                && !matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == r)
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// Deletes `faces` of `b` under both proofs, as picks and as a step of another operation: the two pieces of the
/// flat face come back as one, `want` is the volume and `count` the faces left.
fn joined(b: &Brep, faces: &[FaceId], want: f64, count: usize, what: &str) {
    for proofs in [scx_num::Proofs::Prove, scx_num::Proofs::Sample] {
        let settings = scx_brep::op::Settings::new().with_proofs(proofs);
        let (d, mut scratch, stop) = (doc(), scx_brep::op::Scratch::new(), Stop::new());
        let mut cx =
            scx_brep::op::Cx::new(&d, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        for alone in [true, false] {
            let done = if alone {
                scx_local::delete_picks_alone(b, faces, &mut cx)
            } else {
                delete_faces(b, faces, &mut cx)
            };
            let done = done.unwrap_or_else(|e| panic!("{what}, {proofs:?}, {alone}: {e:?}"));
            let v = vol(&done.body);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{what}, {proofs:?}, {alone}: {v} != {want}"
            );
            assert_eq!(
                done.body.faces().len(),
                count,
                "{what}, {proofs:?}, {alone}"
            );
            assert_eq!(
                class(&done.body),
                Class::Solid,
                "{what}, {proofs:?}, {alone}"
            );
        }
    }
}

/// #4903: what divides a flat face, a slot or a bar across it, joins its two pieces when it goes.
#[test]
fn what_divides_a_flat_face_joins_it_when_deleted() {
    let block = block_at([0.0; 3], [60.0, 40.0, 20.0]);
    // a slot 10 wide and 5 deep: three faces between z 15 and 20
    let slot = combine(
        &block,
        &block_at([25.0, -5.0, 15.0], [10.0, 50.0, 10.0]),
        BooleanOp::Subtract,
    );
    close(vol(&slot), 46_000.0);
    let walls = faces_in(&slot, ext([25.0, 0.0, 15.0], [35.0, 40.0, 20.0]));
    joined(&slot, &walls, 48_000.0, 6, "a slot");
    // a bar on it, flush with both sides: the new edges run where the sides stand now
    for high in [10.0, 40.0] {
        let bar = combine(
            &block,
            &block_at([15.0, 0.0, 0.0], [30.0, 40.0, 20.0 + high]),
            BooleanOp::Union,
        );
        close(vol(&bar), 48_000.0 + 1200.0 * high);
        let walls = faces_in(&bar, ext([15.0, 0.0, 20.0], [45.0, 40.0, 20.0 + high]));
        joined(&bar, &walls, 48_000.0, 6, "a bar");
    }
}

/// #4903: a blind hole wider than the bar it is in, and a round-bottomed recess across a block, divide the top
/// too.
#[test]
fn a_hole_and_a_recess_that_divide_a_flat_face_join_it_when_deleted() {
    // a bar 10 wide, the hole 12 across and 5 deep: two pieces of its wall, and its floor
    let bar = block_at([0.0, -5.0, 0.0], [60.0, 10.0, 20.0]);
    let f = Frame::new(Point3::new(30.0, 0.0, 15.0), Vec3::Z, Vec3::X).unwrap();
    let drill = scx_make::cylinder(&f, mm(6.0), mm(10.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let holed = combine(&bar, &drill, BooleanOp::Subtract);
    let mut hole = cylinder_faces(&holed);
    hole.extend(faces_in(&holed, ext([23.0, -6.0, 15.0], [37.0, 6.0, 15.0])));
    assert_eq!(hole.len(), 3);
    joined(&holed, &hole, 12_000.0, 6, "a hole");
    let block = block_at([0.0; 3], [60.0, 40.0, 20.0]);
    let f = Frame::new(
        Point3::new(30.0, -5.0, 22.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::Z,
    )
    .unwrap();
    let round = scx_make::cylinder(&f, mm(6.0), mm(50.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let recessed = combine(&block, &round, BooleanOp::Subtract);
    let wall = cylinder_faces(&recessed);
    assert_eq!(wall.len(), 1);
    joined(&recessed, &wall, 48_000.0, 6, "a recess");
}

/// #4903: a disc's top turned off but for two segments of 60 degrees, at 90 and at 200 degrees: one of
/// the two arcs that join them again is 190 degrees long, past half a turn.
#[test]
fn two_segments_on_a_disc_join_over_more_than_half_a_turn() {
    let (r, pi) = (20.0, std::f64::consts::PI);
    let far = r * scx_num::fmath::cos(pi / 6.0);
    let segment = r * r / 2.0 * (pi / 3.0 - scx_num::fmath::sin(pi / 3.0));
    for seam in [0.0, 90.0, 145.0, 300.0] {
        let mut off = block_at([-60.0, -60.0, 7.0], [120.0, 120.0, 10.0]);
        for at in [90.0_f64, 200.0] {
            let (sin, cos) = scx_num::fmath::sin_cos(at.to_radians());
            let beyond = extrude_on(
                polygon(&[[far, -50.0], [40.0, -50.0], [40.0, 50.0], [far, 50.0]]),
                [0.0; 3],
                [0.0, 0.0, 1.0],
                [cos, sin, 0.0],
                30.0,
            );
            off = combine(&off, &beyond, BooleanOp::Subtract);
        }
        let disc = combine(
            &upright(0.0, r, [0.0, 10.0], seam),
            &off,
            BooleanOp::Subtract,
        );
        close(
            vol(&disc),
            10.0 * pi * r * r - 3.0 * (pi * r * r - 2.0 * segment),
        );
        let low: Vec<FaceId> = across(&disc, [5.0, 9.0], r);
        assert_eq!(low.len(), 3);
        joined(
            &disc,
            &low,
            10.0 * pi * r * r,
            3,
            &format!("seam at {seam}"),
        );
    }
}

/// #4903: a plate pointed at both ends, where its two round sides meet, with a slot or a bar across its
/// top. Each piece of the top ends in a point between the same two sides, as a chamfer's flat end does between
/// its two tubes, and the two still join.
#[test]
fn the_pointed_pieces_of_a_flat_face_join() {
    // radius 25 about x = -15 and 15: the sides meet at y = -20 and 20
    let plate = |z: [f64; 2]| {
        combine(
            &upright(-15.0, 25.0, z, 180.0),
            &upright(15.0, 25.0, z, 0.0),
            BooleanOp::Intersect,
        )
    };
    let whole = 10.0 * 2.0 * (625.0 * scx_num::fmath::asin(0.8) - 300.0);
    let (full, strip) = (plate([0.0, 10.0]), |z: f64, h: f64| {
        block_at([-60.0, -4.0, z], [120.0, 8.0, h])
    });
    close(vol(&full), whole);
    let slot = combine(&full, &strip(7.0, 10.0), BooleanOp::Subtract);
    joined(&slot, &across(&slot, [5.0, 9.0], 25.0), whole, 4, "a slot");
    let on = combine(&plate([0.0, 13.0]), &strip(0.0, 20.0), BooleanOp::Intersect);
    let bar = combine(&full, &on, BooleanOp::Union);
    joined(&bar, &across(&bar, [11.0, 14.0], 25.0), whole, 4, "a bar");
}

#[test]
fn a_v_notch_between_two_planes_is_refused() {
    // The front's pieces are parallel but half a unit apart: not one surface, so no closure.
    // Every neighbour is a plane holding the lines along x and the cycle's projection along
    // x bounds the half-unit step's area, so they never enclose it (PF1566, the pin's
    // `NotEnclosed`; it was `NoMeet`, the collapse's witness, before the proof).
    let (body, walls) = notched(6.0, 0.5);
    let err = delete(&body, &walls).unwrap_err();
    assert!(matches!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            why: NoClosure::NotEnclosed,
            ..
        }))
    ));
}

#[test]
fn a_skewed_notch_s_cap_grows_as_far_as_its_bounded_edges_say() {
    // PF1527: a notch (14, 0) (30, 3) (26, 0) leaning past its far mouth. Deleting its walls
    // grows the top over the notch; the point of the mouth line farthest from the top's old
    // edges (each over its own stretch) is where the distance k (x - 14) to the long wall,
    // k = 3 / sqrt(265), equals the distance 26 - x to the far mouth's corner: 26 - (26 +
    // 14k) / (1 + k) = 1.867. The short wall's line run on past (26, 0) passes nearer
    // (0.6 (26 - x), 1.69), but that is not the top's edge.
    let m = extrude(
        polygon(&[
            [0.0, 0.0],
            [14.0, 0.0],
            [30.0, 3.0],
            [26.0, 0.0],
            [40.0, 0.0],
            [40.0, 20.0],
            [0.0, 20.0],
        ]),
        vec![],
        10.0,
    );
    let walls = vec![m.faces.walls[0][1], m.faces.walls[0][2]];
    let top = m.faces.end;
    let k = 3.0 / 265.0_f64.sqrt();
    let truth = 26.0 - (26.0 + 14.0 * k) / (1.0 + k);
    let within = |r: f64| {
        let reach = std::collections::BTreeMap::from([(top, mm(r))]);
        with_cx(|cx| delete_faces_within(&m.body, &walls, &reach, cx))
    };
    let err = within(1.77).unwrap_err();
    let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
        supports,
        ..
    })) = err
    else {
        panic!("{err:?}");
    };
    let [s] = supports.as_slice() else {
        panic!("{supports:?}")
    };
    assert_eq!((s.face, s.available), (top, Some(mm(1.77))));
    let got = s.sufficient.mm();
    assert!(
        (truth..=truth + 1e-4).contains(&got),
        "{got} against {truth}"
    );
    let done = within(1.9).unwrap();
    close(vol(&done.body), 8000.0);
}

#[test]
fn a_ring_groove_deleted_fuses_the_shaft_into_one_face() {
    // A shaft of radius 5 and length 12 with a groove to radius 3 between z = 4 and 8: the
    // shaft's two pieces are one cylinder (LO12) and become one face.
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 0.0),
        p(5.0, 0.0),
        p(5.0, 4.0),
        p(3.0, 4.0),
        p(3.0, 8.0),
        p(5.0, 8.0),
        p(5.0, 12.0),
        p(0.0, 12.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let pi = core::f64::consts::PI;
    close(vol(&m.body), pi * (25.0 * 8.0 + 9.0 * 4.0));
    let groove = faces_in(&m.body, ext([-5.0, -5.0, 4.0], [5.0, 5.0, 8.0]));
    assert_eq!(groove.len(), 3);
    let done = healed(&m.body, &groove, pi * 25.0 * 12.0);
    assert_eq!(done.body.faces().len(), 3);
}

/// A shaft of radius 5 and length 12 with a groove to radius 3 between z = 4 and 8, and its
/// groove's three faces.
fn grooved_shaft() -> (Brep, Vec<FaceId>) {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let pts = [
        p(0.0, 0.0),
        p(5.0, 0.0),
        p(5.0, 4.0),
        p(3.0, 4.0),
        p(3.0, 8.0),
        p(5.0, 8.0),
        p(5.0, 12.0),
        p(0.0, 12.0),
    ];
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let m = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let groove = faces_in(&m.body, ext([-5.0, -5.0, 4.0], [5.0, 5.0, 8.0]));
    assert_eq!(groove.len(), 3);
    (m.body, groove)
}

/// `body` with a ball of radius `r` about `at` as a second shell, its poles on the x axis,
/// and the ball's face.
fn with_ball(body: &Brep, at: [f64; 3], r: f64) -> (Brep, FaceId) {
    let f = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let ball = scx_make::sphere(&f, mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let b = combine(body, &ball, BooleanOp::Union);
    let at = Point3::new(at[0], at[1], at[2]);
    let face = b
        .faces()
        .find(|f| {
            f.bounding_box().unwrap().is_contained_by(
                &ext(
                    [at.x - r, at.y - r, at.z - r],
                    [at.x + r, at.y + r, at.z + r],
                ),
                1e-3,
            )
        })
        .map(scx_brep::Face::id)
        .unwrap();
    (b, face)
}

fn refusal(b: &Brep, faces: &[FaceId]) -> DeleteRefusal {
    match delete(b, faces).unwrap_err() {
        LocalError::Refused(LocalRefusal::Delete(r)) => r,
        e => panic!("expected a named refusal, got {e:?}"),
    }
}

#[test]
fn a_ball_touching_the_healing_cylinder_at_one_point_is_refused_by_name() {
    // The ball (radius 0.5, pole on the x axis) reaches r = 5 at one point of the cylinder
    // the groove would heal to: the healed body would pinch there, so no solid is built.
    let (body, groove) = grooved_shaft();
    let (b, ball) = with_ball(&body, [4.5, 0.0, 6.0], 0.5);
    assert_eq!(
        refusal(&b, &groove),
        DeleteRefusal::PatchIntersectsFace { face: ball }
    );
}

#[test]
fn a_ball_through_the_healing_cylinder_is_refused_by_name() {
    let (body, groove) = grooved_shaft();
    let (b, ball) = with_ball(&body, [5.0, 0.0, 6.0], 0.5);
    assert_eq!(
        refusal(&b, &groove),
        DeleteRefusal::PatchIntersectsFace { face: ball }
    );
}

/// `b` with the edges of `faces` recording `acc` where it is given.
fn with_records(b: &Brep, faces: &[FaceId], acc: Option<f64>) -> Brep {
    let Some(acc) = acc.and_then(|a| Accuracy::new(mm(a))) else {
        return b.clone();
    };
    let edges: BTreeSet<_> = faces
        .iter()
        .flat_map(|&f| b.face(f).unwrap().uses().map(|u| u.record().edge))
        .collect();
    let mut d = b.edit();
    for e in edges {
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc,
            basis: Basis::Measured,
        }));
    }
    d.finish(&doc()).unwrap().0
}

/// A sharp blade reaching six zones into the material a groove's heal adds is in the way
/// whatever the groove's edges record: a coarse record is no room for another face. Its mate
/// as far clear of the shaft is healed beside; with coarse records the boxes may not tell it
/// from the blade, and then it is refused by name, never built wrong.
#[test]
fn a_blade_into_the_fill_is_refused_whatever_the_rims_record() {
    let zone = doc().resolution().zone().mm();
    let (body, groove) = grooved_shaft();
    for (side, clear) in [(-6.0, false), (6.0, true)] {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let tip = [p(0.0, 0.0), p(4.0, -1.0), p(4.0, 1.0)];
        let segs = (0..3)
            .map(|i| Segment::line(tip[i], tip[(i + 1) % 3]))
            .collect();
        let at = [5.0 + side * zone, -1.0, 6.0];
        let blade = extrude_on(segs, at, [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], 2.0);
        let b = combine(&body, &blade, BooleanOp::Union);
        for acc in [None, Some(4.0 * zone), Some(16.0 * zone)] {
            let b = with_records(&b, &groove, acc);
            match delete(&b, &groove) {
                Ok(done) => {
                    assert!(
                        clear,
                        "a blade into the fill was passed over, records {acc:?}"
                    );
                    close(vol(&done.body), core::f64::consts::PI * 300.0 + 8.0);
                }
                Err(e) => assert!(
                    !(clear && acc.is_none())
                        && matches!(
                            e,
                            LocalError::Refused(LocalRefusal::Delete(
                                DeleteRefusal::PatchIntersectsFace { .. }
                                    | DeleteRefusal::PatchEnclosesFace { .. }
                            )) | LocalError::Unsupported(LocalCause::Delete(
                                DeleteUnsupported::MeetsOtherFaces { .. }
                            ))
                        ),
                    "clear {clear}, records {acc:?}: {e:?}"
                ),
            }
        }
    }
}

/// On a body scaled up, whose edges record more than a zone, the heal still stops at a face
/// it reaches.
#[test]
fn a_ball_in_the_way_of_a_scaled_heal_is_still_refused() {
    let (body, groove) = grooved_shaft();
    for (x, why) in [(4.0, "swallowed"), (5.0, "through"), (4.5, "touching")] {
        let (b, ball) = with_ball(&body, [x, 0.0, 6.0], 0.5);
        for by in [4.0, 40.0] {
            let d = doc();
            let mut draft = b.edit();
            let scale = scx_num::math::Affine::uniform_scaling(Point3::ORIGIN, by).unwrap();
            draft.transform(&scale, &d).unwrap();
            let big = draft.finish(&d).unwrap().0;
            let got = refusal(&big, &groove);
            assert!(
                got == DeleteRefusal::PatchIntersectsFace { face: ball }
                    || got == DeleteRefusal::PatchEnclosesFace { face: ball },
                "{why}, by {by}: {got:?}"
            );
        }
    }
}

#[test]
fn a_ball_wholly_inside_the_missing_material_is_refused_as_swallowed() {
    let (body, groove) = grooved_shaft();
    let (b, ball) = with_ball(&body, [4.0, 0.0, 6.0], 0.5);
    assert_eq!(
        refusal(&b, &groove),
        DeleteRefusal::PatchEnclosesFace { face: ball }
    );
}

#[test]
fn a_ball_clear_of_the_healing_cylinder_does_not_stop_the_heal() {
    // Beyond the shaft's end: not near the patch.
    let (body, groove) = grooved_shaft();
    let (b, _) = with_ball(&body, [4.0, 0.0, 20.0], 0.5);
    let pi = core::f64::consts::PI;
    let done = delete(&b, &groove).unwrap();
    close(vol(&done.body), pi * 25.0 * 12.0 + 4.0 / 3.0 * pi * 0.125);
}

/// A 20 x 14 x 10 prism with corners rounded 2, a step 1 in and 2 down cut round its top
/// (the step's inner walls a plain 18 x 12 rectangle), and the step's faces.
fn stepped(half: bool) -> (Brep, Vec<FaceId>) {
    let prism = extrude(rounded(20.0, 14.0, 2.0), vec![], 10.0).body;
    let ring = combine(
        &block_at([-1.0, -1.0, 8.0], [22.0, 16.0, 3.0]),
        &block_at([1.0, 1.0, 7.0], [18.0, 12.0, 5.0]),
        BooleanOp::Subtract,
    );
    let mut body = combine(&prism, &ring, BooleanOp::Subtract);
    if half {
        let keep = block_at([-1.0, -1.0, -1.0], [22.0, 8.0, 12.0]);
        body = combine(&body, &keep, BooleanOp::Intersect);
    }
    // The step's floor and inner walls: within z 8..10 and reaching below the top.
    let gone = faces_in(&body, ext([-1.0, -1.0, 7.9], [21.0, 15.0, 10.0]))
        .into_iter()
        .filter(|&f| body.face(f).unwrap().bounding_box().unwrap().min().z < 9.0)
        .collect();
    (body, gone)
}

#[test]
fn a_step_round_the_top_deleted_gives_the_prism_back() {
    // LO14's closed band: the top's whole loop and the walls' cycle of eight runs; each
    // wall's spoke runs up to the top's plane and each wall meets it on a line or an arc.
    let (body, gone) = stepped(false);
    assert_eq!(gone.len(), 5);
    let done = healed(&body, &gone, 2640.0 + 40.0 * std::f64::consts::PI);
    assert_eq!(counts(&done.body), [10, 24, 16]);
}

#[test]
fn a_step_s_band_grows_within_its_reach() {
    // The closed band of the step: the top grows 1 out from the step's rim to the prism's
    // (its corners less), each wall 2 up from the step's floor to the top.
    let (body, gone) = stepped(false);
    let top = faces_in(&body, ext([-1.0, -1.0, 9.9], [21.0, 15.0, 10.1]))[0];
    let wall = body
        .faces()
        .find(|f| {
            let b = f.bounding_box().unwrap();
            matches!(f.surface(), Surface::Plane(_))
                && b.max().z > 7.9
                && b.max().z < 8.1
                && b.min().z < 0.1
        })
        .unwrap()
        .id();
    let within = |reach: &[(FaceId, f64)]| {
        let reach: std::collections::BTreeMap<FaceId, scx_num::units::Length> =
            reach.iter().map(|&(f, l)| (f, mm(l))).collect();
        with_cx(|cx| delete_faces_within(&body, &gone, &reach, cx))
    };
    let done = within(&[(top, 1.5), (wall, 2.5)]).unwrap();
    close(vol(&done.body), 2640.0 + 40.0 * std::f64::consts::PI);
    for (face, given, need) in [(top, 0.5, 1.0), (wall, 1.5, 2.0)] {
        let err = within(&[(face, given)]).unwrap_err();
        let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
            supports,
            ..
        })) = err
        else {
            panic!("{err:?}");
        };
        let [s] = supports.as_slice() else {
            panic!("{supports:?}")
        };
        assert_eq!((s.face, s.available), (face, Some(mm(given))));
        let got = s.sufficient.mm();
        assert!((need..=need + 1e-4).contains(&got), "{got}");
    }
}

#[test]
fn half_a_step_deleted_closes_at_the_section_at_both_ends() {
    // LO14's open band: the section face ends the band at both ends, where its two
    // junctions merge on the corner of the top, the section and the end wall.
    let (body, gone) = stepped(true);
    assert_eq!(gone.len(), 4);
    let done = healed(&body, &gone, 1320.0 + 20.0 * std::f64::consts::PI);
    assert_eq!(done.body.faces().len(), 8);
}

#[test]
fn a_plane_cylinder_cap_deleted_is_refused_as_not_enclosed() {
    let m =
        scx_make::cylinder(&plain(), mm(10.0), mm(20.0), &mut PlainCx::new().cx(&doc())).unwrap();
    let why = refusal(&m.body, &[m.faces.top]);
    assert!(matches!(
        why,
        DeleteRefusal::GapDoesNotClose {
            why: NoClosure::NotEnclosed,
            ..
        }
    ));
}

/// A face picked twice is one pick (docs/07 section 12 rule 5, PF3201): the step comes off as
/// it does with each face listed once.
#[test]
fn a_face_listed_twice_is_one_pick() {
    let (body, gone) = stepped(false);
    let mut twice = gone.clone();
    twice.push(gone[0]);
    let done = healed(&body, &twice, 2640.0 + 40.0 * std::f64::consts::PI);
    assert_eq!(counts(&done.body), [10, 24, 16]);
}

/// `region` extruded `h` along the normal of a frame at `origin` with normal `n` and x
/// direction `x`.
fn extrude_on(outer: Vec<Segment>, origin: [f64; 3], n: [f64; 3], x: [f64; 3], h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(n[0], n[1], n[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    scx_make::extrude(
        &region,
        &f,
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

#[test]
fn a_round_ending_on_a_ridge_slides_its_corner_along_the_ridge() {
    // PT14 (the pin's ridge rule): a wedge (x <= 0, under the slope from (0, 0, 26) to
    // (-37, 0, 0), y -40..10) with a rib x 0..20, y -22.5..-17.5, z 0..26, the concave edge
    // between the wedge's x = 0 wall and the rib rounded at 2. The round's top corner sits
    // on the ridge (x = 0, z = 26), where the wall, the slope and the rib's top meet: deleted,
    // the corner slides along the ridge to the rib, and the wedge and rib come back sharp.
    let p = Point2::new;
    let wedge = extrude_on(
        polygon(&[[0.0, 0.0], [-37.0, 0.0], [0.0, -26.0]]),
        [0.0, -40.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        50.0,
    );
    let rib = extrude_on(
        vec![
            Segment::arc(p(2.0, -24.5), p(0.0, -24.5), p(2.0, -22.5), Sense::Reversed),
            Segment::line(p(2.0, -22.5), p(20.0, -22.5)),
            Segment::line(p(20.0, -22.5), p(20.0, -17.5)),
            Segment::line(p(20.0, -17.5), p(0.0, -17.5)),
            Segment::line(p(0.0, -17.5), p(0.0, -24.5)),
        ],
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        26.0,
    );
    let body = combine(&wedge, &rib, BooleanOp::Union);
    let round = faces_in(&body, ext([-0.1, -24.6, -0.1], [2.1, -22.4, 26.1]));
    assert_eq!(round.len(), 1);
    healed(&body, &round, 37.0 * 26.0 / 2.0 * 50.0 + 20.0 * 5.0 * 26.0);
}

/// The ball face of a cavity of radius 0.1 about `at`.
fn cavity_face(b: &Brep, at: [f64; 3]) -> FaceId {
    let r = 0.11;
    let ball = faces_in(
        b,
        ext(
            [at[0] - r, at[1] - r, at[2] - r],
            [at[0] + r, at[1] + r, at[2] + r],
        ),
    );
    assert_eq!(ball.len(), 1);
    ball[0]
}

#[test]
fn a_cavity_in_the_material_a_removal_takes_off_is_refused_as_enclosed() {
    // PT14: deleting the bevel takes material off (the ball comes down to the plate); a
    // cavity ball of radius 0.1 about (3.4, 0, 0.25) lies wholly in that material and would
    // be left floating, so the delete is refused naming it.
    let at = [3.4, 0.0, 0.25];
    let (b, cone) = common::beveled_ball_on_plate(Some((at, 0.1, Vec3::new(1.0, 0.0, 0.0))));
    assert_eq!(
        refusal(&b, &[cone]),
        DeleteRefusal::PatchEnclosesFace {
            face: cavity_face(&b, at)
        }
    );
}

#[test]
fn a_bevel_between_a_ball_and_a_plate_deleted_leaves_one_sharp_circle() {
    use core::f64::consts::PI;
    // The pin's the_bevel_between_a_ball_and_a_plate_leaves_one_sharp_circle (#20656), which
    // its feature executive builds by joining the two rims' crossing patches (join_patches,
    // closed_patches_cross): here the ring closure takes both rims at once, the plate's top
    // and the ball meeting on their circle x^2 + y^2 = 8 at z = 0. The body is the plate and
    // the ball's cap of height 4, less the cavity: below the new top, the nearer clearing it
    // by 0.005.
    for cavity in [
        None,
        Some(([3.4, 0.0, -1.0], 0.1)),
        Some(([3.4, 0.0, -0.105], 0.1)),
    ] {
        let r = cavity.map_or(0.0, |(_, r)| r);
        let (b, cone) =
            common::beveled_ball_on_plate(cavity.map(|(at, r)| (at, r, Vec3::new(0.0, 0.0, 1.0))));
        let done = healed(&b, &[cone], (464.0 - 4.0 * r * r * r) * PI / 3.0);
        assert_eq!(done.body.faces().count(), 4 + usize::from(cavity.is_some()));
        close(common::total_area(&done.body), (176.0 + 4.0 * r * r) * PI);
        // One edge, the plate's top and the ball on its two sides, through points of the
        // circle away from the seams.
        for p in [[2.0, 2.0, 0.0], [-2.0, -2.0, 0.0]] {
            let e = common::edge_through(&done.body, p);
            let kinds: BTreeSet<&str> = done
                .body
                .edge(e)
                .unwrap()
                .fins()
                .map(|f| match done.body.face(f.face).unwrap().surface() {
                    Surface::Plane(_) => "plane",
                    Surface::Sphere(_) => "sphere",
                    s => panic!("{s:?}"),
                })
                .collect();
            assert_eq!(kinds, BTreeSet::from(["plane", "sphere"]));
        }
    }
}

#[test]
fn a_cavity_the_bevel_s_closure_touches_or_crosses_is_refused_by_name() {
    // The pin's a_cavity_in_the_removed_bevel_keeps_the_original_body (#20656): a cavity of
    // radius 0.1 about (3.4, 0, z) touches the new plate top at one point for z = -0.1 (at a
    // pole, and with its poles turned so the touch is inside its face: PF1113) and crosses it
    // for z = 0. The input is read only, so the body is as it was.
    for (z, poles) in [
        (-0.1, Vec3::new(0.0, 0.0, 1.0)),
        (-0.1, Vec3::new(0.0, 1.0, 0.0)),
        (0.0, Vec3::new(0.0, 0.0, 1.0)),
    ] {
        let at = [3.4, 0.0, z];
        let (b, cone) = common::beveled_ball_on_plate(Some((at, 0.1, poles)));
        assert_eq!(
            refusal(&b, &[cone]),
            DeleteRefusal::PatchIntersectsFace {
                face: cavity_face(&b, at)
            },
            "z = {z}, poles {poles:?}"
        );
    }
}

/// `b` with face `f`, its edges and their vertices (a shell of its own: a cavity) moved by `map`.
fn moved_face(b: &Brep, f: FaceId, map: &scx_num::math::Affine) -> Brep {
    use scx_brep::EdgeShape;
    let mut d = b.edit();
    let mut edges = BTreeSet::new();
    for l in &d.face(f).unwrap().record().loops {
        edges.extend(l.uses.iter().map(|u| u.edge));
    }
    let mut vertices = BTreeSet::new();
    for &e in &edges {
        vertices.extend(d.edge(e).unwrap().ends());
        if let EdgeShape::Curve { curve, .. } = &mut d.edge_mut(e).unwrap().shape {
            let (moved, shift) = curve.transformed(map).unwrap();
            assert_eq!(shift, scx_curve::ParamShift::NONE);
            *curve = moved;
        }
    }
    for v in vertices {
        let p = d.vertex(v).unwrap().point();
        d.vertex_mut(v).unwrap().point = map.apply(p);
    }
    let rec = d.face_mut(f).unwrap();
    let (moved, uv) = rec.surface.transformed(map).unwrap();
    assert_eq!(uv, scx_surface::UvMap::IDENTITY);
    rec.surface = moved;
    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

#[test]
fn a_cavity_touching_the_bevel_s_closure_is_a_finding_of_the_full_check() {
    use core::f64::consts::PI;
    use scx_check::{Finding, Scope};
    // PF1120: the body PF1113's refusal keeps the delete from building, made directly. The
    // bevel deleted with the cavity (radius 0.1, poles along y) about (3.4, 0, -0.3), well
    // below the new top z = 0; then the cavity raised by 0.2, so it touches the top at
    // (3.4, 0, 0), inside both faces and at no vertex. The full check finds the two shells
    // touching there; raised by 0.19 they are 0.01 apart, and clean.
    let at = [3.4, 0.0, -0.3];
    let (b, cone) = common::beveled_ball_on_plate(Some((at, 0.1, Vec3::new(0.0, 1.0, 0.0))));
    let done = healed(&b, &[cone], (464.0 - 4.0 * 0.001) * PI / 3.0);
    let cavity = cavity_face(&done.body, at);
    let tops = faces_in(&done.body, ext([-9.0, -9.0, -1e-3], [9.0, 9.0, 1e-3]));
    assert_eq!(tops.len(), 1);
    let top = tops[0];
    for (lift, touches) in [(0.2, true), (0.19, false)] {
        let up = scx_num::math::Affine::translation(Vec3::new(0.0, 0.0, lift));
        let body = moved_face(&done.body, cavity, &up);
        let full = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
        let import = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
        assert_eq!(import.class, Class::Solid);
        if touches {
            let [Finding::ShellsTouch { a, b, witness, .. }] = full.list.as_slice() else {
                panic!("{:?} {:?}", full.list, full.undecided);
            };
            assert_eq!((*a, *b), (top.min(cavity), top.max(cavity)));
            assert!(
                (*witness - Point3::new(3.4, 0.0, 0.0)).length() < 1e-4,
                "{witness:?}"
            );
        } else {
            assert!(full.is_clean(), "{:?} {:?}", full.list, full.undecided);
        }
    }
}

/// Pin #23071 (T-2531): a plate 40 x 20 x 4 with its corner at (0, 20) rounded r5 (centre
/// (5, 15)), less a pocket x 1..30, y 1..19, 1 deep from the top, its corners rounded r2.
fn plate_with_a_pocket() -> Brep {
    let p = Point2::new;
    let ccw = Sense::Forward;
    let plate = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 20.0)),
        Segment::line(p(40.0, 20.0), p(5.0, 20.0)),
        Segment::arc(p(5.0, 15.0), p(5.0, 20.0), p(0.0, 15.0), ccw),
        Segment::line(p(0.0, 15.0), p(0.0, 0.0)),
    ];
    let plate = extrude(plate, vec![], 4.0).body;
    let (x0, y0, x1, y1, r) = (1.0, 1.0, 30.0, 19.0, 2.0);
    let pocket = vec![
        Segment::line(p(x0 + r, y0), p(x1 - r, y0)),
        Segment::arc(p(x1 - r, y0 + r), p(x1 - r, y0), p(x1, y0 + r), ccw),
        Segment::line(p(x1, y0 + r), p(x1, y1 - r)),
        Segment::arc(p(x1 - r, y1 - r), p(x1, y1 - r), p(x1 - r, y1), ccw),
        Segment::line(p(x1 - r, y1), p(x0 + r, y1)),
        Segment::arc(p(x0 + r, y1 - r), p(x0 + r, y1), p(x0, y1 - r), ccw),
        Segment::line(p(x0, y1 - r), p(x0, y0 + r)),
        Segment::arc(p(x0 + r, y0 + r), p(x0, y0 + r), p(x0 + r, y0), ccw),
    ];
    let region = Region::new(pocket, vec![], doc().resolution()).unwrap();
    let pocket = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(3.0), mm(5.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    combine(&plate, &pocket, BooleanOp::Subtract)
}

/// The plate of [`plate_with_a_pocket`] in closed form: the block, less the round's corner
/// (5^2 - pi 5^2 / 4 over 4 high) and the pocket 29 x 18 x 1, its four rounds giving back
/// 2^2 - pi 2^2 / 4 each over 1 high.
fn pocket_plate_volume() -> f64 {
    use std::f64::consts::PI;
    3200.0 - (25.0 - 25.0 * PI / 4.0) * 4.0 - 29.0 * 18.0 + 4.0 * (4.0 - PI)
}

/// The pocket's r2 round about the vertical axis at (`cx`, `cy`).
fn pocket_round(b: &Brep, cx: f64, cy: f64) -> FaceId {
    let round = faces_in(b, ext([cx - 2.0, cy - 2.0, 3.0], [cx + 2.0, cy + 2.0, 4.0]));
    let round: Vec<FaceId> = round
        .into_iter()
        .filter(|f| !matches!(b.face(*f).unwrap().surface(), Surface::Plane(_)))
        .collect();
    assert_eq!(round.len(), 1, "{round:?}");
    round[0]
}

/// Pin #23071 (`heal_by_wedge`): the pocket's corner at (1, 19) made sharp lies outside the
/// plate, past its r5 round, so growing the walls to it would run them through the round.
/// The heal takes the corner's wedge away where the plate has material and keeps the rest of
/// the plate's side. Closed form: at each x in 1..3 the wedge runs in y from the round,
/// 17 + sqrt(4 - (x-3)^2), up to the lower of the wall y = 19 and the plate's round,
/// 15 + sqrt(25 - (x-5)^2), 1 deep: Simpson's rule over a million steps.
#[test]
fn deleting_a_pocket_round_whose_sharp_corner_breaks_through_the_side() {
    let pocketed = plate_with_a_pocket();
    close(vol(&pocketed), pocket_plate_volume());
    let round = pocket_round(&pocketed, 3.0, 17.0);
    let width = |x: f64| {
        let top = (15.0 + (25.0 - (x - 5.0) * (x - 5.0)).max(0.0).sqrt()).min(19.0);
        (top - 17.0 - (4.0 - (x - 3.0) * (x - 3.0)).max(0.0).sqrt()).max(0.0)
    };
    let n = 1_000_000;
    let h = 2.0 / f64::from(n);
    let lost: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * width(1.0 + f64::from(i) * h)
        })
        .sum::<f64>()
        * h
        / 3.0;
    let done = delete(&pocketed, &[round]).unwrap();
    assert_eq!(class(&done.body), Class::Solid);
    let want = pocket_plate_volume() - lost;
    assert!(
        (vol(&done.body) - want).abs() < 1e-6,
        "{} against {want}",
        vol(&done.body)
    );
}

/// The same corner on every seventh budget below one that is enough: each says that the budget ran out, and none
/// that the grown walls run through the plate's side, which the wedge gets round.
#[test]
fn a_pocket_round_closed_by_its_wedge_short_of_budget_says_so() {
    let pocketed = plate_with_a_pocket();
    let round = [pocket_round(&pocketed, 3.0, 17.0)];
    let run = |limit| {
        delete_faces(
            &pocketed,
            &round,
            &mut PlainCx::with_budget(limit).cx(&doc()),
        )
    };
    let mut other = Vec::new();
    let enough = (0..20_000_u64).step_by(7).find(|&limit| match run(limit) {
        Ok(_) => true,
        Err(e) => {
            if e.kind() != ErrorKind::Exhausted {
                other.push((limit, e));
            }
            false
        }
    });
    let enough = enough.unwrap();
    assert!(enough > 1000, "{enough}");
    assert!(
        other.is_empty(),
        "{} below {enough}, {:?} to {:?}",
        other.len(),
        other.first(),
        other.last()
    );
}

/// What the wedge's Boolean says reaches the caller (row `PF3482`): a ball hollow under the wedge
/// that takes the pocket's corner away reaches up to the wedge's floor, and the film between them,
/// thinner than the resolution round the ball's top, is opened.
#[test]
fn a_wedge_that_opens_a_film_over_a_hollow_says_so() {
    let (at, r) = ([1.9, 18.8], 0.05);
    let f = Frame::new(Point3::new(at[0], at[1], 3.0 - r), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&f, mm(r), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let plate = plate_with_a_pocket();
    let hollow = combine(&plate, &ball, BooleanOp::Subtract);
    let gone = |b: &Brep| delete(b, &[pocket_round(b, 3.0, 17.0)]).unwrap();
    common::film_opened(&gone(&hollow));
    assert_eq!(common::films_opened(&gone(&plate)), 0);
}

/// Pin #23071: the pocket's corner at (1, 1) made sharp stays inside the plate: the walls
/// extend to it, and the plate loses the wedge, 2^2 - pi 2^2 / 4 over 1 deep.
#[test]
fn deleting_a_pocket_round_inside_the_plate_extends_its_walls() {
    let pocketed = plate_with_a_pocket();
    let round = pocket_round(&pocketed, 3.0, 3.0);
    let done = healed(
        &pocketed,
        &[round],
        pocket_plate_volume() - (4.0 - std::f64::consts::PI),
    );
    assert_eq!(done.body.faces().len() + 1, pocketed.faces().len());
}

/// Pin #23071: both rounds at the pocket's end x = 1 at once: the result is never a body
/// whose faces cross: a valid solid or a refusal.
#[test]
fn deleting_two_pocket_rounds_when_one_breaks_through_is_never_a_crossed_body() {
    let pocketed = plate_with_a_pocket();
    let rounds = [
        pocket_round(&pocketed, 3.0, 17.0),
        pocket_round(&pocketed, 3.0, 3.0),
    ];
    if let Ok(done) = delete(&pocketed, &rounds) {
        assert_eq!(class(&done.body), Class::Solid);
    }
}

/// PM1-3b-b (the pin's #23121, `remove_cap_rims`): a round boss whose footprint touches the
/// block top's rim at one point. Its rim is a closed run of the top's outer loop, not a loop
/// of its own; taken out, the loop closes through the touching vertex and the top runs on
/// across the footprint. The block comes back, the side through that vertex left alone.
#[test]
fn a_boss_touching_the_rim_deleted_gives_the_block_back() {
    let block = block_at([0.0; 3], [10.0; 3]);
    for (r, at) in [(2.0, [8.0, 5.0]), (1.5, [5.0, 1.5])] {
        let f = Frame::new(
            Point3::new(at[0], at[1], 10.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let boss = scx_make::cylinder(&f, mm(r), mm(3.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let body = combine(&block, &boss, BooleanOp::Union);
        close(vol(&body), 1000.0 + std::f64::consts::PI * r * r * 3.0);
        let gone = faces_in(
            &body,
            ext([at[0] - r, at[1] - r, 10.0], [at[0] + r, at[1] + r, 13.0]),
        );
        assert_eq!(gone.len(), 2, "{gone:?}");
        healed(&body, &gone, 1000.0);
        // The top runs on over the footprint inside its own outer loop, where the pin
        // extends no surface: any reach is enough, none at all too.
        let top = faces_in(&body, ext([0.0, 0.0, 10.0], [10.0, 10.0, 10.0]));
        assert_eq!(top.len(), 1, "{top:?}");
        let reach = std::collections::BTreeMap::from([(top[0], mm(0.0))]);
        let done = with_cx(|cx| delete_faces_within(&body, &gone, &reach, cx)).unwrap();
        assert_eq!(class(&done.body), Class::Solid);
        close(vol(&done.body), 1000.0);
    }
}

/// The solid of revolution of `segs` (x the radius, y the height) about the z direction
/// through `(at, 0)`.
fn turned(segs: Vec<Segment>, at: f64) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = Frame::new(
        Point3::new(at, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// A cylinder of radius 20 and height 60, its top rim rounded by `r` (#23106).
fn rim_rounded(r: f64) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    turned(
        vec![
            Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
            Segment::line(p(20.0, 0.0), p(20.0, 60.0 - r)),
            Segment::arc(
                p(20.0 - r, 60.0 - r),
                p(20.0, 60.0 - r),
                p(20.0 - r, 60.0),
                Sense::Forward,
            ),
            Segment::line(p(20.0 - r, 60.0), p(0.0, 60.0)),
            Segment::line(p(0.0, 60.0), p(0.0, 0.0)),
        ],
        0.0,
    )
}

/// The body's torus faces.
fn tori(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect()
}

const SHARP: f64 = std::f64::consts::PI * 400.0 * 60.0;

#[test]
fn a_rim_round_bitten_by_a_hole_deleted_gives_the_sharp_rim_and_the_whole_mouth() {
    // #23106: the hole's own seam (its x direction) falls on the bite, beside it, or on the
    // top: carried up to the plane, or left where it is.
    let part = rim_rounded(2.0);
    for (k, (hx, hy)) in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.6, -0.8), (0.8, 0.6)]
        .into_iter()
        .enumerate()
    {
        // The hole about the part, then the seam about the hole.
        for (cx, cy) in [(17.0, 0.0), (0.0, 17.0), (-10.2, 13.6)] {
            let f = Frame::new(
                Point3::new(cx, cy, 50.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(hx, hy, 0.0),
            )
            .unwrap();
            let hole = scx_make::cylinder(&f, mm(2.0), mm(11.0), &mut PlainCx::new().cx(&doc()))
                .unwrap()
                .body;
            let body = combine(&part, &hole, BooleanOp::Subtract);
            let round = tori(&body);
            assert_eq!(round.len(), 1, "{k} at {cx}, {cy}");
            let done = healed(&body, &round, SHARP - std::f64::consts::PI * 40.0);
            // Bottom, side, top, the hole's wall and floor; a circle at each end of the two
            // walls and a seam on each.
            assert_eq!(counts(&done.body), [5, 6, 4], "{k} at {cx}, {cy}");
        }
    }
}

/// A drill (a cylinder made by `scx_make`) with its side turned into the exact NURBS image of
/// its own, pcurves fitted: a hole whose wall an app hands over as NURBS. With `radius`, only
/// the cylinders of that radius.
fn nurbs_sided(drill: &Brep, radius: Option<f64>) -> Brep {
    let side: Vec<FaceId> = drill
        .faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => radius.is_none_or(|r| (c.radius().mm() - r).abs() < 1e-9),
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    let (mut budget, stop, d) = (Budget::unlimited(), Stop::new(), doc());
    let mut e = drill.edit();
    for &f in &side {
        let face = drill.face(f).unwrap();
        let n = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        e.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(n).with_smooth_periods());
    }
    for &f in &side {
        e.write_pcurves_fitting(f, &d, scx_brep::op::Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    e.finish(&d).map_err(|u| u.cause).unwrap().0
}

#[test]
fn a_rim_round_bitten_or_pierced_by_a_nurbs_hole_deleted_gives_the_sharp_rim() {
    // PF2072: the hole's wall a NURBS cylinder (the exact image of the analytic one). The
    // mouths read it as the cylinder it is proved to be (`scx_surface::recognize`) and the wall
    // is written on that cylinder: the result is the analytic hole's, faces and volume.
    let part = rim_rounded(2.0);
    // Bitten (the top's rim cut back by the hole) and pierced (the hole inside the round).
    for (cx, cy, r) in [(17.0, 0.0, 2.0), (19.0, 0.0, 0.8)] {
        let f = Frame::new(
            Point3::new(cx, cy, 50.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let hole = scx_make::cylinder(&f, mm(r), mm(11.0), &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body;
        let analytic = combine(&part, &hole, BooleanOp::Subtract);
        // The Boolean writes a NURBS wall that is its cylinder as that cylinder (row PF4669,
        // the pin's merge copy `copy_and_add_analytics`), so the hole's wall, the one cylinder
        // of radius `r`, is turned into its NURBS image again after it: the face this test reads.
        let body = nurbs_sided(
            &combine(&part, &nurbs_sided(&hole, None), BooleanOp::Subtract),
            Some(r),
        );
        assert_eq!(
            body.faces()
                .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
                .count(),
            1,
            "the hole's wall is NURBS at {cx}"
        );
        let round = tori(&body);
        let want = SHARP - std::f64::consts::PI * r * r * 10.0;
        let done = healed(&body, &round, want);
        let plain = healed(&analytic, &tori(&analytic), want);
        assert_eq!(counts(&done.body), counts(&plain.body), "at {cx}");
        assert!(
            done.body
                .faces()
                .all(|f| !matches!(f.surface(), Surface::Nurbs(_))),
            "the wall is written on its cylinder at {cx}"
        );
    }
}

#[test]
fn a_bitten_rim_round_s_faces_grow_within_their_reach() {
    // The rim round bitten by a hole: the side grows 2 up to the sharp rim, the top out to
    // it, and the hole's wall up to its new mouth there. Reach is distance from the old face
    // (PF1527, docs/12 delete-reach-from-old-face): the hole (centre (17, 0), radius 2) cuts the
    // old top back to r = 18 at x0 = 609/34, y0 = +-sqrt(18^2 - x0^2), so the new rim's point
    // (20, 0) lies sqrt((20 - x0)^2 + y0^2) = 2.744 from the old top.
    let part = rim_rounded(2.0);
    let f = Frame::new(
        Point3::new(17.0, 0.0, 50.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&f, mm(2.0), mm(11.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body = combine(&part, &hole, BooleanOp::Subtract);
    let round = tori(&body);
    let find = |want: &dyn Fn(&scx_brep::Face<'_>, Extent3d) -> bool| {
        body.faces()
            .find(|f| want(f, f.bounding_box().unwrap()))
            .unwrap()
            .id()
    };
    let side = find(&|f, b| matches!(f.surface(), Surface::Cylinder(_)) && b.min().z < 1.0);
    let top = find(&|f, b| matches!(f.surface(), Surface::Plane(_)) && b.min().z > 59.9);
    let within = |reach: &[(FaceId, f64)]| {
        let reach: std::collections::BTreeMap<FaceId, scx_num::units::Length> =
            reach.iter().map(|&(f, l)| (f, mm(l))).collect();
        with_cx(|cx| delete_faces_within(&body, &round, &reach, cx))
    };
    let x0: f64 = 609.0 / 34.0;
    let top_needs = ((20.0 - x0) * (20.0 - x0) + (324.0 - x0 * x0)).sqrt();
    let done = within(&[(side, 2.5), (top, 2.75)]).unwrap();
    close(vol(&done.body), SHARP - std::f64::consts::PI * 40.0);
    for (face, given, needs) in [
        (side, 1.5, 2.0),
        (top, 1.5, top_needs),
        (top, 2.5, top_needs),
    ] {
        let err = within(&[(face, given)]).unwrap_err();
        let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
            supports,
            ..
        })) = err
        else {
            panic!("{err:?}");
        };
        let [s] = supports.as_slice() else {
            panic!("{supports:?}")
        };
        assert_eq!((s.face, s.available), (face, Some(mm(given))));
        let got = s.sufficient.mm();
        assert!(
            (needs..=needs + 1e-4).contains(&got),
            "{got} against {needs}"
        );
    }
}

#[test]
fn a_rim_round_bitten_by_a_notch_deleted_gives_the_sharp_notched_rim() {
    // #23106: the back wall of the notch lies in the round's box (the whole rim's) and meets
    // the top in an edge of its own, off the gap.
    let part = rim_rounded(2.0);
    for (at, size) in [
        ([-2.0, 16.0, 50.0], [4.0, 6.0, 11.0]),
        ([16.0, -2.0, 50.0], [6.0, 4.0, 11.0]),
        ([-22.0, -2.0, 50.0], [6.0, 4.0, 11.0]),
    ] {
        let body = combine(&part, &block_at(at, size), BooleanOp::Subtract);
        let footprint = 2.0 * 396f64.sqrt() + 400.0 * scx_num::fmath::asin(0.1) - 64.0;
        let done = healed(&body, &tori(&body), SHARP - 10.0 * footprint);
        assert!(tori(&done.body).is_empty());
    }
}

#[test]
fn a_block_in_a_rim_rounds_missing_corner_is_never_healed_over() {
    // A block of its own in the corner the heal fills (its hull's far side is far off):
    // inside it, through the top plane, hung under that plane, stood on it, and through the
    // side.
    let part = rim_rounded(6.0);
    for (at, size) in [
        ([18.6, -0.2, 59.0], [0.6, 0.4, 0.5]),
        ([18.6, -0.2, 59.0], [0.6, 0.4, 2.0]),
        ([18.6, -0.2, 59.0], [0.6, 0.4, 1.0]),
        ([18.6, -0.2, 60.0], [0.6, 0.4, 2.0]),
        ([18.6, -0.2, 59.0], [3.0, 0.4, 0.5]),
    ] {
        let body = combine(&part, &block_at(at, size), BooleanOp::Union);
        let got = delete(&body, &tori(&body));
        assert!(got.is_err(), "{at:?} {size:?}");
    }
}

#[test]
fn a_countersink_wider_than_the_sharp_rim_opens_through_it() {
    // The hole widens upwards: where it cuts the round it stays inside radius 20, but on the
    // top plane its mouth (radius 3.5 about x = 17) crosses the sharp rim, and it opens through the
    // side (refused before issue 2829). What it takes, by quadrature over its sections, each a disc
    // less what of it is outside radius 20: 74.176701765.
    let p = |x: f64, y: f64| Point2::new(x, y);
    let sink = |top: f64| {
        turned(
            vec![
                Segment::line(p(0.0, 55.0), p(0.5, 55.0)),
                Segment::line(p(0.5, 55.0), p(top, 60.0)),
                Segment::line(p(top, 60.0), p(top, 61.0)),
                Segment::line(p(top, 61.0), p(0.0, 61.0)),
                Segment::line(p(0.0, 61.0), p(0.0, 55.0)),
            ],
            17.0,
        )
    };
    let part = rim_rounded(2.0);
    let body = combine(&part, &sink(3.5), BooleanOp::Subtract);
    healed(&body, &tori(&body), SHARP - 74.176_701_765);
    // The same with a mouth of radius 2 closes.
    let body = combine(&part, &sink(2.0), BooleanOp::Subtract);
    let cone = std::f64::consts::PI * 5.0 * (4.0 + 1.0 + 0.25) / 3.0;
    healed(&body, &tori(&body), SHARP - cone);
}

/// A 20 block whose corner edge at (20, 20) is rounded by 3, less a vertical hole of radius
/// 1.65 at (17.5, 15) through it, 0.35 short of the round's side in y, its seam turned
/// `seam` radians about its axis. The body and the hole's wall.
fn holed_beside_a_round(seam: f64) -> (Brep, FaceId) {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 17.0)),
        Segment::arc(p(17.0, 17.0), p(20.0, 17.0), p(17.0, 20.0), Sense::Forward),
        Segment::line(p(17.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
    ];
    let part = extrude(outer, vec![], 20.0).body;
    let f = Frame::new(
        Point3::new(17.5, 15.0, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.0),
    )
    .unwrap();
    let hole = scx_make::cylinder(&f, mm(1.65), mm(22.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let body = combine(&part, &hole, BooleanOp::Subtract);
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 1.65).abs() < 1e-9))
        .unwrap()
        .id();
    (body, wall)
}

#[test]
fn a_hole_beside_a_round_deleted_closes_whatever_its_seam() {
    // PF1485 (rig ladder 011-part-shell #3): the hole's mouths on the top and bottom are
    // held by their edges' own boxes, which keep 0.35 short of the round whatever the
    // circles' seam; held in the uv box of the plane, a seam turned 35 degrees reached it,
    // and the round was named (MeetsOtherFaces).
    let round = (9.0 - std::f64::consts::PI * 9.0 / 4.0) * 20.0;
    for deg in [0.0, 35.0, 60.0, 135.0] {
        let (body, wall) = holed_beside_a_round(f64::to_radians(deg));
        let done = healed(&body, &[wall], 8000.0 - round);
        assert_eq!(counts(&done.body), [7, 15, 10], "{deg}");
    }
}

/// Row PF5621 (t2's ball exit, 1218zz92): a plate (x 0 to 200, y 34 to 46, z -60 to 85) with a
/// window over z 25 and a lower window (x 40 to 60, z -24.1 to 0) whose ceiling is the ball of
/// radius 20 about (45.54, 40, 12), and a bore of radius 3.4 (its seam 0.6131 rad off x) from
/// the window's floor down into the ball's air, all moved by `turn` when given. Deleting the
/// bore's wall heals the floor and the ball over it: it adds, over the bore's disc, the plate
/// from the ball `12 - sqrt(400 - rho^2)` up to the floor at 25,
/// `13 pi 3.4^2 + (2 pi / 3) (400^(3/2) - (400 - 3.4^2)^(3/2))` (1193.181431524131), however
/// the body is turned.
fn ball_exit_bore_deleted(turn: Option<&scx_num::math::Affine>) {
    let (body, walls) = ball_exit_bore(turn, &[]);
    healed_by_plug(&body, &walls);
}

/// The plug [`ball_exit_bore_deleted`] adds, in closed form.
const BALL_EXIT_PLUG: f64 = 1193.181431524131;

/// Deletes `walls` (the bore's) from `body` and holds what it adds to [`BALL_EXIT_PLUG`], in
/// closed form, as well as the check, the classification and a second run's bytes.
fn healed_by_plug(body: &Brep, walls: &[FaceId]) {
    let (pi, r2) = (std::f64::consts::PI, 3.4_f64 * 3.4);
    let plug = 13.0 * pi * r2 + 2.0 * pi / 3.0 * (8000.0 - (400.0 - r2) * (400.0 - r2).sqrt());
    close(plug, BALL_EXIT_PLUG);
    let done = healed(body, walls, vol(body) + plug);
    close(vol(&done.body) - vol(body), plug);
}

/// A block `size` cut from `at`, turned about z by the bore's seam turn, 0.6131 rad (t2's
/// pockets, 1218zzB0).
fn seam_turned_block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let t = 0.6131_f64;
    let f = Frame::new(
        Point3::new(at[0], at[1], at[2]),
        Vec3::Z,
        Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.0),
    )
    .unwrap();
    scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

/// t2's pocket `i` (1218zzB0): a [`seam_turned_block`] 2 by 2 by 4 at (120 + 10 i, 39, 82),
/// cutting 3 into the plate's top at z 85 at its far end, some 70 from the bore.
fn far_pocket(i: u8) -> Brep {
    seam_turned_block([120.0 + 10.0 * f64::from(i), 39.0, 82.0], [2.0, 2.0, 4.0])
}

/// The body of [`ball_exit_bore_deleted`] with `cuts` taken from it after the bore, moved by
/// `turn` when given, and the bore's walls.
fn ball_exit_bore(turn: Option<&scx_num::math::Affine>, cuts: &[Brep]) -> (Brep, Vec<FaceId>) {
    let h = 24.1;
    let plate = block_at([0.0, 34.0, -60.0], [200.0, 12.0, 145.0]);
    let upper = combine(
        &plate,
        &block_at([40.0, -1.0, 25.0], [130.0, 82.0, 40.0]),
        BooleanOp::Subtract,
    );
    let ball = with_cx(|cx| {
        // its poles along x, off the bore
        let f = Frame::new(Point3::new(45.54, 40.0, 12.0), Vec3::X, Vec3::Z).unwrap();
        scx_make::sphere(&f, mm(20.0), cx).unwrap().body
    });
    let window = combine(
        &block_at([40.0, 33.0, -h], [20.0, 14.0, h]),
        &ball,
        BooleanOp::Subtract,
    );
    let lower = combine(&upper, &window, BooleanOp::Subtract);
    let seam = 0.6131_f64;
    let f = Frame::new(
        Point3::new(45.54, 40.0, 1.0 - h),
        Vec3::Z,
        Vec3::new(scx_num::fmath::cos(seam), scx_num::fmath::sin(seam), 0.0),
    )
    .unwrap();
    let bore = scx_make::cylinder(&f, mm(3.4), mm(25.0 + h), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let built = cuts
        .iter()
        .fold(combine(&lower, &bore, BooleanOp::Subtract), |b, c| {
            combine(&b, c, BooleanOp::Subtract)
        });
    let body = turn.map_or_else(
        || built.clone(),
        |a| {
            with_cx(|cx| {
                let mut draft = built.edit();
                draft.transform(a, cx.doc).unwrap();
                draft.finish(cx.doc).unwrap().0
            })
        },
    );
    let walls: Vec<FaceId> = body
        .faces()
        .filter(
            |f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 3.4).abs() < 1e-9),
        )
        .map(scx_brep::Face::id)
        .collect();
    assert!(!walls.is_empty());
    (body, walls)
}

/// Row PF5621: [`ball_exit_bore_deleted`] as built, turned `pi/4` about world x (t2's turn,
/// which refused `PatchIntersectsFace` on the plate's face when the reach was held in the
/// bore's own seam frame) and 0.7 about the generic axis (1, 2, 3) through (10, -20, 30).
#[test]
fn a_bore_into_a_ball_deleted_closes_however_the_plate_is_turned() {
    ball_exit_bore_deleted(None);
    for a in [
        scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::X, std::f64::consts::FRAC_PI_4),
        scx_num::math::Affine::rotation(
            Point3::new(10.0, -20.0, 30.0),
            Vec3::new(1.0, 2.0, 3.0),
            0.7,
        ),
    ] {
        ball_exit_bore_deleted(Some(&a.unwrap()));
    }
}

/// The two rigid motions of the PF5621 tests: `pi/4` about world x, and 0.7 about the generic
/// axis (1, 2, 3) through (10, -20, 30).
fn pf5621_turns() -> [scx_num::math::Affine; 2] {
    [
        scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::X, std::f64::consts::FRAC_PI_4)
            .unwrap(),
        scx_num::math::Affine::rotation(
            Point3::new(10.0, -20.0, 30.0),
            Vec3::new(1.0, 2.0, 3.0),
            0.7,
        )
        .unwrap(),
    ]
}

/// Row PF5621 (t2, 1218zzB0): [`ball_exit_bore_deleted`] with one to five [`far_pocket`]s
/// turned as the bore's seam, cut into the plate's top some 70 from the bore, as built and
/// turned. Counted over the whole body, three or more pockets' faces (12 against the plate's
/// 8) outvoted the plate and held the reach in the seam's frame, which refused
/// `PatchIntersectsFace` on the plate's face; two (8 against 8) is a tie. The frame is read
/// from the faces nearest the bore (the window's walls and the plate's sides, two edges away),
/// so the pockets never turn it: every count adds the plug, 1193.181431524131.
#[test]
fn a_bore_into_a_ball_deleted_closes_beside_far_turned_pockets() {
    let turns = pf5621_turns();
    for k in 1..=5_u8 {
        let pockets: Vec<Brep> = (0..k).map(far_pocket).collect();
        for turn in [None, Some(&turns[0]), Some(&turns[1])] {
            let (body, walls) = ball_exit_bore(turn, &pockets);
            healed_by_plug(&body, &walls);
        }
    }
}

/// Row PF5621: the block of [`a_hole_beside_a_round_deleted_closes_whatever_its_seam`], its hole's
/// seam turned 35 degrees, moved rigidly (`pi/4` about world x, and 0.7 about the generic axis
/// (1, 2, 3) through (10, -20, 30)). A rigid motion changes nothing the deletion reads: the
/// hole closes to the block with the round, `8000 - (9 - 9 pi / 4) 20`, as it does unturned.
/// The heal's reach is held along the block's own faces; held in the hole's own frame (its seam
/// 35 degrees off the block's) the round's box reached the patch.
#[test]
fn a_hole_beside_a_round_deleted_closes_however_the_block_is_turned() {
    let round = (9.0 - std::f64::consts::PI * 9.0 / 4.0) * 20.0;
    let (body, _) = holed_beside_a_round(f64::to_radians(35.0));
    let turns = [
        scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::X, std::f64::consts::FRAC_PI_4),
        scx_num::math::Affine::rotation(
            Point3::new(10.0, -20.0, 30.0),
            Vec3::new(1.0, 2.0, 3.0),
            0.7,
        ),
    ];
    for (i, a) in turns.iter().enumerate() {
        let a = a.as_ref().unwrap();
        let turned = with_cx(|cx| {
            let mut draft = body.edit();
            draft.transform(a, cx.doc).unwrap();
            draft.finish(cx.doc).unwrap().0
        });
        let wall = turned
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - 1.65).abs() < 1e-9))
            .unwrap()
            .id();
        let done = healed(&turned, &[wall], 8000.0 - round);
        assert_eq!(counts(&done.body), [7, 15, 10], "turn {i}");
    }
}

#[test]
fn a_window_under_its_plate_s_top_deleted_closes() {
    // PF1485 (rig ladder 011-part-shell #3): a window through a plate, its arch a cubic
    // reaching 31 whose control points reach 34, under the top's sagging arc (radius 46.25
    // through (15, 35) and (45, 35), down to 32.5). The arch is ruled, so its box is its
    // edges' (to 31); its control points' box reached the arc, which was named
    // (MeetsOtherFaces).
    let p = Point2::new;
    let window = vec![
        Segment::line(p(20.0, 22.0), p(40.0, 22.0)),
        Segment::cubic(p(40.0, 22.0), p(37.0, 34.0), p(23.0, 34.0), p(20.0, 22.0)),
    ];
    let r: f64 = 46.25;
    let plate = vec![
        Segment::line(p(0.0, 0.0), p(60.0, 0.0)),
        Segment::line(p(60.0, 0.0), p(60.0, 35.0)),
        Segment::line(p(60.0, 35.0), p(45.0, 35.0)),
        Segment::arc(
            p(30.0, 32.5 + r),
            p(45.0, 35.0),
            p(15.0, 35.0),
            Sense::Reversed,
        ),
        Segment::line(p(15.0, 35.0), p(0.0, 35.0)),
        Segment::line(p(0.0, 35.0), p(0.0, 0.0)),
    ];
    let body = extrude(plate, vec![window], 10.0).body;
    let gone = faces_in(&body, ext([20.0, 22.0, 0.0], [40.0, 34.0, 10.0]));
    assert_eq!(gone.len(), 2);
    let th = 2.0 * scx_num::fmath::asin(15.0 / r);
    let sag = 0.5 * r * r * (th - scx_num::fmath::sin(th));
    let done = healed(&body, &gone, (60.0 * 35.0 - sag) * 10.0);
    assert_eq!(counts(&done.body), [8, 18, 12]);
}

/// A plate of radius 20 (z from -10 to 0) carrying a ball of radius 8 (its upper part, centre
/// on the plate's top, cut flat at `top` when given, else whole to its pole), the corner
/// between them rounded by a fillet of radius 1: the fillet's circle is tangent to the plane
/// at x = sqrt(80) and to the ball at 8/9 of its centre (sqrt(80), 1). The body, the fillet's
/// face and the sharp body's volume (the plate and the ball's part over the plane, a cap of
/// height `h`: `pi (64 h - h^3 / 3)`).
fn ball_on_a_plate_rounded(top: Option<f64>) -> (Brep, Vec<FaceId>, f64) {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = 80f64.sqrt();
    let touch = p(c * 8.0 / 9.0, 8.0 / 9.0);
    let mut segs = vec![
        Segment::line(p(0.0, -10.0), p(20.0, -10.0)),
        Segment::line(p(20.0, -10.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(c, 0.0)),
        Segment::arc(p(c, 1.0), p(c, 0.0), touch, Sense::Reversed),
    ];
    let h = top.unwrap_or(8.0);
    let rim = p((64.0 - h * h).max(0.0).sqrt(), h);
    segs.push(Segment::arc(p(0.0, 0.0), touch, rim, Sense::Forward));
    if top.is_some() {
        segs.push(Segment::line(rim, p(0.0, h)));
    }
    segs.push(Segment::line(p(0.0, h), p(0.0, -10.0)));
    let body = turned(segs, 0.0);
    let round = tori(&body);
    let pi = std::f64::consts::PI;
    (
        body,
        round,
        pi * 400.0 * 10.0 + pi * (64.0 * h - h * h * h / 3.0),
    )
}

/// The ball on the plate healed by deleting its fillet, to the sharp body at the closed form.
fn ball_round_deleted(top: Option<f64>) {
    let (part, round, sharp) = ball_on_a_plate_rounded(top);
    assert_eq!(round.len(), 1, "{round:?}");
    healed(&part, &round, sharp);
}

/// PF645, a round between a ball and a plane (#23106's heal against a sphere neighbour, which
/// `clears` takes as a convex one), the ball cut flat at 7 so its face has no pole: the
/// fillet deleted gives the sharp ball on the plate at the closed form.
#[test]
fn a_round_between_a_flat_topped_ball_and_a_plane_deleted_gives_the_sharp_ball_on_the_plate() {
    ball_round_deleted(Some(7.0));
}

/// The same with the ball whole to its pole.
#[test]
fn a_round_between_a_ball_to_its_pole_and_a_plane_deleted_gives_the_sharp_ball_on_the_plate() {
    ball_round_deleted(None);
}

/// PF1744 (TG41), pin parity: a notch biting the fillet (a block over x >= 8.2, |y| <= h,
/// z from -3 to 0.5, its wall x = 8.2 cutting the round 0.4 high there) leaves the round's gap
/// with a hole loop and a broken rim, which the deletion does not heal: refused, typed,
/// `Unsupported(Delete(MixedLoops))` naming the round. The pin (303f928276) refuses it too, by
/// each of its three routes: `delete_fillet_chain` gives no removable round (`None`),
/// `remove_feature_with_crossing_patches` fails (status 1001) and `remove_extending_neighbours`
/// gives `None`; the same for a cylinder boss of radius 8 with a fillet 1. Healing it would go
/// beyond the pin (PF1744, tier X).
#[test]
fn a_notch_in_a_round_between_a_ball_and_a_plane_is_refused_as_mixed_loops() {
    let (part, _, _) = ball_on_a_plate_rounded(Some(7.0));
    for h in [0.3, 0.8] {
        let notch = block_at([8.2, -h, -3.0], [30.0, 2.0 * h, 3.5]);
        let body = combine(&part, &notch, BooleanOp::Subtract);
        let round = tori(&body);
        assert_eq!(round.len(), 1, "{h}");
        let e = delete(&body, &round).unwrap_err();
        let LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::MixedLoops { faces })) =
            e
        else {
            panic!("{h}: {e:?}");
        };
        assert_eq!(faces, round, "{h}");
    }
}

/// The pin's #33561 (`delete_fillet_chain_refuses_a_slot_end_between_parallel_walls_as_supports_that_never_meet`):
/// the round end of a slot, a 20 x 10 x 5 bar with a half cylinder of radius 5 on its end, is
/// a round of half a turn between two parallel walls. They never meet, so there is no sharp
/// edge to put back: refused (the pin: `TangentSurfacesDoNotMeet`), never built.
#[test]
fn a_slot_end_between_parallel_walls_is_refused() {
    let p = Point2::new;
    let slot = vec![
        Segment::line(p(0.0, -5.0), p(20.0, -5.0)),
        Segment::arc(p(20.0, 0.0), p(20.0, -5.0), p(20.0, 5.0), Sense::Forward),
        Segment::line(p(20.0, 5.0), p(0.0, 5.0)),
        Segment::line(p(0.0, 5.0), p(0.0, -5.0)),
    ];
    let m = extrude(slot, vec![], 5.0);
    let round = cylinder_faces(&m.body);
    assert_eq!(round.len(), 1, "{round:?}");
    let err = delete(&m.body, &round).unwrap_err();
    assert!(matches!(err, LocalError::Refused(_)), "{err:?}");
}

/// The pin's #33561 (`delete_fillet_chain_takes_a_tapered_slot_end_to_the_corner_solve`): a
/// tapered slot's round end, the walls `y = +-(5 - x tan(taper))` leaning in by 1, 2 and 3
/// degrees, the round's centre at x = 20 and its radius `(5 - 20 tan(taper)) cos(taper)`,
/// tangent to both. The walls meet at x = 5 / tan(taper), so the round's deletion is not the
/// parallel walls' refusal: it builds the bar run on to that sharp edge (a triangle 10 wide
/// and 5 / tan(taper) long, 5 high), or refuses (the pin stops in its corner solve for all
/// three), never a defect.
#[test]
fn a_tapered_slot_end_closes_at_its_walls_meeting_or_is_refused() {
    let p = Point2::new;
    for taper in [1.0_f64, 2.0, 3.0] {
        let (w, cx) = (5.0, 20.0);
        let a = taper.to_radians();
        let t = scx_num::fmath::tan(a);
        let r = (w - t * cx) * scx_num::fmath::cos(a);
        let (nx, ny) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
        let (up, down) = (p(cx + r * nx, r * ny), p(cx + r * nx, -r * ny));
        let slot = vec![
            Segment::line(p(0.0, -w), down),
            Segment::arc(p(cx, 0.0), down, up, Sense::Forward),
            Segment::line(up, p(0.0, w)),
            Segment::line(p(0.0, w), p(0.0, -w)),
        ];
        let m = extrude(slot, vec![], 5.0);
        let round = cylinder_faces(&m.body);
        assert_eq!(round.len(), 1, "taper {taper}: {round:?}");
        match delete(&m.body, &round) {
            Ok(done) => {
                assert_eq!(class(&done.body), Class::Solid, "taper {taper}");
                close(vol(&done.body), 0.5 * 2.0 * w * (w / t) * 5.0);
            }
            Err(e) => assert!(matches!(e, LocalError::Refused(_)), "taper {taper}: {e:?}"),
        }
    }
}

/// Row PF5621 (t2, 1218zzB0, the mixed-direction control): [`ball_exit_bore_deleted`] with one
/// to four [`seam_turned_block`] pockets, 2 by 2 by 4, cut 3 into the window's floor at z 25,
/// the carrier the bore opens in: from x 52 (some 6 from the bore's wall) and from x 120, as
/// built and turned. The pockets' walls are as near the bore as the plate's (two edges
/// away), so they meet the plate's walls in one layer; from two pockets on they outnumber
/// them, and a count of faces held the reach in the seam's frame and refused
/// `PatchIntersectsFace` on the plate's face. Weighed by their extent across the bore's axis
/// the plate's walls keep the frame: every count adds the plug, 1193.181431524131.
#[test]
fn a_bore_into_a_ball_deleted_closes_beside_turned_pockets_in_its_floor() {
    let turns = pf5621_turns();
    for x0 in [52.0, 120.0] {
        for k in 1..=4_u8 {
            let pockets: Vec<Brep> = (0..k)
                .map(|i| seam_turned_block([x0 + 10.0 * f64::from(i), 39.0, 22.0], [2.0, 2.0, 4.0]))
                .collect();
            for turn in [None, Some(&turns[0]), Some(&turns[1])] {
                let (body, walls) = ball_exit_bore(turn, &pockets);
                healed_by_plug(&body, &walls);
            }
        }
    }
}

/// Row PF5621 (t2, 1218zzBB, the depth regression): [`ball_exit_bore_deleted`] with two
/// [`seam_turned_block`] pockets 2 by 2 from x 120 and 130, from the floor at z 25 down `d` (the
/// tool `d + 1` from `25 - d`), then two pockets 2 by 2 by 4 along the plate from x 80 and 90,
/// cut 3 into the floor; as built and turned, at `d` 3 and 84 (1 above the plate's bottom at
/// -60). The aligned pockets keep the plate's directions the most faces of the nearest layer
/// (14 to 8), but at `d` 84 the turned pockets' walls are 85 deep: weighed by their 3D size
/// they outweighed the plate (672.19 to 654.46), held the reach in the seam's frame and refused
/// `PatchIntersectsFace` on the plate's face even as built. A turn about the bore's axis
/// loosens a face's box only by its extent across the axis, which depth does not change:
/// weighed so, the plate keeps the frame (464 to 16) and every case adds the plug,
/// 1193.181431524131.
#[test]
fn a_bore_into_a_ball_deleted_closes_beside_deep_turned_pockets() {
    let turns = pf5621_turns();
    for d in [3.0, 84.0] {
        let mut pockets: Vec<Brep> = [120.0, 130.0]
            .iter()
            .map(|&x| seam_turned_block([x, 39.0, 25.0 - d], [2.0, 2.0, d + 1.0]))
            .collect();
        pockets.extend(
            [80.0, 90.0]
                .iter()
                .map(|&x| block_at([x, 39.0, 22.0], [2.0, 2.0, 4.0])),
        );
        for turn in [None, Some(&turns[0]), Some(&turns[1])] {
            let (body, walls) = ball_exit_bore(turn, &pockets);
            healed_by_plug(&body, &walls);
        }
    }
}

/// Row PF5621 (t2, 1218zzBB): [`ball_exit_bore_deleted`] with three [`seam_turned_block`]
/// pockets 2 by 2 from x 120, 130 and 140, 84 deep from the floor at z 25 (the tool 85 from
/// z -59), and no pocket along the plate; as built and turned. Their 12 walls in the nearest
/// layer outnumber the plate's 8, so a count of faces held the reach in the seam's frame and
/// refused; weighed by their extent across the bore's axis (2 each) the plate keeps the frame
/// and every case adds the plug, 1193.181431524131.
#[test]
fn a_bore_into_a_ball_deleted_closes_beside_three_deep_turned_pockets() {
    let turns = pf5621_turns();
    let pockets: Vec<Brep> = [120.0, 130.0, 140.0]
        .iter()
        .map(|&x| seam_turned_block([x, 39.0, -59.0], [2.0, 2.0, 85.0]))
        .collect();
    for turn in [None, Some(&turns[0]), Some(&turns[1])] {
        let (body, walls) = ball_exit_bore(turn, &pockets);
        healed_by_plug(&body, &walls);
    }
}

/// Row PF5621 (t2, 1218zzB0, the real interference control): a 10 cube with a cylinder boss
/// of radius 2 and height 3 on its top, its seam turned 0.6131 rad from the cube's faces, as
/// built and turned. Its wall and top deleted, the cube's top closes over the boss's foot:
/// the cube back, 1000 (the boss's `12 pi` taken off). A cavity ball of radius 0.5 about
/// (5.5, 5, 10), inside the boss and crossing the top's plane, is crossed by that closure:
/// refused by name, `PatchIntersectsFace` on the cavity, in every frame. The frame the reach
/// is held in (the cube's, from its walls) never lets a real crossing through.
#[test]
fn a_turned_boss_deleted_over_a_cavity_refuses_it_by_name() {
    let turns = pf5621_turns();
    let t = 0.6131_f64;
    let f = Frame::new(
        Point3::new(5.0, 5.0, 10.0),
        Vec3::Z,
        Vec3::new(scx_num::fmath::cos(t), scx_num::fmath::sin(t), 0.0),
    )
    .unwrap();
    let boss = scx_make::cylinder(&f, mm(2.0), mm(3.0), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let bossed = combine(&block_at([0.0; 3], [10.0; 3]), &boss, BooleanOp::Union);
    let poles = Frame::new(Point3::new(5.5, 5.0, 10.0), Vec3::X, Vec3::Z).unwrap();
    let ball = scx_make::sphere(&poles, mm(0.5), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body;
    let hollow = combine(&bossed, &ball, BooleanOp::Subtract);
    for (i, turn) in [None, Some(&turns[0]), Some(&turns[1])]
        .into_iter()
        .enumerate()
    {
        let moved = |b: &Brep| {
            turn.map_or_else(
                || b.clone(),
                |a| {
                    with_cx(|cx| {
                        let mut d = b.edit();
                        d.transform(a, cx.doc).unwrap();
                        d.finish(cx.doc).unwrap().0
                    })
                },
            )
        };
        // the boss's wall and its top (the one plane bounded by one edge)
        let gone = |b: &Brep| -> Vec<FaceId> {
            b.faces()
                .filter(|f| match f.surface() {
                    Surface::Cylinder(c) => (c.radius().mm() - 2.0).abs() < 1e-9,
                    Surface::Plane(_) => f.uses().count() == 1,
                    _ => false,
                })
                .map(scx_brep::Face::id)
                .collect()
        };
        let body = moved(&bossed);
        let faces = gone(&body);
        assert_eq!(faces.len(), 2, "turn {i}");
        let done = healed(&body, &faces, 1000.0);
        assert_eq!(counts(&done.body), [6, 12, 8], "turn {i}");
        let body = moved(&hollow);
        let faces = gone(&body);
        assert_eq!(faces.len(), 2, "turn {i}");
        let cavity = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        assert_eq!(
            refusal(&body, &faces),
            DeleteRefusal::PatchIntersectsFace { face: cavity },
            "turn {i}"
        );
    }
}

/// The top and bottom arcs must run through the former chord ends.
/// Reprojecting only the extension can round its axial coordinate
/// differently from the retained use when the bar is far from zero.
#[test]
fn a_deleted_flat_leaves_no_extra_vertex_on_the_turned_bars_rim() {
    use scx_num::math::Affine;
    let mut pc = PlainCx::new();
    let doc = doc();
    let cx = &mut pc.cx(&doc);
    let z = Affine::rotation(Point3::ORIGIN, Vec3::Y, 0.04)
        .unwrap()
        .apply_vec(Vec3::Z);
    let frame = Frame::new(Point3::new(-1., 1., 0.) - z * 8.5, z, Vec3::X).unwrap();
    let bar = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let stock = block_at([-11.5, -11.5, -11.], [23., 23., 22.]);
    let b = combine(&stock, &bar, BooleanOp::Intersect);
    let cut = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().x.abs() > 0.99))
        .unwrap()
        .id();
    let mut history = None;
    let mut volumes = Vec::new();
    for (scale, angle, d) in [
        (1., 0., 0.),
        (1., 0., 630_000.),
        (1., 0., 1_000_000.),
        (0.25, 0.23, 630_000.),
        (0.25, -0.47, 1_000_000.),
    ] {
        let mut draft = b.edit();
        draft
            .transform(
                &Affine::rotation(Point3::ORIGIN, Vec3::Y, -0.184).unwrap(),
                &doc,
            )
            .unwrap();
        draft
            .transform(
                &Affine::uniform_scaling(Point3::ORIGIN, scale).unwrap(),
                &doc,
            )
            .unwrap();
        draft
            .transform(
                &Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), angle).unwrap(),
                &doc,
            )
            .unwrap();
        draft
            .transform(&Affine::translation(Vec3::new(d, -0.35 * d, 1.1 * d)), &doc)
            .unwrap();
        let source = draft.finish(&doc).unwrap().0;
        assert_eq!(counts(&source), [6, 12, 8]);
        let result = delete(&source, &[cut]).unwrap();
        assert_eq!(counts(&result.body), [4, 6, 4], "shift {d}");
        assert!(result.changes.faces.kept(cut).is_empty());
        assert_eq!(class(&result.body), Class::Solid);
        let map = (
            source
                .faces()
                .map(|f| result.changes.faces.kept(f.id()))
                .collect::<Vec<_>>(),
            source
                .edges()
                .map(|e| result.changes.edges.kept(e.id()))
                .collect::<Vec<_>>(),
            source
                .vertices()
                .map(|v| result.changes.vertices.kept(v.id()))
                .collect::<Vec<_>>(),
        );
        assert_eq!(&map, history.get_or_insert_with(|| map.clone()));
        volumes.push(vol(&result.body) / (scale * scale * scale));
    }
    for v in volumes.iter().skip(1) {
        close(*v, volumes[0]);
    }
}

/// Only the lower end is cut. The surviving junction of the two
/// spokes is not a seam and must disappear with the last chord.
#[test]
fn a_one_chord_flat_releases_both_arcs_of_the_same_rim() {
    let mut pc = PlainCx::new();
    let doc = doc();
    let cx = &mut pc.cx(&doc);
    let axis = Vec3::new(0.04, 0., (1. - 0.04_f64 * 0.04).sqrt());
    let frame = Frame::new(Point3::new(-1., 1., 0.) - axis * 8.5, axis, Vec3::X).unwrap();
    let post = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let clip = |x| {
        let stock = block_at([x, -11.5, -11.], [26., 23., 22.]);
        combine(&stock, &post, BooleanOp::Intersect)
    };
    let base = clip(-14.);
    let blank = clip(-12.);
    assert_eq!(counts(&blank), [5, 9, 6]);
    let cut = blank
        .faces()
        .find(|g| matches!(g.surface(), Surface::Plane(t) if t.frame().z().as_vec().x.abs()>0.99))
        .unwrap()
        .id();
    let done = delete(&blank, &[cut]).unwrap();
    assert_eq!(counts(&done.body), counts(&base));
    assert_eq!(counts(&base), [4, 6, 4]);
    assert!(done.changes.faces.kept(cut).is_empty());
    assert_eq!(done.changes.edges.merged.len(), 1);
    assert_eq!(class(&done.body), Class::Solid);
    close(vol(&done.body), vol(&base));
}

/// A cut tangent at the top rim leaves an actual junction, not a seam.
/// Removing the other flat should restore the full rim up to the point
/// of tangency, with no extra vertex at the end of the deleted chord.
#[test]
fn closing_a_rim_at_a_tangent_cut_does_not_keep_the_old_chord_end() {
    let mut pc = PlainCx::new();
    let doc = doc();
    let cx = &mut pc.cx(&doc);
    let axis = Vec3::new(0.04, 0., (1. - 0.04_f64 * 0.04).sqrt());
    let frame = Frame::new(Point3::new(-1., 1., 0.) - axis * 8.5, axis, Vec3::X).unwrap();
    let post = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let x = -1. + 8.5 * axis.x - 11. * axis.z;
    let clip = |y| {
        let stock = block_at([x, -11.5, -11.], [26., 11.5 + y, 22.]);
        combine(&stock, &post, BooleanOp::Intersect)
    };
    let reference = clip(13.);
    assert_eq!(counts(&reference), [4, 5, 3]);
    for y in [11.5, 11.625] {
        let b = clip(y);
        assert_eq!(counts(&b), [6, 11, 7]);
        let cut = b.faces().find(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().y.abs() > 0.99)
        }).unwrap().id();
        let done = delete(&b, &[cut]).unwrap();
        assert!(done.changes.faces.kept(cut).is_empty());
        assert_eq!(counts(&done.body), counts(&reference));
        assert_eq!(class(&done.body), Class::Solid);
        close(vol(&done.body), vol(&reference));
    }
}

#[test]
fn a_flat_at_the_small_end_of_a_taper_heals_both_rims() {
    let frame = Frame::new(Point3::new(0., 0., -8.5), Vec3::Z, Vec3::X).unwrap();
    let taper = with_cx(|cx| scx_make::cone(&frame, [mm(11.), mm(10.)], mm(17.), cx))
        .unwrap()
        .body;
    let clip = |x: f64| {
        combine(
            &taper,
            &block_at([x, -15., -15.], [15. - x, 24.5, 30.]),
            BooleanOp::Intersect,
        )
    };
    let reference = clip(-15.);
    let pick = |b: &Brep, n: Vec3| {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs() > 0.99))
            .unwrap()
            .id()
    };
    for (x, k) in [
        (-9.99, 1.),
        (-10., 1.),
        (-10.01, 1.),
        (-10., 0.25),
        (-10., 4.),
    ] {
        let mut draft = clip(x).edit();
        let scale = scx_num::math::Affine::uniform_scaling(Point3::ORIGIN, k).unwrap();
        draft.transform(&scale, &doc()).unwrap();
        let stock = draft.finish(&doc()).unwrap().0;
        let cap = stock
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().z.abs() > 0.99 && p.frame().origin().z > 0.)
            })
            .unwrap()
            .id();
        let cut = pick(&stock, Vec3::X);
        let first = healed(&stock, &[cut], vol(&reference) * scx_num::fmath::powi(k, 3));
        let kept = first.changes.faces.kept(cap);
        assert_eq!(kept.len(), 1);
        assert_eq!(
            first.body.face(kept[0]).unwrap().surface(),
            stock.face(cap).unwrap().surface()
        );
        assert_eq!(counts(&first.body), counts(&reference));
        assert!(first.changes.faces.kept(cut).is_empty());
        let other = pick(&first.body, Vec3::Y);
        let whole = healed(
            &first.body,
            &[other],
            vol(&taper) * scx_num::fmath::powi(k, 3),
        );
        assert_eq!(counts(&whole.body), [3, 3, 2]);
        let solid = &whole.body;
        let seam = solid
            .edges()
            .find(|e| {
                let mut fins = e.fins();
                matches!((fins.next(),fins.next()),(Some(a),Some(b)) if a.face==b.face)
            })
            .unwrap();
        assert_ne!(seam.start().id(), seam.end().id());
        assert!(
            solid
                .edges()
                .filter(|e| e.id() != seam.id())
                .all(|e| e.start().id() == e.end().id())
        );
    }
}

#[test]
fn a_distant_flat_stays_clear_of_a_rotated_spherical_cap() {
    let ball = with_cx(|cx| scx_make::sphere(&Frame::WORLD, mm(11.), cx))
        .unwrap()
        .body;
    let first = combine(
        &ball,
        &block_at([-15., -15., -15.], [30., 24.5, 30.]),
        BooleanOp::Intersect,
    );
    let tool = block_at([-9.75, -15., -15.], [24.75, 30., 30.]);
    for a in [0., -0.47, 0.23] {
        let m = scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), a).unwrap();
        let turn = |b: &Brep| {
            let mut draft = b.edit();
            draft.transform(&m, &doc()).unwrap();
            draft.finish(&doc()).unwrap().0
        };
        let expected = turn(&first);
        // Cut in the placed frame, as when the second flat is moved.
        let part = combine(&expected, &turn(&tool), BooleanOp::Intersect);
        let pick = |n: Vec3| {
            part.faces().find(|f|matches!(f.surface(),Surface::Plane(t) if t.frame().z().as_vec().dot(m.apply_vec(n)).abs()>0.99)).unwrap().id()
        };
        let id = pick(Vec3::X);
        let other = pick(Vec3::Y);
        let made = healed(&part, &[id], vol(&expected));
        assert_eq!(counts(&made.body), counts(&expected));
        assert!(made.changes.faces.kept(id).is_empty());
        let retained = made.changes.faces.kept(other);
        assert_eq!(retained.len(), 1);
        assert_eq!(
            made.body.face(retained[0]).unwrap().surface(),
            part.face(other).unwrap().surface()
        );
    }
}

#[test]
fn a_near_tangent_flat_does_not_become_the_seam_of_a_healed_cone() {
    let frame = Frame::new(Point3::new(0., 0., -8.5), Vec3::Z, Vec3::X).unwrap();
    let outer = block_at([-20.; 3], [40.; 3]);
    for radii in [[11., 10.], [10., 11.]] {
        let cone = with_cx(|cx| scx_make::cone(&frame, radii.map(mm), mm(17.), cx))
            .unwrap()
            .body;
        let want = vol(&outer) - vol(&cone);
        // One side of tangency extends a shared circular spoke; on the
        // other side the cut leaves a short trim at the measured tip.
        for delta in [-0.000005, 0., 0.000005, 0.01] {
            let clip = block_at([-10. + delta, -9.6, -15.], [30. - delta, 19.1, 30.]);
            let pocket = combine(&cone, &clip, BooleanOp::Intersect);
            let cuts: Vec<_> = pocket.faces()
                .filter(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs()<0.01))
                .map(scx_brep::Face::id).collect();
            assert_eq!(cuts.len(), 3);
            if radii[0] > radii[1] {
                let restored = healed(&pocket, &cuts, vol(&cone)).body;
                let top = restored.faces()
                    .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z>0.99))
                    .unwrap().id();
                let extended = with_cx(|cx| {
                    scx_local::move_faces(
                        &restored,
                        &[top],
                        scx_local::Motion::Offset(mm(0.125)),
                        cx,
                    )
                })
                .unwrap()
                .body;
                assert_eq!(class(&extended), Class::Solid);
                let h = 17.125;
                let r = 11. - h / 17.;
                close(
                    vol(&extended),
                    std::f64::consts::PI * h * (121. + 11. * r + r * r) / 3.,
                );
            }
            // In a rotated chart both rims can need fresh pcurves at once.
            let rotation =
                scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.36)
                    .unwrap();
            let mut placed = pocket.edit();
            placed.transform(&rotation, &doc()).unwrap();
            let placed = placed.finish(&doc()).unwrap().0;
            let rotated = healed(&placed, &cuts, vol(&cone)).body;
            assert_eq!(
                (
                    rotated.faces().len(),
                    rotated.edges().len(),
                    rotated.vertices().len()
                ),
                (3, 3, 2)
            );
            let stock = combine(&outer, &pocket, BooleanOp::Subtract);
            let mut flats = faces_in(
                &stock,
                Extent3d::hull([Point3::new(-15., -15., -15.), Point3::new(15., 15., 15.)])
                    .unwrap(),
            );
            flats.retain(|&f| matches!(stock.face(f).unwrap().surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs()<0.01));
            assert_eq!(flats.len(), 3);
            for _ in 0..2 {
                let done = healed(&stock, &flats, want);
                for &f in &flats {
                    assert!(done.changes.faces.kept(f).is_empty());
                }
                let wall = done
                    .body
                    .faces()
                    .find(|f| matches!(f.surface(), Surface::Cone(_)))
                    .unwrap();
                assert_eq!(
                    wall.uses()
                        .filter(|u| u.edge().fins().all(|f| f.face == wall.id()))
                        .count(),
                    2
                );
                flats.reverse();
            }
        }
    }
}

/// A 40 x 30 x 5 plate with a pin (r 5, 10 high, on the origin) whose top edge is chamfered by 1,
/// its top at z 15: the chamfer's apex is at z 19.
fn chamfered_pin() -> Brep {
    let p = [
        (0.0, 4.0),
        (5.0, 4.0),
        (5.0, 14.0),
        (4.0, 15.0),
        (0.0, 15.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let plate = block_at([-20.0, -15.0, 0.0], [40.0, 30.0, 5.0]);
    combine(&plate, &turned(segs, 0.0), BooleanOp::Union)
}

/// The pin's top alone.
fn pin_top(b: &Brep) -> Vec<FaceId> {
    let top = faces_in(b, ext([-4.0, -4.0, 15.0], [4.0, 4.0, 15.0]));
    assert_eq!(top.len(), 1);
    top
}

/// The cone the tip adds over the chamfered pin's top: radius 4, 4 high.
const TIP: f64 = 64.0 * std::f64::consts::PI / 3.0;

/// `part` with a wall on its plate, 15 to 20 along x from `foot` up to `top`, and a slab from the
/// wall over to `slab[0]`, from `slab[1]` up to `top`: an overhang of the part's own.
fn under_a_slab(part: &Brep, slab: [f64; 2], foot: f64, top: f64) -> Brep {
    let wall = block_at([15.0, -15.0, foot], [5.0, 30.0, top - foot]);
    let over = block_at(
        [slab[0], -15.0, slab[1]],
        [20.0 - slab[0], 30.0, top - slab[1]],
    );
    let walled = combine(part, &wall, BooleanOp::Union);
    combine(&walled, &over, BooleanOp::Union)
}

/// `b` moved by `turn`; its faces keep their ids.
fn turned_in_space(b: &Brep, turn: Option<scx_num::math::Affine>) -> Brep {
    turn.map_or_else(
        || b.clone(),
        |t| {
            with_cx(|cx| {
                let mut draft = b.edit();
                draft.transform(&t, cx.doc).unwrap();
                draft.finish(cx.doc).unwrap().0
            })
        },
    )
}

/// Row PF8107: the box of a tip run on to its apex is held in the frame the check of the part's
/// other faces reads. A chamfered pin's top deleted under a roof or beside a slab of the part's
/// own that the tip would run into is refused, and under a roof over the apex it is built, as
/// built and turned in space.
#[test]
fn a_tip_is_not_run_into_the_part_however_the_part_is_turned() {
    let pin = chamfered_pin();
    let mut wrong = Vec::new();
    for (roof, clear) in [
        ([-20.0, 18.0], false),
        ([-20.0, 16.0], false),
        ([-20.0, 18.97], false),
        ([-20.0, 19.03], true),
        ([1.0, 16.0], false),
        ([2.99, 16.0], false),
    ] {
        let b = under_a_slab(&pin, roof, 5.0, 21.0);
        let top = pin_top(&b);
        for turn in [None].into_iter().chain(pf5621_turns().map(Some)) {
            let b = turned_in_space(&b, turn);
            let added = delete(&b, &top).map(|d| vol(&d.body) - vol(&b));
            let ok = match &added {
                Ok(v) => clear && (v - TIP).abs() < 1e-6,
                Err(_) => !clear,
            };
            if !ok {
                wrong.push((roof, turn.is_some(), added));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same for a ball's flat run on over its pole: the ball of radius 5 on a stem, cut flat 3 over
/// its centre, under a roof a tenth into its top or a tenth clear of it.
#[test]
fn a_ball_s_flat_is_not_run_into_a_roof_however_the_part_is_turned() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, -11.0), p(3.0, -11.0)),
        Segment::line(p(3.0, -11.0), p(3.0, -4.0)),
        Segment::arc(p(0.0, 0.0), p(3.0, -4.0), p(4.0, 3.0), Sense::Forward),
        Segment::line(p(4.0, 3.0), p(0.0, 3.0)),
        Segment::line(p(0.0, 3.0), p(0.0, -11.0)),
    ];
    let plate = block_at([-20.0, -15.0, -12.0], [40.0, 30.0, 4.0]);
    let ball = combine(&plate, &turned(segs, 0.0), BooleanOp::Union);
    let cap = 52.0 * std::f64::consts::PI / 3.0;
    let mut wrong = Vec::new();
    for (roof, clear) in [(4.9, false), (5.1, true)] {
        let b = under_a_slab(&ball, [-20.0, roof], -8.0, 8.0);
        let flat = faces_in(&b, ext([-4.0, -4.0, 3.0], [4.0, 4.0, 3.0]));
        assert_eq!(flat.len(), 1);
        for turn in [None].into_iter().chain(pf5621_turns().map(Some)) {
            let b = turned_in_space(&b, turn);
            let added = delete(&b, &flat).map(|d| vol(&d.body) - vol(&b));
            let ok = match &added {
                Ok(v) => clear && (v - cap).abs() < 1e-6,
                Err(_) => !clear,
            };
            if !ok {
                wrong.push((roof, turn.is_some(), added));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row PF8107's wrong body: a pin of radius 10 chamfered to a top of radius 2 at z 15, its apex at
/// 17, under a roof of the part's own at 16. Its top deleted must be refused wherever the part
/// stands: in these five places (point on the axis, axis, angle), 5 of 375 in 6,000 tried, the tip
/// was built whole, `8 pi / 3`, half its height in the roof.
#[test]
fn a_wide_pin_s_tip_is_not_built_into_a_roof_wherever_the_part_stands() {
    let p = [
        (0.0, 4.0),
        (10.0, 4.0),
        (10.0, 7.0),
        (2.0, 15.0),
        (0.0, 15.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let plate = block_at([-20.0, -15.0, 0.0], [40.0, 30.0, 5.0]);
    let pin = combine(&plate, &turned(segs, 0.0), BooleanOp::Union);
    let b = under_a_slab(&pin, [-20.0, 16.0], 5.0, 21.0);
    let top = faces_in(&b, ext([-2.0, -2.0, 15.0], [2.0, 2.0, 15.0]));
    assert_eq!(top.len(), 1);
    assert!(delete(&b, &top).is_err());
    for (at, axis, angle) in [
        (
            [
                0.787_631_888_804_185_6,
                -42.838_816_426_272_72,
                -16.463_000_009_802_712,
            ],
            [
                -0.389_026_288_265_079_35,
                -0.012_309_231_542_481_536,
                -0.244_641_710_159_811_18,
            ],
            5.989_807_265_732_58,
        ),
        (
            [
                -31.766_478_546_447_598,
                -16.509_282_759_429_645,
                -28.482_775_874_509_35,
            ],
            [
                0.350_257_467_037_367_7,
                0.365_879_924_430_227_54,
                0.060_770_620_425_737_33,
            ],
            0.219_786_564_780_676_04,
        ),
        (
            [
                -31.942_278_442_744_776,
                21.890_017_720_050_846,
                -6.605_138_637_418_420_4,
            ],
            [
                0.388_511_865_785_634,
                -0.157_978_881_588_272_1,
                -0.191_492_546_611_549_69,
            ],
            5.981_316_130_740_493,
        ),
        (
            [
                -5.092_543_952_096_284_5,
                23.743_718_750_824_37,
                6.036_151_040_109_091,
            ],
            [
                0.494_535_487_670_059_17,
                0.173_992_462_693_571_05,
                0.020_262_328_426_712_717,
            ],
            5.226_947_732_985_66,
        ),
        (
            [
                9.820_064_332_955_202,
                -3.514_521_572_643_394_3,
                7.580_169_472_888_643_5,
            ],
            [
                -0.124_386_008_430_909_86,
                -0.155_571_510_563_999_65,
                -0.124_531_817_867_329_14,
            ],
            1.823_296_768_992_906_3,
        ),
    ] {
        let axis = Vec3::new(axis[0], axis[1], axis[2]);
        let turn = scx_num::math::Affine::rotation(at.into(), axis, angle).unwrap();
        let b = turned_in_space(&b, Some(turn));
        let added = delete(&b, &top).map(|d| vol(&d.body) - vol(&b));
        assert!(added.is_err(), "{at:?}: {added:?}");
    }
}

#[test]
fn adjoining_flats_rejoin_a_taper_even_where_one_cap_has_several_missing_arcs() {
    let frame = Frame::new(Point3::new(0., 0., -8.5), Vec3::Z, Vec3::X).unwrap();
    let outer = block_at([-20.; 3], [40.; 3]);
    for radii in [[15., 5.], [5., 15.]] {
        let cone = with_cx(|cx| scx_make::cone(&frame, radii.map(mm), mm(17.), cx))
            .unwrap()
            .body;
        for (delta, low) in [(-0.000005, -20.), (0., -20.), (0.01, -4.8)] {
            let clip = block_at([-5. + delta, low, -15.], [25. - delta, 4.75 - low, 30.]);
            let cut = combine(&cone, &clip, BooleanOp::Intersect);
            let pocket = combine(&outer, &cut, BooleanOp::Subtract);
            for (body, want, n) in [
                (&cut, vol(&cone), 3),
                (&pocket, vol(&outer) - vol(&cone), 9),
            ] {
                let flats: Vec<_> = body
                    .faces()
                    .filter(|f| {
                        matches!(f.surface(),Surface::Plane(p)
                      if p.frame().z().as_vec().z.abs() < 0.01 &&
                     (p.frame().origin()-Point3::ORIGIN).dot(p.frame().z().as_vec()).abs() < 16.)
                    })
                    .map(scx_brep::Face::id)
                    .collect();
                assert_eq!(flats.len(), if low < -10. { 2 } else { 3 });
                let done = healed(body, &flats, want);
                assert_eq!(done.body.faces().len(), n);
                let wall = done
                    .body
                    .faces()
                    .find(|f| matches!(f.surface(), Surface::Cone(_)))
                    .unwrap();
                for f in body.faces() {
                    let kept = done.changes.faces.kept(f.id());
                    if flats.contains(&f.id()) {
                        assert!(kept.is_empty());
                    } else if matches!(f.surface(), Surface::Cone(_)) {
                        assert_eq!(kept, [wall.id()]);
                    } else {
                        assert_eq!(kept, [f.id()]);
                    }
                }
                assert_eq!(wall.uses().count(), 4);
            }
        }
    }
}

/// A taper of 17 cut by flats at `x = -d0` and `y = d1` (and `y = -d2`), whole or as a pocket,
/// every flat deleted at once in each pick order: the taper's own volume in closed form, both
/// caps, one wall, and the caps free to move. Main refused every one of these.
#[test]
fn adjoining_flats_leave_a_taper_whose_caps_still_move() {
    let frustum = |a: f64, b: f64, h: f64| std::f64::consts::PI * h * (a * a + a * b + b * b) / 3.0;
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let block = block_at([-20.0, -20.0, -5.0], [40.0, 40.0, 27.0]);
    for (a, b) in [(15.0, 5.0), (5.0, 15.0), (15.0, 13.0)] {
        let s = f64::min(a, b);
        for far in [
            // The corner of the two flats is inside both rims: one gap edge on each cap.
            vec![0.5 * s, 0.4 * s],
            // Inside the large rim alone, unless the taper is slight.
            vec![0.9 * s, 0.8 * s],
            // One flat, then both, through the axis: they cut the wall in rulings.
            vec![0.0, 0.8 * s],
            vec![0.0, 0.0],
            vec![0.5 * s, 0.4 * s, 0.45 * s],
        ] {
            let cone = with_cx(|cx| scx_make::cone(&frame, [a, b].map(mm), mm(17.0), cx))
                .unwrap()
                .body;
            let low = far.get(2).map_or(-20.0, |d| -d);
            let clip = block_at([-far[0], low, -1.0], [40.0, far[1] - low, 20.0]);
            let cut = combine(&cone, &clip, BooleanOp::Intersect);
            for hole in [false, true] {
                let body = if hole {
                    combine(&block, &cut, BooleanOp::Subtract)
                } else {
                    cut.clone()
                };
                let truth = |v: f64| if hole { 40.0 * 40.0 * 27.0 - v } else { v };
                let mut flats: Vec<FaceId> = body
                    .faces()
                    .filter(|f| {
                        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5
                            && (p.frame().origin() - Point3::ORIGIN)
                                .dot(p.frame().z().as_vec())
                                .abs()
                                < 16.0)
                    })
                    .map(scx_brep::Face::id)
                    .collect();
                assert_eq!(flats.len(), far.len(), "{a} {b} {far:?} {hole}");
                for _ in 0..2 {
                    let done = healed(&body, &flats, truth(frustum(a, b, 17.0))).body;
                    assert_eq!(done.faces().len(), if hole { 9 } else { 3 });
                    let cap = done
                        .faces()
                        .find(|f| {
                            matches!(f.surface(), Surface::Plane(_))
                                && f.uses().all(|u| {
                                    let p = u.start().point();
                                    (p.z - 17.0).abs() < 1e-6
                                        && scx_num::fmath::hypot(p.x, p.y) < 15.5
                                })
                        })
                        .unwrap()
                        .id();
                    // Down half the depth.
                    let by = scx_local::Motion::Translate(Vec3::Z * -8.5);
                    let moved = with_cx(|cx| scx_local::move_faces(&done, &[cap], by, cx))
                        .unwrap()
                        .body;
                    close(vol(&moved), truth(frustum(a, 0.5 * (a + b), 8.5)));
                    assert_eq!(class(&moved), Class::Solid);
                    flats.reverse();
                }
            }
        }
    }
}

/// Two flats meeting on a taper about an empty box or a loose one: the heal fills outside the
/// flats alone, so neither is in its way. Two flats that cut a notch, meeting inside the taper,
/// close the same way.
#[test]
fn adjoining_flats_heal_past_a_void_and_out_of_a_notch() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let whole = std::f64::consts::PI * 17.0 * (225.0 + 75.0 + 25.0) / 3.0;
    let cone = with_cx(|cx| scx_make::cone(&frame, [15.0, 5.0].map(mm), mm(17.0), cx))
        .unwrap()
        .body;
    let small = block_at([-0.5, -0.5, 8.0], [1.0; 3]);
    let block = block_at([-20.0, -20.0, -5.0], [40.0, 40.0, 27.0]);
    for [x, y] in [[2.5, 2.0], [4.5, 4.0]] {
        let clip = block_at([-x, -20.0, -1.0], [40.0, 20.0 + y, 20.0]);
        let cut = combine(&cone, &clip, BooleanOp::Intersect);
        let notch = block_at([-40.0, y, -1.0], [40.0 - x, 40.0, 20.0]);
        let notched = combine(&cone, &notch, BooleanOp::Subtract);
        let pocket = combine(&block, &cut, BooleanOp::Subtract);
        for (body, want, n) in [
            (combine(&cut, &small, BooleanOp::Subtract), whole - 1.0, 9),
            (
                combine(&pocket, &small, BooleanOp::Union),
                40.0 * 40.0 * 27.0 - whole + 1.0,
                15,
            ),
            (notched, whole, 3),
        ] {
            let mut flats: Vec<FaceId> = body
                .faces()
                .filter(|f| {
                    f.uses().any(|u| {
                        let p = u.start().point();
                        (p.x + x).abs() < 1e-6 && (p.y - y).abs() < 1e-6
                    }) && matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5)
                })
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(flats.len(), 2, "{x} {n}");
            for _ in 0..2 {
                let done = healed(&body, &flats, want);
                assert_eq!(done.body.faces().len(), n);
                flats.reverse();
            }
        }
    }
}

/// Flats 60 degrees apart, a clipped corner or a notch, on a taper sunk in a block that is turned
/// in space: the block's walls are beside the taper, whatever a box over its rims says.
#[test]
fn flats_on_a_sunk_taper_heal_in_a_turned_block() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let whole = std::f64::consts::PI * 17.0 * (225.0 + 75.0 + 25.0) / 3.0;
    let cone = with_cx(|cx| scx_make::cone(&frame, [15.0, 5.0].map(mm), mm(17.0), cx))
        .unwrap()
        .body;
    let block = block_at([-20.0, -20.0, -5.0], [40.0, 40.0, 27.0]);
    // What is beyond a flat 4 off the axis, square to `n`.
    let beyond = |n: Vec3| {
        let t = Vec3::Z.cross(n);
        let f = Frame::new(Point3::ORIGIN + n * 4.0 - t * 40.0 - Vec3::Z, Vec3::Z, n).unwrap();
        with_cx(|cx| scx_make::block(&f, [40.0, 80.0, 20.0].map(mm), cx))
            .unwrap()
            .body
    };
    let normals = [
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(-0.5, 0.75_f64.sqrt(), 0.0),
    ];
    let [a, b] = normals.map(beyond);
    let notch = combine(&a, &b, BooleanOp::Intersect);
    let corner = combine(&a, &b, BooleanOp::Union);
    let axis = Vec3::new(1.0, 2.0, 3.0);
    for tool in [notch, corner] {
        let stock = combine(
            &block,
            &combine(&cone, &tool, BooleanOp::Subtract),
            BooleanOp::Subtract,
        );
        for turn in [0.0, 0.36, 0.7] {
            let map = scx_num::math::Affine::rotation(Point3::ORIGIN, axis, turn).unwrap();
            let mut draft = stock.edit();
            draft.transform(&map, &doc()).unwrap();
            let body = draft.finish(&doc()).unwrap().0;
            let flats: Vec<FaceId> = body
                .faces()
                .filter(|f| {
                    matches!(f.surface(), Surface::Plane(p) if normals
                        .iter()
                        .any(|n| p.frame().z().as_vec().dot(map.apply_vec(*n)).abs() > 1.0 - 1e-9)
                        && (p.frame().origin() - Point3::ORIGIN).dot(p.frame().z().as_vec()).abs() < 16.0)
                })
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(flats.len(), 2);
            let done = healed(&body, &flats, 40.0 * 40.0 * 27.0 - whole);
            assert_eq!(done.body.faces().len(), 9);
        }
    }
}

/// A loose box about the axis, where both flats have cut the axis away: the taper healed would
/// swallow it, so the delete is refused, solid and pocket alike.
#[test]
fn flats_past_the_axis_do_not_heal_over_a_loose_box() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cone = with_cx(|cx| scx_make::cone(&frame, [15.0, 5.0].map(mm), mm(17.0), cx))
        .unwrap()
        .body;
    let clip = block_at([2.0, -20.0, -1.0], [40.0, 18.0, 20.0]);
    let cut = combine(&cone, &clip, BooleanOp::Intersect);
    let small = block_at([-0.5, -0.5, 8.0], [1.0; 3]);
    let block = block_at([-20.0, -20.0, -5.0], [40.0, 40.0, 27.0]);
    for body in [
        combine(&cut, &small, BooleanOp::Union),
        combine(
            &combine(&block, &cut, BooleanOp::Subtract),
            &small,
            BooleanOp::Subtract,
        ),
    ] {
        let flats: Vec<FaceId> = body
            .faces()
            .filter(|f| {
                f.uses().any(|u| {
                    let p = u.start().point();
                    (p.x - 2.0).abs() < 1e-6 && (p.y + 2.0).abs() < 1e-6
                }) && matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(flats.len(), 2);
        delete(&body, &flats).unwrap_err();
    }
}

/// Two flats that meet in a point outside the taper, solid and pocket: the delete takes the point
/// off. A small cube in the point goes with it, so the delete is refused and names the cube, though
/// no plane of the cube comes near the healed cone. The same cube on the axis is not in the way.
#[test]
fn a_void_in_an_outward_point_stops_the_heal_and_one_on_the_axis_does_not() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let taper = with_cx(|cx| scx_make::cone(&frame, [6.0, 5.0].map(mm), mm(4.0), cx))
        .unwrap()
        .body;
    let whole = std::f64::consts::PI * 4.0 * (36.0 + 30.0 + 25.0) / 3.0;
    // The legs x + 5 y = 20 and x - 5 y = 20, from the point to inside both rims.
    let point = extrude(
        polygon(&[[20.0, 0.0], [3.0, 3.4], [3.0, -3.4]]),
        vec![],
        4.0,
    )
    .body;
    let stock = combine(&taper, &point, BooleanOp::Union);
    let block = block_at([-10.0, -10.0, -3.0], [40.0, 20.0, 10.0]);
    // Every axis of the cube leans alike to x.
    let (s2, s3, s6) = (
        0.5_f64.sqrt(),
        (1.0_f64 / 3.0).sqrt(),
        (1.0_f64 / 6.0).sqrt(),
    );
    let [e, f, g] = [
        Vec3::new(s3, 2.0 * s6, 0.0),
        Vec3::new(s3, -s6, s2),
        Vec3::new(s3, -s6, -s2),
    ];
    let cube = |x: f64| {
        let at = Point3::new(x, 0.0, 2.0) - (e + f + g) * 0.1;
        // Right-handed whichever way round the three are.
        let (z, x) = if f.cross(g).dot(e) > 0.0 {
            (e, f)
        } else {
            (e, g)
        };
        with_cx(|cx| scx_make::block(&Frame::new(at, z, x).unwrap(), [0.2; 3].map(mm), cx))
            .unwrap()
            .body
    };
    let sunk = combine(&block, &stock, BooleanOp::Subtract);
    for (body, tool, want) in [
        (&stock, BooleanOp::Subtract, whole - 0.008),
        (&sunk, BooleanOp::Union, 8000.0 - whole + 0.008),
    ] {
        for (x, clear) in [(0.0, true), (16.0, false)] {
            let with = combine(body, &cube(x), tool);
            assert_eq!(with.faces().len(), body.faces().len() + 6);
            let mut flats: Vec<FaceId> = with
                .faces()
                .filter(|f| {
                    f.uses().any(|u| u.start().point().x > 19.9 && u.start().point().x < 20.1)
                        && matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5)
                })
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(flats.len(), 2);
            for _ in 0..2 {
                if clear {
                    healed(&with, &flats, want);
                } else {
                    let named = match delete(&with, &flats).unwrap_err() {
                        LocalError::Unsupported(LocalCause::Delete(
                            DeleteUnsupported::MeetsOtherFaces { faces },
                        )) => faces,
                        LocalError::Refused(LocalRefusal::Delete(
                            DeleteRefusal::PatchEnclosesFace { face }
                            | DeleteRefusal::PatchIntersectsFace { face },
                        )) => vec![face],
                        e => panic!("{e:?}"),
                    };
                    let small = |id: &FaceId| {
                        let b = with.face(*id).unwrap().bounding_box().unwrap();
                        b.size().length() < 0.5
                    };
                    assert!(!named.is_empty() && named.iter().all(small));
                }
                flats.reverse();
            }
        }
    }
}

/// PF8138: a cone pocket with one flat, the flat deleted: the healed wall keeps the flat's hyperbola
/// for its seam, which leans across the rulings. The small cap moved by one adds or cuts a ring of
/// the same cone whose own seam is a ruling, and in these turns the two cross between the ring's
/// rims. The Boolean took neither for a boundary of the other and ended in a defect
/// (`pcurve_loop_winds`). Volumes in closed form.
#[test]
fn a_healed_pocket_s_cap_moves_where_two_seams_cross() {
    let frustum = |a: f64, b: f64, h: f64| std::f64::consts::PI * h * (a * a + a * b + b * b) / 3.0;
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cone = with_cx(|cx| scx_make::cone(&frame, [15.0, 5.0].map(mm), mm(17.0), cx))
        .unwrap()
        .body;
    let n = Vec3::new(0.5, 0.75_f64.sqrt(), 0.0);
    let t = Vec3::Z.cross(n);
    let at = Point3::ORIGIN + n * 2.75 - t * 60.0 - Vec3::Z * 40.0;
    let past = Frame::new(at, Vec3::Z, n).unwrap();
    let past = with_cx(|cx| scx_make::block(&past, [60.0, 120.0, 80.0].map(mm), cx))
        .unwrap()
        .body;
    let cut = combine(&cone, &past, BooleanOp::Subtract);
    let block = block_at([-30.0, -30.0, -5.0], [60.0, 60.0, 27.0]);
    let home = combine(&block, &cut, BooleanOp::Subtract);
    let axis = Vec3::new(1.0, 2.0, 3.0);
    for (by, angle) in [
        (Vec3::new(2300.0, -810.0, 1500.0), 0.7),
        (Vec3::ZERO, 4.83),
        (Vec3::ZERO, 5.243),
        (Vec3::new(902.6, 2382.6, 775.8), 4.9126),
    ] {
        let turn = scx_num::math::Affine::rotation(Point3::ORIGIN, axis, angle).unwrap();
        let map = scx_num::math::Affine::translation(by) * turn;
        let back = map.inverse().unwrap();
        let body = turned_in_space(&home, Some(map));
        let flat = body
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().dot(map.apply_vec(n)).abs() > 1.0 - 1e-9)
            })
            .unwrap()
            .id();
        let healed = delete(&body, &[flat]).unwrap().body;
        let cap = healed
            .faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(_))
                    && f.uses().all(|u| {
                        let p = back.apply(u.start().point());
                        (p.z - 17.0).abs() < 1e-6 && scx_num::fmath::hypot(p.x, p.y) < 5.5
                    })
            })
            .unwrap()
            .id();
        for dz in [-1.0, 1.0] {
            let step = scx_local::Motion::Translate(map.apply_vec(Vec3::Z) * dz);
            let moved = with_cx(|cx| scx_local::move_faces(&healed, &[cap], step, cx))
                .unwrap()
                .body;
            let top = 5.0 - dz * 10.0 / 17.0;
            close(
                vol(&moved),
                60.0 * 60.0 * 27.0 - frustum(15.0, top, 17.0 + dz),
            );
            assert_eq!(class(&moved), Class::Solid);
            assert_eq!(moved.faces().len(), 9);
        }
    }
}
