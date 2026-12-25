// Written for solidcorex. Apache-2.0.
//! `defeature` (row `PT1700`): features taken off in turn, the gap closed by the neighbours or
//! capped by its plane, and the features that do not come off kept, as the pin's feature
//! executive does (`blend/feature_executive.rs`; its tests `issue_3218_defeature_limits.rs`
//! and `issue_3093_extrusion_defeature.rs`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{class, doc, mm, plain, with_cx};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_check::Class;
use scx_local::{
    DeleteRefusal, Feature, FeatureBody, LocalError, LocalRefusal, NoClosure, Rebuild, defeature,
    separate,
};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_planar::{Region, Segment};

const PI: f64 = core::f64::consts::PI;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the Full check with no finding and nothing undecided (12-08 ruling: a
/// build that was a refusal accepts no findings).
fn full_clean(b: &Brep) {
    let f = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    assert_eq!(f.class, Class::Solid);
}

/// A sheet passes the Full check with no finding and nothing undecided.
fn sheet_clean(b: &Brep) {
    let f = with_cx(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(f.is_clean(), "{:?} {:?}", f.list, f.undecided);
    assert_eq!(f.class, Class::Sheet);
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn run(b: &Brep, fs: &[Feature]) -> Result<Done<LocalRefusal>, LocalError> {
    with_cx(|cx| defeature(b, fs, cx))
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

fn square(l: f64) -> Vec<Segment> {
    let p = Point2::new;
    vec![
        Segment::line(p(0.0, 0.0), p(l, 0.0)),
        Segment::line(p(l, 0.0), p(l, l)),
        Segment::line(p(l, l), p(0.0, l)),
        Segment::line(p(0.0, l), p(0.0, 0.0)),
    ]
}

/// A 20 x 10 x 10 plate with two through holes of radius 2, and the holes' walls.
fn two_holes() -> (Brep, FaceId, FaceId) {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 10.0)),
        Segment::line(p(20.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let holes = vec![
        vec![Segment::circle(p(5.0, 5.0), 2.0, Sense::Reversed)],
        vec![Segment::circle(p(15.0, 5.0), 2.0, Sense::Reversed)],
    ];
    let m = extrude(outer, holes, 10.0);
    close(vol(&m.body), 2000.0 - 2.0 * PI * 40.0);
    (m.body.clone(), m.faces.walls[1][0], m.faces.walls[2][0])
}

#[test]
fn two_holes_capped_by_their_planes_both_come_off() {
    let (b, h0, h1) = two_holes();
    let done = run(&b, &[Feature::capped(vec![h0]), Feature::capped(vec![h1])]).unwrap();
    close(vol(&done.body), 2000.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 6);
    assert!(done.report.skipped.is_empty());
    // The same by the neighbours running on: one hole and then the other.
    let done = run(
        &b,
        &[Feature::extended(vec![h1]), Feature::extended(vec![h0])],
    )
    .unwrap();
    close(vol(&done.body), 2000.0);
}

#[test]
fn a_feature_whose_gap_does_not_close_is_kept_and_the_others_come_off() {
    let m = extrude(
        square(10.0),
        vec![vec![Segment::circle(
            Point2::new(5.0, 5.0),
            2.0,
            Sense::Reversed,
        )]],
        10.0,
    );
    // a side wall: its neighbours come in parallel pairs and never meet; all four hold the
    // lines across the wall, so they never enclose it (the pin's `NotEnclosed`, PF1228)
    let (hole, side) = (m.faces.walls[1][0], m.faces.walls[0][0]);
    let done = run(
        &m.body,
        &[Feature::extended(vec![side]), Feature::extended(vec![hole])],
    )
    .unwrap();
    close(vol(&done.body), 1000.0);
    assert_eq!(done.report.skipped.len(), 1);
    let kept = &done.report.skipped[0];
    assert_eq!((kept.item, kept.round), (0, 0));
    assert_eq!(
        kept.cause,
        LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: vec![side],
            why: NoClosure::NotEnclosed,
        })
    );
    // the kept face is still the body's
    assert!(done.body.face(side).is_some());
}

#[test]
fn when_no_feature_comes_off_the_first_kept_one_refuses_the_call() {
    let m = extrude(square(10.0), vec![], 10.0);
    let (top, bottom) = (m.faces.end, m.faces.start);
    let err = run(
        &m.body,
        &[
            Feature::extended(vec![top]),
            Feature::extended(vec![bottom]),
        ],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
            faces: vec![top],
            why: NoClosure::NotEnclosed,
        }))
    );
    assert_eq!(
        run(&m.body, &[]).unwrap_err(),
        LocalError::Refused(LocalRefusal::NoFaces)
    );
}

#[test]
fn a_set_stop_flag_stops_the_call() {
    let (b, h0, h1) = two_holes();
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    stop.set();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let fs = [Feature::extended(vec![h0]), Feature::extended(vec![h1])];
    assert_eq!(
        defeature(&b, &fs, &mut cx).unwrap_err(),
        LocalError::Stopped
    );
}

#[test]
fn a_planar_cap_on_a_corner_round_is_refused_as_not_planar() {
    // The round's cycle runs over both ends' arcs and the two sides' lines: off every plane.
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
        Segment::arc(p(8.0, 8.0), p(10.0, 8.0), p(8.0, 10.0), Sense::Forward),
        Segment::line(p(8.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let m = extrude(outer, vec![], 10.0);
    let round = m.faces.walls[0][2];
    let err = run(&m.body, &[Feature::capped(vec![round])]).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopNotPlanar {
            faces: vec![round],
        }))
    );
    // By the neighbours running on, it comes off to the sharp corner.
    let done = run(&m.body, &[Feature::extended(vec![round])]).unwrap();
    close(vol(&done.body), 1000.0);
}

#[test]
fn a_planar_cap_off_the_neighbours_planes_is_a_face_of_its_own() {
    // The chamfer's cycle lies in the chamfer's own plane, over four neighbours: the cap is a
    // new face on that plane, and the body is as it was.
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 8.0)),
        Segment::line(p(10.0, 8.0), p(8.0, 10.0)),
        Segment::line(p(8.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let m = extrude(outer, vec![], 10.0);
    let chamfer = m.faces.walls[0][2];
    let done = run(&m.body, &[Feature::capped(vec![chamfer])]).unwrap();
    close(vol(&done.body), 980.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 7);
    assert!(done.report.skipped.is_empty());
}

#[test]
fn a_planar_cap_on_a_curved_neighbour_s_loop_is_a_face_of_its_own() {
    // A shaft of radius 5, 20 long, turned about `z`, with a cone and a disc on top: their
    // cycle is the circle round the cylinder's top, a whole loop of no plane. The cap is a
    // new disc, its material below.
    let pts = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 20.0),
        (2.0, 23.0),
        (0.0, 23.0),
    ];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let tip: Vec<FaceId> = b
        .faces()
        .filter(|f| f.bounding_box().unwrap().min().z > 19.5)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(tip.len(), 2);
    let done = run(&b, &[Feature::capped(tip)]).unwrap();
    close(vol(&done.body), PI * 25.0 * 20.0);
    assert_eq!(class(&done.body), Class::Solid);
    assert_eq!(done.body.faces().len(), 3);
}

/// The edges of `faces` that each share with a face not among them.
fn rim(b: &Brep, faces: &[FaceId]) -> Vec<EdgeId> {
    let mut out: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            fs.iter().filter(|f| faces.contains(f)).count() == 1
        })
        .map(scx_brep::Edge::id)
        .collect();
    out.sort_unstable();
    out
}

#[test]
fn a_feature_cut_by_its_loop_edges_is_the_faces_on_the_seed_s_side() {
    // The pocket of a 10 cube, 4 x 4 x 4 deep from the top: its floor seeds it and its rim
    // on the top cuts it off; the feature is the floor and the four walls.
    let p = Point2::new;
    let pocket = vec![
        Segment::line(p(3.0, 3.0), p(3.0, 7.0)),
        Segment::line(p(3.0, 7.0), p(7.0, 7.0)),
        Segment::line(p(7.0, 7.0), p(7.0, 3.0)),
        Segment::line(p(7.0, 3.0), p(3.0, 3.0)),
    ];
    let block = extrude(square(10.0), vec![], 10.0).body;
    let cut = scx_make::extrude(
        &Region::new(pocket, vec![], doc().resolution()).unwrap(),
        &plain(),
        Span::new(mm(6.0), mm(11.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let b = with_cx(|cx| scx_boolean::boolean(&block, &cut, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    close(vol(&b), 1000.0 - 64.0);
    let inside = |f: FaceId| {
        let bx = b.face(f).unwrap().bounding_box().unwrap();
        bx.min().x > 2.9
            && bx.max().x < 7.1
            && bx.min().y > 2.9
            && bx.max().y < 7.1
            && bx.min().z > 5.9
    };
    let mut walls: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| inside(f))
        .collect();
    walls.sort_unstable();
    assert_eq!(walls.len(), 5);
    let floor = *walls
        .iter()
        .find(|&&f| b.face(f).unwrap().bounding_box().unwrap().max().z < 6.1)
        .unwrap();
    let edges = rim(&b, &walls);
    assert_eq!(edges.len(), 4);
    let f = Feature::bounded_by(&b, floor, &edges, Rebuild::PlanarCap).unwrap();
    assert_eq!(f.faces, walls);
    let done = run(&b, &[f]).unwrap();
    close(vol(&done.body), 1000.0);
    // Without one rim edge the loop does not cut the pocket off: the faces reached run round
    // the gap, and the edge's two faces are both reached.
    let open = Feature::bounded_by(&b, floor, &edges[1..], Rebuild::Extend).unwrap_err();
    assert_eq!(
        open,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopDoesNotSplit {
            edge: edges[1],
        }))
    );
    // A face or an edge not in the body.
    let other = extrude(square(1.0), vec![], 1.0).body;
    assert!(Feature::bounded_by(&other, floor, &edges, Rebuild::Extend).is_err());
}

/// The pin's square groove (`issue_3218_defeature_limits.rs`): a shaft of radius 5, 20 long,
/// turned about `z`, with a groove to radius 4 from `z = 8` to `z = 12`; and its three faces.
fn grooved() -> (Brep, Vec<FaceId>) {
    let pts = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 8.0),
        (4.0, 8.0),
        (4.0, 12.0),
        (5.0, 12.0),
        (5.0, 20.0),
        (0.0, 20.0),
    ];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let groove: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let bx = f.bounding_box().unwrap();
            bx.min().z > 7.5 && bx.max().z < 12.5
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(groove.len(), 3);
    (b, groove)
}

#[test]
fn a_feature_s_reach_bounds_how_far_its_neighbours_grow() {
    // The rims are 4 apart: a quarter each way does not close the gap, two each way does.
    let (b, groove) = grooved();
    let short = Feature::extended(groove.clone()).within(mm(0.25));
    let err = run(&b, &[short]).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Refused(LocalRefusal::Delete(
                DeleteRefusal::InsufficientReach { .. }
            ))
        ),
        "{err:?}"
    );
    let done = run(&b, &[Feature::extended(groove).within(mm(2.0))]).unwrap();
    close(vol(&done.body), PI * 25.0 * 20.0);
}

#[test]
fn a_hole_separated_is_its_bore_filled() {
    // The hole comes off capped; its own body is the bore the caps closed, nothing stood out.
    let (b, h0, _) = two_holes();
    let s = with_cx(|cx| separate(&b, &Feature::capped(vec![h0]), cx)).unwrap();
    close(vol(&s.base.body), 2000.0 - PI * 40.0);
    close(vol(&s.filled), PI * 40.0);
    assert_eq!(class(&s.filled), Class::Solid);
    assert_eq!(s.stood.faces().len(), 0);
}

/// PF1184: a feature left open (the pin's `None` on both sides) comes off as the body less its
/// faces, a sheet open round the hole's two rims; its own body encloses nothing.
#[test]
fn a_hole_left_open_leaves_a_sheet_and_an_empty_feature_body() {
    let (b, h0, _) = two_holes();
    let open = Feature {
        rebuild: Rebuild::None,
        ..Feature::capped(vec![h0])
    };
    let done = run(&b, std::slice::from_ref(&open)).unwrap();
    assert_eq!(done.body.faces().len(), b.faces().len() - 1);
    assert!(done.body.face(h0).is_none());
    assert_eq!(class(&done.body), Class::Sheet);
    assert!(done.report.skipped.is_empty());
    let s = with_cx(|cx| separate(&b, &open, cx)).unwrap();
    assert_eq!(s.base.body.faces().len(), b.faces().len() - 1);
    assert_eq!(class(&s.base.body), Class::Sheet);
    assert_eq!((s.filled.faces().len(), s.stood.faces().len()), (0, 0));
}

/// PF1184: a feature whose own body is left open (the pin's `feature_rb_type` `None`) still
/// closes the base as asked; only its body is empty.
#[test]
fn a_hole_capped_with_its_body_open_closes_the_base_and_makes_no_body() {
    let (b, h0, _) = two_holes();
    let f = Feature {
        body: FeatureBody::Open,
        ..Feature::capped(vec![h0])
    };
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.base.body), 2000.0 - PI * 40.0);
    assert_eq!(class(&s.base.body), Class::Solid);
    assert_eq!((s.filled.faces().len(), s.stood.faces().len()), (0, 0));
}

#[test]
fn a_groove_separated_is_the_ring_its_neighbours_filled() {
    let (b, groove) = grooved();
    let s = with_cx(|cx| separate(&b, &Feature::extended(groove), cx)).unwrap();
    close(vol(&s.filled), PI * (25.0 - 16.0) * 4.0);
    assert_eq!(s.stood.faces().len(), 0);
}

#[test]
fn a_tip_separated_is_the_frustum_it_stood_out_with() {
    // The shaft's cone and disc tip, capped: its own body is the frustum from radius 5 to 2
    // over 3, and nothing was filled.
    let pts = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 20.0),
        (2.0, 23.0),
        (0.0, 23.0),
    ];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let tip: Vec<FaceId> = b
        .faces()
        .filter(|f| f.bounding_box().unwrap().min().z > 19.5)
        .map(scx_brep::Face::id)
        .collect();
    let s = with_cx(|cx| separate(&b, &Feature::capped(tip), cx)).unwrap();
    close(vol(&s.stood), PI * (25.0 + 10.0 + 4.0));
    assert_eq!(class(&s.stood), Class::Solid);
    assert_eq!(s.filled.faces().len(), 0);
}

#[test]
fn a_bevel_separated_is_the_ring_it_stood_out_with() {
    // The pin's the_bevel_between_a_ball_and_a_plate_leaves_one_sharp_circle (#20656), its
    // removed feature: the bevel's frustum less the ball's zone between z = 0 and z = 1, its
    // volume 11 pi / 3 and its area (14 + 7 sqrt 2) pi; nothing was filled.
    let (b, cone) = common::beveled_ball_on_plate(None);
    let s = with_cx(|cx| separate(&b, &Feature::extended(vec![cone]), cx)).unwrap();
    close(vol(&s.base.body), 464.0 * PI / 3.0);
    close(vol(&s.stood), 11.0 * PI / 3.0);
    close(
        common::total_area(&s.stood),
        (14.0 + 7.0 * 2.0_f64.sqrt()) * PI,
    );
    assert_eq!(class(&s.stood), Class::Solid);
    assert_eq!(s.filled.faces().len(), 0);
}

/// Two cones apex out joined by a neck: the section `(0, 9.9), (1, 10), (1, 12), (0, 12.1)`
/// turned about `z`. Each cone's slope is 10 (radius per height); and the neck's face.
fn spindle() -> (Brep, Vec<FaceId>) {
    let pts = [(0.0, 9.9), (1.0, 10.0), (1.0, 12.0), (0.0, 12.1)];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let neck: Vec<FaceId> = b
        .faces()
        .filter(|f| {
            let bx = f.bounding_box().unwrap();
            bx.min().z > 9.95 && bx.max().z < 12.05
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(neck.len(), 1);
    (b, neck)
}

/// The pin's automatic reach (`extension_distance`: twice the largest side of the loop
/// edges' box) binds a ring (row `TG134`, `PT39`). The rims are circles of radius 1 two
/// apart, a box 2 across, so a neighbour may grow 4. The two cones' extensions meet at
/// radius 11, half way, each 10.05 along its slant: past the reach, so the neck is refused
/// naming each support with the reach it had (4) and the slant growth that is enough
/// (`sqrt(1 + 10^2)`). Given the reach 10.06 it comes off, to the two cones meeting at
/// their ridge: `2 pi 11^2 1.1 / 3`. (A groove in one cylinder cannot show it: the supports
/// grow half the gap each, never past twice the rims' box.)
#[test]
fn the_default_reach_refuses_a_ring_whose_supports_must_grow_past_it() {
    let (b, neck) = spindle();
    let err = run(&b, &[Feature::extended(neck.clone())]).unwrap_err();
    let LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::InsufficientReach {
        supports,
        ..
    })) = &err
    else {
        panic!("{err:?}");
    };
    assert_eq!(supports.len(), 2, "{supports:?}");
    for s in supports {
        let have = s.available.unwrap().mm();
        // the box is grown by the edges' accuracy
        assert!((have - 4.0).abs() < 1e-3, "{s:?}");
        assert!((s.sufficient.mm() - 101.0_f64.sqrt()).abs() < 1e-6, "{s:?}");
    }
    let done = run(&b, &[Feature::extended(neck).within(mm(10.06))]).unwrap();
    close(vol(&done.body), 2.0 * PI * 121.0 * 1.1 / 3.0);
    assert_eq!(class(&done.body), Class::Solid);
}

/// A disc of radius 4 from y = -5 to 0 (the revolve's axis), raised by a cap of the sphere of
/// radius sqrt(10) about (0, -1) meeting the top in the circle of radius 3; and the cap.
fn domed_plate() -> (Brep, FaceId) {
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    let p = Point2::new;
    let r = 10f64.sqrt();
    let region = Region::new(
        vec![
            Segment::line(p(0.0, -5.0), p(4.0, -5.0)),
            Segment::line(p(4.0, -5.0), p(4.0, 0.0)),
            Segment::line(p(4.0, 0.0), p(3.0, 0.0)),
            Segment::arc(p(0.0, -1.0), p(3.0, 0.0), p(0.0, -1.0 + r), Sense::Forward),
            Segment::line(p(0.0, -1.0 + r), p(0.0, -5.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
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
    let scx_make::Wall::Face(cap) = m.faces.walls[0][3] else {
        panic!()
    };
    (m.body, cap)
}

/// A disc of radius 6 from y = -5 to 0 with a dimple of the sphere of radius sqrt(10) about
/// (0, 1) sunk in its top; and the dimple.
fn dimpled_plate() -> (Brep, FaceId) {
    dimpled_disc(6.0)
}

/// [`dimpled_plate`] on a disc of radius `disc`.
fn dimpled_disc(disc: f64) -> (Brep, FaceId) {
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    let p = Point2::new;
    let r = 10f64.sqrt();
    let region = Region::new(
        vec![
            Segment::line(p(0.0, -5.0), p(disc, -5.0)),
            Segment::line(p(disc, -5.0), p(disc, 0.0)),
            Segment::line(p(disc, 0.0), p(3.0, 0.0)),
            Segment::arc(p(0.0, 1.0), p(3.0, 0.0), p(0.0, 1.0 - r), Sense::Reversed),
            Segment::line(p(0.0, 1.0 - r), p(0.0, -5.0)),
        ],
        vec![],
        doc().resolution(),
    )
    .unwrap();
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
    let scx_make::Wall::Face(cap) = m.faces.walls[0][3] else {
        panic!()
    };
    (m.body, cap)
}

/// The ball of radius sqrt(10), whose cap stood out: `4/3 pi r^3`. The cap is `pi h^2 (3r - h)/3`
/// with `h = r - 1`.
fn ball_and_cap() -> (f64, f64) {
    let r = 10f64.sqrt();
    let h = r - 1.0;
    (4.0 / 3.0 * PI * r * r * r, PI * h * h * (3.0 * r - h) / 3.0)
}

/// PF1184: a dome's own body closed by its own face run on (the pin's feature `ExtendSurface`)
/// is the whole ball, and the base its default patch leaves is the plain disc.
#[test]
fn a_dome_s_own_body_is_the_ball_its_sphere_closes() {
    let (b, cap) = domed_plate();
    let (ball, capv) = ball_and_cap();
    close(vol(&b), PI * 16.0 * 5.0 + capv);
    let f = Feature {
        body: FeatureBody::Extended,
        ..Feature::capped(vec![cap])
    };
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.base.body), PI * 16.0 * 5.0);
    close(vol(&s.stood), ball);
    assert_eq!(class(&s.stood), Class::Solid);
    assert_eq!(s.filled.faces().len(), 0);
}

/// PF1184: a dome taken off by its own patch (the pin's base `FromOtherBrep` over the feature's
/// `ExtendSurface`) leaves the disc less the ball's part below the top: the sphere run on
/// closes the gap inside the disc.
#[test]
fn a_dome_off_by_its_own_patch_leaves_the_ball_s_hollow() {
    let (b, cap) = domed_plate();
    let (ball, capv) = ball_and_cap();
    let f = Feature {
        rebuild: Rebuild::FromFeature,
        ..Feature::extended(vec![cap])
    };
    let done = run(&b, std::slice::from_ref(&f)).unwrap();
    close(vol(&done.body), PI * 16.0 * 5.0 - (ball - capv));
    assert_eq!(class(&done.body), Class::Solid);
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.stood), ball);
}

/// PF1184: a bore's own face run on does not close the hole's gap (the pin's "do not enclose
/// it"): its own body is left open, and a base closed by it is refused.
#[test]
fn a_bore_s_own_patch_does_not_close_so_its_body_is_open() {
    let (b, h0, _) = two_holes();
    let f = Feature {
        body: FeatureBody::Extended,
        ..Feature::capped(vec![h0])
    };
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.base.body), 2000.0 - PI * 40.0);
    assert_eq!((s.filled.faces().len(), s.stood.faces().len()), (0, 0));
    let f = Feature {
        rebuild: Rebuild::FromFeature,
        ..Feature::capped(vec![h0])
    };
    let err = run(&b, &[f]).unwrap_err();
    assert!(
        matches!(
            err,
            LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose { .. }))
        ),
        "{err:?}"
    );
}

/// PF1184: a dimple's own face run on closes the ball on the side the face looks away from: its
/// body is that ball, turned the right way out as the pin orients its feature B-rep
/// (`stitch_and_orient`), and the base closed by it is the plate with the ball added (the
/// sphere run on past the rim stands above the top).
#[test]
fn a_dimple_s_own_patch_closes_the_ball_it_was_cut_from() {
    let (b, dimple) = dimpled_plate();
    let (ball, capv) = ball_and_cap();
    close(vol(&b), PI * 36.0 * 5.0 - capv);
    let own = Feature {
        body: FeatureBody::Extended,
        ..Feature::capped(vec![dimple])
    };
    let s = with_cx(|cx| separate(&b, &own, cx)).unwrap();
    close(vol(&s.base.body), PI * 36.0 * 5.0);
    close(vol(&s.filled), ball);
    full_clean(&s.filled);
    assert_eq!(s.stood.faces().len(), 0);
    let f = Feature {
        rebuild: Rebuild::FromFeature,
        ..Feature::extended(vec![dimple])
    };
    let done = run(&b, std::slice::from_ref(&f)).unwrap();
    close(vol(&done.body), PI * 36.0 * 5.0 - capv + ball);
    full_clean(&done.body);
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.filled), ball);
    assert_eq!(s.stood.faces().len(), 0);
}

/// PF1184: a feature's own body capped by the planes of its loops (the pin's feature
/// `PlanarCap`, here under a capped base and under the feature's own run-on patch): a dome's
/// is the cap it stood out with, a dimple's the cap it hollowed.
#[test]
fn a_feature_capped_by_its_own_planes_is_its_cap() {
    let (_, capv) = ball_and_cap();
    let (b, cap) = domed_plate();
    let f = Feature {
        body: FeatureBody::Capped,
        ..Feature::capped(vec![cap])
    };
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.base.body), PI * 16.0 * 5.0);
    close(vol(&s.stood), capv);
    full_clean(&s.stood);
    assert_eq!(s.filled.faces().len(), 0);
    let (b, dimple) = dimpled_plate();
    let f = Feature {
        body: FeatureBody::Capped,
        ..Feature::capped(vec![dimple])
    };
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.base.body), PI * 36.0 * 5.0);
    close(vol(&s.filled), capv);
    full_clean(&s.filled);
    assert_eq!(s.stood.faces().len(), 0);
    // Under a base closed by the feature's own run-on patch, the body is still the cap.
    let f = Feature {
        rebuild: Rebuild::FromFeature,
        body: FeatureBody::Capped,
        ..Feature::extended(vec![dimple])
    };
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    close(vol(&s.filled), capv);
}

/// PF1184: a through hole's bore capped by the planes of both its loops, under a base left
/// open: its own body is the cylinder it was cut from (the pin's feature `PlanarCap` with base
/// `None`), while the base is the plate less the bore's face, a sheet.
#[test]
fn a_bore_capped_by_its_own_planes_is_the_cylinder_it_was_cut_from() {
    let (b, h0, _) = two_holes();
    let f = Feature {
        rebuild: Rebuild::None,
        body: FeatureBody::Capped,
        ..Feature::extended(vec![h0])
    };
    let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
    assert_eq!(class(&s.base.body), Class::Sheet);
    close(vol(&s.filled), PI * 40.0);
    full_clean(&s.filled);
    assert_eq!(s.stood.faces().len(), 0);
}

/// PF2060: a dimple near a disc's wall (its box's corners reach past the wall, the ball it
/// fills does not) is deleted by the top running on over it, or capped, giving the plain disc
/// `80 pi` as the pin does: the wall is certified clear, the dimple lying strictly inside the
/// wall's solid cylinder (`in_tube`).
#[test]
fn a_dimple_by_the_wall_comes_off_to_the_plain_disc() {
    let (b, dimple) = dimpled_disc(4.0);
    let (_, capv) = ball_and_cap();
    close(vol(&b), PI * 16.0 * 5.0 - capv);
    for f in [
        Feature::extended(vec![dimple]),
        Feature::capped(vec![dimple]),
    ] {
        let done = run(&b, &[f]).unwrap();
        close(vol(&done.body), PI * 16.0 * 5.0);
        full_clean(&done.body);
        assert_eq!(done.body.faces().len(), 3);
    }
}

/// A hole's loop edge on face `on` (the circle the hole's wall shares with it).
fn loop_edge(b: &Brep, hole: FaceId, on: FaceId) -> EdgeId {
    b.edges()
        .find(|e| {
            let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            fs.contains(&hole) && fs.contains(&on)
        })
        .unwrap()
        .id()
}

#[test]
fn a_hole_with_one_loop_capped_and_one_run_on_comes_off() {
    // PF1184, the pin's per-loop rebuild types: the top loop capped, the bottom one run on
    // (and the other way round); each closes the plate, as both run on or both capped do.
    let (b, h0, _) = two_holes();
    let m_top = b
        .faces()
        .find(|f| f.bounding_box().unwrap().min().z > 9.5)
        .unwrap()
        .id();
    let m_bottom = b
        .faces()
        .find(|f| f.bounding_box().unwrap().max().z < 0.5)
        .unwrap()
        .id();
    let (top, bottom) = (loop_edge(&b, h0, m_top), loop_edge(&b, h0, m_bottom));
    for f in [
        Feature::extended(vec![h0]).loop_closed_by(top, Rebuild::PlanarCap),
        Feature::capped(vec![h0]).loop_closed_by(bottom, Rebuild::Extend),
    ] {
        let done = run(&b, &[f]).unwrap();
        close(vol(&done.body), 2000.0 - PI * 40.0);
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), 7);
        full_clean(&done.body);
    }
}

#[test]
fn a_hole_under_a_curved_top_runs_on_there_and_is_capped_below() {
    // The block [0, 20] x [0, 10] x [0, 10] under the cylinder of radius 30 along `y` with its
    // axis at x 10, z -20 (top z = -20 + sqrt(900 - (x - 10)^2)), drilled through by a hole of
    // radius 2 at (10, 5). The hole's top loop, where it meets the curved top, lies in no
    // plane: capped, it is refused (the pin's LoopNotPlanar); run on there and capped below
    // (PF1184, the pin's per-loop rebuild types), the hole comes off to the undrilled block.
    // Truth: 10 (int_-10^10 sqrt(900 - s^2) ds - 400).
    let at = |x: f64, y: f64, z: f64, n: Vec3, a: Vec3| {
        scx_num::frame::Frame::new(scx_num::vector3d::Point3::new(x, y, z), n, a).unwrap()
    };
    let d = doc();
    let block = scx_make::block(
        &at(0.0, 0.0, 0.0, Vec3::Z, Vec3::X),
        [mm(20.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    let roof = scx_make::cylinder(
        &at(10.0, -1.0, -20.0, Vec3::Y, Vec3::X),
        mm(30.0),
        mm(12.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    let drill = scx_make::cylinder(
        &at(10.0, 5.0, -1.0, Vec3::Z, Vec3::X),
        mm(2.0),
        mm(12.0),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    let op = |a: &Brep, b: &Brep, op| {
        with_cx(|cx| scx_boolean::boolean(a, b, op, cx))
            .unwrap()
            .body
    };
    let solid = op(&block.body, &roof.body, scx_boolean::BooleanOp::Intersect);
    let b = op(&solid, &drill.body, scx_boolean::BooleanOp::Subtract);
    let q = |s: f64| 0.5 * (s * (900.0 - s * s).sqrt() + 900.0 * scx_num::fmath::asin(s / 30.0));
    let truth = 10.0 * (q(10.0) - q(-10.0) - 400.0);
    close(vol(&solid), truth);
    let hole = b
        .faces()
        .find(|f| {
            let x = f.bounding_box().unwrap();
            x.max().x < 12.5 && x.min().x > 7.5 && x.min().z < 0.5 && x.max().z > 9.5
        })
        .unwrap()
        .id();
    let top = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)) && f.id() != hole)
        .unwrap()
        .id();
    let flat = b
        .faces()
        .find(|f| f.bounding_box().unwrap().max().z < 0.5)
        .unwrap()
        .id();
    let (up, down) = (loop_edge(&b, hole, top), loop_edge(&b, hole, flat));
    let err = run(&b, &[Feature::capped(vec![hole])]).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopNotPlanar {
            faces: vec![hole],
        }))
    );
    for f in [
        Feature::capped(vec![hole]).loop_closed_by(up, Rebuild::Extend),
        Feature::extended(vec![hole]).loop_closed_by(down, Rebuild::PlanarCap),
    ] {
        let done = run(&b, &[f]).unwrap();
        close(vol(&done.body), truth);
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), 6);
        full_clean(&done.body);
    }
}

#[test]
fn a_bore_under_a_cone_capped_at_its_top_loop_is_its_plug() {
    // PF2113. A disc of revolution about `z`: radius 10, a bore of radius 2, the bottom flat at
    // 0, the top a cone from z 5 at the rim to z 8 at the bore. The bore's top loop lies on the
    // cone (a whole loop of no plane face): capped, it is a new disc at z 8 over the plug of
    // radius 2; the bottom loop run on drops the bottom's hole. Truth: 2 pi int_2^10 r h dr
    // with h = 5 + 3 (10 - r) / 8 is 2 pi (240 + 56) = 592 pi, and the plug fills r < 2 up
    // to z 8: 32 pi.
    let pts = [(2.0, 0.0), (10.0, 0.0), (10.0, 5.0), (2.0, 8.0)];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let bore = b
        .faces()
        .find(|f| {
            let x = f.bounding_box().unwrap();
            x.max().x < 2.5 && x.max().z > 7.5 && x.min().z < 0.5
        })
        .unwrap()
        .id();
    let cone = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cone(_)))
        .unwrap()
        .id();
    let flat = b
        .faces()
        .find(|f| f.bounding_box().unwrap().max().z < 0.5)
        .unwrap()
        .id();
    let truth = PI * 592.0;
    close(vol(&b), truth);
    let (top, bottom) = (loop_edge(&b, bore, cone), loop_edge(&b, bore, flat));
    let f = Feature::extended(vec![bore])
        .loop_closed_by(top, Rebuild::PlanarCap)
        .loop_closed_by(bottom, Rebuild::Extend);
    let done = run(&b, &[f]).unwrap();
    close(vol(&done.body), truth + 32.0 * PI);
    assert_eq!(class(&done.body), Class::Solid);
    // The rim, the flat, the cone and the new disc.
    assert_eq!(done.body.faces().len(), 4);
    full_clean(&done.body);
}

#[test]
fn a_loop_rebuild_off_the_gap_or_at_odds_or_not_built_is_named() {
    let (b, h0, h1) = two_holes();
    let m_top = b
        .faces()
        .find(|f| f.bounding_box().unwrap().min().z > 9.5)
        .unwrap()
        .id();
    let far = loop_edge(&b, h1, m_top);
    let near = loop_edge(&b, h0, m_top);
    let err = run(
        &b,
        &[Feature::extended(vec![h0]).loop_closed_by(far, Rebuild::PlanarCap)],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::NotALoopEdge {
            edge: far
        }))
    );
    let err = run(
        &b,
        &[Feature::extended(vec![h0])
            .loop_closed_by(near, Rebuild::PlanarCap)
            .loop_closed_by(near, Rebuild::Extend)],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopRebuildsDiffer {
            edge: near
        }))
    );
}

/// PF2133: a bore's rim closed by the bore's own patch (the pin's per-loop `FromOtherBrep`).
/// The bore's wall is round its whole turn, its loop crossing the seam: the pin's patch is the
/// wall extended along its axis less itself, a band beyond the rim open at its far end, so the
/// pin refuses `NotEnclosed` (extended by 8, at the rim edge), whatever the other loop and the
/// feature's own rebuild are (pin probe on the same plate). Refused so, up front.
#[test]
fn a_bore_s_rim_closed_by_the_bore_s_own_patch_is_not_enclosed() {
    let (b, h0, _) = two_holes();
    let at = |z: f64| {
        b.faces()
            .find(|f| {
                let x = f.bounding_box().unwrap();
                x.min().z > z - 0.5 && x.max().z < z + 0.5
            })
            .unwrap()
            .id()
    };
    let (up, down) = (loop_edge(&b, h0, at(10.0)), loop_edge(&b, h0, at(0.0)));
    let not_enclosed = LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
        faces: vec![h0],
        why: NoClosure::NotEnclosed,
    }));
    for f in [
        Feature::extended(vec![h0]).loop_closed_by(up, Rebuild::FromFeature),
        Feature::extended(vec![h0])
            .loop_closed_by(up, Rebuild::FromFeature)
            .loop_closed_by(down, Rebuild::PlanarCap),
        Feature::capped(vec![h0]).loop_closed_by(up, Rebuild::FromFeature),
        Feature {
            rebuild: Rebuild::FromFeature,
            ..Feature::extended(vec![h0])
        }
        .loop_closed_by(up, Rebuild::FromFeature)
        .loop_closed_by(down, Rebuild::FromFeature),
    ] {
        assert_eq!(run(&b, &[f]).unwrap_err(), not_enclosed);
    }
}

/// PF2132: one loop of a hole left open (the pin's per-loop `None`, an empty patch in
/// `build_patch`) while the other closes, run on or capped, under a gap closed or left open:
/// the plate less the hole's wall with the bottom's hole filled, open round the top rim alone.
/// The top keeps its hole loop, its rim edge on the top alone; the bottom loses its hole loop.
/// The plate's own body is empty, as the pin's open feature B-rep has no volume.
#[test]
fn a_hole_left_open_at_its_top_loop_closes_at_the_bottom_alone() {
    let (b, h0, _) = two_holes();
    let at = |z: f64| {
        b.faces()
            .find(|f| {
                let x = f.bounding_box().unwrap();
                x.min().z > z - 0.5 && x.max().z < z + 0.5
            })
            .unwrap()
            .id()
    };
    let (top, bottom) = (at(10.0), at(0.0));
    let (up, down) = (loop_edge(&b, h0, top), loop_edge(&b, h0, bottom));
    let loops = |id: FaceId, d: &Brep| d.face(id).unwrap().record().loops.len();
    for f in [
        Feature::extended(vec![h0]).loop_closed_by(up, Rebuild::None),
        Feature::capped(vec![h0]).loop_closed_by(up, Rebuild::None),
        Feature {
            rebuild: Rebuild::None,
            ..Feature::extended(vec![h0])
        }
        .loop_closed_by(down, Rebuild::Extend),
        Feature {
            rebuild: Rebuild::None,
            ..Feature::extended(vec![h0])
        }
        .loop_closed_by(down, Rebuild::PlanarCap)
        .loop_closed_by(up, Rebuild::None),
    ] {
        let done = run(&b, std::slice::from_ref(&f)).unwrap();
        let d = &done.body;
        assert!(done.report.skipped.is_empty());
        assert_eq!(class(d), Class::Sheet);
        assert_eq!(d.faces().len(), b.faces().len() - 1);
        assert!(d.face(h0).is_none());
        assert_eq!((loops(top, d), loops(bottom, d)), (3, 2));
        // The top rim is the one edge on a face alone.
        let lone: Vec<_> = d.edges().filter(|e| e.fins().count() == 1).collect();
        assert_eq!(lone.len(), 1);
        assert_eq!(lone[0].id(), up);
        sheet_clean(d);
        let s = with_cx(|cx| separate(&b, &f, cx)).unwrap();
        assert_eq!(class(&s.base.body), Class::Sheet);
        assert_eq!((s.filled.faces().len(), s.stood.faces().len()), (0, 0));
    }
}

/// A plate 20 x 20 x 10 with a through bore of radius 3, and a pin of radius 0.5 standing in
/// the bore, clear of it (a second lump, z 8 to 12): the body, the bore, the pin's side, and the
/// bore's edges on the top and the bottom.
fn pinned_bore() -> (Brep, FaceId, FaceId, [EdgeId; 2]) {
    let p = Point2::new;
    let plate = extrude(
        square(20.0),
        vec![vec![Segment::circle(p(10.0, 10.0), 3.0, Sense::Reversed)]],
        10.0,
    );
    let pin_region = Region::new(
        vec![Segment::circle(p(10.0, 10.0), 0.5, Sense::Forward)],
        vec![],
        doc().resolution(),
    )
    .unwrap();
    let pin = scx_make::extrude(
        &pin_region,
        &plain(),
        Span::new(mm(8.0), mm(12.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let b = with_cx(|cx| {
        scx_boolean::boolean(&plate.body, &pin.body, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let truth = 4000.0 - 90.0 * PI + 4.0 * 0.25 * PI;
    close(vol(&b), truth);
    let bore = b
        .faces()
        .find(|f| {
            let x = f.bounding_box().unwrap();
            matches!(f.surface(), scx_surface::Surface::Cylinder(_)) && x.max().x > 12.5
        })
        .unwrap()
        .id();
    let side = b
        .faces()
        .find(|f| {
            let x = f.bounding_box().unwrap();
            matches!(f.surface(), scx_surface::Surface::Cylinder(_)) && x.max().x < 11.0
        })
        .unwrap()
        .id();
    let at = |z: f64| {
        b.faces()
            .find(|f| {
                let x = f.bounding_box().unwrap();
                x.min().z > z - 0.5 && x.max().z < z + 0.5 && x.max().x > 15.0
            })
            .unwrap()
            .id()
    };
    let rims = [loop_edge(&b, bore, at(10.0)), loop_edge(&b, bore, at(0.0))];
    (b, bore, side, rims)
}

/// PF2113's other side: a cap that truly crosses another face is still refused. A plate
/// 20 x 20 x 10 with a through bore of radius 3, and a pin of radius 0.5 standing in the bore,
/// clear of it (a second lump, z 8 to 12). Capping the bore's top loop puts a disc at z 10
/// through the pin's side; no certificate keeps them apart, so the deletion is refused naming
/// the pin's side.
#[test]
fn a_cap_through_a_pin_standing_in_the_bore_is_refused() {
    let (b, bore, side, [_, down]) = pinned_bore();
    let err = run(
        &b,
        &[Feature::capped(vec![bore]).loop_closed_by(down, Rebuild::Extend)],
    )
    .unwrap_err();
    let crossed = LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::PatchIntersectsFace {
        face: side,
    }));
    assert_eq!(err, crossed);
    // The top run on over the bore crosses the pin as well.
    let err = run(
        &b,
        &[Feature::extended(vec![bore]).loop_closed_by(down, Rebuild::PlanarCap)],
    )
    .unwrap_err();
    assert_eq!(err, crossed);
}

/// PF2136: the bore of [`pinned_bore`] deleted with its top loop left open (the pin's per-loop
/// `None`) and its bottom loop run on: the bottom grows over the bore's foot at z 0, far from
/// the pin (z 8 to 12), and the top keeps its hole, open round the rim. The pin's per-loop
/// `validate_patch` checks each loop's own patch and builds it; the gate tests what the closed
/// cycle adds, not the deleted face's whole box (which holds the pin's foot). The body is the
/// plate less the bore with the bottom's hole filled, a sheet open round the top rim, and the
/// pin's lump as it stood.
#[test]
fn a_bore_open_at_its_top_and_run_on_at_its_foot_passes_a_pin_standing_in_it() {
    let (b, bore, side, [up, down]) = pinned_bore();
    for f in [
        Feature::extended(vec![bore]).loop_closed_by(up, Rebuild::None),
        Feature {
            rebuild: Rebuild::None,
            ..Feature::extended(vec![bore])
        }
        .loop_closed_by(down, Rebuild::Extend),
    ] {
        let done = run(&b, std::slice::from_ref(&f)).unwrap();
        let d = &done.body;
        assert!(done.report.skipped.is_empty());
        assert_eq!(d.faces().len(), b.faces().len() - 1);
        assert!(d.face(bore).is_none());
        assert_eq!(
            d.face(side).unwrap().surface(),
            b.face(side).unwrap().surface()
        );
        // The top rim is the one edge on a face alone.
        let lone: Vec<_> = d.edges().filter(|e| e.fins().count() == 1).collect();
        assert_eq!(lone.len(), 1);
        assert_eq!(lone[0].id(), up);
        let c = with_cx(|cx| scx_check::check(d, cx, scx_check::Scope::Full)).unwrap();
        assert!(c.is_clean(), "{:?} {:?}", c.list, c.undecided);
    }
}

/// A cylinder of `r` and height `h` on `frame` (its axis the frame's z, from its origin).
fn rod(origin: scx_num::vector3d::Point3, axis: Vec3, seam: Vec3, r: f64, h: f64) -> Brep {
    let frame = scx_num::frame::Frame::new(origin, axis, seam).unwrap();
    with_cx(|cx| scx_make::cylinder(&frame, mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The faces of `b` other than those `keep` says to keep.
fn faces_but(b: &Brep, keep: impl Fn(&scx_brep::Face<'_>) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter_map(|f| (!keep(&f)).then_some(f.id()))
        .collect()
}

/// The edge `b`'s faces `a` and `c` share.
fn shared(b: &Brep, a: FaceId, c: FaceId) -> EdgeId {
    loop_edge(b, a, c)
}

/// PF2133, PF2134: a plate taken off under a boss, the boss's foot (an inner loop of the
/// plate's top) closed by the plate's own patch (the pin's per-loop `FromOtherBrep`, the face
/// copied with that loop made its outer loop): the boss alone, its foot the top's plane. The
/// loop closed so for itself under a gap run on, and under a gap closed by the feature's own
/// patch; a loop capped under that gap (a per-loop type under a `FromOtherBrep` base) caps it
/// by the same plane; the gap closed by the feature's own body with no loops of its own (the
/// Boolean route) is the same boss.
#[test]
fn a_plate_off_under_a_boss_closes_the_boss_s_foot_by_its_own_top() {
    let plate = extrude(square(20.0), vec![], 2.0);
    let boss = rod(
        scx_num::vector3d::Point3::new(10.0, 10.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        3.0,
        6.0,
    );
    let b = union(&plate.body, &boss);
    close(vol(&b), 800.0 + 45.0 * PI);
    let is_boss = |f: &scx_brep::Face<'_>| {
        f.bounding_box().unwrap().max().z > 6.5
            || matches!(f.surface(), scx_surface::Surface::Cylinder(_))
    };
    let gone = faces_but(&b, is_boss);
    assert_eq!(gone.len(), 6);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let top = b
        .faces()
        .find(|f| {
            let x = f.bounding_box().unwrap();
            x.min().z > 1.5 && x.max().z < 2.5
        })
        .unwrap()
        .id();
    let foot = shared(&b, wall, top);
    let own = |base: Rebuild, lp: Rebuild| {
        Feature {
            rebuild: base,
            ..Feature::extended(gone.clone())
        }
        .loop_closed_by(foot, lp)
    };
    for f in [
        own(Rebuild::Extend, Rebuild::FromFeature),
        own(Rebuild::FromFeature, Rebuild::FromFeature),
        own(Rebuild::FromFeature, Rebuild::PlanarCap),
        Feature {
            rebuild: Rebuild::FromFeature,
            ..Feature::extended(gone.clone())
        },
    ] {
        let done = run(&b, &[f]).unwrap();
        assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
        close(vol(&done.body), 45.0 * PI);
        assert_eq!(done.body.faces().len(), 3);
        full_clean(&done.body);
    }
}

/// `∫∫` over the disc of radius `r` about the z axis of `h - sqrt(rr^2 - y^2)`: a vertical
/// rod of radius `r` from the top of a horizontal cylinder of radius `rr` along x up to `h`.
/// With `y = r sin t` the integrand is smooth and periodic, so the trapezoid rule converges
/// past double precision.
fn stub(r: f64, rr: f64, h: f64) -> f64 {
    let n = 4096;
    let dt = PI / f64::from(n);
    let mut sum = 0.0;
    for i in 0..n {
        let t = -PI / 2.0 + (f64::from(i) + 0.5) * dt;
        let (s, c) = scx_num::fmath::sin_cos(t);
        // the chord at y = r sin t is 2 r cos t long; dy = r cos t dt
        sum += 2.0 * r * c * (h - (rr * rr - r * r * s * s).sqrt()) * r * c;
    }
    sum * dt
}

/// PF2133 on a curved face: a rod of radius 5 along x taken off under a boss of radius 2
/// standing on it, the boss's foot (an inner loop of the rod's wall, a saddle) closed by the
/// rod's own cylinder: the stub above the rod, its foot on the cylinder. The foot lies in no
/// plane, so a cap there is refused as the pin's is.
#[test]
fn a_rod_off_under_a_boss_closes_the_boss_s_foot_on_its_own_cylinder() {
    let rod_b = rod(
        scx_num::vector3d::Point3::new(-10.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
        5.0,
        20.0,
    );
    let boss = rod(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
        2.0,
        9.0,
    );
    let b = union(&rod_b, &boss);
    let above = stub(2.0, 5.0, 9.0);
    close(vol(&b), 500.0 * PI + above);
    let is_boss = |f: &scx_brep::Face<'_>| {
        let x = f.bounding_box().unwrap();
        x.max().x < 2.5 && x.min().x > -2.5
    };
    let gone = faces_but(&b, is_boss);
    assert_eq!(gone.len(), 3);
    let wall = b
        .faces()
        .find(|f| {
            let x = f.bounding_box().unwrap();
            x.max().x > 9.5 && matches!(f.surface(), scx_surface::Surface::Cylinder(_))
        })
        .unwrap()
        .id();
    let side = b
        .faces()
        .find(|f| {
            let x = f.bounding_box().unwrap();
            is_boss(f)
                && matches!(f.surface(), scx_surface::Surface::Cylinder(_))
                && x.min().z < 6.0
        })
        .unwrap()
        .id();
    let foot = shared(&b, wall, side);
    for f in [
        Feature::extended(gone.clone()).loop_closed_by(foot, Rebuild::FromFeature),
        Feature {
            rebuild: Rebuild::FromFeature,
            ..Feature::extended(gone.clone())
        }
        .loop_closed_by(foot, Rebuild::FromFeature),
    ] {
        let done = run(&b, &[f]).unwrap();
        assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
        close(vol(&done.body), above);
        assert_eq!(done.body.faces().len(), 3);
        full_clean(&done.body);
    }
    let err = run(
        &b,
        &[Feature {
            rebuild: Rebuild::FromFeature,
            ..Feature::extended(gone.clone())
        }
        .loop_closed_by(foot, Rebuild::PlanarCap)],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopNotPlanar {
            faces: gone.clone()
        }))
    );
}

/// PF2134 step 2: a box taken off under a boss standing out of its edge (the boss's axis
/// `(0, 1, 1)/sqrt 2` through the middle of the top edge along x), the boss's foot a loop over
/// two feature faces, the top and the back, on the outer loop of each. The pin's per-loop
/// `FromOtherBrep` patch (`ext_surface_rebuild`): each face's plane extended, less the face, the
/// two cut by each other along the edge's line, the pieces on the foot kept: the boss's foot a
/// V on the two planes. Truth: over the disc of radius 3 across the axis, at `s` along
/// `(0, -1, 1)/sqrt 2`, the boss runs from `t = -|s|` to `t = 8` along the axis, so its volume
/// is `pi 9 8 + int |s| = 72 pi + 4 r^3 / 3 = 72 pi + 36`. The pin (ba1011fe0d) builds
/// 262.1946710584652, 4 faces; run on it refuses `NotEnclosed` (the boss's wall alone round
/// its foot, its band beyond open), capped `LoopNotPlanar`; scx the same. The
/// gap closed by the feature's own body with no loops of its own (the Boolean route) is the
/// same boss.
#[test]
fn a_box_off_under_a_boss_on_its_edge_closes_the_foot_on_both_faces_extended() {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let bx = extrude(square(20.0), vec![], 10.0);
    let axis = Vec3::new(0.0, s, s);
    let boss = rod(
        scx_num::vector3d::Point3::new(10.0, 20.0 - 4.0 * s, 10.0 - 4.0 * s),
        axis,
        Vec3::new(1.0, 0.0, 0.0),
        3.0,
        12.0,
    );
    let b = union(&bx.body, &boss);
    let truth = 72.0 * PI + 36.0;
    close(vol(&b), 4000.0 + truth);
    let is_boss = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap().max().y > 20.5;
    let gone = faces_but(&b, is_boss);
    assert_eq!(gone.len(), 6);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let foot = b
        .edges()
        .find(|e| {
            let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            fs.contains(&wall) && fs.iter().any(|f| gone.contains(f))
        })
        .unwrap()
        .id();
    for f in [
        Feature::extended(gone.clone()).loop_closed_by(foot, Rebuild::FromFeature),
        Feature {
            rebuild: Rebuild::FromFeature,
            ..Feature::extended(gone.clone())
        }
        .loop_closed_by(foot, Rebuild::FromFeature),
        // No loops of its own: the feature's own body taken off by the Boolean.
        Feature {
            rebuild: Rebuild::FromFeature,
            ..Feature::extended(gone.clone())
        },
    ] {
        let done = run(&b, &[f]).unwrap();
        assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
    let err = run(
        &b,
        &[Feature::extended(gone.clone()).loop_closed_by(foot, Rebuild::PlanarCap)],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopNotPlanar {
            faces: gone.clone()
        }))
    );
    // Run on, the boss's wall alone round its foot: its band beyond runs out open, as the pin's.
    assert_eq!(
        run(&b, &[Feature::extended(gone.clone())]).unwrap_err(),
        not_enclosed(&gone)
    );
}

/// The gap of `faces` refused as the pin's open piece (`NotEnclosed`).
fn not_enclosed(faces: &[FaceId]) -> LocalError {
    LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::GapDoesNotClose {
        faces: faces.to_vec(),
        why: NoClosure::NotEnclosed,
    }))
}

/// PF2134 step 2 on a curved face: a rod of radius 5 along x taken off under a boss of radius
/// 2 standing out of its rim at `(10, 0, 5)` (the boss's axis `(1, 0, 1)/sqrt 2`), the boss's
/// foot a loop over the rod's wall and its end, on the outer loop of each: the wall's ring a
/// cylinder band grown round and along, the end's a plane, cut by each other along the rim.
/// The boss alone; its volume is the union's less the rod's (the boss outside the rod), and the
/// pin's (ba1011fe0d) 87.0395484840678, 4 faces. Run on, the pin refuses `NotEnclosed`, capped
/// `LoopNotPlanar`.
#[test]
fn a_rod_off_under_a_boss_on_its_rim_closes_the_foot_on_the_wall_and_the_end() {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let rod_b = rod(
        scx_num::vector3d::Point3::new(-10.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
        5.0,
        20.0,
    );
    let boss = rod(
        scx_num::vector3d::Point3::new(10.0 - 3.0 * s, 0.0, 5.0 - 3.0 * s),
        Vec3::new(s, 0.0, s),
        Vec3::new(0.0, 1.0, 0.0),
        2.0,
        9.0,
    );
    let b = union(&rod_b, &boss);
    let out = vol(&b) - 500.0 * PI;
    let pin = 87.039_548_484_067_8;
    assert!((out - pin).abs() <= 1e-9 * pin, "{out} != {pin}");
    let is_boss = |f: &scx_brep::Face<'_>| {
        let x = f.bounding_box().unwrap();
        x.max().x > 10.5 || x.max().z > 5.5
    };
    let gone = faces_but(&b, is_boss);
    assert_eq!(gone.len(), 3);
    let wall = b
        .faces()
        .find(|f| is_boss(f) && matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let foot = b
        .edges()
        .find(|e| {
            let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
            fs.contains(&wall) && fs.iter().any(|f| gone.contains(f))
        })
        .unwrap()
        .id();
    for f in [
        Feature::extended(gone.clone()).loop_closed_by(foot, Rebuild::FromFeature),
        Feature {
            rebuild: Rebuild::FromFeature,
            ..Feature::extended(gone.clone())
        },
    ] {
        let done = run(&b, &[f]).unwrap();
        assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
        close(vol(&done.body), out);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
    // Run on, or capped, it refuses as the pin's.
    assert_eq!(
        run(&b, &[Feature::extended(gone.clone())]).unwrap_err(),
        not_enclosed(&gone)
    );
    let err = run(
        &b,
        &[Feature::extended(gone.clone()).loop_closed_by(foot, Rebuild::PlanarCap)],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::Delete(DeleteRefusal::LoopNotPlanar {
            faces: gone.clone()
        }))
    );
}

/// A cone standing on a drum, made in one turn about `z`: the drum of radius 8 from z 0 to 10,
/// the cone from radius `rb` at z 10 to `rt` at z `10 + h`, closed by a disc. The drum's faces
/// (its bottom, its wall and the ring at z 10) and the cone face.
fn cone_on_drum(rb: f64, rt: f64, h: f64) -> (Brep, Vec<FaceId>, FaceId) {
    let pts = [
        (0.0, 0.0),
        (8.0, 0.0),
        (8.0, 10.0),
        (rb, 10.0),
        (rt, 10.0 + h),
        (0.0, 10.0 + h),
    ];
    let p: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    let segs = (0..p.len())
        .map(|i| Segment::line(p[i], p[(i + 1) % p.len()]))
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let drum: Vec<FaceId> = b
        .faces()
        .filter(|f| f.bounding_box().unwrap().max().z < 10.5)
        .map(scx_brep::Face::id)
        .collect();
    let cone = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cone(_)))
        .unwrap()
        .id();
    (b, drum, cone)
}

/// The pin's `ext_surface_rebuild` on a cone alone round its whole turn (the drum under it
/// taken off, the gap the cone's foot circle): the pin extends the cone along its rulings, so the band beyond
/// the foot runs to the apex where the cone narrows that way, and widens without end the
/// other way. Pin (ba1011fe0d, the same cones on a 20 x 20 x 10 box): radius 2 to 4 over 4
/// builds 134.04128655312684 (the whole cone from its apex at z 6: 128 pi / 3), 3 faces;
/// radius 3 to 1 over 4 refuses `NotEnclosed` (extended by 12). Capped, both close by the disc.
/// Radius 2 to 4 over 40 the pin refuses `NotEnclosed` (extended by 8, short of the apex 40
/// below the foot); scx runs it on to the apex, as a ball's flat runs on to its pole (beyond
/// the pin): the cone from z -30 to 50, 1280 pi / 3.
#[test]
fn a_cone_alone_on_its_gap_runs_on_to_its_apex_or_is_not_enclosed() {
    for (rb, rt, h, truth) in [
        (2.0, 4.0, 4.0, 128.0 * PI / 3.0),
        (2.0, 4.0, 40.0, 1280.0 * PI / 3.0),
    ] {
        let (b, drum, cone) = cone_on_drum(rb, rt, h);
        assert_eq!(drum.len(), 3);
        let done = run(&b, &[Feature::extended(drum.clone())]).unwrap();
        close(vol(&done.body), truth);
        assert_eq!(class(&done.body), Class::Solid);
        assert_eq!(done.body.faces().len(), 2);
        assert!(done.body.face(cone).is_some());
        full_clean(&done.body);
    }
    let (b, drum, _) = cone_on_drum(3.0, 1.0, 4.0);
    assert_eq!(
        run(&b, &[Feature::extended(drum.clone())]).unwrap_err(),
        not_enclosed(&drum)
    );
    // Capped by the foot's plane: the frustum, pi h (rb^2 + rb rt + rt^2) / 3 (the pin's
    // 54.45427266222308 for this one).
    for (rb, rt) in [(3.0, 1.0), (2.0, 4.0)] {
        let (b, drum, _) = cone_on_drum(rb, rt, 4.0);
        let done = run(&b, &[Feature::capped(drum)]).unwrap();
        close(
            vol(&done.body),
            PI * 4.0 * (rb * rb + rb * rt + rt * rt) / 3.0,
        );
        full_clean(&done.body);
    }
}

/// A drum of radius `outer` from z 0 to 10 about `z`, made in one turn, with a hole through it
/// whose wall is turned from `wall` (from `(r10, 10)` down to `(r0, 0)`, in `(radius, z)`),
/// the wall's face, and the wall's rims on the top and on the bottom.
fn holed_drum(outer: f64, (r0, r10): (f64, f64), wall: Segment) -> (Brep, FaceId, [EdgeId; 2]) {
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(r0, 0.0), p(outer, 0.0)),
        Segment::line(p(outer, 0.0), p(outer, 10.0)),
        Segment::line(p(outer, 10.0), p(r10, 10.0)),
        wall,
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let hole = b
        .faces()
        .find(|f| {
            !matches!(
                f.surface(),
                scx_surface::Surface::Plane(_) | scx_surface::Surface::Cylinder(_)
            )
        })
        .unwrap()
        .id();
    let at = |z: f64| {
        b.faces()
            .find(|f| {
                let x = f.bounding_box().unwrap();
                x.min().z > z - 0.5 && x.max().z < z + 0.5
            })
            .unwrap()
            .id()
    };
    let rims = [loop_edge(&b, hole, at(10.0)), loop_edge(&b, hole, at(0.0))];
    (b, hole, rims)
}

/// PF2133: a hole round a sphere's or cone's whole turn, one rim closed by the hole's own patch
/// (the pin's per-loop `FromOtherBrep`): the pin's patch is the wall extended along its
/// meridians or rulings less itself, and the band beyond the rim runs to the pole, or to the
/// apex where the cone narrows that way, and closes there (`extended::own_pole`). Pin probe
/// (ba1011fe0d, the same walls through a 20 x 20 x 10 box): the sphere of radius 7 about the
/// middle, the bottom rim own and the top capped, builds 4079.587013890941 (the box and the
/// cap below it, height 2: 76 pi / 3), both rims own 4159.1740277818835 (both caps); the cone
/// from radius 1 at the bottom to 6 at the top (apex 2 below) builds 4002.094395102391 (the
/// tip, 2 pi / 3). The cone's top rim own (the band widening without end) the pin refuses
/// `TangentNeighbours` (its open piece's seam read as a tangent neighbour), scx `NotEnclosed`
/// as for a lone neighbour (`lone_turn`): both refuse. The cone from radius 13/6 to 23/6, its
/// apex 13 below the bottom, the pin refuses `NotEnclosed` (extended by 8.67, short of the
/// apex); scx runs on to the apex (beyond the pin, as a ball's flat runs on to its pole).
#[test]
fn a_hole_s_rim_closed_by_its_own_patch_runs_on_to_its_pole_or_apex() {
    let p = Point2::new;
    let r = 24f64.sqrt();
    let sphere = || {
        holed_drum(
            8.0,
            (r, r),
            Segment::arc(p(0.0, 5.0), p(r, 10.0), p(r, 0.0), Sense::Reversed),
        )
    };
    let drum = |outer: f64| PI * outer * outer * 10.0;
    let cap = 76.0 * PI / 3.0;
    let (b, hole, [up, down]) = sphere();
    for (f, truth, faces) in [
        (
            Feature::extended(vec![hole])
                .loop_closed_by(down, Rebuild::FromFeature)
                .loop_closed_by(up, Rebuild::PlanarCap),
            drum(8.0) + cap,
            4,
        ),
        (
            Feature::extended(vec![hole])
                .loop_closed_by(down, Rebuild::PlanarCap)
                .loop_closed_by(up, Rebuild::FromFeature),
            drum(8.0) + cap,
            4,
        ),
        (
            Feature::extended(vec![hole])
                .loop_closed_by(down, Rebuild::FromFeature)
                .loop_closed_by(up, Rebuild::FromFeature),
            drum(8.0) + 2.0 * cap,
            5,
        ),
    ] {
        let done = run(&b, &[f]).unwrap();
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), faces);
        full_clean(&done.body);
    }
    // The cones: the tip below the bottom rim, a third of its base times its height.
    let tip = |r0: f64, h: f64| PI * r0 * r0 * h / 3.0;
    for (r0, r10, outer, h) in [(1.0, 6.0, 12.0, 2.0), (13.0 / 6.0, 23.0 / 6.0, 8.0, 13.0)] {
        let (b, hole, [up, down]) =
            holed_drum(outer, (r0, r10), Segment::line(p(r10, 10.0), p(r0, 0.0)));
        let done = run(
            &b,
            &[Feature::extended(vec![hole])
                .loop_closed_by(down, Rebuild::FromFeature)
                .loop_closed_by(up, Rebuild::PlanarCap)],
        )
        .unwrap();
        close(vol(&done.body), drum(outer) + tip(r0, h));
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
        let err = run(
            &b,
            &[Feature::extended(vec![hole])
                .loop_closed_by(down, Rebuild::PlanarCap)
                .loop_closed_by(up, Rebuild::FromFeature)],
        )
        .unwrap_err();
        assert_eq!(err, not_enclosed(&[hole]));
    }
}

/// A drum of radius 8 from z 0 to 10 about `z`, made in one turn, its top rim grooved by a
/// torus tube of radius `r` about the circle of radius 8 at height `zt`, and its top face.
fn grooved_drum(zt: f64, r: f64) -> (Brep, FaceId) {
    let p = Point2::new;
    let top = 8.0 - (r * r - (10.0 - zt) * (10.0 - zt)).sqrt();
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
        Segment::line(p(8.0, 0.0), p(8.0, zt - r)),
        Segment::arc(p(8.0, zt), p(8.0, zt - r), p(top, 10.0), Sense::Reversed),
        Segment::line(p(top, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = scx_make::revolve(
        &region,
        &up,
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let lid = b
        .faces()
        .find(|f| f.bounding_box().unwrap().min().z > 9.5)
        .unwrap()
        .id();
    (b, lid)
}

/// The pin's `ext_surface_rebuild` on a ring torus alone round its whole turn (a drum's top rim
/// grooved by a tube, the top taken off, the gap the groove's top rim): the pin grows the tube's
/// direction only, and the band beyond the gap runs round the tube to the groove's other rim or
/// the extension's, an open piece. Pin (ba1011fe0d, the same drums, a cylinder less a torus):
/// tubes of radius 2 at heights 10 and 9 and of radius 1 at 10 refuse `NotEnclosed` (extended
/// by 24, 25.07 and 28; the drums 1869.4607886991835, 1784.8108868815814, 1973.2352757955032).
/// Was `NeighbourCount 1`. Capped by its own plane the top is the same body (the pin's too).
#[test]
fn a_torus_alone_round_its_gap_is_not_enclosed() {
    for (zt, r, v0) in [
        (10.0, 2.0, 1869.4607886991835),
        (9.0, 2.0, 1784.8108868815814),
        (10.0, 1.0, 1973.2352757955032),
    ] {
        let (b, lid) = grooved_drum(zt, r);
        close(vol(&b), v0);
        assert_eq!(b.faces().len(), 4);
        assert_eq!(
            run(&b, &[Feature::extended(vec![lid])]).unwrap_err(),
            not_enclosed(&[lid])
        );
        let done = run(&b, &[Feature::capped(vec![lid])]).unwrap();
        close(vol(&done.body), v0);
        full_clean(&done.body);
    }
}

/// The groove's torus face of [`grooved_drum`] and its two rims: on the top, on the wall.
fn groove_rims(b: &Brep, lid: FaceId) -> (FaceId, EdgeId, EdgeId) {
    let groove = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
        .unwrap()
        .id();
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    (
        groove,
        loop_edge(b, groove, lid),
        loop_edge(b, groove, wall),
    )
}

/// The section of [`grooved_drum`]'s tube (radius 2) left of the wall (`x = r - 8 <= 0`) and
/// below the top (`y = z - zt <= 10 - zt`): its area and first moment in `x`.
fn groove_section(zt: f64) -> (f64, f64) {
    let c: f64 = 10.0 - zt;
    let area = c / 2.0 * (4.0 - c * c).sqrt() + 2.0 * scx_num::fmath::asin(c / 2.0) + PI;
    let moment = -0.5 * ((4.0 * c - c * c * c / 3.0) + 16.0 / 3.0);
    (area, moment)
}

/// PF2133: the groove of [`grooved_drum`] deleted, its top rim closed by its own patch and the
/// wall run on (the pin's per-loop `FromOtherBrep` and `ExtendSurface`): the pin's patches,
/// joined and cut by each other, keep the band round the tube from the top rim to where it meets
/// the wall's line, and the wall run on up to it (`extended::own_band_run`). The body is the drum
/// and the tube's part inside the wall. Pin probe (ba1011fe0d, a cylinder less a torus): tube 2
/// at heights 10.5, 10.2, 10, 9.8, 9.5 and 9 builds 2195.3623842, 2169.3455436,
/// 2151.7778078957517, 2134.2100722, 2108.1932316 and 2067.1279060781494 (5 faces). Truth by
/// Pappus: the drum, plus the tube's section left of the wall and above the top.
#[test]
fn a_groove_s_top_rim_closed_by_its_own_patch_meets_the_wall_run_on() {
    for (zt, pin) in [
        (10.5, 2195.3623842),
        (10.2, 2169.3455436),
        (10.0, 2151.7778078957517),
        (9.8, 2134.2100722),
        (9.5, 2108.1932316),
        (9.0, 2067.1279060781494),
    ] {
        let (area, moment) = groove_section(zt);
        let truth = 640.0 * PI + 2.0 * PI * (8.0 * (2.0 * PI - area) + (-16.0 / 3.0 - moment));
        assert!((truth - pin).abs() < 1e-6, "{zt}: {truth} {pin}");
        let (b, lid) = grooved_drum(zt, 2.0);
        let (groove, top, wall) = groove_rims(&b, lid);
        let done = run(
            &b,
            &[Feature::extended(vec![groove])
                .loop_closed_by(top, Rebuild::FromFeature)
                .loop_closed_by(wall, Rebuild::Extend)],
        )
        .unwrap();
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
}

/// PF2133: the groove of [`grooved_drum`] deleted, its wall rim closed by its own patch and the
/// top run on: the band round the tube from the wall rim outward to where it meets the top's
/// plane, and the top grown out to it (`extended::own_band_run`). The body is the drum and the
/// tube's part outside the wall below the top. Pin probe (ba1011fe0d): tube 2 at heights 10.5,
/// 10.2 and 10 builds 2129.398982, 2162.7106008 and 2185.288129534044 (5 faces); at 9.8, 9.5
/// and 9, where the band passes the torus's outer equator (its `v` seam) before it meets the
/// plane, the pin refuses `NotEnclosed` (extended by 24.04, 24.25 and 25.07): scx builds the
/// closure there too (beyond the pin).
/// Truth by Pappus: the drum, plus the tube's section right of the wall and below the top (the
/// mirror of [`groove_section`]).
#[test]
fn a_groove_s_wall_rim_closed_by_its_own_patch_meets_the_top_run_on() {
    for (zt, pin) in [
        (10.5, Some(2129.398982)),
        (10.2, Some(2162.7106008)),
        (10.0, Some(2185.288129534044)),
        (9.8, None),
        (9.5, None),
        (9.0, None),
    ] {
        let (area, moment) = groove_section(zt);
        let truth = 640.0 * PI + 2.0 * PI * (8.0 * area - moment);
        if let Some(pin) = pin {
            assert!((truth - pin).abs() < 1e-6, "{zt}: {truth} {pin}");
        }
        let (b, lid) = grooved_drum(zt, 2.0);
        let (groove, top, wall) = groove_rims(&b, lid);
        let done = run(
            &b,
            &[Feature::extended(vec![groove])
                .loop_closed_by(top, Rebuild::Extend)
                .loop_closed_by(wall, Rebuild::FromFeature)],
        )
        .unwrap();
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
}

/// PF2133: a groove round a drum's top rim (a ring torus face round its whole turn about the
/// axis) deleted with both rims closed by its own patch (the pin's per-loop `FromOtherBrep`):
/// the pin's patch is the torus grown round the tube less the face, the rest of the tube from
/// one rim to the other, one piece over both cycles (`extended::own_band`). The body is the
/// drum and the whole tube together. Pin probe (ba1011fe0d, a cylinder less a torus, the
/// groove's face taken off, both rims `FromOtherBrep`): tube 2 about the rim circle at height
/// 10 builds 2501.115470368902, at height 9 2416.4655685513003. Truth by Pappus: the drum,
/// plus the tube (`2 pi 8 . 4 pi`), less the tube's part inside the drum (the tube's section
/// left of the wall and below the top, `x = r - 8 <= 0`, `y = z - zt <= 10 - zt`).
#[test]
fn a_groove_s_rims_both_closed_by_its_own_patch_are_the_whole_tube() {
    for (zt, pin) in [(10.0, 2501.115470368902), (9.0, 2416.4655685513003)] {
        let (area, moment) = groove_section(zt);
        let truth = 640.0 * PI + 64.0 * PI * PI - 2.0 * PI * (8.0 * area + moment);
        close(truth, pin);
        let (b, lid) = grooved_drum(zt, 2.0);
        let (groove, top, wall) = groove_rims(&b, lid);
        let done = run(
            &b,
            &[Feature::extended(vec![groove])
                .loop_closed_by(top, Rebuild::FromFeature)
                .loop_closed_by(wall, Rebuild::FromFeature)],
        )
        .unwrap();
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
}

/// Row PF8107: the box of what a groove's own patch adds is held in the frame the check of the
/// part's other faces reads. A post beside the drum with an arm over it, both a hole's breadth
/// clear of the whole tube, or both into it (the tube reaches out to 10 and up to 12): closed at
/// both rims, or at one with the neighbour at the other run on, the clear one builds as without the
/// post and the other is refused, as built and turned in space.
#[test]
fn a_groove_s_own_patch_is_not_run_into_a_post_however_the_part_is_turned() {
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;
    let block = |lo: [f64; 3], hi: [f64; 3]| {
        let f = scx_num::frame::Frame::new(lo.into(), Vec3::Z, Vec3::X).unwrap();
        let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
        scx_make::block(&f, size, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let turns = [
        Affine::rotation(Point3::ORIGIN, Vec3::X, std::f64::consts::FRAC_PI_4).unwrap(),
        Affine::rotation(
            Point3::new(10.0, -20.0, 30.0),
            Vec3::new(1.0, 2.0, 3.0),
            0.7,
        )
        .unwrap(),
    ];
    let ways = [
        (Rebuild::FromFeature, Rebuild::FromFeature),
        (Rebuild::FromFeature, Rebuild::Extend),
        (Rebuild::Extend, Rebuild::FromFeature),
    ];
    let (drum, _) = grooved_drum(10.0, 2.0);
    let mut wrong = Vec::new();
    for (post, arm, clear) in [(12.0, 12.5, true), (9.0, 11.0, false)] {
        let part = [
            block([5.0, -2.0, 0.0], [14.0, 2.0, 2.0]),
            block([post, -3.0, 0.0], [14.0, 3.0, 15.0]),
            block([4.0, -2.5, arm], [13.0, 2.5, 14.0]),
        ]
        .iter()
        .fold(drum.clone(), |a, b| union(&a, b));
        let lid = part
            .faces()
            .find(|f| {
                let b = f.bounding_box().unwrap();
                (b.min().z - 10.0).abs() < 1e-3 && (b.max().z - 10.0).abs() < 1e-3
            })
            .unwrap()
            .id();
        let (groove, top, wall) = groove_rims(&part, lid);
        for turn in [None].into_iter().chain(turns.map(Some)) {
            let part = turn.map_or_else(
                || part.clone(),
                |t| {
                    let mut d = part.edit();
                    d.transform(&t, &doc()).unwrap();
                    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
                },
            );
            for (at_top, at_wall) in ways {
                let feature = |g| {
                    Feature::extended(vec![g])
                        .loop_closed_by(top, at_top)
                        .loop_closed_by(wall, at_wall)
                };
                let added = run(&part, &[feature(groove)]).map(|d| vol(&d.body) - vol(&part));
                let alone = clear.then(|| {
                    let (b, lid) = grooved_drum(10.0, 2.0);
                    let (g, top, wall) = groove_rims(&b, lid);
                    let f = Feature::extended(vec![g])
                        .loop_closed_by(top, at_top)
                        .loop_closed_by(wall, at_wall);
                    vol(&run(&b, &[f]).unwrap().body) - vol(&b)
                });
                let ok = match (&added, alone) {
                    (Ok(v), Some(w)) => (v - w).abs() < 1e-6,
                    (Err(_), None) => true,
                    _ => false,
                };
                if !ok {
                    wrong.push((clear, turn.is_some(), at_top, at_wall, added));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row PF8107, the third body: a hole with a round wall (radius 7 about its middle) closed at its
/// top by its own ball run on over the pole, 2 over the drum's top at 12, and flat at its bottom. An
/// arm of a post beside the drum over it, half clear of the pole or 1 into the cap.
#[test]
fn a_hole_s_own_cap_is_not_run_into_a_post_however_the_part_is_turned() {
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;
    let block = |lo: [f64; 3], hi: [f64; 3]| {
        let f = scx_num::frame::Frame::new(lo.into(), Vec3::Z, Vec3::X).unwrap();
        let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
        scx_make::block(&f, size, &mut PlainCx::new().cx(&doc()))
            .unwrap()
            .body
    };
    let turns = [
        Affine::rotation(Point3::ORIGIN, Vec3::X, std::f64::consts::FRAC_PI_4).unwrap(),
        Affine::rotation(
            Point3::new(10.0, -20.0, 30.0),
            Vec3::new(1.0, 2.0, 3.0),
            0.7,
        )
        .unwrap(),
    ];
    let p = Point2::new;
    let r = 24f64.sqrt();
    let wall = Segment::arc(p(0.0, 5.0), p(r, 10.0), p(r, 0.0), Sense::Reversed);
    let (drum, _, _) = holed_drum(8.0, (r, r), wall);
    // the hole filled between its rims, and the cap over the top one
    let cap = 76.0 * PI / 3.0;
    let fill = PI * 343.0 * 4.0 / 3.0 - 2.0 * cap;
    let mut wrong = Vec::new();
    for (arm, clear) in [(12.5, true), (11.0, false)] {
        let part = [
            block([7.5, -2.0, 0.0], [14.0, 2.0, 2.0]),
            block([12.0, -3.0, 0.0], [14.0, 3.0, 15.0]),
            block([-2.0, -2.5, arm], [13.0, 2.5, 14.0]),
        ]
        .iter()
        .fold(drum.clone(), |a, b| union(&a, b));
        let hole = part
            .faces()
            .find(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
            .unwrap()
            .id();
        let flat = |z: f64| {
            part.faces()
                .find(|f| {
                    let b = f.bounding_box().unwrap();
                    (b.min().z - z).abs() < 1e-3 && (b.max().z - z).abs() < 1e-3
                })
                .unwrap()
                .id()
        };
        let up = loop_edge(&part, hole, flat(10.0));
        let down = loop_edge(&part, hole, flat(0.0));
        for turn in [None].into_iter().chain(turns.map(Some)) {
            let part = turn.map_or_else(
                || part.clone(),
                |t| {
                    let mut d = part.edit();
                    d.transform(&t, &doc()).unwrap();
                    d.finish(&doc()).map_err(|u| u.cause).unwrap().0
                },
            );
            let feature = Feature::extended(vec![hole])
                .loop_closed_by(up, Rebuild::FromFeature)
                .loop_closed_by(down, Rebuild::PlanarCap);
            let added = run(&part, &[feature]).map(|d| vol(&d.body) - vol(&part));
            let ok = match &added {
                Ok(v) => clear && (v - fill - cap).abs() < 1e-6,
                Err(_) => !clear,
            };
            if !ok {
                wrong.push((clear, turn.is_some(), added));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// One piece of a meridian section's boundary in (radius, height): a line, or an arc of the
/// circle about `c` of radius `r` from angle `t0` to `t1` (radians, signed sweep).
enum Mer {
    L(Point2, Point2),
    A(Point2, f64, f64, f64),
}

/// The volume of the solid of revolution about the height axis whose meridian section is
/// bounded by `path` (closed): Pappus by Green, `2 pi` times the closed integral of `r^2 / 2 dz`,
/// each piece integrated in closed form.
fn turned_volume(path: &[Mer]) -> f64 {
    let s = scx_num::fmath::sin;
    let mut m = 0.0;
    for p in path {
        m += match *p {
            Mer::L(a, b) => (b.y - a.y) / 6.0 * (a.x * a.x + a.x * b.x + b.x * b.x),
            Mer::A(c, r, t0, t1) => {
                let f = |t: f64| {
                    c.x * c.x * s(t)
                        + 2.0 * c.x * r * (t / 2.0 + s(2.0 * t) / 4.0)
                        + r * r * (s(t) - s(t) * s(t) * s(t) / 3.0)
                };
                r / 2.0 * (f(t1) - f(t0))
            }
        };
    }
    2.0 * PI * m.abs()
}

fn ang(c: Point2, p: Point2) -> f64 {
    scx_num::fmath::atan2(p.y - c.y, p.x - c.x)
}

/// The solid of revolution about z of the meridian section `segs` (x the radius, y the height).
fn revolved(segs: Vec<Segment>) -> Brep {
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let up = scx_num::frame::Frame::new(
        scx_num::vector3d::Point3::ORIGIN,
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

/// A frustum of a cone, radius `rb` at height 0 and `rt` at 10, grooved by a tube of radius 2
/// about the circle of the cone's radius at height `zt` (the tube's centre on the wall's line):
/// the section, the tube's centre, the wall's unit direction up, and the groove's top rim.
fn grooved_cone(rb: f64, rt: f64, zt: f64) -> (Brep, Point2, Point2, Point2) {
    let p = Point2::new;
    let rc = rb + (rt - rb) * zt / 10.0;
    let c = p(rc, zt);
    let len = scx_num::fmath::hypot(rt - rb, 10.0);
    let d = p((rt - rb) / len, 10.0 / len);
    let foot = p(rc - 2.0 * d.x, zt - 2.0 * d.y);
    let top = p(rc - (4.0 - (10.0 - zt) * (10.0 - zt)).sqrt(), 10.0);
    let b = revolved(vec![
        Segment::line(p(0.0, 0.0), p(rb, 0.0)),
        Segment::line(p(rb, 0.0), foot),
        Segment::arc(c, foot, top, Sense::Reversed),
        Segment::line(top, p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]);
    (b, c, d, top)
}

/// PF2133: a groove about a cone frustum's top rim deleted, its top rim closed by its own patch
/// and the cone run on: the band round the tube from the top rim to where it first meets the
/// cone's line, and the cone run on up to it (`extended::own_band_run`, a cone's meridian a
/// line through two of its points). Pin probe (ba1011fe0d, a cone less a torus, the top loop
/// `FromOtherBrep` and the wall's `ExtendSurface`): narrowing 9 to 7 at heights 10 and 9.5 builds
/// 2125.472128168419 and 2090.3188445357287, widening 7 to 9 builds 2204.6392779760167 and
/// 2151.834084527971 (5 faces). Truth by Pappus: the section of the frustum with the wall's line
/// run on to the tube, and the tube's arc from there back to the top rim.
#[test]
fn a_groove_s_top_rim_closed_by_its_own_patch_meets_a_cone_run_on() {
    let p = Point2::new;
    for (rb, rt, zt, pin) in [
        (9.0, 7.0, 10.0, 2125.472128168419),
        (9.0, 7.0, 9.5, 2090.3188445357287),
        (7.0, 9.0, 10.0, 2204.6392779760167),
        (7.0, 9.0, 9.5, 2151.834084527971),
    ] {
        let (b, c, d, top) = grooved_cone(rb, rt, zt);
        let q = p(c.x + 2.0 * d.x, c.y + 2.0 * d.y);
        let truth = turned_volume(&[
            Mer::L(p(0.0, 10.0), p(0.0, 0.0)),
            Mer::L(p(0.0, 0.0), p(rb, 0.0)),
            Mer::L(p(rb, 0.0), q),
            Mer::A(c, 2.0, ang(c, q), ang(c, top)),
            Mer::L(top, p(0.0, 10.0)),
        ]);
        assert!((truth - pin).abs() < 1e-6, "{rb} {zt}: {truth} {pin}");
        let (groove, top_rim, wall_rim) = cone_groove_rims(&b);
        let done = run(
            &b,
            &[Feature::extended(vec![groove])
                .loop_closed_by(top_rim, Rebuild::FromFeature)
                .loop_closed_by(wall_rim, Rebuild::Extend)],
        )
        .unwrap();
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
}

/// PF2133: the groove of [`grooved_cone`] deleted, its wall rim closed by its own patch and the
/// top run on (a plane neighbour, as LL12-2): the band from the wall rim outward round the tube
/// to the top's plane. Pin probe (ba1011fe0d): at height 10 narrowing 9 to 7 builds
/// 2158.331702003115 and widening 7 to 9 2237.498851810713 (5 faces); at 9.5 the band passes the
/// torus's outer equator (its `v` seam) before the plane and the pin refuses `NotEnclosed`
/// (extended by 20.65 and 27.85; `groove-own-patch-past-seam-refused`): scx builds the closure.
/// Truth by Pappus.
#[test]
fn a_cone_groove_s_wall_rim_closed_by_its_own_patch_meets_the_top_run_on() {
    let p = Point2::new;
    for (rb, rt, zt, pin) in [
        (9.0, 7.0, 10.0, Some(2158.331702003115)),
        (9.0, 7.0, 9.5, None),
        (7.0, 9.0, 10.0, Some(2237.498851810713)),
        (7.0, 9.0, 9.5, None),
    ] {
        let (b, c, d, _) = grooved_cone(rb, rt, zt);
        let foot = p(c.x - 2.0 * d.x, c.y - 2.0 * d.y);
        let out = p(c.x + (4.0 - (10.0 - zt) * (10.0 - zt)).sqrt(), 10.0);
        let truth = turned_volume(&[
            Mer::L(p(0.0, 0.0), p(rb, 0.0)),
            Mer::L(p(rb, 0.0), foot),
            Mer::A(c, 2.0, ang(c, foot), ang(c, out)),
            Mer::L(out, p(0.0, 10.0)),
            Mer::L(p(0.0, 10.0), p(0.0, 0.0)),
        ]);
        if let Some(pin) = pin {
            assert!((truth - pin).abs() < 1e-6, "{rb} {zt}: {truth} {pin}");
        }
        let (groove, top_rim, wall_rim) = cone_groove_rims(&b);
        let done = run(
            &b,
            &[Feature::extended(vec![groove])
                .loop_closed_by(top_rim, Rebuild::Extend)
                .loop_closed_by(wall_rim, Rebuild::FromFeature)],
        )
        .unwrap();
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
}

/// [`grooved_cone`]'s groove face and its rims on the top and on the cone.
fn cone_groove_rims(b: &Brep) -> (FaceId, EdgeId, EdgeId) {
    let lid = b
        .faces()
        .find(|f| f.bounding_box().unwrap().min().z > 9.99)
        .unwrap()
        .id();
    let groove = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
        .unwrap()
        .id();
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cone(_)))
        .unwrap()
        .id();
    (
        groove,
        loop_edge(b, groove, lid),
        loop_edge(b, groove, wall),
    )
}

/// Where the circles about `a` of radius `ra` and about `b` of radius `rb` meet: the point
/// nearer the axis and the one further out.
fn circles_meet(a: Point2, ra: f64, b: Point2, rb: f64) -> [Point2; 2] {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let d = scx_num::fmath::hypot(dx, dy);
    let (ux, uy) = (dx / d, dy / d);
    let m = (ra * ra - rb * rb + d * d) / (2.0 * d);
    let h = (ra * ra - m * m).sqrt();
    let (mx, my) = (a.x + ux * m, a.y + uy * m);
    let (p, q) = (
        Point2::new(mx - uy * h, my + ux * h),
        Point2::new(mx + uy * h, my - ux * h),
    );
    if p.x <= q.x { [p, q] } else { [q, p] }
}

/// A drum of radius 8 under a dome (the sphere of radius 10 about `(0, 4)`, its rim at height
/// 10), grooved by a tube of radius 2 about the circle of radius 8 at height `zt`: the body, and
/// the groove's rim on the dome.
fn grooved_dome(zt: f64) -> (Brep, Point2) {
    let p = Point2::new;
    let c = p(8.0, zt);
    let [rim, _] = circles_meet(c, 2.0, p(0.0, 4.0), 10.0);
    let b = revolved(vec![
        Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
        Segment::line(p(8.0, 0.0), p(8.0, zt - 2.0)),
        Segment::arc(c, p(8.0, zt - 2.0), rim, Sense::Reversed),
        Segment::arc(p(0.0, 4.0), rim, p(0.0, 14.0), Sense::Forward),
        Segment::line(p(0.0, 14.0), p(0.0, 0.0)),
    ]);
    (b, rim)
}

/// PF2133: the groove of [`grooved_dome`] deleted, one rim closed by its own patch and the
/// other run on. Wall rim own: the band from the wall rim outward round the tube to where it
/// first meets the sphere, and the dome run on down to it (`extended::own_band_run`, a
/// sphere's meridian the circle about its centre). Dome rim own: the band from the dome's rim
/// round the tube to the wall's line, and the wall run on up to it (a cylinder neighbour, as
/// LL12-2, the own rim on a sphere). Pin probe (ba1011fe0d, a cylinder cut by a sphere less a
/// torus): wall own at heights 10 and 9.5 builds 2506.87381335286 and 2537.056042908734, dome
/// own 2513.508756145481 and 2485.430228427575 (5 faces). Truth by Pappus.
#[test]
fn a_dome_groove_s_rim_closed_by_its_own_patch_meets_the_other_run_on() {
    let p = Point2::new;
    let half = PI / 2.0;
    let o = p(0.0, 4.0);
    for (zt, wall_own, pin) in [
        (10.0, true, 2506.87381335286),
        (9.5, true, 2537.056042908734),
        (10.0, false, 2513.508756145481),
        (9.5, false, 2485.430228427575),
    ] {
        let (b, rim) = grooved_dome(zt);
        let c = p(8.0, zt);
        let truth = if wall_own {
            let [_, s] = circles_meet(c, 2.0, o, 10.0);
            turned_volume(&[
                Mer::L(p(0.0, 0.0), p(8.0, 0.0)),
                Mer::L(p(8.0, 0.0), p(8.0, zt - 2.0)),
                Mer::A(c, 2.0, -half, ang(c, s)),
                Mer::A(o, 10.0, ang(o, s), half),
                Mer::L(p(0.0, 14.0), p(0.0, 0.0)),
            ])
        } else {
            turned_volume(&[
                Mer::L(p(0.0, 0.0), p(8.0, 0.0)),
                Mer::L(p(8.0, 0.0), p(8.0, zt + 2.0)),
                Mer::A(c, 2.0, half, ang(c, rim)),
                Mer::A(o, 10.0, ang(o, rim), half),
                Mer::L(p(0.0, 14.0), p(0.0, 0.0)),
            ])
        };
        assert!((truth - pin).abs() < 1e-6, "{zt} {wall_own}: {truth} {pin}");
        let face = |pick: &dyn Fn(&scx_surface::Surface) -> bool| {
            b.faces().find(|f| pick(f.surface())).unwrap().id()
        };
        let groove = face(&|s| matches!(s, scx_surface::Surface::Torus(_)));
        let dome = face(&|s| matches!(s, scx_surface::Surface::Sphere(_)));
        let wall = face(&|s| matches!(s, scx_surface::Surface::Cylinder(_)));
        let (on_dome, on_wall) = (loop_edge(&b, groove, dome), loop_edge(&b, groove, wall));
        let (d, w) = if wall_own {
            (Rebuild::Extend, Rebuild::FromFeature)
        } else {
            (Rebuild::FromFeature, Rebuild::Extend)
        };
        let done = run(
            &b,
            &[Feature::extended(vec![groove])
                .loop_closed_by(on_dome, d)
                .loop_closed_by(on_wall, w)],
        )
        .unwrap();
        close(vol(&done.body), truth);
        assert_eq!(done.body.faces().len(), 4);
        full_clean(&done.body);
    }
}

/// PF2133: the groove of [`grooved_drum`] deleted, one rim closed by its own patch and the other
/// capped by its plane. Neither closes: the top rim's disc spans only the drum's top inside the
/// groove, where the band from the wall rim round the tube never comes back (it meets the top's
/// plane outside the drum), and the wall rim's disc lies across the drum's inside, where the
/// band from the top rim round the tube is the rest of the tube. The pin (ba1011fe0d, a
/// cylinder less a torus, heights 10, 9 and 10.5) refuses every one: top capped and wall own
/// `TangentNeighbours` (within 0.5 degrees), top own and wall capped `NotEnclosed` (extended by
/// 24, 25.07 and 24.25). scx refuses them unsupported (`LoopRebuild`), the body unchanged.
#[test]
fn a_groove_s_rim_closed_by_its_own_patch_with_the_other_capped_is_refused() {
    for zt in [10.0, 9.0, 10.5] {
        for (t, w) in [
            (Rebuild::PlanarCap, Rebuild::FromFeature),
            (Rebuild::FromFeature, Rebuild::PlanarCap),
        ] {
            let (b, lid) = grooved_drum(zt, 2.0);
            let (groove, top, wall) = groove_rims(&b, lid);
            let e = run(
                &b,
                &[Feature::extended(vec![groove])
                    .loop_closed_by(top, t)
                    .loop_closed_by(wall, w)],
            )
            .unwrap_err();
            assert!(
                matches!(e, LocalError::Unsupported(_)) && format!("{e:?}").contains("LoopRebuild"),
                "{zt} {t:?} {w:?}: {e:?}"
            );
        }
    }
}

/// A drum of radius 8 and height 7 waisted by a ring torus (major 11, minor 4, its centre circle
/// at height 5: the wall is the torus's inner side from height `5 - sqrt 7` up), grooved by a
/// tube of radius 1 about the top rim circle (radius `11 - sqrt 12`, on the waist): the body,
/// the tube's centre, the wall's foot on the waist, and the groove's rims on the waist (`W`,
/// below) and on the top (`T`); `Q` the tube's other meeting with the waist (above).
fn waisted_drum() -> (Brep, Point2, Point2, [Point2; 3]) {
    let p = Point2::new;
    let o = p(11.0, 5.0);
    let c = p(11.0 - 12.0_f64.sqrt(), 7.0);
    let foot = p(8.0, 5.0 - 7.0_f64.sqrt());
    let [a, b] = circles_meet(c, 1.0, o, 4.0);
    let (w, q) = if a.y < b.y { (a, b) } else { (b, a) };
    let t = p(c.x - 1.0, 7.0);
    let body = revolved(vec![
        Segment::line(p(0.0, 0.0), p(8.0, 0.0)),
        Segment::line(p(8.0, 0.0), foot),
        Segment::arc(o, foot, w, Sense::Reversed),
        Segment::arc(c, w, t, Sense::Reversed),
        Segment::line(t, p(0.0, 7.0)),
        Segment::line(p(0.0, 7.0), p(0.0, 0.0)),
    ]);
    (body, c, foot, [w, t, q])
}

/// PF2133: the groove of [`waisted_drum`] deleted, one rim closed by its own patch and the other
/// run on. Top rim own: the band round the tube from the top rim over to where it meets the
/// waist's tube again (`Q`), and the waist run on up to it (`extended::own_band_run`, a coaxial
/// ring torus's meridian its tube's circle, its `v` run kept off the face's own span). Wall rim
/// own: the band from the wall rim outward round the tube to the top's plane (a plane
/// neighbour, as LL12-2), at the tube's outer equator. Pin probe (ba1011fe0d, a cylinder less
/// two tori): top own builds 1292.1177641934712, wall own 1291.7763271672209 (6 faces). Truth by
/// Pappus.
#[test]
fn a_waist_groove_s_rim_closed_by_its_own_patch_meets_the_other_run_on() {
    let p = Point2::new;
    let o = p(11.0, 5.0);
    let turn = |a: f64| a.rem_euclid(2.0 * PI);
    let (b, c, foot, [w, t, q]) = waisted_drum();
    for (top_own, pin) in [(true, 1292.1177641934712), (false, 1291.7763271672209)] {
        let truth = if top_own {
            turned_volume(&[
                Mer::L(p(0.0, 0.0), p(8.0, 0.0)),
                Mer::L(p(8.0, 0.0), foot),
                Mer::A(o, 4.0, turn(ang(o, foot)), turn(ang(o, q))),
                Mer::A(c, 1.0, ang(c, q), ang(c, t)),
                Mer::L(t, p(0.0, 7.0)),
                Mer::L(p(0.0, 7.0), p(0.0, 0.0)),
            ])
        } else {
            let out = p(c.x + 1.0, 7.0);
            turned_volume(&[
                Mer::L(p(0.0, 0.0), p(8.0, 0.0)),
                Mer::L(p(8.0, 0.0), foot),
                Mer::A(o, 4.0, turn(ang(o, foot)), turn(ang(o, w))),
                Mer::A(c, 1.0, ang(c, w), 0.0),
                Mer::L(out, p(0.0, 7.0)),
                Mer::L(p(0.0, 7.0), p(0.0, 0.0)),
            ])
        };
        assert!((truth - pin).abs() < 1e-6, "{top_own}: {truth} {pin}");
        let tori: Vec<_> = b
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Torus(_)))
            .map(|f| (f.id(), f.bounding_box().unwrap().max().z))
            .collect();
        // The groove reaches the top (height 7); the waist stays below the tube.
        let groove = tori.iter().find(|f| f.1 > 6.99).unwrap().0;
        let waist = tori.iter().find(|f| f.1 <= 6.99).unwrap().0;
        let lid = b
            .faces()
            .find(|f| f.bounding_box().unwrap().min().z > 6.99)
            .unwrap()
            .id();
        let (on_top, on_waist) = (loop_edge(&b, groove, lid), loop_edge(&b, groove, waist));
        let (tr, wr) = if top_own {
            (Rebuild::FromFeature, Rebuild::Extend)
        } else {
            (Rebuild::Extend, Rebuild::FromFeature)
        };
        let done = run(
            &b,
            &[Feature::extended(vec![groove])
                .loop_closed_by(on_top, tr)
                .loop_closed_by(on_waist, wr)],
        )
        .unwrap();
        close(vol(&done.body), truth);
        full_clean(&done.body);
    }
}

/// A box `x0..x1`, `y0..y1`, `z0..z1`.
fn cuboid(x: (f64, f64), y: (f64, f64), z: (f64, f64)) -> Brep {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(x.0, y.0), p(x.1, y.0)),
        Segment::line(p(x.1, y.0), p(x.1, y.1)),
        Segment::line(p(x.1, y.1), p(x.0, y.1)),
        Segment::line(p(x.0, y.1), p(x.0, y.0)),
    ];
    scx_make::extrude(
        &Region::new(outer, vec![], doc().resolution()).unwrap(),
        &plain(),
        Span::new(mm(z.0), mm(z.1)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// PF2799: a 20 x 10 x 5 base with a 10 x 6 x 3 pad on its top (`x` 5 to 15, `y` 2 to 8),
/// and a slot 2 wide and 2 deep across the pad (`x` 9 to 11): the slot's three faces, and the
/// pad's six (its top in two pieces either side of the slot, its four walls).
fn slotted_pad() -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let base = cuboid((0.0, 20.0), (0.0, 10.0), (0.0, 5.0));
    let pad = cuboid((5.0, 15.0), (2.0, 8.0), (5.0, 8.0));
    let slot = cuboid((9.0, 11.0), (1.0, 9.0), (6.0, 9.0));
    let b = with_cx(|cx| {
        scx_boolean::boolean(
            &union(&base, &pad),
            &slot,
            scx_boolean::BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    close(vol(&b), 1000.0 + 180.0 - 24.0);
    let bx = |f: &scx_brep::Face<'_>| f.bounding_box().unwrap();
    let mut slot: Vec<FaceId> = b
        .faces()
        .filter(|f| bx(f).min().x > 8.9 && bx(f).max().x < 11.1 && bx(f).min().z > 5.9)
        .map(scx_brep::Face::id)
        .collect();
    slot.sort_unstable();
    let mut pad: Vec<FaceId> = b
        .faces()
        .filter(|f| bx(f).min().z > 4.9 && !slot.contains(&f.id()))
        .filter(|f| bx(f).max().z > 5.1)
        .map(scx_brep::Face::id)
        .collect();
    pad.sort_unstable();
    assert_eq!((slot.len(), pad.len()), (3, 6), "{slot:?} {pad:?}");
    (b, slot, pad)
}

/// PF2799 (docs/07 §12): the slot comes off first and its heal joins the pad's top across
/// it (one piece absorbs the other), so a face the pad was named by is gone; the pad still
/// comes off, by the faces its picks became, to the plain base (main kept it, `NoFace`).
/// The pad first ends the call as the pad alone does: with the slot still in it the pad
/// has two gap cycles, its foot and the slot's rim (`MixedLoops`, the deletion's own limit).
#[test]
fn a_feature_named_by_a_face_an_earlier_heal_joined_still_comes_off() {
    let (b, slot, pad) = slotted_pad();
    let fs = [
        Feature::extended(slot.clone()),
        Feature::extended(pad.clone()),
    ];
    let done = run(&b, &fs).unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    close(vol(&done.body), 1000.0);
    full_clean(&done.body);
    assert_eq!(done.body.faces().len(), 6);
    let alone = run(&b, &[Feature::extended(pad.clone())]).unwrap_err();
    assert!(
        matches!(
            alone,
            LocalError::Unsupported(scx_local::LocalCause::Delete(
                scx_local::DeleteUnsupported::MixedLoops { .. }
            ))
        ),
        "{alone:?}"
    );
    let first = run(&b, &[Feature::extended(pad), Feature::extended(slot)]).unwrap_err();
    assert_eq!(first, alone);
}

/// The face of `faces` whose box lies in `x` at most `hi` and `z` at least `lo`.
fn face_within(b: &Brep, faces: &[FaceId], hi: f64, lo: f64) -> FaceId {
    *faces
        .iter()
        .find(|&&f| {
            let bx = b.face(f).unwrap().bounding_box().unwrap();
            bx.max().x < hi && bx.min().z > lo
        })
        .unwrap()
}

/// PF2799: a feature named twice is one request; the second reading finds it taken off.
/// A pick the slot's heal joins to a face its feature is not named by (the pad's top left of
/// the slot, named without the piece right of it) has nothing that takes its place alone, and
/// a loop edge of the pad on the slot's rim goes with the slot: either refuses the call naming
/// the pick, never skipped or taken off past what was asked.
#[test]
fn a_pick_an_earlier_feature_took_is_honoured_or_named() {
    let (b, slot, pad) = slotted_pad();
    let done = run(
        &b,
        &[
            Feature::extended(slot.clone()),
            Feature::extended(slot.clone()),
        ],
    )
    .unwrap();
    assert!(done.report.skipped.is_empty());
    close(vol(&done.body), 1180.0);
    full_clean(&done.body);
    let left = face_within(&b, &pad, 9.1, 7.9);
    let right = *pad
        .iter()
        .find(|&&f| {
            let bx = b.face(f).unwrap().bounding_box().unwrap();
            bx.min().x > 10.9 && bx.min().z > 7.9
        })
        .unwrap();
    let part: Vec<FaceId> = pad.iter().copied().filter(|&f| f != right).collect();
    let err = run(
        &b,
        &[Feature::extended(slot.clone()), Feature::extended(part)],
    )
    .unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::PickTaken {
            feature: 1,
            pick: scx_brep::Entity::Face(left),
        })
    );
    let wall = face_within(&b, &slot, 9.1, 5.9);
    let rim = shared(&b, wall, left);
    let capped = Feature::extended(pad).loop_closed_by(rim, Rebuild::PlanarCap);
    let err = run(&b, &[Feature::extended(slot), capped]).unwrap_err();
    assert_eq!(
        err,
        LocalError::Refused(LocalRefusal::PickTaken {
            feature: 1,
            pick: scx_brep::Entity::Edge(rim),
        })
    );
}
