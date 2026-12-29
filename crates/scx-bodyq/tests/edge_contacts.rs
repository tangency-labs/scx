// Written for solidcorex. Apache-2.0.
//! `side_edges`, `edges_on_faces` and `flush_edges` (the pin's #23816) between boxes: a T, a lap
//! and a butt joint, each found where it is with its faces, run and gap checked by hand (closed
//! forms of the boxes' sizes); a gap, an overlap and the reach; the order of the bodies changing
//! nothing but the order of the fields; a narrow face and a narrow hole on a long edge; a plate
//! leaning on its edge; faces at two heights not flush; a pair at the edge of the reach found in
//! neither order. Then `open_stretches` (the pin's #24184 and its #24198 follow-up): each
//! contact's air direction, a third part standing on a corner or lying over a butt joint cutting
//! its run, a run passing a body closer than the tolerance asked but clear of it kept whole, an
//! air direction of any finite size, a blocker thinner than the tolerance cutting the run and one
//! beside it leaving it whole, a thin blocker in the corner of large parts, and the gap at a cut
//! end.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use scx_bodyq::{
    BodyqError, BodyqRefusal, ContactKind, EdgeContact, EdgeOnFace, FacePlane, FlushArcs,
    FlushEdges, OpenStretch, SideArc, SideEdge, contacts, edges_on_faces, flush_arcs, flush_edges,
    open_stretches, open_stretches_among, side_arcs, side_edges,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, block, extrude, sphere};

const TOL: f64 = 1e-6;
const REACH: f64 = 5.0;

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (d, settings, stop) = (doc(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A box with its corner at `at` and the sides `size`.
fn make_box(at: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
    block(&frame, size.map(mm), &doc()).unwrap().body
}

fn sides(b: &Brep) -> Vec<SideEdge> {
    with_cx(|cx| side_edges(b, mm(TOL), cx)).unwrap()
}

/// The edges of `edges` lying on faces of `faces`.
fn on_faces(edges: &Brep, faces: &Brep, reach: f64) -> Vec<EdgeOnFace> {
    let s = sides(edges);
    with_cx(|cx| edges_on_faces(faces, &s, mm(reach), mm(TOL), cx)).unwrap()
}

fn flush(a: &Brep, b: &Brep, reach: f64) -> Vec<FlushEdges> {
    flush_edges(&sides(a), &sides(b), mm(reach), mm(TOL)).unwrap()
}

/// The length of a run along an axis (every run in these tests is): its largest coordinate change.
fn length(run: [Point3; 2]) -> f64 {
    let d = run[1] - run[0];
    d.x.abs().max(d.y.abs()).max(d.z.abs())
}

fn sorted_lengths(runs: impl Iterator<Item = [Point3; 2]>) -> Vec<f64> {
    let mut l: Vec<f64> = runs.map(length).collect();
    l.sort_by(f64::total_cmp);
    l
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}

/// A 60 x 60 x 5 base and an 8 mm plate standing on it, its foot at `z`.
fn t_joint(z: f64) -> (Brep, Brep) {
    (
        make_box([-30.0, -30.0, -5.0], [60.0, 60.0, 5.0]),
        make_box([-4.0, -20.0, z], [8.0, 40.0, 40.0]),
    )
}

#[test]
fn a_standing_plates_foot_edges_lie_on_the_base_in_four_inside_corners() {
    let (base, plate) = t_joint(0.0);
    let found = on_faces(&plate, &base, REACH);
    assert_eq!(found.len(), 4, "{found:?}");
    for (got, want) in sorted_lengths(found.iter().map(|j| j.run))
        .into_iter()
        .zip([8.0, 8.0, 40.0, 40.0])
    {
        close(got, want);
    }
    assert!(
        found.iter().all(|j| j.face == found[0].face),
        "all on the base's top face"
    );
    found.iter().flat_map(|j| j.gap).for_each(|g| close(g, 0.0));
    assert!(
        on_faces(&base, &plate, REACH).is_empty(),
        "the base's edges lie on no face of the plate"
    );
    assert!(flush(&base, &plate, REACH).is_empty());
}

#[test]
fn a_gap_and_an_overlap_are_measured_and_the_reach_is_kept() {
    for (z, want) in [(1.0, 1.0), (-0.3, -0.3)] {
        let (base, plate) = t_joint(z);
        let found = on_faces(&plate, &base, REACH);
        assert_eq!(found.len(), 4, "foot at {z}: {found:?}");
        found
            .iter()
            .flat_map(|j| j.gap)
            .for_each(|g| close(g, want));
    }
    let (base, plate) = t_joint(1.0);
    assert!(on_faces(&plate, &base, 0.5).is_empty());
    let (base, plate) = t_joint(10.0);
    assert!(on_faces(&plate, &base, REACH).is_empty());
}

#[test]
fn a_lap_has_an_inside_corner_each_way_and_two_flush_sides() {
    let lower = make_box([0.0, 0.0, 0.0], [60.0, 40.0, 3.0]);
    let upper = make_box([40.0, 0.0, 3.0], [60.0, 40.0, 3.0]);
    let down = on_faces(&upper, &lower, REACH);
    let up = on_faces(&lower, &upper, REACH);
    assert_eq!((down.len(), up.len()), (1, 1), "{down:?} {up:?}");
    close(length(down[0].run), 40.0);
    close(length(up[0].run), 40.0);
    let found = flush(&lower, &upper, REACH);
    assert_eq!(found.len(), 2, "{found:?}");
    for j in &found {
        close(length(j.run), 20.0);
    }
    // The order of the bodies changes nothing but the order of the fields.
    let swapped = flush(&upper, &lower, REACH);
    assert_eq!(swapped.len(), 2);
    for j in &found {
        assert!(swapped
            .iter()
            .any(|k| k.edges == [j.edges[1], j.edges[0]] && k.flush == [j.flush[1], j.flush[0]]));
    }
}

#[test]
fn a_butt_joint_is_flush_on_both_faces_across_its_gap() {
    let left = make_box([0.0, 0.0, 0.0], [50.0, 40.0, 5.0]);
    let right = make_box([52.0, 0.0, 0.0], [48.0, 40.0, 5.0]);
    let found = flush(&left, &right, REACH);
    for (got, want) in sorted_lengths(found.iter().map(|j| j.run))
        .into_iter()
        .zip([5.0, 5.0, 40.0, 40.0])
    {
        close(got, want);
    }
    assert_eq!(found.len(), 4, "{found:?}");
    found.iter().flat_map(|j| j.gap).for_each(|g| close(g, 2.0));
    assert!(flush(&left, &right, 1.5).is_empty());
    assert!(on_faces(&left, &right, REACH).is_empty() && on_faces(&right, &left, REACH).is_empty());
}

#[test]
fn a_reach_or_tolerance_that_is_not_usable_is_refused() {
    let (base, plate) = t_joint(0.0);
    fn bad<T>(r: Result<T, BodyqError>) -> bool {
        matches!(r, Err(BodyqError::Refused(BodyqRefusal::Tolerance)))
    }
    assert!(bad(with_cx(|cx| side_edges(&plate, mm(0.0), cx))));
    assert!(bad(with_cx(|cx| side_edges(&plate, mm(f64::NAN), cx))));
    let s = sides(&plate);
    for reach in [f64::NAN, -1.0, f64::INFINITY] {
        assert!(bad(with_cx(|cx| edges_on_faces(
            &base,
            &s,
            mm(reach),
            mm(TOL),
            cx
        ))));
        assert!(bad(flush_edges(&s, &s, mm(reach), mm(TOL))));
    }
    // A reach of 0 is a usable one: only what lies on the plane.
    let found = with_cx(|cx| edges_on_faces(&base, &s, mm(0.0), mm(TOL), cx)).unwrap();
    assert_eq!(found.len(), 4);
}

#[test]
fn a_face_narrower_than_a_long_edges_tenth_is_found_under_it() {
    // A 320 mm plate standing across a 2 mm bar: its two long foot edges lie on the bar's top
    // over x 4..6 only, between where even tests every 10 mm would look.
    let bar = make_box([4.0, -20.0, 0.0], [2.0, 40.0, 1.0]);
    let plate = make_box([0.0, -1.0, 1.0], [320.0, 2.0, 40.0]);
    let found = on_faces(&plate, &bar, REACH);
    assert_eq!(found.len(), 2, "{found:?}");
    for j in &found {
        close(length(j.run), 2.0);
        close(j.run[0].x.min(j.run[1].x), 4.0);
        j.gap.iter().for_each(|&g| close(g, 0.0));
    }
}

#[test]
fn a_narrow_hole_under_an_edge_splits_its_run_in_two() {
    // A base 60 x 60 x 5 with a 0.6 mm slot (x 0.3 to 0.9, y -10 to 10) through it, a plate
    // across the slot: the plate's long foot edges (x -20..20) cross the slot, so each runs in
    // two stretches, 20.3 and 19.1 long: the slot takes 0.6 out of 40 and the piece to its
    // left is 20.3 long.
    let res = doc().resolution();
    let rect = |x0: f64, y0: f64, x1: f64, y1: f64| {
        let p = |x: f64, y: f64| Point2::new(x, y);
        let c = [p(x0, y0), p(x1, y0), p(x1, y1), p(x0, y1)];
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let hole = {
        let mut h = rect(0.3, -10.0, 0.9, 10.0);
        // Holes run clockwise.
        h.reverse();
        h.iter_mut().for_each(|s| *s = s.reversed());
        h
    };
    let region = Region::new(rect(-30.0, -30.0, 30.0, 30.0), vec![hole], res).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let base = extrude(&region, &frame, Span::new(mm(0.0), mm(5.0)), &doc())
        .unwrap()
        .body;
    let plate = make_box([-20.0, -4.0, 0.0], [40.0, 8.0, 40.0]);
    let found = on_faces(&plate, &base, REACH);
    let long: Vec<f64> = sorted_lengths(found.iter().map(|j| j.run))
        .into_iter()
        .filter(|&l| l > 9.0)
        .collect();
    assert_eq!(long.len(), 4, "{found:?}");
    for (got, want) in long.into_iter().zip([19.1, 19.1, 20.3, 20.3]) {
        close(got, want);
    }
}

#[test]
fn a_plate_leaning_on_its_edge_is_found_like_a_square_one() {
    // The plate turned 30 degrees about its foot edge on the x axis: only that edge touches.
    let base = make_box([-30.0, -30.0, -5.0], [60.0, 60.0, 5.0]);
    let plate = make_box([-20.0, 0.0, 0.0], [40.0, 8.0, 40.0]);
    let turn =
        Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::X, 30.0_f64.to_radians()).unwrap();
    let mut d = plate.edit();
    d.transform(&turn, &doc()).unwrap();
    let plate = d.finish(&doc()).unwrap().0;
    let found = on_faces(&plate, &base, 1.0);
    assert_eq!(found.len(), 1, "{found:?}");
    close(length(found[0].run), 40.0);
    found[0].gap.iter().for_each(|&g| close(g, 0.0));
}

#[test]
fn faces_at_two_heights_are_not_flush() {
    // The butt joint's right plate raised 1 mm: only the side faces stay flush, over z 1..5.
    let left = make_box([0.0, 0.0, 0.0], [50.0, 40.0, 5.0]);
    let right = make_box([52.0, 0.0, 1.0], [48.0, 40.0, 5.0]);
    let found = flush(&left, &right, REACH);
    assert_eq!(found.len(), 2, "{found:?}");
    for j in &found {
        close(length(j.run), 4.0);
    }
}

/// A side edge from `ends[0]` to `ends[1]`, its facing face's normal `facing`, its other face's
/// `flush` (only `flush_edges` reads these).
fn side(id: u32, ends: [[f64; 3]; 2], facing: [f64; 3], flush: [f64; 3]) -> SideEdge {
    let p = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
    let plane = |normal: [f64; 3]| FacePlane {
        point: p(ends[0]),
        normal: Vec3::new(normal[0], normal[1], normal[2])
            .normalized()
            .unwrap(),
    };
    let up = Vec3::Z.normalized().unwrap();
    SideEdge {
        edge: EdgeId::from_raw(id),
        ends: ends.map(p),
        faces: [
            (FaceId::from_raw(2 * id), plane(facing)),
            (FaceId::from_raw(2 * id + 1), plane(flush)),
        ],
        inward: [up; 2],
    }
}

#[test]
fn a_pair_at_the_edge_of_the_reach_is_kept_in_both_orders_or_in_neither() {
    // The pin's pair (a review of #23816): measured from a, the far ends are 2.000 apart; from
    // b, 1.990.
    let a = [side(
        1,
        [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    )];
    let b = [side(
        2,
        [[0.0, 1.0, 0.0], [10.0, 2.0, 0.0]],
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
    )];
    for (reach, want) in [(1.995, 0), (2.5, 1)] {
        let (ab, ba) = (
            flush_edges(&a, &b, mm(reach), mm(TOL)).unwrap(),
            flush_edges(&b, &a, mm(reach), mm(TOL)).unwrap(),
        );
        assert_eq!(
            (ab.len(), ba.len()),
            (want, want),
            "reach {reach}: {ab:?} {ba:?}"
        );
    }
}

/// Two edges on one line, the faces beside them both through it: flush when both face +z, not
/// when one is turned 10 degrees about the edge (pin #23935's test; the height check alone
/// passes the turned face, so this proves the angle check).
#[test]
fn faces_meeting_at_an_angle_on_one_edge_are_not_flush() {
    let edge = [[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]];
    let a = [side(1, edge, [0.0, 1.0, 0.0], [0.0, 0.0, 1.0])];
    let level = [side(2, edge, [0.0, -1.0, 0.0], [0.0, 0.0, 1.0])];
    let turned = [side(
        2,
        edge,
        [0.0, -1.0, 0.0],
        [0.0, 0.173_648_177_666_930_3, 0.984_807_753_012_208],
    )];
    let f = |x: &[SideEdge], y: &[SideEdge]| flush_edges(x, y, mm(REACH), mm(TOL)).unwrap();
    assert_eq!(f(&a, &level).len(), 1);
    assert!(f(&a, &turned).is_empty());
    assert!(f(&turned, &a).is_empty());
}

/// A flush face must be parallel to its neighbour's (the pin's follow-up commit): two plates
/// side by side whose side faces lean 1 degree from each other are not flush, the same plates
/// square are.
#[test]
fn flush_faces_must_be_parallel() {
    let tilted = |deg: f64| {
        let left = make_box([0.0, 0.0, 0.0], [50.0, 40.0, 5.0]);
        let right = make_box([52.0, 0.0, 0.0], [48.0, 40.0, 5.0]);
        let turn =
            Affine::rotation(Point3::new(52.0, 0.0, 0.0), Vec3::Y, deg.to_radians()).unwrap();
        let mut d = right.edit();
        d.transform(&turn, &doc()).unwrap();
        (left, d.finish(&doc()).unwrap().0)
    };
    let (l, r) = tilted(0.0);
    assert_eq!(flush(&l, &r, REACH).len(), 4);
    let (l, r) = tilted(1.0);
    assert!(flush(&l, &r, REACH).len() < 4);
}

/// The stretches of `run` that `body` leaves open.
fn open(body: &Brep, run: [Point3; 2], gap: [f64; 2], air: Vec3, tol: f64) -> Vec<OpenStretch> {
    with_cx(|cx| open_stretches(body, run, gap, air, mm(tol), cx)).unwrap()
}

/// A wall 120 x 10 x 80 standing on a base, and a plate 10 x 40 x 80 standing on the base
/// against the wall's front face, its foot across the wall's front corner at x -5..5.
fn wall_and_plate() -> (Brep, Brep, Brep) {
    (
        make_box([-60.0, -60.0, -10.0], [120.0, 120.0, 10.0]),
        make_box([-60.0, 0.0, 0.0], [120.0, 10.0, 80.0]),
        make_box([-5.0, 10.0, 0.0], [10.0, 40.0, 80.0]),
    )
}

/// The corner of the wall on the base whose run lies at `y`.
fn corner_at(found: &[EdgeOnFace], y: f64) -> EdgeOnFace {
    *found
        .iter()
        .find(|j| j.run.iter().all(|p| (p.y - y).abs() < 1e-6))
        .unwrap()
}

/// The front corner of the wall on the base (`wall_and_plate`): the wall's foot edge at y 10.
fn front_corner() -> EdgeOnFace {
    let (base, wall, _) = wall_and_plate();
    corner_at(&on_faces(&wall, &base, REACH), 10.0)
}

/// The stretches' extents along x, in order.
fn xs(open: &[OpenStretch]) -> Vec<[f64; 2]> {
    let mut v: Vec<[f64; 2]> = open
        .iter()
        .map(|o| {
            let [a, b] = o.run;
            [a.x.min(b.x), a.x.max(b.x)]
        })
        .collect();
    v.sort_by(|a, b| a[0].total_cmp(&b[0]));
    v
}

fn air(v: scx_num::vector3d::UnitVec3) -> Vec3 {
    *v
}

#[test]
fn a_corners_air_points_halfway_between_the_face_and_the_rising_face() {
    let front = front_corner();
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let a = air(front.air);
    for (got, want) in [a.x, a.y, a.z].into_iter().zip([0.0, h, h]) {
        close(got, want);
    }
}

#[test]
fn a_third_part_standing_on_a_corner_cuts_its_run_and_one_clear_of_it_does_not() {
    let (base, wall, plate) = wall_and_plate();
    let found = on_faces(&wall, &base, REACH);
    let front = corner_at(&found, 10.0);
    let got = open(&plate, front.run, front.gap, air(front.air), TOL);
    assert_eq!(got.len(), 2, "{got:?}");
    for (l, want) in sorted_lengths(got.iter().map(|o| o.run))
        .into_iter()
        .zip([55.0, 55.0])
    {
        close(l, want);
    }
    for o in &got {
        close((o.t[1] - o.t[0]) * 120.0, 55.0);
        assert!(
            o.run
                .iter()
                .all(|p| p.x <= -5.0 + 1e-6 || p.x >= 5.0 - 1e-6)
        );
    }
    let back = corner_at(&found, 0.0);
    let got = open(&plate, back.run, back.gap, air(back.air), TOL);
    assert_eq!(got.len(), 1, "{got:?}");
    close(got[0].t[0], 0.0);
    close(got[0].t[1], 1.0);
}

#[test]
fn a_part_lying_over_a_butt_joint_cuts_it_from_above() {
    let left = make_box([0.0, 0.0, 0.0], [50.0, 40.0, 5.0]);
    let right = make_box([52.0, 0.0, 0.0], [48.0, 40.0, 5.0]);
    let cover = make_box([40.0, 10.0, 5.0], [20.0, 10.0, 3.0]);
    let found = flush(&left, &right, REACH);
    let top = *found
        .iter()
        .find(|j| j.run.iter().all(|p| (p.z - 5.0).abs() < 1e-6) && length(j.run) > 39.0)
        .unwrap();
    let a = air(top.air);
    for (got, want) in [a.x, a.y, a.z].into_iter().zip([0.0, 0.0, 1.0]) {
        close(got, want);
    }
    let got = open(&cover, top.run, top.gap, a, TOL);
    assert_eq!(got.len(), 2, "{got:?}");
    for (l, want) in sorted_lengths(got.iter().map(|o| o.run))
        .into_iter()
        .zip([10.0, 20.0])
    {
        close(l, want);
    }
    let refused = with_cx(|cx| open_stretches(&cover, top.run, top.gap, a, mm(0.0), cx));
    assert!(matches!(
        refused,
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    ));
}

#[test]
fn a_run_passing_a_body_clear_of_it_is_open_however_close_the_tolerance_asked() {
    // The pin's case on #24184: a unit sphere, tol 0.01, the run 0.1 below the equator's plane
    // passes it 0.005 off at x = 0 (|(0, 1.005, -0.1)| > 1), closer than tol but clear of the
    // sphere: open all along.
    let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball = sphere(&frame, mm(1.0), &doc()).unwrap().body;
    let run = [
        Point3::new(-10.0, 1.005, -0.1),
        Point3::new(10.0, 1.005, -0.1),
    ];
    let got = open(&ball, run, [0.0, 0.0], Vec3::Z, 0.01);
    assert_eq!(got.len(), 1, "{got:?}");
    close(got[0].t[0], 0.0);
    close(got[0].t[1], 1.0);
}

#[test]
fn an_air_direction_counts_for_its_way_only_whatever_its_size() {
    let (_, _, plate) = wall_and_plate();
    let run = [Point3::new(-60.0, 10.0, 0.0), Point3::new(60.0, 10.0, 0.0)];
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let unit = open(&plate, run, [0.0, 0.0], Vec3::new(0.0, h, h), TOL);
    let huge = open(&plate, run, [0.0, 0.0], Vec3::new(0.0, 1e200, 1e200), TOL);
    assert_eq!((unit.len(), huge.len()), (2, 2), "{unit:?} {huge:?}");
    for (u, v) in unit.iter().zip(&huge) {
        close(u.t[0], v.t[0]);
        close(u.t[1], v.t[1]);
    }
    for bad in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(f64::NAN, 0.0, 1.0)] {
        assert!(matches!(
            with_cx(|cx| open_stretches(&plate, run, [0.0, 0.0], bad, mm(TOL), cx)),
            Err(BodyqError::Refused(
                BodyqRefusal::NoDirection | BodyqRefusal::NotFinite
            ))
        ));
    }
}

#[test]
fn a_blocker_thinner_than_the_tolerance_cuts_the_run_and_one_beside_it_does_not() {
    // The pin's case on #24184: a body thinner than tol in the corner must not be passed over
    // as a short piece; the same sliver standing 0.01 off the wall leaves the run whole.
    let front = front_corner();
    let tol = 1e-3;
    let sliver = make_box([0.0, 10.0, 0.0], [1e-4, 10.0, 10.0]);
    let x = xs(&open(&sliver, front.run, front.gap, air(front.air), tol));
    assert_eq!(x.len(), 2, "{x:?}");
    close(x[0][0], -60.0);
    close(x[0][1], 0.0);
    close(x[1][0], 1e-4);
    close(x[1][1], 60.0);
    let beside = make_box([0.0, 10.01, 0.0], [1e-4, 10.0, 10.0]);
    let x = xs(&open(&beside, front.run, front.gap, air(front.air), tol));
    assert_eq!(x.len(), 1, "{x:?}");
    close(x[0][0], -60.0);
    close(x[0][1], 60.0);
}

#[test]
fn a_thin_blocker_in_the_corner_of_large_parts_cuts_the_run() {
    // The pin's case on #24198: parts a million across take a tolerance near 1, and a blocker 1
    // wide and 3 high standing in their corner sits inside any standoff of 10 tol off the run.
    let base = make_box([-1e6, -1e6, -1e4], [2e6, 2e6, 1e4]);
    let wall = make_box([-1e6, 0.0, 0.0], [2e6, 1e4, 1e5]);
    let blocker = make_box([-0.5, 1e4, 0.0], [1.0, 3.0, 3.0]);
    let front = corner_at(&on_faces(&wall, &base, REACH), 1e4);
    let x = xs(&open(&blocker, front.run, front.gap, air(front.air), 1.0));
    assert_eq!(x.len(), 2, "{x:?}");
    close(x[0][1], -0.5);
    close(x[1][0], 0.5);
}

#[test]
fn a_cut_end_takes_the_runs_gap_along_it() {
    // The gap is linear along a straight contact: 1 at the run's start, 3 at its end; the plate
    // cuts the 120 long run at x -5 and 5.
    let (_, _, plate) = wall_and_plate();
    let front = front_corner();
    let [a, b] = front.run;
    let gap = if a.x < b.x { [1.0, 3.0] } else { [3.0, 1.0] };
    let got = open(&plate, front.run, gap, air(front.air), TOL);
    assert_eq!(got.len(), 2, "{got:?}");
    for o in &got {
        for (p, g) in o.run.iter().zip(o.gap) {
            close(g, 1.0 + 2.0 * (p.x + 60.0) / 120.0);
        }
    }
}

// side_arcs and flush_arcs (the pin's #27842): flush joints round a bend.

/// A ring sector about the z axis, radii `r0` to `r1`, from angle `a0` to `a1` (degrees,
/// counter-clockwise), `z` 0 to 5: a flange bent round the axis.
fn sector(r0: f64, r1: f64, a0: f64, a1: f64, z: f64) -> Brep {
    let at = |r: f64, a: f64| {
        let (s, c) = scx_num::fmath::sin_cos(a.to_radians());
        Point2::new(r * c, r * s)
    };
    let o = Point2::new(0.0, 0.0);
    let outer = vec![
        Segment::line(at(r0, a0), at(r1, a0)),
        Segment::arc(o, at(r1, a0), at(r1, a1), Sense::Forward),
        Segment::line(at(r1, a1), at(r0, a1)),
        Segment::arc(o, at(r0, a1), at(r0, a0), Sense::Reversed),
    ];
    let region = Region::new(outer, vec![], doc().resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    extrude(&region, &frame, Span::new(mm(0.0), mm(5.0)), &doc())
        .unwrap()
        .body
}

fn arcs(b: &Brep) -> Vec<SideArc> {
    side_arcs(b, mm(TOL)).unwrap()
}

fn flush_round(a: &Brep, b: &Brep, reach: f64) -> Vec<FlushArcs> {
    flush_arcs(&arcs(a), &arcs(b), mm(reach), mm(TOL)).unwrap()
}

#[test]
fn a_bent_flanges_arcs_are_read_with_their_faces_and_side() {
    let s = sector(10.0, 20.0, 0.0, 90.0, 0.0);
    let found = arcs(&s);
    // Top and bottom, outside and inside.
    assert_eq!(found.len(), 4, "{found:?}");
    for a in &found {
        let outside = a.radius > 15.0;
        close(a.radius, if outside { 20.0 } else { 10.0 });
        assert_eq!(a.convex, outside, "{a:?}");
        close(a.centre.x, 0.0);
        close(a.centre.y, 0.0);
        close(a.axis.z.abs(), 1.0);
        // the flat face is the top (z 5, normal up) or the bottom (z 0, normal down)
        let n = a.flat.1.normal;
        close(n.z.abs(), 1.0);
        close(a.mid.z, if n.z > 0.0 { 5.0 } else { 0.0 });
        close((a.mid - Point3::new(0.0, 0.0, a.mid.z)).length(), a.radius);
        assert_ne!(a.flat.0, a.round);
    }
    // a block's edges are lines: no arcs
    assert!(arcs(&make_box([0.0, 0.0, 0.0], [5.0, 5.0, 5.0])).is_empty());
    assert!(matches!(
        side_arcs(&s, mm(0.0)),
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    ));
}

#[test]
fn two_flanges_bent_together_are_flush_top_and_bottom_across_their_gap() {
    let inner = sector(10.0, 20.0, 0.0, 90.0, 0.0);
    let outer = sector(20.5, 30.0, 0.0, 90.0, 0.0);
    for (a, b) in [(&inner, &outer), (&outer, &inner)] {
        let found = flush_round(a, b, 1.0);
        assert_eq!(found.len(), 2, "{found:?}");
        let first_inner = std::ptr::eq(a, &inner);
        for j in &found {
            close(j.gap[0], 0.5);
            close(j.gap[1], 0.5);
            close(j.sweep, core::f64::consts::FRAC_PI_2);
            close(j.radius, if first_inner { 20.0 } else { 20.5 });
            // air: the flush faces' outward normal, up at the top, down at the bottom
            let z = if j.air.z > 0.0 { 5.0 } else { 0.0 };
            close(j.air.z.abs(), 1.0);
            // the run goes from its start round the axis to its end by the right-hand rule
            let [p, q] = j.run;
            close(p.z, z);
            close(q.z, z);
            let turn = (p - j.centre).cross(q - j.centre).dot(*j.axis);
            assert!(turn > 0.0, "{j:?}");
            let r = j.radius;
            let ends = [Point3::new(r, 0.0, z), Point3::new(0.0, r, z)];
            for e in [p, q] {
                assert!(
                    ends.iter().any(|w| (e - *w).length() < 1e-9),
                    "{e:?} not at an end of {ends:?}"
                );
            }
        }
    }
    // beyond reach, not flush (moved up 1), or two outsides facing the same way: none
    assert!(flush_round(&inner, &outer, 0.4).is_empty());
    assert!(flush_round(&inner, &sector(20.5, 30.0, 0.0, 90.0, 1.0), 1.0).is_empty());
    assert!(flush_round(&inner, &sector(10.0, 20.0, 0.0, 90.0, 0.0), 1.0).is_empty());
}

#[test]
fn flanges_bent_over_different_angles_share_the_stretch_they_both_turn_through() {
    let a = sector(10.0, 20.0, 0.0, 90.0, 0.0);
    let b = sector(20.0, 30.0, 45.0, 135.0, 0.0);
    let found = flush_round(&a, &b, 1.0);
    assert_eq!(found.len(), 2, "{found:?}");
    let (s45, c45) = scx_num::fmath::sin_cos(45f64.to_radians());
    for j in &found {
        close(j.gap[0], 0.0);
        close(j.sweep, core::f64::consts::FRAC_PI_4);
        let z = j.run[0].z;
        let ends = [
            Point3::new(20.0 * c45, 20.0 * s45, z),
            Point3::new(0.0, 20.0, z),
        ];
        for e in j.run {
            assert!(
                ends.iter().any(|w| (e - *w).length() < 1e-9),
                "{e:?} not at an end of {ends:?}"
            );
        }
    }
    // turned apart: no angle shared
    assert!(flush_round(&a, &sector(20.0, 30.0, 100.0, 170.0, 0.0), 1.0).is_empty());
}

/// The stretches two bends share, whichever way round they lie: each case is the two sectors'
/// angles and the angles they share, in either order of the bodies, on the top and on the
/// bottom. An arc is read from its own start, so one that begins before the other, one over
/// the angle 0, and two of more than half a turn (which share a stretch at each end) all need
/// the other arc a turn on or back.
#[test]
fn bends_share_their_angles_from_any_start() {
    let quarter = [0.0, 90.0];
    // an overlap of half the tolerance along the outside of the inner bend, and of twice it
    let sliver = (TOL / 20.0).to_degrees();
    type Turn = [f64; 2];
    let cases: [(Turn, Turn, Vec<Turn>); 10] = [
        (quarter, [45.0, 135.0], vec![[45.0, 90.0]]),
        (quarter, [30.0, 60.0], vec![[30.0, 60.0]]),
        (quarter, [315.0, 405.0], vec![[0.0, 45.0]]),
        ([350.0, 440.0], quarter, vec![[0.0, 80.0]]),
        ([200.0, 290.0], [250.0, 340.0], vec![[250.0, 290.0]]),
        // 270 degrees each, half a turn apart, and 350 each, their openings 10 wide
        (
            [0.0, 270.0],
            [180.0, 450.0],
            vec![[0.0, 90.0], [180.0, 270.0]],
        ),
        (
            [0.0, 350.0],
            [340.0, 690.0],
            vec![[0.0, 330.0], [340.0, 350.0]],
        ),
        // end to end, and past each other by less than the tolerance and by more
        (quarter, [90.0, 180.0], vec![]),
        (quarter, [90.0 - 0.5 * sliver, 180.0], vec![]),
        (
            quarter,
            [90.0 - 2.0 * sliver, 180.0],
            vec![[90.0 - 2.0 * sliver, 90.0]],
        ),
    ];
    for (inner, outer, want) in cases {
        let a = sector(10.0, 20.0, inner[0], inner[1], 0.0);
        let b = sector(20.5, 30.0, outer[0], outer[1], 0.0);
        for (first, second, r) in [(&a, &b, 20.0), (&b, &a, 20.5)] {
            let found = flush_round(first, second, 1.0);
            let what = format!("{inner:?} {outer:?} {r}: {found:?}");
            for z in [0.0, 5.0] {
                let on: Vec<_> = found
                    .iter()
                    .filter(|j| (j.run[0].z - z).abs() < 1e-9)
                    .collect();
                assert_eq!(on.len(), want.len(), "{what}");
                for w in &want {
                    let ends = w.map(|t| {
                        let (s, c) = scx_num::fmath::sin_cos(t.to_radians());
                        Point3::new(r * c, r * s, z)
                    });
                    let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
                    let run = on.iter().find(|j| {
                        // the run goes up in angle about its own axis
                        let [p, q] = if j.axis.z > 0.0 {
                            ends
                        } else {
                            [ends[1], ends[0]]
                        };
                        near(j.run[0], p) && near(j.run[1], q)
                    });
                    let run = run.unwrap_or_else(|| panic!("no {w:?} at {z}: {what}"));
                    // closer than `close`: the sliver's whole sweep is 1e-6
                    let sweep = (w[1] - w[0]).to_radians();
                    assert!((run.sweep - sweep).abs() < 1e-12, "{sweep}: {what}");
                    close(run.gap[0], 0.5);
                }
            }
            assert_eq!(found.len(), 2 * want.len(), "{what}");
        }
    }
}

// contacts and open_stretches_among (the pin's #27333): every contact of two parts, and a run
// cut by several others in turn.

fn all_contacts(a: &Brep, b: &Brep) -> Vec<EdgeContact> {
    with_cx(|cx| contacts([a, b], mm(REACH), mm(TOL), cx)).unwrap()
}

#[test]
fn a_standing_plates_contacts_are_its_four_inside_corners_from_either_side() {
    let (base, plate) = t_joint(0.0);
    for (order, plate_at) in [([&base, &plate], 1), ([&plate, &base], 0)] {
        let found = all_contacts(order[0], order[1]);
        assert_eq!(found.len(), 4, "{found:?}");
        for c in &found {
            assert_eq!(c.kind, ContactKind::InsideCorner);
            assert_eq!(c.arc, None);
            // on the base's face, rising up the plate's, along the plate's edge
            assert_eq!(c.faces[0].0, 1 - plate_at);
            assert_eq!(c.faces[1].0, plate_at);
            assert_eq!(c.edge.0, plate_at);
            c.gap.iter().for_each(|&g| close(g, 0.0));
        }
    }
}

#[test]
fn a_corner_along_an_edge_of_each_plate_is_given_once() {
    // A plate lying flat and one standing on the end of it, outside it, meeting along one
    // line: two inside corners, one above the lying plate (its top, the standing plate's
    // side) and one under the standing plate (its foot, the lying plate's end). Each is
    // found from both plates' edges and given once, from body 0's edge.
    let lying = make_box([0.0, 0.0, 0.0], [10.0, 40.0, 2.0]);
    let standing = make_box([-2.0, 0.0, 2.0], [2.0, 40.0, 10.0]);
    for order in [[&lying, &standing], [&standing, &lying]] {
        let found = all_contacts(order[0], order[1]);
        assert_eq!(found.len(), 2, "{found:?}");
        for c in &found {
            assert_eq!(c.kind, ContactKind::InsideCorner);
            assert_eq!(c.edge.0, 0);
            close(length(c.run), 40.0);
            for p in c.run {
                close(p.x, 0.0);
                close(p.z, 2.0);
            }
            c.gap.iter().for_each(|&g| close(g, 0.0));
            close(c.air.y, 0.0);
            close(c.air.x.abs(), core::f64::consts::FRAC_1_SQRT_2);
            assert_eq!(c.air.x.signum(), c.air.z.signum(), "{c:?}");
        }
        close(found[0].air.x + found[1].air.x, 0.0);
    }
}

#[test]
fn flanges_bent_together_meet_flush_round_the_bend() {
    let inner = sector(10.0, 20.0, 0.0, 90.0, 0.0);
    let outer = sector(20.5, 30.0, 0.0, 90.0, 0.0);
    let found = all_contacts(&inner, &outer);
    assert_eq!(found.len(), 2, "{found:?}");
    for c in &found {
        assert_eq!(c.kind, ContactKind::Flush);
        assert_eq!((c.faces[0].0, c.faces[1].0, c.edge.0), (0, 1, 0));
        let arc = c.arc.unwrap();
        close(arc.radius, 20.0);
        close(arc.sweep, core::f64::consts::FRAC_PI_2);
        c.gap.iter().for_each(|&g| close(g, 0.5));
    }
}

fn among(others: &[&Brep], c: &EdgeOnFace, tol: f64) -> Result<Vec<OpenStretch>, BodyqError> {
    with_cx(|cx| open_stretches_among(others, c.run, c.gap, air(c.air), mm(tol), cx))
}

#[test]
fn a_run_is_cut_by_each_part_in_turn_and_kept_whole_by_none() {
    let (_, _, plate) = wall_and_plate();
    let second = make_box([30.0, 10.0, 0.0], [10.0, 40.0, 80.0]);
    let front = front_corner();
    let whole = among(&[], &front, TOL).unwrap();
    assert_eq!(whole.len(), 1);
    assert_eq!(whole[0].t, [0.0, 1.0]);
    assert_eq!(whole[0].run, front.run);
    // one part: as open_stretches
    assert_eq!(
        among(&[&plate], &front, TOL).unwrap(),
        open(&plate, front.run, front.gap, air(front.air), TOL)
    );
    // two: x -60..-5, 5..30 and 40..60, each t along the whole run
    let got = among(&[&plate, &second], &front, TOL).unwrap();
    assert_eq!(xs(&got).len(), 3, "{got:?}");
    for (x, want) in xs(&got)
        .into_iter()
        .zip([[-60.0, -5.0], [5.0, 30.0], [40.0, 60.0]])
    {
        close(x[0], want[0]);
        close(x[1], want[1]);
    }
    let [a, b] = front.run;
    for o in &got {
        for (t, p) in o.t.iter().zip(o.run) {
            let back = a + (b - a) * *t;
            close((back - p).length(), 0.0);
        }
    }
    // the arguments are checked with no parts too
    assert!(matches!(
        among(&[], &front, 0.0),
        Err(BodyqError::Refused(BodyqRefusal::Tolerance))
    ));
    let bad = EdgeOnFace {
        gap: [f64::NAN, 0.0],
        ..front
    };
    assert!(matches!(
        among(&[], &bad, TOL),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    ));
}
