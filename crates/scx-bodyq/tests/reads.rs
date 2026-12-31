// Written for solidcorex. Apache-2.0.
//! The query and measure map's ports (research 74 §1.3, BW9) against closed forms: a block
//! and a cylinder of known faces, edges and normals.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};

use along_common::doc;
use scx_bodyq::{
    BodyqError, BodyqRefusal, BodyqUnsupported, Near, ParallelTurnError, PointClass,
    classified_material, classify_point, closest_to_point, closest_to_points, edge_at,
    edge_closest_point, edge_curve_closest_point, edge_distance, face_contains,
    face_contains_except, face_line_hits, face_line_nearest, face_uv, faces_against, faces_at,
    outward_normal, rim_edges, trim_segments, turn_to_parallel,
};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, UseGeom, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-12
}

fn b() -> Budget {
    Budget::unlimited()
}

fn the_block() -> (Brep, scx_testkit::bodies::made::BlockFaces) {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    (m.body, m.faces)
}

/// The edge of the block between two corners.
fn edge_between(body: &Brep, p: Point3, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let [s, t] = e.ends();
            let (s, t) = (
                body.vertex(s).unwrap().point(),
                body.vertex(t).unwrap().point(),
            );
            (s == p && t == q) || (s == q && t == p)
        })
        .unwrap()
        .id()
}

#[test]
fn an_edge_of_a_circle_has_its_radius_and_a_tangent_square_to_it() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let rim = m
        .body
        .edges()
        .find(|e| matches!(e.shape(), EdgeShape::Curve { curve, .. } if matches!(curve, scx_curve::Curve::Circle(_))))
        .unwrap()
        .id();
    for t in [0.0, 0.7, 2.0, 5.5] {
        let e = edge_at(&m.body, rim, t).unwrap();
        let r = (e.point.x * e.point.x + e.point.y * e.point.y).sqrt();
        assert!(near(r, 3.0), "{e:?}");
        // The derivative of a circle in its angle is radius long and square to the radius.
        assert!(near(e.tangent.length(), 3.0), "{e:?}");
        assert!((e.tangent.x * e.point.x + e.tangent.y * e.point.y).abs() < 1e-12);
    }
    assert_eq!(
        edge_at(&m.body, rim, f64::NAN),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
}

/// PF1489: the edge reads spend the caller's budget on the foot (and give its stop to the search), not their own.
#[test]
fn an_edge_read_ends_by_the_callers_budget() {
    let (body, _) = the_block();
    let e = edge_between(&body, pt(0.0, 0.0, 0.0), pt(10.0, 0.0, 0.0));
    let p = pt(5.0, -3.0, 4.0);
    let mut none = Budget::new(0);
    assert!(matches!(
        edge_distance(&body, e, p, &mut none, &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
    let mut none = Budget::new(0);
    assert!(matches!(
        edge_closest_point(&body, e, p, &mut none, &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
    // (A line's foot is a closed form and polls no stop; a NURBS edge's search does.)
}

#[test]
fn an_open_conic_can_keep_the_farther_minimum_on_the_edge() {
    use scx_curve::{Curve, Hyperbola, Parabola};
    use scx_num::{extent1d::Extent1d, frame::Sense};
    use scx_testkit::bodies::made::wire;
    let parabola = Parabola::new(Frame::WORLD, mm(1.), Sense::Forward).unwrap();
    let hyperbola = Hyperbola::new(Frame::WORLD, mm(1.), mm(1.), Sense::Forward).unwrap();
    for (curve, lo, hi, p, parameter) in [
        (
            Curve::Parabola(parabola),
            0.75,
            1.25,
            pt(3.25, -0.25, 0.),
            1.,
        ),
        (
            Curve::Hyperbola(hyperbola),
            0.6,
            0.8,
            pt(3.125, -0.375, 0.),
            core::f64::consts::LN_2,
        ),
    ] {
        let over = Extent1d::new(lo, hi).unwrap();
        let body = wire(&curve, over, &doc()).unwrap();
        let id = body.edges().next().unwrap().id();
        let stop = Stop::new();
        let mut work = b();
        let hit = edge_closest_point(&body, id, p, &mut work, &stop).unwrap();
        let cost = work.used();
        assert!(cost > 1);
        assert_eq!(
            edge_distance(&body, id, p, &mut Budget::new(cost), &stop).unwrap(),
            hit.distance
        );
        assert!(near(hit.parameter, parameter), "{hit:?}");
        assert!(near(hit.distance.mm(), curve.point(parameter).distance(p)));
        assert!(matches!(
            edge_distance(&body, id, p, &mut Budget::new(cost - 1), &stop),
            Err(BodyqError::Exhausted { .. })
        ));
        stop.set();
        assert!(matches!(
            edge_distance(&body, id, p, &mut b(), &stop),
            Err(BodyqError::Cancelled)
        ));
    }
}

#[test]
fn an_ellipse_edge_can_have_its_own_interior_minimum() {
    use scx_curve::{Curve, Ellipse};
    use scx_num::{extent1d::Extent1d, frame::Sense};
    use scx_testkit::bodies::made::wire;

    let arc = Curve::Ellipse(Ellipse::new(Frame::WORLD, mm(75.), mm(15.), Sense::Forward).unwrap());
    let over = Extent1d::new(FRAC_PI_2, 2.3).unwrap();
    let body = wire(&arc, over, &doc()).unwrap();
    let id = body.edges().next().unwrap().id();
    let p = pt(-30., -1., 0.);
    let stop = Stop::new();
    let mut work = b();
    let hit = edge_closest_point(&body, id, p, &mut work, &stop).unwrap();
    assert!(near(hit.distance.mm(), 14.688873145241924), "{hit:?}");
    assert!(near(hit.parameter, 2.0019779749621183));
    assert_eq!(hit.point, arc.point(hit.parameter));
    assert_eq!(
        edge_distance(&body, id, p, &mut b(), &stop).unwrap(),
        hit.distance
    );
    let member = closest_to_point(&body, &[], &[id], p, &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert!(member.exact);
    assert_eq!(member.point, hit.point);
    assert_eq!(member.distance, hit.distance);
    assert_eq!(work.used(), 2);
    assert!(matches!(
        edge_distance(&body, id, p, &mut Budget::new(1), &stop),
        Err(BodyqError::Exhausted { .. })
    ));
    stop.set();
    assert_eq!(
        edge_distance(&body, id, p, &mut b(), &stop),
        Err(BodyqError::Cancelled)
    );
}

#[test]
fn an_edges_distance_is_to_its_interior_or_its_nearer_end() {
    let (body, _) = the_block();
    let e = edge_between(&body, pt(0.0, 0.0, 0.0), pt(10.0, 0.0, 0.0));
    // Over the middle: the distance to the line, sqrt(3^2 + 4^2).
    let d = edge_distance(&body, e, pt(5.0, -3.0, 4.0), &mut b(), &Stop::new()).unwrap();
    assert!(near(d.mm(), 5.0), "{d:?}");
    // Past the end: the distance to the end, 3.
    let d = edge_distance(&body, e, pt(13.0, 0.0, 0.0), &mut b(), &Stop::new()).unwrap();
    assert!(near(d.mm(), 3.0), "{d:?}");
    // The point and its parameter (the line's, from its start vertex).
    let c = edge_closest_point(&body, e, pt(4.0, -3.0, 4.0), &mut b(), &Stop::new()).unwrap();
    assert!((c.point - pt(4.0, 0.0, 0.0)).length() < 1e-12 && near(c.distance.mm(), 5.0));
    let c = edge_closest_point(&body, e, pt(13.0, 0.0, 0.0), &mut b(), &Stop::new()).unwrap();
    assert!((c.point - pt(10.0, 0.0, 0.0)).length() < 1e-15, "{c:?}");
    let on = edge_at(&body, e, c.parameter).unwrap();
    assert!((on.point - c.point).length() < 1e-12, "{c:?} {on:?}");
    assert!(
        edge_distance(
            &body,
            EdgeId::from_raw(999),
            pt(0.0, 0.0, 0.0),
            &mut b(),
            &Stop::new()
        )
        .is_err()
    );
}

#[test]
fn a_faces_foot_gap_and_side_are_those_of_the_plane() {
    let (body, faces) = the_block();
    let stop = Stop::new();
    let on = face_uv(&body, faces.top, pt(3.0, 2.0, 4.5), &mut b(), &stop).unwrap();
    assert!(near(on.gap.mm(), 0.5) && near(on.point.z, 4.0), "{on:?}");
    assert_eq!(on.side, Some(UvSide::Inside));
    let off = face_uv(&body, faces.top, pt(15.0, 2.0, 4.0), &mut b(), &stop).unwrap();
    assert!(near(off.gap.mm(), 0.0), "{off:?}");
    assert_eq!(off.side, Some(UvSide::Outside));
    // On the plane but off the face is not on the face; above it is not either.
    assert!(!face_contains(&body, faces.top, pt(15.0, 2.0, 4.0), &mut b(), &stop).unwrap());
    assert!(!face_contains(&body, faces.top, pt(3.0, 2.0, 4.5), &mut b(), &stop).unwrap());
    assert!(face_contains(&body, faces.top, pt(3.0, 2.0, 4.0), &mut b(), &stop).unwrap());
    // On the face's own edge: it holds its edges.
    assert!(face_contains(&body, faces.top, pt(10.0, 3.0, 4.0), &mut b(), &stop).unwrap());
}

#[test]
fn faces_at_names_the_faces_a_point_is_on_nearest_first() {
    let (body, faces) = the_block();
    let stop = Stop::new();
    let at = |p| faces_at(&body, p, &mut b(), &stop).unwrap();
    // The middle of the top: one face, gap 0.
    let h = at(pt(3.0, 2.0, 4.0));
    assert_eq!(h.len(), 1);
    assert_eq!(h[0].1, faces.top);
    // A corner: the top and the two sides there, each at gap 0, by id.
    let h = at(pt(0.0, 0.0, 4.0));
    assert_eq!(h.len(), 3, "{h:?}");
    assert!(h.iter().all(|x| x.0.mm() < 1e-12));
    assert!(h.windows(2).all(|w| w[0].1 < w[1].1));
    // In the air or inside: none.
    assert!(at(pt(3.0, 2.0, 4.5)).is_empty());
    assert!(at(pt(3.0, 2.0, 2.0)).is_empty());
    assert!(at(pt(f64::MAX, 0.0, 0.0)).is_empty());
}

#[test]
fn the_outward_normal_of_each_block_face_is_its_axis() {
    let (body, faces) = the_block();
    let uv = Point2::new(1.0, 1.0);
    let n = |f: FaceId| outward_normal(&body, f, uv).unwrap().unwrap();
    assert!((n(faces.top) - v(0.0, 0.0, 1.0)).length() < 1e-15);
    assert!((n(faces.bottom) - v(0.0, 0.0, -1.0)).length() < 1e-15);
    // y = 0, x = size, y = size, x = 0 in the testkit's order.
    for (f, want) in faces.sides.iter().zip([
        v(0.0, -1.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        v(-1.0, 0.0, 0.0),
    ]) {
        assert!((n(*f) - want).length() < 1e-15, "{f:?}");
    }
    assert!(outward_normal(&body, FaceId::from_raw(99), uv).is_err());
}

#[test]
fn a_face_against_the_run_of_a_curve_is_found_by_the_sum_of_its_votes() {
    let (body, faces) = the_block();
    let stop = Stop::new();
    let z = v(0.0, 0.0, 1.0);
    // A counter-clockwise run about +z along the bottom of the y = 0 wall: the wall faces
    // along d x z = -y, with it. Run the other way and it faces against.
    let on_wall = pt(5.0, 0.0, 2.0);
    let with = faces_against(&body, z, &[(on_wall, v(1.0, 0.0, 0.0))], &mut b(), &stop).unwrap();
    assert!(with.is_empty(), "{with:?}");
    let against =
        faces_against(&body, z, &[(on_wall, v(-1.0, 0.0, 0.0))], &mut b(), &stop).unwrap();
    assert_eq!(against, vec![faces.sides[0]]);
    // A sample whose direction is along the normal says nothing.
    let none = faces_against(&body, z, &[(on_wall, z)], &mut b(), &stop).unwrap();
    assert!(none.is_empty());
}

#[test]
fn the_closest_member_is_a_foot_inside_or_the_nearest_boundary_point() {
    let (body, faces) = the_block();
    let stop = Stop::new();
    let top = [faces.top];
    // Over the middle of the top: the foot, 5 above.
    let n = closest_to_point(&body, &top, &[], pt(3.0, 2.0, 9.0), &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert_eq!(n.member, Entity::Face(faces.top));
    assert!(near(n.distance.mm(), 5.0) && n.exact, "{n:?}");
    // Beside the top: the nearest of its edge x = 10 at (10, 2, 4), sqrt(5^2 + 5^2); a plane
    // is exact.
    let n = closest_to_point(&body, &top, &[], pt(15.0, 2.0, 9.0), &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert!(near(n.distance.mm(), 50.0_f64.sqrt()) && n.exact, "{n:?}");
    assert!((n.point - pt(10.0, 2.0, 4.0)).length() < 1e-12);
    // An edge and a face together: the nearer.
    let e = edge_between(&body, pt(0.0, 0.0, 0.0), pt(10.0, 0.0, 0.0));
    let n = closest_to_point(&body, &top, &[e], pt(5.0, -1.0, 0.0), &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert_eq!(n.member, Entity::Edge(e));
    assert!(near(n.distance.mm(), 1.0));
    // Nothing asked: nothing.
    assert!(
        closest_to_point(&body, &[], &[], pt(0.0, 0.0, 0.0), &mut b(), &stop)
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_cylinder_wall_beyond_its_height_is_bounded_not_proved() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let stop = Stop::new();
    let wall = [m.faces.wall];
    // Level with the wall: the foot is inside, 17 away.
    let n = closest_to_point(&m.body, &wall, &[], pt(0.0, 20.0, 5.0), &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert!(near(n.distance.mm(), 17.0) && n.exact, "{n:?}");
    // Above the rim: the true nearest is the rim point (0, 3, 7) at sqrt(17^2 + 3^2); the
    // method says only that it is a bound.
    let n = closest_to_point(&m.body, &wall, &[], pt(0.0, 20.0, 10.0), &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert!(
        near(n.distance.mm(), (17.0_f64 * 17.0 + 9.0).sqrt()),
        "{n:?}"
    );
    assert!(!n.exact);
}

/// t2 zzFW: the least over several members is exact only where no member with an upper bound
/// only can be nearer. Above a cylinder's rim, the top's boundary distance is a plane's (exact
/// for the top alone), but the wall's is a bound and its box comes as near: not exact.
#[test]
fn the_least_of_several_members_is_exact_only_where_no_bound_can_be_nearer() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let stop = Stop::new();
    let at = pt(0.0, 20.0, 10.0);
    let top = closest_to_point(&m.body, &[m.faces.top], &[], at, &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert!(top.exact, "{top:?}");
    let all: Vec<FaceId> = m.body.faces().map(scx_brep::Face::id).collect();
    let n = closest_to_point(&m.body, &all, &[], at, &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert!(
        near(n.distance.mm(), (17.0_f64 * 17.0 + 9.0).sqrt()),
        "{n:?}"
    );
    assert!(!n.exact, "{n:?}");
    // Planes only: every member exact, so the least is.
    let (body, _) = the_block();
    let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let n = closest_to_point(&body, &all, &[], pt(15.0, 2.0, 9.0), &mut b(), &stop)
        .unwrap()
        .unwrap();
    assert!(n.exact, "{n:?}");
}

#[test]
fn a_line_meets_a_face_where_the_geometry_says() {
    let (body, faces) = the_block();
    let stop = Stop::new();
    // Up through the top at (3, 2): one place, 4 along from z = 0, inside.
    let h = face_line_hits(
        &body,
        faces.top,
        pt(3.0, 2.0, 0.0),
        v(0.0, 0.0, 2.0),
        &mut b(),
        &stop,
    )
    .unwrap();
    assert_eq!(h.len(), 1, "{h:?}");
    assert!(near(h[0].t, 4.0) && (h[0].point - pt(3.0, 2.0, 4.0)).length() < 1e-12);
    // Through the plane of the top but off the face: none; along the face: none.
    assert!(
        face_line_hits(
            &body,
            faces.top,
            pt(15.0, 2.0, 0.0),
            v(0.0, 0.0, 1.0),
            &mut b(),
            &stop
        )
        .unwrap()
        .is_empty()
    );
    assert!(
        face_line_hits(
            &body,
            faces.top,
            pt(3.0, 2.0, 4.0),
            v(1.0, 0.0, 0.0),
            &mut b(),
            &stop
        )
        .unwrap()
        .is_empty()
    );
    assert_eq!(
        face_line_hits(
            &body,
            faces.top,
            pt(0.0, 0.0, 0.0),
            v(0.0, 0.0, 0.0),
            &mut b(),
            &stop
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
}

#[test]
fn a_line_through_a_cylinders_axis_meets_the_wall_both_ways_and_ties_go_ahead() {
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let stop = Stop::new();
    let from = pt(0.0, 0.0, 3.5);
    let h = face_line_hits(
        &m.body,
        m.faces.wall,
        from,
        v(0.0, 1.0, 0.0),
        &mut b(),
        &stop,
    )
    .unwrap();
    assert_eq!(h.len(), 2, "{h:?}");
    assert!(near(h[0].t, -3.0) && near(h[1].t, 3.0), "{h:?}");
    assert!((h[0].point - pt(0.0, -3.0, 3.5)).length() < 1e-12);
    // Both are 3 away: the tie goes ahead.
    let p = face_line_nearest(
        &m.body,
        m.faces.wall,
        from,
        v(0.0, 1.0, 0.0),
        mm(1e-9),
        &mut b(),
        &stop,
    )
    .unwrap()
    .unwrap();
    assert!((p - pt(0.0, 3.0, 3.5)).length() < 1e-12, "{p:?}");
    // Off the axis toward +y by 1: behind is 2 away, ahead 4: the nearer, behind.
    let p = face_line_nearest(
        &m.body,
        m.faces.wall,
        pt(0.0, 1.0, 3.5),
        v(0.0, 1.0, 0.0),
        mm(1e-9),
        &mut b(),
        &stop,
    )
    .unwrap()
    .unwrap();
    assert!((p - pt(0.0, 3.0, 3.5)).length() < 1e-12, "{p:?}");
    // A line outside the wall's height misses it.
    assert!(
        face_line_nearest(
            &m.body,
            m.faces.wall,
            pt(0.0, 0.0, 9.0),
            v(0.0, 1.0, 0.0),
            mm(1e-9),
            &mut b(),
            &stop
        )
        .unwrap()
        .is_none()
    );
}

#[test]
fn the_rim_of_a_set_of_faces_is_the_edges_between_it_and_the_rest() {
    let (body, faces) = the_block();
    let rim = |fs: &[FaceId]| rim_edges(&body, fs).unwrap();
    assert_eq!(rim(&[faces.top]).len(), 4);
    // Top and bottom: their eight edges.
    assert_eq!(rim(&[faces.top, faces.bottom]).len(), 8);
    // One wall and the top: 4 + 4 - 2 (the shared edge counted twice) = 6.
    assert_eq!(rim(&[faces.top, faces.sides[0]]).len(), 6);
    // Every face: none. No face: none.
    let all: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    assert!(rim(&all).is_empty() && rim(&[]).is_empty());
    assert!(rim_edges(&body, &[FaceId::from_raw(99)]).is_err());
    // A cylinder's wall has its two rims; its seam is used by the wall alone, twice.
    let m = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    assert_eq!(rim_edges(&m.body, &[m.faces.wall]).unwrap().len(), 2);
    assert!(
        rim_edges(&m.body, &[m.faces.wall, m.faces.top, m.faces.bottom])
            .unwrap()
            .is_empty()
    );
}

#[test]
fn the_turn_that_makes_a_square_direction_parallel_is_the_angle_between_them() {
    let n = Near::new(mm(1e-6), mm(10.0)).unwrap();
    let (axis, side) = (v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let turn = |line| turn_to_parallel(axis, side, line, &n);
    let at = |t: Result<f64, ParallelTurnError>, want: f64| {
        let t = t.unwrap();
        assert!((t - want).abs() < 1e-12, "{t} vs {want}");
    };
    // The direction square to the axis in the face (normal x) is y. It turns to parallel the
    // line x by a quarter turn either way (folded to pi/2), is already parallel to y, and
    // turns -pi/4 to (1, 1, 0) and +pi/4 to (1, -1, 0); a line has no sense.
    at(turn(v(1.0, 0.0, 0.0)), FRAC_PI_2);
    at(turn(v(-1.0, 0.0, 0.0)), FRAC_PI_2);
    at(turn(v(0.0, 1.0, 0.0)), 0.0);
    at(turn(v(0.0, -1.0, 0.0)), 0.0);
    at(turn(v(1.0, 1.0, 0.0)), -FRAC_PI_4);
    at(turn(v(1.0, -1.0, 0.0)), FRAC_PI_4);
    at(turn(v(-1.0, -1.0, 0.0)), -FRAC_PI_4);
    // The line's height off the plane does not matter, only its direction square to the axis.
    at(turn(v(2.0, 2.0, 5.0)), -FRAC_PI_4);
    // Vectors need not be unit.
    at(
        turn_to_parallel(v(0.0, 0.0, 7.0), v(3.0, 0.0, 0.0), v(4.0, 4.0, 0.0), &n),
        -FRAC_PI_4,
    );
    // Each refusal by name.
    assert_eq!(turn(v(0.0, 0.0, 3.0)), Err(ParallelTurnError::AlongAxis));
    assert_eq!(
        turn_to_parallel(axis, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), &n),
        Err(ParallelTurnError::NotASide)
    );
    assert_eq!(
        turn_to_parallel(axis, side, v(0.0, 0.0, 0.0), &n),
        Err(ParallelTurnError::Refused(BodyqRefusal::NoDirection))
    );
    assert_eq!(
        turn_to_parallel(axis, side, v(f64::NAN, 0.0, 1.0), &n),
        Err(ParallelTurnError::Refused(BodyqRefusal::NotFinite))
    );
}

#[test]
fn the_square_and_along_axis_tests_scale_with_the_reach() {
    // A normal tilted 1e-4 off square: square over a short reach (1e-4 * 1 <= 1e-3) and
    // not square over a long one (1e-4 * 100 > 1e-3).
    let (axis, side) = (v(0.0, 0.0, 1.0), v(1.0, 0.0, 1e-4));
    let line = v(1.0, 1.0, 0.0);
    let short = Near::new(mm(1e-3), mm(1.0)).unwrap();
    let long = Near::new(mm(1e-3), mm(100.0)).unwrap();
    assert!(turn_to_parallel(axis, side, line, &short).is_ok());
    assert_eq!(
        turn_to_parallel(axis, side, line, &long),
        Err(ParallelTurnError::NotASide)
    );
}

/// The faces at an edge, one for each fin: on a cylinder the wall twice at its seam and two
/// different faces at a rim; none for an edge the body does not have.
#[test]
fn an_edges_faces_are_its_fins_in_order() {
    let body = cylinder(&Frame::WORLD, mm(2.0), mm(5.0), &doc())
        .unwrap()
        .body;
    let (mut seams, mut rims) = (0, 0);
    for e in body.edges() {
        let faces: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        assert_eq!(body.edge_faces(e.id()), faces);
        let [a, b] = body.edge_face_pair(e.id()).unwrap();
        assert_eq!(faces, [a, b]);
        if a == b {
            seams += 1;
        } else {
            rims += 1;
        }
    }
    assert_eq!((seams, rims), (1, 2));
    let none = EdgeId::from_raw(9_999);
    assert!(body.edge_faces(none).is_empty());
    assert_eq!(body.edge_face_pair(none), None);
}

/// A plate 20 by 10, 2 thick, with a hole of radius 2 about (6, 5): with the hole's loop left
/// out, a point over the hole is on the top face, as is one on the hole's rim; points on the
/// face away from it, and off the face past its outer loop, read as without leaving anything
/// out. Leaving out a loop the face does not have changes nothing.
#[test]
fn a_face_with_its_hole_left_out_holds_the_points_over_the_hole() {
    use scx_testkit::bodies::made::{Hole, plate};
    let hole = Hole {
        centre: [6.0, 5.0],
        radius: 2.0,
    };
    let m = plate(&Frame::WORLD, [20.0, 10.0], mm(2.0), &[hole], &doc()).unwrap();
    let (body, top) = (m.body, m.faces.end);
    let face = body.face(top).unwrap();
    assert_eq!(face.loops().len(), 2);
    let inner = face.loops().position(|l| l.index() != 0).unwrap();
    let stop = Stop::new();
    let holds = |p: Point3, left_out: &[usize]| {
        face_contains_except(&body, top, p, left_out, &mut b(), &stop).unwrap()
    };
    let over = pt(6.5, 5.0, 2.0);
    assert!(!face_contains(&body, top, over, &mut b(), &stop).unwrap());
    assert!(!holds(over, &[]));
    assert!(holds(over, &[inner]));
    assert!(holds(pt(8.0, 5.0, 2.0), &[inner]), "on the hole's rim");
    for p in [pt(15.0, 5.0, 2.0), pt(25.0, 5.0, 2.0), pt(15.0, 5.0, 3.0)] {
        assert_eq!(
            holds(p, &[inner]),
            face_contains(&body, top, p, &mut b(), &stop).unwrap(),
            "{p:?}"
        );
    }
    assert_eq!(holds(over, &[7]), holds(over, &[]));
}

/// The pin's `closest_to_points_answers_each_point_as_its_own_query` (#32523): a 1 x 2 x 3
/// block measured from several points at once, off a face, an edge and a vertex, and from
/// inside, each in its own place and as the one-point query answers it.
#[test]
fn closest_to_points_answers_each_point_as_its_own_query() {
    let m = block(&Frame::WORLD, [mm(1.0), mm(2.0), mm(3.0)], &doc()).unwrap();
    let faces: Vec<FaceId> = m.body.faces().map(scx_brep::Face::id).collect();
    let stop = Stop::new();
    let cases = [
        (pt(0.5, 1.0, 7.0), pt(0.5, 1.0, 3.0), 4.0),
        (pt(4.0, 6.0, 1.5), pt(1.0, 2.0, 1.5), 5.0),
        (pt(-1.0, -2.0, -2.0), pt(0.0, 0.0, 0.0), 3.0),
        (pt(0.9, 1.0, 1.5), pt(1.0, 1.0, 1.5), 0.1),
    ];
    let points: Vec<Point3> = cases.iter().map(|c| c.0).collect();
    let found = closest_to_points(&m.body, &faces, &points, &mut b(), &stop).unwrap();
    assert_eq!(found.len(), cases.len());
    for ((p, foot, distance), found) in cases.into_iter().zip(found) {
        let found = found.unwrap().unwrap();
        assert!((found.distance.mm() - distance).abs() <= 1e-9, "{found:?}");
        assert!((found.point - foot).length() <= 1e-9, "{found:?}");
        let alone = closest_to_point(&m.body, &faces, &[], p, &mut b(), &stop).unwrap();
        assert_eq!(Some(found), alone);
    }
}

/// A plate 4 n by 10, 2 thick, with n holes of radius 1 in a row.
fn holed(n: u32) -> Brep {
    use scx_testkit::bodies::made::{Hole, plate};
    let holes: Vec<Hole> = (0..n)
        .map(|i| Hole {
            centre: [4.0 * f64::from(i) + 2.0, 5.0],
            radius: 1.0,
        })
        .collect();
    let size = [4.0 * f64::from(n), 10.0];
    plate(&Frame::WORLD, size, mm(2.0), &holes, &doc())
        .unwrap()
        .body
}

/// Leaving out the faces whose boxes are too far changes no answer: over a lattice in, on and
/// round a plate with holes, the nearest of all its faces is the nearest of each face measured
/// alone, the lowest id where several are as near, and it is the least of them all where every
/// face that gives an upper bound only has its box farther.
#[test]
fn the_nearest_of_all_faces_is_the_nearest_of_each_alone() {
    let body = holed(4);
    let stop = Stop::new();
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let mut points = Vec::new();
    for x in [-3.0, 0.0, 1.0, 2.0, 2.4, 4.0, 9.9, 16.0, 40.0] {
        for y in [-1.0, 0.0, 4.0, 5.0, 5.3, 10.0, 12.0] {
            for z in [-2.0, 0.0, 0.7, 1.0, 2.0, 9.0] {
                points.push(pt(x, y, z));
            }
        }
    }
    let all = closest_to_points(&body, &faces, &points, &mut b(), &stop).unwrap();
    let (mut exact, mut bound, mut ties) = (0, 0, 0);
    for (&p, got) in points.iter().zip(all) {
        let got = got.unwrap().unwrap();
        let alone: Vec<_> = faces
            .iter()
            .map(|&f| {
                let one = closest_to_point(&body, &[f], &[], p, &mut b(), &stop);
                (f, one.unwrap().unwrap())
            })
            .collect();
        let mut want = alone[0].1;
        for (_, one) in &alone {
            if one.distance.mm() < want.distance.mm() {
                want = *one;
            }
        }
        ties += usize::from(
            alone
                .iter()
                .filter(|(_, o)| o.distance == want.distance)
                .count()
                > 1,
        );
        want.exact &= alone.iter().all(|(f, one)| {
            let gap = body.face(*f).unwrap().bounding_box().unwrap();
            one.exact || gap.min_distance_to_point(p) > want.distance.mm()
        });
        assert_eq!(got, want, "{p:?}");
        if got.exact {
            exact += 1;
        } else {
            bound += 1;
        }
    }
    assert!(
        exact > 50 && bound > 20 && ties > 50,
        "{exact} {bound} {ties}"
    );
}

/// A point costs the faces near it and the way down the tree to them, not every face of the
/// body: beside a plate's end, a plate twice as long costs a few box tests more. Each face's box
/// is one unit more, once for all the points.
#[test]
fn a_points_work_does_not_grow_with_the_faces_far_from_it() {
    let work = |n: u32, points: usize| {
        let body = holed(n);
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        let mut budget = b();
        let at = vec![pt(-1.0, 5.0, 1.0); points];
        let got = closest_to_points(&body, &faces, &at, &mut budget, &Stop::new()).unwrap();
        for one in got {
            let one = one.unwrap().unwrap();
            assert!(near(one.distance.mm(), 1.0) && one.exact, "{one:?}");
        }
        budget.used() - faces.len() as u64
    };
    let one = work(4, 1);
    // 12 units more a doubling as built; measured face by face, 32 times the holes cost 32 times
    for (n, doublings) in [(32, 3), (128, 5)] {
        let more = work(n, 1);
        assert!(more <= one + 16 * doublings, "{n}: {one} {more}");
    }
    assert_eq!(work(32, 3), 3 * work(32, 1));
}

/// The pin's `closest_to_points_stopped_at_a_point_is_the_calls_error` (#32523), in scx's
/// terms: a stop is the call's error, never one point's beside measured points, and so is a
/// spent budget; a point's own refusal (a coordinate that is not finite) is that point's, and
/// the points after it are measured. A face the body does not have refuses the call.
#[test]
fn closest_to_points_stopped_is_the_calls_error_and_a_bad_point_is_its_own() {
    let (body, faces) = the_block();
    let all = [faces.top, faces.bottom];
    let points = [
        pt(3.0, 2.0, 9.0),
        pt(f64::NAN, 0.0, 0.0),
        pt(3.0, 2.0, -5.0),
    ];
    let found = closest_to_points(&body, &all, &points, &mut b(), &Stop::new()).unwrap();
    assert!(near(found[0].as_ref().unwrap().unwrap().distance.mm(), 5.0));
    assert!(
        matches!(found[1], Err(BodyqError::Refused(BodyqRefusal::NotFinite))),
        "{:?}",
        found[1]
    );
    assert!(near(found[2].as_ref().unwrap().unwrap().distance.mm(), 5.0));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        closest_to_points(&body, &all, &points, &mut b(), &stop),
        Err(BodyqError::Cancelled)
    ));
    assert!(matches!(
        closest_to_points(
            &body,
            &[FaceId::from_raw(9_999)],
            &points,
            &mut b(),
            &Stop::new()
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
}

/// The pin's `classified_material` (#32523): inside the block is material, outside is not, on
/// its boundary is undecided; a classification that could not answer is undecided too, and a
/// stop or a spent budget is the caller's.
#[test]
fn a_classification_reads_as_material_outside_or_undecided() {
    let (body, _) = the_block();
    let class = |p: Point3| classify_point(&body, p, &mut b(), &Stop::new());
    assert_eq!(
        classified_material(&body, class(pt(5.0, 3.0, 2.0))).unwrap(),
        Some(true)
    );
    assert_eq!(
        classified_material(&body, class(pt(15.0, 3.0, 2.0))).unwrap(),
        Some(false)
    );
    let on = class(pt(5.0, 3.0, 4.0));
    assert!(matches!(on, Ok(PointClass::On(_))), "{on:?}");
    assert_eq!(classified_material(&body, on).unwrap(), None);
    let failed = Err(BodyqError::Unsupported(BodyqUnsupported::RayUndecided {
        at: Entity::Face(FaceId::from_raw(0)),
    }));
    assert_eq!(classified_material(&body, failed).unwrap(), None);
    assert!(matches!(
        classified_material(&body, Err(BodyqError::Cancelled)),
        Err(BodyqError::Cancelled)
    ));
}

/// A rational Bezier span's point at `t` (de Casteljau on the homogeneous points).
fn span_point(span: &[([f64; 2], f64)], t: f64) -> Point2 {
    let mut level: Vec<[f64; 3]> = span.iter().map(|&([x, y], w)| [x, y, w]).collect();
    while level.len() > 1 {
        level = level
            .windows(2)
            .map(|w| std::array::from_fn(|k| (1.0 - t) * w[0][k] + t * w[1][k]))
            .collect();
    }
    let [x, y, w] = level[0];
    Point2::new(x / w, y / w)
}

/// The pin's `trim_segments` (#32523): every use of a cylinder's faces (circles on the caps, the
/// wall's seam and rims) and of a block's top (lines) has its pcurve's Bezier spans with
/// positive weights, running from the pcurve's start to its end, every span's points on the
/// use's edge where the face's surface carries them (truth: the edge's own curve).
#[test]
fn a_faces_trims_are_bezier_spans_on_their_edges() {
    let c = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let (block_body, block_faces) = the_block();
    let stop = Stop::new();
    let mut circles = 0;
    for (body, face) in [
        (&c.body, c.faces.bottom),
        (&c.body, c.faces.top),
        (&c.body, c.faces.wall),
        (&block_body, block_faces.top),
    ] {
        let f = body.face(face).unwrap();
        for u in f.uses() {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                continue;
            };
            let spans: Vec<_> = trim_segments(u.geom())
                .unwrap()
                .into_iter()
                .map(|(s, off)| {
                    assert_eq!(off, 0.0);
                    s
                })
                .collect();
            assert!(!spans.is_empty());
            if matches!(curve, scx_curve::Curve2::Circle(_)) {
                circles += 1;
                assert!(
                    spans.iter().all(|s| s.len() == 3),
                    "quadratic quarter arcs: {spans:?}"
                );
            }
            assert!(spans.iter().flatten().all(|&(_, w)| w > 0.0));
            let (first, last) = (spans.first().unwrap(), spans.last().unwrap());
            assert!((span_point(first, 0.0) - curve.point(interval.min())).length() <= 1e-12);
            assert!((span_point(last, 1.0) - curve.point(interval.max())).length() <= 1e-12);
            let edge = u.edge().id();
            for span in &spans {
                for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
                    let on = f.surface().point(span_point(span, t));
                    let d = edge_distance(body, edge, on, &mut b(), &stop).unwrap();
                    assert!(d.mm() <= 1e-9, "{face:?} {edge:?} at {t}: {d:?}");
                }
            }
        }
    }
    assert_eq!(circles, 2, "one rim circle on each cap");
    // A collapsed edge's use is its point: one span of no length.
    let spans = trim_segments(&UseGeom::Point(Point2::new(0.25, 0.5))).unwrap();
    assert_eq!(spans, vec![(vec![([0.25, 0.5], 1.0); 2], 0.0)]);
}

#[test]
fn open_conic_edges_match_independently_isolated_stationary_points() {
    use scx_curve::{Curve, Hyperbola, Parabola};
    use scx_num::{extent1d::Extent1d, frame::Sense};
    use scx_testkit::{analytic, bodies::made::wire};
    let f = Frame::WORLD;
    let stop = Stop::new();
    for sense in [Sense::Forward, Sense::Reversed] {
        let frame = analytic::Frame {
            origin: [0.; 3],
            x: [1., 0., 0.],
            y: [0., sense.sign(), 0.],
            z: [0., 0., 1.],
        };
        for (a, y) in [(1., 1.), (0.25, 3.), (8., 0.5)] {
            let parabola = Curve::Parabola(Parabola::new(f, mm(a), sense).unwrap());
            let hyperbola = Curve::Hyperbola(Hyperbola::new(f, mm(a), mm(y), sense).unwrap());
            let kp = analytic::Parabola { frame, focal: a };
            let kh = analytic::Hyperbola {
                frame,
                semi_x: a,
                semi_y: y,
            };
            for (x, v) in [
                (3.25, -0.25),
                (3.125, -0.375),
                (2., 0.),
                (12., 0.),
                (13., 1e-8),
                (80., 0.25),
                (-3., 1.),
                (5., -4.),
            ] {
                let p = pt(x, v, 0.75);
                for (c, roots) in [
                    (&parabola, kp.stationary(p.to_array())),
                    (&hyperbola, kh.stationary(p.to_array())),
                ] {
                    let roots = roots.unwrap();
                    for (lo, hi) in [
                        (0.75, 1.25),
                        (0.6, 0.8),
                        (-1.25, -0.75),
                        (-0.8, -0.6),
                        (-7., 0.),
                        (0., 7.),
                        (-4., 4.),
                    ] {
                        let over = Extent1d::new(lo, hi).unwrap();
                        let body = wire(c, over, &doc()).unwrap();
                        let id = body.edges().next().unwrap().id();
                        let dist = |t| c.point(t).distance(p);
                        let want = roots
                            .iter()
                            .map(|r| r.hi)
                            .filter(|t| (lo..=hi).contains(t))
                            .map(dist)
                            .fold(dist(lo).min(dist(hi)), f64::min);
                        let got = edge_closest_point(&body, id, p, &mut b(), &stop).unwrap();
                        assert!(over.contains_value(got.parameter, 0.));
                        assert!(
                            (got.distance.mm() - want).abs() < 1e-11,
                            "{got:?} {want} {p:?} {c:?} {over:?}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn long_conic_edges_at_a_large_placement() {
    use scx_curve::{Curve, Hyperbola, Parabola};
    use scx_num::{extent1d::Extent1d, frame::Sense};
    use scx_testkit::bodies::made::wire;
    let stop = Stop::new();
    for scale in [0., 1048576., 1073741824., 1099511627776.] {
        let origin = pt(scale, -scale, scale);
        let frame = Frame::from_axes(origin, Vec3::X, Vec3::Z).unwrap();
        for (curve, lo, end, x, y, at) in [
            (
                Curve::Parabola(Parabola::new(frame, mm(1.), Sense::Forward).unwrap()),
                0.75,
                16777216.,
                3.25,
                -0.25,
                1.,
            ),
            (
                Curve::Hyperbola(Hyperbola::new(frame, mm(1.), mm(1.), Sense::Forward).unwrap()),
                0.6,
                32.,
                3.125,
                -0.375,
                core::f64::consts::LN_2,
            ),
        ] {
            for (u, v, p, want) in [
                (lo, end, origin + Vec3::new(-2., -1., 0.), lo),
                (-end, -lo, origin + Vec3::new(-2., 1., 0.), -lo),
                (lo, end, origin + Vec3::new(x, y, 0.), at),
            ] {
                let over = Extent1d::new(u, v).unwrap();
                let body = wire(&curve, over, &doc()).unwrap();
                let id = body.edges().next().unwrap().id();
                let mut work = b();
                // The first two points lie behind the vertex, with
                // distance strictly increasing away from the near end.
                // The last has the retained minimum of the short-arc
                // regression above, irrespective of the other endpoint.
                let hit = edge_closest_point(&body, id, p, &mut work, &stop).unwrap();
                assert!((hit.parameter - want).abs() < 1e-11, "{scale} {u} {hit:?}");
                let expected = curve.point(want).distance(p);
                let tol = 1e-11 + 4. * f64::EPSILON * scale;
                assert!((hit.distance.mm() - expected).abs() <= tol);
                let run = |n| edge_distance(&body, id, p, &mut Budget::new(n), &stop);
                assert_eq!(run(work.used()), Ok(hit.distance));
                assert!(matches!(
                    run(work.used() - 1),
                    Err(BodyqError::Exhausted { .. })
                ));
            }
        }
    }
}

/// A vertex stored beside its curve's end is nearer to a point than the curve is: the edge's nearest point is
/// that vertex, the curve's own is on the curve.
#[test]
fn the_curve_alone_is_read_without_the_stored_vertices() {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    let (block, _) = the_block();
    let id = edge_between(&block, pt(0.0, 0.0, 0.0), pt(10.0, 0.0, 0.0));
    let at = block.edge(id).unwrap().start();
    let end = at.point();
    let off = v(0.0, 0.0, 1e-3);
    let mut d = block.edit();
    let vertex = d.vertex_mut(at.id()).unwrap();
    vertex.point = end + off;
    vertex.accuracy = Some(std::sync::Arc::new(Recorded {
        acc: Accuracy::new(mm(2e-3)).unwrap(),
        basis: Basis::Measured,
    }));
    let body = d.finish(&doc()).unwrap().0;
    let inward = v(if end.x == 0.0 { 1e-4 } else { -1e-4 }, 0.0, 0.0);
    let p = end + off + inward;
    let stored = edge_closest_point(&body, id, p, &mut b(), &Stop::new()).unwrap();
    assert_eq!(stored.point, end + off);
    let curve = edge_curve_closest_point(&body, id, p, &mut b(), &Stop::new()).unwrap();
    assert!(near(curve.distance.mm(), 1e-3) && near(curve.point.distance(end), 1e-4));
    // past the end, the curve's own end
    let past = end - v(inward.x * 1e4, 0.0, 0.0);
    let curve = edge_curve_closest_point(&body, id, past, &mut b(), &Stop::new()).unwrap();
    assert!(near(curve.distance.mm(), 1.0) && near(curve.point.distance(end), 0.0));
}

/// An edge nearer than every face's box leaves the faces unmeasured: the work is the edge's and
/// the boxes'.
#[test]
fn a_face_farther_than_an_edge_is_not_measured() {
    let body = holed(4);
    let p = pt(-1.0, 5.0, 1.0);
    let near = |faces: &[FaceId], edges: &[EdgeId]| {
        let mut budget = b();
        let got = closest_to_point(&body, faces, edges, p, &mut budget, &Stop::new()).unwrap();
        (got.unwrap(), budget.used())
    };
    let gap = |e: EdgeId| near(&[], &[e]).0.distance.mm();
    let edge = body
        .edges()
        .map(scx_brep::Edge::id)
        .min_by(|a, b| gap(*a).total_cmp(&gap(*b)))
        .unwrap();
    // The faces whose box is farther from the point than the edge.
    let far: Vec<FaceId> = body
        .faces()
        .filter(|f| f.bounding_box().unwrap().min().x - p.x > gap(edge) + 1e-6)
        .map(scx_brep::Face::id)
        .collect();
    assert!(!far.is_empty());
    // One unit for each face's box and each box test of the walk (5 to the nearest box, then 1
    // that rules out the whole tree), and no face measured.
    let (got, work) = near(&far, &[edge]);
    let (alone, least) = near(&[], &[edge]);
    assert_eq!((got, work), (alone, least + far.len() as u64 + 6));
}

/// A query stopped before it starts is cancelled with nothing charged, for one point and for
/// many, and one with no budget ends at the first face's box.
#[test]
fn a_nearest_query_stopped_or_without_budget_charges_nothing() {
    let body = holed(4);
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let p = pt(0.0, 0.0, 5.0);
    let stopped = Stop::new();
    stopped.set();
    let mut budget = b();
    let one = closest_to_point(&body, &faces, &[], p, &mut budget, &stopped);
    assert!(matches!(one, Err(BodyqError::Cancelled)), "{one:?}");
    let many = closest_to_points(&body, &faces, &[p], &mut budget, &stopped);
    assert!(matches!(many, Err(BodyqError::Cancelled)), "{many:?}");
    assert_eq!(budget.used(), 0);
    // No point to measure, so only the boxes can end it.
    let none = closest_to_points(&body, &faces, &[], &mut Budget::new(0), &Stop::new());
    assert!(
        matches!(none, Err(BodyqError::Exhausted { .. })),
        "{none:?}"
    );
}

/// A cube of side 2 whose corner (0, 2, 2) stands 0.0075 out along x, on edges 9e-6 out, each
/// recorded to 0.005: a finished body, and the corner is past the boxes of its faces, which are
/// grown by 0.005 alone. From (10, 2, 2) the corner is 9.9925 away and those boxes 9.995; the
/// near side of a second cube, on the other side of the point, is 9.99497 away.
fn a_loose_corner_and_a_wall(corner_first: bool) -> Brep {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    let cube = |x: f64, y: f64, z: f64| {
        let frame = Frame::new(pt(x, y, z), Vec3::Z, Vec3::X).unwrap();
        block(&frame, [mm(2.0); 3], &doc()).unwrap().body
    };
    let first = cube(-2.0, 0.0, 0.0);
    let record = Some(std::sync::Arc::new(Recorded {
        acc: Accuracy::new(mm(0.005)).unwrap(),
        basis: Basis::Measured,
    }));
    let at = pt(0.0, 2.0, 2.0);
    let corner = first.vertices().find(|v| v.point() == at).unwrap().id();
    let mut draft = first.edit();
    for e in first.edges().filter(|e| e.ends().contains(&corner)) {
        let edge = draft.edge_mut(e.id()).unwrap();
        if let EdgeShape::Curve {
            curve: scx_curve::Curve::Line(line),
            ..
        } = &mut edge.shape
        {
            let o = line.origin();
            *line = scx_curve::Line::new(pt(o.x + 9e-6, o.y, o.z), line.direction()).unwrap();
        }
        edge.accuracy.clone_from(&record);
    }
    let vertex = draft.vertex_mut(corner).unwrap();
    vertex.point = pt(0.0075, 2.0, 2.0);
    vertex.accuracy = record;
    let (first, _) = draft.finish(&doc()).unwrap();
    let second = cube(20.0 - 0.00503, 1.0, 1.0);
    let both = if corner_first {
        [&first, &second]
    } else {
        [&second, &first]
    };
    scx_brep::compound(&both, &doc()).unwrap().0
}

/// The nearest of all the faces is no farther than the nearest of any one of them, whichever body
/// the corner is on, and with every face a NURBS surface.
#[test]
fn a_corner_outside_its_faces_boxes_is_not_left_out() {
    for corner_first in [true, false] {
        let body = a_loose_corner_and_a_wall(corner_first);
        let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap();
        assert_eq!(twin.rewritten.len(), 12, "{:?}", twin.kept);
        for (body, plain) in [(&body, true), (&twin.body, false)] {
            let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
            let (p, stop) = (pt(10.0, 2.0, 2.0), Stop::new());
            let all = closest_to_point(body, &faces, &[], p, &mut b(), &stop);
            let all = all.unwrap().unwrap();
            for &f in &faces {
                let one = closest_to_point(body, &[f], &[], p, &mut b(), &stop);
                let one = one.unwrap().unwrap();
                assert!(one.distance >= all.distance, "{f:?}: {one:?}, all: {all:?}");
            }
            assert!(near(all.distance.mm(), 10.0 - 0.0075), "{all:?}");
            assert!(all.exact || !plain, "{all:?}");
            let many = closest_to_points(body, &faces, &[p], &mut b(), &stop).unwrap();
            assert_eq!(many, [Ok(Some(all))]);
        }
    }
}

/// The search in the tree is charged and stops: one unit short of its work it is exhausted,
/// also where the last of the work is the tree's own, and with that work it answers.
#[test]
fn a_nearest_query_ends_where_its_budget_does() {
    let body = holed(32);
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    for p in [pt(-1.0, 5.0, 1.0), pt(64.0, 5.0, 40.0)] {
        let ask = |limit: u64| {
            let mut budget = Budget::new(limit);
            let got = closest_to_point(&body, &faces, &[], p, &mut budget, &Stop::new());
            (got, budget.used())
        };
        let (want, used) = ask(u64::MAX);
        assert_eq!(ask(used).0, want);
        assert!(want.is_ok());
        for limit in 0..used {
            let got = ask(limit).0;
            assert!(
                matches!(got, Err(BodyqError::Exhausted { .. })),
                "{limit}: {got:?}"
            );
        }
    }
}
