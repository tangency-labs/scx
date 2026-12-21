// Written for solidcorex. Apache-2.0.
//! Vertex joints (research 74 §34, BW11), against closed forms: the turn of two edges at a
//! corner, a line running on into its tangent arc, the sign of convexity at an L section's
//! corners, and the angle between two planar directions. These are the pin's
//! `a_box_corner_turns_a_right_angle`, `a_line_runs_on_into_its_tangent_arc_without_a_turn`,
//! `an_l_section_s_inside_corner_is_concave`, `joint_turn_is_the_angle_between_the_directions`
//! and `a_zero_or_non_finite_joint_direction_is_refused`, whose bodies are testkit's.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;
use crate::common;

use std::f64::consts::{FRAC_PI_2, PI};

use along_common::{between, doc, extrude_polygon, extruded, nurbs_crease, stadium};
use scx_bodyq::{
    BodyqError, BodyqRefusal, Convexity, Leaving, Missing, RadialSector, Turn, convex_at,
    convex_mid, joint_turn, leaving, radial_sector, turn_at,
};
use scx_brep::{Brep, EdgeId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::Segment;
use scx_testkit::bodies::made::{block, cylinder};

/// Half a degree: the smooth angle of the pin's tests.
const SMOOTH: f64 = 0.5 * PI / 180.0;

fn shared(body: &Brep, e: EdgeId, f: EdgeId) -> VertexId {
    let a = body.edge(e).unwrap().ends();
    let b = body.edge(f).unwrap().ends();
    *a.iter().find(|v| b.contains(v)).expect("a shared vertex")
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

#[test]
fn a_box_corner_turns_a_right_angle() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let f = m.faces;
    // The top's front edge (y = 0, z = 4) and left edge (x = 0, z = 4) meet at (0, 0, 4).
    let e = between(&m.body, f.top, f.sides[0])[0];
    let g = between(&m.body, f.top, f.sides[3])[0];
    let v = shared(&m.body, e, g);
    assert_eq!(
        m.body.vertex(v).unwrap().point().to_array(),
        [0.0, 0.0, 4.0]
    );
    let Turn::Angle(t) = turn_at(&m.body, e, g, v).unwrap() else {
        panic!("both directions")
    };
    assert!((t - FRAC_PI_2).abs() < 1e-12, "{t}");
    // The turn is the same either way round.
    let Turn::Angle(back) = turn_at(&m.body, g, e, v).unwrap() else {
        panic!()
    };
    assert!((back - t).abs() < 1e-15);
}

#[test]
fn a_line_runs_on_into_its_tangent_arc_without_a_turn() {
    let (body, f) = stadium();
    // The line y = 5 (segment 0) and the arc (segment 1) meet the end cap in the top edges;
    // they share the vertex (6, 5, 3).
    let line = between(&body, f.walls[0][0], f.end)[0];
    let arc = between(&body, f.walls[0][1], f.end)[0];
    let v = shared(&body, line, arc);
    assert_eq!(body.vertex(v).unwrap().point().to_array(), [6.0, 5.0, 3.0]);
    let Turn::Angle(t) = turn_at(&body, line, arc, v).unwrap() else {
        panic!("both directions")
    };
    assert!(t < 1e-12, "{t}");
    // and the wall's vertical edge there turns square from both
    let wall = between(&body, f.walls[0][0], f.walls[0][1])[0];
    for from in [line, arc] {
        let Turn::Angle(t) = turn_at(&body, from, wall, v).unwrap() else {
            panic!("both directions")
        };
        assert!((t - FRAC_PI_2).abs() < 1e-12, "{t}");
    }
}

#[test]
fn an_l_section_s_inside_corner_is_concave() {
    // The L section (0, 0), (10, 0), (10, 4), (4, 4), (4, 10), (0, 10), 5 high: its vertical
    // edge at (4, 4) is the inside corner, the one at (10, 0) an outside one.
    let (body, f) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    );
    for (a, b, convex) in [(2, 3, false), (0, 1, true)] {
        let e = between(&body, f.walls[0][a], f.walls[0][b])[0];
        for v in body.edge(e).unwrap().ends() {
            assert_eq!(
                convex_at(&body, e, v, SMOOTH).unwrap(),
                if convex {
                    Convexity::Convex
                } else {
                    Convexity::Concave
                },
                "walls {a} {b} at {v:?}"
            );
        }
    }
    // Every other long edge of the L is convex or concave by its corner: the other four
    // vertical edges are convex, and every edge of a cap is convex.
    let mut convex = 0;
    let mut concave = 0;
    for e in body.edges() {
        for v in e.ends() {
            match convex_at(&body, e.id(), v, SMOOTH).unwrap() {
                Convexity::Convex => convex += 1,
                Convexity::Concave => concave += 1,
                other => panic!("{other:?}"),
            }
        }
    }
    // 18 edges, 2 ends each: only the one vertical edge at (4, 4) is concave, and also the
    // two cap edges along the inside corner are not (they meet the cap square, convex).
    assert_eq!((convex, concave), (34, 2));
}

#[test]
fn a_box_is_convex_all_round_and_tangent_faces_have_no_convexity() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    for e in m.body.edges() {
        for v in e.ends() {
            assert_eq!(
                convex_at(&m.body, e.id(), v, SMOOTH).unwrap(),
                Convexity::Convex
            );
        }
    }
    // The stadium's wall edge between a line and its arc: the faces are tangent.
    let (body, f) = stadium();
    let wall = between(&body, f.walls[0][0], f.walls[0][1])[0];
    let v = body.edge(wall).unwrap().ends()[0];
    assert_eq!(
        convex_at(&body, wall, v, SMOOTH).unwrap(),
        Convexity::Tangent
    );
    // A smooth angle that is not an angle is refused.
    for bad in [0.0, -1.0, FRAC_PI_2, f64::NAN] {
        assert_eq!(
            convex_at(&body, wall, v, bad),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance))
        );
    }
}

/// The pin's radial-sector read (`is_convex_radial_sector`, five samples within 2 degrees):
/// an L section's inside corner is concave from either wall and its outside corner convex,
/// each sample charging a unit; a tangent joint is convex (its dots are zero); a sheet's free
/// edge has no radial partner (the pin's error) and charges nothing; a sheet's crease bounds
/// no material; a spent budget or a stop ends the read.
#[test]
fn the_radial_sector_reads_the_pin_s_branches() {
    let two = 2.0_f64.to_radians();
    let read = |body: &Brep, e: EdgeId, face, budget: &mut Budget| {
        radial_sector(body, e, face, 5, two, budget, &Stop::new())
    };
    let (body, f) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    );
    let inside = between(&body, f.walls[0][2], f.walls[0][3])[0];
    for face in [f.walls[0][2], f.walls[0][3]] {
        let mut budget = Budget::unlimited();
        // the first of the samples at (i + 1) / 6 of the interval
        let scx_brep::EdgeShape::Curve { interval, .. } = body.edge(inside).unwrap().shape() else {
            panic!("collapsed");
        };
        let at = interval.min() + interval.length() / 6.0;
        assert_eq!(
            read(&body, inside, face, &mut budget),
            Ok(RadialSector::Concave { at })
        );
        assert_eq!(budget.used(), 1);
    }
    let outside = between(&body, f.walls[0][0], f.walls[0][1])[0];
    let mut budget = Budget::unlimited();
    assert_eq!(
        read(&body, outside, f.walls[0][0], &mut budget),
        Ok(RadialSector::Convex)
    );
    assert_eq!(budget.used(), 5);
    assert!(matches!(
        read(&body, outside, f.walls[0][0], &mut Budget::new(2)),
        Err(BodyqError::Exhausted { .. })
    ));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        radial_sector(
            &body,
            outside,
            f.walls[0][0],
            5,
            two,
            &mut Budget::unlimited(),
            &stop
        ),
        Err(BodyqError::Cancelled)
    );
    let (stadium, s) = stadium();
    let tangent = between(&stadium, s.walls[0][0], s.walls[0][1])[0];
    assert_eq!(
        read(&stadium, tangent, s.walls[0][0], &mut Budget::unlimited()),
        Ok(RadialSector::Convex)
    );
    let (sheet, face, edges) = common::square_sheet();
    let mut budget = Budget::unlimited();
    assert_eq!(
        read(&sheet, edges[0], face, &mut budget),
        Ok(RadialSector::NoPartner)
    );
    assert_eq!(budget.used(), 0);
    let (sheet, crease) = nurbs_crease();
    let fin = sheet.edge(crease).unwrap().fins().next().unwrap();
    assert!(matches!(
        read(&sheet, crease, fin.face, &mut Budget::unlimited()),
        Ok(RadialSector::NoMaterial { .. })
    ));
}

#[test]
fn a_sheet_has_no_inside_corner() {
    // Both sides of a sheet's face are the outside: no material.
    let (sheet, crease) = nurbs_crease();
    let v = sheet.edge(crease).unwrap().ends()[0];
    assert!(matches!(
        convex_at(&sheet, crease, v, SMOOTH).unwrap(),
        Convexity::NoMaterial { .. }
    ));
}

#[test]
fn leaving_is_the_tangent_away_from_the_vertex() {
    let m = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let f = m.faces;
    let e = between(&m.body, f.top, f.sides[0])[0];
    let [a, b] = m.body.edge(e).unwrap().ends();
    let (pa, pb) = (
        m.body.vertex(a).unwrap().point(),
        m.body.vertex(b).unwrap().point(),
    );
    let along = (pb - pa) * (1.0 / pa.distance(pb));
    let Leaving::Direction(d) = leaving(&m.body, e, a).unwrap() else {
        panic!()
    };
    assert!((d - along).length() < 1e-15, "{d:?}");
    let Leaving::Direction(d) = leaving(&m.body, e, b).unwrap() else {
        panic!()
    };
    assert!((d + along).length() < 1e-15, "{d:?}");
    // A vertex that is no end of the edge.
    let other = m
        .body
        .vertices()
        .map(scx_brep::Vertex::id)
        .find(|v| *v != a && *v != b)
        .unwrap();
    assert_eq!(
        leaving(&m.body, e, other),
        Err(BodyqError::Refused(BodyqRefusal::NotAnEnd {
            edge: e,
            vertex: other
        }))
    );
    // A rim circle starts and ends at one vertex: which end is meant is not said.
    let c = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    let rim = between(&c.body, c.faces.wall, c.faces.top)[0];
    let v = c.body.edge(rim).unwrap().ends()[0];
    assert_eq!(
        leaving(&c.body, rim, v).unwrap(),
        Leaving::Missing(Missing::Closed)
    );
    assert!(matches!(
        turn_at(&c.body, rim, rim, v).unwrap(),
        Turn::Undefined {
            why: Missing::Closed,
            ..
        }
    ));
    assert_eq!(
        convex_at(&c.body, rim, v, SMOOTH).unwrap(),
        Convexity::NoEnd(Missing::Closed)
    );
}

#[test]
fn joint_turn_is_the_angle_between_the_directions() {
    let close = |a: f64, b: f64| (a - b).abs() < 1e-12;
    assert!(close(joint_turn([1.0, 0.0], [2.0, 0.0]).unwrap(), 0.0));
    assert!(close(
        joint_turn([1.0, 0.0], [0.0, 3.0]).unwrap(),
        FRAC_PI_2
    ));
    assert!(close(
        joint_turn([0.0, 1.0], [1.0, 0.0]).unwrap(),
        FRAC_PI_2
    ));
    assert!(close(joint_turn([1.0, 0.0], [-1.0, 0.0]).unwrap(), PI));
    // Scale plays no part, at any size: a direction of 1e-200 and one of 1e200.
    assert!(close(
        joint_turn([1e-200, 0.0], [0.0, 1e200]).unwrap(),
        FRAC_PI_2
    ));
    // A small turn is exact to its own size, not to the arithmetic's.
    let t = 1e-9_f64;
    let turn = joint_turn([1.0, 0.0], [1.0, t]).unwrap();
    assert!((turn - t).abs() < 1e-24, "{turn}");
    // Near pi, too.
    let turn = joint_turn([1.0, 0.0], [-1.0, t]).unwrap();
    assert!((turn - (PI - t)).abs() < 1e-15, "{turn}");
}

#[test]
fn a_zero_or_non_finite_joint_direction_is_refused() {
    assert_eq!(
        joint_turn([0.0, 0.0], [1.0, 0.0]),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    assert_eq!(
        joint_turn([1.0, 0.0], [0.0, -0.0]),
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    );
    assert_eq!(
        joint_turn([f64::NAN, 0.0], [1.0, 0.0]),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    assert_eq!(
        joint_turn([1.0, 0.0], [f64::INFINITY, 0.0]),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
}

#[test]
fn a_notch_s_rim_is_convex_and_a_bulge_s_concave_where_the_arc_meets_the_line_square() {
    // A 10 x 10 square with a semicircle of radius 3 about (5, 10) cut out of its top (a
    // bore wall): the arc leaves the line y = 10 at 90 degrees at (8, 10) and (2, 10), where
    // the material's wedge is a right angle. With the semicircle added on top instead (a boss
    // wall) the wedge there is 270 degrees.
    let p = |x: f64, y: f64| Point2::new(x, y);
    for (sense, convex) in [(Sense::Reversed, true), (Sense::Forward, false)] {
        let segs = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
            Segment::line(p(10.0, 10.0), p(8.0, 10.0)),
            Segment::arc(p(5.0, 10.0), p(8.0, 10.0), p(2.0, 10.0), sense),
            Segment::line(p(2.0, 10.0), p(0.0, 10.0)),
            Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
        ];
        let (body, f) = extruded(segs, 4.0);
        let arc_wall = f.walls[0][3];
        for side_wall in [f.walls[0][2], f.walls[0][4]] {
            let e = between(&body, arc_wall, side_wall)[0];
            for v in body.edge(e).unwrap().ends() {
                assert_eq!(
                    convex_at(&body, e, v, SMOOTH).unwrap(),
                    if convex {
                        Convexity::Convex
                    } else {
                        Convexity::Concave
                    },
                    "convex {convex}"
                );
            }
        }
    }
}

#[test]
fn convex_mid_reads_a_closed_rim_and_agrees_with_the_ends_elsewhere() {
    // A rim circle has no distinct end, but its middle is convex: the wall and a cap meet at
    // a right angle all round.
    let c = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    for cap in [c.faces.top, c.faces.bottom] {
        let rim = between(&c.body, c.faces.wall, cap)[0];
        assert_eq!(convex_mid(&c.body, rim, SMOOTH).unwrap(), Convexity::Convex);
    }
    // On an L section the middle reading is the end reading: concave only at the inside
    // corner.
    let (body, f) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 4.0],
            [4.0, 4.0],
            [4.0, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    );
    for e in body.edges() {
        let v = e.ends()[0];
        assert_eq!(
            convex_mid(&body, e.id(), SMOOTH).unwrap(),
            convex_at(&body, e.id(), v, SMOOTH).unwrap()
        );
    }
    let inside = between(&body, f.walls[0][2], f.walls[0][3])[0];
    assert_eq!(
        convex_mid(&body, inside, SMOOTH).unwrap(),
        Convexity::Concave
    );
    // The same refusals as convex_at.
    assert!(convex_mid(&body, inside, 0.0).is_err());
}

/// The pin's #22977: how far a frame and a rigid placement moved. A turn by a known angle about
/// an axis through a point, after a placement of its own, reads that angle and the shift of
/// the origin, over the whole range to a half turn; a frame flipped end for end (the pin's
/// relinked box, its +X end face now facing −X) turns its Z axis through pi.
#[test]
fn a_placement_turned_about_an_axis_moved_by_that_angle() {
    use scx_bodyq::{frame_moved, pose_moved};
    use scx_num::math::Affine;
    use scx_num::vector3d::{Point3, Vec3};
    let start = Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(0.3, 0.4, 1.2), 0.7)
        .unwrap()
        * Affine::translation(Vec3::new(10.0, 0.0, -4.0));
    for angle in [0.0, 1e-9, 0.1, 1.0, FRAC_PI_2, 3.0, PI - 1e-9, PI] {
        let turn = Affine::rotation(
            Point3::new(5.0, 7.0, -1.0),
            Vec3::new(-1.0, 2.0, 0.5),
            angle,
        )
        .unwrap();
        let moved = turn * start;
        let got = pose_moved(&moved, &start);
        assert!((got.turn - angle).abs() < 1e-14, "{angle}: {}", got.turn);
        let want = (moved.translation_part() - start.translation_part()).length();
        assert!((got.shift - want).abs() < 1e-12, "{angle}: {}", got.shift);
        assert!((pose_moved(&start, &moved).turn - angle).abs() < 1e-14);
    }
    // A face's frame on the end of a 100 mm box, turned a half turn about the box's vertical
    // axis at its centre: its origin crosses the box and its Z axis faces the other way.
    let face = Affine::from_axes(Vec3::Y, Vec3::Z, Vec3::X, Point3::new(100.0, 20.0, 10.0));
    let half = Affine::rotation(Point3::new(50.0, 20.0, 0.0), Vec3::Z, PI).unwrap();
    let got = frame_moved(&face, &(half * face));
    assert!(
        (got.shift - 100.0).abs() < 1e-12 && (got.turn - PI).abs() < 1e-12,
        "{got:?}"
    );
    let same = frame_moved(&face, &face);
    assert_eq!((same.shift, same.turn), (0.0, 0.0));
}
