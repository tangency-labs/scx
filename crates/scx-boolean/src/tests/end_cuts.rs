// Written for solidcorex. Apache-2.0.
//! Row `PF6816`: the crossings stage 2 reads as an edge end's touch are one removal per edge
//! and end ([`crate::points::end_cuts`]). A closed edge has one vertex at both ends, and loses
//! a sliver at each.

use std::collections::BTreeSet;
use std::f64::consts::TAU;

use scx_brep::{Brep, Document, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::EdgeEnd;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{Span, extrude};

use super::face_face::cyl;
use super::pt;
use crate::contact::{Contact, Member, On, Touched};
use crate::geom::{Operands, Side, surface_foot};
use crate::imprint::boxes_holding;
use crate::points::{EndCut, VertexTouch, end_cuts, face_touch_of_vertex};

/// The contacts' reach.
const REACH: f64 = 2e-6;

/// A tool standing on the unit cylinder's seam corner `(1, 0, 0)`, from `z` -1 to 2: its walls
/// `x + k y = 1` for `y > 0` and `x - 0.9 k y = 1` for `y < 0`, and those two walls' faces.
fn tool(k: f64, doc: Document) -> (Brep, [FaceId; 2]) {
    let p = Point2::new;
    let corners = [
        p(1.0, 0.0),
        p(1.0 - 1.8 * k, -2.0),
        p(3.0, -2.0),
        p(3.0, 2.0),
        p(1.0 - 2.0 * k, 2.0),
    ];
    let sides = (0..5).map(|i| Segment::line(corners[i], corners[(i + 1) % 5]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let frame = Frame::new(pt([0.0, 0.0, 0.0]), Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(-1.0), Length::from_mm(2.0));
    let made = extrude(&region, &frame, span, &doc).unwrap();
    let walls = &made.faces.walls[0];
    (made.body, [walls[4], walls[0]])
}

fn contact(mine: Member, theirs: Member) -> Contact {
    Contact {
        members: [mine, theirs],
        reach: REACH,
        tangent: false,
        sampled: [None, None],
        banded: false,
        off_end: [false; 2],
        placed_by: None,
        closing: false,
        by_section: false,
    }
}

/// A circle's crossings with the two walls of a corner on its seam, `2 atan k` past its start
/// and `2 atan 0.9 k` short of its end, are two slivers with no more than the seam's vertex in
/// common, in whichever order they are found. The first crossing found three times over, and a
/// place nearer the start, are the first sliver's.
#[test]
fn a_closed_edges_two_ends_are_two_removals() {
    let doc = Document::default();
    let cylinder = cyl([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], 1.0, 1.0, doc);
    let seam = pt([1.0, 0.0, 0.0]);
    let rim = cylinder
        .edges()
        .find(|e| e.start().id() == e.end().id() && e.start().point().distance(seam) < 1e-12)
        .unwrap();
    let v = rim.start().id();
    let on_circle = |t: f64| pt([fmath::cos(t), fmath::sin(t), 0.0]);
    for k in [4e-4, 6e-4, 8e-4, 1e-3] {
        let (tool, walls) = tool(k, doc);
        let ops = Operands {
            a: &cylinder,
            b: &tool,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let upright = tool
            .edges()
            .find(|e| {
                [e.start(), e.end()].iter().all(|v| {
                    let p = v.point();
                    (p.x - 1.0).abs() < 1e-12 && p.y.abs() < 1e-12
                })
            })
            .unwrap();
        let corner = contact(
            Member {
                on: On::Vertex(v),
                point: seam,
            },
            Member {
                on: On::Edge {
                    edge: upright.id(),
                    t: match upright.shape() {
                        scx_brep::EdgeShape::Curve { curve, interval } => {
                            curve
                                .invert_within(seam, Some(interval), &mut budget, &stop)
                                .unwrap()
                                .foot()
                                .at
                        }
                        scx_brep::EdgeShape::Collapsed => panic!("the upright has a curve"),
                    },
                },
                point: seam,
            },
        );
        let mut crossing = |t: f64, face: FaceId| {
            let p = on_circle(t);
            let (uv, on, _) =
                surface_foot(tool.face(face).unwrap(), Side::B, p, &mut budget, &stop).unwrap();
            contact(
                Member {
                    on: On::Edge { edge: rim.id(), t },
                    point: p,
                },
                Member {
                    on: On::Face { face, uv },
                    point: on,
                },
            )
        };
        let (far, last) = (2.0 * fmath::atan(k), TAU - 2.0 * fmath::atan(0.9 * k));
        let contacts = vec![
            corner,
            crossing(0.5 * far, walls[0]),
            crossing(far, walls[0]),
            crossing(far * (1.0 - 1e-9), walls[0]),
            crossing(far * (1.0 - 2e-9), walls[0]),
            crossing(last, walls[1]),
        ];
        let touched = Touched::of_side(ops, Side::B, &walls);
        let held = BTreeSet::from([(Side::A, v)]);
        for reversed in [false, true] {
            let mut contacts = contacts.clone();
            if reversed {
                contacts.reverse();
            }
            let touches: Vec<VertexTouch> = contacts
                .iter()
                .filter_map(|c| {
                    face_touch_of_vertex(
                        ops,
                        &touched,
                        &crate::given::Given::NONE,
                        &contacts,
                        &[],
                        &held,
                        c,
                        &mut budget,
                        &stop,
                    )
                    .unwrap()
                })
                .collect();
            assert_eq!(touches.len(), 5, "k {k}, reversed {reversed}");
            assert!(touches.iter().all(|t| t.removes && t.vertex == v));
            let cut = |at: Vec<Point3>, end: EdgeEnd, t: f64, wall: FaceId| EndCut {
                side: Side::A,
                edge: rim.id(),
                vertex: v,
                at,
                end,
                t,
                faces: vec![wall],
            };
            let first = [1.0, 1.0 - 1e-9, 1.0 - 2e-9, 0.5].map(|s| on_circle(s * far));
            assert_eq!(
                end_cuts(&touches),
                [
                    cut(first.to_vec(), EdgeEnd::Start, far, walls[0]),
                    cut(vec![on_circle(last)], EdgeEnd::End, last, walls[1])
                ],
                "k {k}, reversed {reversed}"
            );
        }
    }
}

/// Slivers from one end lie one in the other by the crossings' parameters: round a circle the
/// farther along can be the nearer to the vertex. A crossing that removes nothing is in none.
#[test]
fn an_ends_crossings_are_ordered_along_the_edge() {
    let round = |t: f64| pt([fmath::cos(t), fmath::sin(t), 0.0]);
    let touch = |end: EdgeEnd, t: f64, removes: bool| VertexTouch {
        side: Side::B,
        edge: EdgeId::from_raw(3),
        vertex: VertexId::from_raw(7),
        end,
        t,
        faces: vec![FaceId::from_raw(1)],
        at: round(t),
        removes,
        corner: None,
    };
    let (start, end) = (EdgeEnd::Start, EdgeEnd::End);
    assert!(round(5.0).distance(round(0.0)) < round(3.0).distance(round(0.0)));
    let mut touches = vec![
        touch(start, 3.0, true),
        touch(end, 3.5, true),
        touch(start, 5.0, true),
        touch(end, 1.0, true),
        touch(start, 6.0, false),
    ];
    for _ in 0..2 {
        let at: Vec<Vec<Point3>> = end_cuts(&touches).into_iter().map(|c| c.at).collect();
        assert_eq!(at, [[round(5.0), round(3.0)], [round(1.0), round(3.5)]]);
        touches.reverse();
    }
}

/// One removal names the piece of a face each of its crossings is on, not the farthest's alone,
/// and every piece where a crossing is in none of their boxes.
#[test]
fn a_removal_names_the_pieces_all_its_crossings_are_on() {
    let p = Point2::new;
    let piece = |i: u32, u: f64| {
        let b = Extent2d::from_corners(p(u, 0.0), p(u + 1.0, 1.0)).unwrap();
        (FaceId::from_raw(i), Some(b))
    };
    let pieces = [piece(4, 0.0), piece(5, 2.0), piece(6, 4.0)];
    let named = |uvs: &[Point2]| -> Vec<u32> {
        let named = boxes_holding(&pieces, uvs);
        named.into_iter().map(FaceId::raw).collect()
    };
    let (near, far) = (p(0.5, 0.5), p(2.5, 0.5));
    assert_eq!(named(&[far]), [5]);
    assert_eq!(named(&[far, near]), [4, 5]);
    assert_eq!(named(&[near, far]), [4, 5]);
    assert_eq!(named(&[far, p(9.0, 0.5)]), [4, 5, 6]);
}
