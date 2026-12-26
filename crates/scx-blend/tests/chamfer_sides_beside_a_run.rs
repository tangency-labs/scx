// Written for solidcorex. Apache-2.0.
//! The side of a two-sided chamfer on an upright edge beside a notch's rim
//! ([`scx_blend::sides_kept_along_chains`]): the rim's own upright edges take their side from the
//! arc between them, and the edge next to them, sharing the plate's face, keeps that side.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, Size, TurnChoice, blend, blend_with, edge_faces_along,
    sides_kept_along_chains, two_distance_conic,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The radius of a notch's round bottom, whose centre is at `SPRING` up; it is cut from the top
/// at `HIGH`, its middle at 20 along its face.
const R: f64 = 8.0;
const SPRING: f64 = 12.0;
const HIGH: f64 = 30.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `segs`, drawn in the plane of `x` and up, from `from` along `normal` by `long`.
fn prism(segs: Vec<Segment>, from: Point3, normal: Vec3, x: Vec3, long: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(from, normal, x).unwrap();
    made::extrude(&region, &frame, Span::new(mm(0.0), mm(long)), &doc)
        .unwrap()
        .body
}

/// A plate 40 long, 30 high and 10 thick (y from -10 to 0), a round-bottomed notch cut down
/// through it.
fn notched_plate() -> Brep {
    let p = Point2::new;
    let (left, right) = (p(20.0 - R, SPRING), p(20.0 + R, SPRING));
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, HIGH)),
        Segment::line(p(40.0, HIGH), p(20.0 + R, HIGH)),
        Segment::line(p(20.0 + R, HIGH), right),
        Segment::arc(p(20.0, SPRING), right, left, Sense::Reversed),
        Segment::line(left, p(20.0 - R, HIGH)),
        Segment::line(p(20.0 - R, HIGH), p(0.0, HIGH)),
        Segment::line(p(0.0, HIGH), p(0.0, 0.0)),
    ];
    let y = Vec3::new(0.0, -1.0, 0.0);
    prism(
        segs,
        Point3::new(0.0, 0.0, 0.0),
        y,
        Vec3::new(1.0, 0.0, 0.0),
        10.0,
    )
}

/// The section of a notch, drawn along its side and up, 1 past the top.
fn notch_tool() -> Vec<Segment> {
    let p = Point2::new;
    let (left, right, top) = (20.0 - R, 20.0 + R, HIGH + 1.0);
    vec![
        Segment::arc(
            p(20.0, SPRING),
            p(left, SPRING),
            p(right, SPRING),
            Sense::Forward,
        ),
        Segment::line(p(right, SPRING), p(right, top)),
        Segment::line(p(right, top), p(left, top)),
        Segment::line(p(left, top), p(left, SPRING)),
    ]
}

/// A block 40 by 40 by 30, the same notch cut 5 deep into each of its sides x = 0 and y = 0.
fn twice_notched_block() -> Brep {
    let doc = Document::default();
    let mut b = made::block(&Frame::WORLD, [mm(40.0), mm(40.0), mm(HIGH)], &doc)
        .unwrap()
        .body;
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    for notch in [
        prism(notch_tool(), Point3::new(0.0, 5.0, 0.0), -y, x, 6.0),
        prism(notch_tool(), Point3::new(-1.0, 0.0, 0.0), x, y, 6.0),
    ] {
        b = boolean(
            &b,
            &notch,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
    }
    b
}

fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

/// The notch cut 5 deep into the side y = 0 of a block 30 high on the triangle of `corners`.
fn notched_triangle(corners: [Point2; 3]) -> Brep {
    let doc = Document::default();
    let [a, b, c] = corners;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let sides = [(a, b), (b, c), (c, a)].map(|(p, q)| Segment::line(p, q));
    let block = prism(sides.to_vec(), Point3::new(0.0, 0.0, 0.0), up, x, HIGH);
    let from = Point3::new(0.0, 5.0, 0.0);
    let notch = prism(notch_tool(), from, Vec3::new(0.0, -1.0, 0.0), x, 6.0);
    boolean(
        &block,
        &notch,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn vol(b: &Brep) -> f64 {
    let tight = RelAccuracy::new(1e-11).unwrap();
    volume(
        b,
        tight,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The rim of a notch, a leg, the arc and the other leg, in the face `at` puts it on.
fn rim(b: &Brep, at: impl Fn(f64, f64) -> Point3) -> [EdgeId; 3] {
    let leg = 0.5 * (SPRING + HIGH);
    [(20.0 - R, leg), (20.0, SPRING - R), (20.0 + R, leg)].map(|(u, z)| edge_at(b, at(u, z)))
}

/// The face each edge takes its first size on, the edges in the order given.
fn sides(b: &Brep, edges: &[EdgeId], up: f64) -> Vec<FaceId> {
    let dir = Vec3::new(0.0, 0.0, up);
    let leans: Vec<_> = edges
        .iter()
        .map(|&e| {
            let pair = edge_faces_along(b, e, dir, &mut Budget::unlimited(), &Stop::new());
            (e, pair.unwrap())
        })
        .collect();
    sides_kept_along_chains(b, &leans).unwrap()
}

/// The side of `of` with `edges` asked in every rotation, forwards and back: one answer.
fn side_in_any_order(b: &Brep, edges: &[EdgeId], of: EdgeId, up: f64) -> FaceId {
    let mut found = Vec::new();
    let mut order = edges.to_vec();
    for _ in 0..2 {
        for _ in 0..order.len() {
            order.rotate_left(1);
            let at = order.iter().position(|&e| e == of).unwrap();
            found.push(sides(b, &order, up)[at]);
        }
        order.reverse();
    }
    assert!(found.iter().all(|f| *f == found[0]), "{found:?}");
    found[0]
}

fn shared(b: &Brep, e: EdgeId, g: EdgeId) -> FaceId {
    let of = |e: EdgeId| {
        b.edge(e)
            .unwrap()
            .fins()
            .map(|f| f.face)
            .collect::<Vec<_>>()
    };
    of(e).into_iter().find(|f| of(g).contains(f)).unwrap()
}

/// Each of the plate's four upright corners, beside the rim on its face, takes that face's size
/// as the rim does, whatever the order; the rim keeps its own side.
#[test]
fn an_upright_edge_beside_a_run_takes_the_shared_faces_size() {
    let b = notched_plate();
    for y in [0.0, -10.0] {
        let run = rim(&b, |x, z| Point3::new(x, y, z));
        let face = shared(&b, run[0], run[2]);
        for x in [0.0, 40.0] {
            let corner = edge_at(&b, Point3::new(x, y, 0.5 * HIGH));
            let all = [run[0], run[1], run[2], corner];
            for up in [1.0, -1.0] {
                for e in all {
                    let on_face = side_in_any_order(&b, &all, e, up) == face;
                    assert_eq!(on_face, up < 0.0, "corner x {x}, y {y}, up {up}, {e:?}");
                }
            }
        }
    }
}

/// The same built, 1.7 on the notch's wall and 0.85 on the plate's face: what is cut away is the
/// rim's two prisms and half ring and the corner's prism, and the corner's foot lies 1.7 along
/// the plate's end.
#[test]
fn a_chamfer_beside_a_run_builds_with_the_runs_sizes() {
    let b = notched_plate();
    let (wall, face) = (1.7, 0.85);
    let rim_cut = 0.5 * wall * face * (2.0 * (HIGH - SPRING) + PI * (R + face / 3.0));
    let corner_cut = 0.5 * wall * face * HIGH;
    for x in [0.0, 40.0] {
        let run = rim(&b, |x, z| Point3::new(x, 0.0, z));
        let corner = edge_at(&b, Point3::new(x, 0.0, 0.5 * HIGH));
        let edges = [run[0], run[1], run[2], corner];
        let asks: Vec<BlendAsk> = edges
            .iter()
            .zip(sides(&b, &edges, 1.0))
            .map(|(&e, along)| BlendAsk {
                edges: vec![e],
                size: Size::Chamfer(Chamfer::Distances {
                    first: mm(wall),
                    second: mm(face),
                    along,
                }),
                section: Section::Chord,
            })
            .collect();
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let got = blend(&b, &asks, &mut cx).unwrap().done.body;
        let class = scx_check::check(&got, &mut cx, Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid);
        let cut = vol(&b) - vol(&got);
        assert!((cut - rim_cut - corner_cut).abs() < 1e-6, "x {x}: {cut}");
        let foot = Point3::new(x, -wall, 0.0);
        assert!(
            got.vertices().any(|v| (v.point() - foot).length() < 1e-6),
            "x {x}: no corner at {foot:?}"
        );
    }
}

/// The two-distance fillet of the same edges ([`two_distance_conic`]), 1.7 on the notch's wall and
/// 0.85 on the plate's face, the corner asked first or last. Its section takes away the
/// complement of a quarter ellipse in the two distances' rectangle, along the straight edges as
/// it is and round the half ring by Pappus; the corner's foot lies 1.7 along the plate's end.
#[test]
fn a_two_distance_fillet_beside_a_run_builds_with_the_runs_sizes() {
    let b = notched_plate();
    let (wall, face) = (1.7, 0.85);
    let section = wall * face * (1.0 - PI / 4.0);
    // its first moment about the rim, outward along the plate's face
    let moment = face * face * wall * (5.0 / 6.0 - PI / 4.0);
    let straight = 2.0 * (HIGH - SPRING) + HIGH;
    let want = section * straight + PI * (R * section + moment);
    for x in [0.0, 40.0] {
        let run = rim(&b, |x, z| Point3::new(x, 0.0, z));
        let corner = edge_at(&b, Point3::new(x, 0.0, 0.5 * HIGH));
        for edges in [
            [run[0], run[1], run[2], corner],
            [corner, run[2], run[0], run[1]],
        ] {
            let asks = two_distance_conic(
                &b,
                &edges,
                [mm(wall), mm(face)],
                false,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let doc = Document::default();
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            let options = BlendOptions {
                turn: TurnChoice::Mitre,
                ..BlendOptions::default()
            };
            let got = blend_with(&b, &asks, &options, &mut cx).unwrap().done.body;
            let class = scx_check::check(&got, &mut cx, Scope::Import)
                .unwrap()
                .class;
            assert_eq!(class, Class::Solid);
            let cut = vol(&b) - vol(&got);
            assert!((cut - want).abs() < 1e-6, "x {x}: {cut}, not {want}");
            let foot = Point3::new(x, -wall, 0.0);
            assert!(
                got.vertices().any(|v| (v.point() - foot).length() < 1e-6),
                "x {x}: no corner at {foot:?}"
            );
        }
    }
}

/// The block's edge between two notched sides: beside either rim alone it takes its other face,
/// and the two ask it for different faces. Beside both it takes the face it takes alone,
/// whatever the order, and so do its two halves where it is cut in two.
#[test]
fn an_upright_edge_between_two_runs_that_disagree_keeps_its_own_side() {
    let b = twice_notched_block();
    let middle = Point3::new(0.0, 0.0, 0.5 * HIGH);
    let halves = {
        let e = edge_at(&b, middle);
        let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
            panic!("a corner with no curve");
        };
        let doc = Document::default();
        scx_local::split_edge(&b, e, interval.mid(), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .done
            .body
    };
    let whole = [middle];
    let cut = [0.25, 0.75].map(|t| Point3::new(0.0, 0.0, t * HIGH));
    for (b, at) in [(&b, whole.as_slice()), (&halves, cut.as_slice())] {
        let corner: Vec<EdgeId> = at.iter().map(|&q| edge_at(b, q)).collect();
        let front = rim(b, |x, z| Point3::new(x, 0.0, z));
        let side = rim(b, |y, z| Point3::new(0.0, y, z));
        let beside = |runs: &[&[EdgeId]]| {
            let all = [runs.concat(), corner.clone()].concat();
            let found: Vec<FaceId> = corner
                .iter()
                .map(|&e| side_in_any_order(b, &all, e, 1.0))
                .collect();
            assert!(found.iter().all(|f| *f == found[0]), "{found:?}");
            found[0]
        };
        assert_eq!(beside(&[&front]), shared(b, corner[0], side[0]));
        assert_eq!(beside(&[&side]), shared(b, corner[0], front[0]));
        assert_eq!(beside(&[&front, &side]), beside(&[]));
    }
}

/// A triangular block's three upright edges, a ring in which no choice of sides agrees all round,
/// beside a rim on one of its sides: the two next to the rim take their shared face's size, and
/// the third, asked for different faces by those two, the face it takes alone. The same in every
/// order of the three, the rim asked before, after or between them.
#[test]
fn a_ring_of_three_upright_edges_beside_a_run_has_one_answer() {
    let p = Point2::new;
    let (a, b, c) = (p(0.0, 0.0), p(40.0, 0.0), p(15.0, 30.0));
    let body = notched_triangle([a, b, c]);
    let run = rim(&body, |x, z| Point3::new(x, 0.0, z));
    let ring = [a, b, c].map(|q| edge_at(&body, Point3::new(q.x, q.y, 0.5 * HIGH)));
    let [at_a, at_b, at_c] = ring;
    let want = [
        (at_a, shared(&body, at_a, at_c)),
        (at_b, shared(&body, at_b, at_c)),
        (at_c, sides(&body, &[at_c], 1.0)[0]),
    ];
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        for before in 0..=3 {
            let mut all: Vec<EdgeId> = order.iter().map(|&i| ring[i]).collect();
            all.splice(before..before, run);
            let found = sides(&body, &all, 1.0);
            for (e, face) in want {
                let at = all.iter().position(|&g| g == e).unwrap();
                assert_eq!(found[at], face, "{order:?}, the rim before {before}: {e:?}");
            }
        }
    }
}
