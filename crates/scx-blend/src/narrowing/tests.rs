// Written for solidcorex. Apache-2.0.
//! The closing face at the pin's #1390 vertex, and none where the module docs exclude it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::closes_at;
use crate::{BlendAsk, Chamfer, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extruded(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(z0), mm(z1)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The front quarter of the pin's cube, `[0, 20] x [0, 5] x [0, 20]`, less the cylinder of radius 5
/// about the line x = 10, y = 5: two posts that only the line x = 10, y = 0 joins, so the cut keeps
/// their contact (in the whole cube, joined round the hole, each end gets an edge of its own there,
/// row PF8542). At (10, 0, 20) the faces and edges are the cube's.
fn holed() -> Brep {
    let corners = [[0.0, 0.0], [20.0, 0.0], [20.0, 5.0], [0.0, 5.0]];
    let block = extruded(
        (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
            })
            .collect(),
        0.0,
        20.0,
    );
    let c = Point2::new(10.0, 5.0);
    let ends = [
        Point2::new(15.0, 5.0),
        Point2::new(10.0, 10.0),
        Point2::new(5.0, 5.0),
        Point2::new(10.0, 0.0),
    ];
    let hole = extruded(
        (0..4)
            .map(|i| {
                Segment::ellipse(
                    c,
                    Vec2::new(5.0, 0.0),
                    1.0,
                    [ends[i], ends[(i + 1) % 4]],
                    Sense::Forward,
                )
            })
            .collect(),
        -1.0,
        21.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&block, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

fn asks(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
        section: Section::Chord,
    }]
}

/// The vertex of `body` at `at`, to the Boolean's touching point's accuracy.
fn vertex_at(body: &Brep, at: [f64; 3]) -> VertexId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.vertices()
        .find(|v| (v.point() - at).length() < 1e-5)
        .unwrap()
        .id()
}

fn closes(body: &Brep, edges: Vec<EdgeId>, v: VertexId) -> bool {
    closes_at(
        body,
        &asks(edges),
        v,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Every edge at z = 20 that is the rim or the top's front edge (y = 0).
fn rim_and_front(body: &Brep) -> Vec<EdgeId> {
    let d = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let mut edges = vec![
        edge_at(body, [10.0 - d, 5.0 - d, 20.0]),
        edge_at(body, [10.0 + d, 5.0 - d, 20.0]),
        edge_at(body, [5.0, 0.0, 20.0]),
        edge_at(body, [15.0, 0.0, 20.0]),
    ];
    edges.sort();
    edges.dedup();
    edges
}

/// The pin's `chamfer_hole_rim_touching_a_face` (ops, #1390): the rim and the front edge, one
/// convexity, both blended, leave (10, 0, 20) along one tangent on the top face.
#[test]
fn the_top_face_closes_where_the_rim_touches_the_front_edge() {
    let body = holed();
    let v = vertex_at(&body, [10.0, 0.0, 20.0]);
    assert!(closes(&body, rim_and_front(&body), v));
}

/// The front edge alone: the rim beside it is convex too and not blended, so the blend may
/// run over it; and a box corner of the cube closes no face.
#[test]
fn an_unblended_edge_of_the_same_convexity_or_a_box_corner_closes_nothing() {
    let body = holed();
    let v = vertex_at(&body, [10.0, 0.0, 20.0]);
    let front = edge_at(&body, [5.0, 0.0, 20.0]);
    assert!(!closes(&body, vec![front], v));
    let corner = vertex_at(&body, [0.0, 0.0, 20.0]);
    assert!(!closes(&body, rim_and_front(&body), corner));
}
