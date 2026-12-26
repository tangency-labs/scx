// Written for solidcorex. Apache-2.0.
//! What [`one_touch`] must keep: both crossings of a dip through a face whose rim may pass between them,
//! and the caller's spent budget (PF9899, review 1327E).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::{Brep, Document, Draft, EdgeGeom, FaceRecord, RegionId, ShellRecord, VertexRecord};
use scx_curve::{Ellipse, Line};
use scx_num::cert::Basis;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Plane;
use scx_testkit::bodies::made::{sphere, wire};

use super::*;
use crate::faceface::{Section, section_follows};

const REACH: f64 = 1e-5;
/// The edge's touch and its two crossings of z = 0, along y from the touch.
const AT: [f64; 3] = [0.0, 4e-5, 1.4e-4];
const LENGTH: f64 = 1.8e-4;

/// A face of z = 0 from y = -0.001 up to the upper half of the ellipse 0.001 by 0.00006 about the origin.
fn under_half_ellipse() -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let corners = [(1e-3, 0.0), (-1e-3, 0.0), (-1e-3, -1e-3), (1e-3, -1e-3)]
        .map(|(x, y)| Point3::new(x, y, 0.0));
    let v = corners.map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
    let (a, b) = (Length::from_mm(1e-3), Length::from_mm(6e-5));
    let arc = Curve::Ellipse(Ellipse::new(Frame::WORLD, a, b, Sense::Forward).unwrap());
    let top = EdgeShape::Curve {
        curve: arc,
        interval: Extent1d::new(0.0, PI).unwrap(),
    };
    let mut uses = vec![(
        d.add_edge(EdgeGeom::new(top, [v[0], v[1]])).unwrap(),
        Sense::Forward,
    )];
    for (i, j) in [(1, 2), (2, 3), (3, 0)] {
        let side = EdgeShape::Curve {
            curve: Curve::Line(Line::new(corners[i], corners[j] - corners[i]).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let e = d.add_edge(EdgeGeom::new(side, [v[i], v[j]])).unwrap();
        uses.push((e, Sense::Forward));
    }
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let loops = d.exact_loops(&plane, &[uses], &doc).unwrap();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    d.add_face(FaceRecord::new(plane, [outside, outside], loops))
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The edge from `(0, y, 1e-7)` along `way` y, through z = 0 and back at [`AT`], and its three hits; from
/// its other end `turned`.
fn dip(y: f64, way: f64, turned: bool) -> (Brep, Vec<CurveSurfaceHit>) {
    let k = 1e-7 / (AT[1] * AT[2]);
    // the height's Bezier points: at the ends k (s - a) (s - b), between them its blossom
    let height = [
        1e-7,
        1e-7 - 0.5 * k * LENGTH * (AT[1] + AT[2]),
        k * (LENGTH - AT[1]) * (LENGTH - AT[2]),
    ];
    let mut points: Vec<[f64; 3]> = [0.0, 0.5, 1.0]
        .into_iter()
        .zip(height)
        .map(|(s, z)| [0.0, y + way * LENGTH * s, z])
        .collect();
    if turned {
        points.reverse();
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = Curve::Nurbs(std::sync::Arc::new(
        NurbsCurve::new(knots, points, None).unwrap(),
    ));
    let hits = AT
        .into_iter()
        .zip([Contact::Tangent, Contact::Crossing, Contact::Crossing])
        .map(|(s, contact)| {
            let t = if turned { 1.0 - s / LENGTH } else { s / LENGTH };
            let point = curve.point(t);
            CurveSurfaceHit::Point {
                t,
                uv: scx_num::vector2d::Point2::new(point.x, point.y),
                point,
                contact,
            }
        })
        .collect();
    let whole = Extent1d::new(0.0, 1.0).unwrap();
    let body = wire(&curve, whole, &Document::default()).unwrap();
    (body, hits)
}

/// What is left of the dip's hits on the face.
fn left(
    face: &Brep,
    (edge, hits): &(Brep, Vec<CurveSurfaceHit>),
    budget: &mut Budget,
) -> Result<Vec<CurveSurfaceHit>, BooleanError> {
    let ops = Operands { a: face, b: edge };
    let on = (Side::A, face.faces().next().unwrap());
    let ed = edge.edges().next().unwrap();
    one_touch(ops, ed, on, hits.clone(), REACH, budget, &Stop::new())
}

/// The half ellipse passes between the two crossings, 8e-5 from the touch, where the whole ellipse is
/// nearest at its other half and both its ends are far: only one crossing is on the face, and both stay for
/// the trim. Into the face and out of it, along the edge and against it. Deep in the face the same dip is
/// the touch alone.
#[test]
fn a_dip_over_a_trimmed_arc_keeps_both_crossings() {
    let face = under_half_ellipse();
    for turned in [false, true] {
        for (y, way, want) in [
            (-2e-5, 1.0, 3),
            (1.6e-4, -1.0, 3),
            (-5e-4, 1.0, 1),
            (-5e-4, -1.0, 1),
        ] {
            let got = left(&face, &dip(y, way, turned), &mut Budget::unlimited()).unwrap();
            assert_eq!(
                got.len(),
                want,
                "from {y} by {way}, turned {turned}: {got:?}"
            );
        }
    }
}

/// A sphere's collapsed edge recorded wider than its vertex: a ball that reaches the edge's record and not
/// the vertex is not clear of it. Clear of the same pole with no record, and past the record.
#[test]
fn a_ball_within_a_collapsed_edges_record_is_not_clear_of_it() {
    let doc = Document::default();
    let bare = sphere(&Frame::WORLD, Length::from_mm(1.0), &doc)
        .unwrap()
        .body;
    let pole = |b: &Brep| {
        let north = |e: &Edge<'_>| {
            matches!(e.shape(), EdgeShape::Collapsed)
                && e.ends()
                    .iter()
                    .all(|&v| b.vertex(v).unwrap().point().z > 0.0)
        };
        b.edges().find(north).unwrap().id()
    };
    let mut d = bare.edit();
    d.edge_mut(pole(&bare)).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(1e-4)).unwrap(),
        basis: Basis::Measured,
    }));
    let wide = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let x: f64 = 0.00025;
    let p = Point3::new(x, 0.0, (1.0 - x * x).sqrt());
    for (body, ball, want) in [
        (&wide, 2e-4, false),
        (&bare, 2e-4, true),
        (&wide, 1e-4, true),
    ] {
        let ops = Operands { a: body, b: body };
        let rim = body.edge(pole(body)).unwrap();
        let budget = &mut Budget::unlimited();
        let got = clear_of(ops, Side::A, rim, (p, ball), budget, &Stop::new());
        assert_eq!(got, Ok(want), "{ball}");
    }
}

/// A budget spent beside a touch, at any charge of it, is the caller's: never a crossing kept or dropped.
#[test]
fn a_budget_spent_beside_a_touch_ends_the_operation() {
    let face = under_half_ellipse();
    for y in [-5e-4, -2e-5] {
        let run = dip(y, 1.0, false);
        let mut spent = Budget::unlimited();
        let whole = left(&face, &run, &mut spent).unwrap();
        assert!(spent.used() > 0, "{y}");
        for limit in 0..spent.used() {
            let got = left(&face, &run, &mut Budget::new(limit));
            assert_eq!(got, Err(BooleanError::Exhausted { limit }), "{y}");
        }
        let enough = left(&face, &run, &mut Budget::new(spent.used()));
        assert_eq!(enough, Ok(whole), "{y}");
    }
}

/// Whether an edge follows its section reads the caller's budget too, and one spent is no answer.
#[test]
fn a_budget_spent_beside_a_section_ends_the_operation() {
    let line = |rise: f64| {
        let along = scx_num::vector3d::Vec3::new(1.0, 0.0, rise);
        Curve::Line(Line::new(Point3::ORIGIN, along).unwrap())
    };
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let section = Section {
        faces: [scx_brep::FaceId::from_raw(0); 2],
        curve: line(0.0),
        t: over,
        contact: scx_ssi::analytic::Contact::Transversal,
        ends: Some([0, 1]),
        pcurves: [None, None],
        stated: None,
        gaps: [None; 2],
        near: Length::ZERO,
        near_faces: false,
        sampled: None,
    };
    let own = [section];
    let ask = |rise: f64, budget: &mut Budget| {
        section_follows(&own, [1, 0], &line(rise), over, REACH, budget, &Stop::new())
    };
    assert_eq!(ask(1e-7, &mut Budget::unlimited()), Ok(true));
    assert_eq!(ask(1e-3, &mut Budget::unlimited()), Ok(false));
    assert_eq!(
        ask(1e-7, &mut Budget::new(0)),
        Err(BooleanError::Exhausted { limit: 0 })
    );
}
