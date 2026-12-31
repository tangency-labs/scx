// Written for solidcorex. Apache-2.0.
//! A round along the slanted end of a bar whose top's curvature jumps inside it (row `PF9437`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, Located, Locus, Origin};
use scx_check::Scope;
use scx_make::loft::{self, Loft, LoftRules, loft};
use scx_make::{Span, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment, nurbs_segments};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The top of a bar: a clamped B-spline over y from -8 to 8.
#[derive(Clone, Copy)]
struct Top {
    degree: usize,
    inner: &'static [f64],
    points: &'static [[f64; 2]],
}

const ONE: Top = Top {
    degree: 2,
    inner: &[0.5],
    points: &[[-8.0, 10.0], [-4.0, 10.0], [4.0, 10.0], [8.0, 4.0]],
};

/// Three inner knots, and cubics: at a double knot the curvature jumps, at a simple one
/// it does not.
const THREE: Top = Top {
    degree: 2,
    inner: &[0.25, 0.5, 0.75],
    points: &[
        [-8.0, 9.0],
        [-6.0, 10.0],
        [-2.0, 10.5],
        [2.0, 9.5],
        [6.0, 8.0],
        [8.0, 5.0],
    ],
};
const CUBIC: Top = Top {
    degree: 3,
    inner: &[0.5, 0.5],
    points: &[
        [-8.0, 9.0],
        [-5.0, 10.0],
        [-2.0, 10.5],
        [2.0, 10.0],
        [5.0, 9.0],
        [8.0, 6.0],
    ],
};
const SMOOTH: Top = Top {
    degree: 3,
    inner: &[0.5],
    points: &[
        [-8.0, 9.0],
        [-5.0, 10.0],
        [0.0, 10.5],
        [5.0, 9.0],
        [8.0, 6.0],
    ],
};

/// The bar between x = -20 and x = 20 under `top`, its floor at z = 0, less what lies past the
/// upright plane through (0, -12) turned by `angle` degrees from the bar's own direction.
fn bar(top: Top, angle: f64) -> Brep {
    let d = top.degree;
    let mut knots = vec![0.0; d + 1];
    knots.extend(top.inner);
    knots.extend(vec![1.0; d + 1]);
    let spline = NurbsCurve::new(
        KnotVector::new(d, knots).unwrap(),
        top.points.to_vec(),
        None,
    )
    .unwrap();
    let mut segs = nurbs_segments(&spline).unwrap();
    let mut joins = vec![true; segs.len()];
    joins[0] = false;
    let p = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let (a, b) = (p(top.points[0]), p(*top.points.last().unwrap()));
    let (c, e) = (p([b.x, 0.0]), p([a.x, 0.0]));
    segs.extend([
        Segment::line(b, c),
        Segment::line(c, e),
        Segment::line(e, a),
    ]);
    joins.extend([false; 3]);
    let at = |x: f64| {
        Frame::new(
            Point3::new(x, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
        )
        .unwrap()
    };
    let whole = with_cx(Proofs::Sample, |cx| {
        let s = |x| loft::Section::new(at(x), segs.clone()).with_joins(joins.clone());
        loft(&[s(-20.0), s(20.0)], &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    });
    let slope = fmath::tan(angle.to_radians());
    let q = |x: f64, y: f64| Point2::new(x, y);
    let away = vec![
        Segment::line(q(0.0, -12.0), q(60.0, -12.0)),
        Segment::line(q(60.0, -12.0), q(60.0, 12.0)),
        Segment::line(q(60.0, 12.0), q(24.0 * slope, 12.0)),
        Segment::line(q(24.0 * slope, 12.0), q(0.0, -12.0)),
    ];
    with_cx(Proofs::Sample, |cx| {
        let region = Region::new(away, vec![], cx.doc.resolution()).unwrap();
        let span = Span::new(mm(-5.0), mm(20.0));
        let tool = extrude_joined(&region, &[], &Frame::WORLD, span, cx)
            .unwrap()
            .body;
        boolean(&whole, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The top edge of the slanted end.
fn end_edges(body: &Brep, angle: f64) -> Vec<EdgeId> {
    let slope = fmath::tan(angle.to_radians());
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.25, 0.5, 0.75].iter().all(|&s| {
                let q = curve.point(interval.min() + s * interval.length());
                (q.x - (q.y + 12.0) * slope).abs() < 1e-4 && q.z > 1.0 && q.y.abs() < 7.99
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!found.is_empty(), "a top edge at the end");
    found
}

/// The edges of the hole's rim on the bar's top.
fn rim(body: &Brep, r: f64, y: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 0.3, 0.7].iter().all(|&s| {
                let q = curve.point(interval.min() + s * interval.length());
                let off = Vec3::new(q.x + 10.0, q.y - y, 0.0).length();
                (off - r).abs() < 1e-4 && q.z > 1.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `edges` of `body` rounded by `r`, checked in full: the volume the round takes and its faces.
fn round(body: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> (f64, usize) {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(proofs, |cx| {
        let made = blend_with(body, &[ask], &BlendOptions::default(), cx).unwrap();
        let out = made.done.body;
        let found = scx_check::check(&out, cx, Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{proofs:?} r {r}: {:?}", found.list);
        (
            vol(body) - vol(&out),
            out.faces().count() - body.faces().count(),
        )
    })
}

/// The ball comes to the top's knot lines at a slant and leaves them in another direction: the
/// rail has a vertex there. The volumes are the space under the envelope of the balls,
/// integrated from the spline and the cutting plane alone.
#[test]
fn a_round_along_a_slanted_end_turns_at_the_tops_knot_lines() {
    for (top, angle, r, took) in [
        (ONE, 20.0, 0.5, 1.393852),
        (ONE, 20.0, 1.0, 5.636796),
        (THREE, 20.0, 1.0, 5.151595),
        (CUBIC, -35.0, 1.0, 3.915101),
        (CUBIC, 20.0, 2.0, 19.141959),
        // the contact passes a knot line a hair beside a place it is looked for at
        (THREE, -20.0, 2.0, 14.395543),
    ] {
        let body = bar(top, angle);
        let edges = end_edges(&body, angle);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (v, _) = round(&body, edges.clone(), r, proofs);
            assert!((v - took).abs() < 2e-5, "{angle} r {r} {proofs:?}: {v}");
        }
    }
}

/// Where the ball crosses the line square to it, or the curvature does not jump there, the
/// contact goes straight on and the round is one face.
#[test]
fn a_round_whose_contact_does_not_turn_stays_one_face() {
    for (top, angle, r, took) in [(ONE, 0.0, 1.0, 3.972852), (SMOOTH, 20.0, 1.0, 4.683200)] {
        let body = bar(top, angle);
        let edges = end_edges(&body, angle);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (v, faces) = round(&body, edges.clone(), r, proofs);
            assert!((v - took).abs() < 2e-5, "{angle} r {r} {proofs:?}: {v}");
            assert_eq!(faces, 1, "{angle} r {r} {proofs:?}");
        }
    }
}

/// The bar with an upright bore of radius `r` about (-10, `y`), through its top.
fn bored(top: Top, r: f64, y: f64) -> Brep {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let foot = Frame::new(Point3::new(-10.0, y, -5.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    with_cx(Proofs::Sample, |cx| {
        let tool = scx_make::cylinder(&foot, mm(r), mm(30.0), cx).unwrap().body;
        boolean(&bar(top, 0.0), &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The same on a bore's rim, a closed edge: its contact comes to the knot line at a slant beside
/// the axis, and square to it on the axis, where nothing is cut.
#[test]
fn a_round_on_a_bores_rim_turns_where_it_crosses_a_knot_line_at_a_slant() {
    for (radius, y, r, took) in [
        // the round is traced along the balls' centres, not along the edge
        (3.0, 1.0, 2.0, 45.070237),
        (4.0, 0.0, 1.0, 11.456755),
    ] {
        let body = bored(ONE, radius, y);
        let edges = rim(&body, radius, y);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let (v, _) = round(&body, edges.clone(), r, proofs);
            assert!((v - took).abs() < 2e-5, "bore {radius} {proofs:?}: {v}");
        }
    }
}

/// The turn is a vertex of the rail in both modes, where the ball over the knot line touches the
/// top; the faces, one or two, name the edge picked, and so does the body's history.
#[test]
fn the_turn_is_a_vertex_and_the_faces_are_the_picked_edges() {
    let (angle, r) = (20.0_f64, 1.0);
    let body = bar(ONE, angle);
    let edges = end_edges(&body, angle);
    let &[picked] = edges.as_slice() else {
        panic!("one edge: {edges:?}")
    };
    // over the line y = 0 the top is level at z = 10: the centre is r under it and r off the end
    let (sin, cos) = (
        fmath::sin(angle.to_radians()),
        fmath::cos(angle.to_radians()),
    );
    let turn = Point3::new((12.0 * sin - r) / cos, 0.0, 10.0);
    for (proofs, faces) in [(Proofs::Sample, 1), (Proofs::Prove, 2)] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let made = with_cx(proofs, |cx| {
            blend_with(&body, &[ask], &BlendOptions::default(), cx).unwrap()
        });
        let out = &made.done.body;
        let there = out
            .vertices()
            .filter(|v| (v.point() - turn).length() < 1e-6);
        assert_eq!(there.count(), 1, "{proofs:?}");
        let more = out.faces().count() - body.faces().count();
        assert_eq!(more, faces, "{proofs:?}");
        for m in &made.made {
            assert_eq!(m.edge(), picked, "{proofs:?}");
            let from = made.done.changes.faces.origins(m.face()).unwrap();
            assert!(from.contains(Origin::Edge(picked)), "{proofs:?}: {from:?}");
            for o in from {
                let Origin::Edge(e) = o else { continue };
                assert!(body.edge(*e).is_some(), "{proofs:?}: {from:?}");
            }
        }
    }
}

/// A round whose edge is cut at its turn and that is refused, its rail on the end reaching the
/// floor, names only edges the caller has.
#[test]
fn a_refusal_of_a_cut_edges_round_names_edges_of_the_body_given() {
    let body = bar(ONE, 20.0);
    let edges = end_edges(&body, 20.0);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        };
        let refused = with_cx(proofs, |cx| {
            blend_with(&body, &[ask], &BlendOptions::default(), cx).unwrap_err()
        });
        for l in refused.loci() {
            if let Locus::Entity(Entity::Edge(e)) = l {
                assert!(body.edge(e).is_some(), "{proofs:?}: {refused:?}");
            }
        }
    }
}

/// Looking for the turn ends at the operation's budget and at the caller's stop.
#[test]
fn looking_for_the_turn_is_charged_and_stopped() {
    let body = bar(ONE, 20.0);
    let ask = [BlendAsk {
        edges: end_edges(&body, 20.0),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let run = |limit: u64, stopped: bool| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&body, &ask, &BlendOptions::default(), cx).unwrap_err()
    };
    assert_eq!(run(8, false).kind(), ErrorKind::Exhausted);
    assert_eq!(run(100, false).kind(), ErrorKind::Exhausted);
    assert_eq!(run(u64::MAX, true).kind(), ErrorKind::Cancelled);
}

/// Row PF11637: the chamfer by the same radius has the round's edges, so its feet turn there too, and
/// a flat across them would crease: two faces that meet in the chord over the knot line, in both
/// modes. Under `Sample` it was one creased face, which the check finds.
#[test]
fn a_chamfer_by_a_radius_is_parted_where_its_feet_turn() {
    for (top, angle, r) in [(ONE, 20.0, 0.5), (ONE, 20.0, 1.0), (CUBIC, -35.0, 1.0)] {
        let body = bar(top, angle);
        let took = [Proofs::Sample, Proofs::Prove].map(|proofs| {
            let ask = BlendAsk {
                edges: end_edges(&body, angle),
                size: Size::Radius(mm(r)),
                section: Section::Chord,
            };
            with_cx(proofs, |cx| {
                let made = blend_with(&body, &[ask], &BlendOptions::default(), cx).unwrap();
                let out = made.done.body;
                let found = scx_check::check(&out, cx, Scope::Full).unwrap();
                assert!(found.list.is_empty(), "{proofs:?} r {r}: {:?}", found.list);
                let more = out.faces().count() - body.faces().count();
                assert_eq!(more, 2, "{proofs:?} r {r}");
                vol(&body) - vol(&out)
            })
        });
        // more goes than with the round, and the same in both modes
        let (round, _) = round(&body, end_edges(&body, angle), r, Proofs::Sample);
        assert!(took[0] > 1.5 * round, "{took:?} {round}");
        assert!((took[0] - took[1]).abs() < 2e-5, "{took:?}");
    }
}
