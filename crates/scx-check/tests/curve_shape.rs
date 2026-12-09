// Written for solidcorex. Apache-2.0.
//! The edge-curve pass of `check` (row `PF1882`, the pin's `BSplineCurve::assert_valid_on_edge`
//! run on every edge's curve by its body check): an edge whose NURBS curve fails a test of
//! `scx_curve::ShapeCheck` is found under `Scope::Full` only, and which end is a tangent end
//! comes from the edge's faces, as the pin's `edge_ends` reads it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{Finding, Findings, Scope, Undecided};
use scx_curve::{Curve, Curve2, ShapeTest};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::cylinder;
use scx_testkit::bodies::{Kind, generate};

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let mut scratch = Scratch::default();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, scope).unwrap()
}

/// The edge-curve answers of `f`: findings `(edge, test, at)` and undecided edges.
fn shapes(f: &Findings) -> (Vec<(EdgeId, ShapeTest, f64)>, Vec<EdgeId>) {
    let list = f
        .list
        .iter()
        .filter_map(|x| match *x {
            Finding::CurveShape { edge, test, at } => Some((edge, test, at)),
            _ => None,
        })
        .collect();
    let open = f
        .undecided
        .iter()
        .filter_map(|x| match *x {
            Undecided::CurveShape { edge, .. } => Some(edge),
            _ => None,
        })
        .collect();
    (list, open)
}

/// The Bézier of degree `fractions.len() - 1` on `[a, b]` whose control points are
/// `point(a + s (b - a))` for each `s` of `fractions`.
fn reparam<const D: usize>(
    a: f64,
    b: f64,
    fractions: &[f64],
    point: impl Fn(f64) -> [f64; D],
) -> Arc<NurbsCurve<D>> {
    let degree = fractions.len() - 1;
    let pts = fractions.iter().map(|&s| point(a + s * (b - a))).collect();
    let mut knots = vec![a; degree + 1];
    knots.extend(vec![b; degree + 1]);
    Arc::new(NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), pts, None).unwrap())
}

/// `body` with the line of its edge `pick` (the first line edge it accepts) and the line
/// pcurves of its uses replaced by Béziers over the same interval whose control points are
/// the lines' points at `fractions` of it: the same straight segments, on one new parameter,
/// so the uses stay on the edge. Returns the body and the edge.
fn on_line(body: &Brep, pick: impl Fn(EdgeId) -> bool, fractions: &[f64]) -> (Brep, EdgeId) {
    let mut d = body.edit();
    let id = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && pick(e.id())
        })
        .unwrap()
        .id();
    let g = d.edge_mut(id).unwrap();
    let EdgeShape::Curve { curve, interval } = &mut g.shape else {
        panic!("a line edge");
    };
    let Curve::Line(l) = curve.clone() else {
        panic!("a line edge");
    };
    let (a, b) = (interval.min(), interval.max());
    *curve = Curve::Nurbs(reparam(a, b, fractions, |t| {
        let p = l.point(t);
        [p.x, p.y, p.z]
    }));
    let faces: Vec<FaceId> = d.faces().map(|f| f.id()).collect();
    for f in faces {
        for lp in &mut d.face_mut(f).unwrap().loops {
            for u in lp.uses.iter_mut().filter(|u| u.edge == id) {
                let UseGeom::Pcurve { curve, interval } = &mut u.geom else {
                    panic!("a use with a pcurve");
                };
                let Curve2::Line(l2) = curve.clone() else {
                    panic!("a line pcurve");
                };
                let (a, b) = (interval.min(), interval.max());
                *curve = Curve2::Nurbs(reparam(a, b, fractions, |t| {
                    let p = l2.point(t);
                    [p.x, p.y]
                }));
            }
        }
    }
    let doc = Document::with_resolution(body.resolution());
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
}

/// A block's edge as a NURBS line of degree 1, or of degree 2 with its middle control point
/// halfway: every test passes, nothing is undecided.
#[test]
fn a_straight_nurbs_edge_passes() {
    let block = generate(Kind::Block, 0, 1)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    for at in [&[0.0, 1.0][..], &[0.0, 0.5, 1.0][..]] {
        let degree = at.len() - 1;
        let (b, _) = on_line(&block, |_| true, at);
        assert_eq!(
            shapes(&found(&b, Scope::Full)),
            (vec![], vec![]),
            "degree {degree}"
        );
    }
}

/// A block's edge as a quadratic whose first two control points coincide: its faces meet
/// at a right angle, so the start is no tangent end and test 3 fails there (the pin's
/// `StartPoles`), under `Scope::Full` only. Its last two coinciding fail test 4.
#[test]
fn coincident_end_poles_on_a_block_edge_fail_tests_3_and_4() {
    let block = generate(Kind::Block, 0, 1)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    for (at, test) in [
        (&[0.0, 0.0, 1.0][..], ShapeTest::StartPoles),
        (&[0.0, 1.0, 1.0][..], ShapeTest::EndPoles),
    ] {
        let (b, id) = on_line(&block, |_| true, at);
        let (list, open) = shapes(&found(&b, Scope::Full));
        assert_eq!(list.len(), 1, "{list:?}");
        assert_eq!((list[0].0, list[0].1), (id, test));
        assert_eq!(
            test.pin_test(),
            if test == ShapeTest::StartPoles { 3 } else { 4 }
        );
        assert!(open.is_empty(), "{open:?}");
        assert_eq!(shapes(&found(&b, Scope::Import)), (vec![], vec![]));
    }
}

/// The same curve as a cylinder's seam ruling, whose two uses' faces (the wall twice) are
/// tangent at both ends: the start is a zero-speed tangent end, so test 3 is passed over
/// (WR-668). The curve is straight, so its radius does not grow from the stop
/// (`C'' x C'''` vanishes, no stretch). The pin's `zero_speed_radius_stretch` gives none and
/// its radius solution there stands, so the pin fails test 14 at the start. Row `PF2421`
/// (ruling 12-09): the radius at a tangent zero-speed end is read by its limit along the
/// curve (`ShapeCheck::limit_start`); a straight line's is unbounded (`A' x A'''` is 0), so
/// no test fails: the curve has no findings. It failed test 14 until then.
#[test]
fn a_seam_s_coincident_start_poles_are_a_tangent_end() {
    let doc = Document::default();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let body = cylinder(&frame, Length::from_mm(2.0), Length::from_mm(3.0), &doc)
        .unwrap()
        .body;
    let seam = |e: EdgeId| {
        let edge = body.edges().find(|x| x.id() == e).unwrap();
        let faces: Vec<_> = edge.uses().map(|u| u.face().id()).collect();
        faces.len() == 2 && faces[0] == faces[1]
    };
    let (b, id) = on_line(&body, seam, &[0.0, 0.0, 1.0]);
    let (list, open) = shapes(&found(&b, Scope::Full));
    assert!(list.is_empty(), "{id:?}: {list:?}");
    assert!(open.is_empty(), "{open:?}");
}

/// A block's edge on a longer NURBS line, its interval starting a few roundings below a knot
/// of the curve: the piece checked is the curve's whole spans over the interval, so the cut
/// leaves no sliver span whose two control points coincide (test 3 at the interval's start).
/// The start of the piece is not the edge's, so it is no tangent end.
#[test]
fn an_interval_a_rounding_off_a_knot_leaves_no_sliver() {
    let block = generate(Kind::Block, 0, 1)
        .unwrap()
        .draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let mut d = block.edit();
    let id = block
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
        .unwrap()
        .id();
    let g = d.edge_mut(id).unwrap();
    let EdgeShape::Curve { curve, interval } = &mut g.shape else {
        panic!("a line edge");
    };
    let Curve::Line(l) = curve.clone() else {
        panic!("a line edge");
    };
    let (a, b) = (interval.min(), interval.max());
    let k = a + 8.0 * f64::EPSILON * (1.0 + a.abs());
    let at = |t: f64| {
        let p = l.point(t);
        [p.x, p.y, p.z]
    };
    let kv = KnotVector::new(1, vec![a - 1.0, a - 1.0, k, b, b]).unwrap();
    *curve = Curve::Nurbs(Arc::new(
        NurbsCurve::new(kv, vec![at(a - 1.0), at(k), at(b)], None).unwrap(),
    ));
    let doc = Document::with_resolution(block.resolution());
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    assert_eq!(shapes(&found(&b, Scope::Full)), (vec![], vec![]));
}
