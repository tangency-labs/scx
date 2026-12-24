// Written for solidcorex. Apache-2.0.
//! What the two bodies' geometry says of a stretch taken out of an edge, on bodies cut by a
//! Boolean or an edit, so each case is one the rule alone decides.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Mm, PlainCx, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

use super::{BlendAsk, Blended, Bodies, MadeFace, Piece, Run, cuts, noted};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The box from `from`, `size` along the axes.
fn block(from: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(
        &up(from[0], from[1], from[2]),
        size.map(mm),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The disc of radius 20 on `z = 0` to 10, its rims' vertices and its side's seam at `+x`.
fn disc() -> Brep {
    made::cylinder(&up(0.0, 0.0, 0.0), mm(20.0), mm(10.0), &Document::default())
        .unwrap()
        .body
}

fn less(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// Each stretch told of: the edge cut and the two places it stops at.
fn told(before: &Brep, after: &Brep) -> Vec<(EdgeId, [[f64; 3]; 2])> {
    told_of(before, after, &[])
}

/// [`told`], with the faces `made` recorded as the blend's own.
fn told_of(body: &Brep, out: &Brep, made: &[MadeFace]) -> Vec<(EdgeId, [[f64; 3]; 2])> {
    let bodies = Bodies { body, out, made };
    cuts(bodies, &[], &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .into_iter()
        .map(|w| match w.kind {
            WarningKind::BlendCutEdge { edge, at } => (edge, at.map(|p| p.map(Mm::mm))),
            k => panic!("{k:?}"),
        })
        .collect()
}

/// The edge of `b` every point of which is at height `z` and `on`.
fn edge_at(b: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4)
                .map(|k| interval.min() + interval.length() * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
}

fn near(got: [f64; 3], want: [f64; 3]) -> bool {
    got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-7)
}

/// An edge cut in two pieces that meet is the same edge: a split alone is not told of, and
/// neither is a body handed back as it was.
#[test]
fn an_edge_split_with_nothing_missing_is_not_told_of() {
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    assert!(told(&b, &b).is_empty());
    let id = edge_at(&b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let EdgeShape::Curve { interval, .. } = b.edge(id).unwrap().shape() else {
        panic!("no curve");
    };
    let mut draft = b.edit();
    draft
        .split_edge(id, interval.min() + 0.3 * interval.length())
        .unwrap();
    let cut = draft.finish(&Document::default()).unwrap().0;
    assert_eq!(cut.edges().count(), b.edges().count() + 1);
    assert!(told(&b, &cut).is_empty());
}

/// A notch in the middle of an edge is one stretch, two notches two; one that runs out at the
/// edge's end shortens it, and one its whole length takes it away: neither is told of.
#[test]
fn a_stretch_is_told_of_only_between_two_that_stand() {
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    let id = edge_at(&b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let notch = |y0: f64, y1: f64| block([-1.0, y0, -1.0], [3.0, y1 - y0, 3.0]);
    let one = less(&b, &notch(20.0, 30.0));
    let got = told(&b, &one);
    assert_eq!(got.len(), 1, "{got:?}");
    assert_eq!(got[0].0, id);
    let mut y = got[0].1.map(|p| p[1]);
    y.sort_by(f64::total_cmp);
    assert!(
        (y[0] - 20.0).abs() < 1e-7 && (y[1] - 30.0).abs() < 1e-7,
        "{got:?}"
    );
    assert!(
        got[0]
            .1
            .iter()
            .all(|p| p[0].abs() < 1e-7 && p[2].abs() < 1e-7)
    );

    let two = less(&one, &notch(40.0, 45.0));
    let got = told(&b, &two);
    assert_eq!(got.len(), 2, "{got:?}");
    assert!(got.iter().all(|(e, _)| *e == id));

    assert!(
        told(&b, &less(&b, &notch(-1.0, 30.0))).is_empty(),
        "to its end"
    );
    assert!(told(&b, &less(&b, &notch(-1.0, 51.0))).is_empty(), "whole");
}

/// `b` with edge `id` cut at each of `at` (fractions of it, ascending), nothing missing.
fn in_pieces(b: &Brep, id: EdgeId, at: &[f64]) -> Brep {
    let EdgeShape::Curve { interval, .. } = b.edge(id).unwrap().shape() else {
        panic!("no curve");
    };
    let mut draft = b.edit();
    let mut last = id;
    for k in at {
        let t = interval.min() + k * interval.length();
        last = draft.split_edge(last, t).unwrap().1;
    }
    let out = draft.finish(&Document::default()).unwrap().0;
    assert_eq!(out.edges().count(), b.edges().count() + at.len());
    out
}

/// The lower edge written in two pieces that meet inside its notch, or beside it, is still one
/// edge parted once, at the same two places.
#[test]
fn an_edge_written_in_pieces_is_parted_as_one() {
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    let id = edge_at(&b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    for at in [&[0.5][..], &[0.1], &[0.9], &[0.1, 0.45, 0.55, 0.9]] {
        let split = in_pieces(&b, id, at);
        let cut = less(&split, &block([-1.0, 20.0, -1.0], [3.0, 10.0, 3.0]));
        let got = told(&split, &cut);
        assert_eq!(got.len(), 1, "{at:?} {got:?}");
        let mut y = got[0].1.map(|p| p[1]);
        y.sort_by(f64::total_cmp);
        assert!(
            (y[0] - 20.0).abs() < 1e-7 && (y[1] - 30.0).abs() < 1e-7,
            "{at:?} {got:?}"
        );
    }
}

/// One bite out of a rim leaves one connected arc, and is not told of, wherever the rim's own
/// vertex stands (in the bite, across from it, at its end) and in however many pieces the rim is
/// written; two bites leave two arcs, and both are told of.
#[test]
fn a_rim_is_parted_by_two_bites_and_not_by_one() {
    let whole = disc();
    let top = |b: &Brep| edge_at(b, |p| (p.z - 10.0).abs() < 1e-9);
    // across the vertex at `(20, 0)`, away from it, and from it on
    let right = block([18.0, -15.0, 8.0], [3.0, 30.0, 3.0]);
    let left = block([-21.0, -15.0, 8.0], [3.0, 30.0, 3.0]);
    let from_it = block([10.0, 0.0, 8.0], [11.0, 21.0, 3.0]);
    // the pieces' ends: in the bites, clear of them, and at the right one's upper end
    let end = scx_num::fmath::acos(0.9) / (2.0 * core::f64::consts::PI);
    for at in [
        &[][..],
        &[0.5],
        &[0.25],
        &[0.25, 0.5, 0.75],
        &[0.01, 0.49, 0.51],
        &[end],
    ] {
        let d = if at.is_empty() {
            whole.clone()
        } else {
            in_pieces(&whole, top(&whole), at)
        };
        for bite in [&right, &left, &from_it] {
            let got = told(&d, &less(&d, bite));
            assert!(got.is_empty(), "{at:?} {got:?}");
        }
        let got = told(&d, &less(&less(&d, &right), &left));
        assert_eq!(got.len(), 2, "{at:?} {got:?}");
        let y = (20.0_f64 * 20.0 - 18.0 * 18.0).sqrt();
        for (_, ends) in &got {
            let side = ends[0][0].signum();
            assert!(near(ends[0], [side * 18.0, ends[0][1].signum() * y, 10.0]));
            assert!(near(ends[1], [side * 18.0, -ends[0][1].signum() * y, 10.0]));
        }
        assert!(got[0].1[0][0] * got[1].1[0][0] < 0.0, "{at:?} {got:?}");
    }
}

/// The disc's seam, cut in two by a hole through it, is no edge.
#[test]
fn a_seam_is_no_edge() {
    let d = disc();
    // a hole through the wall at the seam's height 5: the seam stands above and below it
    let across = Frame::new(
        Point3::new(10.0, 0.0, 5.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let rod = made::cylinder(&across, mm(2.0), mm(15.0), &Document::default())
        .unwrap()
        .body;
    let holed = less(&d, &rod);
    let on_seam = |p: Point3| (p.x - 20.0).abs() < 1e-7 && p.y.abs() < 1e-7;
    let seam = edge_at(&d, on_seam);
    assert!(super::is_seam(d.edge(seam).unwrap()));
    assert!(told(&d, &holed).is_empty(), "{:?}", told(&d, &holed));
}

/// A line from `(0, 20, 0)` to `(0, 30, 0)`'s stand-in that meets it at each quarter of its length
/// and bows off it between, along `x`, by at most `0.0036 c`:
/// `x = c t (t - 1/4) (t - 1/2) (t - 3/4) (t - 1)`.
fn bowed(c: f64) -> Curve {
    let powers = [0.0, 0.09375, -0.78125, 2.1875, -2.5, 1.0];
    let choose = |n: u32, k: u32| (0..k).fold(1.0, |m, i| m * f64::from(n - i) / f64::from(i + 1));
    let points = (0..=5_u32)
        .map(|i| {
            let x: f64 = (0..=i)
                .zip(powers)
                .map(|(k, a)| choose(i, k) / choose(5, k) * a)
                .sum();
            [c * x, 20.0 + 2.0 * f64::from(i), 0.0]
        })
        .collect();
    let mut knots = vec![0.0; 6];
    knots.extend([1.0; 6]);
    let knots = KnotVector::new(5, knots).unwrap();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    for k in 0..=4 {
        let at = curve.point(f64::from(k) / 4.0);
        assert!(at.x.abs() < 1e-12 * c.max(1.0), "{at:?}");
    }
    assert!((curve.point(0.09).x - 0.003_55 * c).abs() < 1e-4 * c);
    curve
}

/// A new edge that lies on the lower one at both its ends and at the three points between that are
/// read first. Bowing 1 off it elsewhere it is no stretch of it; bowing 3.5e-6, less
/// than its vertices reach, it is. (Read on the edges alone: no body holds a face to a curve off
/// its plane.)
#[test]
fn a_replacement_that_bows_between_the_points_read_is_no_edge() {
    let whole = block([0.0; 3], [50.0, 50.0, 10.0]);
    let lower = |p: Point3| p.x.abs() < 1e-9 && p.z.abs() < 1e-9;
    let b = in_pieces(&whole, edge_at(&whole, lower), &[0.4, 0.6]);
    let whole_edge = edge_at(&whole, lower);
    let run = Run::through(&whole, whole_edge, &|_| false);
    let middle = edge_at(&b, |p| lower(p) && (19.9..30.1).contains(&p.y));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for (c, stands) in [(300.0, false), (1e-3, true)] {
        let curve = bowed(c);
        let mut piece = Piece::of(&b, b.edge(middle).unwrap()).unwrap();
        // the piece's own line runs the way the edge does
        if piece.ends[0].y > piece.ends[1].y {
            piece.ends.reverse();
        }
        piece.curve = &curve;
        piece.over = Extent1d::new(0.0, 1.0).unwrap();
        piece.holds = None;
        let link = &run.links[0];
        let cover = link.on.covered_by(&piece, &mut budget, &stop).unwrap();
        let cover = link.along(cover.expect("on it at the points read"));
        let near = run
            .is_all_near(
                [cover.from.at, cover.to.at],
                &piece,
                1e-5,
                &mut budget,
                &stop,
            )
            .unwrap();
        assert_eq!(near, Some(stands), "{c}");
    }
}

/// The part of outline `at` in `x, y`, 10 high.
fn upright(at: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let next = at.iter().cycle().skip(1);
    let sides = at
        .iter()
        .zip(next)
        .map(|(p, q)| Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1])));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let span = made::Span::new(mm(0.0), mm(10.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// A notch 2 deep whose ends run in along the edge, 1.8e-6 off it a millimetre on (t2 1222wB): all
/// of the stretch it takes is within 9e-6 of one of those two sides' planes run on past their
/// faces, and the part's nearest edge is 2 away. It is told of, from where the notch leaves the
/// edge by more than its vertices reach.
#[test]
fn a_deep_notch_whose_ends_graze_the_edge_is_told_of() {
    let b = upright(&[[0.0, 0.0], [50.0, 0.0], [50.0, 50.0], [0.0, 50.0]]);
    let cut = upright(&[
        [0.0, 0.0],
        [50.0, 0.0],
        [50.0, 50.0],
        [0.0, 50.0],
        [0.0, 30.0],
        [1.8e-6, 29.0],
        [2.0, 28.0],
        [2.0, 22.0],
        [1.8e-6, 21.0],
        [0.0, 20.0],
    ]);
    let id = edge_at(&b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let got: Vec<_> = told(&b, &cut)
        .into_iter()
        .filter(|(e, _)| *e == id)
        .collect();
    assert_eq!(got.len(), 1, "{got:?}");
    let mut y = got[0].1.map(|p| p[1]);
    y.sort_by(f64::total_cmp);
    assert!(near([y[0], y[1], 0.0], [21.0, 29.0, 0.0]), "{got:?}");
}

/// The same with both ends of the notch on vertices known only to 1e-4, and its sides 1.8e-5 off
/// the edge a millimetre on, so that neither is a stretch of it: every point of what is lost is
/// within the vertices' reach of a side's plane run on, and the notch is 2 deep. Told of, from 20
/// to 30.
#[test]
fn a_deep_notch_between_loose_vertices_is_told_of() {
    let b = upright(&[[0.0, 0.0], [50.0, 0.0], [50.0, 50.0], [0.0, 50.0]]);
    let cut = upright(&[
        [0.0, 0.0],
        [50.0, 0.0],
        [50.0, 50.0],
        [0.0, 50.0],
        [0.0, 30.0],
        [1.8e-5, 29.0],
        [2.0, 28.0],
        [2.0, 22.0],
        [1.8e-5, 21.0],
        [0.0, 20.0],
    ]);
    let ends: Vec<_> = cut
        .vertices()
        .filter(|v| {
            let p = v.point();
            p.x.abs() < 1e-9 && (19.0..31.0).contains(&p.y)
        })
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(ends.len(), 4);
    let mut draft = cut.edit();
    for v in ends {
        draft.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(mm(1e-4)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    let cut = draft.finish(&Document::default()).unwrap().0;
    let id = edge_at(&b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let got: Vec<_> = told(&b, &cut)
        .into_iter()
        .filter(|(e, _)| *e == id)
        .collect();
    assert_eq!(got.len(), 1, "{got:?}");
    let mut y = got[0].1.map(|p| p[1]);
    y.sort_by(f64::total_cmp);
    assert!(near([y[0], y[1], 0.0], [20.0, 30.0, 0.0]), "{got:?}");
}

/// The block less the outline of `(d, y)`, `d` off its lower edge into the corner between that
/// edge's two faces, carried square to it through the corner; then the lower edge's two new
/// ends, at `y = 20` and `30`, known only to 0.1.
fn corner_cut(b: &Brep, outline: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let next = outline.iter().cycle().skip(1);
    // the frame's y runs down the edge or up it: every outline here is symmetric about 25
    let sides = (outline.iter().zip(next)).map(|(p, q)| {
        Segment::line(
            Point2::new(p[0], p[1] - 25.0),
            Point2::new(q[0], q[1] - 25.0),
        )
    });
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let across = Frame::new(
        Point3::new(0.0, 25.0, 0.0),
        Vec3::new(1.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 1.0),
    )
    .unwrap();
    let span = made::Span::new(mm(-8.0), mm(8.0));
    let tool = made::extrude(&region, &across, span, &doc).unwrap().body;
    let cut = less(b, &tool);
    let ends: Vec<_> = cut
        .vertices()
        .filter(|v| {
            let p = v.point();
            p.x.abs() < 1e-7 && p.z.abs() < 1e-7 && (19.0..31.0).contains(&p.y)
        })
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(ends.len(), 2);
    let mut draft = cut.edit();
    for v in ends {
        draft.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(mm(0.1)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    draft.finish(&doc).unwrap().0
}

/// The lower edge told of once, from 20 to 30, whatever other edges the cut parts.
fn assert_told_from_20_to_30(b: &Brep, cut: &Brep) {
    let id = edge_at(b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let mut got = told(b, cut);
    got.retain(|(e, _)| *e == id);
    assert_eq!(got.len(), 1, "{got:?}");
    let mut y = got[0].1.map(|p| p[1]);
    y.sort_by(f64::total_cmp);
    assert!(near([y[0], y[1], 0.0], [20.0, 30.0, 0.0]), "{got:?}");
}

/// The corner notched 2 deep from outside, its ends sides 0.1 long that rise 0.009 a
/// millimetre off the edge. Either side's plane, run on, is within the vertices' reach of all of the
/// stretch, but the part goes on behind it, so how near it is says nothing of how deep
/// the notch is.
#[test]
fn a_deep_notch_of_the_corner_between_shallow_ends_is_told_of() {
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    let cut = corner_cut(
        &b,
        &[
            [0.0, 20.0],
            [0.0009, 20.1],
            [2.0, 22.0],
            [2.0, 28.0],
            [0.0009, 29.9],
            [0.0, 30.0],
            [-1.0, 30.0],
            [-1.0, 20.0],
        ],
    );
    assert_told_from_20_to_30(&b, &cut);
}

/// The corner cut from within, as a rim's blend cuts it, down to a feather along the edge that
/// runs out at 20 and starts again at 30. Each feather's plane, run on, passes the edge by less than
/// the vertices' reach all along and takes the whole corner, as one cut that only touched the
/// edge would; but they are two planes, and what was cut between them is neither.
#[test]
fn two_cuts_from_within_that_leave_the_edge_apart_are_told_of() {
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    let cut = corner_cut(
        &b,
        &[
            [0.189, -1.0],
            [0.0, 20.0],
            [-0.0009, 20.1],
            [-2.0, 22.0],
            [-2.0, 28.0],
            [-0.0009, 29.9],
            [0.0, 30.0],
            [0.189, 51.0],
            [3.0, 51.0],
            [3.0, -1.0],
        ],
    );
    assert_told_from_20_to_30(&b, &cut);
}

/// A budget that ends anywhere in the read gives the finished blend and says its cuts were not
/// read, never nothing and never a refusal; one that holds all of it names the cut: `PF6216`'s rim
/// chamfered 10.5, whose patch at the stretch is a net the read has to search.
#[test]
fn a_budget_that_ends_in_the_read_gives_the_blend_and_says_so() {
    let doc = Document::default();
    let (b, made) = rim_chamfer(10.5);
    let edges = made.done.body.edges().count();
    let spent = 1000;
    let read = |limit: u64| {
        let mut plain = PlainCx::with_budget(limit);
        let out = noted(&b, &[], made.clone(), spent, &mut plain.cx(&doc)).unwrap();
        assert_eq!(out.done.body.edges().count(), edges);
        let kinds: Vec<_> = out.done.report.warnings.iter().map(|w| w.kind).collect();
        let cut = |k: &WarningKind| matches!(k, WarningKind::BlendCutEdge { .. });
        (
            kinds.iter().any(cut),
            kinds.contains(&WarningKind::BlendCutsUnread),
            plain.charged(),
        )
    };
    let (cut, unread, work) = read(u64::MAX);
    assert!(cut && !unread && work > 1, "{cut} {unread} {work}");
    // an even spread, and every budget of the last 200
    let step = usize::try_from(work / 200 + 1).unwrap();
    let spread = (0..work).step_by(step);
    for k in spread.chain(work.saturating_sub(200)..work) {
        let (_, unread, _) = read(spent + k);
        assert!(unread, "{k} of {work}");
    }
    let (cut, unread, _) = read(spent + work);
    assert!(cut && !unread);
}

/// What stands of an edge counts whole however short the pieces it is written in (t2 1232T). The
/// block's lower edge, one edge as given, is left from 0 to 30e-6 and from 30 on by a notch 3 deep.
/// The first stretch is longer than its vertices reach (20e-6); written as two of 15e-6, each
/// alone is not, and the notch is told of all the same, at the same two places.
#[test]
fn a_short_survivor_in_two_pieces_is_still_one() {
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    let id = edge_at(&b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let cut = less(&b, &block([-1.0, 30e-6, -1.0], [3.0, 30.0 - 30e-6, 3.0]));
    let first = edge_at(&cut, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9 && p.y < 1e-4);
    let split = in_pieces(&cut, first, &[0.5]);
    for out in [&cut, &split] {
        let got = told(&b, out);
        assert_eq!(got.len(), 1, "{got:?}");
        assert_eq!(got[0].0, id);
        let mut y = got[0].1.map(|p| p[1]);
        y.sort_by(f64::total_cmp);
        assert!((y[0] - 30e-6).abs() < 1e-9, "{got:?}");
        assert!((y[1] - 30.0).abs() < 1e-7, "{got:?}");
    }
}

/// A survivor 20 long with a vertex put in it 15e-6 before the cut stops at the cut, not at
/// that vertex; the same on the other side of the notch, and with several such vertices.
#[test]
fn a_vertex_close_to_the_cut_does_not_move_its_end() {
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    let cut = less(&b, &block([-1.0, 20.0, -1.0], [3.0, 10.0, 3.0]));
    let near_cut = |mut out: Brep, at: &[f64]| {
        for &y in at {
            let id = out
                .edges()
                .find(|e| {
                    let ends = [e.start(), e.end()].map(scx_brep::Vertex::point);
                    let on = |p: &Point3| p.x.abs() < 1e-9 && p.z.abs() < 1e-9;
                    let [lo, hi] = [ends[0].y.min(ends[1].y), ends[0].y.max(ends[1].y)];
                    ends.iter().all(on) && lo < y && y < hi
                })
                .unwrap()
                .id();
            let EdgeShape::Curve { curve, interval } = out.edge(id).unwrap().shape() else {
                panic!("no curve");
            };
            let [from, to] = [interval.min(), interval.max()].map(|t| curve.point(t).y);
            out = in_pieces(&out, id, &[(y - from) / (to - from)]);
        }
        out
    };
    for at in [
        &[20.0 - 15e-6][..],
        &[30.0 + 15e-6],
        &[20.0 - 15e-6, 30.0 + 15e-6],
        &[20.0 - 45e-6, 20.0 - 30e-6, 20.0 - 15e-6],
    ] {
        let got = told(&b, &near_cut(cut.clone(), at));
        assert_eq!(got.len(), 1, "{at:?} {got:?}");
        let mut y = got[0].1.map(|p| p[1]);
        y.sort_by(f64::total_cmp);
        assert!(
            (y[0] - 20.0).abs() < 1e-9 && (y[1] - 30.0).abs() < 1e-9,
            "{at:?} {got:?}"
        );
    }
}

/// `PF6216`'s block, its upper edge at `x = 0` rounded 10 and a hole r 5 about `(10, 25)`, with the
/// hole's whole rim chamfered `d`: the body as given and the blend.
fn rim_chamfer(d: f64) -> (Brep, Blended) {
    let doc = Document::default();
    let opts = crate::BlendOptions::default();
    let ask = |edges: Vec<EdgeId>, size, section| BlendAsk {
        edges,
        size,
        section,
    };
    let b = block([0.0; 3], [50.0, 50.0, 10.0]);
    let upper = edge_at(&b, |p| p.x.abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9);
    let round = ask(
        vec![upper],
        crate::Size::Radius(mm(10.0)),
        scx_surface::blend::Section::Circle,
    );
    let rounded = crate::blend_step(&b, &[round], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    let hole = made::cylinder(&up(10.0, 25.0, -1.0), mm(5.0), mm(12.0), &doc)
        .unwrap()
        .body;
    let b = less(&rounded.done.body, &hole);
    let rim = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=4)
                .map(|k| curve.point(interval.min() + interval.length() * f64::from(k) / 4.0))
                .all(|p| {
                    p.z > 1.0 && (scx_num::fmath::hypot(p.x - 10.0, p.y - 25.0) - 5.0).abs() < 1e-7
                }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let chamfer = ask(
        rim,
        crate::Size::Chamfer(crate::Chamfer::Equal(mm(d))),
        scx_surface::blend::Section::Chord,
    );
    let made = crate::blend_step(&b, &[chamfer], &opts, &mut PlainCx::new().cx(&doc)).unwrap();
    (b, made)
}

/// The stretches told of on the lower edge at `x = 0`.
fn told_on_lower(b: &Brep, out: &Brep, made: &[MadeFace]) -> Vec<[f64; 2]> {
    let id = edge_at(b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let mut got = told_of(b, out, made);
    got.retain(|(e, _)| *e == id);
    got.iter()
        .map(|(_, at)| [at[0][1].min(at[1][1]), at[0][1].max(at[1][1])])
        .collect()
}

/// At the first contact, `10 pi / 3`, the stretch is let go on the blend's own record of the one
/// patch that made it. Without the record, or with its two faces from two edges, it is told of.
#[test]
fn a_touch_is_let_go_only_as_one_recorded_cut() {
    let (b, made) = rim_chamfer(core::f64::consts::PI * 10.0 / 3.0);
    let out = &made.done.body;
    assert!(told_on_lower(&b, out, &made.made).is_empty());
    let got = told_on_lower(&b, out, &[]);
    assert_eq!(got.len(), 1, "{got:?}");
    assert!(24.99 < got[0][0] && got[0][1] < 25.01, "{got:?}");
    // each of the two faces at the stretch alone given to another chain
    let at: Vec<_> = out
        .vertices()
        .filter(|v| got[0].iter().any(|y| (v.point().y - y).abs() < 1e-9) && v.point().x < 1e-3)
        .flat_map(|v| v.edges().flat_map(|e| e.fins().map(|f| f.face)))
        .collect();
    let mut other = made.made.clone();
    let one = other.iter_mut().find(|m| at.contains(&m.face)).unwrap();
    one.chain += 1;
    assert_eq!(told_on_lower(&b, out, &other), got);
}

/// The same contact read against the lower edge written in two pieces that meet at `y = 25`, inside
/// the stretch. The exception is asked of one edge as given ([`Run::within_link`]), so this is told
/// of, once: a warning too many, on the safe side. The body is split after the blend, for the blend
/// itself refuses this size with a vertex there (`Unrolled`).
#[test]
fn a_touch_over_a_split_of_the_edge_is_told_of() {
    let (b, made) = rim_chamfer(core::f64::consts::PI * 10.0 / 3.0);
    let id = edge_at(&b, |p| p.x.abs() < 1e-9 && p.z.abs() < 1e-9);
    let got = told_of(&in_pieces(&b, id, &[0.5]), &made.done.body, &made.made);
    let lower: Vec<_> = (got.iter())
        .filter(|(_, at)| at.iter().all(|p| p[0].abs() < 1e-3 && p[2].abs() < 1e-3))
        .collect();
    assert_eq!(lower.len(), 1, "{got:?}");
    assert!(
        lower[0].1.iter().all(|p| (p[1] - 25.0).abs() < 0.01),
        "{got:?}"
    );
}

/// A second, deeper cut between the two ends of one patch (t2 1232T). At 10.5 the chamfer takes the
/// lower edge from 24.10 to 25.90 and passes it by 0.028; its ends are known only to 0.1 here, so
/// alone it is a touch. With a part of the block standing in the middle of that stretch, notched
/// 1 deep, the two ends and their patch are as they were, but the notch made the middle: told of.
#[test]
fn a_deeper_cut_between_the_ends_of_one_patch_is_told_of() {
    let doc = Document::default();
    let (b, made) = rim_chamfer(10.5);
    let mut draft = made.done.body.edit();
    let ends: Vec<_> = (made.done.body.vertices())
        .filter(|v| {
            let p = v.point();
            p.x.abs() < 1e-4 && p.z.abs() < 1e-4 && (24.0..26.0).contains(&p.y)
        })
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(ends.len(), 2);
    for v in ends {
        draft.vertex_mut(v).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(mm(0.1)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    let loose = draft.finish(&doc).unwrap().0;
    assert!(told_on_lower(&b, &loose, &made.made).is_empty(), "alone");
    let part = boolean(
        &b,
        &block([-1.0, 24.6, -1.0], [4.0, 0.8, 4.0]),
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let part = less(&part, &block([-1.0, 24.0, -1.0], [2.0, 2.0, 2.0]));
    let both = boolean(
        &loose,
        &part,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let got = told_on_lower(&b, &both, &made.made);
    assert_eq!(got.len(), 1, "{got:?}");
    assert!((got[0][0] - 24.101_621_87).abs() < 1e-5, "{got:?}");
    assert!((got[0][1] - 25.898_378_13).abs() < 1e-5, "{got:?}");
}

/// The patch as it was rolled ends with its net and at its section's feet; a plane has no such end.
#[test]
fn a_footprint_is_the_rolled_patch_and_no_more() {
    let (_, made) = rim_chamfer(10.5);
    let out = &made.done.body;
    let mut nets = 0;
    for m in &made.made {
        let s = out.face(m.face).unwrap().surface();
        let Some(blend) = super::blend_of(s) else {
            continue;
        };
        nets += 1;
        let d = blend.net().domain();
        let feet = if blend.flip()[1] {
            [-1.0, 0.0]
        } else {
            [0.0, 1.0]
        };
        let feet = Extent1d::new(feet[0], feet[1]).unwrap();
        let v = d.y_interval().intersect(feet).unwrap();
        let all = scx_num::extent2d::Extent2d::from_intervals(d.x_interval(), v);
        assert!(super::is_in_footprint(s, all));
        for past in [
            scx_num::extent2d::Extent2d::from_intervals(d.x_interval().expanded(1e-9).unwrap(), v),
            scx_num::extent2d::Extent2d::from_intervals(d.x_interval(), v.expanded(1e-9).unwrap()),
        ] {
            assert!(!super::is_in_footprint(s, past));
        }
    }
    assert!(nets > 0);
    let b = block([0.0; 3], [1.0; 3]);
    let some = scx_num::extent2d::Extent2d::hull([Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)]);
    for f in b.faces() {
        assert!(!super::is_in_footprint(f.surface(), some.unwrap()));
    }
}

/// The box of a path is of the line as stored, not of the feet it was drawn between (t2 1235H). Over
/// `[1e9, 1e9 + 3]` a section from 0 to 1 has its slope and origin rounded: by exact arithmetic both
/// ends of the line stand 1.3644977925e-9 off their feet, so one is past its foot. Run either way,
/// both ends are in the box, which is no wider than the rounding.
#[test]
fn a_paths_box_holds_the_line_as_stored() {
    let over = Extent1d::new(1_000_000_000.0, 1_000_000_003.0).unwrap();
    for [from, to] in [[0.0, 1.0], [1.0, 0.0], [0.0, -1.0], [-1.0, 0.0]] {
        let feet = [Point2::new(0.5, from), Point2::new(0.5, to)];
        let (_, uv) = super::path_between(feet, &over).unwrap();
        // both ends are off the same way, the slope's
        let off = 1.364_497_792_5e-9 * (to - from);
        for v in [from + off, to + off] {
            assert!(uv.y_min() <= v && v <= uv.y_max(), "{v} {uv:?}");
        }
        assert!(uv.x_min() <= 0.5 && 0.5 <= uv.x_max(), "{uv:?}");
        assert!(uv.y_length() < 1.0 + 1e-6 && uv.x_length() < 1e-6, "{uv:?}");
    }
}

/// So a section across the whole of a patch over that interval, run either way, is not shown to be on
/// the patch as it was rolled, where the box of its two feet is.
#[test]
fn a_line_past_its_feet_is_not_in_the_footprint() {
    let over = Extent1d::new(1_000_000_000.0, 1_000_000_003.0).unwrap();
    let (_, made) = rim_chamfer(10.5);
    let mut nets = 0;
    for m in &made.made {
        let s = made.done.body.face(m.face).unwrap().surface();
        let Some(blend) = super::blend_of(s) else {
            continue;
        };
        nets += 1;
        let d = blend.net().domain();
        let u = d.mid().x;
        // the part of the section the net has, of foot to foot
        let feet = if blend.flip()[1] {
            [-1.0, 0.0]
        } else {
            [0.0, 1.0]
        };
        let v = Extent1d::new(feet[0], feet[1]).unwrap();
        let v = d.y_interval().intersect(v).unwrap();
        for [from, to] in [[v.min(), v.max()], [v.max(), v.min()]] {
            let feet = [Point2::new(u, from), Point2::new(u, to)];
            let of_feet = scx_num::extent2d::Extent2d::hull(feet).unwrap();
            assert!(super::is_in_footprint(s, of_feet));
            let (_, uv) = super::path_between(feet, &over).unwrap();
            assert!(!super::is_in_footprint(s, uv), "{uv:?}");
        }
    }
    assert!(nets > 0);
}
