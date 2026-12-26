// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::*;
use crate::chain::across_seam_vertex;

/// A rod of radius 1 and length 6 along x and a rod of radius 0.49 from its middle, leaning 15
/// degrees off it, that one's seam `turn` degrees round it: the seam ends on the edge between
/// the leaning rod's wall and the first rod's end, and parts it.
pub(crate) fn rods(turn: f64) -> Brep {
    let doc = Document::default();
    let mm = Length::from_mm;
    let lean = 15.0_f64.to_radians();
    let (c, s) = (fmath::cos(lean), fmath::sin(lean));
    let (x, y) = (Vec3::new(s, 0.0, -c), Vec3::new(0.0, 1.0, 0.0));
    let t = turn.to_radians();
    let along = Frame::new(Point3::new(-3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0), y).unwrap();
    let leaning = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(c, 0.0, s),
        x * fmath::cos(t) + y * fmath::sin(t),
    )
    .unwrap();
    let rod = |f: &Frame, r: f64, l: f64| {
        scx_testkit::bodies::made::cylinder(f, mm(r), mm(l), &doc)
            .unwrap()
            .body
    };
    let (a, b) = (rod(&along, 1.0, 6.0), rod(&leaning, 0.49, 1.0 / s + 2.0));
    boolean(&a, &b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The pairs of open edges a seam parts, each once.
pub(crate) fn parted(body: &Brep) -> Vec<[EdgeId; 2]> {
    let mut out: Vec<[EdgeId; 2]> = Vec::new();
    for e in body.edges() {
        for v in e.ends() {
            if let Some(n) = across_seam_vertex(body, e.id(), v).unwrap() {
                let pair = [e.id().min(n), e.id().max(n)];
                if !out.contains(&pair) {
                    out.push(pair);
                }
            }
        }
    }
    out
}

/// The first joined pair of `body`.
pub(crate) fn a_pair(body: &Brep) -> LinkEdge<'_> {
    parted(body)
        .into_iter()
        .find_map(|[a, b]| LinkEdge::of(body, &EdgePieces::pair([a, b])).ok())
        .unwrap()
}

/// The two parts of an edge read as one, from whichever is named first: its ends are the outer
/// vertices, its curve runs through the seam's vertex, and each station is on the part there.
/// A reader of one edge is refused, not given the first part.
#[test]
fn two_parts_of_an_edge_are_one_link() {
    // the seam beside either corner of the edge on the rod's end, and between them
    for turn in [86.0, 90.0, 180.0, 270.0, 274.0] {
        let body = rods(turn);
        let joined: Vec<_> = parted(&body)
            .into_iter()
            .filter_map(|[a, b]| Some((a, b, JoinedEdge::of(&body, a, b).unwrap().ok()?)))
            .collect();
        assert!(!joined.is_empty(), "{turn}: {:?}", parted(&body));
        for (a, b, pair) in joined {
            let back = JoinedEdge::of(&body, b, a).unwrap().unwrap();
            assert_eq!(pair.parts, back.parts, "{turn}");
            let link = LinkEdge::of(&body, &EdgePieces::pair([b, a])).unwrap();
            let [first, last] = link.edges();
            assert!(link.covers(a) && link.covers(b) && first != last);
            let (curve, [t0, t1]) = link.curve(&body).unwrap();
            let [start, end] = link.ends(&body).unwrap();
            assert!(start != end && !link.is_closed(&body).unwrap());
            assert_eq!(link.at_vertex(&body, start), Some(first));
            assert_eq!(link.at_vertex(&body, end), Some(last));
            for (t, v) in [(t0, start), (t1, end)] {
                let gap = (curve.point(t) - body.vertex(v).unwrap().point()).length();
                assert!(gap < 1e-6, "{turn}: {gap}");
            }
            // the ends' stations are the two edges' own, to the bit
            let own = |e| curve_of(&body, e).unwrap().1;
            assert_eq!(link.at(t0), (first, own(first)[0]));
            assert_eq!(link.at(t1), (last, own(last)[1]));
            let joint = pair.parts[0].own[1];
            let (mut budget, stop) = (Budget::new(1_000_000), Stop::new());
            for k in 0..=8 {
                let t = t0 + (t1 - t0) * f64::from(k) / 8.0;
                let (e, s) = link.at(t);
                assert_eq!(e, if t <= joint { first } else { last });
                let p = curve_of(&body, e)
                    .unwrap()
                    .0
                    .jet::<0>(s, Approach::Above)
                    .point;
                assert!((p - curve.point(t)).length() < 1e-9);
                let read = link.read(&body, t, &mut budget, &stop).unwrap();
                assert!((read.p - p).length() < 1e-9);
            }
            let first_only = TraceError::SeveralEdges { edge: first };
            assert_eq!(link.single(), Err(first_only));
        }
    }
}

/// Two edges with a corner between them, and one edge twice, are no pair.
#[test]
fn edges_that_no_seam_parts_stay_apart() {
    let body = rods(90.0);
    let pairs = parted(&body);
    for e in body.edges() {
        for n in body.edges().filter(|n| n.id() >= e.id()) {
            let pair = [e.id(), n.id()];
            if !pairs.contains(&pair) {
                let got = JoinedEdge::of(&body, pair[0], pair[1]).unwrap();
                assert_eq!(got.err(), Some(Parted::NoSeam), "{pair:?}");
            }
        }
    }
}

/// Two intervals run on as one stretch only where the second starts where the first ends,
/// however far out the parameter starts, both advance, and the curve does not break there.
#[test]
fn a_stretch_has_no_gap_however_far_out_it_starts() {
    let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::X).unwrap());
    for from in [0.0, 1.0, 1_099_511_627_776.0] {
        let [a, b, c] = [from, from + 1.0, from + 3.0];
        assert_eq!(lift_onto(&line, [a, b], [b, c]), Ok(0.0), "{from}");
        let gap = 1.0 / 1024.0;
        for start in [b + gap, b - gap] {
            let got = lift_onto(&line, [a, b], [start, c]);
            assert_eq!(got, Err(Parted::Apart), "{from}: {start}");
        }
        for (one, two) in [([b, b], [b, c]), ([a, b], [b, b]), ([b, a], [a, c])] {
            assert_eq!(lift_onto(&line, one, two), Err(Parted::Still), "{from}");
        }
        assert!(lift_onto(&line, [a, f64::NAN], [b, c]).is_err());
    }
    // over a circle's start the second is a turn on; the whole turn is no open stretch
    let circle = Curve::Circle(
        scx_curve::Circle::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap(),
    );
    assert_eq!(lift_onto(&circle, [6.0, TAU], [0.0, 1.0]), Ok(TAU));
    let round = lift_onto(&circle, [1.0, TAU], [0.0, 1.0]);
    assert_eq!(round, Err(Parted::WholeTurn));
    // and only a circle's angle has room: two parameters a rounding apart are a gap in a spline,
    // here where it runs 1 over a parameter of 1e-9
    let p = |x: f64| [x, 0.0, 0.0];
    let fast = scx_nurbs::NurbsCurve::new(
        scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0 + 1e-9, 2.0, 2.0]).unwrap(),
        vec![p(0.0), p(1.0), p(2.0), p(3.0)],
        None,
    )
    .unwrap();
    let fast = Curve::Nurbs(std::sync::Arc::new(fast));
    let late = 1.0 + 8.0 * f64::EPSILON;
    assert_eq!(lift_onto(&fast, [0.0, 1.0], [1.0, 2.0]), Ok(0.0));
    let got = lift_onto(&fast, [0.0, 1.0], [late, 2.0]);
    assert_eq!(got, Err(Parted::Apart));
}

/// A spline that leaves the joint and comes back to it over the gap: the same point at both
/// ends, 5 away between them. A gap or an overlap beside a long edge, far shorter than its
/// rounding, is no joint for it, nor for one that runs straight on.
#[test]
fn a_spline_that_leaves_and_comes_back_over_a_gap_is_no_stretch() {
    let far = 1_099_511_627_776.0;
    let gap = 1.0 / 1024.0;
    let over = |mid: [f64; 3], next: [f64; 3]| {
        let knots = vec![0.0, 0.0, 1.0, 1.0 + 0.5 * gap, 1.0 + gap, far, far];
        let points = vec![[0.0; 3], [1.0, 0.0, 0.0], mid, next, [3.0, 0.0, 0.0]];
        let knots = scx_nurbs::KnotVector::new(1, knots).unwrap();
        let net = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        Curve::Nurbs(std::sync::Arc::new(net))
    };
    let back = over([1.0, 5.0, 0.0], [1.0, 0.0, 0.0]);
    let on = over([1.5, 0.0, 0.0], [2.0, 0.0, 0.0]);
    assert_eq!(back.point(1.0), back.point(1.0 + gap));
    assert!((back.point(1.0 + 0.5 * gap) - back.point(1.0)).length() > 4.9);
    for curve in [&back, &on] {
        let apart = Err(Parted::Apart);
        assert_eq!(lift_onto(curve, [0.0, 1.0], [1.0 + gap, far]), apart);
        assert_eq!(lift_onto(curve, [0.0, 1.0 + gap], [1.0, far]), apart);
        assert_eq!(lift_onto(curve, [0.0, 1.0], [1.0, far]), Ok(0.0));
    }
}
