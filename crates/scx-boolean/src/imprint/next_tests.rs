// Written for solidcorex. Apache-2.0.
//! [`next`] at a vertex where two curves leave in second-order contact (TG159): an arc and
//! a G2 NURBS curve with the arc's tangent and curvature there, on a plane, of lengths 1:10
//! and 10:1, walked in both senses of both edges and with the candidates listed both ways.
//!
//! The curves are `y = x^2 / 2R + c x^3` (a cubic Bezier of the NURBS curve) and the circle
//! of radius `R` tangent to the x axis at the origin. Their curvature there is `1 / R` for
//! both and their tangent `+x`, so only the third-order term parts them: the NURBS curve
//! stands at `c x^3 - x^4 / 8R^3` past the arc, which has the sign of `c` while `x` is
//! under `8 R^3 |c|`. Normal `+z` makes `+y` counter-clockwise, and the first half-edge
//! clockwise from the way back is the more counter-clockwise: the NURBS curve for `c > 0`,
//! the arc for `c < 0`, whatever either's length. Chords over each half-edge's own
//! fraction would order them by length (an arc's chord turns by half its curvature times
//! its length), which is what the common-length chords of [`next`] prevent.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use scx_brep::{Brep, Document, EdgeGeom, EdgeId, EdgeShape, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::block;

use super::{Build, Half, Role, next};
use crate::geom::Operands;

/// The arc's radius: far enough that `8 R^3 |c|` clears every `x` the test reaches.
const R: f64 = 100.0;

/// A unit block, the operand the imprint is of (only its draft is used).
fn unit(doc: Document) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body
}

/// The vertex's normal.
const N: Vec3 = Vec3::new(0.0, 0.0, 1.0);

/// Which curve leaves the vertex first clockwise from the way back.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Winner {
    Arc,
    Nurbs,
}

/// The arc of length `len` leaving the origin along `+x`, curving to `+y`. `reversed` runs
/// the edge the other way, ending at the origin.
fn arc(len: f64, reversed: bool) -> (Curve, Extent1d) {
    let theta = len / R;
    let frame = Frame::new(
        Point3::new(0.0, R, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let sense = if reversed {
        Sense::Reversed
    } else {
        Sense::Forward
    };
    let circle = Circle::new(frame, Length::from_mm(R), sense).unwrap();
    // Forward: the point at angle `t` is `(R sin t, R - R cos t)`; reversed negates `sin`.
    let span = if reversed {
        Extent1d::new(-theta, 0.0)
    } else {
        Extent1d::new(0.0, theta)
    };
    (Curve::Circle(circle), span.unwrap())
}

/// The cubic `x = a t, y = x^2 / 2R + c x^3` over `t` in `[0, 1]`, `a` its extent in `x`,
/// as a Bezier net: `y = (a^2 / 2R) t^2 + c a^3 t^3`. `reversed` lists the net from its far
/// end, so the edge ends at the origin.
fn nurbs(a: f64, c: f64, reversed: bool) -> (Curve, Extent1d) {
    let (c2, c3) = (a * a / (2.0 * R), c * a * a * a);
    let mut net = vec![
        [0.0, 0.0, 0.0],
        [a / 3.0, 0.0, 0.0],
        [2.0 * a / 3.0, c2 / 3.0, 0.0],
        [a, c2 + c3, 0.0],
    ];
    if reversed {
        net.reverse();
    }
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(knots, net, None).unwrap();
    (
        Curve::Nurbs(std::sync::Arc::new(curve)),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The edge `curve` over `span` from vertex `ends[0]` to `ends[1]`.
fn edge(b: &mut Build<'_>, curve: Curve, span: Extent1d, ends: [VertexId; 2]) -> EdgeId {
    let shape = EdgeShape::Curve {
        curve,
        interval: span,
    };
    b.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
}

/// The half-edge leaving the origin of `shape`, `reversed` when its edge ends there.
fn leaving(
    b: &mut Build<'_>,
    origin: VertexId,
    shape: (Curve, Extent1d),
    far: Point3,
    reversed: bool,
) -> Half {
    let far = b.draft.add_vertex(VertexRecord::new(far)).unwrap();
    let (ends, sense) = if reversed {
        ([far, origin], Sense::Reversed)
    } else {
        ([origin, far], Sense::Forward)
    };
    let e = edge(b, shape.0, shape.1, ends);
    b.half(e, sense, Role::Cut).unwrap()
}

/// The first half-edge clockwise from the way back among the arc of length `len_arc` and the
/// NURBS curve of length about `len_nurbs` (the extent in `x`), with cubic coefficient `c`,
/// listing the NURBS curve first when `nurbs_first`.
fn first(len_arc: f64, len_nurbs: f64, c: f64, reversed: bool, nurbs_first: bool) -> Winner {
    let doc = Document::default();
    let (a, other) = (unit(doc), unit(doc));
    let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
    let origin = b
        .draft
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    // The way back: a line from above the origin down to it, the half-edge walked.
    let top = b
        .draft
        .add_vertex(VertexRecord::new(Point3::new(0.0, 10.0, 0.0)))
        .unwrap();
    let line = Line::through(Point3::new(0.0, 10.0, 0.0), Point3::new(0.0, 0.0, 0.0)).unwrap();
    let span = Extent1d::new(0.0, 10.0).unwrap();
    let e = edge(&mut b, Curve::Line(line), span, [top, origin]);
    let way_back = b.half(e, Sense::Forward, Role::Cut).unwrap();
    // The arc's far end and the NURBS curve's.
    let t = len_arc / R;
    let arc_far = Point3::new(R * fmath::sin(t), R - R * fmath::cos(t), 0.0);
    let (a_c, a_c2) = (len_nurbs, len_nurbs * len_nurbs / (2.0 * R));
    let nurbs_far = Point3::new(a_c, a_c2 + c * a_c * a_c * a_c, 0.0);
    let arc_half = leaving(&mut b, origin, arc(len_arc, reversed), arc_far, reversed);
    let nurbs_half = leaving(
        &mut b,
        origin,
        nurbs(len_nurbs, c, reversed),
        nurbs_far,
        reversed,
    );
    let halves = [way_back, arc_half, nurbs_half];
    let cand: &[usize] = if nurbs_first { &[2, 1] } else { &[1, 2] };
    let zone = doc.resolution().zone().mm();
    let got = next(
        &halves,
        0,
        cand,
        N,
        zone,
        &|x, out, d, within| b.chord_at(x, out, d, within),
        &|_, _| false,
        &|x, r, tied| tied.then(|| b.lens_apart(x, r, None, zone)).flatten(),
        &|x, r| b.crosses_once(x, r, zone),
        &|x, r, n| b.lines_lens(x, r, n),
    );
    match got {
        Some(1) => Winner::Arc,
        Some(2) => Winner::Nurbs,
        other => panic!("next gave {other:?}"),
    }
}

/// The `c` at which the curves part by more than the zone at some common distance `next`
/// reads within the shorter curve's reach (a quarter of its 1 mm length), and the `c` at
/// which they never do: the first is ordered where they part (`PF1114`'s reading), the
/// second by their chords at one common length.
fn coefficients() -> [(&'static str, f64); 2] {
    let zone = Document::default().resolution().zone().mm();
    [
        ("parting", 20.0 * zone / fmath::powi(0.25, 3)),
        ("chords", 1e-3 * zone / fmath::powi(0.5, 3)),
    ]
}

/// An arc and a G2 NURBS curve leaving one vertex are ordered by their third-order term at
/// a common distance, not by the lengths of their half-edges: lengths 1:10 and 10:1, both
/// signs of the cubic term, both listings, both senses of both edges.
#[test]
fn an_arc_and_a_g2_curve_leaving_a_vertex_are_ordered_by_the_third_order_term() {
    let zone = Document::default().resolution().zone().mm();
    for (name, c0) in coefficients() {
        // The arc's own quartic term stays far under the cubic one over the reach.
        assert!(
            8.0 * R * R * R * c0 > 0.5,
            "{name}: the cubic term must win over the reach"
        );
        for (len_arc, len_nurbs) in [(1.0, 10.0), (10.0, 1.0)] {
            for c in [c0, -c0] {
                // The gap at the shortest common distance reads under the zone for
                // "chords", over it for "parting".
                let want = if c > 0.0 { Winner::Nurbs } else { Winner::Arc };
                for reversed in [false, true] {
                    for nurbs_first in [false, true] {
                        assert_eq!(
                            first(len_arc, len_nurbs, c, reversed, nurbs_first),
                            want,
                            "{name}: arc {len_arc} nurbs {len_nurbs} c {c} (zone {zone}) \
                             reversed {reversed} nurbs listed first {nurbs_first}"
                        );
                    }
                }
            }
        }
    }
}

/// Whether the straight edge from `p` to `q` and the arc of `circle` over `on`, which both leave the
/// vertex at `p`, are proved to meet once, asked with the straight edge first and with the arc first.
fn meets_once(
    line: (Curve, Extent1d),
    [p, q]: [Point3; 2],
    circle: Circle,
    on: Extent1d,
) -> [bool; 2] {
    let doc = Document::default();
    let (a, other) = (unit(doc), unit(doc));
    let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
    let origin = b.draft.add_vertex(VertexRecord::new(p)).unwrap();
    let line = leaving(&mut b, origin, line, q, false);
    let far = circle.point(on.max());
    let arc = leaving(&mut b, origin, (Curve::Circle(circle), on), far, false);
    let zone = doc.resolution().zone().mm();
    [
        b.crosses_once(&line, &arc, zone),
        b.crosses_once(&arc, &line, zone),
    ]
}

/// The straight edge from `p` to `q` as a NURBS curve of degree 1 whose knots start at `from`, and as a
/// stored line whose origin is that far back. Both hold `p` where `from` is zero.
fn straight([p, q]: [Point3; 2], from: f64) -> [(Curve, Extent1d); 2] {
    let over = Extent1d::new(from, from + 1.0).unwrap();
    let knots = KnotVector::new(1, vec![from, from, from + 1.0, from + 1.0]).unwrap();
    let net = [p, q].map(|p| [p.x, p.y, p.z]).to_vec();
    let net = NurbsCurve::new(knots, net, None).unwrap();
    let line = Line::new(p - (q - p) * from, q - p).unwrap();
    [
        (Curve::Nurbs(std::sync::Arc::new(net)), over),
        (Curve::Line(line), over),
    ]
}

/// A line that starts `2^-23` under a circle's plane and climbs `2^-9` a millimetre meets the plane
/// `2^-14` on, over six zones from its start: it may meet the circle there too, and is not proved to meet it
/// once. The same line started in the plane is. Its knots, starting at zero or at `2^40`, do not matter: a
/// line written from parameter zero loses the `2^-23` there. Nor does it matter which edge is asked first.
#[test]
fn a_line_meets_a_circle_s_plane_where_its_own_points_have_it() {
    let two = |n: i32| fmath::powi(2.0, n);
    // the lower arc of a circle through the place where the line meets the plane, from beside `p`
    let frame = Frame::new(
        Point3::new(two(-14), 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let circle = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
    let on = Extent1d::new(-fmath::asin(two(-14)), 1.0).unwrap();
    for (low, want) in [(two(-23), false), (0.0, true)] {
        let ends = [
            Point3::new(0.0, 0.0, -low),
            Point3::new(1.0, 0.0, two(-9) - low),
        ];
        for from in [0.0, two(40)] {
            let [net, line] = straight(ends, from);
            assert_eq!(
                meets_once(net, ends, circle, on),
                [want; 2],
                "net {low} {from}"
            );
            // the stored line's origin has lost what it had to tell
            let told = want && from == 0.0;
            assert_eq!(
                meets_once(line, ends, circle, on),
                [told; 2],
                "line {low} {from}"
            );
        }
    }
}

/// A line and a circle that both start within the zone of a vertex and meet `3 * 2^-18` from it, just over
/// the zone, but within the zone of the circle's own start: how far off the meeting is, is read from the
/// vertex, so that neither edge asked first is proved to meet the other there alone.
#[test]
fn how_far_off_two_edges_meet_is_read_from_their_vertex() {
    let step = fmath::powi(2.0, -18);
    let d = 3.0 * step;
    let ends = [
        Point3::new(0.0, 0.0, -d / 512.0),
        Point3::new(1.0, 0.0, (1.0 - d) / 512.0),
    ];
    let frame = Frame::new(
        Point3::new(d, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, -1.0, 0.0),
    )
    .unwrap();
    let circle = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
    for back in [2.0 * step, step] {
        let on = Extent1d::new(-fmath::asin(back), 1.0).unwrap();
        for from in [0.0, fmath::powi(2.0, 40)] {
            for (form, line) in ["net", "line"].into_iter().zip(straight(ends, from)) {
                assert_eq!(
                    meets_once(line, ends, circle, on),
                    [false; 2],
                    "{form} {from} {back}"
                );
            }
        }
    }
}
