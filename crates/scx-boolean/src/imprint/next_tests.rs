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

use core::sync::atomic::{AtomicU32, Ordering};

use scx_brep::{Brep, Document, EdgeGeom, EdgeId, EdgeShape, VertexId, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::block;

use super::{BooleanError, Build, Close, Half, Role, next};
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
        &Close {
            pay: &|_, _| Ok(()),
            step: &|x, out, s| b.step_at(x, out, s),
            stands: &|_, _, _, _| Ok(None),
        },
        &mut Budget::unlimited(),
    )
    .unwrap();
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

/// Two cuts that leave the origin within the zone of each other all along their first half: [`Build::stands`] reads
/// the side at the far end, the same from either of the two, pays for each look, and a stop and a short grant come
/// out as themselves.
#[test]
fn the_side_of_a_cut_read_at_its_far_end_is_paid_for() {
    let doc = Document::default();
    let (a, other) = (unit(doc), unit(doc));
    let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
    let origin = b
        .draft
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let zone = doc.resolution().zone().mm();
    let end = Point3::new(3.0, 0.0, 0.0);
    let line = Line::through(Point3::new(0.0, 0.0, 0.0), end).unwrap();
    let line = (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap());
    let line = leaving(&mut b, origin, line, end, false);
    for side in [1.0, -1.0] {
        // y = 2e-5 (x / 3)^3: under 1e-5 until x = 2.38.
        let net = [
            [0.0; 3],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, side * 2e-5, 0.0],
        ];
        for reversed in [false, true] {
            let mut net = net.to_vec();
            if reversed {
                net.reverse();
            }
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let curve = NurbsCurve::new(knots, net, None).unwrap();
            let shape = (
                Curve::Nurbs(std::sync::Arc::new(curve)),
                Extent1d::new(0.0, 1.0).unwrap(),
            );
            let far = Point3::new(3.0, side * 2e-5, 0.0);
            let cubic = leaving(&mut b, origin, shape, far, reversed);
            let read = |x: &Half, r: &Half, limit: u64, stop: &Stop| {
                b.stands(
                    (&plane, N),
                    (x, r, true),
                    zone,
                    &mut Budget::new(limit),
                    stop,
                )
            };
            for (x, r, ccw) in [(&cubic, &line, side > 0.0), (&line, &cubic, side < 0.0)] {
                let stop = Stop::new();
                let full = read(x, r, 1 << 20, &stop).unwrap();
                assert_eq!(full, Some(ccw), "{side} {reversed}");
                let least = (0..1 << 20)
                    .find(|&limit| read(x, r, limit, &stop).is_ok())
                    .unwrap();
                assert!(least >= 13, "{least}: six places of each say nothing");
                assert!((0..least).all(|limit| matches!(
                    read(x, r, limit, &stop),
                    Err(BooleanError::Exhausted { .. })
                )));
                assert_eq!(read(x, r, least, &stop).unwrap(), Some(ccw));
                stop.set();
                assert!(matches!(
                    read(x, r, 1 << 20, &stop),
                    Err(BooleanError::Cancelled)
                ));
            }
        }
    }
}

/// [`chosen_from`] `(0, 10)`.
fn chosen(
    shapes: &[(Curve, Extent1d, Point3)],
    cand: &[usize],
    halt: Option<u32>,
) -> (Result<Option<usize>, BooleanError>, u32) {
    let [high, origin] = [10.0, 0.0].map(|y| Point3::new(0.0, y, 0.0));
    chosen_from([high, origin], shapes, cand, halt)
}

/// [`chosen_as`] cuts.
fn chosen_from(
    ends: [Point3; 2],
    shapes: &[(Curve, Extent1d, Point3)],
    cand: &[usize],
    halt: Option<u32>,
) -> (Result<Option<usize>, BooleanError>, u32) {
    chosen_as(ends, shapes, &vec![Role::Cut; shapes.len()], cand, halt)
}

/// What [`next`] chooses after a line from `high` to `origin` among the curves `shapes`, in `roles`, that leave it in
/// the plane `z = 0`, `1` the first of them, listed as `cand`, with every reading the kernel's own. The
/// stop is set at the `halt`-th chord asked for.
fn chosen_as(
    [high, origin]: [Point3; 2],
    shapes: &[(Curve, Extent1d, Point3)],
    roles: &[Role],
    cand: &[usize],
    halt: Option<u32>,
) -> (Result<Option<usize>, BooleanError>, u32) {
    let doc = Document::default();
    let (a, other) = (unit(doc), unit(doc));
    let mut b = Build::new(Operands { a: &a, b: &other }, doc, Proofs::Prove);
    let [at, top] = [origin, high].map(|p| b.draft.add_vertex(VertexRecord::new(p)).unwrap());
    let down = Curve::Line(Line::through(high, origin).unwrap());
    let e = edge(&mut b, down, Extent1d::new(0.0, 1.0).unwrap(), [top, at]);
    let mut halves = vec![b.half(e, Sense::Forward, Role::Cut).unwrap()];
    for ((curve, t, far), &role) in shapes.iter().zip(roles) {
        let half = leaving(&mut b, at, (curve.clone(), *t), *far, false);
        halves.push(Half { role, ..half });
    }
    let zone = doc.resolution().zone().mm();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let (stop, asked) = (Stop::new(), AtomicU32::new(0));
    let got = next(
        &halves,
        0,
        cand,
        N,
        zone,
        &|x, out, d, within| {
            let before = asked.fetch_add(1, Ordering::Relaxed);
            if halt == Some(before + 1) {
                stop.set();
            }
            b.chord_at(x, out, d, within)
        },
        &|_, _| false,
        &|x, r, tied| tied.then(|| b.lens_apart(x, r, None, zone)).flatten(),
        &|x, r| b.crosses_once(x, r, zone),
        &|x, r, n| b.lines_lens(x, r, n),
        &Close {
            pay: &|looks, budget| {
                stop.check()?;
                Ok(budget.charge(looks)?)
            },
            step: &|x, out, s| b.step_at(x, out, s),
            stands: &|x, r, out, budget| b.stands((&plane, N), (x, r, out), zone, budget, &stop),
        },
        &mut Budget::unlimited(),
    );
    (got, asked.into_inner())
}

/// A line from the origin to `(3, 0)`.
fn flat() -> (Curve, Extent1d, Point3) {
    let end = Point3::new(3.0, 0.0, 0.0);
    let line = Line::through(Point3::new(0.0, 0.0, 0.0), end).unwrap();
    (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), end)
}

/// The cubic spline over `[0, 1]` with the Bezier points `net` and a break of full multiplicity at each of
/// `breaks`.
fn spline(net: &[[f64; 2]], breaks: &[f64]) -> (Curve, Extent1d, Point3) {
    let mut knots = vec![0.0; 4];
    knots.extend(breaks.iter().flat_map(|&k| [k; 3]));
    knots.extend([1.0; 4]);
    let far = net.last().unwrap();
    let far = Point3::new(far[0], far[1], 0.0);
    let net = net.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), net, None).unwrap();
    let t = Extent1d::new(0.0, 1.0).unwrap();
    (Curve::Nurbs(std::sync::Arc::new(curve)), t, far)
}

/// A spline leaves the origin on one side of a line, goes round the line's far end and comes back along its other
/// side, without touching it. Its side is the one it leaves on, wherever along its parameter the turn lies:
/// with the breaks at 0.02, 0.03 and 0.04 every eighth of it is on the way back, where its foot is
/// inside the line. Both sides of the line, and the candidates listed both ways.
#[test]
fn a_cut_that_comes_back_round_the_end_of_another_keeps_the_side_it_left_on() {
    let net = [
        [0.0, 0.0],
        [2.0 / 3.0, 0.0],
        [4.0 / 3.0, 0.0],
        [2.0, 5e-6],
        [7.0 / 3.0, 7.5e-6],
        [8.0 / 3.0, 0.2],
        [3.0, 0.2],
        [10.0 / 3.0, 0.2],
        [3.0 + 1.0 / 96.0, -0.8],
        [3.0, -0.8],
        [2.0, -0.8],
        [1.0, -0.8],
        [0.0, -0.8],
    ];
    for breaks in [
        [0.02, 0.03, 0.04],
        [0.1, 0.11, 0.12],
        [0.2, 0.5, 0.6],
        [0.4, 0.6, 0.8],
    ] {
        for (side, want) in [(1.0, 2), (-1.0, 1)] {
            let net = net.map(|[x, y]| [x, side * y]);
            let shapes = [flat(), spline(&net, &breaks)];
            for cand in [[1, 2], [2, 1]] {
                let (got, _) = chosen(&shapes, &cand, None);
                assert_eq!(got.unwrap(), Some(want), "{breaks:?} {side} {cand:?}");
            }
        }
    }
}

/// Arriving along a line from `(1, 0)`, a straight cut leaves 1e-4 rad below it and a cubic leaves along it, 5e-6
/// below, and bends down. The line lies between the two all the way, so it comes first, in either order, though
/// the cubic alone ties with the way back (the review of PF13680). The same with the cubic the face's rim, which has
/// the line on its left: not when mirrored.
#[test]
fn a_cut_between_the_way_back_and_one_that_ties_with_it_comes_first() {
    for side in [1.0, -1.0] {
        let end = Point3::new(1.0, side * -1e-4, 0.0);
        let line = Line::through(Point3::new(0.0, 0.0, 0.0), end).unwrap();
        let t = Extent1d::new(0.0, 1.0).unwrap();
        let low = side * -5e-6;
        let net = [
            [0.0, low],
            [1.0 / 3.0, low],
            [2.0 / 3.0, low],
            [1.0, side * -1.000_005],
        ];
        let shapes = [(Curve::Line(line), t, end), spline(&net, &[])];
        let want = if side > 0.0 { 1 } else { 2 };
        for cand in [[1, 2], [2, 1]] {
            let way = [1.0, 0.0].map(|x| Point3::new(x, 0.0, 0.0));
            let (got, _) = chosen_from(way, &shapes, &cand, None);
            assert_eq!(got.unwrap(), Some(want), "{side} {cand:?}");
            if side > 0.0 {
                let (got, _) = chosen_as(way, &shapes, &[Role::Cut, Role::Rim], &cand, None);
                assert_eq!(got.unwrap(), Some(want), "a rim, {cand:?}");
            }
        }
    }
}

/// Two cubics `y = k x^2 + h (x / a)^3` leave one corner along one tangent, the one with `h = 4e-5` above the other
/// all the way: that one comes first. So it is where the other's knots start at 2^40, where the next parameter is
/// 0.0005 mm on and the curve there higher than the first cut by more than lies between the two, in either
/// order, mirrored, and 1e6 mm from the origin.
#[test]
fn two_cuts_are_ordered_where_a_step_of_the_parameter_is_long() {
    let cubic = |from: f64, at: f64, [sx, sy]: [f64; 2], k: f64, a: f64, h: f64| {
        let net = [
            [0.0, 0.0],
            [a / 3.0, 0.0],
            [2.0 * a / 3.0, k * a * a / 3.0],
            [a, k * a * a + h],
        ]
        .map(|[x, y]| [at + sx * x, at + sy * y, 0.0]);
        let knots = [[from; 4], [from + 1.0; 4]].concat();
        let far = Point3::new(net[3][0], net[3][1], 0.0);
        let curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), net.to_vec(), None);
        let t = Extent1d::new(from, from + 1.0).unwrap();
        (Curve::Nurbs(std::sync::Arc::new(curve.unwrap())), t, far)
    };
    let far = fmath::powi(2.0, 40);
    let mut wrong = Vec::new();
    for (k, a) in [(0.1, 2.0), (0.2, 1.3)] {
        for from in [[0.0, 0.0], [0.0, far], [far, 0.0], [far, far]] {
            for at in [0.0, 1e6] {
                for way in [[1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [-1.0, -1.0]] {
                    let shapes = [
                        cubic(from[0], at, way, k, 1.0, 4e-5),
                        cubic(from[1], at, way, k, a, 0.0),
                    ];
                    let line = [10.0, 0.0].map(|y| Point3::new(at, at + y, 0.0));
                    // clockwise from above: the upper of two to the right, the lower of two to the left
                    let want = if way[0] * way[1] > 0.0 { 1 } else { 2 };
                    for cand in [[1, 2], [2, 1]] {
                        let (got, _) = chosen_from(line, &shapes, &cand, None);
                        if got.unwrap() != Some(want) {
                            wrong.push((k, from, at, way, cand));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:?}", wrong.len());
}

/// A stop set while [`next`] reads two cuts that part only past half their length, at any chord it asks for, ends it as
/// itself.
#[test]
fn a_stop_in_the_middle_of_the_order_at_a_corner_ends_it() {
    // y = 2e-5 (x / 3)^3
    let shapes = [
        flat(),
        spline(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 2e-5]], &[]),
    ];
    for cand in [[1, 2], [2, 1]] {
        let (got, asked) = chosen(&shapes, &cand, None);
        assert_eq!(got.unwrap(), Some(2), "{cand:?}");
        assert!(asked > 2, "{asked}");
        for halt in 1..=asked {
            let (got, _) = chosen(&shapes, &cand, Some(halt));
            assert!(
                matches!(got, Err(BooleanError::Cancelled)),
                "{cand:?} {halt}: {got:?}"
            );
        }
    }
}
