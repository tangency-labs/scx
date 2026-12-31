// Written for solidcorex. Apache-2.0.
//! Shells of a plate whose holes touch (row `PF12294`, issue #2648): two round holes side by side, a
//! hole at the outline, a hole on a slot's side, a corner on a side. The plate has one edge there with
//! four walls about it (`PF10442`).
//!
//! Inward the walls round the holes run into one another, so the hollow keeps clear of the touch: the
//! shell is the plate less that hollow, and touches itself where the plate does and nowhere else. The
//! volumes are worked out here from the outlines moved by the wall. Outward the plate is the hollow, and
//! an open one is refused by the edge it touches itself along.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Event, NoTrace, PlainCx, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, EntityKind, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2, OnChart};
use scx_local::{touches_apart, touching_edges};
use scx_make::{Span, extrude_drawn_arcs_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::acos;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, OffsetError, OffsetUnsupported, ShellWhy, shell};
use scx_planar::{Region, Segment};

/// The plate.
const W: f64 = 46.0;
const D: f64 = 24.0;
const H: f64 = 9.0;

fn at(q: [f64; 2]) -> Point2 {
    Point2::new(q[0], q[1])
}

fn poly(q: &[[f64; 2]]) -> Vec<Segment> {
    (0..q.len())
        .map(|i| Segment::line(at(q[i]), at(q[(i + 1) % q.len()])))
        .collect()
}

/// A round hole whose seam is `turn` round it.
fn round(c: [f64; 2], r: f64, turn: f64) -> Vec<Segment> {
    if turn == 0.0 {
        return vec![Segment::circle(at(c), r, Sense::Forward)];
    }
    let (s, k) = (r * scx_num::fmath::sin(turn), r * scx_num::fmath::cos(turn));
    let (a, b) = ([c[0] + k, c[1] + s], [c[0] - k, c[1] - s]);
    vec![
        Segment::arc(at(c), at(a), at(b), Sense::Forward),
        Segment::arc(at(c), at(b), at(a), Sense::Forward),
    ]
}

/// A slot from `a` to `b` along `y`, `r` to each side.
fn slot(a: f64, b: f64, y: f64, r: f64) -> Vec<Segment> {
    let arc = |c: f64, from: f64, to: f64| {
        Segment::arc(at([c, y]), at([c, from]), at([c, to]), Sense::Forward)
    };
    vec![
        Segment::line(at([a, y - r]), at([b, y - r])),
        arc(b, y - r, y + r),
        Segment::line(at([b, y + r]), at([a, y + r])),
        arc(a, y + r, y - r),
    ]
}

/// The plate with `holes`, standing on `on`; its bottom and top.
fn plate(holes: Vec<Vec<Segment>>, on: &Frame) -> (Brep, [FaceId; 2]) {
    plate_of(W, holes, on)
}

/// [`plate`], `w` long.
fn plate_of(w: f64, holes: Vec<Vec<Segment>>, on: &Frame) -> (Brep, [FaceId; 2]) {
    let doc = Document::default();
    let outer = poly(&[[0.0, 0.0], [w, 0.0], [w, D], [0.0, D]]);
    let drawn = Region::drawn(outer, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    let made = extrude_drawn_arcs_joined(&drawn, on, span, &mut PlainCx::new().cx(&doc)).unwrap();
    let ends = made.faces.region;
    (made.body, [ends.start, ends.end])
}

fn shelled(b: &Brep, open: &[FaceId], wall: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    let settings = Settings::new().with_proofs(proofs);
    shelled_on(b, open, wall, &settings, &Stop::new(), &NoTrace)
}

fn shelled_on(
    b: &Brep,
    open: &[FaceId],
    wall: f64,
    settings: &Settings,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let cx = &mut Cx::new(&doc, settings, &mut scratch, stop, trace);
    shell(b, open, Length::from_mm(wall), Join::Extend, cx).map(|d| d.body)
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap());
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    mass(b, &spec, &mut Scratch::new(), budget, stop)
        .unwrap()
        .volume
}

fn touches(b: &Brep) -> Vec<EdgeId> {
    let pinched = b.edges().filter(|e| e.fins().len() > 2);
    pinched.map(scx_brep::Edge::id).collect()
}

/// What a line `h` from its centre cuts off a disc of radius `r`.
fn cut_off(r: f64, h: f64) -> f64 {
    r * r * acos(h / r) - h * (r * r - h * h).sqrt()
}

/// The plate's outline moved in by `t`.
fn inside(t: f64) -> f64 {
    (W - 2.0 * t) * (D - 2.0 * t)
}

fn disc(r: f64) -> f64 {
    PI * r * r
}

/// The shell of the plate with `holes` by each of `walls`, the hollow's section `room(wall)`: open at the
/// top, at both ends and closed, under both modes.
fn holds(case: &str, holes: &[Vec<Segment>], on: &Frame, walls: &[f64], room: impl Fn(f64) -> f64) {
    let (body, [bottom, top]) = plate(holes.to_vec(), on);
    let own = touches(&body);
    assert_eq!(own.len(), 1, "{case}: the plate touches itself once");
    let whole = volume(&body);
    for &t in walls {
        let ways = [
            (vec![top], H - t),
            (vec![bottom, top], H),
            (vec![], H - 2.0 * t),
        ];
        for (open, tall) in ways {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{case}, wall {t}, {} open, {proofs:?}", open.len());
                let made =
                    shelled(&body, &open, -t, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let doc = Document::default();
                let said =
                    scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
                assert_eq!(said.class, Class::Solid, "{what}: {:?}", said.list);
                assert!(said.list.is_empty(), "{what}: {:?}", said.list);
                let (v, want) = (volume(&made), whole - room(t) * tall);
                assert!((v - want).abs() < 1e-7, "{what}: {v} for {want}");
                assert_eq!(
                    touches(&made),
                    own,
                    "{what}: the plate's own touch and no other"
                );
            }
        }
    }
}

const PAIR: [[f64; 2]; 2] = [[17.0, 12.0], [29.0, 12.0]];

fn pair(turn: f64) -> Vec<Vec<Segment>> {
    PAIR.iter().map(|&c| round(c, 6.0, turn)).collect()
}

/// Two discs of radius `r` that touch, each grown by `t`: their overlap is counted once.
fn pair_room(r: f64, t: f64) -> f64 {
    inside(t) - 2.0 * disc(r + t) + 2.0 * cut_off(r + t, r)
}

#[test]
fn two_round_holes_that_touch() {
    holds(
        "two holes",
        &pair(0.0),
        &Frame::WORLD,
        &[0.4, 1.3, 2.9],
        |t| pair_room(6.0, t),
    );
}

#[test]
fn two_round_holes_that_touch_from_other_seams_and_places() {
    let six = |t| pair_room(6.0, t);
    holds("seams", &pair(0.7), &Frame::WORLD, &[1.3], six);
    let turned = Frame::new(
        Point3::new(4.0, -7.0, 2.0),
        Vec3::new(0.2, -0.6, 0.7),
        Vec3::new(0.9, 0.1, -0.2),
    );
    holds("turned", &pair(0.0), &turned.unwrap(), &[1.3], six);
}

/// On a slant each hole stands in the box of the other, and each has walls of two faces.
#[test]
fn two_round_holes_that_touch_on_a_slant() {
    for turn in [0.0, 0.7] {
        let holes = [[17.0, 8.0], [25.0, 14.0]].map(|c| round(c, 5.0, turn));
        let what = format!("slant, seams {turn}");
        holds(&what, &holes, &Frame::WORLD, &[0.4, 1.3], |t| {
            pair_room(5.0, t)
        });
    }
}

#[test]
fn a_round_hole_that_touches_the_outline() {
    let hole = [round([23.0, 6.0], 6.0, 0.0)];
    holds("outline", &hole, &Frame::WORLD, &[0.4, 1.3, 3.0], |t| {
        inside(t) - disc(6.0 + t) + cut_off(6.0 + t, 6.0 - t)
    });
}

#[test]
fn a_round_hole_that_touches_a_slot_s_side() {
    let holes = [slot(14.0, 32.0, 6.0, 2.0), round([23.0, 13.0], 5.0, 0.0)];
    holds("slot", &holes, &Frame::WORLD, &[0.4, 1.3], |t| {
        let long = 18.0 * 2.0 * (2.0 + t) + disc(2.0 + t);
        inside(t) - long - disc(5.0 + t) + cut_off(5.0 + t, 5.0 - t)
    });
}

/// Outward the plate itself is the hollow. Open at the top its walls meet along the line, and the
/// refusal names the plate's edge there. Closed it builds, as it did before.
#[test]
fn a_hollow_shown_to_touch_itself_is_refused_by_its_edge() {
    let (body, [_, top]) = plate(pair(0.0), &Frame::WORLD);
    let own = touches(&body);
    let e = shelled(&body, &[top], 1.3, Proofs::Prove).unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::HollowTouches { edge }))
                if own == [edge]
        ),
        "{e:?}"
    );
    let closed = shelled(&body, &[], 1.3, Proofs::Prove).unwrap();
    let t = 1.3;
    let grown = (W + 2.0 * t) * (D + 2.0 * t) - 2.0 * disc(6.0 - t);
    let want = grown * (H + 2.0 * t) - (W * D - 2.0 * disc(6.0)) * H;
    let v = volume(&closed);
    assert!((v - want).abs() < 1e-7, "{v} for {want}");
}

/// A plate whose faces cannot be put on their offsets keeps that cause and its place, though it touches
/// itself too: nothing shows that the touch is why.
#[test]
fn an_outward_shell_refused_before_its_walls_meet_keeps_its_cause() {
    let (body, [_, top]) = plate(vec![round([23.0, 6.0], 6.0, 0.0)], &Frame::WORLD);
    for open in [vec![top], vec![]] {
        let e = shelled(&body, &open, 1.3, Proofs::Prove).unwrap_err();
        let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, cause }) = &e
        else {
            panic!("{e:?}");
        };
        assert!(!faces.is_empty() && cause.is_some(), "{e:?}");
    }
}

/// One of two touching holes has its wall open, so it is no pocket of the shell: the other is tried alone.
/// With one wall to each hole the hollow comes up to the open one, and the shell is the plate less that.
/// With each wall in two at a seam the shell is refused: a limit, not a wrong body.
#[test]
fn a_touching_hole_with_an_open_wall_builds_right_or_is_refused() {
    let t = 1.3;
    let room = |tall: f64| {
        let (r, s, d) = (6.0, 6.0 + t, 12.0);
        let x = (d * d + r * r - s * s) / (2.0 * d);
        let both = cut_off(r, x) + cut_off(s, d - x);
        (inside(t) - disc(r) - disc(s) + both) * tall
    };
    for turn in [0.0, 0.7] {
        let (body, [_, top]) = plate(pair(turn), &Frame::WORLD);
        let own = touches(&body);
        let whole = volume(&body);
        let walls = body.edge(own[0]).unwrap().fins().map(|f| f.face);
        for wall in walls.collect::<std::collections::BTreeSet<_>>() {
            for (open, tall) in [(vec![wall], H - 2.0 * t), (vec![wall, top], H - t)] {
                match shelled(&body, &open, -t, Proofs::Prove) {
                    Ok(made) => {
                        let doc = Document::default();
                        let said =
                            scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full);
                        let said = said.unwrap();
                        let (v, want) = (volume(&made), whole - room(tall));
                        assert_eq!(turn, 0.0, "{open:?}: the hollow would end at half a wall");
                        assert!((v - want).abs() < 1e-7, "{open:?}: {v} for {want}");
                        assert_eq!(said.class, Class::Solid);
                        assert!(said.list.is_empty(), "{:?}", said.list);
                    }
                    Err(e) => {
                        assert_ne!(turn, 0.0, "{open:?}: {e:?}");
                        assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
                    }
                }
            }
        }
    }
}

/// A pocket round a post whose corner touches the pocket's wall is one pocket that touches itself. Its
/// material would too, so it is not grown: refused, and no body with that line in its hollow.
#[test]
fn a_pocket_that_touches_itself_is_refused() {
    let doc = Document::default();
    let prism = |q: &[[f64; 2]], from: f64, to: f64| {
        let none: Vec<Vec<Segment>> = Vec::new();
        let drawn = Region::drawn(poly(q), none, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(from), Length::from_mm(to));
        let cx = &mut PlainCx::new();
        extrude_drawn_arcs_joined(&drawn, &Frame::WORLD, span, &mut cx.cx(&doc)).unwrap()
    };
    let unite = |a: &Brep, b: &Brep, op| {
        scx_boolean::boolean(a, b, op, &mut PlainCx::new().cx(&doc)).unwrap()
    };
    let square = |a: f64, b: f64, c: f64, d: f64| [[a, b], [c, b], [c, d], [a, d]];
    let block = prism(&square(0.0, 0.0, 40.0, 30.0), 0.0, 12.0);
    let room = prism(&square(8.0, 6.0, 32.0, 24.0), 5.0, 13.0);
    let post = [[8.0, 15.0], [13.0, 10.0], [18.0, 15.0], [13.0, 20.0]];
    let post = prism(&post, 5.0, 12.0);
    let cut = unite(&block.body, &room.body, scx_boolean::BooleanOp::Subtract).body;
    let body = unite(&cut, &post.body, scx_boolean::BooleanOp::Union).body;
    assert_eq!(touches(&body).len(), 1);
    for wall in [0.5, 1.0] {
        let e = shelled(&body, &[], -wall, Proofs::Prove).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{e:?}");
    }
}

/// `n` holes of radius 5 in a row, each touching the next, `turn` as in [`round`].
fn row(n: usize, turn: f64) -> (Brep, [FaceId; 2]) {
    let holes = (0..n)
        .map(|i| round([8.0 + 10.0 * i as f64, 12.0], 5.0, turn))
        .collect();
    plate_of(6.0 + 10.0 * n as f64, holes, &Frame::WORLD)
}

/// The copy with the touches parted, on `grant` units: whether there is one, and what it took.
fn parted(b: &Brep, grant: u64, stop: &Stop) -> (Result<Option<Brep>, ErrorKind>, u64) {
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let cx = &Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let budget = &mut Budget::new(grant);
    let made = touches_apart(b, budget, cx).map(|made| made.map(|(b, _)| b));
    (made.map_err(|e| e.kind()), budget.used())
}

/// Twice the pairs of touching holes on one pair of caps take twice the work. A row of holes that touch is
/// one loop of the cap, gone through whole at each touch: four times the work at most, all of it paid.
#[test]
fn parting_more_touching_holes_takes_work_in_measure() {
    let pairs = |n: usize| {
        let at = |i: usize| 8.0 + 24.0 * (i / 2) as f64 + 10.0 * (i % 2) as f64;
        let holes = (0..2 * n).map(|i| round([at(i), 12.0], 5.0, 0.0)).collect();
        plate_of(24.0 * n as f64 + 2.0, holes, &Frame::WORLD).0
    };
    let took = |body: Brep, lines: usize| {
        assert_eq!(touches(&body).len(), lines);
        let (made, took) = parted(&body, u64::MAX, &Stop::new());
        assert_eq!(touches(&made.unwrap().unwrap()), []);
        let (short, _) = parted(&body, took - 1, &Stop::new());
        assert!(matches!(short, Err(ErrorKind::Exhausted)));
        took
    };
    let sizes = [6, 12, 24];
    let two = sizes.map(|n| took(pairs(n), n));
    let one = sizes.map(|n| took(row(2 * n, 0.0).0, 2 * n - 1));
    let turned = sizes.map(|n| took(row(2 * n, 0.7).0, 2 * n - 1));
    assert!(two.windows(2).all(|w| 10 * w[1] <= 21 * w[0]), "{two:?}");
    for row in [one, turned] {
        assert!(row.windows(2).all(|w| w[1] <= 4 * w[0]), "{row:?}");
    }
}

/// A grant one short of enough, and any smaller one, is a spent budget and not a body with no touch to
/// part. So is a stop.
#[test]
fn a_short_grant_or_a_stop_is_no_answer_to_whether_a_touch_parts() {
    let (body, _) = row(3, 0.7);
    let (made, whole) = parted(&body, u64::MAX, &Stop::new());
    assert!(made.unwrap().is_some());
    for grant in 0..whole {
        let (made, _) = parted(&body, grant, &Stop::new());
        assert!(
            matches!(made, Err(ErrorKind::Exhausted)),
            "{grant} of {whole}"
        );
    }
    assert!(parted(&body, whole, &Stop::new()).0.unwrap().is_some());
    let stop = Stop::new();
    stop.set();
    let (made, took) = parted(&body, u64::MAX, &stop);
    assert!(matches!(made, Err(ErrorKind::Cancelled)));
    assert_eq!(took, 0);
}

/// `body` with the first edge of face `cap`'s outline, a straight one, drawn as the same line in a spline
/// of `spans` spans.
fn with_long_edge(body: &Brep, cap: FaceId, degree: usize, spans: usize) -> Brep {
    let e = body.face(cap).unwrap().uses().next().unwrap().edge().id();
    let EdgeShape::Curve { curve, interval } = body.edge(e).unwrap().geometry().shape.clone()
    else {
        panic!("{e:?}");
    };
    assert!(matches!(curve, Curve::Line(_)));
    let (a, over) = (interval.min(), interval.length());
    let mut knots = vec![a; degree + 1];
    knots.extend((1..spans).map(|i| a + over * i as f64 / spans as f64));
    knots.extend(vec![interval.max(); degree + 1]);
    let point = |i: usize| {
        let mean = knots[i + 1..=i + degree].iter().sum::<f64>() / degree as f64;
        let p = curve.point(mean);
        [p.x, p.y, p.z]
    };
    let points = (0..spans + degree).map(point).collect();
    let long = NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, None).unwrap();
    let mut draft = body.edit();
    let shape = EdgeShape::Curve {
        curve: Curve::Nurbs(long.into()),
        interval,
    };
    draft.edge_mut(e).unwrap().shape = shape;
    draft.finish(&Document::default()).unwrap().0
}

/// A long spline in the outline of a cap whose holes touch is read to part them, though it is not at the
/// touch: its spans are paid. A grant short of that is a spent budget.
#[test]
fn a_long_edge_of_the_cap_is_paid() {
    for turn in [0.0, 0.7] {
        let (body, [_, top]) = plate(pair(turn), &Frame::WORLD);
        let plain = parted(&body, u64::MAX, &Stop::new()).1;
        let took = |degree: usize, spans: usize| {
            let long = with_long_edge(&body, top, degree, spans);
            let (made, took) = parted(&long, u64::MAX, &Stop::new());
            assert_eq!(touches(&made.unwrap().unwrap()), []);
            assert!(
                took >= plain + 4 * spans as u64,
                "{degree} {spans}: {took} over {plain}"
            );
            for short in [1, spans as u64, (took - plain) / 2, took - plain] {
                let (made, _) = parted(&long, took - short, &Stop::new());
                assert!(
                    matches!(made, Err(ErrorKind::Exhausted)),
                    "{degree} {spans} {short}"
                );
            }
            took - plain
        };
        let cubic = [64, 128, 256].map(|spans| took(3, spans));
        let one = took(3, 1);
        assert!(one < cubic[0]);
        assert!(
            cubic
                .windows(2)
                .all(|w| 19 * w[0] <= 10 * w[1] && 10 * w[1] <= 21 * w[0]),
            "{cubic:?}"
        );
    }
}

/// `body`, whose one touching edge is first cut in two where `split`, with every trim of that edge, or of
/// its pieces, drawn through its face's chart from a spline of `spans` straight spans, one of its own each.
fn with_long_trims(body: &Brep, split: bool, spans: usize) -> Brep {
    let e = touches(body)[0];
    let edge = body.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape().clone() else {
        panic!("{e:?}");
    };
    let at = |i: usize| interval.min() + interval.length() * i as f64 / spans as f64;
    let mut knots = vec![interval.min()];
    knots.extend((0..=spans).map(at));
    knots.push(interval.max());
    let trims: Vec<_> = (edge.uses())
        .map(|u| {
            let UseGeom::Pcurve { curve: was, .. } = u.geom() else {
                panic!("{:?}", u.geom());
            };
            let points = (0..=spans)
                .map(|i| curve.point(at(i)))
                .map(|p| [p.x, p.y, p.z]);
            let knots = KnotVector::new(1, knots.clone()).unwrap();
            let long = NurbsCurve::new(knots, points.collect(), None).unwrap();
            let ends = [interval.min(), interval.max()].map(|t| was.point(t));
            let chart = u.face().surface().chart().unwrap();
            let on = OnChart::new(Curve::Nurbs(long.into()), chart, interval, ends).unwrap();
            (u.face().id(), u.sense(), Curve2::from(on))
        })
        .collect();
    let mut draft = body.edit();
    let mut pieces = vec![e];
    if split {
        pieces.push(draft.split_edge(e, interval.mid()).unwrap().1);
    }
    for (f, sense, trim) in trims {
        let face = draft.face_mut(f).unwrap();
        for u in face.loops.iter_mut().flat_map(|lp| &mut lp.uses) {
            if pieces.contains(&u.edge)
                && u.sense == sense
                && let UseGeom::Pcurve { curve, .. } = &mut u.geom
            {
                *curve = trim.clone();
            }
        }
    }
    draft.finish(&Document::default()).unwrap().0
}

/// Sets the stop once the operation says it has come to the phase.
struct StopAt<'a>(&'a Stop, &'static str);

impl Trace for StopAt<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase(self.1) {
            self.0.set();
        }
    }
}

/// The trims at a touch are compared where the edge's two pieces are joined, and gone through where the
/// copy is checked: what they store is paid, beneath a chart too. A grant short of it is a spent budget, and
/// a stop is heard before the check and after it.
#[test]
fn long_trims_at_a_touch_are_paid() {
    let (body, _) = plate(pair(0.0), &Frame::WORLD);
    let edges = parted(&body, u64::MAX, &Stop::new())
        .0
        .unwrap()
        .unwrap()
        .edges()
        .len();
    for split in [false, true] {
        let took = [1, 1024, 4096].map(|spans| {
            let long = with_long_trims(&body, split, spans);
            assert_eq!(touches(&long).len(), if split { 2 } else { 1 });
            let (made, took) = parted(&long, u64::MAX, &Stop::new());
            let made = made.unwrap().unwrap();
            // of a cut edge's pieces the pair with the body's own ids is joined, the pair made here is not
            let left = edges + usize::from(split);
            assert_eq!((touches(&made), made.edges().len()), (vec![], left));
            for short in [1, spans as u64, took / 2] {
                let (made, _) = parted(&long, took - short, &Stop::new());
                assert!(
                    matches!(made, Err(ErrorKind::Exhausted)),
                    "{split} {spans} {short}"
                );
            }
            for phase in ["touches parted: joined", "touches parted: checked"] {
                let stop = Stop::new();
                let doc = Document::default();
                let (settings, mut scratch) = (Settings::new(), Scratch::new());
                let trace = StopAt(&stop, phase);
                let cx = &Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
                let made = touches_apart(&long, &mut Budget::unlimited(), cx);
                assert!(stop.is_set(), "{phase}");
                assert_eq!(
                    made.err().map(|e| e.kind()),
                    Some(ErrorKind::Cancelled),
                    "{phase}"
                );
            }
            took
        });
        let [one, some, more] = took;
        // four trims, each its knots and its points
        assert!(some - one >= 4 * 2 * 1023, "{took:?}");
        let (some, more) = (some - one, more - one);
        assert!(39 * some <= 10 * more && 10 * more <= 41 * some, "{took:?}");
    }
}

/// The ids of edges that are gone are looked up and paid too, on a body with a touch and on one without.
#[test]
fn ids_of_edges_that_are_gone_are_paid() {
    for (n, lines) in [(1, 0), (2, 1)] {
        let (body, _) = row(n, 0.0);
        let mut draft = body.edit();
        draft.skip(EntityKind::Edge, 5000).unwrap();
        let sparse = draft.finish(&Document::default()).unwrap().0;
        assert_eq!(sparse.edge_slots(), body.edge_slots() + 5000);
        let look = |grant| {
            let budget = &mut Budget::new(grant);
            let found = touching_edges(&sparse, budget, &Stop::new());
            (found.map(|f| f.len()).map_err(|e| e.kind()), budget.used())
        };
        let slots = sparse.edge_slots() as u64;
        assert_eq!(look(slots), (Ok(lines), slots));
        assert_eq!(look(slots - 1).0, Err(ErrorKind::Exhausted));
        let more =
            parted(&sparse, u64::MAX, &Stop::new()).1 - parted(&body, u64::MAX, &Stop::new()).1;
        assert!(more >= 5000, "{more}");
    }
}

/// A stop set once the touches are parted, once the pockets are read or once their material is made ends
/// the shell as a stop; so does a grant that runs out on the way as a spent budget.
#[test]
fn a_late_stop_and_a_short_grant_end_the_shell_as_such() {
    let (body, [_, top]) = plate(pair(0.0), &Frame::WORLD);
    for phase in [
        "touching shell: parted",
        "touching shell: pockets",
        "touching shell: material",
    ] {
        let stop = Stop::new();
        let trace = StopAt(&stop, phase);
        let made = shelled_on(&body, &[top], -1.3, &Settings::new(), &stop, &trace);
        assert!(stop.is_set(), "{phase}");
        let kind = made.err().map(|e| e.kind());
        assert_eq!(kind, Some(ErrorKind::Cancelled), "{phase}");
    }
    let (_, reading) = parted(&body, u64::MAX, &Stop::new());
    for grant in [1, reading / 2, reading - 1, reading, reading + 5] {
        let settings = Settings::new().with_budget(grant);
        let made = shelled_on(&body, &[top], -1.3, &settings, &Stop::new(), &NoTrace);
        let kind = made.err().map(|e| e.kind());
        assert_eq!(kind, Some(ErrorKind::Exhausted), "{grant} of {reading}");
    }
}
