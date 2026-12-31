// Written for solidcorex. Apache-2.0.
//! The filter for places where an edge meets one it hasn't left yet (issue 1088,
//! [`crate::corner_crossing`]), asked alone, on wires: what the companion edge must do beside the
//! place, and what the question costs. The edge `e` is the x axis or a rim of radius 10; `g` leaves
//! its corner at the lean of 1e-3, up to 5e-6 over it, and crosses it 0.02 on.
#![allow(clippy::float_cmp)]

use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeGeom, EdgeShape, RegionId, ShellRecord, VertexRecord};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::pt;
use crate::contact::{Contact, Member, On};
use crate::corner_crossing::without_meetings_before_leaving;
use crate::error::BooleanError;
use crate::geom::{Operands, Side};

const LEAN: f64 = 1e-3;
const CHORD: f64 = 0.02;

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The wires `curves` in one body, ends at one point one vertex.
fn wires(curves: &[(Curve, Extent1d)]) -> Brep {
    let mut draft = scx_brep::Draft::new();
    let mut at: Vec<(Point3, scx_brep::VertexId)> = Vec::new();
    let mut shell = ShellRecord::new(RegionId::OUTSIDE);
    for (curve, interval) in curves {
        let ends = [interval.min(), interval.max()].map(|t| {
            let p = curve.point(t);
            if let Some((_, v)) = at.iter().find(|(q, _)| q.distance(p) < 1e-9) {
                return *v;
            }
            let v = draft.add_vertex(VertexRecord::new(p)).unwrap();
            at.push((p, v));
            v
        });
        let shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        shell
            .wires
            .push(draft.add_edge(EdgeGeom::new(shape, ends)).unwrap());
    }
    draft.add_shell(shell).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

fn line(from: [f64; 3], to: [f64; 3]) -> (Curve, Extent1d) {
    let along = pt(to) - pt(from);
    let l = along.length();
    let line = Line::new(pt(from), along / l).unwrap();
    (Curve::Line(line), over(0.0, l))
}

/// The circle about `centre` of radius `r` in the plane z = 0, from the direction `x`, turning
/// with the clock where `down`.
fn circle(centre: [f64; 3], r: f64, x: Vec3, down: bool) -> Curve {
    let z = if down { -Vec3::Z } else { Vec3::Z };
    let frame = Frame::new(pt(centre), z, x).unwrap();
    Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
}

/// The arc over the x axis from the origin, down through `(CHORD, 0)` and on.
fn over_the_line() -> (Curve, Extent1d) {
    let r = CHORD / 2.0 / fmath::sin(LEAN);
    let centre = [CHORD / 2.0, -r * fmath::cos(LEAN), 0.0];
    let start = pt([0.0; 3]) - pt(centre);
    (circle(centre, r, start, true), over(0.0, 0.3))
}

/// The arc over the rim of radius 10 from `(10, 0)`, back through the rim at the angle 2e-3.
fn over_the_rim() -> (Curve, Extent1d) {
    let r = 5.0;
    let centre = [10.0 - r * fmath::cos(LEAN), r * fmath::sin(LEAN), 0.0];
    let start = pt([10.0, 0.0, 0.0]) - pt(centre);
    (circle(centre, r, start, false), over(0.0, 0.6))
}

/// The contacts of the one edge of `a` with `b`'s first edge `g`: its corner on it, and `g`'s place at
/// the parameter `t`.
fn contacts(a: &Brep, b: &Brep, t: f64, s: [f64; 2]) -> Vec<Contact> {
    let e = a.edges().next().unwrap().id();
    let g = b.edges().next().unwrap();
    let EdgeShape::Curve { curve, .. } = g.shape() else {
        panic!("a point");
    };
    let [w, _] = g.ends();
    let corner = b.vertex(w).unwrap().point();
    let place = curve.point(t);
    let on = |t: f64, point: Point3| Member {
        on: On::Edge { edge: e, t },
        point,
    };
    let their = |on: On, point: Point3| Member { on, point };
    vec![
        Contact::of(
            Side::A,
            on(s[0], corner),
            their(On::Vertex(w), corner),
            1e-5,
            false,
        ),
        Contact::of(
            Side::A,
            on(s[1], place),
            their(On::Edge { edge: g.id(), t }, place),
            1e-5,
            false,
        ),
    ]
}

/// How many of the two contacts are left with the companion `h`.
fn left(e: (Curve, Extent1d), g: (Curve, Extent1d), t: f64, s: [f64; 2], h: Companion) -> usize {
    let (a, b) = (wires(&[e]), wires(&[g, h]));
    let given = contacts(&a, &b, t, s);
    let kept = without_meetings_before_leaving(
        Operands { a: &a, b: &b },
        given.clone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // the corner's own contact always stays
    assert_eq!(kept.first(), given.first());
    kept.len()
}

type Companion = (Curve, Extent1d);

/// A chain of straight pieces, one curve.
fn chain(points: &[[f64; 3]]) -> Companion {
    let last = points.len() - 1;
    let mut knots = vec![0.0];
    knots.extend((0..=last).map(|i| i as f64));
    knots.push(last as f64);
    let curve = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap();
    (Curve::Nurbs(Arc::new(curve)), over(0.0, last as f64))
}

/// A companion along the edge past the place: the place is left out. One that ends before it, one
/// that goes the other way, and one that goes the other way and comes back over the place later
/// have nothing beside the edge between the corner and the place: it stays.
#[test]
fn the_companion_must_come_to_the_place_on_its_run_from_the_corner() {
    let e = || line([-1.0, 0.0, 0.0], [5.0, 0.0, 0.0]);
    let r = CHORD / 2.0 / fmath::sin(LEAN);
    let (g, t) = (over_the_line(), 2.0 * LEAN);
    assert!((CHORD / r - t).abs() < 1e-8);
    let left = |h| left(e(), g.clone(), t, [1.0, 1.0 + CHORD], h);
    assert_eq!(left(line([0.0; 3], [3.0, 0.0, 0.0])), 1);
    let straight = [[0.0; 3], [1.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
    assert_eq!(left(chain(&straight)), 1);
    assert_eq!(left(line([0.0; 3], [0.01, 0.0, 0.0])), 2);
    assert_eq!(left(line([0.0; 3], [-0.5, 0.0, 0.0])), 2);
    for off in [5e-6, 2e-5] {
        let back = [
            [0.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [-2.0, 0.0, 0.0],
            [-2.0, 1.0, 0.0],
            [CHORD, 1.0, 0.0],
            [CHORD, off, 0.0],
            [3.0, 1.0, 0.0],
        ];
        assert_eq!(left(chain(&back)), 2, "{off}");
    }
}

/// Round a rim there are two ways to the place. A companion that goes the short one with `g` is beside
/// it; one that goes round the other way ends past the place, with nothing beside the edge between
/// the corner and its own end.
#[test]
fn a_companion_the_long_way_round_a_rim_is_not_beside_the_place() {
    let tau = core::f64::consts::TAU;
    let rim = |down: bool, turn: f64| (circle([0.0; 3], 10.0, Vec3::X, down), over(0.0, turn));
    let (g, t) = (over_the_rim(), 4.0 * LEAN);
    let left = |h| left(rim(false, tau), g.clone(), t, [0.0, 2.0 * LEAN], h);
    let place = g.0.point(t);
    assert!(
        (place.distance(pt([0.0; 3])) - 10.0).abs() < 1e-8,
        "{place:?}"
    );
    assert_eq!(left(rim(false, 0.5)), 1);
    assert_eq!(left(rim(true, tau - 0.5 * LEAN)), 2);
    assert_eq!(left(rim(true, 0.5)), 2);
}

/// `g` as straight pieces through `points`, the first ending at the knot `u` of `[0, 2]` and the place at
/// 2: another `u` runs the same way at another pace.
fn paced(points: [[f64; 3]; 4], u: f64) -> (Curve, Extent1d) {
    let knots = KnotVector::new(1, vec![0.0, 0.0, u, 2.0, 3.0, 3.0]).unwrap();
    let curve = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
    (Curve::Nurbs(Arc::new(curve)), over(0.0, 3.0))
}

/// An edge that passes the place twice: along the x axis from the corner, and before that down an arm
/// from (0.03, 1) that ends 1.4e-5 over it. A companion that goes back round and down the arm is beside
/// the edge all the way, and comes to the place, but has nothing beside the stretch that `g` runs along.
/// The pace of `g` changes nothing.
#[test]
fn a_companion_on_another_arm_of_the_edge_is_not_beside_the_place() {
    let round = |off: f64| {
        [
            [0.0, 0.0, 0.0],
            [-2.0, 0.0, 0.0],
            [-2.0, 1.0, 0.0],
            [0.03, 1.0, 0.0],
            [0.03, off, 0.0],
            [0.7, 1.0, 0.0],
        ]
    };
    let mut arms = round(1.4e-5).to_vec();
    arms.reverse();
    arms.push([2.0, 0.0, 0.0]);
    let run = [
        [0.0, 0.0, 0.0],
        [3e-6, 1e-9, 0.0],
        [0.03, 0.0, 0.0],
        [0.7, -1.0, 0.0],
    ];
    for u in [3e-4, 0.5, 1.0, 1.9] {
        let left = |h| left(chain(&arms), paced(run, u), 2.0, [5.0, 5.015], h);
        assert_eq!(left(chain(&round(7e-6))), 2, "{u}");
        assert_eq!(left(line([0.0; 3], [1.5, 0.0, 0.0])), 1, "{u}");
    }
}

/// The same round a rim of radius 8, `g` a chord of 0.002 rad: a companion the long way round that ends
/// 3e-6 before the place, or past it, is not beside it, and one the short way is, wherever the rim has
/// its seam: at the corner, elsewhere, between the corner and the place, or at the place.
#[test]
fn a_companion_goes_the_same_way_round_a_rim_as_the_edge_that_leaves() {
    let tau = core::f64::consts::TAU;
    let turn = 0.002;
    let at = |a: f64| [8.0 * fmath::cos(a), 8.0 * fmath::sin(a), 0.0];
    let (w, p) = (at(0.0), at(turn));
    let on = |l: f64| core::array::from_fn(|i| w[i] + l * (p[i] - w[i]));
    let run = [w, on(1e-4), p, on(2.0)];
    let arc = |down: bool, by: f64| (circle([0.0; 3], 8.0, Vec3::X, down), over(0.0, by));
    for seam in [0.0, 1.0, 0.0007, turn] {
        let rim = || {
            let x = pt(at(seam)) - pt([0.0; 3]);
            (circle([0.0; 3], 8.0, x, false), over(0.0, tau))
        };
        let s = [0.0, turn].map(|a: f64| (a - seam).rem_euclid(tau));
        for u in [3e-4, 1.0, 1.9] {
            let left = |h| left(rim(), paced(run, u), 2.0, s, h);
            assert_eq!(left(arc(true, tau - turn - 4e-7)), 2, "{seam} {u}");
            assert_eq!(left(arc(true, tau - 0.5 * turn)), 2, "{seam} {u}");
            assert_eq!(left(arc(false, 0.5)), 1, "{seam} {u}");
        }
    }
}

/// The rim as a rational spline of `spans` spans, asked with a grant.
fn asked_of_a_spline_rim(
    spans: usize,
    grant: u64,
    stop: &Stop,
) -> (Result<usize, BooleanError>, u64) {
    let tau = core::f64::consts::TAU;
    let round = circle([0.0; 3], 10.0, Vec3::X, false);
    let whole = round.nurbs_over(over(0.0, tau)).unwrap();
    let extra: Vec<f64> = (1..spans)
        .map(|i| tau * i as f64 / spans as f64)
        .filter(|u| {
            whole
                .knot_vector()
                .breakpoints()
                .all(|(k, _)| (k - u).abs() > 1e-9)
        })
        .collect();
    let rim = Curve::Nurbs(Arc::new(
        extra
            .iter()
            .fold(whole, |c, &u| c.insert_knot(u, 1).unwrap()),
    ));
    let (g, t) = (over_the_rim(), 4.0 * LEAN);
    // the spline's own parameter at the place: it does not run at the arc's pace
    let foot = rim.invert_within(g.0.point(t), None, &mut Budget::unlimited(), &Stop::new());
    let at_place = foot.unwrap().foot().at;
    let (a, b) = (
        wires(&[(rim, over(0.0, tau))]),
        wires(&[g, (round, over(0.0, 0.5))]),
    );
    let mut budget = Budget::new(grant);
    let given = contacts(&a, &b, t, [0.0, at_place]);
    let left = without_meetings_before_leaving(Operands { a: &a, b: &b }, given, &mut budget, stop);
    (left.map(|kept| kept.len()), budget.used())
}

/// The proof that a spline rim is a circle is paid span by span, once for the four runs asked along
/// it, and stops when told to.
#[test]
fn a_long_spline_rim_is_paid_for_and_can_be_stopped() {
    let run = Stop::new();
    let used = [16, 256].map(|spans| {
        let (left, used) = asked_of_a_spline_rim(spans, u64::MAX, &run);
        assert_eq!(left, Ok(1), "{spans}");
        assert!(used >= spans as u64, "{spans}: {used}");
        let short = asked_of_a_spline_rim(spans, spans as u64 / 2, &run).0;
        assert!(
            matches!(short, Err(BooleanError::Exhausted { .. })),
            "{spans}: {short:?}"
        );
        used
    });
    // a span's proof reads all of some 264 poles: 5 units each, and once
    assert!(used[1] < 2 * 5 * 256, "{used:?}");
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        asked_of_a_spline_rim(256, u64::MAX, &stop).0,
        Err(BooleanError::Cancelled)
    );
}

/// Many places at a vertex where a thousand edges end: its edges are walked once, and paid.
#[test]
fn the_edges_at_a_vertex_are_walked_once() {
    let spokes: Vec<_> = (1..=1000)
        .map(|i| line([0.0; 3], [1.0, f64::from(i) * 1e-3, 1.0]))
        .collect();
    let a = wires(&spokes);
    let b = wires(&[line([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0])]);
    let hub = a
        .vertices()
        .find(|v| v.point() == pt([0.0; 3]))
        .unwrap()
        .id();
    let g = b.edges().next().unwrap().id();
    let place = |on| Member {
        on,
        point: pt([0.0; 3]),
    };
    let at = Contact::of(
        Side::A,
        place(On::Vertex(hub)),
        place(On::Edge { edge: g, t: 1.0 }),
        1e-5,
        false,
    );
    let ask = |grant: u64| {
        let mut budget = Budget::new(grant);
        let ops = Operands { a: &a, b: &b };
        let kept = without_meetings_before_leaving(ops, vec![at; 100], &mut budget, &Stop::new());
        (kept.map(|kept| kept.len()), budget.used())
    };
    assert_eq!(ask(u64::MAX), (Ok(100), 15));
    assert!(matches!(ask(14).0, Err(BooleanError::Exhausted { .. })));
}
