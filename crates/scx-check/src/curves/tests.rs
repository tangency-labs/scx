// Written for solidcorex. Apache-2.0.
//! What the radius of exact conics costs beside the kept scans, what is open without a grant, and a
//! turn past the end of an edge.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_brep::op::{Proofs, Scratch};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Ellipse, Ellipse2, Line, Line2, ShapeTest};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Plane, Surface};

use super::{Found, passes_as_an_edge, run, section::Sections};
use crate::{CheckError, Finding, ShapeOpen, Undecided};

/// A side of a flat sheet: its curve in space and in the plane, and the interval of both.
type Side = (Curve, Curve2, Extent1d);

fn ext(lo: f64, hi: f64) -> Extent1d {
    Extent1d::new(lo, hi).unwrap()
}

/// The straight side from the end of `a` to the start of `b`.
fn straight(a: &Side, b: &Side) -> Side {
    let (p, q) = (a.1.point(a.2.max()), b.1.point(b.2.min()));
    let v = Vec2::new(q.x - p.x, q.y - p.y);
    let length = hypot(v.x, v.y);
    let v = v * (1.0 / length);
    let line = Line::new(a.0.point(a.2.max()), Vec3::new(v.x, v.y, 0.0)).unwrap();
    let flat = Line2::new(p, v).unwrap();
    (Curve::Line(line), Curve2::Line(flat), ext(0.0, length))
}

/// The sheet on `z = 0` with `sides` round it, its edges made in the order `made`; and the edge of
/// each side.
fn sheet(sides: &[Side], made: &[usize]) -> (Brep, Vec<EdgeId>) {
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let starts: Vec<_> = sides
        .iter()
        .map(|(c, _, over)| {
            d.add_vertex(VertexRecord::new(c.point(over.min())))
                .unwrap()
        })
        .collect();
    let mut edges = vec![None; sides.len()];
    for &i in made {
        let (curve, _, interval) = sides[i].clone();
        let ends = [starts[i], starts[(i + 1) % sides.len()]];
        let shape = EdgeShape::Curve { curve, interval };
        edges[i] = Some(d.add_edge(EdgeGeom::new(shape, ends)).unwrap());
    }
    let edges: Vec<EdgeId> = edges.into_iter().flatten().collect();
    let uses = edges.iter().zip(sides).map(|(&e, (_, curve, interval))| {
        let (curve, interval) = (curve.clone(), *interval);
        EdgeUse::new(e, Sense::Forward, UseGeom::Pcurve { curve, interval })
    });
    let loops = vec![LoopRecord::new(uses.collect())];
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    d.add_face(FaceRecord::new(plane, [shell, shell], loops))
        .unwrap();
    let body = d.finish(&Document::default()).map_err(|u| u.cause);
    (body.unwrap().0, edges)
}

fn read(body: &Brep, scratch: &mut Scratch, units: u64) -> (Found, u64) {
    let mut budget = Budget::new(units);
    let mut sections = Sections::new(body);
    let (knees, stop) = (&mut Vec::new(), Stop::new());
    let found = run(
        body,
        scratch,
        &mut sections,
        Proofs::Prove,
        knees,
        &mut budget,
        &stop,
    );
    (found.unwrap(), budget.used())
}

/// Two edges cut from one span of one curve share a kept scan, and not their radius: the one
/// beside the tip takes the exact proof and the other the interval reading alone. Kept scans or
/// not, whichever comes first, the answers and the work are the same, and with a unit too few it
/// runs out the same.
#[test]
fn two_cuts_of_one_conic_cost_the_same_with_a_kept_scan() {
    let (a, b): (f64, f64) = (100.0, 0.0225);
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    let weights = Some(vec![1., w, 1.]);
    let flat = vec![[a, 0.], [a, b], [0., b]];
    let space = flat.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let space = Arc::new(NurbsCurve::new(knots.clone(), space, weights.clone()).unwrap());
    let flat = Arc::new(NurbsCurve::new(knots, flat, weights).unwrap());
    // a cut where the radius is a thousandth of a millionth above 1e-5; at the tip it is half that
    let radius = |u: f64| {
        let (x, y) = (
            (1. - u) * (1. - u) + 2. * w * u * (1. - u),
            u * u + 2. * w * u * (1. - u),
        );
        let l = hypot(x, y);
        let speed = hypot(a * y / l, b * x / l);
        speed * speed * speed / (a * b)
    };
    let (mut near, mut far) = (0.0, 0.5);
    while near < f64::midpoint(near, far) && f64::midpoint(near, far) < far {
        let m = f64::midpoint(near, far);
        if radius(m) < 1e-5 * (1.0 + 1e-9) {
            near = m;
        } else {
            far = m;
        }
    }
    let side = |lo, hi| {
        let curves = (Arc::clone(&space), Arc::clone(&flat));
        (Curve::Nurbs(curves.0), Curve2::Nurbs(curves.1), ext(lo, hi))
    };
    let (tight, easy) = (side(far, 0.5), side(0.5, 0.9));
    let sides = [tight.clone(), easy.clone(), straight(&easy, &tight)];
    let mut totals = Vec::new();
    for made in [[0, 1, 2], [1, 0, 2]] {
        let (body, _) = sheet(&sides, &made);
        let cold = |units| read(&body, &mut Scratch::new(), units);
        let (found, full) = cold(u64::MAX);
        assert_eq!((found.list, found.undecided), (vec![], vec![]));
        let mut warm = Scratch::new();
        assert_eq!(read(&body, &mut warm, u64::MAX).1, full);
        assert!(!warm.is_empty());
        assert_eq!(read(&body, &mut warm, u64::MAX).1, full);
        // each edge has its share of what is left, so the least that suffices is found by halving
        let (mut short, mut enough) = (0, 4 * full);
        while enough - short > 1 {
            let units = u64::midpoint(short, enough);
            let (now, again) = (cold(units), read(&body, &mut warm, units));
            assert_eq!(
                (&now.0.list, &now.0.undecided),
                (&again.0.list, &again.0.undecided)
            );
            assert_eq!(now.1, again.1, "{made:?} at {units}");
            if now.0.undecided.is_empty() {
                enough = units;
            } else {
                short = units;
            }
        }
        totals.push(full);
    }
    assert_eq!(totals[0], totals[1]);
}

/// Each edge is paid before its curve is looked at for an ellipse: without the last unit the
/// ellipse is open, and once the stop is set nothing is read, however late the ellipse comes.
#[test]
fn an_ellipse_after_many_lines_is_open_without_its_unit() {
    let (r, s) = (Length::from_mm(2.0), Length::from_mm(1.0));
    let half = ext(0.0, core::f64::consts::PI);
    let arc: Side = (
        Curve::Ellipse(Ellipse::new(Frame::WORLD, r, s, Sense::Forward).unwrap()),
        Curve2::Ellipse(Ellipse2::new(Frame2::WORLD, r, s, Sense::Forward).unwrap()),
        half,
    );
    // the way back in twelve pieces
    let mut sides = vec![arc.clone()];
    let (line, flat, over) = straight(&arc, &arc);
    for i in 0..12 {
        let at = |k: i32| over.max() * f64::from(k) / 12.0;
        sides.push((line.clone(), flat.clone(), ext(at(i), at(i + 1))));
    }
    let made: Vec<usize> = (1..=12).chain([0]).collect();
    let (body, edges) = sheet(&sides, &made);
    let (found, full) = read(&body, &mut Scratch::new(), u64::MAX);
    assert_eq!((found.list, found.undecided), (vec![], vec![]));
    assert_eq!(full, 13);
    for units in 0..13 {
        let (found, used) = read(&body, &mut Scratch::new(), units);
        assert_eq!(used, units);
        assert!(matches!(found.undecided.as_slice(),
            [Undecided::CurveShape { edge, open: ShapeOpen::Exhausted }] if *edge == edges[0]));
    }
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let cut = run(
        &body,
        &mut Scratch::new(),
        &mut Sections::new(&body),
        Proofs::Prove,
        &mut Vec::new(),
        &mut budget,
        &stop,
    );
    assert!(matches!(cut, Err(CheckError::Cancelled)));
    assert_eq!(budget.used(), 0);
}

/// A curve asked of alone, before an edge is written on it: the same tests on the same whole pieces. The
/// half of a nose that comes to a radius of 0.00047 at its tip is no edge, however little of its one piece is
/// asked for; cut off before the tip it is one, and so is the half of a nose whose tip has 0.0075. An arc is
/// held to the resolution alone.
#[test]
fn a_curve_is_told_an_edge_by_the_checks_own_tests() {
    let nose = |tip: f64| {
        let (y, q) = (-0.5 * (4.0 + tip), 0.25 * (4.0 + tip));
        let points = vec![
            [0.0, -4.0, 1.0],
            [4.0, y, 1.0],
            [6.0, -q, 1.0],
            [6.0, 0.0, 1.0],
        ];
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, points, None).unwrap()
    };
    let arc = |r: f64| {
        let points = vec![[r, 0.0, 0.0], [r, r, 0.0], [0.0, r, 0.0]];
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(
            knots,
            points,
            Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
        )
        .unwrap()
    };
    let res = Document::default().resolution();
    let ask = |c: NurbsCurve<3>, [a, b]: [f64; 2], budget: &mut Budget, stop: &Stop| {
        passes_as_an_edge(&Arc::new(c), ext(a, b), res, budget, stop)
    };
    let part = |c: &NurbsCurve<3>| c.trimmed(ext(0.0, 0.3)).unwrap();
    let sharp = nose(-3.9);
    for (c, over, expected) in [
        (sharp.clone(), [0.0, 1.0], false),
        (sharp.reversed(), [-1.0, 0.0], false),
        (sharp.clone(), [0.0, 0.3], false),
        (part(&sharp), [0.0, 0.3], true),
        (nose(-3.6), [0.0, 1.0], true),
        (arc(1.0), [0.0, 1.0], true),
        (arc(1e-4), [0.0, 1.0], true),
        (arc(5e-6), [0.0, 1.0], false),
    ] {
        let mut budget = Budget::unlimited();
        assert_eq!(
            ask(c.clone(), over, &mut budget, &Stop::new()),
            Ok(expected),
            "{c:?}"
        );
        let used = budget.used();
        assert!(used > 0);
        assert_eq!(
            ask(c.clone(), over, &mut Budget::new(used), &Stop::new()),
            Ok(expected)
        );
        let short = ask(c.clone(), over, &mut Budget::new(used - 1), &Stop::new());
        assert!(
            matches!(short, Err(CheckError::Exhausted { .. })),
            "{short:?} {c:?}"
        );
        let stop = Stop::new();
        stop.set();
        assert_eq!(
            ask(c, over, &mut Budget::unlimited(), &stop),
            Err(CheckError::Cancelled)
        );
    }
}

/// Row `PF13658` (#4329): a turn too tight for test 14 on a span its edge runs over in part is found
/// where the edge has it, its very end included, and not where the curve turns past the edge's end.
/// The flat cubic turns back at 0.5 on a radius of 0.00094, a fortieth of the tolerance of its box,
/// and nowhere else. In each mode, cold and out of a scratch that holds the scans of the other
/// stretches of the same curve.
#[test]
fn a_turn_past_the_end_of_an_edge_is_not_the_edge_s() {
    let net = [[0.0, 0.0], [400.0, 0.0], [400.0, 1.0], [0.0, 1.0]];
    let knots = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let space = net.map(|[x, y]| [x, y, 0.0]).to_vec();
    let space = Arc::new(NurbsCurve::new(knots(), space, None).unwrap());
    let flat = Arc::new(NurbsCurve::new(knots(), net.to_vec(), None).unwrap());
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let mut warm = Scratch::new();
        for ([from, to], turns) in [
            ([0.0, 0.4], false),
            ([0.0, 0.6], true),
            ([0.6, 1.0], false),
            ([0.4, 1.0], true),
            ([0.1, 0.4], false),
            ([0.0, 0.5], true),
            ([0.5, 1.0], true),
            ([0.0, 1.0], true),
            ([0.0, 0.4], false),
        ] {
            let what = format!("{from} to {to}, {proofs:?}");
            let over = ext(from, to);
            let turn = (
                Curve::Nurbs(Arc::clone(&space)),
                Curve2::Nurbs(Arc::clone(&flat)),
                over,
            );
            let back = straight(&turn, &turn);
            let (body, edges) = sheet(&[turn, back], &[0, 1]);
            let look = |scratch: &mut Scratch| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut sections = Sections::new(&body);
                let knees = &mut Vec::new();
                let found = run(
                    &body,
                    scratch,
                    &mut sections,
                    proofs,
                    knees,
                    &mut budget,
                    &stop,
                );
                let found = found.unwrap();
                assert!(
                    found.undecided.is_empty() && knees.is_empty(),
                    "{what}: {:?}",
                    found.undecided
                );
                (found.list, budget.used())
            };
            let cold = look(&mut Scratch::new());
            match cold.0[..] {
                [] => assert!(!turns, "{what}: not found"),
                [
                    Finding::CurveShape {
                        edge,
                        test: ShapeTest::Radius,
                        at,
                    },
                ] => assert!(
                    turns && edge == edges[0] && from <= at && at <= to,
                    "{what}: at {at}"
                ),
                _ => panic!("{what}: {:?}", cold.0),
            }
            assert_eq!(cold, look(&mut warm), "{what}: out of the kept scans");
        }
    }
}

/// An edge with a corner that fills one span of its curve, a quadratic that is straight on either side
/// of it, is found in each mode: two legs of 10 and 20 turn by 30 degrees on a radius of `1.4e-4`, a
/// seventh of the tolerance. The curvature jumps at the span's knots, so no place crosses the tolerance.
#[test]
fn a_tight_corner_that_fills_a_span_of_an_edge_is_found() {
    let h = 1.0 / 131_072.0;
    let (x, y) = (5.0 * 3.0_f64.sqrt(), 5.0);
    let (corner, last) = (10.0 + 5.0 * h, 2.0 - 0.5 * h);
    let net = [
        [0.0, 0.0],
        [5.0, 0.0],
        [corner, 0.0],
        [corner + x, y],
        [corner + last * x, last * y],
    ];
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0 + h, 3.0, 3.0, 3.0]).unwrap();
    let space = net.map(|[x, y]| [x, y, 0.0]).to_vec();
    let turn = (
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots(), space, None).unwrap())),
        Curve2::Nurbs(Arc::new(
            NurbsCurve::new(knots(), net.to_vec(), None).unwrap(),
        )),
        ext(0.0, 3.0),
    );
    let back = straight(&turn, &turn);
    let (body, edges) = sheet(&[turn, back], &[0, 1]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let found = run(
            &body,
            &mut Scratch::new(),
            &mut Sections::new(&body),
            proofs,
            &mut Vec::new(),
            &mut budget,
            &stop,
        )
        .unwrap();
        assert!(
            matches!(found.list[..], [Finding::CurveShape { edge, test: ShapeTest::Radius, at }]
                if edge == edges[0] && (1.0..=1.0 + h).contains(&at)),
            "{proofs:?}: {:?}, {:?}",
            found.list,
            found.undecided
        );
    }
}
