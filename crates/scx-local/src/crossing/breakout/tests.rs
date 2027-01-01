// Written for solidcorex. Apache-2.0.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_curve::Curve;
use scx_num::error::ErrorKind;
use scx_num::fmath::{cos, sin};
use scx_num::units::Length;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::super::paid;
use super::*;

const NEVER: usize = usize::MAX;

/// A cone about z, radius 28 at z 0 and 12 at z 26, with `n` round holes of radius 1 that come out
/// half way up its wall, and a square hole about its axis. On the foot are `n` pairs of loops whose walls share an
/// edge, the rim with each round hole; the square hole's walls share none with either.
fn cone(n: u32) -> Brep {
    let mm = Length::from_mm;
    let doc = Document::default();
    let mut own = PlainCx::new();
    let cx = &mut own.cx(&doc);
    let at = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let mut body = scx_make::cone(&at(0.0, 0.0, 0.0), [mm(28.0), mm(12.0)], mm(26.0), cx)
        .unwrap()
        .body;
    let mut tools = vec![
        scx_make::block(&at(-2.0, -2.0, -5.0), [mm(4.0), mm(4.0), mm(40.0)], cx)
            .unwrap()
            .body,
    ];
    for i in 0..n {
        let turn = 0.1 + core::f64::consts::TAU * f64::from(i) / f64::from(n);
        let hole = at(21.0 * cos(turn), 21.0 * sin(turn), -5.0);
        tools.push(
            scx_make::cylinder(&hole, mm(1.0), mm(40.0), cx)
                .unwrap()
                .body,
        );
    }
    for tool in &tools {
        body = boolean(&body, tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    body
}

fn foot(b: &Brep) -> FaceId {
    let flat = |f: &Face<'_>| f.uses().all(|u| u.start().point().z.abs() < 1e-9);
    b.faces().find(flat).unwrap().id()
}

/// The loop of the square hole on the foot.
fn square(b: &Brep) -> usize {
    let mut all = b.face(foot(b)).unwrap().loops();
    all.position(|l| l.uses().len() == 4).unwrap()
}

/// `b` with one side of the square hole on the foot drawn as a spline of `spans` straight spans.
fn long(b: &Brep, spans: u32) -> Brep {
    let side = b.face(foot(b)).unwrap().loops().nth(square(b)).unwrap();
    let e = side.uses().next().unwrap().edge();
    let (from, to) = (e.start().point(), e.end().point());
    let EdgeShape::Curve { interval, .. } = *e.shape() else {
        unreachable!()
    };
    let part = |k: u32| f64::from(k) / f64::from(spans);
    let mut knots = vec![interval.min()];
    knots.extend((0..=spans).map(|k| interval.evaluate(part(k))));
    knots.push(interval.max());
    let points = (0..=spans).map(|k| (from + (to - from) * part(k)).to_array());
    let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.collect(), None);
    let mut d = b.clone().into_draft();
    d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(line.unwrap())),
        interval,
    };
    d.finish(&Document::default()).unwrap().0
}

/// The whole step on the foot of `b`: its answer, the payments and units told, with the stop set after
/// `after` payments and a grant of `limit`.
fn step(b: &Brep, after: usize, limit: u64) -> (Result<bool, LocalError>, [u64; 2]) {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut own = PlainCx::with_budget(limit);
    paid::with(&stop, after, || {
        let cx = &mut own.cx_stopping(&doc, &stop);
        broken_out(b, &BTreeSet::from([foot(b)]), cx).map(|made| made.is_some())
    })
}

/// `run` ends where the stop is set, at any payment, and at a grant one unit short of `told`.
fn pays(told: [u64; 2], run: impl Fn(usize, u64) -> (Result<(), LocalError>, [u64; 2])) {
    let payments = usize::try_from(told[0]).unwrap();
    for after in (0..payments).step_by(payments / 60 + 1) {
        let (made, spent) = run(after, u64::MAX);
        assert!(matches!(made, Err(LocalError::Stopped)), "{after}");
        assert_eq!(spent[0], u64::try_from(after).unwrap() + 1);
    }
    assert!(run(NEVER, told[1]).0.is_ok());
    for short in [0, told[1] / 3, told[1] - 1] {
        let (made, spent) = run(NEVER, short);
        assert_eq!(made.unwrap_err().kind(), ErrorKind::Exhausted, "{short}");
        // no more than one block of a spline is asked for at once
        assert!(spent[1] > short && spent[1] <= short + 64, "{spent:?}");
    }
}

/// Holes that stay inside the rim: no breakout is found, and the look is paid for by the uses and the
/// pairs. A long spline on a loop that is in no pair is not read.
#[test]
fn a_look_that_finds_no_breakout_is_paid_for() {
    let mut paid_for = Vec::new();
    for n in [2, 8] {
        let b = cone(n);
        let (made, told) = step(&b, NEVER, u64::MAX);
        assert!(!made.unwrap());
        pays(told, |after, limit| {
            let (made, spent) = step(&b, after, limit);
            (made.map(|_| ()), spent)
        });
        for spans in [1024, 4096, 65_536] {
            let (made, with) = step(&long(&b, spans), NEVER, u64::MAX);
            assert!(!made.unwrap());
            assert_eq!(with, told, "{n} holes, {spans} spans");
        }
        paid_for.push(told[1]);
    }
    assert!(paid_for[1] < 5 * paid_for[0], "{paid_for:?}");
}

/// The pairs: a unit for each looked at, before it is kept.
#[test]
fn the_pairs_of_loops_are_paid_for_as_they_are_found() {
    let b = cone(8);
    let run = |after: usize, limit: u64| {
        let (stop, mut budget) = (Stop::new(), Budget::new(limit));
        paid::with(&stop, after, || {
            pairs(&b, foot(&b), &mut budget, &stop).map(|p| p.len())
        })
    };
    let (found, told) = run(NEVER, u64::MAX);
    assert_eq!(found.unwrap(), 8);
    pays(told, |after, limit| {
        let (made, spent) = run(after, limit);
        (made.map(|_| ()), spent)
    });
}

/// A loop with a long spline that is read is paid for by the spline's length, in blocks, and once
/// while the face stays as it is.
#[test]
fn a_loop_with_a_long_spline_is_paid_for_as_it_is_read() {
    let mut paid_for = Vec::new();
    for spans in [1024, 4096, 65_536] {
        let b = long(&cone(1), spans);
        let (f, k) = (foot(&b), square(&b));
        let face = b.face(f).unwrap();
        let Surface::Plane(plane) = face.surface() else {
            unreachable!()
        };
        let run = |after: usize, limit: u64| {
            let (stop, mut budget) = (Stop::new(), Budget::new(limit));
            paid::with(&stop, after, || {
                let mut read = Read::new();
                for _ in 0..2 {
                    read_loop(&mut read, face, k, plane.frame(), &mut budget, &stop)?;
                }
                let uses = read[&k].as_ref().unwrap();
                let pieces: usize = uses.iter().map(|(_, p)| p.len()).sum();
                assert_eq!(pieces, usize::try_from(spans).unwrap() + 3);
                Ok(())
            })
        };
        let (made, told) = run(NEVER, u64::MAX);
        made.unwrap();
        pays(told, run);
        paid_for.push(told[1]);
    }
    assert!(paid_for[1] > 3 * paid_for[0] && paid_for[1] < 5 * paid_for[0]);
    assert!(paid_for[2] > 15 * paid_for[1] && paid_for[2] < 17 * paid_for[1]);
}
