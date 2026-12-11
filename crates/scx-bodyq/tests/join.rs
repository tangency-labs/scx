// Written for solidcorex. Apache-2.0.
//! `join` (PF2663): the tangent, smooth and crease answers a display needs of an edge,
//! refuting G1 at the stations before any proof. On closed forms (a box, a stadium, a
//! cylinder, and their NURBS twins) and on every edge of a held SolidCraft body, against the
//! same answers read from `continuity`.
//!
//! `data/hell_chamfer_body8.scxr` is SolidCraft's `hell_with_a_chamfer` model (its
//! hell-chamfer repro, PF2648) held after Sweep1: the scx record of the body, with
//! SolidCraft's 8-byte held-body header stripped.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::along_common;
use crate::common::nurbs_twin;

use along_common::{between, deg, doc, seams, stadium};
use scx_bodyq::{
    BodyqError, BodyqRefusal, Continuity, ContinuityTolerances, Join, JoinTolerances, Limit, Order,
    continuity, join,
};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cylinder};

/// SolidCraft's least crease angle (`smooth_edges::CREASE`).
const CREASE: f64 = 1e-9;

fn tol(gap: Length, curvature: f64) -> JoinTolerances {
    JoinTolerances {
        gap,
        angle: deg(0.5),
        curvature,
    }
}

/// `continuity` at the same tolerances, its rates unbounded (SolidCraft's call).
fn wide(t: &JoinTolerances) -> ContinuityTolerances {
    ContinuityTolerances {
        gap: t.gap,
        angle: t.angle,
        curvature: t.curvature,
        curvature_rate: f64::MAX,
        curvature_accel: f64::MAX,
    }
}

fn small() -> JoinTolerances {
    tol(Length::from_mm(1e-6), 1e-6)
}

fn run(body: &Brep, e: EdgeId, t: &JoinTolerances) -> Join {
    join(body, e, t, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The flags SolidCraft's `smooth_edges::join` reads from `continuity`: smooth, crease,
/// tangent.
fn from_continuity(c: &Continuity) -> (bool, bool, bool) {
    let crease = matches!(
        c.limit,
        Some(Limit::Refuted {
            order: Order::G1,
            ..
        })
    ) || c.measured[1].bracket.lo > CREASE;
    (
        c.proved >= Some(Order::G2),
        crease,
        c.proved >= Some(Order::G1),
    )
}

fn flags(j: &Join) -> (bool, bool, bool) {
    (j.smooth(), j.crease(CREASE), j.tangent())
}

#[test]
fn box_edges_are_creases_without_a_proof() {
    let m = block(
        &Frame::WORLD,
        [
            Length::from_mm(10.0),
            Length::from_mm(6.0),
            Length::from_mm(4.0),
        ],
        &doc(),
    )
    .unwrap();
    for e in m.body.edges() {
        let mut b = Budget::unlimited();
        let j = join(&m.body, e.id(), &small(), &mut b, &Stop::new()).unwrap();
        let Join::Crease { angle, .. } = j else {
            panic!("{j:?}")
        };
        assert!(angle.lo <= core::f64::consts::FRAC_PI_2 + 1e-12);
        assert!(angle.hi >= core::f64::consts::FRAC_PI_2 - 1e-12);
        // only the nine stations' angles were read
        assert_eq!(b.used(), 9);
        assert_eq!(flags(&j), (false, true, false));
    }
}

#[test]
fn a_stadium_s_tangent_arcs_are_tangent_not_smooth_and_so_are_their_twins() {
    let (body, f) = stadium();
    let twin = nurbs_twin(&body);
    let walls = &f.walls[0];
    for b in [&body, &twin] {
        let mut seen = 0;
        for (i, &w) in walls.iter().enumerate() {
            for e in between(b, w, walls[(i + 1) % walls.len()]) {
                let j = run(b, e, &small());
                let Join::Read { proved, limit, .. } = j else {
                    panic!("{j:?}")
                };
                assert_eq!(proved, Some(Order::G1));
                assert!(matches!(
                    limit,
                    Some(Limit::Refuted {
                        order: Order::G2,
                        ..
                    })
                ));
                assert_eq!(flags(&j), (false, false, true));
                seen += 1;
            }
        }
        assert_eq!(seen, 4);
    }
}

#[test]
fn a_cylinder_s_seam_is_smooth_and_its_caps_are_creases() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(3.0),
        Length::from_mm(7.0),
        &doc(),
    )
    .unwrap();
    for e in seams(&m.body) {
        let j = run(&m.body, e, &small());
        assert!(matches!(
            j,
            Join::Read {
                proved: Some(Order::G2),
                limit: None,
                ..
            }
        ));
        assert_eq!(flags(&j), (true, false, true));
    }
    for cap in [m.faces.bottom, m.faces.top] {
        for e in between(&m.body, m.faces.wall, cap) {
            assert!(matches!(run(&m.body, e, &small()), Join::Crease { .. }));
        }
    }
}

#[test]
fn bad_tolerances_and_short_budgets_are_refused() {
    let m = block(&Frame::WORLD, [Length::from_mm(1.0); 3], &doc()).unwrap();
    let e = m.body.edges().next().unwrap().id();
    for t in [
        tol(Length::from_mm(1e-6), -1.0),
        tol(Length::from_mm(1e-6), f64::NAN),
        JoinTolerances {
            angle: 4.0,
            ..small()
        },
    ] {
        assert!(matches!(
            join(&m.body, e, &t, &mut Budget::unlimited(), &Stop::new()),
            Err(BodyqError::Refused(BodyqRefusal::Tolerance))
        ));
    }
    assert!(matches!(
        join(&m.body, e, &small(), &mut Budget::new(8), &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
}

#[test]
fn a_held_solidcraft_body_s_flags_are_continuity_s_at_less_cost() {
    let body = scx_record::decode(
        include_bytes!("data/hell_chamfer_body8.scxr"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    // SolidCraft's tolerances: the body's zone, half a degree, and that angle over a length
    let t = tol(body.resolution().zone(), deg(0.5) / 10.0);
    let stop = Stop::new();
    let (mut spent_join, mut spent_cont, mut creases, mut refuted) = (0, 0, 0, 0);
    // each edge whose crease answer `join` gives differently from `continuity`'s: its index,
    // `join`'s answer, and the station witness `join` read (parameter, angle lo and hi)
    let mut differs: Vec<(usize, bool, (f64, f64, f64))> = Vec::new();
    for (i, e) in body.edges().enumerate() {
        let mut bj = Budget::unlimited();
        let j = join(&body, e.id(), &t, &mut bj, &stop);
        let mut bc = Budget::unlimited();
        let c = continuity(&body, e.id(), &wide(&t), &mut bc, &stop);
        // a collapsed edge (no curve) is refused alike
        let (j, c) = match (j, c) {
            (Ok(j), Ok(c)) => (j, c),
            (j, c) => {
                assert_eq!(j.err(), c.err(), "e{i}");
                continue;
            }
        };
        spent_join += bj.used();
        spent_cont += bc.used();
        let (smooth, crease, tangent) = from_continuity(&c);
        assert_eq!(
            (j.smooth(), j.tangent()),
            (smooth, tangent),
            "e{i}: {j:?} {c:?}"
        );
        if j.crease(CREASE) != crease {
            let w = match j {
                Join::Crease { at, angle }
                | Join::Read {
                    angle: scx_bodyq::Measured { at, bracket: angle },
                    ..
                } => (at, angle.lo, angle.hi),
            };
            differs.push((i, j.crease(CREASE), w));
        }
        if let Join::Crease { .. } = j {
            refuted += 1;
            // a station witness is a certified refutation: continuity proves no G1 either
            assert!(c.proved < Some(Order::G1), "e{i}: {c:?}");
        }
        creases += usize::from(j.crease(CREASE));
    }
    eprintln!(
        "join {spent_join} vs continuity {spent_cont} units; {refuted} refuted at a station, \
         {creases} creases; differs: {differs:?}"
    );
    // a crease join reads that continuity misses has a certified witness; none is lost
    assert!(differs.iter().all(|d| d.1), "{differs:?}");
    assert!(differs.is_empty(), "{differs:?}");
    assert!(refuted > 0);
    // 3114 vs 8648 units: continuity's G0-G2 proofs read the body's equal-weight rational
    // edge curves as their polynomial twins (PF2897; 30020 units before), join's are mostly
    // station reads
    assert!(spent_join * 2 < spent_cont, "{spent_join} vs {spent_cont}");
}
