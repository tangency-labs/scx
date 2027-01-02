// Written for solidcorex. Apache-2.0.
//! Two picked pieces of an edge that end on walls of their own, with nothing of the edge between them: two
//! bores into one slot, bores that meet, a bore beside a slot (scx issue 4789). Each blend stopped at its own
//! bore, and what stands lower down between the two kept its edge, without a word. Such a blend is the whole
//! edge's with the openings cut after it, or refused by name.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, extrude_in, frame, mm, polygon, sound, vol, with_cx};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const ASKS: [(&str, Ask); 2] = [("chamfer", chamfer_ask), ("round", round_ask)];

fn blended(
    b: &Brep,
    ask: BlendAsk,
    settings: &Settings,
    stop: &Stop,
) -> Result<Blended, InsertError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    scx_blend::blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
}

fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// Every piece of the edge y = 0, z = 20, in the order of x.
fn pieces(b: &Brep) -> Vec<EdgeId> {
    let mut on: Vec<(f64, EdgeId)> = b
        .edges()
        .filter_map(|e| {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let p = curve.point(interval.mid());
            (p.y.abs() < 1e-7 && (p.z - 20.0).abs() < 1e-7).then_some((p.x, e.id()))
        })
        .collect();
    on.sort_by(|a, b| a.0.total_cmp(&b.0));
    on.into_iter().map(|x| x.1).collect()
}

fn slot(x0: f64, x1: f64, deep: f64) -> Brep {
    block([x0, -11.0, 20.0 - deep], [x1 - x0, 52.0, deep + 20.0])
}

/// A bore along z, its seam turned by `turn`.
fn bore([x, y]: [f64; 2], r: f64, turn: f64) -> Brep {
    let f = frame(
        [x, y, -5.0],
        [0.0, 0.0, 1.0],
        [fmath::cos(turn), fmath::sin(turn), 0.0],
    );
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(50.0), cx).unwrap().body)
}

fn hole(x: f64, r: f64) -> Brep {
    bore([x, 0.0], r, 0.0)
}

fn groove(x: f64, r: f64) -> Brep {
    cylinder([x, -11.0, 20.0], [0.0, 1.0, 0.0], r, 52.0)
}

/// The slot of 8 by 1 with a bore of 1.5 at either wall.
fn two_in_one() -> Vec<Brep> {
    vec![slot(26.0, 34.0, 1.0), hole(26.0, 1.5), hole(34.0, 1.5)]
}

/// What a blend of all the pieces comes to.
#[derive(Clone, Copy, PartialEq)]
enum Comes {
    /// The whole edge blended first and the openings cut after it.
    Right,
    /// [`InsertError::PastPartedEdge`].
    Parted,
    /// A refusal, whichever.
    Refused,
}

/// All pieces of the edge of `plain` less `tools` blended, in both modes and both orders; on the spline copy
/// where `nets`.
fn held(
    name: &str,
    (plain, tools, nets): (&Brep, &[Brep], bool),
    (kind, ask): (&str, Ask),
    size: f64,
    comes: Comes,
) {
    let opened = |b: &Brep| tools.iter().fold(b.clone(), |b, t| cut(&b, t));
    let (on, settings) = (Stop::new(), Settings::new());
    let whole = blended(plain, ask(pieces(plain), size), &settings, &on).unwrap();
    let want = vol(&opened(&whole.done.body));
    let mut part = opened(plain);
    if nets {
        part = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
    }
    for proofs in MODES {
        for turned in [false, true] {
            let case = format!("{name}, nets {nets}, {kind} {size} {proofs:?} turned {turned}");
            let mut edges = pieces(&part);
            if turned {
                edges.reverse();
            }
            let settings = Settings::new().with_proofs(proofs);
            match blended(&part, ask(edges, size), &settings, &on) {
                Ok(made) => {
                    sound(&case, &made.done.body);
                    let off = vol(&made.done.body) - want;
                    assert!(comes == Comes::Right && off.abs() < 1e-6, "{case}: {off}");
                }
                Err(InsertError::PastPartedEdge { .. }) => assert!(comes != Comes::Right, "{case}"),
                Err(e) => assert!(
                    comes == Comes::Refused && e.kind() != ErrorKind::Defect,
                    "{case}: {e:?}"
                ),
            }
        }
    }
}

/// [`held`] for the chamfer and the round at each of `sizes`, on the block.
fn both(name: &str, tools: &[Brep], nets: bool, sizes: &[f64], comes: Comes) {
    for &size in sizes {
        for ask in ASKS {
            held(name, (&plain(), tools, nets), ask, size, comes);
        }
    }
}

/// The issue's part, at sizes under the bores' radius and over it.
#[test]
fn two_bores_into_one_slot() {
    both(
        "two in one",
        &two_in_one(),
        false,
        &[0.8, 1.3, 2.5, 4.0],
        Comes::Right,
    );
}

#[test]
fn two_bores_into_one_slot_on_nets() {
    both("two in one", &two_in_one(), true, &[1.3, 2.5], Comes::Right);
}

/// The bores' seams and axes elsewhere, and bores of two sizes.
#[test]
fn where_the_bores_and_their_seams_lie_changes_nothing() {
    let wide = || slot(26.0, 34.0, 1.0);
    for turn in [0.6131, 1.226, 1.9, core::f64::consts::PI] {
        let tools = [
            wide(),
            bore([26.0, 0.0], 1.5, turn),
            bore([34.0, 0.0], 1.5, -turn),
        ];
        both(
            &format!("seams {turn}"),
            &tools,
            false,
            &[2.5],
            Comes::Right,
        );
    }
    for y in [0.7, -0.5] {
        let tools = [wide(), bore([26.0, y], 1.5, 0.0), bore([34.0, y], 1.5, 0.0)];
        both(
            &format!("axes at y {y}"),
            &tools,
            false,
            &[2.5],
            Comes::Right,
        );
    }
    let tools = [wide(), hole(26.0, 1.5), hole(34.0, 2.2)];
    both("unequal", &tools, false, &[2.5], Comes::Right);
}

/// A slot deeper than the blend, whose two bores leave nothing under it: right before too.
#[test]
fn two_bores_into_a_deep_slot() {
    let tools = [slot(26.0, 34.0, 6.0), hole(26.0, 1.5), hole(34.0, 1.5)];
    both("deep", &tools, false, &[0.8, 2.5], Comes::Right);
}

#[test]
fn bores_that_meet() {
    both(
        "two that meet",
        &[hole(28.7, 1.3), hole(31.3, 1.3)],
        false,
        &[1.3, 2.5],
        Comes::Right,
    );
    let three = [hole(27.6, 1.3), hole(30.0, 1.3), hole(32.4, 1.3)];
    both("three that meet", &three, false, &[1.3, 2.5], Comes::Right);
}

/// A bore with a slot beside it, on either side, and more openings in a row.
#[test]
fn a_bore_beside_a_slot_and_openings_in_a_row() {
    let after = [hole(30.0, 2.3), slot(30.5, 32.5, 1.0)];
    both("slot after", &after, false, &[1.5, 3.3], Comes::Right);
    let before = [hole(30.0, 2.3), slot(27.5, 29.5, 1.0)];
    both("slot before", &before, false, &[1.5, 3.3], Comes::Right);
    let mut three = two_in_one();
    three.push(hole(30.0, 1.0));
    both("three in one", &three, false, &[2.5], Comes::Right);
    let row = [
        slot(24.0, 36.0, 1.0),
        hole(24.0, 1.5),
        slot(28.0, 32.0, 2.0),
        hole(30.0, 2.5),
        hole(36.0, 1.5),
    ];
    both(
        "bore slot bore slot bore",
        &row,
        false,
        &[2.5],
        Comes::Right,
    );
}

/// A front that leans under the edge, and a round top that meets the front in a straight edge; there the
/// spline copy's openings are not filled, and the round its own ends get is right at 1.3.
#[test]
fn other_faces_beside_the_edge() {
    let along = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let side = polygon(&[[11.547, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]]);
    let leaning = extrude_in(&along, side, Vec::new(), 0.0, 60.0);
    let outside = cut(
        &block([-1.0, -1.0, 0.0], [62.0, 40.0, 40.0]),
        &cylinder([-2.0, 15.0, 0.0], [1.0, 0.0, 0.0], 25.0, 64.0),
    );
    let top = cut(&block([0.0; 3], [60.0, 30.0, 30.0]), &outside);
    let tools = two_in_one();
    for ask in ASKS {
        for size in [1.3, 2.5] {
            held(
                "leaning",
                (&leaning, &tools, false),
                ask,
                size,
                Comes::Right,
            );
            held("round top", (&top, &tools, false), ask, size, Comes::Right);
        }
    }
    held(
        "round top",
        (&top, &tools, true),
        ASKS[1],
        1.3,
        Comes::Right,
    );
    held(
        "round top",
        (&top, &tools, true),
        ASKS[1],
        2.5,
        Comes::Parted,
    );
}

/// A mouth with a bevel, whose faces are not all behind one another, and a post left in one of the bores:
/// wrong without a word before.
#[test]
fn what_is_not_filled_is_refused_by_name() {
    let f = frame([0.0, 41.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let pts = [
        [26.0, 19.0],
        [34.0, 19.0],
        [34.0, 19.6],
        [35.0, 20.6],
        [25.0, 20.6],
        [26.0, 19.6],
    ];
    let mouth = extrude_in(&f, polygon(&pts), Vec::new(), 0.0, 52.0);
    let bevelled = [mouth, hole(26.0, 1.5), hole(34.0, 1.5)];
    both("bevelled", &bevelled, false, &[1.3, 2.5], Comes::Parted);
    let round = cut(&hole(26.0, 1.5), &hole(26.3, 0.4));
    let post = [slot(26.0, 34.0, 1.0), round, hole(34.0, 1.5)];
    both("post", &post, false, &[1.3, 2.5], Comes::Refused);
}

/// Grooves side by side in one bore, on the spline copy: the round left what stands between them.
#[test]
fn grooves_into_one_spline_bore_are_read_too() {
    let two = [groove(29.0, 0.5), groove(31.0, 0.5), hole(30.0, 2.3)];
    both("two grooves", &two, true, &[1.5], Comes::Right);
    held(
        "two grooves",
        (&plain(), &two, true),
        ASKS[1],
        3.3,
        Comes::Parted,
    );
    let one = [groove(30.0, 0.5), hole(30.0, 2.3)];
    both("one groove", &one, true, &[3.3], Comes::Right);
}

/// The blend builds on the work it reports, and on a hundredth less it is out of budget and nothing else; a
/// stop set before it is a stop. A blend over two filled openings, one route within another, reports
/// somewhat more than the least grant it builds on.
#[test]
fn the_pairs_are_paid_from_the_one_balance() {
    let b = two_in_one().iter().fold(plain(), |b, t| cut(&b, t));
    for (_, ask) in ASKS {
        for proofs in MODES {
            let under = |limit, stop: &Stop| {
                let s = Settings::new().with_proofs(proofs).with_budget(limit);
                blended(&b, ask(pieces(&b), 2.5), &s, stop)
            };
            let on = Stop::new();
            let work = under(u64::MAX, &on).unwrap().done.report.work;
            under(work, &on).unwrap_or_else(|e| panic!("{proofs:?} at {work}: {e:?}"));
            for limit in [work - work / 100, work / 2, work / 10, 10] {
                match under(limit, &on) {
                    Err(e) if e.kind() == ErrorKind::Exhausted => {}
                    Err(e) => panic!("{proofs:?} at {limit} of {work}: {e:?}"),
                    Ok(_) => panic!("{proofs:?}: built on {limit} of {work}"),
                }
            }
            let stopped = Stop::new();
            stopped.set();
            let got = under(u64::MAX, &stopped).map(drop);
            assert!(
                matches!(&got, Err(e) if e.kind() == ErrorKind::Cancelled),
                "{got:?}"
            );
        }
    }
}
