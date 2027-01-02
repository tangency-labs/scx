// Written for solidcorex. Apache-2.0.
//! Slots and grooves side by side that open into one bore across an edge, both pieces of it blended.
//! What stood between them was gone in the bore, so nobody could pick its edge; filled again, it parted
//! the two blends and was left standing (scx issue 4736). Such a blend is right or refused by name.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_surface::blend::{Rho, Section};

use crate::sc::b5::{chamfer_ask, g2_ask, round_ask};
use crate::sc::{
    block, cut, cylinder, edge_at, extrude_in, frame, mm, polygon, sound, union, vol, with_cx,
};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const ASKS: [(&str, Ask); 2] = [("chamfer", chamfer_ask), ("round", round_ask)];

fn blended(b: &Brep, ask: BlendAsk, settings: &Settings) -> Result<Brep, InsertError> {
    blended_past(b, ask, settings, EdgeOverflow::default())
}

fn blended_past(
    b: &Brep,
    ask: BlendAsk,
    settings: &Settings,
    edge_overflow: EdgeOverflow,
) -> Result<Brep, InsertError> {
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        edge_overflow,
        ..BlendOptions::default()
    };
    scx_blend::blend_with(b, &[ask], &opts, &mut cx).map(|m| m.done.body)
}

fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// A slot 1 wide and `deep`, its middle at `x`.
fn slot(x: f64, deep: f64) -> Brep {
    block([x - 0.5, -1.0, 20.0 - deep], [1.0, 32.0, deep + 1.0])
}

/// A half-round groove of radius 0.5.
fn groove(x: f64) -> Brep {
    cylinder([x, -1.0, 20.0], [0.0, 1.0, 0.0], 0.5, 32.0)
}

/// A square bar on its corner, that corner 0.7 under the top: a V.
fn vee(x: f64) -> Brep {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let f = frame([x, -1.0, 19.3], [0.0, 1.0, 0.0], [-h, 0.0, h]);
    with_cx(|cx| {
        scx_make::block(&f, [1.4, 1.4, 32.0].map(mm), cx)
            .unwrap()
            .body
    })
}

fn bore(r: f64) -> Brep {
    cylinder([30.0, 0.0, -1.0], [0.0, 0.0, 1.0], r, 25.0)
}

/// Both pieces of the edge blended, in both modes and both orders: built as the whole edge blended first
/// and `tools` cut after it where `builds`, else refused by name.
fn held(name: &str, tools: &[Brep], ask: (&str, Ask), size: f64, builds: bool) {
    held_on(&plain(), name, tools, ask, size, builds);
}

/// [`held`] on the part `plain`.
fn held_on(
    plain: &Brep,
    name: &str,
    tools: &[Brep],
    (kind, ask): (&str, Ask),
    size: f64,
    builds: bool,
) {
    let opened = |b: Brep| tools.iter().fold(b, |b, t| cut(&b, t));
    let part = opened(plain.clone());
    let whole = ask(vec![edge_at(plain, [30.0, 0.0, 20.0])], size);
    let want = vol(&opened(blended(plain, whole, &Settings::new()).unwrap()));
    for proofs in MODES {
        for picks in [[10.0, 50.0], [50.0, 10.0]] {
            let case = format!("{name}, {kind} {size} {proofs:?} {picks:?}");
            let edges = picks.map(|x| edge_at(&part, [x, 0.0, 20.0])).to_vec();
            let settings = Settings::new().with_proofs(proofs);
            match blended(&part, ask(edges, size), &settings) {
                Ok(made) => {
                    sound(&case, &made);
                    let off = vol(&made) - want;
                    assert!(builds && off.abs() < 1e-6, "{case}: {off}");
                }
                Err(InsertError::PastPartedEdge { .. }) => assert!(!builds, "{case}"),
                Err(e) => panic!("{case}: {e:?}"),
            }
        }
    }
}

/// Slots 1 deep, 2 from one to the next, in a bore wider than all of them.
#[test]
fn slots_side_by_side() {
    for n in 1..=5_u32 {
        let r = f64::from(n) + 0.3;
        let at = |i: u32| 30.0 + 2.0 * f64::from(i) - f64::from(n - 1);
        let mut tools: Vec<Brep> = (0..n).map(|i| slot(at(i), 1.0)).collect();
        tools.push(bore(r));
        for ask in ASKS {
            held(&format!("{n} slots"), &tools, ask, r + 1.0, n == 1);
        }
    }
}

/// Openings of other shapes: a blend that ends on the bore's wall is built, and of those that pass beside
/// it, one is refused unless it runs on between the two.
#[test]
fn slots_and_grooves_side_by_side() {
    let b = || bore(2.3);
    let rows: [(&str, [Brep; 3], [bool; 2]); 5] = [
        (
            "two depths",
            [slot(29.0, 0.6), slot(31.0, 2.0), b()],
            [false; 2],
        ),
        ("two grooves", [groove(29.0), groove(31.0), b()], [false; 2]),
        (
            "slot and groove",
            [slot(29.0, 1.0), groove(31.0), b()],
            [false; 2],
        ),
        ("slot and V", [slot(29.0, 1.0), vee(31.0), b()], [false; 2]),
        ("two Vs", [vee(29.0), vee(31.0), b()], [true, false]),
    ];
    for (name, tools, builds) in rows {
        for (ask, builds) in ASKS.into_iter().zip(builds) {
            held(name, &tools, ask, 1.5, true);
            held(name, &tools, ask, 3.3, builds);
        }
    }
}

#[test]
fn one_groove_or_v_in_a_bore() {
    for (name, tool) in [("groove", groove(30.0)), ("V", vee(30.0))] {
        for ask in ASKS {
            held(name, &[tool.clone(), bore(2.3)], ask, 3.3, true);
        }
    }
}

/// Rounds of other sections between the same openings: one runs on, two are refused.
#[test]
fn grooves_under_other_sections() {
    fn conic(edges: Vec<EdgeId>, r: f64, rho: f64) -> BlendAsk {
        BlendAsk {
            section: Section::Conic(Rho::new(rho).unwrap()),
            ..round_ask(edges, r)
        }
    }
    let asks: [(&str, Ask); 3] = [
        ("conic 0.3", |e, r| conic(e, r, 0.3)),
        ("conic 0.7", |e, r| conic(e, r, 0.7)),
        ("smooth", g2_ask),
    ];
    for ask in asks {
        held("one groove", &[groove(30.0), bore(2.3)], ask, 3.3, true);
        let two = [groove(29.0), groove(31.0), bore(2.3)];
        held("two grooves", &two, ask, 3.3, false);
    }
}

/// A front that leans 30 degrees in or out under the edge, and one slot or two. Where it leans out the round
/// reaches 1.44 into the top, less than the bore's 2.3, and ends on the bore's wall.
#[test]
fn slots_under_a_leaning_front() {
    let along = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for foot in [11.547, -11.547] {
        let side = polygon(&[[foot, 0.0], [30.0, 0.0], [30.0, 20.0], [0.0, 20.0]]);
        let plain = extrude_in(&along, side, Vec::new(), 0.0, 60.0);
        for ask in ASKS {
            let one = [slot(30.0, 1.0), bore(2.3)];
            held_on(&plain, &format!("{foot}, one"), &one, ask, 2.5, true);
            let two = [slot(29.0, 1.0), slot(31.0, 1.0), bore(2.3)];
            held_on(
                &plain,
                &format!("{foot}, two"),
                &two,
                ask,
                2.5,
                foot < 0.0 && ask.0 == "round",
            );
        }
    }
}

/// Two grooves end 2.245 behind the edge where they come out into the bore, so a round or chamfer a little
/// wider than the bore leaves a sliver between them: at 2.38 it is 0.0038 deep, at 2.395 0.0047, and less than
/// 0.15 wide. However thin, it is refused; beside one groove nothing stands, and the blend is built.
#[test]
fn a_sliver_between_two_grooves_is_refused() {
    let two = [groove(29.0), groove(31.0), bore(2.3)];
    for size in [2.31, 2.35, 2.38, 2.395, 2.41] {
        for ask in ASKS {
            held("two grooves", &two, ask, size, false);
        }
    }
    for ask in ASKS {
        held("one groove", &[groove(30.0), bore(2.3)], ask, 2.38, true);
    }
    let part = two.iter().fold(plain(), |b, t| cut(&b, t));
    let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
    for proofs in MODES {
        for (kind, ask) in ASKS {
            let edges = [10.0, 50.0]
                .map(|x| edge_at(&nets, [x, 0.0, 20.0]))
                .to_vec();
            let got = blended(
                &nets,
                ask(edges, 2.38),
                &Settings::new().with_proofs(proofs),
            );
            assert!(
                matches!(got, Err(InsertError::PastPartedEdge { .. })),
                "{kind} {proofs:?} on nets: {got:?}"
            );
        }
    }
}

/// A blend wider than one of the edge's faces leaves more all along the edge than one of its size does. That
/// is no sign of what stands between two grooves: with the bore alone it is built, with the grooves refused,
/// also where the face is only 0.01 too narrow.
#[test]
fn a_blend_wider_than_a_face_is_told_from_a_sliver() {
    let ridge = |w: f64| {
        let back = block([0.0, w, 19.0], [60.0, 30.0 - w, 11.0]);
        union(&plain(), &back)
    };
    let thin = block([0.0, 0.0, 17.0], [60.0, 30.0, 3.0]);
    for (name, plain) in [("3", ridge(3.0)), ("3.29", ridge(3.29)), ("thin", thin)] {
        let whole = edge_at(&plain, [30.0, 0.0, 20.0]);
        for (tools, builds) in [
            (vec![bore(2.3)], true),
            (vec![groove(29.0), groove(31.0), bore(2.3)], false),
        ] {
            let opened = |b: &Brep| tools.iter().fold(b.clone(), |b, t| cut(&b, t));
            let part = opened(&plain);
            for law in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                for (kind, ask) in ASKS {
                    let first = blended_past(&plain, ask(vec![whole], 3.3), &Settings::new(), law);
                    let want = vol(&opened(&first.unwrap()));
                    for (proofs, picks) in [
                        (Proofs::Prove, [10.0, 50.0]),
                        (Proofs::Prove, [50.0, 10.0]),
                        (Proofs::Sample, [10.0, 50.0]),
                    ] {
                        let case = format!("{name}, {law:?}, {kind} {proofs:?} {picks:?}");
                        let edges = picks.map(|x| edge_at(&part, [x, 0.0, 20.0])).to_vec();
                        let settings = Settings::new().with_proofs(proofs);
                        match blended_past(&part, ask(edges, 3.3), &settings, law) {
                            Ok(made) => {
                                sound(&case, &made);
                                let off = vol(&made) - want;
                                assert!(builds && off.abs() < 1e-6, "{case}: {off}");
                            }
                            Err(InsertError::PastPartedEdge { .. }) => assert!(!builds, "{case}"),
                            Err(e) => panic!("{case}: {e:?}"),
                        }
                    }
                }
            }
        }
    }
}
