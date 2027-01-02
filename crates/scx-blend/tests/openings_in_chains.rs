// Written for solidcorex. Apache-2.0.
//! Many openings along one edge, slots, bores and both at one place, and some of its pieces blended
//! in one call: each opening filled and each end cut short is a blend asked within the one before, and
//! every call comes back on a test thread's stack (scx issue 4736).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, edge_at, sound, vol};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

const ASKS: [(&str, Ask); 2] = [("chamfer", chamfer_ask), ("round", round_ask)];

/// How far apart the openings are.
const STEP: f64 = 14.0;

/// What one opening is made of: slots (half width, depth) and bores (radius), all about one middle.
type Opening = (&'static [(f64, f64)], &'static [f64]);

const SLOT: Opening = (&[(1.0, 1.0)], &[]);
const BORE: Opening = (&[], &[1.3]);
const BOTH: Opening = (&[(1.0, 1.0)], &[1.3]);
/// A slot in two steps, a bore wider than its lower one and narrower than its upper one.
const STEPPED: Opening = (&[(2.0, 0.5), (1.0, 1.5)], &[1.4]);
/// The same in three steps.
const STEPPED_TWICE: Opening = (&[(3.0, 0.4), (2.0, 0.9), (1.0, 1.6)], &[1.4]);

/// `b` with `openings` cut across its top front edge.
fn opened(mut b: Brep, openings: &[Opening]) -> Brep {
    for (i, (slots, bores)) in (1_u32..).zip(openings) {
        let x = STEP * f64::from(i);
        for (half, deep) in *slots {
            let size = [2.0 * half, 32.0, deep + 5.0];
            b = cut(&b, &block([x - half, -1.0, 20.0 - deep], size));
        }
        for r in *bores {
            b = cut(&b, &cylinder([x, 0.0, -5.0], [0.0, 0.0, 1.0], *r, 35.0));
        }
    }
    b
}

fn blended(
    b: &Brep,
    picks: &[u32],
    (ask, size): (Ask, f64),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let middle = |i: &u32| STEP * (f64::from(*i) + 0.5);
    let edges = picks.iter().map(|i| edge_at(b, [middle(i), 0.0, 20.0]));
    let ask = ask(edges.collect(), size);
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|m| m.done.body)
}

/// The pieces of a row of `openings` blended, all and some of them, in both orders. With all picked the
/// blend is the whole edge's with the openings cut after it, and is always built.
fn row(openings: &'static [Opening], modes: &'static [Proofs]) {
    let run = move || {
        let n = u32::try_from(openings.len()).unwrap();
        let plain = block([0.0; 3], [STEP * f64::from(n + 1), 30.0, 20.0]);
        let part = opened(plain.clone(), openings);
        let mut picks: Vec<Vec<u32>> = vec![
            (0..=n).collect(),
            (0..=n).step_by(2).collect(),
            vec![0],
            vec![0, 1],
            vec![1.min(n)],
            vec![0, n],
        ];
        picks.extend(
            picks
                .clone()
                .into_iter()
                .map(|p| p.into_iter().rev().collect()),
        );
        let mut wrong = Vec::new();
        for &(name, ask) in &ASKS {
            for size in [1.6, 2.5] {
                for &proofs in modes {
                    let whole = {
                        let e = edge_at(&plain, [STEP * f64::from(n + 1) * 0.5, 0.0, 20.0]);
                        let (doc, settings) =
                            (Document::default(), Settings::new().with_proofs(proofs));
                        let (mut scratch, stop) = (Scratch::new(), Stop::new());
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let asks = [ask(vec![e], size)];
                        let b =
                            scx_blend::blend_with(&plain, &asks, &BlendOptions::default(), &mut cx);
                        opened(b.unwrap().done.body, openings)
                    };
                    for picks in &picks {
                        let case = format!("{name} {size} {proofs:?} {picks:?}");
                        match blended(&part, picks, (ask, size), proofs) {
                            Ok(b) => {
                                sound(&case, &b);
                                let (left, least, most) = (vol(&b), vol(&whole), vol(&part));
                                let all = picks.len() == n as usize + 1;
                                if left > most
                                    || left < least - 1e-6
                                    || (all && left > least + 1e-6)
                                {
                                    wrong.push(format!("{case}: {left}, not {least} to {most}"));
                                }
                            }
                            // an end beside an opening that folds or is crowded: named, not built
                            Err(InsertError::BesideOpening { .. }) if picks.len() <= n as usize => {
                            }
                            Err(e) => wrong.push(format!("{case}: {e:?}")),
                        }
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    };
    let small = std::thread::Builder::new().stack_size(2 << 20).spawn(run);
    small.unwrap().join().unwrap();
}

const MODES: &[Proofs] = &[Proofs::Prove, Proofs::Sample];

#[test]
fn slots_and_bores_by_turns() {
    row(&[SLOT, BORE, SLOT, BORE], MODES);
}

#[test]
fn bores_wider_than_their_slots_in_a_row() {
    row(&[BOTH, BOTH, BOTH], MODES);
}

#[test]
fn a_bore_through_a_stepped_slot() {
    row(&[STEPPED], MODES);
    row(&[STEPPED_TWICE], MODES);
}

#[test]
fn every_opening_in_one_row() {
    row(
        &[BOTH, STEPPED, BORE, SLOT, STEPPED_TWICE],
        &[Proofs::Sample],
    );
}

#[test]
fn nine_openings_in_one_row() {
    row(
        &[BOTH, BORE, SLOT, BOTH, BORE, SLOT, BOTH, BORE, SLOT],
        &[Proofs::Sample],
    );
}
