// Written for solidcorex. Apache-2.0.
//! A slot across an edge parts it in two, and a bore down through the slot, wider than it, ends both
//! pieces on its own wall. A blend of both pieces fills the bore; the slot's walls and floor bounded
//! that fill to nothing, the part came back as it was, and the blend asked itself the same again
//! until the stack ran out (scx issue 4736).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, edge_at, sound, vol};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const ASKS: [(&str, Ask); 2] = [("chamfer", chamfer_ask), ("round", round_ask)];

/// What a test thread has: a blend that asks itself the same again overflows it at once.
const STACK: usize = 2 << 20;

/// A block 60 x 30 x 20, a slot 2 wide and 1 deep across its top at x = 30, and a bore of radius
/// `bore` down the block's front face there.
fn part(bore: f64) -> Brep {
    let slotted = cut(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &block([29.0, -1.0, 19.0], [2.0, 32.0, 2.0]),
    );
    cut(
        &slotted,
        &cylinder([30.0, 0.0, -1.0], [0.0, 0.0, 1.0], bore, 25.0),
    )
}

fn blended(
    b: &Brep,
    picks: [f64; 2],
    ask: Ask,
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges = picks.map(|x| edge_at(b, [x, 0.0, 20.0])).to_vec();
    scx_blend::blend_with(
        b,
        &[ask(edges, size)],
        &BlendOptions::default(),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// What the blend takes of the part: over the depth y behind the front, the blend is `down(y)` deep under
/// the top, all along the edge but where the slot (1 each way, over its floor at 1) or the bore is open.
fn taken(round: bool, size: f64, bore: f64) -> f64 {
    let at = |y: f64| {
        let down = if round {
            size - (size * size - (size - y) * (size - y)).max(0.0).sqrt()
        } else {
            size - y
        };
        let open = (bore * bore - y * y).max(0.0).sqrt();
        60.0 * down - 2.0 * (down.min(1.0) * open.max(1.0) + (down - 1.0).max(0.0) * open)
    };
    // the depths at which a limit changes: the slot's floor, the bore as wide as the slot, its back
    let floor = if round {
        size - (size * size - (size - 1.0) * (size - 1.0)).max(0.0).sqrt()
    } else {
        size - 1.0
    };
    let mut ends = vec![0.0, floor, (bore * bore - 1.0).sqrt(), bore, size];
    ends.retain(|y| (0.0..=size).contains(y));
    ends.sort_by(f64::total_cmp);
    // Simpson's rule on each stretch, in t with y = a + (b - a)(3t^2 - 2t^3), smooth at a root's end
    let n = 400;
    ends.windows(2)
        .map(|w| {
            let f = |i: u32| {
                let t = f64::from(i) / f64::from(n);
                (w[1] - w[0])
                    * 6.0
                    * t
                    * (1.0 - t)
                    * at(w[0] + (w[1] - w[0]) * t * t * (3.0 - 2.0 * t))
            };
            let inner: f64 = (1..n)
                .map(|i| f(i) * if i % 2 == 1 { 4.0 } else { 2.0 })
                .sum();
            inner / (3.0 * f64::from(n))
        })
        .sum()
}

/// The integral against its closed form for a chamfer of 2.5 and a bore of 1.3, worked out apart.
#[test]
fn what_the_blend_takes_is_the_closed_form() {
    let got = taken(false, 2.5, 1.3);
    assert!((got - 180.641_920_120_7).abs() < 1e-8, "{got}");
}

/// Every size either builds what the blend takes, or is refused by name; none asks without an end.
fn answers(nets: bool) {
    let run = move || {
        let mut wrong = Vec::new();
        for bore in [1.01, 1.3, 1.8, 2.4] {
            let b = part(bore);
            let b = if nets {
                scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
            } else {
                b
            };
            let before = vol(&b);
            for size in [1.3, 2.5, 4.0] {
                for (i, (name, ask)) in ASKS.into_iter().enumerate() {
                    for proofs in MODES {
                        for picks in [[10.0, 50.0], [50.0, 10.0]] {
                            let case = format!(
                                "nets {nets} bore {bore} {name} {size} {proofs:?} {picks:?}"
                            );
                            match blended(&b, picks, ask, size, proofs) {
                                Ok(made) => {
                                    let body = &made.done.body;
                                    sound(&case, body);
                                    let (got, want) =
                                        (before - vol(body), taken(i == 1, size, bore));
                                    if (got - want).abs() > 1e-6 {
                                        wrong.push(format!("{case}: {got}, not {want}"));
                                    }
                                }
                                Err(InsertError::PastPartedEdge { .. }) => {}
                                Err(e) => wrong.push(format!("{case}: {e:?}")),
                            }
                        }
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    };
    std::thread::Builder::new()
        .stack_size(STACK)
        .spawn(run)
        .unwrap()
        .join()
        .unwrap();
}

#[test]
fn a_bore_wider_than_the_slot_has_an_answer() {
    answers(false);
}

#[test]
fn a_bore_wider_than_the_slot_has_an_answer_on_nets() {
    answers(true);
}
