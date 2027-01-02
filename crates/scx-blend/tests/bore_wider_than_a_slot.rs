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
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, edge_at, frame, mm, sound, union, vol, with_cx};

type Ask = fn(Vec<EdgeId>, f64) -> BlendAsk;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const ASKS: [(&str, Ask); 2] = [("chamfer", chamfer_ask), ("round", round_ask)];

/// What a test thread has: a blend that asks itself the same again overflows it at once.
const STACK: usize = 2 << 20;

/// The bore: its radius, how far its axis is from the slot's middle, and how far its seam is turned.
#[derive(Debug, Clone, Copy)]
struct Bore {
    radius: f64,
    off: f64,
    seam: f64,
}

const fn bore(radius: f64) -> Bore {
    Bore {
        radius,
        off: 0.0,
        seam: 0.0,
    }
}

/// `slotted`, a block 60 x 30 x 20 cut by a slot at x = 30, with the bore down its front face there.
fn bored(slotted: &Brep, b: Bore) -> Brep {
    let (s, c) = (fmath::sin(b.seam), fmath::cos(b.seam));
    let f = frame([30.0 + b.off, 0.0, -1.0], [0.0, 0.0, 1.0], [c, s, 0.0]);
    let tool = with_cx(|cx| {
        scx_make::cylinder(&f, mm(b.radius), mm(25.0), cx)
            .unwrap()
            .body
    });
    cut(slotted, &tool)
}

/// The block with a slot 2 wide and `deep` across its top.
fn slotted(deep: f64) -> Brep {
    cut(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &block([29.0, -1.0, 20.0 - deep], [2.0, 32.0, deep + 1.0]),
    )
}

fn blended(
    b: &Brep,
    picks: [f64; 2],
    ask: Ask,
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    blended_under(b, picks, ask(Vec::new(), size), (&settings, &Stop::new()))
}

/// [`blended`] under `settings` and `stop`.
fn blended_under(
    b: &Brep,
    picks: [f64; 2],
    mut ask: BlendAsk,
    (settings, stop): (&Settings, &Stop),
) -> Result<Blended, InsertError> {
    ask.edges = picks.map(|x| edge_at(b, [x, 0.0, 20.0])).to_vec();
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    scx_blend::blend_with(
        b,
        &[ask],
        &BlendOptions::default(),
        &mut Cx::new(&doc, settings, &mut scratch, stop, &NoTrace),
    )
}

/// What the blend takes of the part: at the depth y behind the front, the blend is `down(y)` deep under the
/// top, all along the edge but where the slot (1 each way, over its floor at `deep`) or the bore is open.
fn taken(round: bool, size: f64, deep: f64, b: Bore) -> f64 {
    let under = |y: f64| {
        if round {
            size - (size * size - (size - y) * (size - y)).max(0.0).sqrt()
        } else {
            size - y
        }
    };
    let half = |y: f64| (b.radius * b.radius - y * y).max(0.0).sqrt();
    let at = |y: f64| {
        let (down, h) = (under(y), half(y));
        let both = if h > 0.0 {
            (b.off + h).max(1.0) - (b.off - h).min(-1.0)
        } else {
            2.0
        };
        60.0 * down - down.min(deep) * both - (down - deep).max(0.0) * 2.0 * h
    };
    // the depths at which a limit changes: the slot's floor, the bore as wide as the slot on either
    // side, its back
    let mut ends = vec![0.0, under(deep.min(size)), b.radius, size];
    ends.extend([1.0 - b.off, 1.0 + b.off].map(half));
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
    let got = taken(false, 2.5, 1.0, bore(1.3));
    assert!((got - 180.641_920_120_7).abs() < 1e-8, "{got}");
}

/// Runs `f` on a test thread's stack.
fn on_a_small_stack(f: impl FnOnce() + Send + 'static) {
    let run = std::thread::Builder::new().stack_size(STACK).spawn(f);
    run.unwrap().join().unwrap();
}

/// Chamfers and rounds of `sizes` past each of `bores` in a slot `deep`, both modes and both orders of the
/// picks: a sound body less what the blend takes.
fn built(bores: &[Bore], deep: f64, sizes: &[f64], nets: bool) {
    let mut wrong = Vec::new();
    for &at in bores {
        let b = bored(&slotted(deep), at);
        let b = if nets {
            scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
        } else {
            b
        };
        let before = vol(&b);
        for &size in sizes {
            for (i, (name, ask)) in ASKS.into_iter().enumerate() {
                let want = taken(i == 1, size, deep, at);
                for proofs in MODES {
                    for picks in [[10.0, 50.0], [50.0, 10.0]] {
                        let case =
                            format!("nets {nets} {at:?} {deep} {name} {size} {proofs:?} {picks:?}");
                        match blended(&b, picks, ask, size, proofs) {
                            Ok(made) => {
                                let body = &made.done.body;
                                sound(&case, body);
                                let got = before - vol(body);
                                if (got - want).abs() > 1e-6 {
                                    wrong.push(format!("{case}: {got}, not {want}"));
                                }
                            }
                            Err(e) => wrong.push(format!("{case}: {e:?}")),
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

const SIZES: [f64; 3] = [1.3, 2.5, 4.0];

#[test]
fn both_pieces_run_on_past_a_bore_wider_than_the_slot() {
    on_a_small_stack(|| built(&[1.01, 1.3, 1.8, 2.4].map(bore), 1.0, &SIZES, false));
}

#[test]
fn both_pieces_run_on_past_a_bore_wider_than_the_slot_on_nets() {
    on_a_small_stack(|| built(&[1.01, 1.3, 1.8, 2.4].map(bore), 1.0, &SIZES, true));
}

/// A blend no line of which passes beside the bore ends on its wall: the bore is not filled.
#[test]
fn a_blend_narrower_than_the_bore_ends_on_its_wall() {
    on_a_small_stack(|| {
        for nets in [false, true] {
            built(&[bore(1.3)], 1.0, &[1.2], nets);
            built(&[bore(2.6)], 1.0, &[2.5], nets);
        }
    });
}

/// A slot shallower and deeper than the blend, the bore's axis off the slot's middle, its seam turned.
#[test]
fn the_slots_depth_and_the_bores_place_change_nothing() {
    let bores = [
        (0.2, 0.0),
        (-0.25, 0.613),
        (0.0, 1.226),
        (0.0, 1.9),
        (0.0, 2.5),
    ]
    .map(|(off, seam)| Bore {
        radius: 1.3,
        off,
        seam,
    });
    for deep in [0.4, 3.0] {
        on_a_small_stack(move || built(&bores, deep, &[2.5], false));
    }
}

/// A slot with a half-round floor: its walls meet the floor smoothly, and no side of the bore's fill is
/// told. The blend is refused by name, in both modes, and does not ask itself the same again.
#[test]
fn a_bore_wider_than_a_round_floored_slot_has_an_answer() {
    on_a_small_stack(|| {
        let tool = union(
            &block([29.0, -1.0, 19.0], [2.0, 32.0, 2.0]),
            &cylinder([30.0, -1.0, 19.0], [0.0, 1.0, 0.0], 1.0, 32.0),
        );
        let b = bored(&cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &tool), bore(1.3));
        for (name, ask) in ASKS {
            for proofs in MODES {
                let got = blended(&b, [10.0, 50.0], ask, 2.5, proofs);
                assert!(
                    matches!(got, Err(InsertError::PastPartedEdge { .. })),
                    "{name} {proofs:?}: {:?}",
                    got.map(|m| vol(&b) - vol(&m.done.body))
                );
            }
        }
    });
}

/// The blend builds on the work it reports, and on less it is out of budget and nothing else; a stop set
/// before it is a stop.
#[test]
fn the_slots_sides_are_paid_from_the_one_balance() {
    let b = bored(&slotted(1.0), bore(1.3));
    for proofs in MODES {
        let under = |limit, stop: &Stop| {
            let s = Settings::new().with_proofs(proofs).with_budget(limit);
            blended_under(&b, [10.0, 50.0], chamfer_ask(Vec::new(), 2.5), (&s, stop))
        };
        let on = Stop::new();
        let work = under(u64::MAX, &on).unwrap().done.report.work;
        under(work, &on).unwrap_or_else(|e| panic!("{proofs:?} at {work}: {e:?}"));
        for limit in [work - 1, work / 2, work / 10, 10] {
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
