// Written for solidcorex. Apache-2.0.
//! Two picked pieces of one edge parted by a slot shallower than the blend (row `PF7443`,
//! slice 3): one blend runs across under the slot's floor. One piece picked alone stops at its
//! end.
//!
//! At the depth `t` under the top the blend of the edge between two square faces takes `h(t)` in
//! from the front: `r - t` for a chamfer, `r - sqrt(r^2 - (r - t)^2)` for a round. The slot, `w`
//! wide and `d` deep, takes its own share of that away: `w` times the integral of `h` to `d`; the
//! numbers below are those integrals in closed form. Beside a foot the blend adds what it takes at
//! a top edge, and the slot takes the same share of it. The other shapes are held against the
//! whole edge blended with the slot cut by a Boolean after it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BesideWhy, BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_planar::Region;

use crate::sc::b5::{chamfer_ask, moved, round_ask};
use crate::sc::{
    block, cut, cylinder, edge_at, edges_at, frame, mm, polygon, sound, union, vol, with_cx,
};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LEFT: [f64; 3] = [14.7, 0.0, 20.0];
const MIDDLE: [f64; 3] = [30.0, 0.0, 20.0];
const RIGHT: [f64; 3] = [45.3, 0.0, 20.0];

fn asked(edges: Vec<EdgeId>, round: bool, size: f64) -> BlendAsk {
    if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    }
}

fn blended(b: &Brep, asks: &[BlendAsk], settings: &Settings) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let opts = BlendOptions::default();
    scx_blend::blend_with(
        b,
        asks,
        &opts,
        &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace),
    )
}

/// The blend of the edges at `at`, sound, in both modes.
fn built(case: &str, b: &Brep, at: &[[f64; 3]], round: bool, size: f64) -> [Blended; 2] {
    MODES.map(|proofs| {
        let settings = Settings::new().with_proofs(proofs);
        let done = blended(b, &[asked(edges_at(b, at), round, size)], &settings)
            .unwrap_or_else(|e| panic!("{case} {round} {size} {proofs:?}: {e:?}"));
        sound(
            &format!("{case} {round} {size} {proofs:?}"),
            &done.done.body,
        );
        done
    })
}

/// A block 60 by 30 by 20, its front top edge along x at y 0, z 20.
fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// The prism of `points`, x and depth under the top, along y from `y0` to `y1`.
fn along_y(points: &[[f64; 2]], y0: f64, y1: f64) -> Brep {
    let down: Vec<[f64; 2]> = points.iter().map(|p| [p[0], -p[1]]).collect();
    with_cx(|cx| {
        let region = Region::new(polygon(&down), Vec::new(), cx.doc.resolution()).unwrap();
        // x, z in the plane, so its normal is -y
        let f = frame([0.0, 0.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(-y1), mm(-y0)), cx)
            .unwrap()
            .body
    })
}

/// The slot `w` wide and `d` deep across the front edge at x 30, its walls leaning in by `t` a mm
/// downward.
fn slot(w: f64, d: f64, t: f64) -> Brep {
    let (a, b) = (30.0 - 0.5 * w, 30.0 + 0.5 * w);
    let over = 5.0 * t;
    along_y(
        &[
            [a - over, -5.0],
            [b + over, -5.0],
            [b - d * t, d],
            [a + d * t, d],
        ],
        -1.0,
        40.0,
    )
}

/// The integrals from 0 to `d` of `h` and of `t h`.
fn taken(round: bool, r: f64, d: f64) -> [f64; 2] {
    let d = d.min(r);
    if !round {
        return [d * r - 0.5 * d * d, 0.5 * r * d * d - d * d * d / 3.0];
    }
    // over s = r - t, from r - d to r: r - sqrt(r^2 - s^2)
    let root = |s: f64| (r * r - s * s).max(0.0).sqrt();
    let area = |s: f64| 0.5 * (s * root(s) + r * r * fmath::asin(s / r));
    let first = |s: f64| -(r * r - s * s).max(0.0) * root(s) / 3.0;
    let (s0, s1) = (r - d, r);
    let h = r * d - (area(s1) - area(s0));
    let sh = 0.5 * r * (s1 * s1 - s0 * s0) - (first(s1) - first(s0));
    [h, r * h - sh]
}

/// Square and leaning slots of every depth about the blend's size, at a top edge.
#[test]
fn two_pieces_across_a_shallow_slot_are_one_blend() {
    for (round, r) in [(true, 1.0), (false, 1.0), (true, 3.0), (false, 3.0)] {
        for (w, t) in [(2.0, 0.0), (20.0, 0.0), (4.0, 0.2)] {
            for part in [0.1, 0.5, 0.999, 1.0, 1.5] {
                let d = part * r;
                let body = cut(&plain(), &slot(w, d, t));
                let case = format!("slot {w} by {d} leaning {t}");
                let [h, th] = taken(round, r, d);
                let truth = 60.0 * taken(round, r, r)[0] - w * h + 2.0 * t * th;
                for done in built(&case, &body, &[LEFT, RIGHT], round, r) {
                    let v = vol(&body) - vol(&done.done.body);
                    assert!(
                        (v - truth).abs() < 1e-5,
                        "{case} {round} {r}: {v} vs {truth}"
                    );
                    // one blend, whole under the floor
                    let faces = if part < 1.0 { 1 } else { 2 };
                    assert_eq!(done.made.len(), faces, "{case} {round} {r}");
                }
            }
        }
    }
}

/// Beside a foot, where the slot ends at a wall `d` from it.
#[test]
fn two_pieces_across_a_shallow_slot_at_a_foot_are_one_blend() {
    let step = union(&plain(), &block([0.0, -10.0, 0.0], [60.0, 10.0, 40.0]));
    for (round, r) in [(true, 2.0), (false, 2.0)] {
        for part in [0.1, 0.5, 0.999, 1.0, 1.5] {
            let d = part * r;
            let body = cut(&step, &block([29.0, 0.0, 5.0], [2.0, d, 15.0]));
            let truth = 60.0 * taken(round, r, r)[0] - 2.0 * taken(round, r, d)[0];
            for done in built(&format!("foot {d}"), &body, &[LEFT, RIGHT], round, r) {
                let v = vol(&done.done.body) - vol(&body);
                assert!((v - truth).abs() < 1e-5, "foot {d} {round}: {v} vs {truth}");
            }
        }
    }
}

/// One piece picked, or two in different sizes: each stops at its end.
#[test]
fn pieces_not_asked_alike_stop_at_the_slot() {
    let body = cut(&plain(), &slot(2.0, 1.0, 0.0));
    for pick in [LEFT, RIGHT] {
        for round in [true, false] {
            for done in built("one", &body, &[pick], round, 2.0) {
                let v = vol(&body) - vol(&done.done.body);
                let truth = 29.0 * taken(round, 2.0, 2.0)[0];
                assert!((v - truth).abs() < 1e-5, "{round}: {v} vs {truth}");
            }
        }
    }
    let asks = [
        chamfer_ask(edges_at(&body, &[LEFT]), 2.0),
        chamfer_ask(edges_at(&body, &[RIGHT]), 1.5),
    ];
    for proofs in MODES {
        let done = blended(&body, &asks, &Settings::new().with_proofs(proofs)).unwrap();
        let v = vol(&body) - vol(&done.done.body);
        assert!((v - 29.0 * (2.0 + 1.125)).abs() < 1e-5, "{v}");
    }
}

/// What `asks` take of `b`, sound, in both modes and with the asks either way round.
fn takes(case: &str, b: &Brep, asks: &[BlendAsk], truth: f64) {
    let turned: Vec<BlendAsk> = asks.iter().rev().cloned().collect();
    for proofs in MODES {
        for asks in [asks, &turned] {
            let done = blended(b, asks, &Settings::new().with_proofs(proofs))
                .unwrap_or_else(|e| panic!("{case} {proofs:?}: {e:?}"));
            sound(case, &done.done.body);
            let v = vol(b) - vol(&done.done.body);
            assert!(
                (v - truth).abs() < 1e-5,
                "{case} {proofs:?}: {v} vs {truth}"
            );
        }
    }
}

/// What else the call asks, and at what size, does not change a slot's two pieces: the far bottom
/// edge takes `30 s^2` of its own, the back top edge its own share.
#[test]
fn another_ask_does_not_change_the_pieces_across_a_slot() {
    let far = [30.0, 30.0, 0.0];
    let chamfered = |r: f64, d: f64, w: f64, t: f64| {
        let [h, th] = taken(false, r, d);
        60.0 * taken(false, r, r)[0] - w * h + 2.0 * t * th
    };
    for (w, t) in [(2.0, 0.0), (4.0, 0.2)] {
        let body = cut(&plain(), &slot(w, 1.0, t));
        let ask = |at: &[[f64; 3]], size| chamfer_ask(edges_at(&body, at), size);
        let pair = chamfered(2.0, 1.0, w, t);
        for s in [2.0, 1.0] {
            let truth = pair + 30.0 * s * s;
            takes(
                "one ask and the far edge",
                &body,
                &[ask(&[LEFT, RIGHT], 2.0), ask(&[far], s)],
                truth,
            );
            takes(
                "three asks",
                &body,
                &[ask(&[LEFT], 2.0), ask(&[far], s), ask(&[RIGHT], 2.0)],
                truth,
            );
        }
        // the slot runs through to the back edge, and both edges are parted by it
        let back = [[14.7, 30.0, 20.0], [45.3, 30.0, 20.0]];
        takes(
            "two edges across one slot",
            &body,
            &[ask(&[LEFT, RIGHT], 2.0), ask(&back, 1.5), ask(&[far], 1.0)],
            pair + chamfered(1.5, 1.0, w, t) + 30.0,
        );
    }
    // the halves differ: each stops at its own end, whatever else is asked
    let body = cut(&plain(), &slot(2.0, 1.0, 0.0));
    let ask = |p, size| chamfer_ask(edges_at(&body, &[p]), size);
    takes(
        "halves that differ",
        &body,
        &[ask(LEFT, 2.0), ask(far, 1.0), ask(RIGHT, 1.5)],
        29.0 * (2.0 + 1.125) + 30.0,
    );
}

/// How long a slot is does not say how deep it is: a strip a thousandth deep is left under the
/// blend, or over it, however wide the slot.
#[test]
fn a_wide_slot_is_as_deep_as_a_narrow_one() {
    for w in [200.0, 2000.0] {
        let whole = block([-0.5 * w, 0.0, 0.0], [60.0 + w, 30.0, 20.0]);
        let step = union(
            &whole,
            &block([-0.5 * w, -10.0, 0.0], [60.0 + w, 10.0, 40.0]),
        );
        let picks = [[5.0 - 0.5 * w, 0.0, 20.0], [55.0 + 0.5 * w, 0.0, 20.0]];
        for d in [0.001, 1.999] {
            let truth = 60.0 * 2.0 + w * 0.5 * (2.0 - d) * (2.0 - d);
            let case = format!("{w} wide, {d} deep");
            let at_edge = cut(&whole, &slot(w, d, 0.0));
            let at_foot = cut(&step, &block([30.0 - 0.5 * w, 0.0, 5.0], [w, d, 15.0]));
            for (body, sign) in [(&at_edge, 1.0), (&at_foot, -1.0)] {
                for done in built(&case, body, &picks, false, 2.0) {
                    let v = sign * (vol(body) - vol(&done.done.body));
                    assert!((v - truth).abs() < 1e-6, "{case} {sign}: {v} vs {truth}");
                }
            }
        }
    }
}

/// A blind slot `d` in from the front and `h` down from the top, `w` wide: the blend of `r` passes it
/// under its floor, or behind its end, or both, by however little, and takes the strip there all
/// along. A stop nearer than a millionth of the slot's width is a stop.
#[test]
fn a_blind_slot_ends_where_it_does_however_wide_it_is() {
    for (w, d, h, r) in [
        (20_000.0, 0.015, 0.010, 0.014),
        (20_000.0, 0.010, 0.015, 0.014),
        (2_000.0, 0.015, 0.010, 0.014),
        (2_000.0, 0.0015, 0.0010, 0.0014),
        (2_000.0, 0.0010, 0.0015, 0.0014),
        // it leaves the blend no strip to speak of on the top
        (2_000.0, 1.5, 0.001, 2.0),
        (2_000.0, 0.001, 1.5, 2.0),
        // both ways short of the blend by a hair
        (20_000.0, 0.012, 0.012, 0.014),
    ] {
        let whole = block([-0.5 * w, 0.0, 0.0], [60.0 + w, 30.0, 20.0]);
        let tool = block([30.0 - 0.5 * w, -1.0, 20.0 - h], [w, 1.0 + d, 1.0 + h]);
        let body = cut(&whole, &tool);
        let picks = [[5.0 - 0.5 * w, 0.0, 20.0], [55.0 + 0.5 * w, 0.0, 20.0]];
        // of the section's triangle, what the slot has already taken: its corner, less the part of
        // that past the chamfer
        let past = |t: f64| 0.5 * t.max(0.0) * t.max(0.0);
        let corner = d.min(r) * h.min(r) - past(d.min(r) + h.min(r) - r);
        let truth = 60.0 * 0.5 * r * r + w * (0.5 * r * r - corner);
        let case = format!("{w} wide, {d} in, {h} down");
        for done in built(&case, &body, &picks, false, r) {
            let v = vol(&body) - vol(&done.done.body);
            assert!(
                (v - truth).abs() < 2e-6 * truth.max(1.0),
                "{case}: {v} vs {truth}"
            );
        }
    }
}

/// Between two inner corners the two pieces are one edge while the slot is filled. A setback or a
/// turn rule asked along one of them holds at that piece's corner only: it changes the call by what
/// it changes the piece alone.
#[test]
fn what_is_asked_along_one_piece_across_a_slot_stays_at_its_corner() {
    let arm = |x| block([x, -20.0, 0.0], [20.0, 50.0, 20.0]);
    let part = union(&union(&plain(), &arm(-20.0)), &arm(60.0));
    let plain = BlendOptions::default();
    for (w, t) in [(2.0, 0.0), (4.0, 0.2)] {
        let body = cut(&part, &slot(w, 1.0, t));
        let e = |p| edge_at(&body, p);
        let sides = [
            [e(LEFT), e([0.0, -10.0, 20.0])],
            [e(RIGHT), e([60.0, -10.0, 20.0])],
        ];
        let [l, r] = sides.map(|s| s[0]);
        let back = |edge, d| scx_blend::SetBack {
            edge,
            vertex: None,
            distance: mm(d),
        };
        let mitre = |edge| scx_blend::EdgeTurn {
            edge,
            vertex: None,
            group: 1,
            turn: scx_blend::TurnChoice::Mitre,
        };
        for proofs in MODES {
            let settings = Settings::new().with_proofs(proofs);
            let took = |edges: Vec<EdgeId>, opts: &BlendOptions| {
                let doc = Document::default();
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let done = scx_blend::blend_with(&body, &[round_ask(edges, 2.0)], opts, &mut cx)
                    .unwrap_or_else(|e| panic!("{w} {proofs:?} {opts:?}: {e:?}"));
                sound("one piece's own", &done.done.body);
                vol(&body) - vol(&done.done.body)
            };
            let all: Vec<EdgeId> = sides.concat();
            let whole = took(all.clone(), &plain);
            for (at, setbacks, edge_turns) in [
                (0, vec![back(l, 5.0)], vec![]),
                (1, vec![back(r, 4.0)], vec![]),
                (0, vec![], vec![mitre(l)]),
                (1, vec![], vec![mitre(r)]),
            ] {
                let opts = BlendOptions {
                    setbacks,
                    edge_turns,
                    ..BlendOptions::default()
                };
                let side = sides[at].to_vec();
                let truth = whole + took(side.clone(), &opts) - took(side, &plain);
                assert!((truth - whole).abs() > 0.1, "{opts:?} changes nothing");
                for edges in [all.clone(), all.iter().rev().copied().collect()] {
                    let got = took(edges, &opts);
                    assert!(
                        (got - truth).abs() < 1e-5,
                        "{w} {proofs:?} {opts:?}: {got}, not {truth} ({whole} plain)"
                    );
                }
            }
        }
    }
}

/// Halves a step apart are two edges, however small a share of the gap the step is: each stops at
/// the slot.
#[test]
fn a_step_between_the_pieces_parts_them_across_a_wide_slot() {
    let whole = block([-1000.0, 0.0, 0.0], [2060.0, 30.0, 20.0]);
    for step in [0.0005, 0.0015] {
        let tool = union(
            &slot(2000.0, 1.0, 0.0),
            &block([30.0, -1.0, 20.0 - step], [1100.0, 40.0, 5.0]),
        );
        let body = cut(&whole, &tool);
        let picks = [[-995.0, 0.0, 20.0], [1055.0, 0.0, 20.0 - step]];
        for done in built("step", &body, &picks, false, 2.0) {
            let v = vol(&body) - vol(&done.done.body);
            assert!((v - 60.0 * 2.0).abs() < 1e-6, "{step}: {v}");
        }
    }
}

/// A rim in four arcs, one gap of 60 degrees: the end nearest by its chord is behind, that of the
/// piece before, the next one round the rim is farther. The foot rim is asked half the size.
#[test]
fn arcs_are_paired_round_the_rim_not_by_their_chords() {
    let disc = with_cx(|cx| {
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        scx_make::cylinder(&f, mm(20.0), mm(10.0), cx).unwrap().body
    });
    let blind = |deg: f64, w: f64| {
        let (s, c) = (fmath::sin(deg.to_radians()), fmath::cos(deg.to_radians()));
        let corners = [
            [12.0, -0.5 * w],
            [30.0, -0.5 * w],
            [30.0, 0.5 * w],
            [12.0, 0.5 * w],
        ];
        let corners = corners.map(|[x, y]| [c * x - s * y, s * x + c * y]);
        with_cx(|cx| {
            let region = Region::new(polygon(&corners), Vec::new(), cx.doc.resolution()).unwrap();
            let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            scx_make::extrude(&region, &f, Span::new(mm(9.0), mm(30.0)), cx)
                .unwrap()
                .body
        })
    };
    let slots = [(40.0, 2.0), (15.0, 2.0), (220.0, 2.0)];
    let tool = slots
        .iter()
        .fold(blind(90.0, 20.0), |t, (at, w)| union(&t, &blind(*at, *w)));
    let body = cut(&disc, &tool);
    let rim = |deg: f64| {
        let t = deg.to_radians();
        [20.0 * fmath::cos(t), 20.0 * fmath::sin(t), 10.0]
    };
    let foot = [20.0, 0.0, 0.0];
    let of = |b: &Brep, top: &[[f64; 3]]| {
        [
            chamfer_ask(edges_at(b, top), 2.0),
            chamfer_ask(edges_at(b, &[foot]), 1.0),
        ]
    };
    let whole = blended(&disc, &of(&disc, &[rim(0.0)]), &Settings::new()).unwrap();
    let truth = vol(&body) - vol(&cut(&whole.done.body, &tool));
    let pieces = [rim(50.0), rim(27.0), rim(300.0), rim(170.0)];
    takes("four arcs", &body, &of(&body, &pieces), truth);
}

/// Three pieces, two slots, the middle one not picked: the outer two stop at their slots.
#[test]
fn the_outer_two_of_three_pieces_stop_at_their_slots() {
    for d in [1.0, 3.0] {
        let body = cut(
            &cut(&plain(), &block([14.0, -1.0, 20.0 - d], [2.0, 40.0, 9.0])),
            &block([44.0, -1.0, 20.0 - d], [2.0, 40.0, 9.0]),
        );
        let outer = [[7.0, 0.0, 20.0], [53.0, 0.0, 20.0]];
        for done in built("outer two", &body, &outer, false, 2.0) {
            let v = vol(&body) - vol(&done.done.body);
            assert!((v - 2.0 * 14.0 * 2.0).abs() < 1e-5, "{d}: {v}");
        }
        let far = chamfer_ask(edges_at(&body, &[MIDDLE]), 1.0);
        takes(
            "the middle one in another size",
            &body,
            &[chamfer_ask(edges_at(&body, &outer), 2.0), far],
            2.0 * 14.0 * 2.0 + 28.0 * 0.5,
        );
    }
}

/// A step's foot past a slot in its floor (the lab's `step_edge_pocket` slot), and its all-spline
/// twin. The round of 1 takes `1 - pi/4` a mm, less over the slot, 2.6 wide and 0.5 deep, where
/// `0.5 - pi/6 + sqrt(3)/8` a mm of it stands.
#[test]
fn a_foot_past_a_slot_and_its_spline_twin() {
    let pi = core::f64::consts::PI;
    let step = cut(
        &block([0.0; 3], [20.0, 20.0, 12.0]),
        &block([8.0, -1.0, 6.0], [13.0, 22.0, 7.0]),
    );
    let body = cut(&step, &block([8.0, 8.7, 2.0], [0.5, 2.6, 11.0]));
    let truth = 4800.0 - 1440.0 - 0.5 * 2.6 * 4.0 + 20.0 * (1.0 - 0.25 * pi)
        - 2.6 * (0.5 - pi / 6.0 + 0.125 * 3.0_f64.sqrt());
    assert!((truth - 3_358.590_477_036).abs() < 1e-9);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let picks = [[8.0, 4.0, 6.0], [8.0, 16.0, 6.0]];
    for b in [&body, &twin] {
        for done in built("foot past a slot", b, &picks, true, 1.0) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-6, "{v} vs {truth}");
        }
    }
}

/// Openings of other shapes: the whole edge blended with the opening cut after it.
#[test]
fn slots_of_other_shapes_are_cut_through_one_blend() {
    let lean = |p: [f64; 2]| {
        let (s, c) = (fmath::sin(0.35), fmath::cos(0.35));
        [30.0 + c * p[0] - s * p[1], s * p[0] + c * p[1]]
    };
    let turned = with_cx(|cx| {
        let sides = polygon(&[[-1.0, -9.0], [1.0, -9.0], [1.0, 50.0], [-1.0, 50.0]].map(lean));
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(19.0), mm(30.0)), cx)
            .unwrap()
            .body
    });
    let square = slot(2.0, 1.0, 0.0);
    let cases: [(&str, Brep); 8] = [
        ("turned about the vertical", turned),
        // walls that lean over it
        (
            "dovetail",
            along_y(
                &[
                    [27.0, 1.0],
                    [28.0, 0.0],
                    [28.0, -1.0],
                    [32.0, -1.0],
                    [32.0, 0.0],
                    [33.0, 1.0],
                ],
                -1.0,
                40.0,
            ),
        ),
        ("a floor in two steps", union(&square, &slot(1.0, 1.5, 0.0))),
        (
            "a round floor",
            union(
                &slot(2.0, 0.5, 0.0),
                &cylinder([30.0, -1.0, 19.5], [0.0, 1.0, 0.0], 1.0, 41.0),
            ),
        ),
        // its top 0.5 deep, its feet out of the blend's reach
        (
            "a floor that bulges",
            cut(
                &slot(4.0, 3.0, 0.0),
                &cylinder([30.0, -2.0, 17.45], [0.0, 1.0, 0.0], 2.05, 50.0),
            ),
        ),
        (
            "a floor that leans to a wall across the slot",
            with_cx(|cx| {
                let side = polygon(&[[-1.0, 5.0], [-1.0, 0.0], [3.0, -2.0], [3.0, 5.0]]);
                let region = Region::new(side, Vec::new(), cx.doc.resolution()).unwrap();
                let f = frame([28.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
                scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(4.0)), cx)
                    .unwrap()
                    .body
            }),
        ),
        // deeper than the blend, and not as far in
        ("a nick", block([29.0, -1.0, 14.0], [2.0, 2.0, 10.0])),
        (
            "a milled end",
            union(
                &block([29.0, -1.0, 19.0], [2.0, 2.0, 5.0]),
                &cylinder([30.0, 1.0, 19.0], [0.0, 0.0, 1.0], 1.0, 5.0),
            ),
        ),
    ];
    for (case, tool) in cases {
        let body = cut(&plain(), &tool);
        for round in [true, false] {
            let whole = built(case, &plain(), &[MIDDLE], round, 2.0);
            let truth = vol(&cut(&whole[0].done.body, &tool));
            for done in built(case, &body, &[LEFT, RIGHT], round, 2.0) {
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-5, "{case} {round}: {v} vs {truth}");
            }
        }
    }
}

/// A box slot across one edge of a cube's cut corner, its near side in the cut: however far in it
/// ends, or right through, the two pieces of the edge are one chamfer.
#[test]
fn a_slot_across_a_cut_corner_does_not_ask_where_it_ends() {
    let corner = with_cx(|cx| {
        let outline = [
            [3.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [0.0, 20.0],
            [0.0, 3.0],
        ];
        let region = Region::new(polygon(&outline), Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(20.0)), cx)
            .unwrap()
            .body
    });
    let whole = built("corner", &corner, &[[0.0, 3.0, 10.0]], false, 2.6);
    for to in [1.0, 2.0, 5.0, 29.0] {
        let tool = block([-1.0, 0.9, 8.63], [to + 1.0, 3.0, 1.5]);
        let truth = vol(&cut(&whole[0].done.body, &tool));
        let picks = [[0.0, 3.0, 4.0], [0.0, 3.0, 16.0]];
        for done in built("slot", &cut(&corner, &tool), &picks, false, 2.6) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-6, "{to}: {v} vs {truth}");
        }
    }
    // with the cut's other edge, and a hole clear of it all: right through, and 15 short of that
    let hole = cylinder([15.0, 15.0, -1.0], [0.0, 0.0, 1.0], 1.0, 22.0);
    let picks = [[3.0, 0.0, 10.0], [0.0, 3.0, 4.0], [0.0, 3.0, 16.0]];
    let through = 7_670.252_043_944;
    for (to, truth) in [(29.0, through), (5.0, through + 15.0 * 3.0 * 1.5)] {
        let tool = block([-1.0, 0.9, 8.63], [to + 1.0, 3.0, 1.5]);
        let body = cut(&cut(&corner, &hole), &tool);
        for done in built("both edges", &body, &picks, false, 2.6) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-6, "{to}: {v} vs {truth}");
        }
    }
}

/// A rim in two arcs, parted by one slot across the disc.
#[test]
fn two_arcs_across_a_shallow_slot_are_one_blend() {
    let disc = |seam: [f64; 3]| {
        with_cx(|cx| {
            let r = mm(20.0);
            let f = frame([0.0; 3], [0.0, 0.0, 1.0], seam);
            scx_make::cylinder(&f, r, mm(10.0), cx).unwrap().body
        })
    };
    let whole = disc([0.0, 1.0, 0.0]);
    for depth in [0.5, 1.5, 3.0] {
        let tool = block([-1.0, -30.0, 10.0 - depth], [2.0, 60.0, 9.0]);
        let body = cut(&whole, &tool);
        for round in [true, false] {
            let rim = built("rim", &whole, &[[20.0, 0.0, 10.0]], round, 2.0);
            let truth = vol(&cut(&rim[0].done.body, &tool));
            let picks = [[20.0, 0.0, 10.0], [-20.0, 0.0, 10.0]];
            for done in built("arcs", &body, &picks, round, 2.0) {
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-5, "{depth} {round}: {v} vs {truth}");
            }
        }
    }
}

/// Three pieces picked, a shallow slot between the first two and a bore the blend passes beside
/// between the last: one blend. The third not picked: it ends at the bore in a flat.
#[test]
fn a_slot_and_a_bore_on_one_edge_go_together() {
    let tool = union(
        &block([19.0, -1.0, 19.0], [2.0, 40.0, 5.0]),
        &cylinder([40.0, 0.0, -1.0], [0.0, 0.0, 1.0], 0.8, 30.0),
    );
    let body = cut(&plain(), &tool);
    let picks = [[1.0, 0.0, 20.0], MIDDLE, [59.0, 0.0, 20.0]];
    let whole = built("slot and bore", &plain(), &[MIDDLE], false, 2.0);
    let truth = vol(&cut(&whole[0].done.body, &tool));
    for done in built("slot and bore", &body, &picks, false, 2.0) {
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-5, "{v} vs {truth}");
    }
    // the flat stands at x 40, over the bore's axis: what the whole blend takes before it
    let before = block([-1.0, -1.0, -1.0], [41.0, 40.0, 40.0]);
    let part = crate::sc::common(&cut(&whole[0].done.body, &tool), &before);
    let truth = vol(&crate::sc::common(&body, &before)) - vol(&part);
    for done in built("slot and lone bore", &body, &picks[..2], false, 2.0) {
        let v = vol(&body) - vol(&done.done.body);
        assert!((v - truth).abs() < 1e-5, "{v} vs {truth}");
    }
}

/// Something standing in the slot in the blend's way: each piece ends on its wall.
#[test]
fn pieces_across_a_slot_with_a_chip_in_it_stay_apart() {
    let tool = cut(
        &slot(4.0, 1.0, 0.0),
        &block([29.5, 0.2, 15.0], [1.0, 1.0, 4.9]),
    );
    let body = cut(&plain(), &tool);
    for done in built("chip", &body, &[LEFT, RIGHT], false, 2.0) {
        let v = vol(&body) - vol(&done.done.body);
        assert!((v - 2.0 * 28.0 * 2.0).abs() < 1e-5, "{v}");
    }
}

/// An all-spline copy: the same blend, and with geometry promotion off, where no spline face may be
/// read as the plane it is, a refusal by name; a slot the blend stays in is the ordinary blend's.
#[test]
fn a_spline_copy_is_read_only_with_promotion() {
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let shallow = twin(&cut(&plain(), &slot(2.0, 1.0, 0.0)));
    let deep = twin(&cut(&plain(), &slot(2.0, 3.0, 0.0)));
    let truth = |d: f64| 60.0 * 2.0 - 2.0 * taken(false, 2.0, d)[0];
    let ask = |b: &Brep| [chamfer_ask(vec![edge_at(b, LEFT), edge_at(b, RIGHT)], 2.0)];
    let on = Settings::new();
    let off = Settings::new().with_geometry_promotion_disabled(true);
    let taken_by =
        |b: &Brep, s: &Settings| blended(b, &ask(b), s).map(|d| vol(b) - vol(&d.done.body));
    let v = taken_by(&shallow, &on).unwrap();
    assert!((v - truth(1.0)).abs() < 1e-4, "{v}");
    for s in [&on, &off] {
        let v = taken_by(&deep, s).unwrap();
        assert!((v - truth(3.0)).abs() < 1e-4, "{v}");
    }
    // one piece picked alone ends square at its wall, whatever may be read of the faces
    for s in [&on, &off] {
        let one = [chamfer_ask(vec![edge_at(&shallow, LEFT)], 2.0)];
        let d = blended(&shallow, &one, s).unwrap();
        let v = vol(&shallow) - vol(&d.done.body);
        assert!((v - 29.0 * 2.0).abs() < 1e-4, "{v}");
    }
    assert!(matches!(
        taken_by(&shallow, &off),
        Err(InsertError::BesideOpening {
            why: BesideWhy::FreeForm,
            ..
        })
    ));
}

/// With promotion off, a slot whose floor steps down under the blend is refused by name too: the
/// ordinary blend would stop at either wall and square under the floor, without a word.
#[test]
fn a_stepped_slot_of_a_spline_copy_is_refused_with_promotion_off() {
    let tool = union(
        &block([29.0, -1.0, 19.0], [2.0, 2.5, 5.0]),
        &block([29.0, 1.5, 17.0], [2.0, 10.0, 5.0]),
    );
    let body = scx_bodyq::nurbs_twin(&cut(&plain(), &tool), &[])
        .unwrap()
        .body;
    for proofs in MODES {
        let off = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        for round in [false, true] {
            let ask = asked(edges_at(&body, &[LEFT, RIGHT]), round, 2.0);
            match blended(&body, &[ask], &off) {
                Err(InsertError::BesideOpening {
                    why: BesideWhy::FreeForm,
                    ..
                }) => {}
                Err(e) => panic!("{proofs:?} {round}: {e:?}"),
                Ok(d) => panic!(
                    "{proofs:?} {round}: took {}",
                    vol(&body) - vol(&d.done.body)
                ),
            }
        }
    }
}

/// A slot a thousandth deep with both its pieces picked, and past it an opening 2000 wide whose far
/// piece is not: how near is near about the wide one (0.002) is not near about the slot, whose floor
/// was taken for an unpicked piece of the edge (`RunsIntoUnpicked`). And the piece alone beside an
/// opening 20000 wide: the flat end's own sides, 0.028 off, were near (`Crowded`).
///
/// A chamfer of `r` takes `r^2 / 2` along each length: 30 up to the wall, which leans 10 degrees
/// under it, less the slot.
#[test]
fn a_very_wide_opening_beside_a_shallow_slot_is_near_by_its_own_size() {
    let (r, h) = (0.014_f64, 0.001_f64);
    let t = fmath::tan(10.0_f64.to_radians());
    for w in [2000.0, 20000.0] {
        let plain = block([0.0; 3], [90.0 + w, 30.0, 20.0]);
        let f = frame([30.0, 0.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let d = 0.5 * r;
        let wide = [
            [d * t, -d],
            [w - d * t, -d],
            [w + 6.0 * t, 6.0],
            [-6.0 * t, 6.0],
        ];
        let wide = crate::sc::extrude_in(&f, polygon(&wide), vec![], -45.0, 12.0);
        let slot = block([14.0, -1.0, 20.0 - h], [2.0, 40.0, 5.0]);
        let body = cut(&cut(&plain, &slot), &wide);
        let end = t * r * r * r / 6.0;
        let left = 0.5 * r * r * 28.0 + (r - h) * (r - h) + end;
        for (picks, truth) in [
            (&[5.0, 22.0][..], left),
            (&[22.0][..], 0.5 * r * r * 14.0 + end),
        ] {
            let at: Vec<[f64; 3]> = picks.iter().map(|x| [*x, 0.0, 20.0]).collect();
            for done in built("wide", &body, &at, false, r) {
                let v = vol(&body) - vol(&done.done.body);
                assert!((v - truth).abs() < 1e-7, "{w} {picks:?}: {v} vs {truth}");
            }
        }
    }
}

/// Disc of radius 40 and height 12 with a coaxial boss of radius 20 and height 30 (#909),
/// whose disc and boss seams lie at `disc_deg` and `boss_deg`.
fn boss_on_disc(disc_deg: f64, boss_deg: f64) -> Brep {
    let cyl = |z: f64, r: f64, h: f64, deg: f64| {
        let a = deg.to_radians();
        let f = frame(
            [0.0, 0.0, z],
            [0.0, 0.0, 1.0],
            [fmath::cos(a), fmath::sin(a), 0.0],
        );
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
    };
    union(
        &cyl(0.0, 40.0, 12.0, disc_deg),
        &cyl(12.0, 20.0, 30.0, boss_deg),
    )
}

/// All edges of `b` lying on the boss's foot circle (`r = 20, z = 12`).
fn boss_foot_edges(b: &Brep) -> Vec<EdgeId> {
    circle_edges(b, 20.0)
}

/// All edges of `b` lying on the circle of radius `r` about the z axis at z 12.
fn circle_edges(b: &Brep, r: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(interval.evaluate(0.5));
            (fmath::hypot(m.x, m.y) - r).abs() < 1e-4 && (m.z - 12.0).abs() < 1e-4
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The window from y -3 to 3 whose outline is `points` in world x and z.
fn window_from_side(points: &[[f64; 2]]) -> Brep {
    // the plane's y is its normal crossed with its x: up for a normal along -y
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    crate::sc::extrude_in(&f, polygon(points), vec![], -3.0, 3.0)
}

/// The window from x 0 to 50 whose outline is `points` in world y and z.
fn window_from_front(points: &[[f64; 2]]) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    crate::sc::extrude_in(&f, polygon(points), vec![], 0.0, 50.0)
}

/// Windows 5 into the disc or plate under a foot at z 12, whose ceilings lie within a round of 6
/// there: sloped up and down away from the wall, and leaning and gabled from side to side.
fn windows_with_sloped_ceilings() -> [(&'static str, Brep); 4] {
    let side =
        |z0: f64, z1: f64| window_from_side(&[[0.0, 7.0], [45.0, 7.0], [45.0, z1], [0.0, z0]]);
    let front = |top: &[[f64; 2]]| window_from_front(&[&[[-3.0, 7.0], [3.0, 7.0]], top].concat());
    [
        ("rising", side(14.0, 16.25)),
        ("falling", side(16.25, 14.0)),
        ("leaning", front(&[[3.0, 16.0], [-3.0, 14.0]])),
        ("gabled", front(&[[3.0, 14.0], [0.0, 16.0], [-3.0, 14.0]])),
    ]
}

/// The volume of the blended `first` with `win` cut from it, which must cut something from the
/// `whole` body and more from the blended one: a window beside the blend would test nothing.
fn cut_after(case: &str, (whole, first): (&Brep, &Brep), win: &Brep) -> f64 {
    let truth = vol(&cut(first, win));
    let from_whole = vol(whole) - vol(&cut(whole, win));
    let from_blend = vol(first) - truth - from_whole;
    assert!(from_whole > 1.0, "{case}: takes {from_whole} of the body");
    assert!(from_blend > 0.1, "{case}: takes {from_blend} of the blend");
    truth
}

/// Issue #909: a round (or chamfer) at a cylindrical boss's foot higher than a window beside it
/// matches making the blend first and cutting the window after, in both `Prove` and `Sample`.
#[test]
fn a_boss_foot_blend_higher_than_a_window_matches_blend_first() {
    let whole = boss_on_disc(0.0, 0.0);
    for (h, cases) in [
        (
            3.0,
            &[(true, 2.99), (true, 3.5), (true, 6.0), (false, 6.0)][..],
        ),
        (5.0, &[(true, 6.0)][..]),
    ] {
        let win = block([0.0, -3.0, 7.0], [50.0, 6.0, 5.0 + h]);
        let body = cut(&whole, &win);
        let cut_edges = boss_foot_edges(&body);
        assert_eq!(cut_edges.len(), 1, "h={h}: single open arc expected");
        for &(round, size) in cases {
            let rf = blended(
                &whole,
                &[asked(boss_foot_edges(&whole), round, size)],
                &Settings::new(),
            )
            .unwrap();
            let truth = vol(&cut(&rf.done.body, &win));
            for proofs in MODES {
                let done = blended(
                    &body,
                    &[asked(cut_edges.clone(), round, size)],
                    &Settings::new().with_proofs(proofs),
                )
                .unwrap_or_else(|e| panic!("boss h={h} round={round} r={size} {proofs:?}: {e:?}"));
                sound(
                    &format!("boss h={h} round={round} r={size} {proofs:?}"),
                    &done.done.body,
                );
                let v = vol(&done.done.body);
                assert!(
                    (v - truth).abs() < 1e-5,
                    "boss h={h} round={round} r={size} {proofs:?}: {v} vs {truth}"
                );
            }
        }
    }
}

/// Issue #909 with the boss and disc seams placed inside the window, near its wall, and away from
/// it, and with the whole body rotated and shifted far from the origin.
#[test]
fn a_boss_foot_window_holds_for_every_seam_and_far_from_origin() {
    let win = block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]);
    let base_whole = boss_on_disc(0.0, 0.0);
    let rf = blended(
        &base_whole,
        &[round_ask(boss_foot_edges(&base_whole), 6.0)],
        &Settings::new(),
    )
    .unwrap();
    let truth = vol(&cut(&rf.done.body, &win));
    // seams inside the window (0, 5 deg), near the window wall (8.6 deg), and away (35, 90, 180 deg)
    for (disc_deg, boss_deg) in [
        (0.0, 0.0),
        (0.0, 5.0),
        (35.0, 8.6),
        (90.0, 35.0),
        (180.0, 90.0),
        (45.0, 180.0),
    ] {
        let body = cut(&boss_on_disc(disc_deg, boss_deg), &win);
        let edges = boss_foot_edges(&body);
        assert!(!edges.is_empty());
        for proofs in MODES {
            let done = blended(
                &body,
                &[round_ask(edges.clone(), 6.0)],
                &Settings::new().with_proofs(proofs),
            )
            .unwrap_or_else(|e| panic!("seams ({disc_deg}, {boss_deg}) {proofs:?}: {e:?}"));
            sound(
                &format!("seams ({disc_deg}, {boss_deg}) {proofs:?}"),
                &done.done.body,
            );
            let v = vol(&done.done.body);
            assert!(
                (v - truth).abs() < 1e-5,
                "seams ({disc_deg}, {boss_deg}) {proofs:?}: {v} vs {truth}"
            );
        }
    }
    // rotated and shifted far from the origin
    let turn = scx_num::math::Affine::rotation(
        scx_num::vector3d::Point3::ORIGIN,
        scx_num::vector3d::Vec3::new(1.0, 2.0, 3.0),
        0.7,
    )
    .unwrap();
    let xf =
        scx_num::math::Affine::translation(scx_num::vector3d::Vec3::new(1000.0, -2000.0, 500.0))
            * turn;
    let body = scx_testkit::relations::moved(
        &cut(&boss_on_disc(35.0, 180.0), &win),
        &scx_testkit::relations::Map {
            name: "far",
            affine: xf,
            scale: 1.0,
        },
    )
    .unwrap();
    let inv = xf.inverse().unwrap();
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = inv.apply(curve.point(interval.evaluate(0.5)));
            (fmath::hypot(m.x, m.y) - 20.0).abs() < 1e-4 && (m.z - 12.0).abs() < 1e-4
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty());
    for proofs in MODES {
        let done = blended(
            &body,
            &[round_ask(edges.clone(), 6.0)],
            &Settings::new().with_proofs(proofs),
        )
        .unwrap_or_else(|e| panic!("far {proofs:?}: {e:?}"));
        sound(&format!("far {proofs:?}"), &done.done.body);
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-4, "far {proofs:?}: {v} vs {truth}");
    }
}

/// Issue #909 flat-wall counterpart: a round higher than a window in a flat wall matches making
/// the round first and cutting the window after (including the strip above the window ceiling),
/// and its all-spline twin obeys geometry promotion.
#[test]
fn a_flat_wall_foot_round_higher_than_a_window_matches_round_first() {
    let plate = block([-40.0, -40.0, 0.0], [80.0, 80.0, 12.0]);
    let wall = block([-40.0, -20.0, 12.0], [60.0, 40.0, 30.0]);
    let whole = union(&plate, &wall);
    let whole_edge = [20.0, 0.0, 12.0];
    let picks = [[20.0, -10.0, 12.0], [20.0, 10.0, 12.0]];
    for (h, radii) in [(3.0, &[2.99, 3.5, 6.0][..]), (5.0, &[6.0][..])] {
        let win = block([0.0, -3.0, 7.0], [50.0, 6.0, 5.0 + h]);
        let body = cut(&whole, &win);
        for &r in radii {
            let rf = built("flat rf", &whole, &[whole_edge], true, r);
            let truth = vol(&cut(&rf[0].done.body, &win));
            for done in built(&format!("flat h={h} r={r}"), &body, &picks, true, r) {
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-5, "flat h={h} r={r}: {v} vs {truth}");
            }
        }
    }
    // ceilings that slope, with the pieces picked in either order
    let rf = built("flat rf", &whole, &[whole_edge], true, 6.0);
    for (name, win) in windows_with_sloped_ceilings() {
        let body = cut(&whole, &win);
        let truth = cut_after(name, (&whole, &rf[0].done.body), &win);
        for order in [picks, [picks[1], picks[0]]] {
            for done in built(&format!("flat {name}"), &body, &order, true, 6.0) {
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-5, "flat {name}: {v} vs {truth}");
            }
        }
    }
    // all-spline twin: promotion on builds the same round; promotion off refuses by name
    let win = block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]);
    let twin = scx_bodyq::nurbs_twin(&cut(&whole, &win), &[]).unwrap().body;
    let rf = built("flat twin rf", &whole, &[whole_edge], true, 6.0);
    let truth = vol(&cut(&rf[0].done.body, &win));
    let ask = [round_ask(edges_at(&twin, &picks), 6.0)];
    let done = blended(&twin, &ask, &Settings::new()).unwrap();
    sound("flat twin", &done.done.body);
    assert!((vol(&done.done.body) - truth).abs() < 1e-4);
    let off = Settings::new().with_geometry_promotion_disabled(true);
    assert!(matches!(
        blended(&twin, &ask, &off),
        Err(InsertError::BesideOpening {
            why: BesideWhy::FreeForm,
            ..
        })
    ));
}

/// The window 6 wide and 3 over the boss's foot that leaves a chip standing on its floor.
fn window_round_a_chip() -> Brep {
    cut(
        &block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]),
        &block([22.0, -0.5, 6.0], [2.0, 1.0, 4.0]),
    )
}

/// Window variants at a boss foot: floor flush with disc top, through-window cutting the disc
/// bottom, sloped window ceilings, two windows on the same boss, and a chip standing in the window.
#[test]
fn boss_foot_window_variants_and_negative_controls() {
    let whole = boss_on_disc(0.0, 0.0);
    let rf = blended(
        &whole,
        &[round_ask(boss_foot_edges(&whole), 6.0)],
        &Settings::new(),
    )
    .unwrap();
    // flush with the disc's top (z 12 to 15), through the disc's bottom, and sloped ceilings
    let square = [
        ("flush", block([0.0, -3.0, 12.0], [50.0, 6.0, 3.0])),
        ("through", block([0.0, -3.0, -1.0], [50.0, 6.0, 16.0])),
    ];
    for (name, win) in square.into_iter().chain(windows_with_sloped_ceilings()) {
        let body = cut(&whole, &win);
        let edges = boss_foot_edges(&body);
        assert_eq!(edges.len(), 1, "{name}");
        let truth = cut_after(name, (&whole, &rf.done.body), &win);
        for proofs in MODES {
            let done = blended(
                &body,
                &[round_ask(edges.clone(), 6.0)],
                &Settings::new().with_proofs(proofs),
            )
            .unwrap_or_else(|e| panic!("{name} {proofs:?}: {e:?}"));
            sound(&format!("{name} {proofs:?}"), &done.done.body);
            let v = vol(&done.done.body);
            assert!(
                (v - truth).abs() < 1e-4,
                "{name} {proofs:?}: {v} vs {truth}"
            );
        }
    }
    // two windows on opposite sides of the boss: both arcs picked -> matches round-first
    let two_wins = union(
        &block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]),
        &block([-50.0, -3.0, 7.0], [50.0, 6.0, 8.0]),
    );
    let body = cut(&whole, &two_wins);
    let edges = boss_foot_edges(&body);
    assert_eq!(edges.len(), 2);
    let truth = cut_after("two windows", (&whole, &rf.done.body), &two_wins);
    for proofs in MODES {
        let done = blended(
            &body,
            &[round_ask(edges.clone(), 6.0)],
            &Settings::new().with_proofs(proofs),
        )
        .unwrap_or_else(|e| panic!("two windows {proofs:?}: {e:?}"));
        sound(&format!("two windows {proofs:?}"), &done.done.body);
        let v = vol(&done.done.body);
        assert!(
            (v - truth).abs() < 1e-4,
            "two windows {proofs:?}: {v} vs {truth}"
        );
    }
    // a chip on the window's floor, clear of the picked edge: nothing is filled across it, and the
    // round is refused as higher than the window, by the window's own height
    let body = cut(&whole, &window_round_a_chip());
    let edges = boss_foot_edges(&body);
    assert_eq!(edges.len(), 1);
    for proofs in MODES {
        let settings = Settings::new().with_proofs(proofs);
        match blended(&body, &[round_ask(edges.clone(), 6.0)], &settings) {
            Err(InsertError::Geom {
                cause: scx_blend::GeomError::OverflowsSideEdge { fits, .. },
                ..
            }) => assert!((fits - 3.0).abs() < 1e-3, "{proofs:?}: {fits:?}"),
            Err(e) => panic!("chip {proofs:?}: {e:?}"),
            Ok(d) => panic!("chip {proofs:?}: volume {}", vol(&d.done.body)),
        }
    }
}

/// A single shallow slot on a circular rim leaves one open circular arc whose two ends face each
/// other across the slot; blending past the slot's floor matches blending the closed rim first.
#[test]
fn a_single_shallow_slot_on_a_circular_rim_is_one_blend() {
    let slot = block([12.0, -1.0, 9.0], [20.0, 2.0, 5.0]);
    for deg in [0.0_f64, 35.0, 180.0] {
        let a = deg.to_radians();
        let disc = with_cx(|cx| {
            let f = frame(
                [0.0; 3],
                [0.0, 0.0, 1.0],
                [fmath::cos(a), fmath::sin(a), 0.0],
            );
            scx_make::cylinder(&f, mm(20.0), mm(10.0), cx).unwrap().body
        });
        let body = cut(&disc, &slot);
        let rim = |b: &Brep| -> Vec<EdgeId> {
            b.edges()
                .filter(|e| {
                    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    let m = curve.point(interval.evaluate(0.5));
                    (fmath::hypot(m.x, m.y) - 20.0).abs() < 1e-4 && (m.z - 10.0).abs() < 1e-4
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        let cut_rim = rim(&body);
        for &(round, r) in &[(true, 0.9), (true, 2.0), (false, 2.0)] {
            let rf = blended(&disc, &[asked(rim(&disc), round, r)], &Settings::new()).unwrap();
            let truth = vol(&cut(&rf.done.body, &slot));
            for proofs in MODES {
                let done = blended(
                    &body,
                    &[asked(cut_rim.clone(), round, r)],
                    &Settings::new().with_proofs(proofs),
                )
                .unwrap_or_else(|e| {
                    panic!("single slot deg={deg} round={round} r={r} {proofs:?}: {e:?}")
                });
                sound(
                    &format!("single slot deg={deg} round={round} r={r} {proofs:?}"),
                    &done.done.body,
                );
                let v = vol(&done.done.body);
                assert!(
                    (v - truth).abs() < 1e-5,
                    "single slot deg={deg} round={round} r={r} {proofs:?}: {v} vs {truth}"
                );
            }
        }
    }
    // Negative control: two slots on a disc rim with only ONE arc picked must not cross the
    // unpicked arc; it stops cleanly at its own walls for r = 0.9.
    let disc = with_cx(|cx| {
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
        scx_make::cylinder(&f, mm(20.0), mm(10.0), cx).unwrap().body
    });
    let two_slots = union(
        &block([12.0, -1.0, 9.0], [20.0, 2.0, 5.0]),
        &block([-32.0, -1.0, 9.0], [20.0, 2.0, 5.0]),
    );
    let body = cut(&disc, &two_slots);
    let one_arc = vec![edge_at(&body, [0.0, 20.0, 10.0])];
    let done = blended(&body, &[round_ask(one_arc, 0.9)], &Settings::new()).unwrap();
    sound("one of two arcs", &done.done.body);
    let full = blended(
        &disc,
        &[round_ask(edges_at(&disc, &[[20.0, 0.0, 10.0]]), 0.9)],
        &Settings::new(),
    )
    .unwrap();
    let half_taken = 0.5 * (vol(&body) - vol(&cut(&full.done.body, &two_slots)));
    let got_taken = vol(&body) - vol(&done.done.body);
    assert!(
        (got_taken - half_taken).abs() < 1e-4,
        "one of two arcs: {got_taken} vs {half_taken}"
    );
}

/// A wall 40 long and 90 high on a plate, its foot along y at x 20, z 12.
fn wall_on_plate() -> Brep {
    union(
        &block([-100.0, -40.0, 0.0], [220.0, 80.0, 12.0]),
        &block([-100.0, -20.0, 12.0], [120.0, 40.0, 90.0]),
    )
}

/// The foot's pieces between `cuts`, the spans of y the windows take.
fn foot_pieces(cuts: &[[f64; 2]]) -> Vec<[f64; 3]> {
    let starts = core::iter::once(-20.0).chain(cuts.iter().map(|c| c[1]));
    let ends = cuts.iter().map(|c| c[0]).chain(core::iter::once(20.0));
    starts
        .zip(ends)
        .map(|(a, b)| [20.0, 0.5 * (a + b), 12.0])
        .collect()
}

/// #909, the flat wall: the blend goes on over the ceiling of a window it is higher than, from a
/// hair to nine times as high. What a window `h` high takes of it is `w` times the integral of its
/// width to `h`; an end flat on the window's walls would leave out the rest over the ceiling.
#[test]
fn a_foot_blend_goes_on_over_the_windows_in_a_flat_wall() {
    let whole = wall_on_plate();
    let one: &[[f64; 2]] = &[[-3.0, 3.0]];
    let near_an_end: &[[f64; 2]] = &[[13.0, 19.0]];
    let two: &[[f64; 2]] = &[[-8.0, -2.0], [3.0, 9.0]];
    for h in [1.0, 3.0, 5.0] {
        for cuts in [one, near_an_end, two] {
            let body = cuts.iter().fold(whole.clone(), |b, [y0, y1]| {
                cut(&b, &block([0.0, *y0, 7.0], [130.0, y1 - y0, 5.0 + h]))
            });
            let wide: f64 = cuts.iter().map(|[y0, y1]| y1 - y0).sum();
            for size in [h - 0.01, h, h + 0.001, 2.0 * h, 9.0 * h] {
                for round in [true, false] {
                    let added =
                        40.0 * taken(round, size, size)[0] - wide * taken(round, size, h)[0];
                    let truth = vol(&body) + added;
                    let case = format!("windows {cuts:?} {h} high");
                    for done in built(&case, &body, &foot_pieces(cuts), round, size) {
                        let v = vol(&done.done.body);
                        assert!(
                            (v - truth).abs() < 1e-5,
                            "{case} {round} {size}: {v} vs {truth}"
                        );
                    }
                }
            }
        }
    }
}

/// A window whose ceiling is not read, bent up to both sides of a flat strip; one in which a chip
/// or a post stands; and one that runs out at the wall's end: a blend under the ceiling ends on the
/// walls, one over it is refused by name, by the flat wall as by the boss. An end on the walls
/// leaves out the strip over the ceiling, 6 wide: of a window 3 high 4.69 mm3 of a round of 6, and
/// 27 of a chamfer.
#[test]
fn a_foot_blend_over_a_window_that_is_not_read_is_refused() {
    let strip = |round: bool| 6.0 * (taken(round, 6.0, 6.0)[0] - taken(round, 6.0, 3.0)[0]);
    assert!((strip(true) - 4.69).abs() < 0.005 && (strip(false) - 27.0).abs() < 1e-9);
    let side = |points: &[[f64; 2]]| {
        with_cx(|cx| {
            let region = Region::new(polygon(points), Vec::new(), cx.doc.resolution()).unwrap();
            let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            scx_make::extrude(&region, &f, Span::new(mm(-3.0), mm(3.0)), cx)
                .unwrap()
                .body
        })
    };
    let bent = side(&[
        [0.0, 7.0],
        [45.0, 7.0],
        [45.0, 16.0],
        [22.0, 14.0],
        [18.0, 14.0],
        [0.0, 16.0],
    ]);
    let square = block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]);
    let chip = cut(&square, &block([24.0, -0.5, 7.0], [3.0, 1.0, 3.0]));
    let post = cut(&square, &block([22.0, -0.5, 7.0], [1.0, 1.0, 5.0]));
    let at_the_end = block([0.0, 14.0, 7.0], [50.0, 6.0, 8.0]);
    // on through the plate's side, so that its top is two faces
    let through = block([0.0, 14.0, 7.0], [130.0, 6.0, 8.0]);
    let middle: &[[f64; 3]] = &[[20.0, -11.5, 12.0], [20.0, 11.5, 12.0]];
    let flat = wall_on_plate();
    for (case, window, h, at) in [
        ("bent", &bent, 2.0, middle),
        ("chip", &chip, 3.0, middle),
        ("post", &post, 3.0, middle),
        ("at the end", &at_the_end, 3.0, &[[20.0, -3.0, 12.0]][..]),
        ("through at the end", &through, 3.0, &[[20.0, -3.0, 12.0]]),
    ] {
        let body = cut(&flat, window);
        for round in [true, false] {
            let low = h - 0.5;
            let truth = vol(&body) + 34.0 * taken(round, low, low)[0];
            for done in built(case, &body, at, round, low) {
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-5, "{case} {round}: {v} vs {truth}");
            }
            // the bent ceiling is flat as far as a low blend reaches, and the filling of one stops
            // over the chip: those are built
            let sizes = [h + 0.001, h + 0.5, 6.0];
            let (built_over, refused_over) = sizes.split_at(if matches!(case, "bent" | "chip") {
                2
            } else {
                0
            });
            for &size in built_over {
                let added = 40.0 * taken(round, size, size)[0] - 6.0 * taken(round, size, h)[0];
                let truth = vol(&body) + added;
                for done in built(case, &body, at, round, size) {
                    let v = vol(&done.done.body);
                    assert!((v - truth).abs() < 1e-5, "{case} {size}: {v} vs {truth}");
                }
            }
            for (size, proofs) in refused_over.iter().flat_map(|s| MODES.map(|m| (*s, m))) {
                let refused = blended(
                    &body,
                    &[asked(edges_at(&body, at), round, size)],
                    &Settings::new().with_proofs(proofs),
                );
                assert!(
                    matches!(refused, Err(InsertError::BesideOpening { .. })),
                    "{case} {round} {size} {proofs:?}: {:?}",
                    refused.map(|d| vol(&d.done.body))
                );
            }
        }
    }
    let boss = boss_on_disc(0.0, 0.0);
    for (case, window) in [("bent", &bent), ("chip", &chip), ("post", &post)] {
        let body = cut(&boss, window);
        for round in [true, false] {
            let ask = [asked(boss_foot_edges(&body), round, 6.0)];
            assert!(
                blended(&body, &ask, &Settings::new()).is_err(),
                "boss {case} {round}"
            );
        }
    }
}

/// A piece picked alone still ends on its wall, also under a ceiling it is higher than, and so do
/// the outer two of three pieces.
#[test]
fn a_foot_piece_picked_alone_ends_on_the_window_s_wall() {
    let cuts = [[-8.0, -2.0], [3.0, 9.0]];
    let two = cuts.iter().fold(wall_on_plate(), |b, [y0, y1]| {
        cut(&b, &block([0.0, *y0, 7.0], [50.0, y1 - y0, 8.0]))
    });
    let pieces = foot_pieces(&cuts);
    let truth = vol(&two) + 23.0 * taken(true, 6.0, 6.0)[0];
    for done in built("outer two", &two, &[pieces[0], pieces[2]], true, 6.0) {
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-5, "outer two: {v} vs {truth}");
    }
    let body = cut(&wall_on_plate(), &block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]));
    for round in [true, false] {
        let truth = vol(&body) + 17.0 * taken(round, 6.0, 6.0)[0];
        for done in built("alone", &body, &[[20.0, -11.5, 12.0]], round, 6.0) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-5, "alone {round}: {v} vs {truth}");
        }
    }
}

/// A window that only just cuts the boss: one flat face, its back, bounds it on both sides of the
/// foot. A round under its ceiling ends there, one over it is refused by name, where it came out
/// 3.7 mm3 short without a word.
#[test]
fn a_boss_foot_round_over_a_window_with_one_flat_side_is_refused() {
    let whole = boss_on_disc(0.0, 0.0);
    let window = block([19.99, -3.0, 7.0], [50.0, 6.0, 8.0]);
    let body = cut(&whole, &window);
    let foot = boss_foot_edges(&body);
    for proofs in MODES {
        let settings = Settings::new().with_proofs(proofs);
        let round = |b: &Brep, edges: &[EdgeId], r: f64| {
            blended(b, &[round_ask(edges.to_vec(), r)], &settings)
        };
        let low = round(&body, &foot, 2.0).unwrap();
        sound("one flat side", &low.done.body);
        let first = round(&whole, &boss_foot_edges(&whole), 2.0).unwrap();
        let (v, truth) = (vol(&low.done.body), vol(&cut(&first.done.body, &window)));
        assert!((v - truth).abs() < 1e-4, "{proofs:?}: {v} vs {truth}");
        assert!(matches!(
            round(&body, &foot, 6.0),
            Err(InsertError::BesideOpening { .. })
        ));
    }
}

/// A slot in the plate alone, up to the wall's foot: nothing of it stands over the foot, and the
/// round ends on the slot's walls.
#[test]
fn a_foot_round_ends_at_a_slot_in_the_plate_alone() {
    let body = cut(
        &wall_on_plate(),
        &block([20.0, -3.0, 7.0], [30.0, 6.0, 5.0]),
    );
    for round in [true, false] {
        let truth = vol(&body) + 34.0 * taken(round, 6.0, 6.0)[0];
        for done in built("plate", &body, &foot_pieces(&[[-3.0, 3.0]]), round, 6.0) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-5, "plate {round}: {v} vs {truth}");
        }
    }
}

/// A channel `wide` between two walls 5 thick on a floor at z 5, 40 long: its feet run along y at x 0
/// and `wide`.
fn channel(wide: f64) -> Brep {
    cut(
        &block([-5.0, -20.0, 0.0], [wide + 10.0, 40.0, 20.0]),
        &block([0.0, -30.0, 5.0], [wide, 60.0, 20.0]),
    )
}

/// A bore of radius 20 in a block, blind at z 12, its seam `deg` round from x: its foot is
/// [`boss_foot_edges`].
fn cup(deg: f64) -> Brep {
    let a = deg.to_radians();
    let f = frame(
        [0.0, 0.0, 12.0],
        [0.0, 0.0, 1.0],
        [fmath::cos(a), fmath::sin(a), 0.0],
    );
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(20.0), mm(40.0), cx).unwrap().body);
    cut(&block([-45.0, -45.0, 0.0], [90.0, 90.0, 45.0]), &bore)
}

/// The edges of `b` along y at the height `z` and at one of `xs`.
fn feet_along_y(b: &Brep, xs: &[f64], z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [0.0, 0.5, 1.0].iter().all(|t| {
                let p = curve.point(interval.evaluate(*t));
                (p.z - z).abs() < 1e-6 && xs.iter().any(|x| (p.x - x).abs() < 1e-6)
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// What is wrong with the blend of `edges`, in both modes: refused, or off the volume `truth`. An
/// unsound body fails at once.
fn faults(
    case: &str,
    body: &Brep,
    edges: &[EdgeId],
    (round, size): (bool, f64),
    truth: f64,
) -> Vec<String> {
    let case = format!("{case} {} {size}", if round { "round" } else { "chamfer" });
    let mut out = Vec::new();
    for proofs in MODES {
        let settings = Settings::new().with_proofs(proofs);
        match blended(body, &[asked(edges.to_vec(), round, size)], &settings) {
            Err(e) => out.push(format!("{case} {proofs:?}: {e:?}")),
            Ok(done) => {
                sound(&case, &done.done.body);
                let v = vol(&done.done.body) - truth;
                if v.abs() > 1e-5 {
                    out.push(format!("{case} {proofs:?}: off by {v}"));
                }
            }
        }
    }
    out
}

/// The windows through one wall of a channel, each its span of y and its height.
type Windows<'a> = &'a [[f64; 3]];

/// The foot blend of a channel's wall goes on over the windows in that wall and ends there with them:
/// the blend of the foot across the channel is left alone, however near, and so is the wall across
/// where nobody picked its foot. Each foot is a whole blend less what its own windows take.
#[test]
fn a_blend_over_a_window_leaves_the_foot_across_the_channel_alone() {
    let one: Windows<'_> = &[[-2.0, 2.0, 1.0]];
    let low: Windows<'_> = &[[-9.0, 3.0, 2.0]];
    let two: Windows<'_> = &[[-14.0, -9.0, 2.0], [4.0, 16.0, 1.0]];
    let mut out = Vec::new();
    for (case, wide, [left, right], picked, sizes) in [
        (
            "one window",
            20.0,
            [&[][..], one],
            &[0.0, 20.0][..],
            &[3.0, 5.0, 8.0][..],
        ),
        (
            "rails a hair apart",
            20.0,
            [&[], one],
            &[0.0, 20.0],
            &[9.999],
        ),
        ("windows across", 20.0, [one, one], &[0.0, 20.0], &[8.0]),
        ("windows beside", 20.0, [low, two], &[0.0, 20.0], &[5.0]),
        ("wall across", 9.0, [&[], one], &[9.0], &[8.0]),
    ] {
        let mut body = channel(wide);
        for (x, windows) in [(-10.0, left), (wide - 5.0, right)] {
            for [y0, y1, h] in windows {
                body = cut(&body, &block([x, *y0, 5.0], [15.0, y1 - y0, *h]));
            }
        }
        let edges = feet_along_y(&body, picked, 5.0);
        for (&size, round) in sizes.iter().flat_map(|s| [(s, true), (s, false)]) {
            let mut truth = vol(&body);
            for (x, windows) in [(0.0, left), (wide, right)] {
                if picked.contains(&x) {
                    truth += 40.0 * taken(round, size, size)[0];
                    for [y0, y1, h] in windows {
                        truth -= (y1 - y0) * taken(round, size, *h)[0];
                    }
                }
            }
            out.extend(faults(case, &body, &edges, (round, size), truth));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// The same where the opening comes out at the back of its wall: through a wall 1 thick between two
/// channels the window goes on into the next one, whose far foot it leaves alone. The feet either side
/// of the wall are parted by it alike.
#[test]
fn a_blend_over_a_window_in_a_thin_wall_leaves_the_next_channel_alone() {
    let wall = block([20.0, -20.0, 5.0], [1.0, 40.0, 15.0]);
    let window = block([15.0, -2.0, 5.0], [10.0, 4.0, 1.0]);
    let body = cut(&union(&channel(31.0), &wall), &window);
    let mut out = Vec::new();
    for (case, picked, parted) in [
        ("both sides", &[0.0, 20.0, 21.0, 31.0][..], 2.0),
        ("one side", &[0.0, 20.0, 31.0], 1.0),
    ] {
        let edges = feet_along_y(&body, picked, 5.0);
        for round in [true, false] {
            let added = 40.0 * picked.len() as f64 * taken(round, 4.9, 4.9)[0]
                - 4.0 * parted * taken(round, 4.9, 1.0)[0];
            out.extend(faults(
                case,
                &body,
                &edges,
                (round, 4.9),
                vol(&body) + added,
            ));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// Round feet: in a cup, whose foot is one circle, the blend across from the window is the same blend,
/// and in a ring round a boss it is that of the other foot. Each is the whole blend with the window cut
/// after it, wherever the cup's seam lies: in the window, on its wall, beside it and across from it.
#[test]
fn a_blend_over_a_window_in_a_round_wall_is_whole_across_from_it() {
    let mut out = Vec::new();
    let mut hold = |case: &str, whole: &Brep, win: &Brep, sizes: &[f64]| {
        let foot = |b: &Brep| {
            let mut out = boss_foot_edges(b);
            out.extend(circle_edges(b, 32.0));
            out
        };
        let body = cut(whole, win);
        for (&size, round) in sizes.iter().flat_map(|s| [(s, true), (s, false)]) {
            let first =
                blended(whole, &[asked(foot(whole), round, size)], &Settings::new()).unwrap();
            let truth = cut_after(case, (whole, &first.done.body), win);
            out.extend(faults(case, &body, &foot(&body), (round, size), truth));
        }
    };
    let win = block([0.0, -10.0, 12.0], [50.0, 20.0, 3.0]);
    for (deg, sizes) in [
        (0.0, &[4.0, 6.0, 9.0][..]),
        (30.0, &[6.0]),
        (75.0, &[6.0]),
        (180.0, &[6.0]),
    ] {
        hold(&format!("cup, seam {deg}"), &cup(deg), &win, sizes);
    }
    // the window so wide that the blend's rails at its two walls all but meet those across
    let wide = block([0.0, -13.99, 12.0], [50.0, 27.98, 2.0]);
    hold("cup, wide window", &cup(180.0), &wide, &[6.0]);
    // a ring 12 wide, whose two feet leave 0.2 between them: the window ends on the middle of that
    let upright = |z, r, h| cylinder([0.0, 0.0, z], [0.0, 0.0, 1.0], r, h);
    let ring = union(
        &cut(&upright(0.0, 45.0, 40.0), &upright(12.0, 32.0, 40.0)),
        &upright(12.0, 20.0, 25.0),
    );
    let middle = upright(0.0, 26.0, 60.0);
    let in_boss = crate::sc::common(&block([5.0, -5.0, 12.0], [25.0, 10.0, 2.0]), &middle);
    hold("ring, window in the boss", &ring, &in_boss, &[5.9]);
    let in_wall = cut(&block([5.0, -5.0, 12.0], [50.0, 10.0, 2.0]), &middle);
    hold("ring, window in its wall", &ring, &in_wall, &[5.9]);
    assert!(out.is_empty(), "{out:#?}");
}

/// The same bodies turned and 2 m out: the blend across is told from the window's there too.
#[test]
fn a_blend_over_a_window_leaves_the_blend_across_alone_far_from_the_origin() {
    use scx_num::vector3d::{Point3, Vec3};
    let turn =
        scx_num::math::Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let affine = scx_num::math::Affine::translation(Vec3::new(1000.0, -2000.0, 500.0)) * turn;
    let map = scx_testkit::relations::Map {
        name: "far",
        affine,
        scale: 1.0,
    };
    let moved = |b: &Brep| scx_testkit::relations::moved(b, &map).unwrap();
    // where the middle of an edge comes to lie
    let middle = |b: &Brep, e: EdgeId| {
        let scx_brep::EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
            panic!("a foot is a curve");
        };
        let p = affine.apply(curve.point(interval.evaluate(0.5)));
        [p.x, p.y, p.z]
    };
    let channel = channel(20.0);
    let channel_win = block([10.0, -2.0, 5.0], [20.0, 4.0, 1.0]);
    let cup_win = block([0.0, -10.0, 12.0], [50.0, 20.0, 3.0]);
    let along: fn(&Brep) -> Vec<EdgeId> = |b| feet_along_y(b, &[0.0, 20.0], 5.0);
    let mut out = Vec::new();
    for (case, whole, win, foot, size) in [
        ("channel", channel, &channel_win, along, 8.0),
        ("cup", cup(180.0), &cup_win, boss_foot_edges, 6.0),
    ] {
        let body = cut(&whole, win);
        let far = moved(&body);
        let at: Vec<[f64; 3]> = foot(&body).iter().map(|e| middle(&body, *e)).collect();
        let edges = edges_at(&far, &at);
        for round in [true, false] {
            let first = blended(
                &whole,
                &[asked(foot(&whole), round, size)],
                &Settings::new(),
            )
            .unwrap();
            let truth = cut_after(case, (&whole, &first.done.body), win);
            out.extend(faults(case, &far, &edges, (round, size), truth));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// Windows of other shapes in a channel: walls that lean in or out, a ceiling that leans, one in two
/// flats, one that goes on into the floor, whose own end closes it, and one that slants through the
/// wall, whose blend ends farther along it at one side than at the other.
#[test]
fn windows_of_other_shapes_leave_the_foot_across_the_channel_alone() {
    let through = |points: &[[f64; 2]]| {
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        crate::sc::extrude_in(&f, polygon(points), vec![], 10.0, 30.0)
    };
    let whole = channel(20.0);
    let feet = |b: &Brep| feet_along_y(b, &[0.0, 20.0], 5.0);
    let mut out = Vec::new();
    for (case, win) in [
        (
            "walls lean in",
            through(&[[-3.0, 5.0], [3.0, 5.0], [2.0, 6.5], [-2.0, 6.5]]),
        ),
        (
            "walls lean out",
            through(&[[-2.0, 5.0], [2.0, 5.0], [3.0, 6.5], [-3.0, 6.5]]),
        ),
        (
            "ceiling leans",
            through(&[[-3.0, 5.0], [3.0, 5.0], [3.0, 7.0], [-3.0, 6.0]]),
        ),
        (
            "gabled",
            through(&[[-3.0, 5.0], [3.0, 5.0], [3.0, 6.0], [0.0, 7.0], [-3.0, 6.0]]),
        ),
        ("into the floor", block([10.0, -2.0, 4.0], [20.0, 4.0, 2.0])),
        // each takes its own width of the blend before it, and nothing of the one across
        (
            "a narrow one across from it",
            union(
                &block([10.0, -3.0, 5.0], [20.0, 6.0, 1.0]),
                &block([-10.0, -1.0, 5.0], [20.0, 2.0, 2.0]),
            ),
        ),
        // slanting through the wall, its end in the channel along the foot
        (
            "slanting",
            crate::sc::extrude_in(
                &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
                polygon(&[[11.0, -9.0], [30.0, 10.0], [30.0, 14.0], [11.0, -5.0]]),
                vec![],
                5.0,
                6.0,
            ),
        ),
    ] {
        let body = cut(&whole, &win);
        for round in [true, false] {
            let first =
                blended(&whole, &[asked(feet(&whole), round, 8.9)], &Settings::new()).unwrap();
            let truth = cut_after(case, (&whole, &first.done.body), &win);
            out.extend(faults(case, &body, &feet(&body), (round, 8.9), truth));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A slot in a shelf's front edge: a blend of that edge takes material alone, and what is filled and
/// cut again is the slot, not the blend in the corner over the shelf.
#[test]
fn a_blend_across_a_slot_leaves_the_corner_over_it_alone() {
    // a shelf 4 deep at z 20, a wall behind it and a ceiling at z 28
    let whole = cut(
        &block([0.0; 3], [60.0, 30.0, 40.0]),
        &block([-1.0, -1.0, 20.0], [62.0, 5.0, 8.0]),
    );
    let body = cut(&whole, &block([29.0, -1.0, 19.0], [2.0, 5.0, 1.0]));
    let mut edges = edges_at(&body, &[LEFT, RIGHT]);
    edges.push(edge_at(&body, [30.0, 4.0, 28.0]));
    let mut out = Vec::new();
    for round in [true, false] {
        // the corner gains what the whole edge loses, of which the slot has taken its share
        let truth = vol(&body) + 2.0 * taken(round, 3.0, 1.0)[0];
        out.extend(faults("shelf", &body, &edges, (round, 3.0), truth));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// `b` with its straight edge from `a` to `c` cut in `n` equal pieces.
fn in_pieces(b: &Brep, a: [f64; 3], c: [f64; 3], n: u32) -> Brep {
    let at = |i: f64| [0, 1, 2].map(|k| a[k] + (c[k] - a[k]) * i / f64::from(n));
    (1..n).rev().fold(b.clone(), |b, i| {
        // the piece not cut yet runs from `a` to the place `i + 1`
        let e = edge_at(&b, at(0.5 * f64::from(i + 1)));
        let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
            b.edge(e).map(scx_brep::Edge::shape)
        else {
            panic!("no curve")
        };
        let [x, y, z] = at(f64::from(i));
        let p = scx_num::vector3d::Point3::new(x, y, z);
        let (from, to) = (curve.point(interval.min()), curve.point(interval.max()));
        let t = interval.evaluate(p.distance(from) / to.distance(from));
        with_cx(|cx| scx_local::split_edge(&b, e, t, cx).unwrap().done.body)
    })
}

/// The window open at the wall's end, from y 14 on, 3 high over the foot.
fn end_window() -> Brep {
    block([0.0, 14.0, 7.0], [50.0, 6.0, 8.0])
}

/// The foot blend of 6 of the wall whose window is open at its end is refused, whatever else stands
/// on the plate and however the window's borders are cut up: an end on its wall would leave out the
/// strip over the ceiling, 4.69 mm3 of a round and 27 of a chamfer.
fn end_window_refused(case: &str, body: &Brep) {
    for round in [true, false] {
        for proofs in MODES {
            let got = blended(
                body,
                &[asked(edges_at(body, &[[20.0, -3.0, 12.0]]), round, 6.0)],
                &Settings::new().with_proofs(proofs),
            );
            assert!(
                matches!(got, Err(InsertError::BesideOpening { .. })),
                "{case} {round} {proofs:?}: {:?} beside {}",
                got.map(|d| vol(&d.done.body) - vol(body)),
                34.0 * taken(round, 6.0, 6.0)[0]
            );
        }
    }
}

/// A block farther on along the plate, its foot in line with the picked one, is no piece of the edge
/// across the window.
#[test]
fn a_foot_in_line_past_the_wall_s_end_is_no_piece_across_the_window() {
    let body = cut(&wall_on_plate(), &end_window());
    end_window_refused("alone", &body);
    let other = block([-5.0, 28.0, 12.0], [25.0, 6.0, 20.0]);
    end_window_refused("a block ahead", &union(&body, &other));
}

/// A piece picked alone still ends on the window's wall where a block stands ahead in line with it.
#[test]
fn a_piece_alone_ends_on_the_window_s_wall_with_a_foot_in_line_ahead() {
    let mid = cut(&wall_on_plate(), &block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]));
    let body = union(&mid, &block([-5.0, 28.0, 12.0], [25.0, 6.0, 20.0]));
    for round in [true, false] {
        let truth = vol(&body) + 17.0 * taken(round, 6.0, 6.0)[0];
        for done in built("block ahead", &body, &[[20.0, -11.5, 12.0]], round, 6.0) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-5, "{round}: {v} vs {truth}");
        }
    }
}

/// A window open at the wall's end under a quarter arch: one rises from its jamb, level with it
/// there, and looks back at the edge only farther on; one falls from over the blend to 2 over the
/// foot at the wall's end.
#[test]
fn an_arch_over_an_open_window_is_its_ceiling() {
    let q = core::f64::consts::FRAC_PI_2;
    let line = crate::sc::line;
    let rising = vec![
        line([14.0, 7.0], [20.0, 7.0]),
        line([20.0, 7.0], [20.0, 20.0]),
        crate::sc::arc([20.0, 14.0], 6.0, q, q),
        line([14.0, 14.0], [14.0, 7.0]),
    ];
    let falling = vec![
        line([14.0, 7.0], [20.0, 7.0]),
        line([20.0, 7.0], [20.0, 14.0]),
        crate::sc::arc([14.0, 14.0], 6.0, 0.0, q),
        line([14.0, 20.0], [14.0, 7.0]),
    ];
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for (case, ring) in [("rising", rising), ("falling", falling)] {
        let window = crate::sc::extrude_in(&f, ring, vec![], 0.0, 50.0);
        end_window_refused(case, &cut(&wall_on_plate(), &window));
    }
}

/// An arch that sags between its ends over an open window: its lowest point, 0.04 under the top of a
/// blend of 6, lies between the places its border is read at. The strip over it is wider than the
/// resolution, 0.00013 for a round. Raised to 0.02 over that top it is no ceiling, and the blend ends
/// on the window's wall.
#[test]
fn an_arch_that_sags_between_its_ends_is_a_ceiling_at_its_lowest_point() {
    let (a0, r) = (-0.48_f64, 5.0);
    let mid = 14.0 - r * fmath::sin(a0);
    let a1 = fmath::asin((20.0 - mid) / r);
    let sagging = |bottom: f64| {
        let centre = [mid, bottom + r];
        let at = |a: f64| [mid + r * fmath::sin(a), bottom + r - r * fmath::cos(a)];
        let line = crate::sc::line;
        let ring = vec![
            line([14.0, 7.0], [20.0, 7.0]),
            line([20.0, 7.0], at(a1)),
            crate::sc::arc(centre, r, a1 - core::f64::consts::FRAC_PI_2, a0 - a1),
            line(at(a0), [14.0, 7.0]),
        ];
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        cut(
            &wall_on_plate(),
            &crate::sc::extrude_in(&f, ring, vec![], 0.0, 50.0),
        )
    };
    end_window_refused("sagging", &sagging(17.96));
    let clear = sagging(18.02);
    for round in [true, false] {
        let truth = vol(&clear) + 34.0 * taken(round, 6.0, 6.0)[0];
        for done in built("clear", &clear, &[[20.0, -3.0, 12.0]], round, 6.0) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-5, "{round}: {v} vs {truth}");
        }
    }
}

/// A flat ceiling so little under a round's top that the strip over it is thinner than the resolution
/// is none: the round ends on the window's wall, sound. On that wall it lies at most ten resolutions
/// under the top, for the strip's two edges there overlap in the next place under it; farther on only
/// the strip's width counts. Lower, and under a chamfer, whose strip is as wide as it is high, it is
/// refused.
#[test]
fn a_ceiling_a_hair_under_a_round_s_top_is_none() {
    let foot = [[20.0, -3.0, 12.0]];
    let window = |r: f64, d: f64, y: f64| block([0.0, 14.0, 7.0], [50.0, y, 5.0 + r - d]);
    let refused = |case: &str, body: &Brep, round: bool, r: f64| {
        for proofs in MODES {
            let got = blended(
                body,
                &[asked(edges_at(body, &foot), round, r)],
                &Settings::new().with_proofs(proofs),
            );
            assert!(
                matches!(got, Err(InsertError::BesideOpening { .. })),
                "{case} {round} {r} {proofs:?}: {:?}",
                got.map(|d| vol(&d.done.body))
            );
        }
    };
    let right = |case: &str, body: &Brep, r: f64| {
        let truth = vol(body) + 34.0 * taken(true, r, r)[0];
        for done in built(case, body, &foot, true, r) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-5, "{case} {r}: {v} vs {truth}");
        }
    };
    for r in [0.5, 3.0, 10.0] {
        // to the wall's end, and with a last jamb as thin as the resolution
        for y in [6.0, 5.99999] {
            for d in [1.1e-5, 5e-5, 9.5e-5, 9.9e-5, 1e-4] {
                right(
                    &format!("{d} {y}"),
                    &cut(&wall_on_plate(), &window(r, d, y)),
                    r,
                );
            }
            for d in [1e-4 + 1e-14, 1.01e-4, 1e-3] {
                let body = cut(&wall_on_plate(), &window(r, d, y));
                refused(&format!("{d} {y}"), &body, true, r);
            }
        }
        for d in [1.1e-5, 5e-5, 9.9e-5, 1e-4] {
            let body = cut(&wall_on_plate(), &window(r, d, 6.0));
            refused("chamfer", &body, false, r);
        }
    }
    let stepped = |near: f64, far: f64| {
        let part = cut(&wall_on_plate(), &window(3.0, near, 3.0));
        cut(&part, &block([0.0, 17.0, 7.0], [50.0, 3.0, 8.0 - far]))
    };
    right("a lower one farther on, thin", &stepped(5e-5, 1e-3), 3.0);
    refused(
        "a lower one farther on, wide",
        &stepped(5e-5, 0.01),
        true,
        3.0,
    );
    refused("a higher one farther on", &stepped(1e-3, 5e-5), true, 3.0);
}

/// A window's floor a millionth to a resolution over the foot moves the pieces' ends by as much, and
/// what the rail leans by it is no height at the far piece's end: a round under the ceiling builds.
#[test]
fn a_floor_a_hair_over_the_foot_is_the_foot() {
    let whole = wall_on_plate();
    let at = foot_pieces(&[[-3.0, 3.0]]);
    for z in [12.000001, 12.00001] {
        let window = block([0.0, -3.0, z], [50.0, 6.0, 15.0 - z]);
        let body = cut(&whole, &window);
        let truth = vol(&body) + 34.0 * taken(true, 2.0, 2.0)[0];
        for done in built("floor", &body, &at, true, 2.0) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 2e-5, "{z}: {v} vs {truth}");
        }
    }
}

/// A window that takes most of a boss's foot leads on round it, though its far jamb lies back of the
/// near one: under its ceiling the piece left ends on its walls, and a blend higher than it is refused,
/// never short by the strip over it.
#[test]
fn a_window_most_of_the_way_round_a_boss_is_one_opening() {
    let whole = boss_on_disc(0.0, 0.0);
    for x in [-16.0, -5.0, 5.0, 12.0] {
        let window = block([x, -60.0, 12.0], [120.0, 120.0, 3.0]);
        let body = cut(&whole, &window);
        let foot = boss_foot_edges(&body);
        for round in [true, false] {
            for proofs in MODES {
                let case = format!("{x} {round} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let low = blended(&body, &[asked(foot.clone(), round, 2.5)], &settings).unwrap();
                let first = blended(
                    &whole,
                    &[asked(boss_foot_edges(&whole), round, 2.5)],
                    &settings,
                );
                let (v, truth) = (
                    vol(&low.done.body),
                    vol(&cut(&first.unwrap().done.body, &window)),
                );
                assert!((v - truth).abs() < 1e-5, "{case}: {v} vs {truth}");
                let high = blended(&body, &[asked(foot.clone(), round, 6.0)], &settings);
                assert!(
                    high.is_err(),
                    "{case}: {:?}",
                    high.map(|d| vol(&d.done.body))
                );
            }
        }
    }
}

/// The window's upright border in 18 pieces is the same window.
#[test]
fn a_window_whose_border_is_cut_in_pieces_is_the_same_window() {
    let body = cut(&wall_on_plate(), &end_window());
    let pieces = in_pieces(&body, [20.0, 14.0, 12.0], [20.0, 14.0, 15.0], 18);
    assert_eq!(pieces.edges().count(), body.edges().count() + 17);
    end_window_refused("18 pieces", &pieces);
}

/// A piece picked alone would end on the window's wall, but where that wall's border is cut in pieces
/// the ordinary blend does not run over the ceiling past them: refused by name, never a body with a
/// part left out.
#[test]
fn a_piece_alone_at_a_border_cut_in_pieces_is_refused_by_its_name() {
    let mid = cut(&wall_on_plate(), &block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]));
    let body = in_pieces(&mid, [20.0, -3.0, 12.0], [20.0, -3.0, 15.0], 18);
    for round in [true, false] {
        for proofs in MODES {
            let got = blended(
                &body,
                &[asked(edges_at(&body, &[[20.0, -11.5, 12.0]]), round, 6.0)],
                &Settings::new().with_proofs(proofs),
            );
            assert!(
                matches!(
                    got,
                    Err(InsertError::Geom {
                        cause: scx_blend::GeomError::OverflowsSideEdge { .. },
                        ..
                    })
                ),
                "{round} {proofs:?}: {:?}",
                got.map(|d| vol(&d.done.body))
            );
        }
    }
}

/// Under a window's ceiling each piece ends on its own wall, though the wall across leans over the
/// foot, where the body is that of the blend first and the window after it; and though the window is
/// asked 1e-5 deep into the plate, a step as low as the resolution.
#[test]
fn pieces_under_a_ceiling_end_on_walls_that_lean_over_the_foot() {
    let whole = wall_on_plate();
    let point = window_from_front(&[[-3.0, 7.0], [3.0, 7.0], [-3.0, 17.0]]);
    let walls_in = window_from_front(&[[-4.0, 7.0], [4.0, 7.0], [2.0, 15.0], [-2.0, 15.0]]);
    let step = block([0.0, -3.0, 11.99999], [50.0, 6.0, 3.00001]);
    for (case, window, gap, sizes) in [
        ("point", &point, [-3.0, 0.0], &[1.5, 3.5][..]),
        ("walls in", &walls_in, [-2.75, 2.75], &[1.5, 2.5]),
        ("step", &step, [-3.0, 3.0], &[2.0]),
    ] {
        let body = cut(&whole, window);
        for &r in sizes {
            for round in [true, false] {
                let truth = if case == "step" {
                    // not by the cut after the blend, which keeps the step under the blend alone
                    vol(&body) + 34.0 * taken(round, r, r)[0]
                } else {
                    let [first, _] = built(case, &whole, &[[20.0, 0.0, 12.0]], round, r);
                    vol(&cut(&first.done.body, window))
                };
                for done in built(case, &body, &foot_pieces(&[gap]), round, r) {
                    let v = vol(&done.done.body);
                    assert!(
                        (v - truth).abs() < 1e-5,
                        "{case} {round} {r}: {v} vs {truth}"
                    );
                }
            }
        }
    }
}

/// A wall that only touches a boss's foot opens nothing in it: where the plate ends in the plane
/// tangent to the boss, at the foot's own seam or beside it, the blend runs round the whole foot and
/// ends flush with that plane. At each height it is a disk less the cap past the wall: the mean of
/// the whole disk and of the strip between two such walls.
#[test]
fn a_wall_that_touches_a_boss_at_its_foot_opens_nothing() {
    let r0 = 3.0_f64;
    for deg in [0.0_f64, 90.0, 180.0] {
        let a = deg.to_radians();
        let f = frame(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [fmath::cos(a), fmath::sin(a), 0.0],
        );
        let boss = with_cx(|cx| scx_make::cylinder(&f, mm(r0), mm(17.0), cx).unwrap().body);
        let body = union(&block([-9.0, -6.0, -9.0], [12.0, 12.0, 9.0]), &boss);
        let foot: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let m = curve.point(interval.evaluate(0.5));
                (fmath::hypot(m.x, m.y) - r0).abs() < 1e-6 && m.z.abs() < 1e-6
            })
            .map(scx_brep::Edge::id)
            .collect();
        for (round, size) in [(false, 0.75), (true, 2.0)] {
            // at each height the disk of radius r less the cap past the wall, over the boss's own disk
            let n = 20_000;
            let mut truth = 12.0 * 12.0 * 9.0 + 17.0 * core::f64::consts::PI * r0 * r0;
            for i in 0..n {
                let t = (f64::from(i) + 0.5) / f64::from(n) * core::f64::consts::FRAC_PI_2;
                let (s, c) = (fmath::sin(t), fmath::cos(t));
                // both sections by one angle, the height from the plate up
                let (r, dz) = if round {
                    (r0 + size - size * s, size * s)
                } else {
                    (r0 + size * c * c, size * 2.0 * s * c)
                };
                let strip = r0 * (r * r - r0 * r0).sqrt() + r * r * fmath::asin(r0 / r);
                let area = 0.5 * core::f64::consts::PI * r * r + strip;
                truth +=
                    (area - core::f64::consts::PI * r0 * r0) * dz * core::f64::consts::FRAC_PI_2
                        / f64::from(n);
            }
            // the whole foot, and each arc of it alone, which the blend follows round
            let alone = foot.iter().map(|e| vec![*e]);
            for picks in alone.chain([foot.clone()]) {
                for proofs in MODES {
                    let case = format!("{deg} {round} {proofs:?} {picks:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let done = blended(&body, &[asked(picks.clone(), round, size)], &settings)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    sound(&case, &done.done.body);
                    let v = vol(&done.done.body);
                    assert!((v - truth).abs() < 1e-5, "{case}: {v} vs {truth}");
                }
            }
        }
    }
}

/// What a body's circle edges are written as ([`arcs_as`]), nothing else of it changed.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Held {
    /// The rational splines they are exactly.
    Splines,
    /// Cubics of so many pieces through them, as files that know no weights hold an arc: of 24 pieces
    /// 1e-7 off the arcs of radius 20 here, of 13 some 4e-6: more than the 2.5e-6 within which
    /// a curve is read as an arc, and less than the resolution.
    Cubics(u32),
    /// Ellipses of two equal axes.
    Ellipses,
}

/// `body` with the edges `to` gives a curve for on that curve, and its pcurves written again.
fn rewritten(
    body: &Brep,
    to: impl Fn(&scx_brep::Edge) -> Option<(scx_curve::Curve, scx_num::extent1d::Extent1d)>,
) -> Brep {
    let doc = Document::with_resolution(body.resolution());
    let mut draft = body.edit();
    for e in body.edges() {
        if let Some((curve, interval)) = to(&e) {
            draft.edge_mut(e.id()).unwrap().shape = scx_brep::EdgeShape::Curve { curve, interval };
        }
    }
    for f in body.faces() {
        let (budget, stop) = (&mut scx_num::budget::Budget::unlimited(), &Stop::new());
        draft
            .write_pcurves_fitting(f.id(), &doc, Proofs::Prove, budget, stop)
            .unwrap();
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The cubic over `knots` with these `poles`, and its interval.
fn cubic(
    knots: Vec<f64>,
    poles: &[scx_num::vector3d::Point3],
) -> (scx_curve::Curve, scx_num::extent1d::Extent1d) {
    let poles = poles.iter().map(|p| [p.x, p.y, p.z]).collect();
    let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
    let n = scx_nurbs::NurbsCurve::new(knots, poles, None).unwrap();
    let over = n.domain();
    (scx_curve::Curve::Nurbs(std::sync::Arc::new(n)), over)
}

/// `body` with its circle edges written as `held`.
fn arcs_as(body: &Brep, held: Held) -> Brep {
    use scx_curve::{Curve, Ellipse};
    rewritten(body, |e| {
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let Curve::Circle(c) = curve else { return None };
        Some(match held {
            Held::Splines => {
                let n = curve.nurbs_over(*interval).unwrap();
                let over = n.domain();
                (Curve::Nurbs(std::sync::Arc::new(n)), over)
            }
            Held::Ellipses => {
                let same = Ellipse::new(*c.frame(), c.radius(), c.radius(), c.sense()).unwrap();
                (Curve::Ellipse(same), *interval)
            }
            Held::Cubics(n) => {
                let first = interval.min();
                let step = interval.length() / f64::from(n);
                let arm = 4.0 / 3.0 * fmath::tan(0.25 * step);
                let ahead = |t: f64| {
                    (curve.point(t + core::f64::consts::FRAC_PI_2) - c.frame().origin()) * arm
                };
                let mut poles = vec![curve.point(first)];
                let mut knots = vec![first; 4];
                for i in 0..n {
                    let (a, b) = (first + step * f64::from(i), first + step * f64::from(i + 1));
                    poles.extend([curve.point(a) + ahead(a), curve.point(b) - ahead(b)]);
                    if i + 1 < n {
                        knots.extend([b; 2]);
                    }
                }
                poles.push(curve.point(interval.max()));
                knots.extend([interval.max(); 4]);
                cubic(knots, &poles)
            }
        })
    })
}

/// The edges of `b` at height `z` along the circle of radius `r` about the z axis.
fn ring_edges(b: &Brep, r: f64, z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8].iter().all(|t| {
                let p = curve.point(interval.evaluate(*t));
                (fmath::hypot(p.x, p.y) - r).abs() < 1e-3 && (p.z - z).abs() < 1e-3
            }),
            scx_brep::EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// A circle that is blended: its radius, its height, and the round or chamfer with its size.
type Along = (f64, f64, (bool, f64));

/// The volume of `b` blended along the ring, or why it is refused.
fn along(b: &Brep, (r, z, (round, size)): Along, s: &Settings) -> Result<f64, InsertError> {
    let picks = ring_edges(b, r, z);
    assert!(!picks.is_empty(), "no edge is picked");
    let done = blended(b, &[asked(picks, round, size)], s)?.done.body;
    sound("blended", &done);
    Ok(vol(&done))
}

/// The truth: the `whole`, with nothing cut from it and its arcs true circles, blended along the ring
/// and `tool` cut from it after.
fn blend_then_cut(whole: &Brep, tool: &Brep, (r, z, (round, size)): Along) -> f64 {
    let ask = [asked(ring_edges(whole, r, z), round, size)];
    let first = blended(whole, &ask, &Settings::new()).unwrap();
    vol(&cut(&first.done.body, tool))
}

/// A disc of radius 20 and height 10, its seam a quarter round from x; the slot across its rim there.
fn rim_and_slot() -> (Brep, Brep) {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let disc = with_cx(|cx| scx_make::cylinder(&f, mm(20.0), mm(10.0), cx).unwrap().body);
    (disc, block([12.0, -1.0, 9.0], [20.0, 2.0, 5.0]))
}

/// The window 6 wide in the boss's wall at x 20, from under the disc to 3 over the boss's foot.
fn window_through() -> Brep {
    block([0.0, -3.0, -1.0], [50.0, 6.0, 16.0])
}

/// One arc left of a rim by a slot 1 deep is one blend of 2 across it, however the arc is held.
#[test]
fn a_rim_s_arc_held_as_another_curve_is_one_blend_across_a_shallow_slot() {
    let (disc, slot) = rim_and_slot();
    let body = cut(&disc, &slot);
    let mut wrong = Vec::new();
    for (held, ask) in [
        (Held::Splines, (true, 2.0)),
        (Held::Cubics(24), (false, 2.0)),
        (Held::Cubics(13), (true, 2.0)),
        (Held::Ellipses, (true, 2.0)),
    ] {
        let ring = (20.0, 10.0, ask);
        let truth = blend_then_cut(&disc, &slot, ring);
        match along(&arcs_as(&body, held), ring, &Settings::new()) {
            Ok(v) if (v - truth).abs() < 1e-4 => {}
            got => wrong.push(format!("{held:?}: {got:?} for {truth}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Two arcs across a slot through the whole disc, the seam at the end of neither.
#[test]
fn two_spline_arcs_across_a_shallow_slot_are_one_blend() {
    let (disc, _) = rim_and_slot();
    let slot = block([-30.0, -1.0, 9.0], [60.0, 2.0, 5.0]);
    let ring = (20.0, 10.0, (true, 2.0));
    let body = arcs_as(&cut(&disc, &slot), Held::Splines);
    let truth = blend_then_cut(&disc, &slot, ring);
    let v = along(&body, ring, &Settings::new()).unwrap();
    assert!((v - truth).abs() < 1e-4, "{v} for {truth}");
}

/// A boss's foot held as a spline goes on over a window 3 high beside it, as the circle does.
#[test]
fn a_spline_foot_s_blend_goes_on_over_a_window() {
    let (whole, win) = (
        boss_on_disc(0.0, 0.0),
        block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]),
    );
    let ring = (20.0, 12.0, (false, 6.0));
    let body = arcs_as(&cut(&whole, &win), Held::Splines);
    let truth = blend_then_cut(&whole, &win, ring);
    let v = along(&body, ring, &Settings::new()).unwrap();
    assert!((v - truth).abs() < 1e-4, "{v} for {truth}");
}

/// Beside a window through the disc a round of 6 on a foot held as another curve is the circle's, also
/// a hair off it and with geometry promotion off: what the foot lies on is told by its two faces. It
/// never ends on the window's walls and leaves out what goes on over it.
#[test]
fn a_round_on_a_foot_held_as_another_curve_goes_on_over_a_window_through_the_disc() {
    let (whole, win) = (boss_on_disc(0.0, 0.0), window_through());
    let ring = (20.0, 12.0, (true, 6.0));
    let truth = blend_then_cut(&whole, &win, ring);
    let body = cut(&whole, &win);
    let held = [Held::Splines, Held::Cubics(13), Held::Ellipses];
    let bodies = held.map(|h| (format!("{h:?}"), arcs_as(&body, h)));
    for (case, body) in bodies.iter().chain([&("circles".to_owned(), body)]) {
        for off in [false, true] {
            let settings = Settings::new().with_geometry_promotion_disabled(off);
            let v = along(body, ring, &settings).unwrap_or_else(|e| panic!("{case} {off}: {e:?}"));
            assert!((v - truth).abs() < 1e-4, "{case} {off}: {v} for {truth}");
        }
    }
}

/// Where the circle's round is refused, the opening beside it not being built, so is the spline's: a
/// window whose one side is flat, whose other end is no end of the foot's circle.
#[test]
fn a_spline_foot_beside_a_window_with_one_flat_side_is_refused() {
    let win = block([19.99, -3.0, 7.0], [50.0, 6.0, 8.0]);
    let body = arcs_as(&cut(&boss_on_disc(0.0, 0.0), &win), Held::Splines);
    let ring = (20.0, 12.0, (true, 6.0));
    let got = along(&body, ring, &Settings::new());
    assert!(
        matches!(got, Err(InsertError::BesideOpening { .. })),
        "{got:?} for {}",
        blend_then_cut(&boss_on_disc(0.0, 0.0), &win, ring)
    );
}

/// A straight foot held as a cubic, on its line or 4e-6 off it in the middle, more than is read as a
/// line: the blend goes on over a window as from a line, for the two flat faces say where the foot lies.
#[test]
fn a_blend_on_a_straight_foot_held_as_a_cubic_goes_on_over_a_window() {
    let whole = wall_on_plate();
    let pieces = foot_pieces(&[[-3.0, 3.0]]);
    for win in [block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]), window_through()] {
        let body = cut(&whole, &win);
        let feet = edges_at(&body, &pieces);
        for bow in [0.0, 4e-6] {
            let held = rewritten(&body, |e| {
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let at = |t: f64, off: f64| {
                    curve.point(interval.evaluate(t)) + scx_num::vector3d::Vec3::new(off, 0.0, 0.0)
                };
                // the two inner poles bow the middle out by three quarters of what they are off
                let off = bow / 0.75;
                let poles = [
                    at(0.0, 0.0),
                    at(1.0 / 3.0, off),
                    at(2.0 / 3.0, off),
                    at(1.0, 0.0),
                ];
                feet.contains(&e.id())
                    .then(|| cubic([[0.0; 4], [1.0; 4]].concat(), &poles))
            });
            for (round, size) in [(true, 2.0), (true, 6.0), (false, 6.0)] {
                let first = [asked(edges_at(&whole, &[[20.0, 0.0, 12.0]]), round, size)];
                let first = blended(&whole, &first, &Settings::new()).unwrap();
                let truth = vol(&cut(&first.done.body, &win));
                for off in [false, true] {
                    let settings = Settings::new().with_geometry_promotion_disabled(off);
                    let ask = [asked(feet.clone(), round, size)];
                    let done = blended(&held, &ask, &settings)
                        .unwrap_or_else(|e| panic!("{bow} {round} {size} {off}: {e:?}"));
                    sound("cubic foot", &done.done.body);
                    let v = vol(&done.done.body);
                    assert!(
                        (v - truth).abs() < 1e-4,
                        "{bow} {round} {size} {off}: {v} for {truth}"
                    );
                }
            }
        }
    }
}

/// A body nobody wrote a spline into: a disc with a post lofted between two circles, whose wall has its
/// seam at `deg`.
fn lofted_post_on_disc(deg: f64) -> Brep {
    use scx_make::loft::{Loft, LoftRules, Section, loft};
    let a = deg.to_radians();
    let x = [fmath::cos(a), fmath::sin(a), 0.0];
    let at = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], x);
    let round = |r: f64| crate::sc::circle([0.0, 0.0], r);
    let sections = [
        Section::new(at(12.0), round(20.0)),
        Section::new(at(42.0), round(20.0)),
    ];
    let post = with_cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    });
    union(&cylinder([0.0; 3], [0.0, 0.0, 1.0], 40.0, 12.0), &post)
}

/// The foot of a lofted post beside a window, with the wall's seam across from the window and right
/// beside it. Where the seam runs into the window from above, the filled wall's seam ends on the filling:
/// not built yet, and refused by name.
#[test]
fn a_round_at_a_lofted_post_s_foot_goes_on_over_a_window() {
    let (win, ring) = (window_through(), (20.0, 12.0, (true, 6.0)));
    for (deg, in_window) in [(180.0, false), (9.0, false), (0.0, true)] {
        let whole = lofted_post_on_disc(deg);
        let truth = blend_then_cut(&whole, &win, ring);
        match along(&cut(&whole, &win), ring, &Settings::new()) {
            Ok(v) => assert!((v - truth).abs() < 1e-3, "seam at {deg}: {v} for {truth}"),
            Err(InsertError::BesideOpening { .. }) if in_window => {}
            Err(e) => panic!("seam at {deg}: {e:?} for {truth}"),
        }
    }
}

/// A blend lower than the opening ends on its walls, on a spline as on the circle. By how little does
/// not matter: a ten-thousandth of a millimetre under the ceiling is under it.
#[test]
fn a_blend_lower_than_the_opening_ends_on_its_walls_beside_spline_arcs() {
    let (disc, slot) = rim_and_slot();
    let boss = boss_on_disc(0.0, 0.0);
    for (whole, tool, ring) in [
        (&disc, &slot, (20.0, 10.0, (false, 0.9))),
        (&boss, &window_through(), (20.0, 12.0, (true, 2.0))),
        (&boss, &window_round_a_chip(), (20.0, 12.0, (true, 2.9999))),
    ] {
        let truth = blend_then_cut(whole, tool, ring);
        let circles = cut(whole, tool);
        for body in [&arcs_as(&circles, Held::Splines), &circles] {
            let v = along(body, ring, &Settings::new()).unwrap();
            assert!((v - truth).abs() < 1e-4, "{ring:?}: {v} for {truth}");
        }
    }
}

/// A cone's body about an axis along x at the height `z`, from x -1 on.
fn cone_along_x(z: f64, radii: [f64; 2], long: f64) -> Brep {
    let f = frame([-1.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    with_cx(|cx| {
        scx_make::cone(&f, radii.map(mm), mm(long), cx)
            .unwrap()
            .body
    })
}

/// What `ring` bounds, seen from the front with x to the right and z up, from y -3 to 3.
fn seen_from_front(ring: Vec<scx_planar::Segment>) -> Brep {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    crate::sc::extrude_in(&f, ring, vec![], -3.0, 3.0)
}

/// The pocket 6 wide from above into the boss and the disc, x 15 to 24, on a floor hollowed about an
/// axis along y: 2 under the foot at its lowest.
fn pocket_on_a_hollow_floor() -> Brep {
    use crate::sc::{arc, line};
    let half = fmath::asin(0.15);
    let low = 40.0 - 30.0 * fmath::cos(half);
    let down = -core::f64::consts::FRAC_PI_2;
    seen_from_front(vec![
        arc([19.5, 40.0], 30.0, down - half, 2.0 * half),
        line([24.0, low], [24.0, 50.0]),
        line([24.0, 50.0], [15.0, 50.0]),
        line([15.0, 50.0], [15.0, low]),
    ])
}

/// The window 6 wide from under the foot to a ceiling that is round about an axis along y, `over` the
/// foot at the boss's wall.
fn window_under_a_round_ceiling(over: f64) -> Brep {
    use crate::sc::{arc, line};
    let c = [14.0, 12.0 + over + 364.0_f64.sqrt()];
    let (right, left) = (300.0_f64.sqrt(), 204.0_f64.sqrt());
    let from = fmath::atan2(-right, 10.0);
    let to = fmath::atan2(-left, -14.0);
    seen_from_front(vec![
        line([0.0, 7.0], [50.0, 7.0]),
        line([50.0, 7.0], [50.0, 30.0]),
        line([50.0, 30.0], [24.0, 30.0]),
        line([24.0, 30.0], [24.0, c[1] - right]),
        arc(c, 20.0, from, to - from),
        line([0.0, c[1] - left], [0.0, 7.0]),
    ])
}

/// A round higher than a window goes on over it, also where the window's ceiling is round and so no
/// flat face ends it: only the window is cut from the round again, not what lies over the ceiling.
/// The boss's seam lies in the window, across from it and beside it. With the disc's seam across from
/// the window the window is not filled yet, and the round is refused with a size that fits under it.
#[test]
fn a_round_goes_on_over_a_window_with_a_round_ceiling() {
    let ring = (20.0, 12.0, (true, 6.0));
    let window = window_under_a_round_ceiling(3.4);
    let truth = blend_then_cut(&boss_on_disc(0.0, 0.0), &window, ring);
    for (disc, boss) in [(0.0, 0.0), (0.0, 180.0), (90.0, 40.0), (180.0, 0.0)] {
        let body = cut(&boss_on_disc(disc, boss), &window);
        for proofs in MODES {
            let v = along(&body, ring, &Settings::new().with_proofs(proofs));
            let held = match &v {
                Ok(v) => (v - truth).abs() < 1e-4,
                Err(InsertError::Geom {
                    cause: scx_blend::GeomError::OverflowsSideEdge { fits, .. },
                    ..
                }) => disc == 180.0 && (3.0..3.4).contains(fits),
                Err(_) => false,
            };
            assert!(
                held,
                "seams at {disc} and {boss}, {proofs:?}: {v:?} for {truth}"
            );
        }
    }
}

/// The cut up through the disc into the boss that is flat on one side and round on the other.
fn cut_flat_and_round() -> Brep {
    union(
        &block([17.0, -3.0, 7.0], [6.0, 3.0, 8.0]),
        &with_cx(|cx| {
            let f = frame([20.0, 0.0, 7.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            scx_make::cylinder(&f, mm(3.0), mm(8.0), cx).unwrap().body
        }),
    )
}

/// Beside a cut that is flat on one side and round on the other the round goes on over its ceiling
/// from both. That is so with the boss's seam in the cut, and on a foot held as a spline wherever the
/// seam is; on a circle with the seam elsewhere the ordinary blend's refusal is not one that the filled
/// part answers yet, and it stands.
#[test]
fn a_round_goes_on_over_a_cut_with_a_flat_and_a_round_side() {
    let ring = (20.0, 12.0, (true, 6.0));
    let cutter = cut_flat_and_round();
    let truth = blend_then_cut(&boss_on_disc(0.0, 0.0), &cutter, ring);
    for (disc, boss) in [(0.0, 0.0), (0.0, 180.0), (90.0, 40.0), (180.0, 0.0)] {
        let circles = cut(&boss_on_disc(disc, boss), &cutter);
        let splines = arcs_as(&circles, Held::Splines);
        for (body, may) in [(&circles, boss != 0.0), (&splines, false)] {
            for proofs in MODES {
                let v = along(body, ring, &Settings::new().with_proofs(proofs));
                let held = match &v {
                    Ok(v) => (v - truth).abs() < 1e-4,
                    Err(InsertError::Unrolled { .. }) => may,
                    Err(_) => false,
                };
                assert!(
                    held,
                    "seams at {disc} and {boss}, {proofs:?}: {v:?} for {truth}"
                );
            }
        }
    }
}

/// Openings beside a foot held as a spline that are not read before the blend, and filled once the
/// ordinary one is refused: what is built then is whole, so it stands.
#[test]
fn a_round_over_an_opening_filled_after_the_refusal_is_whole() {
    let whole = boss_on_disc(0.0, 0.0);
    let ring = (20.0, 12.0, (true, 6.0));
    for (case, tool) in [
        ("pocket", pocket_on_a_hollow_floor()),
        ("window", window_under_a_round_ceiling(3.4)),
    ] {
        let truth = blend_then_cut(&whole, &tool, ring);
        let body = arcs_as(&cut(&whole, &tool), Held::Splines);
        for proofs in MODES {
            let v = along(&body, ring, &Settings::new().with_proofs(proofs));
            assert!(
                v.as_ref().is_ok_and(|v| (v - truth).abs() < 1e-4),
                "{case} {proofs:?}: {v:?} for {truth}"
            );
        }
    }
}

/// The window 6 wide under the underside of a cone: 2.3 over a foot at z 12 in its middle, 2.8 at its
/// walls. No prism, so it is not read.
fn window_under_a_cone() -> Brep {
    cut(
        &block([0.0, -3.0, 12.0], [60.0, 6.0, 5.0]),
        &cone_along_x(25.0, [10.0, 12.0], 62.0),
    )
}

/// Beside a round foot, as beside a straight one, a blend higher than an opening that is not read is
/// refused by name: a window under a cone, lower in its middle than the blend and higher at its walls.
/// A blend that stays under it all along ends on its walls.
#[test]
fn a_window_not_read_beside_a_foot_is_refused_by_name() {
    // 2.3 over the foot in its middle: a larger blend goes on over it, so no larger one is said to fit
    let (win, lowest) = (window_under_a_cone(), 2.3);
    for (case, whole) in [
        ("straight", wall_on_plate()),
        ("seam behind", boss_on_disc(180.0, 180.0)),
        ("seam in the window", boss_on_disc(0.0, 0.0)),
    ] {
        let foot = |b: &Brep| match case {
            "straight" => edges_at(b, &foot_pieces(&[[-3.0, 3.0]])),
            _ => boss_foot_edges(b),
        };
        let body = cut(&whole, &win);
        for proofs in MODES {
            let settings = Settings::new().with_proofs(proofs);
            for (round, size) in [(true, 2.5), (false, 2.5), (true, 6.0), (false, 6.0)] {
                let got = blended(&body, &[asked(foot(&body), round, size)], &settings);
                // round a circle the ordinary blend's own refusal, with a size that fits, stands
                let named = match &got {
                    Err(InsertError::BesideOpening { why, .. }) => *why == BesideWhy::NotBuilt,
                    Err(InsertError::Geom {
                        cause: scx_blend::GeomError::OverflowsSideEdge { fits, .. },
                        ..
                    }) => case != "straight" && *fits < lowest,
                    _ => false,
                };
                assert!(
                    named,
                    "{case} {round} {size} {proofs:?}: {:?}",
                    got.map(|d| vol(&d.done.body) - vol(&body))
                );
            }
            let low = blended(&body, &[asked(foot(&body), false, 2.0)], &settings).unwrap();
            sound(case, &low.done.body);
            let first = asked(foot(&whole), false, 2.0);
            let first = blended(&whole, &[first], &settings).unwrap().done.body;
            let (v, truth) = (vol(&low.done.body), vol(&cut(&first, &win)));
            assert!(
                (v - truth).abs() < 1e-4,
                "{case} {proofs:?}: {v} for {truth}"
            );
        }
    }
}

/// The blend that such a refusal turns down was made, and its work counts once: a chamfer that is refused
/// costs about what one a little smaller costs that is built, not twice that.
#[test]
fn a_blend_turned_down_beside_an_opening_is_counted_once() {
    let body = cut(&boss_on_disc(180.0, 180.0), &window_under_a_cone());
    let work = |size: f64| {
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let asks = [asked(boss_foot_edges(&body), false, size)];
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = scx_blend::blend_with(&body, &asks, &BlendOptions::default(), &mut cx);
        (done, scratch.charged() + scratch.unreported())
    };
    let (low, built) = work(2.2);
    assert!(low.is_ok(), "{:?}", low.err());
    let (high, refused) = work(2.5);
    assert!(
        matches!(high, Err(InsertError::BesideOpening { .. })),
        "{:?}",
        high.err()
    );
    assert!(2 * refused < 3 * built, "{refused} against {built}");
}

/// `b` turned half round the z axis.
fn half_turned(b: &Brep) -> Brep {
    use scx_num::vector3d::{Point3, Vec3};
    let up = Vec3::new(0.0, 0.0, 1.0);
    let turn = scx_num::math::Affine::rotation(Point3::ORIGIN, up, core::f64::consts::PI).unwrap();
    let map = scx_testkit::relations::Map {
        name: "half turn",
        affine: turn,
        scale: 1.0,
    };
    scx_testkit::relations::moved(b, &map).unwrap()
}

/// A boss with a window on one side that a round higher than it goes on over, plain or with a round
/// ceiling, and one on the other side that is not filled: a chip stands in it, or it is under a cone. The
/// round is not built with one of the two left out: refused, with a size that fits or by the opening's
/// name.
#[test]
fn a_round_over_two_windows_is_refused_where_one_of_them_is_not_filled() {
    // the seam between the windows parts one of the two pieces of the foot
    let whole = boss_on_disc(90.0, 90.0);
    let plain = block([-50.0, -3.0, -1.0], [50.0, 6.0, 16.0]);
    let low = half_turned(&window_under_a_round_ceiling(2.0));
    for (case, first, other, r) in [
        ("plain and a chip", &plain, window_round_a_chip(), 6.0),
        ("plain and a cone", &plain, window_under_a_cone(), 6.0),
        ("round and a chip", &low, window_round_a_chip(), 6.0),
        ("round and a cone", &low, window_under_a_cone(), 2.5),
    ] {
        let body = cut(&cut(&whole, first), &other);
        assert_eq!(ring_edges(&body, 20.0, 12.0).len(), 3, "{case}");
        for body in [&body, &arcs_as(&body, Held::Splines)] {
            for proofs in MODES {
                let settings = Settings::new().with_proofs(proofs);
                let got = along(body, (20.0, 12.0, (true, r)), &settings);
                let named = match &got {
                    Err(InsertError::BesideOpening { .. }) => true,
                    Err(InsertError::Geom {
                        cause: scx_blend::GeomError::OverflowsSideEdge { fits, .. },
                        ..
                    }) => *fits < r.min(3.0),
                    _ => false,
                };
                assert!(named, "{case} {proofs:?}: {got:?}");
            }
        }
    }
}

/// The sector from angle 0 to `deg` about the z axis, 60 long, from the height `z` up.
fn sector(deg: f64, z: f64) -> Brep {
    use crate::sc::{arc, line};
    let a = deg.to_radians();
    let to = [60.0 * fmath::cos(a), 60.0 * fmath::sin(a)];
    let ring = vec![
        line([0.0, 0.0], [60.0, 0.0]),
        arc([0.0, 0.0], 60.0, 0.0, a),
        line(to, [0.0, 0.0]),
    ];
    let f = frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    crate::sc::extrude_in(&f, ring, vec![], 0.0, 60.0)
}

/// A boss and a cup of which a sector is missing, down to the foot or all through: the foot is one arc,
/// and the rest of its circle no opening but where the part ends. The blend ends on the two walls there,
/// however high, on a true circle as on a spline.
#[test]
fn a_foot_s_blend_ends_where_the_part_ends() {
    let cup = cut(
        &with_cx(|cx| {
            let f = frame([0.0; 3], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
            scx_make::cylinder(&f, mm(40.0), mm(42.0), cx).unwrap().body
        }),
        &with_cx(|cx| {
            let f = frame([0.0, 0.0, 12.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
            scx_make::cylinder(&f, mm(20.0), mm(40.0), cx).unwrap().body
        }),
    );
    let boss = boss_on_disc(180.0, 180.0);
    let through = [(60.0, -1.0), (150.0, -1.0), (270.0, -1.0)];
    let down_to_the_foot = [(60.0, 12.0), (210.0, 12.0)];
    for (case, whole, sectors) in [
        ("boss", &boss, &through[..]),
        ("boss", &boss, &down_to_the_foot[..]),
        ("cup", &cup, &through[..]),
    ] {
        for &(deg, z) in sectors {
            let gone = sector(deg, z);
            let circles = cut(whole, &gone);
            for blend in [(true, 6.0), (false, 2.0)] {
                let truth = blend_then_cut(whole, &gone, (20.0, 12.0, blend));
                for body in [&circles, &arcs_as(&circles, Held::Splines)] {
                    let v = along(body, (20.0, 12.0, blend), &Settings::new());
                    assert!(
                        v.as_ref().is_ok_and(|v| (v - truth).abs() < 1e-3),
                        "{case} less {deg} from {z}, {blend:?}: {v:?} for {truth}"
                    );
                }
            }
        }
    }
}

/// The hub of 3 on a ring of 5.5 whose rim is rounded 1: beside the foot 1.5 of the ring is flat.
fn hub_on_ring() -> Brep {
    let post = |r: f64, high: f64| {
        with_cx(|cx| {
            let f = frame([0.0; 3], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
            scx_make::cylinder(&f, mm(r), mm(high), cx).unwrap().body
        })
    };
    let sharp = union(&post(5.5, 5.0), &post(3.0, 20.0));
    let rim = [asked(ring_edges(&sharp, 5.5, 5.0), true, 1.0)];
    blended(&sharp, &rim, &Settings::new()).unwrap().done.body
}

/// A hub and its ring slit all through, on one side or on both. Past a piece's end there is nothing but
/// the slit, and what comes round again, the ring's rim and the wall at the piece's other end, is no
/// ceiling over it: a round wider than the ring's flat rolls onto the rim and ends on the slits' walls.
#[test]
fn a_round_on_a_slit_hub_ends_on_the_slits() {
    let whole = hub_on_ring();
    let slit = block([0.0, -0.5, -1.0], [10.0, 1.0, 30.0]);
    for (case, tool) in [("one", &slit), ("two", &union(&slit, &half_turned(&slit)))] {
        let body = cut(&whole, tool);
        for r in [1.0, 2.0, 2.5] {
            let ring = (3.0, 5.0, (true, r));
            let truth = blend_then_cut(&whole, tool, ring);
            let v = along(&body, ring, &Settings::new());
            assert!(
                v.as_ref().is_ok_and(|v| (v - truth).abs() < 1e-6),
                "slits: {case}, {r}: {v:?} for {truth}"
            );
        }
    }
}

/// The tunnel 6 wide through the boss under a round ceiling on either side, `over` the foot at the wall:
/// its floor is under the foot on the right and flush with the disc on the left. Its two openings have
/// their flat walls on the same two faces.
fn tunnel_with_two_floors(over: f64) -> Brep {
    use crate::sc::{arc, line};
    let up = 12.0 + over + 364.0_f64.sqrt();
    let (outer, inner) = (300.0_f64.sqrt(), 204.0_f64.sqrt());
    let right = [fmath::atan2(-outer, 10.0), fmath::atan2(-inner, -14.0)];
    let left = [fmath::atan2(-inner, 14.0), fmath::atan2(-outer, -10.0)];
    seen_from_front(vec![
        line([-50.0, 12.0], [0.0, 12.0]),
        line([0.0, 12.0], [0.0, 7.0]),
        line([0.0, 7.0], [50.0, 7.0]),
        line([50.0, 7.0], [50.0, 30.0]),
        line([50.0, 30.0], [24.0, 30.0]),
        line([24.0, 30.0], [24.0, up - outer]),
        arc([14.0, up], 20.0, right[0], right[1] - right[0]),
        arc([-14.0, up], 20.0, left[0], left[1] - left[0]),
        line([-24.0, up - outer], [-24.0, 30.0]),
        line([-24.0, 30.0], [-50.0, 30.0]),
        line([-50.0, 30.0], [-50.0, 12.0]),
    ])
}

/// Openings beside a round foot that a round of 6 is higher than: it is whole or refused, by the
/// opening's name or with a size that fits under it, never a body that leaves out what goes on over one.
/// Two on opposite sides, where the filling of the first leaves the second to be read; one that is open
/// at the part's own end, beside the foot's other end there; one of more than half a turn, where a round
/// that ends on the walls would be right too (row PF11232); two with their walls on the same faces, of
/// which only one has a floor under the foot.
#[test]
fn a_round_higher_than_an_opening_is_whole_or_refused() {
    let ring = (20.0, 12.0, (true, 6.0));
    let plain = block([-50.0, -3.0, 7.0], [50.0, 6.0, 8.0]);
    let half = block([-60.0, 0.0, -1.0], [120.0, 60.0, 60.0]);
    let above = block([-70.0, -70.0, 15.0], [140.0, 140.0, 70.0]);
    for (case, seam, tool, built) in [
        (
            "two, a pocket",
            90.0,
            union(&plain, &pocket_on_a_hollow_floor()),
            true,
        ),
        (
            "two, a flat and a round side",
            90.0,
            union(&plain, &cut_flat_and_round()),
            true,
        ),
        (
            "two, a round ceiling",
            90.0,
            union(&plain, &window_under_a_round_ceiling(3.4)),
            false,
        ),
        (
            "at the end",
            -90.0,
            union(&half, &block([0.0, -6.0, 7.0], [50.0, 7.0, 8.0])),
            false,
        ),
        (
            "200 degrees",
            -90.0,
            cut(&sector(200.0, -1.0), &above),
            false,
        ),
        ("two floors", 90.0, tunnel_with_two_floors(3.4), false),
    ] {
        let whole = boss_on_disc(seam, seam);
        let truth = blend_then_cut(&whole, &tool, ring);
        let circles = cut(&whole, &tool);
        for (body, built) in [
            (&circles, false),
            (&arcs_as(&circles, Held::Splines), built),
        ] {
            let v = along(body, ring, &Settings::new());
            let held = match &v {
                Ok(v) => (v - truth).abs() < 1e-4,
                Err(InsertError::BesideOpening { .. }) => !built,
                Err(InsertError::Geom {
                    cause: scx_blend::GeomError::OverflowsSideEdge { fits, .. },
                    ..
                }) => !built && *fits < 3.4,
                Err(_) => false,
            };
            assert!(held, "{case}: {v:?} for {truth}");
        }
    }
}

/// A window along x, 6 wide and from z 7 up to its ceiling at 15, whose walls stand upright up to `bend`
/// and lean apart from there by `lean` over 3.
fn window_with_bent_walls(bend: f64, lean: f64) -> Brep {
    use crate::sc::line;
    let top = 3.0 + lean * (15.0 - bend) / 3.0;
    let at = [
        [-3.0, 7.0],
        [3.0, 7.0],
        [3.0, bend],
        [top, 15.0],
        [-top, 15.0],
        [-3.0, bend],
    ];
    let ring = (0..6).map(|i| line(at[i], at[(i + 1) % 6])).collect();
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    crate::sc::extrude_in(&f, ring, vec![], 0.0, 50.0)
}

/// A round that goes on over a window only after the ordinary blend is refused leaves the foot across
/// from the window alone too: where the walls lean apart from a bend under the foot, and where the window
/// is cut down through the disc at the end of half a boss. The arcs are circles and splines, of which the
/// disc's underside has some that lie level.
#[test]
fn a_round_filled_over_a_window_is_whole_at_the_foot_across_from_it() {
    let half = block([-60.0, 0.0, -1.0], [120.0, 60.0, 60.0]);
    let at_the_end = union(&half, &block([0.0, -6.0, -2.0], [50.0, 7.0, 17.0]));
    for (case, seam, tool) in [
        ("bend at 10", 180.0, window_with_bent_walls(10.0, 1.0)),
        ("bend at 11.999", 180.0, window_with_bent_walls(11.999, 0.2)),
        ("half a boss", -135.0, at_the_end),
    ] {
        let whole = boss_on_disc(seam, seam);
        let ring = (20.0, 12.0, (true, 6.0));
        let truth = blend_then_cut(&whole, &tool, ring);
        let circles = cut(&whole, &tool);
        for (held, body) in [
            ("circles", &circles),
            ("splines", &arcs_as(&circles, Held::Splines)),
        ] {
            for proofs in MODES {
                let settings = Settings::new().with_proofs(proofs);
                let off = along(body, ring, &settings).unwrap() - truth;
                assert!(off.abs() < 1e-4, "{case}, {held} {proofs:?}: off by {off}");
            }
        }
    }
}

/// An outline in y, z, from `x0` to `x1`.
fn along_x(points: &[[f64; 2]], [x0, x1]: [f64; 2]) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    crate::sc::extrude_in(&f, polygon(points), vec![], x0, x1)
}

/// What a window takes of the blend over it is all that stands before the window: also where the wall
/// leans back over the foot, the window coming out through both its faces, where wall and floor both lean
/// to the window, and where a wider blend under the ceiling reaches down over it.
#[test]
fn a_window_takes_all_of_the_blend_that_stands_before_it() {
    let gable = |low: f64, x: [f64; 2]| {
        let points = [
            [-3.0, low],
            [3.0, low],
            [3.0, 13.0],
            [0.0, 18.0],
            [-3.0, 13.0],
        ];
        along_x(&points, x)
    };
    // an outline in x and z, 40 long
    let long = |points: &[[f64; 2]]| {
        let down: Vec<[f64; 2]> = points.iter().map(|[x, z]| [*x, 20.0 - z]).collect();
        along_y(&down, -20.0, 20.0)
    };
    let mut out = Vec::new();
    let mut hold = |case: &str, whole: &Brep, win: &Brep, asks: &[([f64; 2], bool, f64)]| {
        let of = |b: &Brep| -> Vec<_> {
            let asks = asks.iter();
            asks.map(|&([x, z], round, size)| asked(feet_along_y(b, &[x], z), round, size))
                .collect()
        };
        let first = blended(whole, &of(whole), &Settings::new()).unwrap();
        let truth = vol(&cut(&first.done.body, win));
        let body = cut(whole, win);
        for proofs in MODES {
            match blended(&body, &of(&body), &Settings::new().with_proofs(proofs)) {
                Err(e) => out.push(format!("{case} {proofs:?}: {e:?}")),
                Ok(done) => {
                    sound(case, &done.done.body);
                    let off = vol(&done.done.body) - truth;
                    if off.abs() > 1e-5 {
                        out.push(format!("{case} {proofs:?}: off by {off}"));
                    }
                }
            }
        }
    };
    for lean in [0.2, 1.0] {
        let wall = [
            [12.0, 10.0],
            [20.0, 10.0],
            [20.0, 15.0],
            [20.0 - lean, 25.0],
            [12.0, 25.0],
        ];
        let whole = union(
            &block([-30.0, -20.0, 0.0], [90.0, 40.0, 12.0]),
            &long(&wall),
        );
        for round in [true, false] {
            let case = format!("back by {lean}, round {round}");
            hold(
                &case,
                &whole,
                &gable(12.0, [5.0, 30.0]),
                &[([20.0, 12.0], round, 2.5)],
            );
        }
    }
    // an upright wall 12 thick on a level floor, turned by 5 degrees about the foot at x 20, z 12
    let (s, c) = (
        fmath::sin(5.0_f64.to_radians()),
        fmath::cos(5.0_f64.to_radians()),
    );
    let turned = [
        [-30.0, 0.0],
        [60.0, 0.0],
        [60.0, 12.0],
        [20.0, 12.0],
        [20.0, 34.0],
        [8.0, 34.0],
        [8.0, 12.0],
        [-30.0, 12.0],
    ]
    .map(|[x, z]| {
        let (x, z) = (x - 20.0, z - 12.0);
        [20.0 + x * c + z * s, 12.0 - x * s + z * c]
    });
    for round in [true, false] {
        let case = format!("wall and floor lean, round {round}");
        let whole = long(&turned);
        hold(
            &case,
            &whole,
            &gable(10.0, [-5.0, 40.0]),
            &[([20.0, 12.0], round, 2.5)],
        );
    }
    // a room 12 high, the window up to 3 under its ceiling
    let room = cut(
        &block([0.0, -20.0, 0.0], [30.0, 40.0, 25.0]),
        &block([15.0, -30.0, 5.0], [30.0, 60.0, 12.0]),
    );
    let points = [
        [-3.0, 5.0],
        [3.0, 5.0],
        [3.0, 6.0],
        [0.0, 14.0],
        [-3.0, 6.0],
    ];
    let asks = [([15.0, 5.0], false, 2.5), ([15.0, 17.0], false, 9.0)];
    hold(
        "under a ceiling's chamfer",
        &room,
        &along_x(&points, [-5.0, 31.0]),
        &asks,
    );
    assert!(out.is_empty(), "{out:#?}");
}

/// Two windows of unequal width or height across from each other in a boss, their walls bent, so that
/// they are filled once the round is refused: each takes the round before itself, and nothing of the
/// round beside or over the other, however near the other's point beside the foot is to where its own
/// filling stops. In the third, the filling of one comes out under the other past the plate's edge. One
/// window that runs along a chord takes nothing of the round where the chord comes out.
#[test]
fn a_round_over_two_windows_across_from_each_other_is_cut_by_each_its_own_width() {
    let bent = |[x0, x1]: [f64; 2], mid: f64, [low, bend, high]: [f64; 3], [w, wide]: [f64; 2]| {
        let half = [[w, low], [w, bend], [wide, high]];
        let mut points: Vec<[f64; 2]> = half.iter().rev().map(|[y, z]| [mid - y, *z]).collect();
        points.extend(half.map(|[y, z]| [mid + y, z]));
        along_x(&points, [x0, x1])
    };
    let boss = boss_on_disc(90.0, 90.0);
    let upper = crate::sc::common(&boss, &block([-50.0, -50.0, 12.0], [100.0, 100.0, 100.0]));
    let plate = union(&block([-26.5, -40.0, 0.0], [66.5, 80.0, 12.0]), &upper);
    let (right, left) = ([1.0, 50.0], [-50.0, -1.0]);
    let (shallow, deep) = ([10.0, 11.0, 15.0], [7.0, 10.0, 15.0]);
    let narrow = bent(left, 0.0, shallow, [1.5, 2.0]);
    let mut out = Vec::new();
    for (case, whole, tool, size) in [
        (
            "wide and narrow",
            &boss,
            union(&bent(right, 0.0, shallow, [4.0, 5.0]), &narrow),
            6.0,
        ),
        (
            "wide and deep, and narrow",
            &boss,
            union(&bent(right, 0.0, deep, [4.0, 5.0]), &narrow),
            6.0,
        ),
        (
            "deep and wide",
            &plate,
            union(
                &bent([-4.0, 50.0], 0.0, deep, [3.0, 4.67]),
                &bent([-50.0, -6.0], 0.0, shallow, [4.0, 5.0]),
            ),
            6.0,
        ),
        (
            "wide and narrow, less deep into the boss",
            &boss,
            union(
                &bent([-4.0, 50.0], 0.0, deep, [4.0, 5.0]),
                &bent([-50.0, -6.0], 0.0, shallow, [1.5, 2.0]),
            ),
            4.0,
        ),
        (
            "narrow and high, wide and low",
            &boss,
            union(
                &bent([-4.0, 50.0], 0.0, [7.0, 10.0, 17.0], [1.5, 2.0]),
                &bent([-50.0, -6.0], 0.0, [10.0, 11.0, 14.0], [4.0, 4.5]),
            ),
            6.0,
        ),
        (
            "along a chord",
            &boss,
            bent([-50.0, -2.0], 17.32, shallow, [1.5, 2.0]),
            4.0,
        ),
    ] {
        let ring = (20.0, 12.0, (true, size));
        let truth = blend_then_cut(whole, &tool, ring);
        for proofs in MODES {
            let settings = Settings::new().with_proofs(proofs);
            match along(&cut(whole, &tool), ring, &settings) {
                Err(e) => out.push(format!("{case} {proofs:?}: {e:?}")),
                Ok(v) if (v - truth).abs() > 1e-5 => {
                    out.push(format!("{case} {proofs:?}: off by {}", v - truth));
                }
                Ok(_) => {}
            }
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A square post before a window: the blend over the window leaves the blend round the post's foot
/// alone, along its sides and where it turns at the corner, whichever of them the column reaches, and
/// also where it reaches neither.
#[test]
fn a_blend_over_a_window_leaves_the_foot_of_a_post_before_it_alone() {
    let mut out = Vec::new();
    for wall in [20.0, 27.2, 40.0] {
        let whole = union(
            &union(
                &block([-30.0, -40.0, 0.0], [wall + 42.0, 80.0, 5.0]),
                &block([-20.0, -20.0, 5.0], [20.0; 3]),
            ),
            &block([wall, -35.0, 5.0], [8.0, 70.0, 20.0]),
        );
        let feet = |b: &Brep| {
            let mut e = feet_along_y(b, &[0.0, wall], 5.0);
            e.push(edge_at(b, [-10.0, 0.0, 5.0]));
            e
        };
        for (y, round) in [(0.5, true), (0.5, false), (-0.5, false)] {
            let win = block([wall - 5.5, y, 5.0], [14.5, 2.0, 1.0]);
            let first = blended(&whole, &[asked(feet(&whole), round, 5.0)], &Settings::new());
            let truth = vol(&cut(&first.unwrap().done.body, &win));
            let body = cut(&whole, &win);
            let case = format!("wall at {wall}, window from y {y}");
            out.extend(faults(&case, &body, &feet(&body), (round, 5.0), truth));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// `win` cut before the blends `of` a part and after them: the same body, in both proof modes.
fn before_and_after(
    case: &str,
    (whole, win): (&Brep, &Brep),
    of: impl Fn(&Brep) -> Vec<BlendAsk>,
) -> Vec<String> {
    let first = blended(whole, &of(whole), &Settings::new()).unwrap();
    let truth = vol(&cut(&first.done.body, win));
    let body = cut(whole, win);
    let mut out = Vec::new();
    for proofs in MODES {
        match blended(&body, &of(&body), &Settings::new().with_proofs(proofs)) {
            Err(e) => out.push(format!("{case} {proofs:?}: {e:?}")),
            Ok(done) => {
                sound(case, &done.done.body);
                let off = vol(&done.done.body) - truth;
                if off.abs() > 1e-5 {
                    out.push(format!("{case} {proofs:?}: off by {off}"));
                }
            }
        }
    }
    out
}

/// A thin rib before a window, blended at its far foot alone: the column comes out behind the rib within
/// the material of that blend and meets no face of it, and the face's own box lies clear of the column
/// where the part is turned.
#[test]
fn a_blend_over_a_window_leaves_the_far_foot_of_a_thin_rib_alone() {
    use scx_num::math::Affine;
    use scx_num::vector3d::{Point3, Vec3};
    let rib = |thick: f64| {
        let plate = block([-30.0, -40.0, 0.0], [86.0, 80.0, 5.0]);
        let rib = block([-thick, -40.0, 5.0], [thick, 80.0, 20.0]);
        union(
            &union(&plate, &rib),
            &block([14.0, -35.0, 5.0], [8.0, 70.0, 20.0]),
        )
    };
    let win = block([8.5, 0.5, 5.0], [14.5, 2.0, 1.0]);
    let mut out = Vec::new();
    for (thick, round) in [(8.0, false), (10.0, true)] {
        for deg in [0.0_f64, 45.0, -45.0] {
            let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 1.0, 0.0), deg.to_radians());
            let turn = turn.unwrap();
            let at = |x: f64, y: f64| {
                let p = turn.apply(Point3::new(x, y, 5.0));
                [p.x, p.y, p.z]
            };
            let feet = |b: &Brep| {
                let mut e = edges_at(b, &[at(14.0, -20.0), at(14.0, 20.0), at(-thick, 0.0)]);
                e.sort_unstable();
                e.dedup();
                vec![asked(e, round, 5.0)]
            };
            let (whole, win) = (moved(&rib(thick), &turn), moved(&win, &turn));
            let case = format!("rib {thick} thick, turned {deg}");
            out.extend(before_and_after(&case, (&whole, &win), feet));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A window in a closed round room under a wider blend at the ceiling, which reaches down before the
/// window as far as the room's middle: all of it there is taken.
#[test]
fn a_window_in_a_round_room_takes_the_ceilings_blend_before_it() {
    let mut out = Vec::new();
    for (r, top, over, high) in [(14.0, 19.0, 11.0, 18.0), (13.0, 18.0, 10.0, 17.0)] {
        for seam in [0.0_f64, 90.0, 180.0] {
            let (x, y) = (fmath::cos(seam.to_radians()), fmath::sin(seam.to_radians()));
            let f = frame([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], [x, y, 0.0]);
            let room = with_cx(|cx| {
                scx_make::cylinder(&f, mm(r), mm(top - 5.0), cx)
                    .unwrap()
                    .body
            });
            let whole = cut(&block([-25.0, -25.0, 0.0], [50.0, 50.0, 30.0]), &room);
            let outline = [[-3.0, 5.0], [3.0, 5.0], [3.0, high], [-3.0, 6.0]];
            let win = along_x(&outline, [0.0, 30.0]);
            let round_at = |b: &Brep, z: f64| -> Vec<EdgeId> {
                b.edges()
                    .filter(|e| match e.shape() {
                        scx_brep::EdgeShape::Curve { curve, interval } => {
                            [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                                let p = curve.point(interval.evaluate(*t));
                                (p.z - z).abs() < 1e-6 && (fmath::hypot(p.x, p.y) - r).abs() < 1e-6
                            })
                        }
                        scx_brep::EdgeShape::Collapsed => false,
                    })
                    .map(scx_brep::Edge::id)
                    .collect()
            };
            let of = |b: &Brep| {
                vec![
                    asked(round_at(b, 5.0), false, 2.5),
                    asked(round_at(b, top), false, over),
                ]
            };
            let case = format!("room of {r}, seam {seam}");
            out.extend(before_and_after(&case, (&whole, &win), of));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A rib whose back is hollowed out along its foot, before a wall with a window. The hollow bows out
/// between the edge and the blend's far line, so the rib's blend reaches past the box of its face and its
/// edge. The window's column comes to that part alone, and leaves it, wherever the hollow's seam lies.
#[test]
fn a_window_before_a_hollowed_rib_leaves_the_blend_behind_it_alone() {
    // the hollow's radius is 6 and its axis 4 over the plate's top at z 5
    let back = -15.772 + 20f64.sqrt();
    let win = block([0.5, 8.5, 5.0], [2.0, 14.5, 1.0]);
    let foot = |b: &Brep, y: f64| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                        let p = curve.point(interval.evaluate(*t));
                        (p.y - y).abs() < 1e-6 && (p.z - 5.0).abs() < 1e-6
                    })
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let mut out = Vec::new();
    for seam in [0.0_f64, 90.0, 200.0] {
        let (y, z) = (fmath::cos(seam.to_radians()), fmath::sin(seam.to_radians()));
        let hollow = frame([-50.0, -15.772, 9.0], [1.0, 0.0, 0.0], [0.0, y, z]);
        let hollow = with_cx(|cx| {
            scx_make::cylinder(&hollow, mm(6.0), mm(100.0), cx)
                .unwrap()
                .body
        });
        let rib = cut(&block([-40.0, -12.5, 5.0], [80.0, 12.5, 20.0]), &hollow);
        let plate = block([-40.0, -30.0, 0.0], [80.0, 86.0, 5.0]);
        let wall = block([-35.0, 14.0, 5.0], [70.0, 8.0, 20.0]);
        let whole = union(&union(&rib, &plate), &wall);
        for (near, behind) in [(false, 8.0), (false, 10.0), (true, 9.0)] {
            let of = |b: &Brep| {
                let at = [foot(b, 14.0), foot(b, back)];
                assert!(at.iter().all(|e| !e.is_empty()));
                let [here, there] = at;
                vec![asked(here, near, 5.0), asked(there, false, behind)]
            };
            let case = format!("round {near} and {behind} behind the rib, seam {seam}");
            out.extend(before_and_after(&case, (&whole, &win), of));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A bore across the leaning rim of a disc, an ellipse: the round takes material away only, so there is
/// no other blend the bore could be cut through, and nothing is asked. The round lies along the bore's
/// wall there, which a Boolean of the two does not always tell.
#[test]
fn a_round_on_a_leaning_rim_goes_on_over_a_bore_across_it() {
    let lean = fmath::tan(15.0_f64.to_radians());
    let over = [
        [-30.0, 10.0 - 30.0 * lean],
        [30.0, 10.0 + 30.0 * lean],
        [30.0, 40.0],
        [-30.0, 40.0],
    ];
    let upright =
        |at: [f64; 2], r: f64, h: f64| cylinder([at[0], at[1], 0.0], [0.0, 0.0, 1.0], r, h);
    let whole = cut(
        &upright([0.0; 2], 8.0, 20.0),
        &along_y(&over.map(|[x, z]| [x, 20.0 - z]), -30.0, 30.0),
    );
    let rim = |b: &Brep| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8].iter().all(|t| {
                    let p = curve.point(interval.evaluate(*t));
                    let round = (fmath::hypot(p.x, p.y) - 8.0).abs() < 1e-6;
                    round && (p.z - 10.0 - p.x * lean).abs() < 1e-6
                }),
                scx_brep::EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let first = blended(&whole, &[asked(rim(&whole), true, 1.5)], &Settings::new()).unwrap();
    for at in [[7.5, 0.0], [0.0, 8.0]] {
        let bore = upright(at, 1.0, 30.0);
        let truth = vol(&cut(&first.done.body, &bore));
        let body = cut(&whole, &bore);
        for proofs in MODES {
            let settings = Settings::new().with_proofs(proofs);
            let done = blended(&body, &[asked(rim(&body), true, 1.5)], &settings)
                .unwrap_or_else(|e| panic!("bore at {at:?} {proofs:?}: {e:?}"));
            sound("bore across a leaning rim", &done.done.body);
            let off = vol(&done.done.body) - truth;
            assert!(off.abs() < 1e-3, "bore at {at:?} {proofs:?}: off by {off}");
        }
    }
}

/// A room 40 long inside on both sides, walls at x 20 and y 20, floor at z 5, with a window 3 wide and
/// 1 high through the wall at x 20, flush with the floor, `from_corner` from the corner: nearer than
/// the blend's width of 5 the two walls' blends meet at the corner and are one solid, so the window's
/// cut ends where its own wall's blend ends, leaving the next wall's blend intact past it.
#[test]
fn a_window_near_a_rooms_corner_leaves_the_next_walls_blend_alone() {
    use scx_num::math::Affine;
    use scx_num::vector3d::{Point3, Vec3};
    let room = cut(
        &block([-25.0, -25.0, 0.0], [50.0, 50.0, 25.0]),
        &block([-20.0, -20.0, 5.0], [40.0, 40.0, 25.0]),
    );
    let feet = |b: &Brep, turn: &Affine| -> Vec<EdgeId> {
        let inv = turn.inverse().unwrap();
        b.edges()
            .filter(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                        let p = inv.apply(curve.point(interval.evaluate(*t)));
                        (p.z - 5.0).abs() < 1e-6
                            && ((p.x - 20.0).abs() < 1e-6 || (p.y - 20.0).abs() < 1e-6)
                    })
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let mut out = Vec::new();
    for deg in [0.0_f64, 37.0] {
        let turn =
            Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), deg.to_radians()).unwrap();
        let whole = moved(&room, &turn);
        let dists: &[f64] = if deg == 0.0 {
            &[1.0, 3.0, 6.0, 12.0]
        } else {
            &[1.0, 3.0, 6.0]
        };
        for &d in dists {
            let y0 = 20.0 - d - 3.0;
            // ends at x 15, where the wall's own blend of 5 ends
            let win = moved(&block([15.0, y0, 5.0], [15.0, 3.0, 1.0]), &turn);
            for round in [true, false] {
                let of = |b: &Brep| vec![asked(feet(b, &turn), round, 5.0)];
                let case = format!("room corner d {d}, round {round}, turned {deg}");
                out.extend(before_and_after(&case, (&whole, &win), of));
            }
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// Two bosses of radius 9 standing on a base, a slot 3 wide and 1 high flush with the base right
/// through the first boss along the line joining the two, both feet blended in one go: at 30 apart
/// the two blends overlap and are one solid, so the slot's cut ends where the slotted boss's own
/// blend ends, leaving the other boss's blend alone past it.
#[test]
fn a_window_in_a_boss_leaves_an_overlapping_bosss_foot_alone() {
    let boss_at = |x: f64, deg: f64| {
        let a = deg.to_radians();
        let f = frame(
            [x, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [fmath::cos(a), fmath::sin(a), 0.0],
        );
        with_cx(|cx| scx_make::cylinder(&f, mm(9.0), mm(20.0), cx).unwrap().body)
    };
    let foot_at = |b: &Brep, cx_pos: f64| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                        let p = curve.point(interval.evaluate(*t));
                        p.z.abs() < 1e-6 && (fmath::hypot(p.x - cx_pos, p.y) - 9.0).abs() < 1e-6
                    })
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let base = block([-30.0, -30.0, -5.0], [100.0, 60.0, 5.0]);
    let mut out = Vec::new();
    for apart in [30.0, 40.0] {
        let seams: &[f64] = if apart == 30.0 {
            &[0.0, 90.0, 180.0]
        } else {
            &[0.0]
        };
        for &seam in seams {
            let whole = union(&union(&base, &boss_at(0.0, seam)), &boss_at(apart, seam));
            for &(r1, r2) in &[(5.0, 9.0), (9.0, 5.0)] {
                // ends where the slotted boss's own round ends (9 + r1)
                let win = block([-9.0 - r1, -1.5, 0.0], [2.0 * (9.0 + r1), 3.0, 1.0]);
                let of = |b: &Brep| {
                    vec![
                        asked(foot_at(b, 0.0), true, r1),
                        asked(foot_at(b, apart), true, r2),
                    ]
                };
                let case = format!("bosses {apart} apart, seam {seam}, {r1}/{r2}");
                out.extend(before_and_after(&case, (&whole, &win), of));
            }
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A window near a room's corner under a wider ceiling chamfer on the same wall: the next wall's
/// foot chamfer merges at the corner, while the ceiling chamfer reaches 6 mm into the room over the
/// window (past the 2.5 mm foot chamfer). The window's cut takes all of the ceiling chamfer before it,
/// both unrotated and turned 37° (with a flat-top window 2 mm wide at z 14, where a world-axis box would
/// overshoot past x 14). Low down, where only the foot chamfer stands before the window, the cut ends with
/// it, at x 17.5, and leaves the next wall's foot chamfer whole past that.
#[test]
fn a_window_near_a_rooms_corner_still_takes_a_ceilings_blend_over_it() {
    use scx_num::math::Affine;
    use scx_num::vector3d::{Point3, Vec3};
    let room = cut(
        &block([-25.0, -25.0, 0.0], [50.0, 50.0, 22.0]),
        &block([-20.0, -20.0, 5.0], [40.0, 40.0, 12.0]),
    );
    // flat-topped gable: 1 high at its jambs (under the 2.5 foot chamfer) and rising to a 2 mm
    // wide top at z 14 (under the ceiling chamfer of 9 at z 17, which reaches x 14 at z 14)
    let gable = [
        [16.0, 5.0],
        [19.0, 5.0],
        [19.0, 6.0],
        [18.5, 14.0],
        [16.5, 14.0],
        [16.0, 6.0],
    ];
    // the right cut: before the foot chamfer, up to z 7.5, no deeper than that chamfer
    let win_base = along_x(&gable, [14.0, 30.0]);
    let deep_low = block([10.0, 10.0, 0.0], [7.5, 15.0, 7.5]);
    let right_base = cut(&win_base, &deep_low);
    // the next wall's chamfer is 2.5 - t wide at t over the floor, and the window comes to within
    // 1 of that wall, a sixteenth further off for each unit over its jambs: 19/17 square. A cut to x 14
    // there too would take 3.5 of its length
    let deep = 3.5 * 19.0 / 17.0;
    for deg in [0.0_f64, 37.0] {
        let turn =
            Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), deg.to_radians()).unwrap();
        let inv = turn.inverse().unwrap();
        let wall_a_edge = |b: &Brep, z: f64| -> Vec<EdgeId> {
            b.edges()
                .filter(|e| match e.shape() {
                    scx_brep::EdgeShape::Curve { curve, interval } => {
                        [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                            let p = inv.apply(curve.point(interval.evaluate(*t)));
                            (p.x - 20.0).abs() < 1e-6 && (p.z - z).abs() < 1e-6
                        })
                    }
                    scx_brep::EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        let wall_b_foot = |b: &Brep| -> Vec<EdgeId> {
            b.edges()
                .filter(|e| match e.shape() {
                    scx_brep::EdgeShape::Curve { curve, interval } => {
                        [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                            let p = inv.apply(curve.point(interval.evaluate(*t)));
                            (p.y - 20.0).abs() < 1e-6 && (p.z - 5.0).abs() < 1e-6
                        })
                    }
                    scx_brep::EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .collect()
        };
        let whole = moved(&room, &turn);
        let win = moved(&win_base, &turn);
        let right_win = moved(&right_base, &turn);
        let of = |b: &Brep| {
            let mut feet = wall_a_edge(b, 5.0);
            feet.extend(wall_b_foot(b));
            vec![
                asked(feet, false, 2.5),
                asked(wall_a_edge(b, 17.0), false, 9.0),
            ]
        };
        let first = blended(&whole, &of(&whole), &Settings::new()).unwrap();
        let right = vol(&cut(&first.done.body, &right_win));
        assert!((right - 37_499.434_211).abs() < 1e-5, "{right}");
        let long = vol(&cut(&first.done.body, &win));
        assert!((right - long - deep).abs() < 1e-5, "{right} and {long}");
        let body = cut(&whole, &win);
        for proofs in MODES {
            let done = blended(&body, &of(&body), &Settings::new().with_proofs(proofs))
                .unwrap_or_else(|e| {
                    panic!("corner with ceiling chamfer turned {deg} {proofs:?}: {e:?}")
                });
            sound("corner with ceiling chamfer", &done.done.body);
            let volume = vol(&done.done.body);
            // nothing is left in the opening, above all not of the ceiling's chamfer
            let left = volume - vol(&cut(&done.done.body, &right_win));
            assert!(
                left.abs() < 1e-5,
                "corner with ceiling chamfer turned {deg} {proofs:?}: {left} left in the opening"
            );
            let short = right - volume;
            assert!(
                short.abs() < 1e-5,
                "corner with ceiling chamfer turned {deg} {proofs:?}: {short} short"
            );
        }
    }
}

/// The edges of `b` with every place `on`.
fn edges_along(b: &Brep, on: impl Fn(scx_num::vector3d::Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                let at = [0.0, 0.3, 0.7, 1.0].map(|t| curve.point(interval.evaluate(t)));
                at.into_iter().all(&on)
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Whether `p` has the coordinates given.
fn meets(p: scx_num::vector3d::Point3, at: [Option<f64>; 3]) -> bool {
    let on = |(x, a): (f64, Option<f64>)| a.is_none_or(|a| (x - a).abs() < 1e-6);
    [p.x, p.y, p.z].into_iter().zip(at).all(on)
}

/// A closed room, its walls at x 20 and at y 20 or -20, its floor at z 5 and its ceiling at z 17, and a
/// window through the wall at x 20, `off` from the next wall. In one call the feet of the window's wall
/// and of the next one and the ceiling's edge over the window are blended. Each a round or not, and its
/// size.
#[derive(Clone, Copy)]
struct RoomCorner {
    foot: (bool, f64),
    next: (bool, f64),
    ceiling: (bool, f64),
    off: f64,
    /// Whether the next wall is at y -20.
    mirrored: bool,
}

/// What [`a_cut_under_a_ceilings_blend_leaves_the_next_walls_foot`] starts from.
const CORNER: RoomCorner = RoomCorner {
    foot: (false, 2.5),
    next: (false, 2.5),
    ceiling: (false, 9.0),
    off: 1.0,
    mirrored: false,
};

impl RoomCorner {
    /// The room, its window, and the window as deep as it has to cut: to where the foot's own blend ends
    /// below `split`, and through the ceiling's over it.
    fn built(&self, split: f64) -> [Brep; 3] {
        let room = cut(
            &block([-25.0, -25.0, 0.0], [50.0, 50.0, 22.0]),
            &block([-20.0, -20.0, 5.0], [40.0, 40.0, 12.0]),
        );
        let y = 20.0 - self.off;
        let mut outline = [
            [y - 3.0, 5.0],
            [y, 5.0],
            [y, 6.0],
            [y - 0.5, 14.0],
            [y - 2.5, 14.0],
            [y - 3.0, 6.0],
        ];
        if self.mirrored {
            outline = outline.map(|[y, z]| [-y, z]);
            outline.reverse();
        }
        let window = along_x(&outline, [10.0, 30.0]);
        let low = block([5.0, -25.0, 0.0], [15.0 - self.foot.1, 50.0, split]);
        let right = cut(&window, &low);
        [room, window, right]
    }

    /// The blends asked of `b`, the room or what was cut of it, turned by `turn`.
    fn asks(&self, b: &Brep, turn: &scx_num::math::Affine) -> Vec<BlendAsk> {
        let inv = turn.inverse().unwrap();
        let side = if self.mirrored { -20.0 } else { 20.0 };
        let mut feet = edges_along(b, |p| meets(inv.apply(p), [Some(20.0), None, Some(5.0)]));
        let next = edges_along(b, |p| meets(inv.apply(p), [None, Some(side), Some(5.0)]));
        let over = edges_along(b, |p| meets(inv.apply(p), [Some(20.0), None, Some(17.0)]));
        // the window parts its wall's foot
        assert!(matches!(feet.len(), 1 | 2) && next.len() == 1 && over.len() == 1);
        let ask = |edges, (round, size)| asked(edges, round, size);
        let mut out = vec![ask(over, self.ceiling)];
        if self.next == self.foot {
            feet.extend(next);
        } else {
            out.push(ask(next, self.next));
        }
        out.push(ask(feet, self.foot));
        out
    }

    /// What is wrong with the blends, in both modes: refused, not the volume `truth`, which the room blended
    /// first and the right window cut after has too, or not open.
    fn faults(&self, case: &str, split: f64, turn: f64, truth: f64) -> Vec<String> {
        use scx_num::vector3d::{Point3, Vec3};
        let turn = scx_num::math::Affine::rotation(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            turn.to_radians(),
        )
        .unwrap();
        let [room, window, right] = self.built(split).map(|b| moved(&b, &turn));
        let first = blended(&room, &self.asks(&room, &turn), &Settings::new()).unwrap();
        let after = vol(&cut(&first.done.body, &right));
        assert!((after - truth).abs() < 1e-5, "{case}: {after}, not {truth}");
        let body = cut(&room, &window);
        let asks = self.asks(&body, &turn);
        let mut out = Vec::new();
        for proofs in MODES {
            match blended(&body, &asks, &Settings::new().with_proofs(proofs)) {
                Err(e) => out.push(format!("{case} {proofs:?}: {e:?}")),
                Ok(done) => {
                    sound(case, &done.done.body);
                    let v = vol(&done.done.body);
                    let left = v - vol(&cut(&done.done.body, &right));
                    if (v - truth).abs() > 1e-5 || left.abs() > 1e-5 {
                        let off = v - truth;
                        out.push(format!(
                            "{case} {proofs:?}: off by {off}, {left} left in it"
                        ));
                    }
                }
            }
        }
        out
    }
}

/// A window near a room's corner under a wider blend at the ceiling takes that blend as deep as it
/// reaches, and low down it ends where the foot's own blend ends: the next wall's foot is whole past
/// there. That holds for a ceiling's chamfer that ends over the feet's and at their top, for rounds at
/// the feet, and where the next wall's foot has a blend of its own size.
///
/// The volumes are integrals over the height, worked out by hand: at each height the room's section with
/// what the blends fill of it, less the window's width times its depth there.
#[test]
fn a_cut_under_a_ceilings_blend_leaves_the_next_walls_foot() {
    let chamfer = |size| (false, size);
    let ceiling = |size| RoomCorner {
        ceiling: chamfer(size),
        ..CORNER
    };
    let off = |off| RoomCorner { off, ..CORNER };
    let next = |next| RoomCorner { next, ..CORNER };
    let rounds = RoomCorner {
        foot: (true, 2.5),
        next: (true, 2.5),
        ..CORNER
    };
    let other = RoomCorner {
        mirrored: true,
        ..CORNER
    };
    let hand = [
        ("the other corner", other, 7.5, 37_499.434_211),
        // as deep as the feet at the window's top: nothing is cut further than they reach
        ("ceiling 5.5", ceiling(5.5), 7.5, 36_518.358_690),
        ("ceiling 7", ceiling(7.0), 7.5, 36_882.600_878),
        ("ceiling 9.5", ceiling(9.5), 7.5, 37_676.962_857),
        ("2 from the corner", off(2.0), 7.5, 37_499.966_146),
        // the next foot only touches the window
        ("2.5 from the corner", off(2.5), 7.5, 37_499.986_979),
        ("rounds at the feet", rounds, 7.5, 37_366.107_051),
        (
            "a smaller next foot",
            next(chamfer(1.5)),
            7.5,
            37_422.924_479,
        ),
    ];
    let mut out = Vec::new();
    for (case, room, split, truth) in hand {
        out.extend(room.faults(case, split, 0.0, truth));
    }
    out.extend(rounds.faults("rounds at the feet, turned", 7.5, 37.0, 37_366.107_051));
    assert!(out.is_empty(), "{out:#?}");
}

/// Each blend over a window is cut where it stands. The same room, its ceiling's edge chamfered by 9: that
/// face is z = 28 - x, and passes the end of the foot's chamfer, x 17.5, at z 10.5.
///
/// - with a block against the next wall, its foot chamfered by 8, and so up to z 13 at its side. Past
///   x 17.5 it runs into the ceiling's chamfer, and is left up to that face.
/// - with the upright edge between the two walls chamfered by 4. That stands beside the window at every
///   height, so the cut goes straight to its end, and only past that leaves the next wall's foot. It comes
///   out of that foot, on the window's side, at y 20 - 17.5 / 17.
#[test]
fn each_blend_over_a_window_is_cut_where_it_stands() {
    let [room, window, _] = CORNER.built(7.5);
    let window = cut(&window, &block([5.0, -25.0, 0.0], [9.0, 50.0, 25.0]));
    // from x 10 to `x`, under the ceiling's face: an outline in x and the depth under z 20
    let under = |x: f64| {
        along_y(
            &[[10.0, 20.0], [x, 20.0], [x, x - 8.0], [10.0, 2.0]],
            -25.0,
            25.0,
        )
    };
    let blocked = union(&room, &block([0.0, 19.1, 4.0], [16.5, 1.9, 11.0]));
    let foot = [Some(20.0), None, Some(5.0)];
    let next = [None, Some(20.0), Some(5.0)];
    let upright = [Some(20.0), Some(20.0), None];
    let block_foot = [None, Some(19.1), Some(5.0)];
    let ceiling = [Some(20.0), None, Some(17.0)];
    let rows = [
        (
            "block",
            &blocked,
            cut(&window, &under(17.5)),
            vec![
                (vec![foot], 2.5),
                (vec![block_foot], 8.0),
                (vec![ceiling], 9.0),
            ],
        ),
        (
            "upright edge",
            &room,
            cut(&window, &under(16.0 + 17.5 / 17.0)),
            vec![
                (vec![foot, next], 2.5),
                (vec![upright], 4.0),
                (vec![ceiling], 9.0),
            ],
        ),
    ];
    let mut out = Vec::new();
    for (case, whole, right, asks) in rows {
        let of = |b: &Brep| -> Vec<BlendAsk> {
            let on = |lines: &[[Option<f64>; 3]]| {
                edges_along(b, |p| lines.iter().any(|at| meets(p, *at)))
            };
            let asks = asks.iter();
            asks.map(|(lines, size)| asked(on(lines), false, *size))
                .collect()
        };
        let first = blended(whole, &of(whole), &Settings::new()).unwrap();
        let truth = vol(&cut(&first.done.body, &right));
        let body = cut(whole, &window);
        for proofs in MODES {
            match blended(&body, &of(&body), &Settings::new().with_proofs(proofs)) {
                Err(e) => out.push(format!("{case} {proofs:?}: {e:?}")),
                Ok(done) => {
                    sound(case, &done.done.body);
                    let off = vol(&done.done.body) - truth;
                    // the cut ends past the face's box, by the resolution
                    if off.abs() > 1e-4 {
                        out.push(format!("{case} {proofs:?}: off by {off}"));
                    }
                }
            }
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A wall that leans back above a foot (`x = 20` up to `z = 15`, then leaning back to `x = 21` at
/// `z = 25`) meeting a perpendicular wall (`y = 20`) at a room corner, with a gabled window 1 mm
/// from the corner coming out through both the upright and leaning wall faces: both feet blended by
/// 2.5 (round and chamfer) keep all of the window's own blend and leave the next wall's blend alone
/// past it.
#[test]
fn a_window_in_a_leaning_wall_near_a_corner_leaves_the_next_wall_alone() {
    let long_x = |points: &[[f64; 2]]| {
        let down: Vec<[f64; 2]> = points.iter().map(|[x, z]| [*x, 20.0 - z]).collect();
        along_y(&down, -20.0, 25.0)
    };
    let wall_a = [
        [20.0, 10.0],
        [28.0, 10.0],
        [28.0, 25.0],
        [21.0, 25.0],
        [20.0, 15.0],
    ];
    let room = union(
        &union(
            &block([-20.0, -20.0, 0.0], [48.0, 45.0, 12.0]),
            &long_x(&wall_a),
        ),
        &block([-20.0, 20.0, 12.0], [48.0, 5.0, 13.0]),
    );
    let gable = [
        [16.0, 12.0],
        [19.0, 12.0],
        [19.0, 13.0],
        [17.5, 18.0],
        [16.0, 13.0],
    ];
    // ends at x 17.5, where the foot blend of 2.5 ends
    let win = along_x(&gable, [17.5, 32.0]);
    let feet = |b: &Brep| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                        let p = curve.point(interval.evaluate(*t));
                        (p.z - 12.0).abs() < 1e-6
                            && ((p.x - 20.0).abs() < 1e-6 || (p.y - 20.0).abs() < 1e-6)
                    })
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let mut out = Vec::new();
    for round in [true, false] {
        let case = format!("leaning wall near corner, round {round}");
        out.extend(before_and_after(&case, (&room, &win), |b| {
            vec![asked(feet(b), round, 2.5)]
        }));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// An upright cylinder standing at `at`, its seam `deg` round from x.
fn upright(at: [f64; 3], r: f64, h: f64, deg: f64) -> Brep {
    let a = deg.to_radians();
    let f = frame(at, [0.0, 0.0, 1.0], [fmath::cos(a), fmath::sin(a), 0.0]);
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

/// The edges of `b` on the level circle of radius `r` about `at`.
fn level_circle(b: &Brep, at: [f64; 3], r: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            scx_brep::EdgeShape::Curve { curve, interval } => {
                [0.0, 0.3, 0.7, 1.0].iter().all(|t| {
                    let p = curve.point(interval.evaluate(*t));
                    let off = fmath::hypot(p.x - at[0], p.y - at[1]) - r;
                    off.abs() < 1e-6 && (p.z - at[2]).abs() < 1e-6
                })
            }
            scx_brep::EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// A plate 180 square, its top at z 0, with a post of radius 5 on it at [`POST`]. The post is far from
/// every opening below. Its foot is blended in the same call, so that there is another blend that adds
/// material: only then the cut of an opening is ended where the blends over it end.
fn plate_with_a_post() -> Brep {
    union(
        &block([-90.0, -90.0, -5.0], [180.0, 180.0, 5.0]),
        &upright(POST, 5.0, 20.0, 0.0),
    )
}

const POST: [f64; 3] = [0.0, 70.0, 0.0];

/// A disc of radius 24.5 on a plate, a boss of radius 18 on it, and a slot along x right through both,
/// from 3 under the disc's top to 1 over it. The blend of 5 at the boss's foot stands over the slot as
/// far as the disc's rim. The rim's arc across the slot's floor reaches further out there than the
/// slot's walls do, and the slot has to stay open up to it.
#[test]
fn a_slot_through_a_boss_on_a_disc_is_open_up_to_the_discs_rim() {
    let top = [0.0, 0.0, 8.0];
    let whole = union(
        &union(&plate_with_a_post(), &upright([0.0; 3], 24.5, 8.0, 90.0)),
        &upright(top, 18.0, 25.0, 90.0),
    );
    let mut out = Vec::new();
    for half in [3.0, 8.0] {
        let slot = block([-50.0, -half, 5.0], [100.0, 2.0 * half, 4.0]);
        for round in [true, false] {
            let case = format!("slot {} wide, round {round}", 2.0 * half);
            out.extend(before_and_after(&case, (&whole, &slot), |b| {
                vec![
                    asked(level_circle(b, top, 18.0), round, 5.0),
                    asked(level_circle(b, POST, 5.0), round, 2.0),
                ]
            }));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A round wall 2 thick on a plate, its inner foot blended by 5, and a window through it flush with the
/// plate, from y -6 to 30. The outer face's arcs reach furthest out at y 0: with the seam there that is
/// an end of theirs, else a place between their end and their middle. The window has to be open up to
/// there wherever the outer face's seam lies.
#[test]
fn a_window_in_a_round_wall_is_open_up_to_the_walls_outer_face() {
    let plate = plate_with_a_post();
    let window = block([4.0, -6.0, 0.0], [60.0, 36.0, 2.0]);
    let mut out = Vec::new();
    for seam in [0.0, 20.0, 90.0, 180.0] {
        let wall = cut(
            &upright([0.0; 3], 42.0, 25.0, seam),
            &upright([0.0, 0.0, -1.0], 40.0, 30.0, 90.0),
        );
        let whole = union(&plate, &wall);
        for round in [true, false] {
            let case = format!("outer seam {seam}, round {round}");
            out.extend(before_and_after(&case, (&whole, &window), |b| {
                vec![
                    asked(level_circle(b, [0.0; 3], 40.0), round, 5.0),
                    asked(level_circle(b, POST, 5.0), round, 2.0),
                ]
            }));
        }
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// A flat wall 2 thick on a plate, blended at both feet, by 5 before it and by 1 behind it, and a
/// window 1 high through it. The blend behind the wall is the window's to cut like the one before it:
/// the window has to be open on both sides.
#[test]
fn a_window_in_a_wall_blended_at_both_feet_is_open_on_both_sides() {
    let whole = union(
        &plate_with_a_post(),
        &block([0.0, -40.0, 0.0], [2.0, 80.0, 25.0]),
    );
    let mut out = Vec::new();
    for ([y0, y1], round) in [
        ([-3.0, 3.0], true),
        ([-3.0, 3.0], false),
        ([-10.0, 5.0], true),
    ] {
        // from where the one blend ends to where the other does
        let window = block([-5.0, y0, 0.0], [8.0, y1 - y0, 1.0]);
        let case = format!("window from y {y0} to {y1}, round {round}");
        out.extend(before_and_after(&case, (&whole, &window), |b| {
            vec![
                asked(feet_along_y(b, &[0.0], 0.0), round, 5.0),
                asked(feet_along_y(b, &[2.0], 0.0), round, 1.0),
                asked(level_circle(b, POST, 5.0), round, 2.0),
            ]
        }));
    }
    assert!(out.is_empty(), "{out:#?}");
}

/// The same slot with the seams of the disc and the boss elsewhere: in the slot's middle on either side,
/// in its floor beside the middle, and out of the slot.
#[test]
fn a_slot_through_a_boss_on_a_disc_is_open_wherever_the_seams_are() {
    let top = [0.0, 0.0, 8.0];
    let slot = block([-50.0, -3.0, 5.0], [100.0, 6.0, 4.0]);
    let mut out = Vec::new();
    for seam in [0.0, 5.0, 35.128, 180.0] {
        let whole = union(
            &union(&plate_with_a_post(), &upright([0.0; 3], 24.5, 8.0, seam)),
            &upright(top, 18.0, 25.0, seam),
        );
        out.extend(before_and_after(
            &format!("seam {seam}"),
            (&whole, &slot),
            |b| {
                vec![
                    asked(level_circle(b, top, 18.0), true, 5.0),
                    asked(level_circle(b, POST, 5.0), true, 2.0),
                ]
            },
        ));
    }
    assert!(out.is_empty(), "{out:#?}");
}
