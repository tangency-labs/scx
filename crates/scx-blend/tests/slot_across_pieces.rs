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

use crate::sc::b5::{chamfer_ask, round_ask};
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
    b.edges()
        .filter(|e| {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let m = curve.point(interval.evaluate(0.5));
            (fmath::hypot(m.x, m.y) - 20.0).abs() < 1e-4 && (m.z - 12.0).abs() < 1e-4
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
    let chipped = cut(
        &block([0.0, -3.0, 7.0], [50.0, 6.0, 8.0]),
        &block([22.0, -0.5, 6.0], [2.0, 1.0, 4.0]),
    );
    let body = cut(&whole, &chipped);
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
