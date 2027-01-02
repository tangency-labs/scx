// Written for solidcorex. Apache-2.0.
//! Two picked pieces of one edge parted by a slot: a chamfer with two lengths (#4684), and a slot whose
//! floor begins farther in, behind a deeper front (#4685).
//!
//! The block is 60 by 30 by 20, the slot 2 wide and 1 deep across its front top edge, unless a test says
//! another. A chamfer `t` along the top and `d` down the front takes `60 t d / 2` of the whole edge; of that
//! the slot, `h` deep, has taken 2 wide the piece over its floor, `t (h - h^2 / (2 d))`. At the floor's level
//! the chamfer reaches `t (1 - h / d)` behind the front.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BesideWhy, BlendAsk, BlendOptions, Chamfer, EndStyle, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, FaceId};

use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::curved_setback::refined_twin;
use crate::sc::b5::{chamfer_ask, g2_ask, mirror, moved, round_ask, with_cx};
use crate::sc::{
    block, common, cut, cylinder, edges_at, extrude_xy, mm, polygon, sound, union, vol,
};

const LEFT: [f64; 3] = [14.7, 0.0, 20.0];
const RIGHT: [f64; 3] = [45.3, 0.0, 20.0];
const STYLES: [EndStyle; 3] = [EndStyle::AsBefore, EndStyle::Square, EndStyle::RunOn];

fn slab() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// The slab with a slot 2 wide and `deep`, from the front to `to` behind it.
fn slotted(b: &Brep, deep: f64, to: f64) -> Brep {
    cut(
        b,
        &block([29.0, -1.0, 20.0 - deep], [2.0, 1.0 + to, deep + 5.0]),
    )
}

/// The slot 1 deep and open at the back, and in front, as far as `to`, `deep`.
fn stepped(deep: f64, to: f64) -> Brep {
    slotted(&slotted(&slab(), 1.0, 40.0), deep, to)
}

/// The two pieces of the edge, the left one first.
fn pieces(b: &Brep) -> [EdgeId; 2] {
    edges_at(b, &[LEFT, RIGHT]).try_into().unwrap()
}

/// The top, and the front, beside one piece.
fn beside(b: &Brep, e: EdgeId) -> [FaceId; 2] {
    let faces: Vec<FaceId> = b.edge(e).unwrap().fins().map(|f| f.face).collect();
    // the front goes down to the slab's foot
    let low = |f: FaceId| {
        let uses = b.face(f).unwrap().loops().flat_map(scx_brep::Loop::uses);
        uses.flat_map(|u| u.edge().ends())
            .any(|v| b.vertex(v).unwrap().point().z < 1.0)
    };
    match faces[..] {
        [f, g] if low(g) && !low(f) => [f, g],
        [f, g] if low(f) && !low(g) => [g, f],
        _ => panic!("{faces:?}"),
    }
}

fn sized(edges: Vec<EdgeId>, size: Chamfer) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(size),
        section: Section::Chord,
    }
}

/// `t` along the top and `d` down the front at `e`, the first length on the top or on the front.
fn two(b: &Brep, e: EdgeId, [t, d]: [f64; 2], top_first: bool) -> BlendAsk {
    let [top, front] = beside(b, e);
    let (first, second, along) = if top_first {
        (t, d, top)
    } else {
        (d, t, front)
    };
    let (first, second) = (mm(first), mm(second));
    sized(
        vec![e],
        Chamfer::Distances {
            first,
            second,
            along,
        },
    )
}

/// What the `asks` take of `b`, the result sound.
fn taken(
    case: &str,
    b: &Brep,
    asks: &[BlendAsk],
    (proofs, ends): (Proofs, EndStyle),
) -> Result<f64, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        ends,
        ..BlendOptions::default()
    };
    let done = scx_blend::blend_with(b, asks, &opts, &mut cx)?;
    sound(case, &done.done.body);
    Ok(vol(b) - vol(&done.done.body))
}

/// The blend `ask` gives of a part takes `truth` of `b` and of its copy in splines, in both modes and at
/// every style of its ends.
fn takes(case: &str, b: &Brep, ask: impl Fn(&Brep) -> Vec<BlendAsk>, truth: f64) {
    for (kind, b) in [("as is", b.clone()), ("splines", refined_twin(b, false))] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for ends in STYLES {
                let case = format!("{case}, {kind}, {proofs:?}, {ends:?}");
                let v = taken(&case, &b, &ask(&b), (proofs, ends));
                let v = v.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                assert!((v - truth).abs() < 1e-6, "{case}: {v} and not {truth}");
            }
        }
    }
}

fn equal(b: &Brep) -> Vec<BlendAsk> {
    vec![chamfer_ask(pieces(b).to_vec(), 2.5)]
}

fn round(b: &Brep) -> Vec<BlendAsk> {
    vec![round_ask(pieces(b).to_vec(), 2.5)]
}

/// The part of #4684, and the slot blind, in three depths: over the chamfer's reach, at it and past it.
#[test]
fn a_chamfer_of_two_lengths_goes_on_under_the_floor() {
    for lengths @ [t, d] in [[2.5, 1.5], [1.5, 2.5]] {
        for (deep, to) in [
            (1.0, 40.0),
            (1.0, 10.0),
            (0.5, 40.0),
            (d, 40.0),
            (3.0, 40.0),
        ] {
            let b = slotted(&slab(), deep, to);
            let h = deep.min(d);
            let truth = 30.0 * t * d - 2.0 * t * (h - h * h / (2.0 * d));
            takes(
                &format!("{t} by {d}, {deep} deep as far as {to}"),
                &b,
                |b| pieces(b).map(|e| two(b, e, lengths, true)).to_vec(),
                truth,
            );
        }
    }
    // the two numbers of the issue
    assert!(
        (30.0_f64 * 3.75 - 2.0 * 2.5 * (1.0 - 1.0 / 3.0) - 109.166_666_666_666_67).abs() < 1e-12
    );
}

/// However the same chamfer is asked: on the top or on the front, the pieces in either order, both in one
/// request by the front they share, by its offsets, or by a length and an angle.
#[test]
fn one_chamfer_is_told_however_it_is_named() {
    let b = slotted(&slab(), 1.0, 40.0);
    let size = [2.5, 1.5];
    let truth = 112.5 - 10.0 / 3.0;
    for (first, second) in [(true, false), (false, true), (false, false)] {
        for turned in [false, true] {
            takes(
                &format!("{first} {second} {turned}"),
                &b,
                |b| {
                    let [l, r] = pieces(b);
                    let mut asks = vec![two(b, l, size, first), two(b, r, size, second)];
                    if turned {
                        asks.reverse();
                    }
                    asks
                },
                truth,
            );
        }
    }
    let one = |b: &Brep| {
        let mut ask = two(b, pieces(b)[0], size, false);
        ask.edges = pieces(b).to_vec();
        vec![ask]
    };
    takes("one request", &b, one, truth);
    let each = |b: &Brep, ask: fn(FaceId) -> Chamfer| {
        let of = |e| sized(vec![e], ask(beside(b, e)[0]));
        pieces(b).map(of).to_vec()
    };
    let off = |along| Chamfer::Offsets {
        first: mm(1.5),
        second: mm(2.5),
        along,
    };
    takes("offsets", &b, |b| each(b, off), truth);
    let angled = |along| Chamfer::DistanceAngle {
        distance: mm(2.5),
        angle: fmath::atan2(0.6, 1.0),
        along,
    };
    takes("an angle", &b, |b| each(b, angled), truth);
    // its other foot farther off than the length it is given by
    let steep = |along| Chamfer::DistanceAngle {
        distance: mm(1.0),
        angle: fmath::atan2(2.4, 1.0),
        along,
    };
    let under = 72.0 - 2.0 * (1.0 - 1.0 / 4.8);
    takes("a steep angle", &b, |b| each(b, steep), under);
    // one length, and the same one given twice
    let mixed = |b: &Brep| {
        let [l, r] = pieces(b);
        vec![chamfer_ask(vec![l], 2.5), two(b, r, [2.5; 2], true)]
    };
    takes("2.5, and 2.5 by 2.5", &b, mixed, 183.5);
}

/// The same lengths on the other sides are another chamfer: each ends on its wall.
#[test]
fn lengths_the_other_way_round_are_two_chamfers() {
    let b = slotted(&slab(), 1.0, 40.0);
    let [l, r] = pieces(&b);
    let asks = [two(&b, l, [2.5, 1.5], true), two(&b, r, [1.5, 2.5], true)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let v = taken("unlike", &b, &asks, (proofs, EndStyle::AsBefore)).unwrap();
        assert!((v - 58.0 * 1.875).abs() < 1e-6, "{v}");
    }
}

/// What a cap of a cylinder of radius `r` that comes `x` before the chamfer's line at the floor's level
/// leaves: the depth under the line, over the cap.
fn cap(r: f64, x: f64) -> f64 {
    let n = 200_000;
    let step = x / f64::from(n);
    let wide = |s: f64| 2.0 * (s * (2.0 * r - s)).sqrt();
    (0..n)
        .map(|i| (f64::from(i) + 0.5) * step)
        .map(|s| wide(s) * (x - s) * step)
        .sum()
}

/// The part of #4685: a round nose, its top level with the floor, that stands out of the step; as a part of
/// the floor it loses what the chamfer takes. One that stands clear of the floor is a post and stays whole.
#[test]
fn a_round_nose_of_the_floor_is_cut_and_a_post_is_not() {
    let nosed = |y: f64, top: f64| {
        let nose = cylinder([30.0, y, 5.0], [0.0, 0.0, 1.0], 0.6, top - 5.0);
        union(&stepped(10.0, 2.6), &nose)
    };
    assert!((cap(0.6, 0.1) - 0.001_814_14).abs() < 1e-7);
    for y in [2.01, 2.05, 2.08] {
        takes(
            &format!("{y}"),
            &nosed(y, 19.0),
            equal,
            181.25 + cap(0.6, 2.1 - y),
        );
    }
    for (y, top) in [(1.9, 19.0), (1.0, 19.0), (2.05, 19.2), (2.05, 20.0)] {
        takes(&format!("{y} up to {top}"), &nosed(y, top), equal, 181.25);
    }
}

/// A nose that only touches the step is no part of the floor: their tops stay two faces (#4023), and the
/// nose is kept whole as one that stands clear is. From an overlap past the resolution on it is one with the
/// floor, and the chamfer takes its tip off. The copy in splines is the same.
#[test]
fn a_nose_is_cut_from_an_overlap_with_the_step_on() {
    for (over, truth) in [
        (-2e-5, 181.25),
        (0.0, 181.25),
        (9e-6, 181.25),
        (1.1e-5, 181.25 + cap(0.6, 0.1 - 1.1e-5)),
        (1e-3, 181.25 + cap(0.6, 0.1 - 1e-3)),
    ] {
        let nose = cylinder([30.0, 2.0 + over, 5.0], [0.0, 0.0, 1.0], 0.6, 14.0);
        let b = union(&stepped(10.0, 2.6), &nose);
        takes(&format!("over by {over}"), &b, equal, truth);
    }
}

/// A front groove narrower or wider than the slot leaves part of the floor as it is, and the slot is not
/// read. Run on, each piece of a chamfer of two lengths is built on over it after the blend; else it is
/// refused by name, where ends on the two walls would leave what it takes of the floor.
#[test]
fn a_front_of_another_width_is_crossed_by_a_run_on_or_refused() {
    let lengths = [2.5, 1.5];
    let groove = |b: &Brep, x0: f64, wide: f64, to: f64, deep: f64| {
        cut(
            b,
            &block([x0, -1.0, 20.0 - deep], [wide, 1.0 + to, deep + 5.0]),
        )
    };
    // under the floor the chamfer is 5/6 wide and 0.5 deep
    let under = 0.5 * 0.5 * 5.0 / 6.0;
    let whole = 112.5;
    let over = lengths[0] * (1.0 - 1.0 / 3.0);
    // what it takes of the front past 1, 1.5 along the top and 0.9 down
    let past = 0.5 * 1.5 * 0.9;
    for (case, b, truth) in [
        (
            "narrower",
            groove(&slotted(&slab(), 1.0, 40.0), 29.5, 1.0, 1.0, 3.0),
            whole - 2.0 * over - under,
        ),
        (
            "wider",
            groove(&groove(&slab(), 29.5, 1.0, 40.0, 1.0), 29.0, 2.0, 1.0, 3.0),
            whole - over - (1.875 - past) - under,
        ),
    ] {
        for (kind, b) in [("as is", b.clone()), ("splines", refined_twin(&b, false))] {
            let asks = pieces(&b).map(|e| two(&b, e, lengths, true));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{case}, {kind}, {proofs:?}");
                let v = taken(&case, &b, &asks, (proofs, EndStyle::RunOn)).unwrap();
                assert!((v - truth).abs() < 1e-6, "{case}: {v} and not {truth}");
                for ends in [EndStyle::AsBefore, EndStyle::Square] {
                    let e = taken(&case, &b, &asks, (proofs, ends)).unwrap_err();
                    let named = matches!(
                        e,
                        InsertError::BesideOpening {
                            why: BesideWhy::HoleInFloor,
                            ..
                        }
                    );
                    assert!(named, "{case}, {ends:?}: {e:?}");
                }
            }
        }
    }
}

/// A round of even curvature over a floor farther in takes what the same round of the block without a slot
/// has in common with the slotted one.
#[test]
fn a_curvature_round_is_taken_over_the_step() {
    let whole = slab();
    let e = edges_at(&whole, &[[30.0, 0.0, 20.0]]);
    let rounded = with_cx(|cx| {
        scx_blend::blend_with(&whole, &[g2_ask(e, 2.5)], &BlendOptions::default(), cx).unwrap()
    });
    let taken = cut(&whole, &rounded.done.body);
    for (deep, at) in [(10.0, 0.3), (1.5, 0.3), (1.5, 1.0)] {
        let b = stepped(deep, at);
        let truth = vol(&common(&b, &taken));
        takes(
            &format!("{deep} deep as far as {at}"),
            &b,
            |b| vec![g2_ask(pieces(b).to_vec(), 2.5)],
            truth,
        );
    }
}

/// A groove across the top and down the front, and steps of other depths: under the floor, which begins
/// `at` behind the front, the chamfer takes `2 (1.5 - at)^2 / 2`, and before it what lies under the front's
/// own floor, `deep`.
#[test]
fn a_floor_that_begins_farther_in_is_crossed() {
    for deep in [1.5, 2.5, 3.0, 10.0, 21.0] {
        for at in [0.3, 1.0] {
            let b = stepped(deep, at);
            // before the step, over the part's own front floor
            let under = (2.5_f64 - deep).max(0.0);
            let front = if under > at {
                under * under - (under - at) * (under - at)
            } else {
                under * under
            };
            let truth = 181.25 + (1.5 - at) * (1.5 - at) + front;
            takes(&format!("{deep} deep as far as {at}"), &b, equal, truth);
        }
    }
}

/// Past the blend's reach, and under a round that passes before it, the floor changes nothing.
#[test]
fn a_floor_out_of_reach_changes_nothing() {
    let on_walls = 58.0 * 6.25 * (1.0 - core::f64::consts::FRAC_PI_4);
    takes("1.6", &stepped(10.0, 1.6), equal, 181.25);
    takes("1.0, a round", &stepped(10.0, 1.0), round, on_walls);
}

/// A post on the floor: out of reach it changes nothing, in reach each piece ends on its wall.
#[test]
fn a_post_on_a_floor_farther_in_is_kept() {
    let with = |y: f64| {
        union(
            &stepped(10.0, 0.5),
            &block([29.5, y, 18.0], [1.0, 1.0, 2.0]),
        )
    };
    takes("a post at 4", &with(4.0), equal, 182.25);
    takes("a post at 1.6", &with(1.6), equal, 181.25);
}

/// Whether a post is in the way is read by what of the chamfer's own section it holds, here 1.5 on the
/// top and 2.5 down the front: one that stands over the chamfer's line by 0.000015 reaches 0.000009 into it by
/// the shorter length and is crossed, one over it by 0.000019 stops each piece on its wall. The line is
/// `2.5 y / 1.5 + 17.5` high at `y`, and the floor is crossed from 0.5 to 0.9.
#[test]
fn a_post_at_the_line_of_a_chamfer_of_two_lengths_is_crossed_within_the_resolution() {
    let (y, on_walls) = (0.95, 58.0 * 0.5 * 1.5 * 2.5);
    for (over, truth) in [
        (0.000_015, on_walls + 0.4 * 0.4 * 2.5 / 1.5),
        (0.000_019, on_walls),
    ] {
        let high = 17.5 + 2.5 * y / 1.5 + over - 18.0;
        let post = block([29.5, y, 18.0], [1.0, 1.0, high]);
        let b = union(&stepped(10.0, 0.5), &post);
        let ask = |b: &Brep| pieces(b).map(|e| two(b, e, [1.5, 2.5], true)).to_vec();
        takes(&format!("a post over by {over}"), &b, ask, truth);
    }
}

/// A sill that ends before the blend does is a post from wall to wall.
#[test]
fn a_sill_before_the_reach_is_kept() {
    let b = union(
        &stepped(10.0, 8.0),
        &block([28.5, 1.0, 5.0], [3.0, 1.4, 14.0]),
    );
    takes("a sill", &b, equal, 181.25);
}

/// The same parts turned about a slanted axis and moved away, and mirrored, with the picks in either order.
#[test]
fn where_the_part_lies_and_the_order_of_the_picks_change_nothing() {
    let axis = Vec3::new(1.0, 2.0, 3.0);
    let turned = Affine::translation(Vec3::new(400.0, -300.0, 200.0))
        * Affine::rotation(Point3::ORIGIN, axis, 0.7).unwrap();
    let nose = cylinder([30.0, 2.05, 5.0], [0.0, 0.0, 1.0], 0.6, 14.0);
    let post = block([29.5, 4.0, 18.0], [1.0, 1.0, 2.0]);
    let parts = [
        (
            "two lengths",
            slotted(&slab(), 1.0, 40.0),
            [2.5, 1.5],
            112.5 - 10.0 / 3.0,
        ),
        ("a step", stepped(10.0, 0.5), [2.5; 2], 182.25),
        (
            "a post on it",
            union(&stepped(10.0, 0.5), &post),
            [2.5; 2],
            182.25,
        ),
        (
            "a nose",
            union(&stepped(10.0, 2.6), &nose),
            [2.5; 2],
            181.25 + cap(0.6, 0.05),
        ),
    ];
    for (case, b, size, truth) in &parts {
        // (the edges and faces keep their ids)
        let mut asks = pieces(b).map(|e| two(b, e, *size, true));
        for (at, to) in [("turned", &turned), ("mirrored", &mirror(0))] {
            let b = moved(b, to);
            for (kind, b) in [("as is", b.clone()), ("splines", refined_twin(&b, false))] {
                for order in ["as picked", "the other way"] {
                    asks.reverse();
                    let case = format!("{case}, {at}, {kind}, {order}");
                    let v = taken(&case, &b, &asks, (Proofs::Prove, EndStyle::AsBefore));
                    let v = v.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    assert!((v - truth).abs() < 1e-6, "{case}: {v} and not {truth}");
                }
            }
        }
    }
}

/// A floor that comes to a point in front, before the step it belongs to.
#[test]
fn a_pointed_floor_is_cut() {
    let tip = extrude_xy(
        polygon(&[[29.4, 3.0], [30.0, 0.5], [30.6, 3.0]]),
        Vec::new(),
        5.0,
        19.0,
    );
    // 0.48 wide for each mm from the tip on, 1 mm of it before the line: 0.48 / 6
    takes("a point", &union(&stepped(10.0, 2.6), &tip), equal, 181.33);
}

/// All that is charged is enough, but for a cylinder's copy in splines that is cut; one unit less and every part
/// of it is a spent budget, and a stop a stop. A grant that ends after the blend is made, as the edges it cut are
/// read, gives the blend and says that they were not read.
#[test]
fn a_short_grant_and_a_stop_are_heard() {
    let b = stepped(10.0, 1.0);
    let slot = slotted(&slab(), 1.0, 40.0);
    let two_lengths = pieces(&slot).map(|e| two(&slot, e, [2.5, 1.5], true));
    let nosed = |y: f64| {
        let nose = cylinder([30.0, y, 5.0], [0.0, 0.0, 1.0], 0.6, 14.0);
        refined_twin(&union(&stepped(10.0, 2.6), &nose), false)
    };
    let (touching, overlapping) = (nosed(2.0), nosed(2.05));
    for (b, asks, exact) in [
        (&b, equal(&b), true),
        (&slot, two_lengths.to_vec(), true),
        (&touching, equal(&touching), true),
        // (with a cylinder put back on its surface a blend needs more than it says it took)
        (&overlapping, equal(&overlapping), false),
    ] {
        let run = |limit: u64, stop: &Stop| {
            let doc = Document::default();
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
            let done = scx_blend::blend_with(b, &asks, &BlendOptions::default(), &mut cx);
            let unread = |w: &Warning| w.kind == WarningKind::BlendCutsUnread;
            let done = done.map(|d| d.done.report.warnings.iter().any(unread));
            (cx.scratch.charged(), done)
        };
        let (whole, done) = run(u64::MAX / 2, &Stop::new());
        assert!(!done.unwrap());
        if exact {
            assert!(!run(whole, &Stop::new()).1.unwrap());
        }
        let parts = (0..40).map(|i| whole * i / 40).chain([whole - 1]);
        for limit in parts {
            match run(limit, &Stop::new()).1 {
                Ok(unread) => assert!(unread, "{limit} of {whole}: a blend that says nothing"),
                Err(short) => {
                    assert_eq!(short.kind(), ErrorKind::Exhausted, "{limit}: {short:?}");
                }
            }
        }
        let set = Stop::new();
        set.set();
        let stopped = run(u64::MAX / 2, &set).1.unwrap_err();
        assert_eq!(stopped.kind(), ErrorKind::Cancelled, "{stopped:?}");
    }
}
