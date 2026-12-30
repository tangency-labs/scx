// Written for solidcorex. Apache-2.0.
//! One picked piece of an edge a bore or a groove parts, chamfered by two lengths (row `PF11976`): the
//! chamfer ends on the opening's wall and beside it in one flat face, as an equal one does (row
//! `PF7443`), and the pieces nobody picked stay sharp.
//!
//! A block 60 x 30 x 20 with a bore of radius 6 down through it, its axis 2 inside the front: the front's
//! top edge is in two. A chamfer that takes `x` of the top and `z` of the front has `z (1 - s / x)` of the
//! front's height at `s` inside it. A line along the edge there runs to the bore's axis' plane, less
//! `sqrt(36 - (s - 2)^2)` where it meets the bore. With `s = 2 + 6 sin t` the integral of the second part is smooth
//! in `t` and taken by Simpson's rule.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BesideWhy, BlendAsk, Blended, Chamfer, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, edge_at, frame, mm, sound, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LEFT: [f64; 3] = [10.0, 0.0, 20.0];
const RIGHT: [f64; 3] = [50.0, 0.0, 20.0];

/// A bore of radius 6 down at `x`, 2 inside the front, from `floor` up.
fn bored(body: &Brep, x: f64, floor: f64, seam: f64) -> Brep {
    let to = [fmath::cos(seam), fmath::sin(seam), 0.0];
    let at = frame([x, 2.0, floor], [0.0, 0.0, 1.0], to);
    let bore = with_cx(|cx| scx_make::cylinder(&at, mm(6.0), mm(60.0), cx).unwrap().body);
    cut(body, &bore)
}

fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// The edge's top face, or its front.
fn face(body: &Brep, e: EdgeId, top: bool) -> FaceId {
    let mut faces = body.edge(e).unwrap().fins().map(|f| f.face);
    let level = |f: FaceId| {
        let uses = body.face(f).unwrap().loops().flat_map(scx_brep::Loop::uses);
        let ends = uses.flat_map(|u| u.edge().ends());
        ends.into_iter()
            .all(|v| (body.vertex(v).unwrap().point().z - 20.0).abs() < 1e-9)
    };
    faces.find(|f| level(*f) == top).unwrap()
}

fn chamfered(
    body: &Brep,
    at: [f64; 3],
    size: impl Fn(FaceId) -> Chamfer,
    top: bool,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edge = edge_at(body, at);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(size(face(body, edge, top))),
        section: Section::Chord,
    };
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend(body, &[ask], &mut cx)
}

/// What a bore takes of the chamfer's prism on one side of its axis (the module docs).
fn beside(x: f64, z: f64) -> f64 {
    let angle = |s: f64| fmath::asin(((s - 2.0) / 6.0).clamp(-1.0, 1.0));
    let (a, b) = (angle(0.0), angle(x));
    let f = |t: f64| {
        let c = 6.0 * fmath::cos(t);
        z * (1.0 - (2.0 + 6.0 * fmath::sin(t)) / x) * c * c
    };
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + sum) * h / 3.0
}

/// The chamfer takes `length` of its prism less what `bores` bores take, and is sound.
fn takes(case: &str, body: &Brep, done: &Blended, [x, z]: [f64; 2], (length, bores): (f64, f64)) {
    sound(case, &done.done.body);
    let truth = 0.5 * x * z * length - bores * beside(x, z);
    let took = vol(body) - vol(&done.done.body);
    assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
}

/// The chamfer [`takes`] what it should, and leaves the edge at `other` as it was.
fn right(
    case: &str,
    body: &Brep,
    done: &Blended,
    [x, z]: [f64; 2],
    (length, bores): (f64, f64),
    other: [f64; 3],
) {
    takes(case, body, done, [x, z], (length, bores));
    let kept = done.done.changes.edges.kept(edge_at(body, other));
    let [still] = kept[..] else {
        panic!("{case}: the other piece is no longer one edge");
    };
    assert_eq!(still, edge_at(&done.done.body, other), "{case}");
}

/// Each of the three pieces between two bores and beside them, picked alone, whichever bore was cut first.
/// The first cut gives the pieces their names, and after the blend the middle one stood under the last one's:
/// a saved pick of the last found it too (row `PF12132`). Each other piece is found as the one edge that lies
/// where it lay, and the picked one only off both.
#[test]
fn each_piece_is_found_again_whichever_bore_was_cut_first() {
    // the pieces' middles, each with how long its prism is to the bores' axes and how many it ends beside
    let pieces = [
        ([5.0, 0.0, 20.0], (16.0, 1.0)),
        ([30.0, 0.0, 20.0], (27.0, 2.0)),
        ([55.0, 0.0, 20.0], (17.0, 1.0)),
    ];
    let two = |first: f64, second: f64| {
        move |along| Chamfer::Distances {
            first: mm(first),
            second: mm(second),
            along,
        }
    };
    let (far, near) = ((43.0, 0.35), (16.0, 0.65));
    for order in [[far, near], [near, far]] {
        let body = (order.iter()).fold(plain(), |b, &(x, seam)| bored(&b, x, -1.0, seam));
        for (at, prism) in pieces {
            for (x, z) in [(9.0, 11.0), (3.0, 5.5)] {
                for proofs in MODES {
                    let case = format!("{order:?}, {at:?}, {x} by {z}, {proofs:?}");
                    let done = chamfered(&body, at, two(x, z), true, proofs).unwrap();
                    takes(&case, &body, &done, [x, z], prism);
                    let (out, changes) = (&done.done.body, &done.done.changes.edges);
                    let others = pieces.iter().filter(|p| p.0 != at);
                    let mut stay = Vec::new();
                    for &(other, _) in others {
                        let was = edge_at(&body, other);
                        let there = edge_at(out, other);
                        assert_eq!(changes.kept(was), [there], "{case}: {other:?}");
                        let same = (span(&body, was).iter().zip(&span(out, there)))
                            .all(|(a, b)| (a - b).abs() < 1e-9);
                        assert!(same, "{case}: {other:?}");
                        stay.push(there);
                    }
                    let picked = changes.kept(edge_at(&body, at));
                    // the ends beside the bores say they come from it; an end on the bore's wall alone does not
                    assert!(x < 8.0 || !picked.is_empty(), "{case}");
                    for e in picked {
                        assert!(out.edge(e).is_some() && !stay.contains(&e), "{case}: {e}");
                    }
                }
            }
        }
    }
}

/// Two distances either way round, a distance and an angle from either face, and two offsets, each past
/// the bore (8 deep on the edge) or within it, from either piece, wherever the bore's seam lies. Before,
/// each past the bore took both pieces and said nothing.
#[test]
fn a_chamfer_of_two_lengths_on_one_piece_stays_on_it() {
    // how far the chamfer runs along the top and down the front
    let pair = |first: f64, second: f64| {
        move |along| Chamfer::Distances {
            first: mm(first),
            second: mm(second),
            along,
        }
    };
    for seam in [0.0, 0.6131, 1.5, 3.0] {
        let body = bored(&plain(), 30.0, -1.0, seam);
        for proofs in MODES {
            for (at, other) in [(LEFT, RIGHT), (RIGHT, LEFT)] {
                for [a, b] in [[4.0, 5.0], [10.0, 12.0], [12.0, 9.0]] {
                    let case = format!("{a} {b} at {}, seam {seam}, {proofs:?}", at[0]);
                    let done = chamfered(&body, at, pair(a, b), true, proofs).unwrap();
                    right(&case, &body, &done, [a, b], (30.0, 1.0), other);
                    let done = chamfered(&body, at, pair(a, b), false, proofs).unwrap();
                    right(&case, &body, &done, [b, a], (30.0, 1.0), other);
                }
            }
        }
    }
    let body = bored(&plain(), 30.0, -1.0, 0.6131);
    let angle = fmath::atan(1.25);
    for proofs in MODES {
        let at_angle = |along| Chamfer::DistanceAngle {
            distance: mm(10.0),
            angle,
            along,
        };
        let done = chamfered(&body, LEFT, at_angle, true, proofs).unwrap();
        right(
            "angle to the top",
            &body,
            &done,
            [10.0, 12.5],
            (30.0, 1.0),
            RIGHT,
        );
        let done = chamfered(&body, RIGHT, at_angle, false, proofs).unwrap();
        right(
            "angle to the front",
            &body,
            &done,
            [12.5, 10.0],
            (30.0, 1.0),
            LEFT,
        );
        // square faces: the point 10 off the top and 12 off the front has its feet 12 along the top
        let offsets = |along| Chamfer::Offsets {
            first: mm(10.0),
            second: mm(12.0),
            along,
        };
        let done = chamfered(&body, LEFT, offsets, true, proofs).unwrap();
        right("offsets", &body, &done, [12.0, 10.0], (30.0, 1.0), RIGHT);
    }
}

/// Where the edge `e` of `body` ends, along the block.
fn span(body: &Brep, e: EdgeId) -> Vec<f64> {
    let ends = body.edge(e).unwrap().ends();
    let mut along: Vec<f64> = (ends.into_iter())
        .map(|v| body.vertex(v).unwrap().point().x)
        .collect();
    along.sort_by(f64::total_cmp);
    along
}

/// The middle one of three pieces, and a body whose every face is a net.
///
/// Filling the two bores makes the three pieces one edge. The changes name for each other piece the edge
/// that stays between the ends it had, and no other (row `PF12132`: the right one had the left one too),
/// and for the picked one none of the two.
#[test]
fn the_middle_piece_and_a_copy_in_nets_are_chamfered_alone_too() {
    let two = |along| Chamfer::Distances {
        first: mm(10.0),
        second: mm(12.0),
        along,
    };
    let body = bored(&bored(&plain(), 15.0, -1.0, 0.0), 45.0, -1.0, 0.0);
    for proofs in MODES {
        let done = chamfered(&body, [30.0, 0.0, 20.0], two, true, proofs).unwrap();
        takes("middle", &body, &done, [10.0, 12.0], (30.0, 2.0));
        for other in [[3.0, 0.0, 20.0], [57.0, 0.0, 20.0]] {
            let was = edge_at(&body, other);
            let there = edge_at(&done.done.body, other);
            assert_eq!(done.done.changes.edges.kept(was), [there], "{other:?}");
            let (before, after) = (span(&body, was), span(&done.done.body, there));
            let same = before.iter().zip(&after).all(|(a, b)| (a - b).abs() < 1e-9);
            assert!(same, "{before:?}, now {after:?}");
        }
        let picked = (done.done.changes.edges).kept(edge_at(&body, [30.0, 0.0, 20.0]));
        for e in picked {
            let at = span(&done.done.body, e);
            assert!(at[0] > 9.0 && at[1] < 51.0, "of the picked one: {at:?}");
        }
    }
    let body = bored(&plain(), 30.0, -1.0, 0.0);
    let nets = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    let done = chamfered(&nets, LEFT, two, true, Proofs::Sample).unwrap();
    let took = vol(&nets) - vol(&done.done.body);
    let truth = 0.5 * 10.0 * 12.0 * 30.0 - beside(10.0, 12.0);
    assert!((took - truth).abs() < 1e-4, "nets: {took}, not {truth}");
}

/// A block 40 x 24 x 18, a bore of radius 5 down at 20 along it and 2 inside the front, its floor 10 deep.
/// The chamfer on one piece stays within the bore's width and runs past its floor, and its rail lies
/// about as far beyond the bore's axis as the edge lies before it: exactly as far, a hair off, and well off.
/// Before, exactly as far took both pieces and said nothing (row `PF12130`).
#[test]
fn a_rail_as_far_past_the_bores_axis_as_the_edge_leaves_the_other_piece() {
    let plain = block([0.0; 3], [40.0, 24.0, 18.0]);
    // the chamfer's height times the length left beside the bore, by Simpson
    let truth = |x: f64, z: f64| {
        let left = |s: f64| z * (1.0 - s / x) * (20.0 - (25.0 - (s - 2.0) * (s - 2.0)).sqrt());
        let (n, h) = (2000, x / 2000.0);
        let sum: f64 = (1..n)
            .map(|i| left(h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
            .sum();
        (left(0.0) + left(x) + sum) * h / 3.0
    };
    for seam in [0.0, 0.6131, 1.5, 3.0] {
        let to = [fmath::cos(seam), fmath::sin(seam), 0.0];
        let at = frame([20.0, 2.0, 8.0], [0.0, 0.0, 1.0], to);
        let bore = with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(30.0), cx).unwrap().body);
        let body = cut(&plain, &bore);
        for proofs in MODES {
            for x in [
                3.0,
                4.0 - 1e-7,
                4.0_f64.next_down(),
                4.0,
                4.0_f64.next_up(),
                4.0 + 1e-7,
                5.0,
            ] {
                for (along, other) in [(5.0, 35.0), (35.0, 5.0)] {
                    let [edge, other] = [along, other].map(|x| edge_at(&body, [x, 0.0, 18.0]));
                    let top = body.edge(edge).unwrap().fins().map(|f| f.face).find(|f| {
                        let uses = body
                            .face(*f)
                            .unwrap()
                            .loops()
                            .flat_map(scx_brep::Loop::uses);
                        uses.flat_map(|u| u.edge().ends())
                            .all(|v| (body.vertex(v).unwrap().point().z - 18.0).abs() < 1e-9)
                    });
                    let ask = BlendAsk {
                        edges: vec![edge],
                        size: Size::Chamfer(Chamfer::Distances {
                            first: mm(x),
                            second: mm(12.0),
                            along: top.unwrap(),
                        }),
                        section: Section::Chord,
                    };
                    let case = format!("{x} from {along}, seam {seam}, {proofs:?}");
                    let settings = Settings::new().with_proofs(proofs);
                    let (doc, mut scratch, stop) =
                        (Document::default(), Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let done = scx_blend::blend(&body, &[ask], &mut cx).unwrap();
                    sound(&case, &done.done.body);
                    let took = vol(&body) - vol(&done.done.body);
                    let truth = truth(x, 12.0);
                    assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
                    assert_eq!(done.done.changes.edges.kept(other).len(), 1, "{case}");
                }
            }
        }
    }
}

/// A block 15 x 12 x 10, a bore of radius 2.125 down at 5 along it and 1 inside the front, to `floor`:
/// the volumes of a chamfer on the piece left of it, each the integral of its height over the length left,
/// `5 - sqrt(2.125^2 - (s - 1)^2)`, worked out by hand and apart from any kernel.
///
/// 2.5 by 9 stays within the bore's width and runs past its floor, 6 deep: no filling is needed, and its
/// end is the bore's cylinder carried down. Nothing is cut out under the bore.
#[test]
fn a_chamfer_within_the_bores_width_ends_on_the_wall_carried_down() {
    let plain = block([0.0; 3], [15.0, 12.0, 10.0]);
    for (floor, x, z, truth) in [
        (4.0, 2.5, 9.0, 33.381_058_870),
        (4.0, 2.5, 6.0, 22.254_039_247),
        (-1.0, 5.0, 6.0, 50.803_301_035),
    ] {
        let at = frame([5.0, 1.0, floor], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let bore = with_cx(|cx| {
            scx_make::cylinder(&at, mm(2.125), mm(20.0), cx)
                .unwrap()
                .body
        });
        let body = cut(&plain, &bore);
        let edge = edge_at(&body, [1.0, 0.0, 10.0]);
        let top = body.edge(edge).unwrap().fins().map(|f| f.face).find(|f| {
            let uses = body
                .face(*f)
                .unwrap()
                .loops()
                .flat_map(scx_brep::Loop::uses);
            uses.flat_map(|u| u.edge().ends())
                .all(|v| (body.vertex(v).unwrap().point().z - 10.0).abs() < 1e-9)
        });
        for proofs in MODES {
            let case = format!("{x} by {z}, floor {floor}, {proofs:?}");
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Distances {
                    first: mm(x),
                    second: mm(z),
                    along: top.unwrap(),
                }),
                section: Section::Chord,
            };
            let settings = Settings::new().with_proofs(proofs);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let done = scx_blend::blend(&body, &[ask], &mut cx).unwrap();
            sound(&case, &done.done.body);
            let took = vol(&body) - vol(&done.done.body);
            assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
        }
    }
}

/// Past the floor of a bore 9 deep the chamfer is refused, naming the larger of the two lengths that
/// stays on the wall, the other in proportion: a hair under that pair builds.
#[test]
fn past_the_bores_floor_the_largest_pair_is_named() {
    let body = bored(&plain(), 30.0, 11.0, 0.0);
    let two = |k: f64| {
        move |along| Chamfer::Distances {
            first: mm(10.0 * k),
            second: mm(12.0 * k),
            along,
        }
    };
    for proofs in MODES {
        let refused = chamfered(&body, LEFT, two(1.0), true, proofs).map(|_| ());
        let Err(InsertError::BesideOpening {
            why: BesideWhy::WallEnds { fits },
            ..
        }) = refused
        else {
            panic!("{proofs:?}: {refused:?}");
        };
        assert!((fits.mm() - 9.0).abs() < 1e-3, "{proofs:?}: {}", fits.mm());
        let k = 0.999 * fits.mm() / 12.0;
        let done = chamfered(&body, LEFT, two(k), true, proofs).unwrap();
        right(
            "the pair named",
            &body,
            &done,
            [10.0 * k, 12.0 * k],
            (30.0, 1.0),
            RIGHT,
        );
    }
}

/// The blend `size` of the piece of the top's front edge at `x` along a block 15 long, 10 high and
/// `deep`, a bore of radius 2.125 down at 5 along it and 1 inside the front, its floor at `floor`.
fn beside_a_bore(
    [deep, floor, x]: [f64; 3],
    size: impl Fn(FaceId) -> Chamfer,
    proofs: Proofs,
) -> (Brep, Result<Blended, InsertError>) {
    let at = frame([5.0, 1.0, floor], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let bore = with_cx(|cx| {
        scx_make::cylinder(&at, mm(2.125), mm(20.0), cx)
            .unwrap()
            .body
    });
    let body = cut(&block([0.0; 3], [15.0, deep, 10.0]), &bore);
    let edge = edge_at(&body, [x, 0.0, 10.0]);
    let level = |f: &FaceId| {
        let uses = body
            .face(*f)
            .unwrap()
            .loops()
            .flat_map(scx_brep::Loop::uses);
        uses.flat_map(|u| u.edge().ends())
            .all(|v| (body.vertex(v).unwrap().point().z - 10.0).abs() < 1e-9)
    };
    let top = (body.edge(edge).unwrap().fins().map(|f| f.face)).find(level);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(size(top.unwrap())),
        section: Section::Chord,
    };
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = scx_blend::blend(&body, &[ask], &mut cx);
    (body, done)
}

/// A chamfer whose rail touches the bore's far side, 3.125 inside the front, 7 down past the bore's
/// floor: no flat end lies within the bore, so it has none and is refused. Before, it took both pieces,
/// 121.554371395, and said nothing (row `PF12205`). A hair less ends on the bore: the integral of
/// `7 (1 - s / x) (L - sqrt(2.125^2 - (s - 1)^2))` over `s` to `x`, `L` = 5 or 10.
#[test]
fn a_rail_that_touches_the_bores_far_side_never_takes_the_other_piece() {
    for proofs in MODES {
        for (along, length) in [(1.0, 5.0), (14.0, 10.0)] {
            for x in [3.1249, 3.125] {
                let case = format!("{x} from {along}, {proofs:?}");
                let two = |top| Chamfer::Distances {
                    first: mm(x),
                    second: mm(7.0),
                    along: top,
                };
                let (body, done) = beside_a_bore([12.0, 4.0, along], two, proofs);
                if x > 3.1249 {
                    assert!(
                        matches!(done, Err(InsertError::RunsIntoUnpicked { .. })),
                        "{case}: {:?}",
                        done.map(|d| vol(&body) - vol(&d.done.body))
                    );
                    continue;
                }
                let done = done.unwrap();
                sound(&case, &done.done.body);
                // `s = 1 + 2.125 sin t`, smooth at the far side, by Simpson's rule
                let r = 2.125;
                let (a, b) = (fmath::asin(-1.0 / r), fmath::asin((x - 1.0) / r));
                let f = |t: f64| {
                    let c = r * fmath::cos(t);
                    7.0 * (1.0 - (1.0 + r * fmath::sin(t)) / x) * (length - c) * c
                };
                let h = (b - a) / 2000.0;
                let inner: f64 = (1..2000)
                    .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
                    .sum();
                let truth = (f(a) + f(b) + inner) * h / 3.0;
                let took = vol(&body) - vol(&done.done.body);
                assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
            }
        }
    }
}

/// A block 4 deep, its bore right through: a chamfer that takes the whole depth of the top, or runs past
/// it, on one of the two pieces. The top is not that piece's alone, so taking all of it took the other
/// piece too, with a warning of the far edge only (row `PF12131`). It is refused, whichever piece is
/// picked.
#[test]
fn a_chamfer_wider_than_the_top_never_takes_the_other_piece() {
    for proofs in MODES {
        for along in [1.0, 14.0] {
            for d in [4.1, 6.0] {
                let (body, done) =
                    beside_a_bore([4.0, -1.0, along], |_| Chamfer::Equal(mm(d)), proofs);
                let took = done.map(|d| vol(&body) - vol(&d.done.body));
                assert!(
                    matches!(
                        took,
                        Err(InsertError::BesideOpening { .. }
                            | InsertError::RunsIntoUnpicked { .. })
                    ),
                    "{d} from {along}, {proofs:?}: {took:?}"
                );
            }
        }
    }
}
