// Written for solidcorex. Apache-2.0.
//! A post standing in a half-round groove that a blend passes over is not cut (row PF13296, #4029).
//!
//! The part: a block 60 x 30 x 20, its top at z = 20, a groove of radius 1 about the line x = 30,
//! z = 20 cut across the front top edge, and a post on the groove's floor. The blend takes what it takes
//! without the post, or is refused by a name that leads to the post.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, common, cut, edge_at, frame, mm, sound, union, vol, with_cx};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
/// The two pieces of the edge, by a place on each.
const LEFT: f64 = 10.0;
const RIGHT: f64 = 50.0;

fn blended(
    b: &Brep,
    xs: &[f64],
    (round, size): (bool, f64),
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let edges: Vec<EdgeId> = xs.iter().map(|x| edge_at(b, [*x, 0.0, 20.0])).collect();
    let ask = if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    };
    asked(b, &[ask], proofs)
}

fn asked(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    scx_blend::blend_with(
        b,
        asks,
        &BlendOptions::default(),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// The groove's cylinder from in front of the block to y = `to`, its seam `seam` round from x.
fn groove(seam: f64, to: f64) -> Brep {
    let f = frame(
        [30.0, -1.0, 20.0],
        [0.0, 1.0, 0.0],
        [fmath::cos(seam), 0.0, -fmath::sin(seam)],
    );
    with_cx(|cx| {
        scx_make::cylinder(&f, mm(1.0), mm(to + 1.0), cx)
            .unwrap()
            .body
    })
}

/// A post 1 wide and 1 deep from `y` behind the edge, up to `top`.
fn post(y: f64, top: f64) -> Brep {
    block([29.5, y, 18.0], [1.0, 1.0, top - 18.0])
}

/// `b` with every face on a spline.
fn twin(b: &Brep) -> Brep {
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    scx_bodyq::nurbs_twin_of(b, &all).unwrap().body
}

/// Whether the refusal names a picked edge and a face whose corners all lie on the `post`.
fn names(refused: &InsertError, b: &Brep, xs: &[f64], y: f64, top: f64) -> bool {
    let InsertError::CutsStanding { edge, face, .. } = *refused else {
        return false;
    };
    let near = |v: f64, lo: f64, hi: f64| (lo - 1e-6..=hi + 1e-6).contains(&v);
    let corners = b.face(face).unwrap().loops().flat_map(scx_brep::Loop::uses);
    refused.kind() == ErrorKind::Refused
        && xs.iter().any(|x| edge_at(b, [*x, 0.0, 20.0]) == edge)
        && corners
            .flat_map(|u| u.edge().ends())
            .map(|v| b.vertex(v).unwrap().point())
            .all(|p| near(p.x, 29.5, 30.5) && near(p.y, y, y + 1.0) && near(p.z, 18.0, top))
}

/// `post` stands whole in `out`, as far as it stood in the groove.
fn stands_whole(case: &str, post: &Brep, out: &Brep) {
    let in_groove = common(post, &groove(0.0, 40.0));
    let left = vol(&common(&in_groove, out));
    let was = vol(&in_groove);
    assert!(
        (left - was).abs() < 1e-7,
        "{case}: {left} of the post's {was}"
    );
}

/// The issue's own table, in both proof modes and both pick orders: 187.5 for the whole edge less the
/// groove's `5 pi / 4 - 2 / 3` is 184.239676. A post 1 behind the edge is named; before, the chamfer took
/// 185.091260 and cut it. One 2.6 behind, or 2.5, where the chamfer ends, changes nothing.
#[test]
fn a_chamfer_over_a_groove_does_not_cut_the_post_in_it() {
    let bare = cut(&plain(), &groove(0.0, 40.0));
    let truth = 187.5 - (1.25 * PI - 2.0 / 3.0);
    for proofs in MODES {
        for xs in [[LEFT, RIGHT], [RIGHT, LEFT]] {
            for y in [1.0, 2.5, 2.6] {
                let case = format!("{proofs:?} {xs:?} post at {y}");
                let post = post(y, 20.0);
                let b = union(&bare, &post);
                match blended(&b, &xs, (false, 2.5), proofs) {
                    Err(e) => assert!(y < 2.5 && names(&e, &b, &xs, y, 20.0), "{case}: {e:?}"),
                    Ok(done) => {
                        assert!(y >= 2.5, "{case}: built");
                        sound(&case, &done.done.body);
                        let took = vol(&b) - vol(&done.done.body);
                        assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
                        stands_whole(&case, &post, &done.done.body);
                    }
                }
            }
        }
    }
}

/// Over sizes, places and heights: a blend of both pieces that is built takes what it takes without the
/// post, which stands whole, and one is refused only where the undivided block's own blend takes some of
/// the post's room in the groove. (At some small sizes the post is left whole there, and it is built.)
#[test]
fn it_is_refused_only_where_the_post_is_in_reach() {
    let whole = plain();
    let tool = groove(0.0, 40.0);
    let bare = cut(&whole, &tool);
    let mut wrong = Vec::new();
    let (mut built, mut refused) = (0, 0);
    for round in [false, true] {
        for size in [1.2, 2.0, 2.5, 4.0] {
            let blend = (round, size);
            let done = blended(&whole, &[LEFT], blend, Proofs::Prove)
                .unwrap()
                .done
                .body;
            let removed = cut(&whole, &done);
            let truth = vol(&bare) - vol(&cut(&done, &tool));
            for y in [0.2, 0.6, 1.0, 1.7, 2.5, 4.0] {
                for top in [19.3, 19.7, 20.0] {
                    let case = format!("round {round} {size}, post at {y} up to {top}");
                    let post = post(y, top);
                    let cuts = vol(&common(&common(&post, &tool), &removed)) > 1e-9;
                    let b = union(&bare, &post);
                    match blended(&b, &[LEFT, RIGHT], blend, Proofs::Prove) {
                        Err(e) if cuts && names(&e, &b, &[LEFT, RIGHT], y, top) => refused += 1,
                        // the blend's end crosses the post's foot
                        Err(InsertError::EndFaceCrossed { .. }) if cuts => refused += 1,
                        Err(e) => wrong.push(format!("{case}, cuts {cuts}: {e:?}")),
                        Ok(d) => {
                            built += 1;
                            let took = vol(&b) - vol(&d.done.body);
                            if (took - truth).abs() > 1e-6 {
                                wrong
                                    .push(format!("{case}, cuts {cuts}: took {took}, not {truth}"));
                            }
                        }
                    }
                }
            }
        }
    }
    println!("built {built}, refused {refused}");
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    assert!(built > 0 && refused > 0, "{built} built, {refused} refused");
}

/// The same wherever the seam of the groove's wall lies, on spline copies of groove and post, and
/// beside a groove that ends within the block.
#[test]
fn a_seam_a_spline_copy_or_a_blind_groove_changes_nothing() {
    for (seam, to) in [
        (0.0, 40.0),
        (0.6131, 40.0),
        (1.226, 40.0),
        (FRAC_PI_2, 40.0),
        (PI, 40.0),
        (0.0, 9.0),
    ] {
        let bare = cut(&plain(), &groove(seam, to));
        for (round, size, y, cuts) in [
            (false, 2.5, 1.0, true),
            (false, 2.5, 2.5, false),
            (true, 4.0, 0.6, true),
            (true, 4.0, 4.0, false),
        ] {
            let drawn = union(&bare, &post(y, 20.0));
            let expected = blended(&bare, &[LEFT, RIGHT], (round, size), Proofs::Prove).unwrap();
            let truth = vol(&bare) - vol(&expected.done.body);
            for (what, b) in [("drawn", &drawn), ("spline", &twin(&drawn))] {
                let case =
                    format!("{what}, seam {seam}, to {to}, round {round} {size}, post at {y}");
                match blended(b, &[LEFT, RIGHT], (round, size), Proofs::Prove) {
                    Err(e) => {
                        assert!(
                            cuts && names(&e, b, &[LEFT, RIGHT], y, 20.0),
                            "{case}: {e:?}"
                        );
                    }
                    Ok(done) => {
                        assert!(!cuts, "{case}: built");
                        sound(&case, &done.done.body);
                        let took = vol(b) - vol(&done.done.body);
                        assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
                    }
                }
            }
        }
    }
}

/// One picked piece stops at its end where the post is within reach, and a post flush with the
/// front is a piece of the edge nobody picked, at which both stop (Brett D133): 29 long each, the
/// post whole.
#[test]
fn a_blend_that_stops_at_its_pick_leaves_the_post_whole() {
    let bare = cut(&plain(), &groove(0.0, 40.0));
    for (xs, y) in [
        (&[LEFT][..], 1.0),
        (&[RIGHT], 1.0),
        (&[LEFT], 0.0),
        (&[LEFT, RIGHT], 0.0),
    ] {
        for proofs in MODES {
            let case = format!("{proofs:?} {xs:?} post at {y}");
            let post = post(y, 20.0);
            let b = union(&bare, &post);
            let done =
                blended(&b, xs, (false, 2.5), proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.done.body);
            let took = vol(&b) - vol(&done.done.body);
            let truth = 90.625 * f64::from(u32::try_from(xs.len()).unwrap());
            assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
            stands_whole(&case, &post, &done.done.body);
        }
    }
}

/// A chamfer asked on the post itself is not laid to the pair, in either order of the asks (review of
/// PF13296): the pair alone takes 184.239676, the chamfer of 0.15 on the post's edge 7 behind
/// `0.15^2 / 2`. One 2 deep and 1 behind the edge, whose front the pair cuts, is still refused: by the look with a
/// chamfer on the block's back edge, and before that by the blend (`Consumed`) with one on the post's own back.
#[test]
fn a_chamfer_asked_on_the_post_is_not_laid_to_the_pair() {
    let bare = cut(&plain(), &groove(0.0, 40.0));
    let truth = 187.5 - (1.25 * PI - 2.0 / 3.0) + 0.5 * 0.15 * 0.15;
    for proofs in MODES {
        for (y, deep, other) in [
            (7.0, 1.0, [30.0, 7.0, 20.0]),
            (7.0, 1.0, [30.0, 8.0, 20.0]),
            (1.0, 2.0, [10.0, 30.0, 20.0]),
            (1.0, 2.0, [30.0, 3.0, 20.0]),
        ] {
            let b = union(&bare, &block([29.5, y, 18.0], [1.0, deep, 2.0]));
            for twinned in [false, true] {
                let b = if twinned { twin(&b) } else { b.clone() };
                let pair = [LEFT, RIGHT].map(|x| edge_at(&b, [x, 0.0, 20.0]));
                let pair = chamfer_ask(pair.to_vec(), 2.5);
                let on_post = chamfer_ask(vec![edge_at(&b, other)], 0.15);
                for asks in [[pair.clone(), on_post.clone()], [on_post, pair]] {
                    let first = asks[0].edges.len();
                    let case = format!("{proofs:?} post {y}, {other:?} twin {twinned} {first}");
                    match asked(&b, &asks, proofs) {
                        Err(InsertError::Consumed { .. }) => {
                            assert!(y < 2.5 && other[1] == 3.0, "{case}");
                        }
                        Err(e) => {
                            let InsertError::CutsStanding { face, .. } = e else {
                                panic!("{case}: {e:?}");
                            };
                            let corners =
                                b.face(face).unwrap().loops().flat_map(scx_brep::Loop::uses);
                            let on_post = corners
                                .flat_map(|u| u.edge().ends())
                                .map(|v| b.vertex(v).unwrap().point())
                                .all(|p| (p.x - 30.0).abs() < 0.5 + 1e-6 && p.y > y - 1e-6);
                            assert!(y < 2.5 && on_post, "{case}: {face}");
                        }
                        Ok(done) => {
                            assert!(y > 2.5, "{case}: built");
                            sound(&case, &done.done.body);
                            let took = vol(&b) - vol(&done.done.body);
                            assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
                        }
                    }
                }
            }
        }
    }
}

/// A web across the groove, its top flush with the block's, is no floor: where the blend goes through
/// it, it is refused, and names the web. A web thicker than the blend goes in is taken as a groove's end
/// is: `187.5 - pi / 2`, the groove's half round 1 long in front of it.
#[test]
fn a_web_across_the_groove_is_no_floor() {
    let bare = cut(&plain(), &groove(0.0, 40.0));
    let ends_there = 187.5 - FRAC_PI_2;
    for proofs in MODES {
        for (round, thick) in [
            (false, 0.4),
            (false, 1.0),
            (true, 0.4),
            (true, 1.0),
            (false, 3.0),
        ] {
            let web = block([28.0, 1.0, 18.0], [4.0, thick, 2.0]);
            let drawn = union(&bare, &web);
            for (what, b) in [("drawn", drawn.clone()), ("spline", twin(&drawn))] {
                for xs in [[LEFT, RIGHT], [RIGHT, LEFT]] {
                    let case = format!("{proofs:?} {what} round {round} web {thick} {xs:?}");
                    match blended(&b, &xs, (round, 2.5), proofs) {
                        Err(InsertError::CutsStanding { face, .. }) if thick < 1.5 => {
                            let corners =
                                b.face(face).unwrap().loops().flat_map(scx_brep::Loop::uses);
                            let ys = corners
                                .flat_map(|u| u.edge().ends())
                                .map(|v| b.vertex(v).unwrap().point().y);
                            for y in ys {
                                let on = (1.0 - 1e-6..=1.0 + thick + 1e-6).contains(&y);
                                assert!(on, "{case}: {face} reaches {y}");
                            }
                        }
                        Err(e) => panic!("{case}: {e:?}"),
                        Ok(done) => {
                            assert!(thick > 1.5, "{case}: built");
                            sound(&case, &done.done.body);
                            let took = vol(&b) - vol(&done.done.body);
                            assert!((took - ends_there).abs() < 1e-5, "{case}: {took}");
                        }
                    }
                }
            }
        }
    }
}

/// The floor of a blind groove goes with the blend, `187.5 - pi / 2` over a groove 1 long, also where a
/// second one comes in from the back; a post in one piece with a floor farther in does not.
#[test]
fn a_blind_grooves_floor_goes_and_the_post_on_it_does_not() {
    let truth = 187.5 - FRAC_PI_2;
    let one = cut(&plain(), &groove(0.0, 1.0));
    let from_back = common(
        &groove(0.0, 40.0),
        &block([0.0, 29.0, 0.0], [60.0, 9.0, 30.0]),
    );
    let both = cut(&one, &from_back);
    let on_floor = union(&cut(&plain(), &groove(0.0, 2.0)), &post(1.0, 20.0));
    for proofs in MODES {
        for (what, b) in [("one", &one), ("both", &both), ("post", &on_floor)] {
            for (how, b) in [("drawn", b.clone()), ("spline", twin(b))] {
                let case = format!("{proofs:?} {what} {how}");
                match blended(&b, &[LEFT, RIGHT], (false, 2.5), proofs) {
                    Err(e) => {
                        let named = names(&e, &b, &[LEFT, RIGHT], 1.0, 20.0);
                        assert!(what == "post" && named, "{case}: {e:?}");
                    }
                    Ok(done) => {
                        assert!(what != "post", "{case}: built");
                        sound(&case, &done.done.body);
                        let took = vol(&b) - vol(&done.done.body);
                        assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
                    }
                }
            }
        }
    }
}

/// A blend whose end on the groove's wall crosses the foot of what stands there, and takes none of it, is
/// refused, and names the wall (PF13413): a web 0.3 lower than the block's top, 1 behind the edge, under a
/// round of 2.5, and posts at whose foot the round or the chamfer's plane ends. Each came back without a
/// word and failed the full check.
#[test]
fn a_blend_that_ends_across_a_foot_is_refused() {
    let bare = cut(&plain(), &groove(0.0, 40.0));
    let web = block([28.0, 1.0, 18.0], [4.0, 1.0, 1.7]);
    for (what, stands, blend) in [
        ("web", web, (true, 2.5)),
        ("post under a round", post(0.6, 20.0), (true, 2.5)),
        ("post at a chamfer", post(1.0, 20.0), (false, 2.0)),
        ("low post at a chamfer", post(0.2, 19.3), (false, 1.2)),
    ] {
        let drawn = union(&bare, &stands);
        for (how, b) in [("drawn", drawn.clone()), ("spline", twin(&drawn))] {
            for proofs in MODES {
                for xs in [[LEFT, RIGHT], [RIGHT, LEFT]] {
                    let e = blended(&b, &xs, blend, proofs).err();
                    let named = matches!(e, Some(InsertError::EndFaceCrossed { .. }));
                    assert!(named, "{what} {how} {proofs:?} {xs:?}: {e:?}");
                }
            }
        }
    }
}

/// The part with a second groove, of radius `r`, across its back edge, where the top is at `height`: the front
/// one is 10 long, and what `stands` is in place before the top is lowered.
fn two_grooves(stands: &[Brep], r: f64, height: f64) -> Brep {
    let mut b = cut(&plain(), &groove(0.0, 10.0));
    for s in stands {
        b = union(&b, s);
    }
    if height < 20.0 {
        b = cut(&b, &block([-1.0, 15.0, height], [62.0, 16.0, 3.0]));
    }
    let f = frame([30.0, 20.0, height], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let tube = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(11.0), cx).unwrap().body);
    cut(&b, &tube)
}

/// The chamfer of `d` on both pieces of the edge at `y`, `z`.
fn pair_at(b: &Brep, y: f64, z: f64, d: f64) -> BlendAsk {
    chamfer_ask([LEFT, RIGHT].map(|x| edge_at(b, [x, y, z])).to_vec(), d)
}

/// What a chamfer of `d` along 60 takes beside a groove of radius `r` across it.
fn beside_groove(d: f64, r: f64) -> f64 {
    30.0 * d * d - 0.5 * PI * r * r * d + 2.0 / 3.0 * r * r * r
}

/// Two such pairs in one call, 26 apart: neither's cut is laid to the other (review of PF13296). Each takes what
/// it takes alone, in either order, also where the top is lower at the second, whose faces are then none of
/// the first's, and beside a chamfer asked on a post out of reach.
#[test]
fn two_pairs_are_not_laid_to_each_other() {
    for r in [0.4, 0.65, 1.0] {
        for height in [20.0, 19.7, 19.5] {
            for with_post in [false, true] {
                let stands = if with_post {
                    vec![post(7.0, 20.0)]
                } else {
                    Vec::new()
                };
                let b = two_grooves(&stands, r, height);
                let mut asks = vec![pair_at(&b, 0.0, 20.0, 2.5), pair_at(&b, 30.0, height, 1.5)];
                let mut truth = beside_groove(2.5, 1.0) + beside_groove(1.5, r);
                if with_post {
                    asks.push(chamfer_ask(vec![edge_at(&b, [30.0, 7.0, 20.0])], 0.15));
                    truth += 0.5 * 0.15 * 0.15;
                }
                for proofs in MODES {
                    for turned in [false, true] {
                        let case = format!("{proofs:?} {r} at {height} post {with_post} {turned}");
                        let done =
                            asked(&b, &asks, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                        sound(&case, &done.done.body);
                        let took = vol(&b) - vol(&done.done.body);
                        assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
                        asks.reverse();
                    }
                }
            }
        }
    }
}

/// Beside a second pair that is right, a pair that cuts a web is refused still, and it and the web are named: the
/// front one, the back one, and where both do.
#[test]
fn a_web_is_named_at_the_pair_that_cuts_it() {
    let web = |y: f64, z: f64| block([28.0, y, z - 2.0], [4.0, 0.4, 2.0]);
    for height in [20.0, 19.7] {
        for (at_front, at_back) in [(true, false), (false, true), (true, true)] {
            let mut b = two_grooves(&[], 1.0, height);
            if at_front {
                b = union(&b, &web(1.0, 20.0));
            }
            if at_back {
                b = union(&b, &web(28.8, height));
            }
            let mut asks = [pair_at(&b, 0.0, 20.0, 2.5), pair_at(&b, 30.0, height, 1.5)];
            for proofs in MODES {
                for turned in [false, true] {
                    let case = format!("{proofs:?} {height} {at_front} {at_back} {turned}");
                    let e = asked(&b, &asks, proofs).err();
                    let Some(InsertError::CutsStanding { edge, face, .. }) = e else {
                        panic!("{case}: {e:?}");
                    };
                    let front = [LEFT, RIGHT]
                        .iter()
                        .any(|x| edge_at(&b, [*x, 0.0, 20.0]) == edge);
                    assert!(if front { at_front } else { at_back }, "{case}: {edge}");
                    let y = if front { 1.0 } else { 28.8 };
                    let corners = b.face(face).unwrap().loops().flat_map(scx_brep::Loop::uses);
                    for v in corners.flat_map(|u| u.edge().ends()) {
                        let at = b.vertex(v).unwrap().point().y;
                        assert!(
                            (y - 1e-6..=y + 0.4 + 1e-6).contains(&at),
                            "{case}: {face} at {at}"
                        );
                    }
                    asks.reverse();
                }
            }
        }
    }
}

/// Two pairs, front and back of a block 4 thick, whose chamfers of 3 or more use up the top between them and with it
/// a low post in the groove (one route cuts both at once): neither is excused by the other, and the post is
/// named. Chamfers that meet at its height or under it are refused, those that end short of it are built.
#[test]
fn two_pairs_that_take_one_post_do_not_excuse_each_other() {
    let bare = cut(&block([0.0; 3], [60.0, 4.0, 20.0]), &groove(0.0, 40.0));
    let post = block([29.9, 1.95, 18.5], [0.2, 0.1, 0.8]);
    let drawn = union(&bare, &post);
    for (what, b) in [("drawn", drawn.clone()), ("spline", twin(&drawn))] {
        for proofs in MODES {
            for d in [1.5, 3.0, 3.5] {
                let mut asks = [pair_at(&b, 0.0, 20.0, d), pair_at(&b, 4.0, 20.0, d)];
                for turned in [false, true] {
                    let case = format!("{what} {proofs:?} {d} {turned}");
                    match asked(&b, &asks, proofs) {
                        Err(InsertError::CutsStanding { face, .. }) if d > 2.0 => {
                            let corners =
                                b.face(face).unwrap().loops().flat_map(scx_brep::Loop::uses);
                            for v in corners.flat_map(|u| u.edge().ends()) {
                                let p = b.vertex(v).unwrap().point();
                                let on = (p.x - 30.0).abs() < 0.1 + 1e-6;
                                assert!(on && (p.y - 2.0).abs() < 0.05 + 1e-6, "{case}: {p:?}");
                            }
                        }
                        Err(e) => panic!("{case}: {e:?}"),
                        Ok(done) => {
                            assert!(d < 2.0, "{case}: built");
                            sound(&case, &done.done.body);
                            stands_whole(&case, &post, &done.done.body);
                            let took = vol(&b) - vol(&done.done.body);
                            let truth = 2.0 * beside_groove(d, 1.0);
                            assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
                        }
                    }
                    asks.reverse();
                }
            }
        }
    }
}
