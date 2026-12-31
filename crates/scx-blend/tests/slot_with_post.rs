// Written for solidcorex. Apache-2.0.
//! Two picked pieces of one edge parted by a slot in which a post stands (#3597): out of the blend's
//! reach the post changes nothing of what the blend takes, and within it the post is kept whole.
//!
//! The block is 60 by 30 by 20, the slot 2 wide and 1 deep across its front top edge. A chamfer of
//! 2.5 takes `60 * 2.5^2 / 2 = 187.5` of the whole edge. Of that the slot has taken `2.5 - t` a mm of
//! depth `t`, 2 wide and to 1 deep: `2 * (2.5 - 0.5) = 4`. So it takes 183.5. One that ends on the
//! slot's walls takes `58 * 3.125 = 181.25`: the wedge under the slot's floor, `2 * 1.5^2 / 2 = 2.25`,
//! is left. At `h` over the floor the chamfer reaches `1.5 + h` behind the edge.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, Face, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};

use crate::between_faces::moved;
use crate::curved_setback::refined_twin;
use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{
    block, cut, cylinder, edges_at, extrude_in, extrude_xy, frame, mm, polygon, sound, union, vol,
    with_cx,
};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LEFT: [f64; 3] = [14.7, 0.0, 20.0];
const RIGHT: [f64; 3] = [45.3, 0.0, 20.0];
const SIZE: f64 = 2.5;
/// What the chamfer takes across the slot, and what it takes where it ends on the slot's walls.
const ACROSS: f64 = 183.5;
const ON_WALLS: f64 = 181.25;

/// The block with the slot, open at both ends.
fn slotted() -> Brep {
    let slot = block([29.0, -1.0, 19.0], [2.0, 40.0, 5.0]);
    cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &slot)
}

/// A post 1 square in the middle of the slot, from `from` behind the edge, `high` over the floor. It
/// goes on 1 down into the block, so that it is one with it.
fn square(from: f64, high: f64) -> Brep {
    block([29.5, from, 18.0], [1.0, 1.0, 1.0 + high])
}

/// A round one 1 across.
fn round_post(from: f64, high: f64) -> Brep {
    let base = [30.0, from + 0.5, 18.0];
    cylinder(base, [0.0, 0.0, 1.0], 0.5, 1.0 + high)
}

/// One 1 wide that stands against the slot's left wall.
fn by_the_wall(from: f64, high: f64) -> Brep {
    block([28.5, from, 18.0], [1.5, 1.0, 1.0 + high])
}

fn asked(b: &Brep, at: &[[f64; 3]], round: bool) -> BlendAsk {
    let edges = edges_at(b, at);
    if round {
        round_ask(edges, SIZE)
    } else {
        chamfer_ask(edges, SIZE)
    }
}

fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Blended, InsertError> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(b, asks, &BlendOptions::default(), &mut cx)
}

/// The blend of `asks` takes `truth` of `b`, sound, in both modes.
fn takes(case: &str, b: &Brep, asks: &[BlendAsk], truth: f64) {
    for proofs in MODES {
        let done = blended(b, asks, proofs).unwrap_or_else(|e| panic!("{case} {proofs:?}: {e:?}"));
        sound(&format!("{case} {proofs:?}"), &done.done.body);
        let v = vol(b) - vol(&done.done.body);
        assert!(
            (v - truth).abs() < 1e-6,
            "{case} {proofs:?}: {v} vs {truth}"
        );
    }
}

/// The chamfer of both pieces goes on across the slot as it does without the post.
fn passes(case: &str, b: &Brep) {
    takes(case, b, &[asked(b, &[LEFT, RIGHT], false)], ACROSS);
}

/// What a blend that ends on the slot's walls takes: 58 of the 60 long edge.
fn on_walls(round: bool) -> f64 {
    let quarter = core::f64::consts::FRAC_PI_4;
    58.0 * SIZE * SIZE * if round { 1.0 - quarter } else { 0.5 }
}

/// What stands in the slot is in the blend's way: each piece ends on its wall, and the post is whole.
fn stays(case: &str, b: &Brep, round: bool) {
    takes(case, b, &[asked(b, &[LEFT, RIGHT], round)], on_walls(round));
}

/// The same, but where the post stands against a wall or across the slot the blend may have no end there
/// and be refused, which is no defect.
fn stays_or_is_refused(case: &str, b: &Brep) {
    for proofs in MODES {
        match blended(b, &[asked(b, &[LEFT, RIGHT], false)], proofs) {
            Ok(d) => {
                sound(case, &d.done.body);
                let v = vol(b) - vol(&d.done.body);
                assert!((v - ON_WALLS).abs() < 1e-6, "{case} {proofs:?}: {v}");
            }
            Err(e) => assert!(e.kind() != ErrorKind::Defect, "{case} {proofs:?}: {e:?}"),
        }
    }
}

/// Without a post, for comparison: across the slot, and to its walls where each piece is picked alone.
#[test]
fn the_slot_alone_is_crossed() {
    let b = slotted();
    passes("no post", &b);
    for at in [LEFT, RIGHT] {
        let ask = asked(&b, &[at], false);
        takes("one piece", &b, &[ask], 0.5 * ON_WALLS);
    }
}

/// The post of the issue, from 4 behind the edge, as high as the block.
#[test]
fn a_post_out_of_reach_changes_nothing() {
    passes("4 behind", &union(&slotted(), &square(4.0, 1.0)));
}

/// The chamfer reaches 2.5 behind the edge at the top: a post just past that is out of reach.
#[test]
fn a_post_just_out_of_reach_changes_nothing() {
    for from in [3.0, 2.6, 2.501] {
        passes(
            &format!("{from} behind"),
            &union(&slotted(), &square(from, 1.0)),
        );
    }
}

/// A low post is out of reach nearer the edge: 0.4 high from 1.9 on, 0.2 high from 1.7 on.
#[test]
fn a_low_post_is_out_of_reach_nearer_the_edge() {
    for (from, high) in [(4.0, 0.4), (2.0, 0.4), (1.91, 0.4), (1.71, 0.2)] {
        let b = union(&slotted(), &square(from, high));
        passes(&format!("{from} behind, {high} high"), &b);
    }
}

/// So is one that stands out over the block's top.
#[test]
fn a_post_over_the_top_out_of_reach_changes_nothing() {
    for from in [4.0, 2.6] {
        let b = union(&slotted(), &square(from, 3.0));
        passes(&format!("{from} behind, 3 high"), &b);
    }
}

#[test]
fn a_round_post_out_of_reach_changes_nothing() {
    for (from, high) in [(4.0, 1.0), (2.6, 1.0), (2.0, 0.4), (2.6, 3.0)] {
        let b = union(&slotted(), &round_post(from, high));
        passes(&format!("round, {from} behind, {high} high"), &b);
    }
}

/// A post that stands against a wall of the slot takes part of the floor's edge there.
#[test]
fn a_post_against_the_wall_out_of_reach_changes_nothing() {
    for (from, high) in [(4.0, 1.0), (2.6, 1.0), (2.0, 0.4), (4.0, 3.0), (2.6, 3.0)] {
        let b = union(&slotted(), &by_the_wall(from, high));
        passes(&format!("by the wall, {from} behind, {high} high"), &b);
    }
}

#[test]
fn two_posts_out_of_reach_change_nothing() {
    let one = union(&slotted(), &square(2.6, 1.0));
    passes("two square ones", &union(&one, &square(6.0, 0.5)));
    passes(
        "a square and a round one",
        &union(&one, &round_post(8.0, 1.0)),
    );
}

/// One of the two is within reach.
#[test]
fn a_post_in_reach_before_one_out_of_reach_is_kept_whole() {
    let one = union(&slotted(), &square(1.0, 1.0));
    stays("two", &union(&one, &square(4.0, 1.0)), false);
}

/// Within reach all the way up, only higher up, and by a hair; as high as the block at most.
#[test]
fn a_post_in_reach_is_kept_whole() {
    for (from, high) in [
        (0.5, 1.0),
        (1.0, 1.0),
        (2.0, 1.0),
        (2.499, 1.0),
        (1.0, 0.4),
        (1.8, 0.4),
        (1.2, 0.2),
    ] {
        let case = format!("{from} behind, {high} high");
        stays(&case, &union(&slotted(), &square(from, high)), false);
        let case = format!("round, {case}");
        stays(&case, &union(&slotted(), &round_post(from, high)), false);
        let case = format!("by the wall, {case}");
        stays_or_is_refused(&case, &union(&slotted(), &by_the_wall(from, high)));
    }
}

/// Level with the edge's front, a low post is within reach: it is no floor, as it ends behind.
#[test]
fn a_low_post_at_the_front_is_kept_whole() {
    stays("at the front", &union(&slotted(), &square(0.0, 0.4)), false);
    let by_wall = union(&slotted(), &by_the_wall(0.0, 0.4));
    stays_or_is_refused("at the front, by the wall", &by_wall);
}

/// So is a post that stands out over the block's top.
#[test]
fn a_post_over_the_top_in_reach_is_kept_whole() {
    for from in [0.5, 1.0, 2.0] {
        for post in [square(from, 3.0), round_post(from, 3.0)] {
            let case = format!("{from} behind, 3 high");
            stays(&case, &union(&slotted(), &post), false);
        }
    }
}

/// A sill across the whole slot stands in it as a post does. The chamfer passes over one 0.4 high
/// from 1.9 behind the edge on.
#[test]
fn a_sill_across_the_slot_is_a_post_too() {
    let sill = |from: f64| block([28.5, from, 18.0], [3.0, 1.0, 1.4]);
    passes("a sill 2 behind", &union(&slotted(), &sill(2.0)));
    stays_or_is_refused("a sill 1 behind", &union(&slotted(), &sill(1.0)));
}

/// Posts of other shapes: a cone standing on its wide end and on its narrow one, half a ball, and the
/// square and the round post with every face held as a spline.
#[test]
fn posts_of_every_shape_are_read_by_where_they_stand() {
    let up = |y: f64, z: f64| frame([30.0, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    // 0.6 at z 18.5 and 0.3 at z 20, or the other way round
    let cone = |y: f64, radii: [f64; 2]| {
        with_cx(|cx| {
            let made = scx_make::cone(&up(y, 18.5), radii.map(mm), mm(1.5), cx);
            made.unwrap().body
        })
    };
    let ball = |y: f64| {
        with_cx(|cx| {
            let made = scx_make::sphere(&up(y, 19.0), mm(0.5), cx);
            made.unwrap().body
        })
    };
    for (case, post) in [
        ("a cone", cone(3.2, [0.6, 0.3])),
        ("a cone on its tip", cone(3.2, [0.3, 0.6])),
        ("a ball at 2.6", ball(3.1)),
        ("a ball at 2", ball(2.5)),
    ] {
        passes(case, &union(&slotted(), &post));
    }
    for (case, post) in [
        ("a cone", cone(1.6, [0.6, 0.3])),
        ("a cone on its tip", cone(1.6, [0.3, 0.6])),
        ("a ball", ball(1.5)),
    ] {
        stays(case, &union(&slotted(), &post), false);
    }
    for (from, high) in [(4.0, 1.0), (2.6, 1.0), (2.0, 0.4)] {
        for post in [square(from, high), round_post(from, high)] {
            let nets = refined_twin(&union(&slotted(), &post), false);
            passes(&format!("splines, {from} behind, {high} high"), &nets);
        }
    }
}

/// What else the part has changes nothing: a hole in a far corner, a round along an edge the chamfer
/// doesn't come near.
#[test]
fn what_is_elsewhere_on_the_part_changes_nothing() {
    let hole = cylinder([50.0, 24.0, -1.0], [0.0, 0.0, 1.0], 2.0, 30.0);
    let plain = slotted();
    let ask = round_ask(edges_at(&plain, &[[30.0, 30.0, 0.0]]), 1.0);
    let rounded = blended(&plain, &[ask], Proofs::Prove).unwrap().done.body;
    for (case, b) in [("a hole", cut(&plain, &hole)), ("a round", rounded)] {
        for (from, high) in [(4.0, 1.0), (2.6, 1.0), (2.0, 0.4)] {
            passes(
                &format!("{case}, {from} behind, {high} high"),
                &union(&b, &square(from, high)),
            );
        }
        stays(case, &union(&b, &square(1.0, 1.0)), false);
    }
}

/// A slot that runs across at a slant is as wide along the edge, so it takes the same.
#[test]
fn a_slot_at_a_slant_is_the_same() {
    let outline = polygon(&[[28.0, -1.0], [30.0, -1.0], [40.0, 31.0], [38.0, 31.0]]);
    let slot = extrude_xy(outline, Vec::new(), 19.0, 25.0);
    let slanted = cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &slot);
    // the slot's middle line lies at `x = 29.3125 + y / 3.2`
    let post = |from: f64, high: f64| {
        let x = 29.0 + from / 3.2;
        block([x, from, 18.0], [0.6, 0.8, 1.0 + high])
    };
    for (from, high) in [(4.0, 1.0), (2.6, 1.0), (2.0, 0.4)] {
        let case = format!("slanted, {from} behind, {high} high");
        passes(&case, &union(&slanted, &post(from, high)));
    }
    stays_or_is_refused("slanted", &union(&slanted, &post(1.0, 1.0)));
}

/// A slot 10 wide at 45 degrees, leaning to either side: the wall across the slot begins 7 farther along
/// it, past where a post turned with the slot begins.
#[test]
fn a_wide_slot_at_a_slant_is_crossed_past_a_post() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let whole = block([0.0; 3], [60.0, 30.0, 20.0]);
    for side in [1.0, -1.0] {
        // `along` the slot from the left or the right end of its mouth, and `off` that wall
        let at = |along: f64, off: f64| {
            let [x, y] = [(along + off) * half, (along - off) * half];
            [30.0 + side * (x - 5.0), y]
        };
        let prism = |mut points: Vec<[f64; 2]>, z0: f64, z1: f64| {
            if side < 0.0 {
                points.reverse();
            }
            extrude_xy(polygon(&points), Vec::new(), z0, z1)
        };
        let slot = vec![[-1.0, -1.0], [9.0, -1.0], [41.0, 31.0], [31.0, 31.0]];
        let slot = slot.into_iter().map(|[x, y]| [30.0 + side * (x - 5.0), y]);
        let slotted = cut(&whole, &prism(slot.collect(), 19.0, 25.0));
        let picks = [[2.0, 0.0, 20.0], [58.0, 0.0, 20.0]];
        let post = |along: f64, high: f64| {
            let [a, b] = [along, along + 1.0];
            let outline = vec![at(a, 0.5), at(a, 1.5), at(b, 1.5), at(b, 0.5)];
            prism(outline, 18.0, 19.0 + high)
        };
        // 10 wide along the edge at every depth
        let truth = 187.5 - 10.0 * (2.5 - 0.5);
        for along in [5.5, 8.0] {
            let b = union(&slotted, &post(along, 1.0));
            let case = format!("slanted {side}, {along} along");
            takes(&case, &b, &[asked(&b, &picks, false)], truth);
        }
        let b = union(&slotted, &post(3.0, 1.0));
        // within reach the post is whole where the blend has an end on the walls
        let near = blended(&b, &[asked(&b, &picks, false)], Proofs::Prove);
        let whole = |d: Blended| {
            let lost = cut(&post(3.0, 1.0), &d.done.body);
            lost.faces().len() == 0
        };
        assert!(
            near.map_or_else(|e| e.kind() != ErrorKind::Defect, whole),
            "slanted {side}"
        );
    }
}

/// A floor in two steps, 1 and 0.7 deep, with a post on the lower one. Of 187.5 the slot has taken
/// `2.5 - 0.5 = 2` a mm of the first and `1.75 - 0.245 = 1.505` of the second.
#[test]
fn a_stepped_floor_is_crossed_past_a_post() {
    let step = block([30.0, 0.0, 18.0], [1.0, 30.0, 1.3]);
    let stepped = union(&slotted(), &step);
    let post = |from: f64, high: f64| block([29.3, from, 18.0], [0.4, 1.0, 1.0 + high]);
    let truth = 187.5 - 2.0 - 1.505;
    for (from, high) in [(4.0, 1.0), (2.6, 1.0), (2.0, 0.4)] {
        let b = union(&stepped, &post(from, high));
        let case = format!("stepped, {from} behind, {high} high");
        takes(&case, &b, &[asked(&b, &[LEFT, RIGHT], false)], truth);
    }
    for from in [0.0, 1.0] {
        stays("stepped", &union(&stepped, &post(from, 0.4)), false);
    }
}

/// A slot 4 deep at the front whose floor climbs to 1 deep, at 1.6 behind the edge or for a round at 1.2,
/// past where the blend reaches that low (1.5, and the round 0.5): nothing of the floor is in reach, and
/// each piece ends on its wall.
#[test]
fn a_ramp_up_to_the_floor_out_of_reach_is_left_alone() {
    let side = frame([29.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for (from, round) in [(1.6, false), (1.6, true), (1.2, true)] {
        let floor = [[-1.0, 16.0], [0.0, 16.0], [from, 19.0], [31.0, 19.0]];
        let outline = [&floor[..], &[[31.0, 25.0], [-1.0, 25.0]]].concat();
        let tool = extrude_in(&side, polygon(&outline), Vec::new(), 0.0, 2.0);
        let b = cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &tool);
        stays(&format!("a ramp to {from}, {round}"), &b, round);
    }
}

/// A hole in the floor within reach is refused by name, also where a post stands in the slot.
#[test]
fn a_hole_in_the_floor_in_reach_is_refused_beside_a_post_too() {
    let hole = block([29.6, 1.0, 10.0], [0.8, 0.8, 20.0]);
    let holed = cut(&slotted(), &hole);
    for b in [holed.clone(), union(&holed, &by_the_wall(3.0, 1.0))] {
        let refused = blended(&b, &[asked(&b, &[LEFT, RIGHT], false)], Proofs::Prove);
        assert!(matches!(refused, Err(InsertError::BesideOpening { .. })));
    }
}

/// A slot that gets 3 deep farther in is 1 deep as far as the chamfer goes below its floor, 1.5 behind
/// the edge; also with a post on the shallow part.
#[test]
fn a_slot_that_gets_deeper_past_the_blend_is_crossed() {
    let deeper = |from: f64| cut(&slotted(), &block([29.0, from, 17.0], [2.0, 40.0, 5.0]));
    for from in [1.6, 2.0, 2.6, 4.0, 10.0] {
        passes(&format!("deeper from {from}"), &deeper(from));
    }
    let b = union(&deeper(5.0), &square(2.6, 1.0));
    passes("deeper from 5, a post before", &b);
    // deeper from 1 on, the chamfer would run through what the slot has taken under the fill
    for proofs in MODES {
        let b = deeper(1.0);
        let refused = blended(&b, &[asked(&b, &[LEFT, RIGHT], false)], proofs);
        assert!(
            matches!(refused, Err(InsertError::BesideOpening { .. })),
            "deeper from 1"
        );
    }
}

/// A slot across the rim of a disc of 20, 1 deep and 2 wide, open at both ends or 10 long: a post in it
/// changes nothing of what the blend of the whole rim takes.
#[test]
fn a_slot_across_a_disc_s_rim_is_crossed_past_a_post() {
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 10.0);
    let rim = |b: &Brep| -> Vec<EdgeId> {
        let on =
            |p: Point3| (p.z - 10.0).abs() < 1e-9 && (fmath::hypot(p.x, p.y) - 20.0).abs() < 1e-9;
        let round = |e: &Edge<'_>| match e.shape() {
            EdgeShape::Curve { curve, interval } => on(curve.point(interval.mid())),
            EdgeShape::Collapsed => false,
        };
        let ends = |e: &Edge<'_>| e.ends().iter().all(|v| on(b.vertex(*v).unwrap().point()));
        b.edges()
            .filter(|e| round(e) && ends(e))
            .map(Edge::id)
            .collect()
    };
    for (long, slot) in [
        ("open", block([-1.0, -30.0, 9.0], [2.0, 60.0, 9.0])),
        ("blind", block([-1.0, 10.0, 9.0], [2.0, 60.0, 9.0])),
    ] {
        let slotted = cut(&disc, &slot);
        for ask in [chamfer_ask, round_ask] {
            // the rim blended whole and the slot cut after it
            let whole = blended(&disc, &[ask(rim(&disc), SIZE)], Proofs::Prove).unwrap();
            let truth = vol(&slotted) - vol(&cut(&whole.done.body, &slot));
            for (from, high) in [(4.0, 1.0), (2.6, 1.0), (2.0, 0.4)] {
                let square = block([-0.5, 19.0 - from, 8.0], [1.0, 1.0, 1.0 + high]);
                let round = cylinder([0.0, 19.5 - from, 8.0], [0.0, 0.0, 1.0], 0.5, 1.0 + high);
                for post in [square, round] {
                    let b = union(&slotted, &post);
                    let case = format!("{long}, {from} behind, {high} high");
                    takes(&case, &b, &[ask(rim(&b), SIZE)], truth);
                }
            }
        }
    }
}

/// Where the slot is deeper than the blend, each piece ends on its wall whatever stands below.
#[test]
fn a_slot_deeper_than_the_blend_is_left_alone() {
    let slot = block([29.0, -1.0, 16.0], [2.0, 40.0, 9.0]);
    let deep = cut(&block([0.0; 3], [60.0, 30.0, 20.0]), &slot);
    for post in [
        block([29.5, 0.5, 15.0], [1.0, 1.0, 5.0]),
        block([28.5, 0.5, 15.0], [1.5, 1.0, 1.4]),
    ] {
        let b = union(&deep, &post);
        takes("deep", &b, &[asked(&b, &[LEFT, RIGHT], false)], ON_WALLS);
    }
}

/// Each piece asked by itself in one call is the same blend; in two calls each ends on its wall, as it
/// does without the post.
#[test]
fn the_pieces_are_asked_together_or_one_after_the_other() {
    let b = union(&slotted(), &square(2.6, 1.0));
    let [left, right] = [LEFT, RIGHT].map(|at| asked(&b, &[at], false));
    takes("two asks", &b, &[left.clone(), right.clone()], ACROSS);
    takes("two asks turned", &b, &[right, left.clone()], ACROSS);
    for b in [slotted(), b] {
        let first = blended(&b, &[asked(&b, &[LEFT], false)], Proofs::Prove).unwrap();
        let first = first.done.body;
        let ask = asked(&first, &[RIGHT], false);
        takes("the second", &first, &[ask], 0.5 * ON_WALLS);
    }
}

/// The same part turned about a skew axis and moved.
#[test]
fn a_turned_and_moved_part_is_the_same() {
    // about a point off the part, so that it moves too
    let (point, axis) = (Point3::new(150.0, -75.0, 33.0), Vec3::new(1.0, 2.0, 3.0));
    let map = Affine::rotation(point, axis, 0.7).unwrap();
    for (from, high, out) in [(4.0, 1.0, true), (2.0, 0.4, true), (2.0, 1.0, false)] {
        for post in [square(from, high), round_post(from, high)] {
            let b = union(&slotted(), &post);
            let at = [LEFT, RIGHT].map(|[x, y, z]| {
                let p = map.apply(Point3::new(x, y, z));
                [p.x, p.y, p.z]
            });
            let b = moved(&b, &map);
            let ask = asked(&b, &at, false);
            let case = format!("turned, {from} behind, {high} high");
            if out {
                takes(&case, &b, &[ask], ACROSS);
            } else {
                // turned like this the blend has no end on the walls, with or without the change
                let refused = blended(&b, &[ask], Proofs::Prove);
                let named = |e: InsertError| e.kind() != ErrorKind::Defect;
                assert!(refused.err().is_some_and(named), "{case}");
            }
        }
    }
}

/// A round of 2.5 takes `r^2 - pi r^2 / 4` a mm, less the slot's share: 2 wide, and at each depth `t`
/// `r - sqrt(r^2 - (r - t)^2)` in from the front.
#[test]
fn a_round_crosses_the_slot_too() {
    let r = SIZE;
    let area = |s: f64| 0.5 * (s * (r * r - s * s).max(0.0).sqrt() + r * r * fmath::asin(s / r));
    let share = r - (area(r) - area(r - 1.0));
    let truth = 60.0 * r * r * (1.0 - core::f64::consts::FRAC_PI_4) - 2.0 * share;
    takes(
        "round, no post",
        &slotted(),
        &[asked(&slotted(), &[LEFT, RIGHT], true)],
        truth,
    );
    // at `h` over the floor it reaches `r - sqrt(r^2 - (r - 1 + h)^2)`: 1 at 0.5, all of 2.5 at the top
    for (from, high) in [(4.0, 1.0), (2.6, 1.0), (1.1, 0.5)] {
        for post in [
            square(from, high),
            round_post(from, high),
            by_the_wall(from, high),
        ] {
            let b = union(&slotted(), &post);
            let ask = asked(&b, &[LEFT, RIGHT], true);
            takes(&format!("round, {from}, {high}"), &b, &[ask], truth);
        }
    }
    for (from, high) in [(0.9, 0.5), (1.5, 1.0)] {
        let b = union(&slotted(), &square(from, high));
        stays(&format!("round, {from}, {high}"), &b, true);
    }
}

/// A post past the blend keeps its faces' names, and the part has no edge more than the post brings.
#[test]
fn the_post_keeps_its_names() {
    let faces = |b: &Brep| b.faces().len();
    let edges = |b: &Brep| b.edges().len();
    let plain = slotted();
    let ask = |b: &Brep| [asked(b, &[LEFT, RIGHT], false)];
    let whole = blended(&plain, &ask(&plain), Proofs::Prove).unwrap();
    for (from, high) in [(4.0, 1.0), (2.6, 1.0), (4.0, 0.4)] {
        let b = union(&plain, &square(from, high));
        let done = blended(&b, &ask(&b), Proofs::Prove).unwrap();
        let out = &done.done.body;
        assert_eq!(
            [faces(out) - faces(&b), edges(out) - edges(&b)],
            [
                faces(&whole.done.body) - faces(&plain),
                edges(&whole.done.body) - edges(&plain)
            ],
            "{from} {high}"
        );
        let on_post = |f: &FaceId| {
            let points = b.face(*f).unwrap().uses().flat_map(|u| u.edge().ends());
            points.into_iter().all(|v| {
                let p = b.vertex(v).unwrap().point();
                (29.4..30.6).contains(&p.x) && p.y > from - 0.1 && p.y < from + 1.1
            })
        };
        let post: Vec<FaceId> = b.faces().map(Face::id).filter(on_post).collect();
        assert_eq!(post.len(), 5, "{from} {high}");
        for f in post {
            assert_eq!(done.done.changes.faces.kept(f), [f], "{from} {high}");
        }
    }
}
