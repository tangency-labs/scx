// Written for solidcorex. Apache-2.0.
//! A block's lower edge chamfered or rounded between end walls that lean out, and further out above a bend below
//! the blend's top (#3610). Asked to run on ([`EndStyle::RunOn`]) the blend ends on every part of the wall: on the
//! lower one up to the bend, past it on the next. Asked to stop ([`EndStyle::Square`]) it ends on the lower part's
//! whole plane, also above the bend, and says what stays (Brett D193, D209). With no style asked
//! ([`EndStyle::AsBefore`]) it ends as one that runs on, and says nothing: it was capped square to the edge at the
//! bend, which is neither. Where the wall's lower part stands square to the edge or leans in, it ends on that
//! part's plane, as it did.
//!
//! **By hand.** The edge runs along x at the foot of the upright side y = -8. At the height `z` the blend takes
//! its section's width there times the block's length there, between the two walls or between the lower parts'
//! planes.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EndAt, EndStyle, InsertError, OldRule, Size,
    blend_ends, blend_with,
};
use scx_brep::op::{Cx, LeftUnderRise, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::arcs_used_up::under;
use crate::end_wall_bends::simpson;
use crate::sc::{cut, cylinder, edge_at, extrude_in, frame, mm, polygon, round, vol};

/// Half the block's length at its foot, which is half its depth too, and its height.
const HALF: f64 = 8.0;
const TOP: f64 = 9.0;

/// An end wall: from each height on, its angle to the floor in degrees.
type Wall = &'static [(f64, f64)];

const UPRIGHT: Wall = &[(0.0, 90.0)];
/// The issue's.
const BENT: Wall = &[(0.0, 80.0), (1.5, 72.0)];
const TWICE: Wall = &[(0.0, 80.0), (1.0, 72.0), (2.2, 60.0)];
const INWARD: Wall = &[(0.0, 72.0), (1.5, 80.0)];
/// Not capped at the bend by the rule before: their lower parts do not lean out.
const SQUARE_FIRST: Wall = &[(0.0, 90.0), (1.5, 72.0)];
const LEANS_IN_FIRST: Wall = &[(0.0, 100.0), (1.5, 72.0)];
const STYLES: [EndStyle; 3] = [EndStyle::RunOn, EndStyle::Square, EndStyle::AsBefore];

/// How far out the wall stands at the height `z`; with `lowest` its lowest part, carried on.
fn out(wall: Wall, z: f64, lowest: bool) -> f64 {
    let parts = if lowest { &wall[..1] } else { wall };
    let tops = parts.iter().skip(1).map(|p| p.0).chain([f64::INFINITY]);
    let each = parts.iter().zip(tops).map(|(&(from, degrees), to)| {
        let (s, c) = fmath::sin_cos(degrees.to_radians());
        (z.min(to) - from).max(0.0) * c / s
    });
    HALF + each.sum::<f64>()
}

/// The block between the walls at -x and at +x, turned about z and `scale` times as large.
#[derive(Clone, Copy, Debug)]
struct Block {
    walls: [Wall; 2],
    turned: f64,
    scale: f64,
}

/// What is asked: a chamfer (`flat`) or a round of one size.
#[derive(Clone, Copy, Debug)]
struct Blend {
    flat: bool,
    size: f64,
}

impl Block {
    const fn of(walls: [Wall; 2]) -> Self {
        Self {
            walls,
            turned: 0.0,
            scale: 1.0,
        }
    }

    /// `p`, a point or a direction of the block as it stands before, turned.
    fn turn(self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let (s, c) = fmath::sin_cos(self.turned.to_radians());
        [x * c - y * s, x * s + y * c, z]
    }

    fn body(self) -> Brep {
        let side = |wall: Wall, sign: f64| -> Vec<[f64; 2]> {
            let heights = wall.iter().map(|p| p.0).chain([TOP]);
            let points = heights.map(|z| [sign * out(wall, z, false), z]);
            points.map(|p| p.map(|v| v * self.scale)).collect()
        };
        let mut ring = side(self.walls[1], 1.0);
        ring.extend(side(self.walls[0], -1.0).into_iter().rev());
        let to = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0]].map(|d| self.turn(d));
        let half = HALF * self.scale;
        extrude_in(
            &frame([0.0; 3], to[0], to[1]),
            polygon(&ring),
            Vec::new(),
            -half,
            half,
        )
    }

    /// The lower edge along x at the side `y`.
    fn lower_edge(self, body: &Brep, y: f64) -> EdgeId {
        edge_at(body, self.turn([0.0, y * self.scale, 0.0]))
    }

    /// How many of the walls bend out below the blend's top.
    fn bent(self, blend: Blend) -> usize {
        let past = |w: &&Wall| out(w, blend.size, false) > out(w, blend.size, true) + 1e-9;
        self.walls.iter().filter(past).count()
    }

    /// What the blend of one lower edge takes, before the block is scaled: a quadratic between the bends for a
    /// chamfer, by Simpson's rule over the round's angle for a round.
    fn takes(self, Blend { flat, size }: Blend, ends: EndStyle) -> f64 {
        let lowest = ends == EndStyle::Square;
        let long = |z: f64| self.walls.iter().map(|w| out(w, z, lowest)).sum::<f64>();
        let at = |t: f64| {
            if flat {
                return (size - t) * long(t);
            }
            // at the angle `t` from the foot on the floor: `size (1 - cos t)` up, `size (1 - sin t)` wide
            let (s, c) = fmath::sin_cos(t);
            size * (1.0 - s) * long(size * (1.0 - c)) * size * s
        };
        let (last, steps) = if flat { (size, 1) } else { (FRAC_PI_2, 400) };
        let mut bends: Vec<f64> = (self.walls.iter().flat_map(|w| w.iter()))
            .filter(|p| p.0 < size)
            .map(|p| {
                if flat {
                    p.0
                } else {
                    fmath::acos(1.0 - p.0 / size)
                }
            })
            .chain([last])
            .collect();
        bends.sort_by(f64::total_cmp);
        let pieces = bends.windows(2).map(|k| simpson(&at, [k[0], k[1]], steps));
        pieces.sum()
    }
}

/// An ask for each list of `picks`.
fn asks(block: Block, picks: &[Vec<EdgeId>], blend: Blend) -> Vec<BlendAsk> {
    let size = mm(blend.size * block.scale);
    let (size, section) = if blend.flat {
        (Size::Chamfer(Chamfer::Equal(size)), Section::Chord)
    } else {
        (Size::Radius(size), Section::Circle)
    };
    let ask = |edges: &Vec<EdgeId>| BlendAsk {
        edges: edges.clone(),
        size: size.clone(),
        section,
    };
    picks.iter().map(ask).collect()
}

fn styled(ends: EndStyle) -> BlendOptions {
    BlendOptions {
        ends,
        ..BlendOptions::default()
    }
}

/// `body` with `picks` blended in one request.
fn blended(
    (block, body): (Block, &Brep),
    picks: &[Vec<EdgeId>],
    blend: Blend,
    ends: EndStyle,
    proofs: Proofs,
) -> Blended {
    let asks = asks(block, picks, blend);
    under(proofs, |cx| blend_with(body, &asks, &styled(ends), cx))
        .unwrap_or_else(|e| panic!("{block:?} {blend:?} {ends:?} {proofs:?}: {e:?}"))
}

/// The picks blended under every style and both kinds of proof: the volume by hand, a solid the full check has
/// nothing to say of, the faces by count, and what is said of the ends ([`says`]).
fn holds(block: Block, picks: impl Fn(&Brep) -> Vec<Vec<EdgeId>>, blend: Blend) {
    let body = block.body();
    let picks = picks(&body);
    holds_on((block, &body), &picks, blend);
}

/// [`holds`] on the block's body, or one with a feature more that the blend does not reach.
fn holds_on((block, body): (Block, &Brep), picks: &[Vec<EdgeId>], blend: Blend) {
    let edges: Vec<EdgeId> = picks.iter().flatten().copied().collect();
    let each: f64 = edges.iter().map(|_| 1.0).sum();
    for ends in STYLES {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("{block:?} {blend:?} {ends:?} {proofs:?}");
            let made = blended((block, body), picks, blend, ends, proofs);
            let solid = &made.done.body;
            let taken = (vol(body) - vol(solid)) / fmath::powi(block.scale, 3);
            let want = block.takes(blend, ends) * each;
            assert!((taken - want).abs() < 1e-6, "{case}: {taken} for {want}");
            let report = under(proofs, |cx| scx_check::check(solid, cx, Scope::Full)).unwrap();
            assert!(
                report.is_clean() && report.class == Class::Solid,
                "{case}: {report:?}"
            );
            assert_eq!(made.made.len(), edges.len(), "{case}");
            // a blend that stops leaves its flat end above each bend, which meets the lower part in one point
            let bent = if ends == EndStyle::Square {
                block.bent(blend)
            } else {
                0
            };
            let faces = body.faces().len() + (1 + bent) * edges.len();
            assert_eq!(solid.faces().len(), faces, "{case}");
            says(block, (body, &edges), blend, ends, &made, &case);
        }
    }
}

/// At each end whose wall bends out below the blend's top the blend says that it ran on, or that it stopped and
/// leaves a lip, and how far the wall comes past its lowest part's plane there, along the edge. It says nothing
/// of any other end, nor where no style was asked.
fn says(
    block: Block,
    (body, edges): (&Brep, &[EdgeId]),
    blend: Blend,
    ends: EndStyle,
    made: &Blended,
    case: &str,
) {
    let past = |w: Wall| out(w, blend.size, false) - out(w, blend.size, true);
    let mut said = Vec::new();
    for w in &made.done.report.warnings {
        let (end, by) = match (w.kind, ends) {
            (WarningKind::BlendRanPastEnd { end, by }, EndStyle::RunOn) => (end, by),
            (WarningKind::BlendStoppedUnderRise { end, by, left, .. }, EndStyle::Square) => {
                assert_eq!(left, LeftUnderRise::Lip, "{case}");
                (end, by)
            }
            (
                WarningKind::BlendRanPastEnd { .. } | WarningKind::BlendStoppedUnderRise { .. },
                _,
            ) => panic!("{case}: {w:?}"),
            _ => continue,
        };
        let Entity::Edge(edge) = w.entity else {
            panic!("{case}: {w:?}");
        };
        assert!(body.edge(edge).unwrap().ends().contains(&end), "{case}");
        let (at, along) = (
            body.vertex(end).unwrap().point(),
            block.turn([1.0, 0.0, 0.0]),
        );
        let wall = block.walls[usize::from(at.x * along[0] + at.y * along[1] > 0.0)];
        let by = by.unwrap().mm() / block.scale;
        assert!(
            (by - past(wall)).abs() < 1e-9,
            "{case}: {by} for {}",
            past(wall)
        );
        said.push((edge, end));
    }
    said.sort_unstable();
    said.dedup();
    let bent = if ends == EndStyle::AsBefore {
        0
    } else {
        block.bent(blend)
    };
    assert_eq!(said.len(), bent * edges.len(), "{case}: {said:?}");
    assert!(said.iter().all(|(e, _)| edges.contains(e)), "{case}");
}

/// [`holds`] for the lower edge at y = -8, chamfered and rounded by each of `sizes`.
fn one_edge_holds(block: Block, sizes: &[f64]) {
    for &size in sizes {
        for flat in [true, false] {
            let pick = |body: &Brep| vec![vec![block.lower_edge(body, -HALF)]];
            holds(block, pick, Blend { flat, size });
        }
    }
}

/// The issue's block and its column of right volumes, a blend that stays below the bend among them.
#[test]
fn a_blend_past_the_bend_of_both_end_walls_stops_or_ends_on_both_parts() {
    let block = Block::of([BENT; 2]);
    let whole = vol(&block.body());
    assert!((whole - 2_666.253_211).abs() < 1e-6, "{whole}");
    for (size, right) in [
        (1.4, 2_650.411_931),
        (2.5, 2_615.285_310),
        (4.0, 2_533.717_648),
    ] {
        let left = whole - block.takes(Blend { flat: true, size }, EndStyle::RunOn);
        assert!((left - right).abs() < 1e-6, "{size}: {left} for {right}");
    }
    one_edge_holds(block, &[1.4, 2.5, 4.0]);
}

#[test]
fn a_blend_past_the_bend_of_one_end_wall_stops_or_ends_on_both_parts() {
    one_edge_holds(Block::of([UPRIGHT, BENT]), &[2.5, 4.0]);
    one_edge_holds(Block::of([BENT, UPRIGHT]), &[2.5]);
}

/// Past the first bend only, and past both.
#[test]
fn a_blend_past_two_bends_stops_or_ends_on_all_three_parts() {
    one_edge_holds(Block::of([TWICE; 2]), &[2.0, 2.5, 4.0]);
    one_edge_holds(Block::of([BENT, TWICE]), &[4.0]);
}

/// Nothing of the wall stands past its lower part's plane: every style ends on the wall as it is, and says nothing.
#[test]
fn a_blend_past_a_bend_inward_ends_on_the_wall() {
    let block = Block::of([INWARD; 2]);
    let body = block.body();
    let edge = block.lower_edge(&body, -HALF);
    for flat in [true, false] {
        let blend = Blend { flat, size: 2.5 };
        let want = block.takes(blend, EndStyle::RunOn);
        for ends in STYLES {
            let case = format!("{blend:?} {ends:?}");
            let made = blended((block, &body), &[vec![edge]], blend, ends, Proofs::Prove);
            let taken = vol(&body) - vol(&made.done.body);
            assert!((taken - want).abs() < 1e-6, "{case}: {taken} for {want}");
            crate::sc::sound(&case, &made.done.body);
            let said = |k: &WarningKind| {
                matches!(
                    k,
                    WarningKind::BlendRanPastEnd { .. } | WarningKind::BlendStoppedUnderRise { .. }
                )
            };
            let warnings = &made.done.report.warnings;
            assert!(
                !warnings.iter().any(|w| said(&w.kind)),
                "{case}: {warnings:?}"
            );
        }
    }
}

#[test]
fn a_turned_block_and_one_a_thousand_times_as_large_end_alike() {
    for (turned, scale) in [(33.7, 1.0), (0.0, 1000.0), (33.7, 1000.0)] {
        let block = Block {
            turned,
            scale,
            ..Block::of([BENT; 2])
        };
        one_edge_holds(block, &[2.5]);
    }
}

/// Both lower edges, in one ask and in two, in either order.
#[test]
fn both_lower_edges_end_alike_in_either_order() {
    let block = Block::of([BENT; 2]);
    for sides in [[-HALF, HALF], [HALF, -HALF]] {
        let edges = |body: &Brep| sides.map(|y| block.lower_edge(body, y));
        for flat in [true, false] {
            let blend = Blend { flat, size: 2.5 };
            holds(block, |body| vec![edges(body).to_vec()], blend);
            holds(block, |body| edges(body).map(|e| vec![e]).to_vec(), blend);
        }
    }
}

/// With no style asked, a wall whose lower part stands square to the edge, or leans in, stops the blend on that
/// part's plane: the body that [`EndStyle::Square`] gives, as it was.
#[test]
fn the_rule_before_stops_on_a_lower_part_that_does_not_lean_out() {
    for wall in [SQUARE_FIRST, LEANS_IN_FIRST] {
        let block = Block::of([wall; 2]);
        let body = block.body();
        let picks = [vec![block.lower_edge(&body, -HALF)]];
        for flat in [true, false] {
            for size in [2.5, 4.0] {
                let blend = Blend { flat, size };
                let made = blended(
                    (block, &body),
                    &picks,
                    blend,
                    EndStyle::AsBefore,
                    Proofs::Prove,
                );
                let taken = vol(&body) - vol(&made.done.body);
                let want = block.takes(blend, EndStyle::Square);
                let case = format!("{wall:?} {blend:?}");
                assert!((taken - want).abs() < 1e-6, "{case}: {taken} for {want}");
                crate::sc::sound(&case, &made.done.body);
            }
        }
    }
}

/// A hole in a far corner and a round on an edge the blend does not reach change nothing of its ends.
#[test]
fn a_far_hole_and_a_far_round_change_nothing() {
    let block = Block::of([BENT; 2]);
    let body = block.body();
    let holed = cut(
        &body,
        &cylinder([5.0, 5.0, -1.0], [0.0, 0.0, 1.0], 1.0, 12.0),
    );
    let rounded = round(&body, &[edge_at(&body, [0.0, HALF, TOP])], 1.0).unwrap();
    for body in [holed, rounded] {
        for flat in [true, false] {
            let picks = [vec![block.lower_edge(&body, -HALF)]];
            holds_on((block, &body), &picks, Blend { flat, size: 2.5 });
        }
    }
}

/// An end that keeps the rule before beside one asked to stop goes up its wall. Which style gives what that rule
/// does there only the building tells, so the ends say that it is not read.
#[test]
fn one_end_that_keeps_the_rule_before_goes_up_the_wall() {
    let block = Block::of([BENT; 2]);
    let body = block.body();
    let edge = block.lower_edge(&body, -HALF);
    let blend = Blend {
        flat: true,
        size: 2.5,
    };
    let asks = asks(block, &[vec![edge]], blend);
    let none = BlendOptions::default();
    let ends = under(Proofs::Prove, |cx| blend_ends(&body, &asks, &none, cx)).unwrap();
    assert_eq!(ends.len(), 2);
    for x in &ends {
        assert_eq!(x.old_rule, OldRule::Unknown, "{x:?}");
    }
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge,
            vertex: ends[0].vertex,
            style: EndStyle::Square,
        }],
        ..none
    };
    let made = under(Proofs::Prove, |cx| blend_with(&body, &asks, &one, cx)).unwrap();
    let half = |ends| 0.5 * block.takes(blend, ends);
    let want = half(EndStyle::Square) + half(EndStyle::RunOn);
    let taken = vol(&body) - vol(&made.done.body);
    assert!((taken - want).abs() < 1e-6, "{taken} for {want}");
    crate::sc::sound("one end asked to stop", &made.done.body);
}

/// Above a bend to 10 degrees a chamfer of 4 is not run on, and is refused by name. The rule before keeps the body it
/// built, for both ends and for one beside an end asked to stop.
#[test]
fn where_a_run_on_is_refused_the_rule_before_builds_what_it_did() {
    let block = Block::of([&[(0.0, 80.0), (1.5, 10.0)]; 2]);
    let body = block.body();
    let edge = block.lower_edge(&body, -HALF);
    let blend = Blend {
        flat: true,
        size: 4.0,
    };
    let asks = asks(block, &[vec![edge]], blend);
    let run = |opts: &BlendOptions| {
        under(Proofs::Prove, |cx| {
            blend_with(&body, &asks, opts, cx).map(|m| m.done.body)
        })
    };
    let refused = run(&styled(EndStyle::RunOn)).unwrap_err();
    assert!(matches!(refused, InsertError::RunOn { .. }), "{refused:?}");
    let one = BlendOptions {
        end_at: vec![EndAt {
            edge,
            vertex: body.edge(edge).unwrap().start().id(),
            style: EndStyle::Square,
        }],
        ..BlendOptions::default()
    };
    // square to the edge from the bend on, which stands at 8 + 1.5 / tan 80 from the middle:
    // 2 (8 16/2 + (4 1.5^2/2 - 1.5^3/3 + 1.5 2.5^2/2) / tan 80)
    for opts in [BlendOptions::default(), one] {
        let made = run(&opts).unwrap();
        let taken = vol(&body) - vol(&made);
        assert!((taken - 130.843_273).abs() < 1e-6, "{taken}");
        crate::sc::sound("no run-on", &made);
    }
}

/// Each end by itself: one wall lets the blend go up, and at the other the rule before keeps the body it built, where
/// no run-on is built (80 to 10 degrees) or where it stopped on the lower part's plane (80, 85, 60).
#[test]
fn an_end_goes_up_its_wall_whatever_the_other_end_does() {
    const FLAT: Wall = &[(0.0, 80.0), (1.5, 10.0)];
    const BACK_AND_OUT: Wall = &[(0.0, 80.0), (1.0, 85.0), (2.2, 60.0)];
    let half = |wall: Wall, blend, ends| 0.5 * Block::of([wall; 2]).takes(blend, ends);
    let chamfer = Blend {
        flat: true,
        size: 4.0,
    };
    let round = Blend {
        flat: false,
        size: 4.0,
    };
    // half of what is square to the edge from the bend on, by hand in `where_a_run_on_is_refused_...`
    let capped = 65.421_636_3;
    // that round ends on the wall, and from where the part at 60 degrees comes past the lowest part's plane on that
    let stopped = {
        let per = |degrees: f64| {
            let (s, c) = fmath::sin_cos(degrees.to_radians());
            c / s
        };
        let past = 2.2 + 1.2 * (per(80.0) - per(85.0)) / (per(60.0) - per(80.0));
        let wall = vec![(0.0, 80.0), (1.0, 85.0), (2.2, 60.0), (past, 80.0)];
        half(Box::leak(wall.into_boxed_slice()), round, EndStyle::RunOn)
    };
    for (other, blend, stays) in [(FLAT, chamfer, capped), (BACK_AND_OUT, round, stopped)] {
        let want = half(BENT, blend, EndStyle::RunOn) + stays;
        for walls in [[BENT, other], [other, BENT]] {
            let block = Block::of(walls);
            let body = block.body();
            let picks = [vec![block.lower_edge(&body, -HALF)]];
            let made = blended(
                (block, &body),
                &picks,
                blend,
                EndStyle::AsBefore,
                Proofs::Prove,
            );
            let taken = vol(&body) - vol(&made.done.body);
            let case = format!("{walls:?} {blend:?}");
            assert!((taken - want).abs() < 1e-6, "{case}: {taken} for {want}");
            crate::sc::sound(&case, &made.done.body);
        }
    }
}

/// The wall's lower part is turned across the edge as well, so that the bend slants: the blend with no style asked is
/// the one that runs on.
#[test]
fn a_bend_that_slants_across_the_edge_is_followed() {
    // all on the far side of the plane through `p`, its normal `n`, up to 60 out
    let beyond = |p: [f64; 3], n: [f64; 3]| {
        let across = [-n[1], n[0], 0.0];
        extrude_in(
            &frame(p, n, across),
            crate::sc::rect([-60.0, -60.0], [60.0, 60.0]),
            Vec::new(),
            0.0,
            60.0,
        )
    };
    let mut followed = 0;
    for turn in [-20.0_f64, 20.0] {
        let (s, c) = fmath::sin_cos(20_f64.to_radians());
        let (ts, tc) = fmath::sin_cos(turn.to_radians());
        let low = beyond([HALF, -HALF, 0.0], [c * tc, c * ts, -s]);
        let root = core::f64::consts::FRAC_1_SQRT_2;
        let high = beyond([HALF + 1.5 * s / c, -HALF, 1.5], [root, 0.0, -root]);
        // the part ends where it is past both
        let past = crate::sc::common(&low, &high);
        let stock = crate::sc::block([-20.0, -HALF, 0.0], [60.0, 2.0 * HALF, TOP]);
        let body = cut(&stock, &past);
        let edge = edge_at(&body, [0.0, -HALF, 0.0]);
        for flat in [true, false] {
            for size in [2.0, 2.5, 4.0] {
                let blend = Blend { flat, size };
                let asks = asks(Block::of([UPRIGHT; 2]), &[vec![edge]], blend);
                let take = |ends| {
                    let made = under(Proofs::Prove, |cx| {
                        blend_with(&body, &asks, &styled(ends), cx)
                    });
                    let made = made.ok()?.done.body;
                    crate::sc::sound(&format!("{turn} {blend:?} {ends:?}"), &made);
                    Some(vol(&body) - vol(&made))
                };
                let before = take(EndStyle::AsBefore).unwrap();
                // a wide one is not run on there, and is refused by name
                if let Some(on) = take(EndStyle::RunOn) {
                    followed += 1;
                    let case = format!("{turn} {blend:?}");
                    assert!((on - before).abs() < 1e-6, "{case}: {before} for {on}");
                }
            }
        }
    }
    assert!(followed >= 4, "{followed}");
}

/// A chamfer of the edge between the upper part of the wall and the side takes the corner at the bend with it: the
/// lower edge still goes up the wall, as in the same request asked to run on.
#[test]
fn a_blend_beside_another_that_takes_the_bends_corner_goes_up_too() {
    let block = Block::of([UPRIGHT, BENT]);
    let body = block.body();
    let blend = Blend {
        flat: true,
        size: 2.5,
    };
    let side = edge_at(&body, [out(BENT, 5.0, false), -HALF, 5.0]);
    let mut asks = asks(
        block,
        &[vec![block.lower_edge(&body, -HALF)], vec![side]],
        blend,
    );
    asks[1].size = Size::Chamfer(Chamfer::Equal(mm(0.5)));
    let take = |ends| {
        let made = under(Proofs::Prove, |cx| {
            blend_with(&body, &asks, &styled(ends), cx)
        });
        made.map(|m| vol(&body) - vol(&m.done.body))
    };
    let on = take(EndStyle::RunOn).unwrap();
    let before = take(EndStyle::AsBefore).unwrap();
    assert!((on - before).abs() < 1e-6, "{before} for {on}");
    // stopped it takes less, and capped at the bend less still
    assert!(take(EndStyle::Square).unwrap() < on - 1e-3);
}

/// The rule before reads the end and takes the piece past the bend on the operation's one allowance: any less than
/// the blend needs ends as spent, a stop ends it, and a part with more faces to look through takes more.
#[test]
fn the_rule_before_goes_up_the_wall_on_one_allowance() {
    let block = Block::of([BENT; 2]);
    let body = block.body();
    let holes = [-6.0, -3.0, 0.0, 3.0, 6.0]
        .into_iter()
        .flat_map(|x| [2.0, 5.0].map(|y| [x, y]));
    let holed = holes.fold(body.clone(), |b, [x, y]| {
        cut(&b, &cylinder([x, y, -1.0], [0.0, 0.0, 1.0], 0.5, 12.0))
    });
    let blend = Blend {
        flat: true,
        size: 2.5,
    };
    let run = |body: &Brep, budget: u64, stopped: bool| -> Result<Blended, InsertError> {
        let asks = asks(block, &[vec![block.lower_edge(body, -HALF)]], blend);
        let (doc, settings) = (Document::default(), Settings::new().with_budget(budget));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(body, &asks, &BlendOptions::default(), &mut cx)
    };
    let all = u64::MAX / 4;
    let made = run(&body, all, false).unwrap();
    let (taken, want) = (
        vol(&body) - vol(&made.done.body),
        block.takes(blend, EndStyle::RunOn),
    );
    assert!((taken - want).abs() < 1e-6, "{taken} for {want}");
    let work = made.done.report.work;
    assert!(run(&holed, all, false).unwrap().done.report.work > work);
    let steps = (0..40).map(|k| work * k / 40);
    for grant in steps.chain(work - 64..work) {
        match run(&body, grant, false) {
            // (a reading that tells no more on less, as at every blend: a unit or two under the whole)
            Ok(_) => assert!(grant + 8 > work, "{grant} of {work}"),
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}"),
        }
    }
    assert_eq!(
        run(&body, all, true).unwrap_err().kind(),
        ErrorKind::Cancelled
    );
}
