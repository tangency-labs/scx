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
use scx_brep::{Brep, Document, EdgeId, Entity, VertexId};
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
const NEARLY_LEVEL: Wall = &[(0.0, 80.0), (1.5, 10.0)];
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
        for (wall, size) in [(BENT, 2.5), (NEARLY_LEVEL, 4.0)] {
            // (a round of 4 m under the nearly level wall, turned, is not run on: a Boolean fails)
            if turned > 0.0 && scale > 1.0 && wall == NEARLY_LEVEL {
                continue;
            }
            let block = Block {
                turned,
                scale,
                ..Block::of([wall; 2])
            };
            one_edge_holds(block, &[size]);
        }
    }
}

/// Both lower edges, in one ask and in two, in either order.
#[test]
fn both_lower_edges_end_alike_in_either_order() {
    for (wall, size) in [(BENT, 2.5), (NEARLY_LEVEL, 4.0)] {
        let block = Block::of([wall; 2]);
        for sides in [[-HALF, HALF], [HALF, -HALF]] {
            let edges = |body: &Brep| sides.map(|y| block.lower_edge(body, y));
            for flat in [true, false] {
                let blend = Blend { flat, size };
                holds(block, |body| vec![edges(body).to_vec()], blend);
                holds(block, |body| edges(body).map(|e| vec![e]).to_vec(), blend);
            }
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

/// A slot between the two picked edges is closed at the bend of the far wall from just above it on: there the run-on is
/// refused by name. The rule before keeps the body it built at that end, for both edges, and says at each that it
/// stopped; at the open end it goes up the wall, or stops where it is asked to.
#[test]
fn where_a_run_on_is_refused_the_rule_before_builds_what_it_did() {
    let block = Block::of([BENT; 2]);
    let (high, bend) = (1.65, out(BENT, 1.5, false));
    let low = crate::sc::block([-30.0, 0.0, -1.0], [60.0, 0.25, 1.0 + high]);
    let up = crate::sc::block([-30.0, 0.0, high - 0.01], [30.0 + bend, 0.25, 6.0 - high]);
    let body = cut(&cut(&block.body(), &low), &up);
    let edges = [0.0, 0.25].map(|y| edge_at(&body, [0.0, y, 0.0]));
    let blend = Blend {
        flat: true,
        size: 2.5,
    };
    let asks = asks(block, &edges.map(|e| vec![e]), blend);
    let run = |opts: &BlendOptions| under(Proofs::Prove, |cx| blend_with(&body, &asks, opts, cx));
    let refused = run(&styled(EndStyle::RunOn)).unwrap_err();
    assert!(matches!(refused, InsertError::RunOn { .. }), "{refused:?}");
    // at the far end square to the edge from the bend on
    let held = simpson(&|z| (2.5 - z) * out(BENT, z, false), [0.0, 1.5], 1) + 0.5 * bend;
    let open = edges.map(|edge| {
        let ends = body.edge(edge).unwrap().ends();
        let x = |v: &VertexId| body.vertex(*v).unwrap().point().x;
        let vertex = ends.into_iter().min_by(|a, b| x(a).total_cmp(&x(b)));
        EndAt {
            edge,
            vertex: vertex.unwrap(),
            style: EndStyle::Square,
        }
    });
    let one = BlendOptions {
        end_at: open.to_vec(),
        ..BlendOptions::default()
    };
    for (opts, near, says) in [
        (BlendOptions::default(), EndStyle::RunOn, 2),
        (one, EndStyle::Square, 4),
    ] {
        let made = run(&opts).unwrap();
        let taken = vol(&body) - vol(&made.done.body);
        let want = 2.0 * (0.5 * block.takes(blend, near) + held);
        assert!((taken - want).abs() < 1e-6, "{near:?}: {taken} for {want}");
        crate::sc::sound("no run-on", &made.done.body);
        assert_eq!(stopped(&made), says, "{near:?}");
    }
}

/// Above a bend to 10 degrees the wall lies so flat that a large blend's contact line runs out before it comes to it
/// (#4598). The ends are those of every other bend: the issue's volumes, and the other sizes by hand.
#[test]
fn a_blend_under_a_wall_that_is_nearly_level_above_the_bend_ends_as_under_any_other() {
    let block = Block::of([NEARLY_LEVEL; 2]);
    for (size, square, run_on) in [
        (2.5, 50.918_370, 52.750_021),
        (4.0, 131.761_642, 160.381_199),
    ] {
        for (ends, right) in [(EndStyle::Square, square), (EndStyle::RunOn, run_on)] {
            let takes = block.takes(Blend { flat: true, size }, ends);
            assert!((takes - right).abs() < 1e-6, "{size} {ends:?}: {takes}");
        }
    }
    one_edge_holds(block, &[2.5, 4.0, 7.0]);
    one_edge_holds(Block::of([UPRIGHT, NEARLY_LEVEL]), &[4.0]);
    one_edge_holds(Block::of([NEARLY_LEVEL, BENT]), &[4.0]);
}

/// The same under lower parts that lean out by much and by little.
#[test]
fn a_nearly_level_wall_over_any_lower_part_ends_the_blend_alike() {
    const WALLS: [Wall; 3] = [
        &[(0.0, 45.0), (1.5, 10.0)],
        &[(0.0, 89.0), (1.5, 10.0)],
        &[(0.0, 80.0), (1.5, 15.0)],
    ];
    for wall in WALLS {
        one_edge_holds(Block::of([wall; 2]), &[4.0, 7.0]);
    }
}

/// Every face a spline surface: the same ends.
#[test]
fn a_spline_copy_of_a_nearly_level_wall_ends_the_blend_alike() {
    let block = Block::of([NEARLY_LEVEL; 2]);
    let body = scx_bodyq::nurbs_twin(&block.body(), &[]).unwrap().body;
    let picks = [vec![block.lower_edge(&body, -HALF)]];
    for (flat, size) in [(true, 2.5), (true, 4.0), (false, 4.0)] {
        holds_on((block, &body), &picks, Blend { flat, size });
    }
}

/// One end asked to stop beside one asked to run on, either way round: half of each.
#[test]
fn one_end_stops_under_a_nearly_level_wall_while_the_other_goes_up() {
    let block = Block::of([NEARLY_LEVEL; 2]);
    let body = block.body();
    let edge = block.lower_edge(&body, -HALF);
    let [a, b] = body.edge(edge).unwrap().ends();
    for flat in [true, false] {
        let blend = Blend { flat, size: 4.0 };
        let want =
            0.5 * (block.takes(blend, EndStyle::Square) + block.takes(blend, EndStyle::RunOn));
        for (stops, runs) in [(a, b), (b, a)] {
            let at = |vertex, style| EndAt {
                edge,
                vertex,
                style,
            };
            let opts = BlendOptions {
                end_at: vec![at(stops, EndStyle::Square), at(runs, EndStyle::RunOn)],
                ..BlendOptions::default()
            };
            let asks = asks(block, &[vec![edge]], blend);
            let made = under(Proofs::Prove, |cx| blend_with(&body, &asks, &opts, cx)).unwrap();
            let taken = vol(&body) - vol(&made.done.body);
            assert!((taken - want).abs() < 1e-6, "{blend:?}: {taken} for {want}");
            crate::sc::sound("stops and runs on", &made.done.body);
        }
    }
}

/// Each end by itself: one wall lets the blend go up, and at the other the rule before goes up as well (80 to 10
/// degrees) or keeps the body it built, where it stopped on the lower part's plane (80, 85, 60).
#[test]
fn an_end_goes_up_its_wall_whatever_the_other_end_does() {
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
    let up = half(NEARLY_LEVEL, chamfer, EndStyle::RunOn);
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
    for (other, blend, stays) in [(NEARLY_LEVEL, chamfer, up), (BACK_AND_OUT, round, stopped)] {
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

/// The lower edge in two pieces in one line, both picked, in either order: they are blended by one face, which goes up
/// the wall at both its ends.
#[test]
fn an_edge_in_two_pieces_goes_up_the_wall_at_both_ends() {
    let block = Block::of([BENT; 2]);
    let side = |sign: f64| [0.0, 1.5, TOP].map(|z| [sign * out(BENT, z, false), z]);
    let mut ring = side(1.0).to_vec();
    ring.extend(side(-1.0).into_iter().rev());
    ring.push([0.0, 0.0]);
    let body = extrude_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&ring),
        Vec::new(),
        -HALF,
        HALF,
    );
    let [a, b] = [-4.0, 4.0].map(|x| edge_at(&body, [x, -HALF, 0.0]));
    for flat in [true, false] {
        let blend = Blend { flat, size: 2.5 };
        for picks in [vec![vec![a, b]], vec![vec![b, a]], vec![vec![a], vec![b]]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let made = blended((block, &body), &picks, blend, EndStyle::AsBefore, proofs);
                let taken = vol(&body) - vol(&made.done.body);
                let want = block.takes(blend, EndStyle::RunOn);
                assert!(
                    (taken - want).abs() < 1e-6,
                    "{blend:?} {picks:?}: {taken} for {want}"
                );
                crate::sc::sound("an edge in two pieces", &made.done.body);
            }
        }
    }
}

/// The two lower edges beside a slot cut from below, in one request: at the bend both blends are capped in one plane,
/// as far apart as the slot is wide, and each goes up the wall whatever the other's cap does. The slots are narrower
/// and wider than the blends.
#[test]
fn two_blends_beside_a_slot_both_go_up_the_wall() {
    for (walls, bent) in [([BENT, UPRIGHT], 1), ([BENT; 2], 2)] {
        let block = Block::of(walls);
        for gap in [0.25, 2.4, 2.5, 2.500_02, 2.6] {
            let slot = crate::sc::block([-30.0, 0.0, -1.0], [60.0, gap, 7.0]);
            let body = cut(&block.body(), &slot);
            let edges = [0.0, gap].map(|y| edge_at(&body, [0.0, y, 0.0]));
            let [a, b] = edges;
            for flat in [true, false] {
                let blend = Blend { flat, size: 2.5 };
                for picks in [
                    vec![vec![a, b]],
                    vec![vec![b, a]],
                    vec![vec![a], vec![b]],
                    vec![vec![b], vec![a]],
                ] {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        for ends in STYLES {
                            let case = format!("{bent} bent, {gap} {blend:?} {picks:?} {ends:?}");
                            let made = blended((block, &body), &picks, blend, ends, proofs);
                            let solid = &made.done.body;
                            let taken = vol(&body) - vol(solid);
                            let want = 2.0 * block.takes(blend, ends);
                            assert!((taken - want).abs() < 1e-6, "{case}: {taken} for {want}");
                            let report =
                                under(proofs, |cx| scx_check::check(solid, cx, Scope::Full));
                            assert!(report.unwrap().is_clean(), "{case}");
                            let caps = if ends == EndStyle::Square {
                                2 * bent
                            } else {
                                0
                            };
                            let faces = body.faces().len() + 2 + caps;
                            assert_eq!(solid.faces().len(), faces, "{case}");
                        }
                    }
                }
            }
        }
    }
}

/// What a cavity in the section takes of the blend of 2.5 beside it, by the lengths of its section there: from the
/// heights `z`, over the widths `y` from the side.
fn taken_already(flat: bool, [y0, y1]: [f64; 2], [z0, z1]: [f64; 2], long: f64) -> f64 {
    let wide = |z: f64| {
        let up = 2.5 - z;
        let w = if flat {
            up
        } else {
            2.5 - (6.25 - up * up).sqrt()
        };
        (w.min(y1) - y0).max(0.0)
    };
    // (the width falls with the height: to where it is none)
    let (mut low, mut high) = (z0, z1.min(2.5));
    for _ in 0..80 {
        let mid = low.midpoint(high);
        *(if wide(mid) > 0.0 { &mut low } else { &mut high }) = mid;
    }
    long * simpson(&wide, [z0, low], 400)
}

/// A cavity of the part ends exactly where the rule before caps the blend, so that one face is the cap and a wall of the
/// cavity. That wall stays beside the blend that goes up, and is no part of the cap left there. So it is with the cavity
/// a hundredth farther in or out, at either end.
#[test]
fn a_cavity_that_ends_in_the_caps_plane_does_not_hold_the_blend_back() {
    let bend = out(BENT, 1.5, false);
    for (flat, [y0, y1], [z0, z1], runs_on) in [
        (true, [0.25, 0.5], [2.05, 2.4], 50.473_950_298_2),
        (false, [0.015, 0.06], [2.0, 2.3], 21.592_958_160_3),
    ] {
        let blend = Blend { flat, size: 2.5 };
        for (walls, sign) in [([UPRIGHT, BENT], 1.0), ([BENT, UPRIGHT], -1.0)] {
            let block = Block::of(walls);
            for off in [0.0, 0.01, -0.01] {
                let (from, to) = (bend + off - 0.5, bend + off);
                let low = if sign > 0.0 { from } else { -to };
                let cavity = crate::sc::block([low, y0 - HALF, z0], [0.5, y1 - y0, z1 - z0]);
                let body = cut(&block.body(), &cavity);
                let picks = [vec![block.lower_edge(&body, -HALF)]];
                for ends in STYLES {
                    for proofs in [Proofs::Prove, Proofs::Sample] {
                        let case = format!("{blend:?} {walls:?} {off} {ends:?} {proofs:?}");
                        let made = blended((block, &body), &picks, blend, ends, proofs);
                        let solid = &made.done.body;
                        let taken = vol(&body) - vol(solid);
                        let want =
                            block.takes(blend, ends) - taken_already(flat, [y0, y1], [z0, z1], 0.5);
                        assert!((taken - want).abs() < 1e-6, "{case}: {taken} for {want}");
                        if ends != EndStyle::Square {
                            assert!((taken - runs_on).abs() < 1e-6, "{case}: {taken}");
                        }
                        let report = under(proofs, |cx| scx_check::check(solid, cx, Scope::Full));
                        assert!(report.unwrap().is_clean(), "{case}");
                        if ends == EndStyle::AsBefore {
                            assert_eq!(stopped(&made), 0, "{case}");
                        }
                    }
                }
            }
        }
    }
}

/// Cavities in the caps' plane of other kinds: one open through the wall's lower part, whose own face takes the cap in,
/// and one round a post, so that the post's end is a piece of the cap that meets the blend nowhere. Each time the
/// blend with no style asked is the one that runs on.
#[test]
fn a_cap_in_the_cavitys_own_face_or_in_two_pieces_is_passed() {
    let block = Block::of([UPRIGHT, BENT]);
    let bend = out(BENT, 1.5, false);
    let slab = |[y0, y1]: [f64; 2], [z0, z1]: [f64; 2], end: f64| {
        crate::sc::block([end - 0.5, y0 - HALF, z0], [0.5, y1 - y0, z1 - z0])
    };
    let open = slab([0.25, 3.25], [1.0, 4.0], bend);
    let round_a_post = cut(
        &slab([0.15, 0.5], [1.55, 1.95], bend + 0.01),
        &crate::sc::block([bend - 1.0, 0.25 - HALF, 1.7], [2.0, 0.15, 0.1]),
    );
    // the ring's section is 0.35 by 0.4 less 0.15 by 0.1, all in what the blend takes
    let ring = block.takes(
        Blend {
            flat: true,
            size: 2.5,
        },
        EndStyle::RunOn,
    ) - 0.5 * 0.125;
    for (cavity, by_hand) in [(open, None), (round_a_post, Some(ring))] {
        let body = cut(&block.body(), &cavity);
        let picks = [vec![block.lower_edge(&body, -HALF)]];
        let blend = Blend {
            flat: true,
            size: 2.5,
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let take = |ends| {
                let made = blended((block, &body), &picks, blend, ends, proofs);
                let solid = &made.done.body;
                let report = under(proofs, |cx| scx_check::check(solid, cx, Scope::Full));
                assert!(report.unwrap().is_clean(), "{ends:?} {proofs:?}");
                (vol(&body) - vol(solid), stopped(&made))
            };
            let ((before, said), (on, _)) = (take(EndStyle::AsBefore), take(EndStyle::RunOn));
            assert!((before - on).abs() < 1e-6, "{before} for {on}");
            assert!(
                by_hand.is_none_or(|v| (on - v).abs() < 1e-6),
                "{on} for {by_hand:?}"
            );
            assert_eq!(said, 0);
        }
    }
}

/// What is left of a cap is asked on the operation's one allowance too, where a cavity ends in the cap's plane: the
/// stated work is enough, any less ends as spent and never as a blend that stopped, and a stop ends it.
#[test]
fn what_is_left_of_a_cap_is_asked_on_the_one_allowance() {
    let block = Block::of([UPRIGHT, BENT]);
    let blend = Blend {
        flat: true,
        size: 2.5,
    };
    let bend = out(BENT, 1.5, false);
    let holed = |end: f64| {
        let cavity = crate::sc::block([end - 0.5, 0.25 - HALF, 2.05], [0.5, 0.25, 0.35]);
        cut(&block.body(), &cavity)
    };
    let run = |body: &Brep, budget: u64, stopped: bool| -> Result<(Blended, u64), InsertError> {
        let asks = asks(block, &[vec![block.lower_edge(body, -HALF)]], blend);
        let (doc, settings) = (Document::default(), Settings::new().with_budget(budget));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(body, &asks, &BlendOptions::default(), &mut cx)?;
        Ok((made, cx.scratch.charged()))
    };
    let all = u64::MAX / 4;
    let (body, beside) = (holed(bend), holed(bend - 0.01));
    let (made, charged) = run(&body, all, false).unwrap();
    let work = made.done.report.work;
    assert!(work >= charged, "{work} of {charged}");
    // the second region and its Boolean are there only where a face lies in the cap's plane, and are told
    let without = run(&beside, all, false).unwrap().0.done.report.work;
    assert!(work > without, "{work} for {without}");
    let want = vol(&body) - vol(&made.done.body);
    for grant in (0..60).map(|k| work * k / 60).chain(work - 64..=work) {
        match run(&body, grant, false) {
            Ok((made, _)) => {
                assert!(grant + 8 > work, "{grant} of {work}");
                let taken = vol(&body) - vol(&made.done.body);
                assert!((taken - want).abs() < 1e-9, "{grant}: {taken}");
            }
            Err(e) => {
                assert!(grant < work, "{grant} of {work}: {e:?}");
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}");
            }
        }
    }
    let halted = run(&body, all, true).unwrap_err();
    assert_eq!(halted.kind(), ErrorKind::Cancelled);
}

/// A chamfer whose face touches a cavity's corner along a line. Asked to run on it is built. With no style asked the
/// piece past the cap may fail to join there: the blend is built all the same, and then says that it stopped.
#[test]
fn a_chamfer_that_touches_a_cavity_runs_on_or_says_that_it_stopped() {
    let blend = Blend {
        flat: true,
        size: 2.5,
    };
    for (walls, sign) in [([UPRIGHT, BENT], 1.0), ([BENT, UPRIGHT], -1.0)] {
        let block = Block::of(walls);
        let end = out(BENT, 1.5, false);
        for off in [0.0, 0.01, -0.01] {
            let low = if sign > 0.0 {
                end + off - 0.5
            } else {
                -end - off
            };
            let cavity = crate::sc::block([low, 0.5 - HALF, 2.0], [0.5; 3]);
            let body = cut(&block.body(), &cavity);
            let picks = [vec![block.lower_edge(&body, -HALF)]];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("{walls:?} {off} {proofs:?}");
                let take = |ends| {
                    let made = blended((block, &body), &picks, blend, ends, proofs);
                    let solid = &made.done.body;
                    let report = under(proofs, |cx| scx_check::check(solid, cx, Scope::Full));
                    assert!(report.unwrap().is_clean(), "{case} {ends:?}");
                    (vol(&body) - vol(solid), stopped(&made))
                };
                let want = block.takes(blend, EndStyle::RunOn);
                let (on, _) = take(EndStyle::RunOn);
                assert!((on - want).abs() < 1e-6, "{case}: {on} for {want}");
                let (before, said) = take(EndStyle::AsBefore);
                let goes_on = (before - want).abs() < 1e-6;
                assert_eq!(said, usize::from(!goes_on), "{case}: {before}");
            }
        }
    }
}

/// How many ends the blend says it stopped at, a part of the wall left past it.
fn stopped(made: &Blended) -> usize {
    let warnings = made.done.report.warnings.iter();
    warnings
        .filter(|w| matches!(w.kind, WarningKind::BlendStoppedUnderRise { .. }))
        .count()
}

/// A slot between two picked edges, open at the far end and above `high` closed at the bend, so that one face in the
/// caps' plane lies beside both blends. Up to where the run-on itself is refused the old ends stay and the blend says
/// so; from there on both go up the wall, in either order.
#[test]
fn one_face_in_the_plane_of_two_caps_holds_neither_blend_back() {
    let block = Block::of([UPRIGHT, BENT]);
    let bend = out(BENT, 1.5, false);
    for high in [1.65, 2.499_98, 2.5, 2.500_02] {
        let low = crate::sc::block([-30.0, 0.0, -1.0], [60.0, 0.25, 1.0 + high]);
        let up = crate::sc::block([-30.0, 0.0, high - 0.01], [30.0 + bend, 0.25, 6.0 - high]);
        let body = cut(&cut(&block.body(), &low), &up);
        let [a, b] = [0.0, 0.25].map(|y| edge_at(&body, [0.0, y, 0.0]));
        for flat in [true, false] {
            // (a round of 2.5 is refused there by every style)
            if high == 2.499_98 && !flat {
                continue;
            }
            let blend = Blend { flat, size: 2.5 };
            for picks in [[vec![a], vec![b]], [vec![b], vec![a]]] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{high} {blend:?} {picks:?} {proofs:?}");
                    let asks = asks(block, &picks, blend);
                    let run =
                        |ends| under(proofs, |cx| blend_with(&body, &asks, &styled(ends), cx));
                    let made = run(EndStyle::AsBefore).unwrap();
                    let taken = vol(&body) - vol(&made.done.body);
                    let report = under(proofs, |cx| {
                        scx_check::check(&made.done.body, cx, Scope::Full)
                    });
                    assert!(report.unwrap().is_clean(), "{case}");
                    let want = 2.0 * block.takes(blend, EndStyle::RunOn);
                    if high < 2.5 {
                        let refused = run(EndStyle::RunOn).unwrap_err();
                        assert!(matches!(refused, InsertError::RunOn { .. }), "{refused:?}");
                        assert!(taken < want - 1e-3, "{case}: {taken} for {want}");
                        assert_eq!(stopped(&made), 2, "{case}");
                    } else {
                        assert!((taken - want).abs() < 1e-6, "{case}: {taken} for {want}");
                        assert_eq!(stopped(&made), 0, "{case}");
                    }
                }
            }
        }
    }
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
    for flat in [true, false] {
        let blend = Blend { flat, size: 2.5 };
        let run =
            |body: &Brep, budget: u64, stopped: bool| -> Result<(Blended, u64), InsertError> {
                let asks = asks(block, &[vec![block.lower_edge(body, -HALF)]], blend);
                let (doc, settings) = (Document::default(), Settings::new().with_budget(budget));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                if stopped {
                    stop.set();
                }
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = blend_with(body, &asks, &BlendOptions::default(), &mut cx)?;
                Ok((made, cx.scratch.charged()))
            };
        let all = u64::MAX / 4;
        let (made, charged) = run(&body, all, false).unwrap();
        let (taken, want) = (
            vol(&body) - vol(&made.done.body),
            block.takes(blend, EndStyle::RunOn),
        );
        assert!((taken - want).abs() < 1e-6, "{taken} for {want}");
        let work = made.done.report.work;
        // what is stated is enough, and hides nothing of what was charged
        assert!(work >= charged, "{flat}: {work} of {charged}");
        assert!(run(&body, work, false).is_ok(), "{flat}: {work}");
        assert!(run(&holed, all, false).unwrap().0.done.report.work > work);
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
}
