// Written for solidcorex. Apache-2.0.
//! Row `PF6873`: two curved faces that meet along a shared edge.
//!
//! The edge is the arch `(10 u, 0, h)`, `h = 2 high u (1 - u)`. The sheet is
//! `(10 u, -4 v, h + lift v^2)`, and the wall `(10 u, -w(t), h + g(t) - low)` over the sheet's side
//! of the edge, `w` and `g` polynomials of `t` that are 0 at 0 ([`Bend`]). The two have the same `x`
//! and so the same `h`: they meet where `g(t) - low` is the sheet's lift at `y = -w(t)`,
//! `lift (w / 4)^2`, all along a line of `u`. That difference, [`over`], says where a wall crosses,
//! by its sign alone.

#![allow(missing_docs, clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId, VertexId};
use scx_check::{faces_cross, faces_cross_pairs};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::math::Affine;

use crate::faces_cross_flat_net::{Leaf, Sewing, along, clear, crossed, each_place, stating};

/// The arch's middle control height, the sheet's lift, and how far the whole wall lies under the
/// edge it is on.
#[derive(Clone, Copy)]
struct Bend {
    high: f64,
    lift: f64,
    low: f64,
    /// How much steeper the wall leaves the edge, over its `y`, at the edge's start; twice that at
    /// its end.
    lean: f64,
}

const BEND: Bend = Bend {
    high: 2.0,
    lift: 0.5,
    low: 0.0,
    lean: 0.0,
};
/// A low arch, a sheet with no lift, and a wall half the resolution under its edge.
const SUNK: Bend = Bend {
    high: 0.0005,
    lift: 0.0,
    low: 5e-6,
    lean: 0.0,
};

/// A wall's `y` and height over the edge at its control points across it, after the first (0, 0).
pub(crate) type Wall = &'static [[f64; 2]];

/// Off the sheet at 45 degrees and on up.
const CLEAR: Wall = &[[-0.5, 0.5], [-1.0, 2.0]];
/// Starts down under the sheet and comes up through it about half a millimetre in.
pub(crate) const THROUGH: Wall = &[[-0.5, -0.5], [-1.0, 1.0]];
/// `y = -0.2 t`, `g = -0.04 t + 10 t^2`: comes up through the sheet `8e-4` from the edge, 80 times
/// the resolution.
const HAIR: Wall = &[[-0.1, -0.02], [-0.2, 9.96]];
/// Up, over, and down through the sheet it stands on: a hook.
const HOOK: Wall = &[[0.0, 4.0], [-3.0, 4.0], [-3.0, -3.0]];
/// The same hook, its tip short of the sheet.
const SHORT_HOOK: Wall = &[[0.0, 4.0], [-3.0, 4.0], [-3.0, 1.0]];

/// How far the wall is over the sheet at `t`, both read at the wall's `y`.
fn over(wall: Wall, t: f64) -> f64 {
    above(BEND, wall, t)
}

fn above(Bend { lift, low, .. }: Bend, wall: Wall, t: f64) -> f64 {
    let mut p: Vec<[f64; 2]> = core::iter::once([0.0; 2])
        .chain(wall.iter().copied())
        .collect();
    while p.len() > 1 {
        p = p
            .windows(2)
            .map(|q| [0, 1].map(|k| q[0][k] + t * (q[1][k] - q[0][k])))
            .collect();
    }
    let v = p[0][0] / 4.0;
    p[0][1] - low - lift * v * v
}

/// The sheet's point.
fn sheet(Bend { high, lift, .. }: Bend, [u, v]: [f64; 2]) -> [f64; 3] {
    [
        10.0 * u,
        -4.0 * v,
        2.0 * high * u * (1.0 - u) + lift * v * v,
    ]
}

/// The control points of the sheet's curve over the chart's segment from `a` to `b`, along either
/// of its axes: a parabola through both ends and the middle.
fn arc(bend: Bend, a: [f64; 2], b: [f64; 2]) -> [[f64; 3]; 3] {
    let m = [0, 1].map(|k| 0.5 * (a[k] + b[k]));
    let (p, m, q) = (sheet(bend, a), sheet(bend, m), sheet(bend, b));
    [p, [0, 1, 2].map(|k| 2.0 * m[k] - 0.5 * (p[k] + q[k])), q]
}

/// The sheet trimmed to the loop `round` of its chart, from (0, 0) to (1, 0) along the shared edge
/// and on by segments along its axes; and the wall.
pub(crate) fn body(round: &[[f64; 2]], wall: Wall, m: &Affine, turned_round: bool) -> Brep {
    bent(BEND, round, wall, m, turned_round)
}

fn bent(bend: Bend, round: &[[f64; 2]], wall: Wall, m: &Affine, turned_round: bool) -> Brep {
    let mut s = Sewing::new(m);
    let corners: Vec<VertexId> = round.iter().map(|&p| s.vertex(sheet(bend, p))).collect();
    let sides = round.len();
    let mut uses = Vec::new();
    for i in 0..sides {
        let k = (i + 1) % sides;
        let (p, q) = (round[i], round[k]);
        let edge = s.bezier(&arc(bend, p, q), [corners[i], corners[k]]);
        uses.push((edge, Sense::Forward, along(p, [q[0] - p[0], q[1] - p[1]])));
    }
    let shared = uses[0].0;
    let grid = [0.0, 0.5, 1.0].map(|u| {
        // Along `v` the sheet is a parabola at every control point of `u`.
        let h = if u == 0.5 { bend.high } else { 0.0 };
        [[0.0, h], [-2.0, h], [-4.0, h + bend.lift]].map(|[y, z]| [10.0 * u, y, z])
    });
    let sheet: Leaf = ([2, 2], grid.concat(), None, uses);

    let across = |u: f64, h: f64| -> Vec<[f64; 3]> {
        core::iter::once([0.0; 2])
            .chain(wall.iter().copied())
            .map(|[y, g]| {
                [
                    10.0 * u,
                    y,
                    h + g - bend.low + y.abs() * bend.lean * (1.0 + u),
                ]
            })
            .collect()
    };
    // Its sides start on the edge's ends, not under them.
    let side = |c: &[[f64; 3]]| {
        let mut c = c.to_vec();
        c[0][2] = 0.0;
        c
    };
    // The wall's chart runs back along `x`, so that its loop goes the edge the other way.
    let columns = [across(1.0, 0.0), across(0.5, bend.high), across(0.0, 0.0)];
    let top: Vec<_> = columns.iter().rev().map(|c| c[wall.len()]).collect();
    let far = [top[0], top[2]].map(|p| s.vertex(p));
    let (left, right) = (
        s.bezier(&side(&columns[2]), [corners[0], far[0]]),
        s.bezier(&side(&columns[0]), [corners[1], far[1]]),
    );
    let top = s.bezier(&top, far);
    let uses = vec![
        (shared, Sense::Reversed, along([1.0, 0.0], [-1.0, 0.0])),
        (left, Sense::Forward, along([1.0, 0.0], [0.0, 1.0])),
        (top, Sense::Forward, along([1.0, 1.0], [-1.0, 0.0])),
        (right, Sense::Reversed, along([0.0, 0.0], [0.0, 1.0])),
    ];
    s.body(
        vec![sheet, ([2, wall.len()], columns.concat(), None, uses)],
        turned_round,
    )
}

/// The sheet's whole chart.
pub(crate) const WHOLE: &[[f64; 2]] = &[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];

#[test]
fn a_curved_wall_off_a_curved_sheet_is_clear_in_few_units() {
    assert!((1..=100).all(|i| over(CLEAR, f64::from(i) / 100.0) > 0.0));
    each_place(
        |m, round| body(WHOLE, CLEAR, m, round),
        |name, f| {
            clear(name, f);
            assert!(f.spent.work < 1_000, "{name}: {}", f.spent.work);
        },
    );
}

#[test]
fn a_curved_wall_that_comes_back_through_the_sheet_crosses_it() {
    assert!(over(THROUGH, 1e-3) < 0.0 && over(THROUGH, 1.0) > 0.0);
    each_place(|m, round| body(WHOLE, THROUGH, m, round), crossed);
}

/// The proof does not clear the wall that comes back a hair from the edge. Whether the search then
/// finds that crossing is its own: in some places it stops unresolved beside the edge, and says so.
#[test]
fn a_curved_wall_that_comes_back_a_hair_from_the_edge_is_not_clear() {
    assert!(over(HAIR, 1e-3) < 0.0 && over(HAIR, 1.0) > 0.0);
    each_place(
        |m, round| body(WHOLE, HAIR, m, round),
        |name, f| {
            assert!(
                !f.list.is_empty() || !f.undecided.is_empty(),
                "{name}: {f:?}"
            );
        },
    );
}

/// The wall rises at 0.1 from half the resolution under the edge and comes up through the sheet at
/// `y = -5e-5`, five times the resolution from the edge. Its gap there is within the resolution, so
/// the body is good with no record of it and with one that states less: neither may be taken for
/// the gap.
#[test]
fn a_curved_wall_half_the_resolution_under_its_edge_crosses_the_sheet_whatever_its_records_say() {
    const RISE: Wall = &[[-1.0, 0.1]];
    assert!(above(SUNK, RISE, 4e-5) < 0.0 && above(SUNK, RISE, 6e-5) > 0.0);
    // The first edge made is the shared one.
    let shared = EdgeId::from_raw(0);
    for mm in [None, Some(1e-9), Some(1e-6), Some(5.1e-6)] {
        each_place(
            |m, round| stating(&bent(SUNK, WHOLE, RISE, m, round), shared, mm),
            |name, f| crossed(&format!("{mm:?}, {name}"), f),
        );
    }
}

/// The hook's tip lies under the sheet and its bend over it, well inside both faces: it goes
/// through. The short hook stays over the sheet all the way.
#[test]
fn a_hook_through_its_own_sheet_crosses_it_and_one_short_of_it_is_clear() {
    assert!(over(HOOK, 0.5) > 1.0 && over(HOOK, 1.0) < -1.0);
    each_place(|m, round| body(WHOLE, HOOK, m, round), crossed);
    assert!((1..=100).all(|i| over(SHORT_HOOK, f64::from(i) / 100.0) > 0.0));
    each_place(|m, round| body(WHOLE, SHORT_HOOK, m, round), clear);
}

/// `THROUGH` meets the sheet along one line of its chart. Trimmed off short of that line the
/// sheet is clear of the wall. Cut by a notch over the line but for its last twentieth, it is
/// crossed there.
#[test]
fn a_sheet_trimmed_off_the_crossing_is_clear_and_one_notched_over_most_of_it_is_crossed() {
    // The crossing's `v`, `y / -4`, between the readings.
    let v = |t: f64| t / 4.0;
    assert!(over(THROUGH, 0.48) < 0.0 && over(THROUGH, 0.53) > 0.0);
    let (low, high) = (v(0.4), v(0.6));
    let short: &[[f64; 2]] = &[[0.0, 0.0], [1.0, 0.0], [1.0, low], [0.0, low]];
    each_place(|m, round| body(short, THROUGH, m, round), clear);
    let notched: &[[f64; 2]] = &[
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, low],
        [0.05, low],
        [0.05, high],
        [1.0, high],
        [1.0, 1.0],
        [0.0, 1.0],
    ];
    each_place(|m, round| body(notched, THROUGH, m, round), crossed);
}

/// 100 m from the origin a wall leaves its sheet, by 1.72e-5 at the edge's start and twice that at
/// its end, on the sheet's own side and on the other. Both faces stand over the edge by the same
/// square of the way from it, the wall by `lean (1 + u)` times that way more, so on the one side
/// they part and on the other they have no `y` in common. The proof clears the pair; turned away
/// from it for the rounding of such points, the first wall's was left open at this grant.
#[test]
fn a_shallow_curved_joint_far_from_the_origin_is_clear_in_few_units() {
    const X: f64 = 1e5;
    let lean = 0.97 * 8.0 * f64::EPSILON * X / 1e-5;
    let bend = Bend {
        high: 0.0,
        lift: 1e-4,
        low: 0.0,
        lean,
    };
    let far = Affine::translation(scx_num::vector3d::Vec3::new(X, 0.0, 0.0));
    let walls: [Wall; 2] = [&[[-1.0, 0.0], [-2.0, 2.5e-5]], &[[1.0, 0.0], [2.0, 2.5e-5]]];
    for wall in walls {
        for turned_round in [false, true] {
            let b = bent(bend, WHOLE, wall, &far, turned_round);
            let doc = Document::with_resolution(b.resolution());
            let settings = Settings::new()
                .with_proofs(Proofs::Prove)
                .with_budget(5_000);
            let (mut scratch, stop) = (Scratch::default(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let found = faces_cross(&b, &mut cx).unwrap();
            let name = format!("{wall:?}, turned round {turned_round}");
            clear(&name, &found);
            assert!(found.spent.work < 1_000, "{name}: {}", found.spent.work);
        }
    }
}

/// Under any budget the pair is clear only where it is proved, and one that crosses is found or
/// left undecided; the least budget that clears the clear pair clears it, and one unit less does
/// not.
#[test]
fn a_budget_that_runs_out_clears_nothing() {
    let pair = [(FaceId::from_raw(0), FaceId::from_raw(1))];
    let asked = |b: &Brep, units: u64| {
        let mut budget = Budget::new(units);
        faces_cross_pairs(b, &pair, &mut budget, &Stop::new()).unwrap()
    };
    for turned_round in [false, true] {
        let b = body(WHOLE, CLEAR, &Affine::IDENTITY, turned_round);
        let least = (0..4_000).find(|&n| {
            let (list, open) = asked(&b, n);
            assert!(list.is_empty(), "{n}: {list:?}");
            open.is_empty()
        });
        assert!(least.is_some_and(|n| n > 0), "{least:?}");
        let b = body(WHOLE, HOOK, &Affine::IDENTITY, turned_round);
        for n in (0..12).map(|k| 1_u64 << k) {
            let (list, open) = asked(&b, n);
            assert!(!list.is_empty() || !open.is_empty(), "{n}");
        }
    }
}
