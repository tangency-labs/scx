// Written for solidcorex. Apache-2.0.
//! Which of the asks each edge of the filled part goes with (row `PF7443`): the edges the picks
//! were found on, and those the blend runs on along within the columns.
//!
//! An edge nobody picked goes with the picks whose blend reaches it, never with one that only
//! stands in the same ask, and whatever the order of the asks. The walk from an edge a pick was
//! found on takes tangent continuations only, each added edge with its middle inside a column (one
//! point, not the whole edge), and stops at every other edge a pick was found on. Where the walks of
//! several picks reach one edge, those picks must ask the same of it: one size, and the same setback
//! and turn rule along the edge.

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{ChainWalk, PointClass};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, RegionId, VertexId};
use scx_num::units::Length;

use super::{BESIDE_MIDDLE, Meter, Step, TURN_OVER_ANGLE, constant};
use crate::insert::{InsertError, OverOpeningWhy};
use crate::round_into_wall::vertex_near;
use crate::{BlendAsk, BlendOptions, EdgeTurn, SetBack, TurnChoice};

/// The edges run on along within the `columns`, each with every pick it goes on from, in the
/// order they are reached. `found_by` has the edges of the part `filled` the picks were found on,
/// each with its pick. `None` where an edge would go with picks that do not ask the same of it,
/// or where a pick is of no ask.
///
/// No body is known where two picks reach one added edge: a filling carries a pick's own line on
/// to the piece past the opening, and those join to one edge, which both picks are found on. The
/// geometry is not proved to rule it out, so it is settled here.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn run_on(
    filled: &Brep,
    groups: &[BlendAsk],
    opts: &BlendOptions,
    found_by: &[(EdgeId, EdgeId)],
    columns: &[Brep],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Vec<(EdgeId, EdgeId)>> {
    let group_of: BTreeMap<EdgeId, usize> = groups
        .iter()
        .enumerate()
        .flat_map(|(g, a)| a.edges.iter().map(move |e| (*e, g)))
        .collect();
    // the picks each edge was found by, in the order found; one edge takes one size
    let mut direct: Vec<EdgeId> = Vec::new();
    let mut picks_on: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    for (e, pick) in found_by {
        let picks = picks_on.entry(*e).or_default();
        if picks.is_empty() {
            direct.push(*e);
        }
        let Some(g) = group_of.get(pick) else {
            return Ok(None);
        };
        // each pick there is of the first one's ask, or this would have ended
        if picks.first().is_some_and(|p| group_of.get(p) != Some(g)) {
            return Ok(None);
        }
        picks.push(*pick);
    }
    let angles = scx_bodyq::ChainAngles {
        join: TURN_OVER_ANGLE,
        smooth: TURN_OVER_ANGLE,
        stop_where_creases_close: false,
    };
    // one walk for every found edge: the edges it stops at are read once
    let mut walk = match ChainWalk::new(filled, &direct, angles) {
        Ok(w) => w,
        Err(e) => return m.failed(e.kind(), || OverOpeningWhy::Bodyq(e), cx),
    };
    m.charge(walk.read(), cx)?;
    // every claim on each added edge, before any is given away
    let mut added: Vec<EdgeId> = Vec::new();
    let mut claims: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    let mut within: BTreeMap<EdgeId, bool> = BTreeMap::new();
    for &from in &direct {
        let mut reached = vec![from];
        let mut seen = BTreeSet::from([from]);
        let mut next = 0;
        while let Some(&e) = reached.get(next) {
            next += 1;
            if cx.stop.is_set() {
                return Err(InsertError::Stopped);
            }
            let (used, read) = (m.budget.used(), walk.read());
            let on = walk.on_from(e, &seen, &mut m.budget, cx.stop);
            cx.scratch
                .note_charged(m.budget.used().saturating_sub(used));
            m.charge(walk.read().saturating_sub(read), cx)?;
            let on = match on {
                Ok(on) => on.edges,
                Err(e) => return m.failed(e.kind(), || OverOpeningWhy::Bodyq(e), cx),
            };
            // an edge outside the columns is not run on through either: what lies past it is
            // reached, if at all, by another way
            for f in on {
                seen.insert(f);
                let held = if let Some(held) = within.get(&f) {
                    *held
                } else {
                    let held = in_columns(filled, f, columns, m, cx)?;
                    within.insert(f, held);
                    held
                };
                if held {
                    reached.push(f);
                }
            }
        }
        for e in reached.into_iter().skip(1) {
            let by = claims.entry(e).or_default();
            if by.is_empty() {
                added.push(e);
            }
            for pick in picks_on.get(&from).into_iter().flatten() {
                if !by.contains(pick) {
                    by.push(*pick);
                }
            }
        }
    }
    let mut out = Vec::new();
    for e in added {
        let by = claims.remove(&e).unwrap_or_default();
        let Some(first) = by.first() else { continue };
        let runs = |p: &EdgeId| {
            let group = group_of.get(p).and_then(|g| groups.get(*g));
            group.is_some_and(|a| constant(&a.size).is_some())
        };
        // a size that varies, or has two distances, is not run on
        if !by.iter().any(runs) {
            continue;
        }
        let asked = |p: &EdgeId| (group_of.get(p), along(opts, *p));
        if by.iter().any(|p| asked(p) != asked(first)) {
            return Ok(None);
        }
        out.extend(by.into_iter().map(|p| (e, p)));
    }
    Ok(Some(out))
}

/// What the options ask all along `pick`, and so of every edge that goes with it: its setbacks,
/// and its turn rules with their groups.
#[allow(clippy::type_complexity)]
fn along(opts: &BlendOptions, pick: EdgeId) -> (Vec<Length>, Vec<(TurnChoice, u32)>) {
    let back = opts.setbacks.iter();
    let turns = opts.edge_turns.iter();
    (
        back.filter(|s| s.edge == pick && s.vertex.is_none())
            .map(|s| s.distance)
            .collect(),
        turns
            .filter(|t| t.edge == pick && t.vertex.is_none())
            .map(|t| (t.turn, t.group))
            .collect(),
    )
}

/// `opts` with what they ask all along a pick asked at that pick's own ends instead, where the
/// pick was found on one edge of the part `filled` with another pick: that edge ends at the
/// corners of both, and a setback or a turn rule along one piece says nothing of the other's
/// corner. An end at the opening is no corner of the filled part, and nothing is asked there.
pub(super) fn at_own_ends(
    body: &Brep,
    filled: &Brep,
    opts: &BlendOptions,
    found_by: &[(EdgeId, EdgeId)],
    tolerance: f64,
) -> BlendOptions {
    // the pick's ends that are ends of an edge it shares; `None` where it shares none
    let own = |pick: EdgeId| -> Option<Vec<VertexId>> {
        let on = |(e, p): &(EdgeId, EdgeId)| (*p == pick).then_some(*e);
        let edges: Vec<EdgeId> = found_by.iter().filter_map(on).collect();
        let shared = |(e, p): &(EdgeId, EdgeId)| *p != pick && edges.contains(e);
        if !found_by.iter().any(shared) {
            return None;
        }
        let far: Vec<VertexId> = edges
            .iter()
            .filter_map(|e| filled.edge(*e))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        let ends = body.edge(pick).into_iter().flat_map(scx_brep::Edge::ends);
        Some(
            ends.filter(|v| {
                body.vertex(*v)
                    .and_then(|v| vertex_near(filled, v.point(), tolerance))
                    .is_some_and(|v| far.contains(&v))
            })
            .collect(),
        )
    };
    let mut out = opts.clone();
    out.setbacks = Vec::with_capacity(opts.setbacks.len());
    for s in &opts.setbacks {
        match own(s.edge).filter(|_| s.vertex.is_none()) {
            Some(ends) => out.setbacks.extend(ends.into_iter().map(|v| SetBack {
                vertex: Some(v),
                ..*s
            })),
            None => out.setbacks.push(*s),
        }
    }
    out.edge_turns = Vec::with_capacity(opts.edge_turns.len());
    for t in &opts.edge_turns {
        match own(t.edge).filter(|_| t.vertex.is_none()) {
            Some(ends) => out.edge_turns.extend(ends.into_iter().map(|v| EdgeTurn {
                vertex: Some(v),
                ..*t
            })),
            None => out.edge_turns.push(*t),
        }
    }
    out
}

/// Whether the edge `e` lies in one of the `columns`, told at its middle. Where that lies on a column's
/// side, as where a pocket's straight side touches a round foot, places to both sides of it tell: it is
/// in the column where both are.
///
/// # Errors
///
/// A spent budget or a stop.
fn in_columns(
    body: &Brep,
    e: EdgeId,
    columns: &[Brep],
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(scx_brep::EdgeShape::Curve { curve, interval }) =
        body.edge(e).map(scx_brep::Edge::shape)
    else {
        return Ok(false);
    };
    let at = |part: f64| curve.point(interval.evaluate(part));
    for col in columns {
        for [one, two] in std::iter::once([0.5; 2]).chain(BESIDE_MIDDLE) {
            let class = m.class(col, at(one), cx)?;
            let other = if one < two {
                m.class(col, at(two), cx)?
            } else {
                class
            };
            let inside = |c: Option<PointClass>| matches!(c, Some(PointClass::In(r)) if r != RegionId::OUTSIDE);
            if inside(class) && inside(other) {
                return Ok(true);
            }
            let outside =
                |c: Option<PointClass>| matches!(c, None | Some(PointClass::In(RegionId::OUTSIDE)));
            if outside(class) || outside(other) {
                break;
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_planar::Segment;

    use super::*;
    use crate::Size;
    use crate::past_opening::tests::in_cx;
    use crate::past_opening::{edge_middle, prism};
    use crate::round_into_wall::{Pick, carried};

    /// The block 40 x 30 x 10 with the corner at (40, 0) rounded by 10, and columns that hold the
    /// middle of the rounded edge of its top, and of the straight one at x 40.
    fn rounded(cx: &mut Cx<'_>) -> (Brep, [Brep; 2]) {
        let p = Point2::new;
        let line = Segment::line;
        let outline = vec![
            line(p(0.0, 0.0), p(30.0, 0.0)),
            Segment::arc(p(30.0, 10.0), p(30.0, 0.0), p(40.0, 10.0), Sense::Forward),
            line(p(40.0, 10.0), p(40.0, 30.0)),
            line(p(40.0, 30.0), p(0.0, 30.0)),
            line(p(0.0, 30.0), p(0.0, 0.0)),
        ];
        let body = prism(&Frame::WORLD, outline, Vec::new(), [0.0, 10.0], cx);
        let mut column = |[x, y]: [f64; 2]| {
            let at = [[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]];
            let at = at.map(|[a, b]| p(x + a, y + b));
            let next = at.iter().cycle().skip(1);
            let outline = at.iter().zip(next).map(|(a, b)| line(*a, *b)).collect();
            prism(&Frame::WORLD, outline, Vec::new(), [5.0, 15.0], cx)
                .unwrap()
                .unwrap()
        };
        let columns = [column([37.0, 3.0]), column([40.0, 20.0])];
        (body.unwrap().unwrap(), columns)
    }

    fn at(body: &Brep, [x, y, z]: [f64; 3]) -> EdgeId {
        let p = Point3::new(x, y, z);
        let near = |e: &EdgeId| edge_middle(body, *e).is_some_and(|m| m.distance(p) < 1e-6);
        body.edges().map(scx_brep::Edge::id).find(near).unwrap()
    }

    fn ask(edges: &[EdgeId], size: f64) -> BlendAsk {
        BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(size)),
            section: scx_surface::blend::Section::Circle,
        }
    }

    /// A rounded edge between two picks goes with both or, where they do not ask the same of it,
    /// with none; and never with a pick of the same size elsewhere. No order of the picks or of
    /// the asks changes that.
    #[test]
    fn an_added_edge_goes_with_the_picks_that_reach_it() {
        in_cx(|cx| {
            let (body, [column, past]) = rounded(cx);
            let turned = 10.0 * core::f64::consts::FRAC_1_SQRT_2;
            let [a, c, b, far] = [
                [15.0, 0.0, 10.0],
                [30.0 + turned, 10.0 - turned, 10.0],
                [40.0, 20.0, 10.0],
                [15.0, 0.0, 0.0],
            ]
            .map(|p| at(&body, p));
            let back = |edge, distance| SetBack {
                edge,
                vertex: None,
                distance: Length::from_mm(distance),
            };
            let with = |setbacks: Vec<SetBack>| BlendOptions {
                setbacks,
                ..BlendOptions::default()
            };
            let turn = |edge, turn| BlendOptions {
                edge_turns: vec![EdgeTurn {
                    edge,
                    turn,
                    group: 1,
                    vertex: None,
                }],
                ..BlendOptions::default()
            };
            let start = body
                .edge(a)
                .unwrap()
                .ends()
                .into_iter()
                .find(|v| body.vertex(*v).unwrap().point().x < 1.0);
            let plain = BlendOptions::default();
            let one = |picks: &[EdgeId]| vec![ask(picks, 1.0)];
            let two = |p, q| vec![ask(&[p], 1.0), ask(&[q], 2.0)];
            let both = Some(vec![(c, a), (c, b)]);
            for (case, asks, opts, column, want) in [
                ("one size", one(&[a, b]), &plain, &column, both.clone()),
                ("two sizes", two(a, b), &plain, &column, None),
                (
                    "one setback along both",
                    one(&[a, b]),
                    &with(vec![back(a, 3.0), back(b, 3.0)]),
                    &column,
                    both.clone(),
                ),
                (
                    "a setback along one",
                    one(&[a, b]),
                    &with(vec![back(a, 3.0)]),
                    &column,
                    None,
                ),
                (
                    "a setback at one's far end",
                    one(&[a, b]),
                    &with(vec![SetBack {
                        vertex: start,
                        ..back(a, 3.0)
                    }]),
                    &column,
                    both,
                ),
                (
                    "a turn rule along one",
                    one(&[a, b]),
                    &turn(b, TurnChoice::Mitre),
                    &column,
                    None,
                ),
                (
                    "a pick elsewhere of the size",
                    one(&[a, far]),
                    &with(vec![back(far, 3.0)]),
                    &column,
                    Some(vec![(c, a)]),
                ),
                (
                    "a pick elsewhere of another size",
                    two(a, far),
                    &plain,
                    &column,
                    Some(vec![(c, a)]),
                ),
                (
                    "only by way of an edge outside",
                    one(&[a]),
                    &plain,
                    &past,
                    Some(Vec::new()),
                ),
            ] {
                let columns = std::slice::from_ref(column);
                for turned in 0..4 {
                    let mut asks = asks.clone();
                    if turned & 1 == 1 {
                        asks.reverse();
                        for a in &mut asks {
                            a.edges.reverse();
                        }
                    }
                    let mut found: Vec<_> = asks
                        .iter()
                        .flat_map(|a| a.edges.iter().map(|e| (*e, *e)))
                        .collect();
                    if turned & 2 == 2 {
                        found.reverse();
                    }
                    let mut m = Meter::new(cx, 0, true, None).unwrap();
                    let got = run_on(&body, &asks, opts, &found, columns, &mut m, cx).unwrap();
                    let got = got.map(|mut g| {
                        g.sort_unstable();
                        g
                    });
                    let want = want.clone().map(|mut w| {
                        w.sort_unstable();
                        w
                    });
                    assert_eq!(got, want, "{case}, order {turned}");
                }
            }
        });
    }

    /// One edge two picks are found on takes one size.
    #[test]
    fn an_edge_of_two_picks_takes_one_size() {
        in_cx(|cx| {
            let (body, _) = rounded(cx);
            let [a, b] = [[15.0, 0.0, 10.0], [40.0, 20.0, 10.0]].map(|p| at(&body, p));
            let opts = BlendOptions::default();
            for (sizes, want) in [([1.0, 1.0], true), ([1.0, 2.0], false), ([2.0, 1.0], false)] {
                let asks = super::super::joined_asks(&[ask(&[a], sizes[0]), ask(&[b], sizes[1])]);
                for found in [[(a, a), (a, b)], [(a, b), (a, a)]] {
                    let mut m = Meter::new(cx, 0, true, None).unwrap();
                    let got = run_on(&body, &asks, &opts, &found, &[], &mut m, cx).unwrap();
                    assert_eq!(got.is_some(), want, "{sizes:?}");
                }
            }
        });
    }

    /// The middles of the top edges of [`round_about`], in order round it: the pick A, then arcs
    /// and sides in turn, and E last, square to A at (0, 0).
    const AROUND: [[f64; 2]; 8] = {
        let t = 10.0 * core::f64::consts::FRAC_1_SQRT_2;
        [
            [15.0, 0.0],
            [30.0 + t, 10.0 - t],
            [40.0, 15.0],
            [30.0 + t, 20.0 + t],
            [20.0, 30.0],
            [10.0 - t, 20.0 + t],
            [0.0, 10.0],
            [10.0 - t, 10.0 - t],
        ]
    };

    /// The block 40 x 30 x 10 with its corners rounded by 10, the one at (0, 0) only where
    /// `closed`; `turned` over in x. Its top edges as [`AROUND`] has them, and a column 4 wide
    /// about the middle of each.
    fn round_about(closed: bool, turned: bool, cx: &mut Cx<'_>) -> (Brep, Vec<EdgeId>, Vec<Brep>) {
        let p = |x: f64, y: f64| Point2::new(if turned { 40.0 - x } else { x }, y);
        let line = |a: [f64; 2], b: [f64; 2]| {
            let (a, b) = (p(a[0], a[1]), p(b[0], b[1]));
            if turned {
                Segment::line(b, a)
            } else {
                Segment::line(a, b)
            }
        };
        let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2]| {
            let (c, a, b) = (p(c[0], c[1]), p(a[0], a[1]), p(b[0], b[1]));
            let (a, b) = if turned { (b, a) } else { (a, b) };
            Segment::arc(c, a, b, Sense::Forward)
        };
        let near = if closed { 10.0 } else { 0.0 };
        let mut outline = vec![
            line([near, 0.0], [30.0, 0.0]),
            arc([30.0, 10.0], [30.0, 0.0], [40.0, 10.0]),
            line([40.0, 10.0], [40.0, 20.0]),
            arc([30.0, 20.0], [40.0, 20.0], [30.0, 30.0]),
            line([30.0, 30.0], [10.0, 30.0]),
            arc([10.0, 20.0], [10.0, 30.0], [0.0, 20.0]),
            line([0.0, 20.0], [0.0, near]),
        ];
        if closed {
            outline.push(arc([10.0, 10.0], [0.0, 10.0], [10.0, 0.0]));
        }
        if turned {
            outline.reverse();
        }
        let body = prism(&Frame::WORLD, outline, Vec::new(), [0.0, 10.0], cx);
        let body = body.unwrap().unwrap();
        let mut mids = AROUND[..if closed { 8 } else { 7 }].to_vec();
        if closed {
            mids[0] = [20.0, 0.0];
            mids[6] = [0.0, 15.0];
        }
        let mut edges = Vec::new();
        let mut columns = Vec::new();
        for [x, y] in mids {
            let q = p(x, y);
            edges.push(at(&body, [q.x, q.y, 10.0]));
            let ring = [[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]];
            let ring = ring.map(|[a, b]| Point2::new(q.x + a, q.y + b));
            let next = ring.iter().cycle().skip(1);
            let outline = ring.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
            let made = prism(
                &Frame::WORLD,
                outline.collect(),
                Vec::new(),
                [5.0, 15.0],
                cx,
            );
            columns.push(made.unwrap().unwrap());
        }
        (body, edges, columns)
    }

    /// A pick runs on only by a tangent way whose every added edge has its middle inside a column: not
    /// round the rest of the rim and back to an edge that meets it square, though that edge is in a column
    /// and shares its corner. In both turnings of the body, whichever way round, and over any
    /// number of columns.
    #[test]
    fn an_edge_is_reached_only_by_a_tangent_way_inside_the_columns() {
        in_cx(|cx| {
            for (closed, picks, inside, want) in [
                // the square corner at (0, 0), between 0 and 6
                (false, &[0][..], &[6][..], &[][..]),
                (false, &[0, 4], &[6], &[]),
                (false, &[6], &[0], &[]),
                (false, &[0], &[1, 6], &[(1, 0)]),
                (
                    false,
                    &[0],
                    &[1, 2, 3, 4, 6],
                    &[(1, 0), (2, 0), (3, 0), (4, 0)],
                ),
                (false, &[4], &[1, 5, 6], &[(5, 4), (6, 4)]),
                (false, &[4], &[2, 3, 5], &[(2, 4), (3, 4), (5, 4)]),
                (
                    false,
                    &[0],
                    &[1, 2, 3, 4, 5, 6],
                    &[(1, 0), (2, 0), (3, 0), (4, 0), (5, 0), (6, 0)],
                ),
                (
                    false,
                    &[0, 4],
                    &[1, 2, 3, 5, 6],
                    &[
                        (1, 0),
                        (1, 4),
                        (2, 0),
                        (2, 4),
                        (3, 0),
                        (3, 4),
                        (5, 4),
                        (6, 4),
                    ],
                ),
                // the rim closed: both ways round to the edge outside
                (true, &[0], &[1, 2, 7, 6], &[(1, 0), (2, 0), (6, 0), (7, 0)]),
                (true, &[0], &[6], &[]),
                (
                    true,
                    &[0],
                    &[1, 2, 3, 4, 5, 6, 7],
                    &[(1, 0), (2, 0), (3, 0), (4, 0), (5, 0), (6, 0), (7, 0)],
                ),
                (
                    true,
                    &[0, 4],
                    &[1, 2, 5, 7],
                    &[(1, 0), (2, 0), (5, 4), (7, 0)],
                ),
            ] {
                for turned in [false, true] {
                    let (body, edges, all) = round_about(closed, turned, cx);
                    let mut order: Vec<usize> = picks.to_vec();
                    let mut held: Vec<Brep> = inside.iter().map(|i| all[*i].clone()).collect();
                    for back in [false, true] {
                        if back {
                            order.reverse();
                            held.reverse();
                        }
                        let on: Vec<EdgeId> = order.iter().map(|i| edges[*i]).collect();
                        let found: Vec<_> = on.iter().map(|e| (*e, *e)).collect();
                        let mut m = Meter::new(cx, 0, true, None).unwrap();
                        let opts = BlendOptions::default();
                        let got = run_on(&body, &[ask(&on, 1.0)], &opts, &found, &held, &mut m, cx);
                        let mut got = got.unwrap().unwrap();
                        got.sort_unstable();
                        let mut want: Vec<_> =
                            want.iter().map(|&(e, p)| (edges[e], edges[p])).collect();
                        want.sort_unstable();
                        let case = format!("closed {closed}, {picks:?} with {inside:?}");
                        assert_eq!(got, want, "{case}, turned {turned}, back {back}");
                    }
                }
            }
        });
    }

    /// The walks' work grows with the found edges, not with their square: each found edge read
    /// once as one to stop at, and the three edges at each of its ends (its own among them).
    #[test]
    fn a_thousand_found_edges_are_walked_in_proportion() {
        in_cx(|cx| {
            let sides = 512;
            let corner = |i: u32| {
                let a = core::f64::consts::TAU * f64::from(i % sides) / f64::from(sides);
                Point2::new(100.0 * fmath::cos(a), 100.0 * fmath::sin(a))
            };
            let outline = (0..sides).map(|i| Segment::line(corner(i), corner(i + 1)));
            let body = prism(
                &Frame::WORLD,
                outline.collect(),
                Vec::new(),
                [0.0, 10.0],
                cx,
            );
            let body = body.unwrap().unwrap();
            let rims: Vec<EdgeId> = body
                .edges()
                .filter(|e| {
                    let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point().z);
                    (a - b).abs() < 1.0
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(rims.len(), 1024);
            let found: Vec<_> = rims.iter().map(|e| (*e, *e)).collect();
            let opts = BlendOptions::default();
            let mut m = Meter::new(cx, 0, true, None).unwrap();
            let got = run_on(&body, &[ask(&rims, 1.0)], &opts, &found, &[], &mut m, cx);
            assert_eq!(got.unwrap(), Some(Vec::new()));
            assert_eq!(m.used(), 1024 * (1 + 2 * 3));
            // and it stops when told to
            cx.stop.set();
            let got = run_on(&body, &[ask(&rims, 1.0)], &opts, &found, &[], &mut m, cx);
            assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        });
    }

    /// What two picks ask alike of the edge between them is asked of it once.
    #[test]
    fn an_edge_of_two_picks_is_asked_once() {
        in_cx(|cx| {
            let (body, edges, all) = round_about(false, false, cx);
            let [a, c, b] = [edges[0], edges[1], edges[2]];
            let back = |edge| SetBack {
                edge,
                vertex: None,
                distance: Length::from_mm(3.0),
            };
            let turn = |edge| EdgeTurn {
                edge,
                turn: TurnChoice::Mitre,
                group: 1,
                vertex: None,
            };
            let opts = BlendOptions {
                setbacks: vec![back(a), back(b)],
                edge_turns: vec![turn(a), turn(b)],
                ..BlendOptions::default()
            };
            let asks = [ask(&[a, b], 1.0)];
            let found = [(a, a), (b, b)];
            let mut m = Meter::new(cx, 0, true, None).unwrap();
            let on = run_on(&body, &asks, &opts, &found, &all[1..2], &mut m, cx);
            let on = on.unwrap().unwrap();
            assert_eq!(on, [(c, a), (c, b)]);
            let pick = |edge| Pick {
                edge,
                ask: 0,
                reach: 1.0,
            };
            let none = scx_brep::Changes::default();
            let (asks, opts) = carried(
                &body,
                &body,
                &none,
                &asks,
                &opts,
                &[pick(a), pick(b)],
                &[vec![a, c], vec![b, c]],
                1e-6,
            )
            .unwrap();
            assert_eq!(asks.len(), 1);
            assert_eq!(asks[0].edges, [a, c, b]);
            assert_eq!(opts.setbacks, [back(a), back(c), back(b)]);
            assert_eq!(opts.edge_turns, [turn(a), turn(c), turn(b)]);
        });
    }
}
