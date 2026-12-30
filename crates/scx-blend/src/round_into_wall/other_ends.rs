// Written for solidcorex. Apache-2.0.
//! The ends of a blend beside those that run on over an opening ([`Route::Over`](super::Route::Over), row
//! `PF11166`, Brett D193): which walls are taken away for the run-ons, whether that would change the cut at
//! another end, and that end's style and what is said of it, carried between the part and the part without the
//! walls.
//!
//! Every edge at the ends, every foot and every box is visited once a question and paid for before it is read; what
//! belongs to an end, a foot or an edge is looked up, not searched for.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};

use super::{
    Boxed, Deep, Hull, Pick, Reached, WallColumn, end_vertex, ends, faces_of, foot_hull,
    vertex_near,
};
use crate::insert::InsertError;
use crate::opening::{pay, pay_over};
use crate::straight_on::{noted, reading};
use crate::{BlendOptions, EndAt, EndStyle};

/// One end of a picked edge.
type End = (EdgeId, VertexId);

/// Whether the column `c` is of one flat wall square to its face, on one straight foot that ends a pick.
fn one_square_wall(body: &Brep, c: &WallColumn) -> bool {
    let ([foot], [_]) = (&c.feet[..], &c.ends[..]) else {
        return false;
    };
    let line = body.edge(*foot).is_some_and(|e| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    });
    line && c.leaning.is_none() && c.carried.is_none()
}

/// The `columns` taken away for the run-ons `judged`, and the others: those on a judged foot, and with them each
/// square wall of one straight foot, which ends the blend on its own plane by every rule (taken away, it also holds
/// a blend deeper than the part there).
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn taken_away(
    body: &Brep,
    columns: Vec<WallColumn>,
    judged: &[Reached],
    (budget, stop): (&mut Budget, &Stop),
) -> Result<[Vec<WallColumn>; 2], InsertError> {
    let mut feet: BTreeSet<(FaceId, EdgeId)> = BTreeSet::new();
    for r in judged {
        pay(budget, stop)?;
        feet.insert((r.side, r.foot));
    }
    let (mut mine, mut others) = (Vec::new(), Vec::new());
    for c in columns {
        pay(budget, stop)?;
        let mut asked = one_square_wall(body, &c);
        for &g in &c.feet {
            if asked {
                break;
            }
            pay(budget, stop)?;
            asked = feet.contains(&(c.face, g));
        }
        if asked { &mut mine } else { &mut others }.push(c);
    }
    Ok([mine, others])
}

/// Whether each contact of `judged` has a column of `columns` on its side whose run holds its foot, for a pick on
/// that side.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn all_built<'a>(
    body: &Brep,
    columns: &[WallColumn],
    judged: impl Iterator<Item = &'a Reached>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, InsertError> {
    let mut judged = judged.peekable();
    if judged.peek().is_none() {
        return Ok(true);
    }
    let mut built: BTreeSet<(FaceId, EdgeId)> = BTreeSet::new();
    for c in columns {
        for &g in &c.feet {
            pay(budget, stop)?;
            built.insert((c.face, g));
        }
    }
    for r in judged {
        pay(budget, stop)?;
        if !built.contains(&(r.side, r.foot)) || !faces_of(body, r.pick).contains(&r.side) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Edges that stand at ends that do not run on: those at one vertex, or the feet of a column that stays.
#[derive(Debug)]
struct Beside {
    edges: Vec<EdgeId>,
    /// Those ends, by their places in [`Kept::at`], in order.
    ends: Vec<usize>,
}

/// The ends of the picks that are not asked to run on, and the walls that stand at them, each gathered once.
#[derive(Debug)]
struct Kept {
    /// The ends, in the order of the picks.
    at: Vec<End>,
    place: BTreeMap<End, usize>,
    /// Ends on a square wall of one foot, held by their own column.
    held: BTreeSet<End>,
    beside: Vec<Beside>,
    /// The bound of each edge a box was asked against: read once.
    bounds: BTreeMap<EdgeId, Option<Hull>>,
}

impl Kept {
    /// Gathers them; `mine` are the columns taken away, `others` those that stay.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn gather(
        body: &Brep,
        picked: &[EdgeId],
        opts: &BlendOptions,
        (mine, others): (&[WallColumn], &[WallColumn]),
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Self, InsertError> {
        let mut out = Self {
            at: Vec::new(),
            place: BTreeMap::new(),
            held: BTreeSet::new(),
            beside: Vec::new(),
            bounds: BTreeMap::new(),
        };
        let mut picks: BTreeSet<EdgeId> = BTreeSet::new();
        let mut by_vertex: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for &q in picked {
            pay(budget, stop)?;
            picks.insert(q);
            for v in ends(body, q).into_iter().flatten() {
                pay(budget, stop)?;
                if opts.style_at(q, v) != EndStyle::RunOn && !out.place.contains_key(&(q, v)) {
                    let i = out.at.len();
                    out.at.push((q, v));
                    out.place.insert((q, v), i);
                    by_vertex.entry(v).or_default().push(i);
                }
            }
        }
        for c in mine {
            pay(budget, stop)?;
            if one_square_wall(body, c) {
                let on = (c.ends.iter()).filter_map(|w| Some((w.pick, end_vertex(body, w)?)));
                out.held.extend(on);
            }
        }
        for (v, ends) in by_vertex {
            let mut edges = Vec::new();
            let mut row = body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges);
            loop {
                pay(budget, stop)?;
                let Some(g) = row.next().map(scx_brep::Edge::id) else {
                    break;
                };
                if !picks.contains(&g) {
                    edges.push(g);
                }
            }
            out.beside.push(Beside { edges, ends });
        }
        for c in others {
            let mut ends: BTreeSet<usize> = BTreeSet::new();
            for w in &c.ends {
                pay(budget, stop)?;
                let at = end_vertex(body, w).map(|v| (w.pick, v));
                ends.extend(at.and_then(|at| out.place.get(&at)));
            }
            if ends.is_empty() {
                continue;
            }
            let mut edges = Vec::with_capacity(c.feet.len());
            for &g in &c.feet {
                pay(budget, stop)?;
                edges.push(g);
            }
            out.beside.push(Beside {
                edges,
                ends: ends.into_iter().collect(),
            });
        }
        Ok(out)
    }

    /// Whether the end `at` is one of them, and on no square wall of its own.
    fn asks(&self, at: End) -> bool {
        self.place.contains_key(&at) && !self.held.contains(&at)
    }

    /// The first of the ends, `own` ones and those on their own square wall aside, that a wall stands at which the
    /// box below of `c` holds part of.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn first_in_box(
        &mut self,
        body: &Brep,
        c: &WallColumn,
        own: &BTreeSet<End>,
        tol: f64,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<End>, InsertError> {
        let (from, outline) = if c.carried.is_some() {
            (-c.above, &c.outer)
        } else {
            (0.0, &c.below_outline)
        };
        for _ in outline {
            pay(budget, stop)?;
        }
        let Some(under) = Boxed::of_outline(&c.frame, outline, [from, c.below]) else {
            return Ok(None);
        };
        let under = Hull::from(&under);
        let mut met: BTreeMap<EdgeId, bool> = BTreeMap::new();
        let mut best: Option<usize> = None;
        for near in &self.beside {
            let mut first = None;
            for &i in &near.ends {
                pay(budget, stop)?;
                let free = |at: &End| !own.contains(at) && !self.held.contains(at);
                if self.at.get(i).is_some_and(free) {
                    first = Some(i);
                    break;
                }
            }
            let Some(first) = first.filter(|&i| best.is_none_or(|b| i < b)) else {
                continue;
            };
            for &g in &near.edges {
                pay(budget, stop)?;
                let hit = if let Some(&hit) = met.get(&g) {
                    hit
                } else {
                    if let Entry::Vacant(bound) = self.bounds.entry(g) {
                        if let Some(EdgeShape::Curve { curve, interval }) =
                            body.edge(g).map(scx_brep::Edge::shape)
                        {
                            pay_over(curve, [interval.min(), interval.max()], budget, stop)?;
                        }
                        bound.insert(foot_hull(body, g));
                    }
                    // (a foot that is not read is taken as one the box holds)
                    let bound = self.bounds.get(&g).and_then(Option::as_ref);
                    let hit = bound.is_none_or(|foot| under.meets(foot, tol));
                    met.insert(g, hit);
                    hit
                };
                if hit {
                    best = Some(first);
                    break;
                }
            }
        }
        Ok(best.and_then(|i| self.at.get(i).copied()))
    }
}

/// How far in from the end `v` of its pick, whose direction out of it there is `out`, the straight foot of `feet`
/// that leaves it runs; `None` where none does.
///
/// # Errors
///
/// A spent budget or a stop.
fn front_runs(
    body: &Brep,
    feet: &[EdgeId],
    (v, out): (VertexId, scx_num::vector3d::Vec3),
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<f64>, InsertError> {
    for &g in feet {
        pay(budget, stop)?;
        let Some([a, b]) = ends(body, g) else {
            continue;
        };
        let far = if a == v {
            b
        } else if b == v {
            a
        } else {
            continue;
        };
        let line = body.edge(g).is_some_and(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        });
        let point = |v| body.vertex(v).map(scx_brep::Vertex::point);
        let (true, Some(far), Some(from)) = (line, point(far), point(v)) else {
            continue;
        };
        let along = far - from;
        return Ok(Some((along - out * along.dot(out)).length()));
    }
    Ok(None)
}

/// The first end that is not asked to run on whose cut the columns `mine`, of the walls the others run on to,
/// would change: a column of the run that ends the pick there too, unless the front wall's own
/// foot reaches as far in as the blend, so that nothing behind it meets the cut; or one whose box below, taken
/// away, holds part of a wall there. `others` are the other columns planned. Each step has what is left of the
/// budget of the operation begun at `since`, and its work is noted whatever the answer.
///
/// # Errors
///
/// `reach`'s, a spent budget or a stop.
// perf: PF11166: only where a run-on is asked over an opening: the edges at the picks' other ends and the feet of the
// other columns gathered once and each bounded once, then the box of each of its columns against those bounds
pub(super) fn takes_other_end(
    body: &Brep,
    picked: &[EdgeId],
    opts: &BlendOptions,
    (mine, others): (&[WallColumn], &[WallColumn]),
    reach: &impl Fn(EdgeId, FaceId, &mut Cx<'_>) -> Result<Deep, InsertError>,
    since: u64,
    cx: &mut Cx<'_>,
) -> Result<Option<End>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let mut kept = reading(since, cx, |b, cx| {
        Kept::gather(body, picked, opts, (mine, others), (b, cx.stop))
    })?;
    for c in mine {
        // the ends the column's own run ends
        let mut own: BTreeSet<End> = BTreeSet::new();
        for end in &c.ends {
            let at = reading(since, cx, |b, cx| {
                pay(b, cx.stop)?;
                Ok(end_vertex(body, end).map(|v| (end.pick, v)))
            })?;
            let Some(at) = at.filter(|&at| kept.asks(at)) else {
                continue;
            };
            let deep = |cx: &mut Cx<'_>| reach(end.pick, c.face, cx);
            let deep = noted(since, cx, deep, |_| 0)?.most();
            let front = reading(since, cx, |b, cx| {
                front_runs(body, &c.feet, (at.1, end.beyond.1), (b, cx.stop))
            })?;
            if front.is_none_or(|front| front < deep - tol) {
                return Ok(Some(at));
            }
            own.insert(at);
        }
        let hit = reading(since, cx, |b, cx| {
            kept.first_in_box(body, c, &own, tol, (b, cx.stop))
        })?;
        if hit.is_some() {
            return Ok(hit);
        }
    }
    Ok(None)
}

/// The styles asked of the ends that do not run on, on the part `without` the walls of those that do, in order.
/// `None` where such an end is not there: its style would be lost.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn styles_there(
    body: &Brep,
    without: &Brep,
    opts: &BlendOptions,
    (each, found): (&[Pick], &[Vec<EdgeId>]),
    tolerance: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Option<Vec<EndAt>>, InsertError> {
    let mut now: BTreeMap<EdgeId, &[EdgeId]> = BTreeMap::new();
    for (p, found) in each.iter().zip(found) {
        pay(budget, stop)?;
        now.insert(p.edge, found);
    }
    let mut out = Vec::new();
    for x in &opts.end_at {
        pay(budget, stop)?;
        let (EndStyle::Square | EndStyle::AsBefore, Some(pieces)) = (x.style, now.get(&x.edge))
        else {
            continue;
        };
        budget.charge(without.vertices().len() as u64)?;
        let vertex =
            (body.vertex(x.vertex)).and_then(|v| vertex_near(without, v.point(), tolerance));
        let Some(vertex) = vertex else {
            return Ok(None);
        };
        let mut there = None;
        for &e in *pieces {
            pay(budget, stop)?;
            if ends(without, e).is_some_and(|vs| vs.contains(&vertex)) {
                there = Some(e);
                break;
            }
        }
        let Some(edge) = there else {
            return Ok(None);
        };
        out.push(EndAt {
            edge,
            vertex,
            style: x.style,
        });
    }
    Ok(Some(
        crate::ends::in_order(&out, budget, stop)?.into_owned(),
    ))
}

/// The run-ons `said` of ends on the part `without` walls, named by the picks and the ends of `body`; `found` are
/// the edges there of each pick.
///
/// # Errors
///
/// A spent budget or a stop.
pub(super) fn ran_on_there(
    body: &Brep,
    without: &Brep,
    (picked, found): (&[EdgeId], &[Vec<EdgeId>]),
    said: &[Warning],
    tolerance: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Vec<Warning>, InsertError> {
    let mut of: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    for (&pick, found) in picked.iter().zip(found) {
        for &e in found {
            pay(budget, stop)?;
            of.entry(e).or_insert(pick);
        }
    }
    let mut out = Vec::new();
    for w in said {
        pay(budget, stop)?;
        let (Entity::Edge(e), WarningKind::BlendRanPastEnd { end, by }) = (w.entity, &w.kind)
        else {
            continue;
        };
        let (Some(&pick), Some(at)) = (of.get(&e), without.vertex(*end)) else {
            continue;
        };
        let of_pick = |v: &VertexId| {
            (body.vertex(*v)).is_some_and(|v| (v.point() - at.point()).length() <= tolerance)
        };
        let end = ends(body, pick).and_then(|vs| vs.into_iter().find(of_pick));
        out.extend(end.map(|end| Warning {
            entity: Entity::Edge(pick),
            kind: WarningKind::BlendRanPastEnd { end, by: *by },
        }));
    }
    Ok(out)
}

#[cfg(test)]
mod tests;
