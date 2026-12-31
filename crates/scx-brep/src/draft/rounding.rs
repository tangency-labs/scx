// Written for solidcorex. Apache-2.0.
//! What a body can no longer tell of its own rounding (row PF10945).
//!
//! An edge exactly the resolution long is one (Brett's D190), and drawn in doubles it is a rounding over
//! or under that. The finish and the body check allow for the rounding of the body as large as it stands
//! ([`shortest_edge`](crate::shortest_edge)). A body moved home from far out is
//! smaller than the numbers it was made of: `10 - 9.99999` is `9.9999999996e-6`, and the 10 is gone. So the
//! map, which knows them, records their rounding along such an edge on its two vertices, as their
//! accuracy, and [`ends_rounding`](crate::ends_rounding) reads it there.
//!
//! Only an edge the resolution long to that rounding gets one, over it too: what stands beside it, a face's other
//! edges the same width apart, is read by the same numbers.
//! A curve fitted between two such vertices ends a hair short of them, by its fit, so it is shorter than
//! they are apart. The edge joins the vertices, so how far each stands from its curve's end is recorded too.
//!
//! An edge its source already had too short, an import's, keeps none and is found as before.

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_num::cert::{Basis, Recorded};
use scx_num::tol::rounding_along;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;

use super::Draft;
use crate::check;
use crate::id::{EdgeId, VertexId};
use crate::record::EdgeShape;
use crate::tables::Tables;

/// The two vertices of `edge` and their points, where it runs between two within `reach` of each other.
fn near(t: &Tables, edge: EdgeId, reach: f64) -> Option<([VertexId; 2], [Point3; 2])> {
    let [a, b] = t.edges.get(edge)?.ends;
    let points = [t.vertices.get(a)?.point, t.vertices.get(b)?.point];
    (a != b && points[0].distance(points[1]) <= reach).then_some(([a, b], points))
}

/// An edge about the resolution long ([`at_resolution`]).
struct AtResolution {
    edge: EdgeId,
    length: Length,
    /// The rounding along it.
    by: Length,
    /// Whether the check calls it too short.
    short: bool,
}

/// The edges of `t` between two vertices within `reach` that are the resolution long to within the rounding along
/// them of numbers that reached `made` on each axis, or that the check calls too short, with their lengths, the
/// vertices' distance where that is less.
fn at_resolution(t: &Tables, res: Resolution, reach: f64, made: [f64; 3]) -> Vec<AtResolution> {
    let mut at = None;
    let mut found = Vec::new();
    for (e, g) in t.edges.iter() {
        let Some((_, [p, q])) = near(t, e, reach) else {
            continue;
        };
        let apart = p.distance(q);
        // two vertices at one place have no direction: nothing explains that
        let by = if apart > 0.0 {
            rounding_along(q - p, made)
        } else {
            Length::ZERO
        };
        let at = *at.get_or_insert_with(|| check::farthest_vertex(t));
        if let Some(length) = check::edge_short(t, g, res, at) {
            let length = Length::from_mm(length.mm().min(apart));
            found.push(AtResolution {
                edge: e,
                length,
                by,
                short: true,
            });
        } else if apart <= res.zone().mm() + 2.0 * by.mm() {
            let length = Length::from_mm(apart);
            found.push(AtResolution {
                edge: e,
                length,
                by,
                short: false,
            });
        }
    }
    found
}

/// The edges of `t` between two vertices within `reach` that the check calls too short, with their lengths.
fn short(t: &Tables, res: Resolution, reach: f64) -> Vec<(EdgeId, Length)> {
    let mut at = None;
    t.edges
        .iter()
        .filter(|&(e, _)| near(t, e, reach).is_some())
        .filter_map(|(e, g)| {
            let at = *at.get_or_insert_with(|| check::farthest_vertex(t));
            Some((e, check::edge_short(t, g, res, at)?))
        })
        .collect()
}

/// The edges a map must not excuse: those too short before it.
pub(super) struct ShortBefore(BTreeSet<EdgeId>);

impl Draft {
    /// The edges too short as the draft stands, for [`Self::record_rounding_of_map`].
    pub(super) fn short_before(&self, res: Resolution) -> ShortBefore {
        let found = self.short_curves(res, 2.0 * res.zone().mm());
        ShortBefore(found.into_iter().map(|(e, _)| e).collect())
    }

    /// Records, on the vertices of each edge that only the rounding of a map makes too short, that rounding:
    /// [`rounding_along`] the edge, of numbers that reached `at` on each axis before the images were summed. A
    /// map that moves the body across the edge alone explains nothing of its length. Nothing is written at an
    /// end of an edge that no rounding explains, too short before or by the map: a record holds for every edge
    /// there, and would hide that one.
    // perf: the distance of its two vertices for each edge, once more; the rest is for an edge about the
    // resolution long.
    pub(super) fn record_rounding_of_map(
        &mut self,
        before: &ShortBefore,
        at: [f64; 3],
        res: Resolution,
    ) {
        let mut found = at_resolution(&self.t, res, 2.0 * res.zone().mm(), at);
        found.retain(|e| !self.pending.contains(&e.edge));
        let mut faulty = BTreeSet::new();
        let mut records = Vec::new();
        for AtResolution {
            edge,
            length,
            by,
            short,
        } in found
        {
            let Some(ends) = self.t.edges.get(edge).map(|g| g.ends) else {
                continue;
            };
            let told = if before.0.contains(&edge) {
                None
            } else {
                self.excuse(edge, length, by, res)
            };
            match told {
                Some(by) => records.push((ends, by)),
                None if short => faulty.extend(ends),
                None => {}
            }
        }
        for (ends, by) in records {
            if ends.iter().any(|v| faulty.contains(v)) {
                continue;
            }
            self.record_ends(ends, by);
        }
    }

    /// [`short`] of the draft's edges that have their curve.
    fn short_curves(&self, res: Resolution, reach: f64) -> Vec<(EdgeId, Length)> {
        let mut found = short(&self.t, res, reach);
        found.retain(|(e, _)| !self.pending.contains(e));
        found
    }

    /// How far the ends of `edge`'s curve stand from its vertices' `points`.
    fn ends_off(&self, edge: EdgeId, points: [Point3; 2]) -> Option<[f64; 2]> {
        let EdgeShape::Curve { curve, interval } = &self.t.edges.get(edge)?.shape else {
            return None;
        };
        let at = [interval.min(), interval.max()].map(|s| curve.point(s));
        Some([points[0].distance(at[0]), points[1].distance(at[1])])
    }

    /// What the vertices at the two ends of `edge`, `length` long, are to record where the rounding `by` explains
    /// what it lacks of the resolution: that, and how far the curve's ends stand from the vertices where these
    /// are far enough apart themselves. `None` where it does not explain it.
    fn excuse(
        &self,
        edge: EdgeId,
        length: Length,
        by: Length,
        res: Resolution,
    ) -> Option<[Length; 2]> {
        let zone = res.zone().mm();
        let (_, points) = near(&self.t, edge, 2.0 * zone)?;
        // the curve is no shorter than its vertices' distance less what its ends stand off them
        let off = if length.mm() + 2.0 * by.mm() >= zone {
            [0.0; 2]
        } else if points[0].distance(points[1]) + 2.0 * by.mm() >= zone {
            self.ends_off(edge, points)?
        } else {
            return None;
        };
        let by = off.map(|d| Length::from_mm(by.mm() + d));
        by.iter().all(|b| b.mm() <= zone / 32.0).then_some(by)
    }

    /// Records `by` on the vertices `ends`. Neither is written where one holds a record of another kind.
    fn record_ends(&mut self, ends: [VertexId; 2], by: [Length; 2]) {
        let record = |(v, by): (VertexId, Length)| match self.t.vertices.get(v)?.accuracy.as_deref()
        {
            None => Recorded::measured(by),
            Some(r) if r.basis == Basis::Measured => Recorded::measured(by.max(r.acc.length())),
            Some(_) => None,
        };
        let [Some(a), Some(b)] = [(ends[0], by[0]), (ends[1], by[1])].map(record) else {
            return;
        };
        for (v, rec) in ends.into_iter().zip([a, b]) {
            if let Some(v) = self.vertex_mut(v) {
                v.accuracy = Some(Arc::new(rec));
            }
        }
    }
}
