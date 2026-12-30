// Written for solidcorex. Apache-2.0.
//! [`squeezed_into`]: an operand's edges lying wholly within a vertex accuracy of another
//! body, each squeezed into one vertex before a Boolean (PF1853; the pin's
//! `operand_tolerances::squeezed_into_balls`, #4102).
//!
//! A vertex's accuracy says its exact point lies anywhere within its reach, so an edge of
//! the operand whose ends and curve all lie within that reach of a vertex of the other body
//! is one point at that vertex. Left in, a Boolean meets the vertex with both of the edge's
//! ends and refuses the chain it cannot split (`ChainCutTwice`). The pin squeezes such an
//! edge with the healer's `CombineCoincidentVertices` and then grows the operand's
//! tolerances to its gaps; scx squeezes it with the heal's cluster edit ([`super::heal`]):
//!
//! - the edges held by a vertex of `other` (both ends and the curve's certified enclosure
//!   within its reach), joined into clusters by their shared vertices;
//! - each cluster's target and survivor as the heal picks them, its reach the least reach of
//!   the vertices of `other` that hold its edges, every vertex and squeezed curve certified
//!   within it of the target ([`HealCause::Spread`], [`HealCause::TooLong`]);
//! - the edges at the cluster keep their curves (the pin keeps them too): the survivor's
//!   accuracy grows to the largest certified distance from the target to the cluster's
//!   points and squeezed curves, which holds every end of a kept curve and every face
//!   through the cluster, and is never wider than the reach of the vertex of `other` that
//!   holds them: the accuracy the Boolean's merged point would take there anyway;
//! - the loops and the clearance of the target as the heal certifies them.
//!
//! Decided up front from the geometry: a cluster that cannot be certified is the typed
//! refusal ([`RepairError::Cause`]), never the operand as it came (the pin's
//! `with_rollback_untouched` keeps it and the Boolean refuses later). An operand with no
//! such edge is returned as it is, unchanged.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeShape, VertexId};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;

use super::{Cluster, PointGrid, State, cluster, distance, enclosed_distance, reach};
use crate::error::{HealCause, RepairCause, RepairError};

/// `body` with each edge that lies wholly within a vertex accuracy of `other` squeezed into
/// one vertex, the survivor's accuracy grown to the certified spread of what it stands for
/// (module docs). The caller runs it on each operand, against the other, before a Boolean,
/// as it runs [`scx_stitch::rebase`] for operands of different resolutions.
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] when either body was finished under another resolution;
/// - [`RepairCause::Heal`] with the cause when a cluster's squeeze is not certified;
/// - [`RepairError::Exhausted`] when the budget runs out, [`RepairError::Cancelled`] when
///   `cx.stop` is set;
/// - [`RepairError::Defect`] when the certified edits do not finish: a bug.
pub fn squeezed_into(
    body: &Brep,
    other: &Brep,
    cx: &mut Cx<'_>,
) -> Result<Done<HealCause>, RepairError> {
    let res = cx.doc.resolution();
    if body.resolution() != res || other.resolution() != res {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mut budget = cx.budget();
    let unchanged = |work| {
        Ok(Done::new(
            body.clone(),
            Changes::default(),
            Report::new(Vec::new(), Vec::new(), Vec::new(), work),
        ))
    };
    // The other body's vertex balls, binned at the widest reach.
    let balls: Vec<(Point3, f64)> = other
        .vertices()
        .map(|v| (v.point(), reach(v.accuracy(), res)))
        .collect();
    let widest = balls.iter().map(|b| b.1).fold(0.0, f64::max);
    budget
        .charge((balls.len() + body.edges().len()) as u64)
        .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
    let grid = PointGrid::new(balls.iter().map(|b| b.0), widest);
    // Each held edge with the least reach of a ball holding it.
    let mut held: BTreeMap<scx_brep::EdgeId, f64> = BTreeMap::new();
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let [a, b] = e.ends();
        let (Some(va), Some(vb)) = (body.vertex(a), body.vertex(b)) else {
            continue;
        };
        if a == b {
            continue;
        }
        let (p, q) = (va.point(), vb.point());
        // No ball holds two points farther apart than its diameter (nor a NaN distance).
        let short = p.distance(q) <= 2.0 * widest;
        if !short {
            continue;
        }
        let mut least: Option<f64> = None;
        for j in grid.near(p) {
            let Some(&(at, r)) = balls.get(j) else {
                continue;
            };
            if least.is_some_and(|l| l <= r) {
                continue;
            }
            let within = |x: Point3| distance(x, at).is_some_and(|d| d.upper() <= r);
            if !(within(p) && within(q)) {
                continue;
            }
            budget
                .charge(u64::from(super::PIECES))
                .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
            if enclosed_distance(curve, *interval, at).is_some_and(|d| d.upper() <= r) {
                least = Some(r);
            }
        }
        if let Some(r) = least {
            held.insert(e.id(), r);
        }
    }
    if held.is_empty() {
        return unchanged(budget.used());
    }
    // The held edges' vertices joined into clusters, each reaching the least of its balls.
    let ids: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
    let index: BTreeMap<VertexId, usize> = ids.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    let mut parent: Vec<usize> = (0..ids.len()).collect();
    for &e in held.keys() {
        let Some([a, b]) = body.edge(e).map(scx_brep::Edge::ends) else {
            continue;
        };
        let (Some(&ia), Some(&ib)) = (index.get(&a), index.get(&b)) else {
            continue;
        };
        union_find::join(&mut parent, ia, ib);
    }
    let mut groups: BTreeMap<usize, Vec<VertexId>> = BTreeMap::new();
    for &e in held.keys() {
        let Some([a, _]) = body.edge(e).map(scx_brep::Edge::ends) else {
            continue;
        };
        let Some(&ia) = index.get(&a) else { continue };
        groups.entry(union_find::root(&mut parent, ia)).or_default();
    }
    let mut clusters: Vec<Cluster> = Vec::new();
    for (i, &v) in ids.iter().enumerate() {
        let r = union_find::root(&mut parent, i);
        if let Some(g) = groups.get_mut(&r) {
            g.push(v);
        }
    }
    for vertices in groups.into_values() {
        let Some(mut c) = cluster(body, vertices, res) else {
            continue;
        };
        // Every edge between two of its vertices is squeezed: one a ball does not hold is
        // still certified within the cluster's reach of the target, or refused (TooLong).
        let ball = c
            .edges
            .iter()
            .filter_map(|e| held.get(e))
            .copied()
            .fold(f64::INFINITY, f64::min);
        c.reach = Length::from_mm(ball);
        clusters.push(c);
    }
    let floor = clusters.iter().map(|c| c.reach.mm()).fold(0.0, f64::max);
    let mut state = State::reaching(body, cx.stop, floor);
    let mut last = (0, budget.used());
    for (item, c) in clusters.iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let before = budget.used();
        last = (item, before);
        let Some(spread) = state.spread_kept(c, &mut budget).map_err(heal_cause)? else {
            return Err(RepairError::Exhausted { item, work: before });
        };
        let Some(plan) = state.certify_kept(c, &mut budget).map_err(heal_cause)? else {
            return Err(RepairError::Exhausted { item, work: before });
        };
        state.accept(c, plan);
        let own = state.vertex_reach(c.survivor);
        let acc = Accuracy::new(Length::from_mm(spread.max(own))).ok_or_else(|| {
            heal_cause(HealCause::NotFinite {
                at: c.survivor.into(),
            })
        })?;
        state.widened.insert(
            c.survivor,
            Arc::new(Recorded {
                acc,
                basis: Basis::Measured,
            }),
        );
    }
    let (squeezed, changes) = state.apply(*cx.doc, last, &mut budget)?;
    let work = budget.used();
    Ok(Done::new(
        squeezed,
        changes,
        Report::new(Vec::new(), Vec::new(), Vec::new(), work),
    ))
}

const fn heal_cause(cause: HealCause) -> RepairError {
    RepairError::Cause(RepairCause::Heal(cause))
}

impl State<'_> {
    /// The largest certified distance from `c`'s target to its vertices and squeezed
    /// curves: the survivor's accuracy once the edges at it keep their curves.
    fn spread_kept(
        &self,
        c: &Cluster,
        budget: &mut scx_num::budget::Budget,
    ) -> Result<Option<f64>, HealCause> {
        let mut most = 0.0f64;
        for &v in &c.vertices {
            let Some(x) = self.body.vertex(v) else {
                continue;
            };
            let d = distance(x.point(), c.target)
                .ok_or_else(|| HealCause::NotFinite { at: v.into() })?;
            most = most.max(d.upper());
        }
        for &e in &c.edges {
            if budget.charge(u64::from(super::PIECES)).is_err() {
                return Ok(None);
            }
            let Some(EdgeShape::Curve { curve, interval }) =
                self.body.edge(e).map(scx_brep::Edge::shape)
            else {
                continue;
            };
            let d = enclosed_distance(curve, *interval, c.target)
                .ok_or_else(|| HealCause::NotFinite { at: e.into() })?;
            most = most.max(d.upper());
        }
        Ok(Some(most))
    }

    /// [`State::certify`] for a cluster whose other edges keep their curves: the spread and
    /// the squeezed edges within the cluster's reach, the loops and the target's clearance.
    fn certify_kept(
        &self,
        c: &Cluster,
        budget: &mut scx_num::budget::Budget,
    ) -> Result<Option<super::Plan>, HealCause> {
        let members: BTreeSet<VertexId> = c.vertices.iter().copied().collect();
        let rc = c.reach.mm();
        for &v in &c.vertices {
            let Some(x) = self.body.vertex(v) else {
                continue;
            };
            let d = distance(x.point(), c.target)
                .ok_or_else(|| HealCause::NotFinite { at: v.into() })?;
            if d.upper() > rc {
                return Err(HealCause::Spread {
                    vertex: v,
                    distance: d,
                    allowed: c.reach,
                });
            }
        }
        let Some(squeezed_uses) = self.squeezed(c, budget)? else {
            return Ok(None);
        };
        let faces: BTreeSet<_> = c
            .vertices
            .iter()
            .filter_map(|&v| self.body.vertex(v))
            .flat_map(scx_brep::Vertex::edges)
            .flat_map(|e| e.uses().map(|u| (u.face().id(), u.lp().index())))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .chain(squeezed_uses.keys().copied())
            .collect();
        let rebuilt = BTreeMap::new();
        let Some((collapses, vanished)) =
            self.loops(c, &members, &faces, &squeezed_uses, &rebuilt, budget)?
        else {
            return Ok(None);
        };
        if self.clearance(c, &members, budget)?.is_none() {
            return Ok(None);
        }
        Ok(Some(super::Plan {
            rebuilt,
            reshaped: BTreeMap::new(),
            squeezed_uses,
            collapses,
            vanished,
        }))
    }
}
