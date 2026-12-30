// Written for solidcorex. Apache-2.0.
//! What the reads of a plan's narrow and low ends ([`super::narrow_ends`], [`super::low_ends`]) walk of the
//! body and the plan. Every edge, use and pole is paid for before it is read, found or not, and a walk
//! ends where its answer is known (rows `PF12152`, `PF12078`).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::vector3d::Vec3;

use crate::flat::Halt;
use crate::{Bend, Plan};

/// What the reads of a plan's ends look up by edge, made once, at the first end that asks: each edge
/// of a convex chain with the first such chain over it, and the edges rolled over.
#[derive(Debug, Default)]
pub(crate) struct EndLinks {
    read: Option<(BTreeMap<EdgeId, usize>, BTreeSet<EdgeId>)>,
}

impl EndLinks {
    /// The two, read at the first call.
    pub(super) fn of(
        &mut self,
        plan: &Plan,
        paid: Paid<'_>,
    ) -> Result<&(BTreeMap<EdgeId, usize>, BTreeSet<EdgeId>), Halt> {
        if self.read.is_none() {
            let mut chains = BTreeMap::new();
            for (k, p) in plan.chains().iter().enumerate() {
                paid(1)?;
                if p.bend() != Bend::Convex {
                    continue;
                }
                for e in p.chain().links().iter().flat_map(|l| l.pieces().iter()) {
                    paid(1)?;
                    chains.entry(e).or_insert(k);
                }
            }
            let mut rolled = BTreeSet::new();
            for r in plan.rolled_over() {
                paid(1)?;
                rolled.insert(r.edge);
            }
            self.read = Some((chains, rolled));
        }
        Ok(self.read.get_or_insert_default())
    }
}

/// Told of each unit of a read before it is made: the balance charged and the stop looked at.
pub(super) type Paid<'a> = &'a mut dyn FnMut(u64) -> Result<(), Halt>;

/// The edges at `v`, where they are three; the walk ends at a fourth. Each edge and each of its
/// uses is paid for.
pub(super) fn three_edges(
    body: &Brep,
    v: VertexId,
    paid: Paid<'_>,
) -> Result<Option<Vec<EdgeId>>, Halt> {
    let mut es: Vec<EdgeId> = Vec::new();
    for x in body.vertex(v).iter().flat_map(|x| x.edges()) {
        paid(1)?;
        if !es.contains(&x.id()) {
            if es.len() == 3 {
                return Ok(None);
            }
            for _ in x.fins() {
                paid(1)?;
            }
            es.push(x.id());
        }
    }
    es.sort_unstable();
    Ok((es.len() == 3).then_some(es))
}

/// The one face at `v` other than `end` and `side`, and the edges it shares there with each, paid as
/// [`three_edges`]; `None` where there is another or none, or an edge is missing.
pub(super) fn below_corner(
    body: &Brep,
    v: VertexId,
    [end, side]: [FaceId; 2],
    paid: Paid<'_>,
) -> Result<Option<(FaceId, [EdgeId; 2])>, Halt> {
    let mut below: Option<FaceId> = None;
    let mut with = [None; 2];
    for x in body.vertex(v).iter().flat_map(|x| x.edges()) {
        paid(1)?;
        let (mut other, mut on) = (false, [false; 2]);
        for u in x.fins() {
            paid(1)?;
            on = [on[0] || u.face == end, on[1] || u.face == side];
            if u.face != end && u.face != side {
                other = true;
                if *below.get_or_insert(u.face) != u.face {
                    return Ok(None);
                }
            }
        }
        for (with, on) in with.iter_mut().zip(on) {
            if other && on && with.is_none() {
                *with = Some(x.id());
            }
        }
    }
    Ok(match (below, with) {
        (Some(f), [Some(a), Some(b)]) => Some((f, [a, b])),
        _ => None,
    })
}

/// From `v` to the other end of its edge `e`, where that is a line within `tol`: each pole read is paid.
pub(super) fn along_line(
    body: &Brep,
    e: EdgeId,
    v: VertexId,
    tol: f64,
    paid: Paid<'_>,
) -> Result<Option<Vec3>, Halt> {
    let Some(x) = body.edge(e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = x.shape() else {
        return Ok(None);
    };
    if curve
        .line_within_paid(*interval, tol, || paid(1))?
        .is_none()
    {
        return Ok(None);
    }
    let [a, b] = x.ends();
    let (from, to) = (body.vertex(v), body.vertex(if a == v { b } else { a }));
    Ok(from.zip(to).map(|(p, q)| q.point() - p.point()))
}

#[cfg(test)]
mod tests;
