// Written for solidcorex. Apache-2.0.
//! Which way loops run on a surface their edges lie near, before the gap pass (scx#417).
//!
//! The seam pass judges a face by its loops' pcurves as the reader judges every face
//! ([`FaceRecord::is_bounded_region`]). The gap pass, which records how far each edge lies off its
//! faces, has not run then, and with no such record the pcurve writer refuses an edge a hair off:
//! a plane written 1e-5 mm past the rim it cuts a ball at, as other programs round it, would have
//! nothing to say of the ball. So the loops are written as the body's will be once the gaps are
//! recorded, each edge within its proved gap and each corner within its edges' ends, on a draft of
//! these loops alone. The records are read for the way the loops run and for nothing else.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{
    Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, LoopRecord, ShellId, VertexId, VertexRecord,
};
use scx_num::cert::{Basis, Cert, Claim, EdgeEnd, Method, Proofs, Reads, Recorded};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_surface::{Surface, vertex_curve_gap};

use super::Work;
use crate::assemble::{Assembler, Reach, Result};
use crate::import::BuildError;

/// The record of a certified distance `upper`; `None` within the zone.
fn recorded(upper: f64, claim: Claim, zone: f64) -> Option<Arc<Recorded>> {
    let bound = Length::from_mm(upper);
    let acc = Accuracy::new(bound).filter(|_| upper > zone)?;
    Some(Arc::new(Recorded {
        acc,
        basis: Basis::Certified(Cert {
            claim,
            bound,
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    }))
}

impl Assembler<'_> {
    /// Whether `loops` (about the natural normal of `surface`) bound a region from outside
    /// ([`FaceRecord::is_bounded_region`]); `None` where they cannot be written
    /// ([`Self::written`]) or the sign does not show.
    pub(super) fn region(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        work: &mut Work<'_>,
    ) -> Result<Option<bool>> {
        Ok(self
            .written(surface, loops, work)?
            .and_then(|r| r.is_bounded_region()))
    }

    /// The face `loops` bound on `surface`, with their exact pcurves or, where one has none, on
    /// edges that lie near it (module docs). `None` where they cannot be written, or a gap is too
    /// wide to prove: the gap pass names that one, with its edge.
    pub(super) fn written(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        work: &mut Work<'_>,
    ) -> Result<Option<FaceRecord>> {
        let records = if let Ok(records) = self.draft.exact_loops(surface, loops, self.doc) {
            Some(records)
        } else {
            match self.written_near(surface, loops, work) {
                Err(BuildError::Gap { .. } | BuildError::Undecided { .. }) => None,
                written => written?,
            }
        };
        Ok(records.map(|r| FaceRecord::new(surface.clone(), [ShellId::from_raw(0); 2], r)))
    }

    /// The records of `loops` on `surface`, each edge taken as far off it as it is proved to lie.
    // perf: the gap pass proves each edge's gap again; only for loops the exact writer refuses.
    fn written_near(
        &self,
        surface: &Surface,
        loops: &[Vec<(EdgeId, Sense)>],
        work: &mut Work<'_>,
    ) -> Result<Option<Vec<LoopRecord>>> {
        let zone = self.doc.resolution().zone().mm();
        let mut draft = Draft::new();
        let mut corners: BTreeMap<VertexId, (VertexId, f64)> = BTreeMap::new();
        let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
        for &(e, _) in loops.iter().flatten() {
            if edges.contains_key(&e) {
                continue;
            }
            let Some(x) = self.edge_in(e) else {
                return Ok(None);
            };
            // The document's reach whatever the body's `ProvedTo`: these proofs are made before
            // the gap pass measures the body's smallest feature.
            let (gap, _) = Self::edge_gap(
                Reach::document(zone),
                x.entity,
                (x.id, &x.curve, x.interval),
                surface,
                work.budget,
                work.stop,
            )?;
            let mut ends = x.ends;
            let at = [
                (EdgeEnd::Start, x.interval.min()),
                (EdgeEnd::End, x.interval.max()),
            ];
            for (v, (end, t)) in ends.iter_mut().zip(at) {
                let Some(p) = self.point_of(*v) else {
                    return Ok(None);
                };
                let Ok(off) = vertex_curve_gap(p, &x.curve, t).map(|b| b.upper()) else {
                    return Ok(None);
                };
                let (id, worst) = match corners.get(v) {
                    Some(&c) => c,
                    None => (draft.add_vertex(VertexRecord::new(p))?, 0.0),
                };
                if off > worst
                    && let Some(vx) = draft.vertex_mut(id)
                {
                    vx.accuracy = recorded(off, Claim::EndsAtVertex(end), zone);
                }
                corners.insert(*v, (id, off.max(worst)));
                *v = id;
            }
            let shape = EdgeShape::Curve {
                curve: x.curve.clone(),
                interval: x.interval,
            };
            let mut edge = EdgeGeom::new(shape, ends);
            edge.accuracy = gap.and_then(|g| recorded(g, Claim::CurveOnSurfaces, zone));
            edges.insert(e, draft.add_edge(edge)?);
        }
        let own: Vec<Vec<(EdgeId, Sense)>> = loops
            .iter()
            .map(|l| {
                l.iter()
                    .filter_map(|(e, s)| edges.get(e).map(|&e| (e, *s)))
                    .collect()
            })
            .collect();
        let written = draft.fitted_loops(
            surface,
            &own,
            &[],
            self.doc,
            Proofs::Prove,
            work.budget,
            work.stop,
        );
        Ok(written.ok().map(|(records, _)| records))
    }
}
