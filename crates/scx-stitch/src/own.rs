// Written for solidcorex. Apache-2.0.
//! A sheet's own pass (the 12-06 PF1467 ruling): before the sheets are stitched to each
//! other, each sheet's own vertices within coincidence of each other are one vertex, and its
//! own open edges with the same ends within coincidence of each other are one edge, a seam
//! its faces then use twice.
//!
//! | solidcore at the pin (`heal/stitch/p2.rs`) | here |
//! |---|---|
//! | `do_stitching_body`: every coincident vertex pair glued, whatever face or sheet it lies on | [`identify_own`]: each component of "within coincidence" of one sheet is one vertex, kept by the merged-points rule |
//! | `glue_or_squeeze`: a common edge shorter (its 10-segment polygon) than twice the pair's distance is squeezed away when it is the pair's only short edge and lamina or wire; neither glued nor squeezed when it is manifold or a second short edge joins the pair | [`short`]: the same rule and length, decided up front; the squeezed edge leaves its loops (or its shell's wires) and the merged vertex's accuracy is grown, as `Measured`, to the certified farthest point of the squeezed curve. A pair the pin leaves unglued, a squeeze in a group of three or more, or one that would empty a loop, is refused, [`StitchRefusal::VerticesWithinCoincidence`] |
//! | `glue_edges_at_vertex`: edges with the same glued ends, a 5-sample distance | the edge stage's join, its candidates two open edges of the sheet, the gap certified |
//! | the joined edge kept, used twice by its one face, where the two edges named one place of a plane (a slit: `stitch-own-cut-left-as-slit`) | a join one face uses twice at one place of its surface is taken out of the face ([`Draft::take_out_slits`](scx_brep::Draft::take_out_slits)): the face runs on across the cut, a cut from its outside to a hole parting them by their areas |
//!
//! Sheet 0's pass is composed into the result's changes; another sheet's pass keeps the
//! ids it does not merge, so the copy's lineage names its entities, and the vertices and
//! edges it merges are in the report ([`StitchReport::identified`](crate::StitchReport),
//! [`StitchReport::joined`](crate::StitchReport)), not in the lineage, as a sliver is.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Raise, Warning};
use scx_brep::{Brep, Changes, Document, EdgeId, EdgeShape, Entity, FaceId, Operand, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Mark, Proofs, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;

use crate::edges::{Apart, joined_ends, keep_open, met_seams};
use crate::error::{StitchDefect, StitchError, StitchRefusal};
use crate::points::{Group, Item, chained_own, identify_own};
use crate::report::{Identified, Joined, Left, OneSided};
use crate::stitch::{Build, Index, Seam, group_of, sheet_items, short_ends};

/// Work charged per edge read.
const UNIT: u64 = 1;

/// The polygon a common edge's length is read on: the pin's `edge_length(.., 10)`.
pub(crate) const SEGMENTS: u32 = 10;

/// The pieces a squeezed curve's farthest point from its vertex is enclosed over.
const PIECES: u32 = 16;

/// A common edge the pass squeezes away (the pin's `glue_or_squeeze`): the edge, and the
/// group its two ends are in.
struct Squeeze {
    edge: EdgeId,
    group: usize,
}

/// A sheet after its own pass, and what the pass did, in the sheet's ids.
pub(crate) struct Own {
    /// The sewn sheet.
    pub(crate) body: Brep,
    /// Its changes from the sheet.
    pub(crate) changes: Changes,
    identified: Vec<Identified>,
    joined: Vec<Joined>,
    left: Vec<Left>,
    warnings: Vec<Warning>,
    raised: Vec<Raise>,
    /// The marks of sampled join tests that joined no pair, placed on the body.
    pub(crate) marks: Vec<Mark>,
    /// Whether a joint was left open that would close a one-sided ring: the sheet then has
    /// vertices within coincidence of each other.
    pub(crate) parted: bool,
}

/// Sheet `s` (operand `operand`) after its own pass, or `None` when no two of its vertices
/// lie within coincidence of each other (the sheet is used as it is). With `seams`
/// (its own, each naming it twice) the two ends of its short edges are merged, the open edges
/// are joined along those seams, and nothing else ([`crate::stitch_along`]).
///
/// # Errors
///
/// [`StitchRefusal::VerticesWithinCoincidence`] for two such vertices joined by a short edge
/// that is not squeezed ([`short`]);
/// [`StitchUnsupported::Chain`] for a component with a vertex beyond coincidence of its kept
/// one; and the edge stage's errors for the joins.
pub(crate) fn own(
    s: &Brep,
    operand: Operand,
    (gap, seams): (Option<f64>, Option<&[Seam]>),
    one_sided: OneSided,
    zone: f64,
    doc: Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Own>, StitchError> {
    let at = Operand::from_raw(0);
    let items = sheet_items(s, at, gap, zone);
    let sheets = [s];
    let mut met = match seams {
        Some(seams) => {
            let start = [0, items.len()];
            let ix = Index {
                items: &items,
                start: &start,
                group_of: Vec::new(),
            };
            let on = (&ix, gap, zone, proofs);
            let (met, _) =
                met_seams(&sheets, seams, on, budget, stop).map_err(|e| named(e, operand))?;
            Some(met)
        }
        None => None,
    };
    let mut apart = Apart::default();
    loop {
        let more = own_pass(
            s,
            operand,
            (&items, met.as_deref()),
            (gap, one_sided, &apart),
            zone,
            doc,
            proofs,
            budget,
            stop,
        )?;
        match more {
            Pass::Made(own) => return Ok(own.map(|own| *own)),
            Pass::Again(more) => {
                if let Some(met) = &mut met {
                    keep_open(met, &more);
                }
                apart.add(more);
            }
        }
    }
}

/// What one pass over a sheet gives.
enum Pass {
    Made(Option<Box<Own>>),
    /// It met a joint to leave open, and is to be made again with these apart.
    Again(Apart),
}

/// [`own`]'s pass, with `apart` kept apart.
fn own_pass(
    s: &Brep,
    operand: Operand,
    (items, met): (&[Item], Option<&[crate::edges::Met]>),
    (gap, one_sided, apart): (Option<f64>, OneSided, &Apart),
    zone: f64,
    doc: Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Pass, StitchError> {
    let sheets = [s];
    let ends = met.map(joined_ends);
    let of = |i: usize, j: usize| {
        ends.as_ref().is_none_or(|ends| {
            ends.binary_search(&(i.min(j), i.max(j))).is_ok() || short_ends(&sheets, items, i, j)
        }) && apart.merges(i, j)
    };
    let groups = identify_own(items, of, budget, stop).map_err(|e| named(e, operand))?;
    if groups.is_empty() && apart.is_empty() {
        return Ok(Pass::Made(None));
    }
    let squeezed = short(s, items, &groups, budget).map_err(|e| named(e, operand))?;
    chained_own(items, &groups).map_err(|e| named(e, operand))?;
    let start = [0, items.len()];
    let ix = Index {
        items,
        start: &start,
        group_of: group_of(items.len(), &groups),
    };
    let mut b = Build {
        sheets: &sheets,
        ix: &ix,
        groups: &groups,
        draft: s.edit(),
        at: vec![None; items.len()],
        group_at: vec![None; groups.len()],
        edge_at: vec![BTreeMap::new()],
        edge_name: BTreeMap::new(),
        face_name: BTreeMap::new(),
        region_at: BTreeMap::new(),
        given_rims: Vec::new(),
        gap,
        seams: met,
        own: true,
        ask_bodies: None,
        bodies: None,
        bodies_of: None,
        proofs,
        marks: Vec::new(),
        one_sided,
        apart: apart.clone(),
        one_sided_sets: Vec::new(),
        on_wall: None,
    };
    let run = |b: &mut Build<'_>, budget: &mut Budget| {
        b.vertices(budget, stop)?;
        let (mut warnings, mut raised, mut identified) = b.accuracy(zone, budget, stop)?;
        squeeze(b, s, &squeezed, zone, budget, &mut warnings, &mut raised)?;
        let mut edges = b.edges(zone, doc, budget, stop, &mut warnings, &mut raised)?;
        if !edges.again.is_empty() {
            return Ok((warnings, raised, identified, edges));
        }
        // A join whose two edges bounded one face at one place of its surface (a sheet cut
        // open and sewn back along the cut) is a slit, not a seam: the face runs on across it.
        let ends: Vec<VertexId> = edges
            .joined
            .iter()
            .filter_map(|j| b.draft.edge(j.edge))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        let joined = edges.joined.iter().map(|j| j.edge);
        let gone = b.draft.take_out_slits(joined, doc.resolution().zone());
        edges
            .joined
            .retain(|j| gone.binary_search(&j.edge).is_err());
        if !gone.is_empty() {
            // A cut's end inside the sheet (its tip, or a vertex between two of its edges) is
            // left on no edge once the cut is out: it goes, and with it its merge's entry.
            let loose = loose_ends(&b.draft, ends);
            for &v in &loose {
                b.draft.remove_vertex(v);
            }
            identified.retain(|id| loose.binary_search(&id.vertex).is_err());
        }
        Ok::<_, StitchError>((warnings, raised, identified, edges))
    };
    let (warnings, raised, identified, edges) =
        run(&mut b, budget).map_err(|e| named(e, operand))?;
    if !edges.again.is_empty() {
        return Ok(Pass::Again(edges.again));
    }
    let (body, changes) = b
        .draft
        .finish(&doc)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))
        .map_err(|e| named(e, operand))?;
    Ok(Pass::Made(Some(Box::new(Own {
        body,
        changes,
        identified,
        joined: edges.joined,
        left: edges.left,
        warnings,
        raised,
        marks: b.marks,
        parted: !apart.is_empty(),
    }))))
}

/// Of `ends`, the vertices no edge of `draft` ends at and no shell holds alone, in id order.
fn loose_ends(draft: &scx_brep::Draft, mut ends: Vec<VertexId>) -> Vec<VertexId> {
    ends.sort_unstable();
    ends.dedup();
    let mut used: BTreeSet<VertexId> = draft
        .shells()
        .flat_map(|s| s.record().lone_vertices.clone())
        .collect();
    for e in draft.edges() {
        used.extend(e.ends());
    }
    ends.retain(|v| !used.contains(v));
    ends
}

/// The common edges the pass squeezes away, by the pin's `glue_or_squeeze` for two members
/// of one group: an edge whose 10-segment polygon is shorter than twice their distance is
/// short; a pair with no short edge is glued (its edges close at the merged vertex), and
/// its one short edge, lamina or wire, is squeezed. Decided up front, before any edit.
///
/// # Errors
///
/// [`StitchRefusal::VerticesWithinCoincidence`] where the pin glues nothing (a short
/// manifold edge, or a second short edge between the pair; it leaves the pair apart, which
/// one sheet's merged points cannot), and where scx does not squeeze: an edge with no
/// curve, a group of three or more, or a loop the squeeze would leave empty.
fn short(
    s: &Brep,
    items: &[Item],
    groups: &[Group],
    budget: &mut Budget,
) -> Result<Vec<Squeeze>, StitchError> {
    let mut group: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (g, gr) in groups.iter().enumerate() {
        for &m in &gr.members {
            if let Some(it) = items.get(m) {
                group.insert(it.vertex, g);
            }
        }
    }
    let refused = |a: VertexId, b: VertexId| {
        StitchError::Refused(StitchRefusal::VerticesWithinCoincidence {
            operand: Operand::from_raw(0),
            vertices: [a.min(b), a.max(b)],
        })
    };
    // Each pair's short edges.
    let mut pairs: BTreeMap<[VertexId; 2], Vec<EdgeId>> = BTreeMap::new();
    for e in s.edges() {
        budget.charge(UNIT)?;
        let [a, b] = e.ends();
        if a == b || !group.contains_key(&a) || group.get(&a) != group.get(&b) {
            continue;
        }
        let (Some(pa), Some(pb)) = (s.vertex(a), s.vertex(b)) else {
            return Err(StitchError::Defect(StitchDefect::Draft));
        };
        let dist = pa.point().distance(pb.point());
        let long = match &e.geometry().shape {
            EdgeShape::Curve { curve, interval } => {
                budget.charge(u64::from(SEGMENTS))?;
                polygon(curve, *interval) >= 2.0 * dist
            }
            EdgeShape::Collapsed => false,
        };
        if !long {
            pairs.entry([a.min(b), a.max(b)]).or_default().push(e.id());
        }
    }
    let mut out = Vec::with_capacity(pairs.len());
    for ([a, b], es) in pairs {
        let (&[id], Some(&g)) = (es.as_slice(), group.get(&a)) else {
            return Err(refused(a, b));
        };
        let edge = s.edge(id).ok_or(StitchError::Defect(StitchDefect::Draft))?;
        let pair = groups.get(g).is_some_and(|gr| gr.members.len() == 2);
        let curve = matches!(edge.geometry().shape, EdgeShape::Curve { .. });
        // A use's loop keeps another use once the edge leaves it.
        let kept = edge.uses().all(|u| {
            u.face().loops().all(|l| {
                let n = l.uses().count();
                let here = l.uses().filter(|x| x.record().edge == id).count();
                here == 0 || n > here
            })
        });
        if edge.fins().len() >= 2 || !pair || !curve || !kept {
            return Err(refused(a, b));
        }
        out.push(Squeeze { edge: id, group: g });
    }
    Ok(out)
}

/// The length of the polygon through `SEGMENTS + 1` equally spaced points of `curve` over
/// `interval` (the pin's `ApproximateLength`): a lower bound on its length.
pub(crate) fn polygon(curve: &Curve, interval: Extent1d) -> f64 {
    let (a, b) = (interval.min(), interval.max());
    let n = f64::from(SEGMENTS);
    let at = |k: u32| curve.point(a + (b - a) * (f64::from(k) / n));
    (0..SEGMENTS).map(|k| at(k).distance(at(k + 1))).sum()
}

/// The certified farthest distance from `p` of `curve` over `interval`, enclosed over
/// [`PIECES`] pieces; `None` when it overflows.
fn farthest(curve: &Curve, interval: Extent1d, p: Point3) -> Option<f64> {
    let (a, b) = (interval.min(), interval.max());
    let n = f64::from(PIECES);
    let mut far: f64 = 0.0;
    for k in 0..PIECES {
        let lo = a + (b - a) * (f64::from(k) / n);
        let hi = if k + 1 == PIECES {
            b
        } else {
            a + (b - a) * (f64::from(k + 1) / n)
        };
        let d = curve.point_over(Ivl::new(lo.min(hi), lo.max(hi))) - p.map(Ivl::from);
        let r = (d.x * d.x + d.y * d.y + d.z * d.z).sqrt();
        if !r.hi.is_finite() {
            return None;
        }
        far = far.max(r.hi);
    }
    Some(far)
}

/// Each squeezed edge out of the draft: out of its faces' loops, or its shell's wires, and
/// removed; its group's vertex's accuracy grown, as `Measured`, to the certified farthest
/// point of its curve, where that is beyond the vertex's reach (one raise per vertex, the
/// identification's grown in place).
fn squeeze(
    b: &mut Build<'_>,
    s: &Brep,
    squeezed: &[Squeeze],
    zone: f64,
    budget: &mut Budget,
    warnings: &mut Vec<Warning>,
    raised: &mut Vec<Raise>,
) -> Result<(), StitchError> {
    let defect = || StitchError::Defect(StitchDefect::Draft);
    for sq in squeezed {
        budget.charge(u64::from(PIECES))?;
        let edge = s.edge(sq.edge).ok_or_else(defect)?;
        let v = b
            .group_at
            .get(sq.group)
            .copied()
            .flatten()
            .ok_or_else(defect)?;
        let vertex = b.draft.vertex(v).ok_or_else(defect)?;
        let p = vertex.point();
        let before = vertex.accuracy().copied();
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(defect());
        };
        let far =
            farthest(curve, *interval, p).ok_or(StitchError::Defect(StitchDefect::Query {
                operand: Operand::from_raw(0),
                at: Entity::Edge(sq.edge),
            }))?;
        let mut faces: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        faces.sort_unstable();
        faces.dedup();
        for f in faces {
            b.draft
                .edit_face(f, |rec| {
                    for l in &mut rec.loops {
                        l.uses.retain(|u| u.edge != sq.edge);
                    }
                })
                .ok_or_else(defect)?;
        }
        let shells: Vec<_> = s.shells().map(scx_brep::Shell::id).collect();
        for sh in shells {
            if let Some(r) = b.draft.shell_mut(sh) {
                r.wires.retain(|&w| w != sq.edge);
            }
        }
        b.draft.remove_edge(sq.edge).ok_or_else(defect)?;
        let reach = before
            .as_ref()
            .map_or(zone, |r| r.acc.length().mm().max(zone));
        if far > reach {
            let after = Recorded::measured(Length::from_mm(far)).map(Arc::new);
            let a = after.as_ref().map(|r| r.acc).ok_or_else(defect)?;
            let entity = Entity::Vertex(v);
            if let Some(r) = raised.iter_mut().find(|r| r.entity == entity) {
                r.after = a;
            } else {
                raised.push(Raise {
                    entity,
                    before: before.as_ref().map_or(Accuracy::ZERO, |r| r.acc),
                    after: a,
                });
                warnings.push(Warning {
                    entity,
                    kind: scx_brep::op::WarningKind::AccuracyRaised,
                });
            }
            scx_brep::op::rewrite(
                &mut b.draft.vertex_mut(v).ok_or_else(defect)?.accuracy,
                after,
            );
        }
    }
    Ok(())
}

impl Own {
    /// What the pass did, in the result's ids through the stitch's build `b` (sheet `i`'s
    /// vertices and edges), onto the stitch's report: an edge the stitch has since cut or
    /// merged is no longer named.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn carry(
        &self,
        i: u32,
        b: &Build<'_>,
        identified: &mut Vec<Identified>,
        joined: &mut Vec<Joined>,
        left: &mut Vec<Left>,
        warnings: &mut Vec<Warning>,
        raised: &mut Vec<Raise>,
    ) -> Result<(), StitchError> {
        let k = i as usize;
        let operand = Operand::from_raw(i);
        let edge = |e: EdgeId| b.edge_of(k, e).ok().filter(|&x| b.draft.edge(x).is_some());
        let entity = |x: Entity| match x {
            Entity::Vertex(v) => b.vertex_of(k, v).ok().map(Entity::Vertex),
            Entity::Edge(e) => edge(e).map(Entity::Edge),
            _ => None,
        };
        for id in &self.identified {
            identified.push(Identified {
                vertex: b.vertex_of(k, id.vertex)?,
                members: id.members.iter().map(|&(_, v)| (operand, v)).collect(),
                kept: (operand, id.kept.1),
                spread: id.spread,
            });
        }
        joined.extend(self.joined.iter().filter_map(|j| {
            edge(j.edge).map(|e| Joined {
                edge: e,
                gap: j.gap,
                marks: j.marks.clone(),
            })
        }));
        let open = |e: EdgeId| b.draft.edge(e).is_some_and(|x| x.fins().count() == 1);
        // The open pieces of each edge of a joint left open, each with its middle and its length: a
        // sheet that came after may have cut the edge.
        let mut parts: BTreeMap<EdgeId, Vec<(EdgeId, Point3, f64)>> = BTreeMap::new();
        for l in &self.left {
            if let Left::OneSided { edge, with } = l {
                parts.extend([(*edge, Vec::new()), (*with, Vec::new())]);
            }
        }
        if !parts.is_empty() {
            for (&e, &(of, was)) in &b.edge_name {
                let Some(all) = parts.get_mut(&was).filter(|_| of == operand && open(e)) else {
                    continue;
                };
                if let Some(EdgeShape::Curve { curve, interval }) =
                    b.draft.edge(e).and_then(scx_brep::Edge::shape)
                {
                    all.push((e, curve.point(interval.mid()), polygon(curve, *interval)));
                }
            }
        }
        for l in &self.left {
            match l {
                Left::Ambiguous { edge: e, partners } => {
                    if let Some(e) = edge(*e).filter(|&e| open(e)) {
                        let mut partners: Vec<EdgeId> =
                            partners.iter().filter_map(|&p| edge(p)).collect();
                        partners.sort_unstable();
                        left.push(Left::Ambiguous { edge: e, partners });
                    }
                }
                Left::OneSided { edge: e, with } => {
                    let [of, to] = [e, with].map(|x| parts.get(x).map_or(&[][..], Vec::as_slice));
                    let mut pairs = BTreeSet::new();
                    for (x, all) in of.iter().map(|x| (x, to)).chain(to.iter().map(|x| (x, of))) {
                        let near = all.iter().map(|y| (x.1.distance(y.1), y));
                        let near = near.min_by(|a, b| a.0.total_cmp(&b.0).then(a.1.0.cmp(&b.1.0)));
                        // beside each other, and not one after the other
                        if let Some((d, y)) = near
                            && d < 0.5 * x.2.max(y.2)
                        {
                            pairs.insert((x.0.min(y.0), x.0.max(y.0)));
                        }
                    }
                    let named = pairs.into_iter();
                    left.extend(named.map(|(edge, with)| Left::OneSided { edge, with }));
                }
                Left::Undecided {
                    edge: e,
                    with,
                    lower,
                    upper,
                    allowance,
                    spent,
                } => {
                    if let (Some(e), Some(with)) = (edge(*e).filter(|&e| open(e)), entity(*with)) {
                        left.push(Left::Undecided {
                            edge: e,
                            with,
                            lower: *lower,
                            upper: *upper,
                            allowance: *allowance,
                            spent: *spent,
                        });
                    }
                }
            }
        }
        warnings.extend(self.warnings.iter().filter_map(|w| {
            entity(w.entity).map(|entity| Warning {
                entity,
                kind: w.kind,
            })
        }));
        raised.extend(self.raised.iter().filter_map(|r| {
            entity(r.entity).map(|entity| Raise {
                entity,
                before: r.before,
                after: r.after,
            })
        }));
        Ok(())
    }
}

/// `e` with the own pass's operand (0) named `operand`, and a failure of the pass's draft that
/// sheet's.
fn named(e: StitchError, operand: Operand) -> StitchError {
    e.of_sheet(operand).named(&|x: Operand, at| {
        let x = if x == Operand::from_raw(0) {
            operand
        } else {
            x
        };
        (x, at)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn named_moves_only_operand_zero() {
        let e = StitchError::Refused(StitchRefusal::VerticesWithinCoincidence {
            operand: Operand::from_raw(0),
            vertices: [VertexId::from_raw(1), VertexId::from_raw(2)],
        });
        assert_eq!(
            named(e, Operand::from_raw(3)),
            StitchError::Refused(StitchRefusal::VerticesWithinCoincidence {
                operand: Operand::from_raw(3),
                vertices: [VertexId::from_raw(1), VertexId::from_raw(2)],
            })
        );
    }
}
