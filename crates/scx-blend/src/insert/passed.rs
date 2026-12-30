// Written for solidcorex. Apache-2.0.
//! The edges a round rolls over and back, read off the plan once (row `PF12016`): each rail and
//! each face written asks for them.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, Draft, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};

use super::{BlendFace, InsertError, Plan, spend};
use crate::plan::Back;

/// How many of the draft's edge slots are read for one charge and one look at the stop.
const BLOCK: usize = 64;

/// The plan's roll-ons off a run's face and back onto it.
#[derive(Debug, Default)]
pub(super) struct Passed {
    /// The closed edge of a one-link chain whose run rolls on round it, and the edges it crosses
    /// ([`super::Insert::creased_ring`]).
    pub(super) creased: Option<(EdgeId, Vec<EdgeId>)>,
    /// The roll-ons that come back before their link ends ([`crate::plan::Planned::backs`]).
    pub(super) backs: Vec<Back>,
    /// By an edge of either: its chain and the edges its round crosses and comes back over.
    over: BTreeMap<EdgeId, (usize, BTreeSet<EdgeId>)>,
    /// By an edge of [`Self::backs`]: the faces rolled off and onto.
    faces: BTreeSet<(EdgeId, FaceId)>,
    /// By such a chain and a face it rolls onto: the one face it rolled off to get there, `None`
    /// where they are two.
    off: BTreeMap<(usize, FaceId), Option<FaceId>>,
}

impl Passed {
    /// Reads `plan` of `body`: a unit a chain and a unit a roll-on.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    pub(super) fn read(
        plan: &Plan,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut out = Self::default();
        for (chain, c) in plan.chains().iter().enumerate() {
            spend(budget, stop)?;
            if c.seams().is_empty() {
                continue;
            }
            let mut creases: BTreeSet<EdgeId> = BTreeSet::new();
            for s in c.seams() {
                spend(budget, stop)?;
                if s.next.is_some() {
                    creases.insert(s.boundary);
                }
            }
            let backs = c.backs(&mut || spend(budget, stop))?;
            for b in &backs {
                out.faces.extend([(b.edge, b.off), (b.edge, b.onto)]);
                let over = out.over.entry(b.edge).or_default();
                over.0 = chain;
                over.1.extend([b.boundary, b.again]);
            }
            let crossed = !backs.is_empty();
            out.backs.extend(backs);
            let ring = match c.chain().links() {
                [link] if !creases.is_empty() => (link.pieces().ends(body))
                    .is_some_and(|[a, b]| a == b)
                    .then(|| link.lead()),
                _ => None,
            };
            if let Some(edge) = ring {
                let over = out.over.entry(edge).or_default();
                over.0 = chain;
                over.1.extend(&creases);
                out.creased
                    .get_or_insert_with(|| (edge, creases.into_iter().collect()));
            }
            if !crossed && ring.is_none() {
                continue;
            }
            let runs = c.trace().map_or(&[][..], crate::Trace::runs);
            for s in c.seams() {
                spend(budget, stop)?;
                let faces = runs.get(c.rolled_off(s)).map(crate::Run::faces);
                let off = faces.and_then(|f| f.get(s.at.rail).copied());
                (out.off.entry((chain, s.at.onto)))
                    .and_modify(|had| *had = had.filter(|_| *had == off))
                    .or_insert(off);
            }
        }
        Ok(out)
    }

    /// The chain and the edges the round of `f` crosses and comes back over.
    fn of(&self, f: &BlendFace) -> Option<&(usize, BTreeSet<EdgeId>)> {
        if self.over.is_empty() {
            return None;
        }
        f.edges().iter().find_map(|e| self.over.get(&e))
    }

    /// Whether `f` is of the closed round ([`Self::creased`]).
    pub(super) fn is_creased(&self, f: &BlendFace) -> bool {
        self.creased.as_ref().is_some_and(|(e, _)| f.covers(*e))
    }

    /// Whether the round of `f` rolls off `face` or onto it, and back before its link ends.
    pub(super) fn is_back(&self, f: &BlendFace, face: FaceId) -> bool {
        !self.faces.is_empty() && f.edges().iter().any(|e| self.faces.contains(&(e, face)))
    }

    /// The face the round of `f` rolled off to get onto `face`; `None` where it is not one that
    /// rolls over an edge and back, or where it rolled off two.
    pub(super) fn rolled_off(&self, f: &BlendFace, face: FaceId) -> Option<FaceId> {
        let (chain, _) = self.of(f)?;
        self.off.get(&(*chain, face)).copied().flatten()
    }

    /// Every edge the rounds of `got` cross and come back over, each once.
    pub(super) fn crossed_by(&self, got: &[BlendFace]) -> BTreeSet<EdgeId> {
        (got.iter().filter_map(|f| self.of(f)))
            .flat_map(|(_, over)| over.iter().copied())
            .collect()
    }
}

/// The draft's edges at each of `at`, or at every vertex, in one pass over all its edge slots, the
/// freed ones too: each block of them is paid for, and the stop asked, before it is read ([`scx_brep::Vertex::edges`] over a draft walks them
/// for every vertex asked, and tells no one).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn edges_at(
    draft: &Draft,
    at: Option<&BTreeSet<VertexId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<VertexId, Vec<EdgeId>>, InsertError> {
    let mut out: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    if at.is_some_and(BTreeSet::is_empty) {
        return Ok(out);
    }
    let slots = draft.edge_slots();
    for first in (0..slots).step_by(BLOCK) {
        #[cfg(test)]
        crate::trace::sets_the_stop(stop, budget.used());
        stop.check()?;
        let block = first..slots.min(first + BLOCK);
        budget.charge(block.len() as u64)?;
        for slot in block {
            let id = u32::try_from(slot).ok().map(EdgeId::from_raw);
            let Some(e) = id.and_then(|id| draft.edge(id)) else {
                continue;
            };
            let [a, b] = e.ends();
            for v in [Some(a), (a != b).then_some(b)].into_iter().flatten() {
                if at.is_none_or(|at| at.contains(&v)) {
                    out.entry(v).or_default().push(e.id());
                }
            }
        }
    }
    Ok(out)
}

/// The edges `face` uses twice, its seams, with their ends: a unit for each use of the face's.
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn seams_of(
    draft: &Draft,
    face: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(EdgeId, [VertexId; 2])>, InsertError> {
    let mut met: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut twice: Vec<EdgeId> = Vec::new();
    let rec = draft.face(face).map(scx_brep::Face::record);
    for u in rec.iter().flat_map(|r| &r.loops).flat_map(|l| &l.uses) {
        spend(budget, stop)?;
        let n = met.entry(u.edge).or_default();
        *n += 1;
        if *n == 2 {
            twice.push(u.edge);
        }
    }
    Ok((twice.into_iter())
        .filter_map(|e| Some((e, draft.edge(e)?.ends())))
        .collect())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::op::PlainCx;
    use scx_brep::{Document, EdgeUse, LoopRecord};
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    /// A post, its side with a seam, as a draft with `more` closed edges on the side and as many
    /// slots of edges added and taken out again.
    fn post(more: usize) -> (Draft, FaceId, EdgeId) {
        let doc = Document::default();
        let mut own = PlainCx::new();
        let [r, h] = [10.0, 20.0].map(Length::from_mm);
        let b = scx_make::cylinder(&Frame::WORLD, r, h, &mut own.cx(&doc))
            .unwrap()
            .body;
        let mut draft = b.edit();
        let (side, seam) = (draft.faces())
            .find_map(|f| {
                let uses: Vec<EdgeId> = (f.record().loops.iter())
                    .flat_map(|l| l.uses.iter().map(|u| u.edge))
                    .collect();
                let twice = |e: &&EdgeId| uses.iter().filter(|x| x == e).count() == 2;
                Some((f.id(), *uses.iter().find(twice)?))
            })
            .unwrap();
        let like: EdgeUse = (draft.face(side).unwrap().record().loops.iter())
            .flat_map(|l| &l.uses)
            .find(|u| u.edge != seam)
            .unwrap()
            .clone();
        let rim = draft.edge(like.edge).unwrap().geometry().clone();
        for _ in 0..more {
            let gone = draft.add_edge(rim.clone()).unwrap();
            let mut on = like.clone();
            on.edge = draft.add_edge(rim.clone()).unwrap();
            let loops = &mut draft.face_mut(side).unwrap().loops;
            loops.push(LoopRecord::new(vec![on]));
            draft.remove_edge(gone);
        }
        (draft, side, seam)
    }

    /// Asks `read` with every grant short of what it takes, with that, and with a stop: only the
    /// whole answers. Gives what it takes.
    fn paid<T>(read: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>) -> u64 {
        let mut all = Budget::unlimited();
        read(&mut all, &Stop::new()).ok().unwrap();
        let whole = all.used();
        for grant in (0..whole).step_by(usize::try_from(whole / 16).unwrap().max(1)) {
            let got = read(&mut Budget::new(grant), &Stop::new());
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{grant}");
        }
        assert!(read(&mut Budget::new(whole), &Stop::new()).is_ok());
        let stop = Stop::new();
        stop.set();
        let mut none = Budget::unlimited();
        assert!(matches!(read(&mut none, &stop), Err(InsertError::Stopped)));
        assert_eq!(none.used(), 0);
        whole
    }

    /// The freed slots are paid for as the others are, on a miss too.
    #[test]
    fn the_edges_at_a_vertex_are_paid_for_by_the_slots() {
        for more in [0, 300, 600] {
            let (mut draft, _, seam) = post(more);
            let ends = draft.edge(seam).unwrap().ends();
            let at = BTreeSet::from(ends);
            let whole = paid(|budget, stop| edges_at(&draft, Some(&at), budget, stop));
            assert_eq!(whole, draft.edge_slots() as u64);
            assert!(whole >= 2 * more as u64);
            let got = edges_at(&draft, Some(&at), &mut Budget::unlimited(), &Stop::new()).unwrap();
            for v in ends {
                let want: Vec<EdgeId> = (draft.vertex(v).unwrap().edges())
                    .map(scx_brep::Edge::id)
                    .collect();
                assert_eq!(got[&v], want);
            }
            // a vertex nothing ends at
            let like = draft.vertex(ends[0]).unwrap().point();
            let alone = (draft.add_vertex(scx_brep::VertexRecord::new(like))).unwrap();
            let at = BTreeSet::from([alone]);
            let mut budget = Budget::unlimited();
            let got = edges_at(&draft, Some(&at), &mut budget, &Stop::new()).unwrap();
            assert!(got.is_empty());
            assert_eq!(budget.used(), whole);
        }
    }

    /// A stop set while the slots are read ends the pass at the next block, among the freed ones too,
    /// and nothing past that block is paid for.
    #[test]
    fn a_late_stop_ends_the_pass_at_the_next_block() {
        let (draft, _, seam) = post(600);
        let at = BTreeSet::from(draft.edge(seam).unwrap().ends());
        let whole = draft.edge_slots() as u64;
        let block = BLOCK as u64;
        for k in 1..whole / block {
            let mut budget = Budget::unlimited();
            let got = crate::trace::stops_after(k * block, |stop| {
                edges_at(&draft, Some(&at), &mut budget, stop)
            });
            assert!(matches!(got, Err(InsertError::Stopped)), "{k}");
            assert_eq!(budget.used(), k * block);
        }
    }

    /// A face's seam is told by one walk of its uses, however many edges it has; a face without one
    /// takes the same walk.
    #[test]
    fn a_faces_seams_are_paid_for_by_its_uses() {
        for more in [0, 300, 600] {
            let (draft, side, seam) = post(more);
            let ends = draft.edge(seam).unwrap().ends();
            let got = seams_of(&draft, side, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert_eq!(got, vec![(seam, ends)]);
            assert_eq!(paid(|b, s| seams_of(&draft, side, b, s)), 4 + more as u64);
        }
        let (draft, side, _) = post(0);
        let flat = (draft.faces().map(scx_brep::Face::id))
            .find(|f| *f != side)
            .unwrap();
        assert_eq!(paid(|b, s| seams_of(&draft, flat, b, s)), 1);
        let got = seams_of(&draft, flat, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(got.is_empty());
    }
}
