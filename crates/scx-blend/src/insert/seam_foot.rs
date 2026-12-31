// Written for solidcorex. Apache-2.0.
//! A support's seam whose foot goes with the strip a chain takes, the foot no vertex of the
//! chain (rows `PF7121`, `PF7144`): it stands on the side edge that runs on from the chain's
//! corner (a post's top rim past the corner of a cut across it), and another link's rail ends
//! on that side edge past it. The rail on the seam's own face ends short of the side edge, at
//! the corner's mitre, so no walk from its end finds the foot ([`Insert::seam_crossings`]).
//!
//! The seam runs from its foot to its far end `W`, on a hole's edge or another rim, which the
//! chain leaves. The strip's border passes over it once, or three times where kept wall stands
//! between the corner's round and the strip. The seam is kept from `W` to the first passage met
//! going from there, which leaves the strip, and ends on that rail. What is nearer the foot
//! goes: the strip with its faces, and a stretch of kept wall there needs no seam, as the strip
//! parts it from the rest. The seam is not moved, and the blend is not split at it.

use super::{
    BlendFace, EdgeId, FaceId, FaceRail, FacingCrest, Insert, InsertError, Point3, VertexId, spend,
};
use scx_brep::seam::{
    Bound, Contacts, Found, Met, OnWall, SeamEdge, Stand, Turn, Unread, seam_edges,
};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::frame::Sense;

/// Where a rail is cut for a seam whose foot goes.
#[derive(Debug, Clone, Copy)]
pub(super) struct FootCut {
    /// The rail: its chain, face and side.
    pub(super) rail: [usize; 3],
    pub(super) t: f64,
    pub(super) seam: EdgeId,
    /// The seam's vertex on the side edge, which goes.
    pub(super) foot: VertexId,
    /// What it owes where the reading is not proved.
    pub(super) owed: Option<Owed>,
}

/// One passage of a rail over a seam.
struct Passage {
    rail: [usize; 3],
    t: f64,
    /// How far along the seam from its foot, in its parameter.
    along: f64,
    /// Whether the kept face lies past it, going from the foot.
    out: bool,
}

/// A blend face with its place, chain and face, and the old vertices its ends are made at.
type Link<'b> = ([usize; 2], &'b BlendFace, [VertexId; 2]);

/// The links of the chains that border one strip with those that end at `v`: chains that share a
/// corner (the two rounds of a mitre are a chain each). The rails of any other chain are met
/// after the blend, as a hole's are.
fn strip<'b>(links: &[Link<'b>], v: VertexId) -> Vec<Link<'b>> {
    let mut at = vec![v];
    let mut chains: Vec<usize> = Vec::new();
    while let Some(v) = at.pop() {
        for ([chain, _], _, _) in links.iter().filter(|l| l.2.contains(&v)) {
            if !chains.contains(chain) {
                chains.push(*chain);
                at.extend(links.iter().filter(|l| l.0[0] == *chain).flat_map(|l| l.2));
            }
        }
    }
    links
        .iter()
        .filter(|l| chains.contains(&l.0[0]))
        .copied()
        .collect()
}

/// What one rail's reading owes, `None` where it is proved.
struct Reading {
    owed: Option<Owed>,
}

impl Insert<'_> {
    /// The cuts for the seams whose feet go at the corners of the chains `all`, before any rail
    /// is written. `facing` are the crest ends that meet
    /// one another, whose seams [`Self::seam_crossings`] reads.
    ///
    /// # Errors
    ///
    /// [`InsertError::SeamUndecided`] where a rail's meeting with such a seam is not decided, or
    /// the passage nearest the seam's far end does not lead out of the strip.
    // perf: PF7121: one walk per rail end and side edge that runs on across a seam's vertex; only
    // where another link's rail takes the foot, one read of each rail on that face
    pub(super) fn foot_cuts(
        &self,
        all: &[Vec<BlendFace>],
        facing: &[FacingCrest],
        budget: &mut Budget,
    ) -> Result<Vec<FootCut>, InsertError> {
        let mut links: Vec<Link<'_>> = Vec::new();
        for (chain, got) in all.iter().enumerate() {
            for (i, f) in got.iter().enumerate() {
                let Some(ends) = self.old_ends(f) else {
                    continue;
                };
                let ends = if f.against { [ends[1], ends[0]] } else { ends };
                links.push(([chain, i], f, super::seam_keys(f, ends)));
            }
        }
        let mut corners: Vec<VertexId> = links
            .iter()
            .filter(|(_, _, [a, b])| a != b)
            .flat_map(|l| l.2)
            .collect();
        corners.sort_unstable();
        corners.dedup();
        let mut cuts: Vec<FootCut> = Vec::new();
        for v in corners {
            let others: Vec<EdgeId> = self.plan.corner(v).map_or_default(|c| c.others().to_vec());
            let mut near: Option<Vec<Link<'_>>> = None;
            for x in others {
                if facing.iter().any(|&(a, e, _)| a == v && e == x)
                    || !crate::chain::side_chain(self.body, x, v).is_ok_and(|s| !s.is_empty())
                {
                    continue;
                }
                let near = near.get_or_insert_with(|| strip(&links, v));
                for (seam, foot, face) in self.feet_gone(near, v, x, budget)? {
                    if cuts.iter().any(|c| c.seam == seam) {
                        continue;
                    }
                    cuts.extend(self.foot_cut(near, (seam, foot, face), budget)?);
                }
            }
        }
        Ok(cuts)
    }

    /// The seams of side edge `x`'s faces whose feet on it a rail ending at corner `v` passes,
    /// each with its foot and face; without those a rail on the seam's own face passes, which
    /// [`Self::seam_crossings`] cuts.
    fn feet_gone(
        &self,
        links: &[Link<'_>],
        v: VertexId,
        x: EdgeId,
        budget: &mut Budget,
    ) -> Result<Vec<(EdgeId, VertexId, FaceId)>, InsertError> {
        let on: Vec<FaceId> = self
            .draft
            .edge(x)
            .map_or_default(|e| e.fins().map(|f| f.face).collect());
        let mut gone: Vec<(EdgeId, VertexId, FaceId)> = Vec::new();
        let mut own: Vec<EdgeId> = Vec::new();
        for (_, f, ends) in links {
            for r in f.rails().iter().filter(|r| !r.is_pole()) {
                if !on.contains(&r.face()) {
                    continue;
                }
                let at = [r.over().min(), r.over().max()].map(|t| r.curve().point(t));
                for (_, q) in ends.iter().zip(at).filter(|&(&w, _)| w == v) {
                    for s in self.seam_steps_to(x, v, q, budget)? {
                        let Some(seam) = s.seam.and_then(|e| self.draft.edge(e)) else {
                            continue;
                        };
                        let mut faces = seam.fins().map(|f| f.face);
                        let (Some(face), Some(twin), None) =
                            (faces.next(), faces.next(), faces.next())
                        else {
                            continue;
                        };
                        if face != twin {
                            continue;
                        }
                        if face == r.face() {
                            own.push(seam.id());
                        }
                        if !gone.iter().any(|g| g.0 == seam.id()) {
                            gone.push((seam.id(), s.at, face));
                        }
                    }
                }
            }
        }
        gone.retain(|g| !own.contains(&g.0));
        Ok(gone)
    }

    /// The cut of `seam`, which ends at `foot` on `face`: at the passage nearest its far end.
    /// `None` where no rail of `links` passes over it, and its re-end refuses.
    fn foot_cut(
        &self,
        links: &[Link<'_>],
        (seam, foot, face): (EdgeId, VertexId, FaceId),
        budget: &mut Budget,
    ) -> Result<Option<FootCut>, InsertError> {
        let undecided = |edge: EdgeId| InsertError::SeamUndecided { face, seam, edge };
        let zone = self.body.resolution().zone().mm();
        let Some(piece) = seam_edges(self.draft, face, zone)
            .map_err(|_| undecided(seam))?
            .into_iter()
            .find(|s| s.edge == seam && !s.slit)
        else {
            return Ok(None);
        };
        let mut passed: Vec<Passage> = Vec::new();
        let mut owed: Option<Owed> = None;
        for &([chain, i], f, _) in links {
            for (j, r) in f.rails().iter().enumerate() {
                if r.is_pole() || r.face() != face {
                    continue;
                }
                let read = self
                    .foot_rail(([chain, i, j], f, r), (&piece, foot), &mut passed, budget)?
                    .ok_or_else(|| undecided(f.lead()))?;
                // the reader's own debt says more than a rail's gap
                if owed.is_none_or(|o| o == Owed::RailEnd) {
                    owed = read.owed.or(owed);
                }
            }
        }
        let Some(last) = passed.iter().max_by(|a, b| a.along.total_cmp(&b.along)) else {
            return Ok(None);
        };
        if !last.out {
            return Err(undecided(seam));
        }
        Ok(Some(FootCut {
            rail: last.rail,
            t: last.t,
            seam,
            foot,
            owed,
        }))
    }

    /// Reads rail `r` against `piece`, adding its passages. `None` where it is not decided, or
    /// the rail ends on the seam past every passage. An unproved reading is taken as the seam's
    /// cut across a hole takes it (`scx_brep::seam`, row `PF7087`), in either mode: never a
    /// crossing that only the pcurve makes, and only where what it rests on has a name.
    fn foot_rail(
        &self,
        (rail, f, r): ([usize; 3], &BlendFace, &FaceRail),
        (piece, foot): (&SeamEdge, VertexId),
        passed: &mut Vec<Passage>,
        budget: &mut Budget,
    ) -> Result<Option<Reading>, InsertError> {
        spend(budget, self.stop)?;
        let over = r.over();
        let sampled = f.sampled().is_some();
        let on_wall = OnWall {
            curve: r.curve(),
            pcurve: r.on_support(),
            over,
            gap: match r.bound() {
                None => Bound::Unknown,
                Some(b) if sampled => Bound::Sampled(b),
                Some(b) => Bound::Proved(b),
            },
            held: [None; 2],
        };
        let (found, owed) = match piece.piece.meets(&on_wall, budget, self.stop) {
            Ok(Met::Miss) => return Ok(Some(Reading { owed: None })),
            Ok(Met::Contacts(c)) => (c, None),
            Ok(Met::Undecided(u)) => {
                let zone = self.body.resolution().zone().mm();
                let Some(u) = u.unproved.filter(|u| {
                    sampled
                        || u.owed.is_some()
                        || matches!(on_wall.gap, Bound::Proved(g) if g <= zone)
                }) else {
                    return Ok(None);
                };
                let owed = u.owed.or_else(|| sampled.then_some(Owed::RailEnd));
                match u.found {
                    Found::Miss => return Ok(Some(Reading { owed })),
                    Found::Contacts(_) if u.as_pcurve => return Ok(None),
                    Found::Contacts(c) => (c, owed),
                }
            }
            Err(Unread::Stopped) => return Err(InsertError::Stopped),
            Err(Unread::Exhausted) => {
                // the budget's own refusal
                budget.charge(budget.remaining().saturating_add(1))?;
                return Ok(None);
            }
        };
        let Contacts {
            events,
            ends,
            along,
        } = found;
        let Some(back) = self
            .loop_runs_back(f, r.face(), budget)?
            .filter(|_| along.is_empty())
        else {
            return Ok(None);
        };
        // the piece's sides are told along it, from its start
        let turned = piece.ends[0] != foot;
        let its = piece.piece.interval();
        let from_foot = |stand: Stand| {
            let s = match stand {
                Stand::Inside(s) => s,
                Stand::End(0) => its.min(),
                Stand::End(_) => its.max(),
            };
            if turned { its.max() - s } else { s - its.min() }
        };
        let points: [Point3; 2] = [over.min(), over.max()].map(|t| r.curve().point(t));
        let mut far = f64::NEG_INFINITY;
        for e in &events {
            let Turn::Cross { ahead } = e.turn else {
                continue;
            };
            let at = r.curve().point(e.t);
            // at the seam's own end, or so near the rail's that the cut is no vertex of its own
            if matches!(e.stand, Stand::End(_))
                || points.iter().any(|p| p.distance(at) <= self.reach)
            {
                return Ok(None);
            }
            let along = from_foot(e.stand);
            far = far.max(along);
            passed.push(Passage {
                rail,
                t: e.t,
                along,
                out: (ahead != back) != turned,
            });
        }
        if ends.iter().flatten().any(|e| from_foot(e.stand) >= far) {
            return Ok(None);
        }
        Ok(Some(Reading { owed }))
    }

    /// Whether the loop of `face` runs along the rail of `f` against its parameter. `None` where
    /// no one use of the edge the rail replaces says so. A rail on a face its run rolled onto
    /// ([`crate::plan::Seam`]) goes on the way it came: the face its own run's rail is on says so.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, for what is read of the rounds that roll over an edge: each link
    /// over one whole, and each use of a face asked.
    pub(super) fn loop_runs_back(
        &self,
        f: &BlendFace,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        // round a closed chain, where the draft's use of the edge may be a rail's by now
        if let Some(b) = (self.passed.back_of(f, face)).filter(|b| b.kept.is_some()) {
            let off = if face == b.onto { b.off } else { face };
            return self.edge_runs_back(f, off, budget);
        }
        // of several, the one off a face of the rail's own edge
        for n in self.passed.whole_on(face) {
            spend(budget, self.stop)?;
            if self.closes(n.far)
                && let Some(back) = self.edge_runs_back(f, n.off, budget)?
            {
                return Ok(Some(back));
            }
        }
        Ok(self.replaced_runs_back(f, face))
    }

    /// [`Self::loop_runs_back`] of a rail that takes the place of an edge the face had.
    fn replaced_runs_back(&self, f: &BlendFace, face: FaceId) -> Option<bool> {
        let face = self.rolled_from(f, face).unwrap_or(face);
        let (old, against) = self.rolls.replaced(face, f.lead(), &self.cleared).ok()?;
        let against = against != f.against;
        // a run's rail that takes the edge's place before its pieces are read (one that comes
        // back before its link ends) leaves the face as it was before the round to say so
        let now = self.draft.face(face)?.record();
        let holds =
            |r: &scx_brep::FaceRecord| r.loops.iter().any(|l| l.uses.iter().any(|u| u.edge == old));
        let rec = if holds(now) {
            now
        } else {
            self.body.face(face)?.record()
        };
        let mut uses = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .filter(|u| u.edge == old);
        let (one, None) = (uses.next()?, uses.next()) else {
            return None;
        };
        Some((one.sense == Sense::Reversed) != against)
    }

    /// Whether the loop of `face`, one of `f`'s own edge's, runs along the rail of `f` against its
    /// parameter, as the edge's one use in the body says. The draft may have another rail of the edge
    /// in that use's place by then. `None` where the edge has no one use on the face.
    /// A unit for each loop and use read.
    fn edge_runs_back(
        &self,
        f: &BlendFace,
        face: FaceId,
        budget: &mut Budget,
    ) -> Result<Option<bool>, InsertError> {
        let mut own = None;
        let on = self.body.face(face);
        for l in on.iter().flat_map(|x| &x.record().loops) {
            super::ring::pay(1 + l.uses.len(), budget, self.stop)?;
            for u in l.uses.iter().filter(|u| u.edge == f.lead()) {
                if own.replace(u.sense).is_some() {
                    return Ok(None);
                }
            }
        }
        Ok(own.map(|sense| (sense == Sense::Reversed) != f.against))
    }

    /// The face of `f`'s own edge that the rail on `face` rolled off, where the closed round `f`
    /// is of rolled onto it along its edge ([`super::passed::Passed`]). `None` elsewhere, and
    /// where its two rails each did.
    fn rolled_from(&self, f: &BlendFace, face: FaceId) -> Option<FaceId> {
        (self.passed.rolled_off(f, face)).filter(|_| !self.uses(face, f.lead()))
    }
}
