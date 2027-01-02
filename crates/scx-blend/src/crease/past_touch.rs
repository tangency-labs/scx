// Written for solidcorex. Apache-2.0.
//! What the region of a turned round may change where it is run on out through an end plane that touches
//! its edge ([`super::turned_cap`], row `PF3983`).
//!
//! It is run on past that plane as past the end of the part, which holds only where it goes through the end
//! face `g` itself: a face across one of `g`'s edges, none of the round's own two, bounds what stands beside or
//! under `g`, and one that is cut shows the region in it (row `PF11417`: `g` closes a round that is less deep
//! than this one, and the wall goes on below; the right end there, on both faces, is row `PF11464`).
//!
//! **Tools of several rounds.** One Boolean takes the regions of rounds that turn into each other, and its
//! changes are those of all of them. A face beside `g` that another of them cut is refused as well: whose cut
//! it is does not say that this one's region is not in it too.
//!
//! **Cost.** A unit for each record of the step's changes and of the steps' before it, once a step and read
//! into indexes; then one for each edge of `g`, each fin of it and each face that fin's went to, found
//! changed or not. The stop is polled with each.

use std::collections::BTreeSet;

use scx_brep::{Brep, Changes, FaceId, KeptIndex};
use scx_num::budget::{Budget, Stop};

use super::Round;
use crate::InsertError;

/// One unit, and the stop.
fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    budget.charge(1)?;
    stop.check()?;
    Ok(())
}

/// A step's changes and those before it, read once for every face asked after.
pub(super) struct Reach {
    /// The faces of the step's input that it changed ([`crate::room::touched`]).
    changed: BTreeSet<FaceId>,
    /// Where the faces of the body blended went in the steps before, none before the first.
    before: Option<KeptIndex<FaceId>>,
}

impl Reach {
    /// The step's changes `changes`, after the steps `so_far`.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn of(
        so_far: Option<&Changes>,
        changes: &Changes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let c = &changes.faces;
        let mut changed = BTreeSet::new();
        for id in (c.replaced.iter().map(|(id, _)| *id))
            .chain(c.split.iter().map(|s| s.from))
            .chain(c.removed.iter().copied())
        {
            pay(budget, stop)?;
            changed.insert(id);
        }
        for m in &c.merged {
            pay(budget, stop)?;
            for &id in &m.absorbed {
                pay(budget, stop)?;
                changed.insert(id);
            }
        }
        let before = so_far
            .map(|c| c.faces.kept_index(|_| pay(budget, stop)))
            .transpose()?;
        Ok(Self { changed, before })
    }

    /// Whether the step changed a face that `f`, one of the body blended, went to before it.
    pub(super) fn cut(
        &self,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        pay(budget, stop)?;
        let Some(before) = &self.before else {
            return Ok(self.changed.contains(&f));
        };
        for now in before.of(f) {
            pay(budget, stop)?;
            if self.changed.contains(&now) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The face of `body` that the region of the turned round `r` cut beside the end face `g`: across an
    /// edge of it, and no face of the round's own (module docs).
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    pub(super) fn past(
        &self,
        body: &Brep,
        r: &Round,
        g: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<FaceId>, InsertError> {
        let mut seen = BTreeSet::from([g, r.faces[0], r.faces[1]]);
        for u in body.face(g).into_iter().flat_map(scx_brep::Face::uses) {
            pay(budget, stop)?;
            for fin in body
                .edge(u.record().edge)
                .into_iter()
                .flat_map(scx_brep::Edge::fins)
            {
                pay(budget, stop)?;
                if !seen.insert(fin.face) {
                    continue;
                }
                if self.cut(fin.face, budget, stop)? {
                    return Ok(Some(fin.face));
                }
            }
        }
        Ok(None)
    }
}
