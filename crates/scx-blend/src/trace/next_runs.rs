// Written for solidcorex. Apache-2.0.
//! Which run of a chain a roll-on goes on to (row `PF12924`).
//!
//! A chain is asked this for each rail that leaves its face across a smooth seam, and most answers
//! are "none". So the runs are listed once by a face they lie on with a vertex they end at, and by
//! the edges they run over, and each question looks only at the runs listed there, in the chain's
//! order. Every edge, run and list read is paid for before it is read, and the stop is asked there.

use std::collections::{BTreeMap, BTreeSet};

use super::Run;
use crate::EdgePieces;
use crate::flat::Halt;
use scx_brep::{Brep, EdgeId, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};

/// What is read of a run here.
pub(crate) trait Link {
    /// The edges it runs over.
    fn over(&self) -> &EdgePieces;
    /// The two faces it lies on.
    fn on(&self) -> [FaceId; 2];
}

impl Link for Run {
    fn over(&self) -> &EdgePieces {
        self.pieces()
    }

    fn on(&self) -> [FaceId; 2] {
        self.faces()
    }
}

/// The runs of a chain, listed by what a roll-on asks for; read at the first question.
pub(crate) struct NextRuns<'a, L = Run> {
    body: &'a Brep,
    runs: &'a [L],
    lists: Option<Lists>,
    /// The run last asked for, with the runs that share an edge with it, itself among them.
    sharing: Option<(usize, BTreeSet<usize>)>,
}

/// The places of the runs in the chain, each list in its order.
#[derive(Default)]
struct Lists {
    at: BTreeMap<(FaceId, VertexId), Vec<usize>>,
    over: BTreeMap<EdgeId, Vec<usize>>,
    /// The vertices each ends at ([`EdgePieces::ends`]).
    ends: Vec<Option<[VertexId; 2]>>,
}

/// Pays for one step and asks the stop, before it is made.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    #[cfg(test)]
    tests::tick(stop);
    stop.check().map_err(|_| Halt::Stopped)?;
    budget.charge(1).map_err(Halt::Exhausted)
}

impl Lists {
    fn of<L: Link>(
        body: &Brep,
        runs: &[L],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, Halt> {
        let mut lists = Self::default();
        for (i, run) in runs.iter().enumerate() {
            for e in run.over().iter() {
                step(budget, stop)?;
                lists.over.entry(e).or_default().push(i);
            }
            let ends = (run.over()).ends_looked(body, || step(budget, stop))?;
            let mut keys: Vec<(FaceId, VertexId)> = (ends.iter().flatten())
                .flat_map(|&v| run.on().map(|f| (f, v)))
                .collect();
            keys.sort_unstable();
            keys.dedup();
            for key in keys {
                step(budget, stop)?;
                lists.at.entry(key).or_default().push(i);
            }
            lists.ends.push(ends);
        }
        Ok(lists)
    }
}

impl<'a, L: Link> NextRuns<'a, L> {
    pub(crate) const fn new(body: &'a Brep, runs: &'a [L]) -> Self {
        Self {
            body,
            runs,
            lists: None,
            sharing: None,
        }
    }

    /// The first run that lies on `face`, ends at `vertex` and shares no edge with run `k`, of those
    /// that `takes` does, told which of its two ends is at `vertex` (the first where both are).
    ///
    /// # Errors
    ///
    /// The budget's (a unit for each edge, face and vertex listed, and for each run looked at) and
    /// the stop's.
    pub(crate) fn apart(
        &mut self,
        k: usize,
        face: FaceId,
        vertex: VertexId,
        takes: impl Fn(&L, usize) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, Halt> {
        step(budget, stop)?;
        if k >= self.runs.len() {
            return Ok(None);
        }
        self.read(budget, stop)?;
        let listed = |l: &Lists| l.at.contains_key(&(face, vertex));
        if !self.lists.as_ref().is_some_and(listed) {
            return Ok(None);
        }
        self.share(k, budget, stop)?;
        let (Some(lists), Some((_, sharing))) = (&self.lists, &self.sharing) else {
            return Ok(None);
        };
        let passed = |i: usize| sharing.contains(&i);
        self.first(lists, (face, vertex), passed, takes, budget, stop)
    }

    /// The first run listed at `key` that is not `passed` and that `takes` does.
    fn first(
        &self,
        lists: &Lists,
        key: (FaceId, VertexId),
        passed: impl Fn(usize) -> bool,
        mut takes: impl FnMut(&L, usize) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, Halt> {
        for &i in lists.at.get(&key).into_iter().flatten() {
            step(budget, stop)?;
            if passed(i) {
                continue;
            }
            let end = (lists.ends.get(i).copied().flatten())
                .and_then(|x| x.iter().position(|v| *v == key.1));
            if let (Some(run), Some(end)) = (self.runs.get(i), end)
                && takes(run, end)
            {
                return Ok(Some(i));
            }
        }
        Ok(None)
    }

    /// The first run but `k` that lies on `face`, ends at `vertex` and does not run over `edge`, of
    /// those that `takes` does, told as [`Self::apart`]'s.
    ///
    /// # Errors
    ///
    /// As [`Self::apart`].
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn off(
        &mut self,
        k: usize,
        edge: EdgeId,
        face: FaceId,
        vertex: VertexId,
        takes: impl FnMut(&L, usize) -> bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, Halt> {
        step(budget, stop)?;
        self.read(budget, stop)?;
        let Some(lists) = &self.lists else {
            return Ok(None);
        };
        let over = lists.over.get(&edge).map_or(&[][..], Vec::as_slice);
        let passed = |i: usize| i == k || over.binary_search(&i).is_ok();
        self.first(lists, (face, vertex), passed, takes, budget, stop)
    }

    /// What `read` reads of every run but `k` that lies on the two `faces`, in either order, ends at
    /// `vertex` and does not run over `edge`: none where there is no such run, where one of them
    /// reads none, or where two read differently.
    ///
    /// # Errors
    ///
    /// As [`Self::apart`].
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn agreed<S: Copy + PartialEq>(
        &mut self,
        k: usize,
        edge: EdgeId,
        faces: [FaceId; 2],
        vertex: VertexId,
        read: impl Fn(&L) -> Option<S>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<S>, Halt> {
        let [a, b] = faces;
        let mut held = None;
        // the search ends at the first run that settles that they do not agree
        let differs = |run: &L, _: usize| {
            if run.on() != [a, b] && run.on() != [b, a] {
                return false;
            }
            match (read(run), held) {
                (Some(s), None) => held = Some(s),
                (Some(s), Some(h)) if s == h => {}
                _ => return true,
            }
            false
        };
        let odd = self.off(k, edge, a, vertex, differs, budget, stop)?;
        Ok(if odd.is_some() { None } else { held })
    }

    /// The vertices run `k` ends at.
    ///
    /// # Errors
    ///
    /// As [`Self::apart`].
    pub(crate) fn ends(
        &mut self,
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[VertexId; 2]>, Halt> {
        step(budget, stop)?;
        self.read(budget, stop)?;
        Ok((self.lists.as_ref()).and_then(|l| l.ends.get(k).copied().flatten()))
    }

    /// The places of the runs that share an edge with run `k`, its own among them.
    ///
    /// # Errors
    ///
    /// As [`Self::apart`].
    pub(crate) fn sharing(
        &mut self,
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<&BTreeSet<usize>, Halt> {
        self.share(k, budget, stop)?;
        Ok(&self.sharing.get_or_insert_default().1)
    }

    fn read(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
        if self.lists.is_none() {
            self.lists = Some(Lists::of(self.body, self.runs, budget, stop)?);
        }
        Ok(())
    }

    fn share(&mut self, k: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
        if self.sharing.as_ref().is_some_and(|s| s.0 == k) {
            return Ok(());
        }
        self.read(budget, stop)?;
        let mut found = BTreeSet::from([k]);
        if let (Some(lists), Some(run)) = (&self.lists, self.runs.get(k)) {
            for e in run.over().iter() {
                step(budget, stop)?;
                for &i in lists.over.get(&e).into_iter().flatten() {
                    step(budget, stop)?;
                    found.insert(i);
                }
            }
        }
        self.sharing = Some((k, found));
        Ok(())
    }
}

#[cfg(test)]
mod tests;
