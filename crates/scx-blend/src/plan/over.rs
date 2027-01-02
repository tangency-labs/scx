// Written for solidcorex. Apache-2.0.
//! Which chains and which traced runs go over an edge, listed once for all of a plan's corners (row
//! `PF12088`).
//!
//! A corner asks this of each of its blended edges, so a search of every chain would grow with the
//! square of the picks: a polygon of 2,304 edges has as many chains and as many corners.

use std::collections::BTreeSet;

use super::Planned;
use crate::error::PlanError;
use crate::{Run, Trace};
use scx_brep::EdgeId;
use scx_num::budget::{Budget, Stop};

/// Asks the stop and pays for one look, before it is made.
pub(super) fn step(budget: &mut Budget, stop: &Stop) -> Result<(), PlanError> {
    #[cfg(test)]
    tests::tick(stop);
    stop.check()?;
    Ok(budget.charge(1)?)
}

/// The chains and runs of a plan by the edges they go over. A link or a run of an edge a seam parts
/// is listed under each of its pieces. What is listed under one edge stands in the order the chains
/// and their runs do.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct Over {
    /// An edge with the place of a chain that has it in a link.
    links: BTreeSet<(EdgeId, usize)>,
    /// An edge with the places of a chain and of one of its traced runs that goes over it.
    runs: BTreeSet<(EdgeId, usize, usize)>,
}

impl Over {
    /// The lists of `chains`, each edge of a link or a run paid for before it is listed.
    ///
    /// # Errors
    ///
    /// [`PlanError::Exhausted`] and [`PlanError::Stopped`].
    pub(super) fn of(
        chains: &[Planned],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, PlanError> {
        let mut over = Self::default();
        for (i, planned) in chains.iter().enumerate() {
            for link in planned.chain().links() {
                for e in link.pieces().iter() {
                    step(budget, stop)?;
                    over.links.insert((e, i));
                }
            }
            let runs = planned.trace().map_or(&[][..], Trace::runs);
            for (k, run) in runs.iter().enumerate() {
                for e in run.pieces().iter() {
                    step(budget, stop)?;
                    over.runs.insert((e, i, k));
                }
            }
        }
        Ok(over)
    }

    /// The places of the chains with `e` in a link, in their order.
    pub(super) fn chains(&self, e: EdgeId) -> impl Iterator<Item = usize> + '_ {
        (self.links.range((e, 0)..=(e, usize::MAX))).map(|&(_, i)| i)
    }

    /// Whether chain `i` has `e` in a link.
    pub(super) fn has(&self, i: usize, e: EdgeId) -> bool {
        self.links.contains(&(e, i))
    }

    /// The places of the runs over `e`, each its chain's and its own in that chain, in the chains'
    /// order and then the runs'.
    pub(super) fn runs(&self, e: EdgeId) -> impl Iterator<Item = [usize; 2]> + '_ {
        (self.runs.range((e, 0, 0)..=(e, usize::MAX, usize::MAX))).map(|&(_, i, k)| [i, k])
    }

    /// The first run over `e` in chain `i`.
    pub(super) fn run_in(&self, i: usize, e: EdgeId) -> Option<usize> {
        (self.runs.range((e, i, 0)..=(e, i, usize::MAX)).next()).map(|&(_, _, k)| k)
    }
}

/// A traced run over an edge, with where it stands.
#[derive(Clone, Copy)]
pub(super) struct Found<'a> {
    /// The places of its chain and of itself in that chain.
    pub(super) at: [usize; 2],
    pub(super) planned: &'a Planned,
    pub(super) run: &'a Run,
}

/// The run of `chains` at the places `at`.
pub(super) fn found(chains: &[Planned], at: [usize; 2]) -> Option<Found<'_>> {
    let [i, k] = at;
    let planned = chains.get(i)?;
    let run = planned.trace()?.runs().get(k)?;
    Some(Found { at, planned, run })
}

#[cfg(test)]
mod tests;
