// Written for solidcorex. Apache-2.0.
//! Rims written from the end of their curve to its start, whose gap is an edge of its own.
//!
//! An edge from the end of a curve that closes only within the allowance to its start is read as the
//! line over the gap (`Assembler::over_the_gap`). Where another edge of the body already runs
//! between the same two vertices and is no longer than the gap allows (a line back, say), the two
//! would enclose nothing: the edge is then the rim, its two vertices written the wrong way round.

use std::collections::BTreeMap;

use scx_num::budget::{Budget, Stop};

use super::{Reading, Result};
use crate::assemble::Assembler;
use crate::geom;
use crate::import::BuildError;

/// An `EDGE_CURVE`, its two `VERTEX_POINT`s and its `same_sense`.
type FileEdge = (u64, [u64; 2], bool);

/// What an edge between two vertices is, for [`Reading::whole_rims`].
enum Run {
    /// Written over the gap of its curve.
    Gap,
    /// Proved no longer than twice as far as its vertices are apart.
    Short,
    Other,
}

impl Reading<'_> {
    /// Finds the edges of `edges` (each once: its `EDGE_CURVE`, its two `VERTEX_POINT`s and its
    /// sense) that are the whole of a curve they are written over the gap of: a short edge runs
    /// between the same two vertices. Decided by every edge between the two, in any order.
    ///
    /// # Errors
    ///
    /// [`BuildError::Exhausted`] where the budget ends before every such edge is read,
    /// [`BuildError::Cancelled`] once `stop` is set.
    pub(super) fn whole_rims(
        &mut self,
        edges: &[FileEdge],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        stop.check().map_err(|_| BuildError::Cancelled)?;
        let work = u64::try_from(edges.len()).unwrap_or(u64::MAX);
        budget.charge(work).map_err(BuildError::Exhausted)?;
        let mut between: BTreeMap<[u64; 2], Vec<FileEdge>> = BTreeMap::new();
        for &(edge, [a, z], same) in edges.iter().filter(|(_, [a, z], _)| a != z) {
            let ends = [a.min(z), a.max(z)];
            between.entry(ends).or_default().push((edge, [a, z], same));
        }
        for group in between.values().filter(|g| g.len() > 1) {
            let (mut over, mut short) = (Vec::new(), false);
            for &(edge, ends, same) in group {
                let run = self.run_between(edge, ends, same, budget, stop);
                // An answer cut short is none.
                stop.check().map_err(|_| BuildError::Cancelled)?;
                budget.charge(1).map_err(BuildError::Exhausted)?;
                match run {
                    Some(Run::Gap) => over.push(edge),
                    Some(Run::Short) => short = true,
                    Some(Run::Other) | None => {}
                }
            }
            if short {
                for edge in over {
                    self.asm.runs_whole(edge);
                }
            }
        }
        Ok(())
    }

    /// What `edge` from `ends[0]` to `ends[1]` is; `None` where it cannot be read here.
    fn run_between(
        &mut self,
        edge: u64,
        ends: [u64; 2],
        same: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Option<Run> {
        let [a, z] = [self.vertex_at(ends[0])?, self.vertex_at(ends[1])?];
        let apart = (a - z).length();
        // Farther apart than twice the widest gap, they are not the ends of one.
        if apart > 2.0 * self.asm.allowance() {
            return Some(Run::Other);
        }
        let g = self
            .ex
            .get(edge)?
            .record("EDGE_CURVE")?
            .get(3)?
            .as_ref_id()?;
        let read = self.curve(g, budget, stop)?;
        let (curve, _) = geom::edge_curve(&read).ok()?;
        let near = self.asm.allowance();
        let run = geom::trims::run(&read, &curve, [a, z], same, near, budget, stop);
        let ends = if run.ok()?.same { [a, z] } else { [z, a] };
        if self.asm.is_over_the_gap(&curve, ends, g, budget, stop)? {
            return Some(Run::Gap);
        }
        let short = Assembler::length_at_most(&curve, ends, 2.0 * apart, g, budget, stop);
        Some(if short == Some(true) {
            Run::Short
        } else {
            Run::Other
        })
    }
}
