// Written for solidcorex. Apache-2.0.
//! What a chain's roll-ons are asked for again and again, read off its seams once (row `PF12016`).

use std::collections::BTreeMap;

/// The way of a chain's roll-ons by its faces' indices: a run's, or a roll-on piece's
/// ([`super::Seam::piece`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct Rolls {
    /// The seam each piece starts at, an index into the chain's seams.
    into: BTreeMap<usize, usize>,
    /// The first seam a piece or a run rolls on over.
    from: BTreeMap<usize, usize>,
    /// The run each piece rolled off in the end.
    run: BTreeMap<usize, usize>,
}

impl Rolls {
    /// The way of the seams `steps`, each with the face it rolls off (its `run`) and the piece it
    /// starts, `pay` asked before each is read.
    ///
    /// # Errors
    ///
    /// The one `pay` gives.
    pub(super) fn of<E>(
        steps: impl Iterator<Item = [usize; 2]>,
        mut pay: impl FnMut() -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut out = Self::default();
        // each piece with the face the first seam to it rolls off, where that is an earlier one
        let mut before: BTreeMap<usize, usize> = BTreeMap::new();
        for (i, [run, piece]) in steps.enumerate() {
            pay()?;
            out.into.entry(piece).or_insert(i);
            out.from.entry(run).or_insert(i);
            if run < piece {
                before.entry(piece).or_insert(run);
            }
        }
        // in the order of the pieces, so that the face before is told by then
        for (&piece, &run) in &before {
            pay()?;
            let first = out.off(run);
            out.run.insert(piece, first);
        }
        Ok(out)
    }

    /// The run that the face `i` came of: its own index, or for a piece that of the run the pieces
    /// before it started at.
    pub(super) fn off(&self, i: usize) -> usize {
        self.run.get(&i).copied().unwrap_or(i)
    }

    /// The seam the piece `i` starts at.
    pub(super) fn start(&self, i: usize) -> Option<usize> {
        self.into.get(&i).copied()
    }

    /// The seam that the face `i` rolls on over, if it does.
    pub(super) fn on(&self, i: usize) -> Option<usize> {
        self.from.get(&i).copied()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// `links` runs, each with `n` pieces one after the other.
    fn chain(links: usize, n: usize) -> Vec<[usize; 2]> {
        (0..links)
            .flat_map(|k| {
                (0..n).map(move |i| {
                    let piece = links + k * n + i;
                    [if i == 0 { k } else { piece - 1 }, piece]
                })
            })
            .collect()
    }

    /// Two units a roll-on however long the pieces' chain is, the same answers as the walk.
    #[test]
    fn a_long_chain_is_read_once() {
        for (links, n) in [(1, 0), (2, 40), (2, 80), (40, 2)] {
            let steps = chain(links, n);
            let mut used = 0;
            let rolls = Rolls::of(steps.iter().copied(), || {
                used += 1;
                Ok::<(), ()>(())
            })
            .unwrap();
            assert_eq!(used, 2 * links * n);
            for (i, &[run, piece]) in steps.iter().enumerate() {
                assert_eq!(rolls.start(piece), Some(i));
                assert_eq!(rolls.on(run), Some(i));
                assert_eq!(rolls.off(piece), i / n);
                let more = (i + 1) % n != 0;
                assert_eq!(rolls.on(piece), more.then_some(i + 1));
            }
            for left in 0..used {
                let mut left = left;
                let short = Rolls::of(steps.iter().copied(), || {
                    left = usize::checked_sub(left, 1).ok_or(())?;
                    Ok::<(), ()>(())
                });
                assert_eq!(short, Err(()));
            }
        }
    }
}
