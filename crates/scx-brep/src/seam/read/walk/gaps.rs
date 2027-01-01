// Written for solidcorex. Apache-2.0.
//! The bounds measured on stretches of a curve, on how far it stands from its pcurve, and the least
//! of them over a stretch.

use scx_num::budget::{Budget, Stop};

use super::super::{Halt, PIECE};

/// A stretch and the bound over it.
pub(super) type Measured = ([f64; 2], f64);

/// Stretches, each with a bound of its own. They may lie in each other and overlap.
///
/// The least bound over `[a, b]` is that of the stretches that start at `a` or before and end at `b` or
/// after. They are kept by their starts in a tree of sums (Fenwick's): its node `i` has those ranked
/// from `i` less its lowest bit up to `i`, so the ones that start in time are a node for each bit of
/// their number. Each node has the ends falling and the least bound of those that end there or later.
#[derive(Debug, Default)]
pub(in super::super) struct Gaps {
    /// By their starts.
    all: Vec<Measured>,
    /// `[end, bound]`, both falling: one that ends no later and bounds no closer is left out.
    nodes: Vec<Vec<[f64; 2]>>,
    /// The entries looked at, in all and the most for one stretch.
    #[cfg(test)]
    pub(in super::super) seen: [std::sync::atomic::AtomicU64; 2],
}

impl Gaps {
    pub(super) fn all(&self) -> &[Measured] {
        &self.all
    }

    /// The least of `whole` and the bounds of the stretches that hold all of `[a, b]`.
    // perf: of `n` stretches some `log2(n)^2 / 2` entries.
    pub(super) fn least(&self, a: f64, b: f64, whole: f64) -> f64 {
        #[cfg(test)]
        let seen = std::sync::atomic::AtomicU64::new(0);
        let look = || {
            #[cfg(test)]
            seen.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        };
        let mut least = whole;
        let mut i = self.all.partition_point(|([x, _], _)| {
            look();
            *x <= a
        });
        while i > 0 {
            if let Some(node) = self.nodes.get(i) {
                let held = node.partition_point(|[y, _]| {
                    look();
                    *y >= b
                });
                if let Some([_, g]) = held.checked_sub(1).and_then(|k| node.get(k)) {
                    least = least.min(*g);
                }
            }
            i &= i - 1;
        }
        #[cfg(test)]
        {
            use std::sync::atomic::Ordering::Relaxed;
            let n = seen.load(Relaxed);
            self.seen[0].fetch_add(n, Relaxed);
            self.seen[1].fetch_max(n, Relaxed);
        }
        least
    }

    /// `more` with the others. The tree is made anew.
    // perf: each of `n` stretches goes to `log2(n)` nodes at most. Paid in blocks of [`PIECE`]; fewer are
    // paid by what measured them, and [`Walk::arcs`] pays for a cut at every end of them after. The stop is
    // looked at before anything is set up and on both sides of each sort: set at the start, it leaves the
    // index as it was; set later, it ends the reading, and the index is not asked again.
    pub(super) fn add(
        &mut self,
        more: Vec<Measured>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), Halt> {
        let go_on = || {
            if stop.is_set() {
                Err(Halt::Stopped)
            } else {
                Ok(())
            }
        };
        go_on()?;
        self.all.extend(more);
        go_on()?;
        self.all.sort_by(|(p, _), (q, _)| p[0].total_cmp(&q[0]));
        go_on()?;
        let n = self.all.len();
        let mut falling: Vec<(usize, [f64; 2])> = self
            .all
            .iter()
            .enumerate()
            .map(|(i, ([_, y], g))| (i + 1, [*y, *g]))
            .collect();
        go_on()?;
        falling.sort_by(|(_, p), (_, q)| q[0].total_cmp(&p[0]));
        go_on()?;
        self.nodes = vec![Vec::new(); n + 1];
        for block in falling.chunks(PIECE) {
            if block.len() == PIECE {
                Halt::charge_by(budget, stop, PIECE)?;
            }
            for &(rank, entry) in block {
                let mut i = rank;
                while let Some(node) = self.nodes.get_mut(i) {
                    if node.last().is_none_or(|last| entry[1] < last[1]) {
                        node.push(entry);
                    }
                    i += i.isolate_lowest_one();
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A stop set before stretches are added ends it there, fewer than a paid block too: the index is as
    /// it was.
    #[test]
    fn a_stop_set_at_the_start_adds_nothing() {
        let mut gaps = Gaps::default();
        gaps.add(
            vec![([0.0, 2.0], 0.5)],
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|_| panic!("no limit"));
        let stop = Stop::new();
        stop.set();
        let made = gaps.add(vec![([0.0, 2.0], 0.25)], &mut Budget::unlimited(), &stop);
        assert!(matches!(made, Err(Halt::Stopped)));
        assert_eq!(gaps.all().len(), 1);
        assert_eq!(gaps.least(0.5, 1.0, 3.0).to_bits(), 0.5_f64.to_bits());
    }

    /// Stretches in each other, side by side, overlapping, with ends and bounds alike, added in rounds: the
    /// least bound over any stretch is the one a look at all of them gives.
    #[test]
    fn the_least_bound_is_that_of_all_that_hold_the_stretch() {
        let mut state = 7_u64;
        let mut next = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            ((state >> 33) % n) as f64
        };
        for (rounds, each, places) in [(1, 1, 4), (3, 5, 8), (6, 40, 30), (4, 150, 1000)] {
            let mut gaps = Gaps::default();
            assert_eq!(gaps.least(0.0, 1.0, 3.0).to_bits(), 3.0_f64.to_bits());
            let mut held: Vec<Measured> = Vec::new();
            for _ in 0..rounds {
                let more: Vec<Measured> = (0..each)
                    .map(|_| {
                        let (x, y) = (next(places), next(places));
                        ([x.min(y), x.max(y)], 1.0 + next(20))
                    })
                    .collect();
                held.extend(&more);
                gaps.add(more, &mut Budget::unlimited(), &Stop::new())
                    .unwrap_or_else(|_| panic!("no limit"));
                for _ in 0..400 {
                    let (x, y) = (next(places), next(places));
                    let (a, b) = (x.min(y), x.max(y));
                    let whole = 5.0 + next(20);
                    let want = held
                        .iter()
                        .filter(|([x, y], _)| *x <= a && b <= *y)
                        .fold(whole, |g, (_, h)| g.min(*h));
                    let got = gaps.least(a, b, whole);
                    assert_eq!(got.to_bits(), want.to_bits(), "{a} {b}");
                }
            }
        }
    }
}
