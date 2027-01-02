// Written for solidcorex. Apache-2.0.
//! What one proof of the bands pays, and where it can be stopped.
//!
//! A proof charges its enclosures one by one. Beside them it reads boxes in walks that cost little
//! each and are many together: the pieces of one side against the other's, most of them apart, and
//! each tube piece against the rest of its face's boundary. Those reads are paid a unit for every
//! [`BLOCK`]. The stop is read at every charge and at every block. A read covers one box and the few
//! steps a box takes as a rule: its first [`NEAR_MOVES`](super::tube::NEAR_MOVES) moves by whole
//! periods, or sixteen cells of the grid it is laid in. Each further move is a read of its own, made
//! or rejected, so no box, however wide, is walked past a set stop for longer than a block of reads.

use scx_num::budget::{Budget, Stop};

/// The reads of a walk paid with one unit: a box compared with another costs a few nanoseconds, an
/// enclosure of a piece about a microsecond.
pub(super) const BLOCK: u64 = 1024;

/// The budget and the stop of one proof.
pub(super) struct Walk<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The reads since the last block paid.
    reads: u64,
    ended: bool,
}

impl<'a> Walk<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            reads: 0,
            ended: false,
        }
    }

    /// `None` once the stop is set.
    pub(super) fn poll(&mut self) -> Option<()> {
        #[cfg(test)]
        tests::at_poll(self.stop, self.budget.used());
        let go = self.stop.check().ok();
        self.ended |= go.is_none();
        go
    }

    /// `units` charged, the stop read first; `None` where either ends the proof.
    pub(super) fn charge(&mut self, units: u64) -> Option<()> {
        self.poll()?;
        let paid = self.budget.charge(units).ok();
        self.ended |= paid.is_none();
        paid
    }

    /// `more` boxes about to be read: each full [`BLOCK`] of them charged, one after the other.
    pub(super) fn read(&mut self, more: usize) -> Option<()> {
        let reads = self.reads + more as u64;
        self.reads = reads % BLOCK;
        (0..reads / BLOCK).try_for_each(|_| self.charge(1))
    }

    /// Whether the budget or the stop has ended the proof.
    pub(super) const fn ended(&self) -> bool {
        self.ended
    }
}

#[cfg(test)]
pub(super) mod tests {
    use std::sync::Mutex;

    use super::*;

    /// A stop some test has watched: its address, the poll at which it is set, counted from 1 (0: at
    /// none), and the units used at each poll so far.
    struct Watched {
        stop: usize,
        at: usize,
        used: Vec<u64>,
    }

    static WATCHED: Mutex<Vec<Watched>> = Mutex::new(Vec::new());

    fn address(stop: &Stop) -> usize {
        core::ptr::from_ref(stop).addr()
    }

    pub(super) fn at_poll(stop: &Stop, used: u64) {
        let mut all = WATCHED.lock().unwrap();
        if let Some(w) = all.iter_mut().find(|w| w.stop == address(stop)) {
            w.used.push(used);
            if w.used.len() == w.at {
                stop.set();
            }
        }
    }

    /// `run` with a stop that is set just before the poll number `at`, and the units used at each poll.
    pub(in super::super) fn stopped_at<T>(
        at: usize,
        run: impl FnOnce(&Stop) -> T,
    ) -> (T, Vec<u64>) {
        let stop = Stop::new();
        WATCHED.lock().unwrap().push(Watched {
            stop: address(&stop),
            at,
            used: Vec::new(),
        });
        let got = run(&stop);
        let mut all = WATCHED.lock().unwrap();
        let k = all.iter().position(|w| w.stop == address(&stop)).unwrap();
        (got, all.swap_remove(k).used)
    }

    /// Reads are paid by the block however they come, a grant one short of a block's unit ends the
    /// walk there, and so does a stop set between two blocks.
    #[test]
    fn reads_are_paid_and_stopped_by_the_block() {
        let block = BLOCK as usize;
        for each in [1, 7, block, 3 * block + 5] {
            let (mut budget, stop) = (Budget::new(1_000), Stop::new());
            let mut walk = Walk::new(&mut budget, &stop);
            let turns = (40 * block).div_ceil(each);
            for _ in 0..turns {
                assert_eq!(walk.read(each), Some(()));
            }
            assert!(!walk.ended());
            assert_eq!(budget.used(), (turns * each / block) as u64, "{each}");
        }
        let (mut budget, stop) = (Budget::new(3), Stop::new());
        let mut walk = Walk::new(&mut budget, &stop);
        let read = (0..10 * block).take_while(|_| walk.read(1).is_some());
        assert_eq!(read.count(), 4 * block - 1);
        assert!(walk.ended());
        let (mut budget, stop) = (Budget::new(1_000), Stop::new());
        let mut walk = Walk::new(&mut budget, &stop);
        let read = (0..10 * block).take_while(|&k| {
            if k == 2 * block + 9 {
                stop.set();
            }
            walk.read(1).is_some()
        });
        assert_eq!(read.count(), 3 * block - 1);
        assert!(walk.ended());
        assert_eq!(budget.used(), 2, "nothing is charged once the stop is set");
    }
}
