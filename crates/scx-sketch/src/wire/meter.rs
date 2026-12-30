// Written for solidcorex. Apache-2.0.
//! What the placing of a wire solve may read: units paid for before the read, and the caller's
//! stop asked as they are paid.

use scx_num::budget::Stopped;

/// How many units are paid before the stop is asked again, at the next payment's edge. A payment
/// is no larger, but for the point two blocks of a curve share.
pub(super) const BLOCK: usize = 1024;

/// Why the placing ended early.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Short {
    /// The caller stopped it.
    Stopped,
    /// The work it was given ran out.
    Spent,
}

/// The work given and used, and the stop.
pub(super) struct Meter<'a> {
    used: f64,
    limit: f64,
    /// Units paid since the stop was asked.
    unasked: usize,
    stop: &'a dyn Fn() -> Result<(), Stopped>,
}

impl<'a> Meter<'a> {
    /// `limit` units, and what tells whether to stop: first asked at the first payment.
    pub(super) fn new(limit: f64, stop: &'a dyn Fn() -> Result<(), Stopped>) -> Self {
        Self {
            used: 0.0,
            limit,
            unasked: BLOCK,
            stop,
        }
    }

    /// One that never ends, for work that is linear in the sketch.
    pub(super) fn unlimited() -> Meter<'static> {
        Meter::new(f64::INFINITY, &|| Ok(()))
    }

    /// The units paid.
    pub(super) fn used(&self) -> f64 {
        self.used
    }

    /// Pays `units`, at most [`BLOCK`] and one, before what they are for is done.
    ///
    /// # Errors
    ///
    /// Why it may not be done; nothing is paid then.
    pub(super) fn pay(&mut self, units: usize) -> Result<(), Short> {
        if self.used + units as f64 > self.limit {
            return Err(Short::Spent);
        }
        self.unasked = self.unasked.saturating_add(units);
        if self.unasked >= BLOCK {
            self.unasked = 0;
            (self.stop)().map_err(|Stopped| Short::Stopped)?;
        }
        self.used += units as f64;
        Ok(())
    }

    /// Pays `units`, however many, in blocks.
    pub(super) fn pay_all(&mut self, units: usize) -> Result<(), Short> {
        let mut left = units;
        while left > 0 {
            let block = left.min(BLOCK);
            self.pay(block)?;
            left -= block;
        }
        Ok(())
    }
}
