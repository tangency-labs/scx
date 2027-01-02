// Written for solidcorex. Apache-2.0.
//! The work budget and the stop flag of an iterating routine (01 §6.3).
//!
//! A geometry routine that iterates takes `&mut Budget` and `&Stop` and polls both at the
//! same points, inside its loops, not only between items.
//!
//! - **[`Budget`]** counts work in deterministic units (solver branches, iterations,
//!   marching steps), never time. An operation holds one total: each item charges what it
//!   did, in item-index order, and the operation stops at the first charge that takes the
//!   running sum past the limit ([`Exhausted`]). A memo or cell hit charges the work recorded
//!   when it was filled, so the stop point does not move with cache warmth (04, 11-27).
//! - **[`Stop`]** is the caller's cancellation, set from any thread. It changes no result:
//!   a routine that finishes while the flag is clear returns the same bits as with no flag,
//!   and one that sees it set returns [`Stopped`] (kind `Cancelled`), never a partial answer
//!   as if complete.
//!
//! The global solver (`scx_algo::global_solve::solve`) takes both: it charges one unit a
//! branch, so a limit of `n` completes `n` branches and fails on the next, and polls
//! [`Stop::is_set`] at every branch after the budget (04, 11-27).

use core::fmt;
use core::sync::atomic::{AtomicBool, Ordering};

use crate::error::ErrorKind;

/// The products (a multiplication, mostly with an addition) of a dense solve that one unit pays for.
///
/// A dense solve has no evaluation to count: its work is the length of its loops. At 2^14 products a
/// unit stays among the units of [`Budget`]: 15 to 17 us, measured on the programmes of two corner
/// fills (2,219 and 9,490 units). So a solve charges one unit a step, and one for each
/// `PRODUCTS_A_UNIT` products its steps make together, before it makes them.
pub const PRODUCTS_A_UNIT: u64 = 1 << 14;

/// An operation's work budget: a limit and the work charged so far, in deterministic units.
///
/// **What a unit costs.** A unit is one charged evaluation: a solver branch, a point or a
/// piece bound of a certified search, a marching step, a node of a span-tree walk, a turn of
/// any other loop that can run long. Its time depends on the geometry it reads, not on a
/// scale: about 1 us on lines, conics and low-degree surfaces, and up to about 18 us on
/// fitted nets with many knots (a full check of a body carrying an adopted thread net
/// spends about 15 million units in under 5 minutes, about 8 to 18 us a unit; 2^22 units
/// is about 35 to 75 s there). Every loop that can run long charges at least one unit a
/// turn and polls the [`Stop`] (PF1434), so a limit of `n` ends the work within a few
/// multiples of `n` times the dearest unit, and a set stop ends it within one unit. Work
/// whose cost grows with the input charges in proportion, so a unit stays near that range
/// (PF2125): a piece enclosure of a NURBS curve's property search costs `ceil((p + 1)^2 /
/// 16)` units at degree `p`. Measured on one core, a rational curve's radius search took 20,
/// 41 and 104 us a piece at degrees 3, 5 and 9 (polynomial: 9, 16 and 47 us), so 20, 14 and
/// 15 us a unit as charged (1, 3 and 7 units a piece); a survey cell of a surface pair
/// (`scx_ssi`'s candidates) costs one unit before its box is enclosed. A caller picks its
/// limit from that: units are not re-scaled to time.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Budget {
    limit: u64,
    used: u64,
    /// What whoever pays has for it, no more than `limit` ([`Budget::within`]).
    payer: u64,
    /// The work the payer is asked for: `used` without what was set aside ([`Budget::hold`]). Counted
    /// by itself, so that a count at its end (`u64::MAX`) hides nothing of a finite payer.
    asked: u64,
    /// What of `asked` the caller's own count of the operation's work holds already
    /// ([`Budget::record_counted`]).
    counted: u64,
}

impl Budget {
    /// A budget of `limit` units, none used.
    #[must_use]
    pub const fn new(limit: u64) -> Self {
        Self::within(limit, limit)
    }

    /// A budget of `limit` units for a step whose shares are worked out from its limit, of which
    /// the caller has `left` to pay. [`limit`] and [`remaining`] say the same whatever `left` is,
    /// so the step goes the same way; it ends at the first charge past `left`.
    ///
    /// The caller records what was used and asks its own budget: where that ran out, the step's
    /// answer is none.
    ///
    /// [`limit`]: Budget::limit
    /// [`remaining`]: Budget::remaining
    #[must_use]
    pub const fn within(limit: u64, left: u64) -> Self {
        let payer = if left < limit { left } else { limit };
        Self {
            limit,
            used: 0,
            payer,
            asked: 0,
            counted: 0,
        }
    }

    /// A budget of `limit` units for a part of this one's work, which ends where this one's
    /// payer has no more ([`Budget::within`]).
    ///
    /// `limit` is what the step may take by itself, whatever is left here: not the least of that and
    /// [`remaining`], which would hide whose end it was. Its work is charged here afterwards,
    /// `whole.charge(part.charged().min(limit))`. Where that fails, this budget ran out, and the step
    /// has no answer. Where it passes and the part ran out, the part's own limit ended it, as it would
    /// on any budget that pays for the step. What a refused charge asked for past `limit` was not done.
    ///
    /// Its [`used`] would ask this one's payer for what was only set aside too ([`hold`]), and says
    /// nothing more once it is at its end.
    ///
    /// [`remaining`]: Budget::remaining
    /// [`used`]: Budget::used
    /// [`hold`]: Budget::hold
    #[must_use]
    pub const fn part(&self, limit: u64) -> Self {
        if self.payer == u64::MAX {
            return Self::new(limit);
        }
        let left = self.payer.saturating_sub(self.asked);
        // a limit without end has room whatever its count says, which may be at its own end
        let room = if self.limit == u64::MAX {
            u64::MAX
        } else {
            self.remaining()
        };
        Self::within(limit, if left < room { left } else { room })
    }

    /// A budget that never runs out (`u64::MAX` units).
    #[must_use]
    pub const fn unlimited() -> Self {
        Self::new(u64::MAX)
    }

    /// The limit.
    #[must_use]
    pub const fn limit(&self) -> u64 {
        self.limit
    }

    /// The units used so far: the work charged and recorded, and what was set aside
    /// ([`hold`](Budget::hold)). Past the limit after the charge that ran out, but not always where
    /// the payer had less than the limit ([`within`](Budget::within)): such a budget can run out with
    /// fewer units used than its limit.
    #[must_use]
    pub const fn used(&self) -> u64 {
        self.used
    }

    /// The work done, which the payer is asked for: what was charged and recorded, without what was
    /// set aside ([`hold`](Budget::hold)). It is what a [`part`](Budget::part) is settled by.
    #[must_use]
    pub const fn charged(&self) -> u64 {
        self.asked
    }

    /// What of [`charged`](Budget::charged) no count but this one holds: the work still to be told
    /// where the operation's is added up. The rest came by [`record_counted`](Budget::record_counted).
    #[must_use]
    pub const fn uncounted(&self) -> u64 {
        self.asked.saturating_sub(self.counted)
    }

    /// What of [`charged`](Budget::charged) the operation's own count holds already.
    #[must_use]
    pub const fn counted(&self) -> u64 {
        self.counted
    }

    /// States that `work` units of what was charged are counted already, for a step that told the
    /// operation's count of its own charges here.
    pub const fn set_counted(&mut self, work: u64) {
        self.counted = work;
    }

    /// The units of the limit that are not used. Where the payer has less ([`within`](Budget::within))
    /// the budget runs out with units remaining, and with 0 it may be used up and no more than that:
    /// `charge(0)` tells whether it ran out.
    #[must_use]
    pub const fn remaining(&self) -> u64 {
        self.limit.saturating_sub(self.used)
    }

    /// Whether `units` more fit: in the limit, and in what the payer has ([`within`](Budget::within)).
    /// For a step that takes `units` whole or not at all; nothing is charged.
    #[must_use]
    pub const fn pays(&self, units: u64) -> bool {
        self.used.saturating_add(units) <= self.limit
            && self.asked.saturating_add(units) <= self.payer
    }

    /// This budget as it stands, ending at `limit` used units where its own limit is past that. The
    /// payer and what was charged stay as they are.
    #[must_use]
    pub const fn ending_at(mut self, limit: u64) -> Self {
        if limit < self.limit {
            self.limit = limit;
        }
        self
    }

    /// Charges `work` units. The work is recorded even when it runs out, so [`charged`] is the
    /// work done (saturating at `u64::MAX`), and [`used`] that with what was set aside.
    ///
    /// [`charged`]: Budget::charged
    /// [`used`]: Budget::used
    ///
    /// # Errors
    ///
    /// [`Exhausted`] when the running sum passes the limit, or what its payer has
    /// ([`Budget::within`]). A limit of `n` admits `n` charges of one unit and refuses the next.
    pub const fn charge(&mut self, work: u64) -> Result<(), Exhausted> {
        self.record(work);
        self.fits()
    }

    /// Whether what was used is within the limit, and what the payer is asked for within what it has.
    const fn fits(&self) -> Result<(), Exhausted> {
        if self.used > self.limit || self.asked > self.payer {
            return Err(Exhausted { limit: self.limit });
        }
        Ok(())
    }

    /// Sets `units` of the limit aside for a later step: they count as used here, and nothing is
    /// asked of the payer for them ([`Budget::within`]), as no work was done.
    ///
    /// # Errors
    ///
    /// [`Exhausted`] where the limit does not hold them, and where the budget had run out before.
    pub const fn hold(&mut self, units: u64) -> Result<(), Exhausted> {
        self.used = self.used.saturating_add(units);
        self.fits()
    }

    /// Records `work` units already done, as [`charge`](Budget::charge) does, without asking
    /// whether they fit: a caller carrying a sub-budget's spend back, whose next charge
    /// refuses if this one ran out.
    pub const fn record(&mut self, work: u64) {
        self.used = self.used.saturating_add(work);
        self.asked = self.asked.saturating_add(work);
    }

    /// Records `work` units, as [`record`](Budget::record) does, that the operation's own count of
    /// its work holds already, so that they are not told there again
    /// ([`uncounted`](Budget::uncounted)).
    pub const fn record_counted(&mut self, work: u64) {
        self.record(work);
        self.counted = self.counted.saturating_add(work);
    }
}

/// A budget ran out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Exhausted {
    /// The budget's limit.
    pub limit: u64,
}

impl Exhausted {
    /// [`ErrorKind::Exhausted`]: the caller gives more, or stops.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Exhausted
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        "budget_exhausted"
    }
}

impl fmt::Display for Exhausted {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "the work budget of {} units ran out", self.limit)
    }
}

impl std::error::Error for Exhausted {}

/// The caller's cancellation flag, shared by reference (`&Stop` is `Send` and `Sync`).
///
/// Setting it changes no result except by ending a routine with [`Stopped`]: a routine
/// reads it only to stop, never to choose a path or a value.
#[derive(Debug, Default)]
pub struct Stop {
    set: AtomicBool,
}

impl Stop {
    /// A clear flag.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            set: AtomicBool::new(false),
        }
    }

    /// Asks every routine polling the flag to stop. It stays set.
    pub fn set(&self) {
        self.set.store(true, Ordering::Relaxed);
    }

    /// Whether the flag is set.
    #[must_use]
    pub fn is_set(&self) -> bool {
        self.set.load(Ordering::Relaxed)
    }

    /// `Err(Stopped)` once the flag is set.
    ///
    /// # Errors
    ///
    /// [`Stopped`] when the flag is set.
    pub fn check(&self) -> Result<(), Stopped> {
        if self.is_set() { Err(Stopped) } else { Ok(()) }
    }
}

/// The caller stopped the routine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Stopped;

impl Stopped {
    /// [`ErrorKind::Cancelled`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Cancelled
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        "stopped"
    }
}

impl fmt::Display for Stopped {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("the caller stopped the operation")
    }
}

impl std::error::Error for Stopped {}

/// Why work that is paid for as it goes went no further ([`Meter`]): it says nothing of the answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Halted {
    /// The caller's [`Budget`] ran out.
    Exhausted(Exhausted),
    /// The caller's [`Stop`] was set.
    Stopped,
}

impl Halted {
    /// [`ErrorKind::Exhausted`] or [`ErrorKind::Cancelled`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Exhausted(x) => x.kind(),
            Self::Stopped => Stopped.kind(),
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Exhausted(x) => x.name(),
            Self::Stopped => Stopped.name(),
        }
    }
}

impl fmt::Display for Halted {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Exhausted(x) => x.fmt(f),
            Self::Stopped => Stopped.fmt(f),
        }
    }
}

impl std::error::Error for Halted {}

/// What a dense solve pays with: the caller's budget, one unit for each [`PRODUCTS_A_UNIT`]
/// products, and its stop, asked with each charge.
///
/// A charge comes before the products it pays for. What is over of a unit counts for the next
/// charge, so small ones add up, and work past the last charge is less than a unit.
#[derive(Debug)]
pub struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The products since the last unit they filled.
    rest: u64,
}

impl<'a> Meter<'a> {
    /// A meter on `budget` and `stop`, no products counted.
    #[must_use]
    pub const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            rest: 0,
        }
    }

    /// Asks the stop alone, nothing charged.
    ///
    /// # Errors
    ///
    /// [`Halted::Stopped`].
    pub fn poll(&self) -> Result<(), Halted> {
        self.stop.check().map_err(|_| Halted::Stopped)
    }

    /// Asks for `products` about to be made.
    ///
    /// # Errors
    ///
    /// [`Halted`]: the stop is set, or the budget doesn't hold them.
    pub fn charge(&mut self, products: u64) -> Result<(), Halted> {
        self.pay(0, products)
    }

    /// [`charge`](Meter::charge), with a unit for the step that makes them.
    ///
    /// # Errors
    ///
    /// As for [`charge`](Meter::charge).
    pub fn step(&mut self, products: u64) -> Result<(), Halted> {
        self.pay(1, products)
    }

    fn pay(&mut self, steps: u64, products: u64) -> Result<(), Halted> {
        self.poll()?;
        let sum = self.rest.saturating_add(products);
        self.rest = sum % PRODUCTS_A_UNIT;
        let units = sum / PRODUCTS_A_UNIT + steps;
        self.budget.charge(units).map_err(Halted::Exhausted)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_limit_of_n_admits_n_units_and_refuses_the_next() {
        let mut b = Budget::new(3);
        for left in [2, 1, 0] {
            assert_eq!(b.charge(1), Ok(()));
            assert_eq!(b.remaining(), left);
        }
        assert_eq!(b.charge(1), Err(Exhausted { limit: 3 }));
        assert_eq!((b.used(), b.remaining()), (4, 0));
    }

    #[test]
    fn a_charge_records_its_work_and_saturates() {
        let mut b = Budget::new(10);
        assert_eq!(b.charge(7), Ok(()));
        assert_eq!(b.charge(7), Err(Exhausted { limit: 10 }));
        assert_eq!(b.used(), 14);
        let mut u = Budget::unlimited();
        assert_eq!(u.charge(u64::MAX), Ok(()));
        assert_eq!(u.charge(1), Ok(()));
        assert_eq!(u.used(), u64::MAX);
        assert_eq!(Budget::new(0).charge(0), Ok(()));
        assert_eq!(Budget::new(0).charge(1), Err(Exhausted { limit: 0 }));
    }

    #[test]
    fn a_record_counts_as_a_charge_and_the_next_charge_refuses_past_the_limit() {
        let mut b = Budget::new(10);
        b.record(12);
        assert_eq!((b.used(), b.remaining()), (12, 0));
        assert_eq!(b.charge(0), Err(Exhausted { limit: 10 }));
        b.record(u64::MAX);
        assert_eq!(b.used(), u64::MAX);
    }

    #[test]
    fn work_counted_elsewhere_is_paid_for_and_not_told_again() {
        let mut b = Budget::new(10);
        assert_eq!(b.charge(2), Ok(()));
        b.record_counted(3);
        assert_eq!((b.used(), b.charged(), b.uncounted()), (5, 5, 2));
        // what is set aside is no work, and what runs out is still told apart
        assert_eq!(b.hold(1), Ok(()));
        assert_eq!((b.charged(), b.uncounted()), (5, 2));
        b.record_counted(5);
        assert_eq!(b.charge(0), Err(Exhausted { limit: 10 }));
        assert_eq!((b.charged(), b.uncounted()), (10, 2));
        // a new part has nothing counted
        assert_eq!((b.part(5).charged(), b.part(5).uncounted()), (0, 0));
    }

    #[test]
    fn a_step_reads_its_limit_and_ends_where_its_payer_does() {
        let mut b = Budget::within(100, 10);
        assert_eq!((b.limit(), b.remaining()), (100, 100));
        assert_eq!(b.charge(4), Ok(()));
        assert_eq!(b.remaining(), 96);
        // a part ends with the payer too, whatever its own limit
        let mut part = b.part(50);
        assert_eq!((part.limit(), part.charge(6)), (50, Ok(())));
        assert_eq!(part.charge(1), Err(Exhausted { limit: 50 }));
        // what is set aside is off the limit, not off what the payer has
        assert_eq!(b.hold(40), Ok(()));
        assert_eq!((b.used(), b.remaining()), (44, 56));
        assert_eq!(b.charge(6), Ok(()));
        assert_eq!(b.charge(1), Err(Exhausted { limit: 100 }));
        assert_eq!(b.hold(60), Err(Exhausted { limit: 100 }));
        // a payer with more than the limit adds nothing
        assert_eq!(Budget::within(3, 9), Budget::new(3));
        assert_eq!(Budget::new(7).part(3), Budget::new(3));
        assert_eq!(Budget::new(3).hold(4), Err(Exhausted { limit: 3 }));
    }

    #[test]
    fn a_finite_payer_stays_finite_whatever_is_set_aside() {
        let out = Err(Exhausted { limit: u64::MAX });
        for n in [0_u64, 1, 2, 128] {
            let mut b = Budget::within(u64::MAX, n);
            assert_eq!(b.hold(u64::MAX - n), Ok(()));
            assert_eq!(b.charge(n), Ok(()), "{n}");
            // the count is at its end, and the payer has no more
            assert_eq!(b.used(), u64::MAX);
            assert_eq!((b.charge(1), b.charge(0)), (out, out), "{n}");
            // and so for a part with a limit without end
            let mut whole = Budget::within(u64::MAX, n);
            let mut part = whole.part(u64::MAX);
            assert_eq!(part.hold(u64::MAX), Ok(()));
            assert_eq!((part.charge(n), part.charge(1)), (Ok(()), out), "{n}");
            whole.record(n);
            assert_eq!(whole.charge(1), out, "{n}");
        }
        // what ran out stays so, whatever is set aside after it
        for limit in [100, u64::MAX] {
            let mut b = Budget::within(limit, 10);
            let out = Err(Exhausted { limit });
            assert_eq!((b.charge(11), b.hold(50), b.charge(0)), (out, out, out));
        }
        // one without end never runs out, nor does its part
        let mut free = Budget::unlimited();
        assert_eq!((free.hold(u64::MAX), free.charge(9)), (Ok(()), Ok(())));
        assert_eq!(free.part(u64::MAX), Budget::unlimited());
        // a part ends with its limit's room too, where the payer has more than that
        let mut b = Budget::new(10);
        assert_eq!(b.hold(4), Ok(()));
        assert_eq!(b.part(8), Budget::within(8, 6));
    }

    #[test]
    fn a_part_that_set_units_aside_is_settled_by_its_work() {
        let mut b = Budget::within(32, 7);
        let mut part = b.part(23);
        assert_eq!(part.hold(12), Ok(()));
        let mut inner = part.part(9);
        assert_eq!(inner.charge(6), Ok(()));
        part.record(inner.used());
        assert_eq!(part.used(), 18);
        assert_eq!(part.charged(), 6);
        b.record(part.charged());
        assert_eq!(b.charge(1), Ok(()));
        assert_eq!(b.charge(1), Err(Exhausted { limit: 32 }));
    }

    /// A part whose count is at its end is still settled by its work, and hands on what is left.
    #[test]
    fn a_part_at_the_end_of_its_count_is_settled_by_its_work() {
        let out = Err(Exhausted { limit: u64::MAX });
        // its own work
        let mut whole = Budget::new(1);
        let mut part = whole.part(u64::MAX);
        assert_eq!((part.hold(u64::MAX), part.charge(1)), (Ok(()), Ok(())));
        assert_eq!((part.used(), part.charged()), (u64::MAX, 1));
        whole.record(part.charged());
        assert_eq!(whole.charge(1), Err(Exhausted { limit: 1 }));
        // the work of a part of its own
        let mut whole = Budget::new(2);
        let mut part = whole.part(u64::MAX);
        assert_eq!(part.hold(u64::MAX), Ok(()));
        let mut inner = part.part(1);
        assert_eq!(inner.charge(1), Ok(()));
        assert_eq!(inner.charge(1), Err(Exhausted { limit: 1 }));
        part.record(inner.charged());
        // the inner one overran by one, so the payer has no more
        assert_eq!((part.charged(), part.charge(0)), (2, Ok(())));
        assert_eq!(part.part(9), Budget::within(9, 0));
        assert_eq!(part.charge(1), out);
        whole.record(part.charged());
        assert_eq!(whole.charge(0), Err(Exhausted { limit: 2 }));
        // a finite limit keeps its room, whatever the payer has
        let mut b = Budget::new(10);
        assert_eq!(b.hold(10), Ok(()));
        assert_eq!(b.part(4), Budget::within(4, 0));
    }

    #[test]
    fn a_payer_is_kept_where_a_limit_is_lowered() {
        let mut b = Budget::within(10, 4);
        assert_eq!(b.charge(3), Ok(()));
        assert!(b.pays(1) && !b.pays(2));
        let mut less = b.ending_at(6);
        assert_eq!((less.limit(), less.used(), less.charged()), (6, 3, 3));
        assert_eq!(less.charge(1), Ok(()));
        assert_eq!(less.charge(1), Err(Exhausted { limit: 6 }));
        assert_eq!(b.ending_at(20), b);
        let mut plain = Budget::new(10).ending_at(2);
        assert!(plain.pays(2) && !plain.pays(3));
        assert_eq!(plain.charge(2), Ok(()));
        assert_eq!(plain.charge(1), Err(Exhausted { limit: 2 }));
    }

    /// Only a charge tells whether a budget ran out: not what remains of its limit, nor a charge of more
    /// than that, which one without end takes too.
    #[test]
    fn what_remains_does_not_tell_whether_a_budget_ran_out() {
        let ran_out = |b: &Budget| { *b }.charge(0).is_err();
        let mut full = Budget::new(10);
        assert_eq!(full.charge(10), Ok(()));
        assert_eq!((full.remaining(), ran_out(&full)), (0, false));
        let mut b = Budget::within(100, 10);
        assert_eq!(b.charge(11), Err(Exhausted { limit: 100 }));
        assert_eq!((b.remaining(), b.used() > b.limit()), (89, false));
        assert!(ran_out(&b));
        let mut free = Budget::unlimited();
        assert_eq!(free.charge(free.remaining().saturating_add(1)), Ok(()));
        assert_eq!((free.used(), ran_out(&free)), (u64::MAX, false));
    }

    /// A step with a limit of its own, settled as [`Budget::part`] says, ends the same way on every budget
    /// that holds the work it tells, and on a smaller one that budget ran out. So it does in a budget
    /// whose payer has less than its limit, and with units set aside.
    #[test]
    fn a_part_settled_by_its_work_ends_the_same_on_every_budget_that_pays() {
        const LIMIT: u64 = 20;
        // whether the step came to its end, and whether `whole` holds what it took
        let step = |whole: &mut Budget, aside: u64, charges: &[u64]| {
            let mut part = whole.part(LIMIT);
            let ended = part.hold(aside).is_ok() && charges.iter().all(|&n| part.charge(n).is_ok());
            whole.charge(part.charged().min(LIMIT)).map(|()| ended)
        };
        let all: [(&[u64], u64, bool, u64); 6] = [
            (&[5, 5, 5], 0, true, 15),
            (&[5, 5, 10], 0, true, 20),
            (&[5, 5, 11], 0, false, 20),
            (&[5, 500], 0, false, 20),
            (&[5, 5, 5], 5, true, 15),
            (&[5, 5, 5], 6, false, 15),
        ];
        for (charges, aside, ends, work) in all {
            let mut free = Budget::unlimited();
            assert_eq!(step(&mut free, aside, charges), Ok(ends), "{charges:?}");
            assert_eq!(free.used(), work, "{charges:?}");
            for left in 0..=2 * LIMIT {
                for mut whole in [Budget::new(left), Budget::within(1000, left)] {
                    let limit = whole.limit();
                    let got = step(&mut whole, aside, charges);
                    let want = if left < work {
                        Err(Exhausted { limit })
                    } else {
                        Ok(ends)
                    };
                    assert_eq!(got, want, "{charges:?} {aside} of {left}");
                }
            }
        }
    }

    #[test]
    fn stop_is_clear_until_set_and_stays_set() {
        let s = Stop::new();
        assert!(!s.is_set());
        assert_eq!(s.check(), Ok(()));
        s.set();
        assert!(s.is_set());
        assert_eq!(s.check(), Err(Stopped));
        assert!(!Stop::default().is_set());
    }

    /// Small counts add up to units, a count at its end wraps to nothing smaller, and a stop is
    /// heard before anything is charged.
    #[test]
    fn a_meter_charges_a_unit_for_its_products() {
        let (mut b, stop) = (Budget::new(3), Stop::new());
        let mut meter = Meter::new(&mut b, &stop);
        for _ in 0..4 {
            assert_eq!(meter.charge(PRODUCTS_A_UNIT / 4), Ok(()));
        }
        assert_eq!(meter.charge(PRODUCTS_A_UNIT - 1), Ok(()));
        assert_eq!(meter.step(0), Ok(()));
        assert_eq!(meter.charge(1), Ok(()));
        let out = Halted::Exhausted(Exhausted { limit: 3 });
        assert_eq!(meter.step(0), Err(out));
        assert_eq!(b.charged(), 4);
        let mut b = Budget::unlimited();
        let mut meter = Meter::new(&mut b, &stop);
        assert_eq!((meter.charge(1), meter.charge(u64::MAX)), (Ok(()), Ok(())));
        assert_eq!(meter.poll(), Ok(()));
        stop.set();
        assert_eq!(meter.poll(), Err(Halted::Stopped));
        assert_eq!(meter.step(u64::MAX), Err(Halted::Stopped));
        assert_eq!(b.charged(), u64::MAX / PRODUCTS_A_UNIT);
        assert_eq!(
            (out.kind(), out.name()),
            (ErrorKind::Exhausted, "budget_exhausted")
        );
        assert_eq!(
            (Halted::Stopped.kind(), Halted::Stopped.name()),
            (ErrorKind::Cancelled, "stopped")
        );
    }

    #[test]
    fn the_causes_have_kinds_and_names() {
        assert_eq!(Exhausted { limit: 1 }.kind(), ErrorKind::Exhausted);
        assert_eq!(Stopped.kind(), ErrorKind::Cancelled);
        assert_eq!(Exhausted { limit: 1 }.name(), "budget_exhausted");
        assert_eq!(Stopped.name(), "stopped");
        assert_eq!(
            Exhausted { limit: 5 }.to_string(),
            "the work budget of 5 units ran out"
        );
    }

    // wasm32-wasip1 cannot spawn threads; the xplat job runs this crate there.
    #[test]
    #[cfg_attr(target_os = "wasi", ignore = "wasi has no threads")]
    fn stop_is_shared_across_threads() {
        fn shared<T: Send + Sync>() {}
        shared::<Stop>();
        let s = Stop::new();
        std::thread::scope(|t| {
            t.spawn(|| s.set());
        });
        assert!(s.is_set());
    }
}
