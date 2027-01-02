// Written for solidcorex. Apache-2.0.
//! Work a caller with a budget pays for before each step of it, in readings that otherwise look at
//! no budget (a face's boundary, its seam's lines, a draft's checks).

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_surface::Surface;

use crate::content::BLOCK;
use crate::record::FaceRecord;

/// How many stored poles, uses or whole polynomial spans one unit reads, a unit being one enclosure
/// of a single span.
pub(crate) const READ_PER_UNIT: usize = 16;
/// The most units of one step: past it the reading ends with no answer, since nothing is asked and no
/// stop is seen within a step.
pub(crate) const MOST_AT_ONCE: usize = 1 << 16;

/// The points `surface`'s net stores, which a compare with another or a search for a collapsed line goes
/// through, and of a procedural surface the numbers of its definition; at least one.
pub(crate) fn net(surface: &Surface) -> usize {
    match surface {
        Surface::Nurbs(n) => 1 + n.points().points().len(),
        Surface::Procedural(p) => 1 + p.reads() + p.net().points().points().len(),
        _ => 1,
    }
}

/// How many uses the loops of `face` have. `pay` is told of the loops, [`BLOCK`] at a time at most,
/// before their lengths are read.
pub(crate) fn uses<E>(
    face: &FaceRecord,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<usize, E> {
    let mut all = 0;
    for some in face.loops.chunks(BLOCK) {
        pay(some.len())?;
        all += some.iter().map(|l| l.uses.len()).sum::<usize>();
    }
    Ok(all)
}

/// The budget and the stop of a caller that has them, or nobody's: one way through the same work for
/// both. What a step takes is reckoned only where somebody pays.
pub(crate) struct Purse<'a> {
    paid: Option<(&'a mut Budget, &'a Stop)>,
    /// For a test: the looks at the stop still to come before it counts as set.
    #[cfg(test)]
    looks: Option<usize>,
}

impl<'a> Purse<'a> {
    /// Nobody pays and nothing ends the work.
    pub(crate) const fn free() -> Self {
        Self {
            paid: None,
            #[cfg(test)]
            looks: None,
        }
    }

    pub(crate) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            paid: Some((budget, stop)),
            #[cfg(test)]
            looks: None,
        }
    }

    /// The purse whose stop counts as set after `looks` looks at it.
    #[cfg(test)]
    pub(crate) const fn stopped_after(mut self, looks: usize) -> Self {
        self.looks = Some(looks);
        self
    }

    /// The looks left of [`Purse::stopped_after`].
    #[cfg(test)]
    pub(crate) const fn looks_left(&self) -> Option<usize> {
        self.looks
    }

    /// The budget and the stop, for work that takes them itself.
    pub(crate) fn both(&mut self) -> Option<(&mut Budget, &Stop)> {
        self.paid
            .as_mut()
            .map(|(budget, stop)| (&mut **budget, *stop))
    }

    /// Looks at the stop, within a pass that is paid for already.
    ///
    /// # Errors
    ///
    /// [`Stopped`](scx_num::budget::Stopped) where the stop is set.
    pub(crate) fn look(&mut self) -> Result<(), Stopped> {
        #[cfg(test)]
        if let Some(looks) = &mut self.looks {
            *looks = looks.checked_sub(1).ok_or(Stopped)?;
        }
        match &self.paid {
            Some((_, stop)) => stop.check(),
            None => Ok(()),
        }
    }

    /// Pays `units` before they are worked.
    ///
    /// # Errors
    ///
    /// [`Stopped`](scx_num::budget::Stopped) where the stop is set, else
    /// [`Exhausted`](scx_num::budget::Exhausted) where the budget has less.
    pub(crate) fn units<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        units: impl FnOnce() -> usize,
    ) -> Result<(), E> {
        self.look()?;
        if let Some((budget, _)) = self.both() {
            budget.charge(units() as u64)?;
        }
        Ok(())
    }

    /// Pays for a pass over `entries` of what is stored, a unit for each [`READ_PER_UNIT`] begun.
    ///
    /// # Errors
    ///
    /// As [`Purse::units`].
    pub(crate) fn pass<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        entries: impl FnOnce() -> usize,
    ) -> Result<(), E> {
        self.units(|| entries().div_ceil(READ_PER_UNIT))
    }

    /// Pays for a pass that counts what the next one goes through, over `entries` of records paid for
    /// before or beside it: nothing for fewer than [`READ_PER_UNIT`].
    ///
    /// # Errors
    ///
    /// As [`Purse::units`].
    pub(crate) fn count<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        entries: impl FnOnce() -> usize,
    ) -> Result<(), E> {
        self.units(|| entries() / READ_PER_UNIT)
    }

    /// Pays for a record and a pass over the `entries` it holds.
    ///
    /// # Errors
    ///
    /// As [`Purse::units`].
    pub(crate) fn record<E: From<Exhausted> + From<Stopped>>(
        &mut self,
        entries: impl FnOnce() -> usize,
    ) -> Result<(), E> {
        self.units(|| 1 + entries() / READ_PER_UNIT)
    }
}

/// Asked before each step for what it takes; the reading ends, with no answer, where it says `false`.
pub(crate) trait Payer {
    /// Whether an enclosure of a part of a curve, or a point of it, which takes `work`, may be done.
    fn takes(&mut self, work: impl FnOnce() -> usize) -> bool;
    /// Whether a pass over what is stored (uses, poles, pieces) may be done.
    fn stores(&mut self, work: impl FnOnce() -> usize) -> bool;
    /// Whether a step was refused: the reading is no answer.
    fn ended(&self) -> bool;
}

/// Nobody pays, and nothing is reckoned but under a [`Counted`].
pub(crate) struct Free;

impl Payer for Free {
    fn takes(&mut self, _: impl FnOnce() -> usize) -> bool {
        true
    }

    fn stores(&mut self, _: impl FnOnce() -> usize) -> bool {
        true
    }

    fn ended(&self) -> bool {
        false
    }
}

/// Pays for the enclosures alone, by a caller that has paid for the stored passes already.
pub(crate) struct Parts<F> {
    each: F,
    ended: bool,
}

impl<F: FnMut(usize) -> bool> Parts<F> {
    pub(crate) const fn new(each: F) -> Self {
        Self { each, ended: false }
    }
}

impl<F: FnMut(usize) -> bool> Payer for Parts<F> {
    fn takes(&mut self, work: impl FnOnce() -> usize) -> bool {
        self.ended = self.ended || !(self.each)(work());
        !self.ended
    }

    fn stores(&mut self, _: impl FnOnce() -> usize) -> bool {
        !self.ended
    }

    fn ended(&self) -> bool {
        self.ended
    }
}

/// Another payer, with what the enclosures it paid for come to.
pub(crate) struct Counted<'a, P> {
    pay: &'a mut P,
    pub(crate) work: usize,
}

impl<'a, P> Counted<'a, P> {
    pub(crate) const fn new(pay: &'a mut P) -> Self {
        Self { pay, work: 0 }
    }
}

impl<P: Payer> Payer for Counted<'_, P> {
    fn takes(&mut self, work: impl FnOnce() -> usize) -> bool {
        let work = work();
        self.work = self.work.saturating_add(work);
        self.pay.takes(|| work)
    }

    fn stores(&mut self, work: impl FnOnce() -> usize) -> bool {
        self.pay.stores(work)
    }

    fn ended(&self) -> bool {
        self.pay.ended()
    }
}

/// Pays for every step.
pub(crate) struct All<'a, F, E> {
    pay: &'a mut F,
    /// The most units of a step that is asked for.
    most: usize,
    failed: Option<E>,
    ended: bool,
}

impl<E, F: FnMut(u64) -> Result<(), E>> Payer for All<'_, F, E> {
    fn takes(&mut self, work: impl FnOnce() -> usize) -> bool {
        if self.ended {
            return false;
        }
        let work = work();
        self.failed = if work > self.most {
            self.ended = true;
            None
        } else {
            (self.pay)(work as u64).err()
        };
        self.ended |= self.failed.is_some();
        !self.ended
    }

    fn stores(&mut self, work: impl FnOnce() -> usize) -> bool {
        self.takes(work)
    }

    fn ended(&self) -> bool {
        self.ended
    }
}

/// `read` with `pay` asked before each step for its units. A step of more than [`MOST_AT_ONCE`] is
/// not asked for: it ends the reading, which then has no answer.
///
/// # Errors
///
/// The first error of `pay`; what was read until then is dropped, and `pay` not asked again.
pub(crate) fn paid<F: FnMut(u64) -> Result<(), E>, T, E>(
    pay: &mut F,
    read: impl FnOnce(&mut All<'_, F, E>) -> T,
) -> Result<T, E> {
    paid_up_to(MOST_AT_ONCE, pay, read)
}

/// [`paid`] with every step asked for, however large, so that the answer is the one nobody pays for.
///
/// # Errors
///
/// As [`paid`].
pub(crate) fn paid_whole<F: FnMut(u64) -> Result<(), E>, T, E>(
    pay: &mut F,
    read: impl FnOnce(&mut All<'_, F, E>) -> T,
) -> Result<T, E> {
    paid_up_to(usize::MAX, pay, read)
}

fn paid_up_to<F: FnMut(u64) -> Result<(), E>, T, E>(
    most: usize,
    pay: &mut F,
    read: impl FnOnce(&mut All<'_, F, E>) -> T,
) -> Result<T, E> {
    let mut all = All {
        pay,
        most,
        failed: None,
        ended: false,
    };
    let out = read(&mut all);
    all.failed.map_or(Ok(out), Err)
}
