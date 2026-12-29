// Written for solidcorex. Apache-2.0.
//! Work a caller with a budget pays for before each step of it, in readings that otherwise look at
//! no budget (a face's boundary, its seam's lines).

/// How many stored poles, uses or whole polynomial spans one unit reads, a unit being one enclosure
/// of a single span.
pub(crate) const READ_PER_UNIT: usize = 16;
/// The most units of one step: past it the reading ends with no answer, since nothing is asked and no
/// stop is seen within a step.
pub(crate) const MOST_AT_ONCE: usize = 1 << 16;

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
