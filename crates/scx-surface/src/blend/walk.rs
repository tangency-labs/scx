// Written for solidcorex. Apache-2.0.
//! A long walk (a spine's knots, a control polygon's legs, a support's knot lines) read in
//! batches, so that a caller charges it and may end it as it goes (row `PF9437`).

/// The items of a batch: some nanoseconds each, so a batch costs less than a unit of work.
pub(super) const BATCH: usize = 64;

/// A walk that tells `poll` of each [`BATCH`] items as they are read; an error of `poll` ends it.
pub(super) struct Walk<F> {
    read: usize,
    poll: F,
}

impl<E, F: FnMut(usize) -> Result<(), E>> Walk<F> {
    pub(super) const fn new(poll: F) -> Self {
        Self { read: 0, poll }
    }

    /// `n` more items are read, or are read next.
    pub(super) fn step(&mut self, n: usize) -> Result<(), E> {
        self.read += n;
        if self.read >= BATCH {
            (self.poll)(core::mem::take(&mut self.read))?;
        }
        Ok(())
    }

    /// The walk is over: the rest of a batch is told, though it is none.
    pub(super) fn end(mut self) -> Result<(), E> {
        (self.poll)(self.read)
    }
}

/// The answer of a walk nothing ends.
pub(super) fn whole<T>(walked: Result<T, core::convert::Infallible>) -> T {
    let Ok(all) = walked;
    all
}

/// The items really read, counted for a test where they are read, and a stop set at one of them.
#[cfg(test)]
pub(super) mod seen {
    use scx_num::budget::Stop;
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{Arc, Mutex, PoisonError};
    use std::thread::{ThreadId, current};

    /// A count that is on: the thread it is of, the items read there, and the stop.
    type Count = (ThreadId, usize, Option<(usize, Arc<Stop>)>);

    static ON: AtomicBool = AtomicBool::new(false);
    static COUNT: Mutex<Option<Count>> = Mutex::new(None);
    /// One count at a time.
    static TURN: Mutex<()> = Mutex::new(());

    /// One item is read.
    pub(crate) fn one() {
        if !ON.load(Ordering::Acquire) {
            return;
        }
        let mut count = COUNT.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((of, n, stop)) = count.as_mut()
            && *of == current().id()
        {
            *n += 1;
            if let Some((at, stop)) = stop
                && at == n
            {
                stop.set();
            }
        }
    }

    /// `f`'s answer and the items it read, `stop` set at the item numbered so.
    pub(crate) fn within<T>(stop: Option<(usize, Arc<Stop>)>, f: impl FnOnce() -> T) -> (T, usize) {
        let _turn = TURN.lock().unwrap_or_else(PoisonError::into_inner);
        let put = |c| {
            core::mem::replace(
                &mut *COUNT.lock().unwrap_or_else(PoisonError::into_inner),
                c,
            )
        };
        put(Some((current().id(), 0, stop)));
        ON.store(true, Ordering::Release);
        let made = f();
        ON.store(false, Ordering::Release);
        (made, put(None).map_or(0, |c| c.1))
    }
}
