// Written for solidcorex. Apache-2.0.
//! The price of short scans over what an operation already holds.

use scx_num::budget::{Budget, Stop};

use crate::BooleanError;

/// How many places a scan reads for one unit of the budget.
const A_UNIT: usize = 16;

/// The places read by the scans of one operation, paid for a unit for every sixteen. What a scan leaves of a
/// unit is carried to the next, so that many short scans pay what one long one does.
#[derive(Default)]
pub(crate) struct Visits {
    carried: usize,
}

impl Visits {
    /// Pays for `n` more places, before they are read.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
    pub(crate) fn pay(
        &mut self,
        n: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        stop.check()?;
        let all = self.carried.saturating_add(n);
        budget.charge(u64::try_from(all / A_UNIT).unwrap_or(u64::MAX))?;
        self.carried = all % A_UNIT;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// Scans of any lengths pay a unit for every sixteen places they read together, and a stop is heard first.
    #[test]
    fn short_scans_pay_together() {
        for lengths in [vec![1; 160], vec![15, 17, 128], vec![160], vec![7; 23]] {
            let (mut visits, mut budget) = (Visits::default(), Budget::unlimited());
            for &n in &lengths {
                visits.pay(n, &mut budget, &Stop::new()).unwrap();
            }
            let all: usize = lengths.iter().sum();
            assert_eq!(budget.used(), (all / 16) as u64, "{lengths:?}");
        }
        let (mut budget, halt) = (Budget::new(1), Stop::new());
        halt.set();
        let got = Visits::default().pay(16, &mut budget, &halt);
        assert_eq!((got, budget.used()), (Err(BooleanError::Cancelled), 0));
        let got = Visits::default().pay(32, &mut budget, &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{got:?}"
        );
    }
}
