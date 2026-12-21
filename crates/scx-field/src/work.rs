// Written for solidcorex.
//! Logical work for sampling a compiled, self-contained graph.
use crate::Error;
use core::{fmt, num::NonZeroU32};
use scx_num::{
    budget::{Budget, Exhausted, Stop, Stopped},
    error::ErrorKind,
};

/// Poll cancellation before charging a deterministic amount of field work.
pub fn charge(budget: &mut Budget, stop: &Stop, units: u64) -> Result<(), Error> {
    stop.check().map_err(|_| Error::Cancelled)?;
    budget.charge(units).map_err(|_| Error::Limit)
}

/// Instructions per point. Count a shared instruction once per coordinate frame.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SampleWork(NonZeroU32);

impl SampleWork {
    /// A compiled plan always has at least its root.
    pub fn new(units: u32) -> Result<Self, Error> {
        NonZeroU32::new(units).map(Self).ok_or(Error::Invalid)
    }

    /// Logical instructions charged per point, independent of physical lane count.
    #[must_use]
    pub const fn units(self) -> u32 {
        self.0.get()
    }

    /// Reserve a whole job before allocation or dispatch. Charge through the
    /// first unaffordable point on refusal, just as repeated point admission
    /// would. An admitted job keeps its reservation even on later failure.
    pub fn admit(self, count: usize, budget: &mut Budget, stop: &Stop) -> Result<(), BatchError> {
        stop.check().map_err(BatchError::Cancelled)?;
        if count == 0 {
            return Ok(());
        }
        let units = u64::from(self.units());
        let admitted = (budget.remaining() / units)
            .saturating_add(1)
            .min(count as u64);
        budget
            .charge(admitted.saturating_mul(units))
            .map_err(BatchError::Exhausted)
    }
}

/// Failure of a complete batch. No prefix is returned.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BatchError {
    /// Caller requested cancellation.
    Cancelled(Stopped),
    /// Insufficient logical work remaining.
    Exhausted(Exhausted),
    /// Plan or sample error.
    Field(Error),
}

impl From<Error> for BatchError {
    fn from(e: Error) -> Self {
        Self::Field(e)
    }
}

impl Error {
    /// Actionable kernel classification. Unknown retains numerical uncertainty.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Error::Invalid | Error::Missing | Error::Refused => ErrorKind::Refused,
            Error::Limit => ErrorKind::Exhausted,
            Error::Cancelled => ErrorKind::Cancelled,
            Error::Defect => ErrorKind::Defect,
            Error::Unknown | Error::Unsupported => ErrorKind::Unsupported,
        }
    }
}

impl std::error::Error for Error {}

impl BatchError {
    /// Kernel failure classification. The variant retains the specific cause.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        match self {
            Self::Cancelled(e) => e.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Field(e) => e.kind(),
        }
    }
}

impl fmt::Display for BatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Cancelled(e) => e.fmt(f),
            Self::Exhausted(e) => e.fmt(f),
            Self::Field(e) => e.fmt(f),
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Error::Refused => "the kernel refused the field query",
            Error::Defect => "the kernel detected a defect during the field query",
            Error::Cancelled => "the field query was cancelled",
            Error::Invalid => "invalid field sampling input",
            Error::Unsupported => "the field does not support this sampling operation",
            Error::Unknown => "the field sample is numerically undecided",
            Error::Limit => "field sampling exceeded a resource limit",
            Error::Missing => "field sampling requires a missing asset or revision",
        })
    }
}

impl std::error::Error for BatchError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Cancelled(e) => Some(e),
            Self::Exhausted(e) => Some(e),
            Self::Field(e) => Some(e),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn admission_matches_sequential_charges() -> Result<(), Error> {
        for units in [1, 3, 38, u32::MAX] {
            let work = SampleWork::new(units)?;
            for limit in [0, 1, 8, 39, 300, u64::MAX - 1, u64::MAX] {
                for count in [0, 1, 7, 8, 9, 64, 65] {
                    let mut budget = Budget::new(limit);
                    budget.record(1);
                    let mut reference = budget;
                    let expected = (0..count).try_for_each(|_| reference.charge(u64::from(units)));
                    assert_eq!(
                        work.admit(count, &mut budget, &Stop::new()),
                        expected.map_err(BatchError::Exhausted)
                    );
                    assert_eq!(budget, reference);
                }
            }
        }
        assert_eq!(SampleWork::new(0), Err(Error::Invalid));
        Ok(())
    }
}
