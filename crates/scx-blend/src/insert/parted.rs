// Written for solidcorex. Apache-2.0.
//! The faces a face was split into.

use std::collections::BTreeMap;

use scx_brep::FaceId;
use scx_num::budget::{Budget, Stop};

use super::{InsertError, spend};

/// Which faces were made of which by the splits at a vertex their boundary passed twice
/// ([`super::Insert::part_at`], [`super::supports_parted`]).
#[derive(Debug, Default)]
pub(super) struct Parted {
    /// By a face split: those made of it, each with its place among all the splits.
    of: BTreeMap<FaceId, Vec<(usize, FaceId)>>,
    splits: usize,
}

impl Parted {
    pub(super) fn split(&mut self, face: FaceId, made: FaceId) {
        self.of.entry(face).or_default().push((self.splits, made));
        self.splits += 1;
    }

    /// The faces that `face` is in after the splits: `face` first, then as they were made. A unit for
    /// each.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's.
    pub(super) fn parts(
        &self,
        face: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<FaceId>, InsertError> {
        spend(budget, stop)?;
        let mut parts: Vec<(usize, FaceId)> = Vec::new();
        let mut asked = 0;
        let mut of = Some(face);
        while let Some(f) = of {
            for made in self.of.get(&f).into_iter().flatten() {
                spend(budget, stop)?;
                parts.push(*made);
            }
            of = parts.get(asked).map(|p| p.1);
            asked += 1;
        }
        parts.sort_unstable();
        Ok((core::iter::once(face))
            .chain(parts.into_iter().map(|p| p.1))
            .collect())
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// A face parted again and again: each part's own parts, in the order made, for a unit each.
    #[test]
    fn a_part_has_its_own_parts() {
        let f = FaceId::from_raw;
        let mut all = Parted::default();
        for (of, made) in [(1, 7), (2, 8), (7, 3), (1, 9), (3, 4)] {
            all.split(f(of), f(made));
        }
        let ask = |face: u32, units: u64, stop: &Stop| {
            let mut budget = Budget::new(units);
            all.parts(f(face), &mut budget, stop)
                .map(|p| (p, budget.used()))
        };
        for (face, parts) in [
            (1, vec![1, 7, 3, 9, 4]),
            (7, vec![7, 3, 4]),
            (2, vec![2, 8]),
            (5, vec![5]),
        ] {
            let n = parts.len() as u64;
            let want: Vec<FaceId> = parts.into_iter().map(f).collect();
            assert_eq!(ask(face, n, &Stop::new()).unwrap(), (want, n));
            assert!(matches!(
                ask(face, n - 1, &Stop::new()),
                Err(InsertError::Exhausted(_))
            ));
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(ask(1, 9, &stop), Err(InsertError::Stopped)));
    }
}
