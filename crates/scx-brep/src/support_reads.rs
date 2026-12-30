// Written for solidcorex. Apache-2.0.
//! Reads independent of a blend's size. A new body has new cells, even where it
//! reuses face ids. Key the remaining inputs by bits, including signed zeros.
//! No choice of side, contact, trimming or fit is kept here.

use std::collections::BTreeMap;
use std::sync::Mutex;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::invert::Inversion;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{StandIn, Surface, SurfaceError};

use crate::{Face, FaceId};

type Table<const N: usize, T> = Mutex<BTreeMap<(FaceId, [u64; N]), (T, u64)>>;

#[derive(Default)]
pub(crate) struct Reads {
    feet: Table<3, Inversion<Point2>>,
    claims: Table<5, Option<StandIn>>,
}

// Bound both growth over a long drag and contention between independent readers.
// Neither a busy table nor a full one prevents the ordinary geometric read.
fn read<const N: usize, T: Clone>(
    table: &Table<N, T>,
    key: (FaceId, [u64; N]),
    budget: &mut Budget,
    stop: &Stop,
    compute: impl FnOnce(&mut Budget) -> Result<T, SurfaceError>,
) -> Result<T, SurfaceError> {
    const LIMIT: usize = 256;
    // Keep every exhaustion point and the order of its polls for metered work.
    if budget.limit() != u64::MAX || stop.check().is_err() {
        return compute(budget);
    }
    if let Ok(entries) = table.try_lock()
        && let Some((answer, work)) = entries.get(&key)
    {
        budget.record(*work);
        return Ok(answer.clone());
    }
    let before = budget.used();
    let answer = compute(budget)?;
    if budget.used() < u64::MAX
        && let Ok(mut entries) = table.try_lock()
        && entries.len() < LIMIT
    {
        entries
            .entry(key)
            .or_insert_with(|| (answer.clone(), budget.used() - before));
    }
    Ok(answer)
}

impl Face<'_> {
    /// Nearest point on the untrimmed support, without a seed or a domain restriction.
    /// Identical queries on a finished NURBS face can share the geometric work.
    ///
    /// # Errors
    ///
    /// As for [`Surface::invert`].
    pub fn invert_support(
        self,
        p: Point3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inversion<Point2>, SurfaceError> {
        let s = self.surface();
        let compute = |b: &mut Budget| s.invert(p, None, None, b, stop);
        let (Surface::Nurbs(_), Some(body)) = (s, self.at.body) else {
            return compute(budget);
        };
        let key = (self.id(), [p.x, p.y, p.z].map(f64::to_bits));
        read(
            &body.cells.supports.get_or_init(Box::default).feet,
            key,
            budget,
            stop,
            compute,
        )
    }

    /// The analytic surface this support stands for over exactly `over` at `within`.
    /// The claim belongs to these bounds, not to an arbitrary trim of the face.
    ///
    /// # Errors
    ///
    /// As for [`StandIn::of`].
    pub fn support_stand_in(
        self,
        over: &Extent2d,
        within: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<StandIn>, SurfaceError> {
        let s = self.surface();
        let compute = |b: &mut Budget| StandIn::of(s, over, within, b, stop);
        let (Surface::Nurbs(_), Some(body)) = (s, self.at.body) else {
            return compute(budget);
        };
        let key = (
            self.id(),
            [
                over.x_min(),
                over.y_min(),
                over.x_max(),
                over.y_max(),
                within.length().mm(),
            ]
            .map(f64::to_bits),
        );
        read(
            &body.cells.supports.get_or_init(Box::default).claims,
            key,
            budget,
            stop,
            compute,
        )
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]
    use super::*;

    #[test]
    fn only_a_complete_unmetered_read_can_be_replayed() {
        let table = Table::default();
        let key = (FaceId::from_raw(0), [0]);
        let stop = Stop::new();
        let mut b = Budget::unlimited();
        let fail = |_: &mut Budget| Err::<u32, _>(SurfaceError::Stopped);
        assert!(read(&table, key, &mut b, &stop, fail).is_err());
        let load = |b: &mut Budget| {
            b.record(13);
            Ok(7)
        };
        b.record(4);
        assert_eq!(read(&table, key, &mut b, &stop, load).unwrap(), 7);
        assert_eq!(read(&table, key, &mut b, &stop, |_| panic!()).unwrap(), 7);
        assert_eq!(b.used(), 30);
        let mut small = Budget::new(1);
        assert!(
            read(&table, key, &mut small, &stop, |b| {
                b.charge(2).map_err(SurfaceError::Exhausted)?;
                Ok(7)
            })
            .is_err()
        );
        assert_eq!(small.used(), 2);
        // A conflicting reader does not block the ordinary read.
        {
            let _guard = table.lock().unwrap();
            assert_eq!(read(&table, key, &mut b, &stop, load).unwrap(), 7);
        }
        stop.set();
        assert!(read(&table, key, &mut b, &stop, fail).is_err());
    }
}
