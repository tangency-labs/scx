// Written for solidcorex. Apache-2.0.
//! The uses of a chain's edges on the faces it may be left by, each face looked through once,
//! and the grant that choosing the chain's support and side is paid from.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, Face, FaceId, Use};
use scx_num::budget::{Budget, Stop};
use scx_surface::SurfaceError;

use super::error::{SheetBlendError, SheetBlendRefusal, refused};

/// A budget, and the stop polled with every charge to it: the largest charge is the most work
/// done between two polls.
pub(super) struct Work<'w> {
    pub(super) budget: &'w mut Budget,
    pub(super) stop: &'w Stop,
    /// For a test: the stop is set at the first charge once this much is used.
    #[cfg(test)]
    pub(super) stop_at: Option<u64>,
}

/// The largest charge for reads of an edge by its arc length ([`ChainLine::even`]): one point of it
/// is found in 60 halvings of five evaluations each, about 75 evaluations a unit.
///
/// [`ChainLine::even`]: super::chain::ChainLine::even
pub(super) const READ: u64 = 4;

/// How many of a spline's knots a unit of the budget looks over: each is a few comparisons, some
/// nanoseconds against a unit's microsecond ([`Budget`]).
pub(super) const KNOTS_A_UNIT: usize = 64;

/// `f` with work nobody pays for and nobody stops, for a caller that has no grant to give.
pub(super) fn unpaid<R>(f: impl FnOnce(&mut Work<'_>) -> R) -> R {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    f(&mut Work::new(&mut budget, &stop))
}

impl<'w> Work<'w> {
    /// Work paid from `budget`, polling `stop`.
    pub(super) const fn new(budget: &'w mut Budget, stop: &'w Stop) -> Self {
        Self {
            budget,
            stop,
            #[cfg(test)]
            stop_at: None,
        }
    }

    /// Pays for `units` of work about to be done.
    pub(super) fn charge(&mut self, units: u64) -> Result<(), SheetBlendError> {
        #[cfg(test)]
        if self.stop_at.is_some_and(|n| self.budget.used() >= n) {
            self.stop.set();
        }
        self.stop.check().map_err(|_| SurfaceError::Stopped)?;
        self.budget.charge(units).map_err(SurfaceError::Exhausted)?;
        Ok(())
    }
}

/// The first use of each edge on a face, a face looked through when it is first
/// asked for.
pub(super) struct Uses<'b, 'w> {
    body: &'b Brep,
    faces: BTreeMap<FaceId, BTreeMap<EdgeId, Use<'b>>>,
    pub(super) work: Work<'w>,
}

impl<'b, 'w> Uses<'b, 'w> {
    /// None looked for yet, and all to be paid from `budget`.
    pub(super) const fn new(body: &'b Brep, budget: &'w mut Budget, stop: &'w Stop) -> Self {
        Self {
            body,
            faces: BTreeMap::new(),
            work: Work::new(budget, stop),
        }
    }

    /// `face`, and its first use of `edge` (a seam's in loop order). A unit
    /// for the question, whatever its answer, and one for each use of a face not asked for before.
    pub(super) fn on(
        &mut self,
        face: FaceId,
        edge: EdgeId,
    ) -> Result<(Face<'b>, Use<'b>), SheetBlendError> {
        self.work.charge(1)?;
        let none = refused(SheetBlendRefusal::NoFace);
        let Some(f) = self.body.face(face) else {
            return Err(none);
        };
        if !self.faces.contains_key(&face) {
            let mut first = BTreeMap::new();
            for u in f.uses() {
                self.work.charge(1)?;
                first.entry(u.record().edge).or_insert(u);
            }
            self.faces.insert(face, first);
        }
        let u = self.faces.get(&face).and_then(|first| first.get(&edge));
        Ok((f, *u.ok_or(none)?))
    }
}
