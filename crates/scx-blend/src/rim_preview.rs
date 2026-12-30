// Written for solidcorex. Apache-2.0.
//! An edit from fixed stock, separate from a sequence of committed edits.

use crate::insert::NoItems;
use crate::{RimChamfer, RimChamferError as Error, RimFillet};
use scx_algo::executor::{Executor, Serial};
use scx_brep::{
    Brep, EdgeId,
    op::{Cx, Done},
};
use scx_check::{Preview, PreviewChecks};
use scx_num::units::Length;

/// The section to hold fixed while varying the size of a complete rim.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RimProfile {
    /// A constant ball radius.
    Round,
    /// Equal setbacks on the two supports.
    Chamfer,
}

enum Support {
    Chamfer(RimChamfer),
    Round(RimFillet),
}

/// A drag on fixed stock. The input, selection and profile are fixed by
/// [`Self::new`]. Every result describes changes from that input, so it
/// can replace any earlier preview, including after a refusal or a reversal.
/// Discard the preparation when any of those inputs change.
///
/// The previous proof is an optimisation only. An edit never starts from
/// the last displayed geometry. Keep the last accepted result separately
/// and replace it only when the new result is still wanted.
pub struct RimPreview {
    support: Support,
    checks: PreviewChecks,
}

impl RimPreview {
    /// Prepare one or two entire planar end loops on spline walls.
    /// The order of the loops fixes the order of the per-loop sizes.
    ///
    /// # Errors
    ///
    /// As [`RimFillet::new`] and [`RimChamfer::new`]. A refusal leaves the
    /// caller free to use the ordinary blend on the original input.
    pub fn new(
        stock: &Brep,
        rims: &[Vec<EdgeId>],
        profile: RimProfile,
        cx: &mut Cx<'_>,
    ) -> Result<Self, Error> {
        let support = match profile {
            RimProfile::Round => Support::Round(RimFillet::new(stock, rims, cx)?),
            RimProfile::Chamfer => Support::Chamfer(RimChamfer::new(stock, rims, cx)?),
        };
        Ok(Self {
            support,
            checks: PreviewChecks::default(),
        })
    }

    /// Build and fully check one candidate with one size per loop.
    ///
    /// # Errors
    ///
    /// As [`Self::preview_with`].
    pub fn preview(
        &mut self,
        sizes: &[Length],
        sections: &dyn Executor,
        cx: &mut Cx<'_>,
    ) -> Result<Done<NoItems>, Error> {
        self.preview_with(sizes, sections, &Serial, cx, |_| ())
            .map(|p| p.0)
    }

    /// Run the full proof and a separate read such as tessellation on the
    /// same candidate. `sections` schedules independent geometric sections.
    /// `pair` schedules the proof and read. The read uses its own budget and
    /// any nested parallelism must be reentrant or independently scheduled.
    ///
    /// Keep speculative work in the read's return value, never publish it
    /// inside the closure. It is returned only after proof and a final stop
    /// check. Before display, also check the request is current and the
    /// read itself succeeded. The report charges construction and checking.
    ///
    /// # Errors
    ///
    /// As for a prepared rim edit. A stopped, unproved, incomplete or
    /// over-budget calculation never returns a candidate.
    pub fn preview_with<T: Send>(
        &mut self,
        sizes: &[Length],
        sections: &dyn Executor,
        pair: &dyn Executor,
        cx: &mut Cx<'_>,
        read: impl FnOnce(&Brep) -> T + Send,
    ) -> Result<(Done<NoItems>, T), Error> {
        cx.stop.check().map_err(|_| Error::Cancelled)?;
        if !cx.proves() {
            return Err(Error::Unsupported("proof mode required".into()));
        }
        let mut done = match &mut self.support {
            Support::Chamfer(rim) => rim.build_from_stock(sizes, sections, cx)?,
            Support::Round(rim) => rim.build_from_stock(sizes, sections, cx)?,
        };
        let mut budget = cx.budget();
        let checked = (|| {
            budget.charge(done.report.work).map_err(Error::Exhausted)?;
            let inspect = |cx: &mut Cx<'_>| self.checks.inspect_with(&done.body, cx, pair, read);
            // Do not turn an unlimited context into a finite grant by
            // subtracting construction: a finite grant disables proof reuse.
            let proof = if budget.limit() == u64::MAX {
                let before = cx.scratch.charged();
                let result = inspect(cx);
                let after = cx.scratch.charged();
                let work = after
                    .checked_sub(before)
                    .filter(|_| after != u64::MAX)
                    .ok_or_else(|| {
                        Error::Exhausted(scx_num::budget::Exhausted {
                            limit: budget.limit(),
                        })
                    })?;
                budget.charge(work).map_err(Error::Exhausted)?;
                result
            } else {
                cx.metered(&mut budget, inspect)
            };
            cx.stop.check().map_err(|_| Error::Cancelled)?;
            match proof.map_err(Error::Check)? {
                Preview::Proved { value, .. } => Ok(value),
                Preview::Unproved(findings) => Err(Error::Unproved(Box::new(findings))),
                Preview::Incomplete => {
                    Err(Error::Unsupported("incomplete preview dispatch".into()))
                }
            }
        })();
        if checked.is_err() {
            cx.scratch.note_unreported(budget.used());
        }
        done.report.work = budget.used();
        Ok((done, checked?))
    }
}
