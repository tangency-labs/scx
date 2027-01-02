// Written for solidcorex. Apache-2.0.
//! The work of an edit told, charged and held to its limit as one figure.
//!
//! The steps of an edit each have the caller's limit, or what a step before them left of it. Some
//! note their work in the scratch, some say it in their report. At its end the edit puts the two
//! together, once: the work told is the work charged and the first limit that is enough.

use scx_brep::op::{Cx, Done};
use scx_curve::CurveError;

use crate::draft::of_limit;
use crate::error::LocalError;

/// What the scratch had noted when an edit began.
#[derive(Clone, Copy)]
pub(crate) struct Since {
    charged: u64,
    unreported: u64,
    overruns: u64,
}

impl Since {
    pub(crate) fn of(cx: &Cx<'_>) -> Self {
        Self {
            charged: cx.scratch.charged(),
            unreported: cx.scratch.unreported(),
            overruns: cx.scratch.overruns(),
        }
    }

    /// The work the edit's steps have noted as charged.
    pub(crate) fn charged(self, cx: &Cx<'_>) -> u64 {
        cx.scratch.charged().saturating_sub(self.charged)
    }

    /// `done`, the whole edit: its report says all the work, what no report carried yet with it, and the
    /// scratch is charged what it was not yet.
    ///
    /// # Errors
    ///
    /// The limit, where the work is past it. It is then noted as in no report.
    pub(crate) fn settled<K>(
        self,
        mut done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, LocalError> {
        let charged = self.charged(cx);
        let lost = cx.scratch.take_unreported(self.unreported);
        let work = done.report.work.saturating_add(lost).max(charged);
        cx.scratch.note_charged(work - charged);
        if let Err(e) = cx.budget().charge(work) {
            cx.scratch.note_unreported(work);
            return Err(CurveError::Exhausted(e).into());
        }
        done.report.work = work;
        Ok(done)
    }

    /// `e`, the edit's error, naming the edit's limit where a step ran out of its share.
    pub(crate) fn named(self, e: LocalError, cx: &Cx<'_>) -> LocalError {
        if cx.scratch.overruns() > self.overruns {
            return of_limit(e, cx.settings.budget);
        }
        e
    }
}
