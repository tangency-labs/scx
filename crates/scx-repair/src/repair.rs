// Written for solidcorex. Apache-2.0.
//! The app's Repair Part as a list of steps (research 75 §6.5, RP8): [`repair`] runs the
//! [`Step`]s in order, each on the previous one's body, and composes their
//! [`Changes`](scx_brep::Changes) ([`Changes::then`](scx_brep::Changes::then), each step's operands numbered past the earlier steps').
//!
//! The pin's `RepairOptions { gap, patch_holes, heal_first }` chose steps by bools; here the
//! caller says the steps, so the order is data and each step is the entry of the same name
//! called with the same arguments: the result is bit for bit the entries run by hand in that
//! order. The list adds no work of its own: `report.work` is the sum of the entries'.
//!
//! - **Skip across steps.** The mode is the call's: every step takes it, so under
//!   [`OnItemFailure::Skip`] each step does what it can and its skipped items are in the
//!   report, tagged with the step ([`StepCause`]); the pin's "a heal that cannot run is
//!   skipped and the steps below go on" (`A/repair.rs:9-10`) is this, stated by the caller.
//!   Under `Stop` and `Collect` the first step that fails ends the call
//!   ([`RepairError::Step`]): no body, as the entry gives none.
//! - **Budget.** The settings' budget is the list's: each step gets what the steps before it
//!   left, so a limit bounds the call, and an `Exhausted` counts the whole list's work.
//! - **Nothing to repair.** A list in which no step changed anything and none left an item
//!   is [`RepairCause::NothingToRepair`], the app's refusal. An item left in `Skip` mode is
//!   something to repair that could not be done, so the body comes back with it reported.
//!
//! - **Order.** The pin's Repair Part runs heal, analytic rebuild, sew, then hole patches
//!   (`A/repair.rs:9-21`); a caller that wants that writes
//!   `[Heal, Rebuild, Sew { gap }, Patch]`.
//!   The rebuild goes before the sew because a sew writes its pcurves by projection, which
//!   has a closed form only on an analytic face: a free edge on a NURBS face the rebuild
//!   would prove analytic is sewn only after it.
//!
//! Extension: RP3's sliver collapse would be a [`Step`] variant and one arm of the loop, with
//! a cause variant in [`RepairCause`], as RP7's rebuild and RP6's hole patch are.

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, Changes, EntityChanges, Operand, Origin, Tracked};
use scx_num::units::Length;

use crate::centre::centre_wide_vertices;
use crate::cusps::heal_cusps;
use crate::error::{RepairCause, RepairError};
use crate::heal::{OnItemFailure, heal};
use crate::hold::hold_gaps;
use crate::loops::heal_loops;
use crate::patch::patch_holes;
use crate::rebuild::rebuild_analytic;
use crate::sew::sew;

/// One repair of the list: the entry of the same name.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Step {
    /// [`heal`]: short-edge clusters and empty pieces.
    Heal,
    /// [`sew`] within `gap`.
    Sew {
        /// The gap, as [`sew`] takes it.
        gap: Length,
    },
    /// [`rebuild_analytic`]: NURBS faces proved a plane, cylinder, cone, sphere or torus
    /// put on that surface. Its per-face verdicts are [`rebuild_analytic`]'s; the list keeps
    /// its `Done`, so a refuted or undecided face is neither a change nor an item here.
    Rebuild,
    /// [`patch_holes`]: each loop of open edges filled. Its per-hole fills and joins are
    /// [`patch_holes`]'s; the list keeps its `Done`.
    Patch,
    /// [`centre_wide_vertices`]: each vertex at or past the ratio limit moved to the middle
    /// of its edges' ends, where the accuracy that needs is under the limit (PT30).
    Centre,
    /// [`hold_gaps`] within `gap`: edges off their faces given the accuracy their certified
    /// gaps need.
    Hold {
        /// The largest gap to hold, as [`hold_gaps`] takes it.
        gap: Length,
    },
    /// [`heal_cusps`]: edges whose curves fail the radius test mended by exact edits
    /// (PF2083). The pin's Repair Part runs it after the heal and the gaps' hold, while the
    /// check still fails.
    Cusps,
    /// [`heal_loops`]: slits taken out of their faces (solidcore #34376). The pin's Repair Part
    /// runs it after the other heals, before the rebuild.
    Loops,
}

/// Why a step of a [`repair`] left an item: the step's place in the list, and the entry's
/// cause for it. The item's index is [`Skipped::item`], within the step.
#[derive(Debug, Clone, PartialEq)]
pub struct StepCause {
    /// The step's place in the list.
    pub step: usize,
    /// The entry's cause, as [`RepairCause::Heal`], [`RepairCause::Sew`],
    /// [`RepairCause::Rebuild`], [`RepairCause::Patch`], [`RepairCause::Centre`],
    /// [`RepairCause::Hold`], [`RepairCause::Cusps`] or [`RepairCause::Loops`].
    pub cause: RepairCause,
}

/// `body` repaired by `steps` in order (see the [module](self)).
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
///   [`RepairCause::NothingToRepair`] when no step changed or left anything;
/// - [`RepairError::Step`] for the first step that fails, with the entry's own error;
/// - [`RepairError::Cancelled`] when `cx.stop` is set.
pub fn repair(
    body: &Brep,
    steps: &[Step],
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<StepCause>, RepairError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mut current: Option<Brep> = None;
    let mut changes = Changes::default();
    let mut warnings = Vec::new();
    let mut skipped = Vec::new();
    let mut raised = Vec::new();
    let mut work = 0_u64;
    for (step, entry) in steps.iter().enumerate() {
        let input = current.as_ref().unwrap_or(body);
        let settings = cx
            .settings
            .with_budget(cx.settings.budget.saturating_sub(work));
        let mut inner = Cx::new(cx.doc, &settings, &mut *cx.scratch, cx.stop, cx.trace);
        let done = match *entry {
            Step::Heal => {
                heal(input, on_failure, &mut inner).map(|d| widen(d, step, RepairCause::Heal))
            }
            Step::Sew { gap } => {
                sew(input, gap, on_failure, &mut inner).map(|d| widen(d, step, RepairCause::Sew))
            }
            Step::Rebuild => rebuild_analytic(input, on_failure, &mut inner)
                .map(|r| widen(r.done, step, RepairCause::Rebuild)),
            Step::Patch => patch_holes(input, on_failure, &mut inner)
                .map(|p| widen(p.done, step, RepairCause::Patch)),
            Step::Centre => centre_wide_vertices(input, on_failure, &mut inner)
                .map(|d| widen(d, step, RepairCause::Centre)),
            Step::Hold { gap } => hold_gaps(input, gap, on_failure, &mut inner)
                .map(|d| widen(d, step, RepairCause::Hold)),
            Step::Cusps => heal_cusps(input, on_failure, &mut inner)
                .map(|d| widen(d, step, RepairCause::Cusps)),
            Step::Loops => heal_loops(input, on_failure, &mut inner)
                .map(|d| widen(d, step, RepairCause::Loops)),
        }
        .map_err(|e| failed(step, e, work))?;
        // A step names its operands from 1; each step's are numbered past the earlier steps'.
        let base = top_operand(&changes);
        let renumber = |o: Operand| {
            if o.raw() == 0 {
                o
            } else {
                Operand::from_raw(o.raw().saturating_add(base))
            }
        };
        changes = if step == 0 {
            done.changes
        } else {
            changes.then(done.changes, &done.body, renumber)
        };
        let report = done.report;
        warnings.extend(report.warnings);
        skipped.extend(report.skipped);
        raised.extend(report.raised);
        work = work.saturating_add(report.work);
        current = Some(done.body);
    }
    match current {
        Some(out) if !(changes.is_empty() && skipped.is_empty() && raised.is_empty()) => Ok(
            Done::new(out, changes, Report::new(warnings, skipped, raised, work)),
        ),
        _ => Err(RepairError::Cause(RepairCause::NothingToRepair)),
    }
}

/// The highest operand `changes` names, 0 for none.
fn top_operand(changes: &Changes) -> u32 {
    fn of<I: Tracked>(e: &EntityChanges<I>) -> u32 {
        let operand = |o: &Origin| match o {
            Origin::Operand(n, _) => n.raw(),
            _ => 0,
        };
        let made = e.created.iter().flat_map(|(_, os)| os.iter().map(operand));
        let taken = e.merged.iter().flat_map(|m| m.taken.iter().map(operand));
        let coincident = e.coincident.iter().map(|c| c.operand.raw());
        made.chain(taken).chain(coincident).max().unwrap_or(0)
    }
    of(&changes.faces)
        .max(of(&changes.edges))
        .max(of(&changes.vertices))
}

/// An entry's result with its items tagged by `step` and their cause as the repair's.
fn widen<C>(done: Done<C>, step: usize, cause: impl Fn(C) -> RepairCause) -> Done<StepCause> {
    let report = done.report;
    let skipped = report
        .skipped
        .into_iter()
        .map(|s| Skipped {
            item: s.item,
            round: s.round,
            cause: StepCause {
                step,
                cause: cause(s.cause),
            },
        })
        .collect();
    Done::new(
        done.body,
        done.changes,
        Report::new(report.warnings, skipped, report.raised, report.work),
    )
}

/// `error` of step `step`, after `work` units spent by the steps before it.
fn failed(step: usize, error: RepairError, work: u64) -> RepairError {
    match error {
        RepairError::Cancelled => RepairError::Cancelled,
        RepairError::Exhausted { item, work: w } => RepairError::Step {
            step,
            error: Box::new(RepairError::Exhausted {
                item,
                work: work.saturating_add(w),
            }),
        },
        error => RepairError::Step {
            step,
            error: Box::new(error),
        },
    }
}
