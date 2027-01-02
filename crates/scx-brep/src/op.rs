// Written for solidcorex. Apache-2.0.
//! The calling convention and result types of an operation (01 §5.2, §6.3; research 72 §1, S2).
//!
//! - [`Cx`] bundles what an operation reads besides its bodies: the document, the
//!   [`Settings`], the [`Scratch`] memo, the [`Stop`] and a [`Trace`]. Its fields are public, so
//!   a caller splits it and hands a geometry crate only the pieces it reads (the budget and the
//!   `Stop`, the `Resolution`, `&mut Scratch`).
//! - [`Done`] is a finished operation: the new body, what it changed and a [`Report`]. The next
//!   operation reads `&done.body`.
//! - A [`Report`] is canonical: [`Report::new`] orders its parts, so equal work gives equal
//!   reports whatever order the parts were found in.

use core::any::{Any, TypeId};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use scx_base::hash::{Rng, mix};
use scx_num::budget::{Budget, Exhausted, Stop};
pub use scx_num::cert::Proofs;
use scx_num::cert::{
    Basis, BoundSite, Cert, Debts, Decision, DecisionSite, Estimate, Licence, Mark, MarkSampled,
    NoteId, Owed, Recorded, Site, Stamp, Unproved,
};
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};

use crate::{
    Brep, Changes, Document, EdgeId, Entity, EntityChanges, FaceId, KeptIndex, LoopRecord, Operand,
    Origin, RegionId, Tracked, VertexId,
};

/// Whether an operation may merge two faces on one surface across an edge an operand already
/// had (row `PF1686`). Faces the operation itself brought onto one surface merge either way;
/// an operand's own edge between two of its faces (a split the user drew, an imported edge)
/// stays unless the caller asks for it to go. The pin's Boolean likewise tests only the edges
/// with a mate in the other operand (`boolean_post_process`, `check_all_edges` false).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum MergeFaces {
    /// An operand's own edges stay, and so do the faces beside them.
    #[default]
    KeepOperandEdges,
    /// Two faces on one surface merge across an operand's own edge too (cleaning up an import).
    AcrossOperandEdges,
}

/// What an operation reads besides its bodies. A plain bundle: split it by its fields.
#[allow(missing_debug_implementations)] // `dyn Trace` has no `Debug`.
pub struct Cx<'a> {
    /// The document the bodies live in.
    pub doc: &'a Document,
    /// The algorithm choices, seed and budget.
    pub settings: &'a Settings,
    /// The memo of work that outlives one call.
    pub scratch: &'a mut Scratch,
    /// Cancellation, polled where the budget is metered.
    pub stop: &'a Stop,
    /// Progress and diagnostics; it cannot affect a result.
    pub trace: &'a dyn Trace,
}

impl<'a> Cx<'a> {
    /// A context over the given pieces.
    #[must_use]
    pub fn new(
        doc: &'a Document,
        settings: &'a Settings,
        scratch: &'a mut Scratch,
        stop: &'a Stop,
        trace: &'a dyn Trace,
    ) -> Self {
        Self {
            doc,
            settings,
            scratch,
            stop,
            trace,
        }
    }

    /// Runs `f`, unless this is asked inside another such `f` on the same scratch: then `None`, and
    /// `f` is not run. For a route whose steps blend again, so that no input can take it into itself
    /// without end (row `PF10564`). The mark is off again however `f` ends.
    pub fn once<R>(&mut self, f: impl FnOnce(&mut Cx<'_>) -> R) -> Option<R> {
        struct Mark<'s>(&'s mut Scratch);
        impl Drop for Mark<'_> {
            fn drop(&mut self) {
                self.0.once = false;
            }
        }
        if self.scratch.once {
            return None;
        }
        self.scratch.once = true;
        let mark = Mark(&mut *self.scratch);
        Some(f(&mut Cx::new(
            self.doc,
            self.settings,
            &mut *mark.0,
            self.stop,
            self.trace,
        )))
    }

    /// Runs `f`, unless `most` such `f` run already, one in another, on the same scratch: then `None`,
    /// and `f` is not run. For a step that asks its own operation again on a changed body, where
    /// nothing proves that this comes to an end: the stack is not run out of. The count is down again
    /// however `f` ends.
    pub fn nested<R>(&mut self, most: u8, f: impl FnOnce(&mut Cx<'_>) -> R) -> Option<R> {
        struct Level<'s>(&'s mut Scratch);
        impl Drop for Level<'_> {
            fn drop(&mut self) {
                self.0.nested = self.0.nested.saturating_sub(1);
            }
        }
        if self.scratch.nested >= most {
            return None;
        }
        self.scratch.nested = self.scratch.nested.checked_add(1)?;
        let level = Level(&mut *self.scratch);
        Some(f(&mut Cx::new(
            self.doc,
            self.settings,
            &mut *level.0,
            self.stop,
            self.trace,
        )))
    }

    /// Runs `f` on this context with a budget of what `budget` has left, then charges `budget`
    /// the work the constructors inside charged: for a caller that meters its own budget across
    /// several calls. The scratch holds that work already, which `budget` keeps apart
    /// ([`Budget::uncounted`]). Where who pays for `budget` has less than its limit
    /// ([`Budget::within`]), the steps' budgets ([`Cx::budget`]) end there too.
    pub fn metered<R>(&mut self, budget: &mut Budget, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
        let settings = self.settings.with_rest_of(budget);
        let before = self.scratch.charged();
        let made = f(&mut Cx::new(
            self.doc,
            &settings,
            &mut *self.scratch,
            self.stop,
            self.trace,
        ));
        budget.record_counted(self.scratch.charged().saturating_sub(before));
        made
    }

    /// Runs `f`, which counts on one budget all that the steps inside it do and gives that work beside
    /// its answer. It stands in the scratch ([`Scratch::charged`]) for what those steps noted there
    /// themselves, so none of it is counted twice.
    pub fn counted<R>(&mut self, f: impl FnOnce(&mut Self) -> (R, u64)) -> R {
        let before = self.scratch.charged;
        let (made, work) = f(self);
        self.scratch.charged = before.saturating_add(work);
        made
    }

    /// Runs `f`, an operation on a budget of its own; where it fails, what it spent is noted
    /// in the scratch ([`Scratch::unreported`]), as no report carries it.
    ///
    /// # Errors
    ///
    /// `f`'s.
    pub fn own_budget<T, E>(
        &mut self,
        f: impl FnOnce(&mut Budget, &mut Cx<'_>) -> Result<T, E>,
    ) -> Result<T, E> {
        let mut budget = self.budget();
        let made = f(&mut budget, self);
        if made.is_err() {
            self.scratch.note_unreported(budget.used());
        }
        made
    }

    /// A fresh budget of the settings' limit, for one operation or one step of it, counted in
    /// the scratch where the step runs out of it ([`Scratch::overruns`]), on whichever way out.
    #[must_use]
    pub fn budget(&self) -> StepBudget {
        StepBudget {
            budget: self.settings.budget(),
            overruns: Arc::clone(&self.scratch.overruns),
        }
    }

    /// What is left of the settings' limit once the work noted in the scratch since it stood at
    /// `charged` ([`Scratch::charged`]) and `unreported` ([`Scratch::unreported`]) is paid: for a step
    /// asked after another was refused, both on one grant. What no report carries is noted as charged
    /// from here on.
    ///
    /// # Errors
    ///
    /// [`Exhausted`] where that work is more than the limit.
    pub fn left_since(&mut self, charged: u64, unreported: u64) -> Result<StepBudget, Exhausted> {
        let lost = self.scratch.take_unreported(unreported);
        self.scratch.note_charged(lost);
        let mut left = self.budget();
        left.charge(self.scratch.charged().saturating_sub(charged))?;
        Ok(left)
    }

    /// Whether this operation proves the refinement-only bounds it records
    /// ([`Proofs::Prove`], the default) rather than deferring them (research 99).
    #[must_use]
    pub const fn proves(&self) -> bool {
        self.settings.proofs.proves()
    }

    /// Whether this operation skips refinement-only proofs ([`Proofs::defers`]: under
    /// [`Proofs::Defer`] and [`Proofs::Sample`]); the test a deferring site asks.
    #[must_use]
    pub const fn defers(&self) -> bool {
        self.settings.proofs.defers()
    }

    /// Whether this operation may promote general geometry to an analytic form mid-operation
    /// ([`Settings::promotes`], row `PF6194`): the test a promotion site asks first.
    #[must_use]
    pub const fn promotes(&self) -> bool {
        self.settings.promotes()
    }

    /// Whether this operation takes the pin's sampled decisions at named sites
    /// ([`Proofs::samples`]: under [`Proofs::Sample`] only).
    #[must_use]
    pub const fn samples(&self) -> bool {
        self.settings.proofs.samples()
    }

    /// The basis of a bound whose refinement-only proof `owed` this operation skipped under
    /// [`Proofs::Defer`]: [`Basis::Deferred`], noted in the scratch so that a memo entry
    /// filled meanwhile is kept as deferred ([`Scratch::note_deferred`]). Call it only on the
    /// path [`Cx::proves`] sends to the skip; the `Owed::X` at the call is the ledger's
    /// deferred site (`cargo xtask sampled-ledger`).
    pub fn defer(&mut self, owed: Owed) -> Basis {
        self.scratch.note_deferred();
        Basis::Deferred { owed }
    }

    /// [`Cx::defer`] for a skipped proof whose bound no record of the result carries (a fit's
    /// distance from what it stands for, inside a surface): the deferral is also noted for
    /// the operation to record on its result when it finishes ([`settle`]), at `at` as
    /// [`Brep::owe`](crate::Brep) places a note (a face's first edge that owes no proof), so
    /// [`deferred`] lists it. Call it only on the path [`Cx::proves`] sends to the skip.
    pub fn defer_at(&mut self, owed: Owed, at: Option<Entity>) -> Basis {
        let basis = self.defer(owed);
        self.scratch.owed.push(Owing { owed, at, basis });
        basis
    }

    /// Decision site `site` (research 105 §3.2.1): under [`Proofs::Sample`] the sampled arm
    /// `sample` (the pin's route) with a licence, otherwise `prove`, each lent this context.
    /// Note on run (R1): before the sampled arm starts, a [`Basis::Decided`] note of the site
    /// is written at body level and the memo's decision count moves, so every result of the
    /// operation is marked whatever the arm's value, side effects or refusal then do; the
    /// exits ([`Cx::settle`], [`Cx::settle_pending`]) only move the note to its entity. Under
    /// [`Proofs::Prove`] nothing is written. A refusal of either arm comes back as it is.
    ///
    /// # Errors
    ///
    /// The arm's that ran.
    pub fn fork_decision<I, T, E>(
        &mut self,
        site: DecisionSite,
        input: I,
        prove: impl FnOnce(&mut Self, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut Self, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Decision<T>, E> {
        self.fork_decision_when(site, input, |_, _| Ok(true), prove, sample)
    }

    /// [`Cx::fork_decision`] where the sampled arm runs only where `when` allows it, asked
    /// before either arm and only where the mode takes the site: a route chosen up front.
    ///
    /// # Errors
    ///
    /// `when`'s, or the arm's that ran.
    pub fn fork_decision_when<I, T, E>(
        &mut self,
        site: DecisionSite,
        input: I,
        when: impl FnOnce(&mut Self, &I) -> Result<bool, E>,
        prove: impl FnOnce(&mut Self, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut Self, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Decision<T>, E> {
        let proofs = self.settings.proofs;
        let note = |cx: &mut Self, s| cx.scratch.note_on_run(s);
        proofs.fork_decision_noting(site, self, input, when, note, prove, sample)
    }

    /// Bound site `site`: under [`Proofs::Defer`] and [`Proofs::Sample`] the sampled arm (the
    /// pin's estimate), otherwise `prove`; as [`Cx::fork_decision`], the note a
    /// [`Basis::Deferred`] one ([`Cx::settle_bound`] moves it to its entity).
    ///
    /// # Errors
    ///
    /// The arm's that ran.
    pub fn fork_bound<I, T, E>(
        &mut self,
        site: BoundSite,
        input: I,
        prove: impl FnOnce(&mut Self, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut Self, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Estimate<T>, E> {
        self.fork_bound_when(site, input, |_, _| Ok(true), prove, sample)
    }

    /// [`Cx::fork_bound`] gated by `when`, as [`Cx::fork_decision_when`].
    ///
    /// # Errors
    ///
    /// `when`'s, or the arm's that ran.
    pub fn fork_bound_when<I, T, E>(
        &mut self,
        site: BoundSite,
        input: I,
        when: impl FnOnce(&mut Self, &I) -> Result<bool, E>,
        prove: impl FnOnce(&mut Self, I) -> Result<T, E>,
        sample: impl for<'f> FnOnce(&mut Self, &Licence<'f>, I) -> Result<Unproved<T>, E>,
    ) -> Result<Estimate<T>, E> {
        let proofs = self.settings.proofs;
        let note = |cx: &mut Self, s| cx.scratch.note_on_run(s);
        proofs.fork_bound_noting(site, self, input, when, note, prove, sample)
    }

    /// The decision's value, its mark (if a sampled arm ran) placed on `at`, the entity of the
    /// result it decided (`None`: the whole body's). A Cx fork's note moves there; a Cx-less
    /// fork's ([`Decision`] from a layer with no context) is written now. Under Prove, with
    /// no mark, nothing is written.
    pub fn settle<T>(&mut self, d: Decision<T>, at: Option<Entity>) -> T {
        d.settle_with(|m| self.scratch.place_mark(m, at))
    }

    /// The mark of a decision a Cx-less layer settled itself ([`Decision::settle_with`]),
    /// kept until its operation records the result: placed on `at` as [`Cx::settle`] places
    /// it (at body level for `None`). A mark is made only by a fork whose sampled arm ran.
    pub fn settle_mark(&mut self, m: Mark, at: Option<Entity>) {
        self.scratch.place_mark(m, at);
    }

    /// Notes that the operation reads `body` in a way that may go through the net of a
    /// procedural face on the estimate it states (row PF7071: a point's class, whose rays meet
    /// every face): where the mode takes such an estimate
    /// ([`scx_surface::Procedural::stated_estimate`]), this operation's own result owes the net's
    /// proof, on an entity that owes none or in a warning, whether or not anything of `body` is
    /// left in it. Noted once however often it is asked; nothing under [`Proofs::Prove`].
    ///
    /// As every deferral, it goes no further than that result: an operation that ran this one
    /// inside it takes over its Sampled and Decided notes ([`settle`]), not its deferrals, and
    /// owes this proof only by what it keeps of the result or notes itself.
    pub fn rest_on_nets(&mut self, body: &Brep) {
        let proofs = self.settings.proofs;
        let owed = body.faces().find_map(|f| match f.surface() {
            scx_surface::Surface::Procedural(p) => p.stated_estimate(proofs)?.deferred(),
            _ => None,
        });
        if let Some(owed) = owed
            && !(self.scratch.owed.iter()).any(|n| n.owed == owed && n.at.is_none())
        {
            self.scratch.rest_on(owed);
        }
        self.rest_on_each(body, scx_surface::Surface::rests_on);
    }

    /// Notes that the operation may offset the faces of `body`: where one's offset rests on a pole read by
    /// estimate ([`scx_surface::Surface::offset_rests_on`], row PF7215), the result owes its proof in
    /// every mode, whatever the offsets decided and whether or not one is left in it.
    pub fn rest_on_poles(&mut self, body: &Brep) {
        self.rest_on_each(body, scx_surface::Surface::offset_rests_on);
    }

    /// Notes once what `of` says a face of `body` rests on.
    fn rest_on_each(&mut self, body: &Brep, of: impl Fn(&scx_surface::Surface) -> Option<Owed>) {
        if let Some(owed) = body.faces().find_map(|f| of(f.surface()))
            && !(self.scratch.owed.iter()).any(|n| n.owed == owed && n.at.is_none())
        {
            self.scratch.rest_on(owed);
        }
    }

    /// The decision's value where its entity is made only after the value is used (an edge
    /// built from a sampled branch): the mark stays (or is written) at body level, and
    /// [`Cx::place`] moves it onto each entity made. A pending never placed stays on the body
    /// (over-marking is safe: it means "re-run this feature").
    pub fn settle_pending<T>(&mut self, d: Decision<T>) -> (T, Pending) {
        let mut pending = Pending { mark: None };
        let value = d.settle_with(|m| {
            pending.mark = Some(match m.note() {
                Some(id) => (m.site(), id),
                None => (m.site(), self.scratch.note_on_run(m.site())),
            });
        });
        (value, pending)
    }

    /// [`Scratch::rest_on`] where the entities resting on the evidence are made only later: a
    /// decision site's note, at body level until [`Cx::place`] moves it onto them; the memo's
    /// decision count moves now, so a fill spanning the reading is kept decided. Any other
    /// kind's note stays the body's.
    pub fn rest_pending(&mut self, owed: Owed) -> Pending {
        let mark = owed
            .site()
            .map(|site| (site, self.scratch.note_on_run(site)));
        if mark.is_none() {
            self.scratch.owe(owed, None);
        }
        Pending { mark }
    }

    /// Places a pending decision's mark ([`Cx::settle_pending`]) on `entity`: the body-level
    /// note moves there the first time, and each later entity gets a note of its own.
    pub fn place(&mut self, pending: &Pending, entity: Entity) {
        if let Some((site, id)) = pending.mark {
            self.scratch.place_note(site, Some(id), Some(entity));
        }
    }

    /// A Cx-less layer's refusal reaching this context: a sampled arm's
    /// ([`MarkSampled::unmark`]) leaves its site's note at body level, and the inner refusal
    /// goes on; any other is returned as it is.
    pub fn settle_err<E: MarkSampled>(&mut self, e: E) -> E {
        match e.unmark() {
            Ok((site, inner)) => {
                self.scratch.note_on_run(site);
                inner
            }
            Err(e) => e,
        }
    }

    /// A bound's value and stamp where no record of the result carries its estimate (what
    /// [`Cx::defer_at`] did): the mark, if the sampled arm ran, placed on `at`.
    pub fn settle_bound<T>(&mut self, e: Estimate<T>, at: Option<Entity>) -> (T, Stamp) {
        e.settle_with(|m| self.scratch.place_mark(m, at))
    }
}

/// A decision settled before its entity was made ([`Cx::settle_pending`]): the note to place
/// on it ([`Cx::place`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[must_use = "place it on the entities the decision made (Cx::place)"]
pub struct Pending {
    mark: Option<(Site, NoteId)>,
}

impl Pending {
    /// Whether a sampled arm made the decision.
    #[must_use]
    pub const fn is_sampled(&self) -> bool {
        self.mark.is_some()
    }
}

/// The owned pieces of a [`Cx`] for a caller with no settings, memo or cancellation of its own:
/// the default settings, an empty scratch, a clear stop and no trace. [`PlainCx::cx`] lends the
/// context over a document.
#[derive(Debug, Default)]
pub struct PlainCx {
    settings: Settings,
    scratch: Scratch,
    stop: Stop,
}

impl PlainCx {
    /// Fresh pieces.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Fresh pieces whose settings carry a budget of `limit` units.
    #[must_use]
    pub fn with_budget(limit: u64) -> Self {
        Self {
            settings: Settings::new().with_budget(limit),
            ..Self::default()
        }
    }

    /// The work the constructors run through this context charged ([`Scratch::charged`]).
    #[must_use]
    pub const fn charged(&self) -> u64 {
        self.scratch.charged()
    }

    /// The context over `doc`.
    pub fn cx<'a>(&'a mut self, doc: &'a Document) -> Cx<'a> {
        Cx::new(doc, &self.settings, &mut self.scratch, &self.stop, &NoTrace)
    }

    /// The context over `doc` that polls the caller's `stop` in place of its own.
    pub fn cx_stopping<'a>(&'a mut self, doc: &'a Document, stop: &'a Stop) -> Cx<'a> {
        Cx::new(doc, &self.settings, &mut self.scratch, stop, &NoTrace)
    }

    /// Runs `f` on a context over `doc` that polls the caller's `stop`, with a budget of what
    /// `budget` has left, then charges `budget` the work done: for a caller that holds a
    /// document, a budget and a stop and no context. Where `f` fails having run out of a step's
    /// budget ([`Scratch::overruns`]), `budget` is left past its limit: its scratch, and the
    /// count in it, end here. Where the work noted does not take it there, it is left one unit
    /// past, which marks it as spent and is a lower bound of the work done, not work to report.
    ///
    /// # Errors
    ///
    /// `f`'s.
    pub fn metered<T, E>(
        budget: &mut Budget,
        doc: &Document,
        stop: &Stop,
        f: impl FnOnce(&mut Cx<'_>) -> Result<T, E>,
    ) -> Result<T, E> {
        let mut own = Self {
            settings: Settings::new().with_rest_of(budget),
            ..Self::default()
        };
        let made = f(&mut Cx::new(
            doc,
            &own.settings,
            &mut own.scratch,
            stop,
            &NoTrace,
        ));
        budget.record(own.scratch.charged());
        if made.is_err() && own.scratch.overruns() > 0 && budget.charge(0).is_ok() {
            // The step went past the end of the budget, its limit or what who pays had left. So it is
            // charged what it still has, found bit by bit as no count says it, and one unit more.
            let now = *budget;
            let has = |work| { now }.charge(work).is_ok();
            let left = (0..u64::BITS).rev().fold(0, |left, bit| {
                let more = left | (1_u64 << bit);
                if has(more) { more } else { left }
            });
            budget.record(left.saturating_add(1));
        }
        made
    }
}

/// A step's budget ([`Cx::budget`]), used as the [`Budget`] it holds. Dropped with more
/// work on it than its limit, or than who pays for it has left, it is counted in the scratch it came
/// from.
#[derive(Debug)]
pub struct StepBudget {
    budget: Budget,
    overruns: Arc<AtomicU64>,
}

impl core::ops::Deref for StepBudget {
    type Target = Budget;

    fn deref(&self) -> &Budget {
        &self.budget
    }
}

impl core::ops::DerefMut for StepBudget {
    fn deref_mut(&mut self) -> &mut Budget {
        &mut self.budget
    }
}

impl Drop for StepBudget {
    fn drop(&mut self) {
        if self.budget.charge(0).is_err() {
            self.overruns.fetch_add(1, Ordering::Relaxed);
        }
    }
}

/// The choices that may change an answer. Each is part of every memo key its answer feeds,
/// but [`Settings::proofs`], which marks the memo entries its fills defer instead (a Prove
/// caller never reads one, [`Scratch::memo_under`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct Settings {
    /// The random seed. Each draw is `Rng::new(mix(&[seed, op, entity]))` ([`Settings::rng`]).
    pub seed: u64,
    /// The work budget of one operation, in deterministic units.
    pub budget: u64,
    /// Whether refinement-only proofs run or are deferred (research 99, fast mode).
    pub proofs: Proofs,
    /// Whether operations skip **geometry promotion** (row `PF6194`): the mid-operation test
    /// that general geometry (a NURBS or fitted face, curve or net) is really analytic (a
    /// plane, a line, an extrusion) and the switch to the analytic route that follows. Off
    /// (`false`, the default) keeps every such test. On, each site gated so far answers "not
    /// analytic": the general route runs, or the operation refuses with its own typed error
    /// where it has none. The audit of the sites is not complete (research 112 lists those
    /// gated and those still to review), so with it on some operations may still promote.
    /// Tests on the stored kind (`Surface::Plane`), planes an operation builds from its own
    /// data, and import or display recognition are not promotion and run either way. The case
    /// lab requests it on its NURBS twins, so they run the NURBS routes where a site is gated.
    pub disable_geometry_promotion: bool,
    /// Who pays for [`Settings::budget`], where that has less than the limit
    /// ([`Settings::with_rest_of`]); without an end else.
    payer: Budget,
}

impl Settings {
    /// The default seed and an unlimited budget.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            seed: Rng::DEFAULT_SEED,
            budget: u64::MAX,
            proofs: Proofs::Prove,
            disable_geometry_promotion: false,
            payer: Budget::unlimited(),
        }
    }

    /// These settings with `seed`.
    #[must_use]
    pub const fn with_seed(mut self, seed: u64) -> Self {
        self.seed = seed;
        self
    }

    /// These settings with a budget of `limit` units.
    #[must_use]
    pub const fn with_budget(mut self, limit: u64) -> Self {
        self.budget = limit;
        self.payer = Budget::unlimited();
        self
    }

    /// These settings with a budget of what is left of `budget`, which ends where who pays for that
    /// has no more ([`Budget::part`]). The limit is the same whatever they have, so a step that takes
    /// its shares from it goes the same way.
    const fn with_rest_of(self, budget: &Budget) -> Self {
        let mut own = self.with_budget(budget.remaining());
        own.payer = budget.part(own.budget);
        own
    }

    /// These settings with `proofs`.
    #[must_use]
    pub const fn with_proofs(mut self, proofs: Proofs) -> Self {
        self.proofs = proofs;
        self
    }

    /// These settings with geometry promotion disabled (`true`) or kept (`false`)
    /// ([`Settings::disable_geometry_promotion`]).
    #[must_use]
    pub const fn with_geometry_promotion_disabled(mut self, disabled: bool) -> Self {
        self.disable_geometry_promotion = disabled;
        self
    }

    /// Whether a promotion site may test general geometry for an analytic form
    /// ([`Settings::disable_geometry_promotion`] off).
    #[must_use]
    pub const fn promotes(&self) -> bool {
        !self.disable_geometry_promotion
    }

    /// A fresh budget of the limit, which ends where who pays for it has no more ([`Cx::metered`]).
    #[must_use]
    pub const fn budget(&self) -> Budget {
        self.payer.part(self.budget)
    }

    /// The generator for operation `op` on entity word `entity`: fixed by the seed and the two
    /// words, never by the order of other draws.
    #[must_use]
    pub fn rng(&self, op: u64, entity: u64) -> Rng {
        Rng::new(mix(&[self.seed, op, entity]))
    }
}

impl Default for Settings {
    fn default() -> Self {
        Self::new()
    }
}

/// A memo of work that outlives one call (research 84 §3.1, RB2, RB3). Entries are keyed by
/// their type and a caller's key word, held in key order.
///
/// **A hit is the recompute.** The only way in is [`Miss::keep`], which stores the full input
/// beside the answer and the work its fill charged; the only way out is [`Scratch::memo`],
/// which hands back the answer only when the stored input equals the new one, so the 64-bit key
/// merely finds a candidate and a collision is a miss. A [`Hit`] yields its answer only through
/// [`Hit::charge`], which charges the recorded work first (01 §6.3; 04, 11-27), so a budget
/// stops at the same place warm or cold. Only a finished answer is kept.
///
/// The lookup and the keep are two calls, not one taking a closure, because a fill may itself
/// read the scratch (a face's tight box asks for its edges' boxes).
///
/// **Eviction is blind to results** (RB3). A caller that keeps a scratch across rebuilds ends
/// each rebuild with [`Scratch::end_pass`], which drops the entries no lookup has hit or kept
/// for [`Limits::idle_passes`] passes, then, while the kept bytes pass [`Limits::byte_cap`],
/// the least recently used, ties in key order. It reads only use passes, sizes and keys, never
/// answers, and since a hit equals the recompute, no limit changes an answer or a work count:
/// only speed. Nothing is evicted inside a pass, so a lookup costs one map search and one store.
pub struct Scratch {
    memo: BTreeMap<(TypeId, u64), Slot>,
    limits: Limits,
    /// Passes ended so far.
    pass: u64,
    /// The kept entries' [`Slot::bytes`], summed.
    bytes: usize,
    /// Work the budgeted makers charged, summed ([`Scratch::charged`]).
    charged: u64,
    /// Work spent that no report carries, summed ([`Scratch::unreported`]).
    unreported: u64,
    /// The step budgets that ran out ([`Scratch::overruns`]).
    overruns: Arc<AtomicU64>,
    /// The proofs owed for retries taken and not yet settled on a result ([`Scratch::owe`]).
    owed: Vec<Owing>,
    /// Refinement-only proofs deferred so far ([`Scratch::note_deferred`]): a fill during
    /// which this moved is kept as deferred.
    deferrals: u64,
    /// The kinds of the sampled decisions noted so far ([`Scratch::note_on_run`]), in order:
    /// a fill during which this grew is kept as decided.
    decided: Vec<Owed>,
    /// Every Sampled and Decided note settled on a result so far ([`record_owed`]), in order:
    /// an operation's settle adds those its nested operations settled since its mark to its
    /// own result ([`Brep::noted`]), whatever became of their results (row PF3476).
    settled: Vec<Basis>,
    /// The warnings a step deep inside an operation noted for its result
    /// ([`Scratch::note_warning`]), not yet taken into a report.
    warned: Vec<Warning>,
    /// Whether a route that may not start inside itself is running ([`Cx::once`]).
    once: bool,
    /// How many steps that ask their own operation again are running, one in another ([`Cx::nested`]).
    nested: u8,
}

impl Default for Scratch {
    fn default() -> Self {
        Self::new()
    }
}

impl core::fmt::Debug for Scratch {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Scratch")
            .field("entries", &self.memo.len())
            .field("bytes", &self.bytes)
            .field("pass", &self.pass)
            .field("limits", &self.limits)
            .field("charged", &self.charged)
            .field("unreported", &self.unreported)
            .field("overruns", &self.overruns)
            .field("owed", &self.owed.len())
            .field("deferrals", &self.deferrals)
            .field("decided", &self.decided.len())
            .field("settled", &self.settled.len())
            .field("warned", &self.warned.len())
            .field("once", &self.once)
            .field("nested", &self.nested)
            .finish()
    }
}

/// How much a [`Scratch`] keeps between passes ([`Scratch::end_pass`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// An entry no lookup has hit or kept in this many passes is dropped. 0 drops every entry
    /// at each pass's end.
    pub idle_passes: u64,
    /// After the idle entries go, the least recently used are dropped until the kept bytes
    /// ([`Scratch::bytes`]) are at most this.
    pub byte_cap: usize,
}

impl Limits {
    /// Eight idle passes and 256 MiB: an edit session's recent rebuilds, well inside a
    /// desktop's memory.
    pub const DEFAULT: Self = Self {
        idle_passes: 8,
        byte_cap: 256 << 20,
    };
}

impl Default for Limits {
    fn default() -> Self {
        Self::DEFAULT
    }
}

/// What [`Scratch::end_pass`] dropped.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Trimmed {
    /// Entries dropped.
    pub entries: usize,
    /// Their bytes.
    pub bytes: usize,
}

/// The [`Scratch::memo`] key word of an input written as bytes (a record's bits, as the
/// mass memo and the check's surface health memo write them): the length, then the bytes
/// folded eight at a time, the last word padded with zeros. The word only finds a candidate;
/// the hit test compares the bytes in full.
#[must_use]
pub fn bits_key(bits: &[u8]) -> u64 {
    let mut words = Vec::with_capacity(bits.len().div_ceil(8) + 1);
    words.push(bits.len() as u64);
    for c in bits.chunks(8) {
        let mut w = [0u8; 8];
        for (d, s) in w.iter_mut().zip(c) {
            *d = *s;
        }
        words.push(u64::from_le_bytes(w));
    }
    mix(&words)
}

/// The heap bytes a memo input or answer owns beyond its own size, for the byte cap
/// ([`Limits::byte_cap`]). A payload shared behind an `Arc` with the body it was read from is
/// the body's and counts as its pointer only.
pub trait Weigh {
    /// Bytes owned on the heap.
    fn heap_bytes(&self) -> usize;
}

macro_rules! weigh_flat {
    ($($t:ty),*) => {$(
        impl Weigh for $t {
            fn heap_bytes(&self) -> usize {
                0
            }
        }
    )*};
}
weigh_flat!(
    u8,
    u16,
    u32,
    u64,
    usize,
    i32,
    i64,
    f64,
    bool,
    scx_num::extent3d::Extent3d
);

impl<T: Weigh> Weigh for Vec<T> {
    fn heap_bytes(&self) -> usize {
        self.len() * size_of::<T>() + self.iter().map(Weigh::heap_bytes).sum::<usize>()
    }
}

impl<A: Weigh, B: Weigh> Weigh for (A, B) {
    fn heap_bytes(&self) -> usize {
        self.0.heap_bytes() + self.1.heap_bytes()
    }
}

/// A kept entry with its eviction facts.
struct Slot {
    /// The `Entry<K, V>`.
    entry: Box<dyn Any + Send + Sync>,
    /// The pass it was last hit or kept in.
    last: u64,
    /// The entry's size plus its input's and answer's heap bytes.
    bytes: usize,
    /// The entry's type name: the tie-break after the key word, stable across builds (a
    /// `TypeId`'s order is not).
    name: &'static str,
    /// What its fill skipped or sampled: only a lookup whose mode takes that reads it
    /// ([`Scratch::memo_under`]).
    tag: MemoTag,
}

/// The strongest mark a memo entry was filled under (research 105 §5.0): a marked entry is
/// reused with its mark carried, never handed out as unmarked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum MemoTag {
    /// Nothing skipped or sampled: every mode reads it.
    Plain,
    /// A refinement-only proof was deferred: read under Defer and Sample.
    Deferred,
    /// A sampled decision of the kind was taken (the least, if several): read under Sample.
    Decided(Owed),
}

/// One kept answer: the full input it was computed from, the answer and the work it charged.
struct Entry<K, V> {
    input: K,
    value: V,
    work: u64,
}

/// What [`Scratch::memo`] found.
#[derive(Debug)]
#[must_use]
pub enum Memo<K, V> {
    /// An entry with an equal input: the recompute's answer and work.
    Hit(Hit<V>),
    /// None: compute, then [`Miss::keep`] the answer.
    Miss(Miss<K, V>),
}

/// A kept answer, given up only by charging its recorded work ([`Hit::charge`]).
#[derive(Debug)]
#[must_use]
pub struct Hit<V> {
    value: V,
    work: u64,
}

impl<V> Hit<V> {
    /// The work the entry's fill charged.
    #[must_use]
    pub const fn work(&self) -> u64 {
        self.work
    }

    /// Charges the recorded work with `charge` (the caller's budget, with its stop check and
    /// any allowance) and then gives the answer.
    ///
    /// # Errors
    ///
    /// Whatever `charge` returns: the budget or the stop, as the recompute would have met them.
    pub fn charge<E>(self, charge: impl FnOnce(u64) -> Result<(), E>) -> Result<V, E> {
        charge(self.work)?;
        Ok(self.value)
    }
}

/// A lookup that found no equal input: it holds the key and the input until the answer is
/// kept.
#[derive(Debug)]
#[must_use]
pub struct Miss<K, V> {
    key: u64,
    input: K,
    /// The scratch's deferral count at the lookup ([`Scratch::note_deferred`]).
    deferrals: u64,
    /// The scratch's count of sampled decisions at the lookup ([`Scratch::note_on_run`]).
    decided: usize,
    value: core::marker::PhantomData<fn() -> V>,
}

impl<K, V> Miss<K, V>
where
    K: PartialEq + Weigh + Any + Send + Sync,
    V: Clone + Weigh + Any + Send + Sync,
{
    /// The input looked up.
    #[must_use]
    pub const fn input(&self) -> &K {
        &self.input
    }

    /// Keeps `value`, computed from the input with `work` units charged, replacing any entry
    /// of the same type under the same key (a collision). The entry is decided where a sampled
    /// decision was noted in `scratch` since the lookup ([`Scratch::note_on_run`]), so only a
    /// [`Proofs::Sample`] lookup reads it; else deferred where a proof was deferred
    /// ([`Scratch::note_deferred`]), so only a lookup that defers reads it.
    pub fn keep(self, scratch: &mut Scratch, value: V, work: u64) {
        let bytes = size_of::<Entry<K, V>>() + self.input.heap_bytes() + value.heap_bytes();
        let slot = Slot {
            entry: Box::new(Entry {
                input: self.input,
                value,
                work,
            }),
            last: scratch.pass,
            bytes,
            name: core::any::type_name::<Entry<K, V>>(),
            tag: match scratch
                .decided
                .get(self.decided..)
                .and_then(|d| d.iter().min())
            {
                Some(&owed) => MemoTag::Decided(owed),
                None if scratch.deferrals != self.deferrals => MemoTag::Deferred,
                None => MemoTag::Plain,
            },
        };
        scratch.bytes += bytes;
        if let Some(old) = scratch
            .memo
            .insert((TypeId::of::<Entry<K, V>>(), self.key), slot)
        {
            scratch.bytes -= old.bytes;
        }
    }
}

impl Scratch {
    /// Adds `work` units to the sum of what budgeted constructors charged in this scratch.
    pub fn note_charged(&mut self, work: u64) {
        self.charged = self.charged.saturating_add(work);
    }

    /// The units the budgeted constructors run in this scratch charged: the work a caller that
    /// meters its own budget adds to it after the call.
    #[must_use]
    pub const fn charged(&self) -> u64 {
        self.charged
    }

    /// Adds `work` units no report carries: a failed operation's, or a read's whose answer has
    /// no report.
    pub fn note_unreported(&mut self, work: u64) {
        self.unreported = self.unreported.saturating_add(work);
    }

    /// The units spent in this scratch that no report carries, by the operations that note
    /// them (the Boolean, the split, the trim, the imprint, the stop at a body, the stitch and
    /// the ruled strip): a caller that keeps one budget over several of them adds what this grew by to
    /// the works reported.
    #[must_use]
    pub const fn unreported(&self) -> u64 {
        self.unreported
    }

    /// How many step budgets ([`Cx::budget`]) ran out so far: read before and after a step,
    /// it tells the operation's budget running out from a limit of the step's own, which
    /// answers by the same kind of error.
    #[must_use]
    pub fn overruns(&self) -> u64 {
        self.overruns.load(Ordering::Relaxed)
    }

    /// Adds `count` step budgets that ran out in another scratch: a caller that ran a part of its
    /// work on a scratch of the part's own carries its [`overruns`](Self::overruns) here, as it
    /// does the work by [`note_charged`](Self::note_charged).
    pub fn note_overruns(&mut self, count: u64) {
        self.overruns.fetch_add(count, Ordering::Relaxed);
    }

    /// Takes back what [`unreported`](Self::unreported) grew by since it read `since`: a caller
    /// that puts that work in its own report, so that it is counted once.
    pub const fn take_unreported(&mut self, since: u64) -> u64 {
        let lost = self.unreported.saturating_sub(since);
        self.unreported -= lost;
        lost
    }

    /// An empty memo under [`Limits::DEFAULT`].
    #[must_use]
    pub fn new() -> Self {
        Self::with_limits(Limits::DEFAULT)
    }

    /// An empty memo under `limits`.
    #[must_use]
    pub fn with_limits(limits: Limits) -> Self {
        Self {
            memo: BTreeMap::new(),
            limits,
            pass: 0,
            bytes: 0,
            charged: 0,
            unreported: 0,
            overruns: Arc::default(),
            owed: Vec::new(),
            deferrals: 0,
            decided: Vec::new(),
            settled: Vec::new(),
            warned: Vec::new(),
            once: false,
            nested: 0,
        }
    }

    /// Notes that the operation running owes `owed` for a retry it just took: the pin's own
    /// ([`Owed::PinRetry`]) or one of scx's that cannot be removed yet ([`Owed::ScxRetry`]).
    /// Called on the retry's path, so the `Owed::X` expression at the call is the ledger's
    /// site (`cargo xtask sampled-ledger`). `at` is the entity of the result the retry made or
    /// decided, or `None` where it is no one entity. The operation records the notes on its
    /// result when it finishes ([`settle`]).
    pub fn owe(&mut self, owed: Owed, at: Option<Entity>) {
        self.owed.push(Owing {
            owed,
            at,
            basis: Basis::Sampled { owed },
        });
    }

    /// Notes that something the operation running decided rests on evidence that owes `owed`
    /// already (a sampled trace read by a later step, row `PF6410`): on the body, with the
    /// basis that evidence has, [`Basis::Decided`] for a decision site's and
    /// [`Basis::Sampled`] for any other. Not for a retry ([`Scratch::owe`]).
    pub fn rest_on(&mut self, owed: Owed) {
        match owed.site() {
            Some(site) => {
                self.note_on_run(site);
            }
            None => self.owe(owed, None),
        }
    }

    /// [`Scratch::rest_on`] for evidence about `at`, an entity of the result, whose record takes
    /// the note as [`settle`] places one there.
    pub fn rest_on_at(&mut self, owed: Owed, at: Option<Entity>) {
        match owed.site() {
            Some(site) => self.place_note(site, None, at),
            None => self.owe(owed, at),
        }
    }

    /// Where the notes of an operation starting now begin: an operation takes this at its start
    /// and settles the notes since it at its finish ([`settle`]). An operation run inside
    /// another settles its own notes on its own result, and the outer one's settle adds every
    /// Sampled and Decided note settled since its mark to its result's [`Brep::noted`] too, so
    /// the outer result keeps them however it used the inner one (rebuilt it, cut it away or
    /// set it aside; row PF3476).
    #[must_use]
    pub const fn owed_mark(&self) -> OwedMark {
        OwedMark {
            owed: self.owed.len(),
            settled: self.settled.len(),
            warned: self.warned.len(),
        }
    }

    /// Notes `w` for the result of the operation running, from a step that has no report of
    /// its own to put it in (a sub-resolution feature a blend's corner leaves out, row
    /// `PF4342`). The operation takes the notes since its mark into its report
    /// ([`Scratch::take_warnings`]); a refused route's go with its other notes
    /// ([`Scratch::take_owed`]).
    pub fn note_warning(&mut self, w: Warning) {
        self.warned.push(w);
    }

    /// The warnings noted since `mark` ([`Scratch::note_warning`]), in the order they were
    /// noted, taken out.
    pub fn take_warnings(&mut self, mark: OwedMark) -> Vec<Warning> {
        self.warned.split_off(mark.warned.min(self.warned.len()))
    }

    /// The notes since `mark`, in the order they were made, taken out of the scratch, and the
    /// notes nested operations settled since it forgotten, with the warnings noted since it
    /// ([`Scratch::note_warning`]): for a caller that drops a refused route's notes with the
    /// route (whose result it does not keep).
    pub fn take_owed(&mut self, mark: OwedMark) -> Vec<Owing> {
        self.settled.truncate(mark.settled);
        self.warned.truncate(mark.warned);
        self.take_pending(mark)
    }

    /// The notes since `mark` not yet settled, in the order they were made, taken out.
    fn take_pending(&mut self, mark: OwedMark) -> Vec<Owing> {
        self.owed.split_off(mark.owed.min(self.owed.len()))
    }

    /// Notes that the operation running deferred a refinement-only proof ([`Cx::defer`]): a
    /// memo entry whose fill spans the note is kept as deferred ([`Miss::keep`]).
    pub const fn note_deferred(&mut self) {
        self.deferrals += 1;
    }

    /// Note on run (research 105 §3.2.1, R1): the note of `site` at body level, written before
    /// its sampled arm starts ([`Cx::fork_decision`], [`Cx::fork_bound`]) or where a Cx-less
    /// mark reaches the context, and the memo's count moved, so a fill spanning it is kept
    /// marked. Its id is where [`Scratch::place_note`] finds it.
    pub(crate) fn note_on_run(&mut self, site: Site) -> NoteId {
        let id = NoteId(self.owed.len());
        let basis = site.basis();
        self.owed.push(Owing {
            owed: site.owed(),
            at: None,
            basis,
        });
        match basis {
            Basis::Decided { owed } => self.decided.push(owed),
            Basis::Measured
            | Basis::Certified(_)
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Sampled { .. }
            | Basis::Deferred { .. }
            | Basis::Several(_) => self.note_deferred(),
        }
        id
    }

    /// Moves the note `id` of `site` to `at` where it is still the body's; otherwise (a later
    /// entity of a pending decision, or a note gone) writes a new one there.
    fn place_note(&mut self, site: Site, id: Option<NoteId>, at: Option<Entity>) {
        if let Some(n) = id.and_then(|NoteId(i)| self.owed.get_mut(i))
            && n.at.is_none()
            && n.owed == site.owed()
            && n.basis == site.basis()
        {
            n.at = at;
            return;
        }
        let new = self.note_on_run(site);
        if let Some(n) = self.owed.get_mut(new.0) {
            n.at = at;
        }
    }

    /// [`Scratch::place_note`] for a fork's mark.
    fn place_mark(&mut self, m: Mark, at: Option<Entity>) {
        self.place_note(m.site(), m.note(), at);
    }

    /// The answer kept for `input` under `key`, or a [`Miss`] to keep one, for a caller that
    /// proves ([`Proofs::Prove`]): an entry whose fill deferred a proof is not read
    /// ([`Scratch::memo_under`]). `key` need only spread inputs (a hash of some of their bits);
    /// `input` must hold everything the answer is computed from, since equality with it is the
    /// whole hit test. An input that is not equal to itself (a NaN) never hits.
    pub fn memo<K, V>(&mut self, key: u64, input: K) -> Memo<K, V>
    where
        K: PartialEq + Weigh + Any + Send + Sync,
        V: Clone + Weigh + Any + Send + Sync,
    {
        self.memo_under(key, input, Proofs::Prove)
    }

    /// [`Scratch::memo`] for a caller under `proofs`, by the three-level tag (none, deferred,
    /// decided; research 105 §5.0): a caller that defers also reads an entry whose fill
    /// deferred a proof, a [`Proofs::Sample`] caller also one whose fill took a sampled
    /// decision; a [`Proofs::Prove`] caller reads neither, and misses there (its fill then
    /// replaces the entry with a proved one). A decided hit notes its decision on the
    /// operation's result, at body level.
    pub fn memo_under<K, V>(&mut self, key: u64, input: K, proofs: Proofs) -> Memo<K, V>
    where
        K: PartialEq + Weigh + Any + Send + Sync,
        V: Clone + Weigh + Any + Send + Sync,
    {
        let pass = self.pass;
        let takes = |tag: MemoTag| match tag {
            MemoTag::Plain => true,
            MemoTag::Deferred => proofs.defers(),
            MemoTag::Decided(_) => proofs.samples(),
        };
        let found = self
            .memo
            .get_mut(&(TypeId::of::<Entry<K, V>>(), key))
            .filter(|slot| takes(slot.tag))
            .and_then(|slot| {
                let e = slot.entry.downcast_ref::<Entry<K, V>>()?;
                (e.input == input).then(|| {
                    slot.last = pass;
                    (e.value.clone(), e.work, slot.tag)
                })
            });
        match found {
            Some((value, work, tag)) => {
                // a marked answer read inside an outer fill makes that fill marked too, and a
                // decided one marks the operation's result as the decision itself did
                match tag {
                    MemoTag::Plain => {}
                    MemoTag::Deferred => self.note_deferred(),
                    MemoTag::Decided(owed) => {
                        self.owed.push(Owing {
                            owed,
                            at: None,
                            basis: Basis::Decided { owed },
                        });
                        self.decided.push(owed);
                    }
                }
                Memo::Hit(Hit { value, work })
            }
            None => Memo::Miss(Miss {
                key,
                input,
                deferrals: self.deferrals,
                decided: self.decided.len(),
                value: core::marker::PhantomData,
            }),
        }
    }

    /// Ends a pass (a rebuild): drops the entries idle for [`Limits::idle_passes`] passes,
    /// then the least recently used, ties in key order (the key word, then the entry's type
    /// name), until the kept bytes are at most [`Limits::byte_cap`].
    pub fn end_pass(&mut self) -> Trimmed {
        let (pass, idle) = (self.pass, self.limits.idle_passes);
        let mut out = Trimmed::default();
        self.memo.retain(|_, slot| {
            let keep = pass - slot.last < idle;
            if !keep {
                out.entries += 1;
                out.bytes += slot.bytes;
            }
            keep
        });
        self.bytes -= out.bytes;
        if self.bytes > self.limits.byte_cap {
            let mut order: Vec<_> = self
                .memo
                .iter()
                .map(|(&(t, key), slot)| (slot.last, key, slot.name, t))
                .collect();
            order.sort_unstable_by(|a, b| (a.0, a.1, a.2).cmp(&(b.0, b.1, b.2)));
            for (_, key, _, t) in order {
                if self.bytes <= self.limits.byte_cap {
                    break;
                }
                if let Some(slot) = self.memo.remove(&(t, key)) {
                    self.bytes -= slot.bytes;
                    out.entries += 1;
                    out.bytes += slot.bytes;
                }
            }
        }
        self.pass += 1;
        // notes of an operation that refused are never settled; a rebuild's end drops them
        self.owed.clear();
        self.decided.clear();
        self.settled.clear();
        out
    }

    /// The limits.
    #[must_use]
    pub const fn limits(&self) -> Limits {
        self.limits
    }

    /// The number of entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.memo.len()
    }

    /// Whether there are no entries.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.memo.is_empty()
    }

    /// The kept entries' bytes: each entry's size plus its input's and answer's
    /// [`Weigh::heap_bytes`].
    #[must_use]
    pub const fn bytes(&self) -> usize {
        self.bytes
    }

    /// Passes ended so far.
    #[must_use]
    pub const fn passes(&self) -> u64 {
        self.pass
    }
}

/// An event an operation reports. A sink receives values and returns nothing, so it cannot
/// change a result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Event {
    /// A named phase began.
    Phase(&'static str),
    /// `done` of `total` items are finished.
    Progress {
        /// Items finished.
        done: u64,
        /// Items in all.
        total: u64,
    },
    /// A step that would have moved a closed face's seam left it where it is: the face is cut
    /// open along `edge`, which has no one angle about its axis
    /// ([`SeamError::CutShape`](crate::seam::SeamError::CutShape)). The operation goes on with
    /// the seam in place, so nothing says it is clear of what the step moves it off.
    SeamLeft {
        /// The face.
        face: FaceId,
        /// The edge it is cut open along.
        edge: EdgeId,
    },
}

/// A sink for progress and diagnostics.
pub trait Trace: Sync {
    /// Receives one event.
    fn event(&self, event: Event);
}

/// The sink that drops every event.
#[derive(Debug, Clone, Copy, Default)]
pub struct NoTrace;

impl Trace for NoTrace {
    fn event(&self, _: Event) {}
}

/// Why a net keeps a fold past its face ([`WarningKind::MarginFolds`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum MarginFold {
    /// The margin cannot be cut without a change to the net where the face reads it, or the net
    /// closes and has no margin to cut.
    NotCut,
    /// Cut as near the face as leaves it unchanged, the net folds still.
    StillFolds,
}

/// What samples of a loft's wall between sections on parallel planes show against it
/// ([`WarningKind::LoftWallMayCross`], and the loft's refusal where no wall was found).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum LoftFault {
    /// It runs out past the plane of the first section or of the last.
    PastEnd,
    /// It runs up through a section's plane, back down through it and up again.
    RunsBack,
    /// It shrinks to a point between two sections and opens again on the far side.
    ThroughPoint,
    /// A slice of it level with the sections crosses itself, or another at the same height.
    Crosses,
    /// Its slices at one height lie in one another the wrong way round, so what is between them is
    /// no inside.
    InsideOut,
    /// It turns at a section on a radius too small for an edge of a body. Of a refusal only.
    TooSharp,
}

/// What a blend that stops below a rising top leaves ([`WarningKind::BlendStoppedUnderRise`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LeftUnderRise {
    /// The blend fills an inside corner: its end is a ledge below the rising top.
    Ledge,
    /// The blend cuts an outside corner: the corner stands on above the cut, a lip over it.
    Lip,
}

/// What a [`Warning`] says.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum WarningKind {
    /// The changing radius asked along the entity, an edge of the body the operation was given,
    /// ran in the edge's own parameter and not evenly along its length (row `PF5833`): the
    /// length could not be measured there. The round is built with the radii asked at its
    /// ends; between them it is not the one asked.
    LawByParameter {
        /// Why the length could not be measured.
        why: LawUnmapped,
    },
    /// The chamfer of a closing groove's two rims ran on round the part and closed on
    /// itself (row `PF6109`, ruling D95): where the two rims' bevels never meet past the
    /// groove's tips, each runs on along its own rim's circle, on its side of the walls'
    /// bisector, until its two ends join at the far side. The entity is the closing rail
    /// edge on the part's face (the bevel's face where no such edge survives), `at` the
    /// point where the rail closes.
    ChamferRanRound {
        /// Where the rail closes, x, y and z.
        at: [Mm; 3],
    },
    /// The blend of the entity, a picked edge of the body the operation was given, runs on past
    /// the edge's end `end`, along the edge (row `PF6593`, rulings D114 and D132, and D193 by the style asked): the wall the
    /// edge ends on is cut back farther in (a recess), and the blend goes on there to the wall
    /// that does stand. Said wherever that is by more than the resolution, once each end; a blend
    /// that ends on the wall of its edge's end is not named. Said too of a blend asked to run on that goes on
    /// up a top that rises beside the end (row `PF12983`): `by` is then how far past the level top it ends on,
    /// along the edge. Said too of a chamfer asked to run on over the faces that carry its own on past the end, as
    /// the rounds at a post's foot do (row `PF12587`): `by` is then `None`.
    BlendRanPastEnd {
        /// The end of the edge, a vertex of the body given.
        end: VertexId,
        /// How far past, to within the resolution: from the plane of the wall the edge ends on, square to it in
        /// the face the blend lies on, no deeper there than the blend's setback. `None` where that is not
        /// established to that accuracy: the blend ends on those walls, how far out is not known.
        by: Option<Mm>,
    },
    /// The blend of the entity, a picked edge of the body the operation was given, stops at the edge's
    /// end `end`, on the plane of the wall the edge ends on, though the opening widens behind that wall
    /// (row `PF11166`, Brett D193): `face`, the face the blend lies on, goes on there past the plane, and
    /// that part of it stays as it was. Said once each end. What is blended first can tell in such a
    /// result: a blend of the wall's own edge moves the plane this one stops on.
    ///
    /// Said too of a chamfer that stops where faces carry both of its own on past the end, tangent, and bend
    /// away from it, as the rounds at a post's foot do (row `PF12587`): `face` is then the first of those, which
    /// it would have gone on over, and `by` is `None`.
    BlendStoppedAtEnd {
        /// The end of the edge, a vertex of the body given.
        end: VertexId,
        /// The face that goes on past the end, of the body given.
        face: FaceId,
        /// How far it goes on, measured as [`WarningKind::BlendRanPastEnd`]'s: from that plane, square to it in the
        /// face, no deeper there than the blend's setback. `None` where that is not established, nor always that it
        /// goes on at all: it may.
        by: Option<Mm>,
    },
    /// The blend of the entity, a picked edge of the body the operation was given, stops at the edge's
    /// end `end`, on the plane of the level top the edge ends on, though beside the edge the top comes to rise
    /// within the blend's width (row `PF12983`, Brett D209). What it has not reached stays as it was: `left`.
    /// Said once each end. Said too of a blend with no style asked that ends square to its edge at the bend of an
    /// end wall, where going on up that wall is not built (#3610): what is past the bend stays.
    ///
    /// The plane may lean: at the foot of a wall that runs on past the end of its plate, over an underside that
    /// rises from there by more than 10 degrees, it is that of the plate's end face (row `PF13257`). `face` is the
    /// underside, and `by` is `None` where the end face isn't square to the edge.
    BlendStoppedUnderRise {
        /// The end of the edge, a vertex of the body given.
        end: VertexId,
        /// The first face that rises past the plane, of the body given.
        face: FaceId,
        /// How far past that plane, along the edge, the top comes within the blend's width. `None` where that
        /// is not established: it does rise.
        by: Option<Mm>,
        /// What stays there.
        left: LeftUnderRise,
    },
    /// The chamfer of the entity, a picked edge of the body the operation was given, cut off the corner where two
    /// other picks met, and the short edge it left between their two ends stays sharp, or a part of it (row
    /// `PF13019`): it is an edge of the new body alone, so it was not there to pick. Said once each corner, of
    /// what is as long as the resolution.
    BlendLeftLand {
        /// The two picks that met there, edges of the body given.
        between: [EdgeId; 2],
        /// Whether each stops square to its own edge there; else it ends on the face across, the chamfer's.
        square: [bool; 2],
        /// How long what stays sharp is.
        length: Mm,
    },
    /// The entity, the vertex a round's rail ends at, is up to `by` from where the face the
    /// rail runs onto would end it: the rail runs past a crease between two end faces, and the
    /// round past it is thinner than the resolution everywhere, so it is left on the face before
    /// the crease (row `PF7049`). The two faces are within the resolution of each other all over
    /// the part left out: `by` bounds that, and how far the vertex itself is from `on`. The
    /// vertex's record is no less, and [`Brep::removed`] lists the part.
    RailEndMoved {
        /// Where the face past the crease would end the rail, x, y and z.
        on: [Mm; 3],
        /// How far the end moved, at most.
        by: Mm,
    },
    /// A chamfer or round took a stretch out of an edge nobody picked and so parted what is left
    /// of it into separate pieces (row `PF6853`, ruling D109: a blend that breaks out through an
    /// edge is built). One for each stretch; the entity is the edge of the result before it,
    /// along the edge cut. The edge is read through seams' vertices and splits. One taken away
    /// whole, shortened to one of its ends, or closed and left as one arc (a hole's rim a round
    /// runs over) is not named.
    BlendCutEdge {
        /// The edge cut, an edge of the body as given.
        edge: EdgeId,
        /// Where it stops on either side of the stretch, x, y and z, in the order it runs:
        /// vertices of the result.
        at: [[Mm; 3]; 2],
    },
    /// The operation's budget ran out while its finished blend was read for edges it cuts in two
    /// ([`WarningKind::BlendCutEdge`]): the blend is complete, and whether it parts an edge nobody
    /// picked is not known (row `PF6853`). One for the operation; the entity is the edge of the
    /// body as given the read had come to, which may be gone from the result. It and the edges
    /// after it were not checked; what was found before it is named as usual.
    BlendCutsUnread,
    /// The blend of the entity, a picked edge of the body the operation was given, does not reach `face`,
    /// one of the edge's two (row `PF9124`): the planes its two ends stand on, a wall turned out past the
    /// edge's end among them, meet short of the blend's contact line there, within the part. The blend is
    /// its whole section between those planes, so the volume is the one asked for; only its line on that
    /// face is gone.
    BlendLostContact {
        /// The face, of the body given.
        face: FaceId,
        /// The size up to which the blend keeps a line on it, as the size was asked (a chamfer of two
        /// distances by its larger one). `None` where the line is gone and only that size could not be read.
        up_to: Option<Mm>,
    },
    /// Whether the blend of the entity, a picked edge of the body the operation was given, lost its contact line
    /// on one of its faces ([`Self::BlendLostContact`]) was not read: the operation's budget ended first,
    /// or the part or the section where its ends' planes meet could not be told. The blend is as asked;
    /// not known, never known to be lost.
    BlendContactsUnread,
    /// The blend of the entity, a picked piece of an edge an opening parts, ends at the opening's `wall`,
    /// and whether every line of the blend leaves the part through the opening was not told: one only
    /// touches a face of it, or runs along it (row `PF10564`). The blend stands as made: right where the
    /// opening parts the blend as was read, else up to the opening's other faces short or over there.
    BlendEndUnread {
        /// The wall, a face of the body given.
        wall: FaceId,
    },
    /// The entity, a face an offset or a shell moved, lies on a net that folds past the face (row
    /// `PF9058`), and the margin with the fold could not be cut off: the full check reads the whole net and
    /// finds the fold there, and an offset of the face again may meet it. The face and its bounds are as made.
    MarginFolds {
        /// Why the fold is still there.
        why: MarginFold,
    },
    /// The entity, an edge between two faces of one patch, is creased (row `PF11841`), where a
    /// patch is otherwise smooth inside. Its rim asks for it, turning out of the patch at a corner
    /// the edge starts from, or a crown does. The patch keeps to its rim and points as asked.
    ///
    /// It records a disagreement of the two normals that was seen. No warning is no assurance
    /// that the edge is smooth.
    PatchCreased {
        /// The largest angle read between the two faces' normals along the edge: at least so much.
        angle: Rad,
    },
    /// The entity's accuracy was raised (see the matching [`Raise`]).
    AccuracyRaised,
    /// The entity was identified with one of the other operand within coincidence.
    Coincident,
    /// The entity's accuracy is past the resolution it now lives under: it stays as it is
    /// and is not within the resolution (09 §3; `rebase`).
    AccuracyPastResolution,
    /// The closed shell was turned inside out (its faces enclosed a volume of the wrong sign)
    /// and is reversed in place: each of its faces has its two sides swapped, every id kept
    /// (`scx-import-sc`'s heal, research 86 Q14).
    ShellReversed,
    /// The entity's recorded accuracy, or a bound of one of an edge's uses, is
    /// [`Basis::Sampled`](scx_num::cert::Basis::Sampled): built by a ported pin method
    /// ([`Owed::pin_method`]) that scx has not certified, so it is not a bound. `owed`
    /// names the missing proof (04 §1, 12-01).
    Sampled {
        /// The missing proof.
        owed: Owed,
    },
    /// A proof the operation skipped under [`Proofs::Defer`] (research 99) could not be
    /// placed on the result (a body with no edge, [`Cx::defer_at`]): `owed` names it. An
    /// entity whose record is [`Basis::Deferred`] is listed by [`deferred`] instead.
    Deferred {
        /// The skipped proof.
        owed: Owed,
    },
    /// The entity's record is [`Basis::Decided`]: the sampled arm of a decision site took a
    /// branch the pin's samples picked under [`Proofs::Sample`] (research 105, row PF3301), so
    /// it is not proved; a re-run of the feature under [`Proofs::Prove`] settles it. `owed`
    /// names the site's kind. On the outside region where the body has no edge to carry it.
    Decided {
        /// The site's kind.
        owed: Owed,
    },
    /// The face was a lens: bounded by two edges alone, between the same two vertices,
    /// within their reaches of each other all along, so no face at the resolution. It is
    /// left out and `gone` made one with `kept`, the faces either side meeting along `kept`
    /// (the Boolean's PF2204; the STEP read's `LensDropped`).
    LensDropped {
        /// The edge the two became.
        kept: EdgeId,
        /// The edge made one with it.
        gone: EdgeId,
    },
    /// The face was a lens with a chain of edges on one side: bounded by the edge `gone` and by
    /// two or more others end to end between its two vertices, `gone` within the reach of each
    /// of them along the part beside it, so no face at the resolution. It is left out and
    /// `gone` cut at the chain's inner vertices, each part made one with the edge of the chain
    /// beside it, and the faces either side meet along the chain (the Boolean's PF7022). One
    /// warning for each edge of the chain, end to end, all on the one face and naming the one
    /// `gone`: together they are the edges it became.
    ChainedLensDropped {
        /// The edge of the chain a part of `gone` was made one with.
        kept: EdgeId,
        /// The edge cut and made one with the chain.
        gone: EdgeId,
    },
    /// The face was a strip: bounded by one edge, `kept`, and a run of edges between its two
    /// vertices that `onto` alone bounds besides, every point of it within their reaches of
    /// the surface of `onto`, so no face at the resolution. It is left out and the run's
    /// edges with it, `onto` running along `kept` in their place (the Boolean's PF2672).
    StripDropped {
        /// The edge `onto` now runs along.
        kept: EdgeId,
        /// The face that takes `kept` in the run's place.
        onto: FaceId,
    },
    /// The face's NURBS surface was put on the sphere it is, its poles made points first (row
    /// `PF7505`): the stored control points of each such end are one point's products with their
    /// weights, rounded apart, and the stored surface's side beside them is not proved. What is proved
    /// is the side of the surface with those roundings taken off, over the whole face, a trim that ran
    /// past such an end by a rounding of its own ended there (row `PF8809`). The sphere is in the net's
    /// place in the result.
    PolesMadePoints {
        /// How far at most taking them off moves the net.
        by: Mm,
        /// How far at most the sphere is from the stored net over the face, `by` and what a trim ran
        /// past an end included.
        within: Mm,
    },
    /// The face was a side of a feature thinner than the resolution at every point, left out
    /// whole (12-10 sub-resolution ruling (a), (d)): a wall between two voids opened, or a
    /// gap between two solids closed ([`Removal`]); or a face holding a touch point where
    /// the exact surfaces cross, the lens between them thinner than the resolution left out
    /// (the Boolean's PF2819). The face is one of the operation's own (its draft's), not of
    /// the result. The result records the feature's area and the bound it puts on the
    /// volume ([`Brep::removed`]).
    /// Where a blend's own Boolean left it out, the entity is a picked edge, of the body given: one that
    /// stands for all the edges that Boolean trimmed for, since which of them it was is not known (PF10170).
    FeatureRemoved {
        /// How it was left out.
        how: Removal,
    },
    /// A shell with no face asked open (a closed hollow) whose cavity is thinner than the
    /// resolution at every point, so the cavity does not exist (the owner's 12-12 ruling:
    /// geometry under the resolution is gone, never refused): the body is returned as it was.
    /// No pick names it, so the entity says what decides: a face of the operand within the
    /// resolution of whose axis the whole cavity lies (a rod's wall), or the solid region
    /// whose walls just meet, the cavity flat (row `PF3289`). With a face open, each open
    /// face is named instead ([`NotHonoured::ShellCavityGone`], [`NotHonoured::ShellWallsMeet`]).
    CavityGone,
    /// The entity, a face displaced by a saved edit (an Edit Face), has another parameter range now
    /// than when the edit was made. The edit is read in fractions of the range, so it has stretched
    /// with the face. Said only where the edit holds the range it was made on.
    EditStretched,
    /// A cylinder round asked open in a shell went all the way across: the walls beside it are so
    /// thick that they meet each other before either reaches the round, and each ends square
    /// where the round begins. Under that thickness each wall runs on to the round and leaves a
    /// strip of it standing, so the opening jumps there: for a quarter round of radius `r`
    /// between equal walls at `r (1 - 1 / sqrt 2)`. The entity is the face asked open (of the
    /// operand; its id may be gone from the result), each piece of a split round named (row
    /// `PF7356`).
    RoundOpenedAcross,
    /// A hollow of a solid read from a file touches the wall it lies in, over an area, in a line or
    /// in a point (issue 3746), and its regions had to be made from its faces: the hollow is kept as
    /// the file has it, a closed one, but there it is open to the outside and the wall has no
    /// thickness. The volume is right. The entity is a face of the hollow that touches. A stitch
    /// asked for a new body refuses such a hollow.
    HollowOnWall {
        /// The wall's face that the hollow touches there.
        wall: FaceId,
    },
    /// The entity is a pick of the operation's ask (an entity of the operand, its id kept in
    /// the result where it survives) that no geometry honours: the operation built the rest
    /// of the ask, as if the pick had not been made, and says so here (12-12 pick-warnings
    /// ruling, 07 §12, row `PF3114`). Always reported; the body is valid all the same (the
    /// warning never covers an invalid body). A pick the operation removes or replaces is not
    /// this: its intent carries to the geometry in its place (07 §12 rule 2), unless nothing
    /// in its place takes it ([`NotHonoured::TakenByRound`], row `PF3045`).
    PickNotHonoured {
        /// Why no geometry honours it.
        why: NotHonoured,
    },
    /// Two segments of a loft's closed section may cross, which could not be decided with the
    /// numbers they are drawn with (a cusp or a touch drawn to a few digits, or a crossing too
    /// shallow for them). The loft is built as if they do not, and nothing here says the section
    /// is simple (row `PF6707`); on the outside region, the body as a whole. Segments proved to
    /// cross are refused instead, and ones proved to touch are not named.
    SectionMayCross {
        /// The section, in loft order.
        section: usize,
        /// The two segments as given, the lesser first; the same twice for one against itself.
        segments: [usize; 2],
    },
    /// A section of a loft along one rail may stand across a corner of the rail, and the loft ran through
    /// it smooth: the rail turns on both sides of the section, between two straight stretches too long to be
    /// part of an even bend, as estimated from the turn and chord lengths, and the sections go round with
    /// it. The same rail may be drawn for a bend in a few chords or for a corner cut off or rounded, where a smooth loft
    /// gives the wrong size beside it (row `PF11526`). A section where the rail starts to turn and one where
    /// it has turned settle it. On the outside region, the body as a whole; one a section.
    SectionMayStraddleCorner {
        /// The section, in loft order.
        section: usize,
    },
    /// Samples of a loft's wall between its sections show it running back or through itself, and the
    /// loft was built with it all the same (row `PF12910`, ruling D130). Its sections lie on parallel
    /// planes, and a wall made a little otherwise is not seen wrong: curved sections spaced by points
    /// on them, or ends that leave by a cubic; or the wall was too large to look at twice. One more section between, or a
    /// wider narrow one, may help. Samples prove nothing: the wall may be right, and a wall with nothing said may be
    /// wrong. On the outside region, the body as a whole; one a wall that goes round, so one for a
    /// loft and one more for each of its holes.
    LoftWallMayCross {
        /// What the samples show.
        seen: LoftFault,
        /// About where: x, y and z.
        at: [Mm; 3],
    },
    /// Whether two segments of a loft's closed section cross was not decided: the search did not
    /// finish, and found no place where they may
    /// ([`SectionMayCross`](WarningKind::SectionMayCross) names those). The loft is built as if
    /// they do not cross (row `PF6707`); on the outside region, the body as a whole. The first
    /// such pair of a section, and only where no candidate crossing was found. Said whichever way the
    /// operation proves, for the search is the same: a caller that samples need not show it.
    SectionNotChecked {
        /// The section, in loft order.
        section: usize,
        /// The two segments as given, the lesser first; the same twice for one against itself,
        /// or for one whose numbers no search takes.
        segments: [usize; 2],
    },
    /// A sweep's path corner, numbered `corner` along the path, built as the union of its
    /// runs (the swept points and the corner's outer wedge), not mitred, where the mitre does
    /// not say how far a run is cut: next to an arc of more than a half turn whose run the
    /// corner's mitre line never cuts through (it misses the circle the section's nearest
    /// point to the axis sweeps), or where the mitre's cut would reach past its own piece
    /// into another's sweep. Decided from the geometry before anything is swept (row
    /// `PF3722`); on the body's solid region. Corners cut by the plain boxes, and the corners
    /// of a run swept by sides (always united), are not named.
    CornerNotMitred {
        /// The corner's number along the path.
        corner: usize,
    },
    /// A sweep's path corner, numbered `corner` along the path, beside an arc that bends out of
    /// the plane of the two ways there: the walls are cut on the plane halving the corner, the
    /// mitre plane, though the runs meet as far from the one as from the other on a curved
    /// surface, so some of the sweep near the inside of the corner may be missing (row
    /// `PF11451`). How much is not told, and no bound is given: it grows with the section's reach
    /// to the inside and with the arc's bend. On the body's solid region.
    CornerCutFlat {
        /// The corner's number along the path.
        corner: usize,
    },
    /// The entity, a planar or conical face asked drafted at a zero angle from the pull, already
    /// leaned off it by `tilt` (a draft angle: positive where its outward normal leans toward the
    /// pull). The draft sets it parallel to the pull about its trace on the neutral plane, so the
    /// tilt is gone: the operation read the zero as upright, not as leave alone (beyond the
    /// pin, which refuses a zero draft on a tilted face; rows `PRV136b`, `PF5888`). A face
    /// that already holds the pull is not named.
    DraftStraightened {
        /// The face's draft before, from the pull.
        tilt: Rad,
    },
    /// A profile put on a face, raised or sunk, was cut off by the entity, a face of the operand
    /// beside the face it was put on (its id kept in the result where it survives): the wall of an
    /// opening, which stays open through the profile, or the face past that face's end. The rest
    /// of the profile is built, in several parts where the cut leaves them (rows `PF6541`,
    /// `PF6657`, ruling D105). One each profile and face.
    ProfileClipped {
        /// The profile's number in the ask (from 1).
        profile: usize,
        /// A point where it is cut off, x, y and z: on the cut side of the raised or sunk piece.
        at: [Mm; 3],
    },
    /// An extrude up to the next body started partly inside the bodies and partly in air, and kept one
    /// of the two parts, as asked: this piece of its start cap, of the other part, was left out (row
    /// `PF12444`). The entity is the start face it is a piece of, an id of the prism. One each piece.
    StartPartLeftOut {
        /// The piece lies inside the bodies' material; in air otherwise.
        inside: bool,
        /// A point on the piece's boundary, x, y and z: the middle of an edge of it, which may be one it
        /// shares with the part kept.
        at: [Mm; 3],
    },
    /// The result touches itself at the entity, a vertex, alone: the faces round it are in several
    /// pieces that share nothing else there, as where a pocket's side just meets a hole's rim and that
    /// point is all that holds the two parts beside it together, a drill just meets a wall's outline,
    /// or two balls touch. The body is built as it is, and no operand touched itself there before.
    /// Said once a vertex. The full check names the same vertex (`vertex_not_manifold`) but where one
    /// piece is the inside of a face, which it passes. Where a cut leaves thin ends of a part joined
    /// elsewhere too at a rim, it takes each back to a vertex of its own instead
    /// ([`Removal::Opened`], row `PF8475`).
    Pinched {
        /// Where, x, y and z.
        at: [Mm; 3],
    },
    /// Two thin ends of material that is joined elsewhere meet along the entity, a straight edge, and
    /// it is left as one edge with four faces: what giving each end an edge of its own would take off is
    /// not proved small, as where a side is straight at the line and bends just after it. Such a
    /// line is opened otherwise ([`Removal::Opened`], row `PF8542`).
    LineContactKept,
    /// The face, one of the operand (an id of the body given, as
    /// [`FeatureRemoved`](WarningKind::FeatureRemoved)'s), was used up: its neighbours met
    /// over it before the move, offset or draft had gone its whole way, so no face of the
    /// result is made of it (row `PF7500`, Brett's D128). The part still ends where it was
    /// asked to; an end that was itself asked for and not reached is
    /// [`EndedShort`](WarningKind::EndedShort) instead, never both. One warning for the faces
    /// that go at one distance and touch each other, naming the first by id (the wall, where a
    /// round one closes on its axis and takes its ends along); the changes list every one as
    /// removed.
    ///
    /// Also said by a deletion, of a face that was not picked and has nothing left of it once its
    /// neighbours close the gap (a flat at an end of a bevel across a round's end arc, rows
    /// `PF9798` and `PF9761`): one warning each, `after` `None`, as nothing moved.
    ///
    /// And by a tapered extrusion whose walls meet just at the end asked for, once: it has no face
    /// there. It is made new and no operand's face is lost, so the entity is the vertex of the result
    /// where they meet, as [`EndedShort`](WarningKind::EndedShort)'s is (issue #1241).
    FaceUsedUp {
        /// Where the finished body closes over it, x, y and z.
        at: [Mm; 3],
        /// How far the operation had gone when the face closed: the distance asked, or the
        /// height over a draft's neutral plane. `None` where no closed form gives it.
        after: Option<Mm>,
        /// How far the finished body stands back, at `at`, from the plane the face lay on:
        /// zero where the face closes exactly at the end of the move. `None` for a face
        /// that is no plane.
        clear: Option<Mm>,
        /// How many more faces went with it.
        others: usize,
    },
    /// The part, or a piece of it, ends short of where it was asked to: its walls meet first
    /// (row `PF7500`, Brett's D128). Said once for each end asked for. The entity is the
    /// vertex of the result where they meet, one end of the ridge where they meet along one,
    /// or the outside region where the result holds no such vertex. An end reached within
    /// the resolution is not short.
    EndedShort {
        /// Where the walls meet, the middle of a ridge: x, y and z.
        at: [Mm; 3],
        /// The height or distance reached there, along what was asked. `None` where it is
        /// not known.
        reached: Option<Mm>,
        /// The height or distance asked.
        asked: Mm,
        /// The face of the operand that lay at the end and is gone, `None` for a body made
        /// new.
        lost: Option<FaceId>,
        /// What of the part ends there.
        what: Ended,
    },
    /// The mesh a body was made from listed triangles in pairs on the same three corners, wound
    /// opposite ways, as two solids that share a whole face do. Such a pair bounds nothing and
    /// was left out (row `PF8289`). One for the mesh; the entity is the outside region.
    FinsRemoved {
        /// How many pairs.
        pairs: usize,
    },
    /// A separate piece of the operand is gone whole: a face of it was moved, and nothing of
    /// the piece is left, while other pieces are (row `PF7500`). The entity is the first by id
    /// of its faces that were picked, an id of the body given. Said instead of
    /// [`FaceUsedUp`](WarningKind::FaceUsedUp) and [`EndedShort`](WarningKind::EndedShort) for
    /// the piece's faces, never beside them.
    PieceGone {
        /// The middle of the piece's box in the operand: x, y and z.
        at: [Mm; 3],
        /// How many faces it had.
        faces: usize,
    },
    /// A part of the face went at once while the rest of it stays: a flat face beside it was moved past
    /// the place where the two last met near their edge, and now meets it farther on (row `PF13033`,
    /// issue #3743). A bore's flat end moved in past the shallow groove beside it takes off the crest that
    /// stands past the groove; moved out past the top of a ridge beside it, it fills the hollow behind. The
    /// body is right: it is cut off, or filled, flat. The entity is the face, of the body given. One
    /// warning for each such part, read at the corners of the moved face. Two walls with a part each give
    /// two; where one part runs on over bent walls side by side it names one of them, the one with the most
    /// edges there.
    ///
    /// The wall falls back behind the place by the resolution or more. One that falls back by between 62/64
    /// of it and all of it may be said too, one by less never.
    ///
    /// A face of which nothing is left is [`FaceUsedUp`](WarningKind::FaceUsedUp) instead.
    PartOfFaceGone {
        /// About where the part stood farthest back against the moved face's way, on an edge of the face:
        /// the top of the crest, x, y and z. Along the way it is read to a 64th of the resolution; across it
        /// may be off by far more, as the wall is level there.
        at: [Mm; 3],
        /// How far the moved face had gone when the part went at that edge, in or out: by less it stays there. Read to
        /// a 64th of the resolution. `None` where a face at that edge was moved as well.
        after: Option<Mm>,
        /// The moved face, an id of the body given.
        by: FaceId,
    },
    /// A Boolean's two operands touch along a line at the entity, a face of one of them, and the
    /// result does not join them there: a long wall leaning a hair from a flat face is within the
    /// coincidence of it over a part of its length only, and the solids are built as standing
    /// apart. The body is right to that coincidence (`within`).
    ///
    /// Each names a representative place of a contact detected on a pair of faces that nothing else
    /// answers. It is no list of every contact: two separate stretches on one ruling (a rod over a
    /// slot across it) are named once, a pair of faces with a section elsewhere is not searched, and
    /// a stretch shorter than the wall is wide within the coincidence is passed over, its length
    /// read before the faces' boundaries.
    TouchNotJoined {
        /// A place of the contact, x, y and z, on the curved wall.
        at: [Mm; 3],
        /// How far the flat face is from there; an estimate where there is no `bound`.
        gap: Mm,
        /// How far `gap` may be from the true distance; `None` where that is not certified (the
        /// place may lie beside the flat face's boundary, say), and the contact then is not proved
        /// either.
        bound: Option<Mm>,
        /// The distance within which the two count as touching: the resolution, or the larger
        /// accuracy recorded on one of the two faces.
        within: Mm,
        /// Whether the contact is proved; `false` where neither it nor clearance is, so that the
        /// two may touch.
        proved: bool,
    },
    /// A loft's end asks an angle that its wall is given only at the section's control points,
    /// because the section has a piece that is neither a line nor a circular arc, or the wall
    /// would need too high a degree (row `PF8131`). Between those points the wall drifts. The
    /// entity is the end's face, or the outside region where the end has none.
    LeaveAngleOff {
        /// Whether it is the last section, not the first.
        last: bool,
        /// How far off the wall was seen to be: the largest of the places looked at, so it may be
        /// a little farther off between them.
        by: Rad,
        /// Where that was, x, y and z.
        at: [Mm; 3],
    },
    /// The face, one of the body given, was not picked but went along with the picked faces: the
    /// gap they leave closes only with it (issue #2671). A pattern of a pocket picked by its floor
    /// takes the pocket's walls so. One warning for each such face, `by` the first by id of the
    /// faces that were picked.
    TakenToClose {
        /// The first by id of the picked faces, an id of the body given.
        by: FaceId,
    },
    /// The face, one of the result, stands where it did: a flat face that was moved went past
    /// it and kept to its own footprint (row `PF8520`, rulings D108 and D129). A top lowered
    /// past a shelf beside it leaves the shelf as a ledge over it. Nobody asked for the face
    /// to move, and the body is right. One warning for each such face, never for one that went
    /// along with the moved face or has nothing left
    /// ([`FaceUsedUp`](WarningKind::FaceUsedUp)).
    LeftStanding {
        /// A place on its edge over the moved face's outline: x, y and z.
        at: [Mm; 3],
        /// How far it stands above the plane the moved face was asked to go to, along that
        /// face's normal out of the material: the height of the ledge. Negative where it lies
        /// below, as where a boss is raised past a taller one beside it.
        above: Mm,
        /// The face of the operand it is, an id of the body given.
        passed: FaceId,
        /// The picked face that went past it, an id of the body given: the one that ends
        /// farthest off, where several did.
        by: FaceId,
    },
    /// A shell's wall is thinner than asked beside an opening (row `PF9220`). The entity is the top of a
    /// lip, a flat of the body given between the open face and a wall that is inset. In its whole
    /// thickness that wall would run past the opening and close it, or be cut by the opening's plane, so
    /// the lip stands as it was and the cavity ends on that plane, carried down beside the lip's top.
    /// A shell makes that wall whole up to the lip's top since row `PF13047`, or is refused by the lip's name;
    /// this is said of a lip that its look at the ledges beside an opening did not find.
    /// The body is right but for that wall, which is as thick as asked again deeper than the lip's top
    /// moved in. Where the whole wall ends on the opening it is built so and nothing is said.
    ThinBesideOpening {
        /// The thinnest that wall is beside the lip's top, square to its outer face. `None`
        /// where the place is not over that face, as on a side shorter than the wall asked, and where
        /// the work ran out before it was measured.
        thinnest: Option<Mm>,
        /// The largest wall that is whole beside this lip. Another part of the body may stop a
        /// shell at a thinner one.
        largest: Mm,
    },
    /// The wall behind a face asked open that a shell left closed is thinner than asked (row `PF11994`). The entity
    /// is that face, of the body given, and a [`Self::PickNotHonoured`] says that it stayed closed. Either the shell with a
    /// whole wall there can't be built and another pick opens, or the face runs on smoothly from the closed wall beside it,
    /// which ends in it. It speaks of the wall behind this face only.
    ThinBehindPick {
        /// A proved lower bound on the distance from the face to the walls of the cavity: the wall behind it is at
        /// least this thick, and may be thicker. `None` where none of the resolution or more was proved.
        at_least: Option<Mm>,
        /// The wall asked for.
        asked: Mm,
    },
    /// A part of a sheet standing on another, a rib on a floor, has no face left on the thickened
    /// body: no face of it comes from one of the part's, on either side (row `PF7243`). The part's
    /// wall lies inside the others', or stands out by no more than the resolution, a film the union
    /// takes in. The body is right. The entity is a face of the part, of the sheet given, the
    /// one with the lowest id. A part of which something still stands out is not named.
    PartInsideWall {
        /// How far from the sheet the wall reaches: to each side, or to the one it reaches farther to.
        reach: Mm,
    },
    /// Both edges of a step lower than its two rounds are blended, and the flat at its foot is
    /// too narrow for the round there to stand where the top's round, left in its own place, puts
    /// it (row `PF9073`, ruling D165). So the foot's round kept its place instead, resting on the
    /// flat's far edge, and the top's round moved to meet it. The body is right. On a flat
    /// `needs` wide or more the top's round stays and the foot's moves. The entity is the foot's
    /// edge as picked, of the body given.
    StepFootKeptItsPlace {
        /// The width of the flat the foot's round needs beside a top's round in its own place.
        needs: Mm,
        /// The flat's width.
        has: Mm,
    },
    /// A round of an upright edge and the short edge at its top, where a rim's rounds meet, was asked with
    /// a ball too large to roll along the short edge (row `PF13349`): the upright was rounded first and
    /// the rim's round goes about the new corner. The entity is the face made there.
    RimBallTooLarge {
        /// The radius asked.
        asked: Mm,
        /// The largest radius that rolls there, itself included; 0 where none does.
        fits: Mm,
    },
    /// A blend was asked to run on past the ends of its edges, and none of them has a choice: each
    /// runs out of the part there already, or has no end (row `PF7967`, Brett D166). The body is
    /// the one it would be without asking. The entity is the first picked edge by id, an id of the
    /// body given. An end without a choice beside one that has it is not named.
    ///
    /// Said too where a run-on would have somewhere to go but is not built: a chamfer of an upright whose foot's two
    /// rounds have a corner's face between them, as at a post with upright walls. It ends flat there (row `PF12587`).
    RunOnChangedNothing,
    /// The flat face a blend stopped in went with the blend, though it was not picked: it is the
    /// blend's own end, and has no place on the body without it (row `PF9234`). The entity is that
    /// face, an id of the body given. An end of a chamfer across a round's end goes only where it is
    /// proved covered (row `PF9761`); one that is not the blend's own flat is said
    /// [`FaceUsedUp`](Self::FaceUsedUp).
    EndWentWithBlend {
        /// The picked blend it was the end of.
        blend: FaceId,
    },
    /// Whether the tip of a web, at the entity, stands over `face` was not told (row `PF9669`). A
    /// local edit cuts such a tip off. Here the corner is within the resolution of the plane of
    /// `face`, and how high an edge that ends there, or at a corner of the tip, rises over that plane
    /// was not told from the resolution, after the edit or before it, or was not read as the
    /// units set aside for that ended first. So nothing was cut or filled there: the body is the plain
    /// edit, and a tip may stand over the face, or a groove go down through it, by more than the
    /// resolution; how far is not known. Not known, never known to be there. The entity is the corner, a vertex of
    /// the body given. One for each corner and face.
    WebTipUnread {
        /// The face, of the body given.
        face: FaceId,
    },
    /// The flat face that was moved ran on past the end of a face beside it, on which it could as
    /// well have stopped flush (row `PF10599`, Brett's D188): a slope pushed up past the top of the step
    /// it leans on goes on over that top, as a lip. The moved end continues past this face. Inspect the lip
    /// or extra cut. The entity is the moved face, an id of the body given. One warning for each
    /// face passed so, wherever the face started, as long as it stands further past than it did; one that comes out sideways
    /// under the corner, by the mouth of a notch, is told too. Nothing is
    /// said where the end stopped, or where a lip was only carried along.
    ///
    /// A hollow's floor raised past a part of its rim is told too (row PF12012, Brett's D211): it keeps the hollow's outline,
    /// and a part of it stands outside over a chamfer, a round, a cove, a groove's side or the lower level of a step.
    /// Each such face is named. A floor come out whole, above all of its rim, names what lies lower than the rim's highest
    /// place: a slope, a lower level, but not the level it has climbed.
    EndRunsOn {
        /// The face it ran on past, or stands out over, an id of the body given.
        beside: FaceId,
    },
    /// Whether the entity, a face that was moved, ran on past the end of a face beside it
    /// ([`Self::EndRunsOn`]) was not read to the end. The check could not establish how far the end ran on.
    /// Inspect this end before using the result. What was found is named as usual. Either it stands past such a face and how a corner of it came there could not be told (a round
    /// wall, four faces at the corner), or the reading's own small grant ran out. Then the moved faces after it
    /// in the order asked were not read either.
    EndRunsOnUnread,
    /// Whether the face that was moved goes past the end of a face beside it was not decided, so neither was whether something
    /// stays there that the choice made for such an end (`scx_local::PastEnd`) would have named or taken away. The move was
    /// made there as it was before there was a choice. It does not say that something stays. The entity is the moved face, an
    /// id of the body given, and is named once, however many faces beside it are concerned:
    /// [`Report::unread`] lists those. Said for `Stop` and `CutThrough`, never for `AsBefore`.
    EndNotDecided,
    /// The flat face that was moved went past the end of a face beside it, and stopped where that one
    /// ends, as asked or by default (rows `PF12145` and `PF13035`, Brett's D211). It is where it was asked to go, and
    /// reaches as far as the plane of the face beside it does. What lies past the end was left as it is: a lump, a
    /// step or a lid of stock, or a gap. The entity is the moved face, an id of the body given. One warning for
    /// each end and face past it. To take that away too, ask for the cut through to the next face.
    StoppedAtEnd {
        /// The face beside it that ended, an id of the body given.
        beside: FaceId,
        /// The face past that end, on which what is left stands, an id of the body given.
        past: FaceId,
        /// What is left there.
        left: LeftAtEnd,
    },
    /// The flat top of a block was turned below the face of the plate the block stands on and cut into the
    /// plate, where the caller did not say whether it should or should stop there (row `PF11756`, Brett's
    /// D199). Both bodies are right. The entity is the top, an id of the body given.
    CutIntoPlate {
        /// The plate's face, an id of the body given.
        plate: FaceId,
    },
    /// Faces were turned over of a closed sheet that records its inside, and the inside stays the
    /// inside (row `PF12274`, Brett's D207): thickened `Out`, the sheet still gains its wall outside,
    /// whichever way its faces look now. In words: "This sheet records an inside. Thicken Out still adds
    /// outside. Choose In to add on the other side." Said by
    /// [`Draft::turn_over`](crate::Draft::turn_over) and
    /// [`Draft::reverse_sheet`](crate::Draft::reverse_sheet) alone, one for a call, however few of the
    /// faces it turned; the body says nothing of it after. The entity is the region inside.
    InsideKept,
}

/// What a moved face left past the end of the face beside it ([`WarningKind::StoppedAtEnd`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LeftAtEnd {
    /// Stock that a cut through to the next face would take away.
    Stock,
    /// A gap that a move on to the next face would fill: the moved face stands over it as a lip.
    Gap,
}

/// What ends short ([`WarningKind::EndedShort`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Ended {
    /// The part as a whole: none of it reaches the end asked for, and this is as far as it
    /// goes.
    Part,
    /// A piece of the part (an arm), while the rest goes on to the end asked for. Read for a
    /// moved face from the result's vertices: a round top that comes up to the end between
    /// them is not seen.
    Arm,
    /// An opening (a hole or a slot): it closes there and is blind, while the part goes on.
    Opening,
}

/// Why a pick is not honoured ([`WarningKind::PickNotHonoured`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum NotHonoured {
    /// A setback asked along the pick (a blended edge) at `vertex`, which is no end of that
    /// edge: there is no corner of the edge there to set back (row `PF3034`).
    SetbackOffItsEdge {
        /// The vertex the setback names.
        vertex: VertexId,
    },
    /// A setback asked along the pick (a blended edge) at `vertex`, where its round only
    /// ends: no blended edges meet there, so there is no corner to set back (row `PF3126`;
    /// the pin refuses the blend, `PF1372`).
    SetbackAtRoundEnd {
        /// The vertex the setback names.
        vertex: VertexId,
    },
    /// A setback asked along the pick, an edge no ask blends, at `vertex` (`None`: at either
    /// end), where no corner reads it: a setback is read along a blended edge, or along the
    /// sharp edge of a turn of two rounds (row `PF3127`).
    SetbackOnEdgeNotBlended {
        /// The vertex the setback names, if it names one.
        vertex: Option<VertexId>,
    },
    /// The pick (a face) is asked to take the surface it already has: replacing it changes
    /// nothing (row `PF3129`).
    SurfaceUnchanged,
    /// The pick (a face asked open) is not opened: the shell's walls just meet, its cavity
    /// flat, a set of no volume, so the body less it is the body, returned as it was (row
    /// `PF3129`, research 74 §93).
    ShellWallsMeet,
    /// A shell's open face the cavity does not reach: the other faces' walls close it on the
    /// way (a ball's round a flat cut near its pole, a rib as thin as two walls). The face is as it was (row `PF7356`),
    /// and the body is the shell without this pick, with a full wall behind the face (row `PF11994`).
    ShellSealed,
    /// A shell's open face is as it was, and why is not known: the other faces' walls may have
    /// closed the cavity on the way ([`Self::ShellSealed`]), or the face may have been given a
    /// wall nobody asked for. Said where that wall cannot be told: a face on a net, whose offset
    /// is fitted afresh each time, or a wall that another face's may be (row `PF7356`). Where all of the face is known to
    /// be left, the body is the shell without this pick (row `PF11994`).
    ShellNotOpened,
    /// The pick (a face asked open) is not opened: the shell's whole cavity lies within the
    /// resolution of the axis of `face`, a wall whose size the wall leaves at most the
    /// resolution, so it is thinner than the resolution at every point and gone (the owner's
    /// 12-12 ruling: geometry under the resolution does not exist). The body is returned as
    /// it was (row `PF3289`).
    ShellCavityGone {
        /// The face whose collapsing size decides: the cavity is within the resolution of
        /// its axis.
        face: FaceId,
    },
    /// The pick (an asked edge) is taken away whole by a round of the same request that is
    /// wider than its faces and goes first, the round asked on `by` (`None` where no asked
    /// edge of that round shares with the pick a face it took away), and its own round adds
    /// nothing to the result: rounded alone and intersected with the rest, it takes nothing
    /// away, or only what is thinner than the resolution (row `PF3045`, the owner's 12-12
    /// ruling on a picked edge another round removes). Where its round still takes something
    /// away, that is built and nothing is said.
    TakenByRound {
        /// The asked edge whose round took the pick away.
        by: Option<EdgeId>,
    },
    /// The pick (a round asked alone to move) would go back at a radius under the resolution,
    /// zero or less included: no round is left, the edge it rounded is left sharp (row
    /// `PF3512`, the owner's 12-12 sub-resolution ruling; the pin refuses it, `Collapses`).
    RoundCollapses,
    /// The pick (a blend asked to keep its face's far edge,
    /// `EdgeOverflow::KeepEdges`) is rolled past that edge instead: no ball through the edge
    /// is taken by the outline there (none touches it, the arc of the one that does would
    /// reach the round's axis, or the ends of the edge are not ones it is built between; a spindle
    /// torus whose arc stays clear is kept, row `PF6105`), so the round rolls past it as under
    /// `RollPast` and the edge is gone (rows `PF5959`, `PF9129`, `PF9256`). Said whatever route built
    /// the blend, along a straight edge between planes, or nets, and an arc or circle between a plane
    /// square to its axis and a cylinder about it.
    /// Or a lone blend passes a wall's foot that runs along it at a slant, which no one section
    /// ends on, or a foot its typed angle does not end at, or one picked together with an edge
    /// that shares a corner with it, or in a request where one pick's cut reaches another's that
    /// would keep its foot, or that foot (row `PF7858`). Or a round of a request of several gives its
    /// outer far edge up to another pick there, or runs along a tangent chain (row `PF7336`).
    EdgeRolledPast,
    /// The pick (a round asked to end at `vertex` on the tangent plane of the face its wall
    /// stands on, `SurfaceExtension::Tangent`) ends there on that face carried on instead, as
    /// under `Follow` (row `PF6136`, Brett D120): the face's slope changes along the wall (a
    /// cone under a flat wall), and the ruled surface straight on from it is not built yet.
    EndFollowsFace {
        /// The vertex of the end.
        vertex: VertexId,
    },
    /// The pick (a blend that ends flat at `vertex`: a round on the tangent plane of the face there,
    /// `SurfaceExtension::Tangent`, or a chamfer at a level nose) and the picked edge past its other end
    /// `joint`: that plane still stands in the blend at `joint`, and ends nothing past it. The rule before
    /// D166 has it so, and takes more than the same edge without the turn; a blend asked to stop at its
    /// ends carries the plane on (#3729).
    EndPlaneDropped {
        /// The vertex the blend ends at on the plane.
        vertex: VertexId,
        /// The vertex past which the plane is dropped.
        joint: VertexId,
        /// How far behind the plane the blend's section reaches there.
        by: Mm,
    },
    /// As [`Self::EndFollowsFace`], but whether the round follows the face or that face was
    /// there under it already is not shown either way.
    EndNotVerified {
        /// The vertex of the end.
        vertex: VertexId,
    },
    /// The pick is a round made again after an edit beside it, and its body does not tell with
    /// which `SurfaceExtension` its end at `vertex` was made: more than one gives the end it had, and
    /// they part now. It went back with one choice for the whole round where one gives all its ends
    /// (row `PF9455`).
    EndChoiceNotTold {
        /// The vertex of the end.
        vertex: VertexId,
    },
    /// The distance asked along a face the pick (a lone chamfered edge) borders is longer than
    /// that face: the chamfer ends at the face's far edge `edge` instead, which stays where it
    /// is, and keeps its distance on the other face, so its slope is not the one the distances
    /// give (row `PF7858`, the owner's D134; rolled past it under `EdgeOverflow::RollPast`).
    DistanceStopsAtEdge {
        /// The far edge the chamfer ends at.
        edge: EdgeId,
    },
    /// A setback asked along the pick (a blended edge) at `vertex`, where its round runs on
    /// into another round of the same size and section with no corner between them (a join
    /// of one chain, smooth or ending on a cliff): there is no corner to set back (row
    /// `PF3149`; the pin refuses the blend, `CornerRefused`).
    SetbackAtJoin {
        /// The vertex the setback is read at.
        vertex: VertexId,
    },
    /// A setback asked along the pick (a blended edge) at `vertex`, where its round runs into
    /// a corner cylinder tighter than its ball and one patch bridges the arc (row `PF102`):
    /// the bridge is a closed form with no corner to set back (row `PF3149`; the pin refuses
    /// the blend, `CornerRefused`).
    SetbackAtBridge {
        /// The vertex the setback is read at.
        vertex: VertexId,
    },
    /// A setback asked along the pick (a blended edge, or the sharp edge of the turn) at
    /// `vertex`, a turn of two rounds asked swept (`TurnChoice::Swept`, or an edge's rule):
    /// the swept turn turns one ball about the sharp edge and has no corner to set back (row
    /// `PF3149`; the pin refuses the blend, `CornerRefused`). Under the default choice a
    /// setback at a turn is honoured: the turn goes to the setback fill.
    SetbackAtSweptTurn {
        /// The vertex the setback is read at.
        vertex: VertexId,
    },
    /// The pick (a face asked drafted) has no drafted surface under the draft asked, for
    /// `why`, decided from the face and the draft alone before anything is built; no other
    /// asked face meets it across an edge with no point proved a crease, so the rest is
    /// drafted as if it had not been asked (row `PF3130`). Where another asked face meets it
    /// smoothly (one wall), its loss would change that face's result, and the draft is refused
    /// instead.
    NotDrafted {
        /// Why the face has no drafted surface.
        why: Undrafted,
    },
    /// The pick (an asked round on one edge of a narrow flat, the round on the flat's other
    /// edge asked at another radius) is rounded at `built`, not at `asked`: the two picks are
    /// one corner, which holds one round, built at the larger of the two radii, that of the
    /// pick on `by` (the owner's 12-14 ruling, row `PF4027`). The flat goes with the round
    /// ([`Removal::Rounded`]).
    CornerAtLarger {
        /// The other asked edge of the flat, whose radius the corner's round is built at.
        by: EdgeId,
        /// The radius asked on the pick.
        asked: Mm,
        /// The radius the corner's round is built at.
        built: Mm,
    },
    /// The pick (a chamfered edge whose faces bend in the section, the section exactly a
    /// circle or a line) is chamfered at `built`, not at `asked`: the faces' curves hold no
    /// chamfer of the asked sizes (its line misses a face, or its feet fold), or the edge's
    /// chain takes its links' sizes on the straight section, so they are read on the straight
    /// section (the faces' tangents at the edge), as the pin reads them (row `PF3040`, docs/12
    /// `chamfer-section-straight-fallback`). Both sizes are measured as an ask on curves is:
    /// each distance the straight line from the edge to its foot on the face, the angle
    /// against `along`'s tangent at its foot, in the plane square to the edge at its middle
    /// (row `PF4823`).
    ChamferOnStraightSection {
        /// The face the first distance (and the angle) is measured on.
        along: FaceId,
        /// The sizes asked.
        asked: ChamferSize,
        /// The sizes the chamfer is built at, measured the same way.
        built: ChamferSize,
    },
    /// The pick (the vertex a filling and a cutting chamfer share, a flat face asked to close
    /// it) has no such face, for `why`: the corner is built with the fill first and the cut
    /// through it (row `PF7424`, Brett D127).
    FlatChamferCorner {
        /// Why the flat face does not fit.
        why: NoFlatCorner,
    },
    /// The pick (the vertex of a corner where three rounds and chamfers meet) is closed by one
    /// curved patch, and the rounds do not end on the chamfers: that takes the chamfers first
    /// there, and at another corner one of them has to go together with these rounds, so no
    /// order fits. The corner's shape is approximate, and the difference grows with the chamfer:
    /// beside rounds of 0.5, 0.0039 mm3 at a chamfer of 0.3 and 0.68 at 3 (rows `PF8825`,
    /// `PF9001`).
    RoundsNotOnChamfer,
}

/// Why no flat face closes the corner of a filling and a cutting chamfer
/// ([`NotHonoured::FlatChamferCorner`], row `PF7424`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum NoFlatCorner {
    /// The sharp edge at the corner is curved, or a face beside it is: a flat face would leave a
    /// strip between itself and the edge. A NURBS face counts as curved where the operation does
    /// not promote geometry ([`Settings::disable_geometry_promotion`]), flat or not.
    SharpEdgeBends,
    /// There is no room: a chamfer runs out before the two meet, or another edge or corner
    /// stands where the face would be.
    NoRoom,
    /// A chamfer's size changes along its edge.
    Varying,
    /// The two chamfers are not made in one pass: one of the corner, or one joined to it, also
    /// ends at another corner where fills and cuts meet, which is built the fill first, or leaves
    /// its face before its end.
    Passes,
    /// The two chamfers' surfaces do not bound a flat face in closed form there.
    Shape,
}

/// A chamfer's sizes a warning reports ([`NotHonoured::ChamferOnStraightSection`]), the first
/// along the warning's `along` face.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum ChamferSize {
    /// The straight distances from the edge to the feet, along `along` and along the other face.
    Distances {
        /// The distance along `along`.
        first: Mm,
        /// The distance along the other face.
        second: Mm,
    },
    /// The straight distance from the edge to the foot along `along`, and the chamfer's angle
    /// to `along`'s tangent there.
    DistanceAngle {
        /// The distance along `along`.
        distance: Mm,
        /// The angle.
        angle: Rad,
    },
}

/// A length a warning reports, in millimetres ([`NotHonoured::CornerAtLarger`]). Compared,
/// ordered and hashed by its bits ([`f64::total_cmp`]), so the warnings stay `Eq`, `Ord` and
/// `Hash`.
#[derive(Debug, Clone, Copy)]
pub struct Mm(f64);

impl Mm {
    /// The length `mm` millimetres.
    #[must_use]
    pub const fn new(mm: f64) -> Self {
        Self(mm)
    }

    /// The length in millimetres.
    #[must_use]
    pub const fn mm(self) -> f64 {
        self.0
    }
}

impl PartialEq for Mm {
    fn eq(&self, other: &Self) -> bool {
        self.0.total_cmp(&other.0).is_eq()
    }
}

impl Eq for Mm {}

impl PartialOrd for Mm {
    fn partial_cmp(&self, other: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Mm {
    fn cmp(&self, other: &Self) -> core::cmp::Ordering {
        self.0.total_cmp(&other.0)
    }
}

impl core::hash::Hash for Mm {
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        self.0.to_bits().hash(state);
    }
}

/// An angle a warning reports, in radians ([`ChamferSize::DistanceAngle`]). Compared, ordered
/// and hashed by its bits as [`Mm`] is.
#[derive(Debug, Clone, Copy)]
pub struct Rad(f64);

impl Rad {
    /// The angle `rad` radians.
    #[must_use]
    pub const fn new(rad: f64) -> Self {
        Self(rad)
    }

    /// The angle in radians.
    #[must_use]
    pub const fn rad(self) -> f64 {
        self.0
    }
}

impl PartialEq for Rad {
    fn eq(&self, other: &Self) -> bool {
        self.0.total_cmp(&other.0).is_eq()
    }
}

impl Eq for Rad {}

impl PartialOrd for Rad {
    fn partial_cmp(&self, other: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Rad {
    fn cmp(&self, other: &Self) -> core::cmp::Ordering {
        self.0.total_cmp(&other.0)
    }
}

impl core::hash::Hash for Rad {
    fn hash<H: core::hash::Hasher>(&self, state: &mut H) {
        self.0.to_bits().hash(state);
    }
}

/// Why a face asked drafted has no drafted surface ([`NotHonoured::NotDrafted`]); each is the
/// draft's refusal of that face asked alone, of the same name (`scx_local::DraftRefusal`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Undrafted {
    /// Not a plane, cylinder, cone or swept NURBS face (a sphere or a torus).
    NotPlaneOrCone,
    /// The planar face does not hold the pull.
    PlaneAcrossPull,
    /// The planar face is parallel to the neutral plane, or its hinge is not proved.
    PlaneParallelToNeutral,
    /// The planar face's hinge lies along the pull.
    HingeAlongPull,
    /// The angle is steeper than the planar face's hinge allows.
    AngleTooSteep,
    /// The cylinder's or cone's axis is not along the pull.
    AxisNotAlongPull,
    /// The neutral plane meets the cone's axis at or past its apex.
    NeutralPlanePastApex,
    /// The drafted cone's half-angle reaches a quarter turn.
    ConeCloses,
    /// The swept face's drafted wall folds over its heights.
    WallFolds,
}

/// How a feature left a result ([`Removed`]): thinner than the resolution (every way but
/// [`Removal::Rounded`]), or taken whole by a round asked across it ([`Removal::Rounded`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Removal {
    /// A wall between two voids, thinner than the resolution at every point, is opened: the
    /// voids are one (a pocket's tool whose top lies a hair under the plate's top). Also a
    /// lump on a solid's face, thinner than the resolution at every point, one strip with that
    /// face: it is left out, the face kept where it stands (a rod's bump a hair over a block's
    /// top, united; PF3958).
    Opened,
    /// A gap between two solids, thinner than the resolution at every point, is closed: the
    /// solids are one (two blocks a hair apart, united). Also a dent a subtraction would cut,
    /// thinner than the resolution where a tool's face crosses the solid's at a shallow angle
    /// (a pin's tilted cap dipping a hair under a block's face): the void it would leave is
    /// filled, the face left where it stood (PF3875).
    Closed,
    /// A face no wider than the edges either side of it reach is made one of them, the faces
    /// beside it meeting along it ([`WarningKind::LensDropped`],
    /// [`WarningKind::ChainedLensDropped`], [`WarningKind::StripDropped`], which name it). Also the neck a union's two solids would
    /// be joined through, thinner than the resolution where their walls overlap: its edges are
    /// made one point or line, and the solids meet there without being joined (PF3435,
    /// PF6251). Also the part of a round past a crease between two end faces, thinner than the
    /// resolution, that is left on the face before the crease
    /// ([`WarningKind::RailEndMoved`], PF7049).
    Collapsed,
    /// A narrow flat between two picked edges that are one corner, taken whole by the one
    /// round asked across that corner (a blend's rows `PF3962`, `PF4027`, `PF4029`), or by
    /// the one chamfer across it, set back from the flat's own edges (`PF4028`): the faces
    /// either side of it meet in the round or chamfer. Not thinner than the resolution: the
    /// blend takes it, and the result is exact, so the record's bound is 0 (it widens no
    /// [`Removed::bound`] sum).
    Rounded,
}

/// A feature an operation left out ([`Brep::removed`]): as thinner than the resolution, or
/// taken whole by a round ([`Removal::Rounded`]); how, over how much area, and how far that
/// may have moved the body's volume from the exact one. A transform of the whole body scales both
/// figures with it ([`Draft::transform`](crate::Draft::transform)).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Removed {
    /// How it was left out.
    pub how: Removal,
    /// An upper bound on its area, in mm²: of the faces either side of it, read on one. An
    /// estimate, no upper bound, where [`Removed::owed`] is [`Owed::RimStripWidth`] or
    /// [`Owed::LegacyRemoved`].
    pub area: f64,
    /// An upper bound on the volume it held or left (mm³): its area times the most its
    /// sides stood apart, at most the resolution (`area x resolution`, the ruling's (d)),
    /// more only where a collapse's edges reached further, or where the walls beside a film
    /// lean and carry it wider across its thickness than the face its area is read on
    /// (PF7541). 0 for [`Removal::Rounded`], whose
    /// result is exact.
    /// Where [`Removed::owed`] names a debt it is an estimate, no upper bound: nothing may be
    /// certified by it.
    pub bound: f64,
    /// The proof [`Removed::bound`] lacks; `None` where it is an upper bound (PF7597).
    /// [`Owed::FilmLocal`]: how far the film's faces part beside the area they share is not
    /// bounded; `area` is. [`Owed::RimStripWidth`]: `area` is an estimate too.
    /// [`Owed::LegacyRemoved`]: a file that did not say, so neither figure is known to be a bound.
    pub owed: Option<Owed>,
}

/// What one edge or vertex's records owe: every debt of its own record and (an edge's) its
/// uses' bounds, each once (row PF7569). The one reading [`sampled_warnings`], [`deferred`],
/// [`decided`] and the writers' provenance share (PF3480), so an export counts what the body's
/// warnings list.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Marks(pub Debts);

impl Marks {
    /// The marks of `e`: its own record's and its uses' bounds'.
    #[must_use]
    pub fn of_edge(e: crate::Edge<'_>) -> Self {
        let records = e
            .accuracy()
            .into_iter()
            .chain(e.uses().filter_map(crate::Use::bound));
        Self::of(records)
    }

    /// The marks of `v`: its own record's.
    #[must_use]
    pub fn of_vertex(v: crate::Vertex<'_>) -> Self {
        Self::of(v.accuracy())
    }

    fn of<'r>(records: impl IntoIterator<Item = &'r Recorded>) -> Self {
        records.into_iter().fold(Self::default(), Self::with_record)
    }

    fn with_record(self, r: &Recorded) -> Self {
        // most records owe nothing
        if r.basis.owes().is_none() {
            return self;
        }
        Self(self.0.with(r.basis.debts()))
    }

    /// One pass over a finished body's records. Each fin has exactly one matching
    /// use. Read the bounds in face order so an edge need not search its faces'
    /// loops. Keep one slot per edge only if a bound carries a mark.
    fn on_body(body: &Brep) -> impl Iterator<Item = (Entity, Self)> + '_ {
        let mut uses = Vec::new();
        for u in body.faces().flat_map(crate::Face::uses) {
            if let Some(r) = u.bound().filter(|r| r.basis.owes().is_some()) {
                if uses.is_empty() {
                    uses.resize(body.edge_slots(), Self::default());
                }
                if let Some(m) = uses.get_mut(u.record().edge.index()) {
                    *m = m.with_record(r);
                }
            }
        }
        let edges = body.edges().map(move |e| {
            let m = uses.get(e.id().index()).copied().unwrap_or_default();
            (
                Entity::Edge(e.id()),
                e.accuracy().map_or(m, |r| m.with_record(r)),
            )
        });
        edges.chain(
            body.vertices()
                .map(|v| (Entity::Vertex(v.id()), Self::of_vertex(v))),
        )
    }
}

/// One [`WarningKind::Sampled`] warning per edge or vertex of `body` and Sampled proof its
/// records owe (an edge's own, or a bound of one of its uses), in entity order ([`Marks`]). Empty when nothing in `body` is Sampled. An
/// operation that builds or carries Sampled records adds these to its [`Report`].
#[must_use]
pub fn sampled_warnings(body: &Brep) -> Vec<Warning> {
    let mut out: Vec<Warning> = Marks::on_body(body)
        .flat_map(|(entity, m)| m.0.sampled().map(move |owed| (entity, owed)))
        .map(|(entity, owed)| Warning {
            entity,
            kind: WarningKind::Sampled { owed },
        })
        .collect();
    out.sort();
    out
}

/// Each edge or vertex of `body` with each proof its records owe as skipped
/// ([`Basis::Deferred`]: an edge's own, or a bound of one of its uses; [`Marks`]), in entity
/// order: what a caller that ran under [`Proofs::Defer`] may prove later (research 99 §5).
/// A body built under [`Proofs::Prove`] owes one where an operation left a proof open and marked
/// what it is of, as a blend whose check of the finished body cannot tell a wall it grew from what lies
/// beside it, for want of budget or otherwise ([`Owed::CrossPairs`]). One whose records
/// owe other debts too is listed here and by [`sampled_warnings`] or [`decided`].
#[must_use]
pub fn deferred(body: &Brep) -> Vec<(Entity, Owed)> {
    let mut out: Vec<(Entity, Owed)> = Marks::on_body(body)
        .flat_map(|(entity, m)| m.0.deferred().map(move |owed| (entity, owed)))
        .collect();
    out.sort();
    out
}

/// Each edge or vertex of `body` with each site kind its records name as [`Basis::Decided`] (an
/// edge's own, or a bound of one of its uses), in entity order: what the sampled
/// arms of decision sites made or touched under [`Proofs::Sample`] (research 105 §5.2). Empty
/// for a body built under [`Proofs::Prove`] or [`Proofs::Defer`].
#[must_use]
pub fn decided(body: &Brep) -> Vec<(Entity, Owed)> {
    let mut out: Vec<(Entity, Owed)> = Marks::on_body(body)
        .flat_map(|(entity, m)| m.0.decided().map(move |owed| (entity, owed)))
        .collect();
    out.sort();
    out
}

/// One [`WarningKind::Decided`] warning per entity [`decided`] lists: a result a sampled
/// decision made is returned, never refused, and says so (the owner, 12-12: indicate, never
/// reject).
#[must_use]
pub fn decided_warnings(body: &Brep) -> Vec<Warning> {
    decided(body)
        .into_iter()
        .map(|(entity, owed)| Warning {
            entity,
            kind: WarningKind::Decided { owed },
        })
        .collect()
}

/// The record `r` with `sampled` joined to its basis ([`Basis::join`]) and its accuracy kept
/// (none is zero, which beside a debt states none, [`Recorded::stated`]): the record of an entity
/// a ported pin method built or a retry decided.
#[must_use]
pub fn owing(sampled: Basis, r: Option<&Recorded>) -> Arc<Recorded> {
    Arc::new(match r {
        Some(r) => Recorded {
            acc: r.acc,
            basis: sampled.join(r.basis),
        },
        None => Recorded {
            acc: Accuracy::ZERO,
            basis: sampled,
        },
    })
}

/// The record of an edge made of two on one curve and of the piece between them: the larger of
/// theirs, on the basis of both, and no less than `off`, how far the whole of it stands from its
/// faces. No certificate of a part is one of the whole, so none is kept as proved. `None` where
/// neither has one: the edge lies within the body's resolution, as they do.
#[must_use]
pub fn spanning(
    a: Option<&Arc<Recorded>>,
    b: Option<&Arc<Recorded>>,
    off: Length,
) -> Option<Arc<Recorded>> {
    let larger = crate::draft::larger(a, b)?;
    let acc = Accuracy::new(larger.acc.length().max(off))?;
    let basis = larger.basis.unproven().map_cert(|c| Cert {
        bound: c.bound.max(acc.length()),
        ..c
    });
    Some(Arc::new(Recorded { acc, basis }))
}

/// Writes `new` over the record in `slot`, the record of an entity an operation keeps (an
/// edge's or a vertex's accuracy, a use's bound), keeping any mark the old record carries (row
/// PF3475): a Sampled debt, a Deferred proof or a sampled decision ([`Basis::owes`]) is never
/// silently erased by a record measured or proved again. `new`'s accuracy is written with its
/// basis joined to the old one's ([`Basis::join`]); where `new` is `None` (exact, or within the
/// resolution) and the old record owes a proof, the old record stays. A slot that owes nothing
/// takes `new` as it is.
pub fn rewrite(slot: &mut Option<Arc<Recorded>>, new: Option<Arc<Recorded>>) {
    let Some(old) = slot
        .as_deref()
        .filter(|o| o.basis.owes().is_some())
        .copied()
    else {
        *slot = new;
        return;
    };
    if let Some(n) = new {
        let basis = n.basis.join(old.basis);
        *slot = Some(if basis == n.basis {
            n
        } else {
            Arc::new(Recorded { acc: n.acc, basis })
        });
    }
}

/// Whether a debt is of a use's pcurve alone: how far its image lies from the edge's curve. A
/// pcurve written afresh from the curve settles them, its own gap being found and recorded.
#[must_use]
pub const fn of_pcurve_gap(owed: Owed) -> bool {
    matches!(owed, Owed::PcurveEdgeGap | Owed::CurveOnSurface)
}

/// The record of an entity whose form is written afresh: `new`, the fresh form's own, and every
/// debt of `old` but the kinds the caller says are `settled`, which the fresh form no longer owes
/// (row PF8524). The length `old` states was the old form's: `new`'s stands, or none
/// ([`Recorded::stated`]) where `new` is `None`. Where the form is the same and only its record is made again, [`rewrite`] keeps the
/// length as well.
#[must_use]
pub fn afresh(
    old: Option<&Recorded>,
    new: Option<Arc<Recorded>>,
    settled: impl Fn(Owed) -> bool,
) -> Option<Arc<Recorded>> {
    let left = old.and_then(|o| o.basis.debts().less(settled).basis());
    let Some(left) = left else {
        return new;
    };
    match new {
        Some(n) if n.basis.join(left) == n.basis => Some(n),
        new => Some(owing(left, new.as_deref())),
    }
}

/// `loops`, whose pcurves were written afresh, each use owing what the uses of `was` on its edge in
/// its sense owed beside their old pcurve's gap ([`afresh`], [`of_pcurve_gap`]): for a caller that puts
/// loops on a face itself. A writer of a face the draft holds ([`Draft::write_pcurves`](
/// crate::Draft::write_pcurves) and its kin) does so on its own.
pub fn carry_debts(was: &[(EdgeId, Sense, Arc<Recorded>)], loops: &mut [LoopRecord]) {
    let of = |edge: EdgeId, sense: Sense| (edge, sense == Sense::Forward);
    let mut owing: BTreeMap<_, Vec<&Arc<Recorded>>> = BTreeMap::new();
    for (e, s, r) in was {
        if r.basis.owes().is_some() {
            owing.entry(of(*e, *s)).or_default().push(r);
        }
    }
    if owing.is_empty() {
        return;
    }
    for w in loops.iter_mut().flat_map(|l| &mut l.uses) {
        for r in owing.get(&of(w.edge, w.sense)).into_iter().flatten() {
            w.bound = afresh(Some(r), w.bound.take(), of_pcurve_gap);
        }
    }
}

/// A proof an operation owes for a retry it took ([`Scratch::owe`]), one it deferred under
/// [`Proofs::Defer`] where no record of the result would carry it ([`Cx::defer_at`]), or the
/// mark of a site whose sampled arm ran ([`Cx::fork_decision`], [`Cx::fork_bound`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Owing {
    /// The proof owed: [`Owed::PinRetry`] or [`Owed::ScxRetry`] for a retry; the skipped
    /// proof's kind for a deferral.
    pub owed: Owed,
    /// The entity of the result the retry made or decided, or whose proof was deferred, if one.
    pub at: Option<Entity>,
    /// What the note records: [`Basis::Sampled`] for a retry, [`Basis::Deferred`] for a
    /// deferral or a bound site's sampled arm, [`Basis::Decided`] for a decision site's.
    pub basis: Basis,
}

/// Where an operation's notes begin in a [`Scratch`] ([`Scratch::owed_mark`]): those still to
/// settle, and those nested operations settled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OwedMark {
    owed: usize,
    settled: usize,
    warned: usize,
}

/// Settles the notes made since `mark` ([`Scratch::owe`]) on `body`, the operation's result,
/// and gives its Sampled and Decided warnings ([`sampled_warnings`], [`decided_warnings`] of the
/// body after). A note on an edge or
/// vertex the body holds records it [`Basis::Sampled`](scx_num::cert::Basis::Sampled) owing the
/// note's proof, its accuracy kept (none is zero), where it owes nothing yet; one that owes a
/// proof already keeps it, as it owes more than the retry (one owed proof per entity, as the
/// boolean's imprint keeps one). A note on a face records on the first edge of its loops that
/// owes nothing (the face itself holds no record). A note that names no entity, a region or a
/// shell is the whole body's: it records on the body's first edge that
/// owes nothing, so a result with no report still carries it; only a body with no edge has it
/// as a [`WarningKind::Sampled`] warning on the outside region. A note whose face, edge or
/// vertex is gone (a later pass took it) records on no edge, as none but its own has to do with
/// it: it is kept at body level and warned of on the outside region (row PF1992).
///
/// Every Sampled and Decided note is also kept at body level ([`Brep::noted`]), with those
/// that operations run inside this one settled on their own results since `mark` (row PF3476):
/// one the body's records do not show is warned of on the outside region ([`marked`]).
///
/// Costs nothing where no retry ran. Where one did, the body's record table is copied once if
/// it shares it with another body.
pub fn settle(body: &mut Brep, scratch: &mut Scratch, mark: OwedMark) -> Vec<Warning> {
    let out = record_owed(body, scratch, mark).unwrap_or_default();
    let mut out = noted_marked(out, body);
    out.dedup();
    out
}

/// [`settle`]'s records alone, for an operation whose result has no report or that adds its
/// Sampled warnings only where a retry ran: `None` where no note was made since `mark` and no
/// operation run inside this one settled one (nothing is read), else the warnings of the
/// obligations left unplaced (empty otherwise): a note on a body with no edge, a deferral with
/// no entity left that owes nothing, or a deferral a decision joined over and could not place
/// again ([`Brep::owe`](crate::Brep)). The Sampled and Decided notes
/// nested operations settled since `mark` are added to the body's [`Brep::noted`].
pub fn record_owed(body: &mut Brep, scratch: &mut Scratch, mark: OwedMark) -> Option<Vec<Warning>> {
    recorded(body, scratch, mark, false)
}

/// Records on `face` of an operation's finished result, settled already, that it owes `owed` for a retry
/// more, as [`settle`] places a note there, and gives the warnings of it: each of the face's edges whose
/// own record owes it, or the outside region where every one owes another. It reads that face alone.
/// `pay` is told before each edge is read what that comes to.
///
/// # Errors
///
/// The one `pay` gives, which ends it: the result is then not to be used.
pub fn owe_on_face<E>(
    body: &mut Brep,
    scratch: &mut Scratch,
    face: FaceId,
    owed: Owed,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<Warning>, E> {
    let note = Basis::Sampled { owed };
    let mut edges = Vec::new();
    for u in body.face(face).into_iter().flat_map(crate::Face::uses) {
        // here, where the note is placed, and where it is read back
        pay(3)?;
        edges.push(u.record().edge);
    }
    scratch.settled.push(note);
    let placed = body.owe(Some(Entity::Face(face)), note).is_ok();
    let mut out = Vec::new();
    for e in edges {
        pay(0)?;
        let r = body.edge(e).and_then(crate::Edge::accuracy);
        if r.is_some_and(|r| r.basis.debts().sampled().any(|o| o == owed)) {
            out.push(Entity::Edge(e));
        }
    }
    if !placed || out.is_empty() {
        out.push(Entity::Region(RegionId::OUTSIDE));
    }
    out.sort();
    out.dedup();
    let kind = WarningKind::Sampled { owed };
    Ok(out
        .into_iter()
        .map(|entity| Warning { entity, kind })
        .collect())
}

/// [`record_owed`] for a maker's result, a body made from nothing: a Sampled or Decided note
/// that names no entity of it (none, a region or a shell: the whole body's) is kept at body
/// level ([`Brep::noted`], warned of by [`marked`]) and recorded on no edge. An edge's record
/// is read by the operations run on the body after (a fitted edge is one recording an
/// accuracy), and a note of the whole body, recorded on whichever edge owes nothing, would
/// change their route on that edge (row PF5491: a loft's `SurfaceHealth` on its bottom edge
/// sent a round on it down a fit's route, which refused). A note on a face, edge or vertex,
/// and a deferral, is recorded as [`record_owed`] records it.
pub fn note_owed(body: &mut Brep, scratch: &mut Scratch, mark: OwedMark) -> Option<Vec<Warning>> {
    recorded(body, scratch, mark, true)
}

/// Keeps at body level what the definition of a face of `body` rests on without proof
/// ([`scx_surface::Surface::rests_on`], row PF7215), and whether it was not kept yet: a surface an
/// operation made, copied or read back owes it wherever it goes.
fn note_definitions(body: &mut Brep) -> bool {
    let Some(owed) = body.faces().find_map(|f| f.surface().rests_on()) else {
        return false;
    };
    let note = Basis::Sampled { owed };
    let new = !body.noted().contains(&note);
    if new {
        body.note(note);
    }
    new
}

/// [`record_owed`], or [`note_owed`] where `whole_on_body`.
fn recorded(
    body: &mut Brep,
    scratch: &mut Scratch,
    mark: OwedMark,
    whole_on_body: bool,
) -> Option<Vec<Warning>> {
    let rests = note_definitions(body);
    let notes = scratch.take_pending(mark);
    let nested = scratch.settled.get(mark.settled..).unwrap_or_default();
    if notes.is_empty() && nested.is_empty() {
        return rests.then(Vec::new);
    }
    for &n in nested {
        body.note(n);
    }
    let mut out = Vec::new();
    for n in notes {
        let marks = matches!(n.basis, Basis::Sampled { .. } | Basis::Decided { .. });
        if marks {
            scratch.settled.push(n.basis);
        }
        let whole = matches!(n.at, None | Some(Entity::Region(_) | Entity::Shell(_)));
        // recorded on an edge it would change how later operations read that edge
        let on_body = whole_on_body || n.owed == Owed::LegacyPole;
        if on_body && whole && marks {
            body.note(n.basis);
            continue;
        }
        // the obligation left unplaced: the note's own, or a deferral its decision displaced
        if let Err(left) = body.owe(n.at, n.basis) {
            // each by how it is owed, never by the note's own kind (row PF7569)
            let debts = left.debts();
            let decided = debts.decided().map(|owed| WarningKind::Decided { owed });
            let sampled = debts.sampled().map(|owed| WarningKind::Sampled { owed });
            let deferred = debts.deferred().map(|owed| WarningKind::Deferred { owed });
            out.extend(decided.chain(sampled).chain(deferred).map(|kind| Warning {
                entity: Entity::Region(RegionId::OUTSIDE),
                kind,
            }));
        }
    }
    Some(out)
}

/// A result that is right but the caller may want to know of.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Warning {
    /// The entity concerned.
    pub entity: Entity,
    /// What happened.
    pub kind: WarningKind,
}

/// An entity whose accuracy grew. Lost accuracy is never a failure (01 §5.2).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Raise {
    /// The entity.
    pub entity: Entity,
    /// Its accuracy before.
    pub before: Accuracy,
    /// Its accuracy after.
    pub after: Accuracy,
}

/// An item an operation dropped, in a mode that skips failed items.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Skipped<C> {
    /// The item's index.
    pub item: usize,
    /// The round of the skip fixpoint that dropped it.
    pub round: u32,
    /// Why.
    pub cause: C,
}

/// A face an operation used up on its way: where it closed, and what met over it.
#[derive(Debug, Clone, PartialEq)]
pub struct UsedUp {
    /// The face, one of the operand.
    pub face: FaceId,
    /// Where it closed: the middle of the edge, or the vertex, its last edges ran into.
    pub at: [Mm; 3],
    /// The faces that met there: two along an edge, more at a vertex, none where not known.
    pub met: Vec<FaceId>,
    /// How far the face was itself asked to go, away from the material (into it where
    /// negative). `None` for a face nothing was asked of, and for one that goes along with the
    /// face that closed, whatever was asked of it: a blind hole's floor when its round wall comes to
    /// its axis.
    pub asked: Option<Mm>,
}

/// One event on an operation's way: the faces that closed at one distance and touch each other.
/// The step that closes them states it ([`Report::closed`]); the operation's public entry says
/// it, once ([`Done::say_used_up`], row `PF7500`).
#[derive(Debug, Clone, PartialEq)]
pub struct Closure {
    /// The faces, in id order; a round wall that closes on its axis before the ends that go with it.
    pub faces: Vec<UsedUp>,
    /// How far the operation had gone. `None` where no closed form gives it.
    pub after: Option<Mm>,
}

impl Closure {
    /// The faces `used` of `body`, each with how far the operation had gone when it closed, as
    /// events: one for each set of them that touch, at an edge or a vertex, and close within
    /// `tol` of the first of the set.
    #[must_use]
    pub fn events(body: &Brep, mut used: Vec<(UsedUp, f64)>, tol: f64) -> Vec<Self> {
        used.sort_by(|a, b| a.1.total_cmp(&b.1).then(a.0.face.cmp(&b.0.face)));
        let mut sets: Vec<(BTreeSet<VertexId>, f64, Vec<UsedUp>)> = Vec::new();
        for (u, after) in used {
            let mut on: BTreeSet<VertexId> = body
                .face(u.face)
                .into_iter()
                .flat_map(crate::Face::uses)
                .flat_map(|x| [x.edge().start().id(), x.edge().end().id()])
                .collect();
            let mut first = after;
            let mut faces = vec![u];
            let (touch, rest): (Vec<_>, Vec<_>) = sets
                .into_iter()
                .partition(|(v, t, _)| after - t <= tol && !v.is_disjoint(&on));
            sets = rest;
            for (v, t, s) in touch {
                on.extend(v);
                first = first.min(t);
                faces.extend(s);
            }
            faces.sort_by_key(|u| u.face);
            sets.push((on, first, faces));
        }
        sets.sort_by(|a, b| {
            let face = |s: &[UsedUp]| s.first().map(|u| u.face);
            a.1.total_cmp(&b.1).then(face(&a.2).cmp(&face(&b.2)))
        });
        sets.into_iter()
            .map(|(_, after, faces)| Self {
                faces,
                after: Some(Mm::new(after)),
            })
            .collect()
    }

    /// `closed`, what a step used up of the body the steps `before` it made, by the faces of
    /// the body they were all given: `both` is the history of them and the step.
    ///
    /// A face can be a piece of one there, by a new id or by the old one. The whole is used up
    /// only when no piece of it is left, once, however many of `closed` its pieces are in: with
    /// the last of them. Where a piece went untold, or at no told distance, neither is the
    /// distance the whole closed at.
    ///
    /// Faces whose last pieces are in one of `closed` are one event, where each closed within
    /// `tol` of the first of the event. The events are in the order they closed, those at no
    /// told distance after the others.
    ///
    /// A face that met over it is named where it has one source, and left out where it has not.
    fn of_input(
        closed: &[Self],
        before: &EntityChanges<FaceId>,
        both: &EntityChanges<FaceId>,
        tol: f64,
    ) -> Vec<Self> {
        let source = |f: FaceId| match before.origins(f).map(crate::Origins::as_slice) {
            None => Some(f),
            Some(&[Origin::Face(g)]) => Some(g),
            Some(_) => None,
        };
        let after = |i: usize| closed.get(i).and_then(|c| c.after).map(Mm::mm);
        let mut wholes: BTreeMap<FaceId, Vec<(usize, &UsedUp)>> = BTreeMap::new();
        for (i, c) in closed.iter().enumerate() {
            for u in &c.faces {
                if let Some(f) = source(u.face).filter(|&f| both.kept(f).is_empty()) {
                    wholes.entry(f).or_default().push((i, u));
                }
            }
        }
        // Each whole face with its last piece, how far that was, and those of `closed` it went in.
        let mut lost: Vec<(Option<f64>, UsedUp, BTreeSet<usize>)> = Vec::new();
        for (face, pieces) in wholes {
            let at = |i: usize| after(i).unwrap_or(f64::INFINITY);
            let Some((i, u)) = pieces
                .iter()
                .copied()
                .reduce(|a, b| if at(b.0) > at(a.0) { b } else { a })
            else {
                continue;
            };
            let told = |p: &FaceId| pieces.iter().any(|(_, u)| u.face == *p);
            let last = after(i).filter(|_| before.kept(face).iter().all(told));
            let closes = |i: &usize| match (last, after(*i)) {
                (Some(last), Some(t)) => last - t <= tol,
                (None, None) => true,
                _ => false,
            };
            let on = pieces.iter().map(|p| p.0).filter(closes).collect();
            let mut met: Vec<FaceId> = Vec::new();
            for f in u.met.iter().filter_map(|&f| source(f)) {
                if !met.contains(&f) {
                    met.push(f);
                }
            }
            let whole = UsedUp {
                face,
                met,
                ..u.clone()
            };
            lost.push((last, whole, on));
        }
        // `None` stands last, as a distance beyond every other.
        let order = |a: Option<f64>, b: Option<f64>| {
            let far = |t: Option<f64>| t.unwrap_or(f64::INFINITY);
            far(a).total_cmp(&far(b))
        };
        lost.sort_by(|a, b| order(a.0, b.0).then(a.1.face.cmp(&b.1.face)));
        let mut events: Vec<(BTreeSet<usize>, Self)> = Vec::new();
        for (last, whole, mut on) in lost {
            let mut event = Self {
                faces: vec![whole],
                after: last.map(Mm::new),
            };
            // The faces come in the order they closed, so the first of an event bounds them all.
            let near = |first: Option<Mm>| match (last, first) {
                (Some(last), Some(first)) => last - first.mm() <= tol,
                (None, None) => true,
                _ => false,
            };
            let (touch, rest): (Vec<_>, Vec<_>) = events
                .into_iter()
                .partition(|(s, e)| near(e.after) && !s.is_disjoint(&on));
            events = rest;
            for (s, e) in touch {
                on.extend(s);
                if order(e.after.map(Mm::mm), event.after.map(Mm::mm)).is_lt() {
                    event.after = e.after;
                }
                event.faces.extend(e.faces);
            }
            event.faces.sort_by_key(|u| u.face);
            events.push((on, event));
        }
        let mut events: Vec<Self> = events.into_iter().map(|(_, e)| e).collect();
        events.sort_by(|a, b| {
            let face = |e: &Self| e.faces.first().map(|u| u.face);
            order(a.after.map(Mm::mm), b.after.map(Mm::mm)).then(face(a).cmp(&face(b)))
        });
        events
    }
}

/// The plane of face `f` of `body`: a point of it, and its normal out of the material. `None`
/// for a face that is no plane, or has no material on just one side.
fn outward(body: &Brep, f: FaceId) -> Option<(Vec3, Vec3)> {
    let (o, n) = body.face(f)?.outward_flat()?;
    Some((o.to_vec(), n))
}

/// How far `at` stands over the plane through `o` square to `n`.
fn over(at: [Mm; 3], o: Vec3, n: Vec3) -> f64 {
    let [x, y, z] = at.map(Mm::mm);
    (Vec3::new(x, y, z) - o).dot(n)
}

/// What an operation says about its result besides the body.
#[derive(Debug, Clone, PartialEq)]
pub struct Report<C> {
    /// Warnings, in entity then kind order.
    pub warnings: Vec<Warning>,
    /// Dropped items, in item then round order.
    pub skipped: Vec<Skipped<C>>,
    /// Accuracy raises, in entity order.
    pub raised: Vec<Raise>,
    /// The budget used, in deterministic units. Not a budget that suffices: a part of the
    /// operation may be granted only its share of what is left, so the same operation given this
    /// many units can end out of budget, or owe a proof ([`deferred`]) that this one made.
    pub work: u64,
    /// The faces used up on the way and not yet said, in the order they closed: for the
    /// operation that is made of these steps, which says them or, where the faces are of a body
    /// its caller never saw, leaves them. No warning, and no part of [`Report::is_clean`].
    pub closed: Vec<Closure>,
    /// The faces beside a moved one, ids of the body given and in their order, at which it was not told whether they end
    /// on the way with something left past them, so that the choice asked for there may not have been kept
    /// (`scx_local::PastEnd`). At many of them nothing is left. [`WarningKind::EndNotDecided`] names the moved faces concerned.
    pub unread: Vec<FaceId>,
}

impl<C> Report<C> {
    /// A report of `work` units with nothing to say.
    #[must_use]
    pub const fn empty(work: u64) -> Self {
        Self {
            warnings: Vec::new(),
            skipped: Vec::new(),
            raised: Vec::new(),
            work,
            closed: Vec::new(),
            unread: Vec::new(),
        }
    }

    /// A report of the given parts in canonical order: whatever order they were found in.
    /// Equal keys keep their given order.
    #[must_use]
    pub fn new(
        mut warnings: Vec<Warning>,
        mut skipped: Vec<Skipped<C>>,
        mut raised: Vec<Raise>,
        work: u64,
    ) -> Self {
        warnings.sort();
        skipped.sort_by_key(|s| (s.item, s.round));
        raised.sort_by_key(|r| r.entity);
        Self {
            warnings,
            skipped,
            raised,
            work,
            closed: Vec::new(),
            unread: Vec::new(),
        }
    }

    /// This report and then `next`'s, for an operation made of steps: every warning, skip and
    /// raise of both is kept (warnings in canonical order, repeats once), the work summed. A
    /// step's report is composed this way, never rebuilt from its work alone, so what a step
    /// says (a feature removed under the resolution, a pick not honoured) reaches the caller
    /// (row `PF3482`). A step of another kind is retyped first ([`Report::kind`]).
    #[must_use]
    pub fn then(mut self, next: Self) -> Self {
        self.extend(next);
        self
    }

    /// [`Report::then`] in place: `next`'s warnings, skips, raises and work added to this one's.
    pub fn extend(&mut self, next: Self) {
        self.warnings.extend(next.warnings);
        self.warnings.sort();
        self.warnings.dedup();
        self.skipped.extend(next.skipped);
        self.skipped.sort_by_key(|s| (s.item, s.round));
        self.raised.extend(next.raised);
        self.raised.sort_by_key(|r| r.entity);
        self.work = self.work.saturating_add(next.work);
        self.closed.extend(next.closed);
    }

    /// This report with `work` more units of work (a step that has nothing else to say).
    #[must_use]
    pub const fn plus_work(mut self, work: u64) -> Self {
        self.work = self.work.saturating_add(work);
        self
    }

    /// Whether the operation had nothing to report besides its work.
    #[must_use]
    pub fn is_clean(&self) -> bool {
        self.warnings.is_empty() && self.skipped.is_empty() && self.raised.is_empty()
    }
}

/// `warnings` of one part, on what each one's entity became in the union with `changes`: the
/// union's operand 0 (`None`), or the operand given, `out` its result. One on a face, an edge or a
/// vertex that did not reach the result is dropped with it; one on a region or a shell the
/// result does not have under that id is the whole body's, on the outside region.
#[must_use]
pub fn carried(
    warnings: &[Warning],
    from: Option<Operand>,
    changes: &Changes,
    out: &Brep,
) -> Vec<Warning> {
    fn became<I: Tracked>(k: &EntityChanges<I>, id: I, from: Option<Operand>) -> Vec<Entity> {
        let Some(from) = from else {
            return k.kept(id).into_iter().map(Into::into).collect();
        };
        let on = |c: &&crate::Coincidence<I>| c.operand == from && c.entity == id;
        let onto = k.coincident.iter().filter(on).map(|c| c.onto);
        let became = k.from_operand(from, id).chain(onto);
        let mut out: Vec<Entity> = became.map(Into::into).collect();
        out.sort_unstable();
        out.dedup();
        out
    }
    warnings
        .iter()
        .flat_map(|w| {
            let to = match w.entity {
                Entity::Face(f) => became(&changes.faces, f, from),
                Entity::Edge(e) => became(&changes.edges, e, from),
                Entity::Vertex(v) => became(&changes.vertices, v, from),
                Entity::Region(r) if from.is_none() && out.region(r).is_some() => vec![w.entity],
                Entity::Shell(s) if from.is_none() && out.shell(s).is_some() => vec![w.entity],
                Entity::Region(_) | Entity::Shell(_) => vec![Entity::Region(RegionId::OUTSIDE)],
            };
            to.into_iter().map(|entity| Warning {
                entity,
                kind: w.kind,
            })
        })
        .collect()
}

/// Where the entities of one part went in a union, as [`carried`] tells it of each warning, with
/// the union's history read once for all that is asked.
#[derive(Debug)]
pub struct Became<'a> {
    out: &'a Brep,
    went: Went,
}

/// What [`Became`] reads of a history: the edited body's own entities, or an operand's.
#[derive(Debug)]
enum Went {
    Own(KeptIndex<FaceId>, KeptIndex<EdgeId>, KeptIndex<VertexId>),
    Operand(BTreeMap<Entity, BTreeSet<Entity>>),
}

impl<'a> Became<'a> {
    /// The history `changes` of a union with the result `out`, for the entities of its operand 0
    /// (`None`), or of the operand given. `charge` is asked for each entry before it is read.
    ///
    /// # Errors
    ///
    /// The first `charge` gives.
    pub fn read<E>(
        from: Option<Operand>,
        changes: &Changes,
        out: &'a Brep,
        mut charge: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        fn kind<I: Tracked, E>(
            k: &EntityChanges<I>,
            from: Operand,
            to: &mut BTreeMap<Entity, BTreeSet<Entity>>,
            charge: &mut impl FnMut(usize) -> Result<(), E>,
        ) -> Result<(), E> {
            let mut goes = |o: &Origin, y: I| {
                // a new edge or vertex can come of a face too: a face went where faces are
                if let Origin::Operand(k, e) = *o
                    && k == from
                    && I::of(e).is_some()
                {
                    to.entry(e).or_default().insert(y.into());
                }
            };
            for (y, origins) in &k.created {
                charge(1)?;
                for o in origins {
                    charge(1)?;
                    goes(o, *y);
                }
            }
            for m in &k.merged {
                charge(1)?;
                for o in &m.taken {
                    charge(1)?;
                    goes(o, m.survivor);
                }
            }
            for c in &k.coincident {
                charge(1)?;
                goes(&Origin::Operand(c.operand, c.entity.into()), c.onto);
            }
            Ok(())
        }
        let went = if let Some(from) = from {
            let mut to = BTreeMap::new();
            kind(&changes.faces, from, &mut to, &mut charge)?;
            kind(&changes.edges, from, &mut to, &mut charge)?;
            kind(&changes.vertices, from, &mut to, &mut charge)?;
            Went::Operand(to)
        } else {
            Went::Own(
                changes.faces.kept_index(&mut charge)?,
                changes.edges.kept_index(&mut charge)?,
                changes.vertices.kept_index(&mut charge)?,
            )
        };
        Ok(Self { out, went })
    }

    /// What `entity` became, of its own kind: nothing where it did not reach the result. `charge` is
    /// asked for the lookup, then for each target before it is taken.
    ///
    /// # Errors
    ///
    /// The first `charge` gives.
    pub fn of<E>(
        &self,
        entity: Entity,
        mut charge: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Vec<Entity>, E> {
        fn paid<I: Into<Entity>, E>(
            to: impl Iterator<Item = I>,
            mut charge: impl FnMut(usize) -> Result<(), E>,
        ) -> Result<Vec<Entity>, E> {
            to.map(|y| charge(1).map(|()| y.into())).collect()
        }
        charge(1)?;
        let own = matches!(self.went, Went::Own(..));
        let whole = match entity {
            Entity::Region(r) => Some(own && self.out.region(r).is_some()),
            Entity::Shell(s) => Some(own && self.out.shell(s).is_some()),
            Entity::Face(_) | Entity::Edge(_) | Entity::Vertex(_) => None,
        };
        if let Some(there) = whole {
            let outside = Entity::Region(RegionId::OUTSIDE);
            let to = if there { entity } else { outside };
            return paid(core::iter::once(to), charge);
        }
        match (entity, &self.went) {
            (Entity::Face(f), Went::Own(k, _, _)) => paid(k.of(f), charge),
            (Entity::Edge(e), Went::Own(_, k, _)) => paid(k.of(e), charge),
            (Entity::Vertex(v), Went::Own(_, _, k)) => paid(k.of(v), charge),
            (_, Went::Operand(to)) => paid(to.get(&entity).into_iter().flatten().copied(), charge),
            (Entity::Region(_) | Entity::Shell(_), Went::Own(..)) => Ok(Vec::new()),
        }
    }
}

/// A finished operation.
#[derive(Debug, Clone)]
pub struct Done<C> {
    /// The new body; the next operation reads `&done.body`.
    pub body: Brep,
    /// What the operation changed.
    pub changes: Changes,
    /// What it says besides.
    pub report: Report<C>,
}

/// A place on the finished body, with the vertex there or the first of the edge's.
type Met = ([Mm; 3], Option<VertexId>);

/// A caller's stop, asked now and once in each block of a search that has no other end.
struct Blocks<'a, E> {
    ask: &'a mut dyn FnMut() -> Result<(), E>,
    left: usize,
}

impl<E> Blocks<'_, E> {
    /// The steps of a search between two polls: tens of microseconds.
    const LONG: usize = 256;

    fn ask(&mut self) -> Result<(), E> {
        self.left = Self::LONG;
        (self.ask)()
    }

    fn step(&mut self) -> Result<(), E> {
        if self.left == 0 {
            self.ask()?;
        }
        self.left -= 1;
        Ok(())
    }
}

impl<C> Done<C> {
    /// A finished operation. Its report's Sampled and Decided warnings on edges and vertices
    /// are made the ones `body`'s records give ([`marked`]): every Sampled or Decided record
    /// the result holds, built or carried, is returned as a warning, never left to the record
    /// alone (the owner, 12-12: a sampled result is indicated, never rejected; row PF3740).
    ///
    /// Its [`Pinched`](WarningKind::Pinched) warnings are settled on `body`: one a step gave is
    /// kept, under the vertex's id here, only where `body` still touches itself at the place the
    /// step named. After a step that moved the body, ask again with [`Done::say_pinched`].
    #[must_use]
    pub fn new(mut body: Brep, changes: Changes, mut report: Report<C>) -> Self {
        report.warnings = noted_marked(core::mem::take(&mut report.warnings), &mut body);
        crate::pinch::settle(&mut report.warnings, &body);
        Self {
            body,
            changes,
            report,
        }
    }

    /// Says each vertex at which the body touches itself alone ([`WarningKind::Pinched`]) and none
    /// of `operands`, the bodies the caller gave, did: for the end of an operation that joins or
    /// cuts bodies (row `PF8581`). An operand's touch is known by its place: within the larger of the
    /// two vertices' accuracies (the resolution at the least), in at least as many pieces. Asked again
    /// on one result with the same operands it says the same, never twice.
    #[must_use]
    pub fn say_pinched(mut self, operands: &[&Brep]) -> Self {
        crate::pinch::say(&mut self.report.warnings, &self.body, operands);
        self
    }

    /// [`Done::say_pinched`] on the caller's account: `charge` is asked for each body's vertex and
    /// edge slots before its walk, and for one before each of the result's touches is held against one
    /// of the operands', so that a budget and a stop end it between any two. The operands are walked
    /// only where the result touches itself.
    ///
    /// # Errors
    ///
    /// The first `charge` gives.
    pub fn say_pinched_charged<E>(
        mut self,
        operands: &[&Brep],
        charge: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        crate::pinch::say_charged(&mut self.report.warnings, &self.body, operands, charge)?;
        Ok(self)
    }

    /// This result and then `next`, an operation on this one's body, as one: `next`'s body,
    /// the changes composed ([`Changes::then`], operands kept) and the reports composed
    /// ([`Report::then`]), so no step's warning is lost on the way (row `PF3482`). A step of
    /// another kind is retyped first ([`Done::kind`]). A [`Pinched`](WarningKind::Pinched) warning is
    /// kept by its place, so one of this result is lost where `next` moved the body
    /// ([`Done::say_pinched`] asks anew). What `next` used up is stated by the
    /// faces of the body this one was given, each whole face once (row `PF7500`).
    #[must_use]
    pub fn then(self, mut next: Self) -> Self {
        let closed = core::mem::take(&mut next.report.closed);
        let before = (!closed.is_empty()).then(|| self.changes.faces.clone());
        let changes = self.changes.then(next.changes, &next.body, |o| o);
        if let Some(before) = before {
            let zone = next.body.resolution().zone().mm();
            next.report.closed = Closure::of_input(&closed, &before, &changes.faces, zone);
        }
        Self::new(next.body, changes, self.report.then(next.report))
    }

    /// Says each separate piece of `body`, the operand, that went whole with a face of
    /// `picked` moved ([`PieceGone`](WarningKind::PieceGone)), and strikes its faces from what
    /// was used up.
    fn say_pieces_gone<E>(
        &mut self,
        body: &Brep,
        picked: &[FaceId],
        poll: &mut Blocks<'_, E>,
    ) -> Result<(), E> {
        if body.lumps().nth(1).is_none() {
            return Ok(());
        }
        for lump in body.lumps().filter_map(|l| body.region(l)) {
            let mut faces = BTreeSet::new();
            for (f, _) in lump.shells().flat_map(super::Shell::faces) {
                poll.step()?;
                faces.insert(f.id());
            }
            let Some(&first) = picked.iter().filter(|f| faces.contains(f)).min() else {
                continue;
            };
            let gone = |&f: &FaceId| self.changes.faces.kept(f).is_empty();
            if !faces.iter().all(gone) {
                continue;
            }
            let boxes = faces.iter().filter_map(|&f| body.face(f)?.bounding_box());
            let Some(over) = boxes.reduce(scx_num::extent3d::Extent3d::union) else {
                continue;
            };
            let (lo, hi) = (over.min(), over.max());
            self.report.warnings.push(Warning {
                entity: Entity::Face(first),
                kind: WarningKind::PieceGone {
                    at: [lo.x + hi.x, lo.y + hi.y, lo.z + hi.z].map(|x| Mm::new(0.5 * x)),
                    faces: faces.len(),
                },
            });
            for c in &mut self.report.closed {
                c.faces.retain(|u| !faces.contains(&u.face));
            }
        }
        Ok(())
    }

    /// Says the faces used up on the way from `body`, the operand ([`Report::closed`]), and
    /// takes them off the report: one warning for each event, for an operation's public entry,
    /// once. It is shown where the faces that met over the lost one meet now ([`Self::meet`]),
    /// as the rest of the move may have carried that place on; where they are one face now, or
    /// no longer meet, where the face closed.
    ///
    /// A face that was itself asked to go somewhere, where the finished body does not come to
    /// the plane asked for, is [`EndedShort`](WarningKind::EndedShort). Any other event is
    /// [`FaceUsedUp`](WarningKind::FaceUsedUp), naming its first face. A face that is none of
    /// `body`'s is not named. A separate piece of `body` that went whole with one of the faces
    /// `picked` is [`PieceGone`](WarningKind::PieceGone), and none of its faces is said.
    ///
    /// Each event looks through the finished body's edges. `poll`, the caller's stop, is asked at
    /// each event and at every [`Blocks::LONG`] steps of a search.
    ///
    /// # Errors
    ///
    /// What `poll` answers.
    pub fn say_used_up<E>(
        mut self,
        body: &Brep,
        picked: &[FaceId],
        mut poll: impl FnMut() -> Result<(), E>,
    ) -> Result<Self, E> {
        let poll = &mut Blocks {
            ask: &mut poll,
            left: 0,
        };
        self.say_pieces_gone(body, picked, poll)?;
        let zone = self.body.resolution().zone().mm();
        for c in core::mem::take(&mut self.report.closed) {
            poll.ask()?;
            let faces: Vec<&UsedUp> = c
                .faces
                .iter()
                .filter(|u| body.face(u.face).is_some())
                .collect();
            let mut short = None;
            for u in &faces {
                short = self.ended_short(u, body, zone, poll)?;
                if short.is_some() {
                    break;
                }
            }
            let Some(first) = faces.first() else { continue };
            let warning = if let Some(short) = short {
                short
            } else {
                let at = self
                    .meet_polled(first, poll)?
                    .map_or(first.at, |(at, _)| at);
                let clear = outward(body, first.face).map(|(o, n)| {
                    let asked = first.asked.map_or(0.0, Mm::mm);
                    Mm::new((over(at, o, n) - asked).abs())
                });
                Warning {
                    entity: Entity::Face(first.face),
                    kind: WarningKind::FaceUsedUp {
                        at,
                        after: c.after,
                        clear,
                        others: faces.len() - 1,
                    },
                }
            };
            self.report.warnings.push(warning);
        }
        self.report.warnings.sort();
        Ok(self)
    }

    /// The warning that the end asked of `u` is not reached: `None` where nothing was asked of
    /// it, or the faces that met over it meet on the plane asked for.
    fn ended_short<E>(
        &self,
        u: &UsedUp,
        body: &Brep,
        zone: f64,
        poll: &mut Blocks<'_, E>,
    ) -> Result<Option<Warning>, E> {
        let Some(asked) = u.asked.map(Mm::mm) else {
            return Ok(None);
        };
        let Some((o, n)) = outward(body, u.face) else {
            return Ok(None);
        };
        let (at, vertex) = self.meet_polled(u, poll)?.unwrap_or((u.at, None));
        let went = over(at, o, n);
        if (went - asked).abs() <= zone {
            return Ok(None);
        }
        // Past the plane asked for, the material goes on and what closed is an opening in it.
        let what = if went > asked {
            Ended::Opening
        } else if self.body.vertices().any(|v| {
            let p = v.point();
            over([p.x, p.y, p.z].map(Mm::new), o, n) >= asked - zone
        }) {
            Ended::Arm
        } else {
            Ended::Part
        };
        // Other faces of the ask may have carried the place back past where the face began:
        // then no length along the ask says how far it came.
        let reached = went * asked.signum();
        let within = (0.0..asked.abs()).contains(&reached);
        Ok(Some(Warning {
            entity: vertex.map_or(Entity::Region(RegionId::OUTSIDE), Entity::Vertex),
            kind: WarningKind::EndedShort {
                at,
                reached: within.then(|| Mm::new(reached)),
                asked: Mm::new(asked.abs()),
                lost: Some(u.face),
                what,
            },
        }))
    }

    /// Where the faces that met over `u` meet in the result, nearest to where it closed: a
    /// vertex of three or more of them, with its id, else the middle of an edge between two,
    /// with the first by id of its ends. The first by id of several as near. `None` where they
    /// no longer meet.
    #[must_use]
    pub fn meet(&self, u: &UsedUp) -> Option<Met> {
        let mut never = || Ok::<(), core::convert::Infallible>(());
        let poll = &mut Blocks {
            ask: &mut never,
            left: 0,
        };
        self.meet_polled(u, poll).unwrap_or_else(|e| match e {})
    }

    /// [`Self::meet`], asking `poll` in each block of edges.
    fn meet_polled<E>(&self, u: &UsedUp, poll: &mut Blocks<'_, E>) -> Result<Option<Met>, E> {
        let met: Vec<Vec<FaceId>> = u.met.iter().map(|&f| self.changes.faces.kept(f)).collect();
        // How many of `met` come together in `on`: those that went into one face are one, and
        // so are the pieces of one.
        let of = |on: &BTreeSet<FaceId>| {
            let faces = on.iter().filter(|f| met.iter().any(|m| m.contains(f)));
            let sources = met.iter().filter(|m| m.iter().any(|f| on.contains(f)));
            faces.count().min(sources.count())
        };
        let from = u.at.map(Mm::mm);
        let off = |p: Point3| -> f64 {
            [p.x, p.y, p.z]
                .iter()
                .zip(from)
                .map(|(x, y)| (x - y) * (x - y))
                .sum()
        };
        let place = |p: Point3| [p.x, p.y, p.z].map(Mm::new);
        let mut at: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
        let mut along = Vec::new();
        for e in self.body.edges() {
            poll.step()?;
            let on: BTreeSet<FaceId> = e.fins().map(|x| x.face).collect();
            let ends = [e.start().id(), e.end().id()];
            for v in ends.into_iter().filter(|_| met.len() > 2) {
                at.entry(v).or_default().extend(&on);
            }
            if of(&on) > 1
                && let Some(p) = e.middle()
            {
                along.push((off(p), place(p), e.start().id().min(e.end().id())));
            }
        }
        let corners = at
            .iter()
            .filter(|(_, on)| of(on) > 2)
            .filter_map(|(&v, _)| {
                let p = self.body.vertex(v)?.point();
                Some((off(p), place(p), v))
            });
        let nearest = |a: (f64, [Mm; 3], VertexId), b: (f64, [Mm; 3], VertexId)| {
            if b.0 < a.0 { b } else { a }
        };
        Ok(corners
            .reduce(nearest)
            .or_else(|| along.into_iter().reduce(nearest))
            .map(|(_, p, v)| (p, Some(v))))
    }

    /// Settles the notes made since `mark` ([`Scratch::owe`]) on the finished body, as
    /// [`record_owed`] does, and marks the report again ([`marked`]), for an operation that
    /// records a retry on a result already finished. Costs nothing where no note was made.
    pub fn settle(&mut self, scratch: &mut Scratch, mark: OwedMark) {
        if let Some(more) = record_owed(&mut self.body, scratch, mark) {
            let mut warnings = core::mem::take(&mut self.report.warnings);
            warnings.extend(more);
            warnings = noted_marked(warnings, &mut self.body);
            warnings.dedup();
            self.report.warnings = warnings;
        }
    }

    /// Notes on the finished body that the offsets of `faces` of `from` it was made with rest on a pole read
    /// by estimate, where one does ([`scx_surface::Surface::offset_rests_on`], row PF7215), and warns of it
    /// ([`marked`]): [`Cx::rest_on_poles`] for an operation that offsets the faces it is asked and no other.
    pub fn rest_on_poles_of(&mut self, from: &Brep, faces: impl IntoIterator<Item = FaceId>) {
        let owed = (faces.into_iter().filter_map(|f| from.face(f)))
            .find_map(|f| f.surface().offset_rests_on());
        let Some(note) = owed.map(|owed| Basis::Sampled { owed }) else {
            return;
        };
        if self.body.noted().contains(&note) {
            return;
        }
        self.body.note(note);
        let warnings = core::mem::take(&mut self.report.warnings);
        let mut warnings = marked(warnings, &self.body);
        warnings.dedup();
        self.report.warnings = warnings;
    }

    /// Adds `from`'s notes to the result's ([`Brep::note_all`]) and warns of those it did
    /// not have ([`marked`]): for an operation whose result reads a body it neither builds on
    /// nor takes as an operand (row PF3476). Costs nothing where `from` has no note.
    pub fn note_all(&mut self, from: &Brep) {
        if from.noted().iter().all(|n| self.body.noted().contains(n)) {
            return;
        }
        self.body.note_all(from);
        let warnings = core::mem::take(&mut self.report.warnings);
        let mut warnings = marked(warnings, &self.body);
        warnings.dedup();
        self.report.warnings = warnings;
    }
}

/// The kind of an operation that skips nothing: an uninhabited enum (`Offset`, `NoItems`), so
/// its reports have no [`Skipped`] item and are retyped freely ([`Report::kind`],
/// [`Done::kind`]) where one operation is made of another's steps.
pub trait NoSkips {
    /// No value exists.
    fn never<T>(self) -> T;
}

impl<C: NoSkips> Report<C> {
    /// This report as one of kind `D`, everything kept: `C` skips nothing.
    #[must_use]
    pub fn kind<D>(self) -> Report<D> {
        Report {
            warnings: self.warnings,
            skipped: self.skipped.into_iter().map(|s| s.cause.never()).collect(),
            raised: self.raised,
            work: self.work,
            closed: self.closed,
            unread: self.unread,
        }
    }
}

impl<C: NoSkips> Done<C> {
    /// This result as one of kind `D`, everything kept: `C` skips nothing.
    #[must_use]
    pub fn kind<D>(self) -> Done<D> {
        Done {
            body: self.body,
            changes: self.changes,
            report: self.report.kind(),
        }
    }
}

/// `warnings` with its [`WarningKind::Sampled`] and [`WarningKind::Decided`] warnings on edges
/// and vertices replaced by the ones `body`'s records give ([`sampled_warnings`],
/// [`decided_warnings`]), in entity then kind order. A warning of those kinds that names an
/// edge or vertex is only ever read off a body's records, so the result's own records decide:
/// one a step before the last read off its own body (whose ids the result may renumber) is
/// dropped, and a record no step reported (the Boolean's imprint, `NurbsEdgeFoot`) is added.
/// Each note of the body's [`Brep::noted`], and each Sampled or Decided warning given on the
/// outside region (a step's note it could place on no edge), that no edge or vertex record
/// shows (its entity cut away or rebuilt by a later operation, an operation run inside another,
/// or an entity owing another proof already) is one warning of its kind on the outside region,
/// so every sampled decision and retry that made the body is warned of once (row PF3476).
/// Warnings of other kinds, and those on faces, shells and other regions, are kept as given.
///
/// One pass over the body's edges and vertices and their records.
#[must_use]
pub fn marked(warnings: Vec<Warning>, body: &Brep) -> Vec<Warning> {
    let outside = Entity::Region(RegionId::OUTSIDE);
    // the body's notes, then those given at body level, each once: the kinds are few
    let mut notes: Vec<WarningKind> = Vec::new();
    let mut add = |k: WarningKind| {
        if !notes.contains(&k) {
            notes.push(k);
        }
    };
    for &n in body.noted() {
        match n {
            Basis::Sampled { owed } => add(WarningKind::Sampled { owed }),
            Basis::Decided { owed } => add(WarningKind::Decided { owed }),
            Basis::Measured
            | Basis::Certified(_)
            | Basis::Unproven(_)
            | Basis::Stated
            | Basis::Deferred { .. }
            | Basis::Several(_) => {}
        }
    }
    let mut out: Vec<Warning> = Vec::with_capacity(warnings.len());
    for w in warnings {
        let mark = matches!(
            w.kind,
            WarningKind::Sampled { .. } | WarningKind::Decided { .. }
        );
        if mark && w.entity == outside {
            add(w.kind);
        } else if !(mark && matches!(w.entity, Entity::Edge(_) | Entity::Vertex(_))) {
            out.push(w);
        }
    }
    for (entity, m) in Marks::on_body(body) {
        let sampled = m.0.sampled().map(|owed| WarningKind::Sampled { owed });
        let decided = m.0.decided().map(|owed| WarningKind::Decided { owed });
        for kind in sampled.chain(decided) {
            out.push(Warning { entity, kind });
            // shown on an entity: no body-level warning of its kind
            notes.retain(|&k| k != kind);
        }
    }
    out.extend(notes.into_iter().map(|kind| Warning {
        entity: outside,
        kind,
    }));
    out.sort();
    out
}

/// [`marked`], and every Sampled or Decided record the body's edges and vertices hold kept at
/// body level too ([`Brep::noted`]): a record a step wrote on its draft itself (the march's
/// decided sections, a retried trim's piece) is noted where the operation finishes, so a later
/// one that rebuilds or cuts away the entity still keeps it (row PF3476). The same pass.
fn noted_marked(warnings: Vec<Warning>, body: &mut Brep) -> Vec<Warning> {
    let out = marked(warnings, body);
    for w in &out {
        if matches!(w.entity, Entity::Edge(_) | Entity::Vertex(_)) {
            if let WarningKind::Sampled { owed } = w.kind {
                body.note(Basis::Sampled { owed });
            } else if let WarningKind::Decided { owed } = w.kind {
                body.note(Basis::Decided { owed });
            }
        }
    }
    out
}

/// Why a changing radius does not run along its edge's length
/// ([`WarningKind::LawByParameter`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum LawUnmapped {
    /// The edge's curve stands still at a point of the edge.
    NoSpeed,
    /// The table of its length did not settle within the refinement allowed.
    NotRefined,
}

impl<C> Outcome for Done<C> {
    fn body(&self) -> &Brep {
        &self.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.changes)
    }

    fn warnings(&self) -> Cow<'_, [Warning]> {
        Cow::Borrowed(&self.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.body
    }
}

/// What every operation's result gives, whatever its family: the body, what changed and the
/// body given up. One adapter for an app that chains results of every family; each family's
/// own type keeps its typed records (roles, regions, open edges) and its report beside.
///
/// [`Outcome::changes`] is against the body the operation was given. A result that made its
/// body from nothing (a maker, a loader) has no input, so every live entity in it is new:
/// it gives [`Changes::made`], built when asked (72 S6). A result that holds its changes
/// lends them, so asking costs nothing.
///
/// Object safe: an app may hold `&dyn Outcome` (or `Box<dyn Outcome>`, without
/// [`Outcome::into_body`]).
pub trait Outcome {
    /// The body.
    fn body(&self) -> &Brep;

    /// What the operation changed in the body it was given: borrowed where the result holds
    /// it, made ([`Changes::made`], every entity new) where the body was made from nothing.
    fn changes(&self) -> Cow<'_, Changes>;

    /// What the operation says of its result, in entity then kind order: each feature it
    /// left out as thinner than the resolution ([`WarningKind::FeatureRemoved`]), each pick
    /// it could not honour, and every Sampled or Decided record the body holds ([`marked`]).
    /// Borrowed where the result holds a report; read when asked where it does not (a maker's
    /// record of roles and the body's records). Required, not defaulted, so no result answers
    /// "nothing" by omission (row PF3350).
    fn warnings(&self) -> Cow<'_, [Warning]>;

    /// The body, given up.
    fn into_body(self) -> Brep
    where
        Self: Sized;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Draft, FaceId, VertexId};

    /// Read once, a union's history tells of every entity what [`carried`] tells of a warning on it.
    /// The reading asks for each entry, and what is asked after it, a late miss with the rest, reads
    /// no entry again (review 1381H): as many units as entries, at every count.
    #[test]
    fn a_unions_history_is_read_once_for_every_warning() {
        let doc = Document::default();
        let out = Draft::new().finish(&doc).map_err(|u| u.cause).unwrap().0;
        let id = FaceId::from_raw;
        let tool = Operand::from_raw(1);
        let theirs = |f: u32| Origin::Operand(tool, Entity::Face(id(f)));
        let changes = |n: u32| {
            let made = |f: u32, of: Vec<Origin>| (id(f), crate::Origins::new(of));
            let mut faces = EntityChanges {
                created: (0..n)
                    .map(|k| made(5000 + k, vec![Origin::Face(id(k)), theirs(k)]))
                    .collect(),
                removed: (0..n).map(id).collect(),
                merged: vec![crate::Merge {
                    survivor: id(4000),
                    absorbed: vec![id(4001)],
                    taken: vec![theirs(7), theirs(4002)],
                }],
                coincident: vec![crate::Coincidence {
                    operand: tool,
                    entity: id(8),
                    onto: id(4000),
                }],
                ..EntityChanges::default()
            };
            faces.created.push(made(9000, vec![theirs(3), theirs(4)]));
            Changes {
                faces,
                ..Changes::default()
            }
        };
        let on = |entity| Warning {
            entity,
            kind: WarningKind::Coincident,
        };
        let free = |_| Ok::<_, ()>(());
        for n in [10, 100, 1000] {
            let changes = changes(n);
            for from in [None, Some(tool)] {
                let mut asked = 0;
                let read = Became::read(from, &changes, &out, |k| {
                    asked += k;
                    Ok::<_, ()>(())
                });
                let read = read.unwrap();
                // two origins each and the entry itself, and the few beside them
                assert!(asked <= 3 * n as usize + 12, "{n}: {asked}");
                let faces = [0, 3, 7, 8, 9, 4000, 4001, 4002, 9999];
                let whole = [
                    Entity::Region(RegionId::OUTSIDE),
                    Entity::Region(RegionId::from_raw(9)),
                    Entity::Edge(EdgeId::from_raw(2)),
                ];
                for e in faces.map(|f| Entity::Face(id(f))).into_iter().chain(whole) {
                    let one = carried(&[on(e)], from, &changes, &out);
                    let one: Vec<Entity> = one.iter().map(|w| w.entity).collect();
                    assert_eq!(read.of(e, free), Ok(one), "{n} {from:?} {e:?}");
                }
                // a caller's end between any two entries ends the reading there
                for end in [0, 1, asked / 2, asked - 1] {
                    let mut left = end;
                    let ended = Became::read(from, &changes, &out, |k| {
                        left = usize::checked_sub(left, k).ok_or("the end")?;
                        Ok::<_, &str>(())
                    });
                    assert!(ended.is_err(), "{end} of {asked}");
                }
            }
        }
    }

    /// A face is an origin of the edge and the vertex where it was cut, and an edge of a face
    /// (review 1382J). A warning on it goes to faces alone: to none where no face of it is left.
    #[test]
    fn a_warning_goes_only_to_what_is_of_its_entitys_kind() {
        let doc = Document::default();
        let out = Draft::new().finish(&doc).map_err(|u| u.cause).unwrap().0;
        let (face, edge, corner) = (FaceId::from_raw, EdgeId::from_raw, VertexId::from_raw);
        let tool = Operand::from_raw(1);
        let of = |e: Entity| {
            let both = vec![Origin::of(e).unwrap(), Origin::Operand(tool, e)];
            crate::Origins::new(both)
        };
        let (f3, e4) = (Entity::Face(face(3)), Entity::Edge(edge(4)));
        for (left, merged) in [(false, false), (true, false), (false, true), (true, true)] {
            let mut changes = Changes::default();
            changes.faces.removed = vec![face(3)];
            changes.edges.removed = vec![edge(4)];
            changes.vertices.created = vec![(corner(91), of(f3))];
            changes.edges.created = vec![(edge(92), of(f3))];
            changes.faces.created = vec![(face(94), of(e4))];
            if left {
                changes.faces.created.insert(0, (face(93), of(f3)));
            }
            if merged {
                changes.edges.merged = vec![crate::Merge {
                    survivor: edge(95),
                    absorbed: Vec::new(),
                    taken: vec![Origin::Operand(tool, f3), Origin::Operand(tool, e4)],
                }];
            }
            for from in [None, Some(tool)] {
                let read = Became::read(from, &changes, &out, |_| Ok::<_, ()>(())).unwrap();
                let went = |e| read.of(e, |_| Ok::<_, ()>(())).unwrap();
                for e in [f3, e4, Entity::Vertex(corner(3))] {
                    let said = Warning {
                        entity: e,
                        kind: WarningKind::Coincident,
                    };
                    let one = carried(&[said], from, &changes, &out);
                    let one: Vec<Entity> = one.iter().map(|w| w.entity).collect();
                    assert_eq!(went(e), one, "{left} {merged} {from:?} {e:?}");
                }
                let faces: &[Entity] = if left { &[Entity::Face(face(93))] } else { &[] };
                assert_eq!(went(f3), faces, "{left} {merged} {from:?}");
            }
        }
    }

    /// A face cut into thousands: each piece is asked for before it is taken, so a grant that ends
    /// takes no more pieces than it paid for (review 1382J).
    #[test]
    fn the_pieces_of_a_face_are_paid_for_one_by_one() {
        let doc = Document::default();
        let out = Draft::new().finish(&doc).map_err(|u| u.cause).unwrap().0;
        let id = FaceId::from_raw;
        let tool = Operand::from_raw(1);
        let of = vec![
            Origin::Face(id(3)),
            Origin::Operand(tool, Entity::Face(id(3))),
        ];
        let of = crate::Origins::new(of);
        let mut changes = Changes::default();
        changes.faces.created = (0..5000).map(|k| (id(100 + k), of.clone())).collect();
        changes.faces.removed = vec![id(3)];
        for from in [None, Some(tool)] {
            let read = Became::read(from, &changes, &out, |_| Ok::<_, ()>(())).unwrap();
            for grant in [0, 1, 7, 5000, 5001] {
                let mut asked = 0;
                let found = read.of(Entity::Face(id(3)), |k| {
                    asked += k;
                    if asked > grant { Err(()) } else { Ok(()) }
                });
                assert_eq!(asked, (grant + 1).min(5001), "{from:?} {grant}");
                assert_eq!(found.is_ok(), grant == 5001, "{from:?} {grant}");
            }
        }
    }

    /// A first step cuts wall 1 in two, one piece keeping the number, gives wall 4 the number 12
    /// and leaves wall 7 alone. What the second uses up is told by those walls: wall 1 once, when
    /// neither piece is left, with its last piece.
    #[test]
    fn a_wall_is_used_up_once_and_only_when_no_piece_of_it_is_left() {
        let id = FaceId::from_raw;
        let made = |f: u32, of: &[u32]| {
            let of = of.iter().map(|&o| Origin::Face(id(o))).collect();
            (id(f), crate::Origins::new(of))
        };
        let cut = |f: u32, piece: u32| crate::Split {
            from: id(f),
            pieces: vec![id(f), id(piece)],
        };
        let before = EntityChanges {
            created: vec![
                made(10, &[2, 3]),
                made(11, &[1]),
                made(12, &[4]),
                made(13, &[5]),
            ],
            removed: [2, 3, 4, 5].map(id).to_vec(),
            split: vec![cut(1, 11)],
            ..EntityChanges::default()
        };
        // The same, with wall 7 cut too.
        let mut seven_cut = before.clone();
        seven_cut.created.push(made(17, &[7]));
        seven_cut.split.push(cut(7, 17));
        // The whole history, with `left` of wall 1 there at the end.
        let both = |left: &[u32]| {
            let one = (!left.contains(&1)).then_some(1);
            EntityChanges {
                created: left
                    .contains(&11)
                    .then(|| made(11, &[1]))
                    .into_iter()
                    .collect(),
                removed: one.into_iter().chain([2, 3, 4, 5, 7]).map(id).collect(),
                ..EntityChanges::default()
            }
        };
        let tol = 1e-3;
        // Each event as its walls and its distance; a face stands at the place of its number.
        let of =
            |before: &EntityChanges<FaceId>, closed: &[(&[u32], Option<f64>)], left: &[u32]| {
                let closed: Vec<_> = closed
                    .iter()
                    .map(|&(faces, after)| Closure {
                        faces: faces
                            .iter()
                            .map(|&f| UsedUp {
                                face: id(f),
                                at: [Mm::new(f64::from(f)); 3],
                                met: [10, 13, 6].map(id).to_vec(),
                                asked: None,
                            })
                            .collect(),
                        after: after.map(Mm::new),
                    })
                    .collect();
                Closure::of_input(&closed, before, &both(left), tol)
                    .into_iter()
                    .map(|c| {
                        let faces = c.faces.iter().map(|u| {
                            assert_eq!(u.met, [5, 6].map(id));
                            (u.face, u.at[0].mm())
                        });
                        (faces.collect(), c.after.map(Mm::mm))
                    })
                    .collect::<Vec<(Vec<_>, Option<f64>)>>()
            };
        let said = |closed: &[(&[u32], Option<f64>)], left: &[u32]| of(&before, closed, left);
        let (three, five) = (Some(3.), Some(5.));
        let (one, four, seven) = (id(1), id(4), id(7));
        assert_eq!(said(&[(&[1], three)], &[11]), []);
        assert_eq!(said(&[(&[11], three)], &[1]), []);
        assert_eq!(said(&[(&[1, 11], three)], &[]), [(vec![(one, 1.)], three)]);
        assert_eq!(
            said(&[(&[1, 12], three)], &[11]),
            [(vec![(four, 12.)], three)]
        );
        // The pieces in two closures, in both orders: at one distance they are one event, with
        // all that went in either.
        let pair = [(&[1, 7][..], three), (&[11, 12][..], three)];
        let whole = |at| [(vec![(one, at), (four, 12.), (seven, 7.)], three)];
        assert_eq!(said(&pair, &[]), whole(1.));
        assert_eq!(said(&[pair[1], pair[0]], &[]), whole(11.));
        // The last piece closes the wall, and nothing else goes with it to its distance.
        for (one_at, eleven_at, last) in [(three, five, 11.), (five, three, 1.)] {
            let pair = [(&[1, 7][..], one_at), (&[11, 12][..], eleven_at)];
            for closed in [pair, [pair[1], pair[0]]] {
                let got = said(&closed, &[]);
                let want = if last > 1. {
                    [
                        (vec![(seven, 7.)], three),
                        (vec![(one, 11.), (four, 12.)], five),
                    ]
                } else {
                    [
                        (vec![(four, 12.)], three),
                        (vec![(one, 1.), (seven, 7.)], five),
                    ]
                };
                assert_eq!(got, want);
            }
        }
        // A chain, each link within `tol` of the next and the ends not: wall 4 goes at 3, the
        // last of wall 7 within `tol` of it, the last of wall 1 not, so that is an event of its
        // own at its own distance.
        let chain = [
            (&[7, 12][..], three),
            (&[11, 17][..], Some(3.00075)),
            (&[1][..], Some(3.0015)),
        ];
        let [a, b, c] = chain;
        for closed in [chain, [c, b, a]] {
            let want = [
                (vec![(four, 12.), (seven, 17.)], three),
                (vec![(one, 1.)], Some(3.0015)),
            ];
            assert_eq!(of(&seven_cut, &closed, &[]), want);
        }
        // A piece at no told distance, or gone untold: nor is the wall's.
        for closed in [
            [(&[1][..], three), (&[11, 12][..], None)],
            [(&[11, 12][..], None), (&[1][..], three)],
        ] {
            let want = [(vec![(one, 11.), (four, 12.)], None)];
            assert_eq!(said(&closed, &[]), want);
        }
        assert_eq!(
            said(&[(&[1, 7], three)], &[]),
            [(vec![(seven, 7.)], three), (vec![(one, 1.)], None)]
        );
    }

    fn step(body: &Brep, doc: Document) -> Done<()> {
        let (body, changes) = body.edit().finish(&doc).expect("an empty edit finishes");
        Done::new(body, changes, Report::empty(1))
    }

    /// A step's budget that ran out is counted once, on any way out of the step, on what an
    /// outer budget had left as on the whole; one spent to its limit is not, nor is a limit the
    /// step set itself.
    #[test]
    fn a_step_budget_that_ran_out_is_counted() {
        let doc = Document::default();
        let mut own = PlainCx::with_budget(10);
        let mut cx = own.cx(&doc);
        let step = |cx: &Cx<'_>, work: u64| {
            let mut budget = cx.budget();
            budget.charge(work)
        };
        assert!(step(&cx, 10).is_ok());
        assert!(Budget::new(7).charge(8).is_err());
        assert_eq!(cx.scratch.overruns(), 0);
        assert!(step(&cx, 11).is_err());
        assert_eq!(cx.scratch.overruns(), 1);
        let mut left = cx.budget();
        left.record(6);
        assert!(cx.metered(&mut left, |cx| step(cx, 5)).is_err());
        assert_eq!(cx.scratch.overruns(), 2);
        // on a scratch of its own, whose count ends with it, the outer budget is spent
        for (work, spent, count) in [(10, false, 2), (11, true, 3)] {
            let mut outer = cx.budget();
            let stop = Stop::new();
            let made = PlainCx::metered(&mut outer, &doc, &stop, |cx| step(cx, work));
            assert_eq!(made.is_err(), spent);
            assert_eq!(outer.used() > outer.limit(), spent);
            drop(outer);
            assert_eq!(cx.scratch.overruns(), count);
        }
        // 6 of 10 spent, then a step that charges `work` on a scratch of its own and notes it
        // or not: noted work is carried over as it is, and unnoted work leaves one unit past
        for (work, noted, used) in [
            (4, true, 10),
            (5, true, 11),
            (50, true, 56),
            (50, false, 11),
        ] {
            let mut outer = Budget::new(10);
            outer.record(6);
            let stop = Stop::new();
            let made = PlainCx::metered(&mut outer, &doc, &stop, |cx| {
                let mut budget = cx.budget();
                let made = budget.charge(work);
                if noted {
                    cx.scratch.note_charged(budget.used());
                }
                made
            });
            assert_eq!(made.is_err(), work > 4);
            assert_eq!(outer.used(), used, "{work} {noted}");
        }
    }

    /// A step inside a metered call ends where who pays for the caller's budget has no more
    /// ([`Budget::within`]), which the caller's budget then says too, and only what was done is asked
    /// of them. Under a limit alone, and with enough to pay from, it is the step on that budget.
    #[test]
    fn a_metered_step_ends_where_its_payer_has_no_more() {
        let doc = Document::default();
        let stop = Stop::new();
        // `noted`: whether the step says in its scratch what it did
        let step = |cx: &mut Cx<'_>, work: u64, noted: bool| {
            let mut budget = cx.budget();
            let made = (0..work).try_for_each(|_| budget.charge(1));
            if noted {
                cx.scratch.note_charged(budget.charged());
            }
            made
        };
        let lent = |mut budget: Budget, work: u64| {
            let mut own = PlainCx::new();
            let made = (own.cx(&doc)).metered(&mut budget, |cx| step(cx, work, true));
            (made.is_ok(), budget.charged(), budget.charge(0).is_ok())
        };
        let plain = |mut budget: Budget, work: u64, noted: bool| {
            let made = PlainCx::metered(&mut budget, &doc, &stop, |cx| step(cx, work, noted));
            (made.is_ok(), budget.charged(), budget.charge(0).is_ok())
        };
        // a call inside another hears the first one's payer
        let nested = |mut budget: Budget, work: u64| {
            let made = PlainCx::metered(&mut budget, &doc, &stop, |cx| {
                let mut left = cx.budget();
                let made = cx.metered(&mut left, |cx| step(cx, work, true));
                made.and_then(|()| left.charge(0))
            });
            (made.is_ok(), budget.charged(), budget.charge(0).is_ok())
        };
        for work in [0, 1, 9, 10, 11, 500, 1_000] {
            for payer in [0, 1, 10, 499, 999] {
                let case = format!("{work} units, {payer} to pay");
                let short = || Budget::within(1_000, payer);
                let fits = work <= payer;
                let told = (fits, work.min(payer + 1), fits);
                assert_eq!(lent(short(), work), told, "{case}");
                assert_eq!(plain(short(), work, true), told, "{case}");
                assert_eq!(nested(short(), work), told, "{case}");
                // a step that runs out without a note of its work did one unit more than they had
                let told = (fits, if fits { 0 } else { payer + 1 }, fits);
                assert_eq!(plain(short(), work, false), told, "{case}");
                let endless = Budget::within(u64::MAX, payer);
                assert_eq!(plain(endless, work, false), told, "{case}, no limit");
            }
            for enough in [Budget::new(1_000), Budget::within(1_000, 2_000)] {
                assert_eq!(lent(enough, work), (true, work, true), "{work}");
                assert_eq!(plain(enough, work, true), (true, work, true), "{work}");
            }
        }
    }

    /// A step that notes a part of its work and then runs out is charged for what it did, not up to a
    /// limit that is further off than what there is to pay from.
    #[test]
    fn a_metered_step_that_noted_a_part_is_charged_to_where_it_ran_out() {
        let (doc, stop) = (Document::default(), Stop::new());
        for limit in [600, 1_000, u64::MAX] {
            let mut whole = Budget::within(limit, 600);
            let mut done = 0;
            let made = PlainCx::metered(&mut whole, &doc, &stop, |cx| {
                let mut budget = cx.budget();
                budget.charge(500)?;
                cx.scratch.note_charged(500);
                let made = (0..500).try_for_each(|_| budget.charge(1));
                done = budget.charged();
                made
            });
            assert!(made.is_err() && whole.charge(0).is_err(), "{limit}");
            assert_eq!((done, whole.charged()), (601, 601), "{limit}");
        }
    }

    /// On a budget with a limit alone, or none, a metered step gets a budget of what is left and no
    /// other, whatever was used or set aside; and so does a step whose settings are given a limit.
    #[test]
    fn a_plain_budget_is_metered_as_what_is_left_of_it() {
        let doc = Document::default();
        let mut used = Budget::new(100);
        used.record(6);
        let mut aside = used;
        assert!(aside.hold(40).is_ok());
        let mut over = used;
        over.record(200);
        let mut unlimited = Budget::unlimited();
        unlimited.record(7);
        for budget in [Budget::new(100), used, aside, over, unlimited] {
            let left = Budget::new(budget.remaining());
            let given = PlainCx::new().cx(&doc).metered(&mut { budget }, |cx| {
                let settings = cx.settings.with_budget(1 << 40);
                assert_eq!(settings, Settings::new().with_budget(1 << 40));
                cx.settings.budget()
            });
            assert_eq!(given, left);
            let given: Result<_, ()> =
                PlainCx::metered(&mut { budget }, &doc, &Stop::new(), |cx| {
                    Ok(cx.settings.budget())
                });
            assert_eq!(given, Ok(left));
        }
        // a limit given under a payer is that limit, and no payer's
        let mut short = Budget::within(100, 5);
        let given = PlainCx::new().cx(&doc).metered(&mut short, |cx| {
            (cx.settings.budget(), cx.settings.with_budget(50).budget())
        });
        assert_eq!(given, (Budget::within(100, 5), Budget::new(50)));
    }

    #[test]
    fn construction_and_chaining() {
        let doc = Document::default();
        let settings = Settings::new().with_seed(7).with_budget(100);
        let mut scratch = Scratch::new();
        let stop = Stop::default();
        let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        assert_eq!(cx.budget().limit(), 100);
        assert_eq!(cx.budget().used(), 0);
        // A caller splits the bundle and hands out the pieces.
        let Cx {
            settings,
            scratch,
            stop,
            ..
        } = cx;
        let mut budget = settings.budget();
        assert!(stop.check().is_ok());
        let Memo::Miss(miss) = scratch.memo::<u32, u32>(3, 1) else {
            panic!("an empty scratch misses");
        };
        miss.keep(scratch, 9, 5);
        assert_eq!(scratch.len(), 1);
        assert_eq!(budget.limit(), 100);
        let _ = &mut budget;

        let (first, changes) = Draft::new().finish(&doc).expect("an empty draft finishes");
        let a = Done::<()>::new(first, changes, Report::empty(0));
        let b = step(&a.body, doc);
        let c = step(&b.body, doc);
        assert_eq!(c.report.work, 1);
        assert!(c.report.is_clean());
        assert!(c.changes.is_empty());
    }

    /// Row PF3482: a result made of steps keeps every step's warnings, whatever the steps'
    /// kinds, and sums their work; a warning two steps give is listed once.
    #[test]
    fn composed_results_keep_every_steps_warnings() {
        #[derive(Debug)]
        enum Inner {}
        impl NoSkips for Inner {
            fn never<T>(self) -> T {
                match self {}
            }
        }
        #[derive(Debug)]
        enum Outer {}
        let doc = Document::default();
        let removed = |f: u32| Warning {
            entity: Entity::Face(FaceId::from_raw(f)),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        };
        let (body, changes) = Draft::new().finish(&doc).expect("an empty draft finishes");
        let mut first = Report::<Inner>::empty(3);
        first.warnings = vec![removed(2)];
        let a = Done::new(body, changes, first);
        let (body, changes) = a.body.edit().finish(&doc).expect("an empty edit finishes");
        let mut second = Report::<Outer>::empty(4);
        second.warnings = vec![removed(1), removed(2)];
        let b = Done::new(body, changes, second);
        let both: Done<Outer> = a.kind().then(b);
        assert_eq!(both.report.work, 7);
        assert_eq!(both.report.warnings, vec![removed(1), removed(2)]);
        let mut r = Report::<Outer>::empty(1).plus_work(2);
        r.extend(both.report);
        assert_eq!(r.work, 10);
        assert_eq!(r.warnings.len(), 2);
    }

    /// Research 99 §6: `Proofs::Prove` is the default; an entry whose fill deferred a proof
    /// (`Cx::defer` between the lookup and the keep) is read by a `Proofs::Defer` lookup only,
    /// and a Prove caller's fill replaces it with a proved one.
    #[test]
    fn a_deferred_memo_entry_is_never_read_by_a_prover() {
        assert_eq!(Settings::new().proofs, Proofs::Prove);
        let doc = Document::default();
        let fast = Settings::new().with_proofs(Proofs::Defer);
        let stop = Stop::default();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &fast, &mut scratch, &stop, &NoTrace);
        assert!(!cx.proves());
        assert!(cx.defers() && !cx.samples());
        let Memo::Miss(m) = cx.scratch.memo_under::<u8, u64>(1, 1, Proofs::Defer) else {
            panic!("an empty scratch misses");
        };
        assert_eq!(
            cx.defer(Owed::RibTrace),
            Basis::Deferred {
                owed: Owed::RibTrace
            }
        );
        m.keep(cx.scratch, 5, 2);
        assert!(matches!(cx.scratch.memo::<u8, u64>(1, 1), Memo::Miss(_)));
        assert!(matches!(
            cx.scratch.memo_under::<u8, u64>(1, 1, Proofs::Prove),
            Memo::Miss(_)
        ));
        // An outer fill that reads the deferred entry is deferred too.
        let Memo::Miss(outer) = cx.scratch.memo_under::<u16, u64>(2, 2, Proofs::Defer) else {
            panic!("an empty key misses");
        };
        assert!(matches!(
            cx.scratch.memo_under::<u8, u64>(1, 1, Proofs::Defer),
            Memo::Hit(_)
        ));
        // A Sample caller defers too (PF3300), so it reads the entry as a Defer caller does.
        assert!(matches!(
            cx.scratch.memo_under::<u8, u64>(1, 1, Proofs::Sample),
            Memo::Hit(_)
        ));
        outer.keep(cx.scratch, 6, 1);
        assert!(matches!(cx.scratch.memo::<u16, u64>(2, 2), Memo::Miss(_)));
        // A prover's fill (no deferral since its lookup) replaces it with a proved entry.
        let Memo::Miss(m) = cx.scratch.memo::<u8, u64>(1, 1) else {
            panic!("a prover misses a deferred entry");
        };
        m.keep(cx.scratch, 5, 2);
        assert_eq!(cx.scratch.len(), 2);
        assert!(matches!(cx.scratch.memo::<u8, u64>(1, 1), Memo::Hit(_)));
        let plain = Settings::new();
        let cx = Cx::new(&doc, &plain, &mut scratch, &stop, &NoTrace);
        assert!(cx.proves());
    }

    /// A hit needs an equal input (the key only finds a candidate), charges the recorded work
    /// before it yields the answer, and is per type; an input not equal to itself never hits.
    #[test]
    fn memo_hits_only_on_an_equal_input_and_charges_its_work() {
        let mut scratch = Scratch::new();
        let miss = |m: Memo<(u8, f64), u64>| match m {
            Memo::Miss(m) => m,
            Memo::Hit(_) => panic!("expected a miss"),
        };
        let m = miss(scratch.memo(7, (1, 0.5)));
        assert_eq!(m.input(), &(1, 0.5));
        m.keep(&mut scratch, 42, 9);
        let mut budget = Budget::new(100);
        match scratch.memo::<(u8, f64), u64>(7, (1, 0.5)) {
            Memo::Hit(h) => {
                assert_eq!(h.work(), 9);
                assert_eq!(h.charge(|w| budget.charge(w)), Ok(42));
            }
            Memo::Miss(_) => panic!("an equal input hits"),
        }
        assert_eq!(budget.used(), 9);
        // A collision: the same key, another input.
        let m = miss(scratch.memo(7, (2, 0.5)));
        // A hit that runs the budget out gives no answer.
        let mut small = Budget::new(3);
        if let Memo::Hit(h) = scratch.memo::<(u8, f64), u64>(7, (1, 0.5)) {
            assert!(h.charge(|w| small.charge(w)).is_err());
        }
        // Keeping the colliding input replaces the entry.
        m.keep(&mut scratch, 43, 1);
        assert_eq!(scratch.len(), 1);
        let _ = miss(scratch.memo(7, (1, 0.5)));
        // Another value type is another entry.
        let Memo::Miss(other) = scratch.memo::<(u8, f64), u32>(7, (2, 0.5)) else {
            panic!("another type misses");
        };
        other.keep(&mut scratch, 1, 0);
        assert_eq!(scratch.len(), 2);
        // NaN is not equal to itself.
        miss(scratch.memo(8, (0, f64::NAN))).keep(&mut scratch, 0, 0);
        let _ = miss(scratch.memo(8, (0, f64::NAN)));
    }

    #[test]
    fn end_pass_drops_idle_then_least_recent_in_key_order() {
        fn keep(s: &mut Scratch, key: u64, input: Vec<u8>) {
            if let Memo::Miss(m) = s.memo::<Vec<u8>, u64>(key, input) {
                m.keep(s, key, 1);
            }
        }
        fn hit(s: &mut Scratch, key: u64, input: Vec<u8>) -> bool {
            matches!(s.memo::<Vec<u8>, u64>(key, input), Memo::Hit(_))
        }
        let entry = size_of::<Entry<Vec<u8>, u64>>();
        let mut s = Scratch::with_limits(Limits {
            idle_passes: 2,
            byte_cap: 3 * (entry + 4),
        });
        for k in [3, 1, 2, 4] {
            keep(&mut s, k, vec![0; 4]);
        }
        assert_eq!(s.bytes(), 4 * (entry + 4));
        // Over the cap by one entry, all used in pass 0: the lowest key goes.
        let t = s.end_pass();
        assert_eq!((t.entries, t.bytes), (1, entry + 4));
        assert!(!hit(&mut s, 1, vec![0; 4]));
        assert_eq!(s.len(), 3);
        // Pass 1 hits key 4 only; at the end of pass 2, 2 and 3 (last used in pass 0) are idle.
        assert!(hit(&mut s, 4, vec![0; 4]));
        assert_eq!(s.end_pass(), Trimmed::default());
        let t = s.end_pass();
        assert_eq!(t.entries, 2);
        assert_eq!(s.len(), 1);
        assert_eq!(s.bytes(), entry + 4);
        assert!(hit(&mut s, 4, vec![0; 4]));
        // Replacing an entry keeps the byte sum right; a zero cap empties the scratch.
        keep(&mut s, 4, vec![1; 9]);
        assert_eq!(s.bytes(), entry + 9);
        let mut z = Scratch::with_limits(Limits {
            idle_passes: u64::MAX,
            byte_cap: 0,
        });
        keep(&mut z, 5, vec![0; 2]);
        assert_eq!(z.end_pass().entries, 1);
        assert_eq!((z.len(), z.bytes(), z.passes()), (0, 0, 1));
    }

    #[test]
    fn settings_draws_depend_on_inputs_only() {
        let s = Settings::new().with_seed(5);
        let mut a = s.rng(1, 2);
        let mut b = s.rng(1, 2);
        let mut c = s.rng(1, 3);
        let (x, y, z) = (a.next_u64(), b.next_u64(), c.next_u64());
        assert_eq!(x, y);
        assert_ne!(x, z);
        assert_eq!(Settings::default(), Settings::new());
    }

    #[test]
    fn report_order_is_canonical() {
        let f = |i| Entity::Face(FaceId::from_raw(i));
        let v = |i| Entity::Vertex(VertexId::from_raw(i));
        let w = |e, kind| Warning { entity: e, kind };
        let sk = |item, round| Skipped {
            item,
            round,
            cause: item * 10 + round as usize,
        };
        let r = |e, a| Raise {
            entity: e,
            before: Accuracy::default(),
            after: a,
        };
        let acc = Accuracy::default();
        let one = Report::new(
            vec![
                w(v(1), WarningKind::Coincident),
                w(f(2), WarningKind::AccuracyRaised),
                w(f(1), WarningKind::Coincident),
            ],
            vec![sk(2, 0), sk(1, 1), sk(1, 0)],
            vec![r(v(0), acc), r(f(3), acc)],
            4,
        );
        let two = Report::new(
            vec![
                w(f(1), WarningKind::Coincident),
                w(v(1), WarningKind::Coincident),
                w(f(2), WarningKind::AccuracyRaised),
            ],
            vec![sk(1, 0), sk(1, 1), sk(2, 0)],
            vec![r(f(3), acc), r(v(0), acc)],
            4,
        );
        assert_eq!(one, two);
        assert_eq!(one.warnings[0].entity, f(1));
        assert_eq!(
            one.skipped.iter().map(|s| s.cause).collect::<Vec<_>>(),
            [10, 11, 20]
        );
        assert_eq!(one.raised[0].entity, f(3));
        assert!(!one.is_clean());
    }
}
