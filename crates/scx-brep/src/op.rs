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
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
pub use scx_num::cert::Proofs;
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::hash::{Rng, mix};
use scx_num::units::Accuracy;

use crate::{Brep, Changes, Document, EdgeId, Entity, FaceId, VertexId};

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

    /// Runs `f` on this context with a budget of what `budget` has left, then charges `budget`
    /// the work the constructors inside charged: for a caller that meters its own budget across
    /// several calls.
    pub fn metered<R>(&mut self, budget: &mut Budget, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
        let settings = self.settings.with_budget(budget.remaining());
        let before = self.scratch.charged();
        let made = f(&mut Cx::new(
            self.doc,
            &settings,
            &mut *self.scratch,
            self.stop,
            self.trace,
        ));
        let _ = budget.charge(self.scratch.charged().saturating_sub(before));
        made
    }

    /// A fresh budget of the settings' limit, for one operation.
    #[must_use]
    pub const fn budget(&self) -> Budget {
        self.settings.budget()
    }

    /// Whether this operation proves the refinement-only bounds it records
    /// ([`Proofs::Prove`], the default) rather than deferring them (research 99).
    #[must_use]
    pub const fn proves(&self) -> bool {
        matches!(self.settings.proofs, Proofs::Prove)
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
    /// document, a budget and a stop and no context.
    pub fn metered<R>(
        budget: &mut Budget,
        doc: &Document,
        stop: &Stop,
        f: impl FnOnce(&mut Cx<'_>) -> R,
    ) -> R {
        let mut own = Self::with_budget(budget.remaining());
        let made = f(&mut Cx::new(
            doc,
            &own.settings,
            &mut own.scratch,
            stop,
            &NoTrace,
        ));
        let _ = budget.charge(own.scratch.charged());
        made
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
}

impl Settings {
    /// The default seed and an unlimited budget.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            seed: Rng::DEFAULT_SEED,
            budget: u64::MAX,
            proofs: Proofs::Prove,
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
        self
    }

    /// These settings with `proofs`.
    #[must_use]
    pub const fn with_proofs(mut self, proofs: Proofs) -> Self {
        self.proofs = proofs;
        self
    }

    /// A fresh budget of the limit.
    #[must_use]
    pub const fn budget(&self) -> Budget {
        Budget::new(self.budget)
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
    /// The proofs owed for retries taken and not yet settled on a result ([`Scratch::owe`]).
    owed: Vec<Owing>,
    /// Refinement-only proofs deferred so far ([`Scratch::note_deferred`]): a fill during
    /// which this moved is kept as deferred.
    deferrals: u64,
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
            .field("owed", &self.owed.len())
            .field("deferrals", &self.deferrals)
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
    /// Whether a refinement-only proof was deferred during its fill: only a
    /// [`Proofs::Defer`] lookup reads it ([`Scratch::memo_under`]).
    deferred: bool,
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
    /// of the same type under the same key (a collision). The entry is deferred where a proof
    /// was deferred in `scratch` since the lookup ([`Scratch::note_deferred`]), so only a
    /// [`Proofs::Defer`] lookup reads it.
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
            deferred: scratch.deferrals != self.deferrals,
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

    /// An empty memo under [`Limits::DEFAULT`].
    #[must_use]
    pub fn new() -> Self {
        Self::with_limits(Limits::DEFAULT)
    }

    /// An empty memo under `limits`.
    #[must_use]
    pub const fn with_limits(limits: Limits) -> Self {
        Self {
            memo: BTreeMap::new(),
            limits,
            pass: 0,
            bytes: 0,
            charged: 0,
            owed: Vec::new(),
            deferrals: 0,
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

    /// Where the notes of an operation starting now begin: an operation takes this at its start
    /// and settles the notes since it at its finish ([`settle`]), so an operation run inside
    /// another settles only its own.
    #[must_use]
    pub const fn owed_mark(&self) -> OwedMark {
        OwedMark(self.owed.len())
    }

    /// The notes since `mark`, in the order they were made, taken out of the scratch.
    pub fn take_owed(&mut self, mark: OwedMark) -> Vec<Owing> {
        self.owed.split_off(mark.0.min(self.owed.len()))
    }

    /// Notes that the operation running deferred a refinement-only proof ([`Cx::defer`]): a
    /// memo entry whose fill spans the note is kept as deferred ([`Miss::keep`]).
    pub const fn note_deferred(&mut self) {
        self.deferrals += 1;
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

    /// [`Scratch::memo`] for a caller under `proofs`: a [`Proofs::Defer`] caller also reads
    /// an entry whose fill deferred a proof; a [`Proofs::Prove`] caller never does, and misses
    /// there (its fill then replaces the entry with a proved one).
    pub fn memo_under<K, V>(&mut self, key: u64, input: K, proofs: Proofs) -> Memo<K, V>
    where
        K: PartialEq + Weigh + Any + Send + Sync,
        V: Clone + Weigh + Any + Send + Sync,
    {
        let pass = self.pass;
        let takes_deferred = matches!(proofs, Proofs::Defer);
        let found = self
            .memo
            .get_mut(&(TypeId::of::<Entry<K, V>>(), key))
            .filter(|slot| takes_deferred || !slot.deferred)
            .and_then(|slot| {
                let e = slot.entry.downcast_ref::<Entry<K, V>>()?;
                (e.input == input).then(|| {
                    slot.last = pass;
                    (e.value.clone(), e.work, slot.deferred)
                })
            });
        match found {
            Some((value, work, deferred)) => {
                // a deferred answer read inside an outer fill makes that fill deferred too
                if deferred {
                    self.note_deferred();
                }
                Memo::Hit(Hit { value, work })
            }
            None => Memo::Miss(Miss {
                key,
                input,
                deferrals: self.deferrals,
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

/// What a [`Warning`] says.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum WarningKind {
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
    /// The face was a side of a feature thinner than the resolution at every point, left out
    /// whole (12-10 sub-resolution ruling (a), (d)): a wall between two voids opened, or a
    /// gap between two solids closed ([`Removal`]); or a face holding a touch point where
    /// the exact surfaces cross, the lens between them thinner than the resolution left out
    /// (the Boolean's PF2819). The face is one of the operation's own (its draft's), not of
    /// the result. The result records the feature's area and the bound it puts on the
    /// volume ([`Brep::removed`]).
    FeatureRemoved {
        /// How it was left out.
        how: Removal,
    },
    /// The entity is a pick of the operation's ask (an entity of the operand, its id kept in
    /// the result where it survives) that no geometry honours: the operation built the rest
    /// of the ask, as if the pick had not been made, and says so here (12-12 pick-warnings
    /// ruling, 07 §12, row `PF3114`). Always reported; the body is valid all the same (the
    /// warning never covers an invalid body). A pick the operation removes or replaces is not
    /// this: its intent carries to the geometry in its place (07 §12 rule 2); a blend's pick
    /// another round of it takes away whole is named all the same
    /// ([`NotHonoured::TakenByRound`], row `PF3045`).
    PickNotHonoured {
        /// Why no geometry honours it.
        why: NotHonoured,
    },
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
    /// The pick (an asked edge) is taken away whole by a round of the same request that is
    /// wider than its faces and goes first, the round asked on `by` (`None` where no asked
    /// edge of that round shares with the pick a face it took away): nothing of the pick is
    /// left to round (row `PF3045`, the owner's 12-12 ruling on a picked edge another round
    /// removes). The blend's choice says what is built in its place: its round alone carried
    /// (the intersection of the single rounds) or nothing, the pin's body; this warning is
    /// given either way.
    TakenByRound {
        /// The asked edge whose round took the pick away.
        by: Option<EdgeId>,
    },
}

/// How a feature thinner than the resolution left a result ([`Removed`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Removal {
    /// A wall between two voids, thinner than the resolution at every point, is opened: the
    /// voids are one (a pocket's tool whose top lies a hair under the plate's top).
    Opened,
    /// A gap between two solids, thinner than the resolution at every point, is closed: the
    /// solids are one (two blocks a hair apart, united).
    Closed,
    /// A face no wider than the edges either side of it reach is made one of them, the faces
    /// beside it meeting along it ([`WarningKind::LensDropped`],
    /// [`WarningKind::StripDropped`], which name it).
    Collapsed,
}

/// A feature an operation left out as thinner than the resolution ([`Brep::removed`]): how,
/// over how much area, and how far that may have moved the body's volume from the exact
/// one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Removed {
    /// How it was left out.
    pub how: Removal,
    /// An upper bound on its area, in mm²: of the faces either side of it, read on one.
    pub area: f64,
    /// An upper bound on the volume it held or left (mm³): its area times the most its
    /// sides stood apart, at most the resolution (`area x resolution`, the ruling's (d)),
    /// more only where a collapse's edges reached further.
    pub bound: f64,
}

/// One [`WarningKind::Sampled`] warning per edge or vertex of `body` that carries a Sampled
/// record (an edge's own, or a bound of one of its uses), in entity order, naming the
/// least owed proof among them. Empty when nothing in `body` is Sampled. An operation that
/// builds or carries Sampled records adds these to its [`Report`].
#[must_use]
pub fn sampled_warnings(body: &Brep) -> Vec<Warning> {
    let least = |a: Option<Owed>, b: Option<Owed>| match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    };
    let mut out = Vec::new();
    for e in body.edges() {
        let own = e.accuracy().and_then(|r| r.basis.owed());
        let owed = e
            .uses()
            .filter_map(|u| u.bound().and_then(|r| r.basis.owed()))
            .fold(own, |a, o| least(a, Some(o)));
        if let Some(owed) = owed {
            out.push(Warning {
                entity: Entity::Edge(e.id()),
                kind: WarningKind::Sampled { owed },
            });
        }
    }
    for v in body.vertices() {
        if let Some(owed) = v.accuracy().and_then(|r| r.basis.owed()) {
            out.push(Warning {
                entity: Entity::Vertex(v.id()),
                kind: WarningKind::Sampled { owed },
            });
        }
    }
    out.sort();
    out
}

/// Each edge or vertex of `body` whose record is [`Basis::Deferred`] (an edge's own, or a
/// bound of one of its uses), with the least skipped proof among them, in entity order: what
/// a caller that ran under [`Proofs::Defer`] may prove later (research 99 §5). Empty for a body
/// built under [`Proofs::Prove`]. A record that is also Sampled is Sampled ([`Basis::join`])
/// and listed by [`sampled_warnings`] instead.
#[must_use]
pub fn deferred(body: &Brep) -> Vec<(Entity, Owed)> {
    let least = |a: Option<Owed>, b: Option<Owed>| match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    };
    let mut out = Vec::new();
    for e in body.edges() {
        let own = e.accuracy().and_then(|r| r.basis.deferred());
        let owed = e
            .uses()
            .filter_map(|u| u.bound().and_then(|r| r.basis.deferred()))
            .fold(own, |a, o| least(a, Some(o)));
        if let Some(owed) = owed {
            out.push((Entity::Edge(e.id()), owed));
        }
    }
    for v in body.vertices() {
        if let Some(owed) = v.accuracy().and_then(|r| r.basis.deferred()) {
            out.push((Entity::Vertex(v.id()), owed));
        }
    }
    out.sort();
    out
}

/// The record `r` with `sampled` joined to its basis ([`Basis::join`]) and its accuracy kept
/// (none is zero, the same reach): the record of an entity a ported pin method built or a retry
/// decided.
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

/// A proof an operation owes for a retry it took ([`Scratch::owe`]), or one it deferred
/// under [`Proofs::Defer`] where no record of the result would carry it ([`Cx::defer_at`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Owing {
    /// The proof owed: [`Owed::PinRetry`] or [`Owed::ScxRetry`] for a retry; the skipped
    /// proof's kind for a deferral.
    pub owed: Owed,
    /// The entity of the result the retry made or decided, or whose proof was deferred, if one.
    pub at: Option<Entity>,
    /// What the note records: [`Basis::Sampled`] for a retry, [`Basis::Deferred`] for a
    /// deferral.
    pub basis: Basis,
}

/// Where an operation's notes begin in a [`Scratch`] ([`Scratch::owed_mark`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OwedMark(usize);

/// Settles the notes made since `mark` ([`Scratch::owe`]) on `body`, the operation's result,
/// and gives its Sampled warnings ([`sampled_warnings`] of the body after). A note on an edge or
/// vertex the body holds records it [`Basis::Sampled`](scx_num::cert::Basis::Sampled) owing the
/// note's proof, its accuracy kept (none is zero), where it owes nothing yet; one that owes a
/// proof already keeps it, as it owes more than the retry (one owed proof per entity, as the
/// boolean's imprint keeps one). A note on a face records on the first edge of its loops that
/// owes nothing (the face itself holds no record). A note whose entity is gone, or that names
/// none, a region or a shell, is the whole body's: it records on the body's first edge that
/// owes nothing, so a result with no report still carries it; only a body with no edge has it
/// as a [`WarningKind::Sampled`] warning on the outside region.
///
/// Costs nothing where no retry ran. Where one did, the body's record table is copied once if
/// it shares it with another body.
pub fn settle(body: &mut Brep, scratch: &mut Scratch, mark: OwedMark) -> Vec<Warning> {
    let mut out = record_owed(body, scratch, mark).unwrap_or_default();
    out.extend(sampled_warnings(body));
    out.sort();
    out.dedup();
    out
}

/// [`settle`]'s records alone, for an operation whose result has no report or that adds its
/// Sampled warnings only where a retry ran: `None` where no note was made since `mark` (nothing
/// is read), else the warnings of the notes a body with no edge could not record (empty
/// otherwise).
pub fn record_owed(body: &mut Brep, scratch: &mut Scratch, mark: OwedMark) -> Option<Vec<Warning>> {
    let notes = scratch.take_owed(mark);
    if notes.is_empty() {
        return None;
    }
    let mut out = Vec::new();
    for n in notes {
        if !body.owe(n.at, n.basis) {
            out.push(Warning {
                entity: Entity::Region(crate::RegionId::OUTSIDE),
                kind: match n.basis {
                    Basis::Deferred { owed } => WarningKind::Deferred { owed },
                    _ => WarningKind::Sampled { owed: n.owed },
                },
            });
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

/// What an operation says about its result besides the body.
#[derive(Debug, Clone, PartialEq)]
pub struct Report<C> {
    /// Warnings, in entity then kind order.
    pub warnings: Vec<Warning>,
    /// Dropped items, in item then round order.
    pub skipped: Vec<Skipped<C>>,
    /// Accuracy raises, in entity order.
    pub raised: Vec<Raise>,
    /// The budget used, in deterministic units.
    pub work: u64,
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
        }
    }

    /// Whether the operation had nothing to report besides its work.
    #[must_use]
    pub fn is_clean(&self) -> bool {
        self.warnings.is_empty() && self.skipped.is_empty() && self.raised.is_empty()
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

impl<C> Done<C> {
    /// A finished operation.
    #[must_use]
    pub const fn new(body: Brep, changes: Changes, report: Report<C>) -> Self {
        Self {
            body,
            changes,
            report,
        }
    }
}

impl<C> Outcome for Done<C> {
    fn body(&self) -> &Brep {
        &self.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.changes)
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

    /// The body, given up.
    fn into_body(self) -> Brep
    where
        Self: Sized;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Draft, FaceId, VertexId};

    fn step(body: &Brep, doc: Document) -> Done<()> {
        let (body, changes) = body.edit().finish(&doc).expect("an empty edit finishes");
        Done::new(body, changes, Report::empty(1))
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
