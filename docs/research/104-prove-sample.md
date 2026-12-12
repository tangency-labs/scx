# 104: Fast mode as Prove | Sample (sampled decisions at named sites)

Status: design (written 12-12 by fast-sample-plan-1; 12-06 row date). No code. It plans the
owner's 12-12 ruling: "we should do this to enable us porting solidcore code more effectively
when possible": adopt `Proofs::{Prove, Sample}`, under which named sites may take a sampled
*decision*, each recorded as `Owed` per entity on the result; a later Prove run re-runs the
feature certified, and the app re-runs a feature where the two disagree. For Sample mode this
replaces the 12-09 rule of research 99 ("a refinement-only proof may be deferred, never a
decision", PF2483). Everything research 99 built under that rule (F1 plumbing, PF2481,
PF2482, PF2826, PF2827, PF2828, PF3242, the `fast` CI job) stays valid under Sample.
Trust: the pin READ (`Kernel::uncertified` call sites at ba1011fe0d, the application's
`kernel::rigor` and its feature evaluation), the scx API READ (scx-num `cert`, scx-brep `op`,
scx-difftest `proofs`), the ledger READ (`88-data/pin_fn_ledger.tsv`, docs/05). No cost is
measured here; each site slice measures its own (§6).

Rows are proposed as `SP-n` text; the coordinator numbers and files them. Owed kind names are
proposals; codes come from the coordinator.

## 1. Three kinds of sampled code, kept apart

| | Pin | scx today | Under this design |
|---|---|---|---|
| **A. Parity debt** (`Basis::Sampled { owed }`) | samples in *both* its modes (no certified route there) | ported as Sampled (04, 12-01), taken under Prove and Defer alike; 108 kinds in docs/05, about 410 case listings; plus 50 `PinRetry` and 25 `ScxRetry` sites | **unchanged**. Prove takes them, because the pin's certified mode does; the swap still gates on the Sampled ledger. Paid down in tier L (§7, SP-L1). |
| **B. Refinement-only deferral** (`Basis::Deferred`) | samples only with Certify Geometry off | built under `Proofs::Defer` at the research 99 sites (blend nets, fitted pcurve gaps, revolved meridians, offset nets, kept trims on open, check D1) | **unchanged in behaviour**; the mode is renamed `Sample`. |
| **C. Sampled decision** (new) | samples only with Certify Geometry off, and the sampled answer picks a branch (how many roots, inside or not, keep or split a span, refit or not) | forbidden (research 99 §3); the pin twins are ledgered `not-needed` (#25181 ruling, research 80) | **allowed under `Sample` at a named site**, following the pin's fast branch as written; recorded per entity; never taken under Prove. |

The whole design is about C. A and B are listed so that nobody reads the rename as moving them.

## 2. API

### 2.1 The rename

```rust
// scx-num cert.rs (re-exported by scx-brep op)
pub enum Proofs {
    #[default]
    Prove,  // every proof runs; no Sample site is taken (A's debt still is)
    Sample, // was `Defer`: refinement-only proofs may be skipped (B) and named
            // sites may take the pin's sampled decision (C); each noted per entity
}
```

- `Proofs::Defer` becomes `Proofs::Sample`. About 158 uses in 14 crates, plus `Settings::with_proofs`
  callers, `SCX_DIFFTEST_PROOFS=defer` (becomes `sample`; `defer` is refused by the existing
  misspelling guard, so a stale CI step fails loudly), the `fast` job's comment, research 99's
  header, the docs/05 heading "Deferred proofs (research 99)".
- Kept as named (no churn, and the names stay right):
  - `Basis::Deferred { owed }`: "the proof was not run; Prove would run it". A sampled decision
    records this basis too (§3.2), so one query lists everything a Sample run owes.
  - `Cx::proves()`, `Cx::defer(owed)`, `Cx::defer_at(owed, at)`, `op::deferred(&Brep)`,
    `Findings::unchecked`, `NetProof::Deferred`, `OffsetProof::Deferred`, record code 5.
- Doc changes: `Proofs`' doc today says "a proof whose answer picks a branch ... runs under
  both"; it becomes "under Sample, a site listed in the Sample ledger may take the pin's sampled
  decision; under Prove none is taken". `Basis::Deferred`'s doc gains "or a decision a Sample
  site took by samples".
- Why `Sample` and not keep `Defer`: the mode now does more than defer a proof; the word matches
  the pin's ("sampled" bounds, Certify Geometry off). The clash with `Basis::Sampled` is real
  (§8, objection 6); docs say in one line each: `Proofs::Sample` records `Basis::Deferred`;
  `Basis::Sampled` is parity debt under either mode.

### 2.2 One new call for decisions

```rust
impl Cx<'_> {
    /// A sampled decision taken at a Sample site (research 104 §3): noted for the result at
    /// `at` (the entity the decision made or kept, else the face it decided about, else None
    /// for the body), as `defer_at` notes a skipped bound. Only on the path `proves()` sends
    /// to the Sample branch; debug-asserts `!self.proves()`.
    pub fn sampled_decision(&mut self, owed: Owed, at: Option<Entity>) -> Basis;
}
```

- It is `defer_at` with the debug assertion and a separate ledger tag (`decision`), so the Sample
  ledger lists decision sites apart from bound sites. One sink (`Scratch::owed`, settled onto
  the result as `Brep::owe` places a note), one query (`op::deferred`). No second mechanism.
- `Cx::defer` and `defer_at` gain the same `debug_assert!(!self.proves())`.
- Sites below scx-brep with no `Cx` (scx-surface, scx-ssi) take a `Proofs` argument and return a
  `Sampled<T>`-style pair `(T, Option<Owed>)`; the caller holding the `Cx` notes it before any
  memo keep (research 99 §9.3 rule, unchanged).

### 2.3 Migration for SolidCraft (swap-time line, proposed)

> PF(SP-S1) Prove|Sample (research 104): `Proofs::Defer` is renamed `Proofs::Sample` (F5's
> mapping now reads: Certify Geometry off -> `Proofs::Sample`). Nothing else in the adapter
> changes for the rename. With Sample sites that take decisions (SP-S3 on), a Sample result may
> differ in topology from Prove's: the adapter keeps `op::deferred(&body)` per feature as its
> unchecked set (as `Findings::unchecked` today), re-runs under Prove a feature whose Sample run
> refused (the pin's eval.rs `CertifiedRetry`, an app choice, not a kernel retry), and on a
> Prove pass compares stamp digests (§3.4) and re-runs downstream features where they differ,
> with a notice naming the feature.

## 3. The contract

### 3.1 What a Sample site may do

1. A site is **named**: an `Owed` kind in the Sample ledger (docs/05 "Sample-mode proofs and
   decisions"), its doc giving the pin fn it follows, whether it is a *bound* (B) or a
   *decision* (C), and its Prove twin test (§5).
2. Its Sample branch **follows a pin route**: the pin's Certify-Geometry-off branch, ported as
   written in scx idiom; or, where the pin never proves that step in either mode, the pin's only
   route (e.g. the marcher's spans, `MarchCert`). No scx-invented sampled decision: a site with
   no pin route stays Prove-only. This is what keeps Sample from becoming a second home-grown
   kernel, and it is the port-speed lever (§4): the pin's code is the spec.
3. It is **one branch at one site** on `cx.proves()` (or the `Proofs` argument): the Prove arm is
   today's code, unchanged and bit-identical.
4. Every time the branch is **taken**, it notes (`defer`, `defer_at` or `sampled_decision`), even
   when no record is written (research 99 §9.3). A branch that ran but changed nothing still notes:
   the identity guarantee (§3.3) depends on it.
5. The result must still be **Full-clean** or a named refusal (ops build Full-clean, 12-12). A
   sampled decision never returns an invalid body; a body Full cannot pass is a defect, as under
   Prove.

### 3.2 What is recorded

- **Per entity.** A bound (B) lands on the record it bounds (`Basis::Deferred`). A decision (C)
  lands at:
  1. the entity the decision made or kept (the edge a sampled crossing made, the span vertices a
     sampled keep left, the face a sampled containment kept);
  2. else the result face that descends from the input face it decided about (a crossing the
     samples missed leaves no edge, but the face it would have cut is there);
  3. else the body (`at: None`), so the body is never listed as owing nothing.
- `op::deferred(&body)` lists every one, with its kind. Empty means: nothing in this body came
  from a Sample branch.
- Sampled (A) dominates in `Basis::join`, as now: a Deferred mark on an entity that also owes
  parity debt shows as Sampled. For decisions that is a loss of information, so
  `op::deferred` also reads the `Owing` notes, not only bases (a note keeps its kind even when
  the entity's basis is Sampled). SP-S2 builds this.

### 3.3 Prove never takes a Sample site; zero notes means Prove's body

- **Under Prove no Sample branch runs.** Enforced three ways: the debug assertion in the three
  `Cx` calls; the ledger lint (a Sample-ledger kind is given only through those calls or a
  `Proofs` match arm naming `Sample`); and a main-gate assertion that `op::deferred` is empty
  for every corpus case built under Prove (no extra build: it reads results the gate already
  has).
- **Zero notes, same body.** Under Sample, a result with `op::deferred` empty is the Prove result,
  byte for byte. This follows from rule 4 plus the memo rule (a Prove caller never reads a
  Sample-filled entry; a Sample hit on a Sample-filled entry notes). The `fast` job checks it on
  every corpus case (§5.2). It is what makes mismatch detection cheap.

### 3.4 Prove later, and mismatch

What SolidCraft sees, feature by feature, under Certify Geometry off:

| Sample run | What the app does now | On a Prove pass (export, Certify on, explicit "certify", idle) |
|---|---|---|
| built, no notes | shows the body; certified | nothing to do: it *is* Prove's body (§3.3); the model cache may store it under both mode keys |
| built, bound notes only (B) | shows the body; faces listed unchecked | prove in place where the body holds the inputs (F4 `prove`, PF2486), else re-run the feature under Prove |
| built, decision notes (C) | shows the body; faces listed unchecked | re-run the feature under Prove from its inputs, then compare (below) |
| refused | re-runs under Prove once (the pin's eval.rs behaviour) | — |

- **Mismatch is a topology and naming difference, not a geometry one.** Geometry differs
  within the stated bound by design (other knots). The app compares the stamp digest it
  already keeps (12-11 save-stamp ruling: digest of group counts) of the Sample body and the
  Prove body. That costs O(entities), no geometry.
  - Equal: swap the Prove body in; downstream features re-run under Prove in the same pass
    (their inputs changed by bytes), each again comparing digests.
  - Different: swap it in, re-run downstream, and show a notice naming the feature ("certified
    rebuild changed <feature>"). If a downstream feature now refuses, it shows its refusal.
  - Prove refuses where Sample built: the feature shows Prove's refusal (the certified answer
    wins) with the same notice.
- **Where the Prove pass starts.** At the first feature whose Sample result has notes; every
  earlier feature is already Prove's body. That is the saving: a model whose features hit no
  Sample site pays nothing.
- scx has no retry in any of this: every re-run is the application's choice on a recorded fact.

## 4. How this speeds porting

### 4.1 Pin fast-mode branches that become portable as written (C, and B left over)

From `Kernel::uncertified()` call sites at ba1011fe0d and the ledger. Each was `not-needed` or
`partial` only because scx had no mode that may decide by samples.

| # | Pin site | Ledger state today | Kind | scx site it lands on | Proposed Owed |
|---|---|---|---|---|---|
| 1 | `surface::surface::p10::LsiGlobalSolver::add_sampled_roots` (p10.rs:1063); the Boolean's ray crossings it feeds (#25788) | not-needed | C: how many line/surface roots, so inside or outside | `scx_surface::nurbs_hits::intersect` callers that classify points (boolean containment, stitch orient votes) | `SampledRoots` |
| 2 | `blend::fillet_intersector::FilletIntersector::skin_splits`, the `held && k.uncertified()` arm (fillet_intersector.rs:2643): "the samples decide: a span they pass is kept" | replaced (certified march) | C: span kept or split | `scx_blend::trace` span acceptance | `SkinSpanKept` |
| 3 | `surface::procedural_blend::convert::adopt_unchecked_definitions`, `adopt_unchecked_offset`, `definition_surface`'s fast read, `ExactRound::recertify` (#26512, #26622) | not-needed / replaced | C: a recorded net taken as stated on read instead of re-proved (a failed proof would refit or refuse) | scx-record blend and offset reads, `scx_rig::record::open` / `scx_import_sc::build_as` (already defer kept trims, PF2828) | `NetOnRead` |
| 4 | `topology::edgeuse::p3::sampled_other_trims_gap` (#27716) | not-needed ("only lets the pin lower an edge's raise") | C: a recorded edge accuracy lowered to the sampled gap, which later coincidence tests read | `scx_brep::Draft::fitted_loops` (beside PF2481's `PcurveEdgeGap`) | `OtherTrimsGap` |
| 5 | `topology::edgeuse::p3::trim_gap_parameters` (#27716, new at ba1011fe0d) | not-needed | B or C (to classify in its slice) | same as 4 | with 4 |
| 6 | `offset::offset_executive::p1::offset_sheet_surface`'s sampled branch (p1.rs:4012/4023) | duplicate | B (PF2827 may already cover it; verify) | `scx_offset::moved_round` | `OffsetFit` (existing) |
| 7 | The marcher's spans: the pin's marcher has no span proof in either mode | (PF2483 closed unbuilt: every refusal fed a decision) | C: research 99 §9.1a option (c), first construction kept | `scx_ssi::general::march::March::certify` | `MarchCert` (Owed 182, reserved, never landed) |
| 8 | SolidCraft's own fast-mode tests (`kernel-solidcore` `rigor.rs` tests, `tests.rs` fast fillet/shell cases) | not portable (no mode) | tests | scx twin tests (§5) | — |

Not portable, with reason: `nurbs::b_spline_surface_n_lib::p2::coons_side_seams`' fast readings
(p2.rs:3553): scx never builds that corner patch (ledger not-needed for that reason).
`geom::certificates::Rigor::of`, `surface_cache` keys on `uncertified()`: caches, covered by the
memo rule (research 99 §6).

### 4.2 Why it is faster to port

- **No per-caller classification.** Under the 12-09 rule a site's slice had to find which call
  paths were bound-only and hard-wire every decision caller to Prove (research 99 §9.1); PF2483
  died on that (every march refusal feeds a decision). Under Sample the pin's fast branch is
  ported as written, decision callers included, and the Prove twin test checks the other arm.
- **No new sampled code to design.** The pin's fast branch is the spec; the 12-01 Sampled rules
  (scx idiom, typed refusals, named Owed) apply to it.
- **Pin parity for SolidCraft's default.** New SolidCraft designs run with Certify Geometry off,
  so the pin results users see are fast-mode results. Ported fast branches make scx's Sample
  results comparable to them, case by case, and make the app's fast tests (row 8) portable.
- **Certification no longer costs speed (tier L).** When an A site is certified (SP-L1), its
  pin sampled code need not be deleted: it can stay as that site's Sample branch where measured
  faster, so the kind moves from the Sampled ledger to the Sample ledger.

### 4.3 What does not get faster

- A (parity debt) ports are unchanged: they were already allowed under both modes.
- Prove must still match the pin's certified mode; a pin feature whose certified route scx lacks
  still needs that route (or an A port) before the swap. Sample does not stand in for it.

## 5. What stays forbidden

- **No Sample branch under Prove**, ever (§3.3). A Prove result never carries a Sample-ledger kind.
- **No silent wrong body.** Every sampled decision is noted per entity (§3.2) when taken. A
  Sample result that differs from Prove with `op::deferred` empty is a defect (the gate fails it).
- **No invalid body.** Sample results are Full-clean or a named refusal, checked by a Prove-mode
  Full check in the gate.
- **No scx-invented sampled decision**: only pin routes (§3.1 rule 2).
- **No retry**, in scx, around a Sample branch: the Prove re-run is the app's.
- **No Sample-only capability**: a case may not be built only under Sample. Prove refusing where
  Sample builds is a listed difference with a row (§6.2), never a goal; such a row is worked by
  giving Prove the capability, not by keeping the difference.
- **Determinism**: Sample is as deterministic as Prove (the pin's fixed sample counts ported as
  written, seeds from `Settings`).

## 6. Test plan

### 6.1 Every Sample site has a Prove twin test

- In the site's crate: one test that builds the site's case under both modes and asserts
  - under Prove: no note of the site's kind; the certified answer (closed form or pin truth);
  - under Sample: the kind noted at the expected entity; Full-clean or the same named refusal;
  - the expected relation between the two (same topology for B; for C, the stated difference
    or "same here").
- The site's Owed doc names the twin (`Twin: crate::path::test`); `cargo xtask sampled-ledger`
  prints it and `cargo xtask lint` fails a Sample-ledger kind with no twin that exists.
- Where the pin has a fast-mode test for the site, it is ported as the twin's Sample half, with
  the pin's numbers (pin probe under the application's `Rigor::Fast`).

### 6.2 CI runs both modes

- **Main gate (every run):** progress tests under Prove as now, plus the new assertion that
  `op::deferred` is empty for every built case. No extra build or op.
- **`fast` job** (exists, PF2484; runs on main and on `fast-mode` branches): progress tests under
  `SCX_DIFFTEST_PROOFS=sample`, against the count files blessed under Prove. Rules change from
  "same outcome everywhere" to:
  1. a case with no notes: same outcome, topology and values as Prove (the identity of §3.3;
     values exact where the count file is exact);
  2. a case with notes: Full-clean or a named refusal; same outcome as Prove unless it is in
     `SAMPLE_KNOWN` (today's `DEFER_KNOWN`, renamed), each entry `(side, case, row, kind)`
     naming the Sample kind that explains it; an unlisted difference fails, and a listed one
     that no longer differs fails (the KNOWN lists' rule);
  3. a Sample run is run twice on a few cases and compared byte for byte (determinism).
- CI time: the `fast` job's wall time is about the rig job's today. A site slice that adds
  cases reports per-job times before and after (12-06 CI SPEED) and shards before slowing it.
- Every Sample-site branch name carries `fast-mode` so the job gates it.

### 6.3 Costs

Each site slice measures op-only `instructions:u` on its cases under Prove (must be unchanged,
bit-identical results) and Sample, and the pin's op under `Rigor::Certified` and `Rigor::Fast`
on the same cases (one call per process). A Sample branch slower than Prove is not landed.

## 7. Staged rows (proposed; the coordinator numbers them)

Tier S (rename, contract, first sites):

- **SP-S1** Rename `Proofs::Defer` -> `Proofs::Sample` (research 104 §2.1): all crates, CI env value
  `sample`, docs 05 heading, research 99 header, `DEFER_KNOWN` -> `SAMPLE_KNOWN`; no behaviour
  change, results bit-identical under both modes; plus the swap-time line (§2.3). Mechanical:
  Sonnet.
- **SP-S2** Contract plumbing (§2.2, §3.2, §3.3, §6.1-6.2): `Cx::sampled_decision`; debug
  assertions in `defer`/`defer_at`/`sampled_decision`; `op::deferred` reads `Owing` notes so a
  decision on a Sampled entity keeps its kind; ledger split into bound and decision kinds with a
  `Twin:` line and its lint; main-gate assertion (Prove results owe no Sample kind); `fast` job
  rules 1-3. No site converted; tests of the plumbing on a constructed site.
- **SP-S3** First decision site: `MarchCert` (§4.1 row 7), research 99 §9.1a option (c) under
  Sample: keep the marched vertices, record a sampled span error, no knot-line, turn or mid
  vertices; the pin's route (its marcher proves no span). Measured share 7.6% of booleans op work
  (12-09 FM4). Owed 182 (reserved). Lands only if Sample op-only falls and the `fast` job passes.
- **SP-S4** `NetOnRead` (§4.1 row 3): opening a document under Sample takes recorded blend and
  offset nets as stated (the pin's adopt_unchecked_*), beside PF2828's kept trims; this is what
  SolidCraft pays on every open with Certify Geometry off.

Tier P (more sites, each its own slice, in this order of expected gain):

- **SP-P1** `SampledRoots` (§4.1 row 1): the pin's sampled line/surface roots and the Boolean's ray
  crossings under Sample (#25788).
- **SP-P2** `SkinSpanKept` (§4.1 row 2): the pin's sampled span keep in the blend trace.
- **SP-P3** `OtherTrimsGap` with `trim_gap_parameters` (§4.1 rows 4-5, #27716).
- **SP-P4** Verify `offset_sheet_surface`'s sampled branch is PF2827's (§4.1 row 6); ledger only
  if so, else port.
- **SP-P5** Port SolidCraft's fast-mode tests (§4.1 row 8) as twin tests, in PF3018's batch style.
- **SP-P6** Re-open PF2480 (`FitWithin`, moved to L 12-09 for lack of a refinement-only caller):
  under Sample its decision callers may take the fit's sampled estimate only where the pin's fast
  mode does; find the pin twin first, else close.

Tier L (certifying, paying down):

- **SP-L1** When an A kind (parity debt) is certified, keep its pin sampled code as that site's
  Sample branch where measured faster than the proof; the kind moves from the Sampled ledger to
  the Sample ledger with a twin test. Where not faster, delete it (one path).
- **SP-L2** F4 `scx_ops::prove` (PF2486) extended: proves bound notes in place; reports decision
  notes as "re-run under Prove" for the app.
- **SP-L3** Per Sample decision site: where a certified decider as cheap as the samples is found,
  replace the Sample branch and delete the kind (Sample == Prove there).

## 8. Adversarial review

1. **"Two implementations per behaviour" (04, 12-01; research 80 ruled #25181 not needed for
   exactly this).** True, and it is the owner's 12-12 choice for Sample. The cost is bounded:
   only pin routes (§3.1 rule 2), one branch at one site, each a named kind in a ledger with a
   twin test, and tier L either deletes the branch (SP-L3) or keeps it for measured speed
   (SP-L1). The Prove arm stays the one certified implementation.
2. **"A sampled decision can make a valid-looking wrong body."** A missed crossing gives a body
   that is Full-clean and wrong. That is why the decision is noted where it happened, falling
   back to the face it decided about and then the body (§3.2), so the body is never shown as
   certified, and why the app's Prove pass re-runs every feature with a decision note. What is
   forbidden is *silent*: wrong with no note. The gate checks the converse cheaply (no notes =>
   Prove's body).
3. **"Zero-notes identity rests on every site noting; one missed call breaks it unseen."** The
   `fast` job checks identity on every corpus case with no notes, so a missed note shows as a
   failure on any case that reaches the site. A syntactic lint (a `Proofs::Sample` arm or a
   `!cx.proves()` branch with no noting call in it) narrows it further; SP-S2 decides whether the
   lint is reliable enough to add or only the gate is.
4. **"Sample is still not the pin's fast mode, so 'parity' is a stretch."** Agreed: scx's Sample
   has refinements the pin lacks (offset and fit deferral) and the pin has sites scx will not take
   (coons seams). The swap's parity target stays Prove against the pin's certified mode. Sample
   parity is per site, measured against the pin under `Rigor::Fast`, and stated in each slice.
5. **"Mismatch handling moves work and surprises into SolidCraft."** SolidCraft does this today
   with the pin: fast features re-run certified on failure (eval.rs), faces built fast are
   `unchecked_faces`, `prove_unchecked` proves on demand. The new part is a topology change on the
   Prove pass; the stamp digest it already keeps detects it in O(entities), and the notice names
   the feature. A design whose features hit no decision site sees nothing new.
6. **"`Proofs::Sample` records `Basis::Deferred`, while `Basis::Sampled` means parity debt under
   either mode: the names invite mistakes."** The clash is real. Alternatives: rename
   `Basis::Sampled` to `Basis::Debt` (touches 108 kinds' docs, the record word `sampled`, count
   files' `built sampled`, the swap gate's language: large churn); or `Proofs::{Prove, Fast}`
   (the owner named Sample). Recommended: keep both names and put the one-line distinction in
   each doc (§2.1). Open for the owner if he prefers otherwise.
7. **"Sample may build where Prove refuses: the user designs on a body that cannot be
   certified."** The pin's fast mode can do the same. Here it is a listed `SAMPLE_KNOWN` row, never
   a target (§5), and the Prove pass shows the refusal on that feature. If such rows become common,
   the rule tightens to "a Sample site may not turn a Prove refusal into a build", checked by the
   gate.
8. **"Maintaining both modes doubles test time."** The twin tests are unit-sized. The corpus runs
   twice only in the `fast` job, which exists and runs apart from the main gate. The main gate's
   new assertion reads results already built.
9. **"Why not move A sites to Sample-only, so Prove is truly certified?"** Prove would then refuse
   about 410 case listings the pin's certified mode builds, and the swap runs under Prove (12-06).
   That would trade parity for a label. Rejected; SP-L1 gets there site by site as proofs land.
10. **"Decisions noted on a face that descends from an input face is vague for splits and
    merges."** A split face carries the note on every piece; a merged face carries it if any
    source did. Over-marking is safe (a face listed unchecked that Prove agrees with costs a
    re-run, not a wrong answer); under-marking is the failure, and the body-level fallback covers
    it.

## 9. Open questions (for the coordinator, owner where marked)

- (owner) §8 objection 6: keep `Basis::Sampled` / `Proofs::Sample` as named?
- (owner) SP-L1: may a certified site keep the pin's sampled code as its Sample branch (two paths
  kept on purpose), or must certification delete it?
- (coordinator) Tier of SP-S3/SP-S4: S as briefed, or P late with the other perf rows (the 12-12
  ruling gave no timing; the open-list asked "P late vs sooner").
