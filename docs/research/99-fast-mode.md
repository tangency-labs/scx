# 99. Fast mode: deferring refinement-only proofs (PF2479)

Status: 12-09, design (F0) and plumbing (F1, builder fast-mode-1). Ruled 12-09: implement fast
mode under the rule "a refinement-only proof may be deferred, never a decision". This replaces
the 11-29 "no preview tier" row of docs/04. Pin: ba1011fe0d.
Trust: the pin READ, the cost shares MEASURED (12-08 profile of 45 corpus cases), the design
JUDGED. §9 is the adversarial review and what changed because of it; its §9.1 leaves one
question open for the coordinator (whether a site may swap to the pin's sampled refinement).

## 1. What the pin does (READ)

- The application's "Certify Geometry" setting (off for new designs) runs the pin either
  certified or fast (#25181). It reaches the kernel as one flag per evaluation.
- Under fast, about twelve sites take a sampled answer in place of a proof (#25181, #25756,
  #25785, #25794, #25788, #26339, #26413, #26512, #26622, #27716, #27647, #28257):
  - the fillet section Gⁿ certificate becomes a sampled span error;
  - procedural blend convert and recertify, variable-round skin samples and the Coons seam
    readings are sampled;
  - edge tolerance raises are sampled (#27716: `sampled_trim_raise_distance`,
    `sampled_other_trims_gap`, `sampled_trim_gap`);
  - offset sheets take the construction's own bound;
  - line/surface crossings add sampled roots, and Boolean ray crossings are sampled (#25788).
- The pin's body record is the same in both modes (scx's is not: §5). The application remembers which faces were built
  fast and proves them on demand (for export, a check, or a certified re-run). A feature that
  fails fast is re-run certified. A certified evaluation never reuses a fast answer from the
  pin's certificate store, and the model cache keys on the mode.
- Measured on 13 corpus cases: fast saves a median of about 20% of the pin's op time (0-74%),
  with identical results apart from last-bit volume differences.

## 2. Where scx stands

- scx proves every recorded accuracy. There is no mode; research 80 ruled #25181's sampled
  mode "not needed" (a second implementation of one behaviour), and the ledger marks the
  #27716 functions not-needed for the same reason.
- What there is to build on:
  - `Cx` and its `Settings`, the per-call carrier of every choice that may change an answer
    (seed, budget). No thread-local, no global.
  - `Basis` (scx-num `cert`): `Measured`, `Certified`, `Unproven`, `Stated`, and
    `Sampled { owed }`, where `Owed` names a missing proof with its pin method and a fixed
    record code. `Basis::join` makes a value read from a Sampled one Sampled.
  - `op::sampled_warnings` and `cargo xtask sampled-ledger`, which list Sampled sites and
    cases per kind. The swap to scx waits on that ledger (04, 12-01).
- Where the time goes (12-08, 45 cases, op instructions only):
  - proofs are 76% of op work (median 70%);
  - **refinement-only** proofs, whose result is a recorded accuracy and not a branch, are
    59% (median 52%);
  - four refinement-only sites take 47% of all op work (table in §5).

## 3. The rule

**Fast defers a refinement-only proof. It never changes a decision.**

- A *refinement-only* proof bounds a value that is already chosen: how far a fitted curve is
  from its source, how far a pcurve's image is from its edge, how far a stored net is from its
  definition. Its answer is a number recorded on an entity.
- A *decision* is anything whose answer picks a branch: split or not, cross or not, inside or
  outside, refuse or not, which root, how many roots. Decisions keep their proofs in fast mode.
  So scx does **not** adopt the pin's sampled line/surface roots or sampled ray crossings:
  fast scx is narrower than the fast pin, and changes no topology.
- A guarded site runs the same construction and computes the same value in both modes. Under
  fast it skips the proof of the value's bound and records the bound the construction states
  (its own error estimate), marked as deferred. One implementation per behaviour stays: one
  branch around one proof call, never a second algorithm.
- **Where the proof drives refinement.** Some refinement-only proofs also decide whether to
  refine (a fit that inserts knots until the proof passes; a march that splits a span until
  it is proved). Under fast the site keeps its construction's own refinement test (the
  sampled estimate it already computes) and skips only the proof. The result can then have
  fewer spans or knots than under Prove. That is allowed only where (a) the construction's own
  test is the pin's (or the scx code's existing) sampled test, ported as written, and (b) the
  dual-mode gate (§8) shows the same topology, verdicts and refusals as Prove. A site where it
  does not is not converted. Each F2 slice states which kind its site is.
- **Two kinds of site** (§9.1). Each F2 slice classifies its site: (a) a pure bound deferral,
  where the geometry is the same and only the proof is skipped; or (b) a swap to the pin's
  sampled refinement, where the geometry differs. Only call paths whose result is a bound are
  converted; every decision caller is hard-wired to Prove, so `Proofs` is an argument per
  call, not per function. Type (b) needs its own ruling before it is built.
- **A proof whose failure refuses is a decision.** Where a failed certificate makes the op
  refuse (an "off" pcurve gap that becomes a `PastReach` refusal, say), skipping it could turn
  a refusal into a build. Such a branch keeps its proof under fast; only the bound of a value
  that is accepted either way may be deferred.

## 4. The carrier: `Settings::proofs`

```rust
pub enum Proofs { Prove /* default */, Defer }
pub struct Settings { pub seed: u64, pub budget: u64, pub proofs: Proofs }
impl Cx<'_> { pub const fn proves(&self) -> bool; pub fn defer(&mut self, owed: Owed) -> Basis; }
```

- `Proofs` lives in scx-num beside `Basis`, so a site below scx-brep (a fitter in scx-nurbs, a
  net in scx-surface) can take it as a plain argument; scx-brep re-exports it.
- A site asks `cx.proves()` (or reads its `Proofs` argument). The name avoids "rigor",
  "certify" and "stated", which already mean other things in scx and in the pin.
- `Cx::defer(owed)` returns `Basis::Deferred { owed }` and notes the deferral in the scratch
  (§6). A site below scx-brep that has no `Cx` builds the basis itself and its caller, which
  holds the `Cx`, notes it.
- The default is `Prove`. Every existing caller is unchanged, and every result under `Prove`
  is bit-identical to today's (F1's exit, §7).

## 5. Marking: `Basis::Deferred { owed }`

- A new basis, kept apart from `Sampled`:
  - `Sampled` is parity debt: the pin samples there even when certified, and scx owes the
    proof whatever the caller asked.
  - `Deferred` means the caller chose speed. The proof exists in scx and can be run later on
    the same inputs.
- `owed` names the skipped proof, an `Owed` kind like any other (a line of
  `cert/owed.rs`, a doc with `Owed: ` and the pin method). The four F2 kinds:

  | F2 row | site (scx) | share of op work | proposed kind | the pin's fast counterpart (to confirm in the slice) |
  |---|---|---:|---|---|
  | PF2480 | `scx_nurbs::fit::within` (`fit_within*`, its branch and bound `over_piece`) | 16.3% | `FitWithin` | the pin's sampled fit check (to find) |
  | PF2481 | `scx_surface::gap::pcurve_edge_gap` | 11.7% | `PcurveEdgeGap` | the #27716 sampled trim gap |
  | PF2482 | `scx_surface::blend::net` (`certify`) | 11.0% | `BlendNet` | the pin's `sampled_span_error` |
  | PF2483 | `scx_ssi::general::march::March::certify` | 7.6% | `MarchCert` | none known: the pin's marcher has no span proof (to confirm) |

  Codes and final names come from the coordinator when each slice starts.
- **Join order:** (since PF7569 a join keeps every debt; this is the order in which one leads.) `Basis::join` gives Sampled over Deferred over everything else. A value read
  from a Deferred one is Deferred; one that also carries parity debt stays Sampled (the debt
  outlives the caller's choice). Of two Deferred, the lesser kind is kept, for determinism.
  The join is for values read from records; a note settled on a result (`Brep::owe`) is not
  joined over a record that already owes a proof (row PF4462, reviews 1218zzHT, 1220zzIT): a
  retry's note goes where nothing is owed, so it never erases a skipped proof, and a decision
  that must go on its entity places a deferral it joins over again, or `op::settle` warns of it.
- `Basis::owed()` keeps meaning "the Sampled debt". `Basis::deferred()` gives a Deferred kind,
  and `Basis::owes()` either, for a reader that only asks "is this a proved bound?". Readers
  that today drop a record that is not a bound (a transform, a deform) treat Deferred as they
  treat Sampled: it is kept, since dropping it would read as a bound.
- **Record:** one new basis code in scx-record (`Deferred = 5`, word `deferred`, followed by
  the kind). F1 changes nothing else in the format, so no version bump. Proof state stored
  inside a surface or net (`NetProof`, a blend net's `SpanProof`, an offset's `ended`) has no
  Deferred state yet; the first F2 slice that defers such a bound adds one (§9.2). An an older reader refuses a
  older reader refuses a record holding the new code by its unknown tag. The model cache stores scx records, so a
  fast body and a certified one never share bytes.
- **Queries:** `op::deferred(&Brep) -> Vec<(Entity, Owed)>`, like `sampled_warnings`: each edge
  (its own record or a use's bound) and each vertex whose record is Deferred, with the least
  kind, in entity order. A face holds no record in scx; a deferred net bound (F2's
  `BlendNet`) lands on the face's edges' use bounds, which is where a reader of the face finds
  it (`Face::accuracy` reads them). If a face-level mark is needed later, it is the
  sampled-boundary work's per-entity location, not a second mechanism.
- **The ledger:** `cargo xtask sampled-ledger` lists Sampled kinds as now; a site that gives a
  kind as `Basis::Deferred { .. }` or through `defer(..)` is not a Sampled site. Kinds with
  Deferred sites are listed in a second section. The Sampled counts, which gate the swap,
  are unchanged by any F2 slice.

## 6. Caches: a Prove caller never takes a deferred answer

- **The scratch memo** (`Scratch::memo`): each entry records whether its fill deferred a proof.
  The scratch counts the deferrals noted through `Cx::defer`, and a hit on a deferred entry
  counts as one; a `Miss` remembers the count at lookup, and `Miss::keep` marks the entry
  deferred when the count moved. `Scratch::memo`
  hits only proved entries; `Scratch::memo_under(key, input, Proofs::Defer)` hits either. So a
  Prove caller, and any caller that does not say, never reads a deferred answer, and no memo
  key changes. Today's four memo callers (tight boxes, face integrals, shell signs) are
  queries that never defer.
- **Other caches** were checked (F1, 12-09):
  - body cells (adjacency, boxes, content hash) read the body's records, so a Deferred record
    gives a different content hash and its own cells;
  - the contract proof a body keeps (`Brep::contract_proof`) is written by scx-check, which
    proves under both modes (§7);
  - curve and surface trees, hulls and patch caches are derived from geometry only, so
    they are right for whatever geometry they hang on; but a fast site of type (b) builds
    different geometry, and the proof state a surface or net stores (§9.2) is not a cache
    but part of the body, recorded with it;
  - no global or thread-local cache holds a proof.
- An application that caches whole results keys them on the mode itself.

## 7. Checks and proving on demand

- Ops do not self-check (04, 12-08). `scx-check` keeps proving what it needs: a Full check of
  a body with Deferred records proves the bounds it reads (it trusts only Certified
  certificates), so a check does not get cheaper on a fast body. Whether the check should
  itself take `Proofs::Defer` is a separate ruling, after its cost on fast bodies is measured.
- `scx_ops::prove(&Brep, faces, &mut Cx) -> Done<Brep>` (F4, after the swap) reruns the
  deferred proofs from the body, through the same proof functions as the Prove path,
  refining where a proof needs it, and reports per face: proved, or unchecked where a fix
  needs the feature's inputs. `pcurve_edge_gap`, a blend net and a march read their inputs
  from the body (the surface, the edge and use, the net's definition, the two surfaces); a
  fit's source (an offset's progenitor, a lift, a meridian) is a feature input, so a face
  whose fit was deferred is unchecked unless the source is recorded. Re-proving a march can
  refine its curve or refuse (`Uncertified`); that, too, is reported, never retried. An unchecked face is where the application
  re-runs the feature under Prove; that is the application's choice, so scx has no retry.

## 8. The dual-mode gate

- The rig and difftest corpora run under `Defer` beside `Prove`.
- It runs at an unlimited budget: a fast run charges less work, so a budget refusal may
  differ by design.
- Topology, verdicts and refusals must match exactly. A Deferred record states an estimate,
  not a bound, so values (volumes, areas, accuracies) are compared against the Prove run's
  certified bound plus the estimate, and any estimate below the proved value is flagged.
- Every difference is a named row. A converted site whose difference cannot be explained as
  a bound goes back to Prove.
- It runs as its own CI job on each F2 slice, so the main gate stays as fast as it is.

## 9. Adversarial review (12-09)

A separate reviewer read this design, the four sites and their callers, and the F1 code. Its
findings, and what was done with each:

### 9.1 The four F2 sites are not plain deferrals (blocker for F2, not F1)

- **No site has a construction's own estimate beside its proof.** The premise of §3, "one
  branch around one proof call", does not hold for any of the four as they stand:
  - `fit::within`: the certificate *is* the refinement test. It picks which span to halve and
    when the fit is done; the module says a sample seeds a fit and never decides that it is
    good (`scx-nurbs/src/fit/within.rs`, module docs). Fast would need a sampled check: new
    code.
  - `pcurve_edge_gap`: the function is the bound; there is nothing beside it. The pin's
    sampled trim gap (#27716) was ruled not-needed and is not ported.
  - `blend::net`: a sampled path exists (`How::Sampled`, `to_nurbs_sampled`), but it halves
    on sampled distance, where the certified path divides by `parts_for(bound / allow)`. The
    knots differ, so the net is different geometry.
  - `March::certify`: its span verdicts add knot, turn and mid vertices; the only sampled
    twin (`general/sampled.rs`) re-traces the branch with different Hermite spans.
- **Their results feed decisions** at many callers: `NotWithin` refusals (scx-curve offset,
  revolved meridians), the kink search in `fit_pcurve` (`ended == Within`), a cusp refit's
  accept-or-next, a rail pcurve kept or dropped (scx-blend `closed`), the allowance recorded or
  an `Off::Gap` refusal (scx-blend `geom::within`), `SsiError::Uncertified`, the boolean's
  `loose` test choosing a refit, a net's `NotProved`, and `NetProof` readers that refuse on a
  net that is not Certified (scx-local walls, scx-offset).
- **Done:** §3 now says each F2 slice must classify its site as (a) a pure bound deferral
  (same geometry, only the proof skipped) or (b) a swap to the pin's sampled refinement
  (different geometry), and convert only the call paths whose result is bound-only; every
  decision caller is hard-wired to Prove (a `Proofs` argument per call, not per function).
  Type (b) is a second refinement rule for one behaviour; it needs a ruling per site before
  it is built. **Open for the coordinator:** which of options (a), (b) and (c) (§9.1a) is allowed under
  the 12-09 rule. If not, F2's saving shrinks to what type (a) sites give, which this review
  suggests is small for these four.
- **The shares overlap.** `fit_pcurve` uses `EdgeGap` as the fitter's span certificate
  (`fit_within_by(.., gap, ..)`), so the 16.3% and 11.7% double-count part of the same work.
  §10's saving is an upper bound until the shares are re-measured exclusive of each other.

### 9.1a The options for F2, per site (for ruling)

- **(a) Pure bound deferral.** The geometry is the same as under Prove; only the proof of a
  bound already chosen is skipped. None of the four sites has such a call path as a whole
  (above); a slice would have to find the bound-only callers inside each.
- **(b) The pin's sampled refinement.** Under Defer, the site refines by the pin's sampled
  test instead of the proof (as `How::Sampled` does for blend nets). The geometry differs
  from Prove's; it is a second refinement rule for one behaviour.
- **(c) First construction only.** Under Defer, the site keeps its first construction, with
  no refinement, and records that construction's sampled error as Deferred. The Prove path is
  unchanged. What (c) costs at each site, judged from the code (READ, not measured):
  - `fit::within`: the first construction is the search's first fit, one span (two for
    degree 2 with both directions held). Its error is almost always past the aim, which is
    why the search halves. Callers compare the fit with the aim (`NotWithin` in scx-curve's
    offset and the revolved meridian, `ended == Within` in `fit_pcurve`, a cusp refit's
    accept-or-next), so under (c) they would refuse or take the other branch on nearly every
    curved case. (c) is not usable here unless those callers accept a Deferred fit past the
    aim, which would be a decision changed.
  - `pcurve_edge_gap`: there is no construction to keep; the function only bounds a pcurve
    that exists. (c) means recording a sampled gap instead of the bound, which needs a
    sampler (new code; the 12-08 probe's 64-point chord distance cost 0.1% of the proof). Its
    decision callers (an "off" gap becomes a `PastReach` refusal; scx-blend's rail pcurve kept
    or dropped; scx-import-sc's `collapses`; the allowance or an `Off::Gap` refusal in
    scx-blend `geom::within`) must keep Prove, since a sampled miss could accept an edge the
    proof refuses. So (c) saves only on callers that only record the gap.
  - `blend::net`: the first construction is the net at its initial pieces (the stations
    before any bisect or divide). Under (c) each span would record its sampled span error
    (`sampled`, one mid-station solve, about 5% of the proof). Where an initial span's error is
    past the allowance, `proved()` gives `NotProved` and the `NetProof` readers that need a
    Certified net refuse (scx-local walls `WallNotCertified`, scx-offset's net reads); how
    often that happens is not measured. Today those readers refuse a Deferred net in any case
    until `NetProof` has a Deferred state (§9.2).
  - `March::certify`: the first construction is the marched vertices, whose own step control
    already aims at the tolerance. (c) keeps them, with no knot-line, turn or mid vertices,
    and records a sampled span error (Newton projections at span midpoints, estimated at about
    half the proof's cost). The cuts at knot lines and extremes are structural: per-patch
    pcurve fitting and the boolean's `loose` test read them. Without them the boolean would
    take its sampled refit or refuse (`uncertified`) on more branches, and a traced curve
    turning inside a span could be off by more than its estimate near tangency.
  - In short: (c) works best at `March::certify` and `blend::net`, where the first
    construction already aims at the tolerance, and does not work at `fit::within`, where it
    does not. Each still needs the dual-mode gate (§8) to show no refusal moves.

### 9.2 Certification state inside surfaces and nets (blocker for F2)

- `Procedural { bound, ended }` gives `NetProof::Certified` when the fit ended Within, and its
  row records `Basis::Certified`. A revolved meridian's fit feeds that bound. So a deferred
  `FitWithin` would surface as a Certified net bound that Prove readers trust
  (`pcurve_edge_gap`'s pad by `Procedural::bound`, scx-check's `NetProof` reads, scx-mass).
- A blend net's per-span `SpanProof` is written in the blend record and re-proved on read only
  when claimed Certified.
- **Done:** §5 and §6 now say so. Rule for F2: a site may defer a bound stored inside a
  surface or net only after `NetProof`, `SpanProof`, the blend record's proof tag and the
  offset's `ended` tag carry a Deferred state; the slice that first needs it adds it. F1 adds
  none of these, as no site defers yet.

### 9.3 F1 plumbing (fixed in F1 or recorded)

- **Nested memo hits (fixed).** A Defer fill that *hit* a deferred inner entry did not move
  the deferral count, so the outer entry would have been kept as proved. A deferred hit now
  notes a deferral (`Scratch::memo_under`), and a test covers it. Rule for F2: note when the
  fast branch is *taken* (`cx.defer`), not only when a record is written, since a fast branch
  can change a path without writing a record.
- **Notes from sites below scx-brep.** A site with no `Cx` returns its basis and its caller
  notes it; if that caller notes after an inner memo keep, the mark is lost. F1 keeps the
  counter rule (no memo key changes) and adds the condition: a fill that may defer takes the
  `Cx`, or notes before any keep. The alternative, `proofs` in every memo input, is simpler
  and was not chosen only because the four memo callers today are queries that never defer;
  an F2 slice whose fill defers may take it instead.
- **Sampled absorbs Deferred.** By the join order a Deferred entity that also owes parity
  debt is Sampled, and `op::deferred` no longer lists it. A retry note (`Brep::owe`) no longer
  makes a Deferred edge Sampled: it goes where nothing is owed (row PF4462). Accepted as ruled in the plan: certifying a Sampled entity
  re-runs its construction under Prove, which runs the skipped proof too. F4's `prove` must
  therefore also treat Sampled entities built under Defer as unproved; recorded for F4.
- **Readers of `.owed()`.** Readers that keep a record that is not a bound (a transform, a
  deform's scale and widen) now keep Deferred too (`Basis::owes`). Readers that place a retry
  or Sampled note (the boolean's imprint and `record_pair`) treat a Deferred edge as free, which
  is the join order above; `Brep::owe` does not (row PF4462): a retry or deferral goes only
  where nothing is owed, and a decision joined over a deferral places it again or names it
  back to be warned of. scx-blend's `pass_on` (a merged
  vertex) passes only Sampled; a Deferred vertex merged into a Certified one loses its mark.
  No vertex is Deferred before F2, so that is left to the blend site's slice (named in the
  hand-back).
- **The ledger scan is syntactic (fixed in part).** `Basis::Deferred` must name its kind at
  the site (`owed: Owed::X`), else the lint fails; `defer(..)` counts only on a receiver
  named `cx` (or a field `.cx`). Both are tested.
- **Old readers.** Basis code 5 makes a reader older than F1 refuse a record holding a
  Deferred basis, by its unknown tag. Accepted: the model cache rebuilds from history.

### 9.4 Checks and the gate

- scx-check trusts a recorded basis only where it is Certified, and only in the import and
  stitched scopes, so Deferred records are re-proved under Prove, as §7 says. The trust gap is
  the surface-internal state of §9.2, handled there.
- **§7's "self-contained" is not true for `fit::within`.** Its source (an offset's
  progenitor, a blend lift, a meridian, a cusp source) is a feature input, not in the body.
  §7 now says `prove` reports such a face unchecked unless the source is recorded, and that
  re-proving a march can refine its curve or refuse (`Uncertified`).
- **The gate (fixed in §8).** A Deferred record states an estimate, not a bound, so values are
  compared against the Prove run's certified bound plus the estimate, and any estimate below
  the proved value is flagged. Refusals by budget differ by design (a fast run charges less
  work), so the gate runs at an unlimited budget.
- **Small points.** `PlainCx::metered` and `Settings::new()` inside an op silently prove,
  which is safe but loses the saving; F2 lists those call sites on its paths. About 15
  `fit_within*` callers in 10 crates and about 12 `pcurve_edge_gap` callers would take a
  `Proofs` argument; scx-check's own calls pin `Prove`.

## 10. Order of work

| Step | Work | Rows | Exit |
|---|---|---|---|
| F0 | This design, with its adversarial review | PF2479 | — |
| F1 | Plumbing: `Settings::proofs`, `Basis::Deferred` and its record code, the join order, the ledger split, the memo rule, `op::deferred`. No site converted. | PF2479 | bit-identical under Prove; no cost change |
| F2 | The four sites of §5, one slice each, each with its Owed kind and before/after counts under both modes | PF2480-PF2483 | dual-mode gate (PF2484) |
| F3 | The pin's other refinement-only fast sites mapped to scx: fillet section Gⁿ, procedural blend convert and recertify, variable-round skin, edge tolerance raise, Coons seams, offset sheet bound | PF2485 | dual-mode gate |
| F4 | `scx_ops::prove` on demand | PF2486 | — |

Expected saving (an upper bound until the F2 sites are classified, §9.1): refinement-only proofs are about 59% of op work, sampled replacements cost
about half of what they replace, and proof speed-ups that change no bit already recover part
of it. A realistic fast saving on top is 20-40% of op time on blend- and offset-heavy cases,
near zero on plain Booleans, in line with the pin's median of 20%. Measure after F2 before
staffing F3.
