# solidcorex: testing

How solidcorex is proved to work, as fast as possible. Section 1 is about solidcore's goldens, which
solidcorex does not carry; it was measured on 2026-11-25 (section 1.1). The rest is the plan, brought in
line on 11-26 with the decisions in `04-decisions.md` section 1 and with `01-architecture.md` sections 8
to 10 (changed 11-26, see 01 §9). The other suites' times were not measured.

## 1. What the golden runs cost today

solidcore pins behaviour with bit-for-bit dumps across 283 golden units (the goldens crate is about
430,000 lines), plus about 8,650 test cases in and beside the kernel.

The dumps pin more than answers. Seen in one week of work:

- rows moved because a cache flag changed from filled to empty;
- rows moved because one edge landed in a different storage slot, shifting every index-based digest;
- rows moved by 4e-11 in a tolerance and 2e-12 in a mass.

Each needed a derivation, a ledger digest, and edits to other modules pinning the same rows. Most of the
effort on every results-changing change went into rows where nothing a user could observe had changed.

They are also coarse about meaning: a run of 49 chosen units reported "nothing moved" for a change that
did move a point by 2e-6. It took all 283 to see it.

### 1.1 Measured, 2026-11-25 (solidcore main d476017e2)

- **Size.** 283 units, 591,833 golden rows (168 MB in `expected/`), plus 302 known-failing cases in 12
  units that run but are not compared. About 381k rows (64%) are seeded generated cases. 3,356 rows record
  an error as the expected result and 189 a rejected input.
- **Mostly hashed.** About 206M numbers are recorded; about 200M (97%) only as per-256-entry block sums,
  which a non-finite entry makes uninformative (solidcraft #17001: 117 of 141 real changes invisible).
- **Time.** CI (16 vCPU): 4 min 15 s for every unit, after about 3 min building the binary from cache.
  Serial: 74 to 81 CPU-minutes (`reports/goldens/times.tsv` from two worktrees). 163 units take under a
  second; the 20 slowest take 70% (`blend.fillet_executive_p3` 350 to 550 s, `intersect.curve_class_p4`
  190 to 340 s, `blend.feature_executive` about 300 s).
- **Churn.** In the month to 11-25, 265 of 2,921 commits changed `expected/` (+646k / -53k lines). The
  cost is the bless, justify and review cycle and the rebase conflicts, not the run.
- **No oracle.** The goldens were seeded from Rust's output on 2026-11-06, when the C++ comparison was
  removed (#2816). They bless invalid bodies (#14676, #17716), and some generators redraw inputs until
  the kernel accepts them (#15395). The cases with real expected answers (`--solidcraft-cases`,
  `--ssi-corpus`) are report-only, not gated.

## 2. Principle

Changed 11-27 (04 §1): results are validated against known truths, not against solidcore's outputs.
A result may change whenever the new one is equally or more correct. This replaces the 11-26 text,
which made the pin the oracle.

- **Against the truth: the oracle.** Exact or higher-precision references, closed forms, known roots,
  integrals and measures, and properties that need no reference: validity, algebra, metamorphic
  relations, determinism.
- **Against solidcore** (the pin, `06-licence-and-source.md`): the comparison harness, `scx-difftest`.
  It is a smoke detector. It finds inputs where behaviour changed, which are then settled against the
  truth (section 3). Agreement with the pin is evidence, not proof, and a disagreement is a question,
  not a failure of scx.

The goal is the fastest answer that does not give up much checking (04, 11-26). Whole-body comparison
is by outcome, never by dump.

## 3. The pin comparison (`scx-difftest`)

Changed 11-26 (04: results need not match solidcore bit for bit; they must be correct and
deterministic; see 01 §9.1).

- **Within tolerance of the pin, not bit-exact.** The default is 1e-12 relative (1e-300 absolute),
  with exact shape: variants, errors, integers, lengths and panics must agree. A test may widen the
  tolerance with `run_tol` and must say why. Exact agreement is still counted and printed. When
  `fmath` replaces the platform's transcendental functions (01 §8.3), layer 0's agreement becomes
  tolerance agreement too.
- **Determinism is separate and exact.** The same input twice gives the same bits (section 6). Being
  near the pin and being repeatable are two checks.
- **Layers 0 to 4 are compared function by function.** Today that covers `scx-num` and `scx-algo`
  (324 tests, 0 mismatches; 01 §9.1).
- **A disagreement is settled against the truth** (changed 11-27). Both sides are checked against an
  exact or higher-precision reference, or a known invariant. If scx is within tolerance of the truth
  and at least as close as the pin, the input is a pin defect. It is excused by a predicate over the
  input, never by a list of fingerprints, and every excused input is checked against the truth on each
  run; a defect that matches no input fails (`tests/diff/pin_defects.rs`; 04, 11-27). Otherwise the
  fault is ours and is fixed. A pin defect may be fixed in scx as soon as it is found; scx does not
  reproduce a known wrong answer to keep agreement.
- **A wide truth only bounds a result** (12-28). Where the volumes a case accepts span more than 1e-4
  of the volume (twice a symmetric tolerance; 1e-3 is taken where a case names none), a body that
  meets them lands `built bounded`: it passed a coarse volume condition and is not counted as right.
  A tighter independent reference (`TRUTHS`, `RESULT_TRUTHS`) lifts that; the pin's volume is none.
  The limit is a reason to look, and a narrower truth is no proof by itself. `tests/diff/wide_truths.txt`
  names every wide case and a test holds it to the cases both ways; those that were wide before the
  rule keep `truth` until each is looked at (PF11372). A tolerance spelt so that no suite reads it
  fails the run.
- **Bodies are compared by outcome**, through the pin-record converter, from the vertical slice
  (01 §10.2 steps 2 to 4) on:
  - topology up to isomorphism;
  - area and volume within tolerance;
  - the two-way distance between results, within the resolution plus the recorded accuracy;
  - validity.
  - There is no comparison of storage order, ids, cache state or dump hashes. Bit-for-bit agreement
    is not a goal (01 §9.1, "past layer 2").
- **Error strings** stay matched to the pin while the difftest compares them, then are free
  (01 §5.3, §12 item 2).
- A test is not edited to make a change pass (04, 11-25). A widened tolerance names its reason.

## 4. By layer

| Layer | What is tested | Oracle |
|---|---|---|
| `scx-base` | the fixed hash and `Rng`, disjoint sets of indices | known answers, and the properties each function states |
| `scx-fmath` | the elementary functions, the error-free transformations | a high-precision reference; CORE-MATH's worst cases and TestFloat's fused multiply-add cases; a table of the values per target (`scx-num`'s `fmath_pin`) |
| `scx-num` | arithmetic, transforms, interval operations | exact identities; for random inputs an interval result contains the true value; the pin as a smoke check |
| `scx-algo` | solvers, quadrature, bisection, box tree | functions with known roots and integrals; exact references where cheap; the pin as a smoke check |
| `scx-nurbs` | evaluation, derivatives, knot insertion, fitting | a slow reference evaluator; derivatives against finite differences; insertion leaves the curve unchanged; the pin as a smoke check |
| `scx-curve`, `scx-surface` | each kind's evaluation, closed forms, projection, intersection, certified bounds | analytic formulas; evaluate then project returns the parameter; a sampled distance never exceeds a bound; the ratio of bound to sampled distance is tracked so looseness is visible; the pin as a smoke check |
| `scx-brep` | construction, edits, sharing, `Changes` and `carry` | invariants: adjacency and sides consistent, every cell empty after both edit paths, an edit leaves untouched faces shared (`assert_kept`); the pin's provenance and history tests, ported |
| `scx-record` | the stored form | round trip keeps ids and bytes (a certified bound beside a blend's rail joint is no part of the record, and may grow once, on the first read); a second trip changes nothing |
| `scx-bodyq` | mass, classification, validity check, contact | mass against analytic values; the checker's findings on bodies broken on purpose; outcome against the pin as a smoke check |
| operation crates | Boolean, blend, offset, sweep, repair, ... | the properties of section 5; outcome against the pin as a smoke check |
| helpers (`scx-fates`, the feature families, ...) | what they add | the same properties, per feature, over the design corpus |

Batched evaluation is out of the first design (01 §9.4), so there is no "batched equals single" test
yet. If `eval_many` is added later, it gets one.

### 4.1 Where a test goes: normal test or case lab

A **normal test** is a Rust test: a unit test beside the function, or a test of a whole operation in a
crate's `tests/`. The **case lab** (`crates/scx-lab`) holds shapes with sliders that a person looks at and
that both kernels are measured on. A lab case costs far more: its points are built again and again, compared with the
pin's recorded answers, kept through every repin, and shown to people. So a normal test is the
default, and a lab case has to earn its place.

**1. Every fix gets a normal test.** It is the smallest shape that fails without the fix, built from plain
values, and it checks the geometry (builds, clean check, a volume or area known without a kernel, the faces
a user would see). This holds also when the shape goes into the lab.

- Fault inside one function, reachable with plain arguments: a unit test of that function.
- Fault only seen through an operation: a test of the operation, in the crate that owns it.

**2. A shape goes into the case lab only if all three are true.**

1. *Someone could draw it.* It is a part, or a detail of one, that a user could plausibly model.
2. *Its sizes matter.* Moving a slider changes what the right answer looks like (a face disappears, a round
   runs past an edge, two features meet), and there are at least two such changes worth watching.
3. *No case covers it.* No existing case has the same base solids joined in the same way with the same
   operation. If one has, add an option or a point to that case instead.

**An option or a case of its own.** An option changes one thing of the same part: a size, a place, a round or
a chamfer, which edges are picked, one more hole. With every value of it drawn, the pictures show one part. A part that
looks different is a case of its own, even where the operation is the same or the same fault shows in both; two
parts are never put under one name to keep the number of cases down. The lab takes 256 published cases
(`CASES_MOST`). An acid test stays one case, whatever its bodies.

**3. These stay normal tests, however interesting:**

- a contact that is only exact at one value, or a miss of about the resolution (1e-6 mm);
- a wrong answer of an inner function (a section, a trace, a containment test);
- one size of one shape, where the neighbouring sizes teach nothing;
- the wording or kind of a refusal, the order or number of things returned, speed or work counts;
- far from the origin, turned, or stored as NURBS, unless that is an option on a case that is there anyway;
- damaged or odd files.

**4. These go into the lab without meeting rule 2,** but still under rule 2.3 (an option if a case has the
shape): a shape a maintainer asks for or reports in the case browser, and a published acid test. It goes in
also while it fails; the failing step then names its row.

Each acid test has one point named `final`: the whole test, every stage at its published values, all its
bodies. Its note begins "The full acid test" and gives the volume derived without a kernel. A stage that only
an application can do (a joint, a driven motion) is named in the note as left out. While a stage fails, the
point stays and names that stage's row; it is never shortened to pass. An earlier stage keeps its own point
where the whole would hide a fault in it: volume and area are compared as a share of the whole, so a thin ring
beside a large ball is held closely only by itself.

**5. Points.** Each point shows something no other point of the lab shows. For each change of rule 2.2 take
one point on either side of it, and the exact value only where a user would type it (a radius of
half the wall). Add one NURBS twin per route, not per point. No sweeps of sizes as points, and no
points kept because they once failed: rule 1's test does that.

**6. Asking.** A new case is proposed before it is written, in two lines: the shape and the changes its sliders
show, and why neither a normal test nor an option on an existing case will do. An option or a point needs
no asking, but its commit says what it shows that no other does.

**7. Leaving.** A case that fails rule 2 and isn't covered by rule 4 is turned into normal tests: first the
tests with the known answers of its points, then the case goes. Points that repeat each other are dropped
the same way. Nothing leaves the lab while it is the only thing that shows an open fault.

| Example | Where | Why |
| --- | --- | --- |
| A block's side touches a ring within 1e-6 mm; the section comes back short | normal test | rule 3: one exact contact, an inner function |
| A tube standing on a tube, its edges rounded up to half the wall | case | the rounds stay apart, meet, then overlap |
| The same tube with other edges picked | option on that case | rule 2.3 |
| A disc with a pocket through its rim; a disc with a flat, its corners set back | two cases | they look different, though both round a cut disc's top rim |
| A teardrop and a lobe, each from one closed spline with a sharp corner | one case, two outlines | the same detail twice |
| A chamfer refused with the wrong size in its message | normal test | rule 3: a refusal |

## 5. Operations: properties, not dumps

- **Validity.** Every result passes the checker. The checker only reads (`check` takes `&Brep`) and
  never excuses a fault by widening a tolerance.
- **Measures against truth.** Volume, area, centroid against analytic values where they exist; otherwise
  against an independent estimate (a mesh at several resolutions with extrapolation; point sampling).
- **Algebra.** vol(A ∪ B) = vol(A) + vol(B) − vol(A ∩ B). A ∪ B equals B ∪ A. Cutting then joining
  restores the volume. A ∪ A equals A.
- **Geometry of the result.** A fillet face is tangent to its neighbours along its edges and has the
  stated radius at sampled points. An offset face is the stated distance from its source. A sweep's
  sections match its profile.
- **Metamorphic.** A rigid move or uniform scale of the inputs gives the moved or scaled result,
  within the resolution plus the recorded accuracy. Scaling by s scales volume by s³ and area by s².
- **Kept faces.** The kept-face count of an edit is as stated (01 §2.5).
- **Provenance.** `carry` against the ported provenance tests (01 §2.6).
- **Accuracy.** A result's recorded accuracies are at least the measured distances, and an accuracy past
  the resolution gives the warning, never a refusal (01 §4.2).

None of these mentions storage order or cache state, so they survive refactoring. One regression test is
added for each defect fixed.

## 6. Determinism checks

Changed 11-26 (01 §8.3). The rule is the same bits for any thread count, cache state, call order, or
save and load; across platforms, verified late.

- **Run twice.** Every case runs twice and the stored bytes are compared.
- **Cold and warm.** Every operation test runs cold (a fresh decode of the stored form, an empty
  scratch) and warm (cells and memos filled), and compares the stored bytes.
- **Thread count.** The fast tier runs one case per parallel site at 1 and at 3 workers. The full tier
  runs every case at both counts.
- **Cells.** Each cell has a test that fills it on two threads and compares the bits (01 §3.2).
- **Save and load.** Every case round-trips through the stored form and repeats, comparing bytes.
- **Lints and scans** (clippy `disallowed_methods`, an xtask scan) keep out what would break the above:
  hash iteration, `mul_add` outside `eft`, platform transcendentals outside `fmath`, thread-locals.
- **Across platforms, late:** a golden table of record hashes checked on x86_64, aarch64 and wasm32.
  Until then, `fmath_pin` (every `fmath` function) and `scx-algo`'s `xplat_pin` (expansions, `Affine`,
  extents, polynomial roots, local solvers) pin today's values; both run in `cargo xtask fast`.

## 7. Work as a test, and the performance gate

Deterministic counts are asserted in tests. Counts are exact and fast; timings are neither. Each of
these would have caught a defect found by measurement in solidcore:

- a repeated query builds no tree;
- a validity check builds each trim once;
- a read makes no body copy and changes no value;
- a proof is not recomputed for identical inputs;
- an edit of three faces leaves the caches of the others in place.

**Gate in CI** (01 §9.4, new 11-26). Each difftest and property case records `Report::work` and the
count of cells filled, as reported by the test harness's own `FaceCell` wrappers.

- These are compared with a committed baseline. A rise of more than 10% fails unless the change states
  why.
- The figures are outputs the library already returns, or test-side wrappers. The library keeps no
  counters of its own (04, 11-22). Comparison of work against the pin uses temporary local
  instrumentation.
- **Target (local, not a gate).** At the app switch, the design corpus regenerates in no more total time
  than on the pin, and no single case is more than 1.25 times slower. It is measured at each layer's
  completion from the vertical slice on, and a miss is a finding in `05-status.md`.

## 8. Speed

- **Split by crate.** A change to blending builds and tests blending and what depends on it.
- **Tiers** (changed 11-26: 04 asks for a fast tier on every change, and corpora and the full difftest
  in CI).
  - **Tier 1, seconds:** the touched crate's own tests, the difftest cases for it, one case per
    parallel site at 1 and 3 workers, a handful of property cases. `cargo xtask fast` takes about
    65 s warm (measured 11-27 on a shared 32-core box; 01 §9.3 has the 2.2 s of the first crates).
    Every change runs this locally. It runs every crate's tests under cargo-nextest (11-28): one
    `cargo nextest run` over the test binaries of all the selected crates, one process per test, in
    one pool as wide as the machine, so a long test holds one core and not a whole binary's queue.
    The crates are built in as few cargo builds as keep each crate's features what `cargo test -p`
    gives it (`scx-testkit`'s `bodies` is on for the topology crates only), so nothing is rebuilt;
    the doctests then run as `cargo test --doc`. Without cargo-nextest it falls back, with a warning,
    to separate `cargo test -p` invocations up to 16 at a time (`XTASK_JOBS`). `.config/nextest.toml`
    starts the longest tests first. The longest tests are split into tests of their own so the
    pool can spread them (XT2, 11-28, section 8.2); the one that now sets the time is
    `scx-mass`'s `widths_fall_to_the_floor`, a single call that runs to its cell cap (about 60 s).
  - **Tier 2, CI:** every crate's tests (the algebra laws in full; the gate runs a sample, 8.6), the full difftest, every case at both worker counts, the
    corpora, the work gate of section 7.
  - **Nightly:** property tests with thousands of cases from the same generators, random operation
    sequences, fuzzing, full audit of every certificate, coverage.
    Fuzzing of the file readers is `crates/scx-fuzz` (its README.md), run by
    `.github/workflows/fuzz.yml` on a schedule only.
- **Fixtures built in code** by `scx-testkit`, not read from large files, and shared: a finished body is
  immutable, so one can be built once and used by many tests. Corpus data is permissive-licence only.

### 8.2 Long tests split for the pool (XT2, 11-28)

nextest runs one test per process, so one long test sets the wall time however many cores are
idle. Three long tests were split by their own case axis, with every case and tolerance kept:

- **`scx-check` `gaps`:** `valid_and_loose_bodies_are_clean` is one test per `Kind`
  (`valid_and_loose_<kind>_is_clean`, 13, from one macro that also lists them), and a guard test
  fails if `Kind::ALL` gains a generator with no test. On a 24-core build box the 13 together take about
  9 s of CPU (the cone 4.4 s), so the 85 to 95 s once seen was not this test's own work there.
- **`scx-mass` `enclosure`:** the loop over the widths 1e-6, 1e-8 and 1e-11 is three tests
  (`width_falls_to_1e_6`, `width_falls_to_1e_8`, `widths_fall_to_the_floor`). The narrowest is one
  `enclose_volume` call that runs to the 131,072-cell cap (about 58 s) and cannot be split by case.
  Each test asks the next wider width again for the width it must not exceed (the loop's `last`),
  and the narrowest does so on a second thread, so that the call adds no time. The floor of the
  suite is now that one call; a faster enclosure, not a smaller test, is what lowers it.
- **`scx-difftest` `poly_from_roots` and `nurbs_elevate`:** the harness has a sharded form,
  `diff!(name, pin_defect = d, shard = (i, n, "seed"), ...)`: shard `i` of `n` judges every
  `n`-th input of the pool the whole test drew (seeded by the whole test's name, so the pool, the
  checks and the tolerance are unchanged; `Applies::Disagreeing` is decided per input, so it
  too is unchanged). `poly_from_roots` is eight shards (`poly_from_roots_0..7`), `nurbs_elevate` sixteen
  (`nurbs_elevate_0..15`, TB7: its longest shard was the difftest's tail after the Boolean corpus). Each
  shard still asserts the defect applies to some input of its own. The slow-test skip of
  `diff --changed-since` matches by substring and so still skips every shard.

Costs: the shards repeat each process's fixed setup (the case lists, the exact oracle's cache,
which is per process), so the difftest's total CPU rose about 20% (767 s to 900 to 950 s of user
time on a 24-core build box); its wall fell from 141 s to about 60 s.

- **`t_rig` (SolidCraft's rig cases) in a CI job of its own (12-06):** in the `difftest` job it was
  the slowest test (358 s of the job's 397 s run) and set the workflow's wall time. Its CPU is
  about 1300 s (24-core box), but one call is most of its wall: `shell/21299`'s shell (#9, a
  35-face drafted rounded box) takes 394-477 s alone, and the other 1007 cases finish long
  before it. Parts on more runners would not shorten that, so CI runs `t_rig` whole as the `rig`
  job, on its own runner with `difftest`'s build disk mounted read-only, and `difftest` leaves it
  out. The suite names a case of 20 s or more and a call of 10 s or more on stderr. A case
  that takes minutes for a known slow-down goes on the rig slow list (`rig_slow.txt`, each line
  naming its SD row; 21299 is SD27): `t_rig` skips it unless `SCX_RIG_SLOW=1` and keeps its
  blessed rows, and the coordinator runs the list once per gate batch.

- **`t_sc_calls` (SolidCraft's scx calls, PF4309, 12-15):** SolidCraft's own test suite, run with
  every scx call recorded, reduced to one case per distinct call: `tests/data/sc-calls/<area>/
  <op>-<hash>.json` with the operands as scx-record body records (`bodies/<sha256>.scxb`) and STEP
  texts (`step/`), imported only by `cargo xtask sync-sc-calls <dir>` (it checks every file's
  sha256 against the drop's `SHA256SUMS`, plain relative paths, every operand used, the budget of
  25 MB and 3000 cases, and no home or temporary path or e-mail address; `--check` vets the copy
  in the tree). `scx_rig::calls` reads a case and runs it through the scx call it names, under the
  call's own proofs, budget, seed and resolution. No goldens: a case passes when the call answers
  as captured (Ok, and its body passes the Full check as SolidCraft reads it, a finding kind an
  operand already fails with excused as `operand-dirty`; or refused with kind
  Refused) and the derived volume relations hold; recorded counts, volume and area only print as
  `changed`. Unsupported and Defect answers, unstable calls and calls past 1 s in release are not
  cases (the drop's `gaps.json` and `perf.json` list them). The cases run in 16 shards
  (`shard_00..15`) in the `difftest` job; `sc_calls_skip.txt` skips a case whose row is open (a
  call past its 1 s, or an answer changed since the capture; `SCX_SC_CALLS_SKIPPED=1` runs them); `SCX_SC_CALLS_ONLY=<text>` runs the cases named. The release
  timer is `cargo run --release -p scx-rig --example sc_calls -- <root> [--reps n]`.

### 8.3 Algebra sweeps slowed, and dev builds optimised (XT3, 11-29)

**Why the sweeps slowed.** The `scx-boolean` algebra laws (associativity, distributivity,
partition, determinism, absorption, rigid motion) took 7 to 76 times the CPU after SM9b. A
bisect in one window (release, associativity of intersection) put all of it on SM9b's stage-4
tolerance, `within = res.approx()`: 70 s before SM9b, 75 s with SM9b but `res.zone()`, 722 s
with SM9b. Nothing after SM9b moved it. The tolerance lets cases that used to stop at once as
`ssi_pair` trace their curves and go on downstream: 7 of the 53 associativity cases change
verdict (3 now pass), and a few that still end `ssi_pair` now trace for tens of seconds first.
The Boolean itself is not the cost (about 1.4 s, work 41 to 132,092). The judging is: on each
side the contract takes about 13 s and the 1000-point classification about 49 s, because a point
test against a face with a many-span traced trim costs about 41 ms of unmetered time, plus about
87k work units of ray casting per point (an analytic body costs about 5). The classifier's cost on
traced faces is separate work.

**Fix in the harness.** `eval` ran a Boolean that answered `Unsupported` a second time only to
read the error's name. It now keeps the first error. One case, debug build at the profile below
(CPU s): `boxC/turned/torus` 27.2 to 13.9, `boxB/turned/torus` 20.3 to 12.2.

**Dev and test builds optimised.** `[profile.dev]` is `opt-level = 2` (with `debug = 0` since 12-04,
TB4, section 8.8; this measurement had line tables), third-party packages are `opt-level = 3`, and `xtask`,
`scx-difftest` and `scx-bench` stay at 0. Debug assertions, overflow checks and incremental
builds stay on. Four variants were measured one after another on one lane of a 24-core build box,
with no sccache (cold build is `scx-boolean`'s tests, then every default member's tests;
incremental builds are `scx-boolean`'s tests after a one-line edit). Wall times were taken under
other lanes' load, so CPU seconds (user plus sys) are the measure, wall in brackets:

| variant | cold build | edit scx-num | edit scx-boolean | absorption | rigid_motion | walls_meeting | target |
|---|---|---|---|---|---|---|---|
| V0 as was (opt 0) | 515 (63) | 33 (12.1) | 32 (2.1) | 248 | 1913 | 101 | 35G |
| V1 kernel crates opt 1 | 1438 (406) | 26 (9.4) | 20 (2.9) | 66 | 574 | 14.4 | 41G |
| V2 kernel crates opt 2 | 1601 (157) | 25 (5.9) | 20 (1.8) | 55 | 470 | 12.3 | 38G |
| V3 V2, deps opt 3, line tables | 1165 (102) | 13 (3.1) | 8 (1.1) | 56 | 458 | 7.2 | 14G |

The three tests together go from 2262 CPU s to 655, 538 and 521. Test seconds saved per
extra cold-build second: V1 1.7, V2 1.6, V3 2.7. V3 is the one built. It is also faster than V0
for incremental builds (less debug info to write and link) and leaves a target directory about
40% the size. Against it: a debugger sees line numbers but not local variables; build a crate
at `debug = true` locally when that is needed.

### 8.4 Algebra laws split into parts (XT6, 11-30)

Nine `scx-boolean` algebra laws are now modules of strided parts, each test sweeping every
`parts`-th case of the law's list (`shards!` and `sweep_part` in `tests/algebra.rs`). Together
the parts run the same cases, each case exactly once, with the same `KNOWN` skips. The part counts
are commutativity of union 4, of intersection 5, inclusion-exclusion in volume 12, De Morgan 5,
associativity of union 4, of intersection 9, distributivity 6, rigid motion 5 and determinism 2.
Tests are named `<law>::part_<k>`. `.config/nextest.toml` starts the algebra binary at priority 80.

Measured on the 32-core box, whole algebra binary, each run alone in its lane:

| | tests | longest | 5th | 10th | over 60 s | user CPU s | wall s |
|---|---|---|---|---|---|---|---|
| before (15 tests) | 15 | 1013 | 787 | 162 | 11 | 14,714 | 1013 |
| after, parts | 58 | 526 | 455 | 424 | 46 | 14,232 | 566 |
| after, parts with `threads-required = 8` | 58 | 356 | | | | 10,796 | 1454 |

**The 60 s goal cannot be met by splitting cases.** A case is one Boolean and its judging, on one
thread. Over the 1,171 cases, 67 take more than 60 s and the longest takes 397 s
(distributivity `cyl/sphere/cone`). Cases over 60 s hold 76% of the CPU, and cases over 10 s hold 97%. No
split goes below the longest case. The suite's total, about 11,300 to 14,700 CPU s, also
sets a floor of 350 to 460 s on 32 cores. Research 82's 150 to 200 s estimate summed wall times
of tests that each run eight threads. Lower times need a cheaper case: the classifier on
traced faces (8.3) or points judged in parallel inside a case.

Reserving each part's eight threads keeps the runner from oversubscribing cores, but a part's few
uneven cases leave most of those threads idle, and the binary's wall time rose to 1454 s. It is not set.

### 8.5 Verified means a truth test, not the pin (ruled 11-30, TV1)

Ruled by the owner 11-30; the measurements and task rows are in research 83.

1. **The difftest stays as the edge-case net.** It keeps running alongside the truth tests,
   because it reaches edge-case behaviours that are hard to capture or set up as explicit tests.
   Every disagreement with the pin is investigated: the truth decides which side is right, and an
   edge case it turns up becomes a truth test. Agreement with the pin is not evidence that scx is
   right, and a difftest entry alone never closes a behaviour. Retiring it is a later decision,
   not part of this rule.
2. **A behaviour counts as verified only when a truth test checks it.** A truth test checks a
   closed form, a higher-precision or exact reference, an invariant, a metamorphic relation or a
   census. It builds and runs without the pin, in the scx crate or `scx-testkit`, never in
   `scx-difftest`. It must not assert a number copied from the pin's output.
3. **Truth oracles that live in the difftest move out.** `TruthDefect` judges, `pin_truths` and
   `pin_geom_truths` count once they run in a native test (research 83, TV13). A `PinDefect`
   entry counts only when its property check moves the same way.
4. **Nothing may be C-pin at the switch.** In research 81's inventory, every C-pin row becomes
   C-truth (a native truth test named and read), G, D or N before the switch. C-truth rows that
   rest on a similarity guess are sorted (TV12) before they count.
5. **New ports follow this from now on.** A port whose only check is a difftest entry is not done.


### 8.6 The algebra sample (XT7, 11-30)

The algebra laws take 9 to 10 minutes of wall time (8.4), so the pre-push gate runs a sample and CI
runs the full sweep. `SCX_ALGEBRA_SAMPLE=1` (or `2`) in the environment of the algebra binary makes
each law run its cheapest one (or two) cases of every shape family; unset, the sweep is the full
one, case for case as before. The gate sets the variable; CI never does. Any other value panics,
so a misspelt setting cannot quietly run the full sweep or nothing.

- **Family.** A case's law, the leading word of its label where it has one (rigid motion and
  determinism name the operation), and the set of solid kinds of its operands: box (boxA, boxB, boxC,
  flush, abut), turned, quadric (cyl, sphere, sphereOnFace, cone) and torus, the NURBS-bound solid.
  A label that names no pool pieces (the collar cases) is a family of its own.
- **Choice.** `KNOWN` cases are removed first, so a family's representative is never a known
  failure. The cheapest case of a family is the one whose operands have the lowest total rank
  (box 0, turned 1, cyl 1, sphere 2, cone 3, torus 3; ranks from a one-off timing of an earlier
  sample, in which cone, sphere and torus operands made the slowest cases), ties by list order.
  The sample is chosen from the whole law, then dealt to the `part_k` tests in turn, so the parts
  still partition it.
- **Report.** Each coverage line ends `[SAMPLE n of the law's N cases]`.
- **Measured (32-core box, binary alone).** 154 cases of the full sweep's 1,171 (pairs and triples
  8 and 11 families a law; 24 for rigid motion and for determinism, which name three operations).
  Wall 93 s (libtest 92.3 s), 746 s of case time, against 566 s wall and 14,232 CPU s for the full
  sweep. The wall time is the longest case, `associativity-union cyl/sphere/cone` at 92 s, the only
  case of its family; the next longest are 88, 88, 76, 74 and 72 s.
- **What the sample misses.** Within a family one case runs, so a defect that only some operand
  pairs of a family show (cone against sphere, say, where the family also holds cyl against sphere)
  is for CI to find. All 17 laws and every family each law has are present.

### 8.7 One test program per big crate (TB1, 12-04)

A crate with a `tests/all.rs` builds all its integration tests as one test program, `all`
(`autotests = false` and one `[[test]]` in its `Cargo.toml`). Each file of `tests/` is a module of
it, so an edit to the crate's library relinks one test executable and not one per file (research 82
section 3). The files stay where they are. So far: `scx-blend`, `scx-make`, `scx-boolean`, `scx-surface`, `scx-bodyq`, `scx-offset`, `scx-planar`, `scx-local`, `scx-check`, `scx-mass`, `scx-brep`, `scx-sketch`.

- **Run one file's tests:** `cargo nextest run -p scx-blend law::` (the module name is the file's
  stem, a prefix of the test name), or one test, `cargo nextest run -p scx-blend law::some_test`.
  `cargo test -p scx-blend --test all law::` does the same under cargo. Filters on a test name
  gain the module prefix; `binary(algebra)` is now `test(/^algebra::/)`.
- **Add a test file:** create `tests/<name>.rs` and run `cargo xtask test-list` (it rewrites the
  sorted `mod <name>;` list in `tests/all.rs`, or add the line by hand). A file `all.rs` does not
  list is never compiled or run, so `cargo xtask lint` fails on it, and on a listed file that is
  gone.
- **Each test still runs in its own process** under nextest, so statics, environment variables and
  working directory are per test; under `cargo test` the tests of the whole crate share one process
  (and one thread pool).
- **Measured (TB1, 12-04; CPU s user+sys, mean of two real edits, incremental on, no sccache):**

  | Edit, then `cargo test -p X --tests --no-run` | before | after |
  |---|---|---|
  | one library file: scx-blend / scx-make / scx-boolean | 10.8 / 8.2 / 6.6 | 2.6 / 2.0 / 1.75 |
  | one test file: scx-blend / scx-make / scx-boolean | 0.6 / 0.65 / 0.7 | 2.4 / 3.0 / 1.8 |

  Test executables: 78, 66 and 53 files of 11.5, 6.8 and 5.4 GB become one file each of 183, 146
  and 122 MB.
- **Editing one test file costs more than before**, as the whole test program is one crate: for
  `scx-blend` 0.6 to 2.4 CPU s, `scx-make` 0.65 to 3.0, `scx-boolean` 0.7 to 1.8. (A first
  measurement of `scx-make` read 30 CPU s; three repeats on main read 3.0 and it was not
  reproduced.) The smaller crates converted since (TB2) gain 1 to 2 s on a library edit and cost
  under 1 s more on a test edit.
- A file's inner attributes (`#![allow(...)]`) apply to its module; a directory `tests/x/main.rs`
  is listed with `#[path = "x/main.rs"]`. A helper shared by several files is a directory
  `tests/x/mod.rs`: `all.rs` declares it once (`mod x;`, written by `test-list`) and the files that
  use it say `use crate::x;`, as a `mod x;` in each file would load it again under that file.

### 8.8 Debug info off, opt-level kept (TB4, 12-04)

`[profile.dev]` (which the test profile inherits) is `opt-level = 2` and `debug = 0`. Four profiles
were measured on one host with no sccache, one after another (CPU s: clean test build, nextest,
difftest build, difftest run; the target directory after the build):

| Profile | build | nextest | difftest build | difftest run | sum | target |
|---|---|---|---|---|---|---|
| opt 2, line tables (before) | 3072 | 2110 | 1040 | 1306 | 7528 | 46.0 GB |
| `debug = 0` (the setting) | 2636 | 2188 | 990 | 1275 | 7089 | 10.2 GB |
| `opt-level = 1` | 1669 | 2401 | 610 | 1296 | 5976 | 35.6 GB |
| `opt-level = 1` and `debug = 0` | 1606 | 2418 | 560 | 1304 | 5888 | 9.6 GB |

**Not taken: `opt-level = 1`.** It cuts the build by 45% and the sum by 21%, but the tests cost 14%
more CPU (2110 to 2401 s), and tests are run far more often than a cold build is made: we do not trade
slower tests for faster builds. (ci-warm, section 8.10, takes most of the build time away anyway.) Do not
measure it again without a new reason. Every test and difftest passed in every configuration and no
recorded row changed.

A panic still prints `file:line:col`; with `debug = 0` a backtrace has function names but no file and
line for scx's own frames. For line numbers in one run, build that run with
`CARGO_PROFILE_DEV_DEBUG=line-tables-only` and a target directory of its own (`CARGO_TARGET_DIR=/path
cargo test ...`), so the default target is not rebuilt; `CARGO_PROFILE_DEV_DEBUG=true` gives local
variables. The cost tools (`coord` case and pin cost, the figures in docs/13) build `--release` and the
benchmarks have their own profiles, so none depends on the dev profile's debug info.

### 8.9 Three feature builds in `cargo xtask tests` (TB4, 12-04)

`cargo xtask tests` lists the test binaries of the library crates in one cargo build for each set of
features a crate gets from its dependencies (cargo adds the features of everything one build
selects, so a crate must not share a build with crates that give a dependency a feature it does not
have alone). The six builds became three; each remaining build is one feature check:

| Build | Crates | The check it gives |
|---|---|---|
| none | crates without `scx-testkit` features, and `scx-dxf` and `scx-import-sc` (their `proptest` only adds to `proptest`) | the crate compiles and passes with no testkit feature |
| `bodies` | the crates that ask for `scx-testkit`'s `bodies` alone, and `scx-brep` (also `proptest`) | the crate compiles and passes without the relations items |
| `relations` | `scx-blend`, `scx-offset`, `scx-step`, `scx-stitch`, `scx-make` (`["bodies", "relations"]`, the same set: `relations` enables `bodies`) | the crate compiles and passes with `relations` |

`bodies` stays apart from `relations`, and a feature `xtask` does not know (a first-party crate's, or a
testkit feature other than these) keeps its crate in a build of its own: `build_key` in `xtask` and
its unit test hold this.

### 8.10 The build directory kept between CI runs (TB5, 12-04)

The `tests-build` and `difftest` jobs mount `target/` from a Blacksmith sticky disk (an ext4 volume cloned
from the last committed snapshot) instead of building every scx crate from nothing. Only a push to
main commits the disk; a branch or pull request mounts a clone and never writes back, so nothing a
branch builds can reach main's disk. A fork that sets `CI_RUNNER` has no disk and builds clean, as
before. The key holds the repository, the job, a hash of `rust-toolchain.toml` and one of the
`[profile]` tables of `Cargo.toml`, so another toolchain or profile starts a clean disk.

`cargo xtask warm-target prepare --target target [--writer]` runs before the build. A fresh checkout
gives every file the checkout's time, and cargo would rebuild every workspace crate whatever the disk
holds; `prepare` keeps `git ls-files -s` of the tree the disk was built from in `target/.warm-index`,
sets every tracked file and directory to an old time, and sets every file whose blob differs from
that tree (or that it lacks) to now. Cargo then rebuilds exactly the crates whose files changed,
and what depends on them: a source, an `include_str!` data file and a build script's input alike
(cargo's own file lists tie each file to its crate). A deleted or renamed file marks its directory.
The writer (main) records the tree at once and lists the files it marked in `.warm-pending`;
`cargo xtask warm-target seal` clears the list once the build and tests passed, so a failed main run
leaves its files marked for the next. Cargo keeps the artefacts of each crate version apart, so after a
release the disk still holds the older version's, built from older files: `.warm-version` names the
version the index speaks for, and a tree of another version has every file marked. A missing or unreadable index, another toolchain (`rustc -vV`,
`cargo --version`) or profile variable, or a disk over 85% full empties it for a clean build: never a
failure. The unit test of `warm_target.rs` runs the cycle on a small crate (unchanged tree,
`include_str!` file, build script input, deleted test file, other toolchain, damaged index).

The `bench-compile` job on main (the bench crate and the recorder, which link the pinned solidcore) keeps its
`target/` the same way, on a disk of its own: its key holds the toolchain, `.github/scripts/pin.sh` (which names
the pinned mirror commit) and the two crates' `[profile]` tables, and the pin's files carry the fixed time `pin.sh`
sets, so the pin is compiled once.

To force a clean run, set the repository variable `WARM_SALT` to a new value: it is part of the key,
so the next run on any branch finds no disk (and main commits a new one).

### 8.1 Benchmarks (`scx-bench`)

Added 11-27 (proposed; 04 §3). scx against the pin, case by case: wall time with criterion,
instruction counts with gungraun under valgrind's callgrind.

- **Where.** A separate crate, `crates/scx-bench`: `publish = false`, and its own workspace
  (80 QK14: the root workspace's `exclude`, so no build of the workspace compiles or needs the
  pin; build it by `--manifest-path crates/scx-bench/Cargo.toml`, its lints copies of the
  workspace's, which `cargo xtask lint` checks). The recorder, `crates/scx-pin-record`, is the
  same. Its external crates are criterion and gungraun, both dev-dependencies only
  (layers.txt `[bench]` and `[bench-external]`, checked by `cargo xtask layers`). The libraries
  stay std only. It finds the pin at `../sc-wt/scx-pin` beside the repository, and its build script
  refuses any other checkout. It is one crate, not dev-dependencies of each library, for three reasons:
  - the pin comparison would put the pin into every library's dev-dependencies;
  - dev-dependencies are built by every `cargo test` of the crate, so the fast tier would build
    the harnesses and the pin;
  - there is one layering exception instead of one per library.
- **The cases.** The library holds them, one module per library crate (`scx_bench::num`,
  `scx_bench::algo`, and so on as crates move). Each module's `cases()` returns a `Case` per
  case: a name, the batch length, and one batch of each side. Both harnesses run the same
  `Case`s, so they measure the same work.
  - A case is named `<crate>/<case>`; its edge inputs are a separate case, `<crate>/<case>/edge`.
- **Two targets per library.**
  - `benches/num.rs` (criterion): `cargo bench --manifest-path crates/scx-bench/Cargo.toml --bench num`. Each case is a group
    holding the functions `scx` and `pin`.
  - `benches/num_ic.rs` (gungraun): `cargo bench --manifest-path crates/scx-bench/Cargo.toml --bench num_ic`. Each case is a
    benchmark id under the functions `scx` and `pin`, and one batch is counted. The setup that
    builds the inputs is not counted. It needs valgrind and `gungraun-runner` at the version in
    the manifest. The case list is written out in the file; a library test checks that it
    names every case `cases()` makes, so the two targets cannot drift apart.
- **The step-4 slice** (`slice`, `slice_ic`; the cases are `benches/common/slice_cases.rs`, 72 §14.39). Cases are whole
  body operations on the T12 recipes, `slice/<phase>/<recipe>`, built by `case(name)`.
  `SLICE_FILTER=<text>` limits the criterion target to matching cases. Wall time of `mass`,
  `classify`, `tess` and `wire` is warm-cache (both sides memoise on the body); instruction
  counts are the first run.
- **Fairness rules.** `Case::map` and `Case::fold` enforce them. A case only supplies its
  inputs and the two calls.
  1. Every input goes through `black_box`: the slice and each element as it is read. Every
     output is consumed whole: `Consume` (`scx_bench`) folds each scalar of a result into a
     checksum, and the checksum is black-boxed. Its test checks that each bit of each bound
     reaches the sum. A result read in part lets the compiler drop the work that produces the
     rest.
  2. The scx and pin functions read one seeded input set (`scx_bench::seeded`, SplitMix64),
     converted to each side's types before measuring, and sit in one group.
  3. A batch is 1,024 inputs (`BATCH`), and criterion reports throughput per input. The loop's
     overhead is shared out, and the branch predictor sees varied data.
  4. Edge inputs (NaN, infinities, degenerate values) are a separate case. The edge set is
     cycled to 1,024 entries in a seeded order, and never mixes into the main figures.
  5. A new type gets a `Consume` impl that reads every field it holds. A new case goes through
     `map` (one call per input) or `fold` (one call per batch), and into the `_ic` file.
- **Which signal for what.**
  - Before and after on a branch: instruction counts. They do not move with machine load, so
    they can be taken on a loaded build server, and a difference of one instruction per input
    is real. They do not see cache misses, latency or the CPU's parallelism, so they are not a
    time.
  - The absolute comparison of scx against the pin: criterion's wall time and its confidence
    interval, on the less-loaded machine.
- **Running.**
  - `cargo xtask bench` builds every benchmark target without running one; `cargo xtask fast`
    lints them with the rest of the workspace, and runs no benchmark.
  - Instruction counts: `cargo bench --manifest-path crates/scx-bench/Cargo.toml --bench num_ic` on the branch's base, then on
    the branch. gungraun keeps the last run and prints the difference.
  - Wall time: on the less-loaded build machine, pinned to one core, against a saved baseline:
    `taskset -c <core> cargo bench --manifest-path crates/scx-bench/Cargo.toml --bench num -- --save-baseline before`, then
    the same with `--baseline before`. Quote criterion's confidence interval, not a best of N.
    A case is slower only where the intervals do not overlap.
  - Both are local evidence, never a gate: section 7's counts are the gate.

## 8a. CI

Locally, `cargo xtask diff --changed-since <rev>` runs the difftest under cargo-nextest and skips its three slowest tests unless the change is in their subject's crates (72 §14.33); CI always runs them all.

`.github/workflows/ci.yml` runs on every push and pull request, read-only (`contents: read`; it cannot
push or publish). A builder pushes a branch and the owner reviews the design, not the routine checks.

| Job | What |
|---|---|
| `lint` | `cargo xtask lint` (conflicts, fmt, clippy `-D warnings`, layers, the own workspaces' lints, headers), then `clippy --workspace --all-targets -D warnings`, which adds `scx-difftest`. The formatting check runs in up to four parts and the checks that only read files up to four at a time; `XTASK_JOBS=1` or `2` lowers that. Every check that fails is named |
| `tests-build` | on one 32 vCPU Blacksmith runner: builds every test program of `cargo xtask tests` (every library and test kit and xtask, exactly what `cargo xtask fast` tests), packs them for the four machines below and runs the doctests |
| `tests (1/4)` to `tests (4/4)` | a 16 vCPU Blacksmith runner each: every fourth test of the whole list |
| `tests` | the required check: `tests-build` and the four passed, and every test ran exactly once ("Four machines" below) |
| `xplat` | the golden hash tests (`fmath_pin`, `xplat_pin`) and the unit tests of `scx-base`, `scx-fmath`, `scx-num` and `scx-algo` on `wasm32-wasip1` under wasmtime and on aarch64 (a native arm64 Blacksmith runner). Both legs are hard checks |
| `difftest` | on one 32 vCPU Blacksmith runner, `cargo nextest run -p scx-difftest`, the full pin comparison, then the ignored nurbs and SSI-truth sweeps (`--run-ignored only`) |
| `fast` | on main, on every merge gate (`ci/gate-*`) and on branches with `fast-mode` in the name, on one 32 vCPU Blacksmith runner with `difftest`'s build disk mounted read-only: the Sample run (rows PF2484 and PF6399). The corpus progress tests (`test(/_progress$/)`, rig's included) with their operations under `Proofs::Sample`, SolidCraft's default call (`SCX_DIFFTEST_PROOFS=sample`, `tests/diff/proofs.rs`), against the count files with the lines of `<suite>_sample.txt` over them: only the calls that land another way under Sample. A call Prove builds and Sample loses is never a line there: it is named with its row and its exact landing in `proofs::SAMPLE_KNOWN`. So the job goes red when a Sample landing changes, when another call is lost, and when a named one is mended. About 6 minutes, inside `tests`' time. "The Sample expectations" below says how they are approved and when to ask for a `fast-mode` run |
| `form-twin` | only on branches with `form-twin` in the name (opt-in), ten 32 vCPU Blacksmith runners with `difftest`'s build disk mounted read-only: every built fillet and Boolean corpus call rerun on the NURBS twins of its inputs (`tests/diff/form_twin.rs`, rows PF4726 and PF6851), fillets in six shards and Booleans in four, against `form_twin_*_count.txt`. Red when a call lands lower than its line, when a new call is not held, when a twin measures at a wrong size that no `# differs PFnnnn:` line names, and when a recorded call gives no line and `form_twin_retired.txt` does not name it. 4 to 8 minutes |
| `sample-census` | only on branches with `sample-census` in the name (opt-in: a CI request named so), on one 32 vCPU Blacksmith runner with `difftest`'s build disk mounted read-only: the tests of `fast` with every suite's bless variable set, so the `<suite>_sample.txt` files are written from the run (rows PF4740 and PF6399), and then the `<suite>_sample_approved.txt` files from them. It prints the blessed calls' volumes on both sides, where the suite has them, and then the files' difference from the committed ones (`-` committed, `+` this run): judge each line, then commit it. It never blocks the run (`continue-on-error`) and fails when a file changed |
| `bench-compile` | on main only, on one 32 vCPU Blacksmith runner: with the pin checked out, clippy `-D warnings` on every target of `scx-bench` and `scx-pin-record` (their own workspaces, by `--manifest-path`) and the bench crate's lib tests (section 8.1), then that the copied test inputs still match the pin |
| `pack` | on main, on every merge gate and on pushed branches with `pack-check` in the name, on one 4 vCPU Blacksmith runner: packs the crates that go to crates.io, checks the manifests in the packages and builds a program that uses every crate from its package (`.github/scripts/pack_release.py`). Red also when a crate changed whose version is on crates.io already, if the commit is a release commit (its subject begins with "Release "). For any other commit that is no fault. Only a release commit's packages are kept, and not when every version is there already. It uploads nothing to crates.io; the packages and their checksums are the run's artifact `packages`, kept for 7 days ([16](16-releases.md)) |


**The Sample expectations.** Three files a suite, in `crates/scx-difftest/tests/diff`:
`<suite>_count.txt`, blessed under Prove; `<suite>_sample.txt`, only the calls that land another way
under Sample; `<suite>_sample_approved.txt`, every call on the line the Sample run must land it on.
The third is what the first two and `proofs::SAMPLE_KNOWN` give, and is there because a Prove bless
also moves each call Sample has no line for: a call that built under both modes and is refused under
both, or one whose line was removed, would otherwise change the Sample run's expectation unseen.
`proofs::the_sample_expectations_are_the_approved_ones`, in `difftest` on every full run, names each
call that changed, went or came.

- No bless writes the approved files. Read what the test names, then run that one test with
  `SCX_APPROVE_SAMPLE=1`, commit the files, and name the moved calls in the hand-back. Approve them
  apart from the bless: a call marked `GETS LESS FAR` needs its reason.
- The approval reads files and runs no operation. Whether Sample lands there is shown by `fast`,
  which most branches do not run: queue the change once under a name holding `fast-mode` before
  landing a change to a count file, a Sample file, `SAMPLE_KNOWN` or `proofs.rs`' comparison. When
  Sample landings did move, a `sample-census` run prints all the files' new lines.
- A slice that mends a `SAMPLE_KNOWN` call removes its entry and approves the call's new line.
- `t_fillets::PROVED_VOLUMES` is a comparison with Prove only. Its one call, `17224-...-r6#5`, has no
  truth and the pin refuses it: Sample's 29812.248313 is 0.000498 mm3 (1.67e-8 of it) off Prove's.
- Not covered: a build with records of `Basis::Deferred` and none Sampled lands on a proved build's
  line, so neither these files nor `fast` tell a build that only defers from a proved one.

**Case-lab test points.** Each published case's `cases/NAME.points` (format in
`crates/scx-lab/src/points.rs`) names whole points of its parameter space with the pin's recorded
answer and what scx must do there: `match` the pin, be `ahead` of it (the pin refuses or is
invalid), build a derived `truth` the pin misses (`expect truth V tol T bug SLUG`: the volume from
a derivation written in the point's note, the pin's miss in docs/12; the pin's distance is
reported, never failed, and its reaching V is reported so the entry is reviewed (one volume does not retire an entry
that names other cases); PF6093), build a `free` corner (`expect free tol T`: a corner whose shape has no one right volume,
D104, held to the tangency gate its script states, `smooth`, without which it fails: each round asked for, their joins and the patch
between them; and, as a coarse comparison that certifies nothing, to within T of the pin's volume. It claims nothing of the pin's corner; PF7097), or a
`known` point owned by an open row: a measured failure (scx refuses, its body fails the check, or is off a derived volume), or
an open truth question (scx builds a valid body, and no derivation says yet whether it is right); its note is to say
which, and it holds only while scx's volume is the recorded one (PF7099). CI's lab job checks them all; `scx-lab points adopt` records a
known refusal that now builds, or a known invalid body now valid, as `match` or `ahead`. It never rewrites a truth's V or T, nor a
known point that records a valid body: a changed one (outcome, volume, area, a measure lost) is judged by a person. A known point
where the pin's body passes its check but is wrong says so with `pin_wrong SLUG truth V` or `pin_wrong SLUG refuse` (its docs/12 entry; V the true volume; PF7108): it is not a body only the
pin builds, and a body of scx's there is judged by a person too, never adopted for agreeing with the pin. `truth V` may also stand where the
pin refuses what can be built (PF6877), so that a wrong body of scx's there is not adopted as ahead of the pin. Whoever finds the pin's
body wrong at a point marks it so in the same branch, its docs/12 entry holding the pin's figure, the truth and how the truth was derived
outside both kernels (PF7275); with no such derivation the point stays unmarked. A NURBS twin gets its own judgment, never
its base's. After a repin `scx-lab-pin points refresh` stops where a marked body changed: the new one is judged first. Where the pin's
fault is a fold, a body of scx's becomes the truth only with the crease there and its patches regular, not by the volume alone. Other
evidence against a body is a `wrong` line (`scx`, `pin` or `scx pin`), or an `undecided` one where nobody can say (PF7075): neither is one
kernel's pass. A mark on the pin's body says only that it is no truth to compare with, never that scx has nothing to do: where a
body is due and scx builds no right one, the point stays a gap under its row, in the case browser's second list ("Solidcore in doubt,
scx fails") beside the points only the pin passes at. The release notes give both counts and their sum, the points a user would
miss, which no mark lowers unless nothing is to be built there (`pin_wrong SLUG refuse`, a refused point). The points only one kernel passes at and that second list, which the case browser shows, stand by name in `crates/scx-lab/tests/data/passing.txt`;
a commit that moves a point judges it by its note and edits the lines the failing test names. `scx-lab-pin
points twins --write` (and `points add`) writes one NURBS twin per input (mode and values), never
for an input any truth point holds, whatever other names share it: that twin is written by hand.

**Lanes.** The case lab (`crates/scx-lab`) and its viewer (`crates/scx-lab-view`) are workspaces of
their own that the kernel never depends on, so a change only to them does not run the kernel's
jobs. `gate`'s lane step lists the paths the change touches against the main it was made on (a
queued request `ci/<name>` names that commit in `refs/ci-base/<name>`; a pull request has its base;
anything else is compared with main) and `.github/scripts/ci_lane.py` picks the lane, its path
rules unit-tested in `lint` (`test_ci_lane.py`, and the step itself in `test_lane_step.py`):

| Lane | Changed paths | Jobs |
|---|---|---|
| `lab-view` | only `crates/scx-lab-view/**` | `lint-static (lab-view)` (`cargo xtask lint-static`: `lint` without cargo's fmt and clippy of the workspace) and `lab-view` |
| `lab` | only `crates/scx-lab/**`, perhaps with `crates/scx-lab-view/**` | `lint-static (lab)`, `lab`, and `lab-view` unless every lab path is under the lab's `tests/` or `baselines/` (the viewer compiles the lab's library and bundles its published cases) |
| `full` | anything else, `crates/scx-lab-pin` included; and always main, the merge gates (`ci/gate-*`) and a request named `*-full` | every job, as before the lanes |

Any doubt (no base, an API error, 300 files or more) is the full lane.

**Test points of full runs only (PF8070).** The case lab's points test builds every point of every
published case. About 50 of them hold most of its cost and are marked `runs full` in their
`.points` file. A branch's or pull request's run skips those, except in a case whose `.rhai` or
`.points` file it changed, which runs whole; main, the merge gates, a `*-full` request, a run by
hand and any doubt build every point. `ci_lane.py` works it out (its `points=` line) and the `lab`
job passes it on as `SCX_LAB_POINTS`. The job is named `lab` where it builds every point and
`lab (regular)` where it does not, so a run's record tells the two apart, and a pass of the second is
none of the first. A `*-full` request always runs `lab`, whatever it changes; the suffix counts for a
pushed request only, not in a pull request's branch name. A skipped run says so in the test's output, with the number
of points and of twin gates not checked. No point is removed by a mark, every case keeps a NURBS
point in the regular set (`every_case_keeps_a_nurbs_point_in_the_regular_set`), and a marked point
that an unmarked twin is gated against still runs. `scx-lab points check` builds every point unless
`--regular` or `--marked` is given, and the release notes always build every one.

**Lint first.** `tests-build` (and so `tests`), `difftest`, `rig`, `xplat`, `fast` and the case lab's jobs start only once `lint` has passed or was
not needed (skipped in a light lane, and on main when the same tree already passed). When it fails they are skipped, and the
run ends as a failure that names lint. A good run, a merge gate too, takes longer by the time lint takes (about 6 minutes on 12-22).

**Four machines.** `tests-build` builds the tests once (the three builds of 8.9), and `cargo xtask tests --list` writes the merged list
of the programs. It packs those programs, the programs they start and the list, nothing else of `target/`, into an
artifact of the run that is kept a day. Each of the four machines checks out the commit, unpacks the artifact at the same path
and runs `cargo nextest run --profile shard --binaries-metadata LIST --partition slice:K/4`: the default profile with
its start order, and every fourth test of the whole list, so a new test needs no entry anywhere. `tests-build` also writes the name of
every test that is to run, and each machine the names of those it ran (nextest's JUnit file). `tests` compares them
(`.github/scripts/ci_tests.py check`): a test that did not run, was skipped, ran twice or is not in the list, a machine that failed, was
cancelled or left no file, or a failed build or doctest is red, with the names. `tests` is skipped only where
`tests-build` is. On main, when the same tree passed, only `tests-build` works: it builds, for the disk. In a fork that sets `CI_RUNNER`
it runs all the tests itself. After a lost machine, "Re-run failed jobs" repeats that quarter alone, within the day; once an artifact
is gone the check is red, and all jobs are to be run again.

**Run once** (off unless the repository variable `RUN_ONCE` is set: `on` for every branch, a branch's name for that one alone; `on`, in any case, is taken, so no trial branch may be called that). A push to a branch of this repository that has an open pull request starts two runs for one commit, the
push's and the pull request's. After lint the push's run asks GitHub (`once`, `.github/scripts/ci_once.py`): if a pull request run
of exactly this commit against main waits or goes on and was made at most 30 s before the push's own (a later one counts too), `tests`, `difftest`, `rig`, `xplat` and the case lab's jobs are
skipped here, and the run's summary links that run. No pull request, a finished run (a passed one may be of an earlier push or an older main), a pull request against another
branch, or any answer that does not read: both run in full. Main, the queue's requests (`ci/*`, the gates and probes among
them), names ending in `-full` or holding `form-twin`, `fast-mode` or `sample-census`, and a fork's own runs are never skipped.
The pull request's run tests the commit merged with main and the push's run the branch as it stands, so for such a commit the
branch alone is no longer tested: a failure main has mended meanwhile does not show, and one that main brings does. Two runs are
not kept in step afterwards: if the pull request's run is cancelled by hand, run it again, or the push's with all its jobs.

**Experiments.** A branch that only prints a value or tries one idea does not take a full run: `ci-probe.sh NAME -- test -p CRATE ...`
runs one test or one scx-lab command on it ("Probes" below). `ci-run.sh` refuses names that say look, print, probe, debug,
dump, trace, control and the like, unless `WHOLE=1` says that the whole suite is the question.

In the full lane the same step decides the case lab's three jobs (`lab`, `lab-view`, `lab-pin`):

| Run | Lab jobs |
|---|---|
| a merge gate (`ci/gate-*`) | all three, always |
| main | `lab` and `lab-view`, which write main's build disks |
| the change touches `crates/scx-lab/**` | all three; only `lab` when every such path is under its `tests/` or `baselines/` |
| the change touches `crates/scx-lab-pin/**` | `lab-pin`, and `lab-view`, which links it |
| the change touches `crates/scx-lab-view/**` | `lab-view` |
| the change touches what all three are built with: `.github/**` (the workflow, `ci_lane.py`, the pin's checkout), the root `.cargo/**`, `rust-toolchain.toml`, `clippy.toml` | all three |
| the change touches `xtask/src/warm_target.rs`, which marks the build disks | `lab` and `lab-view` |
| any doubt, as above, or a new `crates/scx-lab*` name | all three |
| a request named `*-full`, whatever it changes | `lab`, with every test point; the other two by the rows above |
| anything else | none |

In the full lane a branch name that holds `lab`, in any case, asks for all three as well; no name
takes one away, and a light lane stays as its paths say. A queued request whose base commit does not
read is never compared with another base: it runs full with all three. A kernel change
can move a lab point without touching the lab: its own run does not check that (the `lab` job is
about 1000 s on a runner of its own, against about 1250 s for `tests`, so it adds no wall time but
about half as much runner time again), and the merge gate does, before main moves. Name the branch
with `lab` when the change is expected to move lab points.

`lab` and `lab-view` mount a
build disk of their own (`target/` of their workspace, written by main's run and marked by
`warm-target` as `tests`' is, 8.10), so the kernel crates they compile as path dependencies are
rebuilt only where their files differ from main's. `scx-lab-pin` links the pin and stays out of
the light lanes. The coordinator's merge accepts a light lane's pass only while the branch's diff
against the main it merges into still falls in that lane (`ci_lane.py` from main's tree), and asks
for a full run otherwise.

**Probes.** `.github/workflows/probe.yml` runs one test program or filter, or one `scx-lab` command, on
one 32 vCPU Blacksmith runner and prints its full output. It answers a question about a commit
while the work is under way and is no check: no merge reads it. It runs only on a request branch
`ci/probe-<name>`, whose last commit is made by the coordinator's script: the files of the commit
asked about, with the request's words in `.ci-probe.json` and `probe.yml` as the only workflow, so
`ci.yml` does not run and the tree is no change's tree. `.github/scripts/ci_probe.py` reads the
words (a small fixed grammar, no shell; unit-tested in `lint`) and stops the command after 15 minutes.
It takes a fixed list of `SCX_*` settings and the `scx-lab` commands that only read; a bare suite is
refused, a filter that selects a whole one is not noticed. Everything asked is public: words, settings
and values are committed and logged. Names `probe-*` are reserved for these requests: an ordinary
request may not use one, and a probe's result never becomes a tree's record. The probe builds and runs
the commit's own code, so the job has a read-only token, keeps no credentials and has no secrets. It
starts after ordinary requests and is best effort: it can still hold a runner a later run wants. The job mounts the build disk of `tests`, `difftest` or `lab` (8.10)
and never writes it.

The pin is rebuilt in CI by `.github/scripts/pin.sh`: a one-commit repository at
`../sc-wt/scx-pin-b30d8bc706` holding the public mirror tangency-labs/solidcore at a commit whose tree is
the pin's `solidcore/` tree (`d440e11c1e`). Its commit hash differs from the pin's, so the build scripts of
`scx-bench` and the recorder accept either the pin commit or that tree. No build of the workspace needs it
(80 QK14: the crates that link it are their own workspaces, and the difftest reads recorded answers
and two derived copies of pin sources). Only `bench-compile` checks it out. The derivation records in file
headers name the first pin (03e16c9ee7), so `cargo xtask headers` compares them only where that commit is
checked out at `../sc-wt/scx-pin` (the merge gate's host); in CI it checks the headers alone. The toolchain comes from
`rust-toolchain.toml`; every job that runs tests installs cargo-nextest (`taiki-e/install-action`, pinned) and runs them with it, wasm32-wasip1 under wasmtime included; `Swatinem/rust-cache` keeps the registry and `target/` in the small jobs (not in `tests`, `difftest` and `bench-compile`, where the dependencies are a few seconds of the build; saved on main only; `pin.sh` fixes the pin's file times so cargo keeps its build of the pin).

## 9. What replaces the goldens

solidcorex has no dumps. What remains of solidcore's goldens' job:

1. **The pin comparison** (section 3) for behaviour, function by function and by outcome.
2. **A small characterisation set of whole bodies:** a few dozen, compared by outcome and in the
   stored form, with no cache flags and no storage order.
3. **Record hashes** per target, late (section 6).
4. **One regression case per fixed defect,** asserting the property that was violated.

The pin's goldens are not ported. Their cases are useful as inputs: a property assertion generated from
the pin's output (validity, entity counts, volume, area, bounds, within tolerance) is a cheap way to
use them.

## 10. Where this is weaker

- **Tolerance-based comparison can hide a small regression** a bit dump would catch. The run-twice
  checks and the 1e-12 default are the counterweight. It is still a real loss.
- **The pin is not always right.** It blesses invalid bodies, and where it is wrong the difference is
  recorded as a pin defect, not matched.
- **Independent oracles for blends are hard.** Tangency and radius can be checked; whether a corner patch
  is the right one largely cannot. That area leans on the pin comparison.
- **Properties have to be written.** A dump costs nothing to produce; this costs design effort per
  operation.
- **The checker becomes load-bearing.** It must be right first, or everything built on it is unsound.

## 11. Not known

- How long the suites other than the goldens take, by tier (the goldens: section 1.1).
- How many of the 591,833 golden rows have an analytic answer.
- How much of solidcore no test reaches.
