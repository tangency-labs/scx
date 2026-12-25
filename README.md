<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/logo-dark.svg">
    <img src="docs/assets/logo-light.svg" alt="scx" width="360">
  </picture>
</p>

<p align="center">
  <b>A layered B-rep solid-modelling kernel in Rust.</b><br>
  Exact geometry, typed errors, deterministic results, checked against closed-form truth.
</p>

<p align="center">
  <img alt="licence Apache-2.0" src="https://img.shields.io/badge/licence-Apache--2.0-2f63c9">
  <img alt="Rust 1.100.0, edition 2024" src="https://img.shields.io/badge/rust-1.100.0%20%C2%B7%202024-1f428f">
  <img alt="37 library crates in 11 layers" src="https://img.shields.io/badge/crates-37%20in%2011%20layers-7aa6f0">
  <img alt="status: in development" src="https://img.shields.io/badge/status-in%20development-f2a33a">
</p>

---

scx is a boundary-representation (B-rep) kernel. It builds solid bodies from exact
planes, cylinders, cones, spheres, tori and NURBS, and runs the operations a CAD program
needs on them: Booleans, fillets and chamfers, offsets and shells, local edits, STEP and
DXF exchange, tessellation, mass properties and hidden-line views.

It began as solidcore, a Rust B-rep kernel, taken at one pinned
commit (`03e16c9ee766de5b9b1ced845e5149d62ff493b8`, "the pin"). Since then it has been
rebuilt as separate crates with one-way dependencies. The pin is now a reference to compare
against and a record of past lessons, not the definition of a correct answer. The README
below describes the code at 2026-11-30.

<table>
  <tr>
    <td align="center" width="33%"><img src="docs/assets/render-rounded-block.svg" alt="A block with every edge rounded" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-bracket.svg" alt="A plate with a bored boss and four holes" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-tray.svg" alt="A shelled tray with rounded corners" width="100%"></td>
  </tr>
  <tr>
    <td valign="top"><sub><b>Rounded block.</b> <code>scx_make::block</code> 60 × 40 × 25 mm, then <code>scx_blend::blend</code> on all 12 edges at radius 6: 26 faces, with the spherical corner patches where three rounds meet. Built in 1.4 ms.</sub></td>
    <td valign="top"><sub><b>Bracket.</b> A 90 × 60 × 12 mm plate united with a radius-16 boss, then a radius-9 bore and four radius-5 corner holes subtracted, each by <code>scx_boolean::boolean</code>: 13 faces. Built in 1.2 ms.</sub></td>
    <td valign="top"><sub><b>Tray.</b> A 60 × 40 × 30 mm block, its four upright edges rounded at radius 8, then <code>scx_offset::shell</code> 2.5 mm inward with the top face removed: 19 faces. Built in 1.5 ms.</sub></td>
  </tr>
  <tr>
    <td align="center" width="33%"><img src="docs/assets/render-housing.svg" alt="A rounded housing with a filleted pocket, a bore and four counterbored holes" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-pulley.svg" alt="A revolved V-groove pulley with a hub, a web and six bolt holes" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-enclosure.svg" alt="A shelled enclosure with four screw bosses and a rib" width="100%"></td>
  </tr>
  <tr>
    <td valign="top"><sub><b>Housing.</b> An 80 × 60 × 30 mm block rounded on its upright edges by <code>scx_blend::blend</code>, a pocket cut by <code>scx_boolean::boolean</code> and its inside corners rounded by <code>blend</code>, then a bore and four counterbored holes by <code>boolean</code>: 32 faces. Built in 3.7 ms.</sub></td>
    <td valign="top"><sub><b>Pulley.</b> A hub, web and V-groove rim turned by <code>scx_make::revolve</code>, the four web edges chamfered by <code>scx_blend::blend</code>, then six bolt holes by <code>scx_boolean::boolean</code>: 25 faces. Built in 517 ms.</sub></td>
    <td valign="top"><sub><b>Enclosure.</b> A rounded block hollowed by <code>scx_offset::shell</code>, four bosses and a rib united by <code>scx_boolean::boolean</code>, the bosses&#39; feet chamfered by <code>scx_blend::blend</code> and drilled by <code>boolean</code>: 43 faces. Built in 520 ms.</sub></td>
  </tr>
</table>

<sub>Build times are for the modelling ops only (not the contract check, the volume checks, tessellation or drawing), in a release build on one thread on a desktop CPU: the median of at least 5 runs after a warm-up (501 for the fast scenes).</sub>

<sub>Each picture is the body as scx builds it, tessellated by <code>scx-tess</code> and drawn
flat-shaded with its edges, after it passes <code>scx_check::contract</code> and its volume
agrees with a fine mesh (and a closed form where the part has one). Make them again with
<code>cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example render_svg</code>
(<a href="crates/scx-bench/examples/render_svg.rs">source</a>).</sub>

## Contents

- [Goals](#goals)
- [Status](#status)
- [Known gaps](#known-gaps)
- [How correctness is checked](#how-correctness-is-checked)
- [Crates](#crates)
- [Build and test](#build-and-test)
- [Documentation](#documentation)
- [Licence](#licence)

## Goals

These are the standing rules in [docs/04-decisions.md §1](docs/04-decisions.md).

- **Idiomatic crates that expose every mechanism.** Each capability is a crate with an
  honest signature. Reads take `&Brep`. An operation returns a new, finished body. Errors
  are typed causes, not status numbers. There are no failing defaults, setters or
  out-parameters.
- **Truth over the pin.** A result may differ from the pin when it is equally or more
  correct. Correctness is judged against closed forms, certificates and invariants. A
  result is never matched to the pin's output just because the pin produced it.
- **Deterministic.** The same input gives bit-identical output on every run. CI checks this on x86_64 Linux, with hash legs on aarch64 and
  wasm32-wasip1.
- **The fastest correct kernel.** Slow-downs are fixed first, then gaps against the pin,
  then work beyond the pin. Each approach is chosen from papers, permissively licensed
  kernels and public documentation, not copied from the pin by default.

## Status

All figures are at commit `3924c3e4` (2026-11-30). Each row links to the file it comes
from. **Built right** means the result matched its closed-form truth, or refused where the
truth is a refusal. **Wrong** means scx built a body that is off from its truth.

| Check | Cases | scx built right | scx refused or unsupported | scx wrong | Source |
|---|---:|---:|---:|---:|---|
| Fillet and chamfer corpus (the pin's `kernel_cases`) | 307 calls | 131 truth · 14 built, no truth on that call | 2 refused, as the truth does · 24 setback · 123 unsupported · 5 input | **2** missed (known) · 6 failed | [fillets_count.txt][fillets] |
| Boolean corpus | 363 calls | 176 truth (175 with the pin) · 40 pin agrees, no closed form · 17 built, nothing to judge by | 111 unsupported · 2 input | 0 differ · 17 failed | [booleans_count.txt][booleans] |
| Replay of the pin's blend tests | 239 | 159 | 10 refused by name · 54 unsupported | 16 differ | [blend_replay_count.txt][blend] |
| Replay of the pin's offset tests | 98 | 72 (pin: 86) | 4 refused · 12 unsupported · 5 input | 5 differ (open argument ruling, OF12) | [offset_replay_count.txt][offset] |
| Replay of the pin's defeature tests | 82 | 32 truth · 1 pin | 11 refused by name · 37 unsupported | 1 differs | [defeature_replay_count.txt][defeature] |
| Replay of the pin's STEP tests | 154 | 60 | 94 not replayed | 0 | [step_replay_count.txt][step] |
| Replay of the pin's cadir tests | 61 | 13 truth · 9 covered by an scx test of the same hazard | 39 not replayed | 0 differ | [cadir_replay_count.txt][cadir] |
| Replay of the pin's sketch tests | 381 | 62 truth · 18 pin | 6 refused by name · 234 unsupported · 55 skipped (they test the pin's internals) | 6 differ | [sketch_replay_count.txt][sketch] |
| CAD acid tests (11 multi-stage parts) | 72 stages | **22** (pin: 49) | every first failure is a named refusal or a timeout | 0 | [05-status.md][status], AC1 |

In the B-rep bench (596 cases in 23 groups, [corpus/brep-bench.tsv][bbench]), the latest
recorded results, as built right / refused / wrong, are:

| Group | scx | Recorded in |
|---|---|---|
| offset | 46 / 16 / 0 (the pin's last recorded figure: 5 / 37 / 20) | [05-status.md][status] |
| shell | 50 / 1 / 0 | [05-status.md][status] |
| fillet | 32 / 6 / 0 | [05-status.md][status] |
| chamfer | 27 / 0 / 0 | [05-status.md][status] |

The bench data is fetched separately (`SCX_BBENCH_DIR`), so these figures are as recorded,
not re-run for this page. The pin has 14,842 tests in all, each sorted by what it proves
([docs/research/81-pin-test-inventory.md](docs/research/81-pin-test-inventory.md)). The
replays above cover the families ported so far.

[fillets]: crates/scx-difftest/tests/diff/fillets_count.txt
[booleans]: crates/scx-difftest/tests/diff/booleans_count.txt
[blend]: crates/scx-difftest/tests/diff/blend_replay_count.txt
[offset]: crates/scx-difftest/tests/diff/offset_replay_count.txt
[defeature]: crates/scx-difftest/tests/diff/defeature_replay_count.txt
[step]: crates/scx-difftest/tests/diff/step_replay_count.txt
[cadir]: crates/scx-difftest/tests/diff/cadir_replay_count.txt
[sketch]: crates/scx-difftest/tests/diff/sketch_replay_count.txt
[status]: docs/05-status.md
[bbench]: corpus/brep-bench.tsv

## Known gaps

What scx cannot do yet, or does wrong, as of 2026-11-30:

- **Fillets listed as known.** [t_fillets.rs](crates/scx-difftest/tests/diff/t_fillets.rs)
  lists three cases, each with its count-file outcome:
  - a variable-radius law round on a box edge, `built MISSED`: an accuracy miss, off by
    4.8 × 10⁻⁵ in volume;
  - a G2-section round of a pipe on a plate, `built MISSED`: an accuracy miss, off by
    1.3 × 10⁻⁴ in volume;
  - a round on a tube rim as wide as its wall, `built truth`: the contract is undecided,
    as a zero-width rim face is left.
- **Offset argument rulings.** Five offset replays differ: zero-distance offsets that
  scx builds as unchanged bodies, and 2 km offsets. They are judged against a refusal
  only until the argument rulings are made (row OF12); this is a design question, not a
  wrong body.
- **Slant-cut cylinder offset.** Growing a slant-cut cylinder by 1.5 or 2 passes the
  rim's radius of curvature near the major end of the ellipse, so the rim's tube folds.
  scx refuses a rim tube that folds by name before any blend is built
  (`OffsetError::TubeFolds`, the pin's tube regularity check; row OF14a in
  [04-decisions.md](docs/04-decisions.md)) instead of building a wrong body.
- **NURBS operands in Booleans.** 98 of the 111 unsupported Boolean calls have a NURBS
  face. `scx-tess` also refuses NURBS faces for now, so scx cannot yet draw them.
- **Blend coverage.** In the blend replay, the largest unsupported groups are unrolled
  blends of shapes the unroller does not take yet (33 cases) and blend corners where
  rounds meet or turn (8). Of the 16 cases that differ, 3 fail in the blend trim or rib,
  and 13 build a body whose volume is off by 2.6 × 10⁻⁷ to 1.1 × 10⁻⁴ relative; 12 of
  those are a run-on end against an earlier round's end arc (row BL41).
- **Sketch.** 3-D wire sketches, profile detection, spline and arc curve kinds, and links
  to outside geometry are not built yet.
- **CAD acid tests.** scx completes 22 of 72 stages, against the pin's 49. Every scx stop
  is a named refusal or a timeout, never a wrong body.

## How correctness is checked

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/checks-dark.svg">
    <img src="docs/assets/checks-light.svg" alt="Inputs (pinned solidcore, closed-form truth, external benches) feed differential tests, replays of the pin's tests and bench groups, which write committed count files" width="100%">
  </picture>
</p>

- **Differential tests** (`scx-difftest`). Each test runs the same input through scx and
  the pin. Results must agree within tolerance (1e-12 relative by default). Where they
  disagree, the test must show from a closed form that the pin is the wrong one. Every
  case runs twice and must be bit-identical.
- **Replays of the pin's own tests.** The pin's fillet, Boolean, offset, defeature, STEP
  and sketch tests are run against scx and graded against truth, not against the pin.
  Each case is recorded as built truth, refused by name, unsupported, differs or failed.
- **Committed count files.** Each replay writes one line per case to a `*_count.txt` file
  in the repository. A run that lands worse than its file fails the test, as does a
  built body that breaks the body contract or misses its truth (apart from listed known
  cases). Gains are recorded by re-blessing the file in the same change.
- **Bench groups** (`scx-bench`). External benches score each case as built right,
  refused or wrong at 1e-6: the B-rep bench corpus and the CAD acid tests
  (`examples/acid.rs`).
- **Truth tests in every crate.** These cover volumes, areas and exact sections,
  certified bounds, Euler and contract checks on built bodies, and round trips through
  STEP and the record format.

## Crates

Thirty-seven library crates, each in a layer. A crate may depend only on crates in lower
layers. `cargo xtask layers` checks this against [layers.txt](layers.txt), dev-dependencies
included.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/layers-dark.svg">
    <img src="docs/assets/layers-light.svg" alt="The 37 library crates arranged in layers L0 to L10" width="100%">
  </picture>
</p>

<sub>The layer is the longest dependency path from `scx-num`, read from each `Cargo.toml`.</sub>

| Area | Crates |
|---|---|
| **Numbers and geometry** | `scx-num` (scalars, vectors, transforms, intervals) · `scx-algo` (roots, local solvers) · `scx-nurbs`, `scx-nurbs-surface` (NURBS as plain data) · `scx-curve` (analytic curves) · `scx-surface` (plane, cylinder, cone, sphere, torus in closed form) · `scx-planar` (validated planar profiles) · `scx-ssi` (surface–surface intersection) |
| **2-D and sketch** | `scx-sketch` (constraint residuals and solve) · `scx-teeth` (involute spline teeth) · `scx-dxf` (DXF to exact planar geometry) · `scx-sheetmetal` (flat pattern and fold) |
| **The body** | `scx-brep` (ids, the finished `Brep`, the editable `Draft`) · `scx-record` (the body record format) · `scx-check` (the body contract, proved) · `scx-bodyq` (point and pick queries) · `scx-mass` (volume, area, moments) · `scx-tess` (watertight tessellation with a proved chord bound) · `scx-hlr` (hidden-line views) · `scx-fates` (what became of each entity) |
| **Operations** | `scx-make` (primitives) · `scx-boolean` · `scx-blend` (fillet and chamfer) · `scx-offset` (offset, shell, thicken) · `scx-local` (move, replace and delete faces, draft) · `scx-deform` (bend, twist, unbend) · `scx-taper` · `scx-stitch` · `scx-repair` · `scx-mesh` (weld and distance proof) |
| **Exchange** | `scx-p21` (STEP Part 21 and Part 42) · `scx-step` (STEP solids and sheets) · `scx-cadir` (neutral CAD model) · `scx-import-sc` (solidcore saved bodies) · `scx-qif` (QIF 3.0: a part's model and requirements with persistent identifiers, written and read, and measured results) |
| **Features** | each family its own crate, on core crates only: `scx-prismatic` (hole, pocket, cut, pattern) · `scx-gears` (gears, shaft splines) · `scx-plastic` (emboss, lip) · `scx-surfacing` (fair, fill, bridge) · `scx-paths` (helix, path sweep, projection) · `scx-sheetmetal` · `scx-frames` (structural members) · `scx-weld` (weld beads) · `scx-fabrication` (dogbones, finger joints) · `scx-drawing` (hatch lines, paper gaps) |
| **Tools** | `scx-difftest` (against the pin) · `scx-testkit` (exact references for tests) · `scx-bench` (benches and examples) · `xtask` (repository checks) |

## Build and test

The toolchain is pinned in [rust-toolchain.toml](rust-toolchain.toml) (Rust 1.100.0,
edition 2024).

```sh
cargo build --release                 # every library crate
cargo xtask fast                      # lint, then tier-1 tests (fast; before every commit)
cargo xtask lint                      # conflict markers, fmt, clippy -D warnings, layers, headers
cargo xtask tests scx-blend scx-tess  # the full tests of named crates (CI runs these in shards)
cargo xtask tests --except scx-boolean
cargo xtask bench                     # build the benches (none run)
```

**Differential tests** build and run without the pin: they read its recorded answers and the
input files copied from it (`crates/scx-difftest/tests/data/pin-cases/`, with its `NOTICE`;
`cargo xtask sync-pin-cases` refreshes them from a clean checkout at `../sc-wt/scx-pin`). The
recorder and the benchmarks link it: they are their own workspaces (`--manifest-path
crates/scx-pin-record/Cargo.toml`, `crates/scx-bench/Cargo.toml`), and their build scripts
refuse any other checkout.

```sh
cargo xtask diff                      # the difftest suite, slow groups only when due
cargo xtask diff --changed-since main # only the groups your change can reach
cargo test -p scx-difftest --test diff t_fillets   # one group
```

To record gains in a count file, re-bless it, for example
`SCX_BLESS_FILLETS=1 cargo test -p scx-difftest --test diff t_fillets`. Commit the new file
with the change.

**Other checks:** `cargo xtask layers` (the dependency order), `cargo xtask headers` (every
`.rs` file says where it came from or that it was written for scx), `cargo xtask pin` (the pin checkout is clean and at the pinned commit), and
`cargo xtask corpus fetch|verify` (the STEP corpus, cached under `SCX_CORPUS_CACHE`).

## Documentation

| Document | What it holds |
|---|---|
| [AGENTS.md](AGENTS.md) | How to submit a pull request for review and landing, including stacked changes |
| [docs/01-architecture.md](docs/01-architecture.md) | The design: principles, crates, the body model, tolerances as data, errors, determinism |
| [docs/02-testing.md](docs/02-testing.md) | How results are proved: pin comparison, properties, determinism, tiers |
| [docs/04-decisions.md](docs/04-decisions.md) | Every decision, with its date and evidence, and what is still open |
| [docs/05-status.md](docs/05-status.md) | What is built, by plan row, with the figures behind it |
| [docs/11-api.md](docs/11-api.md) | The public API reference: an overview, then one page per crate |
| [docs/research/](docs/research/README.md) | Numbered investigation reports and plans |

## Licence

Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE). Code that came from solidcore
keeps its header naming the source file and commit; code written for scx says so.
