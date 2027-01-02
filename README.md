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
  <img alt="Rust 1.100.1, edition 2024" src="https://img.shields.io/badge/rust-1.100.1%20%C2%B7%202024-1f428f">
</p>

---

scx is a boundary-representation (B-rep) kernel: the part of a CAD program that holds solid bodies
and works on them. A body is made of faces on exact planes, cylinders, cones, spheres, tori and
NURBS surfaces, joined along edges.

It is a set of Rust libraries. You can depend on the few you need. The libraries use the standard
library and nothing else.

scx grew out of solidcore, a Rust kernel derived from NVIDIA's open-source USD BRep. solidcore at a
fixed commit, called "the pin" in this repository, is still the reference that results are compared
with.

<table>
  <tr>
    <td align="center" width="33%"><img src="docs/assets/render-rounded-block.svg" alt="A block with every edge rounded" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-bracket.svg" alt="A plate with a bored boss and four holes" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-tray.svg" alt="A shelled tray with rounded corners" width="100%"></td>
  </tr>
  <tr>
    <td valign="top"><sub><b>Rounded block.</b> <code>scx_make::block</code> 60 × 40 × 25 mm, then <code>scx_blend::blend</code> on all 12 edges at radius 6: 26 faces, with the spherical corner patches where three rounds meet.</sub></td>
    <td valign="top"><sub><b>Bracket.</b> A 90 × 60 × 12 mm plate united with a radius-16 boss, then a radius-9 bore and four radius-5 corner holes subtracted, each by <code>scx_boolean::boolean</code>: 13 faces.</sub></td>
    <td valign="top"><sub><b>Tray.</b> A 60 × 40 × 30 mm block, its four upright edges rounded at radius 8, then <code>scx_offset::shell</code> 2.5 mm inward with the top face removed: 19 faces.</sub></td>
  </tr>
  <tr>
    <td align="center" width="33%"><img src="docs/assets/render-housing.svg" alt="A rounded housing with a filleted pocket, a bore and four counterbored holes" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-pulley.svg" alt="A revolved V-groove pulley with a hub, a web and six bolt holes" width="100%"></td>
    <td align="center" width="33%"><img src="docs/assets/render-enclosure.svg" alt="A shelled enclosure with four screw bosses and a rib" width="100%"></td>
  </tr>
  <tr>
    <td valign="top"><sub><b>Housing.</b> An 80 × 60 × 30 mm block rounded on its upright edges by <code>scx_blend::blend</code>, a pocket cut by <code>scx_boolean::boolean</code> and its inside corners rounded by <code>blend</code>, then a bore and four counterbored holes by <code>boolean</code>: 32 faces.</sub></td>
    <td valign="top"><sub><b>Pulley.</b> A hub, web and V-groove rim turned by <code>scx_make::revolve</code>, the four web edges chamfered by <code>scx_blend::blend</code>, then six bolt holes by <code>scx_boolean::boolean</code>: 25 faces.</sub></td>
    <td valign="top"><sub><b>Enclosure.</b> A rounded block hollowed by <code>scx_offset::shell</code>, four bosses and a rib united by <code>scx_boolean::boolean</code>, the bosses&#39; feet chamfered by <code>scx_blend::blend</code> and drilled by <code>boolean</code>: 43 faces.</sub></td>
  </tr>
</table>

<sub>Each picture is the body as scx builds it, tessellated by <code>scx-tess</code> and drawn
flat-shaded with its edges, after it passes <code>scx_check::contract</code> and its volume
agrees with a fine mesh (and a closed form where the part has one). The parts are built in
<a href="crates/scx-bench/examples/render_svg.rs">render_svg.rs</a>, which is also a good first
example of calling the kernel. The <a href="crates/scx-bench/README.md">scx-bench README</a> says how
to run it.</sub>

## Contents

- [What it does](#what-it-does)
- [Goals](#goals)
- [How it works](#how-it-works)
- [Crates](#crates)
- [How correctness is checked](#how-correctness-is-checked)
- [Build and test](#build-and-test)
- [Documentation](#documentation)
- [Licence](#licence)

## What it does

- **Builds bodies:** blocks, cylinders, cones, spheres and tori; extrusions, revolves, sweeps and
  lofts; patches and ruled surfaces.
- **Combines and cuts them:** union, subtraction, intersection, split, trim and section.
- **Finishes them:** fillets, chamfers, shells, offsets, thickened sheets and draft.
- **Edits them directly:** move, replace and delete faces, take fillets off, bend and twist.
- **Makes features:** holes, pockets, patterns, gears, embossing, sheet metal, structural frames,
  weld beads and more.
- **Solves sketches:** constraints in the plane, and wires in space.
- **Reads and writes files:** STEP, IGES, DXF and STL, and its own exact format.
- **Answers questions:** volume and moments, picking, clearance, continuity and soundness.
- **Prepares drawings and displays:** triangle meshes, hidden-line views, hatching and dimensions.
- **Works with fields:** solids given by a formula, on their own or together with bodies.

## Goals

- **Libraries that show their mechanisms.** Each capability is a crate with plain signatures. An
  operation reads a body and returns a new, finished one. Nothing is hidden in a session or a
  global.
- **The correct answer.** Results are judged against closed forms, certificates and invariants. A
  result is never changed only to match another kernel.
- **The same answer every time.** The same input gives the same bits.
- **Speed.** The aim is the fastest kernel that is also correct.

The standing rules behind these are in [docs/04-decisions.md](docs/04-decisions.md).

## How it works

- **Bodies do not change.** A finished body is a `Brep`. An edit opens a `Draft`, and finishing the
  draft checks it and gives a new `Brep`, which shares every face that was not touched.
- **Tolerances are data.** A document has one resolution: how close two things must be to count as
  one. Each edge and vertex records how accurate it is, and how that was established.
- **An operation says what it did.** It returns the body, what became of each face, edge and vertex,
  and any warnings.
- **Errors are typed.** Each says what was refused and why, and whether the cause is the input, a
  case the method does not support, a limit, or a fault in the kernel.
- **Work has a limit.** Operations take a budget and a stop flag, so an application can bound it or
  cancel it.
- **Proofs can be traded for speed.** By default the bounds that an operation records are proved. In
  the Sample mode, some decisions rest on sample points instead, and the result says which.

Units are millimetres and radians. [docs/01-architecture.md](docs/01-architecture.md) has the full
design, and [docs/08-glossary.md](docs/08-glossary.md) explains the words.

## Crates

Each crate has a README that says what it is for, what it handles and where to start. A crate may
depend only on those listed above it in [layers.txt](layers.txt), and `cargo xtask layers` checks
this.

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/assets/layers-dark.svg">
    <img src="docs/assets/layers-light.svg" alt="The 61 library crates in rows L0 to L14, coloured by the groups below, with lines from each crate to those it builds on" width="100%">
  </picture>
</p>

<sub>A crate's row is the length of its longest chain of dependencies, read from each `Cargo.toml`.
Build, dev and test-tool dependencies are not shown.</sub>

### Numbers and geometry

Shared base helpers, plain mathematics and geometry. Nothing here knows what a body is.

| Crate | What it is for |
|---|---|
| [scx-base](crates/scx-base/README.md) | Shared non-numeric helpers: error kinds, fixed hashing, seeded RNG and disjoint sets |
| [scx-fmath](crates/scx-fmath/README.md) | Elementary functions, correctly rounded, with the same bits on every platform, and error-free transformations |
| [scx-num](crates/scx-num/README.md) | Vectors, transforms, intervals, exact predicates, units and work budgets |
| [scx-algo](crates/scx-algo/README.md) | Root finding, solvers, triangulation and search trees |
| [scx-nurbs](crates/scx-nurbs/README.md) | Knot vectors and NURBS curves |
| [scx-nurbs-surface](crates/scx-nurbs-surface/README.md) | NURBS surfaces |
| [scx-curve](crates/scx-curve/README.md) | Lines, conics and other curves, in space and in the plane |
| [scx-surface](crates/scx-surface/README.md) | Planes, cylinders, cones, spheres, tori, NURBS and swept or offset surfaces |
| [scx-ssi](crates/scx-ssi/README.md) | Where two surfaces meet |
| [scx-interchange](crates/scx-interchange/README.md) | Placements, facets and profile sweeps for faceted source data |

### Profiles, sketches and drawings

Work in the plane.

| Crate | What it is for |
|---|---|
| [scx-profile](crates/scx-profile/README.md) | Loose profile data, as a sketch or a file gives it |
| [scx-planar](crates/scx-planar/README.md) | Checked planar regions, with offsets, Booleans and splines |
| [scx-sketch](crates/scx-sketch/README.md) | The sketch constraint solver |
| [scx-teeth](crates/scx-teeth/README.md) | Exact outlines of gear and spline teeth |
| [scx-drawing](crates/scx-drawing/README.md) | Hatching, breaks, centre marks and dimensions |
| [scx-threads](crates/scx-threads/README.md) | Screw thread sizes and limits from the standards |

### The body

The body type, and everything that reads one.

| Crate | What it is for |
|---|---|
| [scx-brep](crates/scx-brep/README.md) | Regions, shells, faces, edges and vertices: the finished body and its editable draft |
| [scx-record](crates/scx-record/README.md) | The kernel's own file format for bodies |
| [scx-check](crates/scx-check/README.md) | Proof that a body is sound, or a list of what is wrong |
| [scx-bodyq](crates/scx-bodyq/README.md) | Picking, classifying, distances, continuity and feature recognition |
| [scx-mass](crates/scx-mass/README.md) | Volume, area, centre and moments |
| [scx-tess](crates/scx-tess/README.md) | Watertight triangle meshes |
| [scx-tess-model](crates/scx-tess-model/README.md) | Meshes and display plans as plain data, without the kernel |
| [scx-hlr](crates/scx-hlr/README.md) | Hidden-line views |
| [scx-fates](crates/scx-fates/README.md) | What became of each face, edge and vertex over a chain of edits |
| [scx-epoch](crates/scx-epoch/README.md) | The key for a cache of bodies |

### Operations

Each takes a body or a profile and returns a new body.

| Crate | What it is for |
|---|---|
| [scx-make](crates/scx-make/README.md) | Primitives, extrusions, revolves, sweeps, lofts and patches |
| [scx-taper](crates/scx-taper/README.md) | Extrusion with leaning walls |
| [scx-boolean](crates/scx-boolean/README.md) | Union, subtraction, intersection, split, trim and section |
| [scx-blend](crates/scx-blend/README.md) | Fillets and chamfers |
| [scx-offset](crates/scx-offset/README.md) | Offset faces, shells and thickened sheets |
| [scx-local](crates/scx-local/README.md) | Move, replace, delete and draft faces; remove fillets |
| [scx-deform](crates/scx-deform/README.md) | Bend, twist and unbend |
| [scx-stitch](crates/scx-stitch/README.md) | Join sheets into a body |
| [scx-repair](crates/scx-repair/README.md) | Heal, sew, patch holes and restore analytic faces |
| [scx-mesh](crates/scx-mesh/README.md) | Triangle meshes: weld, reduce, STL, and mesh to body |

### Features

Families of ready-made features. Each family depends on the crates above and not on other families.

| Crate | What it is for |
|---|---|
| [scx-prismatic](crates/scx-prismatic/README.md) | Holes, pockets, cuts, bosses and patterns |
| [scx-gears](crates/scx-gears/README.md) | Gears, splined shafts and hubs |
| [scx-gears-scx](crates/scx-gears-scx/README.md) | Runs the gear features on scx's bodies |
| [scx-plastic](crates/scx-plastic/README.md) | Embossing and lips |
| [scx-surfacing](crates/scx-surfacing/README.md) | Fairing, filling, bridging, ruled strips and extensions |
| [scx-paths](crates/scx-paths/README.md) | Sweeps along points and helices, and projection onto faces |
| [scx-sheetmetal](crates/scx-sheetmetal/README.md) | Flat patterns and folding |
| [scx-frames](crates/scx-frames/README.md) | Structural members, mitres, copes and gussets |
| [scx-weld](crates/scx-weld/README.md) | Weld beads and symbol marks |
| [scx-fabrication](crates/scx-fabrication/README.md) | Dogbone reliefs and finger joints |

### Exchange

Files in and out.

| Crate | What it is for |
|---|---|
| [scx-p21](crates/scx-p21/README.md) | STEP text and entities |
| [scx-step](crates/scx-step/README.md) | STEP solids, sheets, assemblies and product data |
| [scx-qif](crates/scx-qif/README.md) | QIF 3.0 documents of a part's model and requirements, written and read, and measured results |
| [scx-iges](crates/scx-iges/README.md) | IGES solids and sheets |
| [scx-dxf](crates/scx-dxf/README.md) | DXF drawings |
| [scx-cadir-model](crates/scx-cadir-model/README.md) | A neutral CAD model as plain data |
| [scx-cadir](crates/scx-cadir/README.md) | The neutral model to bodies and back |
| [scx-import-sc](crates/scx-import-sc/README.md) | Bodies saved by solidcore |

### Sculpted shapes

Smooth surfaces shaped by a control cage. The project calls them Forms.

| Crate | What it is for |
|---|---|
| [scx-forms-model](crates/scx-forms-model/README.md) | The control cage and its subdivision |
| [scx-forms](crates/scx-forms/README.md) | Fills, pipes, matching and picking |
| [scx-forms-clearance](crates/scx-forms-clearance/README.md) | Proof that a surface stays clear of a body |

### Fields

Solids given by a formula, negative inside and positive outside.

| Crate | What it is for |
|---|---|
| [scx-field](crates/scx-field/README.md) | The graph that describes a field, and its file format |
| [scx-field-eval](crates/scx-field-eval/README.md) | Evaluation on the CPU, with safe bounds |
| [scx-field-mesh](crates/scx-field-mesh/README.md) | Triangles from a field |
| [scx-field-gpu](crates/scx-field-gpu/README.md) | WGSL shaders for previews |
| [scx-hybrid](crates/scx-hybrid/README.md) | Fields and bodies together |

### Testing and tools

Not part of the kernel.

| Crate | What it is for |
|---|---|
| [scx-testkit](crates/scx-testkit/README.md) | Exact and high-precision truth for tests |
| [scx-difftest](crates/scx-difftest/README.md) | Differential tests against solidcore |
| [scx-pin-record](crates/scx-pin-record/README.md) | Records solidcore's answers for those tests |
| [scx-rig](crates/scx-rig/README.md) | Runs recorded application calls through scx |
| [scx-bench](crates/scx-bench/README.md) | Benchmarks and larger examples |
| [scx-fuzz](crates/scx-fuzz/README.md) | Fuzz targets for the STEP readers |
| [scx-lab](crates/scx-lab/README.md) | Parametric test parts written as scripts |
| [scx-lab-pin](crates/scx-lab-pin/README.md) | The same parts on solidcore, side by side |
| [scx-lab-view](crates/scx-lab-view/README.md) | The viewer for those parts |
| [xtask](xtask/README.md) | Repository checks, run as `cargo xtask` |

## How correctness is checked

- **Truth tests.** The libraries are tested against answers found another way: closed-form volumes
  and areas, exact arithmetic, certified bounds, and round trips through files.
- **The body contract.** `scx_check::contract` proves that a body is closed, manifold and facing
  outward. Tests run it on what the operations build.
- **Differential tests.** scx and the pin are given the same inputs, and the results are compared.
  Where they disagree, an independent reference decides which is right.
- **Recorded outcomes.** The replayed cases write one line each to files in the repository. A case
  that comes out worse than its line fails the test.
- **Repeatability.** Differential cases run twice and must give the same bits. CI also checks
  recorded hashes of the numeric crates on aarch64 and WebAssembly.
- **Fuzzing.** Changed copies of test files are fed to the STEP readers every night.

[docs/02-testing.md](docs/02-testing.md) describes all of this in detail.

## Build and test

The toolchain is pinned in [rust-toolchain.toml](rust-toolchain.toml), so `rustup` picks the right
one.

```sh
cargo build --release                 # every library crate
cargo xtask fast                      # lint, then the tests of every library
cargo xtask lint                      # formatting, clippy, layers and headers only
cargo xtask tests scx-blend scx-tess  # the tests of the crates named
cargo xtask diff                      # the differential tests
```

None of these needs solidcore: the differential tests read its recorded answers. The benchmarks, the
recorder and the case lab's comparison do link it. They are workspaces of their own, and
[scx-pin-record](crates/scx-pin-record/README.md) explains the setup.

The [xtask README](xtask/README.md) lists the other checks.

## Documentation

| Document | What it holds |
|---|---|
| [CONTRIBUTING.md](CONTRIBUTING.md) | How to report a problem, ask a question or send a change |
| [AGENTS.md](AGENTS.md) | How to send a pull request for review |
| [docs/README.md](docs/README.md) | The index of the documents, and where to start |
| [docs/01-architecture.md](docs/01-architecture.md) | The design: principles, crates, the body model, tolerances, errors, determinism |
| [docs/02-testing.md](docs/02-testing.md) | How results are proved |
| [docs/07-conventions.md](docs/07-conventions.md) | Units, angles, orientation, frames, ids and naming |
| [docs/08-glossary.md](docs/08-glossary.md) | What each word means |
| [docs/09-tolerances.md](docs/09-tolerances.md) | Resolution, accuracy and certificates |
| [docs/11-api.md](docs/11-api.md) | The API reference: an overview, then a page for each of the main crates |
| [Open faults](https://github.com/tangency-labs/scx/issues?q=is%3Aissue+is%3Aopen+label%3A%22type%3A+wrong+result%22%2C%22type%3A+refused%22) | Wrong results and refusals, as open issues, with a way round where there is one |
| [docs/04-decisions.md](docs/04-decisions.md) | Every decision, with its evidence |
| [docs/research/](docs/research/README.md) | Investigations and plans |

## Sponsors

[![CI powered by Blacksmith](docs/assets/blacksmith-ci-powered.png)](https://www.blacksmith.sh)

scx's CI runs on [Blacksmith](https://www.blacksmith.sh), which sponsors its CI minutes.

## Licence

Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE). Code that came from solidcore keeps a
header naming its source file and commit. Code written for scx says so.
