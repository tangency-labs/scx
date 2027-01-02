# 11. The public API

How to call the kernel from Rust: which crate does which job, the types every crate shares, and the
rules every operation follows. Each library crate has its own reference in [api/](api/), one file
per crate, listing every public item with its signature, source line and doc summary. The
[crate index](#crate-index) at the end links them all.

This document describes the code. The design behind it is in
[01-architecture.md](01-architecture.md), and the units, angles, orientation and determinism rules
are in [07-conventions.md](07-conventions.md). Tolerances are described in
[09-tolerances.md](09-tolerances.md). This page links to those documents and does not repeat them.

## How the reference is made

The item tables in `docs/api/*.md` and the crate index below are generated from the sources by
`cargo xtask api`. The generator parses each library crate from its `lib.rs` down its module tree
and lists what a caller can name:

- an item is listed when a path of `pub` modules and `pub use` re-exports reaches it from the crate
  root;
- `pub(crate)`, `pub(super)` and `pub(in ...)` items are left out, as are `#[doc(hidden)]` and
  `#[cfg(test)]` items, and `pub` items in a private module that nothing re-exports;
- each item is listed once, at its shortest public path, with its public inherent methods and
  associated constants under it (or, for a trait, its items).

Text between `<!-- api:begin -->` and `<!-- api:end -->` is regenerated on every run. Anything
outside those markers is written by hand and kept. The generator has three modes:

- `cargo xtask api` rewrites the generated blocks;
- `cargo xtask api --check` writes nothing, and fails when a block is stale or a relative link in
  these files points at nothing;
- `cargo xtask api --snippets` compiles and runs every `rust` code block in these files as a
  program of its own.

The reference is regenerated from time to time with `cargo xtask api`, so it may lag the code;
the sources are the authority. Source links name the file, not the line, so a regeneration
changes only what the public surface did. A merge conflict in `docs/api/` or in the index below
is resolved by running `cargo xtask api` on the merged tree, not by hand.

## Depending on the kernel

The kernel's crates are not on crates.io (`publish = false`); [Releases](16-releases.md) says what is planned. `scx-cadir-model` is the exception: it is on [crates.io](https://crates.io/crates/scx-cadir-model). Depend on the others from the repository by name,
for example `scx-brep = { git = "https://github.com/tangency-labs/scx" }`. Take only the crates you
need: a crate pulls in only the crates below it ([01 §1.4](01-architecture.md#14-choosing-a-subset)).

| To do this | Depend on |
|---|---|
| Vectors, points, frames, transforms, units, tolerance types, budgets, error kinds | [`scx-num`](api/scx-num.md) |
| The fixed hash, seeded random numbers, disjoint sets of indices | [`scx-base`](api/scx-base.md) |
| Elementary functions with the same bits everywhere, error-free sums and products | [`scx-fmath`](api/scx-fmath.md) |
| Polynomial roots, solvers, deterministic sorting, box trees | [`scx-algo`](api/scx-algo.md) |
| NURBS curves and surfaces as plain data | [`scx-nurbs`](api/scx-nurbs.md), [`scx-nurbs-surface`](api/scx-nurbs-surface.md) |
| Curves; surfaces and the geometry queries on them | [`scx-curve`](api/scx-curve.md), [`scx-surface`](api/scx-surface.md) |
| Surface-surface intersection | [`scx-ssi`](api/scx-ssi.md) |
| 2-D regions, profiles and their Booleans and offsets; sketch constraints | [`scx-planar`](api/scx-planar.md), [`scx-sketch`](api/scx-sketch.md) |
| Spline and gear teeth; sheet-metal flat patterns; DXF | [`scx-teeth`](api/scx-teeth.md), [`scx-sheetmetal`](api/scx-sheetmetal.md), [`scx-dxf`](api/scx-dxf.md) |
| The body: `Brep`, `Draft`, ids, `Document`, the operation context | [`scx-brep`](api/scx-brep.md) |
| Make bodies: primitives, extrude, revolve, sweep, loft, patches | [`scx-make`](api/scx-make.md) |
| Booleans, sections, imprint, split, interference | [`scx-boolean`](api/scx-boolean.md) |
| Fillets and chamfers; offset, shell, thicken; tapered extrusion | [`scx-blend`](api/scx-blend.md), [`scx-offset`](api/scx-offset.md), [`scx-taper`](api/scx-taper.md) |
| Move, replace and delete faces; face draft | [`scx-local`](api/scx-local.md) |
| Sew sheets; repair; bend and twist | [`scx-stitch`](api/scx-stitch.md), [`scx-repair`](api/scx-repair.md), [`scx-deform`](api/scx-deform.md) |
| Ask a body questions: classification, distance, ray hits, continuity | [`scx-bodyq`](api/scx-bodyq.md) |
| Area, volume, centroid, moments | [`scx-mass`](api/scx-mass.md) |
| Check validity; prove a result | [`scx-check`](api/scx-check.md) |
| Facets for display or export; hidden lines | [`scx-tess`](api/scx-tess.md), [`scx-hlr`](api/scx-hlr.md) |
| Meshes into bodies, STL | [`scx-mesh`](api/scx-mesh.md) |
| STEP read and write (Part 21 text in [`scx-p21`](api/scx-p21.md)) | [`scx-step`](api/scx-step.md) |
| QIF 3.0: a part's model and requirements with persistent identifiers, written; measured results, read | [`scx-qif`](api/scx-qif.md) |
| Save and load bodies exactly | [`scx-record`](api/scx-record.md) |
| Open designs saved by solidcore; the CADIR neutral model | [`scx-import-sc`](api/scx-import-sc.md), [`scx-cadir`](api/scx-cadir.md) |
| Features (hole, pocket, pattern, gear, emboss, fill, helix, hatch lines); frames; welds; naming across edits | [`scx-prismatic`](api/scx-prismatic.md), [`scx-gears`](api/scx-gears.md), [`scx-plastic`](api/scx-plastic.md), [`scx-surfacing`](api/scx-surfacing.md), [`scx-paths`](api/scx-paths.md), [`scx-drawing`](api/scx-drawing.md), [`scx-frames`](api/scx-frames.md), [`scx-weld`](api/scx-weld.md), [`scx-fates`](api/scx-fates.md) |

The workspace also holds four crates that are not libraries and have no reference file:

- `scx-testkit`: fixtures, generators and oracles for tests, a dev-dependency only;
- `scx-difftest`: differential tests against the pinned solidcore, never published;
- `scx-bench`: benchmarks against the pin, never published;
- `xtask`: the repository checks (`cargo xtask lint`, `layers`, `headers`, `api`, ...).

## The typical flow

1. **Make or import a body.** The constructors in `scx-make` take a `Frame`, sizes as `Length` and
   a `Document`. They return `Made { body, faces }`, where `faces` names each face by its role.
   STEP comes in through `scx-step::read`, saved bodies through `scx-record::decode`, and a body
   built face by face goes through a `Draft` (below).
2. **Run operations.** Each operation takes the bodies it reads by `&Brep`, its options, and a
   `Cx`. It returns `Done { body, changes, report }`: the new finished body, what became of each
   entity, and the warnings, skipped items and work used.
3. **Query.** `scx-bodyq`, `scx-mass` and `scx-tess` read a `&Brep` and return plain data.
4. **Check.** `scx_check::check` reports what is wrong with a body. `scx_check::contract` proves an
   operation result before an app keeps it ([01 §2.3](01-architecture.md#23-finished-and-editable-bodies),
   "The result contract").
5. **Export.** `scx_step::write::write_bodies` writes STEP text. `scx_record::encode` writes the
   exact stored form, and `scx_tess::tessellate` writes facets.

The example below makes a plate, drills it, checks the result, measures it, saves it and writes it
as STEP. `cargo xtask api --snippets` compiles and runs it.

```rust
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_check::{Scope, check};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_record::{Limits, decode, encode};
use scx_step::write::{Body, WriteOptions, write_bodies};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // The document holds the resolution every body here is finished under.
    let doc = Document::default();
    let mm = Length::from_mm;

    // 1. Make: a 40 x 30 x 10 plate and a pin through it.
    let plate = block(&Frame::WORLD, [mm(40.0), mm(30.0), mm(10.0)], &doc)?.body;
    let axis = Frame::new(Point3::new(20.0, 15.0, -1.0), Vec3::Z, Vec3::X).ok_or("frame")?;
    let pin = cylinder(&axis, mm(5.0), mm(12.0), &doc)?.body;

    // 2. Operate: the context bundles the document, settings, memo, stop flag and trace.
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let drilled = boolean(&plate, &pin, BooleanOp::Subtract, &mut cx)?.body;

    // 4. Check (before measuring, while the context is borrowed).
    let findings = check(&drilled, &mut cx, Scope::default())?;
    assert!(findings.is_clean());

    // 3. Query: the volume, to a relative accuracy, under a work budget.
    let v = volume(&drilled, RelAccuracy::new(1e-9)?, &mut Scratch::new(), &mut Budget::unlimited(), &stop)?;
    let exact = 40.0 * 30.0 * 10.0 - std::f64::consts::PI * 25.0 * 10.0;
    assert!((v.value - exact).abs() < 1e-6 * exact);

    // 5. Export: the exact stored form round-trips; STEP is text.
    let back = decode(&encode(&drilled)?, &doc, Limits::DEFAULT)?;
    assert_eq!(back.faces().len(), drilled.faces().len());
    let step = write_bodies("plate", &[Body { name: "plate", body: &drilled }], &WriteOptions::default(), &mut cx)?;
    assert!(step.text.starts_with("ISO-10303-21;"));
    Ok(())
}
```

## The core types

**`Brep` and `Draft`** ([`scx-brep`](api/scx-brep.md)). A `Brep` is a finished body and never
changes. Cloning it is cheap, because its tables are shared. Every write goes through a `Draft`:
`Brep::edit` gives a draft that shares every table until it writes one, and `Draft::finish` checks
the draft, stamps the document's resolution and returns a new `Brep` with the `Changes`. A failed
`finish` returns the draft and the cause (`Unfinished`). The views (`Face`, `Edge`, `Vertex`,
`Loop`, `Shell`, `Region`) borrow one entity of a body. See [01 §2](01-architecture.md#2-body-model).

**Edges of more than two faces.** Where a body touches itself or another along an edge, that is one
edge with all its faces, in order round it. `UsePairs::read(&body, budget, stop)` walks a body once, and
`UsePairs::of(edge)` then says which uses belong together: the two sides of each wedge of material, and
the piece of material each bounds. Where nothing tells, the answer says why and lists the uses:
`Uncertain`, `Tied` or `Mixed`; more answers may come, so a match needs a wildcard arm. An edge of one or two uses is answered too, so a program that wants two
faces an edge can ask for every edge the same way.

**Ids.** `RegionId`, `ShellId`, `FaceId`, `EdgeId` and `VertexId` are typed `u32` newtypes. They are
dense within one body's line of descent and never reused. Saving keeps them, and only
`Brep::compact` renumbers, returning an `IdMap`. An id is not a name across edits: follow
`Changes`, or use `scx-fates` ([01 §2.2](01-architecture.md#22-ids),
[07 §8](07-conventions.md#8-ids-and-identity)).

**`Document`** ([`scx-brep`](api/scx-brep.md)) holds the settings bodies are finished under,
chiefly the `Resolution`. `Document::default()` is the standard one.

**Tolerances** ([`scx-num`](api/scx-num.md)) are typed lengths in millimetres:

- `Length` is any length;
- `Resolution` (above 0) is how close two things must be to count as one;
- `Accuracy` (at least 0) is a proved bound on how far a stored entity lies from the exact one;
- `Recorded` pairs an accuracy with its `Basis` (`Measured`, `Certified(Cert)`, `Unproven(Cert)`,
  or `Stated`).

An edge or vertex with no record is within the body's resolution. See
[01 §4](01-architecture.md#4-tolerances-as-data) and [09](09-tolerances.md).

**The operation context `Cx`** (`scx_brep::op`) bundles what an operation reads besides its bodies:

- the `Document`;
- the `Settings` (seed and budget, with `with_*` builders);
- a `Scratch` memo that outlives one call;
- a `Stop` flag for cancellation;
- a `Trace` sink (`NoTrace` drops everything).

Geometry crates and the lower body reads take only what they use, for example `&mut Budget` and
`&Stop` ([01 §6.3](01-architecture.md#63-the-calling-convention)).

**`Budget`** (`scx_num::budget`) is a work limit in deterministic units, never time, so the same
budget stops at the same place on every machine. `Budget::unlimited()` sets no limit. Running out
is an `Exhausted` error, never a partial result.

**Results.** Operations return `Done<C>` (`scx_brep::op`): `body`, `changes` and a `Report<C>`
holding warnings, `Skipped<C>` items, raised accuracies and the work used. Constructors in
`scx-make` return `Made<R>`. An operation with no items to skip says so with its crate's `NoItems`
type ([01 §5.2](01-architecture.md#52-partial-success)).

## Errors

Each crate has one error type named after it (`MakeError`, `BooleanError`, `MassError`, ...),
with typed `#[non_exhaustive]` causes. Every error has `kind()`, which returns
`scx_base::error::ErrorKind` (`scx_num::error` re-exports it for now), and `name()`, a stable
string for the cause. Both are computed from the cause and never stored. The kind tells the caller what to do next:

| Kind | Meaning | The caller |
|---|---|---|
| `Refused` | The input is invalid or cannot hold as asked: a bad id, a false stated fact, a size that does not fit | changes the input |
| `Unsupported` | Valid input that this method does not build | tries another way; this is a gap in the kernel |
| `Exhausted` | A limit ran out: the work budget, allocation, depth or count | gives more, or stops |
| `Cancelled` | The caller's `Stop` was set | — |
| `Defect` | The kernel's own fault: an invariant broke | reports it |

`Refused` is the only kind that blames the input. The other four are failures on input that was
valid. A lower crate's error is held whole in a typed field of the upper cause, and
`scx_num::error::chain` prints the whole chain on one line. Library code never panics. See
[01 §5](01-architecture.md#5-errors).

## Conventions every operation follows

- **Reads take `&Brep`, and so do operations.** An operation reads its operands and returns a new
  finished body in `Done::body` (or `Made::body`). It never changes its input. A body you keep
  stays valid however many operations read it.
- **One finished result.** What comes back has passed `Draft::finish`. A failure returns an error
  and no body, except in an explicit skip mode, where each dropped item is reported with its cause.
- **No setters, no out-parameters.** Options are values: a `#[non_exhaustive]` struct built by a
  constructor and `with_*` methods (`Settings::new().with_seed(7)`), passed by reference. Results
  come back as return values, never through `&mut` arguments. The only `&mut` arguments are
  `Budget`, `Scratch` and the `Cx` that carries it, and none of them changes an answer.
- **No ambient state.** Nothing global or thread-local affects a result. The seed, budget and
  resolution are all passed in ([01 §6.1](01-architecture.md#61-no-ambient-state)).
- **Deterministic.** The same inputs give the same bits on every platform and with any number of
  workers. Iteration follows id order, and the budget counts work, not time
  ([01 §8](01-architecture.md#8-determinism-and-parallelism),
  [07 §7](07-conventions.md#7-determinism)).
- **Units.** Lengths are millimetres and angles are radians. Parameter domains and orientation
  follow [07](07-conventions.md).

## Crate index

Layer is the longest path of dependencies from `scx-num`, as in
[01 §1.1](01-architecture.md#11-the-core-crates); `scx-base` and `scx-fmath` are the base layer below it. Public items counts methods and associated items.

<!-- api-index:begin -->
<!-- Generated by `cargo xtask api`; edit outside the markers. -->

| Crate | Layer | Purpose | Public items |
|---|---:|---|---:|
| [`scx-base`](api/scx-base.md) | base | solidcorex base layer: shared non-numeric helpers used across the workspace: the shared error kinds and chain formatter (`error`), the one fixed hash and seeded random generator (`hash`), and disjoint sets of indices or keys (`union_find`). | 23 |
| [`scx-cadir-model`](api/scx-cadir-model.md) | 0 | scx's neutral CAD model: plain data types and their JSON form, with no kernel and no dependencies. | 82 |
| [`scx-fmath`](api/scx-fmath.md) | base | solidcorex's own elementary functions, correctly rounded, with the same bits on every platform (`fmath`), and the error-free transformations they stand on (`eft`). | 40 |
| [`scx-num`](api/scx-num.md) | 0 | Layer 0 of solidcorex: plain numbers. | 1147 |
| [`scx-algo`](api/scx-algo.md) | 1 | solidcorex layer 1: generic numerical algorithms over `scx-num` (Bernstein polynomials and their roots, closed-form polynomial roots, the local 1-D and N-D solvers, the adaptive ODE integrator and quadrature, the box tree, the executor). | 768 |
| [`scx-field`](api/scx-field.md) | 1 | Field graph v1 and scalar extensions v2. | 71 |
| [`scx-nurbs`](api/scx-nurbs.md) | 1 | solidcorex layer 1: NURBS as plain data over `scx-num`. | 421 |
| [`scx-p21`](api/scx-p21.md) | 1 | solidcorex layer 1: STEP's exchange structure (ISO 10303-21, "Part 21") read and written, the geometry entities of ISO 10303-42 as plain data, units (ISO 10303-41) and product structure. | 259 |
| [`scx-profile`](api/scx-profile.md) | 1 | solidcorex layer 0b: loose profile data and loose sketch planes (docs/07 §11, PF1589). | 55 |
| [`scx-threads`](api/scx-threads.md) | 1 | Screw threads: the standards' numbers for a thread, as data (row `PF97`, research 88). | 1140 |
| [`scx-curve`](api/scx-curve.md) | 2 | solidcorex layer 2: the analytic curves as plain data (research 63 §3). | 681 |
| [`scx-field-eval`](api/scx-field-eval.md) | 2 | Reference CPU evaluator for SCX field graphs. | 44 |
| [`scx-field-gpu`](api/scx-field-gpu.md) | 2 | WGSL point sampling for preview. Results are estimates, never certificates. Host applications own device selection and dispatch. See README.md. | 3 |
| [`scx-field-mesh`](api/scx-field-mesh.md) | 2 | Conservative octree pruning followed by dual contouring at a common finest depth. | 69 |
| [`scx-forms-model`](api/scx-forms-model.md) | 2 | A Forms control cage as plain data (PF2556), on scx-num and scx-algo only, so an application can build, edit and refine a cage without linking scx's NURBS, surface or topology crates: | 110 |
| [`scx-interchange`](api/scx-interchange.md) | 2 | Geometry services for interchange (IFC) source geometry: placements and profile sweeps (`geometry`, `extrusion`, `sweep`), geometry decoded from a file's numbers (`decode`), ear-clip triangulation (`triangulate`), planar faces recovered from source facets (`faces`, `boundary`) and the triangle mesh they share (`mesh`). | 127 |
| [`scx-nurbs-surface`](api/scx-nurbs-surface.md) | 2 | solidcorex layer 2: NURBS surfaces as plain data over `scx-nurbs`. | 647 |
| [`scx-spatial-gpu`](api/scx-spatial-gpu.md) | 2 | Opt-in WGSL compute shader contract and `std430` storage-buffer packer for SCX spatial broadphase (`D1`, `D10`). | 15 |
| [`scx-planar`](api/scx-planar.md) | 3 | solidcorex layer 2: planar profiles of lines, circular arcs, ellipse arcs and cubics (research 72 §4, 78 `TA3b`). | 654 |
| [`scx-surface`](api/scx-surface.md) | 3 | solidcorex layer 3: the analytic surface kinds, in closed form (research 63 §4). | 1865 |
| [`scx-brep`](api/scx-brep.md) | 4 | The boundary representation (01 §2): typed ids, records with their geometry by value, the immutable `Brep` and the editable `Draft`, and the views and iterators over both. | 887 |
| [`scx-drawing`](api/scx-drawing.md) | 4 | Drawing features (research 89): the 2-D geometry under a drawing's hatches, breaks and centre marks, on `scx-planar`'s validated regions. | 138 |
| [`scx-dxf`](api/scx-dxf.md) | 4 | solidcorex layer 4: reading DXF to planar geometry (research 79 §4, DX1 and DX2). | 116 |
| [`scx-forms`](api/scx-forms.md) | 4 | solidcorex core: the Forms geometry of solidcore (pin 08ddd4cd09), ported for parity (research 92). It is plain geometry over numbers, NURBS and surfaces, with no Brep: | 215 |
| [`scx-sketch`](api/scx-sketch.md) | 4 | The sketch constraint residuals, written once over a scalar ring and evaluated in `f64`, in intervals (`Ivl`) and in the gradient dual `Grad`. | 160 |
| [`scx-ssi`](api/scx-ssi.md) | 4 | solidcorex layer 4: surface-surface intersection (research 63 §5, research 73). | 265 |
| [`scx-teeth`](api/scx-teeth.md) | 4 | solidcorex layer 4: involute spline teeth. | 261 |
| [`scx-tess-model`](api/scx-tess-model.md) | 4 | A body's display plan and mesh as data (PF1667): the types scx-tess's tessellator fills, on scx's base crates only, so a kernel that is not scx can build a `TessPlan` and its `Mesh`, and the code that draws them never links scx-brep. | 119 |
| [`scx-bodyq`](api/scx-bodyq.md) | 5 | Queries of a finished body: which region a point lies in, or which face, edge or vertex it lies on (research 72 §3, as ruled in §12.4 row 2). | 613 |
| [`scx-deform`](api/scx-deform.md) | 5 | Deformations of bodies by closed-form maps (research 75 §5.5, 77 §5.1-§5.2): `deform` moves a whole body by a `VolumeMap` (a bend, twist, unbend or a chain of them) where every face and edge has an exact image by rule, and refuses by name where one has not. | 29 |
| [`scx-record`](api/scx-record.md) | 5 | solidcorex layer 6: the record format (research 63 §7), bytes and text, no files. | 109 |
| [`scx-tess`](api/scx-tess.md) | 5 | Tessellation of a body (research 72 §6): a mesh whose shared edges are sampled once, as a pure function of the edge, so a closed body gives a closed mesh, with a proved chord bound rather than a target. | 48 |
| [`scx-epoch`](api/scx-epoch.md) | 6 | The key a client's cache of scx bodies is held to (SC-CACHE, the 12-06 rulings MODEL CACHE STORES SCX RECORDS and RESULTS EPOCH). | 3 |
| [`scx-fates`](api/scx-fates.md) | 6 | What became of each face, edge and vertex across a body's edits (research 86 §2, FA1). | 58 |
| [`scx-forms-clearance`](api/scx-forms-clearance.md) | 6 | Proving that the limit surface of a Forms control cage stays clear of a body. | 29 |
| [`scx-gears`](api/scx-gears.md) | 6 | Gear features: toothed bodies and splines made from `scx-teeth` outlines (research 86 §3, tasks `FE4` and `FE6c`; research 89). | 81 |
| [`scx-hlr`](api/scx-hlr.md) | 6 | Hidden-line removal on scx's own evaluators (research 74 §5, task HL1): views, scenes of placed bodies, and every face's silhouette in closed form. | 96 |
| [`scx-mass`](api/scx-mass.md) | 6 | Mass properties of a body by boundary integrals over its faces (research 72 §2): the volume, the boundary's area, the first and second moments, one face's area and one edge's length. | 68 |
| [`scx-check`](api/scx-check.md) | 7 | The body contract (research 72 §7, task CK1): `contract` proves a finished body is a manifold, closed, outward solid and returns it as `Proved`, the only way to build one. | 101 |
| [`scx-stitch`](api/scx-stitch.md) | 8 | Stitching sheets into one body (74 §4.3, ST1 to ST3). | 57 |
| [`scx-boolean`](api/scx-boolean.md) | 9 | The Boolean of two finished bodies: union, subtraction and intersection (research 72 §5, as ruled in §12.4 rows 3 and 4). | 152 |
| [`scx-import-sc`](api/scx-import-sc.md) | 9 | solidcorex step-11 helper: opening the bodies solidcore saved (research 86 §7), without the pin. | 189 |
| [`scx-make`](api/scx-make.md) | 10 | Constructors of bodies (research 72 §4, tasks MK1 and MK3; 75 MK4): each takes a `Frame` and sizes, or a planar region (`extrude`, `revolve`), and returns a `Made`, the finished body with a typed record of its faces by role. | 642 |
| [`scx-fabrication`](api/scx-fabrication.md) | 11 | Fabrication features: the cuts that let parts made separately fit together. This crate is the home of the fabrication family (FC1). Tab and slot and other joints land here later. | 36 |
| [`scx-frames`](api/scx-frames.md) | 11 | Structural frames (01 §1.2, research 86 §4): members and their end trims and mitres (FR2); tube copes (FR3); gussets (FR4, `gusset`); section corners (FR5, `corners`); plates over a joint of members (PF5076, `joint_plate`, `joint_lines`) and what an end plate asks of the wall behind it (`end_plate`). | 202 |
| [`scx-local`](api/scx-local.md) | 11 | solidcorex layer 9: local operations on bodies (research 78, tasks LO1-LO11): move, replace and delete faces with the gap healed, fillet identification and removal, untrim, extend, dome and the face draft. | 357 |
| [`scx-mesh`](api/scx-mesh.md) | 11 | Triangle meshes (research 78 §3, task ME1). | 123 |
| [`scx-repair`](api/scx-repair.md) | 11 | Certified repair of bodies (research 75, tasks RP1-RP8): `heal` with items per defect, `sew` within a gap, `patch_holes`, `rebuild_analytic`, and `repair`'s list of steps; none needing Booleans. | 73 |
| [`scx-sheetmetal`](api/scx-sheetmetal.md) | 11 | solidcorex layer 4: flat pattern and fold of sheet metal parts, from a stated `Sheet` (research 78 §4, tasks SH1-SH7). | 385 |
| [`scx-taper`](api/scx-taper.md) | 11 | solidcorex layer 9: tapered extrusion (research 78 §5, tasks TA1-TA5). | 17 |
| [`scx-weld`](api/scx-weld.md) | 11 | solidcorex layer 9: weld beads and weld symbol marks (research 86 §5, tasks WE1 to WE3). | 103 |
| [`scx-blend`](api/scx-blend.md) | 12 | solidcorex layer 10: fillet and chamfer (research 80, tasks BL1-BL27). | 696 |
| [`scx-hybrid`](api/scx-hybrid.md) | 12 | Revisioned solid adapters for external field nodes. | 106 |
| [`scx-paths`](api/scx-paths.md) | 12 | Path features: space paths, sweeps along points or a helix, lofts to a point and projection onto a face (research 88 PT41; research 89). | 126 |
| [`scx-prismatic`](api/scx-prismatic.md) | 12 | Prismatic features: cuts and bosses made from extruded or revolved tools (research 86 §3, tasks FE1, FE2 and FE6; research 89). | 79 |
| [`scx-step`](api/scx-step.md) | 12 | STEP import and export of solids and sheets, on `scx_p21`. | 942 |
| [`scx-surfacing`](api/scx-surfacing.md) | 12 | Surfacing features: fair, fill and bridge (research 88 PT31, PT32 and PT37; research 89). | 85 |
| [`scx-cadir`](api/scx-cadir.md) | 13 | The neutral CAD model, and (from CD2) its reader into bodies and (from CD3) its writer back (research 86 §6, CD0 study). | 35 |
| [`scx-iges`](api/scx-iges.md) | 13 | IGES 5.3 import and export of solids and sheets (research 88 PT20 and PT24, ported from the pin's `iges_out.rs` and `iges_in.rs`). | 33 |
| [`scx-offset`](api/scx-offset.md) | 13 | solidcorex layer 11: offset faces, shell and thicken (research 80, tasks OF1-OF7). | 87 |
| [`scx-qif`](api/scx-qif.md) | 13 | QIF 3.0 (ISO 23952:2020) documents: XML that joins a part's model, what is required of it and what was measured. | 126 |
| [`scx-gears-scx`](api/scx-gears-scx.md) | 14 | scx as the kernel of `scx-gears`: `Scx` implements `scx_gears::Kernel` over scx's bodies and operations (ruling D49, 12-17; research 107 §9.6 step 2). | 2 |
| [`scx-plastic`](api/scx-plastic.md) | 14 | Plastic-part features: emboss and raised lips (research 86 §3, task FE5; research 88 PT27 and PT38; research 89). | 34 |
| [`scx-rig`](api/scx-rig.md) | 14 | SolidCraft's kernel calls, mapped to scx. | 66 |
<!-- api-index:end -->

## API1 as built (11-30)

Built: this overview, one reference file per library crate in [api/](api/) (37 crates, 5792 public
items counting methods and associated items), and `cargo xtask api` (`xtask/src/api.rs`), which
writes the tables and the index, checks them (`--check`) and runs the examples (`--snippets`). No
library code changed.

Decisions, proposed for coordinator review:

- **Parse with `syn` in xtask.** xtask had no dependencies. `syn`, `quote` and `proc-macro2` now
  sit in a new `[tool-external]` section of `layers.txt`, which only tool crates may use, so no
  library can start depending on them. For: a real parser handles nested modules, `#[path]`,
  `cfg(test)`, `pub use` groups and globs exactly, where a line scan would not. Against: a cold
  build of xtask now compiles `syn` (seconds, shared through the build cache), and the tool is no
  longer dependency-free. Rejected: rustdoc JSON (needs nightly, which is not installed); a separate
  tool crate (one more crate for one command). Adversarial check: the item lists were compared, by name,
  with the `all.html` lists rustdoc writes for every crate. The first run missed the
  macro-made id types and `scx_record::tags`; after the fix the only difference is the
  `scx-step` module that `scx-cadir` re-exports, which its reference lists as a re-export.
- **Reachability is computed, not assumed.** An item counts only when a chain of `pub` modules and
  `pub use` reaches it from the crate root; restricted visibility, `doc(hidden)` and test-only items
  are left out, and re-exports from other workspace crates name the defining file. Each item is
  listed once, at its shortest public path; other paths appear in the re-export table.
- **Items made by a crate's own `macro_rules!`** (the id types of `scx-brep` and
  `scx-sheetmetal`) are listed with their doc and line, and `#[macro_export]` macros at the crate
  root. Methods such a macro writes are not listed; nor are trait impls in general.
- **Generated text sits between markers**, so prose and examples written by hand survive a rerun.
- **Links name the file, not the line.** The first build linked each item's line, which moved
  with any edit above it, so every regeneration churned. Linking the file costs a search within
  it.

Ruled 11-30 (coordinator, for the owner): not checked in CI, by choice. Neither CI nor
`cargo xtask lint` runs `cargo xtask api --check`; docs that drift out of sync are acceptable and
no merge is blocked by them. The reference is regenerated from time to time, and source links
name the file, not the line, to keep those regenerations small.
