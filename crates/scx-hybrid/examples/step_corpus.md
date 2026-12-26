# STEP signed-distance benchmark

For a dated run and independent checks, see the
[measurements](../../../docs/research/117-step-corpus.md).

Run from the workspace root with Python 3 and a Rust build. On Windows append
`.exe` to each executable path. For a private corpus, replace `crates` below
with one or more files or directories. The driver searches recursively for
`.step` and `.stp` in any case. Supply disjoint roots to count each path once.
Geometry stays local. The report contains filenames and coordinates.

```sh
cargo build --locked -p scx-hybrid --example step_corpus --example field_flange
python crates/scx-hybrid/examples/step_corpus.py target/debug/examples/step_corpus crates --timeout 45 > fixtures.jsonl
target/debug/examples/field_flange flange.step
python crates/scx-hybrid/examples/step_corpus.py target/debug/examples/step_corpus flange.step --count 128 > flange.jsonl
```

Use a new flange path. For optimized release runs add `--release` and use
`target/release/examples`. The workspace dev profile already uses opt-level 2.

## What a row means

Each file gets its own process. The driver writes one JSON object per path to
stdout and totals to stderr. Missing explicit files produce a file rejection.
An empty directory or a traversal failure is a command error.

- `ready` means every requested probe ran. Preparation includes UTF-8 file
  I/O, Part 21 parsing, STEP import with `ClosedModels::Surfaces`, a
  manifold contract check and a metered native snapshot. A parser warning
  or a STEP reader warning rejects the file before any probe.
  The importer context and the contract budget each use a limit of
  one billion units. No units are assumed and no healing is requested.
- `placement` separates ready files into two groups. `identity` means one
  identity placement referencing the measured body. `body_local` means no
  placement is listed. In both groups probes use the body's own frame.
  No assembly placement is inferred for an unplaced body.
- `reject` records the first failed precondition. The runner requires one
  clean solid, no skipped or unbuilt bodies, and either of the placement
  cases above. Sheets, multiple parts and nonidentity placements can be
  valid exchanges outside this benchmark. Never count a rejection as a distance.
- After import, `notes` lists each built body's STEP entity and the reader's
  description of each change, such as `PatchContinued`. The text can change
  with the reader version. `raised` lists each accuracy increase by body,
  entity, gap kind and before/after values in mm. Both lists survive a
  subsequent rejection.
- `timeout`, `crash` and `worker_error` are reported separately and cause
  nonzero exit. The timeout covers the whole child process (default 60 s).
  On interruption only complete rows recovered from stdout are retained.
  Compare the query count to twice `count` before pooling data.
- Each query records local `xyz_mm`, group, charged work, elapsed nanoseconds
  and either `answer` with signed `mm` (negative inside), `Unknown`, or the
  specific error, such as `Limit`. Errors also cause nonzero exit. A fresh
  budget of `--work` units (default 50 million) applies to each call.
  Setting it to zero exercises exhaustion.
- After all timed calls, replay each `Unknown` with its own fresh work limit.
  The `unknown_reason` is `nearest` for an unproved minimum and `coincident`
  for a resolved nonzero gap with point classification `On`. A coincidence
  band leaves the sign undecided. The remaining labels are `other`,
  `closest_failed` and `classification_failed`. The replay records
  `diagnostic_work` separately. It never changes the query status or time.
  An interrupted run may lack these diagnostics.

For indices 1 through `--count` (default 32), take a Halton triple in bases
2, 3 and 5. Alternate two probes per index.

1. Map the triple across the conservative body box enlarged about its
   centre by a factor of 1.2 (`box`).
2. Use base 7 at the same index to select a vertex or a quarter, half or
   three-quarter edge point from `Brep::span_points`. Add the centred
   triple times 0.002 times the largest original box width (`rim`). With
   no anchors use the reflected triple in the original box (`box_fallback`).

The coordinates depend on imported geometry, its enclosures and iteration
order. Compare coordinates before contrasting runs. Times include every
`BrepSolid::query`, including undecided calls and the first call. They
exclude sample generation, formatting, replay and process startup. `prepare_ns`
is separate. The p95 uses the nearest rank. Wall time depends on machine
load. Work counts are the repeatable measure under fixed geometry and code.

## Four dimensioned plates

This optional recipe uses CadQuery 2.6.1 to write new test solids. Run it
in a separate Python environment with an unused `plates` directory name.
The benchmark and dimension checker use the standard library only.

```python
from pathlib import Path
import cadquery as cq

out = Path("plates")
out.mkdir()
for n in (4, 8, 12):
    part = (cq.Workplane("XY").box(10*n, 10*n, 8).faces(">Z").workplane()
            .rarray(10, 10, n, n).hole(5))
    part.val().exportStep(str(out / f"{n}x{n}.step"))
part = (cq.Workplane("XY").box(100, 100, 10).edges("|Z").fillet(5)
        .faces(">Z").workplane().rarray(12, 12, 8, 8).cboreHole(4, 8, 3))
part.val().exportStep(str(out / "counterbore.step"))
```

```sh
python crates/scx-hybrid/examples/step_corpus.py target/debug/examples/step_corpus plates --count 128 > plates.jsonl
python crates/scx-hybrid/examples/step_plates.py plates.jsonl
```

The checker compares each returned value to the minimum over the outside
wall, the two perforated end faces, cylindrical bore walls and any annular
counterbore seats. The radial calculation uses the nearest grid centre.
The holes are disjoint and strictly inside the outline, so this also gives
a nearest rim of each radius. Membership follows from the outline, height
and bore radius at that height. A sign difference or absolute discrepancy
above 1e-8 mm fails this sample check. The threshold is specific to the
generated dimensions. Undecided queries remain visible in the totals.

## Independent reader comparison

To compare with CadQuery 2.6.1 and OCP 7.8.1.1, reopen each original STEP
file. Require one valid shape containing one solid with all the faces.
Use millimetres and compare body-local coordinates. Clear the top-level
location with `shape.located(cq.Location())` before extracting the solid.
This alignment applies only to this single-body experiment.

For each `answer`, measure against a compound of faces so a point inside
material can have a nonzero distance. Obtain membership separately.

```python
skin = cq.Compound.makeCompound(solid.Faces())
p = query["xyz_mm"]
d = skin.distance(cq.Vertex.makeVertex(*p))
if solid.isInside(cq.Vector(*p), 1e-8):
    d = -d
```

Run `cargo test --locked -p scx-hybrid --test spline_caps` for a direct
geometric check on the repository cylinders. It needs no Python packages.
