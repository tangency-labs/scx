# STEP signed-distance benchmark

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
- `reject` records the first failed precondition. This experiment requires
  one clean solid with a single identity placement and no skipped or unbuilt
  bodies. A sheet, a multi-part file or a missing placement can be a valid
  exchange outside this benchmark. Never count a rejection as a distance.
- `timeout`, `crash` and `worker_error` are reported separately and cause
  nonzero exit. The timeout covers the whole child process (default 60 s).
  On interruption only complete rows recovered from stdout are retained.
  Compare the query count to twice `count` before pooling data.
- Each query records local `xyz_mm`, group, charged work, elapsed nanoseconds
  and either `answer` with signed `mm` (negative inside), `Unknown`, or the
  specific error, such as `Limit`. Errors also cause nonzero exit. A fresh
  budget of `--work` units (default 50 million) applies to each call.
  Setting it to zero exercises exhaustion.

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
exclude sample generation, formatting and process startup. `prepare_ns`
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

## Observations on cb6051bd9

Measured with Rust 1.100.0 in the workspace dev profile, with other work
running. The first command above found 128 paths across `scx-difftest` (78),
`scx-step` (48), `scx-check` (1) and `scx-hybrid` (1). These are repository
regressions, including intentionally damaged files. Keep generated examples
separate. This corpus cannot establish coverage on a customer collection.

| Inputs | Ready / paths | Answers / attempts | Unknown | Median µs | p95 µs | Query work |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Repository | 54 / 128 | 2931 / 3456 | 525 | 11.1 | 815.3 | 448717 |
| Flange, 12 faces | 1 / 1 | 256 / 256 | 0 | 23.65 | 59.5 | 16560 |
| 4 × 4, 22 faces | 1 / 1 | 256 / 256 | 0 | 15.3 | 35.4 | 20830 |
| 8 × 8, 70 faces | 1 / 1 | 256 / 256 | 0 | 26.75 | 60.1 | 40662 |
| 12 × 12, 150 faces | 1 / 1 | 256 / 256 | 0 | 49.0 | 116.2 | 67148 |
| Counterbores, 202 faces | 1 / 1 | 255 / 256 | 1 | 48.2 | 84.7 | 75744 |

A second run repeated every non-timing field. Replaying after adding the
STEP reader warning guard also preserved every non-timing field. As a
negative control, replace `.MILLI.` with `.WIBBLE.` in a copy of
`crates/scx-hybrid/tests/data/rational-saddle.step`. The reader reports
a fallback to 1000 mm per unit. The worker emits `reject` with reason
`import_warning` and no queries.

No process failed, exceeded its timeout or returned a query error.
The 74 rejections included 45 with
zero placements, one other placement failure, 12 sheets, seven with a body
count other than one, six missing units and three unbuilt bodies. Preparing
all 128 files took 6.825 s summed across processes. The probes took 0.688 s.

Of 54 accepted files, 21 answered every probe. The box group answered
1510 of 1728 and the rim group 1421 of 1728. A separate diagnostic repeated
`closest_with` on the 525 undecided points with fresh budgets. In 518 the
witness had `exact == false`. The other seven had a nonzero gap and
`classify_point` returned `On`. The two `cone-wall-*` cases accounted for
83 undecided calls, the two `b19_torus_patch_and_rest*` cases for 69 and
`coil_groove_sphere_g1066` for 46. Testing additional interior-minimum
exclusions on trimmed cones and tori could target the first two groups.
A higher work ceiling alone would leave these numerical questions open.

The plates answered 1023 of 1024, with no sign differences from the
dimension checker and maximum absolute discrepancy below 4.45e-15 mm.
The one undecided point is the second box sample of the counterbored
plate, approximately (−30.000006, 20.000004, −1.2000024) mm. The classifier
reported `On` despite a nonzero numerical gap. It remains undecided.

### Independent reader and disagreements

A separate CadQuery 2.6.1 / OCP 7.8.1.1 run reopened the original STEP
files. Require one valid shape containing one solid with all the faces.
Use millimetres and compare body-local coordinates. Clear the top-level
location with `shape.located(cq.Location())` before extracting the solid.
In particular `stepped_tapered_hole.step` acquired a +1.093 mm shift along
Y in this reader. Retaining it would compare 24 samples at different
distances. This alignment applies only to this single-body experiment.

For each `answer`, measure against a compound of faces so a point inside
material can have a nonzero distance. Obtain membership separately.

```python
skin = cq.Compound.makeCompound(solid.Faces())
p = query["xyz_mm"]
d = skin.distance(cq.Vertex.makeVertex(*p))
if solid.isInside(cq.Vector(*p), 1e-8):
    d = -d
```

All 1279 generated answers agreed in sign and within 8e-15 mm. On the
repository files, OCP reported an invalid shape for
`block_bore_rim_edge_without_curve.step`, leaving its 64 answers unverified.
Of 2867 comparisons on 53 files, 18 differed by more than 1e-8 mm.
Eight had opposite signs, all positive in SCX and negative in OCP.
Indices below are zero-based positions in each JSON `queries` array.

- `cylinder_rim_two_edges_at_spline_seam.step` had 11 discrepancies.
  Signs differed at 23, 33, 35, 36, 46, 54 and 55. All seven points lie
  above the cap z = 20 + x/2. At index 46, (−11.716558, −5.434008,
  27.361094) mm is also outside radius 10. SCX returned +11.823767 mm
  and OCP −11.942740 mm. A separate numerical check took the minimum over
  the bottom disk, valid radial and cap projections, and the upper rim
  (10 cos t, 10 sin t, 20 + 5 cos t) minimized in eight angular intervals.
  It agreed with the 11 SCX answers within 2e-15 mm.
- `cylinder_spline_rims.step` differed only at index 55. Radius 9.998869
  and height 5.005305 mm place this point above the 5 mm cap. SCX gave
  +0.005305 mm and OCP −0.005305 mm.
- `tube_patch_shorter_than_its_face.step` had six magnitude differences
  at 21, 45, 49, 57, 61 and 63. Each end of the supporting patch falls
  0.005 mm short of its trim. Minimizing distance in plan to the reflected
  quadratic (10(1 − t²), 10(2t − t²)), 0 ≤ t ≤ 1, agreed with SCX within
  2e-12 mm. This models an extrusion extending up to both trims. The
  exchanged geometry leaves that interpretation uncertain near the ends.

These checks provide evidence at sampled coordinates. They establish no
global error bound or general guarantee of STEP fidelity.
