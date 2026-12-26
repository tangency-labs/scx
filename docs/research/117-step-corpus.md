# STEP distance coverage on 2026-12-26

Measured on the geometry code at `cb6051bd9` with Rust 1.100.0,
workspace dev profile and other work running. The
[benchmark recipe](../../crates/scx-hybrid/examples/step_corpus.md)
defines the work limits, sampling, two placement groups and independent
comparisons. The repository has 128 paths across `scx-difftest` (78),
`scx-step` (48), `scx-check` (1) and `scx-hybrid` (1). These include
intentionally damaged files. The generated inputs are separate. The run
cannot establish coverage on a customer collection.

## Runs with both placement groups

On 2026-12-26 the revised worker and driver at `c287fb267` accepted
99 of 128 repository paths. Every one of the 45 single bodies without
a placement passed the remaining checks. These probes apply only in the
body's own frame. The standard CadQuery import in the recipe returned
zero objects on all 45, leaving their 2448 answers unchecked by that method.

| Placement | Ready | Answers / attempts | Nearest unresolved | Coincident | Median µs | p95 µs | Query work |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Identity | 54 | 2931 / 3456 | 518 | 7 | 11.7 | 851.5 | 448717 |
| Body local | 45 | 2448 / 2880 | 418 | 14 | 9.4 | 1022.4 | 368048 |
| Both | 99 | 5379 / 6336 | 936 | 21 | 10.5 | 924.2 | 816765 |

Forty files answered every probe. The 29 rejections were 12 sheets,
seven files with a body count other than one, six missing units, three
with unbuilt bodies and one with an unsupported placement. The importer
gave 160 notes and 62 accuracy increases including rejected files. The
`tube_patch_shorter_than_its_face.step` row records
`PatchContinued { face: 63 }` on body 78.

Preparation took 7.148 s summed over 128 files. The timed calls took
1.551 s. The `nearest` and `coincident` counts come from separate replays
of the 957 undecided calls after timing. No file timed out or crashed,
and no query returned a hard error. A second run repeated all non-timing
fields for the repository, flange and plates. On every previously ready
file, coordinates, results and work were unchanged from `612e96549`.

## Earlier identity-only run

These timings use the original driver at `f28fc4c07`. It required an
identity placement.

| Inputs | Ready / paths | Answers / attempts | Unknown | Median µs | p95 µs | Query work |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Repository | 54 / 128 | 2931 / 3456 | 525 | 11.1 | 815.3 | 448717 |
| Flange, 12 faces | 1 / 1 | 256 / 256 | 0 | 23.65 | 59.5 | 16560 |
| 4 × 4, 22 faces | 1 / 1 | 256 / 256 | 0 | 15.3 | 35.4 | 20830 |
| 8 × 8, 70 faces | 1 / 1 | 256 / 256 | 0 | 26.75 | 60.1 | 40662 |
| 12 × 12, 150 faces | 1 / 1 | 256 / 256 | 0 | 49.0 | 116.2 | 67148 |
| Counterbores, 202 faces | 1 / 1 | 255 / 256 | 1 | 48.2 | 84.7 | 75744 |

A second run repeated every non-timing field. Replaying after adding the
STEP reader warning guard at `612e96549` also preserved every non-timing
field. As a negative control, replace `.MILLI.` with `.WIBBLE.` in a copy of
`crates/scx-hybrid/tests/data/rational-saddle.step`. The reader reports
a fallback to 1000 mm per unit. The worker emits `reject` with reason
`import_warning` and no queries.

No process failed, exceeded its timeout or returned a query error.
The driver rejected the 45 unplaced solids along with the other 29 files.
Preparing all 128 files took 6.825 s summed across processes. The probes
took 0.688 s.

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
plate, approximately (−30.000006, 20.000004, −1.2000024) mm. The gap of about
4e-6 mm is inside the 1e-5 mm coincidence band. The classifier reported
`On`, so the sign remains undecided.

## Independent reader and disagreements

A separate CadQuery 2.6.1 and OCP 7.8.1.1 run compared accepted identity
placements in the body-local frame as in the recipe. In particular
`stepped_tapered_hole.step` acquired a +1.093 mm shift along Y in this
reader. Retaining it would compare 24 samples at different distances.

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
  file states an accuracy of 0.001 mm but its rims, seam and caps lie at
  z = −0.005 and 10.005 mm while the wall ends at 0 and 10 mm. SCX
  records `PatchContinued` to close those gaps. The six discrepancies
  are consistent with two readings of that conflicting geometry.

The [normal Rust tests](../../crates/scx-hybrid/tests/spline_caps.rs)
check all eight disputed signs without a second reader. For a cap
z = h + mx and a point (x, y, z), put g = z − h − mx. Here g is positive
and the plane foot at (x + mg/(1+m²), y) is within radius 10. Since all
material is below that plane, the signed distance is g/√(1+m²). At index
46 the foot radius is about 8.418 mm. The formula confirms SCX on all eight.

These checks provide evidence at sampled coordinates. They establish no
global error bound or general guarantee of STEP fidelity.
