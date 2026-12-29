# 118. Which pcurves stand off their edges without a bound?

One finished body per operation, on `cafe8b1dce` (#2391, PF818). Run
`cargo test -p scx-step --test pcurve_writers -- --nocapture` for the edges, faces,
senses and distance brackets. The tests use the writers as they stand.

## The two uses to look at

Turn the triangle (0, 0), (4, −1), (4, 1) once about the y axis at pitch 3 mm.
The vertex at the origin runs up the axis to (0, 3, 0). Both uses of that straight
edge (edge 0, face 0 forward and face 2 reversed) lack a bound. On **each**
the maximum same-parameter distance is between **1.57899e-6 and 1.57910e-6 mm**.
The lifting samples' rounding is 2.14e-14 mm or less. The ordinary full check
of this body returned no findings and no undecided questions.

In `scx-make/src/screw.rs`, `AxisRun::path` maps height linearly to the wall's
parameter and sets `row: false`. So `PathUse::on_wall` leaves the use without
the bound it gives a net row. But the wall rises by pitch times the **angle**
divided by a full turn. Inside a span the angle varies as
`m + 2 atan(a (u − m))`, not linearly in the parameter
(`scx-surface/src/procedural/screw.rs`, `Screw::turn_at` and `eval`).
The points can lie on the same axis and still disagree at a given parameter.
This does not establish a volume error for the screw.

## What the six bodies show

All distances are in mm. The sample and upper columns each give the largest
value over uses **without** a bound. The last column is a separate sample over
uses **with** a bound. A dash means there were no such uses.

| Body | Unmarked | Sample | Upper bound | Past rounding | Undecided | Marked | Marked sample |
|---|---:|---:|---:|---:|---:|---:|---:|
| Thread above | 16 | 1.57745e-6 | 1.57910e-6 | 2 | 4 | 2 | 3.15527e-6 |
| Blend, R0.5 on one edge of a 6 × 4 × 2 block | 30 | 3.886e-16 | 2.871e-14 | 0 | 1 | 0 | — |
| Sweep, 10 × 10 square up 40, twist 45°, final scale 1.5 | 16 | 1.986e-15 | 8.674e-14 | 0 | 0 | 8 | 1.57624e-6 |
| Loft, circles R2, R3, R2 at heights 0, 3, 6 | 6 | 8.882e-16 | 3.979e-15 | 0 | 0 | 0 | — |
| Lid, elliptical dome of height 1 on the block | 36 | 4.965e-16 | 9.261e-14 | 0 | 8 | 0 | — |
| STEP import, `cylinder_rim_off_its_wall.step` | 2 | 6.937e-15 | 6.644e-13 | 0 | 1 | 6 | 2.00000e-4 |

The sample is `pcurve_trim_seen_gap` (32 divisions plus knot-span samples).
It can miss a peak. For every unmarked pcurve, `pcurve_edge_gap` brackets the
maximum of `|S(p(t)) − C(t)|` over the edge interval. The test compares that
bracket with `standing_rounding` for this curve, surface and interval. A lower
bound above rounding counts as a miss. An upper bound within rounding clears
that use. The 14 straddling brackets remain undecided, even though no sample
there exceeded rounding. The upper bounds in the table are rounded up.
These six bodies do not clear a writer for other inputs.

## Why the record matters

The separate block test bows one pcurve by 4ht(1 − t) over a 4 mm edge.
The missing strip has area 8h/3. At half-height 1 mm its contribution to volume
has the same numerical value. At h = 2e-6 and 9.9e-6 mm the marked and unmarked
blocks pass the full check. Only the marked ones recover 88 mm² and 48 mm³.
This is a deliberate edit, separate from the six writer results.
