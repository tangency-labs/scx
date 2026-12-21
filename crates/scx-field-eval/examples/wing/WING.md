# Clipped delta wing screening

The default example selects by geometry and can export a graph. The optional
study prints one CSV row per design, preserving all 27 candidates and their
order. Flight conditions also appear on stderr. Run from the workspace root.

```sh
cargo test --locked -p scx-field-eval --example wing
cargo run --release --locked -p scx-field-eval --example wing
cargo run --release --locked -p scx-field-eval --example wing -- --aero > wing.csv
cargo run --release --locked -p scx-field-eval --example wing -- --aero 2 20 > wing-2deg.csv
```

**Scope.** These are illustrative, steady, incompressible, inviscid attached-flow
calculations. Thin mean surfaces omit the lens thickness. Vortex lift, stall,
separation, laminar transition, surface friction, profile drag, wake roll-up,
structural deflection, trim and stability are outside the model. On a swept,
low-aspect-ratio wing, especially at the small tip Reynolds numbers here,
those effects can dominate. Even a numerically converged row cannot establish
actual performance, flight safety or a manufacturable design.

## Inputs and geometry

The optional arguments specify incidence in degrees and airspeed in m/s.
Defaults are 3° and 25 m/s with density 1.225 kg/m³, speed of sound 340 m/s
and dynamic viscosity 1.81 × 10⁻⁵ Pa·s. Tip Reynolds number is
`rho U c_tip / viscosity` with the chord converted to metres. It is diagnostic
only. Speed must lie in [1, 68] m/s (Mach ≤ 0.2). The entire batch is rejected
if any design exceeds 8° absolute local incidence. For example, 4° at the root
plus 0.08 rad of wash-in exceeds that limit. The limits bound the exercise
and do not guarantee attached flow. A failed solve exits nonzero. Discard any
partial CSV after a failure.

The same design iterator drives both the SCX field study and the lattice.

- Root chord is 100 mm, span 160 mm and thickness ratio 0.12.
- Leading-edge setback is 50, 65 or 75 mm at the tip. Tip chord is 10,
  20 or 30 mm. Both interpolate linearly with `eta = |y| / 80 mm`.
- Twist ramps from zero to −0.08, 0 or +0.08 rad about the section midpoint.
  X points downstream and Z up. Positive twist raises the trailing edge,
  so local incidence is `alpha - eta * twist_rad`.

The field evaluates the two attachment probes and one exclusion probe.
`probes_ok` requires negative, negative and positive signs respectively.
`volume_ok` uses the analytic parabolic-lens volume within 10% of 56,000 mm³.
These example constraints do not check the whole spar or its strength.

## Calculation

The vortex lattice uses a flat, untwisted reference planform with twist in the
linearized flow boundary condition. Panel rows are uniform along each chord.
The N strips span the full wing between edges at `y = -(b/2) cos(j π/N)`.
Each panel has a bound vortex from left to right at quarter-panel chord and
two semi-infinite streamwise legs. The control point is at three-quarter-panel
chord, halfway across the strip. Analytic Biot–Savart velocities give a dense
matrix. SCX's pivoted LU solves for panel circulation divided by speed in mm,
requiring induced vertical velocity divided by speed to cancel local incidence
in radians. Singular and nonfinite solutions are errors.

Sum the chordwise circulations per strip to obtain `g = Gamma/U`. Project the
piecewise constant strip values onto the first N sine modes of the planar
wake. For span b, reference area S and aspect ratio AR, use

```text
S   = (b/2) (root_chord + tip_chord)
AR  = b² / S
A_k = integral[0,π] g(theta) sin(k theta) dtheta / (π b)
CL  = π AR A_1
CDi = π AR sum[k=1..N] k A_k²
```

The first mode reproduces the strip integral for lift. The induced drag
includes only resolved modes and obeys the planar lower limit
`CDi ≥ CL² / (π AR)`. The tests compare the long-span single-panel slope with
2π per radian and an elliptic load with CL = π/2 and CDi = π/8 at AR = 2.
These references check the formulation and implementation independently of
any specific aircraft.

## Reading the CSV

Each coefficient is reported for 2×8, 4×16 and 8×32 panels (chord × span).
The force columns use the finest coefficients times `rho U² S / 2` in SI.
`max_residual` is the maximum absolute normal velocity mismatch divided by
airspeed over every control point and every grid. It must be ≤ 10⁻¹⁰.

For `converged`, the last refinement change in each coefficient must be no
larger than the previous change or be within one tenth of its tolerance.
It must also be within the full tolerance, 0.005 + 0.01 |CL| for lift and
0.0002 + 0.02 CDi for drag. These are numerical screening heuristics,
with no implied error bound on the continuum solution.

`load_status` requires convergence and checks illustrative lift ≥ 0.4 N and
induced drag ≤ 0.03 N. All grids must meet both thresholds for `within`.
A common failed limit on all three gives `outside`. Disagreement or lack of
convergence gives `indeterminate`. Either failed geometric test makes
`screen_status` outside, otherwise it follows the load status.

In the default study four rows fell within the combined gates, 18 outside
and five remained indeterminate. Nine rows failed the refinement check.
For the geometric selection (65 mm setback, 20 mm tip, zero twist), CL
changed from 0.16863 to 0.16200 to 0.15855. CDi changed from 0.003554 to
0.003205 to 0.003027. Treat these changes as evidence of grid sensitivity.
