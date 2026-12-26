# scx-testkit

Independent truth for tests. It computes the right answer by another route, in exact or higher
precision, so that a library and its reference do not share a mistake. It is a dev-dependency only
and is never published.

## What it handles

- Exact integers and rationals, double-double arithmetic, and correctly rounded elementary
  functions.
- Exact evaluation of B-splines and NURBS, and analytic curves and surfaces in double-double.
- Certified roots, projections, and intersections of curves and surfaces.
- Closed-form volumes, areas and moments, and a membership test for solids built from primitives.
- Checks on meshes and on the structure of a body.
- Seeded inputs, good and badly conditioned, and test parts written as recipes.

## Main entry points

- `exact`, `rat`, `dd`, `mp`, `bound`: the arithmetic.
- `nurbs`, `analytic`, `quadric`, `poly`, `project`, `curve_surface`, `ssi`: the geometry.
- `solid`, `csg`, `mesh`, `topology`: solids and meshes.
- `sample`, `profile`, `recipe`, `corpus`: inputs.
- `bodies` (feature `bodies`): seeded bodies, valid and broken.
- `relations` (feature `relations`): how results must relate when a part is moved, mirrored, scaled,
  or cut and joined again.

Outside the two features, everything works on plain numbers and slices and uses no geometry type of
the kernel.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-planar](../scx-planar/README.md),
  [scx-brep](../scx-brep/README.md), [scx-mass](../scx-mass/README.md) and
  [scx-check](../scx-check/README.md).
- Used by the tests of most of the library crates.

## More

- [How to test each layer](../../docs/02-testing.md#4-by-layer).
