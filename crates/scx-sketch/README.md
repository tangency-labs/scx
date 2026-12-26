# scx-sketch

Solves 2-D sketch constraints, and wires in space.

## What it handles

- Points and circles joined by constraints: coincident, distance, angle, horizontal and vertical,
  parallel, perpendicular, tangent, equal, symmetric, midpoint, radius, arc length, pattern and
  smooth joins.
- A Levenberg–Marquardt solve with exact derivatives, for a whole sketch or a part of it.
- Which constraints are redundant and how many freedoms remain.
- Fillets kept as arcs of their corners through a solve.
- Lines, arcs and other curves of a 3-D wire sketch.
- The point where another sketch's curve pierces this sketch's plane.

## Main entry points

- `System`, `Constraint`, `Var`, `PointVar`, `CircleVar`.
- `solve`, `solve_with`, `solve_part`: return `Solved`.
- `constraint_residual`: how far one constraint is from being met.
- `rank::analyze`: redundancy and freedoms.
- `fillet::solve_sensed`, `pierce::pierce_point`, `wire::solve_wires`.
- `residual`: the constraint equations, written once and evaluated as numbers, gradients (`Grad`) or
  intervals.
- `SystemError`, `SolveError`, `Degenerate`.

A solved sketch becomes a profile in [scx-planar](../scx-planar/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md) and [scx-planar](../scx-planar/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-sketch.md). This page is generated and may lag behind the
  source.
