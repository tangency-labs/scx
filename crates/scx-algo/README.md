# scx-algo

General numerical algorithms over [scx-num](../scx-num/README.md): root finding, local and global
solvers, triangulation and search trees. Nothing here names a curve, a surface or a body. The
solvers take the caller's function and pass its error type through.

## What it handles

- Polynomials in Bernstein form and their roots, and closed-form roots of quadratics, cubics and
  quartics.
- One-dimensional root finding and minimisation, Newton's method in several unknowns, and Krawczyk's
  interval test, which proves that a root exists and is the only one in its box.
- A global search over subdivision trees.
- Adaptive integration of ordinary differential equations, and quadrature.
- Constrained Delaunay triangulation in the plane, decided by exact predicates.
- Bounding-box trees, point sets, oriented boxes, and a voxel hash for near-coincident points.
- Closed-form helpers on points, planes, segments, triangles and polygons.
- Running independent items in parallel without changing the result.

## Main entry points

- `bernstein::Bernstein2`, `polynomial::{solve_quadratic, solve_cubic, solve_quartic}`.
- `local_solve1d::LocalSolve1d`, `local_solve_nd::LocalSolveNd`, `krawczyk::krawczyk`.
- `global_solve` with `split_tree::SplitTree`.
- `ode::{OdeIntegrator, Quadrature}`.
- `cdt::{triangulate, Triangulation}`.
- `box_grid2d::BoxGrid2d`: the boxes near a box in the plane, by a grid.
- `box_tree::BoxTree`, `point_set::PointSet`, `pseudo_box::PseudoBox`, `hash_table::HashTable`.
- `executor::{Executor, Serial, Scoped}`: an operation hands its independent items to the caller's
  executor.
- `geom`: the free geometric helpers.

## How it fits

- Builds on [scx-num](../scx-num/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-algo.md). This page is generated and may lag behind the source.
- [Determinism and parallelism](../../docs/01-architecture.md#8-determinism-and-parallelism).
