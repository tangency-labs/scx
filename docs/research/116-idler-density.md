# 116. An idler plate as a density field

Can a small design study exercise shared band solves and produce a field
using the existing graph vocabulary? [The experiment](../../prototypes/field-opt)
does both. It introduces no new field operation or file format.

## Problem

Use 1 mm square cells on a 114 × 84 mm grid. The design region is the
triangle through (12,12), (12,72) and (102,54) dilated by 12 mm, excluding
three 2.75 mm radius holes. Classify by cell center. Of the 6,094 retained
cells, hold those within 9.8 mm of the centers solid. Clamp both translations
at active nodes within 6 mm of either left center. Share each load equally
among active nodes within 6 mm of the right center.

The loads in N are (0,−40), (10,−40) and (−10,−40), weighted 1/2, 1/4
and 1/4. Minimize weighted compliance, the sum of weighted force-displacement
products. Use linear plane stress, four-node bilinear elements, 2 × 2 Gauss
integration, E = 69,000 N/mm², Poisson ratio 0.33 and thickness 6 mm.
Eliminate constrained rows and columns. Number free nodes by column and
factor the resulting band once per state for all three loads.

## Method

This is a new implementation of established density optimization methods.
See [Bendsøe and Sigmund on material interpolation](https://orbit.dtu.dk/en/publications/material-interpolation-schemes-in-topology-optimization/)
and [DTU's educational example](https://www.topopt.mek.dtu.dk/apps-and-software/efficient-topology-optimization-in-matlab).

- Filter design densities with a row-normalized cone of radius 4.8 mm,
  then restore the solid pads. Scale stiffness by 10⁻⁵ + (1 − 10⁻⁵)ρᵖ.
  Ramp p from 1.7 by 0.04 per update, capped at 3.3.
- Obtain the negative compliance derivative from the weighted local strain
  energies times the derivative of the stiffness scale. Mask pad outputs
  and apply the transpose filter to both this quantity and the volume
  derivative. The small strip test uses a centered finite difference.
- Update by optimality criteria with a 0.13 move limit, a design floor of
  0.0001 and 46 bisections on the multiplier. Initialize to 38.5% by
  unfiltered volume. After filtering and restoring the pads the first
  physical mean is 40.326%. States 1 through 99 meet the 38.5% target.
  The final proposed change is 0.0385. This is a fixed-length run, with
  no claim of convergence or global optimality.

## Checks and limits

An independent Python implementation used SciPy sparse LU with a different
node ordering, and a spatial index for the filter. Across 100 states
(957,600 samples including the masked region), the largest observed density
difference was 9.53 × 10⁻¹¹ or less, with zero changes of side at 0.5.
Weighted compliance agreed within 4 × 10⁻¹² N mm. The first and last values
were 0.42758835644 and 0.20721103001 N mm. Their exponents differ.

The release regression checks the means and endpoint objectives, then
decodes the 19,452-node graph and checks every 37th center. A second test
checks interpolation and both caps. This graph is aimed at CPU evaluation.
The representation grows with the grid, and a native sampled field would
need separate semantics for interpolation, extension and bounds.

The fixture bounds grid and band sizes and limits calls to 100 states. Each
state reserves
n(b+8)² + 1024 × element count, with n free degrees of freedom and b the
half-band. These are work units. Cancellation is checked at state and
solve boundaries. The factorization itself runs to completion. The model
omits out-of-plane loading, contacts, stress constraints and manufacturing
rules. Thresholding and redrawing a web both change its stiffness. Check
the resulting part separately.

## External grid experiment

[The grid example](../../prototypes/field-opt/examples/grid.rs) uses
`Node::External` for the density alone. The threshold and slab use the same
operations in both graphs. The 19,452-node graph occupies 174,261 bytes.
The nine-node graph occupies 90 bytes plus a separate 76,608-byte frame.
The original self-contained SCFG stays byte-identical in this run.
The grid loader builds 13,338 min/max entries including the zero halo,
213,408 bytes of interval data in memory. No wire change is needed.

### Query contract

- The host binds an ID and revision to a rectangular grid and supplies the
  dimensions. Missing or stale references fail with `Missing`. The example
  uses `Grid::from_asset` to recompute the revision from the format tag,
  dimensions and sample bytes. A host using `Grid::decode` supplies its
  own revision and must update it when the asset changes.
  The provider accepts 1 to 512 samples per axis, finite f64
  magnitudes up to 10⁶, 1 mm spacing and the same half-cell offset as the
  density study. These limits belong to this experiment.
- Evaluate four hats in row order. A ring of zero samples extends the grid
  one sample spacing beyond its outer centers, followed by constant zero.
  The metric stays `General`. The gradient returns `Unknown` on center
  lines within the support, including the outer ring. A line can be smooth
  by coincidence. The provider conservatively declines it.
- Each bilinear value lies in the convex hull of its four samples before
  rounding. Bound a box by the min and max of all supporting samples,
  using a pyramid of 2 × 2 reductions. Descend where a tile overhangs the
  sample rectangle. Include zero where the query leaves the center grid.
  Distances and hat weights lie in [0, 1]. Each weight has at most two
  rounded subtractions, so its absolute error is at most 2ε for
  ε = 2⁻⁵². In units of max(1, maximum sample magnitude), a two-term
  weighted sum adds at most 4ε from the weights and less than 4ε from the
  two products and addition. A second interpolation propagates the first
  error with weights summing to at most 1 + 4ε and adds the same local
  errors up to higher order terms. Pad each extreme by 64ε in those units
  and round outwards, also covering subnormal absolute errors.
- In addition to tape work the provider charges one unit at entry and
  four for an in-support point stencil. Bounds charge one per intersecting
  pyramid tile visited, including partially covered ancestors. Cancellation
  is polled on each charge. Asset loading and pyramid construction happen
  once outside the queries.

### CPU measurements

On a Ryzen 7 7800X3D, Windows x64, Rust 1.100.0 release, 512 seeded
midplane samples agreed bit for bit. Median `sample_with` time went from
402.81 to 0.265 µs per point. Mean work went from 19,452 to 13.92 units.
The examples call the scalar evaluator with shared work accounting.
No batch, regional specialisation or GPU path was timed.

Each pair below gives expanded hats / external grid. Width is mean upper
minus lower scalar bound. Mixed counts intervals containing zero, out of
128 seeded centers. Squares are at z = 3 mm. Cubes use the same centers,
with equal extent along z. Times are median microseconds per
`bounds_with` query across seven alternating-order runs after warmup.
The shorter grid passes repeat 64 times per run. Timings omit compilation,
asset preparation and validation probes.

| Region | Mean width | Mixed | µs/query | Mean work |
| --- | --- | --- | --- | --- |
| 1 mm square | 1.009 / 0.171 | 51 / 25 | 356.24 / 0.396 | 19,452 / 27.14 |
| 8 mm square | 2.257 / 0.582 | 85 / 79 | 354.08 / 0.669 | 19,452 / 66.96 |
| 32 mm square | 3.407 / 0.961 | 127 / 124 | 367.74 / 1.648 | 19,452 / 215.74 |
| 1 mm cube | 1.050 / 0.171 | 51 / 25 | 356.05 / 0.405 | 19,452 / 27.14 |
| 8 mm cube | 5.076 / 1.089 | 85 / 79 | 361.99 / 0.662 | 19,452 / 66.96 |
| 32 mm cube | 31.228 / 13.461 | 127 / 124 | 368.67 / 1.718 | 19,452 / 215.74 |

Independent interval arithmetic loses the dependence between neighboring
hats. At 1 mm the tighter range rules out 26 additional boxes. At 32 mm
nearly all boxes still straddle zero. The caps limit how much the grid
can improve the width of a tall box. This comparison measures this
particular expanded graph, and makes no general speed claim.

### Another use

[A separate test](../../prototypes/field-opt/tests/grid.rs) supplies a
synthetic 5 × 3 signed height map. The field z − height checks a flat
tool against an interpolated probe surface. The bounds show over 0.374 mm
of clearance on one footprint, while one point elsewhere penetrates by
0.125 mm. These values describe the interpolant only. A measurement
application would also have to account for probe uncertainty and avoid
extrapolating over unsampled regions.

For these two examples the existing external contract suffices. A host
still has to keep the payload, dimensions and revision together when
moving a design. The example recomputes the revision from the format
tag, both dimensions and every payload byte. The replay regression
swaps dimensions or changes a single bit without changing the length.
Both return `Missing`. This 64-bit checksum detects accidental changes
and can collide. Neither the provider nor its asset convention is a
kernel API.
