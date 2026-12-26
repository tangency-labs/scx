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
