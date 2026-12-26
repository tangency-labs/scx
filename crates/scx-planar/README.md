# scx-planar

Checked planar profiles: closed regions of lines, arcs, ellipse arcs and cubics, and the 2-D
operations on them. The solid makers take their profiles from here.

## What it handles

- Regions with an outer loop and holes, proved closed, free of crossings and correctly nested.
- Whether a point is inside, outside or on the boundary.
- Offsets and tapers of a region up to the first change of shape, buffers and erosion.
- Union, subtraction and intersection of regions.
- Joining loose pieces into chains, thinning polylines, and finding the closed profiles that a
  drawing's lines and arcs bound.
- Sketch splines through points or over control points.
- Projecting sketch geometry onto another sketch plane, and planar loops in 3-D wires.
- Recognising circles and ellipses, and converting between bulged polylines, arcs and conics.

Lines and arcs are taken by every operation. Ellipse arcs and cubics are taken by regions and by
some of the operations; the others refuse them by name.

## Main entry points

- `Segment`, `Region`, `Loop`, and `Region::new`, `Region::classify`.
- `Seg2`, `Loop2` and `Region2`, the loose forms from [scx-profile](../scx-profile/README.md), with
  `Segment::from_loose` and `Region::from_loose` to check them.
- `offset`, `buffer`, `eroded`, `boolean`, `crossings`.
- `join`, `simplify`, `find_profiles`, `region_of_curves`.
- `spline`, `control_spline`, `wire3d`, `fill`, `bridge`: the modules for each subject.
- `PlanarError`: the one reason a profile is refused.

Every decision is exact or certified. The one tolerance is the caller's resolution.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-profile](../scx-profile/README.md),
  [scx-nurbs](../scx-nurbs/README.md), [scx-algo](../scx-algo/README.md),
  [scx-curve](../scx-curve/README.md) and [scx-surface](../scx-surface/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-planar.md). This page is generated and may lag behind the
  source.
- [Selection intent](../../docs/07-conventions.md#12-selection-intent).
