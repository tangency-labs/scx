# scx-teeth

Exact outlines of gear and spline teeth: plane curves, with no bodies.

## What it handles

- Involute teeth cut by a rack, with their root fillets and undercuts.
- Hub splines fitted to their shaft.
- Straight-sided splines and serrations.
- Internal gears, and how a pair of gears meshes: centre distance, backlash and interference.
- Splines and gears copied from a master profile, and the seat of a spline on a shaft.
- Views of an outline as points or spline curves, to a stated tolerance.

## Main entry points

- `InvoluteRack` and `RackCut`: a tooth's numbers in closed form.
- `external`, `hub`, `hub_for`, `spline_pair`: each gives an `Outline` or the numbers for one.
- `Outline`, `Piece`: one exact tooth, repeated by rotation.
- `straight`: straight-sided splines and serrations.
- `gear`, `mesh`, `pair`: meshing gears.
- `shaft_spline::plan`: a spline for a given shaft.
- `TeethError` and `TeethRefusal`: name the geometric cause.

[scx-gears](../scx-gears/README.md) turns outlines into bodies.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md) and [scx-planar](../scx-planar/README.md).
- Used by [scx-bodyq](../scx-bodyq/README.md) and [scx-gears](../scx-gears/README.md).

## More

- [Public items](../../docs/api/scx-teeth.md). This page is generated and may lag behind the source.
