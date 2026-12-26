# scx-forms

The geometry behind Forms, the sculpted shapes made from a control cage: fills, pipes, matching and
picking. It works on numbers, NURBS and surfaces, and builds no bodies.

## What it handles

- Fills of a boundary with Coons and quad patches, and a proof that a rational patch is regular.
- Pipe networks: quad tubes swept along sampled paths, with junctions where branches meet.
- Matching a boundary to a target in position, tangent and curvature.
- Guide curves as exact Bézier pieces.
- Weighted moves of a cage's points.
- Replacing a planar face with a sculpted skin.
- Picking and visibility in a projected view.

## Main entry points

- `fill`: `fill::coons`, `fill::quad_cap`, `fill::regularity`, `fill::linkage`.
- `pipe`, `matching`, `guide_curves`, `curves`.
- `transform`, `surface_replace`, `view_queries`.
- `cage` and `subdivision`, from [scx-forms-model](../scx-forms-model/README.md).
- `FormsError`.

The application builds the body from ordinary kernel operations.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md) and [scx-forms-model](../scx-forms-model/README.md).
- Used by [scx-bodyq](../scx-bodyq/README.md), [scx-make](../scx-make/README.md) and
  [scx-repair](../scx-repair/README.md).
