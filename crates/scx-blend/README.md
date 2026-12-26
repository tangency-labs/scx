# scx-blend

Fillets and chamfers on the edges of a body.

## What it handles

- Rounds of constant or varying size, rounds held to a chord width, and chamfers by distance.
- Sections that are circular, conic, flat, or smooth in curvature.
- Chains of tangent edges, given as one ask or several, and convex and concave edges together.
- Corners where blends meet: mitres, balls, and setback corners closed by a fill.
- Rails that run off their face onto the next one.
- Chamfers of a single vertex.

## Main entry points

- `blend`: a body and a list of `BlendAsk`s, each with its edges, a `Size` and a section.
- `blend_with`: the same with `BlendOptions`, for setbacks and corner choices.
- `blend_open`: leaves the setback corners as holes and returns them.
- `plan` and `classify`: what a blend would do at each corner, without building it.
- `vertex_chamfers`, `corner_cuts`.
- `radius_supported`, `least_round`: whether a radius fits.
- `Blended` and `MadeFace`: which face rounds which edge.
- `InsertError`: refusals, named.

To find or remove fillets that are already on a body, use the `blend` module of
[scx-local](../scx-local/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md), [scx-mass](../scx-mass/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-boolean](../scx-boolean/README.md),
  [scx-make](../scx-make/README.md), [scx-repair](../scx-repair/README.md) and
  [scx-local](../scx-local/README.md).
- Used by [scx-offset](../scx-offset/README.md), [scx-rig](../scx-rig/README.md) and
  [scx-lab](../scx-lab/README.md).

## More

- [Public items](../../docs/api/scx-blend.md). This page is generated and may lag behind the source.
