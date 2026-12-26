# scx-deform

Bends, twists and unbends whole bodies, and carries a body's faces from one surface onto another.

## What it handles

- Bend, twist and unbend maps, and chains of them.
- Bodies whose faces and edges have an exact image under the map. An edge with no exact image is
  fitted, and the fit's bound is recorded on it.
- Morphs that carry faces and points from a reference surface to a target.

The topology does not change: the result has the same ids, loops and shells as the input.

## Main entry points

- `deform`: a body and a `VolumeMap`, which [scx-surface](../scx-surface/README.md) defines.
- `morph`: a body and a `SurfaceMorph`.
- `DeformRefusal`: the result would fold or tear, with the face named.
- `DeformUnsupported`: a face or an edge with no image by rule or fit.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md) and
  [scx-brep](../scx-brep/README.md).
- Used by [scx-sheetmetal](../scx-sheetmetal/README.md) and [scx-plastic](../scx-plastic/README.md).

## More

- [Public items](../../docs/api/scx-deform.md). This page is generated and may lag behind the
  source.
