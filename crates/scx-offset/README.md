# scx-offset

Moves faces along their normals: offset faces, hollowed bodies, and sheets thickened into solids.

## What it handles

- Chosen faces moved, each by its own distance, with their neighbours extended to meet them.
- Shells: a body hollowed to a wall thickness, inward or outward, with chosen faces left open.
- Sheets thickened to one side, the other, or both.
- Offset copies of faces as a new sheet, and whole sheets moved.
- The middle surface of a wall.
- A NURBS net that stands in for an offset surface within a tolerance.

## Main entry points

- `offset_faces`, `shell`, `thicken`, `offset_sheet`, `offset_sheets`.
- `Join::Extend` (faces extended to a sharp edge) and `Join::Round` (rounded edges).
- `Thicken`: which side, and how far.
- `offset_surface`, `certified_offset_net`, `mid_surface`.
- `OffsetError`: for example `OffsetError::WallTooThin`.

A flat face moved past the end of the face beside it stops there and says so. To cut through to the
next face, or to rebuild a feature saved before there was a choice, pass a `PastEnd` to
`offset_faces_with`: see [scx-local](../scx-local/README.md).

A positive distance in `offset_faces` moves a face away from the material. A negative thickness in
`shell` puts the wall inside the body.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md), [scx-mass](../scx-mass/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-boolean](../scx-boolean/README.md),
  [scx-make](../scx-make/README.md), [scx-local](../scx-local/README.md) and
  [scx-blend](../scx-blend/README.md).
- Used by [scx-gears-scx](../scx-gears-scx/README.md), [scx-plastic](../scx-plastic/README.md),
  [scx-rig](../scx-rig/README.md) and [scx-lab](../scx-lab/README.md).

## More

- [Public items](../../docs/api/scx-offset.md). This page is generated and may lag behind the
  source.
