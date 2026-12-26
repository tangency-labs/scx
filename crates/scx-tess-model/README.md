# scx-tess-model

A body's display mesh and drawing plan as data, apart from the code that makes them. A program that
only draws a mesh links this crate and not the kernel.

## What it handles

- Triangle meshes with one polyline per edge.
- Display plans: each face as a surface and a mesh of nodes that a shader can evaluate.
- The specification of a mesh: chord height, angle, size and shape limits.
- Statistics that name how each face was meshed and what was left out.

## Main entry points

- `Mesh`, `EdgePolyline`, `TessPlan`, `FacePlan`, `PlanSurface`, `Form`.
- `TessSpec`, `MeshTolerance`, `PreviewBudget`.
- `PlanStats`, `TessError`.
- `FaceIndex`, `EdgeIndex`: plain numbers, so another kernel can fill the same types.

[scx-tess](../scx-tess/README.md) fills these types and re-exports them.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-interchange](../scx-interchange/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md) and [scx-surface](../scx-surface/README.md).
- Used by [scx-tess](../scx-tess/README.md).
