# scx-forms-model

A subdivision control cage as plain data: the smooth, sculpted shapes that this project calls Forms.
An application can build and edit a cage without linking the kernel.

## What it handles

- Cages of points and faces, with creases, corners, pins, seams and symmetry.
- Primitive cages: box, plane, quadball, cylinder, sphere, torus, tube and pipe.
- Offsets, ruled strips, extrusion of faces, and projection.
- Smoothing a rough cage, and spacing its points evenly.
- The rings of a bridge of several rows of faces between two openings.
- Catmull–Clark subdivision, and the position, tangents and normal of the limit surface at every
  control point.
- The limit surface as cells enclosed by their control points.

## Main entry points

- `Cage`, `Crease`, `Corner`, `Symmetry`.
- `cage`: primitives and edits.
- `subdivision`: one step of refinement, and the limit stencils.
- `LimitPoint`, `cells::Cell`.
- `CageError`.

## How it fits

- Builds on [scx-num](../scx-num/README.md) and [scx-algo](../scx-algo/README.md).
- Used by [scx-forms](../scx-forms/README.md) and
  [scx-forms-clearance](../scx-forms-clearance/README.md).
