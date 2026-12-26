# scx-surface

The surfaces a face can lie on: planes, cylinders, cones, spheres and tori in closed form, NURBS
surfaces, and surfaces defined by how they are made.

## What it handles

- The five analytic kinds as small values: points, partial derivatives, normals, nearest points,
  edits and offsets, all in closed form.
- Procedural surfaces: revolved, extruded, swept, offset, blend and drafted-wall surfaces, and
  surfaces carried through a volume map. Each keeps its own definition and has a NURBS net within a
  stated bound.
- Curves meeting surfaces, curves projected or dropped onto surfaces, and the curve in a surface's
  parameter plane that stands for an edge (its pcurve), exact or fitted with a certified gap.
- Certified gaps between curves and surfaces, and between surfaces.
- Recognising a NURBS surface that is really an analytic one.
- Extending a surface past its edges, with the continuity reached at each side.
- Volume maps for bending, twisting and unbending.
- Skinning through sections, with or without a spine, and frames along a path.

## Main entry points

- `Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus`, `Procedural`, and `Surface`, which holds any of
  them or a NURBS surface.
- `Surface::invert`, `Surface::offset`, `Surface::restrict`.
- `intersect_curve`, `curve_on_surface`, `project_curve`, `drop_curve`.
- `pcurve_of`, `fit_pcurve`, `pcurve_edge_gap`.
- `recognize`, `extend`, `same_surface`, `approximate`.
- `blend::Blend`: a fillet's or chamfer's surface by its supports, spine, size and section.
- `VolumeMap`, `frames`, `skinned`, `certificate`.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md) and
  [scx-curve](../scx-curve/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-surface.md). This page is generated and may lag behind the
  source.
- [Curve and surface kinds](../../docs/01-architecture.md#73-curve-and-surface-kinds).
- [Orientation](../../docs/07-conventions.md#4-orientation): which way a surface's normal points.
