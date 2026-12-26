# scx-tess

Turns a body into triangles. Each edge is sampled once, and both its faces use the same points, so a
closed body gives a closed mesh.

## What it handles

- Faces on planes, cylinders, cones, spheres, tori, NURBS and procedural surfaces.
- Meshes with a proved bound on the chord error, for export, measurement and checks.
- Display meshes whose chord error on spline faces is measured at sample points, for the screen.
- Display plans that mesh every face they can and name the rest.
- Edge polylines alone, lines of constant parameter on faces, and previews with a triangle budget.

## Main entry points

- `tessellate` and `tessellate_faces`: a `Mesh` that keeps the chord bound, or an error.
- `plan`: the same, leaving out and naming a face that cannot be meshed.
- `display_mesh` and `display_plan`: for drawing.
- `wireframe`, `isoparms`, `sample_edge`.
- `TessSpec` and `MeshTolerance`: how fine the mesh is; `spec_for` makes a spec for a body.

`DisplayMesh` is a type of its own, so a sampled mesh cannot be passed where a proved one is needed.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-interchange](../scx-interchange/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-tess-model](../scx-tess-model/README.md) and
  [scx-brep](../scx-brep/README.md).
- Used by [scx-mesh](../scx-mesh/README.md), [scx-rig](../scx-rig/README.md) and
  [scx-lab-view](../scx-lab-view/README.md).

## More

- [Public items](../../docs/api/scx-tess.md). This page is generated and may lag behind the source.
