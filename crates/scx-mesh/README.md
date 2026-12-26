# scx-mesh

Triangle meshes: welding, measuring, reducing, STL files, and turning a mesh back into a body.

## What it handles

- A manifold triangle mesh type, made by welding a list of triangles exactly or within a distance.
- Certified distances between a mesh and a body, and between two meshes.
- Reconstruction: a closed mesh as an extrusion, a revolve, a part with shoulders, a mix of these,
  or a body of planar facets. The result is accepted only when it fits the mesh within the stated
  distance.
- Reducing the number of triangles, and levels of detail.
- Booleans on meshes.
- STL, binary and ASCII, read and written.
- The volume, centre and inertia of a closed mesh.

## Main entry points

- `TriMesh`, `weld`, `Weld::Exact`, `Weld::Within`.
- `prove_fit`, `mesh_hausdorff`, `face_to_mesh`, `mesh_to_body`.
- `reconstruct`, or one form alone: `extrusion`, `revolution`, `parts`, `mixed`, `faceted`.
- `reduce`, `levels`, `mesh_boolean`, `mesh_mass`.
- `stl`: the reader and writer.
- `MeshError`: names the corner, triangle, edge or vertex at fault.

Meshes made from a body come from [scx-tess](../scx-tess/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-algo](../scx-algo/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-brep](../scx-brep/README.md),
  [scx-mass](../scx-mass/README.md), [scx-tess](../scx-tess/README.md),
  [scx-boolean](../scx-boolean/README.md) and [scx-make](../scx-make/README.md).
- Used by [scx-step](../scx-step/README.md), [scx-paths](../scx-paths/README.md) and
  [scx-hybrid](../scx-hybrid/README.md).

## More

- [Public items](../../docs/api/scx-mesh.md). This page is generated and may lag behind the source.
