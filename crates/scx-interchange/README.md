# scx-interchange

Plain geometry for reading faceted and swept source data, such as the placements, profiles and
facets of an IFC file. It works on numbers and meshes and builds no bodies.

## What it handles

- Placements, and curves and sections decoded from a file's numbers: rectangles, circles, and I, C
  and U profiles.
- Straight sweeps of a profile.
- Planar faces recovered from triangles, and their boundary loops.
- Ear-clip triangulation of polygons, with holes.
- Joining the parts of a body into one mesh, splitting a mesh into its solids, and finding which
  shell holds which cavity.
- Repairing a damaged triangle mesh into a closed one.
- Subtracting one faceted boundary from another.

## Main entry points

- `Placement`, `ProfileExtrusion`, `Mesh`.
- `decode`, `sweep::prism`, `faces::flat_faces`, `boundary::resolvable_rings`.
- `triangulate::triangulate`, `mend::join`, `mend::solids`, `repair::repair`,
  `difference::subtract`.
- `orient_like_source`: winds a triangulation the way its source is wound.
- `DecodeRefusal`, `FaceRefusal`, `MeshRefusal`, `RepairRefusal`, `SweepRefusal`: the typed
  refusals.

There is no IFC parser here. The caller reads the file and passes the numbers in.

## How it fits

- Builds on [scx-num](../scx-num/README.md) and [scx-algo](../scx-algo/README.md).
- Used by [scx-tess-model](../scx-tess-model/README.md) and [scx-tess](../scx-tess/README.md).
