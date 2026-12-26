# scx-paths

Paths in space and what follows them: sweeps along points or a helix, lofts to a point, and curves
projected onto a face.

## What it handles

- Paths of lines, arcs, helices and Bézier spans, and smooth paths through points.
- Paths taken from edges, curves or a run of segments.
- Profiles swept along a point path, open or closed, as solids or sheets.
- Profiles swept along a helix, for springs and threads, and the same as a mesh.
- Lofts from a profile to a point, with rails.
- Runs of points fitted with arcs.

## Main entry points

- `PointPath`, `SpaceBezier`, `PathSeg`, `catmull_rom`.
- `sweep_point_path`, `sweep_point_path_open`, `sweep_point_path_with`.
- `sweep_helix`, `sweep_helix_mesh`, `Helix`.
- `loft_to_point`, `loft_to_point_with_rails`.
- `project_onto_face`.
- `edge_path`, `curve_path`, `along_path`, `biarc`, `fit_arcs`.
- `PathSweepCause`, `HelixCause`, `PathCause`, `ProjectCause`: the typed failures.

The general sweep and loft are in [scx-make](../scx-make/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-profile](../scx-profile/README.md),
  [scx-nurbs](../scx-nurbs/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-brep](../scx-brep/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-boolean](../scx-boolean/README.md),
  [scx-make](../scx-make/README.md) and [scx-mesh](../scx-mesh/README.md).
- Used by [scx-rig](../scx-rig/README.md), [scx-lab](../scx-lab/README.md) and
  [scx-lab-pin](../scx-lab-pin/README.md).

## More

- [Public items](../../docs/api/scx-paths.md). This page is generated and may lag behind the source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates).
