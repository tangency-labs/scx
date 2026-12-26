# scx-step

Imports and exports STEP: solids, sheets and assemblies, with the product data that travels with
them.

## What it handles

- Reading AP203, AP214 and AP242 files through [scx-p21](../scx-p21/README.md), and writing AP242.
- Solids and sheets on planes, cylinders, cones, spheres, tori, B-spline, revolved and extruded
  surfaces. A spline surface that is proved to be an analytic one is built as that.
- Solids a file gives only by their construction: blocks, cylinders, cones, spheres, tori and
  wedges, plane areas or faces extruded or revolved, discs and rings swept along lines and circular
  arcs that follow one another without a corner, moved, mirrored or scaled copies of a solid, and the
  trees of a `CSG_SOLID`: the union, the intersection and the difference of any of these and of
  solids given by their faces, which half spaces may cut. A tree has at most `MAX_TREE_NODES` nodes,
  and at most `MAX_TREE_DEPTH` operations or copies each done on what the one before gives, which do
  at most `MAX_TREE_WORK` together.
- Assemblies: each part is built once, and the product tree places it. Parts in external files are
  joined from text the caller has read.
- Tessellated shapes, kept as meshes beside the bodies.
- Colours, layers, materials, persistent identifiers, geometric validation properties, and semantic
  PMI (dimensions, tolerances and datums).
- What no reader takes: named in the report, and given on request as records that a caller can keep,
  each group of them tied to the parts, faces and PMI it is about.
- Optional steps on import: closing gaps, healing, and building a refused solid as surfaces.

## Main entry points

- `import`: builds everything in an `Exchange`, and returns `Import` with an `ImportReport`.
- `read`, then `build`: the same in two steps.
- `ReadOptions`: units to assume, gaps to close, healing and proof accuracy.
- `ProductTree`: the assembly as placed instances.
- `write::write_bodies` and `write::write`: bodies, or a tree of parts, to a file.
  `write::write_files` splits an assembly over several files.
- `pmi`, `material`, `presentation`, `ids`, `validation`, `tessellated`, `external`: the modules for
  the other data.
- `nets::read`: the records that the import does not use. `Nets::to_text` saves them, and
  `write::KeptNets` hands them to a write.
- `StepError`, `BuildError`.

A file that names no length or angle unit is refused unless the caller says what to assume. A body
that cannot be built is reported with its cause, and the rest of the file is still built.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-p21](../scx-p21/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-ssi](../scx-ssi/README.md), [scx-brep](../scx-brep/README.md),
  [scx-mass](../scx-mass/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-planar](../scx-planar/README.md),
  [scx-make](../scx-make/README.md), [scx-repair](../scx-repair/README.md) and
  [scx-mesh](../scx-mesh/README.md).
- Used by [scx-iges](../scx-iges/README.md), [scx-cadir](../scx-cadir/README.md),
  [scx-rig](../scx-rig/README.md) and [scx-fuzz](../scx-fuzz/README.md).

## More

- [Public items](../../docs/api/scx-step.md). This page is generated and may lag behind the source.
