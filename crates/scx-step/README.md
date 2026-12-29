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
  at most `MAX_TREE_WORK` together. An area whose own numbers show that it meets its axis at a point
  gives a solid that touches itself there, with a note. One that is only nearer to its axis than the
  document tells apart is refused, as is a ring whose hole is that small.
  `Built::source_solid` keeps the primitive or sweep such a body was made from, in the frame of its
  part: a block's three lengths, for example. Of a tree with operations, or a copy, it keeps the
  last operation or copy. A sweep names its area, face or directrix by entity id, an operation or a copy what
  it is made of, so keep the `Exchange` to look that up. `ProductTree::placements_of` gives the
  places of the body in the assembly.
- By default the writer writes the faces of a solid. For a block, cylinder, cone, sphere,
  torus or wedge, `WriteOptions::with_primitive(part, body, source.solid)` asks for a
  `CSG_SOLID` in their place. The writer rebuilds the primitive in the part's frame and
  compares the whole body with `Brep::same_content`. An edit, even a move, can make the
  construction stale. Different numbering or seams can also fail the check. If the check
  fails or other records need the boundary, the writer keeps the faces and reports
  `Omitted::Primitive`. Ask for it only where the reader is known to take such solids: another
  program can leave the body out and not say so, as Open CASCADE 7.8.1 and 8.0.1 do.
- Assemblies: each part is built once, and the product tree places it. Parts in external files are
  joined from text the caller has read.
- Part 21 point references. For a delivery whose REFERENCE entries name Cartesian points,
  give `external::points::Delivery::new` the root key and a map of parsed exchanges. Pass the
  exchange from `bind_points()` to `read` or `import` and keep its per-reference findings.
  `write::Written::into_point_files` writes such a pair in memory. The application chooses
  and limits the files, and gives `bind_points` a budget and a stop. A point takes its units from the representation using it.
- Tessellated shapes, kept as meshes beside the bodies.
- AP242 scan points with optional normals, RGB colours and intensities. A scan stays in
  the part's frame, however often the part is placed. It contributes no body or volume.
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

## Writing a scan

Give `write::Scan::new` the name, part index and local points in millimetres. Set
`normals`, `colours` or `intensities` to `Some` with one entry per point, in point order.
Leave an absent channel at `None`. A zero reading, a black sample and a zero direction
are all supplied values. Nonzero direction ratios give unit normals on read. A short
or long list, a non-finite direction ratio or a non-finite intensity refuses the write
with the scan index and the affected channel.

`WriteOptions::with_scans` takes the scans and a total limit. Three points with all
three channels cost twelve entries, even if the part occurs twice. All files of a
split export share the limit. The reader's separate ceiling on points still applies.
AP242 editions 2 to 4 hold any combination of these channels in one dataset. Edition
1 leaves out the entire scan and reports it, or refuses the write in strict mode or
if no geometry would remain. Acquisition device records are outside this interface.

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
