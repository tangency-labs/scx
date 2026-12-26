# scx-boolean

Combines bodies: union, subtraction and intersection, with splitting, trimming, sectioning and
imprinting on the same machinery.

## What it handles

- Solids and sheets with faces on planes, cylinders, cones, spheres, tori and NURBS surfaces.
- Two operands, or many at once.
- Any selection of the cells that several bodies cut space into.
- Splitting a body by a surface or a sheet, and trimming sheets.
- Plane sections, the curves where two bodies meet, and imprinting one body's edges on another.
- Whether two solids are apart, touching or overlapping, with the gap or the depth.

## Main entry points

- `boolean`, with `BooleanOp::Union`, `BooleanOp::Subtract` or `BooleanOp::Intersect`.
- `boolean_with`: also says whether faces split in an operand are merged.
- `boolean_all`: one operand with a list of others.
- `merge` and `combine`: selection by cells.
- `split`, `split_faces`, `trim`, `section`, `intersect`, `imprint`.
- `interference`.
- `BooleanError`: refusals, unsupported cases and defects, each named.

The operands are only read. The result shares the faces that were not cut, and its changes trace
each entity to its operand. The doc comment on `boolean_with` in [src/boolean.rs](src/boolean.rs)
has a complete example that runs as a test.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md), [scx-mass](../scx-mass/README.md),
  [scx-bodyq](../scx-bodyq/README.md) and [scx-stitch](../scx-stitch/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-boolean.md). This page is generated and may lag behind the
  source.
- [Changes and provenance](../../docs/01-architecture.md#26-changes-provenance-and-attributes).
