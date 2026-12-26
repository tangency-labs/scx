# scx-dxf

Reads and writes DXF drawings as exact planar geometry.

## What it handles

- ASCII and binary files.
- Lines, arcs, circles, ellipses, splines, polylines with bulges, blocks and inserts. A bulge is
  read as an exact arc.
- The drawing's units and layers. Nothing is scaled: the units are reported.
- Records that are not geometry, kept raw with the reason they were not read.
- Text encodings by code page.
- Writing planar paths as R12 or R2000, with every number spelled so that it reads back to the same
  bits.

## Main entry points

- `read`: bytes to a `Drawing`.
- `Drawing::expand`: places the inserts.
- `Entity`, `Geometry`, `Block`, `Insert`, `Units`.
- `write_dxf` and `write_shapes`, with `WriteOptions` and `Version`.
- `Tokens` and `Reader`: the file's groups and sections, below the geometry.
- `object_frame`, `arc_pieces`, `WirePlacement`: for a drawing read as lines in space.
- `DxfError`: a typed cause and the line it was found on.

To turn a drawing's lines and arcs into closed profiles, use `find_profiles` in
[scx-planar](../scx-planar/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md) and
  [scx-planar](../scx-planar/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-dxf.md). This page is generated and may lag behind the source.
