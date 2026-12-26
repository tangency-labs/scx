# scx-drawing

The 2-D geometry of drawings: hatching, breaks, centre marks and dimensions. It makes strokes and
positions; drawing them is the application's job.

## What it handles

- Families of parallel dashed lines clipped to a region, for hatching.
- Dash patterns carried on along a path.
- Strokes cut where they cross text or other lines, and centre marks.
- Views shortened by breaks, with their break marks.
- A dimension's lines, arrows and grips, and where its text snaps while it is dragged.
- Text frames and table lines, and a view's line of sight on paper.

## Main entry points

- `line_family`, `dash_phase`, `paper_gaps`, `in_line`.
- `view_break`, `sight`, `torus_view`.
- `dimension::dimension_lines`, `dimension_snap::snaps`, `text_frame::table_lines`.

Hidden and visible edges come from [scx-hlr](../scx-hlr/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-profile](../scx-profile/README.md) and
  [scx-planar](../scx-planar/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-drawing.md). This page is generated and may lag behind the
  source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates).
