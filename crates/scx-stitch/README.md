# scx-stitch

Joins sheets into one body, and merges faces that lie on one surface.

## What it handles

- Several sheets gathered into one body, with vertices and edges that coincide made one.
- Edges cut where another sheet's vertex lies on them.
- A closed result made solid, with cavities, or left as sheets that face one way.
- The open edges of one body sewn, within the resolution or within a stated distance.
- Neighbouring faces merged where they are proved to lie on one surface, and lines joined.

## Main entry points

- `stitch`, with `Want::Sheets`, `Want::Solid` or `Want::Closed`.
- `stitch_within` and `sew_within`: with a stated distance.
- `sew`, `gather`, `open_edges`, `merge_faces`, `join_touching`.
- `StitchReport`: what was joined and what was left open.
- `StitchError`: a refusal, or a case it does not support.

Two edges are joined when the distance between them is certified to be within coincidence. A pair
that cannot be decided is left open and reported.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-brep](../scx-brep/README.md),
  [scx-mass](../scx-mass/README.md), [scx-bodyq](../scx-bodyq/README.md) and
  [scx-check](../scx-check/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-stitch.md). This page is generated and may lag behind the
  source.
