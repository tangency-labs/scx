# scx-weld

Weld beads as bodies, and the plane geometry of weld symbols.

## What it handles

- A bead along a straight edge between two planes, with a flat, convex or concave face.
- Beads on curved edges and curved faces.
- Several joints between several parts, with beads joined where they meet at a corner.
- Beads over part of an edge, with square, tapered or round ends.
- Finding the joints between two parts.
- Marks for a weld symbol's contour, and the height of a V groove.

## Main entry points

- `bead` with `Joint`, `Legs` and `Crown`.
- `beads` with `BeadJoint` and `BeadRun`: returns a `Weld` for each group of joints.
- `joints_between`, `joints_found_between`, `inside_corners`, `holes_under`.
- `Section`: a bead's cross-section in closed form.
- `contour_mark`, `v_groove_height`.
- `BeadError`: for example a leg longer than the face, with the room there is.

The parts are only read. Each bead is a body of its own.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-brep](../scx-brep/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-boolean](../scx-boolean/README.md) and
  [scx-make](../scx-make/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-weld.md). This page is generated and may lag behind the source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates).
