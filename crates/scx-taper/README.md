# scx-taper

Extrudes a profile with leaning walls: the drafted extrusion.

## What it handles

- Regions of lines and arcs, holes included, with every wall leaning by one angle, inward or
  outward. Walls are planes and cones.
- Regions with ellipse arcs or cubics, where the walls are proved to stay apart to the end.
- Walls that close to a point or a ridge.
- A straight foot below the taper.

## Main entry points

- `extrude`: a region, a frame, a `Span` and a `Taper` (the angle, and the rule for corners that
  open).
- `extrude_footed`: walls that start straight.
- `extrude_joined` and `extrude_footed_joined`: neighbouring segments of one curve make one wall.
- `TaperFaces`: the faces by role.
- `TaperError`: for example a section that changes shape before the end.

The angle is in radians, positive leaning inward, and less than a right angle. At angle zero the
result is the straight extrusion of [scx-make](../scx-make/README.md). To lean the faces of a body
that exists, use `draft_faces` in [scx-local](../scx-local/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-planar](../scx-planar/README.md),
  [scx-ssi](../scx-ssi/README.md), [scx-brep](../scx-brep/README.md),
  [scx-boolean](../scx-boolean/README.md) and [scx-make](../scx-make/README.md).
- Used by [scx-rig](../scx-rig/README.md) and [scx-lab](../scx-lab/README.md).

## More

- [Public items](../../docs/api/scx-taper.md). This page is generated and may lag behind the source.
