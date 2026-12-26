# scx-profile

Loose profile data: the segments, loops, regions and sketch planes that a sketch, a file or a plugin
hands over, held exactly as given.

## What it handles

- Boundary segments, closed loops of them, and regions made of an outer loop and holes.
- The plane a sketch lies in.
- Bézier segments of degree 1 to 9. The degree is the only thing checked when a value is made.

Any other value is kept, a NaN radius included. The kernel refuses bad values when it uses them,
with a typed error. The checked forms are `Segment` and `Region` in
[scx-planar](../scx-planar/README.md).

## Main entry points

- `Seg2`, `Loop2`, `Region2`, `Bezier`: the profile.
- `SketchPlane`, with `SketchPlane::XY`, `SketchPlane::XZ` and `SketchPlane::YZ`.
- `check_coordinates` and `Seg2::check`: tests a caller can run early.

The types are plain data with no kernel meaning, so an application can build profiles without
linking the rest of the kernel.

## How it fits

- Builds on [scx-num](../scx-num/README.md).
- Used by [scx-planar](../scx-planar/README.md), [scx-paths](../scx-paths/README.md) and
  [scx-drawing](../scx-drawing/README.md).

## More

- [Value types](../../docs/07-conventions.md#11-value-types): the rules these types follow.
