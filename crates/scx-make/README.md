# scx-make

Builds bodies: primitives, extrusions, revolves, sweeps, lofts and patches. Each returns a finished
body with a typed record of which face is which.

## What it handles

- Primitives: block, wedge, cylinder, cone, sphere, torus and polyhedron.
- Planar profiles extruded, revolved, or turned by a screw motion, as solids or sheets.
- Profiles swept along paths, with rails, and solids swept through space.
- Lofts through sections, with rails, guides, a centre line, connectors, end tangency, or a point at
  the end.
- Surfaces through curves: Coons, Gordon and n-sided patches, ruled surfaces, and section blends.
- Sheets from planar regions or NURBS surfaces, and faces sewn from given edges.
- The hull of two circles, and frames along a path that turn as little as possible.

## Main entry points

- `block`, `wedge`, `cylinder`, `cone`, `sphere`, `torus`, `polyhedron`.
- `extrude`, `prism`, `revolve`, `screw`, `sweep_selected`, `sweep_solid`.
- `loft::loft`, `loft::loft_guided`, `loft::loft_rails`, `loft::loft_to_point`,
  `loft::loft_centerline`.
- `ruled`, `coons`, `gordon`, `n_sided`, `iso_fill`, `section_blend`, `fillet_sheets`.
- `sheet`, `nurbs_sheet`, `sew`, `spline_body`, `hull_of_circles`.
- `Made`: the body and its faces by role, for example `BlockFaces`.
- `MakeError`: a refused size or profile, an unsupported case, or a defect.

Bodies are built in place at the frame given, with exact edges and pcurves where the shape has them.
An extrusion with leaning walls is in [scx-taper](../scx-taper/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-forms](../scx-forms/README.md),
  [scx-brep](../scx-brep/README.md), [scx-bodyq](../scx-bodyq/README.md),
  [scx-check](../scx-check/README.md), [scx-stitch](../scx-stitch/README.md),
  [scx-boolean](../scx-boolean/README.md) and [scx-hlr](../scx-hlr/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-make.md). This page is generated and may lag behind the source.
