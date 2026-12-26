# scx-nurbs-surface

NURBS surfaces as plain data: a control net on two knot vectors from
[scx-nurbs](../scx-nurbs/README.md).

## What it handles

- Tensor-product surfaces, polynomial or rational, checked once when they are built.
- Points, partial derivatives, and enclosures of the partials over a box of parameters.
- Exact iso-curves, restriction to a box, turning, joining and side extension.
- Fitting at given parameters, skinning through section curves, translational and swung sweeps, and
  Coons patches.
- Fairing a net, matching a side to another surface at G0, G1 or G2, and editing control points.
- Bézier patches with their convex-hull ranges, and certified bounds on the distance between two
  surfaces.
- Collapsed sides (poles), folds, creases and other findings on a net.
- IGES entity 128, to and from a surface.

## Main entry points

- `Net`, `NurbsSurface`, `ParamAxis`, `CompatibleSurfaces`.
- `NurbsSurface::point`, `NurbsSurface::jet`, `NurbsSurface::eval_many`,
  `NurbsSurface::partials_over`.
- `NurbsSurface::iso`, `NurbsSurface::restrict`, `NurbsSurface::extended_side`.
- `NurbsSurface::distance`: a certified bound on how far apart two surfaces are.
- `fit`, `skin`, `sweeps`, `coons`, `fair`, `matching`, `net_edit`, `net_check`, `iges`: the modules
  for each subject.
- `NurbsSurfaceError`: why a net or a surface is refused.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md) and
  [scx-algo](../scx-algo/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-nurbs-surface.md). This page is generated and may lag behind the
  source.
