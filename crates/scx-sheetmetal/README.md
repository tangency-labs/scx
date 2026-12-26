# scx-sheetmetal

Sheet metal: a part described by its panels and bends, laid out flat and folded up.

## What it handles

- A sheet as panels joined by bends, with a thickness, a K-factor, rips, reliefs and corners.
- Flat, cylindrical and conical panels, and spline surfaces proved to lie flat.
- The flat pattern, with each bend's zone and allowance.
- Folding flat outlines back into place.
- Reliefs, torn ends, beads, contour flanges and perforations.
- Flattening and folding faces of a body.

## Main entry points

- `Sheet::new`: the one check a sheet passes through. A `Refusal` names the panel or joint.
- `Panel`, `Joint`, `Bend`, `BendRule`, `Outline`, `Seg`.
- `develop`: a `Sheet` to a `Development`, the flat pattern.
- `fold`: where each panel and bend lies in space.
- `flatten`, `flatten_faces`, `fold_region`, `fold_sew`: the same for faces of a body.
- `offset_contour`, `tear_slit`, `hole_masses`, `certify_flat`.

Curves in the flat are exact where they have a closed form. The others are cubic pieces that carry
the bound they were proved to.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-brep](../scx-brep/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-make](../scx-make/README.md) and
  [scx-deform](../scx-deform/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-sheetmetal.md). This page is generated and may lag behind the
  source.
