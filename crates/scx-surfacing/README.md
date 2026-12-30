# scx-surfacing

Surfacing features: smoothing faces, patching holes, and bridging, ruling and extending surfaces.

## What it handles

- NURBS faces made fairer without moving their edges.
- Holes patched by a surface that meets its neighbours in position, tangent or curvature, with a
  crown or points to pass through.
- Bridges between two boundaries, and surfaces through boundary curves.
- Lofts from an edge chain over several faces, a strip for each edge tangent to its own face.
- Ruled strips along an edge chain, and sheets extended by a length, to a surface or to a body.
- Tensor patches laid side by side, sewn into one sheet.

## Main entry points

- `fair::fair_faces`.
- `fill::patch_edges` with `fill::PatchSpec`.
- `bridge::blend_between`, `bridge::loft_blend`, `bridge::boundary_patch`,
  `bridge::boundary_surface`.
- `bridge::loft_chain`, `bridge::stitch_loft` and `bridge::face_changes`.
- `ruled::ruled_strip`, `law::law_extend`, `law::law_up_to`, `law::law_up_to_body`.
- `patches::patch_sheet`.
- `Finished`: a proved solid, or a sheet. A sheet has no contract to prove.
- `FeatureError`.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-planar](../scx-planar/README.md),
  [scx-brep](../scx-brep/README.md), [scx-bodyq](../scx-bodyq/README.md),
  [scx-check](../scx-check/README.md), [scx-stitch](../scx-stitch/README.md),
  [scx-boolean](../scx-boolean/README.md), [scx-make](../scx-make/README.md),
  [scx-repair](../scx-repair/README.md) and [scx-local](../scx-local/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-surfacing.md). This page is generated and may lag behind the
  source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates).
