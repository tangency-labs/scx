# scx-bodyq

Questions about a finished body: where a point lies, what a ray hits, how far apart two bodies are,
and what features a part has. Nothing here changes a body.

## What it handles

- Which region a point lies in, or which face, edge or vertex it lies on.
- Picking by point, by ray and by stored reference.
- Contact and the least gap between bodies, faces and curves, and thin places within a body.
- Continuity across an edge, from G0 to G4, curvature, and combs.
- Chains of tangent edges and faces, and faces that lie on one surface.
- Tight bounding boxes, and the range of a face along a direction.
- Recognising holes, bores, hole stacks, slots, prisms and round walls, and reading walls and their
  thickness.
- Reads for particular tools: draft sides for a pull direction, hole spacing, and wall scans for an
  end plate.

## Main entry points

- `classify_point`: returns `PointClass::In` or `PointClass::On`.
- `pick`, `pick_at`, `pick_by_points`, `still_names`.
- `contact`, `faces_contact`, `curve_contact`, `thin_places`.
- `continuity`, `join`, `tangent_all_along`, `principal_curvatures`, `edge_comb`.
- `tangent_edge_chain`, `tangent_face_chain_ordered`, `faces_on_one_surface`.
- `tight_box`, `tight_body_box`, `closest_to_point`.
- `bores`, `hole_stacks`, `prism_section`.
- `BodyqError`: a question that cannot be decided is an error with a cause, never a guess.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-teeth](../scx-teeth/README.md),
  [scx-forms](../scx-forms/README.md), [scx-ssi](../scx-ssi/README.md) and
  [scx-brep](../scx-brep/README.md).
- Used by most of the crates above it.

## More

- [Public items](../../docs/api/scx-bodyq.md). This page is generated and may lag behind the source.
