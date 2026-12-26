# scx-local

Direct editing: changes to chosen faces and edges of a body, with the faces round them carried
along.

## What it handles

- Moving, turning and offsetting faces, and replacing them with other surfaces.
- Deleting faces and closing the gap with their neighbours, and removing whole features.
- Finding the chain of fillets through a face, and taking them off.
- Drafting faces about a neutral plane.
- Filling a face's holes by untrimming it, extending sheets, and doming a planar face.
- Editing the control points of a NURBS face, with its neighbours' seams kept shut.
- Splitting edges and faces, and projecting curves onto a body to trim it.

## Main entry points

- `move_faces`, `replace_faces`, `delete_faces`, `remove_faces`, `defeature`, `separate`.
- `blend::identify` and `blend::remove`: existing fillets.
- `draft_faces`, `untrim`, `extend_sheet`, `dome::dome`.
- `move_face_cvs`, `move_face_net`, `face_net`, `rebuild_face`.
- `local_events`: what a move would do to the topology, before anything is built.
- `split_edge`, `make_edge_in_face`, `subdivide_face`, `project_and_trim`.
- `LocalError`: one error type for the whole crate.

New fillets are in [scx-blend](../scx-blend/README.md); shells and thickening are in
[scx-offset](../scx-offset/README.md).

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md), [scx-bodyq](../scx-bodyq/README.md),
  [scx-check](../scx-check/README.md), [scx-stitch](../scx-stitch/README.md),
  [scx-boolean](../scx-boolean/README.md) and [scx-make](../scx-make/README.md).
- Used by [scx-blend](../scx-blend/README.md), [scx-offset](../scx-offset/README.md),
  [scx-surfacing](../scx-surfacing/README.md), [scx-rig](../scx-rig/README.md) and
  [scx-lab](../scx-lab/README.md).

## More

- [Public items](../../docs/api/scx-local.md). This page is generated and may lag behind the source.
