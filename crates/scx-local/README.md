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

## Tilting the top of a boss on a plate

Turn or draft the flat top of a boss far enough and it reaches the plate the boss stands on.
`AtPlate` says what happens there, wherever the hinge is.

- `AtPlate::CutIn`: the slope goes on into the plate, and out of the other side if it gets
  there.
- `AtPlate::Stop`: the slope ends at the plate's face and the plate stays whole.
  `draft_faces` does this.
- `AtPlate::AsBefore`: for a move saved before there was a choice, and what `move_faces` does.
  It cuts in, except that a turn that takes no more than a corner off the foot stops. Where it
  cuts in for a move that was refused before, `CutIntoPlate` says so.

`move_faces_with` and `draft_faces_with` take the choice. Save it with the feature. A top
pushed straight down is no tilt, and the choice has no say in it.

The old entry `move_faces` and a new Move Face are not the same. A new feature offers `CutIn`
and `Stop` (`AtPlate::OFFERED`), starts with `CutIn`, and passes the choice to
`move_faces_with`. `move_faces` passes `AsBefore`, which is never offered. The two differ
where the hinge is on or over the top, askew to the block's sides, and only a corner of the
foot goes below the plate: `move_faces` stops at the plate there, a new Move Face cuts in. A
new Draft starts with `Stop`, which is what `draft_faces` does.

For example, take a 10 mm cube on a plate 30 x 24 x 4 mm and turn its top by 60° about one
edge. With `Stop` the boss adds 500/√3 mm³ to the plate and covers 100/√3 mm² of it. With
`CutIn` the slope goes through the plate and takes another 122.872 mm³ out of it. A wall
that disappears is named by `FaceUsedUp`.

`Stop` clips a rectangular boss inside a rectangular plate. The hinge can run parallel to a
side: then the boss may stand alone or beside one other rectangular boss or through hole,
square or round, that doesn't touch it. The hinge can also run askew to the sides. Such a tilt
can take a corner off the foot, or, of a boss that stands alone, one whole side; a wall reduced
to a point on the plate is used up. If the whole top ends up below the plate's face, a boss of
any section goes and its hole in the plate closes. Everything else is refused with
`MoveUnsupported::StopAtPlate`, never cut in.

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
