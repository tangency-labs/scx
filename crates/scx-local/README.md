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
side. In that case the plate can carry up to two separate neighbours, at most one of them
another rectangular boss. The others are round or rectangular through holes. None may touch
the tilted boss. The hinge can also run askew to the sides. Such a tilt
can take a corner off the foot, or, of a boss that stands alone, one whole side; a wall reduced
to a point on the plate is used up. If the whole top ends up below the plate's face, a boss of
any section goes and its hole in the plate closes. Everything else is refused with
`MoveUnsupported::StopAtPlate`, never cut in.

## Moving a face beside a chamfer

`MovedChamfers` says what becomes of a chamfer beside a moved face. A chamfer is known by its shape, a narrow flat or
conical strip between two faces that would meet in a sharp edge, so imported and spline parts count too.

- `MovedChamfers::KeepSize`: it goes along and keeps its two setbacks. This is what the plain
  functions do, and what a new feature starts with. A strip that may be a chamfer and may not stays in its plane, and
  `StripKeptPlane` names it, the two faces and the reason. One that no longer fits is refused with
  `MoveRefusal::ChamferSize`.
- `MovedChamfers::KeepPlane`: it stays in its plane and gets wider or narrower. So it did before there was a choice,
  and a move saved then holds this one.
  It has no effect on a chain of chamfers stored as blends, as one round a leaning corner is: Move Face in scx-offset
  makes that again at its size whatever is chosen.

Save the choice by its `code()`. To make a saved move again, start from `MoveOptions::as_saved()` and put the saved
choices on top. A `PastEnd` or an `AtPlate` passed alone leaves chamfers in their planes, so a caller that knows nothing of
this choice gets what it got. `move_faces` and `move_faces_with` here carry
no rounds along: a part with rounds beside the strip goes through `scx_offset::direct`.

## Moving a face past the end of a face beside it

Lower a wall's top, push a pocket's wall or widen a post, and the face beside the moved one may
end before the move does: at a fold where the roof rises, at a step, at a ridge. `PastEnd`
says what happens there.

- `PastEnd::Stop`: the move reaches as far as the plane beside it does. Stock past the end
  stays, or a gap does where the move adds, and `StoppedAtEnd` names it. This is what the
  plain functions do, and what a new feature starts with.
- `PastEnd::CutThrough`: the moved face goes on to the next face past the fold, no further.
  Where that isn't built it is refused with `MoveRefusal::PastFold`, never stopped in silence.
  `Stop` is refused in the same way where it isn't built: round two faces, as for two moved
  faces side by side. The message names the other choices.
- `PastEnd::AsBefore`: for a move saved before there was a choice. It gives what 0.8.0 gave,
  which cuts through for some bodies and stops for others, and it says nothing. Never offer it.

`move_faces_with` here, and `offset_faces_with`, `direct::move_faces_with` and
`direct::replace_faces_with` in [scx-offset](../scx-offset/README.md), take the choice. Save it
with the feature. **A replay of a feature that was saved without one must pass `AsBefore`:**
the plain functions stop.

`move_reach` answers before the move, without making it: for each such place, the neighbour
that ends, the face past it, how far the moved face goes until then, and the faces that would
have to go along for nothing to stay, each with its distance where one distance does it. If
`MoveReach::undecided` names a face, it could not tell there, and an empty list is no promise.

A hole in the moved face, or a boss on it, is no exception. Lower a plate past the ledge of a
counterbore or past a pocket's floor, and the stock under it stays as a step; raise it past a
boss's top, and a gap stays over that. `AsBefore` and `CutThrough` take the floor or top along.

An end is looked for beside flat faces that move level with themselves. A round face, one that
turns, or a curved neighbour is settled only where nothing can end on the way, or where a
chamfered or rounded rim is passed whole. Elsewhere the move is made as before there was a choice,
`EndNotDecided` warns at the moved face, and `Report::unread` lists the faces beside it.

The choice is not the `Stop flush` that an application may offer for a face pushed out past
its neighbour. There the pushed face goes where it is pushed under `Stop` too, and
its lip stays and is named.

## Main entry points

- `move_faces`, `replace_faces`, `delete_faces`, `remove_faces`, `defeature`, `separate`.
- `blend::identify` and `blend::remove`: existing fillets.
- `draft_faces`, `untrim`, `extend_sheet`, `dome::dome`.
- `move_face_cvs`, `move_face_net`, `face_net`, `rebuild_face`.
- `move_reach`: what a move goes past the end of, before it is made.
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
