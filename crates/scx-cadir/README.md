# scx-cadir

Reads the neutral CAD model of [scx-cadir-model](../scx-cadir-model/README.md) into bodies, and
writes bodies back to it.

## What it handles

- Solids and sheets, one region at a time. A fault refuses only the body, region or face it is in.
- Shared topology, certified gaps, pcurves and orientation, finished by the same step that the STEP
  import uses.
- Rounds, offsets and other surfaces given by their definition: read by the NURBS net beside it, with
  a note for each face of what was left out and why. A ball patch is read as its sphere.
- Writing a body with a note of any geometry that is an approximation, and where it came from.

## Main entry points

- `read`: a `Model` to `Read`, which holds a result for each body.
- `Gaps`: what to do about gaps between the faces.
- `LeftOut`: a face or edge read from its net alone, by values: its id, what was left out, and why.
- `write`: a body to `Written`.
- `KeyMap`: which entity came from which key.
- `Cause`, `ModelError`, `WriteError`: the typed refusals.

The model's own types are re-exported here, so a caller needs only this crate. Nothing is snapped or
retried on the way in.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-cadir-model](../scx-cadir-model/README.md),
  [scx-nurbs](../scx-nurbs/README.md), [scx-p21](../scx-p21/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-brep](../scx-brep/README.md), [scx-mass](../scx-mass/README.md),
  [scx-check](../scx-check/README.md), [scx-stitch](../scx-stitch/README.md) and
  [scx-step](../scx-step/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-cadir.md). This page is generated and may lag behind the source.
