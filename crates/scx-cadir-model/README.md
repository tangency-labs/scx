# scx-cadir-model

A neutral CAD model as plain data: bodies, faces, edges and vertices named by strings, over curves
and surfaces held by kind. An application fills it in without linking the kernel.

## What it handles

- The topology of STEP's B-rep: bodies, regions, shells, faces, loops, coedges, edges and vertices,
  which refer to each other by id.
- Lines, conics, NURBS and the analytic surfaces, with placements. Any other kind is kept by name.
- The model as JSON text and back, to the same bits.

## Main entry points

- `Model`, `Body`, `Region`, `Shell`, `Face`, `Loop`, `Coedge`, `Edge`, `Vertex`.
- `Curve`, `CurveCarrier`, `Surface`, `SurfaceCarrier`, `Pcurve`, `Placement`.
- `json::write` and `json::read`.
- `key`: the keys that name entities.

Nothing is checked when a model is made. [scx-cadir](../scx-cadir/README.md) checks each part when
it reads the model into bodies.

## How it fits

Builds on nothing: the standard library is its only dependency.

Used by [scx-cadir](../scx-cadir/README.md).

## More

- [Public items](../../docs/api/scx-cadir-model.md). This page is generated and may lag behind the
  source.
