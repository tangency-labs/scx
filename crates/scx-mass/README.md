# scx-mass

Measures bodies: volume, area, centre and moments, by integrals over the faces.

## What it handles

- The volume, area, first moments and second moments of a body.
- One face's area and one edge's length.
- Certified bounds on a volume, and a certified sign for a shell, which tells whether it faces
  outward.
- Bodies placed many times: a copy's mass comes from its source's.
- Bodies with flat faces and straight edges, in closed form.

## Main entry points

- `volume`, `area`, `mass`, `face_area`, `edge_length`.
- `MassSpec` and `RelAccuracy`: what to measure and how closely.
- `Mass`, `Estimate`: the answers, each with its error.
- `enclose_volume`, `volume_sign`, `outward`: the certified side.
- `faceted_volume`, `Mass::moved`, `Mass::placed`.

`volume` and `mass` give an estimate with a stated error. Where a proved bound is needed, use
`enclose_volume`. Every measure is in millimetres and its powers.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-nurbs-surface](../scx-nurbs-surface/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-brep](../scx-brep/README.md) and
  [scx-record](../scx-record/README.md).
- Used by [scx-check](../scx-check/README.md), [scx-stitch](../scx-stitch/README.md),
  [scx-boolean](../scx-boolean/README.md), [scx-mesh](../scx-mesh/README.md),
  [scx-blend](../scx-blend/README.md), [scx-offset](../scx-offset/README.md),
  [scx-step](../scx-step/README.md), [scx-cadir](../scx-cadir/README.md),
  [scx-fabrication](../scx-fabrication/README.md), [scx-rig](../scx-rig/README.md),
  [scx-testkit](../scx-testkit/README.md) and [scx-lab](../scx-lab/README.md).

## More

- [Public items](../../docs/api/scx-mass.md). This page is generated and may lag behind the source.
