# scx-gears

Gear bodies and splines, built from the outlines in [scx-teeth](../scx-teeth/README.md).

## What it handles

- External and internal toothed wheels.
- Splined shafts and hubs, made as new bodies.
- Splines cut into the round face of a part, on a shaft or in a bore.
- Splines recorded by solidcore, read back.

## Main entry points

- `gear` with `Gear` and `Teeth`; `toothed` for any outline.
- `spline_body` and `shaft_spline`, with `Place` and `Seat`. `Fit` says whether a size was adjusted.
- `Kernel`: the few kernel operations a gear needs. Every feature is generic over it.
- `FeatureError`, `Params`.

The crate does not link the kernel's bodies. [scx-gears-scx](../scx-gears-scx/README.md) supplies
them.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-planar](../scx-planar/README.md),
  [scx-teeth](../scx-teeth/README.md), [scx-record](../scx-record/README.md) and
  [scx-bodyq](../scx-bodyq/README.md).
- Used by [scx-gears-scx](../scx-gears-scx/README.md).

## More

- [Public items](../../docs/api/scx-gears.md). This page is generated and may lag behind the source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates).
