# scx-plastic

Features of moulded parts: embossed profiles and raised lips.

## What it handles

- Profiles raised from a face or sunk into it. On a cylinder they wrap round it; elsewhere they are
  projected along the sketch normal.
- Several profiles in one feature, cut off where the face ends.
- A lip raised along a band of a planar rim.

## Main entry points

- `emboss::emboss` with `emboss::Emboss`. A positive depth raises, a negative one sinks.
- `emboss::emboss_anchor`: where a profile is placed on the face.
- `raise_band` with `Lip`, and `rim_band` for the band's profile alone.
- `Featured`: the proved body, what changed, and a report.
- `FeatureError`.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-planar](../scx-planar/README.md),
  [scx-brep](../scx-brep/README.md), [scx-bodyq](../scx-bodyq/README.md),
  [scx-check](../scx-check/README.md), [scx-boolean](../scx-boolean/README.md),
  [scx-make](../scx-make/README.md), [scx-deform](../scx-deform/README.md) and
  [scx-offset](../scx-offset/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-plastic.md). This page is generated and may lag behind the
  source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates).
