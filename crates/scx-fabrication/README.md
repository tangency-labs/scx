# scx-fabrication

Cuts that let separately made parts fit together: dogbone reliefs and finger joints.

## What it handles

- Relief cut into the inside corners of a pocket, so that a square tab seats in a slot milled with a
  round bit.
- Interlocking fingers where two plates cross, with clearance and an offset at the ends.
- Parameters stored as canonical bytes and read back.

## Main entry points

- `dogbone` with `Dogbone`, `Pick` and `Style` (`Style::Normal`, `Style::Minimal`, `Style::TBone`).
- `finger_joint` with `FingerJoint`: returns `Jointed`, the two plates.
- `Fabricated`: the proved body, what changed, and a report.
- `encode` and `decode`: the parameters as a record.
- `DogboneError`, `FingerError`.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-brep](../scx-brep/README.md),
  [scx-record](../scx-record/README.md), [scx-mass](../scx-mass/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-boolean](../scx-boolean/README.md) and [scx-make](../scx-make/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-fabrication.md). This page is generated and may lag behind the
  source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates).
