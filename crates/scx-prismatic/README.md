# scx-prismatic

Holes, pockets, cuts and bosses: the everyday features made from a profile and a direction.

## What it handles

- Simple, counterbored and countersunk holes, blind or through.
- Pockets, and cuts extruded one way, both ways or through.
- Profiles extended to the next body in their way.
- Patterns of a cut or a boss: in a line, a grid, round an axis or along a path.
- A feature's parameters as canonical bytes, for use as a cache key.

## Main entry points

- `hole` with `Hole`, `Shape` and `Depth`.
- `pocket` with `Pocket`, and `extrude_cut` with `ExtrudeCut` and `Extent`.
- `extrude_to_next`, `prism_to_next`, `to_next`.
- `pattern` with `Pattern`, `Layout` and `Seed`.
- `Featured`: the proved body, what changed, and a report.
- `FeatureError`: which step failed and why.
- `Params` and `Canonical`: the parameters as a record.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-planar](../scx-planar/README.md),
  [scx-brep](../scx-brep/README.md), [scx-record](../scx-record/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-boolean](../scx-boolean/README.md) and [scx-make](../scx-make/README.md).
- No other crate here depends on it; applications use it directly.

## More

- [Public items](../../docs/api/scx-prismatic.md). This page is generated and may lag behind the
  source.
- [Feature crates](../../docs/07-conventions.md#10-feature-crates): the rules they share.
