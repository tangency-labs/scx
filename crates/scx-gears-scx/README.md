# scx-gears-scx

Connects [scx-gears](../scx-gears/README.md) to scx's own bodies and operations.

## What it handles

- The extrusions, Booleans, face offsets, face queries and contract checks that a gear feature asks
  for.

## Main entry points

- `Scx`: implements `scx_gears::Kernel`. Name it as the feature's kernel, as in
  `scx_gears::gear::<Scx>`.
- `Edit`: a gear feature's edit of a body.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-brep](../scx-brep/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-boolean](../scx-boolean/README.md), [scx-make](../scx-make/README.md),
  [scx-offset](../scx-offset/README.md) and [scx-gears](../scx-gears/README.md).
- No other crate here depends on it; applications use it directly.
