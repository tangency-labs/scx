# scx-rig

Runs recorded kernel calls through scx. SolidCraft, a CAD application, traces each kernel operation
by name with its bodies and parameters. This crate maps each name to an scx call.

## What it handles

- Opening a traced body record, with the record's own numbering kept so that picks by index can be
  read.
- Traced profiles, picks and parameters, read from JSON.
- Extrusions, Booleans, blends and the other operations listed in `ops::MAPPED`.
- Judging a result: what fails, and what passes with a warning.

## Main entry points

- `ops::run` and `ops::run_all`: one traced operation, or all its outputs.
- `ops::MAPPED`: the operation names it knows.
- `record::open`, `profile::placed`, `check::verdict`.
- `calls::cases`, `calls::load`, `calls::replay`: whole recorded cases.
- `Land`: how a call ended.

Replay a folder of recorded calls, with times:

```sh
cargo run --release -p scx-rig --example sc_calls -- <root> [--only text] [--reps n] [--time-only]
```

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-p21](../scx-p21/README.md), [scx-curve](../scx-curve/README.md),
  [scx-surface](../scx-surface/README.md), [scx-planar](../scx-planar/README.md),
  [scx-brep](../scx-brep/README.md), [scx-record](../scx-record/README.md),
  [scx-mass](../scx-mass/README.md), [scx-tess](../scx-tess/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-boolean](../scx-boolean/README.md),
  [scx-make](../scx-make/README.md), [scx-repair](../scx-repair/README.md),
  [scx-local](../scx-local/README.md), [scx-taper](../scx-taper/README.md),
  [scx-blend](../scx-blend/README.md), [scx-offset](../scx-offset/README.md),
  [scx-step](../scx-step/README.md), [scx-import-sc](../scx-import-sc/README.md) and
  [scx-paths](../scx-paths/README.md).
- No other crate here depends on it; applications use it directly.
