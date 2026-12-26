# scx-lab

The case lab: test parts written as short scripts with parameters, built at any values you like and
judged.

## What it handles

- Cases in the Rhai scripting language: parameters, a recipe of shapes, what to expect of the
  result, and grids of values to sweep.
- Building a case under both proof modes, Prove and Sample. The mode is part of each report.
- Checking, measuring and counting the result, reported as stable JSON.
- Committed test points for each case, with solidcore's recorded answer and what scx is expected to
  do.
- Recording a body that a person approved, and comparing later builds with it.

## Running it

The crate is a workspace of its own. From the repository root:

```sh
cargo run --release --manifest-path crates/scx-lab/Cargo.toml -- params CASE.rhai
cargo run --release --manifest-path crates/scx-lab/Cargo.toml -- run CASE.rhai r=5 --mode prove
cargo run --release --manifest-path crates/scx-lab/Cargo.toml -- sweep CASE.rhai
cargo run --release --manifest-path crates/scx-lab/Cargo.toml -- points check CASE.rhai CASE.points
```

- `params` lists a case's parameters and sweeps.
- `run` builds one point, `sweep` a grid, and `gate` the points a case proposes to record.
- `record`, `compare` and `compare-all` deal with approved bodies.
- `points check` judges the committed test points; `points adopt` records an improvement.

The cases are in `cases/`: `NAME.rhai` is the script and `NAME.points` its test points. The full
list of commands is at the top of `src/main.rs`.

## What belongs here

Most tests don't. A normal Rust test is the default for every fix; a shape becomes a case only if someone
could draw it, its sizes change the answer in ways worth watching, and no existing case can take it as an
option. The rules, with examples, are in [docs/02-testing.md, section 4.1](../../docs/02-testing.md).

## Main entry points

- `load`: a script to a `Case`.
- `run`, `sweep`, `points`, `pin`, `json`: the modules behind the commands.
- `Case`, `Point`, `Mode`, `PointReport`.

The library keeps no clock and starts no threads, so it also builds for the browser.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-brep](../scx-brep/README.md),
  [scx-record](../scx-record/README.md), [scx-mass](../scx-mass/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-boolean](../scx-boolean/README.md), [scx-make](../scx-make/README.md),
  [scx-local](../scx-local/README.md), [scx-taper](../scx-taper/README.md),
  [scx-blend](../scx-blend/README.md), [scx-offset](../scx-offset/README.md) and
  [scx-paths](../scx-paths/README.md).
- Used by [scx-lab-pin](../scx-lab-pin/README.md) and [scx-lab-view](../scx-lab-view/README.md).
