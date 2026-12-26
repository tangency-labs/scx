# scx-lab-pin

Builds the cases of [scx-lab](../scx-lab/README.md) on solidcore as well as on scx, and reports the
two side by side.

## What it handles

- One point, a sweep or a case's gate points, on both kernels.
- For each side: whether the part was made, its validity check, volume, area, counts and face kinds.
- A comparison of the two bodies, edge by edge, within their resolutions.
- Adding test points to a case, and refreshing solidcore's recorded answers.
- Scans that look for the parameter values where the outcome changes (`scx-lab-edges`).

## Running it

The crate links solidcore, so it is a workspace of its own. Run `cargo xtask link-pin` first (see
[scx-pin-record](../scx-pin-record/README.md)).

```sh
cargo run --release --manifest-path crates/scx-lab-pin/Cargo.toml --bin scx-lab-pin -- run CASE.rhai
cargo run --release --manifest-path crates/scx-lab-pin/Cargo.toml --bin scx-lab-pin -- sweep CASE.rhai
cargo run --release --manifest-path crates/scx-lab-pin/Cargo.toml --bin scx-lab-edges -- run CASE.rhai --out DIR --scan NAME=LO:HI:N
```

Each point is one line of JSON. The crate documentation in `src/lib.rs` lists the fields.

## Main entry points

- `compare_case` and `compare_point`: return `SideBySide`.
- `Standing`: one word for where the two kernels stand.
- `side`: the case's operations as solidcore calls.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-brep](../scx-brep/README.md),
  [scx-record](../scx-record/README.md), [scx-check](../scx-check/README.md),
  [scx-import-sc](../scx-import-sc/README.md), [scx-paths](../scx-paths/README.md) and
  [scx-lab](../scx-lab/README.md).
- Used by [scx-lab-view](../scx-lab-view/README.md).
