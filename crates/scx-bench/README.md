# scx-bench

Benchmarks of scx beside solidcore at the fixed commit the project compares with ("the pin"), and
larger example programs that need both.

## What it measures

- `num` and `algo`: the functions of [scx-num](../scx-num/README.md) and
  [scx-algo](../scx-algo/README.md), timed with criterion.
- `slice`: whole operations on test parts.
- `num_ic`, `algo_ic`, `slice_ic`: the same cases as instruction counts, which do not move with the
  machine's load. These need valgrind and `gungraun-runner`.

Both kernels read the same seeded inputs, and every part of every result is used, so that the
compiler cannot drop the work.

## Running it

The crate links solidcore, so it is a workspace of its own. Link a checkout of the pin once for each
worktree (see [scx-pin-record](../scx-pin-record/README.md)):

```sh
cargo xtask link-pin
cargo xtask bench          # build every benchmark, run none
cargo bench --manifest-path crates/scx-bench/Cargo.toml --bench num
```

Examples, each run with
`cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example NAME`:

- `render_svg`: builds, checks and draws the parts pictured in the [main README](../../README.md).
- `acid`: the [CAD acid tests](https://github.com/theironchef/cad-acid-tests), scored stage by
  stage.
- `bbench`: the brep-bench cases, read from a checkout named by `SCX_BBENCH_DIR`.
- `corpus`: runs the STEP corpus.
- `rebuild_reuse`, `step7_work`, `pole_beside_rim`: the cost of particular operations.

## Main entry points

- `Case` and `Side`: one benchmark case and its two sides.
- `num::cases`, `algo::cases`: the lists.
- `seeded`, `edges`, `Consume`, `Checksum`: shared inputs, and results that cannot go unread.

## How it fits

It may depend on any library, and nothing depends on it.

## More

- [Benchmarks](../../docs/02-testing.md#81-benchmarks-scx-bench).
