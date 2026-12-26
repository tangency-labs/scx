# xtask

Repository checks and chores, run as `cargo xtask <command>`. CI runs the same commands.

## Everyday commands

| Command | What it does |
|---|---|
| `cargo xtask lint` | Conflict markers, formatting, clippy with warnings denied, crate layers, file headers and the source lints |
| `cargo xtask tests [crate ...]` | The tests and doctests of the crates named, or of every library; `--except crate ...` takes the rest |
| `cargo xtask fast [crate ...]` | `lint`, then `tests` |
| `cargo xtask diff` | The differential tests; `--changed-since REV` leaves out slow ones that your change cannot reach |
| `cargo xtask bench` | Builds the benchmarks and runs none |
| `cargo xtask api` | Writes the API reference in `docs/api/` and the index in `docs/11-api.md`; `--check` tells whether they are current |

Tests run under `cargo nextest` where it is installed, and otherwise under `cargo test` with a
warning.

## Single checks

- `layers`: each crate depends only on crates above it in `layers.txt`, and on the outside crates
  listed there.
- `headers`: every `.rs` file says where it came from, or that it was written for this project.
- `conflicts`, `located`, `lint-static`: parts of `lint` on their own. `lint-static` needs no build.
- `test-list`: rewrites `tests/all.rs` of a large crate from the files in its `tests/` directory.

## solidcore and test data

"The pin" is solidcore at the fixed commit that the project compares itself with.

- `link-pin [DIR]`: links a solidcore checkout into the worktree, for the crates that build against
  it.
- `pin`: the checkout is clean and at the right commit.
- `sync-pin-cases`, `sync-sc-calls`: refresh the copied test inputs.
- `bodydiff`, `cov`, `movecheck`: compare code that was moved from solidcore with its source, and
  measure how much of it the differential tests cover.
- `corpus fetch` and `corpus verify`: the STEP test files, kept in the directory that
  `SCX_CORPUS_CACHE` names and checked by hash. They are never committed.

## Reports and CI helpers

- `parity-table`: every recorded solidcore case, grouped by how scx's result compares.
- `sampled-ledger`, `pin-ledger`, `solidcore-bugs`: keep the lists in `docs/` in step with the code.
- `warm-target`: lets CI reuse a build directory.

## How it fits

It depends on no crate of the workspace, only on `syn`, `proc-macro2` and `quote`. The full
description of each command is at the top of [src/main.rs](src/main.rs).

## More

- [Testing guide](../docs/02-testing.md).
