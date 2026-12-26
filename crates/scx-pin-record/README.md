# scx-pin-record

Runs solidcore at the fixed commit the project compares with ("the pin"), and records its answers
for [scx-difftest](../scx-difftest/README.md). The differential tests then run without solidcore.

## What it handles

- The recorded answers for each suite of the differential tests. It compiles the tests' own case
  lists, so both sides run the same inputs.
- One-off conversions of solidcore's test bodies into records that scx can open.

## Setup, once for each worktree

The crate links solidcore, so it is a workspace of its own. It finds the checkout through a link,
`.scx-pin`, at the repository root, which git ignores:

```sh
cargo xtask link-pin            # finds the checkout beside the repository or above it
cargo xtask link-pin DIR        # or name it; it is also read from $SCX_PIN_DIR
```

The commit is the one that `crates/scx-difftest/build.rs` names. The checkout must be clean and at
that commit, or have the same `solidcore/` tree. If the link is missing, cargo reports a missing
manifest under `.scx-pin`.

## Running it

```sh
cargo run --manifest-path crates/scx-pin-record/Cargo.toml --example record -- [--all] [name ...]
```

This records the suites named, or every suite. Only cases that a record lacks, or whose inputs have
changed, are run; `--all` writes the records again in full.

The other examples are tools for particular jobs: `heal_count` and `open_count` survey solidcore's
recorded bodies, and `smb_to_record` and `feature_executive_record` convert test bodies.

## How it fits

It has no library interface, and nothing depends on it. [scx-bench](../scx-bench/README.md) and
[scx-lab-pin](../scx-lab-pin/README.md) link solidcore in the same way.
