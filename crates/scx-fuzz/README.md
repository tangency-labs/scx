# scx-fuzz

Fuzz targets for the STEP readers.

Every file is hostile input. This crate gives the readers changed copies of the repository's own
test files and keeps each input that panics, ends the process, does not come back, takes too much
memory or breaks a rule below.

It is a workspace of its own (root `Cargo.toml`, `exclude`): no build or test of the kernel
compiles it. The harness is code of this repository (Apache-2.0) on the standard library, with no
crate from outside and no `unsafe`. It does not measure which code an input reaches. It keeps an
input to change further when the reader's answer (errors, warnings, skips, notes) holds something
no earlier answer held.

| Target | What it runs | What must hold beside "it comes back" |
|---|---|---|
| `parse` | `scx_p21::parse` | what it reads, written and read again, is the same exchange |
| `import` | `scx_step::import`: the read and the build of every body | |
| `pmi` | `scx_step::pmi::read` and the counts beside it | |
| `rewrite` | `import`, `write_bodies`, and the read of what that wrote | the text written is read as the exchange written, with a body in it and none skipped |

`import` and `rewrite` run with every `ReadOptions` switch on that helps a refused or open body.
The code is built optimised, with debug assertions and overflow checks.

| Limit | Value |
|---|---|
| one input | 64 KiB |
| memory of the process | 512 MiB (where `/proc/self/status` exists) |
| `parse`, `pmi` | 5 s |
| `import`, `rewrite` | after 10 s the stop flag is set, and the call must come back within 10 s more |
| stack | 2 MiB |

The seeds are the files of `crates/scx-step/tests/data/` that `src/seeds.rs` lists, and one block
with product data that scx writes at the start.

## Start

```sh
cargo run --release --manifest-path crates/scx-fuzz/Cargo.toml -- run --seconds 600
```

This runs the four targets side by side, one process each. Name targets to run only those, and
give `--seed N` for other changes. When the time is over no input starts any more, and the one
running then still has its own time from the table. The findings are in
`target/fuzz/TARGET/findings/` (`--out DIR` for another place): `NAME-N.step` is the input,
`NAME-N.txt` the reason. A run keeps a panic once for each place in the code, a broken rule once
for each kind of refusal, and a `timeout`, `memory` or `abort` up to ten times. It counts what it
found itself, and leaves the findings of earlier runs where they are.
`target/fuzz/TARGET/stopped/` holds up to ten inputs that came back only after their stop flag
was set: no findings, but slow for their size.

`.github/workflows/fuzz.yml` runs them every night, 15 minutes each, and when started by hand. A
run with findings fails and holds them as its artifact `fuzz-findings`, a cancelled one too. Anyone who can read the
repository can download it.

## Turn a finding into a test

1. Run it again, then make it smaller. Both start from the kept file:

   ```sh
   cargo run --release --manifest-path crates/scx-fuzz/Cargo.toml -- replay parse FILE
   cargo run --release --manifest-path crates/scx-fuzz/Cargo.toml -- reduce parse FILE small.step
   ```

   `reduce` leaves out records, then tokens, while the finding keeps its name. It tries each
   candidate in a scratch file beside the output. It replaces the output only after the final
   replay gives the original finding or signal. If the input replays cleanly or replay fails to
   start, it exits 2 and leaves the output alone. The scratch file is private to you (on Unix).
   There an existing regular file, including the regular target of a link, comes out private to
   you too, whatever its rights or access list gave others, and one that belongs to another user
   is refused. A new output gets the rights of
   any new file. An output that is a link is replaced by a file, and the file it led to is left
   alone. A run that is killed can leave its scratch file, `.reduce-` and two numbers.
2. Write the test in the reader's crate, not here: `crates/scx-p21/tests/` or
   `crates/scx-step/tests/`. Put a short text into the test itself. A file of its own goes to the
   crate's `tests/data/` with a row in its `NOTICE` that names the seed it was made from.
3. Say what the reader must answer (the error, the warning, the body), not only that it does not
   panic, and see the test fail before the fix.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-p21](../scx-p21/README.md),
  [scx-brep](../scx-brep/README.md), [scx-make](../scx-make/README.md) and
  [scx-step](../scx-step/README.md). Nothing depends on it.
- `src/target.rs` holds the targets, `src/seeds.rs` the starting files, `src/mutate.rs` the changes
  made to them, and `src/reduce.rs` the reduction of a finding.
