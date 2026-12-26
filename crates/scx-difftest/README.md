# scx-difftest

Differential tests: scx beside solidcore, on the same inputs. solidcore is not linked. The tests
read the answers it gave at one fixed commit ("the pin"), recorded in this directory by
[scx-pin-record](../scx-pin-record/README.md).

## What it checks

- Numbers, curves, surfaces and algorithms, function by function, within a stated tolerance.
- Whole operations by outcome: Booleans, blends, offsets, shells, local edits, sketches, STEP files,
  meshes and recorded application calls.
- Repeatability: a case that runs twice must give the same bits.

Where the two disagree, the test has to show from an independent reference which one is right. The
pin is a reference to compare with, not the definition of a correct answer.

## Running it

```sh
cargo xtask diff                                   # the whole suite
cargo xtask diff --changed-since main              # leave out slow tests your change cannot reach
cargo test -p scx-difftest --test diff t_fillets   # one group
```

- The tests are in `tests/diff`, one `t_*.rs` file for each subject, and share
  `tests/diff/harness.rs`.
- `*_pin.txt` files hold the recorded answers. `*_count.txt` files hold the outcome of every case; a
  case that comes out worse than its line fails the test.
- After an improvement, write the count file again and commit it with the change, for example
  `SCX_BLESS_FILLETS=1 cargo test -p scx-difftest --test diff t_fillets`.
- `tests/data` holds the input bodies. The ones copied from solidcore are in `tests/data/pin-cases`,
  with their `NOTICE`; `cargo xtask sync-pin-cases` refreshes them.

The commit is named in `build.rs`. `cargo xtask pin` checks a solidcore checkout against it.

## How it fits

It may depend on any library in the workspace, and nothing depends on it. It is built only when
asked for with `-p scx-difftest`.

## More

- [The pin comparison](../../docs/02-testing.md#3-the-pin-comparison-scx-difftest).
- [Bugs found in solidcore](../../docs/12-solidcore-bugs.md).
