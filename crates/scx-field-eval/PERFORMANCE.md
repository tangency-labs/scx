# CPU expression batches on the delta wing sweep

On a shared Intel Xeon Platinum 8573C cloud VM with Rust 1.100.0, the
27-design sweep and SCXF export took **61.5 ms median**, down from
235.6 ms (3.83×). The two executables printed identical results and wrote
byte-identical 315-byte graphs on every run. The selected design had
65 mm setback, 20 mm tip chord and zero twist. Its sampled volume was
52,800 mm³ and analytic volume was 52,906.67 mm³.

| Release build | Min (ms) | Median (ms) | Max (ms) |
| --- | ---: | ---: | ---: |
| Before, scalar evaluation with derivative work | 202.0 | 235.6 | 413.6 |
| After, eight-point expression packets | 52.5 | 61.5 | 154.3 |

The packet path dispatches each instruction once per eight points.
Identical angle bits across a packet permit one trigonometric evaluation.
Scalar tails and individual samples also skip derivative work. Every
intermediate must be finite. Failed packets replay in order for error
reporting. Graphs with external references keep the ordered scalar path.

## Reproduction

Use baseline `df33afe84` and the expression packet revision with the same
wing example. Build each with the default release profile from the repo root.

```sh
cargo build --release -p scx-field-eval --example wing
cargo test -p scx-field-eval --lib --example wing
```

Keep both binaries. For each run, launch the corresponding
`target/release/examples/wing` with a fresh output file path. Time from
immediately before process creation to completion using Python
`time.perf_counter_ns()` and `subprocess.check_output`. Include allocation,
graph compilation, parameter updates, screening, ranking and file I/O.
Compare stdout and the file contents after stopping the timer. Warm up
each once, then measure 21 pairs, alternating which runs first.
Concurrent workloads caused substantial variation. These wall times
describe this fixture and machine, with no general speed guarantee.

## Per-operation timings

Run `cargo run --release --locked -p scx-field-eval --example latency -- target/param-wing.scxf`
after generating the [reference wing](PROTOCOL.md). Median and p95 over
101 warm samples in milliseconds, on the same shared VM model. Single
queries and the eight-point batch use the mean of 100 calls per timed
sample. Larger batches use one call per sample. The example checks all
batch outputs bitwise against scalar calls before timing them.

| Operation | Median ms | p95 ms |
|---|---:|---:|
| Decode | 0.000381 | 0.000593 |
| Compile | 0.002374 | 0.003818 |
| Value | 0.000407 | 0.000596 |
| Spatial gradient | 0.000455 | 0.000635 |
| Box enclosure | 0.000686 | 0.000899 |
| 256 points | 0.0240 | 0.0267 |
| 4,096 points | 0.3968 | 0.4683 |
| 65,536 points | 6.5432 | 7.5889 |

The separate Python sweep took 0.1546 ms median and 0.3492 ms p95 per
256-point request across 1,001 parameter edits. Maximum absolute field
difference from the Python formula was 7.105e-14. Timings depend on
the graph and data distribution, including repeated trigonometric inputs.
