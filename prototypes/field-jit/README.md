# Optional field JIT prototype

This Unix-only experiment lowers one validated SCXF graph to a native
binary at runtime. A persistent worker evaluates successive batches.
The library and examples live outside SCX's Cargo workspace. No graphics
stack, external JIT library or unsafe Rust is required.

## Run

Use the repository toolchain, a trusted local Rust installation and a
temporary directory that allows execution. From the repository root:

```sh
cd prototypes/field-jit
cargo build --locked --offline --release -p scx-num -p scx-field -p field-jit
cargo test --locked --offline --release
target/release/field-jit
target/release/field-jit /path/to/wing.scxf
```

The explicit package list stages both kernel rlibs alongside the benchmark.
The example defaults to `target/release` for these rlibs. Set `SCX_JIT_LIBS`
to the trusted directory containing both if using a custom target directory.
The test harness stages the rlibs with an offline build in its own workspace.
For the wing graph see `crates/scx-field-eval/examples/wing.rs`.

## Execution contract

- `Native::compile(graph, libraries)` validates the graph and lowers each
  reachable node once per coordinate frame to a straight-line expression.
  Each placement uses the same transpose pullback as the evaluator. A
  reachable external reference returns `Unsupported`. Code generation limits
  path depth to 256 edges and expanded instructions to 1,024.
- The graph contributes only integer slot indices and floating-point values
  encoded as u64 bit patterns. Fixed Rust templates name all operations.
  The compiler receives arguments directly, with no shell. The worker
  links the supplied SCX primitives and trigonometry and checks each
  arithmetic result for finiteness. A Boolean cannot hide division by zero.
- `Native::batch(points, budget, stop)` takes SCX points and returns ordered
  binary64 values. It reserves the full logical cost with `SampleWork`.
  A failure discards the entire output. The first bad point is reported in
  input order. A failed transport retires the worker. There is no retry.
- Each job accepts up to 1,048,576 points. At most one chunk is outstanding.
  Stop is checked between chunks of at most 4,096 points and 65,536 logical
  instructions. The native process receives little-endian u32 point counts
  and triples of f64 coordinates. It returns a status byte and, only on
  success, a complete chunk of f64 results.
- This is an explicitly chosen, local compiler backend. Compilation and
  blocking pipe I/O require a healthy trusted host. They have no timeout.
  A subprocess separates address spaces but grants no security sandbox.
  Keep compiler, library paths and temporary directory under host control.
  Do not expose compiler invocation directly as a multi-tenant service.
- Changing an expression or constant requires compilation again. This
  backend implements scalar-valued point batches only. Bounds, derivatives,
  provider queries and certified geometry belong to other APIs.

## Measurement

The default workload is the evaluator benchmark's box minus sphere. Passing
a file replaces that graph on the same grid. The benchmark first compares
all samples bitwise with the packed evaluator and checks logical cost. It
then alternates timing order and prints nine-run medians, including native
pipe traffic and output allocation. Compilation and process launch are
reported separately. There is no automatic backend selection. Use measured
latency and expected reuse to decide if compilation is worthwhile.

### Exploratory run

Rust 1.100.0 on a shared Intel Xeon Platinum 8573C, with other builds
and tests active. The wing was the 38-instruction SCXF v2 example.
Both workloads matched the packed evaluator bitwise on both sample sets.
The pinned rows used `taskset -c 4` on the benchmark and inherited that
affinity for the compiler and worker. The default rows used normal scheduling.

| Fixture | Scheduling | Compile + spawn (ms) | 256 packed / native (µs) | 65,536 packed / native (ms) |
|---|---|---:|---:|---:|
| Wing | Default | 6487 | 36.8 / 8851 | 144.90 / 286.77 |
| Box difference | Default | 7606 | 12.7 / 7690 | 57.46 / 173.06 |
| Wing | Pinned | 3248 | 24.3 / 13.3 | 41.99 / 11.33 |
| Box difference | Pinned | 2145 | 7.9 / 21.2 | 7.54 / 20.65 |

The very large variation under load precludes a reliable speedup claim.
Small jobs are particularly sensitive to pipe wakeups and scheduling.
These end-to-end numbers should not be compared directly with in-process
JIT timings. Repeat on an idle host before making deployment decisions.
