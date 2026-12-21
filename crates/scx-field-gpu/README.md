# SCX field preview on WebGPU

`scx_field_gpu::compile(&graph)` emits a WGSL compute shader for a validated graph. The Rust library depends only on scx-field. Select GPU f32 preview before submitting the job. The host owns device initialization and dispatch. Failures go back to the application without an automatic retry.

## Host contract

Bind storage buffers at group 0 with the following layout.

| Binding | Access | Element | Bytes | Meaning |
| --- | --- | --- | ---: | --- |
| 0 | read | vec4<f32> | 16 | x, y, z in mm, then padding |
| 1 | read/write | f32 | 4 | Signed field sample in input order |

Bind exactly N records in each buffer. Skip empty jobs. Dispatch `main` with `ceil(N/64)` workgroups in X and one in Y and Z. Split jobs at device limits. The shader guards partial final groups.

Supported operations include spheres, boxes, rigid transforms, CSG union,
intersection and difference, local X/Y/Z, constants, arithmetic, negation,
absolute value, square root, sine and cosine. Trig arguments are radians.
The shader rejects negative square roots, zero or subnormal divisors,
potential scalar overflow and trig arguments outside ±π. It records failure
per invocation even if a later Boolean would hide the invalid operand.
Binding 1 stores f32 bits as u32 so a rejected sample can be written as
0x7fc00000 without computing with NaNs. Reject non-finite outputs. Domain checks apply to rounded f32 inputs only.
Queries use the rounded transpose pullback Rᵀ(p − t). The entire graph is checked, including unused nodes. External geometry and nonzero parameters that do not round to a normal f32 return Unsupported. Graphs larger than 256 nodes or with a subtree exceeding 2,048 expanded visits return Limit.

Use finite inputs close to the local origin, within f32 arithmetic range. Large translations can erase small features. For example, 100000001 mm rounds to 100000000 mm. Scaling before computing a length protects against overflow and underflow from squaring alone. The coordinate differences, transformed positions and results must still be representable. A CSG sample need not be a Euclidean distance. Report unavailable devices, rejected shaders and unsupported geometry as failures. Keep ambiguous signs undecided. Never base geometry certification on shader samples.

## Work and cancellation

Rust hosts can use `scx_field_gpu::compile_with_work(&graph)` to obtain
`(wgsl, work)`. Call `work.admit(point_count, &mut budget, &stop)` once
before allocating job buffers. Each reachable node costs one unit per
point per coordinate frame. A shared subexpression in one frame counts
once, even when WGSL inlines it multiple times. Padding lanes cost zero.
This logical count matches the CPU tape. It does not predict runtime or
provide a numerical error bound.

Admission checks cancellation first. If there is insufficient work left,
charge through the first point that exceeds the limit and fail before any
dispatch. A job that passes admission retains the full charge on later
failure or cancellation. Poll the stop flag around bounded dispatches and
discard the whole result if cancelled. Direct dispatch needs no atomics.

### Optional indirect dispatch

Select `QueuedPreview(device, shader)` from `examples/indirect.py` to use
the same `sample` interface with a one-entry device queue. The host fills
one contiguous range at a time, checks cancellation before uploading and
submitting it, then waits for readback before submitting the next range.
The default upper bound is 65,536 points. A host can lower `capacity`
based on measured latency. This bounds outstanding work to one chunk,
with no wall-clock guarantee. The reservation and evaluation passes share
one submission. No workgroup waits on a sibling.

1. Dispatch `reserve` with one invocation. Binding 2 is a fresh zeroed
   256-byte storage buffer. The first four u32 words hold input count,
   available units, cutoff and spent units. The atomic stop word at byte
   offset 128 is separate from the counters. Binding 3 is a 12-byte
   storage and indirect buffer for the next dispatch's X, Y and Z counts.
2. The reservation computes `min(count, available / work_per_point)`.
   Dividing first ensures the product of cutoff and cost fits u32.
   The compiler and chunk caps bound a full reservation to 2²⁷ units.
   This is a local check against the host's existing u64 reservation.
   Only the host debits the caller's budget.
3. End the pass and use the indirect buffer for `queued`, binding points,
   samples and reservation at 0, 1 and 2. Workgroup k owns indices
   [64k, 64k + 64) clipped to the cutoff, regardless of scheduling.
   Zero groups means no work. Each group reads the stop word once.
   Value 1 requests cancellation and 2 signals a shader domain failure.
   Host writes via `request_stop` are ordered on the queue and cannot
   interrupt an already submitted dispatch.
4. Read the stop word, check the reservation against the host calculation
   and read only the completed prefix. Low-level `batch(n, available=...)`
   allows deliberate short reservations for diagnostics. Public `sample`
   still requires a complete result and discards any stopped job.

These two paths both use portable WebGPU. Device checks on Mesa llvmpipe
cover direct and indirect execution only. Native wgpu-hal mapped control,
variable-cost queue scans and physical GPU latency remain untested.

## Optional host

`examples/host.py` uses wgpu-py without pulling graphics dependencies into Rust.
Construct `Preview(device, shader)` once with unmodified output from the
trusted SCX compiler. The first WGSL comment carries the logical work per
point. The host cannot verify the cost of arbitrary shader source.
Pass the same mutable `Budget(limit)` to successive
`preview.sample(packed, budget=budget, cancelled=callback)` calls. Packed
input is an `array("f")` of xyzw records. The host preserves order and
skips empty jobs. Omitting the budget disables accounting. The low-level
`batch` API is for timing individual device operations without admission.

`Exhausted`, `CancelledError`, `Unsupported` and device errors propagate to
the caller. Finite f32 results can still suffer severe cancellation.

## Reproduction

From the workspace root, test code generation without a device with
`cargo test -p scx-field-gpu` and check layering with `cargo xtask layers`.
For device tests install `wgpu==0.33.0` in a Python 3.12 virtual environment.
Use the same environment for all commands.

```sh
set -o pipefail
python3 -B crates/scx-field-gpu/examples/test_host.py
cargo run -q -p scx-field-gpu --example preview |
  python3 -B crates/scx-field-gpu/examples/check_queue.py
cargo run -q -p scx-field-gpu --example preview -- --scalar |
  python3 -B crates/scx-field-gpu/examples/check.py --scalar --queued
cargo run -q -p scx-field-gpu --example preview |
  python3 -B crates/scx-field-gpu/examples/check.py
cargo run -q -p scx-field-gpu --example preview -- --bench |
  python3 -B crates/scx-field-gpu/examples/check.py --bench
cargo run -q -p scx-field-gpu --example preview -- --scalar |
  python3 -B crates/scx-field-gpu/examples/check.py --scalar
cargo run -q -p scx-field-gpu --example preview -- --range |
  python3 -B crates/scx-field-gpu/examples/check.py --range
cargo run --release -p scx-field-eval --example bench
```

Append `--hardware` to a `check.py` command to reject a software or unknown
adapter. A skipped hardware comparison does not establish a GPU crossover.

The first fixture covers every node type in the supported subset, including a
rotated box, boundary points and nearby samples that round onto the boundary.
The 1,025-point case also verifies forced splitting. The second fixture uses
the CPU benchmark's box minus sphere and identical grid. Both compare f32
samples against independent binary64 world-space formulas including input
packing error. The ambiguity bands of 2e-6 and 1e-5 mm respectively are
empirical regression thresholds for these fixtures only. The range check uses
a sphere of radius 1e-30 and samples at 0, 2e-30 and 1e25 mm.

Times are host wall-clock medians of eleven warm runs. Total measures a
single upload, dispatch, synchronization and readback with prepacked inputs
and reusable device buffers. It excludes adapter setup, shader compilation,
packing and validation. Isolated phases include separate synchronization,
so adding them does not predict total time. Readback includes staging.
Compare total microseconds multiplied by 1,000 and divided by point count
against Rust ns/point. The Rust batch path also allocates its output.

## Software run

Only Mesa 25.0.7 llvmpipe (LLVM 19.1.7, OpenGL, CPU) was exposed on this
Xeon Platinum 8573C VM. The rotated fixture's 32,769 points had maximum
error 7.216e-7 mm, six ambiguous signs and no sign errors outside the band.
The extreme norm check passed.

Box minus sphere, wgpu-py 0.33.0, times in microseconds per job.

| Points | Upload | Dispatch | Read | Total | Max error mm | Ambiguous |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1625.3 | 351.8 | 345.1 | 470.3 | 8.499e-7 | 0 |
| 256 | 152.2 | 273.1 | 296.8 | 578.8 | 2.131e-6 | 0 |
| 65,536 | 4178.4 | 1018.5 | 466.3 | 6164.7 | 2.288e-6 | 3,220 |

At 256 points the software path took 2,261 ns/point compared with 400.6
scalar and 44.6 vectorized batch ns/point in the
[CPU run](../scx-field-eval/README.md). At 65,536 those figures were 94.1,
382.1 and 139.4 respectively. These were separate runs during competing
builds on a shared VM. This reversal warrants a controlled rerun. No
physical GPU timing, bus transfer cost or hardware crossover was measured.

## Saved wing comparison

`preview --graph` reads SCXF on stdin and emits WGSL on stdout. Test the
wing example with the Python environment above and an unused output path.

```sh
cargo build --release --locked -p scx-field-eval --example query -p scx-field-gpu --example preview
cargo run --release --locked -p scx-field-eval --example wing -- wing.scxf
bin="${CARGO_TARGET_DIR:-target}/release/examples"
python3 -B crates/scx-field-gpu/examples/wing.py wing.scxf "$bin/preview" "$bin/query" --queued
```

On the llvmpipe CPU adapter above, the 315-byte SCXF v2 wing produced the
following warm timings in microseconds. CPU single-point and batched f64
queries agreed on all 262,145 positions. The set includes three screening
probes, nine near-surface probes and deterministic random points across and
beyond the wing. No sign disagreement occurred outside a 0.0002 field-unit
ambiguity band. This threshold is specific to this fixture. The wing field
is not a distance function and the measured errors do not bound surface error.

| Points | Upload | Dispatch | Read | Total | Max field error | Ambiguous |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 124.4 | 252.6 | 136.1 | 389.6 | 9.162e-6 | 9 |
| 65,536 | 336.9 | 646.3 | 171.4 | 1,317.8 | 2.538e-5 | 13 |
| 262,145 | 1,085.1 | 2,134.4 | 794.6 | 3,978.4 | 2.797e-5 | 16 |

`Preview.sample(packed, cancelled=callback)` polls before and after chunks
of at most 65,536 points. A true result raises `CancelledError` without
returning partial samples. A submitted dispatch runs to completion. The wing
test cancels after the first chunk and checks the ordered retry against one
large dispatch. Timings above exclude the separate cancellation test.

The scalar checks also reject subnormal packed inputs, multiplication and
division underflow from nonzero operands, and overflow hidden by a union.
Inputs already rounded to zero before packing cannot be recovered.

### Same-machine hardware crossover

Build the two release examples and run the comparison on a machine with a
graphics driver accessible to wgpu. A CUDA-only container may lack Vulkan
or OpenGL access even when the GPU is visible to nvidia-smi.

```sh
cargo build --release --locked -p scx-field-eval --example bench -p scx-field-gpu --example preview
python3 -B crates/scx-field-gpu/examples/crossover.py target/release/examples results.json
```

The default selects a reported discrete GPU first, then an integrated GPU.
It fails before measuring if neither is exposed. Confirm the adapter and
driver in the report. Use `--diagnostic` to exercise the suite on software
without publishing a crossover. The output path must be new.

The harness measures the same box-minus-sphere fixture on one machine at
nine sizes from 1 through 65,536 points. It verifies the queue cutoff,
cancellation, order and field error before reporting. CPU job times are
medians of five runs using the Rust benchmark's per-point averages. GPU
times use 11 warm repetitions per measurement. Total time includes upload,
dispatch and synchronous readback with preallocated buffers. Each phase is
timed separately with synchronization, so summing the phases overstates
cost. Input preparation, compilation and correctness checks are outside
the timed loop. CPU times include output allocation. A first faster sample
size indicates one observed win, with no interpolation or claim that all
larger sizes win. A null means no measured win.
