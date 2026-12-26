# scx-field-gpu

Turns a field graph from [scx-field](../scx-field/README.md) into a WGSL compute shader, for fast
previews on a GPU. It writes the shader's text only. The host application owns the device, the
buffers and the dispatch.

## What it handles

- Self-contained graphs: spheres, boxes, Boolean operators, rigid placements and scalar arithmetic.
- Direct dispatch, and an optional indirect dispatch through a small queue.
- The same count of work per point as the CPU evaluator, for shared budgets.

## Main entry points

- `compile`: a `Graph` to WGSL.
- `compile_with_work`: the WGSL and its `SampleWork`.
- `WORKGROUP_SIZE`.

Samples are in single precision. Use them for display, never to decide geometry. For values with
bounds, use [scx-field-eval](../scx-field-eval/README.md).

## How it fits

- Builds on [scx-field](../scx-field/README.md).
- No other crate here depends on it; applications use it directly.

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
Queries use the rounded transpose pullback Rᵀ(p − t). The entire graph is checked, including unused nodes. External geometry and nonzero parameters that do not round to a normal f32 return Unsupported. Graphs larger than 2,048 nodes or requiring more than 2,048 reachable
(node, logical frame) pairs return Limit.

## How the shader is built

The compiler walks the reachable graph iteratively and emits one
straight-line WGSL function shared by both dispatch paths. Each rigid
placement has a logical child frame. Equal f32 transforms of the same
point share a computed local point. Equal instructions on identical
operands share a register, even across duplicate subtrees. Constants
can therefore be shared across all frames, while coordinate reads use
the actual local point. No reassociation or algebraic simplification is
needed. Guarded operations still run on both sides of a Boolean and can
only set the invocation's sticky failure flag. Sharing a repeated check
preserves that flag.

Source growth is bounded by the number of logical instructions, including
the placements. A driver may still reject large shaders or choose its own
inlining strategy. Compile and create the pipeline once per graph and
reuse it for subsequent point batches.

Use finite inputs close to the local origin, within f32 arithmetic range. Large translations can erase small features. For example, 100000001 mm rounds to 100000000 mm. Scaling before computing a length protects against overflow and underflow from squaring alone. The coordinate differences, transformed positions and results must still be representable. A CSG sample need not be a Euclidean distance. Report unavailable devices, rejected shaders and unsupported geometry as failures. Keep ambiguous signs undecided. Never base geometry certification on shader samples.

## Work and cancellation

Rust hosts can use `scx_field_gpu::compile_with_work(&graph)` to obtain
`(wgsl, work)`. Call `work.admit(point_count, &mut budget, &stop)` once
before allocating job buffers. Each reachable node costs one unit per
point per coordinate frame. A shared subexpression in one frame counts
once. Distinct placements count separately even if their emitted code
is shared. Padding lanes cost zero.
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

## Checking it on a device

`cargo test -p scx-field-gpu` tests code generation and needs no device. For device tests, install
`wgpu==0.33.0` in a Python 3.12 virtual environment, then run from the repository root:

```sh
set -o pipefail
python3 -B crates/scx-field-gpu/examples/test_host.py
cargo run -q -p scx-field-gpu --example preview |
  python3 -B crates/scx-field-gpu/examples/check.py
cargo run -q -p scx-field-gpu --example preview -- --scalar |
  python3 -B crates/scx-field-gpu/examples/check.py --scalar --queued
cargo run -q -p scx-field-gpu --example preview -- --range |
  python3 -B crates/scx-field-gpu/examples/check.py --range
```

The checks compare the shader's samples with independent binary64 formulas. Append `--hardware` to
a `check.py` command to refuse a software adapter. `check_queue.py` checks the indirect path,
`sharing.py` the sharing of repeated terms, and `wing.py` a saved SCXF file. To compare the CPU and a
GPU on one machine:

```sh
cargo build --release --locked -p scx-field-eval --example bench -p scx-field-gpu --example preview
python3 -B crates/scx-field-gpu/examples/crossover.py target/release/examples results.json
```
