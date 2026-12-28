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

## Sampled flat-end cutter preview

[roughing.py](examples/roughing.py) is a device example. The CAM host
chooses a sample grid, a flat end and a vertical descent. It appends two
compute entry points to the trusted SCX shader. The first pass accumulates
depths by column. The second pass reduces a disk of columns per centre.
Both passes keep the columns on the device. Each submission uploads a
48-byte grid description including the starting index. Only the last
submission copies out the status word and one u32 per displayed centre.

Use `Roughing(device, shader, grid).run(radius)` with the nonnegative
integer disk radius in grid pitches. Keep the instance for subsequent
radius changes. The fixed grid includes a halo at least as wide as the
largest radius, even at a display edge. Call `run(radius, refresh=True)`
to resample the same field, or create a new instance to change the grid
or shader.

Each instance shares its device buffers across calls. An overlapping
request on that instance, including one from a cancellation callback,
raises `RuntimeError` before charging either budget. Use a separate
instance for concurrent requests.

The grid caps the field at 2²² samples. Each submission covers at most
65,536 samples in XYZ order, even if one layer is larger. The footprint
caps are 2²⁸ square visits per job, 2²⁴ visits and 65,536 centres per
submission. The optional `budget` reserves field work including the halo.
An optional `footprint_budget` reserves (2r + 1)² visits per centre on
every call, including loop iterations outside the disk. Reservations are
in that order and remain charged on later failure or cancellation.

With a `cancelled` callback, the host waits for the previous submission
before polling and issuing the next. It also polls before admission and
after mapping. At most one submission is outstanding. A submitted slab
runs to completion, with no wall-clock guarantee. Without the callback,
submissions queue without those intermediate waits. A domain failure in
any slab rejects the map. An interrupted field refresh invalidates cached
columns so the next call starts with cleared counters.

### Reading a depth pair

Sample k descends from the top by k times the Z step. For a field band b,
count the first index with f ≤ b as a possible hit and the first with
f < −b as an inside sample. Each column stores the maximum of N − k
for each predicate, where N is the layer count. Zero denotes no hit.
Integer atomic maxima make the order of updates irrelevant. The earliest
index anywhere in a disk is the minimum of the first indices of all
columns in that disk. This lets a radius edit reuse the stored columns.

The returned words are in row order, X increasing fastest. For each word,
`word & 65535` gives the possible index and `word >> 16` the inside index.
N means the predicate never matched. At any selected layer k, indices
through k count as reached. When only the first predicate has matched,
keep the result ambiguous. The indices summarize descent from above, so
a hit persists even if a lower layer is empty.

Both predicates compare the rounded f32 value. An inside index says that
this value is below −b. It says that the field itself is negative at that
sample only where the f32 error is smaller than b, and nothing here bounds
that error. With b = 0 a sign that rounding flipped is reported as inside.
Choose b for the graph and the grid, and check it against the f64 worker.

This is a sampled preview. Between-site features can disappear. Rounding
can merge coordinates and change signs. Choose local, well-scaled grids.
The fixture band of 2⁻¹⁶ is in field units and has no geometric guarantee.
No clearance, continuous contact, stock state or motion follows from a map.

### Reproduce on the STEP layer

Run this check by hand. CI has no GPU and skips the Python checks.
Use wgpu-py 0.33.0 and fresh output paths. The first command recovers a
field from the reopened STEP supports of the [two-cap example](../../docs/research/114-graph-quilt.md).
The example assumes full caps and prescribed side walls. General trimmed
STEP models need a separate representation.

```sh
cargo run --locked -p scx-hybrid --example quilt_solid -- --scfg target/layer.scfg target/layer.step z --layer
cargo build --locked --release -p scx-field-eval --example query -p scx-field-gpu --example preview
python3 -B crates/scx-field-gpu/examples/test_host.py
python3 -B crates/scx-field-gpu/examples/check_roughing.py target/release/examples target/layer.scfg --html target/cutter.html
```

Open the optional offline HTML to replay the checked maps. It includes
the packed GPU results. Add `--compare edited.scfg` to check a second
graph on the same grid and highlight centres where either depth changed.
The overlay compares the full descent regardless of the selected layer.

The checker tests an uneven grid, halo-only hits, exact boundaries,
an error in the first slab only, cancellation during a refresh, retry and
both budgets. Record the adapter it prints and the date for each run.

Manual run by the example's author on 2026-12-26, not repeated on another
machine, using the existing recovered graph, an RTX 4090,
Vulkan and driver 621.01. The 1,943-node layer gave 230,400
matching depth pairs against the Rust f64 query worker and a CPU disk
reduction. The 160 × 160 display uses XY pitch 1/128 mm starting at
(0.875, 0.875) mm with an eight-site halo on each edge. All 129 Z layers
from 4.125 mm down to 0.125 mm at 1/32 mm spacing share exactly
representable sample coordinates. Radii 0 through 8 shared 3,995,904
field samples, charging 7,764,041,472 field work units. At radius 6,
19,825 centres had possible hits and 1,902 had different first indices.

The same manual run used a second grid with 17 × 17 centres, a two-site
halo, 0.1 mm pitch and 161 layers descending from 4.1 mm by 0.025 mm.
The reference uses the original binary64 inputs. The GPU forms positions
from binary32 uniforms. For each radius from 0 to 2 the checker compares
both depth indices with band zero, then again with the fixture band.

| XY origin (mm) | Pairs | Different at zero band | Of those covered by GPU band | Ambiguous GPU pairs | Different at 2⁻¹⁶ |
| --- | ---: | ---: | ---: | ---: | ---: |
| (0.7, 0.7) | 867 | 0 | 0 | 205 | 0 |
| (0.70000001, 0.7) | 867 | 112 | 112 | 205 | 0 |

The second grid shifts X by 10⁻⁸ mm off the walls while retaining the
same f32 origin. A difference counts as covered only if the GPU reports
different possible and inside indices and both zero-band pairs lie in that
inclusive interval. The checker reports these counts without assuming that
another adapter or grid will give the same results.

| Warm operation | Input + output payload (bytes) | Median ms |
| --- | ---: | ---: |
| Direct prepacked point batch, raw f32 results | 79,918,080 | 10.931 |
| Full field and radius-6 map, queued | 105,380 | 9.147 |
| Full field and radius-6 map, cancellation polling | 105,380 | 18.217 |
| Radius-6 map from resident columns | 102,452 | 0.378 |

The full map uses 61 field submissions and one footprint submission.
The polling run gives a callback that always returns false. Eleven warm
wall-clock runs per row include upload, submission, staging and synchronous
readback. Adapter and pipeline creation, input packing, CPU checks and HTML
generation are outside the timed loops. The direct path returns every
sample and omits CPU footprint reduction. Payload counts describe
application data. They do not measure physical bus traffic.
