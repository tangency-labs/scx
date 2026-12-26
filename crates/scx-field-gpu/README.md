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
Queries use the rounded transpose pullback Rᵀ(p − t). The entire graph is checked, including unused nodes. External geometry and nonzero parameters that do not round to a normal f32 return Unsupported. Graphs larger than 2,048 nodes or requiring more than 2,048 reachable
(node, logical frame) pairs return Limit.

## Graph specialization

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

## Specialization regression

Build the release preview and use the same virtual environment as above.

```sh
cargo build --locked --release -p scx-field-gpu --example preview
bin="${CARGO_TARGET_DIR:-target}/release/examples"
python3 -B crates/scx-field-gpu/examples/sharing.py "$bin/preview"
python3 -B crates/scx-field-gpu/examples/sharing.py "$bin/preview" --depth 128 --queued
```

Starting from local X, each step computes `sqrt(v * v)` with two reads
of the previous result. Three placements at −2, −2 and +2 mm are combined
with union. Compare 65,536 samples against `min(|x+2|, |x−2|)` and check
that full logical work is charged even for the identical placements.
To reproduce the old compiler comparison, pass a preview executable
built at `12a982b10` to the first Python command.

On the Mesa llvmpipe software adapter described below, all three runs
returned zero maximum absolute error on this dyadic grid. The 1,016
ambiguous values were exact zeros. Pipeline creation is a single host
wall-clock observation. Dispatch and full job times are warm medians.

| Depth | Compiler and path | WGSL bytes | Units/point | Pipeline ms | Dispatch ms | Job ms |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 7 | Previous direct | 5,378 | 50 | 14,636 | 40.53 | 41.23 |
| 7 | Specialized direct | 4,911 | 50 | 553 | 21.17 | 30.30 |
| 128 | Specialized indirect | 22,899 | 776 | 3,745 | 172.73 | 162.45 |

The old compiler rejects depth 128. The saved wing below went from
6,220 to 4,706 WGSL bytes with the same 38 units per point. Specialized
direct and queued wing results agreed at all 262,145 points, charging
9,961,510 units per job. Maximum absolute error against CPU f64 was
2.798e-5 field units rounded up, with 16 ambiguous signs. Competing
builds and driver caching make the timings noisy. Independent phase
medians can exceed the job median. These measurements establish neither
a portable speedup nor a physical GPU crossover.

## Earlier software run before specialization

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
following warm timings in microseconds before specialization. CPU single-point and batched f64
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

Manual run on 2026-12-26 using the existing recovered graph, an RTX 4090,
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
