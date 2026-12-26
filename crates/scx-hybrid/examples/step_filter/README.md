# A STEP threshold query with native replay

This device example asks whether a sample's signed distance is **strictly
greater than a given nonnegative radius**. Each row has its own threshold.
The GPU can answer yes for some rows. A zero GPU mask always sends the
original binary64 coordinates to the registered SCX field. The fallback
can still be undecided. No distances are inferred from a failed test.

## Run by hand

Use a fresh target for the flange file. Run from the repository root with
Python 3.12, NumPy 2.5.5 and wgpu 0.33.0. The Rust worker uses the existing
`scx-hybrid` dependencies. CI does not run the Python or device checks.

```sh
cargo build --locked --release -p scx-hybrid --example field_flange --example step_filter
bin=target/release/examples
"$bin/field_flange" target/flange.step
python3 -B crates/scx-hybrid/examples/step_filter/check.py "$bin/step_filter" target/flange.step --flange
```

Omit `--flange` for a different file. The file must import as a single
clean body with no unbuilt bodies. `BrepSolid::metered_only` must accept
it and give a finite box for every face. Use a valid, bounded, embedded
closed solid. The check assumes the kernel's face boxes enclose all
boundary points including rims. Registration alone cannot establish
geometric validity. The query applies to the stored body in local mm.
It omits assembly placements, the effects of any import changes on the
original design and any subsequent application of offsets or CSG.

## Host interface

Import `step_filter.py` from this directory and keep a session open for
the life of one snapshot. Open a new session for a different revision.
The worker registers one raw external node and keeps the field bound
throughout. The Python host builds and uploads the tree once. No STEP
parser, device API or new host dependency enters the field compiler.

```python
from step_filter import open_step, ESTIMATE, SEPARATED
from wgpu.utils import get_default_device

with open_step(get_default_device(), worker_path, step_path) as part:
    answer = part.batch([[0., 0., 1., 0.25], [1., 0., 30., 2.]], budget=1_000_000)
    print(answer.rays[answer.status == SEPARATED])
    print(answer.distance[answer.status == ESTIMATE])
```

Submit at most 65,536 rows of (x, y, z, radius), converted to binary64.
The four statuses in input order are

* `SEPARATED` for a strict threshold result. `rays` encodes unblocked
  directions +X, −X, +Y, −Y, +Z, −Z in bits 0 through 5.
* `ESTIMATE` for a numerical native signed distance in `distance`.
* `UNDECIDED` and `UNSUPPORTED` for native refusals.

Only `ESTIMATE` carries a scalar. The other rows carry NaN in that column.
The native estimator supplies no numerical error certificate. A threshold
answer supplies no closest point. Individual samples cannot establish
continuous contact, tool clearance or motion.

The caller's CPU budget covers replay in input order. A session terminates
on native errors other than the two refusals, including exhaustion.
Each GPU submission considers at most 2²⁴ tree nodes across the batch,
even with no pruning. The optional `cancelled` callback is polled before
screening, between synchronous submissions and around replay. Cancellation
discards the job. It cannot interrupt a submitted slab or running CPU call.

## Why a nonzero mask works

Scale by 1024 ticks/mm. Multiplication by this power of two is exact for
in-range binary64 values. Each face box is rounded outward. The query
cell is [floor(x), floor(x)+1] on each scaled axis and the radius rounds
up. Coordinates outside ±2²⁸ ticks or radii over 32,767 ticks force
replay. An out-of-range face disables screening for the whole body.

* The integer distance between two closed intervals is their nonnegative
  gap. A gap greater than the rounded radius proves strict separation.
  Otherwise the sum of the three squared gaps fits u32 because
  3 × 32767² < 2³². The GPU requires a strict excess over the squared
  radius. If this fails on any leaf, replay the query.
* Distance from every face alone does not distinguish inside from outside.
  For each axis ray, discard its bit if some face box can meet a ray from
  the query cell. A surviving ray goes to infinity without meeting the
  boundary. In a bounded closed solid its start must be exterior.
* Internal nodes enclose both children. A subtree can be skipped only if
  it misses the ball and cannot block any surviving ray. Preorder indices
  provide a forward jump to the first node beyond each subtree. There is
  no shader stack, floating-point arithmetic or approximate inversion.

The device receives 32 bytes per tree node once, then 16 bytes per query
and returns a four-byte mask. No face IDs, query coordinates or thresholds
are inferred from a rounded GPU result during replay.

## Worker protocol

All words are little endian. The private worker sends `SBF1`, the u32 face
count, then six f64 coordinates per box (min XYZ, max XYZ). A request is
a u32 count, u64 CPU budget and f64 XYZ triples. A complete response is a
u64 work count followed by a one-byte status and f64 value per point.
Tags 0, 1 and 2 mean estimate, undecided and unsupported. Ignore the
placeholder value when the tag is nonzero. Close stdin to finish.

## Checks

The checker compares every bit of 65,536 GPU results with an independent
flat int64 CPU scan using doubled centres and interval widths. Half the
points are random in a padded box, one quarter in the body box and one
quarter near a face box plane. Each has its own radius. A subset also
runs through the mixed batch and an all-native batch for an ordered
comparison, including undecided rows. The flange check uses a separate
binary64 formula for the nominal annuli and bolt holes. It tests every
threshold and compares returned native estimates within 1e-8 mm.

On 2026-12-26 the RTX 4090 (Vulkan, driver 621.01) matched every mask on
the 12-face flange. It returned 31,119 strict threshold results against
21,734 using the root box alone. The nominal formula placed 42,256 points
above their thresholds. None of the GPU decisions contradicted it.
Of the first 1,025 rows, 477 avoided CPU replay, 516 returned native
estimates and 32 remained undecided. Native work fell from 70,427 units
to 36,209. These counts exclude building and traversing the GPU tree.
