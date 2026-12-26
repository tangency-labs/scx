# Batched STEP queries with native replay

This device example asks whether a sample's signed distance is **strictly
greater than a given nonnegative radius**. Each row has its own threshold.
The GPU can answer yes for some rows. A zero GPU mask always sends the
original binary64 coordinates to the registered SCX field. The fallback
can still be undecided. No distances are inferred from a failed test.

A second mode computes **signed point distances** for a subset of
queries using Cartesian plane interiors. The GPU selects a face with
integer tests. The host reconstructs the distance and an interval
relative to the stored plane. Every other point takes the native path.
Both modes are standalone experiments on one raw registered solid.
They do not add general `External` node support to `scx-field-gpu`.

## Run by hand

Use a fresh target for the flange file. Run from the repository root with
Python 3.12, NumPy 2.5.5 and wgpu 0.33.0. The Rust worker uses the existing
`scx-hybrid` dependencies. CI does not run the Python or device checks.

```sh
export CARGO_PROFILE_RELEASE_OPT_LEVEL=2
cargo build --locked --release -p scx-hybrid --example field_flange --example step_filter
bin=target/release/examples
"$bin/field_flange" target/flange.step
python3 -B crates/scx-hybrid/examples/step_filter/check.py "$bin/step_filter" target/flange.step --flange --planes --count 4097 --repeats 3
```

Use the same checker command with a different STEP path and omit
`--flange`. Add `--block` only for the STEP Tools AP203 block.stp example.
Omit `--planes` and `--block` for the threshold test alone. The two
device-free geometry tests run with
`cargo test --locked --release -p scx-hybrid --example step_filter`.

Use a valid, bounded, embedded closed solid. The file must import as a
single clean body with no unbuilt bodies. Registration requires
`BrepSolid::metered_only`, the `scx_check` manifold contract and finite
boxes for 1 to 65,536 faces. The check assumes the kernel's face boxes
enclose all boundary points including rims. Registration alone cannot establish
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
The four threshold statuses in input order are

* `SEPARATED` for a strict threshold result. `rays` encodes unblocked
  directions +X, −X, +Y, −Y, +Z, −Z in bits 0 through 5.
* `ESTIMATE` for a numerical native signed distance in `distance`.
* `UNDECIDED` and `UNSUPPORTED` for native refusals.

For this query only `ESTIMATE` carries a scalar. Other rows carry NaN.
The native estimator supplies no numerical error certificate. A threshold
answer supplies no closest point. Individual samples cannot establish
continuous contact, tool clearance or motion.

For signed distances, enable tiles on session creation and submit XYZ
without radii. A `PLANAR` answer has a positive face slot, distance in mm
(negative inside), enclosing pair in `bounds`, closest point in
`projection` and outward unit vector in `normal`. Slots start at one in
snapshot iteration order and have no persistent identity. Slot zero
means native replay with the same three native statuses as above.
The bounds, projection and normal are NaN for every replayed row.

```python
from step_filter import PLANAR

with open_step(get_default_device(), worker_path, step_path, planes=True) as part:
    d = part.distance([[1., 0., 0.], [0., 0., 0.]], budget=1_000_000)
    print(d.bounds[d.status == PLANAR])
    print(d.distance[d.status == ESTIMATE])
```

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

## Why a nonzero plane slot works

* Admit only planes whose frame axes are exactly signed coordinate axes,
  with a known outward direction. Require every trim edge to also
  belong to a competing face. Divide the transverse face box into
  16 × 16 tiles with integral side lengths rounded up. Subtract the
  origin with outward interval rounding and apply the axis signs to
  enclose the entire tile in parameter space. Set a bit only when
  `cell_sides` proves the closed tile lies in the face interior.
* Traverse the same tree keeping the two smallest distances in the
  maximum norm between the query cell and face boxes. These are lower
  bounds on Euclidean distance to the faces. Skip subtrees only if their
  lower bound cannot improve either minimum. Count ties as competitors.
* The nearest candidate must have a set bit for the entire transverse
  query cell. Its normal coordinate interval must be strictly separate
  from the cell. The largest possible normal separation between these
  intervals bounds the distance to this face from above. Require this
  upper bound to be strictly less than the second lower bound. The
  orthogonal foot then wins uniquely and its open segment to the point
  cannot cross another face. The material side determines the sign.
* The host replaces one coordinate to project, taking the other two
  from the original point. Signed distance uses one binary64
  subtraction and an exact sign. With IEEE round-to-nearest the two
  adjacent representable neighbours enclose the result for the stored
  operands. Since both coordinates are within ±262,144 mm, even one
  full ulp is at most 2⁻³³ mm. This bounds arithmetic rounding only.
  The input, model validity, face boxes and trim decisions remain
  assumptions. There is no shader floating-point or fast math here.

A loose competing box can prevent **all** selections. This happens on
the flange. Unsupported frames, ambiguous trims, ties, contact and
out-of-grid coordinates also trigger replay. This approach is useful
only when the avoided work pays for the device and host overhead.

## Worker protocol

All words are little endian. The private worker sends `SBF1`, the u32 face
count, then six f64 coordinates per box (min XYZ, max XYZ). A request is
a u32 count, u64 CPU budget and f64 XYZ triples. A complete response is a
u64 work count followed by a one-byte status and f64 value per point.
Tags 0, 1 and 2 mean estimate, undecided and unsupported. Ignore the
placeholder value when the tag is nonzero. Close stdin to finish.

With `--planes` the magic changes to `SFP1`. After the boxes the worker
appends one 64-byte record per face. Six i32 words give the signed
one-based outward axis (zero disables the face), zero-based U axis,
U and V tile origins and U and V steps in ticks. Eight u32 words hold
the tile mask, bit 16 × j + i, least significant bit first. Only these
56 bytes per face go to the device, once. The last f64 is the plane
height along the positive coordinate axis, kept on the host. The device
returns four bytes per point in either mode.

## Checks

The checker compares every bit of 65,536 GPU results with an independent
flat int64 CPU scan using doubled centres and interval widths. Half the
points are random in a padded box, one quarter in the body box and one
quarter near a face box plane. Each has its own radius. A subset also
runs through the mixed batch and an all-native batch for an ordered
comparison, including undecided rows. The flange check uses a separate
binary64 formula for the nominal annuli and bolt holes. It tests every
threshold and compares returned native estimates within 1e-8 mm.

For planes, the checker independently finds the nearest two lower
bounds by flat scan and compares every returned slot. On block.stp it
also compares every selected distance, projection and normal to the box
formula, and checks that ties, contacts and out-of-grid points replay.

On 2026-12-26 the RTX 4090 (Vulkan, 621.01) matched every mask and slot
below. The remaining fixtures come from the
[STEP Tools AP203 examples](https://www.steptools.com/docs/stpfiles/ap203/index.html).
Counts are per 65,536 points. Times are milliseconds for the first
4,097, including host packing, device transfers, reconstruction and
native fallback where applicable. These are medians of three warm
runs with Rust 1.100.0, excluding import, setup and reference checks.
Native is a full distance replay at the original points. The threshold
and signed distance columns represent separate tasks.

| Fixture | Root only | Threshold | Projected | Threshold ms | Distance ms | Native ms |
|---|---:|---:|---:|---:|---:|---:|
| flange | 21,734 | 31,119 | 0 | 55.1 | 92.3 | 93.4 |
| block | 22,731 | 22,731 | 36,617 | 3.1 | 3.2 | 2.9 |
| angle1 | 22,750 | 38,060 | 9,715 | 22.3 | 68.0 | 52.5 |
| interacting_pockets | 22,140 | 22,140 | 19,504 | 102.9 | 95.6 | 129.3 |
| bracket1-part | 21,973 | 31,170 | 14,658 | 254.7 | 343.6 | 384.8 |

Root only uses a single enclosing box for the threshold test. For the
flange the nominal formula put 42,256 points above their thresholds.
No decision contradicted it. Every fallback status and value matched
full native replay on the subsets, including undecided rows. Many
points still need the CPU and some mixed batches take longer than
native replay. These measurements do not predict planner throughput.
