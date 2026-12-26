# scx-field-eval

Evaluates field graphs from [scx-field](../scx-field/README.md) on the CPU: values, gradients, and
bounds that are safe to rely on.

## What it handles

- Single points, and batches evaluated eight points at a time.
- Gradients in space, and derivatives with respect to chosen constants.
- Bounds over a box, and a filter for the cells a surface might cross.
- An enclosure of a field's volume, and whether two fields overlap in a domain.
- Smaller plans for one region, and direct previews of a field without a mesh.
- Shared work budgets and cancellation.

## Main entry points

- `Evaluator::new`: compiles a `Graph` once. The evaluator is itself a `Field`.
- `Evaluator::value_at` and `Evaluator::gradient_at`: return `Answer`, which may be
  `Answer::Undecided`.
- `Evaluator::batch_with_budget`, `Evaluator::batch_cancellable`.
- `Evaluator::candidate_cells`, `Evaluator::volume_enclosure`, `Evaluator::interference`.
- `Study`: changes constants without compiling again.
- `Regional`, `render::render`, `isolate_axis_edge`.

## How it fits

- Builds on [scx-num](../scx-num/README.md) and [scx-field](../scx-field/README.md).
- Used by [scx-hybrid](../scx-hybrid/README.md).

## More

- [Parameter derivatives](PARAMETER.md), [regional evaluation](REGIONAL.md) and
  [direct previews](RENDER.md).
- [Queries from another process](PROTOCOL.md), with a Python client and a parameter sweep.
- [What the solver checks prove](proofs/README.md) and what they assume.
- [Batch measurements](PERFORMANCE.md) and a [comparison with Fidget](COMPARISON.md).
- [A panel solver for load screening](examples/wing/WING.md) of the wing example.

## Using an evaluator

Compile a validated graph once with `Evaluator::new`. The plan shares each
reachable node within its coordinate frame. Keep the provider alive while
using the plan. References are resolved afresh for each scalar query or
typed batch. Gradients are spatial derivatives in the parent frame, with
`Unknown` at ambiguous Boolean ties and primitive singularities.

Use `batch_with_budget(&points, &mut budget, &stop)` for self-contained
fields with SCX `Point3` inputs. A single point runs scalar. Full eight-point
packets use the same vectorisable loops as the unmetered path. Both reserve
the entire batch before sampling, charging each reachable instruction once
per point and coordinate frame. Unused nodes and padding are free. A short
budget charges through the first point that would exceed the limit and
returns `BatchError::Exhausted` without starting the job. A pre-set stop
returns `BatchError::Cancelled` without charge. After admission the charge
stands even on cancellation or numerical failure. No partial answer escapes.
For provider plans the search cost depends on the geometry. These plans
reserve one point at a time in input order, charging the same counter for
each native search. Providers without metered support return `Unsupported`.
`sample_work` returns a static cost only for self-contained plans. The [WGSL preview](../scx-field-gpu/README.md) uses the
same logical units with f32 arithmetic.

For single queries, `value_at` and `gradient_at` take an SCX `Point3`,
a shared budget and a stop flag. `Answer::Undecided` preserves numerical
uncertainty. `QueryError` identifies the source node when known and exposes
the underlying error and kernel kind. Gradients use SCX `Vec3`. A general
expression can have a dimensionless value, so its scalar result remains f64.
`candidate_cells_with_budget`, `volume_enclosure_with_budget` and
`interference_with_budget` forward the same controls into field bounds.

`batch_cancellable` accepts up to 1,048,576 points, preserves input order,
and discards partial results on cancellation. Primitive, Boolean and scalar expression graphs process eight
points per packet with independent binary64 arithmetic. LLVM may vectorise
this code without unsafe intrinsics. External providers and short tails run
in scalar order. Failed packets retry in scalar order to report the earliest
error. The cancellation callback should observe a flag, since poll counts
depend on the execution path. Cancellation cannot interrupt a provider call.

`candidate_cells` returns input indices whose closed bounds might include
the requested level. It retains unknown and unsupported regions. This is a
broad-phase filter, never proof that a surface exists. Primitive enclosures
assume nearest binary64 rounding, gradual underflow, and correctly rounded
square root. Rigid pullbacks use outward-rounded `scx_num::interval::Ivl`
operations on the supplied matrix coefficients. Bounds refer to the
mathematical field, without allowance for manufacturing tolerance or
measurement error. Point samples alone do not certify clearance.

## Batches with undecided points

Use `values_at(&points, &mut budget, &stop)` to keep sampling after a
numerical uncertainty. An `Answer::Undecided { node }` occupies that point's
place in the result. Use `samples_at` for both value and gradient. A known
scalar survives an ambiguous gradient in `Sample { value, gradient }`. A
selected derivative that the provider does not support fails the request.
These are numerical samples, with the same interpretation as `value_at` and
`gradient_at`. For pruning, use cell bounds.

Both APIs accept up to 1,048,576 kernel points. They reuse scalar scratch and
charge each point one tape plus the provider queries reached in input order.
The first admitted point resolves every reachable external instruction before
any frame transform or arithmetic. These lookups can make the first point
slower, but add no units to its budget charge. A binding failure retains
that first tape charge. An empty batch with externals charges one tape to
check revisions. An empty self-contained batch costs zero units.
Providers must keep each borrowed snapshot immutable during the call.
The following batch resolves afresh. Any binding failure, cancellation,
exhaustion or hard point error discards the entire batch. `BatchQueryError`
includes a zero-based point index for point failures and a `QueryError`
with the cause and source node when known.

In the six-point test with an external field shared across two placements,
`samples_at` charges 79 units for six tapes, 11 provider samples and nine
gradients. Separate `value_at` and `gradient_at` calls charge 131 units.
The batch resolves the two external instructions once each, compared with
22 lookups across those individual calls. Provider work remains scalar.

## Example: a delta wing design sweep

Run the CPU example with a fresh output path. Omit the path to screen only.

```sh
cargo test -p scx-field-eval --example wing
cargo run --release -p scx-field-eval --example wing -- target/best-wing.scxf
```

The example compiles one graph and evaluates 27 designs using three leading-edge setbacks, three tip
chords and three tip twist angles. Each symmetric parabolic section has a
12% thickness ratio. The chord tapers linearly from 100 mm at the root over
each 80 mm half-span. Twist varies linearly about mid-chord. The graph
stores a signed field in millimetres with no distance guarantee.

Two attachment points must be inside and an exclusion point outside.
Survivors are ranked by analytic volume deviation from 56,000 mm³.
Ties favour the larger local section margin at the attachment, then
the first candidate. A separate volume estimate uses 24,000 midpoint
samples on the positive half-span and reflection symmetry. The exported SCXF file holds the selected graph.
These are sampled geometric checks only. They establish neither whole-part
clearance nor aerodynamic or structural performance.

Integrating the parabolic section yields area equal to two thirds of the
thickness ratio times chord squared. Integrating again along the span gives
an independent volume check. At fixed taper the exact volume is unchanged
by sweep or twist, so differences in their sampled volumes reflect grid
error.

Use `Study::new` with the IDs of reachable constant nodes for parameter
sweeps. `Study::set` updates every compiled instance across coordinate
frames and the source graph. Store the winning graph before the next
iteration. The optimiser and any aerodynamic solver can live in a separate
application. See [PROTOCOL.md](PROTOCOL.md) for a binary point query worker.

![Saved SCXF delta wing, a 40 mm span station and its equivalent zero-twist formula](../../docs/assets/field-wing.png)

## Conservative evidence

Use `volume_enclosure` to bound negative material within a finite box.
Unknown cells and unvisited regions contribute their full possible volume
to the upper endpoint. More queries narrow the range. Try it on the exported wing with
`cargo run --release -p scx-field-eval --example volume -- target/best-wing.scxf`.

Use `interference` to check whether two fields overlap in a given domain.
The result is Separated only when every cell lies strictly outside at least
one input. Overlap includes a witness with both upper bounds strictly
negative. Tangencies or exhaustion can produce Indeterminate. Budget
and cell tolerance control work, without weakening the sign criteria.
A global conclusion requires a domain covering all possible interference,
stable providers and conservative enclosures for the mathematical inputs.

### Distance to the zero set

`Evaluator::distance_to_zero` bounds the unsigned Euclidean distance in mm
from a point to the field's zeros **inside a closed query box**. The point
can be outside. A closer zero outside the box is invisible to this query.
A zero with no change of sign still counts, including one left by a Boolean
cancellation. This measures the zero set as defined by the expression.

The search visits cells in increasing order of their lower distance bounds.
It projects the query onto each box, encloses the distance with outward
rounding and excludes cells whose field range misses zero. Unvisited or
undecidable cells still constrain the lower endpoint. A finite upper endpoint
comes with a `DistanceWitness`. `At(p)` certifies an exact zero at p.
`Between(a, b)` certifies a zero on the closed segment from a to b. Its
endpoints have opposite weak signs and all operations are continuous on the
box enclosing the segment. A sign flip across a pole cannot qualify.
External providers carry no continuity promise, so only an exact zero
enclosure supplies a witness for graphs with external leaves.

Consider two boxes centered at the origin with half lengths (1, 6, 6)
and (6, 2, 6) mm. Their union has scalar −2 at the origin. The nearest
exit moves 1 mm along X and 2 mm along Y, so its distance is √5 mm.
The [crossing bars test](src/distance/tests.rs) uses [−8, 8]³ mm and a
requested width of 0.01 mm. Bounds below are rounded outward.

| Cells visited | Lower mm | Upper mm | Work units |
| ---: | ---: | ---: | ---: |
| 64 | 0 | 3.000521 | 283 |
| 512 | 1.972466 | 2.250452 | 2,084 |
| 4,096 | 2.222597 | 2.236545 | 16,432 |
| 5,111 | 2.226507 | 2.236503 | 20,495 |

Each `ZeroDistance` includes the number of cells visited. `Within`
certifies the requested interval width and includes a witness. `Empty`
proves there are no zeros in the box. `Unresolved` retains the available
bounds, with an infinite upper endpoint if no finite witness was found.

Tangencies and many equally near zeros can leave a search unresolved.
At the centre of a sphere of radius 2 mm, every surface point is equally
near. With the same box and requested width as above, the search reaches
the cap of 10,000 cells (20,020 work units) with a bracket and distance
bounds of [1.856155, 2.001416] mm, rounded outward.

The cell cap limits queue growth. Shared budget exhaustion, cancellation
and hard provider errors abort the query. Each cell costs one unit plus
all graph enclosures and provider work, including probes. The compiler
checks continuity where defined as it emits each instruction. This check
is independent of packed evaluation and adds no per-query tape scan.

Run `cargo test -p scx-field-eval distance::` for the analytic cases, work
checks and failure paths.

## Regions and rendering

[Regional tapes](REGIONAL.md) reduce a plan over a closed box.
The [direct preview](RENDER.md) uses them to sample a field without
first extracting triangles.

![Direct sampled wing preview](../../docs/assets/field-direct-wing.png)
