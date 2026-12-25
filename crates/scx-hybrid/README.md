# scx-hybrid

Bind a graph's external ID and revision to a closed solid. The registry owns an immutable snapshot. Supply geometry in local millimetres and place it with a graph rigid node. Replace the registration with a strictly increasing revision whenever the geometry, tolerance, unit conversion or clearance changes. The registry rejects stale revisions and holds no cross-revision distance cache.

## Native queries

Pass the validated finished body from the modeller or STEP reader to `native::BrepSolid::metered_only`. Use `closest_with`, `signed_distance_with` and `inside_keepout_with` for shared work. The standalone query names below apply to compatibility snapshots created with `BrepSolid::new`.

The STEP reader belongs higher in the workspace layers. Resolve assembly placement and units before querying. The adapter rechecks orientation when the source skipped it and rejects sheets, wires, unbounded bodies and faces that do not separate solid from void. The caller must establish geometric validity including absence of self-intersections.

- `body()` retains the original B-rep topology. `closest()` reports a boundary witness and its entity. An inexact witness gives an upper estimate only. Multiple points can minimize distance, so a selected witness does not guarantee a unique gradient.
- `signed_distance()` requires a global numerical minimum and an unambiguous region. A point in the coincidence band with nonzero distance returns `Unknown`. For a capped cylinder, a surface foot beyond the wall's full axial extent excludes any interior wall minimum. The already searched trim edges suffice there.
- A competing plane or cylinder can also be excluded when a lower bound on distance to its entire support strictly exceeds the upper distance to the selected witness plus the coincidence zone and the competitor’s recorded rim accuracy. SCX intervals enclose both distances. This handles a half cylinder’s flat seat, including probes on the axis where the end-cap feet lie on their diameter trims. The selected face cannot exclude itself. Unresolved competitors still yield `Unknown`, and the kernel must still resolve the sign.
- Axis-aligned blocks and capped cylinders with verified support and topology use resolution-padded analytic ranges. Other bodies use the accuracy-expanded B-rep box independently of point queries. Each supporting halfspace bounds signed distance below. The farthest box separation bounds it above. Directed interval arithmetic permits exterior pruning even if inversion fails. Bounds can straddle zero throughout a cavity or the interior. No numerical closest point is used as a certificate.

Positive clearance expands the keep-out. `Registry::inside_keepout` uses only conservative intervals. Contact or overlapping error bands produce `Unknown`. Positive values at a few sample points cannot establish global clearance.

## Shared work and cancellation

For direct native queries, `BrepSolid::distance_at` takes an SCX `Point3`
and returns a signed `Length` or an explicit undecided answer.
Pass the same `&mut Budget` and `&Stop` to a bound field's `sample_with`,
`gradient_with`, `bounds_with` or `batch_with_budget`. Evaluation charges
the tape and the provider separately. An analytic provider query or
distance enclosure costs one extra unit. A native search charges each
candidate face, each face visited during minimum verification and the
classification step, plus the work charged by SCX's own solvers. A query
near the coincidence band can spend both analytic and search work.
A metered derivative rechecks the signed sample with the same budget.

`BrepSolid::metered_only(body)` refuses unmetered point, normal, enclosure
and closest-point queries with `Error::Refused`. This also applies to
`Field::sample` on a plan that reaches that snapshot. Use `closest_with`
for a witness and `signed_distance_with` for a native scalar query.
The compatibility constructor `BrepSolid::new(body, query_budget)` still
allows standalone calls. Each legacy point or witness query starts a fresh
counter and stop token, so its limit cannot cap a whole batch or preview.
Third-party adapters must explicitly support metered queries or they return
`Unsupported`.

`Registry::inside_keepout_with`, `Solid::preview_with_budget` and
`Ray::isolate_with_budget` share these limits through field evaluation.
A ray charges one extra traversal unit per enclosure including endpoint
checks. Compilation and binding are separate from evaluation charges.
Cancellation, exhausted work, refusal and kernel defects remain distinct
from an undecided numerical result. A failed batch, preview or ray query
returns no partial result.

## Checks

Run `cargo test -p scx-hybrid` and `cargo xtask layers`. The native cylinder tests check rotated placement, revision replacement, clearance, upper estimates, cancellation and box enclosures. The inscribed-prism test compares a native cylinder with a 16-sided approximation at a facet midpoint and propagates the sagitta. It covers that measurement only.

## Composing solids in Rust

Use `Solid::from_graph` for a formula or primitive and
`Registry::insert_brep` for native geometry. For example, with a validated
`BrepSolid` in mm and an authored stock graph in the same frame,

```rust
let motor = registry.insert_brep(26, 1, imported)?;
let saddle = Solid::from_graph(stock)?.difference(motor.offset_in(&registry, 0.25)?)?;
let bytes = saddle.graph().to_bytes()?;
let restored = Solid::reopen(&bytes)?;
let field = restored.bind(&registry)?;
let sample = field.sample_with([0., -2.7, -6.], budget, stop)?;
```

Import `scx_field::Field` and supply `budget: &mut Budget` and `stop: &Stop`.
Bind checks only references reachable from the root. Use
`solid.rebind(&registry, id, old, new)` to advance all reachable instances
of one asset to a newer registered raw source. This produces a new graph
and preserves the original and its node IDs. A stale graph never updates
itself. Recompute derived meshes, samples and clearance evidence after a change.

For an external reference from an arbitrary graph, use
`solid.offset_in(&registry, mm)` to reject stale or already expanded
sources. Plain `offset` assumes the fresh raw source returned by
`insert_brep`. Previously authored keep-out graphs still bind with their
registry clearance. SCXF encodes offsets as arithmetic, so callers must
preserve the same asset namespace and binding metadata across sessions.

Save the source assets and the
registry's binding metadata independently of the graph bytes. A bound
plan borrows the registry. Drop it before revising a source. The original
topology remains accessible via registry.brep. Union, intersection and
difference compose signed fields and create no new faces or trim curves.
Use ray::Ray::isolate for conservative crossing candidates on a finite
segment. Unresolved candidates cannot establish visibility or clearance.

For the [wing sweep](../scx-field-eval/README.md), generate an optional
display mesh from the winning graph in a padded domain. Use fresh paths.

```sh
cargo run -p scx-field-eval --example wing -- target/wing.scxf
cargo run -p scx-hybrid --example preview_obj -- target/wing.scxf target/wing.obj -5.13 -85.1 -11 112.07 85.1 11 2
```

The OBJ contains derived triangles only. The graph remains authoritative.

## Clearance in the mathematical definition

With a raw distance source, `offset_in` checks the binding before
subtracting a scalar level. `clearance_lower_bound` can recognize an
untransformed cut and propagate the guarantee through later Boolean
operations. For the direct motor saddle, a nonpositive result requires
both inclusion in the stock and distance to the registered motor at
least equal to the requested gap. The demo checks that this implication
survives reopening. See [the proof assumptions](../scx-field-eval/proofs/README.md).
An empty part can also satisfy it. Establish material, frame, correct
registration, import accuracy and geometric tolerances separately.

### Kernel query types

`BrepSolid::closest` and `closest_with` take a kernel `Point3`. The witness
retains its source entity, a `Point3` and a `Length`. Inspect `exact` before
using its distance as a numerical minimum. An upper estimate alone cannot
establish clearance. For a signed result use `distance_at`, which can return
`Answer::Undecided`. Box callers can use `Aabb::from_points` and `corners`.
The prototype field arrays remain available for packed evaluation.

## Field to NURBS prototype

Use `scx_field_mesh::sheet::height_sheet` for a certified height graph over
an XY rectangle. Use `height_sheet_along` for a choice of height axis.
The transverse coordinates are YZ for X, ZX for Y and XY for Z.
The input box and output geometry stay in model coordinates. Pass the
returned sheet to `scx_hybrid::quilt::quilt`
with a separate vertical error allowance. Both stages use the caller's
budget and stop token. The result is an open, C1 biquadratic surface.
Read [the proof and limits](../../docs/research/114-graph-quilt.md).
Run `cargo run -p scx-hybrid --example quilt_step -- saddle.step` to
write a checked STEP example to a new file.

For a closed part, `Quilt::panels_to` takes an explicit plane on the
material side and returns six outward-oriented patches. Stitch and check
them at document resolution. Run
`cargo run -p scx-hybrid --example quilt_solid -- saddle-solid.step`
to build the saddle over z = 0, reopen the STEP solid and query it as a
signed-distance field. Check the exported coefficients and volume with
`python crates/scx-hybrid/examples/verify_solid.py saddle-solid.step`.
Add `--gmsh` to check the imported topology and mesh independently.
The example accepts `x`, `y`, `z` or their negatives after the file path.
A negative direction reflects the field and closure plane about height 2.5.
For example, use `quilt_solid -- reflected.step -y` with Cargo and
`verify_solid.py reflected.step --direction=-y --gmsh` with Python.

For two opposing graphs on matching transverse grids, `height_gap`
encloses their separation along the height axis. `panels_between` requires
a strictly positive lower bound and builds the four walls from the two
sets of boundary curves. Try a layer between two curved faces with
`cargo run -p scx-hybrid --example quilt_solid -- layer.step z --layer`.
Check both caps, their height gap and the volume with
`python crates/scx-hybrid/examples/verify_solid.py layer.step --layer --gmsh`.
Both commands accept an optional axial gap in mm after `--layer`, for
example `--layer 0.25`. The default is 0.75. The example's box requires
0 < gap < 1. The kernel checks separation of the source graphs and the
fitted splines independently. Thin layers can still require finer sampling.

When the fields need different refinement, use
`scx_field_mesh::sheet::height_sheet_pair` with both fields and a common
box. Each split applies to both grids. The visit limit counts both fields
on all passes. Check separation independently before closing the layer.
For a tapered layer between xy and xy/2 run
`cargo run -p scx-hybrid --example quilt_solid -- taper.step z --taper`
and `python crates/scx-hybrid/examples/verify_solid.py taper.step --taper --gmsh`.

To take the fitted caps back into a self-contained scalar graph, run
`cargo run -p scx-hybrid --example quilt_solid -- --scfg layer.scfg layer.step z --layer`.
Both paths must be new. The example reopens the STEP solid before
building the graph. Use `Graph::from_bytes` and `Evaluator::new(&graph, None)`
to evaluate it independently. Negative means inside. For distances
use the native body. `quilt::graph_between_caps` requires full, strictly
ordered, uniformly knotted biquadratic supports on one affine footprint.
It assumes the four side walls and cannot recover trims or holes.
See [note 114](../../docs/research/114-graph-quilt.md) for the construction
and the four-file-pair check with Open CASCADE.

The converter groups identical pairs of control heights when that
reduces graph size. All four Z examples fit the existing 2,048-node
GPU preview limit. Other nets may exceed it. To compare preview samples
with the binary64 reader, see the commands in note 114.
