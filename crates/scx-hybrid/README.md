# scx-hybrid

Bind a graph's external ID and revision to a closed solid. The registry owns an immutable snapshot. Supply geometry in local millimetres and place it with a graph rigid node. Replace the registration with a strictly increasing revision whenever the geometry, tolerance, unit conversion or clearance changes. The registry rejects stale revisions and holds no cross-revision distance cache.

## Native queries

Pass the validated finished body from the modeller or STEP reader to `native::BrepSolid::metered_only`. Use `closest_with`, `signed_distance_with` and `inside_keepout_with` for shared work. The standalone query names below apply to compatibility snapshots created with `BrepSolid::new`.

The snapshot retains conservative face boxes in face order when all are
available. Above 16 faces it also builds a tree for the initial search.
The caller pays for visited nodes, tested boxes, candidate faces and kernel
work, including a full retry if the shortlist gives insufficient evidence.
The sign query still uses the whole solid.

At any size, the second pass over uncertain witnesses can skip a face
inversion when the box's lower distance strictly exceeds the witness
upper bound plus the coincidence zone. Each box already includes the
trimmed face and its accuracy-expanded rim. This cannot dismiss the
witness's own face. Ties and missing boxes take the existing checks.
When this larger radius fits the final tree cutoff, verification reuses
the first pass's candidates in face ID order. Otherwise it scans the full
list. It charges one unit per face visited even when it avoids inversion.

The kernel builds its face and body boxes over each face's UV box.
For a spline, registration requires `Face::net_reach` to prove that
the entire trim fits that box. A missing proof or a possible continuation
past a clipped end returns `Error::Unsupported` before exposing any
spatial bounds. An outward rounding at a knot is harmless when the
stored trim data prove that the face stops at the knot.
Even [passing every face to the kernel](../../docs/research/113-field-body-round-trip.md#why-retaining-an-overrun-face-does-not-suffice)
can miss the nearest point on a continuation and report a farther wall
as exact.

Registration also checks the trim domain of every procedural face.
A cap can run past a cut between the samples checked by the body
builder. The resulting face box may cause both a wrong nearest point
and an incorrect sign, even on a full scan. If the domain check fails,
registration returns `Error::Unsupported` before exposing the snapshot.

The STEP reader belongs higher in the workspace layers. Resolve assembly placement and units before querying. The adapter rechecks orientation when the source skipped it and rejects sheets, wires, unbounded bodies and faces that do not separate solid from void. The caller must establish geometric validity including absence of self-intersections.

- `body()` retains the original B-rep topology. `closest()` reports a boundary witness and its entity. An inexact witness gives an upper estimate only. Multiple points can minimize distance, so a selected witness does not guarantee a unique gradient.
- `signed_distance()` requires a global numerical minimum and an unambiguous region. A point in the coincidence band with nonzero distance returns `Unknown`. For a capped cylinder, a surface foot beyond the wall's full axial extent excludes any interior wall minimum. The already searched trim edges suffice there.
- A competing plane or cylinder can also be excluded when a lower bound on distance to its entire support strictly exceeds the upper distance to the selected witness plus the coincidence zone and the competitor’s recorded rim accuracy. SCX intervals enclose both distances. This handles a half cylinder’s flat seat, including probes on the axis where the end-cap feet lie on their diameter trims. The selected face cannot exclude itself. Unresolved competitors still yield `Unknown`, and the kernel must still resolve the sign.
- An exact one-face sphere with a seam and two collapsed poles uses the field sphere for samples, gradients and cell bounds. Its centre has a distance but no unique gradient. On a trimmed spherical face, the distance to the full sphere is a lower bound for any interior minimum. Once the edges have been searched, this bound can exclude a closer interior point. It never introduces a witness on a removed cap.
- For an exterior foot on a trimmed sphere or a clamped C1 spline through degree three, [the interior check](../../docs/research/115-trimmed-distance.md) can prove the rim search sufficient. It bounds the two partials of squared distance and rejects whole parameter cells outside the trim. A competing interior minimum or a stalled proof can still leave the distance undecided.
- A circular rim with the exact centre and radius of its spherical support can reach the global sphere minimum. The query checks coplanarity and encloses the radial angle strictly inside the actual arc before relying on its already tested foot. This check accepts signed coordinate frames only. It does not extend the arc or assume that the rest of the sphere belongs to the face. See [the meridian example](../../docs/research/113-field-body-round-trip.md#spherical-meridians).
- Axis-aligned blocks, capped cylinders and whole spheres with verified support and topology use resolution-padded analytic ranges. Other bodies use the accuracy-expanded B-rep box independently of point queries. Each supporting halfspace bounds signed distance below. The farthest box separation bounds it above. Directed interval arithmetic permits exterior pruning even if inversion fails. Bounds can straddle zero throughout a cavity or the interior. No numerical closest point is used as a certificate.

Positive clearance expands the keep-out. `Registry::inside_keepout` uses only conservative intervals. Contact or overlapping error bands produce `Unknown`. Positive values at a few sample points cannot establish global clearance.

## Comparing a distance with a radius

`BrepSolid::distance_threshold_at(p, radius, budget, stop)` asks whether the
signed distance to the registered solid is greater than a nonnegative
radius in local millimetres. `Threshold::Farther` means strict separation.
`Within` includes a centre in material and equality. `Undecided` means the
comparison was inconclusive. Numerical nearest points never set a bound.

The initial unit includes a check against the outer box. A general
body compares its face boxes to r in one walk. Skip a subtree as soon
as its gap exceeds r. A box wholly within the ball proves `Within` and
ends the walk. Otherwise, if the centre is inside the outer box, ask
the classifier once. A centre in material gives `Within`. An outside
centre and a strict gap to every face box give `Farther`. A missing
proof leaves `Undecided`. A primitive uses its own point bounds.

Charge one unit per visited box or node, one to request classification
when needed, and the classifier's own work. A missing box or an
unverified sphere trim leaves the comparison undecided. The caller
accounts for import and placement error separately.

Run `cargo test --locked -p scx-hybrid --lib threshold -- --nocapture`
to check a primitive, corner ties, early termination and drilled plates.
On the 64 mm plate the query settled 368 of 512 comparisons against
the known geometry. In a separate series at four radii the tree agreed
with direct bounds on all 2,048 points.

| Plate side (mm) | Point bounds work | Comparison work |
| ---: | ---: | ---: |
| 32 | 12,006 | 2,802 |
| 64 | 30,640 | 5,257 |
| 128 | 50,373 | 7,896 |
| 256 | 82,307 | 10,648 |

The result can cost more than a direct bounds comparison, especially
where the bounds use a short linear scan. Work counts are not timings.

## Undecided distances

The snapshot checks all spherical trims once for point queries.
For a meridian in the sphere's half-turn parameter, latitude varies
linearly with the curve parameter. Test both endpoint angles against
the poles, keeping the exact addition residual when the rounded sum
lands on a pole. This admits trims that end exactly at the pole.

When the check is inconclusive, registration keeps the snapshot
with spatial and cell bounds grown to cover the complete sphere,
including rim accuracy and resolution. These broad bounds cannot
justify a particular witness or sign. A point query then charges
one unit. `distance_at` returns `Answer::Undecided`, `closest_with`
and `query` return `Error::Unknown`, and the two report methods
return `Error::Unsupported`. Exhaustion and cancellation remain errors.

Use `BrepSolid::distance_report_at(point, &mut budget, &stop)` for a point in
the stored body's local frame. `DistanceReport::Value` is the same numerical
estimate as `distance_at`. An `Undecided` report retains a closed interval
of signed distances in mm and the reason the scalar query stopped.

- `DistanceLimit::Nearest` names the first face whose interior could still
  compete with the witness. A separate region test can still settle the sign. This face
  can differ from the one returned by `closest_with`.
- `DistanceLimit::Sign` means the numerical minimum was available but the
  region test could not settle its sign. A coincident face, edge or vertex
  is named when available.
- `DistanceLimit::Numerical` covers a numerical failure without a limiting
  entity, such as a distance beyond binary64 range.

The range starts with the point enclosure used by `distance_range_with`.
For general solids each stored face box contains some boundary point.
Its farthest radius bounds the magnitude above. On an unresolved face,
each accuracy-expanded rim vertex box supplies another upper bound.
Every boundary point belongs to some face box. Once the sign is known,
the smallest box gap bounds the magnitude from below. At each face box
take the Euclidean length of the three nonnegative axis gaps, rounding
down. Scale by the largest gap before squaring and retain that axis
bound even if the final product overflows. Radii round upwards.
If the enclosure overflows, a separating body-box plane can still give a
lower bound. An unbounded endpoint is infinite. The numerical witness
never sets an endpoint.

For a ball of radius r centered at the query, `range.lo > r` proves strict
separation from this stored solid. An interval spanning zero leaves the
sign unsettled. The bounds cover the validated SCX body in its local frame.
They exclude differences from the original STEP file, including surface
recognition deviations, and any uncertainty in placement. IDs refer to
the snapshot and are independent of STEP entity numbers.

A decided report costs the same as the point query. An undecided one adds
one enclosure. On general bodies with face boxes, each visited box (including
tree nodes) costs one more unit, as does each rim use of a face named by `Nearest`. When the nearest
point is unresolved and both signs remain possible, the report spends
one more unit plus a kernel region classification. A definite region
cuts the range at zero. A coincidence, unsupported classification or
numerical uncertainty leaves both signs possible. A sign failure already
tried classification and is never retried.

Use `distance_bounds_at(point, &mut budget, &stop)` for the bounds alone,
even at a point where the scalar query would succeed. It skips nearest
selection, uses the same enclosure and region test, and has no limiting
face whose rim could further tighten the interval. Cancellation,
exhaustion and hard failures discard the report. The
[plate regression](src/native/tests/indexed.rs) puts a probe 1 mm above a
cap beside one of 64 bores. The scalar query stops after 232 units. In 346
units total the report identifies the cap and encloses the distance within
[0.999989, 1.000011] mm. Inside the body box the interval can be much wider.

For point bounds on 64 or more faces, try the existing face index.
Skip a subtree only if one axis gap strictly exceeds the farthest radius
of a visited face box. Every descendant has at least that axis gap and
its diagonal bound is at least as large, so none can lower either
magnitude bound. Equality keeps the subtree.
Below 64 faces a linear scan avoids the extra internal visits.
When boxes overlap, a tree can still cost more than a scan.
The [indexed test](src/native/tests/indexed.rs) compares all endpoints
with and without the index on plates with 16 through 1,024 bores.
On the 64-bore plate, (8, 6, 3.5) is inside the material and equally
close to two bore walls. The distance to either is √20 − 1 mm. Using
the diagonal raises the lower bound on the magnitude from about 2.999990
to 3.162265 mm at the same 54 indexed work units. Scanning all face
boxes takes 74 units.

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

## From a field back to a body

Use `solid.native_body(&registry, &doc, &mut budget, &stop)` to replay material
operations. The supported leaves are boxes, spheres, raw B-reps at the same
resolution and the exact expression patterns produced by the builder for a
Z cylinder or ring torus at the origin. A cylinder uses `radial(x,y)` minus a
positive constant, then `extrude(section,z,half_length)`. Union, intersection
and difference use the native Boolean. Inspect the returned step reports and
the checked body's volume interval. The resulting topology is regularized
at document resolution. Placements, arbitrary offsets and unrecognized
expressions are refused. No conversion silently substitutes a display mesh.

To continue modeling on the result, use a new ID or a fresh revision.

```rust
let result = solid.native_body(&registry, &doc, &mut budget, &stop)?;
let snapshot = BrepSolid::metered_only(result.checked.into_body())?;
let next = registry.insert_brep(78, 1, snapshot)?;
```

For an explicit approximation, choose the evidence required.

- `body::fit_preview` requires a closed, outward, contact-free single shell
  with no unresolved cells and a proven two-sided mesh fit. Inspect `form`,
  `faces`, `warnings` and `deviation`. A form can be faceted. The fit refers
  only to the triangles.
- `body::fit_bounded` takes an immutable `BoundedMesh` from a signed-distance
  source and a total allowance. It returns both directed bounds, with reverse
  coverage restricted to the extraction domain. A general CSG evaluator
  cannot claim exact signed-distance semantics.
- To query triangles directly, use `triangle::TriangleSolid::metered_only`
  and `registry.insert_triangles`. Supply an audit pair limit and a maximum
  interval width in mm for scalar answers. The source is a single embedded
  outward shell with exact vertex coordinates, at most 65,536 triangles.
  Registration builds a box tree above 32 triangles. Each query charges one
  unit per tested node and item box, including rejected boxes. Smaller shells
  charge one per triangle scanned. Worst-case work remains linear. Recheck
  work limits when switching from the scan to the index. Ties and uncertain
  gradients may be undecided. The adapter does not infer the original curved
  surface.

For a kernel caller that already established embedding and material winding,
`scx_mesh::TriMesh::sample_shell` returns the signed interval and optional unit
normal directly. For repeated queries use `scx_mesh::ShellIndex::new(mesh)`
and call `sample_shell` on the index. For individual faces, `scx_algo::geom::triangle` exposes
`distance`, `segment_distance` and `crossing_x`. Only the field adapter needs
a revision, a registration and a width limit to select a scalar sample.

See the [round-trip measurements](../../docs/research/113-field-body-round-trip.md)
and [executable examples](tests/body.rs). These APIs are prototypes outside
the client results epoch. Preserve the original SCXF and source revisions.

### Try the STEP round trip

Run `cargo run -p scx-hybrid --example field_flange -- flange.step` with
a new output path. Omit the path for a check without writing. The example
builds a 56 mm flange with a 30 mm hub, 16 mm bore and four 5 mm bolt holes
on a 30 mm square. It reopens the field definition, builds the native body,
exports AP242, imports the text into a new body and binds that body in the
field registry. It checks membership at 13 points before creating the file.
