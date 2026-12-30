# scx-hybrid

Joins the two kinds of solid: bodies with faces from [scx-brep](../scx-brep/README.md), and fields
from [scx-field](../scx-field/README.md). A field graph can refer to a body, and a field can be
turned back into a body.

## What it handles

- A finished body as part of a field: distance, nearest point, and bounds over a box.
- Revisions, so that a graph never reads geometry that has changed under it.
- Solids composed by union, intersection, difference and offset, across both kinds.
- Keep-out and clearance questions.
- Zeros of a field along a ray.
- A field replayed as native operations into a checked body, or a mesh fitted as a body within a
  stated distance.

## Main entry points

- `Registry`: owns the bodies that graphs refer to.
- `Solid`: a graph with its operations. `Solid::from_graph`, `Solid::bind`, `Solid::native_body`.
- `native::BrepSolid`: a body prepared for queries.
- `ray::Ray::isolate`.
- `body::fit_preview`, `body::fit_bounded`, `triangle::TriangleSolid`.

Geometry is in local millimetres. The caller resolves units and assembly placement first.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-brep](../scx-brep/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-boolean](../scx-boolean/README.md), [scx-make](../scx-make/README.md),
  [scx-mesh](../scx-mesh/README.md), [scx-field](../scx-field/README.md),
  [scx-field-eval](../scx-field-eval/README.md) and [scx-field-mesh](../scx-field-mesh/README.md).
- No other crate here depends on it; applications use it directly.

## The registry

Bind a graph's external ID and revision to a closed solid. The registry owns an immutable snapshot. Supply geometry in local millimetres and place it with a graph rigid node. Replace the registration with a strictly increasing revision whenever the geometry, tolerance, unit conversion or clearance changes. The registry refuses stale revisions.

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
For a spline, registration first checks whether `Face::net_reach`
fits the stored UV box. A trim can cross a periodic seam and still
fit in that chart, even when the whole period used for the control
hull does not. Otherwise registration reads `Face::net_cover_past`.

A trim past an open end can move away from the clipped patch.
Bound that travel by the control net diameter times the continuation factor.
Include both Cartesian controls and the quotients of the stored
homogeneous controls and weights. A copied span using its parent's
formula does not qualify for the continuation allowance.

Require a finite bound of at most 1/1024 of the resolution zone.
That keeps the continuation inside the kernel's existing zone pad.
Also grow the adapter's body and face boxes, rounding out by the
largest travel in this body. A missing proof or a larger excursion
returns `Error::Unsupported` at registration. Even
[passing every face to the kernel](../../docs/research/113-field-body-round-trip.md#why-retaining-an-overrun-face-does-not-suffice)
can miss the nearest point on a larger continuation.

Even an admitted continuation lies outside the inversion search.
Before accepting a nonzero global distance, check the continued faces
whose padded boxes could still compete. A foot inside the trim at an
end that the trim may cross can be a clamped projection. Keep the
witness as an upper estimate and return `Unknown` for signed distance,
even if a different face supplied that witness. This check charges
one unit per continued face plus any required inversions.
A place on the continuation can still be nearer than an exact witness
elsewhere, by at most the admitted travel.

For interior exclusion the spline walk checks the end polynomial
on separate cells past the knots, including at corners and on both
sides of a crease. It cannot discard these cells by clipping the
trim to the natural domain. An unresolved minimum can still leave
the query undecided. The separate `trimmed_spline_distance` bracket
still reports `OutsideDomain` for a continuation. The reader, the
original trim and all recorded accuracies stay unchanged.

Registration also checks the trim domain of every procedural face.
A cap can run past a cut between the samples checked by the body
builder. The resulting face box may cause both a wrong nearest point
and an incorrect sign, even on a full scan. If the domain check fails,
registration returns `Error::Unsupported` before exposing the snapshot.

For a cylinder, a sphere between its poles, one cone nappe or a ring
torus, a strictly exterior projection leaves no interior point closer
than the searched rim. At positive radius the nearest angle is the
query's azimuth, with every angle tied on the axis. The remaining
meridian is a line, ray, semicircle or circle. Its local minima form a
connected set of global minima. If a tied minimum survives inside the
trim, the set crosses the rim on its way to the removed projection.
The snapshot checks each sphere and cone's trim curves against its poles
in full face order. On a sphere, subdivision can prove the trims stay
between the poles. Where a trim continues past a pole, a separate check
encloses the reflected strip at every longitude. Only when the strip fits
the original surface box and lies strictly farther than the witness and
its margins can the exterior projection rule apply. The check uses the
cached strip after the charged rim search.

For ring and horn tori, the exterior projection shortcut requires the
stored axes to be a signed permutation of the coordinate axes, or their
roundings to move the answer by at most 1/1024 of the resolution zone. The
bound is `2 s (R + r + |p - o|)`, with every stretch of the axes within `s`
of 1. This limit covers the exchange of the frame alone. It does not
certify the rounding of dot products, the inversion or the trim
classification. On a horn the query point must also have nonzero axial height
relative to the pole. The great-circle check and a tie with the whole
sphere admit the roundings in a sphere's own axes at the same limit.
For other torus frames a competing face can still be excluded by the
whole-torus distance bound. If that fails for a ring torus with an
exterior projection, the query can also rule out closer interior minima
using interval derivatives of the stored surface over the actual trim
cover. This interior check also applies when the rim of the ring itself
supplies the nearest witness. It requires the entire cover in `[-2, 3]` on
each axis and stops at 24 levels or 2,048 cells. Projections in the
coincidence band do not qualify for the exterior projection argument.

This relies on `scx-bodyq` comparing vertices and searching the trimmed
edges, including secondary minima on conic arcs. `scx-brep` rejects a
NURBS edge extending past its knot domain when it finishes the body.

The STEP reader belongs higher in the workspace layers. Resolve assembly placement and units before querying. The adapter rechecks orientation when the source skipped it and rejects sheets, wires, unbounded bodies and faces that do not separate solid from void. The caller must establish geometric validity including absence of self-intersections.

- `body()` retains the original B-rep topology. `closest()` reports a boundary witness and its entity. An inexact witness gives an upper estimate only. Multiple points can minimise distance, so a selected witness does not guarantee a unique gradient.
- `signed_distance()` requires a global numerical minimum and an unambiguous region. A point in the coincidence band with nonzero distance returns `Unknown`.
- A competing plane or cylinder can also be excluded when a lower bound on distance to its entire support strictly exceeds the upper distance to the selected witness plus the coincidence zone and the competitor’s recorded rim accuracy. SCX intervals enclose both distances. This handles a half cylinder’s flat seat, including probes on the axis where the end-cap feet lie on their diameter trims. The selected face cannot exclude itself. Unresolved competitors still yield `Unknown`, and the kernel must still resolve the sign.
- An exact one-face sphere with a seam and two collapsed poles uses the field sphere for samples, gradients and cell bounds. Its centre has a distance but no unique gradient. On a trimmed spherical face, the distance to the full sphere is a lower bound for any interior minimum. Once the edges have been searched, this bound can exclude a closer interior point. It never introduces a witness on a removed cap.
- For an exterior foot on a trimmed sphere or a clamped continuous spline through degree seven, [the interior check](../../docs/research/115-trimmed-distance.md) can prove the rim search sufficient. It bounds the two partials of squared distance and rejects whole parameter cells outside the trim. At a crease, an inner knot repeated as often as the degree, it also reads the slope on the side of descent. A competing interior minimum or a stalled proof can still leave the distance undecided.
- A circular rim with the exact centre and radius of its spherical support can reach the global sphere minimum. The query checks coplanarity and encloses the radial angle strictly inside the actual arc before relying on its already tested foot. A foot at the arc's end at parameter zero counts only if the query lies exactly on that ray and the stored vertex is exactly the circle's point there. This check accepts signed coordinate frames only. It does not extend the arc or assume that the rest of the sphere belongs to the face. See [the meridian example](../../docs/research/113-field-body-round-trip.md#spherical-meridians).
- Axis-aligned blocks, capped cylinders and whole spheres with verified support and topology use resolution-padded analytic ranges. A cylinder turned about its own axis and a sphere in any frame have stored axes that are a few roundings off orthonormal. A proved bound on what that moves widens their ranges. Their distance comes from the round shape where the bound is within 1/1024 of the resolution, and from the search otherwise. Their direction is refused where the bound could turn it by more than that for each mm. The range includes zero wherever a cell meets a [vertex coincidence box](../../docs/12-solidcore-bugs.md#vertex-box-band), even when the diagonal distance exceeds one resolution unit. Other bodies use the accuracy-expanded B-rep box independently of point queries. Each supporting halfspace bounds signed distance below. The farthest box separation bounds it above. Directed interval arithmetic permits exterior pruning even if inversion fails. Bounds can straddle zero throughout a cavity or the interior. No numerical closest point is used as a certificate.

Positive clearance expands the keep-out. `Registry::inside_keepout` uses only conservative intervals. Contact or overlapping error bands produce `Unknown`. Positive values at a few sample points cannot establish global clearance.

## Previewing Boolean creases

For a display mesh with indexed Boolean creases, call
`Solid::preview_creases_with_budget` with a registry, padded domain, mesh
settings, budget and cancellation token. It lowers the expression into
scalar supports and clips those supports together. The method can refuse
coincident patches, oversized decompositions and singular samples. It
returns the same unresolved cell diagnostics as a preview. It does not
authorize conversion to a body. The regular `preview_with_budget` remains
available for general fields.

This call always fits the mesh to the zero surfaces. Even the mesh before
the fit can cross itself at the scale of its coordinates' rounding, and the
fit can add a crossing where walls are much thinner than a cell. If you need
clearance, check the unresolved cells and require `Mesh::self_contact` to
answer clear. Its answer can itself be unresolved, which is no clearance.

## Bounds over a cell

Use `BrepSolid::cell_report(cell, &mut budget, &stop)` to spend additional
work on a local `Aabb`. The closed signed `range` is in mm, negative inside.
A zero crossing alone does not establish contact. The field graph and
`distance_range_with` keep their usual one-unit native enclosure.

Registration rejects unproved procedural trims. A spherical trim without
the [point query's domain proof](#undecided-distances) disables local
refinement. The cell report then uses only the broad body box, expanded
to include the entire sphere. This costs one unit and gives no separable
padding.

`padding` is the largest one-sided margin used by an analytic bound that
tightened the range. This is the resolution for recognized primitives or
the resolution plus recorded rim accuracy for a retained patch or edge.
`None` means only already-expanded boxes supplied the bounds. Intersection
can clip either end, so never subtract the margin from the result.

Choose a stopping rule that accounts for this margin and a minimum cell
size. For a plane normal to a cube's diagonal the signed support distance
already spans the diagonal. Padding both ends can keep the range wider
than the diagonal at **every** subdivision depth.

On a general body, the report intersects the default enclosure with
independent bounds on the stored geometry. It excludes source-file,
recognition and placement differences.

- Each face box also encloses its edges and their end vertices, including
  their own accuracy records. The farthest separation from each face or
  vertex box bounds the distance magnitude above. The least gap over all
  face boxes bounds it below. If every point can reach infinity along a
  common coordinate direction without meeting a face box, the entire cell
  is outside.
- For up to four faces with the smallest box gaps below the current upper
  bound on magnitude, the query tries to prove that every orthogonal foot
  survives trimming. It uses the actual span vectors of oblique planes.
  A circular cylinder requires a signed coordinate frame. A full turn
  requires proof that no trim cuts the open strip of heights in question.
  A partial turn uses the cylinder's rational arc parameters.
- A retained patch bounds the magnitude above. If every rival is farther
  from the cell than the centre is from the patch, the centre's normal
  segment is clear. Paths to that segment within the cell can cross only
  the retained surface. Its outward orientation gives the sign on each
  side. A rival can reduce the magnitude elsewhere but cannot take it
  below the least distance to that support on the cell.
- For a missing projection, admitted feet on straight and circular edges
  can still improve the upper bound.
- If the sign remains open and every face box has a positive gap, the
  entire cell lies in one region. A definite region classification at the
  centre gives its sign. An inconclusive classification leaves the range
  open. No numerical distance at the centre serves as an endpoint.

Recognized primitives and snapshots without complete face boxes keep
the original enclosure. Otherwise the caller pays one unit per face
box and vertex, then one per attempted face and per rim use on that face.
An unproved projection adds one more unit per use for the edge search.
Classifying the centre costs one unit plus the classifier's metered work.
Cancellation, exhaustion and numerical failure discard the report.

Run `cargo test --locked -p scx-hybrid --lib native::tests::cells -- --nocapture`
to reproduce the [drilled plate check](src/native/tests/cells.rs). It
checks 27 locations per cube against the dimensions of a plate with
64 through bores and counts widths no greater than the cube diagonal.

## Comparing a distance with a radius

`BrepSolid::distance_threshold_at(p, radius, budget, stop)` asks whether the
signed distance to the registered solid is greater than a nonnegative
radius in local millimetres. `Threshold::Farther` means strict separation.
`Within` includes a centre in material and equality. `Undecided` means the
comparison was inconclusive. Numerical nearest points never set a bound.

The initial unit includes a check against the outer box. A general
body compares its face boxes to r in one walk. Skip a subtree as soon
as its gap exceeds r. A box wholly within the ball proves `Within` and
ends the walk. When a sphere or cylinder box overlaps the ball, the
distance to the full supporting surface can still rule out contact.
This also requires clearance from the boxes of every edge and both
of its endpoints. If the centre is inside the outer box, ask the
classifier once. A centre in material gives `Within`. An outside
centre and a strict gap to every face give `Farther`. A missing proof
leaves `Undecided`. A primitive uses its own point bounds.

Charge one unit per visited face box or node, one per edge use tested
on a round face, one to request classification when needed, and the
classifier's own work. A missing box or an unverified sphere trim
leaves the comparison undecided. The caller
accounts for import and placement error separately.

Run `cargo test --locked -p scx-hybrid --lib threshold -- --nocapture`
to check a primitive, corner ties, early termination, a spherical
pocket and drilled plates. The comparison settles 369 of 512 probes
against the known geometry of the 64 mm plate. Across four plates
and four radii it preserves all the decisions from the point bounds
and settles seven more probes on bore axes. The wall lies one
millimetre from the axis even when its box contains the entire ball.

| Plate side (mm) | Point bounds work | Comparison work |
| ---: | ---: | ---: |
| 32 | 12,006 | 2,814 |
| 64 | 30,640 | 5,278 |
| 128 | 50,373 | 7,912 |
| 256 | 82,307 | 10,681 |

The result can cost more than a direct bounds comparison, especially
where the bounds use a short linear scan. Work counts are not timings.

## Undecided distances

The snapshot checks all spherical trims once for point queries.
For a meridian in the sphere's half-turn parameter, latitude varies
linearly with the curve parameter. The kernel's `UseGeom::stays`
compares both endpoint angles at the poles. It distinguishes a trim
ending at a pole from a small overrun that rounds to the same angle.
For other curves, `UseGeom::overrun` can subdivide the curve to prove
that it stays inside. Some tilted spheres carry a collapsed pole edge
just beyond the chart. Only for such an edge do we check a continuation
strip up to eight binary64 epsilons wide in the unit latitude parameter.
Its entire image at every longitude must fit inside the original surface
box before growth for accuracy or resolution. A meridian crossing the
pole without that collapsed edge remains unproved.

When the check is inconclusive, registration keeps the snapshot
with spatial and cell bounds grown to cover the complete sphere,
including rim accuracy and resolution. These broad bounds cannot
justify a particular witness or sign. A point query then charges
one unit. `distance_at` returns `Answer::Undecided`. Both `closest_with`
and `query` return `Error::Unknown`. The two distance reports,
`projection_at` and `normal_with` return `Error::Unsupported` before
searching for a face. Exhaustion and cancellation remain errors.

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
For a coincident face, a second inversion suggests a parameter. If the
trim test proves it lies inside, the surface box at that one parameter
also bounds the magnitude above. Add the face's own accuracy and the
body's resolution to its radius. This does not settle the sign.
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
tree nodes) costs one more unit, as does each rim use of a face named by
`Nearest`. A face named by `Sign` adds the cost of one face inversion and
one unit for the surface enclosure when the parameter is inside. When the nearest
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

## Nearest features and signed gradients

Use `BrepSolid::projection_at` to ask for a numerical signed distance,
one attaining point and its supporting face. Replaying that face can
identify the face interior, edge or vertex. Without an exact match to the
stored point, `feature` is `None` and the signed distance, point and face
remain available. The kernel's ordering picks a representative at a tie.

For a unique closest point q away from the surface, the gradient with
respect to the query p is (p − q) / |p − q| outside the body and its
negative in material. Both point toward increasing signed distance.
The projection reports one of three outcomes for this derivative.

- `Direction` requires an interior foot on a plane, cylinder or sphere,
  a query away from the axis or centre when relevant, and separation
  from all other faces by their boxes or complete supporting surfaces.
- `Competing` names a different face with a distinct point at the same
  numerical distance within the coincidence zone. It is evidence of a
  possible tie. The query stops at the first such competitor even if
  there are more, as at the centre of a cube.
- `Unresolved` retains the signed projection without claiming a
  derivative. This includes a selected edge, vertex or spline, which
  can have a unique closest point even when these tests cannot prove it.

An unresolved minimum or sign gives `Answer::Undecided` for the whole
projection. A primitive scalar may be known even when a particular
witness cannot be established. For instance, a cylinder axis can have
an entire circle of nearest points.

The existing primitive normal path is unchanged. For other bodies
`normal_with` now attempts this search and yields `Unknown` without a
usable direction. The derivative search can revisit every competing
face. Each face, rim use and kernel operation draws on the caller's
budget. A limit or cancellation leaves no partial projection. The
scalar-only path does not pay these additional costs.

These are numerical samples on the registered geometry. Neither
uniqueness nor the result of a finite-difference check supplies a
clearance bound.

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

After binding a solid to the registry, use
`plan.values_at(&points, &mut budget, &stop)` for a set of STEP probes.
A point in the coincidence band can be undecided while its neighbors
still report signed values. [The flange example](examples/field_flange.rs)
compares these results with independent kernel membership checks after
STEP reimport. For spatial gradients, `plan.samples_at` keeps the value
even when the normal is ambiguous. See the [typed batch contract](../scx-field-eval/README.md#batches-with-undecided-points).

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
topology remains accessible via `registry.brep`. Union, intersection and
difference compose signed fields and create no new faces or trim curves.
Use `ray::Ray::isolate` for conservative crossing candidates on a finite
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
subtracting a scalar level. `clearance_lower_bound` can recognise an
untransformed cut and propagate the guarantee through later Boolean
operations. For the direct motor saddle, a nonpositive result requires
both inclusion in the stock and distance to the registered motor at
least equal to the requested gap. The demo checks that this implication
survives reopening. See [the proof assumptions](../scx-field-eval/proofs/README.md).
An empty part can also satisfy it. Establish material, frame, correct
registration, import accuracy and geometric tolerances separately.

### A bracket after a cylinder edit

Run `cargo run --locked -p scx-hybrid --example bracket_rebind` on the CPU.
This [#172 fixture](https://github.com/tangency-labs/scx/issues/172#issuecomment-8115978547)
reopens the graph and binds a fresh B-rep cylinder spanning z = −20 to
20 mm. The 32 × 28 × 10 mm stock is centred on the cylinder, so the wall
of its through hole is 15 mm or more from either end plane.

| State | Cylinder radius (mm) | Opening radius (mm) | Ideal radial gap (mm) |
| --- | ---: | ---: | ---: |
| Reopened | 10.00 | 10.25 | 0.25 |
| Fixed opening after edit | 10.10 | 10.25 | 0.15 |
| Saved offset rebound to the new revision | 10.10 | 10.35 | 0.25 |

The symbolic bound holds throughout the ideal cut. Along positive X at
z = 0, field intervals prove that material remains 0.0005 mm beyond the
opening and is absent the same distance inside it. This brackets the
clearance to within 0.001 mm for this fixture. Changing the revision
invalidates binding, clearance and preview generation for the saved graph. A translated cut
also loses the original frame's symbolic proof.

The example measures the nearest point on the triangle section at z = 0
at two mesh resolutions. It checks those gaps within 0.01 mm. This checks
one slice only. A closed preview can still hide crossings or intersect
itself. As a separate control, an inscribed regular polygon of radius
10.25 mm misses that allowance with 71 sides and meets it with 72.

For an optional GPU check, use a new graph path and the Python environment
in [scx-field-gpu](../scx-field-gpu/README.md). On Windows add `.exe`
to the preview executable.

```sh
cargo run --locked -p scx-hybrid --example bracket_rebind -- target/bracket.scfg
cargo build --locked -p scx-field-gpu --example preview
python3 -B crates/scx-hybrid/examples/verify_bracket.py target/debug/examples/preview target/bracket.scfg
```

The GPU cannot bind an external body. The exported display graph uses an
analytic radial cut for the original opening. On the CPU, 256 × 256
section samples at 0.15 mm spacing must agree with the B-rep graph in
sign and within 10⁻¹⁰ mm in value. The GPU script checks signs against
the formula and times sampling with transfer and readback. Subtract the
2²³ mm origin before packing local coordinates. Rounding the two world
coordinates first loses the distinction between the bore and the wall.

### Kernel query types

`BrepSolid::closest` and `closest_with` take a kernel `Point3`. The witness
retains its source entity, a `Point3` and a `Length`. Inspect `exact` before
using its distance as a numerical minimum. An upper estimate alone cannot
establish clearance. For a signed result use `distance_at`, which can return
`Answer::Undecided`. Box callers can use `Aabb::from_points` and `corners`.
The plain field arrays remain available for packed evaluation.

## A ball moving along a segment or polyline

`sweep::BallSweep::new(from, to, radius)` represents the full closed capsule
in local millimetres. Include the desired allowance in the radius. A fixed
ball has identical endpoints. The two checks use no centreline samples.

- `against_field` uses the existing metered interference traversal. It can
  establish separation or strict overlap, or return indeterminate evidence.
  The field must enclose a stable negative-inside expression. Multiplying
  that expression by a positive scalar preserves the material. Comparing
  the scaled value with a tool radius could miss a collision.
- `against_brep` requires a validated bounded solid and one centre endpoint
  strictly outside its enclosing box. The capsule is connected. To reach
  material from that endpoint it must meet a boundary face. For each face
  we exclude its expanded box or subdivide the trim cover and exclude all
  retained surface boxes, allowing for resolution and rim accuracy. The
  face's edges and vertices are excluded apart, each by its own accuracy,
  since a valid body's may stand a little off the face. A
  spline trim past the usable domain, an unavailable exterior anchor or an
  unresolved box prevents a separation claim. On a procedural face only the
  expanded box is used, after checking the trims stay within bounded
  parameter directions. A box still in reach leaves that face unresolved.
  A spherical trim enclosure can run past a pole. When that cannot be
  ruled out, only a box mapping a full turn and both poles may exclude
  the face.
- `BallSweep::path_against_brep` accepts at least two points, one radius
  and one unchanged solid. A vertex outside the box anywhere in the list
  anchors every connected move. Adjacent capsules share their endpoint
  ball. This lets the middle moves stay entirely inside the body box, as
  in a pocket. A path wholly inside the box still needs exterior evidence.
  `Unresolved` names the first unexcluded face in ID order on the first
  unresolved move. It gives neither the nearest face nor a contact witness.

For a spatial box with centre c and enclosing radius r, distance to the
closed segment at any point of the box lies within r of that distance at c.
The implementation widens an interval for the latter and also uses axis
gaps to the segment's coordinate hull. Both checks require strict separation.
Each B-rep face has a cap of 8,192 UV cells and 16 subdivisions in depth.
The shared caller budget and cancellation flag apply throughout.

The STEP regression passes through the bounding box of a rational saddle
without touching the solid. Lowering that move so the middle passes through
material prevents exclusion, even though the endpoints are outside.
In a separate STEP check, centre an 8 mm thick square plate on the origin,
with n × n centred through bores on 10 mm pitch, diameter 5 mm, and side
10n mm for n = 4, 8 and 12. Move along each bore axis from z = −8 to 8 mm.
All 224 moves at radius 2.25 mm returned `Separated`. All 448 at radii
2.5 and 2.75 mm returned `Unresolved`, which cannot distinguish a collision
from tangency or insufficient evidence.

The `sweep_brep` tests build one such plate. In that 5 mm bore the
2.25 mm ball clears the connected moves from z = −8 to −1 mm, then to
(x, z) = (0.125, 1) mm, then to (0, 8) mm, all at y = 0. A repeated point
at z = −1 mm checks a stationary ball. The four moves use 13,057 units,
including the vertex checks. Moving the middle point out to x = 0.5 mm
prevents separation. Other tests cover a ring with conical and toroidal
walls, an elliptical profile revolved into a procedural wall, and a
STEP-imported sealed cavity.

These checks address one spherical volume, straight segments and a fixed
target. Tool shanks, holders, fixtures, positioning errors and machine
motion require separate models.

## A ball cover under a continuous rigid motion

`sweep::motion::BallPath` checks a nonempty list of `ToolBall`s fixed in
the tool frame against one field or validated B-rep in the part frame.
The caller supplies a stable `Motion`. Its origin and rotation may vary
independently. A point domain checks a single pose. Over every requested
closed interval, `rates` must bound displacement of the origin in mm and
relative rotation in radians per parameter unit, including roll. Endpoint
differences can miss reversals. The caller also owns tool coverage, units,
allowances and the error bounds on each returned pose.

At each split, the two new midpoint poses must agree with the parent's
rates. The search checks the change in origin and each rotation column
over the actual difference in parameter, allowing for both poses' errors.
A strict contradiction returns `Error::Invalid`. This check can catch
wrong units at visited poses. It cannot verify the rates between them.

Let R be the distance from the tool origin to a ball's centre, r its radius,
and h the farther endpoint's distance in parameter from the computed
midpoint. With rates v and w, the centre moves by at most
`v h + R min(2, w h)` from its true midpoint location. The first term
bounds translation. A unit vector's chord is at most both the angle and
two. Rotation about the ball's own centre does not change it.

The computed centre can differ from that location by at most e, the sum
of the origin error, R times the basis operator error and the transform's
rounding error. `Pose::enclosing` derives the first two bounds from supplied
intervals for the true origin and all three true rotation columns. The
calculation rounds the enclosing radius `r + e + v h + R min(2, w h)`
outward. The ball of radius `r − e`, rounded down when positive, lies
inside the true ball at the midpoint.

- `against_field` tests the enclosing ball for separation and the smaller
  ball for strict overlap. It never interprets a field level as distance.
- `against_brep` excludes faces and their rims from the enclosing ball.
  It checks edges and vertices against their own accuracy records. Each
  ball needs one exterior point on its path. A ball reaching beyond the
  body box can supply it. A signed distance lower bound at the nominal
  centre can also establish an exterior point or exclude the whole ball
  when it exceeds the enclosing radius.
- When a face resists exclusion, `distance_bounds_at` can still prove
  overlap. The same check runs once at the end for each boundary-free
  ball lacking an anchor. Registration checks the trim domains once.
  It rejects unproved procedural trims. An unproved spherical trim
  disables the point fallback, preserving the original reason for an
  unresolved span. The shared budget pays for point bounds and any
  classification, alongside the sweep's own face exclusions.
- A signed distance upper bound strictly below the contracted radius
  `r − e > 0` at the nominal centre proves the true ball at the midpoint
  contains material. This includes some cases with the centre outside.
  Equality stays unresolved. `Overlap.witness` holds a common interior
  box or point when one is known. An upper bound of zero proves overlap
  here but gives no strict interior point, so the witness can be `None`.
- The search bisects unresolved time intervals in breadth-first order.
  Caps on spans and spatial work can leave `Unresolved`. The shared budget
  pays one unit per pose and rate call, child pose comparison, ball
  placement and final anchor check, plus callback and target work.
  Exhaustion or cancellation aborts the query. An overlap identifies
  one witness pose. Contact may be earlier.
  The cover may overlap in space the physical tool does not occupy.
  A machine check requires the rest of the assembly and its errors too.

The example moves a curved tool-origin path with changing yaw and tilt.
Three balls of radius 1.25 mm at local z = 0, 2 and 4 mm cover a cylinder
of radius 0.75 mm between the end centres. Run it against the field alone
by omitting the STEP argument, or compare the same flange dimensions
with the body written by `field_flange` at a fresh file path.

```sh
cargo run -p scx-hybrid --example field_flange -- target/flange.step
cargo run -p scx-hybrid --example tool_motion -- target/flange.step
```

| Target | Lateral shift | Evidence | Spans | Work units |
| --- | ---: | --- | ---: | ---: |
| Field | 0 mm | Separated through the 16 mm bore | 7 | 241,185 |
| STEP | 0 mm | Separated | 7 | 20,045 |
| Field | 10 mm | Overlap of ball 0 at t = 0.5 | 1 | 24,341 |
| STEP | 10 mm | Overlap of ball 0 at t = 0.5, no common point located | 1 | 11,147 |

The motion tests also include a rolling offset ball. Both endpoints and
the midpoint are clear, but at t = 0.25 a strict overlap is found. The
STEP saddle regression checks two balls independently. The first is
outside the body box. The second lies wholly in material between two
rational caps and proves overlap even though no boundary crosses it.

### Moving rotor after a revision change

The [CPU regression](tests/motion_rebind.rs) uses a synthetic lower saddle
at y = −2.7 mm. The synthetic housing stays fixed. A cylinder of radius 4.25 mm
turns about a Y axis 0.20 mm below the centre of a 4.50 mm opening. The
test reads the offset and radius from the registered cylinder. Its inscribed
ball has the same disk at the section plane. The saddle has constant cross
section through that plane, so this disk decides contact for this fixture.

With 0.10 mm eccentricity, the gap at 0, π and 2π is about 0.026393 mm.
A single time span leaves the turn unresolved. Subdivision finds a strict
overlap at π/2, where the bottom of the rotor reaches z = −4.55 mm.
The test checks a point from the witness against both solids and brackets
the rotor boundary within 0.0005 mm on each side.

Keep the source graph with a cached motion report. Check that it still
binds before using the report. Rebinding to a centred rotor invalidates
the old hit and leaves 0.05 mm clearance throughout the turn. Restoring
the eccentric rotor as a third revision invalidates the clearance. The
first revision stays stale even though its geometry matches the third.

```sh
cargo test -p scx-hybrid --test motion_rebind
```

## From a field back to a body

Use `solid.native_body(&registry, &doc, &mut budget, &stop)` to replay material
operations. The supported leaves are boxes, spheres, raw B-reps at the same
resolution and the exact expression patterns produced by the builder for a
Z cylinder or ring torus at the origin. A cylinder uses `radial(x,y)` minus a
positive constant, then `extrude(section,z,half_length)`. Union, intersection
and difference use the native Boolean. Inspect the returned step reports and
the checked body's volume interval. The resulting topology is regularised
at document resolution. Placements, arbitrary offsets and unrecognised
expressions are refused. No conversion silently substitutes a display mesh.

To continue modelling on the result, use a new ID or a fresh revision.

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

See the [report on the round trip](../../docs/research/113-field-body-round-trip.md)
and the [tests](tests/body.rs) for worked examples. Keep the original SCXF and source revisions.

### Try the STEP round trip

Run `cargo run -p scx-hybrid --example field_flange -- flange.step` with
a new output path. Omit the path for a check without writing. The example
builds a 56 mm flange with a 30 mm hub, 16 mm bore and four 5 mm bolt holes
on a 30 mm square. It reopens the field definition, builds the native body,
exports AP242, imports the text into a new body and binds that body in the
field registry. It checks membership at 13 points before creating the file.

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
A shared grid does not show that the graphs stay apart.
For a tapered layer between xy and xy/2 run
`cargo run -p scx-hybrid --example quilt_solid -- taper.step z --taper`
and `python crates/scx-hybrid/examples/verify_solid.py taper.step --taper --gmsh`.

To take the fitted caps back into a self-contained scalar graph, run
`cargo run -p scx-hybrid --example quilt_solid -- --scfg layer.scfg layer.step z --layer`.
Both paths must be new. The example reopens the STEP solid before
building the graph. Use `Graph::from_bytes` and `Evaluator::new(&graph, None)`
to evaluate it independently. Negative means inside. For distances
use the native body. `quilt::graph_between_caps` requires full, strictly
ordered, uniformly knotted biquadratic supports on a common rectangle.
It accepts roundoff from halving the grid and returns the maximum height
error beside the graph. Keep `CapField::height_error` separately from the
SCFG bytes. For a sign on the original supports, the graph's interval
must lie above that error or below its negative. Unequally spaced grids
remain unsupported.
It assumes the four side walls and cannot recover trims or holes.
See [note 114](../../docs/research/114-graph-quilt.md) for the construction
and the four-file-pair check with Open CASCADE.

The converter groups identical pairs of control heights when that
reduces graph size. Symmetry leaves only 170 or 171 distinct pairs in
the four Z examples. On their 18 × 18 grid, grouping fits the 2,048-node
GPU preview limit with at most 192 pairs. With 193 to 266 it still saves
nodes but exceeds the limit. With more pairs the converter keeps the
2,420-node row graph and the preview refuses it.
To compare preview samples with the binary64 reader, see note 114.

## Probe and edit a STEP solid

The `step_field` example binds the original solid as an external field
node. A probe attempts a numerical signed distance. If inversion is
undecided, `BrepSolid::classify_at` can still establish membership.
If a spherical trim has no proved cover, classification returns
`Error::Unsupported`. Both the probe and the cut readback stop there.
A cut takes a centre inside material and a positive radius, subtracts a
sphere node, replays the expression with native Booleans, reimports the
STEP text and checks that the centre is in a void before creating a file.

Run from the repository root with fresh output paths. Coordinates and
radii are in millimetres.

```sh
cargo run -p scx-hybrid --example field_flange -- flange.step
cargo run -p scx-hybrid --example step_field -- flange.step probe 18.4 2.5 2
cargo run -p scx-hybrid --example step_field -- flange.step cut 18 2 3 2.5 recess.step
cargo run -p scx-hybrid --example step_field -- recess.step probe 18.4 2.5 2
cargo run -p scx-hybrid --example step_field -- flange.step cut 18 2 0 1.5 cavity.step
cargo test -p scx-hybrid --example step_field
```

The example expects a geometrically valid single solid with identity
placement and clean import findings. It rejects skipped bodies, sheets and
multiple instances. Both the input and the reopened cut must pass without
parser or import warnings. These can indicate that the reader substituted
a length unit or omitted a placement. A native Boolean can refuse a cut
at kernel resolution. Output contains the rebuilt shape only. Product
structure, metadata, feature history and the field graph are not carried
through STEP. Keep the source file for future field evaluation.

For batches of existing STEP files, the [signed-distance benchmark](examples/step_corpus.md)
records preparation failures, undecided probes, per-query work and timing.
It also includes four dimensioned plate cases with an independent distance check.
