# SCX field meshing

Pass a padded domain, maximum cell diagonal (mm), and a node budget to
`mesh`. The octree skips cells whose conservative intervals exclude zero.
Unknown intervals force subdivision. Active leaves share a depth so that
every crossing has four incident cells. The mesher bisects each crossing
once, reuses it across all incident cells, and fits a constrained vertex to
the available tangent planes. Without normals it uses a centroid, which
can round sharp edges. The field must remain stable throughout the call.

Use `Mesh::is_closed_preview` before displaying a mesh as closed. It rejects
empty data, unresolved cells, invalid indices, degenerate triangles,
inconsistent edge winding, open boundaries and disconnected vertex fans.
If it fails, inspect `unresolved`, refine with a smaller tolerance or pad
the domain for clipped surfaces. A budget failure yields no partial mesh.

Multiple roots per edge, enclosed subcell features, self-intersections and
component orientation still require independent checks. No indexed mesh
audit proves that every field feature was recovered. For a signed distance
provider with conservative bounds, `Mesh::surface_distance_bound` encloses
the maximum distance from any triangle point to the surface by querying
each triangle's enclosing box. This can overestimate the error and cannot
bound the reverse distance. General fields are unsupported for this query.

## Shared work limits

Use `mesh_with_budget`, `mesh_refined_with_budget` or
`mesh_with_bounds_and_budget` with one SCX `Budget` and `Stop` for the
operation. These APIs call only the field's budget-aware query methods.
They charge one unit for each visited cell, extra refinement query,
crossing bisection, fit iteration and assembled edge ring. Providers
charge their own bounds, samples and gradients to the same counter.
Two-way coverage also charges one unit per link allocation, triangle
check, link traversal, traversed arc and triangle distance enclosure.

`Settings::max_cells` and the refinement query cap still limit traversal
and refinement separately. Reaching the refinement cap leaves uncertain
cells visible. Exhausting the shared counter aborts the operation with
`MeshError::Field(Error::Limit)`. Cancellation returns
`MeshError::Field(Error::Cancelled)`. Neither returns a partial mesh.
Standalone contact and orientation audits retain their own pair limits.

## Reproducing the checks

From the workspace root run

```sh
cargo test --locked -p scx-field-mesh -- --nocapture
cargo xtask layers
cargo run --locked --release -p scx-field-mesh --example mesh_bench
```

The benchmark measures extraction including allocation, excluding the
closure and error audits, after one warmup. It reports the median of 11
runs for a sphere of radius 1 mm in a 3 mm cube. The tests separately
report observed maximum vertex error and exercise all eight sharp box
corners, nested shell winding, hidden surfaces and malformed geometry.

On a shared Xeon Platinum 8573C cloud machine with concurrent builds and
Rust 1.100.0, four release invocations gave these ranges of medians.
Contention makes these indicative timings unsuitable as regression gates.

| Cell diagonal limit (mm) | Triangles | Nodes visited | Max measured vertex error (mm) | One-way upper bound rounded up (mm) | Median range (ms) |
| --- | --- | --- | --- | --- | --- |
| 0.36 | 1068 | 1353 | 0.010515 | 0.152742 | 1.84–10.22 |
| 0.18 | 4284 | 5641 | 0.002988 | 0.078394 | 34.97–47.58 |

## Two-way coverage

Use `mesh_with_bounds` for a fresh extraction with both directed bounds.
It requires a stable exact signed-distance definition, conservative intervals,
and IEEE binary64 with gradual underflow. The field-to-mesh direction covers
only the input domain. Every zero inside it must belong to a leaf that escaped
interval pruning. Unresolved cells cause failure. Each remaining leaf has a
vertex checked to lie inside its box and the manifold audit requires triangles
incident on every vertex. The largest outward-rounded leaf diagonal therefore
bounds the distance to a triangle for all such zeros, even hidden ones in a
mixed cell. The opposite direction uses whole-triangle interval enclosures
against the full field. Take the maximum as a Hausdorff upper bound only when
the entire surface is known to lie in the domain. Neither direction proves
topological equivalence. The bounds apply at extraction time. Calling
`BoundedMesh::into_mesh` discards the evidence before allowing edits.

For formulas with repeated coordinates, interval dependency may leave many
uniform-sign cells undecided. `mesh_refined` spends a caller-specified
additional query budget splitting those cells along successive axes, up to
48 bisections along each path. It removes an uncertainty only when the
subcells prove the same strict sign everywhere. Unknown, exhausted and
non-splittable cases remain visible. This step preserves preview triangles.

## Triangle contacts and orientation

`Mesh::self_contact(pair_budget)` uses a deterministic sweep along X.
The budget counts pairs whose closed X intervals overlap. It can be
quadratic for dense data. The sweep needs linear extra storage and sorts
the faces before the budget applies. Exact SCX orientation predicates
test the remaining candidate pairs, including collinear and coplanar
contacts. A common indexed vertex or edge is allowed. Extra contact,
even between adjacent triangles, returns a pair of zero-based face
indices. Treat an exhausted budget, unresolved cells, degenerate triangles
or any query error as insufficient evidence.

`Mesh::shell_orientations(pair_budget)` additionally requires closed links
and computes each connected component's winding from the exact sign of
its signed volume. An inward shell might bound a cavity. Neither this
sign nor a clean contact audit proves shell nesting, correspondence to
field signs or uniqueness of roots on cell edges. Keep solid conversion
disabled without independent evidence for those claims.

For an exported SCX preview with plain positive OBJ triangle indices run
`cargo run --release -p scx-field-mesh --example audit_obj -- preview.obj`.
This reads geometry only. OBJ comments do not reconstruct unresolved
cells or any other source field evidence.

## Adaptive manifold preview

`mesh_adaptive` retains the finest crossing search above and adapts the
surface **bottom up**. It trades extra extraction and audit work for a
smaller mesh. It makes no assumption that equal signs at the corners of
a larger cell exclude a feature inside that cell.

```rust
use scx_field::{Aabb, Sphere};
use scx_field_mesh::{Coarsening, Settings, mesh_adaptive};
use scx_num::{budget::{Budget, Stop}, units::Length};

let field = Sphere { center: [0.; 3], radius: 1. };
let domain = Aabb { min: [-1.5; 3], max: [1.5; 3] };
let fine = Settings { tolerance: 0.36, max_cells: 20_000 };
let options = Coarsening {
    levels: 2,
    max_displacement: Length::from_mm(0.53),
    min_cosine: 0.9,
    refinement_queries: 0,
};
let preview = mesh_adaptive(&field, domain, fine, options,
                            &mut Budget::new(10_000_000), &Stop::new())?;
assert!(preview.mesh().triangles.len() < preview.original_triangles());
# Ok::<(), scx_field_mesh::MeshError>(())
```

At level one, dual vertices in sibling cells can merge along an existing
triangle edge. Higher levels admit edges within successively larger octree
ancestors. A contraction keeps a fitted dual position and updates every
incident triangle, including neighbors in a different ancestor. Fine and
coarse patches share the same vertex indices. Processing order follows
octree traversal, with ties in distance resolved by vertex index.

- A vertex on an original crease stays fixed. The minimum cosine tests
  pairs of unit face normals in its fan, then compares old and new normals
  of changed triangles. These are floating-point quality heuristics.
  Faces with subnormal normal lengths block contraction. At a minimum
  cosine of 1, exact coplanarity is also required for the fan and for
  each changed face, even if a small fold rounds to a cosine of 1.
  Each changed face must also retain winding in the dominant projection
  of its old normal, checked with SCX's exact orientation predicate.
- Both endpoints must satisfy the simplicial link condition. The shared
  link must consist of precisely the two vertices opposite the edge and
  no arc. An edge of a tetrahedron fails the latter test. Each contraction
  therefore preserves the abstract topology of the triangulated surface.
- Both meshes must pass oriented vertex-link and triangle contact audits.
  An unresolved cell or excess contact yields `MeshError::Field(Error::Unknown)`.
  These checks concern the output triangles and the reference triangles.
  They cannot prove root isolation, equivalence with the original field,
  or a collision-free continuous path between the meshes.
- One work counter covers the field, links, contraction candidates, face
  edits and contact sweep including each overlapping X pair. The sweep
  can be quadratic. Its initial face sort runs between cancellation polls.

### Displacement bound

Each representative carries a box containing all original vertices mapped
to it. A merge requires the outward-rounded diagonal of the union box to
fit the requested displacement. The surviving point is itself an original
vertex in the box. For any point on a reference triangle, map the three
vertices to their final representatives and use the same barycentric
weights. The triangle inequality bounds this displacement by the maximum
vertex displacement. Faces that collapse map to edges or vertices on
the remaining complex. Every output face is the image of a reference face,
so the same bound applies in reverse. `displacement_bound()` reports this
upper bound in millimetres under the same arithmetic assumptions as
two-way coverage. It measures change from the reference mesh only.

For a stable signed-distance provider, `mesh_adaptive_with_bounds` also
encloses both directed distances to the field. It checks the final triangle
boxes for the mesh-to-field direction. In the other direction it adds
the displacement bound to the original leaf coverage with outward rounding.
This inherits the domain and interval assumptions of `mesh_with_bounds`.

The example settings above reduce the sphere from 1,068 to 340 triangles.
A centered box with half sizes [0.8, 0.6, 0.4] mm goes from 572 to 212
triangles and retains all eight fitted corners. Reproduce from the root
with `cargo test --locked -p scx-field-mesh --lib adaptive -- --nocapture`.

## Optional mixed-cell screening

Use `mesh_screened_with_budget` to ask for local evidence in addition to
the preview checks. A field opts in through `Field::axis_regular_with`.
The default supplies no evidence and the screen leaves mixed cells
unresolved. The other extraction paths retain their existing behavior.
This is a diagnostic path with no automatic refinement or conversion.

For a mixed cell the screen checks both of the following.

1. The sign, including zeros, agrees throughout the box with a continuous
   function that along each axis is either independent of the coordinate
   or strictly monotone in a fixed direction. This condition concerns the
   whole closed cell. Along any coordinate line, a positive or negative
   pocket cannot be surrounded by the other sign. On an edge there can be
   at most one zero unless the function vanishes along the entire edge.
2. Conservative point enclosures at all eight corners exclude zero and
   agree with the signs used by the mesh. An edge with opposite signs now
   brackets exactly one zero. Matching signs exclude a root.

A sphere qualifies in an octant, including its boundary planes. A box
qualifies when all but at most one slab contain the cell strictly and the
remaining axis stays on one side of its center. The evaluator also
propagates interval partial derivatives for supported scalar arithmetic
and can exclude a competing Boolean branch by sign. A sign reduction never
supplies a derivative to a later arithmetic operation. General transforms,
ambiguous derivatives and unsupported providers can leave many good cells
unresolved. Check revision, work and cancellation errors separately.

For a single axis-aligned segment, `scx_field_eval::isolate_axis_edge`
uses the same contract to return ordered one-root brackets or an explicit
unresolved result. Inconclusive segments split only at a proved nonzero
point. It visits at most 4,096 segments. No partial list survives a failure.
These brackets do not change the positions fitted by the preview.

### Reproduce the missing cavities

Run `cargo test -p scx-field-eval --lib roots::` and
`cargo test -p scx-hybrid --test field_screen`. Start with the unit sphere
in a 3 mm cube at 0.36 mm diagonal tolerance. Subtract a sphere of radius
1/128 mm at (61/64, 0, 0) or (61/64, 1/16, 1/16) mm. The former gives
three roots at x = 121/128, 123/128 and 1 mm on the positive X grid edge.
The latter misses every grid edge. The ordinary preview returns the same
1,068 triangles and vertices as the uncut sphere. Both pass the standalone
contact audit. The additional screen preserves these display triangles
but reports four and one unresolved cells respectively.

Keep contact, vertex-link and shell-orientation audits independent. A
successful local screen does not establish homeomorphism of fitted
triangles to the source, nested-shell semantics or coverage outside the
domain. No path here licenses arbitrary solid export.
