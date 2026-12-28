# scx-field-mesh

Turns a field from [scx-field](../scx-field/README.md) into triangles, with a report of what the
mesh does and does not show.

## What it handles

- Any field with bounds, inside a box you give.
- Meshes at one cell size, and adaptive meshes with larger triangles where the surface allows.
- A list of the cells that could not be settled.
- For signed-distance fields, bounds on the distance between mesh and surface, both ways.
- Audits of a finished mesh: closed, free of contact with itself, and which way each shell faces.

## Main entry points

- `mesh`, `mesh_refined`, `mesh_adaptive`, `mesh_with_bounds`.
- `mesh_with_budget` and the other `_with_budget` forms, for a shared work limit.
- `panel::preview` for a known grid of straight through-holes.
- `sections::preview` for a tube along a known open path.
- `branch::mesh_with_budget` and `branch::fitted_with_budget`, for Boolean creases on shared vertices.
- `Settings`: the cell size and the cell limit. `Coarsening`: the limits of an adaptive mesh.
- `Mesh`, `AdaptiveMesh`, `BoundedMesh`.
- `Mesh::is_closed_preview`, `Mesh::self_contact`, `Mesh::shell_orientations`.
- `MeshError`.

A mesh made here is for viewing. To get a body from a field, see
[scx-hybrid](../scx-hybrid/README.md).

`examples/mesh_bench.rs` times the extraction, and `examples/audit_obj.rs` audits an OBJ file:

```sh
cargo run --release -p scx-field-mesh --example mesh_bench
```

## How it fits

- Builds on [scx-num](../scx-num/README.md) and [scx-field](../scx-field/README.md).
- Used by [scx-hybrid](../scx-hybrid/README.md).

## Panels with a known layout

Use `panel::preview` when the stock is a rectangular box and each tile in a
uniform grid contains one straight through-hole. Supply the **unpadded**
stock, unlike the padded box of the other meshers, with the axis and
tile counts. Each profile may differ. Every ray from the
tile centre must leave the void once, before the chosen fraction `reach`
of the distance to that tile's edge. Material must continue to the edge.

The sampler bisects each ray on the middle slice. Neighbouring tiles share
corner indices and each rim joins both caps to the bore wall. With `S`
rays per hole (four times `rays_per_quadrant`), a grid of `X` by `Y` tiles
uses `X*Y*(4*S+8) + 4*(X+Y)` triangles. Set `max_triangles` to bound output
size and pass a shared work budget and stop flag.

This preview rejects observed section changes, stock larger than the
plate, voids that reach a tile's edge and folded cap triangles.
Sampling can miss extra crossings, small features and changes between slices.
An empty `unresolved` list here conveys no octree coverage guarantee. Use
the volumetric mesher if the field does not meet the layout assumptions.

## How a mesh is made

Pass a padded domain, maximum cell diagonal (mm), and a node budget to
`mesh`. The octree skips cells whose conservative intervals exclude zero.
Unknown intervals force subdivision. Active leaves share a depth so that
every crossing has four incident cells. The mesher bisects each crossing
once and reuses it across all incident cells. Each contour cycle on a
cell boundary gets its own vertex, fitted to the available tangent planes.
Without normals the fit uses a centroid, which can round sharp edges.

When a face has four crossings, both cells use the field sign at its
center to choose how to pair them. If two separate arcs would join the
same two vertices, the mesher bisects from the face center toward each
opposite-sign corner to give each arc a distinct vertex. This prevents
four triangles from sharing one indexed edge. The field must stay stable
throughout the call. These choices are for display. Cells with disconnected
corner signs remain unresolved, even when all triangle edges pair up.

The tangent planes can put the vertices of two cycles in one cell in
reverse order, so that their fans cross. Two separate tests decide whether
a vertex moves, and with three or four cycles each may be met by a
different neighbour:

- Its order against some other vertex is reversed or tied in projection on
  the line between the centroids of their crossings.
- It is no closer to its own centroid than to some other one.

If both hold, it moves toward its own centroid by 1/8, 1/4 or 1/2 of the
way, the least that ends the second condition, or else all the way. This
is a placement heuristic: the fans can still touch or cross, the move can
itself cause a contact, and an edge can be rounded. The vertex stays in
its leaf. If the field is continuous, some edge of that leaf crosses the
surface, so a point of it is within the leaf's diagonal. For moved vertices
in our sweep of 100,000 fields, the largest absolute field value divided by
the requested tolerance was 0.408, excluding gyroids. That is an
observation, not a bound. Such a cell stays in `unresolved`, so
`self_contact` never reports the mesh as clear. A cell with one cycle keeps
its fit.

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

## Thin annular walls

Use `annular::preview` for a through bore in a Z cylinder or a linear
annular taper described by the literal graph forms in its API. It reads
the wall radii from the graph. A cut that stops inside the cylinder, a
clip that cuts into its side or a graph outside those forms is refused.

Every rim uses the same angles. For a chord on a circle of radius R with
n equal stations the sag is R(1 − cos(π/n)), at most 5R/n². The station
count targets both the requested sag and one sixteenth of the radial
wall at both ends. If both walls meet at one apex, `Preview::pinched`
is true. The two fans there have distinct indices at the same point.
Treat that as self-contact even when the indexed closure check passes.

## Guided tube previews

Use `sections::preview(field, guide, settings, budget, stop)` for a solid
tube with a known open path and flat end caps. Supply a slice of
`scx_num::frame::Frame` in path order, with Z pointing along the path.
X sets the first spoke of each ring. Transport X smoothly so matching
spokes turn less than 90 degrees between stations.

Each cross section must be star-shaped about its frame origin, with
one zero per ray before `sections::Settings::outer_radius`. Choose this
radius outside the local profile and short of any neighbouring turn.
The field supplies each crossing by metered samples. Choose the station
spacing and spoke count to resolve bends and angular features. The
radial tolerance controls only the bisection. At each cap the search
uses the specified inward offset, then places the rim on the cap plane.
The cap fan and the side triangles share the same vertex indices.

The mesher charges one work unit per rim vertex before allocation,
then one per station, sample and triangle, plus the provider's own
charges. It refuses missing brackets, inconsistent cap samples and
local fold evidence, such as a path that bends tighter than its tube.
Failure discards all triangles. These checks can miss extra crossings,
hidden components and self-intersections. No
octree cells are visited, so an empty `unresolved` list says nothing
about field coverage. Audit the resulting mesh independently.

## Boolean creases

With `branch::fitted_with_budget`, three sweeps redistribute vertices along
their patches or creases and project onto up to three active zero surfaces.
Each move stays within 0.45 cell diagonals of the original vertex and
preserves the local orientation relative to the original triangles. A
singular solve or unavailable gradient skips that move. The mesh keeps its
connectivity and unresolved cells. This does not exclude self-intersection
or guarantee error bounds or survival under coordinate rounding. Walls much
thinner than a cell are where the fit can make two surfaces cross. Check
`Mesh::self_contact`, and use `branch::mesh_with_budget` there: it cuts both
walls from the same simplices, which leaves them apart until the gap is near
the rounding of the coordinates.

Use `branch::mesh_with_budget` when the separate scalar fields are available.
Pass the fields in order, plus a postfix program of `branch::Op`. For example,
`[Field(0), Field(1), Difference]` removes the negative part of field 1
from the negative part of field 0. Use the same index each time a field
recurs. The limits are 64 fields and 255 instructions.

Each finest cell uses six tetrahedra. Inside one tetrahedron each field
interpolates linearly. The other fields split its zero polygon into patches.
Only patches across which the Boolean result changes contribute triangles.
The grid corners and vanishing fields identify shared vertices. No distance
threshold merges nearby creases. Exact copies and negations at all four
tetrahedron corners switch sides together when both cross. Other coincident
patches or crossings that round onto endpoints can force a refusal.
Two solids that meet in a plane of the grid are such a case.

Choose the query box with that in mind. With round dimensions and a round,
symmetric box, a crease often runs through a point where the grid already
cuts another surface, equal but for rounding, and the call is refused with
`MeshError::Precision`. Uneven clearances, such as 0.0137 and 0.0219 added to
the two ends, avoid most of these. They do not help where the surfaces
themselves meet in one point or line, such as a cut exactly through an edge.

This path charges for program validation, visits, provider calls, tetrahedra,
cuts, polygon vertices and the indexed link audit. Fields charge their own
queries too. The audit rejects broken fans and open edges. It cannot certify
the interpolant against the original fields. Cells that could not be pruned
but produced no triangles remain unresolved. Inspect those and check
self-contact separately before using the preview.

## Shared work limits

Use `mesh_with_budget`, `mesh_refined_with_budget` or
`mesh_with_bounds_and_budget` with one SCX `Budget` and `Stop` for the
operation. These APIs call only the field's budget-aware query methods.
They charge one unit for each visited cell, extra refinement query,
crossing bisection, saddle center query, shared saddle processing step,
fit iteration and assembled edge ring. Providers
charge their own bounds, samples and gradients to the same counter.
Two-way coverage also charges one unit per link allocation, triangle
check, link traversal, traversed arc and triangle distance enclosure.

`Settings::max_cells` and the refinement query cap still limit traversal
and refinement separately. Reaching the refinement cap leaves uncertain
cells visible. Exhausting the shared counter aborts the operation with
`MeshError::Field(Error::Limit)`. Cancellation returns
`MeshError::Field(Error::Cancelled)`. Neither returns a partial mesh.
Standalone contact and orientation audits retain their own pair limits.

## Helical stations

Use `screw::Screw::preview` for a radial graph about z with known helical
breaks and two flat caps. The caller must know that each section fills every
ray from the axis to one positive radius. Between the caps the field must
be negative before that radius and positive beyond. On a cap, zero is
also allowed inside, so an intersection with an axial slab works. An
annulus or a section with an overhang along a ray is outside this model.

A phase `p` marks the lines
`z = bottom + |pitch| (k + p) + pitch * angle / (2 pi)`, for integer `k`.
Angles increase from +x toward +y. Pass phases in increasing order in
`[0, 1)`. Include the crests, the joins with the root and any intermediate
samples needed on a curved flank. Negative pitch reverses the hand.

Each line crossing an end plane adds an angular station. A crossing at
the bottom and one at the top that differ only by rounding, as when the
length is a whole number of turns on paper, share one. Different phases
on the same cap keep stations of their own. Where rounding of the ends is too coarse for
the spacing of the phases, the preview is refused. Additional
stations limit the angular gap. Each radial bisection uses the field at
the actual height. An unbracketed intersection refuses the preview.
The last sector connects directly to the first by shifting the row index
by one pitch. Both cap fans and the side use the same rim vertices.

The operation charges for phase ordering, traversed rows and strips,
bisection samples and the closure audit. The field charges its own work
to the same budget. The result has no octree cells. Closure and radial
bracket width give no bound on the surface between samples. Use the
separate contact audit when embedding matters.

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

## Variable detail for display

Use `mesh_adaptive_preview` for a lighter display mesh when the field cannot
resolve every cell. Supply the same fine settings and coarsening controls
as below and a positive `Length` for the probe offset. At each proposed
edge contraction, check the field on both sides of each changed triangle
at its center and two incident edge midpoints. If the signs do not bracket
the surface in the outward direction, keep the vertex. Smaller offsets
tend to keep more triangles on curved regions. Keep the offset well below
the thinnest wall and gap: a longer one can step over a neighboring sheet,
and a changed face may then turn or touch. Coarsening can be slower
than fine extraction alone. It reduces display and storage costs.

The preview keeps the original unresolved boxes and checks indexed closure
before and after adaptation. Its displacement bound measures vertex travel
from the fine mesh. It does not bound field error. Sign probes cannot
prove coverage or rule out contacts. Use `mesh_adaptive` for the stricter
contract below. Neither method recovers features missed at the fine scale.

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
incident triangle, including neighbours in a different ancestor. Fine and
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

## Optional mixed-cell screening

Use `mesh_screened_with_budget` to ask for local evidence in addition to
the preview checks. A field opts in through `Field::axis_regular_with`.
The default supplies no evidence and the screen leaves mixed cells
unresolved. The other extraction paths retain their existing behaviour.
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
remaining axis stays on one side of its centre. The evaluator also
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

Keep contact, vertex-link and shell-orientation audits independent. A
successful local screen does not establish homeomorphism of fitted
triangles to the source, nested-shell semantics or coverage outside the
domain. No path here licenses arbitrary solid export.
