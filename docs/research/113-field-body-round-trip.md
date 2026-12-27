# 113. Moving between field definitions and native bodies

Prototype, 2026-12-24 (PR #493). All coordinates and distances are in mm.

## What the conversion means

**Read.** A regularized Boolean on solids constructs a material boundary. A scalar expression can also vanish on isolated points, contacts or sheets. Replaying a recognized expression in the kernel recovers its solid interpretation at the document resolution. It cannot reproduce every scalar value. A trim shared by two faces must be a single edge with an appropriate use on each face. The native Boolean already computes and imprints those sections. No separate stitching tolerance is introduced.

**Read.** A preview can be converted into a body with a two-sided distance proof against its triangles. This says nothing on its own about omitted field features. For an immutable bounded extraction let M be the triangle surface, F the zero set, D the extraction domain and B the reconstructed boundary. Given an upper bound d for both distances between M and B, the triangle inequality gives

- sup over B of distance to F ≤ d + mesh_to_surface_bound,
- sup over F intersect D of distance to B ≤ surface_to_mesh_bound + d.

The addition is rounded up. The fit request reserves the larger extraction term and rounds the remaining allowance down. The second inequality only covers the supplied domain. Both inequalities require the signed-distance and enclosure assumptions of `scx_field_mesh::BoundedMesh`. Neither proves equal topology. Subsequent Booleans require their own analysis, especially near tangencies.

## Shared geometry

**Read.** The mesh fit and the shell oracle both use `scx_algo::geom::triangle`.
The distance calculation starts from the supplied coordinates. Forming
`Ivl::from(x - y)` would drop the residual of a rounded subtraction. For
example, 2⁵⁴ − 1 lies between two consecutive binary64 numbers.
`scx_num::interval::Ivl::difference` keeps both endpoints in that case and
keeps a point interval when subtraction is exact. The minimum over faces
takes the minimum of each endpoint independently.

The faceted reconstruction and the oracle share a positive X ray classifier.
It checks exact boundary membership first, including triangles parallel to the
ray. The projected query then moves by (ε, ε²) symbolically. In a tie the two
coefficients of the determinant select a side without a numerical tolerance.
Reconstruction counts oriented crossings. The oracle uses parity. A possible
nearest-face tie loses the normal even when the signed interval is usable.

`scx_mesh::TriMesh::sample_shell` assumes a nondegenerate embedded boundary
with material winding. The hybrid adapter audits its single shell once,
binds a revision and applies the scalar width limit. For a cell it expands
the signed interval using `Extent3d::radius_upper` about the actual floating
sample point. Halving the mathematical diagonal can understate that radius
when the midpoint rounds to an endpoint.

## Reproduction and results

**Measured.** Run `cargo test -p scx-algo --lib geom::triangle` and
`cargo test -p scx-mesh --lib query::tests`. At each of 243 points above,
on and below a 2 mm square, both diagonal splits enclosed the analytic
distance with interval width below 10⁻¹⁰ mm. A tetrahedral cavity in a
second tetrahedron gave −0.25 mm on the material side and +0.25 mm in
the void, with both normals directed into the cavity. This last check uses
the mesh API directly. The field registration still accepts one shell.

**Measured.** Run `cargo test -p scx-hybrid --test body -- --nocapture` and `cargo test -p scx-hybrid --test triangle`. The measurements below used the default document and the unoptimized Windows build on Rust 1.100.0. Work counts are deterministic budget units for the named path. They do not measure time. The counts include exact closed-soup import and the current main's fin handling. The embedded-shell path preserves first occurrence order and charges corners, edge and fan ordering, and the manifold audit to the same caller budget.

| Case | Observed result | Work |
| --- | --- | --- |
| Reopen a box minus a registered radius-1 cylinder, then replay | 7 faces and 15 edges. Four off-seam samples agree in sign after binding the result as a fresh revision. Two additional seam-aligned probes classify correctly but returned undecided nearest distances. | 3,149 through the native check |
| Fit a scalar stock preview, then drill it with a radius-0.25 expression | 12 input triangles. The result has 7 faces, one inward cylindrical wall and 15 edges with two uses each. All 210 independent membership probes agree with the field away from its boundary. | 13,916 through the field probes, excluding independent classification |
| Fit a through-cut preview at 0.01 allowance | 128 triangles, 10 faces, extrusion. Proven upper bound 0.008358 against the mesh, rounded up here. | 12,162 after extraction |
| Unit sphere at extraction tolerance 2.88 over [−1.5,1.5]³ | A closed cube, with mesh fit below 2 × 10⁻¹³. The point (0.7,0.7,0.7) is inside the cube and outside the sphere. A total allowance of 0.01 is refused. At allowance 4 the two field bounds are at most 0.733 and 2.599 respectively. | See the regression for both requests |

**Measured.** The separate `field_flange` example combines field cylinders with four native cutting tools. AP242 export and reimport gave one body, 12 faces and 24 edges. Its 13 membership probes agreed with the original field and all 13 signed samples resolved on the reimported body. The file contained seven cylindrical supports. Two exports were byte-identical.

**Measured independently.** Gmsh 5.0.0 imported the STEP file as one volume bounded by 8 cylindrical and 4 planar faces (the hub occupies two faces of one support). It agreed on the 13 probes. The volume 22,525.219326238825 mm³ differs from π × (8 × (28² − 8² − 4 × 2.5²) + 10 × (15² − 8²)) by less than 10⁻⁷ mm³. With vertex size 2 mm the default three-dimensional mesh had 15,064 volume elements. This measures one example. Element count may vary with mesher settings.

The mesh oracle treats each input triangle as source geometry. Its tests include a concave shell, a through-hole, a shared-edge ray, an oblique face translated by 2⁴⁰, stale revisions and finite work limits. Each query visits at most one pass over the faces. No speed claim is made for that scan.

## Indexed shell queries

**Read.** `ShellIndex` owns an immutable mesh and builds the existing SCX
box tree above 32 faces. `BoxTree::visit_pruned` orders siblings by a hint and
checks each child when entered. Only the order uses rounded point distances.
A box remains eligible if the positive X ray could meet it, including equality
at each projected edge. A second reason to keep a box is a possible nearest
point. A single axis gap rounded down must strictly exceed the best distance
upper bound before a box can be excluded on distance. Equality retains ties.
Both exclusions are required to prune. In particular, a point just inside
the left wall of a cube still needs the far right wall for its sign.

**Measured.** Run `cargo test -p scx-hybrid --test triangle -- --nocapture`.
The 896-triangle unit cube used 247,812 scan units and 28,729 index units
across 343 queries. All signed intervals and optional normals agreed with the
scan, and every interval enclosed the analytic distance. The scan charges
each visited triangle and can finish early on the boundary. The index charges
each node and item box tested, including a rejected box. These are work counts
for queries only. They exclude construction and do not measure elapsed time.
The indexed and direct results also agreed on all 150 probes of a concave
224-triangle shell translated by 2⁴⁰ mm on each axis. The work limit regression
checks success at the measured cost and exhaustion one unit below it.

A skipped face is proved farther than the best upper end. The scan's own enclosure of that
face can still reach lower by rounding, so near a tie the index may give a tighter lower end,
or a normal where the scan gives none. A triangle's distance overflows from about 10¹⁵⁴ mm.
Past 10⁶⁰ mm the index takes the scan, and so refuses where the scan does.

## Indexed native witnesses

**Read.** A finished, immutable `BrepSolid` with more than 16 faces builds
the same SCX box tree when every trimmed face has a conservative box.
Each box joins the face's own box with those of its edges and their end
vertices, each grown by its accuracy record and the model resolution.
A vertex may stand outside its face's own box. A node contains at least one boundary point. Its outward radius
about the query therefore bounds the nearest distance from above. Update
the upper bound on every retained box. Skip a box only when a downward
rounded separating-axis gap strictly exceeds this bound. The gap test is
shared with mesh queries in `scx_num::extent3d::Extent3d::separation_lower`.

Pass retained face IDs through the kernel's canonical order. Accept a
shortlist only when the returned distance and an outward radius to its
witness both clear all the omitted boxes. Retry a missing or insufficient
witness on the complete list with the remaining budget. Propagate kernel
errors. The exactness checks on uncertain witnesses and the solid membership
classifier can still visit the entire body. The tree does not turn a
numerical inversion into a distance certificate.

**Measured.** Run `cargo test -p scx-hybrid --lib indexed -- --nocapture`.
On 16 separated blocks (96 faces), all 180 numerical witnesses, including
their entity IDs and exactness flags, matched the full scan. Work fell from
91,776 to 9,362 units including box visits. The test checks cancellation and
each smaller budget on one point. On eight cylinders, 28 probes gave the
same witnesses or errors and the same signed results or refusals. Both paths
resolved 20 signed distances. These are deterministic work counts for these
fixtures. The threshold is a heuristic. Overlapping boxes can cost more
than a scan and the tree can visit every box.

### Reusing the candidate list for uncertain witnesses

Let U be the final upper bound in the tree walk. Each rejected node had
separation strictly greater than its cutoff at rejection, which was at
least U. Descendant boxes can only have greater or equal separation along
that axis. The distance check for an uncertain witness uses a larger
radius R, the outward-rounded maximum of the returned distance and the
distance to the returned point, plus the coincidence zone. The face
boxes already include the recorded rim accuracy.

If R ≤ U, every omitted face would pass the same strict rejection test
in the verification scan. The winning face came from the retained set.
Visit that set in face ID order so the first inconclusive check or error
still wins. If R is unavailable or exceeds U, scan the full list. A full
retry in the initial search also discards the shortlist.

**Measured.** The test `bore_rims_match_full_verification_and_direct_search`
extrudes a 64 × 64 × 7 mm plate with 64 through holes of radius 1 mm
at 8 mm pitch. Each probe is 1 mm above the top and 0.5 mm from a bore
axis. All 64 initial witnesses needed verification. All final witnesses,
including entity IDs, matched the full search and the distances agreed
with √1.25 mm to within 1e-12 mm.

| Search on 70 faces | Initial work | Verification work | Total |
| --- | ---: | ---: | ---: |
| All faces | 30,976 | 4,864 | 35,840 |
| Indexed search, full verification | 17,054 | 4,864 | 21,918 |
| Indexed search, reuse candidates | 17,054 | 1,376 | 18,430 |

These count charged work units. Sorting retained IDs and looking up
their box positions take time within that work. Membership classification
still uses the complete solid.

Reinserting the first face leaves a gap in the live IDs. On that plate
50 probes at a bore seam and between adjacent bores included one-ulp
and half-zone offsets. Both paths agreed on all witnesses and signed
outcomes, with 26 signed distances and 24 upper estimates that remained
undecided. The tests also check the cutoff at equality and one float
above, cancellation and exhaustion at each verification charge on one rim.

### Scope of spline boxes

The kernel encloses the surface over `Face::uv_box` before adding the
rim accuracy and resolution. A bounded spline axis can clip that UV
box even when the face continues onto the extension of its end piece.
The snapshot checks that the clipped cover from `Face::net_cover_past`
fits the UV box. That call reads `Face::net_reach`, which keeps a cut
where every trim proves it stops at the knot. Otherwise it restores
the uncut side. Multiply the returned travel factor by an upper bound
on the control net diameter, including the homogeneous quotients.
Registration requires a proven bound of at most 1/1024 of the zone
and expands the body and every face box by the largest such bound.
This small allowance keeps the numerical inversion within the existing
resolution policy. It does not certify the inverted point.

The regression replaces the top plane of a unit cube by the same
bilinear surface ending at u = 0.999999. The trim still reaches u = 1.
The ungrown surface box misses the last strip. On this unit plane the
resolution of 0.00001 mm happens to cover that gap. The travel bound
exceeds the allowance, so registration refuses the snapshot. The same
cap ending at u = 1 or one representable step below it is admitted.

### Why retaining an overrun face does not suffice

Run `cargo test -p scx-hybrid --lib keeping_the_overrun_face`. On the
70-face drilled plate above, take s = 2⁻²³ mm and query
(64 − 16s, 32, 7 − 15s). The projection onto the top at z = 7 lies in
the material between the bores and the outer wall. Its distance is 15s.
The wall at x = 64 is the next closest face at 16s. The indexed plate
with a planar top returns the top projection.

Replace the top support by the same bilinear plane (u, v, 7) with its
last u knot at 64 − 32s. The outer trim still reaches 64. The regression
checks that the original projection lies inside that trim and that the
continued surface evaluates there to the original point.

With all 70 face IDs supplied, `scx_bodyq::closest_to_point` returns the
wall at 16s with `exact = true`. Its call through `face_uv` and
`geom::surface_foot` passes the clipped UV box to inversion. The spline
search in `scx_surface::nurbs_invert::nearest` searches the net's natural
domain. It stops at the last knot, giving a top candidate at √481 s
because the horizontal and vertical offsets are 16s and 15s. The
candidate is inside the trim, so the kernel treats that face as solved.
Both true distances lie within the default coincidence zone. This test
checks the unsigned witness independently of sign classification.

Always retaining the face, widening the tree box or scanning every face
would still use that same inversion. The adapter would accept the wall
without a second pass. The continuation here exceeds the travel
allowance, so registration still returns `Unsupported` for this snapshot.

A box is skipped only when its gap clears the bound by more than the rounding of a computed
distance at that place, so a query far from the body ties as the full scan does. A face
left out is not inverted, so it cannot refuse the query either.

A trim may run past the open end of a net. Finishing a body checks at sampled places that it
does so by no more than its recorded accuracy and the zone, and `Face::bounding_box` is grown
by that much. The samples alone cannot bound excursions between them.

## Spherical meridians

**Read.** A numerical inverse on a sphere can land at the periodic seam.
The face classifies that foot as near the rim. The boundary search visits
the seam, but an upper estimate alone cannot rule out a closer point in
the face interior.

Let c and r be the centre and radius of the supporting sphere. At p
different from c its unique nearest point lies on the ray from c to p.
When a circular edge shares that centre and radius, p lies exactly in its
plane and the ray crosses the open arc, the edge attains that same
minimum. No interior point can beat it. This argument applies separately
to each unresolved spherical face. Region classification still determines
the sign and other surfaces can still prevent an answer.

`Circle::covers_radial_foot` checks signed coordinate axes, encloses the
coordinate differences and bounds the angle with interval atan2. It
accepts an angle only when the full enclosure lies strictly between the
trim ends and includes the numerical inversion on the same turn. It tries
the principal interval and the two adjacent turns. An uncertain endpoint,
a tilt, the centre and a box crossing the angle cut decline this evidence.
The hybrid adapter charges for every edge use tested and skips edges with
a recorded accuracy. The witness remains numerical. No whole-sphere
distance is substituted for a point on a removed cap.

**Measured.** The two STEP edits in #504 gave 47 signed distances on 54
local probes before this change. The seven other probes at x = 19, y = 2
lay on the seam of the spherical cutter. All 54 now returned distances,
within 2 × 10⁻¹⁵ mm of the local radial reference. The cavity and recess
respectively used 30 and 24 probes. These points lie nearest the retained
wall. The radial reference is invalid beyond a trimmed cap.

Run `cargo test -p scx-hybrid --test meridian` for the same offsets on
a block with an enclosed void and an open recess after STEP readback.
The library test `clipped_spherical_wall_cannot_supply_its_missing_pole`
also checks the discarded cap. The curve regression checks a subnormal
plane offset, reversed sense and an uncertain trim endpoint.

## Remaining limits

**Inferred.** A freeform field may require fitted patches with a common trim network, independent checks for missing components and an error budget for each patch and seam. This prototype delegates fitting to the existing recognizers and exposes their faceted fallback. Only one embedded outward triangle shell is admitted. The kernel manifold contract checks structure, orientation and nesting. It is not a general intersection audit of every fitted surface pair.
