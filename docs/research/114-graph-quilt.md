# From a field to a continuous NURBS sheet

Prototype for #175 and #172, stacked on the axis-regularity work in #486.

## Coordinate convention

`height_sheet_along` takes a model-space box and a height axis. Read
x, y, z below as local coordinates. For a height axis of X, Y or Z,
`Axis::cyclic_to_last` gives YZX, ZXY or XYZ respectively. These are
even permutations, so triangle winding and cross products retain their
sense without a sign correction. No coordinate arithmetic is needed.
The box of every regularity query, every point query, all mesh vertices
and all surface control points use model coordinates. Brackets, the
closure plane and the coefficients of the reference graph use the local
frame. The default `height_sheet` selects Z.

## What the proof covers

The domain is a closed, axis-aligned box. The field provider must satisfy
the interval and axis-regularity contracts in scx-field. On each full-height
cell a continuous sign representative is strictly monotone or independent
in each coordinate. A change of sign on a vertical corner fibre therefore
forces strict vertical monotonicity. Equal strict signs on each cap's four
corners extend to the whole cap by successive monotonicity. Each vertical
fibre contains exactly one zero.

The resulting height is continuous by uniqueness and compactness, and
monotone in each horizontal coordinate within the cell. Its extrema are at
corners. Uniqueness also identifies the roots along shared edges. We split
entire rows and columns so no T-junctions occur. Projection onto the XY
rectangle gives a homeomorphism for both the zero set and the indexed
triangle graph. The range of the four root brackets bounds their vertical
separation everywhere on each cell.

A clamped biquadratic tensor product with simple internal knots joins the
spans with continuous first derivatives. The two horizontal control sequences
are independent and strictly increasing. Their derivatives are positive
weighted combinations of consecutive differences, so the patch covers
the same rectangle once. For each span take the XY hull of all contributing
controls, including those outside its central four grid cells. Enclose all
root brackets on that rectangle together with all active control heights.
The convex hull property bounds both graphs by this range. The largest
outward-rounded width bounds the two-sided vertical error and hence the
Hausdorff distance. The bound applies to the stored surface before exchange.
It makes no assertion about normals, STEP rounding or downstream meshing.

## Measured on the saddle

Run `cargo test -p scx-hybrid --test quilt -- --nocapture` and
`cargo run -p scx-hybrid --example quilt_step -- saddle.step` with a fresh
output name. The example checks the SCX STEP readback before creating the file.

For z = xy, x and y in [1, 2], z in [0, 5], in millimetres, the run produced
1,089 vertices, 2,048 triangles and 16 by 16 spline spans. At allowances of
0.16 and 0.8 mm the respective upper bounds rounded up were 0.124207 and
0.476685 mm. The largest of 4,225 sampled absolute vertical residuals was
under 0.000192 mm. The two construction stages consumed 177,089 work units
with the source blocks described below.
The test also checks the Euler characteristic, boundary count, directed
incidences and evaluations from both sides of internal knots.

SCX reopened the 25,295-byte file with clean findings, one face and four
edges. Gmsh's Open CASCADE import reported one B-spline face, four edges,
four vertices and zero solids. A 101 by 101 UV grid including the endpoints
had a maximum absolute vertical residual under 0.000194 mm. A 0.04 mm
maximum mesh size produced 3,548 surface elements. These are sample checks.

## Sharper check for a bilinear reference

For any z = a + bx + cy + dxy, the fitted surface has a useful extra
property. Its X controls depend only on the first index and its Y controls
only on the second. With unit weights the tensor-product coefficients of
the reference height evaluated on the same parametrization are exactly
a + bXᵢ + cYⱼ + dXᵢYⱼ. The vertical error is a convex combination of
coefficient differences. `Quilt::bilinear_error` bounds these with outward
intervals and charges once per coefficient. The caller supplies the
reference. Equivalence to the field must be established independently.

**Measured.** At [0, 0, 0, 1] the bound on the saddle is below 0.000266 mm
for the whole stored spline. A separate check of the STEP decimal controls
as exact rationals verified clamping, simple knots, ordered separable XY
controls and all 324 coefficient differences. Their maximum magnitude was
0.000265121459961 mm. This covers the underlying spline in the file.
It does not bound error introduced by a reader or a mesher.

## Closing a graph to a plane

`Quilt::panels_to` adds an explicit boundary condition. Choose a horizontal
plane strictly below all source brackets and control heights for an upward
graph, strictly above them for a downward graph. The bracket extrema cover
the source by the cell proof above. The convex hull property covers every
spline span. This test is sufficient and can conservatively refuse.

Parametrize the enclosed region by (x, y, t) on the footprint times [0, 1].
The height at each point is the linear interpolation from plane to graph.
Strict separation gives a continuous inverse by dividing the height above
the plane by the signed gap. Thus the region is a closed ball. At equal
parameters the height difference between source and fitted regions is at
most the graph bound, including the walls and base. This comparison uses
the same deliberate closure for each graph. It says nothing about the
original field outside its sampled box.

Clamping makes the four outer rows the exact graph boundary curves.
Project the full control net to the plane and use linear interpolation
between each projected row and its original for the walls. Swap UV axes
where needed to orient the shell outward. Every seam then has identical
degree, knots and control positions in the two patches and opposite
traversal. Tests check all twelve pairs, both material directions and a
nonuniform cubic example. The cap is C1 internally. Its perimeter can be
sharp.

### Reproduce the solid and the return to an implicit

```sh
cargo run -p scx-hybrid --example quilt_solid -- saddle-solid.step
python crates/scx-hybrid/examples/verify_solid.py saddle-solid.step --gmsh
```

Use a new output path. Omit `--gmsh` for standard-library Python only.
The example builds six sheets, requires twelve stitch joins without splits
or unresolved edges, checks a manifold solid and repeats the checks after
STEP import. The reopened body becomes a revisioned signed-distance field.
Five probes check both sides, including the curved face. For (1.5,1.5,z)
the nearest interior saddle point has equal x and y here. Subtracting the
stationarity equations gives (x−y)(1+z−xy)=0. The other branch has a
vertical gap of 1 mm, worse than the 0.2 mm vertical candidate. The common
coordinate solves t³+(1−z)t=1.5. The probes compare Euclidean distances
with that solution. They do not equate field residual and distance.

**Measured on the exported saddle.** The unit footprint and the 0.000266 mm
graph bound limit the volume change from the analytic 2.25 mm³ to
0.000266 mm³. The native contract's mass intervals are much wider and
only check consistency. A separate calculation on the STEP decimal
coefficients gives 2.25003316170639 mm³ rounded. Integrate each tensor
basis against dx and dy separately. On each span a quadratic basis times
the linear coordinate derivative is cubic, so Simpson's rule with rational
arithmetic is exact. The checker verifies all six underlying control nets
and knot vectors for this example. That calculation assumes the full
patches, independent of how a reader interprets trim loops.

Gmsh 5.0.0 independently imported one volume, six faces, twelve edges and
eight vertices, with two faces per edge. It reported 2.2500325994148 mm³.
The maximum vertical residual over 10,201 graph samples was 0.000193735 mm
rounded up. A volume mesh had 4,946 tetrahedra with positive Jacobians.
Sampling and meshing are exchange checks only. Counts can vary with mesher.

## Six solid orientations

**Measured.** Repeated the exchange test with each coordinate as height,
including a second field (5 − z) − xy with the closure plane at 5.
Reflection reverses the material side, so every panel swaps its parameter
directions. Each example passed the manifold contract before and after
exchange and five signed probes after import. The rational checker
recovered 2.25003316170639 mm³ for all three original directions and
2.24996675219801 mm³ for the reflected directions, rounded. The fits are
computed independently and bisection need not round symmetrically.

Gmsh 5.0.0 found one volume and two faces per edge in each case, with
positive tetrahedron Jacobians and maximum absolute graph residual below
0.000196 mm across 61,206 samples. These numbers concern the six files.
An asymmetric affine test separately checks the assignment of transverse
coordinates, triangle winding, bracket containment and wall positions.

## A solid between two field graphs

`Quilt::height_gap` uses a pair of opposing sheets with the same height
axis. The transverse control positions must agree exactly. Equal control
counts fix the knot vectors because this constructor only makes clamped,
unit-weight biquadratics with simple internal knots at consecutive integers.
Thus corresponding spans project to identical rectangles, even if the
spacing across the footprint varies.

Two independent enclosures cover the axial gap. For the sources, partition
the footprint at the transverse control coordinates. Each rectangle between
successive controls consists of one or two sampling intervals on each axis.
The hull of the root brackets in that block bounds the source by the cell
proof. Corresponding blocks on the two sheets cover identical rectangles,
even if raw samples inside them differ. Subtract their intervals with
outward rounding. The four blocks per spline span also cover the full
rectangle needed by the single-sheet error calculation above.

For the fitted graphs, the same parameters give the same transverse point.
The difference is therefore a convex combination of corresponding control
height differences. Take the hull of these outward-rounded differences and
the source gap intervals. There is no need to compare a fitted cap against
the opposite source cap. This bounds the gap along the height axis only.

`panels_between` requires that positive lower bound. As in the plane
case, interpolation along each height fibre gives a homeomorphism with
the rectangular box. The change in height between source and fitted
regions at a fixed interpolation fraction is at most the larger of the
two graph bounds. Opposite orientations and the clamped outer rows give
the wall splines with matching boundary curves. The four walls deliberately
crop the material at the footprint. The construction describes the region
between the graphs and makes no assertion about either field beyond its box.

**Measured.** The example uses z = xy and z = xy − 0.75 on the unit
footprint, then repeats with each axis and reflection. The local enclosure
was inside [0.50765, 0.99228] mm in all six cases. In the STEP files,
corresponding height coefficients differ by 0.75 mm to within 0.000366 mm.
The same error bound holds everywhere for the fitted gap by partition of
unity. Rational integration gave 0.750026193757852 and 0.74998969419135 mm³
for the two orientations, rounded. Gmsh 5.0.0 found one volume with
positive tetrahedral Jacobians per file. Across 122,412 graph samples
the largest absolute height residual was below 0.000222 mm.

The example checks signed probes on both sides of both caps after import.
It separately checks the side wall witness. A competing trimmed spline
can leave the latter's signed query undecided on the base distance path.
No sign is assigned to an uncertain minimum. Changing sample grids,
touching or crossing graphs and insufficient separation are refusal cases.

## Refining two different graphs together

Independent fits need not give matching transverse grids.
`height_sheet_pair` makes a single pass over both graphs before it
changes any row or column. A split requested by either graph applies
to both. The proof on a cell is still carried out for each field. In
particular a pass cannot reuse the other field's signs, root brackets
or regularity. Only a complete pass that accepts every cell on both
graphs returns sheets. This gives identical transverse coordinates
before fitting, hence identical transverse controls and knots after
fitting. It implies nothing about relative heights. Two crossing sheets
can pass this step and fail closure.

The cell limit is shared. Each pass of c cells needs 2c remaining visits.
Each output mesh reports only its own count. All field calls use the same
budget. A stop observed when a provider returns inconclusive regularity
now takes precedence over that inconclusive answer, as for signs.

**Measured.** On [1, 2]² with heights from −10 to 10 and tolerance 0.4,
x³ and y³ − 10 independently requested grids of 27 × 33 and 33 × 27.
They could not close directly. Separate sampling took 2,344 cell visits
and 361,834 work units. Joint sampling took 2,728 visits and 416,636 units
on a 33 × 33 grid and the two fitted surfaces closed with paired seams.
Reversing field order gave the same brackets, vertices and triangles
per graph. The original single saddle used 176,800 work units for
sampling and fitting before the block refinement below.

**Tapered STEP example.** The two graphs z = xy and z = xy/2 give an
axial gap xy/2 and ideal volume 1.125 mm³. The original 0.16 mm sampling
allowance put the lower cap coefficient bound above 0.0003 mm. With
0.125 mm the lower cap bound fell below 0.000153 mm. The positive Z run
took 448,804 sampling units on 2,728 cell visits. Across all six
orientations the interval for the gap was inside [0.46524, 2.06208] mm.
The tighter reference check on the exported control nets bounds fitted
gap error everywhere by 5/16384 mm. Rational integration of the STEP
coefficients gave 1.12506644593345 and 1.12493362691667 mm³, rounded.
Gmsh 5.0.0 read one volume per file. All tetrahedron Jacobians were
positive and 122,412 cap probes had maximum residual under 0.000135 mm.

These are measurements of this example. The pair promises only the
`bound` of each sheet, at most the tolerance asked for. The error of a
fit and the gap between two fits have to be asked for each new pair.

## Thinner layers

**Measured.** For xy and xy − 0.25 with sampling allowance 0.16 mm,
subtracting full span enclosures gave a lower endpoint below −0.226 mm.
The block and coefficient checks give a lower endpoint above 0.00762 mm
on exactly the same samples. Sampling and fitting both caps now cost
408,392 work units instead of 407,814. The gap check takes 614 instead of
581. Each 18 × 18 net keeps 289 source intervals instead of 256 span
intervals. The single-sheet fit charges once per added block.

Neither check suffices alone. At gap 0.1 mm the fit coefficients have
positive differences but the source bounds overlap, so the operation
refuses. In the other direction a coarse fit of the graph
0.99 − 0.4(2.1 − x)⁴ goes above z = 1 near x = 1.8. The source stays
strictly below the plane. The coefficient check rejects this crossing.

The STEP example accepts `--layer 0.25` and uses the tighter 0.125 mm
sampling allowance. Across the six directions the exported coefficients
bound fitted gap error by 0.000228 mm. Rational integration gave
0.250014267447922 or 0.249977730628517 mm³, rounded. Gmsh 5.0.0 read
one volume per file, with 1,024 positive-Jacobian tetrahedra each. The
largest residual across 122,412 cap samples was below 0.000135 mm.

## Limits

General closed level sets still require chart selection, trim and seam
correspondence, and a separate global topology check. The method
can refuse a valid graph if monotonicity, strict cap signs, representable
brackets or the requested tolerance cannot be established. A three-layer
field with opposite cap signs is a regression case. Other tests exercise
unequal spacing on a cubic graph, negative orientation, limits and cancellation.
