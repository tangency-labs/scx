# From a field to a continuous NURBS sheet

Prototype for #175 and #172, stacked on the axis-regularity work in #486.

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
under 0.000192 mm. The two construction stages consumed 176,800 work units.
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

## Limits

This is an open sheet. A closed solid would require chart selection, trim
and seam correspondence, and a separate global topology check. The method
can refuse a valid graph if monotonicity, strict cap signs, representable
brackets or the requested tolerance cannot be established. A three-layer
field with opposite cap signs is a regression case. Other tests exercise
unequal spacing on a cubic graph, negative orientation, limits and cancellation.
