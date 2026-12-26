# 115. Distance to a trimmed surface after a field edit

## What is missing after a rim search

A closest-point query on a face first inverts the supporting surface.
When the foot lands in a removed region, the kernel compares the boundary
edges, including ends. Another interior minimum on the retained patch
could be nearer. An upper estimate alone cannot establish a signed
distance to the body.

For example, take z = (2x − 1)² extruded along y on the unit square.
A query at (0.48, 0.5, 0.75) sees two local minima. A rectangular hole can
remove the left minimum while a point at x = 0.9 on the right remains
within 0.5 mm. A test in `scx-bodyq` exercises both a small exclusion
radius and a radius that admits the surviving minimum.

## Sufficient test

`scx_bodyq::excludes_interior_minimum` asks whether every interior minimum
is strictly beyond a supplied radius. It leaves boundary distances to the
caller. The native field adapter uses it only after an exterior foot and
a completed rim search. Its radius includes the upper distance to the
selected witness, the coincidence zone and the recorded rim accuracy.

For a point p and a differentiable surface S, both partial derivatives
of squared distance must vanish at an interior minimum. Dividing by two
gives (S − p) · Sᵤ and (S − p) · Sᵥ. A closed UV cell is resolved if any
one of these tests succeeds.

- An interval lower bound on distance exceeds the radius.
- Either derivative interval excludes zero.
- The entire cell is proved outside by the face's pcurve enclosures.

A centre sample cannot stand in for the last test. Subdivide unresolved
cells into four closed children and require all children to resolve.
The point and first derivatives come from `Surface::jet1_over`.
`Face::cell_sides` shares trim enclosures within the query.

For a clamped nonperiodic spline the initial cells are all nonempty knot
span pairs. The trim cover must fit the domain. The proof refuses internal
knot multiplicity at least the degree, since a crease may minimise distance
without either one-sided derivative vanishing. The degree limit is three.
For a sphere the initial cell is the face's UV cover in a bounded longitude
window. On a coordinate axis through the centre the only possible interior
minimum is the nearer pole. Strict exclusion of that latitude by the cover
also suffices. A point at the centre is not an axial shortcut.

The caller pays for the visit, uses, spline breakpoints, visited cells and
uses for trim checks. Exhaustion and cancellation propagate. Missing
evidence, a stalled split, depth 16 or the 8192-cell cap can leave an
inconclusive result. This is a sufficient exclusion of competitors under
the kernel's surface, trim and numerical edge-query contracts. It supplies
neither a new foot nor a certificate of the STEP reader's accuracy.

## Cross-stack check

The experiment combines the graph solid from #508 and the STEP edit
example from #504. Neither example is needed to run the unit tests.

```sh
cargo run -p scx-hybrid --example quilt_solid -- saddle.step
cargo run -p scx-hybrid --example step_field -- saddle.step cut 1.5 1.5 2.2 0.2 pocket.step
cargo run -p scx-hybrid --example step_field -- pocket.step probe 1.5 1.5 2.325
```

On the centreline x = y = 1.5 mm the opening crosses a biquadratic
spline above z = 0. These probes were undecided before the interior check.

| z (mm) | signed distance (mm) | independent STEP distance (mm) | nearest feature |
| ---: | ---: | ---: | --- |
| 2.225 | 0.176526514074 | 0.176526514074 | rim |
| 2.325 | 0.091148512101 | 0.091148512101 | rim |
| 2.425 | 0.073642739050 | 0.073642739050 | retained spline |

The independent reading takes the minimum over the seven trimmed faces
with Gmsh 5.0.0's Open CASCADE distance query and reads membership
separately. In the middle row the uncut saddle foot would give just
0.031733393 mm. Using it after the cut would underestimate the distance by
about 0.0594 mm. For the ideal graph z = xy the upper rim on this axis's
positive diagonal satisfies 2(t − 1.5)² + (t² − 2.2)² = 0.2². The largest
height is about 2.389258727 mm, giving 0.091160947 mm at z = 2.325.
Agreement with the exchanged surface and agreement with the ideal graph
are separate checks.

## Retained endpoint at the south pole

The two remaining axial queries on the opening, z = 2.025 and 2.125 mm,
exercise a different case. The meridian in the reopened STEP body runs
from parameter zero at the south pole to its intersection with the spline.
A supporting-sphere lower bound computed from the stored 2.2 mm centre
and 0.2 mm radius can round below the numerical distance to the stored
2.0 mm pole. The open-arc test deliberately excludes endpoints.

A separate zero-endpoint check requires a signed coordinate frame, the
query on the positive local x ray, an actual endpoint at zero and a
numerical inversion to that same parameter and point. The adapter requires
the stored vertex to equal the circle point and neither the edge nor
vertex to have an extra accuracy record. The rim search already compared
that vertex. A slightly tilted ray, a missing arc or a trim starting even
one representable step beyond zero does not qualify.

The two signed distances were +0.025 and +0.125 mm rounded. In a combined
test of the graph, enclosed cavity and open pocket, all 75 centreline
queries returned signed distances (z = 0.025 + 0.1i mm, i = 0 through 24).
The largest discrepancy from the corresponding ideal construction was
0.000089871 mm rounded up. A separate 256-point Halton sequence (bases
2, 3, 5 starting at index 1) in [1.2, 1.8]² × [1.9, 2.5] mm around the
opening also returned 256 signed distances. Gmsh 5.0.0 gave the same signs
and distances within 1e-15 mm for these 331 probes on the same STEP
geometry. This observed agreement on one machine is not a tolerance
guarantee for other models, readers or builds.

## A witness on the supporting plane of a control hull

The stationary test requires an exterior foot. A different, sufficient
condition also works when inversion puts the foot near a trim. Suppose
the numerical search found the boundary witness w for query p and has
compared the rim candidates. For a polynomial spline, test every control
point c against the plane through w normal to p − w. Require
(c − w) · (p − w) ≤ 0. On the natural parameter domain the basis functions
are nonnegative and sum to one. The inequality therefore holds for every
point s on the surface, including any retained interior minimum. Expanding
|s − p|² gives |w − p|² + |s − w|² − 2(s − w) · (p − w) ≥ |w − p|².
This does not prove uniqueness or improve the accuracy of the witness.

`scx_num::predicates::angle_dot_sign` tests this sign on the stored
coordinates. If p − w forms exactly, the existing vector predicate
suffices. Otherwise both differences enter expansion arithmetic.
For w = (1, 0, 0), c = (2, 1, 0), p = (t, 1, 0) the exact dot product
is t. Taking t as the least positive subnormal and subtracting first
in floating point gives a false tie. The regression checks both signs.

Both the control hull and the stationary check on splines require the
entire trim to stay in the natural domain. Use `Face::net_reach` since
`uv_cover` can clip a loop at an open knot end. A flat net ending at
u = 1 − 1e-6 with its original trim at 1 can have an interior minimum
at 1 − 5e-7. Searching only the natural spans misses that point.

The hull test charges work for each
control visited. It skips rational nets because the stored Cartesian
points and weighted coordinates may be rounded separately. Failure of
this test leaves the previous distance checks in place.

## Through-opening experiment

**Measured across drafts.** The two caps from #513 are z = xy and
z = xy − 0.75 mm on [1, 2]². Reopen the STEP layer and use the #504
`step_field` example to subtract a sphere of radius 0.24 mm centred at
(1.5, 1.5, 1.875) mm. Both curved faces are trimmed by the cut. The
reopened solid has seven faces and the centre changes from material to
void. A separate Gmsh 5.0.0 import gave 0.750029883 and 0.700699078 mm³
before and after, rounded. The two boundary triangulations were each
connected, had opposite directed incidences, one cycle per vertex link
and Euler characteristics 2 and 0 respectively. All 21,152 and 20,753
tetrahedra respectively had positive minimum Jacobian determinant.
These are exchange and mesh observations, not a general Boolean proof.

The wall query (0.75, 1.5, 1.25) has the numerical witness
(1, 1.5, 1.25). One supporting spline foot is near the trim. Both files
previously returned an undecided signed distance there. The control hull
test resolves both to +0.25 mm. For each solid, probe this wall, the cut
centre and 256 Halton points (bases 2, 3, 5 from index 1) in
[1.2, 1.8]² × [1.575, 2.175] mm. All 516 signed distances agreed with
independent OCC membership and minimum distance over the exchanged
faces to within 1e-15 mm in this run. The previous 331 signed values
were unchanged. The other drafts supply these experimental inputs only.
