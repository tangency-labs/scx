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
caller. The native field adapter uses it after a completed rim search
for an exterior foot or a spline foot in the trim coincidence band.
Its radius includes the upper distance to the
selected witness, the coincidence zone and the recorded rim accuracy.

For a point p and a differentiable surface S, both partial derivatives
of squared distance must vanish at an interior minimum. Dividing by two
gives (S − p) · Sᵤ and (S − p) · Sᵥ. A closed UV cell is resolved if any
one of these tests succeeds.

- An interval lower bound on distance exceeds the radius.
- Either derivative interval excludes zero and the crease check below passes.
- The entire cell is proved outside by the face's pcurve enclosures.

A centre sample cannot stand in for the last test. Subdivide unresolved
cells into four closed children and require all children to resolve.
Inside the domain the point and first derivatives come from `Surface::jet1_over`.
`Face::cell_sides` shares trim enclosures within the query.

For a clamped spline the initial cells are all nonempty knot span pairs.
Along a periodic direction whose domain is exactly [0, period] the trim cover
may reach into the copy on either side, (−period, 2 period). A cell is then
outside the trim only when each of its copies that meets the cover is. The two
ends of a periodic net agree only to a tolerance, so at a cell on the cut the
slope across the cut excludes nothing, and the other direction still may. The
distance bracket reads neither a periodic net nor a cover past the domain. Degrees through seven in
each direction fit the stack tables for interval partials. Reject a copy
carrying a different surface's formula, and internal multiplicity above
the degree. A knot of multiplicity equal to the degree keeps the surface
continuous but may give a crease.

Where `Face::net_reach` extends past an open end, add the interval
beyond that knot to the grid. This includes corners past both ends, and
the cells beside an open end of a net that is periodic the other way.
Read the end polynomial with `partials_over_continued` on each such
cell and any adjoining strip used for a crease check. The end knot
itself introduces no crease. A clipped trim test cannot discard these
cells, so only distance and slope checks can resolve them.

At a retained local minimum on such a knot the one-sided derivatives of
squared distance in that direction must satisfy D₋ ≤ 0 ≤ D₊. If a cell's
slope is strictly positive, descent is toward its lower end. A crease
at its upper end cannot hold a minimum because D₋ is positive there.
At a lower crease check that the adjoining slope is also strictly
positive. Reverse the ends and signs for a strictly negative slope.
A range containing zero cannot exclude a minimum in this direction.

The neighbouring strip extends one representable step across the knot.
No further knot can lie strictly inside it. Along a transverse crease
the two pieces agree on the same curve, so the tangential derivative
agrees too. This holds separately for each one-sided derivative at a
crossing. The cell therefore needs at most three pieces, its own and
one per direction. Only the original cell enters the trim test. Each
jet piece costs ⌈((p + 1)(q + 1))² / 256⌉ units, the Bernstein pair count
in multiples of a bicubic piece, rounded up.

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

One sufficient condition needs no subdivision. Suppose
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

The control hull and the separate distance bracket require the
entire trim to stay in the natural domain. Use `Face::net_reach` since
`uv_cover` can clip a loop at an open knot end. A flat net ending at
u = 1 − 1e-6 with its original trim at 1 can have an interior minimum
at 1 − 5e-7. The stationary check retains it on the extra cell.

The hull test charges work for each
control visited. A failed support test leaves the other checks in place.

### Positive weights and a shared rim

A rational spline stores Cartesian controls P and numerators H with
positive weights r. The two representations can round separately.
Check every P as above and additionally charge and test every H with
`scx_num::predicates::homogeneous_angle_dot_sign`. The condition is
(H − r w) · (p − w) ≤ 0. Dividing by positive r gives the same
half-space test for H/r. The normalized products of the basis functions
and weights are nonnegative and sum to one throughout the domain.

The predicate retains the exact products and differences. With w.x
equal to binary64 0.1 and p.x = 0, the control H.x = 1 with r = 10 lies
strictly on the query side when all other coordinates tie. Both ordinary
division by 10 and ordinary multiplication of w.x by 10 hide this.

For a planar wall sharing a rim with the cap, apply the same inequality
to the plane origin and require p − w to be exactly orthogonal to both
stored parametric directions. The inequality then holds for every point
of the plane, including equality at the shared rim.

When the query is inside the solid its wall witness can fail to separate
the cap controls. A spline foot classified `Near` has already caused the
edge search to run. In this case use the stationary test over all retained
cells, including the possible interior foot near the trim. Every cell must
resolve. A failed proof or an ambiguous sign can still give `Unknown`.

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

## Weighted STEP checks

The regression in `crates/scx-hybrid/tests/rational.rs` reads a six-face
STEP solid. Both caps have 3 × 3 biquadratic nets with P sampled at
x,y ∈ {1, 1.5, 2} from xy and xy − 0.75. Each centre weight is 1.5 and
the perimeter weights are 1. The changed interior is rational. The four
wall boundaries remain straight. At (1.5, 1.03125, 1.25) the wall is
0.03125 mm away on the material side. The upper cap foot is near its
trim and the stationary test excludes a closer cap point.

A second experiment changes only the two 18 × 18 cap weight grids of
the #513 layer before the through cut. For zero-based i,j use
1 + i(17 − i)j(17 − j)/32768. Remove the original validation properties
after changing the surfaces.

For each layer probe both (a ± g,t,at − d) and its x,y swap. Take a = 1
or 2, move outwards by g ∈ {1/32, 1/4}, use t = 1 + k/8 for k = 1…7
and d = j/8 for j = 1…5. The small layer adds two rim probes at
(0.75, 1.5, z) for z = 0.75 and 1.5. Also take Halton triples (u,v,h)
in bases 2, 3 and 5 from index 1. Use x = 0.875 + 1.25u,
y = 0.875 + 1.25v and z = xy − 1 + 1.25h. All lengths are in mm.

| Net | Wall and rim | Halton | Answered on #514 | Answered here |
| --- | ---: | ---: | ---: | ---: |
| 3 × 3 | 282 | 1024 | 567 | 1305 |
| 18 × 18 | 280 | 256 | 162 | 536 |

Both builds used the same metered native query with 50 million units per
point. All 729 earlier answers were bitwise unchanged. All 562 wall and
rim distances equalled g exactly. A separate Open CASCADE import through
CadQuery 2.6.1 and OCP 7.8.1.1 checked membership and minimum distance
over the faces. All 1841 returned signs agreed and the maximum absolute
difference was below 1.12e-15 mm. The remaining point on the small layer
was classified on the lower cap with a nonzero numerical gap. The adapter
declined to assign a sign. These are sample comparisons on two solids.
The results supply no general error bound for signed distance or toolpaths.

## Cost of the extra checks

These counts are budget units consumed by the same runs, including
undecided queries. Percentile 95 uses nearest rank.

| Net | Build | Total | Median | P95 | Maximum |
| --- | --- | ---: | ---: | ---: | ---: |
| 18 × 18 | #514 | 404467 | 756 | 990 | 1258 |
| 18 × 18 | with this check | 758634 | 1443.5 | 2295 | 2436 |
| 3 × 3 | #514 | 664318 | 399 | 1153 | 1939 |
| 3 × 3 | with this check | 815896 | 509 | 1355 | 2240 |

Each of the 729 previously answered points used exactly its earlier
budget. On the larger net all 354167 additional units went to the 374
new answers. Filtering the logged completed answers by cost gives the
following counts for that net. This estimates how many answers fit each
allowance. It does not measure the time to stop an exhausted query.

| Units per query | #514 | With this check |
| ---: | ---: | ---: |
| 512 | 41 | 41 |
| 1024 | 158 | 160 |
| 1536 | 162 | 328 |
| 2048 | 162 | 415 |
| 2500 | 162 | 536 |

The separate five-face test in `tests/rational_rim.rs` has a quarter
ellipse, an oblique wall and planar caps. At (7/4, 0, 1) the rim is
1/4 mm away. The nearer wall gives signed distance −√2/8 mm. This
case needs the stationary check when inversion lands near the trim.
The examples still assume a correct nearest point on each rim edge.

## Full knot multiplicity and higher degrees

The test in `scx-hybrid/tests/rational.rs` changes the two caps of the
rational saddle to degree one in u, with a knot at 1/2. It reuses the
nets, weights and perimeter. The signed distance at (1.5, 1.03125, 1.25)
is still exactly −1/32 mm. The body-query tests also cover a V-shaped
crease, a crossing of two rational creases and a degree (7, 2) peak, each
with and without a hole over the closest point.

On the unit square with z = |2u − 1| the point (1/2, 1/2, 2) sees a
ridge in squared distance at u = 1/2. A joined slope range over both
sides contains zero. With a 2.5 mm radius the previous check at
`1460d1048` stayed inconclusive after 174 units. The directional test
excludes both spans in 12 units, also with u and v exchanged.
The same surface viewed from (1/2, 1/2, −1/8) still retains the trough
minimum unless the hole removes it. On a flat degree-one unit square
with eight equal spans per axis, query (−1, −1, 1) and radius 4 mm, the
cost of exclusion falls from 507 to 143 units. Both versions spend
23 on setup. The old one reads 484 pieces and the new one reads 64
cells and 56 neighbouring strips.

A separate experiment compared signed queries against 41ae8df60. For
four more saddle variants take degree (p, 2), m equal clamped spans in u
with internal multiplicity p, and one span in v. In both caps use rows
i = 0…mp and columns j = 0…2. Set x = 1 + i/(mp), y = 1 + j/2 and z = xy
on top, xy − 3/4 below. The weight is 1.5 at (⌊mp/2⌋, 1) and 1 elsewhere.
The other STEP entities are unchanged.

For each STEP solid take 128 Halton triples (bases 2, 3, 5 from index 1),
centre each coordinate by subtracting 1/2 and map to two sets of queries.
Use the solid's field box expanded about its centre by a factor of 1.2.
Also offset one `span_points` anchor by the centred triple times 0.002
of the longest original box side. Pick the zero-based anchor by the
floor of the same index's base-7 value times the number of anchors.
Allow 50 million units per query. Both runs used the same coordinates.

The first crease implementation (`1460d1048`) joined the slope ranges.
Replaying all 2,304 probes with the directional test preserved every
answer and undecided reason. Work fell for 250 probes and rose for
none. Total work went from 1,657,208 to 1,653,928 units. These counts
measure charged work, without a timing comparison.

| Input | Answered before / 256 | Answered after / 256 | Work before | Work, joined | Work, directional |
| --- | ---: | ---: | ---: | ---: | ---: |
| Degree one test | 177 | 256 | 117035 | 134693 | 134229 |
| p = 2, m = 2 | 182 | 256 | 120687 | 141467 | 140982 |
| p = 4, m = 1 | 182 | 256 | 133899 | 163953 | 163953 |
| p = 7, m = 1 | 182 | 256 | 151411 | 193479 | 193479 |
| p = 7, m = 2 | 182 | 256 | 153711 | 195233 | 193851 |
| AP203 moon_buggy | 148 | 166 | 418112 | 454161 | 453212 |
| AP203 bull | 237 | 237 | 48159 | 48159 | 48159 |
| AP203 filler | 160 | 160 | 143098 | 143098 | 143098 |
| AP203 piston | 140 | 140 | 182965 | 182965 | 182965 |

The last four inputs are from the [STEP Tools AP203 samples](https://www.steptools.com/docs/stpfiles/ap203/index.html),
each named file with extension `.stp`. These counts apply to this branch's
reader and acceptance checks. Every previous answer was unchanged. For
the added answers a separate import with CadQuery 2.6.1 and OCP 7.8.1.1
used the minimum over the faces for magnitude and solid classification
for sign. All signs agreed. The largest signed-distance difference was
below 3.80e−15 mm for the 375 saddle additions and 5.96e−13 mm for the
18 AP203 additions. These samples give no general accuracy guarantee.

## A distance bracket on one trimmed spline

`scx_bodyq::trimmed_spline_distance` takes one finished face, a point, a
cap and a tolerance. If D is the minimum over the image of the closed UV
trim, the bracket encloses min(cap, D). A caller with a proven upper
distance to the rim image can use it as the cap to bracket D. Otherwise
an unchanged cap need not be attained. An improved upper bound comes
with a UV proved inside the trim. The pcurve image and the separate 3D
edges can disagree within the model's recorded accuracy. Sign and any
allowance for edge accuracy remain separate calculations. The scalar
field adapter does not consume this bracket.

The query returns a bracket or a typed error. A negative cap gives
`BodyqRefusal::NegativeCap`. Zero is valid and gives [0, 0] on a supported
face. `BodyqUnsupported::TrimmedSpline` names the face and the first
condition that prevents the search. For example, a degree above seven,
a periodic axis and a trim cover outside the knot domain have separate
reasons. `OutsideDomain` refers to the conservative cover. The trim
itself need not reach every point in that box.

Start with every knot span pair. Discard cells proved outside the trim
and cells whose lower bound meets or exceeds the incumbent. Order the
rest by lower bound, breaking ties in visit order. For squared distance
F = ‖S − p‖², a box B with midpoint m has two enclosures.

- Evaluate F on the interval point enclosure S(B).
- Evaluate F(m) + ∇F(B) · (B − m) in outward intervals. The segment from
  m to each UV stays in one closed span. The mean-value bound needs
  continuity at the ends and the derivative inside this span. It tightens
  quadratically near a smooth stationary point.

Take the greater distance lower bound. Midpoints and local projections
from the first two levels may improve the incumbent after checking trim
membership and enclosing the point evaluation. If the midpoint is closer
but rejected, probe one cell across each side for a retained witness.
Otherwise the queue can spend its entire budget approaching a hole from
the discarded side while ignoring a nearby retained point. All these
probes affect only the upper bound.

Every unvisited candidate remains covered by a queued cell. The
`termination` field reports `Converged` for an empty queue or when the
outward width meets the requested tolerance. Otherwise the search retains
the least queued lower bound capped at the incumbent. It reports
`DepthLimit` at depth 32, `CellLimit` with fewer than four visits left of
8192 or `Stalled` if the next split has no representable interior midpoint.
These intervals can exceed the requested width. Caller cancellation and
budget exhaustion propagate as errors.

For S = (x, y, (2x − 1)²) on the unit square and p = (61/128, 1/2, 89/128)
write F* for F at (7/8, 1/2). Then

    F − F* = (y − 1/2)² + (8x − 7)²(16x − 3)(16x − 1)/1024.

The second term can be negative only on 1/16 < x < 3/16 and is at least
−49/1024 there. Removing the open rectangle (1/32, 1/4) × (1/4, 3/4)
therefore leaves the unique minimum at (7/8, 1/2). The untrimmed foot at
x ≈ 0.119862 is gone. With cap 0.5 mm and tolerance 1e−8 mm the test used
7328 units and returned a bracket within [0.41998999229, 0.41999000175]
mm containing 17√10/128. With cap 0.4 mm it returned [0.4, 0.4] and no
witness. A separate test puts the minimum on a hole rim.

On the AP203 moon_buggy input above, take each NURBS face's UV cover
centre followed by the first 127 Halton pairs (bases 2, 3) in the cover.
Keep the first eight UVs classified inside with a unit normal available,
taking the span above a knot. Offset each surface point ±0.01 mm along
that normal. With cap 1 mm, tolerance 1e−6 mm and a million units per
query, 176 of 240 probes on 15 faces returned `Converged` with a retained
witness. Of those, 144 involved full-multiplicity rational knots. All 64
remaining probes reported `OutsideDomain` on four faces, including the
degree (7, 2) face. The median and maximum work over the 176 answers
were 2078 and 4794 units. The nearest distance to the entire independently
imported skin in Open CASCADE lay in each returned bracket and differed
from 0.01 mm by less than 5.60e−13 mm. The whole-skin comparison checks
consistency. On other inputs another face may be nearer.
