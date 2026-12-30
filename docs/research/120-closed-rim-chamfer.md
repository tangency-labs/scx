# A closed equal-distance chamfer on a spline end

## What the operation solves

**READ.** D70 and PF1992 require a distance on each surface in every section normal to
the edge. For a varying wedge, holding the ball offsets from one station would change
that distance. Holding the straight-line distance from the edge to a point on a curved
section would do so too.

For a simple planar cap and an adjoining spline wall, a station on the rim has point
`p` and tangent `t`. The plane foot is a translation in the cap, perpendicular to `t`
and toward the material. The wall foot follows the connected section

```text
(S(u,v) - p) · t = 0
```

into the wall until its arc length reaches the same setback. The resulting face joins
these two feet along a line at every station. The seam is at an existing wall panel
boundary. All other wall panel boundaries keep their own endpoints on the contact rails.

## Checks and limits

**READ.** The constructor checks the source rim against the active wall spans, including
the weights of a rational representation, the order of its endpoints and its sense.
For a circular or elliptic boundary the lift must advance on each span and represent
the requested trim. A closed curve with the right endpoints and an extra turn fails.

For each proposed rail span the constructor checks the support gaps, section residuals
and two distances. It bounds the length error of quadrature over the implicit section.
It checks the material side, and projects the ruled strip's Jacobian on the same
direction at both contact rails. This suffices across the strip because that projected
Jacobian is affine along a ruling. The bounds apply to the stored output controls. The
checks repeat after subdivision. A complete body check remains mandatory after sewing.

The prepared path handles one or two entire, oriented loops. Each must have at least two
edges and adjacent four-sided panels of a common spline wall. The end interval of the wall
has to contain the section. A knot where the construction cannot establish continuation,
a reversal of the planar offset or an unresolved bound stops this construction.
This call is explicit. It does not spend the ordinary blend operation’s budget.

## Reproducing the checks

**MEASURED.** The independent circular example has radius 4 and axial length 24.
For the lower rim at distance 0.8 the wall rail is at height 0.8 and the plane rail at
radius 3.2. For both rims at distance 0.6 their respective heights on the wall are
0.6 and 23.4, and both plane rails have radius 3.4. The test checks these values and
the intermediate ruling at 127 parameters per strip, checks the opposite unselected
end, and checks the origins of the new face. Further cases use a curved cubic wall,
changed rational weights, a reversed trim, interrupted construction and subsequent
edits with different widths.

Run `cargo test --release -p scx-blend --lib rim_chamfer`.
