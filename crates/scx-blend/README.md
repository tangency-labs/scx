# scx-blend

Fillets and chamfers on the edges of a body, and rounds between walls that stand apart.

## What it handles

- Rounds of constant or varying size, rounds held to a chord width, and chamfers by distance.
- Chamfers by a radius, with the same edges as a round of that radius: `Size::Radius` with
  `Section::Chord`.
- Sections that are circular, conic, flat, or smooth in curvature.
- Chains of tangent edges, given as one ask or several, and convex and concave edges together.
- Corners where blends meet: mitres, balls, and setback corners closed by a fill.
- Rails that run off their face onto the next one.
- Constant-radius rounds on straight extruded spline walls where one or both rails
  lie along a smooth division. On rectangular wall patches the rails still end
  at the rims. See the [split ellipse example](tests/smooth_rail.rs).
- Chamfers of a single vertex.

## Main entry points

- `blend`: a body and a list of `BlendAsk`s, each with its edges, a `Size` and a section.
- [`blend_full`](src/full.rs): replaces the middle between two walls with the round of
  the ball that touches all three. Nobody types a size.
  - **Split middle.** For one round with one face per wall, name every patch of a split
    flat middle. A patch away from the others or left beside the round is named in the
    refusal. `MadeFull::between` names the original patch at the wall's edge.
  - **Wedge.** Straight walls that run together may lean at different angles. The ball rolls
    past the ends, and the end planes, square to the middle, cut the cone. `radii` covers
    the centres over the middle, `construction_radii` also those that reach the wall
    contacts at the ends. A tip too narrow is `TooNarrow`, a wall too short `TooShort`.
  - **Curved.** See [below](#contact-on-a-curved-full-round).
- `blend_with`: the same with `BlendOptions`, for setbacks and corner choices.
- [`RimChamfer`](src/rim_chamfer.rs) prepares a complete planar end loop on a
  spline wall, or both ends. Each call to `apply` sets the distance on both
  supports for each loop and reports changes from the last successful body.
  A regular equal-distance chord request can also build one periodic face
  per loop. Its `MadeFace` entries identify all contributing edges.
- `blend_between` fills the gap between two walls named by `BetweenAsk`.
- `blend_open`: leaves the setback corners as holes and returns them.
- `plan` and `classify`: what a blend would do at each corner, without building it.
- `vertex_chamfers`, `corner_cuts`.
- `radius_supported`, `least_round`: whether a radius fits.
- `Blended` and `MadeFace`: which face rounds which edge.
- `InsertError`: refusals, named.

To find or remove fillets that are already on a body, use the `blend` module of
[scx-local](../scx-local/README.md).

## Contact on a curved full round

Give `blend_full` one `FullAsk` with a face on each side and a middle face.
On an open strip with two parallel plane cuts, a translated section on planes
and cylinders can give a cylinder. Circular rims can give a torus. The edge
builder trims the two halves against the original ends. This path requires
one four-sided loop on each support. A contact beyond a cut is measured
on the extended support and is not an extra piece of wall.

Read `BlendedFull.contact_bounds` in side A, side B, middle order. Each
length bounds the absolute difference between the centre's signed distance
to that support and the signed ball radius. The bound covers the chords of
the trace and the centre paths of the actual cylinders or tori returned.
A missing entry (`None` on other construction paths) gives no such number.

For a trace alone, `full_trace::bounded` interpolates centre and radius
linearly between stations. It encloses the radial error over each span
with interval arithmetic, solving for another station if necessary.
For a cylinder the squared radial distance minus the squared target is
quadratic. All three Bernstein coefficients matter, even when both ends
are exact. An unproved contact names the support in `Failure::Unproved`.
This check also works for changing radii. A general varying-radius fitted
surface still needs its own proof and trims. The builder refuses that case.

## A radius that varies along two bosses

Use `blend_between` with a single `BetweenAsk` for the two cylindrical walls.
Set `near` to `None`, the section to `Section::Circle` and the size to
`Size::law` of an `EdgeLaw::new` with `Measure::Radius` and `LawRound::RollingBall`.
The vertex `from` selects one end plane of the overlap. Distance along the parallel
axes from that plane to the ball centre, divided by the common height, gives the
Bernstein parameter. Two to four values specify a linear, quadratic or cubic law.
For example, `8, 8, 10, 10` mm over 30 mm gives 9 mm halfway up and zero slope at
both ends. A constant radius keeps the analytic cylinders. Spline copies of the
bosses are read as their cylinders.

Both rounds use that law. The walls must stand apart and end square to the axes.
At a sloping part of the law the ball touches the round on a tilted circle.
The end planes trim the envelope, so the same polynomial must still give separate,
unfolded rounds a little beyond those cuts. `BetweenError::LawExtent` means that
extension or the fold check failed. `BetweenError::RollsThroughAt` names a height
in the overlap, measured from `from`, where the two rounds leave less than the required
material (eight zones) between them, even at a single height. They need not touch there.
What cuts a wall beside the round is no hindrance: the walls are read under the law's
own contacts, height by height.

## Constant-radius rounds between spline walls

When both sides are NURBS copies of cylindrical bosses, `blend_between` first
proves the cylinder and its normal orientation over each trimmed face. It checks
the edges, keeps each seam in place and uses the straight-boss construction.
The two faces in `MadeBetween::between()` still name the input walls in ask order.

For curved profiles, ask for both rounds with one radius and no near point.
Each side can be one convex polynomial spline extruded straight up from a
common planar floor to its own flat cap at the same height. The profile control
polygons must turn strictly towards the material, advance in opposite directions
and stand apart. Both contacts must lie inside the unsplit rims. A wall that
twists with height, a mixed analytic and spline pair, or an obstruction that
cannot be ruled out is outside this construction.

The two offset crossings in the section give the centres. Each round is a
cylinder. Its two contact lines split the original rims. The floor keeps one
opening around the joined bosses and the two caps become one. For each line
the operation bounds how far the lifts of the edge on the round and wall
stray from the edge in space over its full height. `MadeBetween::contact_bound()`
returns the sums of those bounds in wall order for these extruded profiles.
If refinement cannot prove the contact, `BetweenError::Contact` names the
wall and the required accuracy. A ball that does not reach across the gap is
`BetweenError::TooSmall`. A spent budget and a stop remain distinct.

## How it fits

- Builds on [scx-num](../scx-num/README.md), [scx-nurbs](../scx-nurbs/README.md),
  [scx-algo](../scx-algo/README.md), [scx-nurbs-surface](../scx-nurbs-surface/README.md),
  [scx-curve](../scx-curve/README.md), [scx-surface](../scx-surface/README.md),
  [scx-planar](../scx-planar/README.md), [scx-ssi](../scx-ssi/README.md),
  [scx-brep](../scx-brep/README.md), [scx-mass](../scx-mass/README.md),
  [scx-bodyq](../scx-bodyq/README.md), [scx-check](../scx-check/README.md),
  [scx-stitch](../scx-stitch/README.md), [scx-boolean](../scx-boolean/README.md),
  [scx-make](../scx-make/README.md), [scx-repair](../scx-repair/README.md) and
  [scx-local](../scx-local/README.md).
- Used by [scx-offset](../scx-offset/README.md), [scx-rig](../scx-rig/README.md) and
  [scx-lab](../scx-lab/README.md).

## More

- [Public items](../../docs/api/scx-blend.md). This page is generated and may lag behind the source.
