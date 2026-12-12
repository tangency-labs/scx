The route of a plain G0 patch (no points, no crown) on a loop off a plane that is not a convex
quadrilateral (rows PF3247/PF3248): `scx_make::stands_as_height_field` decides whether the loop
bounds a height field over its plane, and so whether the patch is the matched fill at G0 (that
height field, the pin's `fill::fill_loop`) or the n-sided patch. The test follows the pin's
`fill::check_projectable` (SolidCraft geometry `crates/geom/src/fill.rs`): at the first
round's stations (16 fitted and 16 checked per side) it refuses a step whose slope
seen along the plane's normal is below the pin's `MIN_STEP_SLOPE`, a turn past the pin's
`FOLD_COS`, and a crossing of the sampled polygon. Nothing between stations is read, so a loop
that turns back or crosses itself between two stations, or steps steeper there, is judged
from its samples. Owed: the projected loop's slope, turn and simplicity proved over whole
spans of each side (an enclosure of the projected tangent's direction per span and an exact
non-crossing test of the projected curves), so the route is decided by the loop, not its
stations. A wrong "height field" is caught downstream (the fill's own stations, the pcurve
writer's certified gap and Full's loop checks); a wrong "not a height field" takes the
n-sided patch the pin would not.
