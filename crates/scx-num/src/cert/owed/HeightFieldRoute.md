The route of a plain G0 patch (no points, no crown) on a loop off a plane (rows PF3247/PF3248,
PF9354), other than four convex sides that a Coons patch takes at once (`takes_coons` in
`scx-repair` `patch.rs`: every corner turns the loop's way by more than a degree and every
side is one piece; or one side is estimated to rise between two of the field's first stations
by more than they show, `stations_see`). A cusp counts as a turn for this test. If the loop goes
to Coons, the cusp is refused as `FlatCorner`. `scx_make::stands_as_height_field` decides whether the loop bounds a height
field over its plane, and so whether the patch is the matched fill at G0 (that height field,
the pin's `fill::fill_loop`) or the patch below it: the Coons patch on four sides whose corners
are convex, the n-sided patch on any other loop. The test follows the pin's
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
Coons or n-sided patch the pin would not. The two fills have different shapes on one loop, and
nothing here says a loop keeps its fill when it is resized, moved or a side gains a knot.
`stations_see` is an estimate in rounded arithmetic: it selects a fill and certifies nothing about the
side. The fill made is held to the loop by its own certified gap.
