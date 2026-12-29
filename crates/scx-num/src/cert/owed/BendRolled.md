The corner of a round along a rim that bends tighter than the round (row `PF11513`,
`scx_blend::bend_corner`): the bend's least radius and the circles that touch the rim on both
sides of it are found at samples of the rim's curvature and by bisection, the wall is read square to the cap
at samples, and the corner's faces are fits read only between their points. Under `Proofs::Sample` alone;
under any other the rim is refused as the trace refuses it (`TraceError::TooTight`). The pin has no such
corner: it refuses the size.
Twin: scx-blend::tight_bend::a_rim_past_its_bend_is_refused_proving
Owed: that the curvature has the one maximum on the run, the circles enclosed, the wall proved
square to the cap, and a bound on each face's distance from the rolled ball.
