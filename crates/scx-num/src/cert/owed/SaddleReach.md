Where a replacement's traced section misses a known vertex at a saddle junction of two
surfaces, at least one of them a fitted net (`scx_local` replace `saddle_end`, row PF2256; the
pin's `end_on_previous_tangent` in `surface_intersector/p4.rs`, #27200, which ends the trace's
last span on the junction): the edge is ended on the vertex when the miss is within the reach
`r = (sin t + sqrt(sin^2 t + 2 lambda eps)) / lambda`, from the nets' certified fit accuracies
`eps`, the normals' angle `t` and the smaller eigenvalue `lambda` of the separation's Hessian
`II_A - II_B` at the vertex. That Hessian is read at the vertex from the surfaces' exact second
derivatives; the separation's third-order remainder over the disc of radius `r` is not bounded.
Owed: interval bounds of the separation's third derivatives (or its Hessian) over that disc,
as `floor_span` bounds a saddle square's Hessian in the field path, so the reach is proved
(PF2310). Retire with AR-1, which proves on the exact offsets where they meet.
