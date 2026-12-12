An edge's overlap pieces on a face bridged over a gap below the resolution, decided from
samples (row PF3002, 12-10 sub-resolution ruling (a), (e)): `scx_boolean::contact::ef` measures
the edge's normal distance from the face's surface at the gap's three quarter points and
bridges the gap only where the largest is below the coincidence by more than the rounding of
copies. Between the samples the distance is bounded only by the wide read (the face's box grown
by the coincidence and the rounding, through the least chord speed), so a gap that peaks between
samples at or above the resolution could be bridged, closing a strip ruling (e) keeps. The
bridged edges record the largest sampled gap (`scx_boolean::build::record_bridged`). The pin has
no such measure: it reads the overlap through SMLib's coincidence tolerance.
Owed: a certified supremum of the edge's distance from the surface over the gap: a closed form
for a line or circle against a plane or cylinder (the signed distance is linear, a sinusoid, or
a quadratic in the circle's cosine and sine), a Lipschitz bound from the curve's speed and the
surface's curvature otherwise.
