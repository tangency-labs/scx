A net beside a lone convex round (one of its two faces, or the face its edge ends on) proved
neither on nor off the plane its face's own corners span (row `PF7782`; `scx_blend::outline`'s
`keep`, `scx_blend::own_plane::of_net`), where that plane has the round keep the far edge of the
face it runs past: the round that keeps the edge and the round that rolls past it are two bodies.
The control points of the net's spans over the face's box are not all within half the zone
(`Resolution::approx`, 5e-6 at the default zone of 1e-5) of the plane, and no point tried on the face is proved off it. Under `Proofs::Sample` the edge is
kept where every point tried, a grid of 8 by 8 over the face's box less those not proved inside
its loops, is within the same half zone. The bound is of place, not of the net's normals. Under `Proofs::Prove` and `Proofs::Defer` the round rolls
past the edge with the `EdgeRolledPast` warning and owes `NetPlaneUntold`. The pin reads such a
face as a plane by its own test of the surface and rolls past any other.
The same reading decides whether the step face at a round's smooth end lies on the end cap's plane
(row `PF7720`; `scx_blend::insert`'s `untold_steps`), where the face is cut at the round's section
instead of lying twice under the cap: under `Proofs::Sample` by the same points, under
`Proofs::Prove` and `Proofs::Defer` the round is refused as `blend_step_face`.
Arms prove+sample. A decision site (class `decision`): it chooses the body.
Twin: scx-blend::net_walls_sized::a_net_not_told_from_its_plane_is_named_and_owed
Owed: a certified bound of the net from that plane over the trimmed face, its knot spans divided
where their hulls are wider than the net is.
