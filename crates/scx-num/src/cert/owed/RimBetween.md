The curve two faces meet in, written from the faces for a chamfer held from its edge (row
`PF5548`, `scx_surface::blend::rim`): at its places (the edge curve's knots, where it crosses a
line past which a face bends differently, and those put between) it has the faces' own point,
direction and curvature, and it is a quintic from each to the next. Between two places how far it
is from the faces' meeting in position, direction and curvature is measured at five stations of the
span, not bounded: a bend the faces make wholly between two stations is missed. A measured miss of
the aim is kept with the curve (`scx_brep::MeetingOff::missed`), not refused. Every face built from
a run whose spine is such a curve, or runs on along one past a joint, owes this kind
(`scx_blend` trace, `Run::rim`). A face records one kind, the lesser of its debts, so this one is
named only where the face has no other: a link between two planes run on along a bending link's rim,
whose own net is certified. The pin runs its chamfers on the edge's own fitted curve, whose
curvature is further off and is not measured, so the pin method is `none`.
Arms: pending (Prove runs the measured curve too, with the sampled warning).
Owed: a bound of the curve against the faces' meeting all along each span (Krawczyk on the two
faces and the station's plane over the span, with `S(u(t)) - R(t)` and its first two derivatives by
Taylor's formula), row `PF7971`.
