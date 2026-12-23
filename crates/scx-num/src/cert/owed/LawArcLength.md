A varying round's law read along its edge's arc length (row PF5833, the pin's
`fillet_law::arc_length` of #34847): the law's spine parameter is taken through the map
`u(t)` that runs in proportion to the edge's length, `scx_surface::blend::ArcLengthMap`, a
table of the length and its first two derivatives at nodes along the curve (32 per knot
span), the lengths by 8-point Gauss-Legendre, read between nodes by quintic Hermite
interpolation, each piece halved until its lengths agree to `1e-12` at three points and it is
proved increasing (the pin's `ArcLengthMap::for_edge` and `refine`, which read its slope at
seven points). A span of the parameter too short
to halve is held by an enclosure of its speed. An edge of a chain with no map takes the middle
of a bracket of its length as its share, which moves the other edges' parts of the law: that
estimate is owed here too. Every
geometry read through the map (the station's size, the trace's law range, the breaks of a
law of several pieces) is sampled. Owed: a certified enclosure of the map and its first two
derivatives over every piece, from brackets of the prefix and total lengths on the original
curve (`scx_curve::Curve::length_bracket`, `scx_nurbs::NurbsCurve::length_bracket`) with
outward normalisation, and the law's value, slope and fit bounds widened by the map's error.
