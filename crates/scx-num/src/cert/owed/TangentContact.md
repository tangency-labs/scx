A traced intersection branch taken by the pin's sampled span test where the two
surfaces touch on it (row `PT13f`): a tangent node, where two branches cross at a
point where the normals agree, or a tangent contact line. Its node is placed by the
field path within the group of saddle squares the rounding leaves (wider than the
coincidence, research 73 §26.2 decision 7), and its samples and span ends whose
normals are parallel are judged by the pin's measure alone (the pin's
`intersect::surface_intersector::test_span_accuracy`: the surface points within the
approximation tolerance of each other and of the curve, and the span's tangent turn
within 20 degrees), as no first-order solve places them. Owed: a certified bound of
the branch at the tangency (the zero set's two branches enclosed through the node, or
the contact line's distance from both surfaces), where no Krawczyk box exists. On a
branch proved a tangency a span end is placed by the contact solve instead of the
crossing solve (row `PF692`, `scx_ssi::general::refit`): the surface points there are
within a sixteenth of the approximation tolerance of each other as computed. The pin
places it by `SurfaceIntersector::refine_point`, a crossing solve taken at ten times
the tolerance on a tangent curve, and judges the span by the same `test_span_accuracy`.
Owed for it: an enclosure of that gap.
A round stated to touch its cone along its rail (row `PF6586`, `scx_boolean`'s
`Fact::TangentAlong`) is not traced: the ball of the round's definition meets the cone at the
rail alone, proved, and the net is read as near that definition as its own sampled distance
says. The pin traces such a pair. Owed for it: the net's certified distance from its
definition.
A round whose march reads its own rollover onto a net just before it ends square at a smooth
vertex (row `PF8645`, `scx_blend`'s `Plan::touch_owed`) touches that net along its rail up to the
end's plane. Owed for it: a proof that the two faces meet nowhere beside the rail.
