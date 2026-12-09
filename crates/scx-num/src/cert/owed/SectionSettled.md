The nearest points of two surfaces held to a section plane, and their distance
(`scx_bodyq::nearest_in_plane`, the pin's `math::nearest_in_plane` in solidcore-kernel,
#27176): the points are settled by an f64 iteration, each turn sliding a surface's nearest point
along the surface back onto the plane and taking the other surface's nearest point to it, and
the iteration stops when the move is within rounding or when the remaining distance, estimated
from the slower of the last two turns' contraction rates, is within the tolerance. Where a
section's curvature changes along it the two rates are a check, not a proof (the pin's own
words), and the points found are a nearest pair of the iteration, not proved the nearest of
the surfaces. Owed: a certified enclosure of the section's nearest distance (a global
minimisation over both faces' sections, e.g. interval branch and bound on the plane-held
distance), or a proved contraction bound for the surface kinds the iteration is exact on, with
the rest left Unsettled.
