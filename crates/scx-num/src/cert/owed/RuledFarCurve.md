The far edge of a free ruled strip off a body's edge chain (rows `KC-23`, `PF10352`,
`scx_surfacing::ruled`; the pin's SolidCraft kernel `surface_ruled::followed`): where the
rulings turn freely along the edge (a normal turning along a free-form face, a tangent
continuing a face round a free-form curve) their ends lie on an offset curve with no exact
NURBS form, and the strip's far edge is the least-squares curve through them on the edge's own
basis, the edge taken on more knots until that curve passes within the tolerance (the
approximation tolerance, or a law extension's own) at six places in each span and at every
place the rulings were classified at, both the curve and the edge under it read against the
body's own edge. The strip is exactly the ruled surface between the edge
and that curve. Owed: a certified bound of the distance from the fitted curve to the rulings'
ends over the whole edge, between those places too, or the exact image of the edge where the
rulings make one (an affine map is already taken exactly).
