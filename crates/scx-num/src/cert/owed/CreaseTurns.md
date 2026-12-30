Where the crease of an edge between two faces turns over, from convex to concave
(`scx_bodyq::crease_turns`, row PF2092; the pin's `query::tangent_edge::crease_turns`, not yet a key of the pin ledger): the
sign of `(n_a x n_c) . C'` is read at the middles of its enclosures at 16 points of each piece
between the curve's and the pcurves' knots, counted only where the faces part by more than the
smooth angle, and each change of sign between two counted samples is halved to rounding. Between
the first or last counted sample and an end of the edge that is not counted, the sign at the end is
read too, where it is known apart from rounding and the faces open towards it by more than they are
known to (issue #1378). That the side changes once there and that the faces open all the way are
sampled, at 15 points on each side of the turn: two more changes between two of them are not seen. A turn is placed, not proved, and a pair of changes between two samples is
not seen, nor is one on an edge whose faces part by less than the smooth angle all along. Owed: a
certified sign change of the turn (an enclosure of `(n_a x n_c) . C'` over each piece that proves
one root, or none, in it), so every turn is found and each is placed within a proved bracket.
