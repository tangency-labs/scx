How the two faces across an edge meet, read at stations instead of proved (row `PF5574`): their
normals (tangent, G1) where a face of the edge has neither a closed-form normal field nor a NURBS
net to read through its use (a draft wall, a sweep, an offset), so the edge-angle proof
(`scx_bodyq::tangent_all_along`) cannot read it; and, for every edge, their normal curvatures
across it (smooth, G2), which no proof reads yet. The Sample arm, `scx_bodyq::join_sampled`
(`tangent_sampled` for the tangency alone), is the pin's: SolidCraft's solidcore kernel
`smooth_edges::join` compares the two faces' normals, and their normal curvatures square to the
edge's tangent (`same_bend`), at their uses' pcurve points at the middles of 8 equal spans of the
edge's parameter and at its two ends. A blend's edge pick (`scx_bodyq::pick_by_points` with a
smooth angle, through `scx_bodyq::hidden_join`, the pin's blend visibility rule) passes over a
tied edge it reads smooth. A moved plane face that would cross the rail of a round standing on a
wall beside it is refused by the same tangency reading (`scx_local::swept`'s `is_rail`, row
PF8955). A crease or a curvature jump that opens only between stations reads
tangent or smooth. Owed: a whole-edge enclosure of the two faces' normals and normal curvatures
along the edge (for a procedural face, of its normal along its use, so `tangent_all_along` proves
these edges as it does analytic and NURBS ones). No Prove arm yet: pending.
