The first step of an arc from a crossing node of the general intersector's march, taken as read
where the arc is shown neither within the extents nor out of them (row PF6453). The march shows an
arc from its node as one graph over its direction (`march/cone.rs`); where the surfaces cross at a
slope too small for the node's own rounding, no graph is shown at any length. The pin's trace
(`trace_curve_with`) shows nothing of the way: it steps from a start point and tests the step's own
points. The reading solves the arc's points on eight sections up to the resolution, none past an edge
of an extent by more than the coincidence, and takes its pieces from there by the pin's span test
(`SurfaceIntersector::test_span_accuracy`). A way read past an edge is not taken as an arc that has
left: the march stalls at the node. A graph that is shown, within or out, always decides.
An arc that passes a periodic seam is read from there on too where the surface's net does not repeat
across the seam exactly (end rows equal to the bit, knots moved by a period without rounding): nothing
encloses the surface over a box that passes such a seam.
The Prove arm for such a node is pending: Prove takes the reading too. The answer owes this code
and the node it is owed at carries it (`Node::owed`).
Owed: that the arc from the node to its first step is connected and within both extents (an
enclosure of the arc from a node whose surfaces cross at a slope of the size of its rounding).
