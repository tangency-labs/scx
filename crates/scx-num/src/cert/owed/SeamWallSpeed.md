How fast a wall runs from its seam's line as its closed coordinate moves, on a procedural wall with
no enclosure of its partials (row `PF7087`, `scx_brep::seam::SeamPiece`'s `speed`; an offset or a screw
sweep that is not exactly its net). Where an edge meets a seam is read in the wall's own
coordinates, and there every root is enclosed. The speed only turns a length into that
coordinate: whether an edge's end is within the reach of the seam, whether a lowest place is within
the pcurve's gap of it, and whether the edge runs along it. It is read at the corners and
the middle of the box asked, so a wall that runs faster or slower between them is not seen, and
such an end, touch or stretch near the bound could be named the other way. How far apart the two ends
of such a wall stand at its cut is read at five places of the seam in the same way. The pin has no such
reading. Recorded on the face whose seam is read.
Twin: scx-brep::seam::read::a_wall_with_no_enclosure_owes_its_speed
Owed: an enclosure of a procedural wall's first partials over a box (`Surface::jet1_over` for every
kind), which would give the speed there as on every other wall; and a bound on how far apart the two
ends of such a wall stand at its cut, as `NurbsSurface::cut_gap` gives a net's. The first alone does
not pay this: a reading that asks for the sampled step owes it, whatever the speed was read from.
