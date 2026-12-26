A thickened sheet's crease whose faces are tangent at both its ends and bend between them
(row `PF1465`, SolidCraft #15513's loft seams): the meet of the two offsets is solved exactly
(Newton to rounding) at stations along the source crease, each in the plane normal to it, and
a cubic is interpolated through the stations; between stations it is checked only at the
midpoints, where a station is solved too and its distance from the cubic must stay within the
approximation tolerance. The pin marches the extended offsets' intersection with its surface
intersector (`MateEdges`, `global_surface_intersect` over `get_create_extended_surface`) and
takes each span by its sampled test. Owed: a certified bound of the cubic from both offsets
between stations (an enclosure of the station solve's residual over each span, conditioned by
the bend angle, which goes to zero at the tangent ends).

The same debt stands on the mitre of a round moved in place (row `PF9011`): stations across the
round's section, each a point of the round moved along its normals that lies on the neighbour's
exact offset, and the same cubic judged the same way.
