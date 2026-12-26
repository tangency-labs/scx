A tapered extrusion's wall at a closing sharp corner of a line, an arc, an ellipse arc (row
`PF7703`) or a Bézier (row `PF1473`),
built as the pin's offset method builds it (`solidcore::primitive::primitive_creation::p2::taper::taper`
with `solidcore::primitive::primitive_creation::p3::ruled::ruled_surface_from_offset`): the
surface ruled from the segment to its moved curve cut where the two moved curves cross, the
moved curve's parameter mapped affinely onto the segment's, so the two walls share the straight
seam from the corner to the crossing. It is not the drafted surface: on the closed-form test
(a cubic meeting a line at 26.6 degrees, slope 0.1, height 2) it departs from it by up to
1.43e-4 mm, past the zone. Between two ovals of semi-axes 10 by 15 and 20 by 7.5, drafted 5
degrees over 10 (`PF7703`), the walls depart by up to 7.5e-4 and 1.2e-4 mm and the straight
seam by 1.35e-3 mm from where the drafted walls cross. Owed: a bound within the zone between the face and the drafted
wall over the face, or the face replaced by the drafted walls trimmed by their certified
intersection (the SSI seam).

Since row `PF8846` a wall whose crossed corners all meet lines is no longer ruled: it is the
drafted wall trimmed by the curve it meets the line's plane in. What still owes this is a wall
that crosses an arc's, a cubic's or a Bézier's, an arc's own ruled wall, one that folds at the
joint (row `PF2845`), and one whose trimmed corner is not proved. The departure grows with the
square of the offset and the profile's curvature: 0.0092 mm on an arch 8 wide and 3 high drafted
5 degrees over 5 mm.
