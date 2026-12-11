An offset NURBS face's sides chosen for a Ruled continuation from samples (row PF2409):
`scx_offset::margin::extension_margins` reads, at the edge stations it sizes the net from
(`EDGE_SAMPLES`), the signed reach of each met edge whose neighbour is offset too, and marks
the side parted where some station's reach lies past the edge, off the face, by more than the
zone. Those sides are continued Ruled (`scx_surface::extend_ruled_past`), the rest Natural. A
parting that peaks between stations and stays within the zone at every one is not seen: the
side is then continued Natural, which can leave the continuation off the extension's truth (the
gap row PF2409 found). The pin has no such read: it continues every side Ruled.
Owed: a certified enclosure of the signed reach along each met edge (interval enclosures of
both faces' normals over the edge's pcurve boxes and of the edge's tangent), so a side is
parted exactly where the enclosure's top is past the zone, and not parted only where it is
proved within it (row PF2977).
