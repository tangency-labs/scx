A section traced on a procedural face's net (`scx_boolean` stage 4 and 5, `faceface::pairs`
general intersector branch and `imprint`'s section record, row PF2656):
the general intersector reads a procedural face (a screw wall, a swept wall) as its NURBS net
(`scx_surface::read_as`), and the section's edge records the certificate the tracing states
against the net, and each side's pcurve its bound against the net. Neither holds the net's own
distance from the face's definition. Where the two faces meet at a small angle `theta`, a net
gap `eps` moves the true crossing by up to `eps / sin theta`, so a vertex where such a section
ends on another edge is not held by the edge's record plus `eps` either. There is no pin
method: the pin's SMLib Boolean intersects the walls it builds as their nets and states no
bound against a definition. Owed: (1) the procedural side's certified net bound
(`NetProof`) added to the edge's record and to that side's pcurve gap; (2) a certified lower
bound of `sin theta` over the section, taken into the record at its ends (or the near-tangent
ends routed to a closed form, else refused typed).
Also a crossing of two nets the closed forms read as planes (row PF8316), where no finite
bound of the readings' shift of it is proved (`imprint`'s `planes_shift`: the stored normals
exactly parallel, or a figure past the doubles): the edge states no figure.
Also a crossing with a net read as a cylinder or a torus on it (row PF8483), where `imprint`'s
`forms_shift` proves no bound, through or beside a touch of the two readings above all: the edge
states its distance from each face, and owes a bound of its distance from their crossing.
