Where an edge that is not proved to lie in a planar face's plane lies on another part's face
(`scx_weld::stretch::stretches_on`, row PF2162; the pin's `blend::weld_bead::stretches_on`,
#27265). The edge is cut where it meets the face's boundary. Where it passes a trim at a small
angle the trim's offset from it is read at 17 stations and at its turns between them, which is
all of its crossings for lines and circles; another pair that crosses more often between two
stations may hide an opening there, and owes this. That a piece between two cuts stays on the
face's surface is read at 11 stations, and where a piece does not, the part of it that does is
looked for at 65 stations, its end placed by 48 halvings and pulled back by twice the zone. An edge in the face's plane owes this
too where its meetings with the boundary are found and not proved to be all of them
(`Meetings::proved`). A straight edge in a planar face's plane owes nothing: where the face's
boundary meets it is found in closed form, or by the control hulls of a free-form trim.
Owed: the edge enclosed against the face's surface, so that each piece is proved to stay on it
or cut where it leaves it, and every meeting with the boundary proved.
