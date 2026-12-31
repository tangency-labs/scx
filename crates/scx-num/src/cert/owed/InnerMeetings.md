That a curve inside a network of curves in one plane stays in the loop of the outer curves (row `PF13137`,
`scx_surfacing::bridge`'s `holds`), where the flat face inside the loop stands in for a patch that lies over itself.
The curve is cut where `scx_curve::Curve::meetings` finds it within the zone of a side, and each piece is held to be
inside by its middle. Where the curve leaves a side along it or nearly so, the search does not prove that it gives
every such place, and a piece could leave the loop and come back between two of them unseen. Recorded on the face's
`BoundaryFace::basis`. A piece whose middle is outside, or not proved off the loop, is refused and owes nothing. The
pin keeps the folded patch of such a network, so the pin method is `none`.
Arms: pending (Prove reads it too, with the sampled warning).
Owed: every place where the inner curve comes within the zone of the side enclosed, a touch included, row `PF13137`.
