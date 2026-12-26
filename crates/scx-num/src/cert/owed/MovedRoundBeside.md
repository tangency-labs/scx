An offset's gate (`scx-offset` `join::crossings`, row PF8713): whether a round moved in place with
its supports (`moved_round`, `Owed::MovedRound` on its edges) passes through the face across one of
its edges. The two are the source's round and support moved by one distance, so they touch along
the moved edge as the source's did along its own. Under `Proofs::Sample` such a pair is left
unasked where a look at points finds nothing against it (`moved_round::stands_clear`): the face is
a plane, cylinder, cone, sphere or torus; the two outward normals agree at the edge; and the
points of the round's net, four of every span the whole face reaches, and five of each of its other
edges, all stand on one side of the face's surface, each by more than the edge's accuracy: the side
its other edges reach farthest. What the round has past an open end of its net is read there too,
but where it runs on by no more than that accuracy. A point within the accuracy of the surface (the
round's ball touches a neighbour's cylinder past the edge too) counts only strictly past the plane
across which the face itself ends at the edge, by more than the same accuracy, and only where the
face's edges tell where it ends: a plane, or a cylinder across its axis (`moved_round::End::of`).
Where the whole round comes back over the face nowhere past that plane, held by the hulls of its
net as stored and by the net's partials past an open end, a point past the end may also stand past
the surface, by no more than its distance past the end: none of the face is there. Any other point
past the surface sends the pair to the full question. Any other pair, and every
pair under `Proofs::Prove` and `Proofs::Defer`, is asked in full. Decided before a pair is asked.
The pin asks no face pair at all in an offset.
A decision site (class `decision`): the body is built on that look, recorded `Basis::Decided` on
the result, settled only by a re-run of the feature under Prove.
Twin: scx-offset::shell::tests::a_moved_corner_that_cuts_its_neighbour_is_asked_in_full
Owed: that the two meet along that edge alone (`scx_check::faces_cross` on the pair), which
scx has under Prove; a re-run under `Proofs::Prove` decides it.
