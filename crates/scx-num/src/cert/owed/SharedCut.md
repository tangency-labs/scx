That two walls which end on one plane, one under it and one over it, cross nowhere on both faces, where
the caller made both ends by one cut (row `PF10253`, `scx_boolean::Fact::OneCut`: two runs of a sweep cut
at one mitre). Their surfaces cross past the plane, and beside it in places too near each other to be
told apart, so the pair is left untraced: such faces meet only where their rims do, and stage 2 has the
contacts of the rims (`scx_bodyq::rims_show`, `RimsShow::ByCut`). Proved are the climb of both walls from the
plane and that the rims' curves stand on their own sides of it as far as the coordinates tell. Not proved
is that the walls do not cross on the stored images of the rims, the pcurves', which leave the plane by up
to 1e-7 mm: a crossing there runs between the two rims, and can be many times as long as that is wide.
Recorded on the two walls. Not where both rims were found along the other wall from end to end, which
needs no such reading. The pin traces the pair, so the pin method is `none`.
Arms: pending (Prove reads the cut too, with the sampled warning).
Owed: a bound of the crossing's extent within the images' height over the plane, or the crossing itself
followed from the one rim to the other, row `PF10253`.
