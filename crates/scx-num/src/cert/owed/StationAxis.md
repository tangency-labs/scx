What the stations of a loft along one or two rails turn about between two sections in parallel
planes (`scx_make::loft` rails, `Railed::axis`, row PF8960): the loft's own direction, or the
planes' normal where stations turned about the loft's direction go back through one another.
Read before any station is built, from 32 even trial stations of the span at 8 even parts of
each of their knot spans; a trial station that cannot be made says nothing. A fold between
those places is not seen, and the span then keeps the loft's direction. The pin
(`folds_back`, solidcore #38038) reads the stations it has built by the Bernstein coefficients of
how far each is ahead of the one before, halved until they decide. It is recorded whichever axis
was taken; not where one rail runs through the middles, where three or more warp the stations, or
where every row is exactly its own half turn about one line along the normal, a coordinate axis,
which is then the axis taken: both are one.
Owed: the same reading of the stations turned about the loft's direction, all that the guide loop
builds, by the Bernstein coefficients of how far each is ahead of the one before.
