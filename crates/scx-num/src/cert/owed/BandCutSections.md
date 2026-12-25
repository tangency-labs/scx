A convex blend judged to cut the part in pieces (row `PF1258`; the pin's `BandCutsThePart`,
fork #21937; `scx_blend`'s `band_cut::cuts_the_part`): the blend's section is read at the
middles of the pin's 32 equal steps of each asked edge, and one keeps material behind it
where its middle lies in the part, a body edge crosses the station's plane inside the region
between the section and the ball's centre, or the section crosses a face inside the face. A
run of sections keeping none, with sections keeping material on both sides of it along the
edge (or along the smooth chain of asked edges beyond its end), cuts the part, unless its balls lie more than twice as far from the edge as the kept sections either side (on the edge, or on the chain's link across where the edge keeps none: foreign solutions, the pin's T-4812 guard); the largest
size keeping material at each cutting section is found by halving and 40 bisections of the
size, least over them. Sampled: a bridge narrower than a step between two sections is not
seen (the blend is built and cuts the part), and a section's middle on a thin web counts as
kept, as the pin's. A section whose ball's foot lies past a pole (on a net, past a side that is
one point, row `PF7787`) is not judged: a cut whose only sections land there is not seen. The
test of a cut beside a pole (a bridge over a slot) does not cover that, nor does it ask that
the bridge builds at the size that leaves it whole, only that it is not refused as too large. Owed: the band's region bounded in closed form along each span of the
edge (the section swept between stations, its rails' certified bound), proved to meet the
part's material or not, and the cutting size solved where the section first touches it.
