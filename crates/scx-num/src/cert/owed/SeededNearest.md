The nearest points of two bodies' faces (row `PF4730`; `scx_bodyq::faces_nearest`, its arm in
`scx-bodyq` `contact/sampled.rs`), found under `Proofs::Sample` as SolidCraft's distance finds
them with the pin (its app adapter, no solidcore method, so the pin method is `none`:
`kernel-solidcore/src/distance.rs`, `body_distance_from_mesh`): from the caller's seeds (the
nearest triangles of the two display meshes), the 128 nearest face pairs, each side's face and its
edges within twice its chord of the seed, each pair of those settled by alternating projections
(closed forms on analytic surfaces, Newton from the last uv on NURBS ones, the edge's foot or
nearer end), and beside that pair the points at which the two features face each other, found from
their axes and centres (`contact/sampled/facing.rs`, the pin's #33138 `settle_from_cores` with
`cad-geom/src/facing.rs`: closed forms against a plane and between two cylinders, at most 32
rounds from a core otherwise), since projections between features nearly side by side hardly turn
towards their nearest pair; a face point off its face is dropped. Each edge of either face is then
walked against the other face, and two edges near the seed along each other: the distance read at
nine points of the edge and beside the seed, the least closed in on by golden sections
(`contact/sampled/rims.rs`, row PF7091; SolidCraft has none, and reads a cope that leans 2.5e-5
some 5e-5 too far), so that where the gap changes slowly along a rim the answer is its least and
not where the rounds stopped. The points read bound nothing between them: a walk ends early where
its neighbours' chords or their equal readings make a nearer point unlikely, which is a guess, and a
valley between two of them is missed, a wide one too where the edge's parameter runs unevenly along
it. A rim's point is the edge's image on one of its asked faces, and that face its entity, not a point of
the edge's curve. Of two asked faces the farther image is taken before the other foot is asked for:
the nearer is passed over, and both are lost where only the farther one's foot is off its face. Of a
seam only the first use is read. A pair with a free-form face or
a cone is searched instead by moving both its points at once (`contact/sampled/joint.rs`, row
PF6726, no pin method: the pin's rounds read too far there): half the squared distance is
minimised over both features' parameters by damped Newton steps, at most 128 of them, from the
seed and, between two faces, from the middles of at most 128 pairs of their spans whose boxes are
nearer than the nearest pair kept, the nearest boxes first, then the nearest box middles, then the
spans' order. That iteration may stall, or reach its cap, before even a local minimum (past a pole
it looks along eight meridians only); the pair it ends at is kept as an upper bound like any
other. The nearest kept pair is the witness and its distance the answer. A minimum no seed or
span's middle leads to is missed: a `d`
above 0 does not show that the bodies are clear of each other. Work that runs out and a stop end
the search with the nearest pair kept so far, told apart. The bracket is `[0, d]`: the witness's
points are boundary points, so `d` bounds the gap above; nothing is proved below it.
Arms prove+sample: `scx_bodyq::faces_contact`'s certified best-first search is the Prove arm
and runs under `Proofs::Prove` and `Proofs::Defer`. A decision site (class `decision`): the
caller reads the distance as the bodies' least distance (SolidCraft's clearance and stand-off
checks), recorded on the fork's `Decision`, settled only by a re-run under Prove.
Twin: scx-make::sc_coped_distance::a_coped_t_stands_off_its_tube_by_the_gap_under_sample
Owed: a certified lower bound meeting the witness's distance: the Prove arm's search, which
closes on a continuum of equal distances too since PF6170 (a cope face coaxial with a tube grown
by the gap), at a higher cost.
