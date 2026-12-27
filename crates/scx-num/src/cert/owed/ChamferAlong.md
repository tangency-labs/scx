A chamfer held from the edge on a bending face (rows `PF4992`, `PF5145`, Brett's ruling D59,
12-17): each foot stands its distance ALONG its face's section in the station's plane, so the
station's system reads the section's length to the foot (`scx_surface::blend::station`'s
`section_arc`: eight-node Gauss-Legendre over the section as a graph on its chord, each node's
point by Newton in `f64`) and holds the feet's straight distances from the spine's point at
the chords those lengths give. The length has no enclosure, so a run of such a chamfer on a
bending face is traced as a sampled run in every mode (`scx_blend` trace, its `sampled` mark),
its faces owing this kind. The pin has no such law (its held chamfer measures setbacks in the
tangent planes at its feet, #30528, whose feet land off the distance asked on a bending face:
docs/12 `chamfer-held-at-feet-short-on-a-round`), so the pin method is `none`.
A chamfer of a distance and an angle (row `PF9077`) reads both at that iterate: the section's
length to the foot its distance is held at, and the section's direction there, to which the chord
stands at the angle asked. Neither is enclosed, so its run is sampled alike and owes this kind.
Row `PF5703` (Brett's ruling D75, 12-19): the held distances are limited by the wedge, the chord
never cutting back into a face (`station`'s `taper_bind`): where a foot's tangent plane would
leave the other foot behind it the station holds the feet's section lengths at one fraction of
the asked distances with the chord on that tangent plane, tapering to nothing where the faces
turn tangent. Which of the two systems holds is read at the same `f64` iterate as the length,
and only on a bending face (between planes the chord always stays clear), so it is part of this
kind's sampled run.
A held chamfer as deep as its wall has its rail along the wall's far edge; where the kinds of the
two do not give their distance, it is read at the breaks of the wall's other edges and three
stations between each two (`scx_blend` trace's `along_far_edge`, row `PF1992`), and the run owes
this kind.
On an edge that is a fitted curve such a run's spine is the curve its two faces meet in, measured
between the places it is written at and not bounded (row `PF5548`): the debt `RimBetween`, whose doc
says what is measured and that a bend narrower than its stations is missed. A face records one
kind, the lesser of its debts, so such a face names this one and owes both.
Arms: pending (Prove runs the sampled arm too, with the sampled warning).
Owed: an enclosure of the section's length over a box of feet and spine parameters (the
section's arc as a certified integral, or a closed form per surface class), of its direction at
the foot an angle is held at, and of the sign of
`min(d - L, g_1, g_2)` that picks the wedge's limit over it;
with it, the rail's distance from a far edge bounded over each span, tier L.
