Where a screw-swept wall's net meets a cylinder on the screw's axis, read along the net's rows
(row PF4280, `scx_ssi::analytic::screw_cylinder_under`, asked by the face replacement for an
offset thread flank's net against a land or crest cylinder): the wall meets the cylinder of
radius `R` along the rows through the profile's crossings of `R`, each a helix. Under
`Proofs::Sample`, a profile that is not of straight spans (the offset flank's fitted cubic,
`scx_surface::offset_screwed`) has its crossings found by sixteen samples per knot span of its
distance from the axis and bisection of each change of sign
(`analytic::sampled::sampled_roots`): a crossing or a touch between two samples that both
stand on one side is missed, and no crossing is taken only where every sample stands clear of
the radius by the tolerance and the surfaces' bounds. An end of the profile within that of the
radius is a crossing too where it heads for it (`analytic::screw_ends`). Each helix found is checked as the
certified form checks it (its row an exact arc chain within the tolerance of the radius).
Under `Proofs::Prove` and `Proofs::Defer` only the certified closed form answers (a profile of
straight spans, row PF19-a4), and the net is traced by the general intersector otherwise. The
pin cuts its own offset flank so (`thread_cylinder_section` in `mate_edges`,
`procedural_sweep::cylinder_section::intersect`, its normal-offset arm), certified on its
linear profile by `monotone_crossing` and `exact_section_rail_error`. A decision site (class
`decision`): the section decides the edges built on it, recorded `Basis::Decided`, settled
only by a re-run of the feature under Prove.
Twin: scx-ssi::analytic::sampled_tests::a_cubic_flank_meets_a_coaxial_cylinder_by_sampled_rows_under_sample_only
Owed: the profile's crossings of the radius proved (the pin's linear profile with its
monotone crossing and rail error, row PF4397, or a certified root isolation on the cubic,
row PF4396), which would let Prove take the rows where Sample does.
