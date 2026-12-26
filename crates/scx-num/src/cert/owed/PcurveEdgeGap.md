A fitted pcurve's gap stated from its samples under `Proofs::Defer` (research 99, fast
mode, row PF2481): in the fit's search (`scx_surface::spline_pcurve`, its span
certificate `EdgeGap::certify`), a span whose largest distance seen at its 16 samples
between the surface at the pcurve and the edge is `s`, with `2 s` within the aim, states
`2 s` and skips `pcurve_edge_gap`. The fit is `FittedPcurve::deferred`, and the fitting
writer (`Draft::fitted_loops` and its kin) records the use's bound
`Deferred { PcurveEdgeGap }` and hands the check no proof of it. The pin does the same
with "Certify geometry" off: a trim's distance from the edge curve is sampled
(`sampled_trim_gap`) and the tolerance left covers twice the largest distance seen
(`sampled_trim_raise_distance`, the factor #25181 takes for a blend's sampled error):
measured, not a bound. Unlike the Sampled kinds this is no parity debt: under
`Proofs::Prove` the same site proves every span. A given trim with no record (the
intersector's traced pcurve the Boolean hands the writer, `scx_brep::pcurve::given_bound`)
is treated alike: seen at most `s` from its edge at 16 points a span of the curve's and
trim's knots, with `2 s` within its tube (the edge's reach plus the face's tolerance), it
records `2 s` deferred and skips the gap search; one seen nearer the tube, or off it, is
searched as under Prove, so a `PastReach` refusal is always proved. A record's own trim of a
spline face kept by `scx_import_sc::open` under `Trust::Exact` is written the same way
(PF2828); a heal (`Trust::Heal`) repairs on the gap it finds and proves under Defer too.
The fork of this site for any caller bounding a use's gap is `scx_surface::pcurve_gap_under`
(row PF3744; the Boolean's imprint write, row PF3758, is to take it). A blend's new edges
(`scx_blend` `Insert::owe_between`, through
`Insert::gap_between`, row PF3744) are read so under `Proofs::Sample` only: a new spline
edge, or a Join's section, whose curve is seen at most `s` from its pcurve's image with `2 s`
within the reach the search would run to (the zone, or a Join's intersection tolerance)
records `2 s`, at least a thousandth of the zone, deferred and skips `pcurve_edge_gap`; one not seen, or seen
past the reach, is searched as under Prove, so an `Unbounded` refusal is always proved.
A join of two edges of different curves (`Draft::join_curves_at_kept` and
`join_curves_at_fitting`, row PF8014) reads so, under `Proofs::Sample` only, how far a piece that
states no accuracy stands off its faces: `2 s` within the zone, with no least width, counts in the
joined edge's record, which owes it.
Owed: `pcurve_edge_gap` over each span of the use's pcurve against its edge and surface,
to the recorded bound (a span not proved within it refits, as the search under Prove
would), after which the use's bound is certified.
Twin: scx-surface::gap_sample_site::sample_states_twice_the_gap_seen
