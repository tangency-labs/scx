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
`Proofs::Prove` the same site proves every span.
Owed: `pcurve_edge_gap` over each span of the use's pcurve against its edge and surface,
to the recorded bound (a span not proved within it refits, as the search under Prove
would), after which the use's bound is certified.
