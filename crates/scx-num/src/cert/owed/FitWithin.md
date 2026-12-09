A curve refitted under `Proofs::Defer` (research 99, fast mode, row PF2480): the fit is
`scx_nurbs::fit::fit_within_under`'s, the certified search of `fit_within` (the pin's
`refit_within`) with each span's certificate replaced by its sampled estimate, twice the
largest distance seen between the source and the fit at the middles between the fit's own
samples, and the span of the largest estimate halved while any is past the aim. The
estimate is not a bound: nothing between the samples is read. The pin takes the same rule
with "Certify geometry" off: twice the distance seen stands for the proved one (#25181), as
its fitted trims' `sampled_trim_gap` (four samples a knot span) and its blend spans'
`sampled_span_error` take it; its `refit_within` itself has no such mode, and the fits scx
certifies here (an offset sheet's rails, the pin's `SmCrvOnSurf::ApproximateCurve`) the pin
only samples in both modes. Unlike the Sampled kinds this is no parity debt: under
`Proofs::Prove` the same site certifies every span.
Owed: each span's certificate as `fit_within` takes it (FT1's hull for a B-spline source,
the branch and bound of `|source - fit|` for any other), the fit refitted under Prove
where a span's certificate is past the aim; the use or edge that records the fit's bound
is then certified.
