A curve fitted under `Proofs::Defer` (research 99, fast mode; rows PF2480, PF2826): the fit is
`scx_nurbs::fit::fit_within_under`'s, the certified search of `fit_within` (the pin's
`refit_within`) with each span's certificate replaced by its sampled estimate, twice the
largest distance seen between the source and the fit at the middles between the fit's own
samples, and the span of the largest estimate halved while any is past the aim. The
estimate is not a bound: nothing between the samples is read. Its one caller is a
revolution's offset meridian (`scx_surface::offset_revolved`, PF2826), whose pin
counterpart, `SurfOfRevolution::create_offset_surface` through `CreateSimpleOffset`, fits the
offset generator by `offset_curve_approximation` (`ApproximateCurve`, its gap sampled) in
both modes; "twice the distance seen" is the pin's fast-mode rule (#25181) as its fitted
trims' `sampled_trim_gap` and blend spans' `sampled_span_error` take it. Unlike the Sampled
kinds this is no parity debt: under `Proofs::Prove` the same site certifies every span.
The surface built is a revolution of the fitted meridian, exact against its own definition,
so the deferral is recorded on the offset face's first edge that owes no proof
(`Cx::defer_at`).
Owed: each span's certificate as `fit_within` takes it (FT1's hull for a B-spline source,
the branch and bound of `|source - fit|` for any other), the meridian refitted under Prove
where a span's certificate is past the aim, and the face's edges remade on that surface.
