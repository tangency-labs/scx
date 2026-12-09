A blend net built under `Proofs::Defer` (research 99, fast mode, row PF2482): the net
is the pin's sampled fit (`Blend::to_nurbs_deferred`, the refinement of
`Blend::to_nurbs_sampled`: each span's ends solved in `f64`, its sample points checked
against the allowance and the span halved while over), each span `Undecided::Deferred`
with its largest sampled distance, which the rails' and the face's records carry as an
estimate, not a bound. The pin does the same with "Certify geometry" off
(`sampled_span_error` in place of `gn_certify_span_reusing`). Unlike the Sampled kinds
this is no parity debt: under `Proofs::Prove` the same site builds the certified net.
Owed: the span certificates `Blend::to_nurbs_across` runs (the net built again under
Prove, or each deferred span certified and, where a certificate fails, refined), after
which the rails' bounds are certified.
