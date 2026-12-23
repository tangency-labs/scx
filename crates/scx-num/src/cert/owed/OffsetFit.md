An offset surface's net fitted under `Proofs::Defer` (research 99, fast mode, row PF2827):
the fit (`scx_surface::approximate_deferred`, from `Offset::regular_on` on a shell's or
offset's join route) runs the same search as `approximate`, judging each cell by the pin's
sampled rule: twice the largest distance between the net and the definition at the middles
of 7 by 7 equal parts of the cell, refined until that is within the aim. The offset is
`OffsetProof::Deferred` and its net's bound is that estimate (`NetProof::Deferred`), not a
bound. The fold check is proved as under Prove. The pin does the same with "Certify
geometry" off (`sampled_offset`, #25785), stating its net's bound the same way; it falls
back to `certified_offset` where sampling fails, which scx does not: a deferred search that
stops past the aim leaves the offset unproven, as a certified one that stops does. Unlike
the Sampled kinds this is no parity debt: under `Proofs::Prove` the same site builds the
certified net.
Accepts: `scx_local::replace::Fit::read`, `scx_surface::procedural::Procedural::stated_estimate`
(the first: a saddle end's reach reads a deferred net's estimate as the face's allowance under
Defer and Sample, as the pin's shell ends its trace on the junction of its sampled sheets, row
PF4296; the second: a face read through its net, by the Boolean, a drawing, a point's class
or a thin wall, row PF7071, what is built of it deferred alike; under Prove the net's gap is
proved first and the face itself is read where that is not within the zone).
Owed: the certificate `approximate` runs on each cell of the net (`net_bound` against the
offset's definition, a feature input carried in the definition), the net refitted where a
cell is not proved within the aim, after which the offset is `OffsetProof::Certified`.
