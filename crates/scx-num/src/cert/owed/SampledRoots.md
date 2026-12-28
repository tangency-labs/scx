Where the Boolean's pieces lie against the other operand (row `PF3304`, stage 6's
classification, `scx_boolean`'s `classify`), read under `Proofs::Sample` as the pin's Boolean
reads them with "Certify geometry" off (#25788): each point's rays meet a NURBS face by the pin's
ray fire (`LsiGlobalSolver::add_certified_roots` calling `add_sampled_roots`: guesses and fixed
Newton starts per patch; in scx each patch halved as the ray sees it, a ray left undecided where
that does not decide the whole patch, row `PF10772`;
`scx_bodyq::classify_point_sampled`, the reading of row `PF3769`) instead of the certified box
search. Rounding may still lose or add a crossing, and a piece is then read on the wrong side.
Analytic faces, the boundary test, the clean-hit rules and the fallback are the certified ones.
Forked once per pass of stages 4 to 6,
where either operand has a NURBS face; callers that record no marks (`meet`) keep the
certified reading.
Arms prove+sample: the certified classification (`scx_bodyq::classify_point`) is the Prove arm
and runs under `Proofs::Prove` and `Proofs::Defer`. A decision site (class `decision`): the
reading picks which pieces are kept, recorded `Basis::Decided` at body level (it cuts no face),
settled only by a re-run under Prove.
Twin: scx-boolean::nurbs::stage_six_points_are_sampled_decisions_under_sample_only
Owed: none beyond the Prove arm, which scx has; a re-run under `Proofs::Prove` replaces the
sampled reading.
