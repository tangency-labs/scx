Where a point lies against a body (row `PF3769`; the fillet band check's sections' middles,
`scx_blend::band_cut::cuts_the_part`, `scx_bodyq::classify_point_sampled`), read under
`Proofs::Sample` as the pin's `BrepQuery::point_3d_classify` reads it: its ray fire
(`topology::brep::p2::ray_fire`, `SolverOperation::Rayfire`) meets each NURBS face by a walk of
the surface's patches on the ray's box test and, in each patch kept, the pin's leaf solve
(`SmLSIGlobalSolver::LocalSolve`: guesses from the ray's stretch in the patch's box, each
solved by the local curve-surface Newton). In place of the pin's search with "Certify geometry"
off (`LsiGlobalSolver::add_sampled_roots`: the same Newton from fixed starts) the ray's crossings
are looked for by halving the patch as the ray sees it, in plain `f64` (row `PF10772`), in
`scx_surface::intersect_line_sampled`; where that does not decide the whole patch the ray decides
nothing and the next is tried. Rounding may still lose or add a crossing, and the ray then
reads the wrong region. Analytic faces, the boundary test, the clean-hit rules
and the fallback are the certified ones, as under Prove.
Arms prove+sample: the certified box search (`nurbs_hits`, `scx_bodyq::classify_point`) is
the Prove arm and runs under `Proofs::Prove` and `Proofs::Defer`. A decision site (class
`decision`): in or out picks a branch of the caller (the fillet band check keeps material or
cuts), recorded `Basis::Decided` on the result, settled only by a re-run under Prove.
Twin: scx-bodyq::nurbs_cast::a_sampled_classification_is_the_certified_one_and_is_marked
Owed: none beyond the Prove arm, which scx has; a re-run under `Proofs::Prove` replaces the
sampled reading.
