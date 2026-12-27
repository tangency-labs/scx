Where an edge's curve meets a face's NURBS surface, as the pin's curve-surface solve finds it
(row PF3756; `scx_surface::intersect_curve_ranged_seeded`, `nurbs_hits` `Search::seeded`,
called from `scx_boolean` stage 2, `contact::ef`, in the sampled arm of `CoincidenceCheck`):
under `Proofs::Sample` a curve that is not a line and that the coincidence check does not read
as lying on the surface is met as `Surface::global_curve_intersect` meets it (the pin's route
in its edge-face and boundary start-point solves, `find_boundary_start_points_under` ->
`surface_global_curve_intersect`): the curve's pieces against the surface's patches whose
boxes meet, each patch taken by the leaves of the pin's surface tree, the pin's guesses on each
pair and a local Newton solve from each, held in the patch where the pin holds it in the leaf (PF8448)
(`CsiGlobalSolver`, `SmCSIGlobalSolver::LocalSolve`, `Surface::local_curve_intersect`), the
curve's ends dropped to the surface, then the roots combined into runs
(`GlobalCurveIntersectCombineSolutions`). Nothing bounds a region, so a meeting no seed's
Newton reaches is missed, and a crossing is told from a touch by the curve's side of the
surface at sampled points. A call with a root on a side line of the face's extent, away from
the curve's ends (where the curve may run along the face's edge, which the pin reads by its
boundary-iso coincidence check, not ported), is answered by the certified search. Under `Proofs::Prove` and `Proofs::Defer` the certified search
(`nurbs_hits` `Search::run`, boxes proved by Krawczyk) finds every meeting. A decision site
(class `decision`): which meetings an edge has decides topology, recorded `Basis::Decided` on
the result, settled only by a re-run of the feature under Prove.
Twin: scx-boolean::nurbs::stage_two_feet_are_sampled_decisions_under_sample_only
The twin runs the NURBS Boolean cases under Prove, Defer and Sample; scx-surface's
`seeded_meetings_are_the_searched_ones` holds the meetings themselves.
Owed: none beyond the Prove arm, which scx has (the certified search); a re-run under
`Proofs::Prove` replaces the sampled meetings.
