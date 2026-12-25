A round's or chamfer's rails traced by the pin's sampled trace because the caller samples (row
PF3742; research 105): under `Proofs::Sample` every blend trace the plan runs marches its
stations in `f64` (`Blend::rail_knot_sampled`, the pin's `sm_GnSolveStation` march in
`blend::fillet_solver`) and takes each span by the pin's sampled accuracy
(`Blend::rail_span_sampled`, `FilletIntersector::test_span_accuracy`), in place of the
certified rail knots (an interval Taylor series and a Krawczyk box test) and span series;
the net is the pin's sampled fit (`Blend::to_nurbs_sampled`), as [`Owed::TraceContraction`]'s
and [`Owed::TraceAtSeam`]'s. Under `Proofs::Prove` and `Proofs::Defer` the certified march
runs, unchanged. A decision site (class `decision`): where the rails leave their faces, cross,
close or end is read from the sampled march, recorded `Basis::Decided` on the faces built from
the run, and only a re-run of the feature under Prove settles it. A run already traced sampled
for its own reason (a seam, a contracted box test, an earlier round's net) keeps that kind,
but for one kind: a run sampled at its support's own seam (`Owed::TraceAtSeam`) with an end
where its faces meet tangentially takes this one (row PF6047), as only this trace starts at
such an end; its knots are then solved by Newton alone and its faces record this decision.
A crease ring's round (`scx-blend` `crease_ring`, row PF7140), traced a second time whole round its
edge on the supports run on past their faces (`Rims::whole_round`: a closed edge has no open end to
run past), takes this arm too: which faces it cuts and how is
then read from the sampled rails, and the creases, the ribs and the vertices of the round's loop
carry the kind beside its uses.
Twin: scx-blend::slant_rim::a_round_is_traced_by_samples_under_sample_only
The fork is the trace's run (`trace::run`, the one place a plan's tracer is made); traces
asked outside a plan (`trace`, the band cut's sections, contacts) run the Prove arm in every
mode. Its `when` also keeps the certified march, decided from the link before it is traced,
for a run scx finishes by a certified step the sampled march does not feed: between two ends
where its faces meet tangentially (`Tracer::vanishes`, each closed by the certified closing
piece of research 80 `BL52d`), into a corner (another asked edge's blend at an end that is no join),
on past a net's open end (the PF997 lens cuts that net, proved). It is asked once per chain:
where any link of a chain is kept certified so is every link, so that no sampled net is
joined to a certified one. A run with one such end is sampled from it (row PF4468,
`Tracer::start_at_tangent_end`, the pin's `fillet_solver::p4::c3_trace_start`): its first knot a
step from the end along the chord of the rails' feet toward the middle knot, Newton from
there, the step halved while its closing piece back to the end is not certified; the march
then runs away from the end. Where no such piece holds the run refuses `TangentEnd`.
Owed: none beyond the Prove arm, which scx has (the certified march); a re-run under
`Proofs::Prove` replaces the sampled rails. For a run taken from `Owed::TraceAtSeam` that arm is
itself sampled and still owes that kind's certificates.
The same arm (row PF4258, as PF3872's Newton knots): the fold test before a link is traced (`trace::planes_may_fold`)
finds where the round's radius of curvature meets its radius on the edge (`κ r = 1`). Under
`Proofs::Sample`, for a trace the plan samples, it finds them by the pin's local solve
(`Curve::property_zeros_sampled`: per piece Newton from the span's middle, ends and quarters,
sign changes between them halved to the floats, three guesses on zeros a stretch; the pin's
`CurvePropertyGs::local_solve_branch_with_note` / `local_property_analysis` under
`curve::global_property_analysis`), in place of the certified zero search
(`Curve::property_zeros`). Under `Proofs::Prove` and `Proofs::Defer` the certified search runs.
A crossing the samples miss (two between neighbouring guesses) leaves a fold untested, decided
by the sampled read like the march's own.
Owed for this part: the certified `κ r = 1` crossings, which scx has under Prove (the
certified search); a re-run under `Proofs::Prove` replaces them.
Twin: scx-curve::property_truth::an_ellipses_radius_crossings_sampled_are_the_proved_ones
