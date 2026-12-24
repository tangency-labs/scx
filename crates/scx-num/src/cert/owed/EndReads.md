The plan's reads of a rail's smooth crossing at a chain's end (row PF7319; `scx_blend::plan`):
how far the crossing lies ahead of the End's plane or the end faces, against the
approximation tolerance (the ball rolls on before the cap, the cap cuts the rail on it or
past it, a stall past it settles nothing), and whether the face beyond holds the ball. Under
`Proofs::Sample` each is read in `f64` at the crossing's point and at one foot of it on the
face, the curvature as the pin's focal test reads it (`largest_curvature_toward_ball`). Under
`Proofs::Prove` and `Proofs::Defer` each is an outward interval over everywhere the certified
crossing may be (`scx_blend::end_tight`), and what is not shown is not taken: the rail is
neither capped nor rolled on by it. Where a rail ends on the end faces, Prove also shows that no
edge there runs on under a cap (`none_caps`), and where the cap or a bend ends it, which way the
local rule of the run-on answers (`run_on_shown`): neither is taken where neither is shown. Sample
reads these in `f64`. The rule compares the edges' series at the vertex and bounds no remainder.
Not of this site: whether an end is one at a smooth vertex, settled before the trace (row PF7593). A decision site (class `decision`): recorded
`Basis::Decided` on the body where a plan read a smooth crossing so.
Twin: scx-blend::plan_reads::a_leaning_round_beyond_changes_nothing
Owed: the same comparisons over the crossing's bound, which scx has under Prove; a re-run
under `Proofs::Prove` replaces the reads.
