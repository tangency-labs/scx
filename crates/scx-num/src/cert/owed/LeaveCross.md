Where a blend's rail leaves its face (row PF3955; `scx_blend::leave`, the leave of a run's
rail across a boundary of its face): under `Proofs::Sample` each crossing is narrowed as the
pin's rail classification narrows it (`curve_on_classify_cached` through
`SurfaceSurfaceSession::classify_rail`), at the rail's feet in `f64`
(`Blend::feet_settled_from`, the station's Newton root without its proof): an analytic
face's, a fence's or an iso line's crossing by regula falsi on the form's value inside the
certified path's proved bracket, a NURBS face's by Newton on the square system from those
feet. Which boundaries the rail crosses is decided as before in both arms: the bracket's
signs are proved, and Krawczyk's test about Newton's root is kept (each decides where the
crossing is a smooth seam's double root, read across the edge's fence). Where that test
proves nothing and no fence, iso line or graph reads the edge (row PF9706,
`Leaver::beyond_edge`), the rail crosses where its feet lie on one side of the edge before and
on the other after, each farther from it than the edge's accuracy, and is passed over where
they never do. The feet are read at even stations: a rail that goes over and comes back
between two of them escapes, and the first boundary chosen can then differ from the true one.
Under
`Proofs::Prove` and `Proofs::Defer` every crossing is certified as before (a proved slope
and interval Newton on certified stations and knots). On pt-859a93d35e74df8c the certified
leaves were a tenth of the op under Sample. A decision site (class `decision`): the leave
places the run's end, recorded `Basis::Decided` on the end's vertex.
Twin: scx-blend::leave::sampled_leaves_meet_the_certified_ones
Owed: each crossing of an analytic face, a fence or an iso line narrowed by a proved slope
and interval Newton on certified stations, and each NURBS crossing's Newton on certified
stations, which scx has under Prove; a re-run under `Proofs::Prove` replaces the leave. For
a crossing read by its side of the edge: its sides proved, and that no excursion between two
stations goes over it, which Prove does not have yet (it refuses there).
