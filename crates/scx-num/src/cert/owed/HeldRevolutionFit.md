A chamfer held along its faces' sections (rows `PF1992`, `PF5145`, ruling D59) whose run is
turned about its spine's axis (`scx_blend` geom's `held_revolution`: a chord section held by
fixed setbacks or chords on a circle spine, every support a plane square to the axis, a coaxial
cylinder, cone or torus, or a sphere centred on it; a ball pocket's rim, row PF1992 R2). Every
section is then the meridian's one chord turned about the axis, so the exact surface is a
surface of revolution (a cone, a plane or a cylinder), but the run is traced as the general
held run and built as its fitted net (PF5146): the feet's lengths are read by quadrature as for
`ChamferAlong` and the net is the trace's Hermite fit through the stations,
which leaves the body off the closed form by the fit (the ball pocket's rim chamfer of 3.8:
volume 8.16e-5 mm^3 over the exact cone's, the same at every seam and in both modes). The pin
has no held law, so the pin method is `none`.
Arms: pending (Prove runs the sampled arm too, with the sampled warning).
Owed: the exact rational revolution net (row PF6261): the feet read in the meridian from the
held distances in closed form (a plane: the distance along the line; a sphere: the angle d/R
along the meridian; a cylinder or cone: the distance along the line), the section the line
between them, revolved by quarter arcs (as `scx_surface` blend/exact.rs `revolved`), which
discharges this kind and the feet's `ChamferAlong` debt together.
