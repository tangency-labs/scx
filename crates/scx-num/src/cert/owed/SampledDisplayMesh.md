A face of a sampled display mesh (`scx_tess::display_mesh`, row `PF2598`): a NURBS or
procedural face held to the chord by its sag measured at each triangle's middle and its sides'
middles, along the surface normal there, with its lattice spaced by its bends read at 9 by 9
sample points of its box (the pin's `solidcore_tess::mesher::sag::refine` and
`mesher::size::face_size`). Owed: a bound on the surface's distance from each triangle between
those points, as `scx_tess::plan` proves it from enclosures of the net's second partials. The
mesh is for drawing on screen only: it is a `DisplayMesh`, never a `Mesh`, so it reaches no
export, mass or check.
