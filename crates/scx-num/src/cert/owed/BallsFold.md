A rolling ball's fold, for a varying or a constant radius (the pin's `ball_is_regular`).
- Varying radius: row `PF1092`, refused `BallsFold`, `scx_surface::blend::Blend::balls_fold`.
  The touch circles' arc progress `|c'|^2 - r'^2 - r r'' - (p - c) . c''` is read by the pin's
  closed form in `f64` at the 32 stations of its scan, and at any span the certified spans
  leave unproved after 24 halvings. A regular round is certified there, but for the last
  piece before an end where the faces are tangent (row `PF7169`): every ball in a box
  proposed for it is proved regular, and that the exact run stays in that box is owed. Under
  `Proofs::Prove` such a round is refused as undecided (`BlendError::FoldUndecided`).
- Constant radius: row `PF1292`, refused `TraceError::BallFolds`,
  `scx_blend::trace::ball_regular`. The same progress is read at the scan's 32 stations or at
  its golden-section least between them, and the size named comes from bisecting the radius.
  A ball the scan finds regular is not claimed regular by the scan.

In both, only the refusal and the radius it names are sampled.
Owed: the progress enclosed at that station (an upper bound not above zero), and the named
radius enclosed.
