import BlendGeometry.Swept3x2
import BlendGeometry.G2Rolling
import BlendGeometry.StarCorner

/-!
# BlendGeometry

Dependency-free Lean 4 algebraic proofs for the new `scx-blend` G1/G2 corner
constructions on `.scx-dev` branch `g2-corners-0.13`:

* `BlendGeometry.Swept3x2` — exact C0/G1/G2 rib continuity, cross-wall plane
  containment, and 1D deck-intersection identity for `swept_3x2.rs`.
* `BlendGeometry.G2Rolling` — canonical equilateral-triangle chart identities,
  corner C1 compatibility, and midpoint C1/C2 spoke symmetry for `g2_rolling.rs`.
* `BlendGeometry.StarCorner` — `2n`-patch cyclic spoke involution and Gram-matrix
  symmetry / positive semi-definiteness for `star.rs` (`normal_cholesky_factor`).
-/
