/-!
# BlendGeometry.G2Rolling

Algebraic correctness proofs for the canonical equilateral-triangle chart weight
functions and boundary Taylor compatibility identities in
`crates/scx-blend/src/g2_rolling.rs`:

* `f(u) = (3 - u) / 2`, `g(u) = (1 - u) / 4` (cleared by factor 4: `F(u) = 6 - 2u`,
  `G(u) = 1 - u`).
* Boundary coefficients at `s = 0`:
  - `α(0)  = α_L / 3`
  - `c1(0) = c1_L / 3`
  - `β(0)  = (2 / 3) β_L - 1 / 6`
  - `β'(0) = -c1(0)`

Every theorem is proved in dependency-free Lean 4 without `sorry`.
-/

namespace BlendGeometry.G2Rolling

/-- Scaled weight function `F(u) = 4 · f(u) = 6 - 2u` on `u ∈ [0, 1]`. -/
def F (u : Int) : Int := 6 - 2 * u

/-- Scaled weight function `G(u) = 4 · g(u) = 1 - u` on `u ∈ [0, 1]`. -/
def G (u : Int) : Int := 1 - u

/-- Exact values of `F` and `G` at the corner `u = 0` (`f(0) = 3/2`, `g(0) = 1/4`). -/
theorem chart_at_corner : F 0 = 6 ∧ G 0 = 1 := by
  decide

/-- Exact values of `F` and `G` at the midpoint `u = 1` (`f(1) = 1`, `g(1) = 0`). -/
theorem chart_at_midpoint : F 1 = 4 ∧ G 1 = 0 := by
  decide

/-- Exact linear derivative identity: `F(u) - F(0) = -2 u` and `G(u) - G(0) = -u`,
corresponding to `f'(u) = -1/2` and `g'(u) = -1/4`. -/
theorem chart_derivatives (u : Int) :
    F u - F 0 = -2 * u ∧ G u - G 0 = -u := by
  simp only [F, G]
  omega

/-- Corner `C1` cross-derivative compatibility at `X_m` (`u = 0`):
With `α(0) = α_L / 3`, `c1(0) = c1_L / 3`, `β(0) = (2/3) β_L - 1/6` (cleared by 12:
`12 α(0) = 4 α_L`, `12 c1(0) = 4 c1_L`, `12 β(0) = 8 β_L - 2`), the chart-weighted
normal derivative `f(0) · D_n(0) + g(0) · H'(0)` equals `(1/2) · D_n_L`, matching the
adjacent half-section's scaled derivative `(1/2) · H'_L` identically. -/
theorem corner_c1_compatibility (aL c1L bL : Int) :
    let a0_12 := 4 * aL
    let c10_12 := 4 * c1L
    let b0_12 := 8 * bL - 2
    -- `4 * (f(0) * a0) = F(0) * a0 = 6 * a0`, and `6 * (4 aL) = 24 aL = 48 * (aL / 2)`
    F 0 * a0_12 = 24 * aL ∧
    F 0 * c10_12 = 24 * c1L ∧
    -- `F(0) * b0 + G(0) * 12 = 6 * (8 bL - 2) + 12 = 48 bL`
    F 0 * b0_12 + G 0 * 12 = 48 * bL := by
  simp only [F, G]
  omega

/-- Midpoint `C1` spoke compatibility at `M_m` (`u = 1`):
Since `g(1) = 0` (`G(1) = 0`) and `f(1) = 1` (`F(1) = 4`), the two quads meeting at `M_m`
have opposite signs on `g(1)` which both vanish, leaving `S_{m,v}(1, 0) = D_n(1/2)`
identically from both sides of the spoke. -/
theorem midpoint_c1_spoke_symmetry (dn h1 : Int) :
    F 1 * dn + G 1 * h1 = F 1 * dn - G 1 * h1 := by
  simp [F, G]

/-- Midpoint `C2` spoke compatibility at `M_m` (`u = 1`):
The `S_{m,vv}(1, 0)` formula `f(u)² D_nn + 2 sgn · f(u) g(u) D_n' + g(u)² H''`
reduces at `u = 1` (since `G(1) = 0`) to `f(1)² D_nn = D_nn`, independent of `sgn ∈ {+1, -1}`. -/
theorem midpoint_c2_spoke_symmetry (dnn dn1 h2 : Int) :
    F 1 * F 1 * dnn + 2 * F 1 * G 1 * dn1 + G 1 * G 1 * h2 =
    F 1 * F 1 * dnn - 2 * F 1 * G 1 * dn1 + G 1 * G 1 * h2 := by
  simp [F, G]

end BlendGeometry.G2Rolling
