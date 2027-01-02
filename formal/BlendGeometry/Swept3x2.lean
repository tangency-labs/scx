/-!
# BlendGeometry.Swept3x2

Algebraic correctness proofs for the Fusion-style swept 4-sided 3×2 mixed-convexity
corner surface in `crates/scx-blend/src/mixed/swept_3x2.rs`:

```
  S(u, v) = C_cross(u) + s(u) * (C_ext(v) - fv1)
  s(u)    = 1 + ((fv1 - C_cross(u)) · n_T) / w_ext
```

To remain 100% dependency-free (no Mathlib, no floating-point axioms), we work over
exact `Int` vectors with denominators cleared by `w_ext ≠ 0`:

```
  w_ext · S(u, v) = w_ext · C_cross(u) + (w_ext + δ(u)) · (C_ext(v) - fv1)
```

Every theorem below is proved without `sorry` and directly verifies the C0, G1, G2,
plane-containment, and deck-intersection invariants of `swept_3x2.rs`.
-/

namespace BlendGeometry.Swept3x2

/-- Exact 3D vector over `Int` (represents any exact scaled Euclidean vector). -/
structure Vec3 where
  x : Int
  y : Int
  z : Int
  deriving DecidableEq, Repr

namespace Vec3

def zero : Vec3 := ⟨0, 0, 0⟩

def add (a b : Vec3) : Vec3 := ⟨a.x + b.x, a.y + b.y, a.z + b.z⟩
def sub (a b : Vec3) : Vec3 := ⟨a.x - b.x, a.y - b.y, a.z - b.z⟩
def smul (k : Int) (a : Vec3) : Vec3 := ⟨k * a.x, k * a.y, k * a.z⟩
def dot (a b : Vec3) : Int := a.x * b.x + a.y * b.y + a.z * b.z

instance : Add Vec3 := ⟨add⟩
instance : Sub Vec3 := ⟨sub⟩

@[simp] theorem add_zero (a : Vec3) : add a zero = a := by
  cases a; simp [add, zero]

@[simp] theorem sub_self (a : Vec3) : sub a a = zero := by
  cases a; simp [sub, zero]

@[simp] theorem smul_zero (k : Int) : smul k zero = zero := by
  simp [smul, zero]

@[simp] theorem zero_smul (a : Vec3) : smul 0 a = zero := by
  cases a; simp [smul, zero]

theorem add_smul_sub_cancel (w : Int) (a b : Vec3) :
    add (smul w a) (smul w (sub b a)) = smul w b := by
  cases a; cases b
  simp only [add, sub, smul, Vec3.mk.injEq]
  refine ⟨?_, ?_, ?_⟩ <;> rw [Int.mul_sub] <;> omega

theorem dot_add_left (a b n : Vec3) : dot (add a b) n = dot a n + dot b n := by
  cases a; cases b; cases n
  simp only [add, dot, Int.add_mul]
  omega

theorem dot_sub_left (a b n : Vec3) : dot (sub a b) n = dot a n - dot b n := by
  cases a; cases b; cases n
  simp only [sub, dot, Int.sub_mul]
  omega

theorem dot_smul_left (k : Int) (a n : Vec3) : dot (smul k a) n = k * dot a n := by
  cases a; cases n
  simp only [smul, dot]
  rw [Int.mul_add, Int.mul_add, Int.mul_assoc, Int.mul_assoc, Int.mul_assoc]

end Vec3

/-- Cleared-denominator swept surface `W(u, v) = w_ext · S(u, v)`:
`w_ext · C_cross(u) + (w_ext + δ(u)) · (C_ext(v) - fv1)`. -/
def sweptScaled (w_ext : Int) (fv1 cCross cExt : Vec3) (delta : Int) : Vec3 :=
  Vec3.add (Vec3.smul w_ext cCross) (Vec3.smul (w_ext + delta) (Vec3.sub cExt fv1))

/-- Theorem 1 (`C0` along the cross rib `v = 0`):
When `C_ext(0) = fv1`, `w_ext · S(u, 0) = w_ext · C_cross(u)` identically for all `u`. -/
theorem swept_c0_cross_rib (w_ext : Int) (fv1 cCross : Vec3) (delta : Int) :
    sweptScaled w_ext fv1 cCross fv1 delta = Vec3.smul w_ext cCross := by
  simp [sweptScaled]

/-- Theorem 2 (`C0` along the extended rib `u = 1`):
When `C_cross(1) = fv1` and `δ(1) = 0`, `w_ext · S(1, v) = w_ext · C_ext(v)` for all `v`. -/
theorem swept_c0_ext_rib (w_ext : Int) (fv1 cExt : Vec3) :
    sweptScaled w_ext fv1 fv1 cExt 0 = Vec3.smul w_ext cExt := by
  simp only [sweptScaled, Int.add_zero]
  exact Vec3.add_smul_sub_cancel w_ext fv1 cExt

/-- First `v`-partial of `w_ext · S(u, v)`: `(w_ext + δ(u)) · C_ext'(v)`. -/
def sweptDv (w_ext delta : Int) (cExtD1 : Vec3) : Vec3 :=
  Vec3.smul (w_ext + delta) cExtD1

/-- Second `v`-partial of `w_ext · S(u, v)`: `(w_ext + δ(u)) · C_ext''(v)`. -/
def sweptDvv (w_ext delta : Int) (cExtD2 : Vec3) : Vec3 :=
  Vec3.smul (w_ext + delta) cExtD2

/-- Theorem 3 (`G1` along the cross rib `v = 0`):
If `C_ext'(0)` is orthogonal to `n_T` (tangent to shared plane `T`), then `S_v(u, 0)` is
orthogonal to `n_T` for all `u` (collinear with `rc`'s ruling). -/
theorem swept_g1_cross_rib (w_ext delta : Int) (cExtD1 nT : Vec3)
    (hTan : Vec3.dot cExtD1 nT = 0) :
    Vec3.dot (sweptDv w_ext delta cExtD1) nT = 0 := by
  rw [sweptDv, Vec3.dot_smul_left, hTan, Int.mul_zero]

/-- Theorem 4 (`G2` along the cross rib `v = 0`):
If `C_ext''(0)` has zero normal component along `n_T` (G2 round meeting `T`), then
`S_vv(u, 0) · n_T = 0` identically for all `u` (exact zero normal curvature jump). -/
theorem swept_g2_cross_rib (w_ext delta : Int) (cExtD2 nT : Vec3)
    (hCurv : Vec3.dot cExtD2 nT = 0) :
    Vec3.dot (sweptDvv w_ext delta cExtD2) nT = 0 := by
  rw [sweptDvv, Vec3.dot_smul_left, hCurv, Int.mul_zero]

/-- First `u`-partial of `w_ext · S(u, v)`:
`w_ext · C_cross'(u) + δ'(u) · (C_ext(v) - fv1)`. -/
def sweptDu (w_ext deltaD1 : Int) (cCrossD1 cExt fv1 : Vec3) : Vec3 :=
  Vec3.add (Vec3.smul w_ext cCrossD1) (Vec3.smul deltaD1 (Vec3.sub cExt fv1))

/-- Second `u`-partial of `w_ext · S(u, v)`:
`w_ext · C_cross''(u) + δ''(u) · (C_ext(v) - fv1)`. -/
def sweptDuu (w_ext deltaD2 : Int) (cCrossD2 cExt fv1 : Vec3) : Vec3 :=
  Vec3.add (Vec3.smul w_ext cCrossD2) (Vec3.smul deltaD2 (Vec3.sub cExt fv1))

/-- Theorem 5 (`G1` along the extended rib `u = 1`):
When `δ'(1) = 0` (G1 cross round meeting `T`), `w_ext · S_u(1, v) = w_ext · C_cross'(1)`
identically for all `v` (independent of `v`, collinear with `re`'s ruling). -/
theorem swept_g1_ext_rib (w_ext : Int) (cCrossD1 cExt fv1 : Vec3) :
    sweptDu w_ext 0 cCrossD1 cExt fv1 = Vec3.smul w_ext cCrossD1 := by
  simp [sweptDu]

/-- Theorem 6 (`G2` along the extended rib `u = 1`):
When `δ''(1) = 0` (G2 cross round meeting `T`), `w_ext · S_uu(1, v) = w_ext · C_cross''(1)`
identically for all `v` (exact zero normal curvature jump). -/
theorem swept_g2_ext_rib (w_ext : Int) (cCrossD2 cExt fv1 : Vec3) :
    sweptDuu w_ext 0 cCrossD2 cExt fv1 = Vec3.smul w_ext cCrossD2 := by
  simp [sweptDuu]

/-- Theorem 7 (Exact containment of `u = 0` in `rc.side`):
If `C_cross(0)` lies on `rc.side` (`(C_cross(0) - p0) · n_rc = 0`) and `C_ext(v) - fv1` is
parallel to `rc.side` (`(C_ext(v) - fv1) · n_rc = 0`), then `S(0, v)` lies identically on
`rc.side` for every `v`. -/
theorem swept_u0_in_cross_plane (w_ext delta0 : Int) (fv1 cCross0 cExt p0 nRc : Vec3)
    (hCross : Vec3.dot (Vec3.sub cCross0 p0) nRc = 0)
    (hExt : Vec3.dot (Vec3.sub cExt fv1) nRc = 0) :
    Vec3.dot (Vec3.sub (sweptScaled w_ext fv1 cCross0 cExt delta0) (Vec3.smul w_ext p0)) nRc = 0 := by
  have h1 : Vec3.dot cCross0 nRc = Vec3.dot p0 nRc := by
    have := Vec3.dot_sub_left cCross0 p0 nRc
    omega
  rw [sweptScaled, Vec3.dot_sub_left, Vec3.dot_add_left, Vec3.dot_smul_left,
      Vec3.dot_smul_left, Vec3.dot_smul_left, hExt, Int.mul_zero, Int.add_zero, h1]
  omega

/-- Theorem 8 (Exact 1D deck-plane intersection equation):
`(w_ext · S(u, v) - w_ext · p_ext1) · n_re = w_ext · h_cross(u) - (w_ext + δ(u)) · β(v)`,
where `h_cross(u) = (C_cross(u) - p_ext1) · n_re` and `β(v) = (fv1 - C_ext(v)) · n_re`. -/
theorem swept_deck_plane_eq (w_ext delta : Int) (fv1 cCross cExt pExt1 nRe : Vec3) :
    Vec3.dot (Vec3.sub (sweptScaled w_ext fv1 cCross cExt delta) (Vec3.smul w_ext pExt1)) nRe =
      w_ext * Vec3.dot (Vec3.sub cCross pExt1) nRe -
      (w_ext + delta) * Vec3.dot (Vec3.sub fv1 cExt) nRe := by
  rw [sweptScaled, Vec3.dot_sub_left, Vec3.dot_add_left, Vec3.dot_smul_left,
      Vec3.dot_smul_left, Vec3.dot_smul_left, Vec3.dot_sub_left, Vec3.dot_sub_left,
      Vec3.dot_sub_left]
  rw [Int.mul_sub, Int.mul_sub, Int.mul_sub]
  omega

end BlendGeometry.Swept3x2
