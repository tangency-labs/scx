# 102. A normal-part chord bound for proved NURBS meshes (PF2903)

PF2872 found that scx's proved meshes of a lofted skin hold far more points than the chord needs. The
aircraft fuselage loft at chord 0.1 has 143 586 triangles; the pin has 24 302. The cause is the bound.
`Grid::sag` charges a triangle the full second partials `|S_ij|`. On a loft most of `S_ij` lies along the
face: the sections' chord-length parameters run at uneven speeds. That part moves a triangle's points
along the surface, not off it. Over the skin's cells the full partials are 4.5 times the normal part, and
47 times at the 90th percentile. A bound that charges the normal part plus a second-order slip term was
simulated by mesh-count-1 at about 12 000 to 14 000 points. The pin lays 12 383 vertices; scx lays
70 672 now (88 "PF2872 slice 1 as built").

This section is the proof design, written before any code: the bound, both directions of the chord
contract, the fallback where the argument does not reach, the enclosures each term reads, and the cost.

**Revision 2 (12-11), after the adversarial review** (verdict "sound with fixes"). It closes the review's
items 1 (every C0 line, §2 and §3.1), 2 (`M'` off `P`, §3), 3 (the lean across cells under the chord
alone, §5.1), 4 (route (a) specified, §8.1), 5 (a per-region strip, §4), 6 (no triangle off the strip is
held tighter than today, §4), 7 (rounding, §9) and 8 (consumers, §7). It re-simulates the counts with the
terms the review asked for (§10). **The result changes the recommendation: with every term charged, the
loft's gain mostly does not survive** (§10, §11). The proof is sound; the bound it proves is too loose
where the gain was meant to come from.

Trust: the bound and both directions are PROVED here on paper; nothing is built. The point counts are
SIMULATED (§10, this revision's own simulation on the grids' real cells). Route (a)'s cost is MEASURED
(§8.1); the jet route's cost is MEASURED (§8). The first revision's display-Prove numbers are withdrawn:
they were measured while the skin face was refused (PF2907).

## 1. The contract and what it rests on today

`TessSpec` (scx-tess-model `spec.rs`) promises two things for chord `c`:

- **(F) forward.** Every point of a triangle lies within `c` of the face.
- **(R) reverse.** Every point of the face lies within `c` of the mesh.

Today both rest on one same-parameter pairing (scx-tess `grid.rs` module docs). Let `x` be a point of a
triangle `T` in the face's scaled `uv`, `L` the triangle's affine map, `S` the surface and
`e(x) = L(x) - S(x)`. Then `|e(x)| <= F_T`, the full bound:

`F_T = min(m R² / 2, (q0 wu² + 2 q1 wu wv + q2 wv²) / 8)`,

where `q = (|S_uu|, |S_uv|, |S_vv|)` is bounded over the triangle's box. One witness serves both ways:
`S(x)` for (F) and `L(x)` for (R). Every triangle must pass `F_T + 2 delta <= c`.

The normal-part bound keeps the witness for (F) near `S(x)` but moves it along the surface, to the foot
of `L(x)`. (R) then needs every face point to be such a foot, which takes a fixed-point argument (§4).

## 2. Notation and assumptions

Every bound below is read on the grid's net (the `read` net, or the face's own), in the scaled `uv` the
grid uses.

- `D`: the triangulated region in `uv`, the union of the face's triangles (closed).
- `X`: the boundary segments of `D`, the C0 knot lines kept as creases (`Grid::constrain`) and the pole
  lines.
- `H`: the other C0 knot lines of the net inside the box: the lines `creases_of` waives (their hinge
  charged to `delta`), including a periodic net's cut where `unrolled` reads it past the cut (a knot of
  multiplicity the degree in the repeated net, which `creases_of` keeps or waives like any other).
  **Every C0 line of the net is in `X` or in `H`.** A merged net (`coarse`) has its knots removed, so
  its dropped lines are in neither: its gap is in `delta`.
- `J(x) = [s_u s_v]`, `G = JᵀJ`, `N(x)` the unit normal. `sigma(x) = sqrt(lambda_min(G(x)))`, the
  least singular value of `J`.
- For a triangle `T`: `w = (wu, wv)` are its box's widths, `R` is its smallest enclosing radius and `B_T`
  is its `uv` box. `axes(k) = (k0 wu² + 2 k1 wu wv + k2 wv²) / 8`.

Assumptions. Each is either inherited unchanged from today's proof or new to this design.

- **A0 (inherited): `S(D)` is the face.** Today's proof bounds against `S(D)`, not the true trimmed
  region. The gap is the slivers between each pcurve and its `uv` chords. The edge meshes and the edge
  sampler's step cover them. Nothing here changes that.
- **A1 (inherited): the net is `delta` from the face.** The read net lies within `delta` of the face
  surface at the same `uv`, everywhere in the face's box. That includes merged spans (`coarse`) and
  the copies past a cut (`unrolled`). Each direction pays `2 delta`, as today. Everything below is on
  the net.
- **A2 (inherited, restated): the net is `S̃ + H`.** For each line `k` of `H`, across axis `a_k` at
  `t_k`, let `j_k` be the jump of the partial along `a_k` across it (`kink`, bounded above by `J_k`),
  and `H_k(x) = j_k (x_{a_k} - t_k)_+`, zero on the low side. Then `S̃ = S - sum_k H_k` is `C^1` off
  `X`, with the same second partials as `S` off the lines. Today's proof already rests on this
  (`creases_of`: "the surface as a C1 one plus a hinge"); A2 only names `S̃`. Each `H_k` is affine on
  each side of its line, so `L` of `H_k` errs by at most `J_k w_{a_k} / 4` on a triangle that crosses
  it, and by 0 on one that does not. `delta` holds `sum_k J_k W_k / 4`, `W_k` the face box's width across
  line `k` (`creases_of`'s charge).
- **A3 (new): enclosures cover every pair of points.** An enclosure of `n` and of `s_ij` over one box
  bounds `n(x) · s_ij(y)` for every `x` and `y` in that box, not only for `x = y`. §5 says which
  enclosure each route reads. Dividing by a lower bound on `|n|` gives `l_ij` with `|N(x) · S_ij(y)| <=
  l_ij` for all `x, y` in the box.
- **A4 (new): a lower bound `sigma_C` on `sigma` over each cell.** §5 and §8.1 say how it is read.

## 3. The per-point lemma, on `S̃`

Fix `x` in `T`, off `X`. Write `Ñ`, `J̃`, `G̃`, `sigmã` for `S̃`'s, `L̃` for the affine map of `S̃` at
`T`'s corners, `ẽ = L̃(x) - S̃(x)` and `n = Ñ(x)`.

**(a) The normal part.** Taylor's integral form on `S̃` (C^1 with bounded second partials, A2), with
`sum w_i (p_i - x) = 0` for the barycentric weights `w_i` of `x` and the corners `p_i`, gives

`ẽ = sum w_i ∫_0^1 (1 - t) D²S̃(x + t e_i)[e_i, e_i] dt`, with `e_i = p_i - x`.

Every `x + t e_i` lies in `T`. Dot the equation with `n`. On the far side of lines of `H`, `J̃ = J -
sum_k j_k e_{a_k}ᵀ`, so `Ñ` leans from `N` by at most `tilt`, the lean of a cross product whose factors,
at most `|s_u|` and `|s_v|` long, move by the summed slopes (`lean` in `grid.rs`, already read under an
angle bound; `Apart::slopes` of the kinks). So `|n · D²S̃(y)[d, d]| <= l̃_0 d_u² + 2 l̃_1 |d_u d_v| +
l̃_2 d_v²` with `l̃_ij = min(l_ij + tilt q_ij, q_ij)`, for `y` in `T` (A3, and §5.1 across cells).
Popoviciu and Cauchy-Schwarz bound the weighted moments, exactly as `Grid::sag` does. So

`|n · ẽ| <= A_T = min(m_II R² / 2, axes(l̃))`,

`m_II` the largest eigenvalue of `[[l̃_0, l̃_1], [l̃_1, l̃_2]]`. `A_T <= F_T`.

**(b) The slip.** `|ẽ| <= F_T` (the same `q` bounds `S̃`). Let `ẽ_T = ẽ - (n · ẽ) n` and `h = G̃(x)⁻¹
J̃(x)ᵀ ẽ_T`, so `J̃(x) h = ẽ_T` and `|h| <= F_T / sigmã_T = rho_T`, with `sigmã_T >= sigma_T -
hypot(slopes)` (a singular value moves by at most the change's norm).

**(c) The foot.** For `lambda` in `[0, 1]`, let `y = x + lambda h`. If the segment `[x, y]` meets no
point of `X ∪ P` (§4), then `S̃(y) = S̃(x) + lambda ẽ_T + r`, `|r| <= M'_T lambda² |h|² / 2`, where
`M'_T` is the largest `m` over the cells, **not in `P`**, that meet `B_T ⊕ rho_T` (review item 2: the
segment avoids `P` by §4, so `P`'s infinite `m` is never read). On the net,

`L(x) - S(y) = (1 - lambda) ẽ_T + (n · ẽ) n - r + sum_k [(L H_k)(x) - H_k(y)]`,

and `|(L H_k)(x) - H_k(y)| <= |(L H_k)(x) - H_k(x)| + |H_k(x) - H_k(y)| <= J_k (w_{a_k} / 4 [T crosses
k] + lambda rho_T)`. So

`g(lambda) = |L(x) - S(y)| <= sqrt((1 - lambda)² |ẽ_T|² + (n · ẽ)²) + lambda² M'_T rho_T² / 2 + E_H(lambda)`,

with `E_H` affine in `lambda`. `g`'s bound is convex: a norm of an affine function, a convex quadratic and
an affine term. So it is at most the larger of its ends:

- `g(0) <= F_T + sum_k J_k w_k / 4`: today's witness and today's hinge charge;
- `g(1) <= N_T + sum_k J_k (w_k / 4 + rho_T)`, `N_T = A_T + M'_T rho_T² / 2`: the **normal bound**.

**The hinge check (review item 1).** `delta` already holds `sum_k J_k W_k / 4`, paid once in each
direction's `2 delta`. A triangle passes the hinge check when `w_k / 4 + rho_T <= W_k / 4` for every line
`k` (in the same `uv` units). Then the hinge terms are inside what `delta` already charges. A triangle that
fails it adds the excess `sum_k J_k max(0, w_k / 4 + rho_T - W_k / 4)` to `N_T`. As `T` shrinks both
`w_k` and `rho_T` fall to 0, so the check never stops refinement. With `H` empty (no waived lines) all of
this is 0, `S̃ = S`, `tilt = 0`.

**Grown box.** `rho_T` and `M'_T` are read on boxes known before `M'_T` is needed. `sigma_T` comes from
the triangle's cells (A4). There is no circular dependency.

### 3.1 Why not put `H` in `X` (review item 1, the other fix)

Putting every waived line and the cut in `X` is also sound: the strip (§4) then runs along each, and §3
needs no hinge terms. It costs a strip on each line: on capture #813, 7 of 369 C0 lines are waived (3
faces); the loft has none. §10 measures both. Proving on `S̃` keeps the same lines out of `X`, so they
carry no strip, and it is what today's proof already does. **`S̃` is the design**; `H ⊂ X` is the
fallback if the build finds a line whose `J_k` is not bounded (then `creases_of` keeps it as a crease
anyway, and it is in `X`).

## 4. Both directions: one map, a per-region strip and Brouwer

Set up the following, per face, from the cells, before the lattice is laid.

- `P`: cells with no normal bound: no `Bend`, or `sigma_C - hypot(slopes)` not proved above 0 (a pole's
  neighbourhood, parallel first partials).
- `P_full`: cells off `P` where the normal bound's lattice side is no longer than the full bound's
  (review item 6: wherever `l ~ q`, as on cylinder- and sphere-like NURBS faces, `N_T > F_T`). These
  keep today's rule exactly.
- `Z = X ∪ P ∪ P_full`.
- `rho_C`: for a cell off `Z`, `F_lat / sigmã_C`, `F_lat` the full sag of the lattice's own triangle at
  the side the normal bound lays there. For a cell in `Z`, 0.
- `rhô(x) = max_C (rho_C - L dist(x, C))_+`, a fixed `L` in `(0, 1)` (§10 uses 1/2). It is
  `L`-Lipschitz, at least `rho_C` on `C`, and at least the least `rho_C` over cells off `Z` on their
  closure, so it is positive there. This is the **per-region slip** (review item 5): one large
  `F_lat / sigma` cell widens the strip only within `rho_C / L` of itself, not over the whole face.
- `Y = {x in D : dist(x, Z) < rhô(x) / (1 - L)}`: the **strip**.
- `chi(x) = min(1, dist(x, Z) / rhô(x))` off `Z`, 0 on `Z`. Continuous: `rhô` is continuous and
  positive off `Z`, and `chi <= dist(x, Z) / min rho_C -> 0` at `Z`.
- `Phi(x) = x + chi(x) h(x)`.

`chi`, `Phi` and `rhô` are proof devices. The build computes only the triangle rule and a conservative
strip test (§9).

**The triangle rule** (with `c' = c - 2 delta`):

1. A triangle that may meet `Y` needs `F_T <= c'` (today's test). The test may over-include (§9).
2. A triangle with any point off `Z` needs `N_T + (hinge excess) <= c'`, `sigmã_T > 0` and `rho_T <=
   rho_C` for every cell `C` off `Z` it meets. `sigma_T` and `M'_T` are read over its cells off `P`.

A triangle inside the strip and off `Z` needs both. One off the strip needs only (2). One inside `Z`
(wholly in `X ∪ P ∪ P_full`) needs only (1): **a face whose cells are all `P_full` is meshed exactly as
today** (review item 6's cylinders).

**Phi is continuous.** `h` is continuous off `X ∪ P`: `S̃` is `C^1` there (A2), `G̃` invertible
(`sigmã > 0`) and `L` continuous. `chi` is continuous, and `|chi h| <= dist(x, Z)` (below), so `chi h ->
0` at `Z`.

**Phi stays clear of `Z`, and inside `D`.** For `x` off `Z` in triangle `T`, `|h(x)| <= rho_T <=
rho_{C(x)} <= rhô(x)` (rule 2), so `|chi(x) h(x)| <= (dist(x, Z) / rhô(x)) rhô(x) = dist(x, Z)`. The
segment `[x, Phi(x)]` lies in the open ball about `x` that misses `Z`, so it crosses no crease, pole,
`P` cell or boundary. `Phi(x)` is in `D`, §3(c) holds along the segment, and the segment lies in `B_T ⊕
rho_T` off `P`, where `M'_T` holds.

**Per point:** `|L(x) - S(Phi(x))| <= c'` for every `x` in `D`.

- `chi(x) = 0` (`x` in `Z`): `|e(x)| <= F_T (+ hinge) <= c'`, rule 1, since `x`'s triangle meets `Z ⊂
  closure(Y)`.
- `chi(x) = 1`: `g(1) <=` rule 2's bound.
- In between: `dist(x, Z) < rhô(x) <= rhô(x) / (1 - L)`, so `x` is in `Y` and off `Z`, both rules hold,
  and convexity gives `g(chi) <= max(g(0), g(1)) <= c'`.

**(F) forward.** For `x` in `T`, `S(Phi(x))` is in `S(D)` (A0) and within `c'` of `L(x)` on the net. Add
`2 delta` (A1).

**(R) reverse, the fixed point.** Take a face point `S(q)`, `q` in `D`, and `r = rhô(q) / (1 - L)`.

- **Case 1: `dist(q, Z) < r`.** Then `q` is in `Y`, its triangle meets `Y` and holds `F_T <= c'`
  (rule 1), and `L(q)` is within `c'` of `S(q)`: the **boundary fallback**, today's witness.
- **Case 2: `dist(q, Z) >= r`.** The closed ball `K = B̄(q, r)` lies in `D` (`∂D ⊂ X`). Let `T_q(x) = q
  - chi(x) h(x)` on `K`, continuous. For `x` in `K`, `|T_q(x) - q| <= |h(x)| <= rhô(x) <= rhô(q) +
  L |x - q| <= rhô(q) + L r = r`, so `T_q` maps `K` into `K`. Brouwer gives `x* = T_q(x*)`, so `Phi(x*) =
  q`, and by the per-point bound `L(x*)` is within `c'` of `S(q)`.

Both directions hold with the same `c' + 2 delta <= c`. The face's `Mesh::chord_bound` is the largest
over its triangles of the test each passed, plus `2 delta`; for a triangle that passed both, the larger
of the two. Brouwer on a disc suffices: Case 1 takes every point whose disc could leave `D` or meet `Z`.
With `L = 0` and `rhô = max rho_C` this is the first revision's face-wide strip.

**Termination.** Refinement splits a triangle that fails its rule. As a triangle shrinks, `F_T`, `A_T`,
`rho_T` and the hinge excess fall to 0, and `sigmã_T` stays above 0 off `P` (its cells are off `P`). So
both tests eventually pass. `Y` depends only on `Z` and the cells' `rho_C`, all fixed before the lattice:
an accepted triangle never needs a second look because a neighbour was split.

## 5. Where each enclosure comes from

| needed | angle bound set (display Prove) | chord alone (`tessellate`, capture #813) |
|---|---|---|
| `q`, `m`, `F_T` | `Seconds` (`second_partials_most`) | the same |
| `l_ij` (A3) | `bend_of` `along_n` over the jet (paid today) | route (a): the `Form`s of `Seconds`, dotted with the cell's `n̂0` (§8.1) |
| `sigma_C` (A4) | `least_stretch` over the jet (paid today) | route (a): §8.1 |
| lean across cells (§5.1) | `turn` / `r` (paid today), or route (a)'s | route (a): `lean_C` and `n̂0` spread |
| `M'_T` | cells' `m` off `P` over `B_T ⊕ rho_T`: a lookup | the same |
| `tilt`, `slopes` | `Grid::apart` (paid today) | the same, from `creases_of` |
| `P`, `P_full`, `rho_C` | from the cells, when the grid is built | the same |

`Bend` would carry `l` (three floats), `sigma` (one), `n̂0` (three) and `lean` (one) beside `q`.

### 5.1 A triangle across several cells (review item 3)

A cell's `l_ij` covers pairs inside that one cell (A3). Cells are cut inside knot spans, and on the loft
nearly every lattice triangle crosses cells. For `x` in cell `A`, `y` in cell `B`:

`|N(x) · S_ij(y)| <= |N(y-side reference) · S_ij(y)| + |N(x) - reference| |S_ij(y)|`.

- **Under an angle bound** (as the first revision): `l_ij + Theta_T q_ij`, `Theta_T = min(turn
  diam(T), r0 wu + r1 wv)`.
- **Under the chord alone** (no turn: `bend_of` returns `turn = r = inf` without an angle), route (a)
  gives each cell a unit reference `n̂0_C` and a proved `lean_C >= |N(x) - n̂0_C|` over it (§8.1). With
  `ln_C,ij >= |n̂0_C · S_ij(y)|` over `C`,
  `|N(x) · S_ij(y)| <= ln_{B,ij} + (lean_A + |n̂0_A - n̂0_B|) q_ij`.
  So `l_T,ij = min(max_C ln_C,ij + Theta_T q_ij, q_ij)` with **`Theta_T = max_{C in T} lean_C + 2
  max_{C in T} |n̂0_C - n̂0_{C0}|`** for any one cell `C0` of `T` (triangle inequality; linear in the
  cells read). This is the per-block enclosure the review asked for, and it needs no turn rate.
- A triangle that fails on its cells falls back to its own box (`bound_in`, as today). Route (a) over
  `B_T` itself gives `l_T = min(ln_T + lean_T q_T, q_T)`, with one box enclosing every pair: no spread
  term, and `lean_T` of the triangle's size, not the cell's.

## 6. The lattice and the strip

- **Off the strip,** the lattice side is set by the normal bound: `Grid::side` reads `axes(l)` plus the
  slip term at that side in place of `axes(q)` in cells off `Z`. A cell where that side is not longer
  than today's is `P_full` and keeps today's side.
- **In the strip,** points are laid at the side both rules allow.
- The strip's width is `rhô / (1 - L)` per region, a few `F_lat / sigma` (§10 measures it). The first
  revision's "one row of 3 mm triangles" was not derived and is replaced by §10's counts.

## 7. Review items and where they are closed

1. C0 lines: §2 (`X ∪ H` holds every C0 line, the cut included), §3 (proved on `S̃` with `tilt`,
   `sigma - slope`, and the hinge check against `delta`'s `J W / 4`), §3.1 (`H ⊂ X` measured as the
   alternative). `Phi` is continuous because `S̃` is `C^1` off `X`.
2. `M'` read over cells off `P` only (§3(c)); the slip segment avoids `P` (§4).
3. The chord-only lean: §5.1 (per-block `Theta_T` from route (a)), and the triangle's own box.
4. Route (a): §8.1.
5. Per-region `rhô` (§4), measured with interior C0 lines (§10).
6. `P_full` (§4): no triangle off the strip is held to a tighter test than today; such cells are counted
   in §10.
7. Rounding: §9. The strip test over-includes.
8. Consumers: scx `Mesh` carries no `uv`; mesh corner normals are exact; `Mesh::chord_bound` is read only
   in scx-tess and the testkit oracles (distance contract). **SolidCraft answered (12-11): it never
   evaluates a surface at a `uv` interpolated across a triangle.** Its CPU mesh has no `uv`; its GPU path
   evaluates the plan's `uv` only at the plan's own nodes, with flat triangles between them (no
   sub-tessellation or displacement); picks keep the 3-D triangle point and project it exactly
   (`face_uv` or the closest point), gated by distance. It relies only on the two-sided 3-D bound, so
   tangential slip is fine. Closed.

Also still open from the first revision, unchanged: `seconds_over` clamps a box to the domain; the slip
segments lie in `D`, inside the domain up to `ROUNDING`, so `M'` is read over cells inside it.
`Grid::sampled` (Defer) is not touched (PF2902).

## 8. Cost

**The jet route (rejected).** Reading `partials_over::<2>`, the cross product, three dot products and
`least_stretch` for every box `bend_of` reads under the chord alone, results discarded (scx-tess test
profile, one core, `instructions:u`, best of 3; probe `CP_JET`, never committed):

| case (op = run minus load-only run) | `bend_of` calls | today | with the jet | added | per call | pin |
|---|---|---|---|---|---|---|
| loft, `tessellate` 0.1 | 70 961 | 6.83G | 15.20G | +8.37G (+122%) | 118k | 0.64G (`plan`; 88 PF2872) |
| capture #813, `display_plan` Prove, `angle: None` | 2 752 473 | 191.3G | 480.8G | +289.5G (+151%) | 105k | no pin record |

The jet's `l` is also loose over a cell: on the loft's 13 400 cells `q / l_jet` has median 1.06 (route
(a): 3.6), because each coordinate's interval loses the cancellation. So the jet route is rejected on
both cost and tightness. (The first revision's display-Prove row is withdrawn: PF2907.)

### 8.1 Route (a): control-net enclosures from `Seconds`' forms

`second_partials_most` (scx-nurbs-surface `seconds.rs`) already restricts each piece to the box and
writes `S = A + z`, `z = X / w`, as `Form`s over `[-1, 1]²`: `at + x dx + y dy` within `off`. It
already builds `z_u`, `z_v`, and `S_uu`, `S_uv`, `S_vv` as vector forms before taking their lengths.
Route (a) reads, per piece of a cell's box:

- `S_u = z_u + 2 A.dx / h_u`, `S_v = z_v + 2 A.dy / h_v` (the affine part's constant partials added to
  `at`);
- `n = S_u × S_v` as a form: `at = a.at × b.at`, `dx = a.dx × b.at + a.at × b.dx` (`dy` alike), and
  `off` bounded as `Form::times` bounds a product (`|a × b| <= |a| |b|`), rounded up;
- `n0 = n.at` (a float vector), `|n0|` rounded down, `n̂0 = n0 / |n0|`, and `dn = |n.dx| + |n.dy| +
  n.off` (rounded up), so `|n(x) - n0| <= dn` over the box;
- **lean:** `|N(x) - n̂0| <= 2 dn / |n0|` (`|a/|a| - b/|b|| <= 2 |a - b| / |b|`), plus the rounding of
  `n̂0`'s length (§9). Where `dn >= |n0|` there is no lean: the cell is in `P`;
- **`ln_ij`:** each `S_ij` form dotted with `n̂0` (`at`, `dx`, `dy` dotted, `off` times `|n̂0|`), its
  `range()[0]`: `|n̂0 · S_ij(y)| <= ln_ij` over the box. `l_ij = min(ln_ij + lean q_ij, q_ij)` over the
  cell (A3 holds: `n̂0` is fixed and `y` free; `lean` holds for every `x`);
- **`sigma`:** the larger of `sigma(J(c)) - sqrt(ds_u² + ds_v²)` (`J(c) = [S_u.at S_v.at]`, its least
  singular value from `least_stretch` on point intervals, rounded down; `ds = |dx| + |dy| + off` of each
  first-partial form; a singular value moves by at most the change's norm), and `(|n0| - dn) /
  sqrt((|S_u.at| + ds_u)² + (|S_v.at| + ds_v)²)` (`sigma_min sigma_max = |n|`), rounded down, 0 at least;
- scaled by `grid.scale` as `Seconds` is (`ln` as `q`; `S_u` by `1 / a`, `n` by `1 / (a b)`).

No jet. **Measured** (scx-tess test profile, one core, `instructions:u`, best of 3, every grid cell of the
face read once per pass; probe `zz_cost`, never committed): `second_partials_most` alone costs 43.1k a
box on the loft (13 400 cells, 20 passes) and 43.2k on capture #813 (531 886 cells); with route (a)'s
extra terms, **+3.0k a box (+7%) on the loft and +2.7k (+6%) on #813**. At the first revision's `bend_of`
counts that is about +0.21G on the loft's `tessellate` (6.83G today, +3%; the pin's `plan` is 0.64G) and
about +7.4G on #813's chord-alone Prove (191.3G, +4%; no pin record). ESTIMATED from the per-box figure;
the per-triangle own-box reads (§5.1) add a full `Seconds` read (43k) for each triangle that falls back
to its box, as today's fallback already does.

## 9. Rounding (review item 7)

Every new quantity is rounded the safe way, in the crate's idiom (`(1 ± k ε)` factors, `ROUND` in
`seconds.rs`):

- up: `ln_ij` (the form's `range()[0]` is already outward; the dot adds `ROUND` times its size), `dn`,
  `lean` (`2 dn / |n0|` times `1 + 8ε`, plus `4ε` for `n̂0`'s length), `|n̂0_A - n̂0_B|` (times `1 + 8ε`,
  plus `4ε`), `Theta_T`, `l̃_ij`, `tilt`, `rho_T = F_T / sigma_T`, `M'_T rho_T² / 2`, `N_T`, the hinge
  terms `J_k (w_k / 4 + rho_T)`, `rho_C`, `rhô`'s cone values;
- down: `|n0|`, `sigma` (both forms), `sigmã = sigma - hypot(slopes)`, every distance to `Z`;
- **the strip test over-includes**: a triangle is treated as meeting `Y` when a lower bound of `dist(B_T,
  Z)` is below an upper bound of `rhô` over `B_T` over `1 - L` (`rhô`'s upper bound per cell, precomputed:
  `max_C' (rho_C' - L dist_lower(C', C))`). Treating a triangle as in the strip only adds rule 1, which
  is always sound; skipping rule 1 is what must never happen.

Inherited, unchanged, not this row's: `Grid::sag` reads the triangle's shape from rounded scaled `uv`
with a `(1 + 8ε)` factor that is not an enclosure, and accepts `sag <= chord (1 + 1e-12)` (`SLACK`).
These need their own row (to be filed by the coordinator).

## 10. Re-simulation (review items 4, 5, 6)

**Method.** A probe (never committed) dumps every cell of each NURBS face's real `Grid` at the chord:
its box, scale, `m`, `q` (the cell's `Bend`), the jet's `l` and `least`, route (a)'s `ln`, `n0`, `dn`,
`S_u`, `S_v` and their spreads, every C0 line (kept or waived), `Grid::apart`'s slopes, and the face's
pcurves. A script (`newsim.py`, mesh-count-1's `corrsim.py` method: per cell, the largest lattice
triangle box over 13 aspects, points = area over box area) then applies this revision's rule with
every term: `Theta_T` over the cells a triangle and its slip reach, `M'` off `P` over the same window,
`sigma` and `rho_C` per cell, `P` and `P_full`, the per-region strip with `L = 1/2` around `Z` (the
pcurves, kept creases, `P`, `P_full`), both rules in the strip, and on faces with waived lines both
`S̃` (with `tilt` and `sigma - slope`) and `H ⊂ X`. Counts are in the simulation's unit; the full-bound
column is today's bound on the same cells. Variants of the lean:

- **cell:** route (a) per cell, `Theta_T` as §5.1 (what the chord-alone build would prove from cells);
- **tri:** each triangle read on its own box (`lean` scaled from the cell's to the triangle's
  diagonal, a model, not a measurement): the best route (a) can do with one `Seconds` read per triangle;
- **ideal:** no lean (`Theta = 0`): an upper bound on any enclosure route, not provable as is.

**Loft (`fus-control`, one skin face, 13 400 cells, chord 0.1, no C0 lines).**

| | points (sim) | vs full | scaled to scx's 70 672 | P | P_full | strip points |
|---|---|---|---|---|---|---|
| full bound (today) | 18 533 | 1 | 70 672 | | | |
| cell (route (a), §5.1) | 18 362 | 0.991 | ~70 000 | 734 | 11 668 | 49 |
| tri (own box) | 15 924 | 0.859 | ~60 700 | 734 | 3 632 | 732 |
| ideal (no lean) | 12 555 | 0.677 | ~47 900 | 734 | 1 866 | 1 412 |
| pin | | | 12 383 vertices | | | |

Without `P_full`, per cell with only its own `m` and no strip: `l` alone (no slip) 6 168 (0.33);
`l` plus slip at the proved `sigma` 11 323 (0.61); the same with `sigma = 1` 7 252. So two terms take
the gain: the **lean** (review item 4: `lean_C` has median 0.32 rad on the loft's cells, and `lean q / ln`
has median 0.69 and 90th percentile 34, so the lean term is larger than the normal part on most cells
where `q / l` is large), and the **slip** (`sigma` has median 0.41 in the scaled `uv`, so `rho = F /
sigma` is 2.5 times the first revision's estimate, and `M' rho² / 2` is four to six times larger).
mesh-count-1's 12 000 to 14 000 took `sigma` as a fixed argument (1 in its runs), its own cell's `m`,
`min(F, N)` per cell, and a normal column from a dump that was not kept; none of those is what the proof
can charge.

**Capture #813 (aircraft body, 17 NURBS faces, 531 886 cells, chord 0.1046; 154 analytic faces untouched;
369 C0 lines, 7 waived on 3 faces).**

| | points (sim) | vs full | P cells | P_full cells | strip points |
|---|---|---|---|---|---|
| full bound (today) | 25 204 | 1 | | | |
| cell (route (a), §5.1) | 24 391 | 0.968 | 7 834 | 367 887 | 777 |
| tri (own box) | 22 073 | 0.876 | 7 834 | 118 069 | 2 291 |
| ideal (no lean) | 21 222 | 0.842 | 7 834 | 64 386 | 3 048 |

Per cell with no strip and no `P_full` (`quick.py`, over the faces' whole boxes, so its full count is
34 106): `l` alone 25 280 (0.74), `l` plus slip at the proved `sigma` 27 587 (0.81). #813's skins gain
less than the loft even in the limit: most of their cells have `l` near `q` (69% of cells are
`P_full` under route (a), 12% even with no lean), the cylinder-like case of review item 6, which `P_full`
now keeps at today's rule instead of making it worse. Four sliver faces (66, 67, 2128, 2130; 140 cells)
have pcurves the script's inside test misses and count 0 on every row. No pin record exists for #813.

**Strip and C0 lines (item 5).** The per-region strip costs little: on the loft 49 to 1 412 points (0.3% to 11% of the
total, the larger where the normal side is longer and so `rho_C` larger), on #813 777 to 3 048 (3% to
14%), within `rhô / (1 - L)` of the pcurves, the kept creases, `P` and `P_full`. #813's 362 kept C0 lines
are in `X` either way. Of its 7 waived lines, the 6 on faces 76 and 87 fall in `P` or `P_full` cells and
change nothing; the one on face 94 gives 709 points on `S̃` against 715 with it in `X` (ideal), 758
against 761 (tri), and the same under route (a) cells. So `S̃` and `H ⊂ X` differ by under 1% here; `S̃`
is kept because it charges nothing where a line is not crossed. The hinge check (§3) failed on no cell.

## 11. Recommendation and order of work

**Do not build slice 1 as written.** The proof holds with every term the review asked for, but the bound
it proves gives back little: about 1% on the loft and 3% on capture #813 from cells under the chord alone,
about 14% and 12% with a `Seconds` read per triangle, and at most about 32% and 16% with no lean at all, against the 5x the first revision
expected. `P_full` guarantees nothing gets worse; it does not make anything better.

The gain sits in two places a later design would have to reach:

1. **The lean.** A3's pairwise bound charges `|N(x) - N(y)| |S_ij(y)|`, and on a loft `|S_ij|` is mostly
   tangential, so the normal's turn across the triangle times the tangential second partial is charged
   in full. The term is really in `n(x) · e` (on a circle with an uneven speed, `n(x) · e` has a
   third-order term `turn × tangential slip`), but there it is only the chord's own sag read at a shifted
   point, so the true distance from `L(x)` to the face does not grow by it. Reaching it needs a lemma that compares
   with the normal at the foot rather than at `x`, or a reparametrisation that removes the uneven speed
   at its source (the loft maker's section parameters).
2. **The slip.** `M' rho² / 2` charges the full second partials to the slip, though only its normal part
   moves the foot off the surface; a second Newton step (or the foot itself, by a fixed point) would
   charge `l` there instead of `M'`. It needs `M' rho / sigma < 1` to converge, and on the loft that
   ratio is near 1.

Both are new designs beyond the first revision's scope. The coordinator decides whether PF2903 continues
on them or closes in favour of the source fix (1), or of PF2901's per-direction lattice. If it does
continue, the order stays: `Bend` carries `l`, `sigma`, `n̂0`, `lean` (route (a)); the triangle rule
(§4) with the strip test; unit tests (a loft held where the full bound refuses, a measured two-sided
deviation, a boundary strip triangle held to the full bound, a waived-line hinge check); then the
lattice off the strip.
