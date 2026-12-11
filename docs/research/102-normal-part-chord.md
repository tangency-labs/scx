# 102. A normal-part chord bound for proved NURBS meshes (PF2903)

PF2872 found that scx's proved meshes of a lofted skin hold far more points than the chord needs. The
aircraft fuselage loft at chord 0.1 has 143 586 triangles; the pin has 24 302. The cause is the bound.
`Grid::sag` charges a triangle the full second partials `|S_ij|`. On a loft most of `S_ij` lies along the
face: the sections' chord-length parameters run at uneven speeds. That part moves a triangle's points
along the surface, not off it. Over the skin's cells the full partials are 4.5 times the normal part, and
47 times at the 90th percentile. A bound that charges the normal part plus a second-order slip term was
simulated at about 12 000 to 14 000 points. The pin lays 12 383 vertices; scx lays 70 672 now
(88 "PF2872 slice 1 as built").

This section is the proof design, written before any code: the bound, both directions of the chord
contract, the fallback where the argument does not reach, what `bend_of` already encloses, and the cost.
It goes to an adversarial review before it is built.

Trust: the bound and both directions are PROVED here on paper; nothing is built. The point counts are
mesh-count-1's SIMULATION. Costs are MEASURED where §8 says so and ESTIMATED elsewhere.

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
- `X`: the boundary segments of `D`, the crease segments kept as constraint edges (`Grid::constrain`)
  and the pole lines.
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
  waived kinks (`creases_of`, whose hinge charge is taken at the whole box's width). Each direction pays
  `2 delta`, as today. Everything below is on the net.
- **A2 (inherited): no triangle crosses a crease.** Each triangle lies in a region where the net is
  `C^1` with bounded second partials, so Taylor's integral remainder holds along any segment inside it.
- **A3 (new): enclosures cover every pair of points.** `bend_of` builds `n = s_u × s_v` and `s_ij` as
  separate interval enclosures over one box. Their dot product therefore encloses `n(x) · s_ij(y)` for
  every `x` and `y` in that box, not only for `x = y`. That is interval arithmetic's dependency loss,
  and here it helps. Dividing by `sqrt(det)`, with `det` a lower bound on `|n|²`, gives `l_ij` with
  `|N(x) · S_ij(y)| <= l_ij` for all `x, y` in the box. These are `luu`, `luv` and `lvv` in `bend_of`,
  already computed under an angle bound.
- **A4 (new): `least` bounds `lambda_min(G)` from below over the box.** It is `least_stretch`, already
  in `bend_of`, so `sigma >= sqrt(least)` there.

## 3. The per-point lemma

Fix `x` in `T`, and write `n = N(x)` and `e = e(x)`.

**(a) The normal part.** Taylor's integral form, with `sum w_i (p_i - x) = 0` for the barycentric
weights `w_i` of `x` and the corners `p_i`, gives

`e = sum w_i ∫_0^1 (1 - t) D²S(x + t e_i)[e_i, e_i] dt`, with `e_i = p_i - x`.

Every `x + t e_i` lies in `T`. Dot the equation with `n`. Then `|n · D²S(y)[d, d]| <= l_0 d_u² +
2 l_1 |d_u d_v| + l_2 d_v²` for `y` in `B_T` (A3). Popoviciu and Cauchy-Schwarz bound the weighted
moments, exactly as `Grid::sag` does. So

`|n · e| <= A_T = min(m_II R² / 2, axes(l))`,

where `m_II` is the largest eigenvalue of `[[l_0, l_1], [l_1, l_2]]`. This is `m2` in `bend_of`.
`A_T <= F_T` always, because `l_ij <= q_ij` (`along_n` takes the less of the two).

**(b) The slip.** Let `e_T = e - (n · e) n`, the part of `e` in the tangent plane. Then `|e_T| <=
|e| <= F_T`. Set `h = G(x)⁻¹ J(x)ᵀ e_T`, so that `J(x) h = e_T` exactly and `|h| <= F_T / sigma_T`,
which is `rho_T`.

**(c) The foot.** For `lambda` in `[0, 1]`, let `y = x + lambda h`. If the segment `[x, y]` meets no
point of `X`, then

`S(y) = S(x) + lambda e_T + r`, with `|r| <= M'_T lambda² |h|² / 2`,

where `M'_T` is `m` (the full eigenvalue bound) over `B_T` grown by `rho_T`. So

`L(x) - S(y) = (1 - lambda) e_T + (n · e) n - r`, and

`g(lambda) = |L(x) - S(y)| <= sqrt((1 - lambda)² |e_T|² + (n · e)²) + lambda² M'_T rho_T² / 2`.

`g` is convex: it is the norm of an affine function plus a convex quadratic. So `g(lambda) <=
max(g(0), g(1))`, and

- `g(0) = |e(x)| <= F_T`: today's witness;
- `g(1) <= N_T = A_T + M'_T rho_T² / 2`: the **normal bound**.

**Grown box.** `rho_T` and `M'_T` are read on boxes known before `M'_T` is needed. `sigma_T` comes from
the triangle's own cells or box, because `h` uses `J` at `x` only. The grown box is then `B_T ⊕ rho_T`.
There is no circular dependency, so no fixed point is needed here. `M'_T` is read off the grid's cells
over the grown box (`Grid::bend_at` on the wider box). That is a cell lookup, not a new enclosure.

## 4. Both directions: one map, a strip and Brouwer

Set up the following, per face, before the lattice is laid.

- `P`: the union of cells with no normal bound. These are cells where `least` is not proved above 0 (a
  pole's neighbourhood, parallel first partials), and cells where `bend_of` gives no `Bend`.
- `rho̅`: the most slip any normal-held triangle is allowed. It is not an arbitrary constant: it is the
  largest `F_lat / sigma_C` over the cells `C` outside `P`, where `F_lat` is the full sag of the lattice's
  own triangle at the side the normal bound lays in that cell (§6). A triangle with `rho_T > rho̅` is
  split, which shrinks `F_T` and so `rho_T`.
- `Y = {x in D : dist(x, X ∪ P) < rho̅}`: the **strip**.
- `chi(x) = min(1, dist(x, X ∪ P) / rho̅)`, which is continuous, 0 on `X ∪ P` and 1 off `Y`.
- `Phi(x) = x + chi(x) h(x)` (with `Phi = id` on `X ∪ P`).

**The triangle rule** (with `c' = c - 2 delta`):

1. A triangle that meets `Y` needs `F_T <= c'`. This is today's test.
2. A triangle with any point outside `X ∪ P` needs `N_T <= c'`, `sigma_T > 0` and `rho_T <= rho̅`.
   Here `sigma_T` is read over its cells outside `P`.

A triangle inside the strip and off `P` needs both tests. A triangle off the strip needs only (2). A
triangle wholly inside `P` needs only (1).

**Phi is continuous.** `h` is continuous wherever `G` is invertible and `N` continuous, so off `X ∪ P`,
since `L` is continuous and piecewise linear and `S` is `C^1` (A2). Near `X ∪ P`, `chi -> 0` and `|h|
<= rho̅`, so `chi h -> 0`.

**Phi stays clear of `X ∪ P`, and inside `D`.** `|chi(x) h(x)| <= (dist(x, X ∪ P) / rho̅) rho̅ =
dist(x, X ∪ P)`. So the segment `[x, Phi(x)]` lies in the open ball about `x` that misses `X ∪ P`. It
crosses no crease, pole or boundary, so `Phi(x)` is in `D`, and §3(c) holds along it. Also
`|chi h| <= rho_T`, so the segment lies in `B_T ⊕ rho_T`, where `M'_T` holds.

**Per point:** `|L(x) - S(Phi(x))| <= c'` for every `x` in `D`.

- With `chi(x) = 0`, this is `|e(x)| <= F_T <= c'`. Here `x` is in `Y`, so rule 1 applies.
- With `chi(x) = 1`, it is `g(1) <= N_T <= c'` (rule 2).
- In between, `x` is in `Y` and off `X ∪ P`, so both rules hold, and convexity gives `g(chi) <= max(F_T,
  N_T) <= c'`.

**(F) forward.** For `x` in `T`, the face point `S(Phi(x))`, which is in `S(D)` (A0), lies within `c'` of
`L(x)` on the net. Add `2 delta` (A1).

**(R) reverse, the fixed point.** Take a face point `S(q)`, `q` in `D`.

- **Case 1: `dist(q, X ∪ P) < rho̅`.** Then `q`'s triangle meets `Y`, so it holds `F_T <= c'` (rule 1),
  and `L(q)` is within `c'` of `S(q)`. This is the **boundary fallback**: today's witness, kept wherever
  the slip could leave the face, cross a crease or reach a pole.
- **Case 2: `dist(q, X ∪ P) >= rho̅`.** Then the closed ball `K = B̄(q, rho̅)` lies in `D` and meets no
  crease or pole. Let `T_q(x) = q - chi(x) h(x)` on `K`. It is continuous, and `|T_q(x) - q| <= rho̅`, so
  `T_q` maps `K` into `K`. Brouwer's theorem gives a fixed point `x* = T_q(x*)`, so `Phi(x*) = q`. By
  the per-point bound, `L(x*)` is within `c'` of `S(q)`.

Both directions hold with the same `c' + 2 delta <= c`. The face's recorded `Mesh::chord_bound` is the
largest over its triangles of the test each one passed, plus `2 delta`. For a triangle that passed both,
that is the larger of `F_T` and `N_T`. No degree theory is needed. Brouwer on a disc
suffices, because Case 1 takes every point whose disc would leave `D` or meet `X ∪ P`.

**Termination.** Refinement splits a triangle that fails its rule. As a triangle shrinks, `F_T`, `A_T`
and `rho_T` fall to 0. `sigma_T` stays above 0 for any triangle off `P`, because its cells are off `P`.
So both tests eventually pass, and refinement ends as it does today. The rule is local and static. `Y`
depends only on `X`, `P` and `rho̅`. `X` changes only when shaping cuts a boundary segment, and then the
face is planned again. An accepted triangle never needs a second look because a neighbour was split.

**Why the strip is static.** A first draft let `chi` drop to 0 on any triangle that failed rule 2. Then
`chi` follows the mesh. One split can turn an accepted neighbour into a strip triangle, and acceptance
stops being final. Fixing `P` from the cells up front avoids that. A triangle off `Y` that passes `F` but
fails `N` is split, not excused. That is rare: `N_T <= A_T + M' F_T² / (2 sigma²)`, and `A_T <= F_T`.

## 5. Where `bend_of` already supplies each enclosure

| needed | read from | cost today |
|---|---|---|
| `q` (`|S_ij|`), `m`, `F_T` | `Seconds` (`second_partials_most`) | already paid, every box |
| `l_ij` (A3), `m_II` | `bend_of` `along_n`, `m2` | paid only under an angle bound |
| `sigma_T` (A4) | `bend_of` `least_stretch` | paid only under an angle bound |
| `M'_T` over the grown box | the cells' `m` (`Grid::bend_at` on `B_T ⊕ rho_T`) | a lookup |
| `turn` or `r` (for §5.1) | `bend_of` | paid only under an angle bound |
| `P` | cells whose `least` is 0 or whose `Bend` is `None` | read when the grid is built |

`Bend` would carry `l` (three floats) and `sigma` (one) beside `q`. Under an angle bound, every
enclosure the bound needs is already computed and then dropped. Under the chord alone (`tessellate`, and
SolidCraft's touch meshing, capture #813: `angle: None`), `bend_of` returns early after `Seconds`. There
the bound needs `partials_over::<2>` per box, plus a cross product, three dot products and
`least_stretch`. That is the new cost (§8).

### 5.1 A triangle across several cells

`Grid::bound_in` first reads the cells a triangle crosses (`bend_at`), and their maximum. Each cell's
`l_ij` covers pairs of points inside that one cell (A3), not one point in cell `A` and one in cell `B`.
So the cells' maximum needs a correction:

`|N(x) · S_ij(y)| <= |N(y) · S_ij(y)| + |N(x) - N(y)| |S_ij(y)| <= l_ij + Theta_T q_ij`,

with `Theta_T = min(turn · diam(T), r0 wu + r1 wv)`, the normal's proved turn across the triangle. These
are the rates `Grid::turns` already uses, read over the same cells. Take `min(l_ij + Theta_T q_ij,
q_ij)`. mesh-count-1's simulation (`corrsim.py`) used this corrected form, so its 12 000 to 14 000 count
already pays for it. A triangle that fails on the cells falls back to its own box's `Bend`, as today, and
there one enclosure covers every pair with no correction. A triangle inside one cell (or one `fine`
quarter) also needs none.

## 6. The lattice and the strip

- **Off the strip,** the lattice side is set by the normal bound. `Grid::side` reads `axes(l)` plus the
  slip term at that side in place of `axes(q)`. The slip term is `M' (F_lat / sigma)² / 2`, where
  `F_lat` is the full sag at that side.
- **In the strip,** points are laid at today's full-bound side.
- **`rho̅`** is the largest `F_lat / sigma_C` over cells off `P`. It is fixed once the cells' sides are
  known, before any point is laid.
- **The strip's width** is `rho̅` in the scaled `uv`. On the loft that is about `F_lat / sigma`: a few
  chords, against full-bound triangles of about 3 mm at chord 0.1 (§8). So the strip is about one row of
  today's triangles along each boundary and crease: on the order of 10^3 extra points on the loft (its
  two end sections and the seam), against a saving of about 55 000. On a many-faced body such as capture
  #813, the strip is a larger share of each small face. ESTIMATED; the first built slice measures it.

## 7. What the review should attack

1. **A3.** Check that every enclosure in `j` is over the one box `uv`. `j.get(p, q)` comes from one
   `partials_over::<2>` call, and `n = cross(su, sv)` comes from the same call. Also check that
   `along_n`'s `.min(most)` keeps a bound.
2. **The grown box near the net's domain edge.** `seconds_over` clamps a box to the domain. A grown box
   that reaches past it would read the edge span's partials continued. The strip keeps every slip
   segment inside `D`, and `D` lies inside the domain up to a pcurve's rounding (`ROUNDING`). Check that
   `M'` is read over cells inside the domain.
3. **Waived kinks** (`creases_of` with a budget). The net is only `C^0` there, with a hinge. A1 says the
   hinge's charge is in `delta` at the whole box's width, so a slip segment across a waived line is
   covered. Confirm that the Taylor remainder in §3(c) may run over the hinged net once `delta` is paid.
   The `C^1` replacement carries the remainder, and the hinge goes to the gap.
4. **Periodic copies and unrolled nets** (`unrolled`, `apart`): a slip segment across the net's cut.
5. **Consumers of the same-parameter pairing.** Mesh vertices stay exactly on the surface. But under this
   bound a triangle's inner point `L(x)` is no longer within `c` of `S(x)` at the same `uv`; it is only
   within `c` of the face. Any consumer that reads `S` at a triangle's barycentric `uv` and expects the
   chord there would see up to `F_T`. The display plan's shader evaluates the form at nodes, and the
   oracles' `volume_gap` uses the distance contract, so neither is affected. The adversarial pass should
   still list every reader of `Mesh::chord_bound` and `FacePlan::uv`.
6. **Sampled grids.** `Grid::sampled` (Defer) measures the sag and is not touched. PF2902 is that path's
   row.

## 8. Cost

**Display Prove (angle set).** There is no new enclosure. `l`, `least` and the rates are computed for
every box today and dropped. The added work per triangle test is:

- one `bend_at` over a box grown by `rho_T`, a cell lookup;
- a strip query against nearby boundary and crease segments and `P` cells;
- about 20 flops.

The test runs on far fewer triangles, because the loft goes from about 70 000 points to about 13 000
(simulated). So the op should get cheaper, not dearer.

**Chord alone (`tessellate`; capture #813, PF2886's hot spot).** Every box `bend_of` reads now also needs
the jet. That was measured as the cost of computing the jet, cross product, dot products and
`least_stretch` for every box `bend_of` reads, results discarded, at today's box counts (scx-tess test
profile, one core, `instructions:u`, best of 3; probe `CP_JET`, never committed):

| case (op = run minus load-only run) | `bend_of` calls | today | with the jet | added | added per call | pin |
|---|---|---|---|---|---|---|
| loft, `tessellate` 0.1 | 70 961 | 6.83G | 15.20G | +8.37G (+122%) | 118k | 0.64G (`plan`; 88 PF2872) |
| capture #813, `display_plan` Prove, `angle: None` | 2 752 473 | 191.3G | 480.8G | +289.5G (+151%) | 105k | no pin record |
| loft, `display_plan` Prove with `DISPLAY_ANGLE` | 1 090 821 (all with the turn) | 169.8G | (jet already paid) | 0 | 0 | |

Most of the calls are the grid's cells, and a cell never crosses a knot line. On the loft, the 3300
`u` knots set the cell count, not the lattice side. So a larger side does not shrink this cost much.
**Read as is, the jet route more than doubles the chord-only op on both cases.** That is a slow-down
the review has to rule on before code. Two ways to avoid it:

- **(a) Control-net enclosures.** Bound `l_ij` and `sigma` from the net, as `second_partials_most`
  does for `|S_ij|`. `|N(x) · S_ij(y)| <= |n0 · S_ij(y)| + |N(x) - n0| |S_ij(y)|` for the cell centre's
  unit normal `n0`. The first term is the same Bernstein differences dotted with `n0` before their
  length is taken. The second needs a bound on the normal's lean over the cell, and `sigma` needs one on
  the first partials, both from the first differences' hulls. No jet. The cost is near that of
  `Seconds`. It is looser where the cell turns a lot, which the triangle's own box covers, as now.
- **(b) The jet only where the full test fails.** Read the jet lazily, per cell (`OnceCell`, as
  `Grid::fine`), and per triangle box. Only after `F_T` fails, and only for the lattice's sizing where
  the full side is short of the normal side. It still pays once per cell on the loft, since the
  lattice needs `l` everywhere.

(a) is the one to review. (b) alone does not meet the bar.

Under an angle bound (display Prove), `l`, `least` and the rates are already paid on every box, and the
bound adds only cell lookups. The probe's display Prove on the loft gives 1 494 triangles in
`plan.mesh()` from 169.8G and 1.09M turn-carrying `bend_of` calls. 88's PF2872 table had 1 742 872
triangles. That difference is not this row's; it is flagged to the coordinator.

## 9. Order of work if the review passes

1. **`Bend` carries `l` and `sigma`.** Under the chord alone, read them by the route the review picks in
   §8 ((a) unless it is refuted). Under an angle bound, keep them from the jet already read. Add the triangle rule (§4) and the strip query. Keep today's lattice. That proves the
   test before the lattice moves, with unit tests:
   - a loft whose sections run at uneven speeds, held where the full bound refuses;
   - a measured two-sided deviation (each triangle cut, feet by `Surface::invert`) under `c` on both
     sides;
   - a boundary strip triangle held to the full bound.
2. **The lattice off the strip at the normal side** (§6). Then measure the loft and capture #813 against
   the pin.
3. PF2901 (refine on elongated triangles) is not needed for this. It is needed for a per-direction
   lattice.
