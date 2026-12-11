# 103: Loft sections on one shared knot vector (PF2908)

Status: design, revised after review (12-06 row date; written 12-11 by loft-fit-1, revised 12-11
by loft-fit-2 after loft-review-1). No kernel code yet. The probes that measured everything
below are outside the repository.

Revision 2 changes, against the review's numbered points:

1. §5: a section whose own sites are all in `U` is its drawn curve by exact knot insertion, not
   a least-squares fit; the up-front regularity check is the same subdivided Bernstein check
   as the fold check, with typed refusals for "not certified regular" and "pool exhausted,
   still undecided"; the `ROUNDING` snap happens before `D_k` is built and is certified.
2. §6: the certificate's scope is the sections, not the control net and not the skin.
3. §6: the window lemma is dropped from slice 1; its corrected form goes to the reach row.
4. §4: closed sections need at least 3 spans; the matching uses samples strictly inside each
   support; the `ROUNDING` merge applies to the merged breaks too.
5. §5: termination stands (at most `|pool|` rounds).
6. §2: the fold-free column is labelled as sampled.
7. §9: the third cheaper route is replaced; the precondition for code is measured (§9.1).
8. §2, §9.2: the 30x gap between the two `section_runs` figures is explained.

## 1. The question

SolidCraft decision 23: every loft fits its sections on one shared parameter list. SolidCraft
tried it by refitting the 28 fuselage sections through their own points at the mean chord
fractions (`interpolate_periodic`). That cut the u knots from 3281 to 121, but the sections
fold: their own spans are 0.1x to 3.1x the shared span, neighbours up to 13.6x apart, and the
skin's u control lines reverse by up to 179.96 deg. `refined_across` spends its three halvings
(v knots 26 to 201) and cannot clear folds in u.

PF2908 asks for a construction that provably does not fold:

- one common knot vector for all sections;
- each section fitted at its own parameters on it;
- a certified no-fold check;
- knot insertion where the check fails, with an argument that it ends.

The SolidCraft side will hand the loft its drawn points (one point set per section: closed or
open, end tangents for open ones, the plane). So the entry point takes drawn points per section
(§8).

## 2. Measurements on the 28 sections

The data are the 28 fuselage sections, 120 points each, closed. The drawn curve of a section is
what SolidCraft displays: `scx_planar::spline::fit_beziers(points, Closed)`. That is the cyclic
C2 cubic spline with chord-length parameters, with knots at the points.

Counts are instructions:u on one pinned P-core, best of 3, release build. Load
time is subtracted. "Dev" is the certified distance at the same parameter (`distance_by_span`).

| construction | u inner knots | worst u control-line turn | turns > 90 deg | worst column turn | dev from drawn curve | dev at drawn points | fold-free (sampled, not certified) | cost |
|---|---|---|---|---|---|---|---|---|
| PF2889 path (`section_runs`, one run a section) | 3305 | (drawn) | 0 | n/a | 0 (exact) | 0 | yes (as drawn) | 30.83G |
| pin `loft_runs(.., true, true)` on the same Bezier pieces | 3524 | (drawn) | 0 | n/a | 0 | 0 | yes (as drawn) | 6.38G |
| SolidCraft's: interpolate at mean fractions | 119 | 179.83 deg | 76 | 53.7 deg | 29.2 mm | 0 | **no** | (not measured) |
| interpolate at own fractions, shared knots, at most one point of each section a span (§2.1) | 394 | 168.2 deg | 7 | 40.7 deg | 2.70 mm | 6e-14 | **no** | (not measured) |
| **this design, zone 1e-5 (the resolution)** | **2165** | 10.4 deg | 0 | 33.8 deg | 9.4e-6 | 6.2e-6 | yes (sampled 0.99999998, §6) | 10.07G |
| this design, zone 1e-4 | 1391 | 10.4 deg | 0 | 33.8 deg | 9.4e-5 | 6.0e-5 | yes (0.99999906) | 7.72G |
| this design, zone 1e-3 | 691 | 13.9 deg | 0 | 33.8 deg | 9.8e-4 | 8.8e-4 | yes (0.99996) | 3.08G |
| this design, zone 1e-2 | 373 | 27.1 deg | 0 | 33.8 deg | 9.6e-3 | 6.8e-3 | yes (0.99988) | 2.00G |

The cost column is re-measured in revision 2 (§9.2): op only, the fit's search plus one final
certification pass, release, instructions:u on one pinned P-core, best of 3.
Revision 1's figures in that column were wrong by 6x to 32x.

The "fold-free" column gives the least cos of the angle between the fit's tangent and the drawn
curve's tangent at the same parameter. In the probe it is **sampled** at 200,001 parameters per
section: it is evidence, not a certificate. §6 describes the certified check that replaces that
sampling. The probe's search marked spans by distance only; it never ran a fold check inside
the search (§5). A hodograph check
(each Bezier span's derivative hull clear of the origin) passes on every row. That check only
proves no cusps: the mean-fraction fit passes it and still turns back 179.83 deg. So it is not
the fold check.

**The 30x gap (review point 8) is explained: revision 1's figures were wrong, and 88's
stand.** Revision 1 gave `section_runs` at 0.95G and the pin's `loft_runs` at 0.32G. 88's
"PF2889 as built" gave 30.847G and 6.375G. Re-measured in revision 2 on the same input (the 28
sections rebuilt with `fit_beziers`, 3305 knots): `section_runs` 30.83G and the pin's
`loft_runs` 6.38G, within 0.1% of 88's figures. The wall times agree: `section_runs` takes
1.5 s and the pin 0.5 s, which is about 30G and 6G at this core's rate, not 1G and 0.3G. What
went wrong in revision 1's counts is not known; every count in this revision comes from one
script (`perf stat -x, -e instructions:u`, the `cpu_core` line, one pinned core, best of 3). No row is
needed. The knot count difference (3313 in 88, 3305 here) is a different input: 88's sections
were the captured curves.

### 2.0 Speed along each section (coordinator, 12-11; research 102 §10-11)

`|dS/du|` is measured as max/min over each section, sampled at 20,001 parameters. Each row gives
the worst section and the median section:

| construction | worst section | median section |
|---|---|---|
| drawn curves (chord-length C2) | 1.025 | 1.021 |
| SolidCraft's mean-fraction interpolation | 2787 | 18.2 |
| this design, zone 1e-5 | 1.027 | 1.021 |
| this design, zone 1e-2 | 1.025 (same to 3 digits) | 1.021 |

Fitting each section at its own chord parameters keeps its speed as even as the drawn curve's,
within 2.7% end to end. The fit has no other freedom of parameterisation: the pool knots are the
sections' own chord sites. The mean-fraction route is where uneven speed comes from.

What stays uneven is the speed between sections. Every section runs over the same `[0, 1]`, so
its speed is its length: 397 to 741 mm here, a ratio of 1.87, which is inherent in one shared u.
Lean in the skin's cells comes from that ratio and from the chord-fraction pairing (§10, open 1),
not from the fit.

### 2.1 Why interpolating at shared fractions folds

A C2 cubic interpolant ties the second derivative across every knot. If section k's points sit
at shared parameters `s_i` whose steps differ from the section's own chord steps by a factor
`r_i = c_i / (s_{i+1} - s_i)`, the curve must move at speed about `r_i` in span i. On the
fuselage, `r_i` runs from 0.1 to 3.1, and neighbours differ by up to 13.6x. C2 continuity then
carries the high speed of a long chord into the short neighbouring span. The end tangents of the
short span become longer than its chord, and the curve overshoots and turns back. This is the
textbook failure of uniform parameters on uneven data. 29 mm off the drawn curve and 76 reversed
control legs is that failure.

Interpolating each section at its own fractions removes the speed mismatch, but not the problem.
Shared knots must then interlace every section's points at once. With chord parameters, the
interlacing `max_k t_k,j < u_j+1 < min_k t_k,j+1` fails in 114 of the 120 spans (110 with
centripetal parameters). The least knot vector on which every section's interpolation is
solvable needs more knots than points (§3.2). The freedom left over shapes the curve between the
points, away from the drawn one: 2.7 mm off, with 168 deg turns. Exact interpolation on a shared
vector therefore does not give back what was drawn. It meets the points and is free in between.

## 3. Construction

### 3.1 The reference is the drawn curve

Each section's reference is its drawn curve `D_k`. For closed point sets, that is the cyclic C2
cubic of `fit_beziers`, chord-length parameters, knots at the points. For open point sets, it is
the natural spline, or the clamped one with the given end tangents. These are the curves
SolidCraft shows, so the loft is measured against what the user saw. By Holladay's theorem,
`D_k` is also the interpolant of least bending energy, so it is the fairest curve through the
points. The design approximates `D_k` within a zone, not the points alone.

### 3.2 The common knot vector (generalising The NURBS Book 9.68-9.69)

The NURBS Book 9.69 places the knots of an approximation among one curve's data parameters, so
that every knot span holds data. Here the data are several curves, each on its own parameters.

- **The knot pool** is the union of every section's own parameters, its own sites `t_k,i`: the
  knots of all the `D_k`. Sites closer than `ROUNDING` (runs.rs, `REMOVAL` x eps) are one pool
  knot. Sections of one shape placed apart give sites a few ulps apart (PF2889).
- **The snap comes first.** Each site is moved onto its pool knot *before* `D_k` is built, so
  `D_k` is the interpolant of the section's points at the snapped sites and its knots are pool
  knots exactly: `D_k` lies in `S(pool)` with no rounding left over. The snapped `D_k` is then
  certified once against the sketch's curve (the unsnapped interpolant) with
  `distance_by_span`; that move, a rounding scale times `|D_k'|` (about 1e-13 mm on the
  fuselage), is taken from the zone: each fit is held within `zone - move` of the snapped
  `D_k`, so it is within `zone` of what was drawn. The sketch and the loft then agree within
  the zone, not to the bit, wherever a snap moved a site; with no site moved they agree to the
  bit.
- **The fit's knots** are a subset of the pool, all simple, so the fit is C2 everywhere.
- **The search** starts from a few pool knots and adds pool knots until every section is within
  the zone and passes the fold check (§5).

There is no averaging. 9.69's average of neighbouring parameters is a way to guarantee data in
every span for one data set. Here that guarantee comes from the samples (§4), not from where the
knots sit. Averages over sections would put knots where no section has a break, which costs
accuracy and gains nothing.

A pool made of the drawn knots has one important property: once `U` holds all of section k's
own (snapped) sites, `D_k` lies in `S(U)` exactly. That property is what makes the search end
with success (§5).

## 4. The fit, and why its system is nonsingular

**The fit.** Section k is fitted on the common knot vector `U` by least squares to samples of
`D_k`. The samples are `2(p + 1)` evenly spaced parameters strictly inside every span of the
merged breaks `U ∪ {t_k,i}`, plus the two ends. The merged breaks are themselves merged at
`ROUNDING`: a site within `ROUNDING` of a knot of `U` is that knot (after the snap of §3.2 a site
in `U` is bit-equal to its knot, so this only matters for a site not yet in `U`), so no merged
sub-span is a rounding wide. The end conditions depend on the section:

- **closed sections:** the seam point and the first and second derivatives of `D_k` are held at
  both ends. `D_k` is C2 periodic, so the fit is C2 across the seam, to the bit at the ends.
  Holding three controls at each end needs `n >= 2p = 6` controls, so that the two ends' held
  controls are distinct: `U` has at least 3 spans (`n = spans + p`). The search starts from 4
  (§5), and a closed section with fewer than 3 points is refused before the fit.
- **open sections:** the end points, and the drawn end tangents where given.

This is `scx_nurbs::fit::least_squares` on the banded rotation solver as it stands.

**Nonsingular, by construction (Schoenberg-Whitney).** Every span of `U` holds at least one span
of the merged breaks, so it holds at least `2(p + 1) >= p + 1` distinct samples, all strictly
inside it. Order the basis functions `N_0 .. N_(n-1)` of `U`. There are `spans + p` of them, and
`N_j` is nonzero strictly inside spans `j - p .. j`. Match them to samples as follows:

1. Give the first span's first `p + 1` samples strictly inside it (not the end `t = 0`, where
   `N_1 .. N_p` vanish) to `N_0 .. N_p`. Each such sample is strictly inside each of those
   supports.
2. Give span `s`'s first sample strictly inside it to `N_(s+p)` for every later span.

Each sample is used once, in increasing order, and lies strictly inside the support of its
function. That is the Schoenberg-Whitney condition, so the collocation matrix has full column
rank. The same holds with the end controls held: they remove columns, not rows. The
least-squares solution is unique for every section and every `U` the search makes. The matching
holds with `p + 1` samples per merged span as well as `2(p + 1)` (§9.2).

**Conditioning.** Each span carries at least `p + 1` samples at fixed relative positions in each
merged sub-span. On every span, the sampled norm `sum |s(t_i)|^2` is then equivalent to the L2
norm, with a constant that depends only on `p` and on how the merged breaks cut the span. This is
the discrete-norm equivalence for polynomials on `>= p + 1` well-spread points. With de Boor's
bound on the B-spline basis condition (`kappa_inf <= D_p`, about `2^(p - 1/2)` per p), the least
squares on `U` is as well conditioned as the L2 projection, up to that per-span constant.

Two caveats:

- The constant grows when a merged sub-span is very short against its span, which can happen
  near breaks a rounding apart. The pool merges those (§3.2).
- The conditioning only decides how good a fit the search gets per knot. It never decides
  whether a result is accepted: every fit is certified against `D_k` afterwards (§5, §6). A
  badly conditioned solve gives a fit past the zone, so the search adds a knot. It cannot give a
  wrong answer that passes. No a-priori bound is needed for soundness, and none is claimed past
  the equivalence above.

The probe confirms this. No solve refused, and the fits' residuals at the drawn points are below
the zone in every row of §2.

## 5. The search (shared knot insertion) and why it ends

**Up front, once per section.** Before any fit, each drawn curve is certified regular:
`|D_k'|^2 > 0` on every span of `D_k`, by the same subdivided Bernstein check as the fold check
of §6 (`g = D_k' . D_k'`, degree `2(p - 1)`, halved up to `CHECK_HALVINGS`). It is not the
hodograph-hull test (each span's derivative hull clear of the origin): that test refuses some
regular curves whose hodograph hull reaches round the origin though `D_k'` never vanishes. The
outcomes:

- every span proved: the section goes on;
- otherwise refused, typed `LoftRefusal` naming the section and the span, "drawn section not
  certified regular". `|D_k'|^2` cannot be negative, so there is no witness to tell a cusp
  (where it is 0) from a near-cusp that is regular but not provable in `f64` (undecided at
  `CHECK_HALVINGS`); both get this one refusal, and its text says "a cusp or a near-cusp".

The refusal is not a retry or a fallback: the loft never starts on that section.

**Each round** does the following:

1. For each section k: if every one of its own sites is in `U`, its curve is `C_k = D_k`
   written on `U` by exact knot insertion (Boehm; no least squares, no rounding beyond the
   insertion's own). Otherwise it is fitted on `U` (§4).
2. Certify each least-squares fit against its drawn curve span by span (`distance_by_span`).
   A section written by insertion is `D_k` itself and needs no distance.
3. Run the fold check (§6) on each least-squares fit. A section written by insertion carries
   the up-front certificate: the check certifies the curve, and insertion does not change the
   curve, only how it is written.
4. Mark every span of `U` where some section is past `zone - move` (§3.2), or where the fold
   check found a witness or stayed undecided.
5. For each marked span, add one pool knot not yet in `U`: the one inside the span nearest its
   middle. If there is none, take the nearest pool knot outside it, on either side.
6. Stop when no span is marked.

Step 5's "outside" case is needed. A least-squares fit is global, so a span whose own pool knots
are all in `U` can still be past the zone through its neighbours. `fit_shared_knots` (the pin's
search) treats such a run by raising knot multiplicities. That would put C1 knots (creases) into
a skin that should be C2, which is the PF2889 crease again. It also stalls: on the fuselage it
stops at 3.3e-5 against a 1e-5 zone, with 1895 knots. The search here adds simple knots only.

**Termination.** Every round adds at least one pool knot, and the pool is finite (at most
`sum_k m_k` knots; 3305 on the fuselage). So the search ends after at most `|pool|` rounds. On
the fuselage it took 12 rounds at every zone, because one knot is added per marked span per
round.

**It ends with success, not only with stopping.** A section is marked only while it is fitted
by least squares. Once `U` holds all of its own sites, step 1 writes it as `D_k` exactly: its
distance is 0 and its fold certificate is the up-front one, which it passed or the loft was
refused. So a section stops marking spans at the latest when its last site enters `U`, and
when `U` is the whole pool no section marks any span. The search can therefore only end by
step 6 with every section within the zone and certified.

**The backstop.** If a round marks spans and step 5 finds no pool knot to add, the pool is
exhausted, every section is written by insertion, and by the argument above nothing can be
marked. That state is unreachable; it still returns a typed `LoftRefusal` ("shared knots
exhausted, section still undecided", naming the section and span), not a `Defect` and not a
retry, so the impossible case is a refusal, never a wrong body.

**What the probe ran.** The probe's search (§2, §9) marked by distance only and never ran the
fold check inside the search; nor did it write sections by insertion (on the fuselage no
section's sites were all in `U` before the search ended, at 2165 of 3305 pool knots). The
sampled tangent agreement of §2 (least `cos` 0.99987 or more) says the fold check is expected
to pass wherever the distance passes; the first code slice confirms it with the certified check.

**No retry.** The search is adaptive refinement by a certified bound, like `fit_within` and
`fit_shared_knots`. Nothing is refitted after a refusal.

## 6. The certified no-fold check

**Definition.** A fit `C_k` folds where its tangent turns back against the drawn curve's. The
check certifies, on every span of the merged breaks `U ∪ {t_k,i}`:

```text
g(t) = C_k'(t) . D_k'(t) > 0 for every t in the span
```

On a merged span, both derivatives are polynomials of degree `p - 1`, so `g` is a polynomial of
degree `2(p - 1)` (4 for cubics). The check computes:

1. The Bernstein coefficients of `g` on the span, from the two hodographs' Bezier points (a
   product of Bernstein forms, exact formula).
2. A rounding bound for them, from the scx-num error terms of the products and sums.

The span passes if every coefficient is greater than its bound (the Bernstein hull property). If
not, the span is halved by de Casteljau, up to `CHECK_HALVINGS`. That constant is the pin-free
limit of halvings at which the coefficient spread falls under the rounding bound. It comes from
the degree and `f64` precision, not from the data.

A coefficient that is negative beyond its bound at an end point of a piece is a real fold, a
witness. Either a witness or an undecided piece marks the span for §5, so a span is never passed
unless it is proved.

**What it proves, and what it does not.** If `g > 0` on every span, then:

- `C_k` is regular (`C_k'` never vanishes), and
- its tangent never turns more than 90 deg from the drawn curve's tangent **at the same
  parameter**.

With the certified distance `|C_k - D_k| <= zone` this is the claim the loft makes: **the
sections are certified fold-free** (regular, never running back against the drawn curve, within
the zone of it). Three things are not claimed:

- **The control net.** `g > 0` is a property of the curve, not of its control polygon. The
  control-line turns of §2 are a diagnostic, kept in the probe's output and in tests as a
  regression signal, never a certificate.
- **The skin.** The skin interpolates the certified sections across `v`. Between sections,
  `S_u` or `S_u x S_v` can still vanish: the `v` interpolation moves the skin between sections
  by up to the Lebesgue constant of the `v` interpolation times what each section moved (here
  the zone), and nothing in this design bounds the skin's derivatives there. **Skin regularity
  is that of the exact loft through the same sections, not certified.** This is the same
  footing as every loft today (the PF2889 path lofts `D_k` exactly and certifies nothing
  across), and `refined_across`'s net test keeps running on the result.
- **Simplicity.** A regular section within the zone of a simple drawn curve can still cross
  itself where the drawn curve comes within about twice the zone of itself. Proving it simple
  needs the drawn curve's reach; that is the reach row (PF2918, §10).

The window lemma of revision 1 is dropped from slice 1. As written it read the `s`-window as
`2 eps / min |D'|`, which holds for a straight span but not a curved one: on a curved span the
chord is shorter than the arc, so the window must be widened by `1 / cos(theta / 2)`, with
`theta` the most the drawn tangent turns over the window, and it needs `eps` below the reach.
The corrected window goes into PF2918 with the reach.

**Measured.** On every zone in §2, the sampled least `cos` is at least 0.99987, far from 0. The
certified check is expected to pass at the first level on every span (to be confirmed by the
first code slice).

## 7. The zone

The zone is the document's resolution, `cx.doc.resolution().zone().mm()`: 1e-5 on the fuselage.
The fit then changes the drawn sections by less than the resolution. That is the same contract as
any exact construction, so no tolerance is raised and no `Owed` is needed. The loft records no
accuracy raise: each section is certified within the zone of its drawn curve, and the skin
interpolates the sections exactly.

At 1e-5 the fuselage needs 2165 u knots: 35% fewer than PF2889's 3305, not SolidCraft's 121. The
§2 table shows why. Knots fall with the zone (1391 at 1e-4, 691 at 1e-3, 373 at 1e-2), but even
1e-2 mm is 1000x the resolution. A coarser zone is a different shape from the drawn one.

**Ruled (coordinator, 12-11, for review):** slice 1 fits within the resolution only. A caller's
coarser fit accuracy, recorded on the faces as an accuracy raise, is a separate row, pending
SolidCraft's answer on fit accuracy and Brett's ruling. SolidCraft's aim of about 121 knots
needs about 1 mm (§2), which is flagged to Brett as a different shape from the drawn one.

## 8. Where it lives (one path)

- **scx-nurbs `fit::shared`.** The search of §5 is a variant of `fit_shared_knots`:
  - sources on different knot vectors (the pool is their union);
  - simple knots only, with the outward pick;
  - C2 ends for closed families (`End::Curvature` from each source);
  - the fold check as a second span predicate.

  It is one function with one search. Whether `fit_shared_knots`' pin behaviour (raised
  multiplicities, used by the planar offset) becomes an option of the same search, or stays as
  it is, is left to review. The aim is one implementation: the shared rounds, the certification
  per span and the pick should not be written twice.
- **scx-nurbs `deviation`.** The fold check's Bernstein product and its rounding bound go next to
  `distance_by_span`, which already builds both curves' common-span Bezier nets.
- **scx-make `loft`.** A new section input, `DrawnSection { frame, points: Vec<Point2>, closed,
  ends: Option<[Vec2; 2]> }`:
  1. The drawn curve uses `scx_planar::spline`'s math, so the loft and the sketch agree to the
     bit at zone 0 wherever the snap of §3.2 moved no site, and within the certified move
     where it did.
  2. Then comes the shared fit.
  3. Then the same `CompatibleCurves` -> `skin_between` -> `body` path as every loft.

  There is no second skin path. The loft from pieces (`section_runs`) stays as the route for
  pieces that are not point sets (lines, arcs, conics: exact rational sections are never
  refitted).
- **Decision 23 and `runs::unify`.** `runs::unify` already puts every column of joined
  polynomial runs on one shared knot vector (PF2889), so it already meets decision 23.
  **Ruled (12-11): it stays as it is.** It is not moved to the shared fit; this design adds the
  point-set entry only.

## 9. Cost

All counts: instructions:u, op only (run minus the load-only run, 0.038G scx, 0.018G pin),
release, one pinned P-core, best of 3, from one script. scx is this
branch's tree (5e3f416db7) with a probe-only hook; the pin is ba1011fe0d, release probe. The
probes and their data are outside the repository (the builder's notes).

### 9.1 The precondition for code: skin, body and mesh on both knot vectors

The review asked whether 35% fewer u knots (2165 against PF2889's 3305) buy anything
downstream. The probe builds the fuselage body both ways through the same `loft`:

- **PF2889 path:** the 28 sections as `fit_beziers` pieces with joins; `loft` runs
  `section_runs` inside.
- **Shared fit:** the same sections and the same `loft`, but a probe-only hook in `Plan::build`
  replaces `nurbs::written` (that is, `section_runs`) by the shared fit's curves, placed in each
  section's frame (checked: every placed loop starts at drawn point 0 and runs to point 1).
  Everything else (matching, `CompatibleCurves`, skin, sources, body) is the same code.

The display mesh is `scx_tess::display_mesh` at chord 0.5 mm; the pin's is
`solidcore_tess::plan` with `MeshTolerance::display(0.5)` on the pin's own loft (`loft_runs`
then `loft(.., 3, true)` on the same Bezier pieces). Phases inside `loft` are split by an
instruction-sampled call-graph profile (`perf record -e instructions:u --call-graph=lbr`); the
totals are counted.

| phase (G instructions) | PF2889 path, 3305 knots | shared fit, LS, 2165 knots | pin, 3524 knots |
|---|---|---|---|
| section matching (`section::matched`) | 9.69 (sampled) | 8.66 (sampled) | in its loft |
| sections written: `section_runs` / the shared fit | 30.83 | 10.07 | 6.38 (`loft_runs`) |
| of which `runs::unify` | 28.1 (sampled) | n/a | |
| skin (`slab::skinned`) | 0.34 (sampled) | 0.16 (sampled) | |
| body (`Plan::body`, incl. `refined_across`) | 0.26 (sampled) | 0.17 (sampled) | |
| face sources (`section::sources`) | 11.46 (sampled) | 11.37 (sampled) | |
| **whole loft, counted** | **50.08** | **29.16** (fit 10.07 + loft 19.09) | **65.14** |
| display mesh, chord 0.5, counted | 1.30 (28,172 triangles) | 1.32 (28,814 triangles) | 6.63 (14,828 triangles) |

The pin's skin and body are not split: its `loft` is 58.77G after `loft_runs`.

**Reading.**

- **Downstream gains almost nothing.** Skin and body together fall from about 0.60G to about
  0.32G, 0.28G or 0.6% of the PF2889 loft. The mesh is 1.7% dearer (2% more triangles). The
  skin's banded solve and the body's one face are cheap at either knot count; what the loft
  spends goes to per-piece work that does not depend on the u knots: face sources (about
  11.4G, `Free::length_to` and `nearest` over the 120 pieces a section) and matching (about
  9G). So 35% fewer knots by itself buys nothing measurable downstream, as the review feared.
- **The whole loft is 42% cheaper (50.08G to 29.16G)**, but only because the shared fit
  (10.07G) costs a third of `section_runs` (30.83G), and 91% of `section_runs` is `runs::unify`'s
  knot-removal proof (88's PF2889 section: `Net::blossom_into`, `check_continuous`, quadratic in
  spans; already filed for an SD row). The saving is the cost of `unify` on this input, not a
  downstream effect of the knot count.
- **Against the pin:** scx's PF2889 loft is 0.77x the pin's whole loft (65.14G), the shared-fit
  loft 0.45x; the fit step alone is 1.58x the pin's `loft_runs` (10.07G against 6.38G), and
  `section_runs` 4.8x. The mesh is 0.20x the pin's, at about twice the triangles.
- **Not in the figures:** the up-front regularity check and the in-search fold check of §5
  and §6 are not built, so not counted. Each is one Bernstein pass per span per round, of the
  order of `distance_by_span`'s share (5.9% of the shared loft, 1.7G over 13 passes); an
  estimate of up to about 2G more, **not measured**.

So the precondition as the review set it (downstream gain from fewer knots) is **not met**.
What the shared fit offers is a cheaper way to put drawn point sets on one knot vector than
`section_runs` + `unify`, at a different surface (within the zone). Whether that is worth a
new entry point while `unify` stays (ruled 12-11) is the coordinator's call (§10, open 3).
Fixing `unify`'s proof cost (the SD row) would give the PF2889 path the same saving without a
new construction.

### 9.2 The fit step and its cheaper variants

| fit (zone 1e-5 unless given) | u inner knots | rounds | certified dev | sampled least `cos` | fit G |
|---|---|---|---|---|---|
| least squares, `2(p + 1) = 8` samples a merged span | 2165 | 12 | 9.36e-6 | 0.99999998 | 10.07 |
| least squares, `p + 1 = 4` samples a merged span (Schoenberg-Whitney holds, §4) | 2165 | 12 | 9.74e-6 | 0.99999998 | 6.54 |
| quasi-interpolant (de Boor-Fix, local) | 2401 | 14 | 9.998e-6 | 0.99999997 | 5.30 |
| least squares, 8 samples, zone 1e-4 | 1391 | 12 | 9.41e-5 | 0.99999906 | 7.72 |
| quasi-interpolant, zone 1e-4 | 1853 | 15 | 9.94e-5 | 0.99999881 | (not measured) |
| the pin's `loft_runs` (for scale) | 3524 | | exact | | 6.38 |

With each fit the rest of the loft is the same (19.09G LS 8, 19.09G LS 4, 19.12G QI): the
whole loft is 25.63G with `p + 1` samples and 24.42G with the quasi-interpolant.

- **Quasi-interpolant.** Each control point is the de Boor-Fix dual functional of `D_k` at a
  point of its support: `c_j = (1/p!) sum_r (-1)^r psi_j^(p-r)(tau_j) D_k^(r)(tau_j)`,
  `psi_j(t) = prod_{i=1..p} (t - u_(j+i))`, with `tau_j = 0` for the first `p` controls,
  `1` for the last `p` (so the seam's point, first and second derivatives are `D_k`'s and the
  fit is C2 across it, as with the held ends of §4) and the middle of the widest knot span of
  the support otherwise. It is local (a knot added moves only `p + 1` controls), needs no
  solve, and reproduces `S(U)`: on the full pool it gives `D_k` back within 5e-12 (checked).
  It needs 11% more knots than least squares (2401 against 2165) for 47% less fit work. Being
  local, it also makes "refit only the controls a new knot touches" possible, which least
  squares (global) does not.
- **`p + 1` samples a span:** the same knots, 35% less fit work, the deviation closer to the
  zone (9.74e-6 against 9.36e-6).
- **Exact insertion (§5 step 1)** costs nothing extra; on the fuselage it never fires (no
  section has all its sites in `U` at 2165 of 3305 pool knots).
- Revision 1's third route ("certify only the sections whose fit moved") is dropped: a least
  squares fit is global, so every section's fit moves when `U` changes. The other two (start
  from the one-site-a-span vector, add more than one knot where far past the zone) stand
  untried.

`// perf:` revision 1's probe also picked pool knots by scanning the whole pool once per
section-span past the zone; that scan was about 78% of its fit work (23.3G of 29.9G). The figures here use a pick per
marked span by binary search, which the code slice must do as well.

## 10. Rulings and open questions

Ruled by the coordinator on 12-11 (for review), after loft-review-1:

1. **Zone.** Resolution only in slice 1 (§7). A coarser caller accuracy is a separate row,
   pending SolidCraft and Brett; the 121-knot goal is flagged to Brett.
2. **Reach.** A separate P row, **PF2918**: certify the drawn curve's reach, and with it the
   corrected window (§6: half-width `2 eps / (min |D'| cos(theta / 2))`, `eps` below the reach),
   so that sections are proved simple, not only fold-free. Not part of PF2908.
3. **One path for runs.** `runs::unify` stays (§8).
4. **Code only after the downstream measurement** shows a gain over the PF2889 path. Measured
   in §9.1: no downstream gain; open 3 below asks for the decision.

Still open:

1. **Correspondence.** This design, like the PF2889 path, pairs sections by chord fraction. A
   u-line joins points at the same fraction of each section's length, not point i to point i.
   SolidCraft's mean-fraction attempt paired by index, and its sections all have 120 points,
   which suggests index correspondence. SolidCraft has been asked which pairing it intends.
   - If by index, the construction changes: either the sites go on one shared list with C1
     Hermite pieces (index pairing, G1 skin), or a reparameterisation of each `D_k` that sends
     point i to the shared `s_i` before the fit.
   - That is a different design, and it would need its own fold proof.
2. **Fit accuracy.** SolidCraft has been asked what accuracy it needs (rulings 1 above).
3. **Go or no go for code (§9.1).** Downstream (skin, body, mesh) gains nothing from the fewer
   knots; the whole loft is 42% cheaper only because the fit replaces `unify`'s costly proof.
   Options: (a) build the point-set entry with the quasi-interpolant or `p + 1`-sample fit
   (loft 24-26G against 50G today); (b) build nothing here and fix `unify`'s proof cost (SD
   row), which helps every spline loft; (c) both. The design itself stands either way.
4. **Doc number.** 103 was taken as the next free number after 102; the coordinator should
   confirm.

## 11. Tests planned for the code slices

- A unit test in scx-nurbs that the matching of §4 holds on adversarial knot/site layouts.
- A unit test that a section whose sites are all in `U` is written by insertion and is its
  drawn curve bit for bit (control points compared after inserting the same knots into `D_k`).
- Refusal tests: a drawn section with a cusp, and a near-cusp regular section that the check
  cannot decide in `f64`; both refuse "not certified regular". The exhausted-pool refusal
  is unreachable (§5), so it is covered by a unit test of the search's step 5 on a hand-made
  state, not by a loft.
- A unit test that the snap of §3.2 moves sites a few ulps apart onto one pool knot and that
  the certified move is taken from the zone.
- A unit test of the fold check on a cubic made to fold by 1e-9 (witness found), and on a
  near-tangent pass (proved).
- The fuselage: the 28 point sets from SolidCraft's gist as a scx-make test file (public per the
  12-10 ruling). It checks the knot count at the resolution, that every section is within the
  zone of its drawn curve, that the fold check passes, and that the body is Full-clean. It does not claim the skin regular
(§6).
- The existing loft tests stay unchanged in slice 1, since only the new entry point uses the fit.
