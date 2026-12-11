# 103: Loft sections on one shared knot vector (PF2908)

Status: design for adversarial review (12-06 row date; written 12-11 by loft-fit-1). No kernel
code yet. The probe that measured everything below is outside the repository.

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

Counts are instructions:u on one pinned P-core of the main box, best of 3, release build. Load
time is subtracted. "Dev" is the certified distance at the same parameter (`distance_by_span`).

| construction | u inner knots | worst u control-line turn | turns > 90 deg | worst column turn | dev from drawn curve | dev at drawn points | fold-free | cost |
|---|---|---|---|---|---|---|---|---|
| PF2889 path (`section_runs`, one run a section) | 3305 | (drawn) | 0 | n/a | 0 (exact) | 0 | yes (as drawn) | 0.95G |
| pin `loft_runs(.., true, true)` on the same Bezier pieces | 3524 | (drawn) | 0 | n/a | 0 | 0 | yes (as drawn) | 0.32G |
| SolidCraft's: interpolate at mean fractions | 119 | 179.83 deg | 76 | 53.7 deg | 29.2 mm | 0 | **no** | (not measured) |
| interpolate at own fractions, shared knots, at most one point of each section a span (§2.1) | 394 | 168.2 deg | 7 | 40.7 deg | 2.70 mm | 6e-14 | **no** | (not measured) |
| **this design, zone 1e-5 (the resolution)** | **2165** | 10.4 deg | 0 | 33.8 deg | 9.4e-6 | 6.2e-6 | yes (sampled 0.99999998, §6) | 1.68G |
| this design, zone 1e-4 | 1391 | 10.4 deg | 0 | 33.8 deg | 9.4e-5 | 6.0e-5 | yes (0.99999906) | 1.06G |
| this design, zone 1e-3 | 691 | 13.9 deg | 0 | 33.8 deg | 9.8e-4 | 8.8e-4 | yes (0.99996) | 0.45G |
| this design, zone 1e-2 | 373 | 27.1 deg | 0 | 33.8 deg | 9.6e-3 | 6.8e-3 | yes (0.99988) | 0.29G |

The "fold-free" column gives the least cos of the angle between the fit's tangent and the drawn
curve's tangent at the same parameter. In the probe it is sampled at 200,001 parameters per
section. §6 describes the certified check that replaces that sampling. A hodograph check
(each Bezier span's derivative hull clear of the origin) passes on every row. That check only
proves no cusps: the mean-fraction fit passes it and still turns back 179.83 deg. So it is not
the fold check.

Two figures are not from this host:

- 88's "PF2889 as built" gives `section_runs` at 30.8G and 3313 knots.
- My probe gives 0.95G and 3305 knots on pieces rebuilt from the same points with
  `fit_beziers`.

The capture's sections were probably the captured curves themselves, not a rebuild (3313 vs
3305 knots). The 30x gap in cost is unexplained. The coordinator should not compare the two.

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
Lean in the skin's cells comes from that ratio and from the chord-fraction pairing (§10 open 4),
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
- **The fit's knots** are a subset of the pool, all simple, so the fit is C2 everywhere.
- **The search** starts from a few pool knots and adds pool knots until every section is within
  the zone and passes the fold check (§5).

There is no averaging. 9.69's average of neighbouring parameters is a way to guarantee data in
every span for one data set. Here that guarantee comes from the samples (§4), not from where the
knots sit. Averages over sections would put knots where no section has a break, which costs
accuracy and gains nothing.

A pool made of the drawn knots has one important property: at the full pool, every `D_k` lies in
the fit's spline space. That property is what makes the search end (§5).

## 4. The fit, and why its system is nonsingular

**The fit.** Section k is fitted on the common knot vector `U` by least squares to samples of
`D_k`. The samples are `2(p + 1)` evenly spaced parameters strictly inside every span of the
merged breaks `U ∪ {t_k,i}`, plus the two ends. The end conditions depend on the section:

- **closed sections:** the seam point and the first and second derivatives of `D_k` are held at
  both ends. `D_k` is C2 periodic, so the fit is C2 across the seam, to the bit at the ends.
- **open sections:** the end points, and the drawn end tangents where given.

This is `scx_nurbs::fit::least_squares` on the banded rotation solver as it stands.

**Nonsingular, by construction (Schoenberg-Whitney).** Every span of `U` holds at least one span
of the merged breaks, so it holds at least `2(p + 1) >= p + 1` distinct samples. Order the basis
functions `N_0 .. N_(n-1)` of `U`. There are `spans + p` of them, and `N_j` is nonzero inside
spans `j - p .. j`. Match them to samples as follows:

1. Give the first span's first `p + 1` samples to `N_0 .. N_p`. Each is inside each of those
   supports.
2. Give span `s`'s first sample to `N_(s+p)` for every later span.

Each sample is used once, in increasing order, and lies inside the support of its function. That
is the Schoenberg-Whitney condition, so the collocation matrix has full column rank. The same
holds with the end controls held: they remove columns, not rows. The least-squares solution is
unique for every section and every `U` the search makes.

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

Each round does the following:

1. Fit every section on `U` (§4).
2. Certify each fit against its drawn curve span by span (`distance_by_span`).
3. Run the fold check (§6).
4. Mark every span of `U` where some section is past the zone, or fails the fold check.
5. For each marked span, add one pool knot not yet in `U`: the one inside the span nearest its
   middle. If there is none, take the nearest pool knot outside it, on either side.
6. Stop when no span is marked.

Step 5's "outside" case is new, and it is needed. A least-squares fit is global, so a span whose
own pool knots are all in `U` can still be past the zone through its neighbours. `fit_shared_knots`
(the pin's search) treats such a run by raising knot multiplicities. That would put C1 knots
(creases) into a skin that should be C2, which is the PF2889 crease again. It also stalls: on the
fuselage it stops at 3.3e-5 against a 1e-5 zone, with 1895 knots. The search here adds simple
knots only.

**Termination.** Every round adds at least one pool knot, and the pool is finite (at most
`sum_k m_k` knots; 3305 on the fuselage). So the search ends after at most that many rounds. On
the fuselage it took 12 rounds at every zone, because one knot is added per marked span per
round.

**It ends with success, not only with stopping.** Once `U` is the whole pool, every `D_k` lies in
`S(U)`. That holds up to the `ROUNDING` merge, which moves a drawn knot by a few ulps and the curve
by far less than any zone. A least-squares fit of exact samples of a member of the space is that
member. So each fit is `D_k` to rounding, its certified distance is at the rounding scale, and
the fold check reduces to `D_k' . D_k' = |D_k'|^2 > 0`. That holds wherever the drawn curve is
regular.

So the only way the search can end without every span passing is a drawn curve that is not
regular: a cusp, where `D_k'` is zero. That is checked once up front, on `D_k`'s own spans by its
hodograph hull. It is refused with a typed `LoftRefusal` naming the section and the point. No
retry and no fallback.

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

**What it proves.** Let `|C_k - D_k| <= eps` (certified). If `g > 0` on every span, `C_k` is
regular, and its tangent never turns more than 90 deg from the drawn tangent at the same
parameter. To also prove that `C_k` is simple, the stronger form is needed:

> **Lemma.** Let `D` be a regular, simple closed C1 curve, and let `rho > 0` be its reach. Let
> `|C(t) - D(t)| <= eps < rho / 2`. Let `C'(t) . D'(s) > 0` for every `s` with
> `|D(s) - D(t)| <= 2 eps`. Then the nearest-point projection `pi` onto `D` is defined on `C`,
> `pi o C` moves forward along `D`, and `C` is homotopic to `D` in the tube (degree 1). So
> `pi o C` is a homeomorphism of the circle, and `C` is simple.

The `s`-window is a parameter interval of half-width `2 eps / min |D'|` around each merged span.
The check reads it with `D_k'`'s Bezier hull over the window, a pairwise product of hull points,
which is a little looser than the same-parameter `g`.

The reach `rho` of the drawn curve is not certified here (§10, open 2). The loft therefore states
the weaker result as proved (regular, never turning back against the drawn tangent) and gives
the simplicity part under the lemma's assumption. A drawn section that comes within `2 eps` of
itself is the user's design problem, the same as for the PF2889 path, which lofts `D_k` exactly.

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
1e-2 mm is 1000x the resolution. A coarser zone is a different shape from the drawn one. Whether
a caller may ask for one is a question for Brett (§10, open 1), not a choice this design makes.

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
     bit at zone 0.
  2. Then comes the shared fit.
  3. Then the same `CompatibleCurves` -> `skin_between` -> `body` path as every loft.

  There is no second skin path. The loft from pieces (`section_runs`) stays as the route for
  pieces that are not point sets (lines, arcs, conics: exact rational sections are never
  refitted).
- **Decision 23 says all lofts.** For a column of joined polynomial runs whose knots differ,
  `runs::unify` (mean-sharing plus the knot-removal proof, 70% of PF2889's cost) could be replaced
  by the same shared fit. That would make it one path for all spline sections, at the cost of
  changing every such loft's surface within the zone. It is proposed as a second slice after
  review, and §10 open 3 asks for the ruling.

## 9. Cost

Same host, same profile (release), op only:

| op | instructions:u | u knots |
|---|---|---|
| scx `section_runs` (PF2889 path), 28 sections | 0.95G | 3305 |
| scx shared fit, zone 1e-5 | 1.68G (1.76x) | 2165 |
| scx shared fit, zone 1e-4 | 1.06G | 1391 |
| pin `loft_runs(.., true, true)` on the same Bezier pieces (probe built on the pin ba1011fe0d, release) | 0.32G | 3524 |

Against the pin, scx's existing `section_runs` is already 2.9x (0.95G against 0.32G), and the
shared fit at the resolution is 5.2x (1.68G). Both are past the 1.5x bar. This is declared as a
slow-down of the fit step. Per the 12-04 priority it does not hold the parity work, but it needs
an SD row once code exists.

`// perf:` The probe spends nearly all of its time on 12 rounds x 28 sections of:
- a full refit, about 18k sample rows each;
- a full certification.

Cheaper routes, in the order to try them in the first code slice:

1. Start the search from a vector that already has enough knots: for example the
   at-most-one-site-per-span vector of §2.1 (394 knots, no fit).
2. Add more than one knot per marked span when its bound is far past the zone. The error of a
   cubic falls about 16x per halving.
3. Certify only the sections whose fit moved past a fraction of the zone.

The downstream saving is larger than this step's cost. The skin, the body, the meshing (PF2872)
and the union of the fuselage (PF2904, about 1.75T) all scale with the u knot count, which falls
by 35% at the resolution. That is not measured here.

## 10. Open questions for review

1. **Zone.** Resolution only (this design), or may a caller ask for a coarser fit accuracy,
   recorded on the faces? SolidCraft's aim of about 121 knots needs about 1 mm, which is a
   different shape.
2. **Reach.** Certifying the drawn curve's reach (so the lemma of §6 gives simplicity outright)
   is a separate, costlier proof. Proposed as a P row, not part of PF2908.
3. **One path for runs.** Should `runs::unify` on polynomial columns move to the shared fit
   (§8)? This is a ruling, since it changes existing spline lofts within the zone.
4. **Correspondence.** This design, like the PF2889 path, pairs sections by chord fraction. A
   u-line joins points at the same fraction of each section's length, not point i to point i.
   SolidCraft's mean-fraction attempt paired by index. Which pairing does SolidCraft intend?
   - If by index, the construction changes: either the sites go on one shared list with C1
     Hermite pieces (index pairing, G1 skin), or a reparameterisation of each `D_k` that sends
     point i to the shared `s_i` before the fit.
   - That is a different design, and it would need its own fold proof.
5. **Doc number.** 103 was taken as the next free number after 102; the coordinator should
   confirm.

## 11. Tests planned for the code slices

- A unit test in scx-nurbs that the matching of §4 holds on adversarial knot/site layouts.
- A unit test that the search returns each source exactly once the pool is exhausted.
- A unit test of the fold check on a cubic made to fold by 1e-9 (witness found), and on a
  near-tangent pass (proved).
- The fuselage: the 28 point sets from SolidCraft's gist as a scx-make test file (public per the
  12-10 ruling). It checks the knot count at the resolution, that every section is within the
  zone of its drawn curve, that the fold check passes, and that the body is Full-clean.
- The existing loft tests stay unchanged in slice 1, since only the new entry point uses the fit.
