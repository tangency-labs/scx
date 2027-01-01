# 83 - Truth, not the pin: what only the difftest checks today

Written for solidcorex, 2026-11-30 (task TV1). Brett's direction: scx must be verified by its own
tests against the truth, not by agreement with solidcore. This note does three things:
- splits research 81's class C ("covered") into C-truth and C-pin;
- lists, crate by crate, the behaviours whose only check is the difftest;
- proposes the truth check that would replace each, as task rows TV2 to TV13, and drafts the rule
  for `docs/02-testing.md` (8.5).

Trust: MEASURED for counts, JUDGED for the families and their checks. The base is `af73d607`.

## 1. C split into C-truth and C-pin (MEASURED)

**Rule.** A C row is **C-pin** when its citation names only `scx-difftest` (a `tests/diff/*.rs`
file, or "difftest ..."). It is **C-truth** when it names an scx test outside the difftest, a truth
suite, a census, or a doc section. A test outside the difftest needs no pin to build. 21 rows cite
both kinds, and those are C-truth. `inventory.tsv`'s class column now holds `C-pin` or `C-truth`
in place of `C`.

A second axis matters as much: whether the citation is a **similarity guess**. These are
mechanical matches marked "nearest scx test; behaviour overlap unverified" (81 §2, rule 3). In
81's spot-check, 2 of 15 mechanical C rows held (81 §6).

| Area (81 §3) | C | C-pin named | C-pin guess | C-truth named | C-truth guess |
|---|---:|---:|---:|---:|---:|
| kernel src | 818 | 57 | 277 | 72 | 412 |
| solidcore-ops | 166 | 0 | 27 | 16 | 123 |
| kernel tests | 134 | 0 | 25 | 15 | 94 |
| app kernel | 107 | 0 | 4 | 14 | 89 |
| STEP | 33 | 0 | 0 | 0 | 33 |
| app smlib | 30 | 0 | 4 | 0 | 26 |
| tess | 23 | 0 | 0 | 0 | 23 |
| ssi crates | 9 | 0 | 5 | 0 | 4 |
| solidcore-record | 4 | 0 | 1 | 0 | 3 |
| **all** | **1324** | **57** | **343** | **117** | **807** |

So **C-pin is 400 rows and C-truth is 924**. The brief's figure of 784 rows citing a difftest
entry does not match the TSV: 421 rows mention a difftest at all, and 21 of those also cite a
test outside it. The likely source of 784 is 81's rule "C when a difftest entry exercises the
pin module", counted before the TP-surface-a and TP-make-a re-sorts.

Only 117 of the 924 C-truth rows (13%) name their counterpart with a verified overlap. The 807
guesses are "probably fine, about 1 in 5 a gap" (81 §4), and sorting them is TV12. At the switch,
C-pin must be empty and the C-truth guesses must be sorted.

## 2. Behaviours checked only against the pin (MEASURED, then JUDGED)

**By function.** The scx `pub fn`s defined in exactly one crate (names of four letters or more,
generic names such as `point`, `split` and `new` left out) that the difftest calls and that no test
outside the difftest names: 87 of 729. Every one is in scx-num (47 of 298) or scx-algo (35 of 119),
plus the testkit (4) and scx-bodyq (1, a harness helper). Crates with generic names (scx-nurbs,
scx-curve, scx-nurbs-surface, scx-p21) escape this count and are judged by family below.

- **scx-num, 47:** `apply_axis`, `are_equal_bounds`, `axis_along_own_axes`, `box_extent_along`,
  `cmax`, `coincidence_reach_3d`, `computed_mask`, `distance_to_plane`, `dot_error`, `fit_aspect`,
  `from_points`, `init_ext`, `is_zero_squared`, `map_to_1d`, `masked`, `max_boundary_dist`,
  `merge_computed`, `mid_poly`, `mirror_simple`, `offset_quad`, `orthonormal_frame`,
  `outward_ulp`, `parallelogram_point`, `perspective_project_point_to_plane`,
  `perspective_project_to_plane`, `plane_offset_square_to`, `poly_range`, `rad_to_deg`,
  `rect_of_aspect`, `rigid_plane_through`, `rotate_project_point_to_plane`,
  `rotate_project_to_plane`, `set_canonical`, `set_to_disp`, `set_to_origin`,
  `set_to_{x,y,z}_axis`, `sv_decompose`, `transform_vector`, `unit_error`, `unit_error_of`,
  `with_rem`, `within_contact_tol`, `z_interval`, `z_length`, `zone_reach_3d`.
- **scx-algo, 35:** the whole `geom` module (no test of its own): `best_fit_{line,plane,point}`,
  `intersect_{two,three}_planes`, `line_closest_point`, `line_line_closest_point`,
  `line_plane_intersect{,_uv}`, `line_point_distance`, `parallelogram_cross_vectors`,
  `point_project_to_plane`, `segment_point_angle_to_perp`, `segment_point_distance`,
  `triangle_area_squared`, `triangle_decomposition`. Also the pbox's `alignment_with`, `axis_map`,
  `point_sized`, `relative_zero`, `tight_pbox_about` and `with_interval`; Krawczyk's `inverse3`,
  `inverse4`, `solve4`, `plus_c_times` and `start_minus_y`; Bernstein's `min_coefficient`,
  `max_coefficient`, `mul_each` and `product_rounding`; the hash table's `init_size` and
  `map_indices_to_voxel_index`; `max3` and `variables`.
- **testkit, 4:** `frame_of`, `is_constructor`, `log2_approx`, `sqrt_floor_at`.

Tests outside the difftest are truth tests by design: they say "no answer is read from the pin".
The ports keep the pin's case and check it against geometry. `xplat_pin.rs` and `fmath_pin.rs`
pin scx's own bits across platforms, not solidcore's. None was found asserting a number copied
from the pin's output.

**Truth already inside the difftest.** The difftest also holds truth oracles that need the pin
only because they live in its crate:
- 27 `TruthDefect` entries: t_extent 14, t_math 6, t_tol 2, t_ode 1, harness 4;
- 110 `PinDefect` entries and 7 `Better` judges;
- the files `pin_truths.rs` and `pin_geom_truths.rs`;
- `t_nurbs_surface_enclose`'s exact partials.

Moving those into native tests is mechanical (TV13).

## 3. Families and their truth checks (JUDGED)

The 400 C-pin rows by the difftest file they cite, grouped into families:

| Family | Difftest files | C-pin rows | scx home | Independent truth check |
|---|---|---:|---|---|
| F1 vectors, frames, transforms, projections | t_vector, t_math, t_rest, pin_defects | 119 | scx-num | Exact rational oracle on dyadic inputs (`i128` or the testkit's rationals). Invariants: a frame is orthonormal, a projection is idempotent and lands on its plane, transform then inverse returns the input, mirroring twice is the identity, rigid maps keep distances. |
| F2 extents | t_extent, pin_extent | 35 | scx-num | Lattice laws (union and intersection associative, commutative, absorbing); containment of every sampled point; distances exact on dyadic boxes; the 14 extent `TruthDefect` oracles moved native. |
| F3 intervals, Taylor models, certified errors | t_interval, t_rest (`unit_error`, `dot_error`, `sv_decompose`) | 27 | scx-num | Enclosure: the exact rational value at seeded points lies inside, and the width is within the documented bound. `outward_ulp` against the IEEE bit layout. SVD: `U S V^T` reconstructs A within its bound, `U` and `V` orthogonal, singular values of matrices built from known ones. |
| F4 tolerances | t_tol | 19 | scx-num | The tolerance table of 01 and 04 as a test: each formula recomputed from its definition; monotone in model size; `within_*` consistent with `*_tol`. |
| F6 geometric utilities | t_gutil | 2 (20 functions) | scx-algo `geom` | Constructed truth: lines and planes through chosen rational points meet at the chosen point; closest points satisfy the orthogonality conditions exactly; a best fit to points exactly on a known plane, line or point returns it; triangle area from the exact cross product. |
| F7 pboxes and point sets | t_pbox, t_pset | 35 | scx-algo | Containment of every input point. A rotated rational cube's tight box is the cube. The basis stays orthonormal. `relative_zero` and `point_sized` from their definitions. |
| F8 solvers | t_kraw, t_solve, t_gsolve | 2 | scx-algo | Systems built from known roots: a Krawczyk box contains the exact root and proves uniqueness. The interval inverse holds the exact rational inverse. Brent and the diagonal solve hit roots chosen by construction. |
| F9 Bernstein arithmetic | t_bern, berns | 6 | scx-algo | An exact rational Bernstein oracle: product, derivative, subdivision and elevation identities, with the range enclosure containing sampled values. |
| F10 hash table, box tree, rng | t_hash, t_btree, t_rng | 3 | scx-algo, scx-num | Brute force: `find_pairs` and `boxes_in_box` equal an O(n²) scan; voxel indices round-trip; the rng against its published reference vectors. |
| F11 polynomial roots | t_algo | 13 | scx-algo | Already covered: `polynomial_truth.rs` (Sturm, 2^-100) and `properties.rs`. Audit, then re-cite as C-truth. |
| F12 ODE | t_ode | 6 | scx-algo | Closed-form ODEs (exponential decay, harmonic oscillator, logistic): the solution is within the certified bound. |
| F13 NURBS curves | t_nurbs | 49 | scx-nurbs | Exact conics as rational NURBS (points exactly on the circle); partition of unity; knot insertion, splitting and degree elevation keep the curve (evaluate before and after in exact rationals); derivatives against exact difference quotients of rational curves. 93 native tests to audit first. |
| F14 conic and line curves | t_curve, t_open_conic, t_curve_query | 40 | scx-curve | Parametric closed forms for point and jet; `point(invert(p)) = p` round trip; distance to a circle `abs(r - |p - c|)`; tangents exact. 90 native tests to audit first. |
| F15 NURBS surfaces | t_nurbs_surface* | 20 | scx-nurbs-surface | Exact rational sphere and torus patches; edits (swap, split, elevate, transform) keep the surface; the enclosure holds the exact partials (the oracle already written for the difftest, moved native); IGES round trip. |
| F16 surfaces, pcurves, SSI, projection | t_surface, t_pcurve, t_ssi, t_ssi_coaxial, t_offset, pin_quadric, pin_project, pin_geom_truths, t_curve_surface | 17 | scx-surface, scx-ssi | Quadric sections in closed form (scx-ssi's `coaxial.rs` and `quadrics.rs` already are); pcurve composition `S(p(t)) = C(t)`; an offset at exact distance. Mostly an audit. |
| F17 whole bodies | t_bodies, t_mass, t_transform, t_slice, t_slice7, t_sheet | 4 | scx-make, scx-mass, scx-boolean | Closed-form volume, area and moments (testkit T9), the algebra suite, contract checks; already native. Audit. |
| F18 Part 21 | t_p21 | 1 | scx-p21 | `parse(write(x)) == x`, the NIST census, the units table; already native. Audit. |
| (2 rows) | main.rs | 2 | scx-num | Folded into F3 (rounding of drift). |

## 4. Task rows (proposed)

Sizes: S is up to about 15 tests or one day of a builder, M up to about 40 tests, L more. Each
task:
- writes truth tests in the scx crate (no pin dependency) for its family;
- re-cites its C-pin rows in `inventory.tsv` as C-truth with the new test named (or G, D or N
  where the sort finds that);
- reports before and after counts of C-pin rows and of the §2 functions with no native test.

| Row | Families | Crate | C-pin rows | §2 functions | Size | Depends |
|---|---|---|---:|---:|---|---|
| TV2 | F1 vectors, frames, transforms, projections | scx-num | 119 | about 25 | M | - |
| TV3 | F2 extents and F7 pboxes, point sets | scx-num, scx-algo | 70 | about 12 | M | - |
| TV4 | F3 intervals, Taylor models, certified errors, SVD | scx-num | 29 | about 10 | M | - |
| TV5 | F4 tolerance table | scx-num | 19 | about 6 | S | - |
| TV6 | F6 geometric utilities (the untested `geom` module) | scx-algo | 2 | 20 | M | - |
| TV7 | F8 solvers and F12 ODE | scx-algo | 8 | 5 | S | - |
| TV8 | F9 Bernstein and F10 hash table, box tree, rng | scx-algo, scx-num | 9 | 6 | S | - |
| TV9 | F13 NURBS curves and F14 conic curves: audit the 183 native tests, then fill | scx-nurbs, scx-curve | 89 | (generic names) | M | - |
| TV10 | F15 NURBS surfaces, enclosure, IGES | scx-nurbs-surface | 20 | (generic names) | S | TV13 (the exact-partials oracle) |
| TV11 | F11, F16, F17, F18: audit and re-cite (mostly already native) | scx-algo, scx-surface, scx-ssi, scx-make, scx-mass, scx-p21 | 35 | - | S | - |
| TV12 | Sort the 807 C-truth guesses with 81 §6's procedure (read both tests) | all | (807 C-truth) | - | L, split by crate with the TP-* tasks | - |
| TV13 | Move the difftest's truth oracles (27 `TruthDefect`, `pin_truths`, `pin_geom_truths`, exact partials) into native tests | scx-num, scx-algo, scx-nurbs-surface | (feeds TV2-TV5, TV10) | - | S | - |

Total: 400 C-pin rows across TV2 to TV11. TV2 to TV8 and TV13 can start now and touch disjoint
files. TV9 and TV11 start with an audit, since most of their behaviour may already be checked
under generic names. TV12 is the large one and goes with each crate's TP task (81 §8).

### 4a. Re-plan after TV12 (11-30, coordinator, for review)

The rows of §4 were sized from the inventory's similarity guesses. Reading the tests showed those
guesses rarely hold: TV2 kept 4 of 119, TV3 1 of 65, TV4 0 of 29, TV12 38 of 807. Most of what
§4 counted as C-pin or C-truth was a gap (G): a pin behaviour no scx test checks yet. After
TV2-TV4, TV6, TV12 and TV13 the inventory reads C-truth 166, C-pin 185, G 5,256, P 1,511.

- **TV5, TV7-TV11 are withdrawn as sized.** Their C-pin rows were mostly reclassed G; the families
  they named (tolerances, solvers, Bernstein, NURBS and conic curves, surfaces, the audits) are
  now work for each crate's TP task, which ports the pin test as a truth test.
- **TV14 (new, M):** read each of the 185 remaining C-pin rows (146 in the kernel source). Where
  the difftest entry is the only check, write the truth test if it is small, or reclass G with
  the TP task named. Same standard as TV12: "pin test read; <test> checks that behaviour".
- **G rows go to the TP tasks.** A TP builder that ports a pin test writes it as a truth test
  (02 §8.5), and moves the row to P; a G row found already ported under another name moves to P
  with the citation.
- **The difftest keeps running** as the edge-case net (owner, 11-30; 02 §8.5 rule 1).

## 5. The rule (draft for 02 section 8.5)

See `docs/02-testing.md` 8.5. In short:
- the difftest stays a smoke detector until the switch;
- a behaviour counts as verified only when a truth test checks it, and that test builds and runs
  without the pin;
- no inventory row may be C-pin at the switch.

Against the rule: the difftest catches regressions cheaply and broadly (463 entries), and some
pin behaviours have no short truth (the tolerance table is a definition, not a fact). Answer: the
definition becomes the test, recomputed from its documented formula, and the difftest keeps
running beside it until the switch, so nothing is lost meanwhile.

## 6. Open questions

1. Can the 784 in the brief be reproduced? The TSV at `af73d607` gives 421 rows mentioning a
   difftest (§1).
2. Does a PinDefect entry already count as truth? It checks scx against a property on the
   inputs where the pin is wrong, and only there. The draft says no until it moves (TV13).
3. Should `xplat_pin.rs` and `fmath_pin.rs` be renamed? They pin scx's own bits, not the pin's,
   and the name invites the wrong reading.
4. `Ivl` overflow gave a NaN end: `[MAX, MAX] * 3` was `[NaN, inf]`, because `round_down(inf)` is NaN
   (found by TV4, `scx-num/tests/truth_interval_tv4.rs`). It is the whole line now, and the tests
   take no NaN end. A NaN end fails every comparison, but `f64::max` drops its magnitude, so a bound
   taken over several could miss it (`scx_num::jet::chord`). `[MAX, inf]` would hold the
   value too. `Ivl::mid` of `[MAX, MAX]` also overflows to inf.

## 7. TV13 built 11-30

The difftest's truth oracles, judged one by one:

- **Moved (22 of 27 `TruthDefect`).** `crates/scx-num/tests/truth_oracles.rs` (18 tests) runs the
  t_extent 14, t_math 6 and t_tol 2 oracles on edge values (NaN, infinities, `±BIG_DOUBLE`, the
  `EFF_ZERO` and zone thresholds and an ulp either side, huge and tiny) and seeded draws, with no
  pin. Each oracle is the closed form `pin_truths.rs` already held (NaN-skipping extremes, the hull
  of the non-NaN values, a bound moved by a distance, the ordered image under a scale, `EFF_ZERO (1
  + m)`, the line-box crossing parameters, a NaN period as period 0). Each runs on every input,
  not only where the pin disagreed; all agree with scx. No number is read from the pin. The six
  max/min cases test `f64::max` and `f64::min` (scx has no function of its own for them): they
  state what every extent routine relies on, nothing more.
- **Kept in the difftest.** The `truth_defect` entries stay in `t_extent`, `t_math` and `t_tol`:
  they carve the pin's disagreeing inputs out of the pin comparison, so removing them would fail
  the smoke test. The oracle code in `pin_truths.rs` is therefore still used there; nothing was
  removed.
- **Left (1 `TruthDefect` family).** The ODE entries (`pin_truths::ode_powf`, every `t_ode` test):
  the truth is the pin's own integrator rebuilt with `fmath::powf`. That needs the pin; the closed
  forms are held by `t_ode`'s `truth_*` tests, to be ported with the ODE rows. The harness's
  remaining count of 4 are definitions, not entries.
- **`pin_geom_truths.rs` (5 tests): left.** They judge the pin's intersectors against the
  testkit's truths and assert known pin defects; they check no scx behaviour. The scx side is
  already native against the same truths: `scx-surface/tests/intersect.rs` (T2) and
  `scx-ssi/tests/plane_sections.rs`, `quadrics.rs`, `coaxial.rs` (T5).
- **Exact partials: already native.** `scx-nurbs-surface/src/enclose/tests.rs` holds every
  enclosure to the exact partials (`over_holds_the_exact_partials`, `piece_is_over_inside_a_span`,
  `regrouped_sums_hold_the_truth_and_lie_inside_the_pin_order`). `pin_defects::enclose_inside`
  keeps only its inside-the-pin half.
- **Inventory.** Of the 400 C-pin rows, 4 cite a moved oracle, all as a similarity guess (low). One
  is re-cited to C-truth (`a_box_across_a_knot_line_is_enclosed_piece_by_piece`, to the exact-partials
  tests above, med). The other three stay C-pin: `unbounded_ends_do_not_expand` (the pin's end
  marker, which scx does not have), `point_just_outside_the_sphere_pole...` and
  `a_scaled_body_is_measured_at_its_own_zone_tolerance` (a heal run) share a name with an oracle, not
  its behaviour. Open: these three need their own truth test (TV2 and TV7's families).

## 8. TV12 as built (11-30)

**Scope.** The 807 C-truth rows whose citation read "nearest scx test; behaviour overlap unverified"
(the 127 rows that name their counterpart, the 19 Stop/Budget rows citing 01 §6.3 and the 4 rows
already marked "pin test read" were left alone). No row's counterpart is in `truth_interval_tv4.rs`,
`truth_svd_tv4.rs` or a TV3 file, so none were skipped for TV3/TV4. Rule applied: a row stays C-truth
only if the scx test checks what the pin test checks and is a truth test (8.5: runs without the pin,
outside `scx-difftest`, no pin-copied numbers).

**Method.**
1. *Mechanical pass.* The pin test and the cited scx test were extracted by name (807 of 807 found).
   Each body was reduced to its identifiers (stop words and short names removed); an identifier is
   rare if it occurs in 40 or fewer of the 1614 bodies. A row is plausible if the two tests share at
   least one rare identifier or at least two distinctive name words (words like body, face, plane,
   same left out). 430 rows had neither, and went to G without a hand read (the pin and scx APIs
   differ, so this pass can only be conservative: it cannot prove a match).
2. *Read pass.* The other 377 rows were read in 7 batches of 53 or 54 by reviewers who saw both bodies
   (truncated at 70 lines, files opened when needed) and gave K (kept), G, CP or P. Several reviewers
   judged G from the names and the head of a body without a grep for another scx test, so the G calls
   mean "the cited test does not check it", not "no scx test does".
3. *Own check.* I re-read the 30-row sample below and every K and P row's citation line.

**Outcome (807 rows).**

| Area (inventory) | rows | kept C-truth | G | C-pin | P |
|---|---:|---:|---:|---:|---:|
| sc-src | 412 | 17 | 391 | 1 | 3 |
| ops | 123 | 9 | 113 | 0 | 1 |
| sc-tests | 94 | 2 | 91 | 1 | 0 |
| kernel (app) | 89 | 2 | 87 | 0 | 0 |
| step | 33 | 3 | 30 | 0 | 0 |
| smlib | 26 | 2 | 24 | 0 | 0 |
| tess | 23 | 0 | 23 | 0 | 0 |
| ssi | 4 | 0 | 4 | 0 | 0 |
| record | 3 | 3 | 0 | 0 | 0 |
| **all** | **807** | **38** | **763** | **2** | **4** |

So 38 of 807 guesses (4.7%) held, in line with TV2's 4 of 119 (3%). The inventory now has 166
C-truth rows (128 named, 38 sorted), 185 C-pin (after TV3 and TV4), 5256 G and 1511 P. The 763 new G rows each carry a
note naming the likely TP/TV task (the cited scx test's crate where the reviewer gave none). The two
C-pin rows (`a_quadrature_step_is_not_accepted_on_a_blind_embedded_estimate`,
`the_same_feet_solve_to_the_end_when_the_interval_ends_on_the_...`) have only a `t_ode` truth entry in
the difftest. The four P rows cite their port: `scx-mass/tests/truth.rs::every_kind_holds_its_closed_form`
(sphere mass and area), `scx-surface/src/gap/tests.rs::a_line_over_a_bilinear_plane_patch_is_its_height`,
`scx-planar/tests/recognition.rs::what_is_not_a_circle_is_not_recognised` and
`...::four_quarters_on_conjugate_diameters_are_their_ellipse`. The 16 rows whose guess was a difftest
file (for example `pin_geom_truths.rs::pin_revolved_pairs_against_t5`) went to G, not C-pin: the pin
test was not shown to be checked there either.

**Spot-check (30 random decisions, seed 1130, re-read by me: 8 K, 11 reviewer G, 11 mechanical G).**
All 30 verdicts stood.
- K: 386 (capped fit past the aim), 298 (global-solver leaf pairs), 152 (sweep twist and scale),
  180 (torus area), 732 (split refusals), 273 (rip along an arc), 423 (non-ellipse quarters), 214
  (p21 parse). Two are looser than the rest: 180 relies on the torus being among `Kind::ALL`, and
  732 covers the refusals, not the pin's "a sheet that does not cross gives none" assertion.
- Reviewer G: 166, 381, 158, 59, 324, 642, 67, 738, 293, 147, 123 (each cited test checks another
  thing: a refusal, a different curve family, a different blend).
- Mechanical G: 401, 120, 48, 194, 182, 684, 803, 16, 146, 580, 658. Row 182 is the nearest miss: the
  scx test `a_chord_across_the_seam_drops_to_an_arc_at_its_height` ports the drop of a chord over a
  cylinder seam, which is half of the pin test (the pin also splits the face), so it is right as G
  with that scx test as a partial counterpart (TP-surface should cite it when it ports the split).
Zero reversals in 30 gives an upper 95% bound of about 10% on the error of the G calls, which is
consistent with the sort being conservative: a wrong G costs a port test that already exists.

**Open.** 763 new G rows are the work list for the TP tasks; a TP builder who finds a port under
another name moves the row to P. The reviewers' shallow G calls (names plus the head of a body) are the
main risk, and are the reason the notes say "cited test does not check it".

## 9. TV14 as built (11-30)

**Scope.** The 185 C-pin rows left after TV12: 146 kernel source (`sc-src`), 16 ops, 15 kernel
tests, 3 smlib, 3 ssi, 1 kernel and 1 record. Each row's only check was a difftest entry (a
similarity guess or a named entry). Same standard as TV12: a row is C-truth only if a truth test
(closed form, invariant, exact reference; runs without the pin, outside `scx-difftest`, no
pin-copied number) checks what the pin test checks. The difftest entries are untouched.

**Method.**
1. *Read.* I read every pin test body (up to 45 lines, longer where the head did not settle it)
   next to its cited difftest entry. In every case the entry was a name-nearest guess that does not
   test the pin test's behaviour (case c, which is why none of the 185 is closed by its difftest
   entry); the rows went to the outcomes below by what scx can check.
2. *Find the scx surface.* For each behaviour I looked for the scx function and for an existing
   native test (scx-nurbs has 12 modules of unit tests, scx-nurbs-surface exact-reference edit
   and jet tests, scx-algo `pbox_truth.rs`, scx-ssi `coaxial.rs`).
3. *Write or cite.* Where an scx API held the behaviour I wrote the test from a closed form
   (Bernstein and hat functions, the circle `x^2 + y^2 = r^2`, `S = (u, v, u v)`, a cell of
   `floor(n x)`, the integral `1/6 + a/5`); where a native test already held it I read that test
   and cited it (case d).
4. *Rows that stayed open* went to G naming the TP task (the pin function has no scx counterpart,
   or the counterpart tests another thing), to N (blend, offset, CV editing, polar boxes: the
   task is already a later step) or to D (type-code and kind queries, cell and cache ownership,
   allocation budgets that const-generic orders make unrepresentable).

**Outcome (185 rows).**

| Area | rows | C-truth, new test | C-truth, existing test | G | N | D |
|---|---:|---:|---:|---:|---:|---:|
| sc-src (kernel source) | 146 | 14 | 4 | 102 | 15 | 11 |
| ops | 16 | 8 | 0 | 8 | 0 | 0 |
| sc-tests (kernel tests) | 15 | 0 | 1 | 14 | 0 | 0 |
| kernel (measure) | 1 | 1 | 0 | 0 | 0 | 0 |
| smlib | 3 | 0 | 0 | 3 | 0 | 0 |
| ssi | 3 | 0 | 0 | 3 | 0 | 0 |
| record | 1 | 0 | 0 | 1 | 0 | 0 |
| **all** | **185** | **23** | **5** | **131** | **15** | **11** |

The 5 existing tests are `scx-nurbs` `deviation/tests.rs` and `bezier.rs`, `scx-algo`
`pbox_truth.rs` (twice), `scx-nurbs-surface` `edit.rs` and `scx-ssi` `coaxial.rs`. The inventory now
reads C-pin 0, C-truth 194, G 5,387, N 4,398, D 2,595, P 1,511. No row went to P: a P row needs a
test that ports the pin test, and here each C-truth citation checks the behaviour without being
the pin test's port.

**Tests added (22: 21 run, 1 ignored).**
- `scx-nurbs/tests/truth_tv14.rs` (12): partition of unity and derivative sums over three knot
  vectors both sides, the degree-one hat, the cubic Bezier basis against Bernstein, the quadratic
  end derivatives, knot insertion merging in order, a rational arc staying on its circle
  through a split, the split pieces being the curve, refusals, Pascal's rule, a cubic and a
  quartic interpolating their data with end derivatives.
- `scx-nurbs-surface/tests/truth_tv14.rs` (3): the bilinear saddle's point and partials, a plane,
  a split and a sub-patch against the surface.
- `scx-algo/tests/truth_tv14.rs` (5): the voxel of a point and its box, the contact merge table,
  the sorted-insertion duplicate, a quadrature step on a blind embedded estimate (closed-form
  integral). One is ignored (below).
- `scx-mass/tests/truth_tv14.rs` (1): cylinder and cone volumes at three distances from the origin.
- `scx-curve/tests/truth_tv14.rs` (1): points of a very short ellipse arc invert to themselves.

**Bug found (1, ignored, not fixed).** `ObjsInVoxels::map_point_to_voxel` puts a point before the
near side of the box in the last voxel of that axis, not the first (`(-5, 2, 0.5)` in a 4-cell unit
grid is `(3, 3, 2)`, the closed form and the doc say `(0, 3, 2)`). `ulong_from_f64` reproduces the C++
cast of a negative double to `unsigned long` (undefined behaviour, wrapped to a huge index and then
clamped by the caller). `a_point_before_the_box_is_in_the_first_voxel`, ignored with the reason
(fixed by TV14b, below).

**TV14b as built (11-30).** The cast had one caller, `map_point_to_voxel` (three calls); no other
float-to-integer cast in `scx-algo` can take a negative or NaN input to a wrong index (the rest are
bit-field reads, a positive growth rule, `gap_histogram_index` after its `> 1e-6` test, and
`usize` to `i32`/`isize` conversions of small counts). `ulong_from_f64` and `cvttsd2si` are
removed; `voxel_along(offset, step, n)` is 0 for a negative offset (the sign is read on the offset, not the quotient: a zero-width box axis has a width of `-0.0` in the difftest, whose quotient is `+inf`), else `min(offset / step, n - 1)` through Rust's saturating cast; so a negative
position or `-inf` is voxel 0 and `+inf` the last. NaN (a NaN coordinate, or `0 / 0` on a
zero-width axis) is voxel 0, written as an explicit branch: first because it is what the saturating
cast gives, so no case differs from the plain clamp, and a NaN point has no side of the box to be
nearer to. Work: per axis one sign compare and one `min` (and an `abs`) replace the x86 cast's range
compares (two to three per axis); no new calls, no allocation. The ignored test is un-ignored. Test removed: `ulong_conversion_matches_x86_gcc`, which
proved only that the helper copied the x86 cast (wraps, `2^63` for NaN); replaced by
`voxel_along_clamps_to_the_axis`. `hash_table::tests::map_point_and_bbox` asserted the defect
(`ix == 3` at `x = -2`); it now asserts 0, with a point past the far side asserting 3. Difftest:
`t_hash::ht_voxels` draws points down to `-0.1` times the box, where the pin answers the last
voxel; its `pin_defect` now covers both the f64-range box and this one (`Applies::Disagreeing`, each
check held to its truth: finite numbers, and index 0 on every axis where the point is negative);
the kind-4 record gained the point as its first three numbers, on both sides.

**Divergence noted, not tested as a bug** (`bug:touch-measured-by-gap-or-radius`)**.** Row 173: the pin (#396) types a sphere-sphere meeting as
a touch only when the circle's radius is within the tolerance (a circle of radius 1e-3 to 1e-5 stays
a circle, `sphere_plane_loop_above_tolerance_is_a_circle`); scx's `depth_rule` (63 SS4) types it by
the gap `r^2 / 2` against the tolerance, so a circle of radius 1e-3 at a tolerance of 1e-6 has a gap of
5e-7 and is a touch. Both agree below a radius of 1e-5; whether a small loop above the tolerance is a
touch is a ruling for TP-ssi-local, not a result here.

**Spot-check (20 random decisions, seed 1130, re-read by me).** Rows 4, 31, 41, 47, 48, 57, 76, 79,
81, 91, 94, 100, 101, 110, 122, 138, 142, 144, 166, 176: 5 C-truth or D (4, 100, 101, 110, 138),
15 G. All 20 verdicts stood. Looser than the rest: row 4 (the pin
helper's degree-0 side convention is not ported), row 28 (the scx deviation bound is the rounding
floor, not exactly 0, where the pin returns 0.0), rows 13 and 15 (the line and closed-curve variants
are ops-level; scx splits at `u` as given where the pin snaps within 1e-8 of an end).

**Open.** 131 G rows are for the TP tasks (TP-nurbs 39, TP-curve 30, TP-surface 21, TP-ssi-local 21,
TP-nurbs-surface 11, TP-step 5, others 4). The largest families with no scx counterpart are the pin's curve-curve
intersections (rows 22, 49, 176, 177), curve length (164-167) and the Hermite curve kind (42-44),
which scx does not have. D and N rows need the owner's glance (cells, blends, offsets).

## 10. TV3b built 11-30

TV3's four ignored truth tests are now fixed in scx and run. None of the four functions has a
production caller: the only users are the difftest, the bench (`algo_geom.rs`, with its API
unchanged) and tests. So no caller's behaviour changes.

- **`Extent1d::inversion` of a point interval.**
  - The test is now `denom <= |numer| * EFF_ZERO` (it was `<`).
  - At the interval's own point (`0/0`) it answers no parameter, and the point is contained.
  - Off the point, where `|numer| * EFF_ZERO` underflows to 0, it also answers no parameter where
    upstream gave ±inf.
  - Carve-out: `pin_defects::e1_point_inversion`, for a point interval and a finite value.
- **`Extent2d::inversion`.**
  - Containment is tested first. Then only a coordinate outside by at most `tol` is snapped.
  - With a NaN `tol` nothing is snapped, so the degenerate-side test still refuses a point off it,
    as before and as the pin does.
  - Carve-outs: `e2_point_tol` and `e2_point_map_to_domain`, on the inputs that scx's own
    `is_point_on_boundary && !contains_point` picks. scx's answer must be `PointOutsideExtent`.
- **`PseudoBox::distance_to_point`.**
  - Exact on every basis. On a square basis it uses the coordinate gaps. On a skew basis it is a
    least-squares solve over the flats (faces, edges, vertices) that `p` is outside of: 26 held/free
    patterns, pruned to those holding a face `p` is past, each a 0-, 1- or 2-unknown solve, with
    the least feasible one kept.
  - It is 0 inside and NaN for a point that is not finite.
  - A distance whose square overflows is rescaled by exactly 2^-600. The difftest found that a
    point at `z = -1e300` gave inf.
  - Carve-out: `pb_point_queries` is a `better` rule. The harness gained a two-body `better` arm.
    Containment and classification must equal the pin's. The distance must lie between the
    largest face-plane distance (a lower bound) and a converged projected coordinate descent (an
    upper bound), and agree with the descent to 1e-7 relative.
- **`PointSet::tight_pbox`.**
  - The start box is turned about its third vector by rotating calipers over the convex hull of
    the points projected onto its base (Andrew's monotone chain). The result is kept when its base
    area is smaller.
  - Upstream's five fixed rotations and hull-edge turn are gone.
  - Carve-outs: `ps_set`, `ps_tight_about` and `ps_with_normal`. Where the plane-fit explanation
    does not hold, they hold scx to the truth: the type is the fit's, the centroid the mean, the
    box the hull, and the tight box holds every point, is about the given `z`, and has the least
    base area over every point-pair direction (brute force). `ps_with_normal` now applies where
    scx and the pin disagree (it was the lost-normal predicate only).
- **Tests.**
  - The weak/exact pair for the turned rectangle is merged into one exact test,
    `a_planar_rectangle_turned_in_its_plane_has_the_rectangle_as_its_tight_box`. Removing
    `a_planar_rectangle_turned_in_its_plane_is_held_by_a_tight_box_no_looser_than_the_axes` is on
    purpose: it proved that the box holds the points with a base between the rectangle's and the
    axis box's, and the merged test still asserts all of that before its exact area.
  - Added:
    - `a_tight_box_has_the_least_base_area_of_any_turn_about_its_normal` (planar and scattered sets
      against the brute force)
    - `distance_to_a_skew_box_is_the_nearest_of_its_surface_to_the_grid_spacing` (sandwiched by
      surface samples)
    - `a_distance_past_the_square_root_of_the_largest_float_does_not_overflow`
- **Cost.** Instruction counts by callgrind, per 1000 calls (per set for the tight box):

  | Case | Before | After |
  |---|---|---|
  | `Extent1d::inversion` | 15.0k | 15.0k |
  | `Extent2d::inversion` | 81.8k | 57.9k |
  | distance, square basis | 927k | 189k |
  | distance, skew basis | 928k | 2.10M |
  | tight box, rectangle | 13.9k | 4.4k |
  | tight box, planar 100 | 272k | 54.6k |
  | tight box, planar 10000 | 27.0M | 7.5M |
  | tight box, scattered 100 | 43.5k | 57.1k |
  | tight box, scattered 10000 | 3.5M | 7.5M |

  - The skew distance costs 2.3x: the exact answer needs up to 26 small solves where upstream did
    3 plane intersections.
  - On scattered sets the hull's sort dominates. Upstream's turns ran on a hull it had already
    sorted only for planar sets.
  - No production code calls either function.

Decisions (coordinator to review):

1. **Calipers for every set type, not only planar ones.**
   - For: one rule; the least area is the documented contract; it is exact where upstream's fixed
     turns are not.
   - Against: up to 2x the instructions on large scattered sets.
2. **The exact distance, not a bound.**
   - For: there are no callers whose contract a bound would satisfy; "distance" in the name; the
     truth test can be exact.
   - Against: 2.3x on a skew basis, though the square basis is 5x cheaper through the fast path.
3. **The square-basis fast path.**
   - For: most boxes are square, and its answer is the same closed form.
   - Against: a second path to test, covered by the truth tests on both bases.
