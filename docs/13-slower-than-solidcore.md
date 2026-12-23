# 13. Slower than solidcore, accepted on purpose

Cases that scx answers correctly but at more than about 1.5 times the cost of the pinned
solidcore, and that were merged anyway because the answer was worth more than the wait. Each is
here so that it can be made faster later. An entry is removed when its cases are back under 1.5
times.

This is not a list of every slow case. Older cases found by a survey are at the end, under "Known,
not accepted". Any other case over the limit was not accepted, and is a fault to report.

Each entry gives:

- the cases, with solidcore's cost, scx's cost and the ratio, in instructions executed, the
  commits compared and how to measure them again;
- where the time goes, by stage;
- what has been tried and why it did not work;
- the ideas left, marked as estimates;
- the follow-up row.

## Entries

### A rod run into a round thread's first part (SD361, rod_into_thread, scx-ssi via scx-boolean, 2026-12-06)

scx `area-enclosure-memo-1` against solidcore ba1011fe0d and scx main 87f1211431: user-mode
instructions on one pinned core, op only (the probe building the bodies subtracted), release
probes; scx 7 runs min (its counts vary run to run by up to 1.1G on one binary, same results),
the pin best of 3. Figures and the probes: docs/research/88, "SD361 enclosure memo slice 1".

| case | pin op | scx main | scx branch | branch / pin |
|---|---|---|---|---|
| seam 0, rod u thread | 2.20e9 | 14.64e9 | 12.54e9 | 5.7 |
| seam 0, thread - rod | 2.54e9 | 14.71e9 | 12.67e9 | 5.0 |
| seam 2, rod - thread | 1.86e9 | 14.02e9 | 12.12e9 | 6.5 |
| seam 3, rod u thread | 2.28e9 | 14.30e9 | 14.11e9 | 6.2 |

Where it goes: about 85% in the face-face intersections, most under `scx_ssi` `rim_curves::trace`
and `Survey::edges` solves, whose Krawczyk tests enclose the NURBS net of the screw wall (rod-profile-1,
12-11). Tried: the pin's memo of the pieces' middle sums (`MiddleMemo`), now each surface's
(`Middles`): 13 to 14% off seams 0 to 2, 1% off seam 3. Left (estimates): the Taylor sums and
quotient over a box asked again (3.8x repeats, 309k calls on 82k boxes on seam 0) by a memo of the
result by box, beyond the pin; seam 3's profile, not yet taken.

Slice 2 (12-12, `area-memo-2-1`, PF3155, against scx main 0a740b6a83, same probes and pin): the
surface's memo keeps each box's enclosure too (beyond the pin), the same bits. 15 to 16% off seams
0 to 2 and 8% off seam 3 against main, peak RSS +13 to +34 MB:

| case | pin op | scx main | scx branch | branch / pin |
|---|---|---|---|---|
| seam 0, rod u thread | 2.20e9 | 12.16e9 | 10.25e9 | 4.7 |
| seam 0, thread - rod | 2.54e9 | 12.67e9 | 10.79e9 | 4.2 |
| seam 2, rod - thread | 1.86e9 | 12.13e9 | 10.29e9 | 5.5 |
| seam 3, rod u thread | 2.28e9 | 14.11e9 | 13.03e9 | 5.7 |

Still 4.2 to 5.7x the pin: the target of 2x needs work outside the enclosures (not profiled on this
slice).

Slice 3 (12-12, `area-memo-3-1`, PF3155, against scx main 4327dca851, same probes, the pin's probe
rebuilt; profile and figures in docs/research/88 "SD361 slice 3 as built"). The profile put 79% of
seam 0 in the general intersector (8.1e9 against the pin's 0.85e9 in its tracer) and 11% in the
trim gap bounds (1.1e9, the pin's 1.0e9). Half of the intersector's work was a second stage pass
asking each face pair the same question again (the pass PF1124's edge-end seeds start); the stage
now keeps each pair's answer and reads it there, charging the same units: the same bits, 32 to 36%
off every case, peak RSS 5 MB lower:

| case | pin op | scx main | scx branch | branch / pin |
|---|---|---|---|---|
| seam 0, rod u thread | 2.20e9 | 10.25e9 | 6.97e9 | 3.2 |
| seam 0, thread - rod | 2.63e9 | 11.28e9 | 7.22e9 | 2.7 |
| seam 2, rod u thread | 1.87e9 | 10.29e9 | 6.74e9 | 3.6 |
| seam 3, rod u thread | 2.37e9 | 13.46e9 | 8.67e9 | 3.7 |

Left: the intersector is still 4.9e9 against the pin's 0.85e9, in `rims::Work::search`
(curve-surface hits of the rims, 1.6e9), `Survey::edges` (edge root solves, 1.1e9; 3% of them
repeat a solve of the same survey), the march's certification (0.55e9) and the
rest of the survey (0.9e9). The pin traces this contact with its tangent tracer and no
certified survey; closing the gap is a design change, not a memo (coordinator row).

Slice 4 (12-06, `area-thread-perf-1`, PF3957, against scx main 86783602 and the pin 1dd23931a8,
dx 0; figures in docs/research/88 "PF3957 as built"). The march's certificate asked each vertex's
strip (both walls' Hessians over balls) once per span either side of it, at each test round; the
march now keeps each answer by its uv, the same bits. 20 to 25% off seam 0, every mode; other thread
cases under 0.1%:

| case | pin op | scx main (Sample) | scx branch (Sample) | branch / pin |
|---|---|---|---|---|
| seam 0, rod u thread | 2.11e9 | 8.02e9 | 6.02e9 | 2.9 |
| seam 0, thread - rod | 2.13e9 | 8.56e9 | 6.56e9 | 3.1 |
| seam 2, rod - thread | 2.09e9 | 5.75e9 | 5.75e9 | 2.75 |

Left: the certified survey (27 to 34%), the rims' search (17%), and on seam 2 one face pair
surveyed twice (the march's, then `rim_curves::trace`'s `rest`). Prove at -1e-10 (10.8e9 against
the pin's 3.58e9; Sample 2.24e9) is in PF2150's refit reproofs, Defer
too: PF3971. One survey per pair: PF3972.

**Follow-up:** SD361 stays open (coordinator).

### An arc of a flattish ellipse asked a loose length width (SD355, PF2976, scx-curve, 2026-12-11)

scx `area-ellipse-len-1` against solidcore ba1011fe0d and scx main 753df04e: user-mode instructions on one pinned core, op only (a load-only run subtracted). scx: `Curve::length_bracket` on `Curve::Ellipse` in the test profile with debug assertions off; the pin: a release probe calling `Curve::length_bound` on an `Ellipse` arc of the same angle.

| case | pin op | scx main | scx branch | branch / pin |
|---|---|---|---|---|
| 10 by 0.5, arc 0 to 1.5, width 1e-3 | 0.74e6 | 0.77e6 | 2.64e6 | 3.57 |
| 10 by 0.5, arc 0 to 0.1, width 1e-6 | 1.47e6 | 1.53e6 | 2.64e6 | 1.80 |
| 15 by 8, full turn, width 1e-6 (for scale) | 260.1e6 | 266.9e6 | 0.05e6 | 0.0002 |

**Where the time goes.** All in `ellipse_length::series`: 512 nodes, 512 x 256 products. The certified truncation bound has `1 / (1 - q)` factors (`q = |a - b| / (a + b)` = 0.905 here), so it needs a few hundred nodes even for a loose width, where the B-spline halving stops at 65 to 129 pieces.

**Tried.** Scaling the bound's aliased and tail terms by the arc's length (in): 0.1-long arcs at 1e-3 went from 512 to 256 nodes (2.64e6 to 0.81e6).

**Ideas left (estimates).** Take the B-spline route when the series' node count times its per-product cost is above the halving's likely pieces (an estimate from the width and the curvature), or sum the coefficients by FFT (`N log N`, not `N^2 / 2`): either brings these back to about the pin's cost.

**Follow-up row:** SD355.

### Splitting by a whole NURBS torus (SD13, PF1243, scx-boolean, 2026-12-09)

scx `area-split-nurbs-cost-1-1` against solidcore ba1011fe0d and scx main 4bd4eb9bc: user-mode instructions on one pinned core. The pin's op is a probe running its `split_body` on `make_box` and the tool as a `RationalSpline` record (the scx tool's own net, written out), less the run that only builds the box; scx's is `scx_boolean::split` alone, less the run that skips it. The tool is `split.rs`'s `a_box_by_a_whole_nurbs_torus` ring (R 6, r 2 about z, its exact NURBS image over the whole domain).

| case | pin op | scx main | scx branch | branch / pin |
|---|---|---|---|---|
| torus inside the box [-10, 10]^3 | 288.0e6 | 496.6e6 | 496.6e6 | 1.72 |
| box top through the equator | 347.6e6 | 1457.0e6 | 1051.4e6 | 3.02 |
| NURBS tube r 3 through [0, 10]^3 (`nurbs_tube`) | 324.3e6 | 18.6e6 | 18.6e6 | 0.06 |
| quadric ring torus inside (for scale) | 277.4e6 | 21.6e6 | 21.6e6 | 0.08 |

**Where the time goes.** Inside: 92% is `pinch::nest`'s `volume_sign` of the torus shell (the two shells either side of the sheet are mirrored, no face is planar, so neither `supported` nor `by_component` settles one, and the sign is measured by the certified enclosure, `scx_mass` Taylor cells on the rational patches). Equator (branch, sampled profile): faceface `runs_along` proving the traced sections along the sheet's seam (the torus's v = 0 seam is its outer equator, in the box's top plane) 36%, the general SSI trace 37%, the imprint's pcurve fits 18%. On main a further 28% went to recognising each torus face (`reading::read`) as a torus, which the readings then dropped (only a plane or cylinder is read); the branch no longer tries the cone and the torus there.

**Ideas left (estimates, each a new decision rule or a result change, so for a ruling):** read a NURBS face proved to be a torus as that torus in stage 4, as planes and cylinders are read (the pin reads nets as surfaces of revolution when it makes them), so the plane x torus closed form answers the equator case; decide a closed shell's sign from a certified extreme point (the hull's top attained by an interpolated net point, the normal there along the direction) before measuring its volume.

**12-06, split-nurbs-cost-2 slice 1 (`area-split-nurbs-cost-2-1`).** `pinch::nest` reads the torus shell's sign off a certified extreme point (the net's control point at the tube's top, passed through, highest along z by the net's hull, its normal's side exact) before measuring its volume. Same host and probe, scx main 9f04d5bd83 against the branch: inside 479.5e6 -> 5.4e6 (0.019x the pin); equator 977.5e6 -> 977.6e6 (2.81x the pin; the rule's tries on its shells, about 70e3, find no point and the plane settles them as before). The split bodies hash the same on both.

**12-06, split-nurbs-cost-2 slice 2 (`area-split-nurbs-cost-2-2`).** A NURBS face that the recognizer certifies as a torus is read as that torus (all of its uv, never open), so the box top meets it in the closed form's circles; the reading skips only the cone. Equator 977.6e6 -> 643.9e6 (1.85x the pin); inside unchanged at 5.4e6. Back volume 236.87050562 (truth 2 pi^2 R r^2 / 2 = 236.87050563; main 236.87050662, 1.0e-6 off). What remains (perf): fitting and certifying the circles' pcurves on the net (`scx_surface::gap::compose`, `fit_pcurve`, `scx_nurbs_surface::enclose`), and the torus certificate.

**12-06, split-nurbs-cost-3 slice 1 (`area-split-nurbs-cost-3-1`).** The inner section circle lies on a control row of the torus's quarter-arc net, so stage 5 gives its exact angle line on the turn's arcs (`scx_surface::pcurve` `turn_iso`) instead of fitting a spline. Main box, release, scx main 3124f1038e against the branch: equator 646.3e6 -> 414.8e6; inside 8.16e6 unchanged (these are the main box's figures; the slice 2 figures of SNC2 came from another host). Three other NURBS splits (the `nurbs_tube`, a NURBS sphere cut at z = 1.5, the torus cut at z = 1) are unchanged and hash the same.

**12-06, split-nurbs-cost-3 slice 2 (`area-split-nurbs-cost-3-2`).** `runs_along` proves a section circle along a NURBS edge that `Curve::as_arc_within` proves a circle (the torus's seam) by the circle-circle closed form, the edge's proved distance added. Same host and method: equator 414.8e6 -> 210.9e6, 0.61x the pin; the inside case and the three other NURBS splits unchanged, same hashes. What remains, by self time in a sampled release profile (no call graph): `scx_nurbs_surface::enclose`'s interval Taylor enclosures of the net, about 55%, and `scx_algo::bernstein` products, about 10%; their callers are not yet split out (the torus certificate and the pcurves' `lifted` checks both use them).

**Follow-up:** SD13 stays open on PF1243.

### The Full check of a framed sweep's walls across their crease (SD297, PF2580, scx-check, 2026-12-10)

scx `area-framed-sweep-band-1-1` against scx main 48651b7efa: user-mode instructions on one pinned core, best of 3, test profile (debug assertions on). The op is `scx_check::check(.., Scope::Full)` on the sheet, less the run that only builds it. The sheet is `sweep_open.rs`'s bent chain (0,0)-(0,2)-(1.5,2) on the xy frame, swept round `quarter()` with each frame. The pin was not measured: solidcore has no certified check to set against `scx-check`. On main the pair was refused at once (`SsiRefused { cause: Procedural }`, undecided); the branch decides it.

| frame | scx main (undecided) | scx branch (clean) | branch / main |
|---|---|---|---|
| twist 0.3 | 0.72e9 | 5.81e9 | 8.1 |
| end scale 0.95 | 0.64e9 | 5.13e9 | 8.0 |
| Direction (1,1,0) upright | 0.94e9 | 9.22e9 | 9.8 |

- Where the time goes: nearly all of the pair's time is the walls' bands on their definitions (twist: 177 ms of a 181 ms pair). The images link (`band::images_apart`) encloses each wall's image on its definition apart, so the derivative term shrinks only with the square of the piece. Twist and end scale prove at 16 pieces. Upright's two accuracies (3.3e-6 each) leave 9.997e-6 against the 1e-5 allowance, so it proves only at 128 pieces.
- Tried: reading the cost per count. Nothing cheaper fits in this slice.
- Ideas left (estimates): by the frame law both walls are one motion, `S(u, v) = M(u, g(v))`, affine in the profile point at each `u`. So the two images' difference is the motion's linear part applied to the profiles' difference, `M(u, g_a) - M(u, g_b)`. Enclosed that way, the difference cancels at the shared corner rather than costing twice. This needs a `PathMotion` call for the moved difference (in scx-surface) and a band route to it. It should bring upright to the twist case's count.
- Follow-up: SD297.

### The single round of a cone wall's ruling ending on the tangent torus (SD293, PF2559, scx-blend, 2026-12-09)

scx `area-blend-ribtrace-1-1` against solidcore ba1011fe0d and scx main f8ec764b37: user-mode instructions on one pinned core, best of 3. The pin's op is a probe running its `blend` (every SolidCraft fix) on the body, less the run that only builds the body; scx's is `scx_blend::blend` alone, less the run that skips it. The body is `cone_wall.rs`'s `arc_wedge`, the ruling alone rounded.

| r | pin op | scx main | scx branch | branch / pin |
|---|---|---|---|---|
| 1.0 | 2.048e9 | 5.378e9 (built) | 5.378e9 | 2.6 |
| 1.1 | 2.098e9 | 20.49e9 (refused) | 23.58e9 | 11.2 |
| 1.2 | 2.099e9 | 31.48e9 (refused) | 34.00e9 | 16.2 |
| 1.3 | 2.146e9 | 4.31e9 (refused) | 7.29e9 | 3.4 |

- Where the time goes: at r 1.1, 1.4 s of the op's 1.9 s is the general intersector's cut of the round by the torus face (`Ctx::cut_pieces`), 125 ms at r 1.0. Its trace comes back looser than the approximation tolerance, near the rail end where the round touches the torus tangentially, and the march (31 ms) replaces it. Main paid the same trace before refusing; the branch adds the rest of the build, about 3e9.
- Tried: nothing beyond measuring. Marching such an end without the general intersector first is the route the END RIB ROUTE ruling (12-06) keeps out.
- Ideas left (estimates): decide a tangent end up front from the rail end on the seam and both faces' normals, so the intersector is asked only away from it; or bound the intersector's refinement near a tangent contact.
- Follow-up: SD293.
- 12-09, `area-blend-trace-cost-1-1` (same host and method, scx main f57912cf against the branch; the pin's figures above): most of the cut's cost was not the trace but the refit of the loose branches after it. The field path traces the torus cut in 66 ms (r 1.1) and 61 ms (r 1.2) as two crossing branches whose claims, 2.7e-5 and 8.2e-5 mm, are past the 5e-6 the rib needs. `compact` then refits both (PF2150/PF2478), and because the 3D claim is past the bar it re-proves each curve against both surfaces over the whole branch, 365 ms and 629 ms. The refit can only add its move to a crossing claim, so the branch stays loose, and `cut_through` refuses it either way. The rib cut now calls `scx_ssi::general::intersect_within`, which leaves such a branch as traced. The march (certified by `on_surfaces` at all four sizes) and the body are unchanged.

| r | pin op | scx main | scx branch | branch / pin |
|---|---|---|---|---|
| 1.0 | 2.048e9 | 5.379e9 | 5.379e9 | 2.6 |
| 1.1 | 2.098e9 | 14.93e9 | 6.169e9 | 2.9 |
| 1.2 | 2.099e9 | 21.03e9 | 6.165e9 | 2.9 |
| 1.3 | 2.146e9 | 7.283e9 | 7.168e9 | 3.3 |

- Left (not tried): the rest over the pin is the net and the march, as at r 1.0 (2.6x), where the cut's trace is 69 ms. The other blend cuts that take `general::intersect` and refuse a loose branch (`corner.rs`, `crease_ring.rs`, `mixed/three_two.rs`, `turn.rs`) could take `intersect_within` too, once each is read to refuse every loose branch it gets.
- 12-10, `area-blend-trace-cost-2-1` (scx main dbc2d6202e; same method). The op as measured above runs in the test profile, where `debug_assertions` are on; the pin's probe is a release build. Built with `-C debug-assertions=off` (same opt level), the op is r 1.0 3.579e9 (1.7x the pin) and r 1.3 4.894e9 (2.3x), against 5.376e9 and 7.248e9 with them on. A third of the op is debug-only work, most of it row BL28's neighbour check in `room::breaks` (its third `faces_cross_pairs` call, debug builds only): 23% of the profiled op at r 1.0 and 30% at r 1.3.
- Where the rest goes (perf with frame pointers, debug assertions on, share of the op): r 1.0: the rib cut's `intersect_within` 37% (the field path refuses the square where the round touches the torus, `touch_end` proves a crossing node, and the survey's march, `marched`, takes 30% of the op; its branch is loose, so `cut_through` refuses it and the rib is marched, 6%), the closing net (`Blend::to_nurbs_across`, `net::decide`) 18%, `plan_body` 8%, the rail trace 6%. r 1.3: `intersect_within` 26% (now the field path's own trace), the net 21%, the march 6%, `plan_body` 6%, the trace 5%.
- Tried: `corner.rs`'s `section_spoke` now asks `intersect_within` (it drops every branch past the tolerance, so it keeps the same branches; not on this body's path). `crease_ring.rs`, `mixed/three_two.rs` and `turn.rs`'s `traced_rounds` keep a loose branch (as its certificate's accuracy, the branch through the vertex, or the pin's sampled check), so they stay on `intersect`; `turn.rs`'s `traced_mitre` refuses a loose branch only once its feet pass the reach tests, which the refit can move, so it stays too.
- Ideas left (estimates): the up-front tangent-end route for the rib (the END RIB ROUTE ruling keeps the certified cut first), about 30% of the op at r 1.0 and the field trace's 26% at r 1.3; the certified net's station solves (`span_solved` in `certify` and `knot`, about 13% at r 1.3), a net speed row of its own.

### The slanted block's chain round rolling from the strip onto the 90 round (SD236, PF2222, fillets pin tests, 2026-12-06)

scx `area-repin-fillet-gaps6-1` against solidcore ba1011fe0d: user-mode instructions on one pinned core, best of 3. The pin's op is a probe that loads the record and runs `blend_ordered`, less the same run with the op skipped; scx's is `scx_blend::blend_with` alone, less the run that skips it (no volume, no check).

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| pin_tests/fillets pt-11f84741e96e9833#0 (r 14) | 0.886G | 7.411G | 8.4 |
| pin_tests/fillets pt-3b8a208cd6c2fad9#0 (r 10 sqrt 2 - 0.01) | 0.822G | 7.387G | 9.0 |

**Where the time goes** (perf, pt-11f84741): the certified blend nets of the chain's round, `scx_surface::blend::net` series products and sums (about 16%), interval products and NURBS surface enclosures. The start rule PF2222 adds (one `nearest_run` over the face's edges at an end station) is not visible. Main refused both (unsupported), so there is no earlier built cost.

**Tried:** nothing beyond the profile; the cost is the net route the trace takes for the arc link and the roll-on pieces, not this slice's change.

**Ideas left:** split the 7.4G by link (the arc link's net, the top line's roll-on piece) before choosing; not measured.

### The drafted peg's front and concave rounds together (PF1014, fillets, 2026-12-04)

scx `pf1014` against solidcore 08ddd4cd09, measured with `coord/pin-cost.sh fillets <case> pf1014`: user-mode instructions on one core.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| fillets/report-drafted-peg-front-and-concave-rounds-together-r2#5 | 5.70G | 13.86G | 2.43 |

**Where the time goes.** Not split by stage. On main the case was refused after 4.43G (case-cost, main 889451f82); the rest is the build it now finishes: two passes of the roll-over, the rib marched on the continued end face past the seam, and the contract check and volume, which the scx figure includes. The run-out end PF1014 adds is one inversion of the rail point on the seam and one on the end face's surface; it adds no search.

**Ideas left** (estimates): a profile of the build, compared with the straight peg's (`report-peg-front-and-concave-rounds-together-r2#5`), to find which pass costs more on the cone (not measured).

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### A hollow lofted tube cut in half and joined (PF693, booleans/1140, 2026-12-04)

scx `pf1140` against solidcore 08ddd4cd09, measured with `coord/pin-cost.sh booleans <case> pf1140`: user-mode instructions on one core.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| booleans/1140-hollow-lofted-tube-cut-in-half-and-joined#6 | 41.0G | 97.6G | 2.38 |
| sweeps/1140-loft-hollow-tube-bands-halved-and-joined#6 (under the limit, for comparison) | 30.0G | 34.1G | 1.14 |

**Where the time goes.** A flat profile of the case: most of it is interval enclosures of NURBS patches (`scx-nurbs-surface` `enclose`, `taylor` and `homogeneous`, and interval products). They are reached from the edge/face search (`scx-surface` `nurbs_hits`) and from the face/face survey (`scx-ssi` `general`). The scx figure includes the contract check and the volume. No split by stage was taken. On main the case was refused, after 135.6G (case-cost, main 6ee724238). The two rulings of pf1140 (merging a sliver into its neighbour, and reading a crossing at a corner) do not add searches. They let the case finish.

**Ideas left** (estimates): the pin answers these pairs by tolerance with no proof. A cheaper exclusion before the certified edge/face search, with a box test on the patch hulls against the curve's pieces, might save part of it (not measured).

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### A chamfer that ends where its support is split (PF937, 2026-12-04)

scx `pf937` against solidcore 08ddd4cd09. 23831's edges 22 and 31 chamfered alone. User-mode instructions of the one
blend call, on one core of one machine: for scx, the process with two calls less the one with none, halved; for
solidcore, the recorder stopped just after the call less just before it.

| Size | solidcore | scx | Ratio |
|---|---|---|---|
| 0.1 | 441M | 648M | 1.47 |
| 0.5 | 394M | 666M | 1.69 |
| 0.8 | 427M | 783M | 1.83 |

**Where the time goes.** The blend is made twice: once on the body as given, which is refused (273M to 309M), and once
on a copy with the split faces merged. The merge and the put-back weren't counted apart. The same edges as a round cost
1225M to 1396M against solidcore's 6213M to 6377M.

**To fix.** Find the split before the first trace, or keep the links of the first trace that the split doesn't touch.

**Fixed by PF953 B (2026-12-04).** The split is read in the plan and the round rolls on over it, one blend: chamfer 0.5 443M, round 0.5 545M against solidcore's 427M and 5534M on its own run (88, "PF953 B as built").

### A chain of chamfers beside a window's chamfer, and one on a slot's wall (PF106, 2026-12-03)

scx dcab22c85 (main 8ec5c962a merged) against solidcore 08ddd4cd09. Instructions of the one blend call, user mode, one
run on one core. To measure again: run the fillets difftest
(`t_fillets::fillets_corpus_progress`) with `SCX_FILLETS_ONLY=18823` on one core and count the
instructions round the call of `scx_blend::blend_with`. For solidcore, do the same round the call
in `pin_run`, through the recorder (`record --all fillets`).

| Case (call 3) | solidcore | scx | Ratio |
|---|---|---|---|
| `18823-chain-and-wall-window-s1p65-top5p1-d0p4-bands-apart` | 1.070G | 5.032G | 4.70 |
| `18823-chain-and-wall-window-s1p65-top5p15-d0p4-bands-apart` | 1.053G | 5.037G | 4.78 |
| `18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart` | 1.076G | 4.803G | 4.46 |
| `18823-chain-and-wall-window-s1p75-top5p05-d0p4-bands-apart` | 1.065G | 5.036G | 4.73 |
| `18823-chain-and-wall-window-s1p75-top5p15-d0p376-bands-apart` | 1.048G | 4.406G | 4.20 |
| `18823-chain-and-wall-window-s1p75-top5p2-d0p3557-bands-apart` | 1.081G | 4.674G | 4.32 |
| `18823-chain-and-wall-window-s1p8-top5-d0p4-bands-apart` | 1.061G | 5.038G | 4.75 |
| `18823-chain-and-wall-window-s1p85-top4p95-d0p4-bands-apart` | 1.052G | 5.040G | 4.79 |
| `18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart` | 1.042G | 4.722G | 4.53 |
| `18823-chain-and-wall-window-s1p9-top4p95-d0p4-bands-apart` | 1.024G | 5.044G | 4.93 |

On main these ten were refused, at 0.074G.

Since PF830 (2026-12-04) the edges are built in any order. Walked from the groove's end the chain
was refused, at 0.043G a call; it now builds at 4.225G, as the other walk does (4.224G), with one
more trace of the chain the other way before the trim. Measured on `s1p65-top5p1-d0p4`, the operation
alone, five calls on one body.

`18823-chamfer-slot-wall-edge-running-on-into-a-round` takes the same path and **was already over
the limit on main**: 4.573G against solidcore's 0.554G, 8.3 times. It is now 4.194G, 7.6 times. It
is listed here because it is slow for the same reasons, not because it slowed down.

**When it runs.** Only after the ordinary blend has refused with `RollWhy::NotLine`, for one convex chain
that runs off a face every one of its links borders. Other blends do not pay for it. The work is capped:
16 rounds of refinement, 1200 stations, 9 readings an interval (and 16 more about the largest), and the
call's shared `Budget`. The ratio to solidcore has no cap of its own, and a case that ends in a refusal
can cost as much as one that builds.

**Where the time goes**, in millions of instructions, on `s1p65-top5p1-d0p4` (5031):

| Stage | Instructions | Share |
|---|---|---|
| the Boolean that takes the solid under the sheet off the body | 2213 | 44% |
| the sheet: 14 lofts (179), its sections (314), the distances from it (785), the closer readings (114) | 1393 | 28% |
| the room check of the result | 526 | 10% |
| the chain's trace past its face | 478 | 10% |
| the cut of the loft by its end planes | 162 | 3% |
| the other chain's chamfer | 149 | 3% |
| the first sections, and the early check | 33 | 1% |

Of the trace past the face, 382 is one link (edge 29, on the cylinder and the wall), which takes 102
certified spans. Its neighbours take 10 and 12. The cause is not known.

**Tried, and why it did not work:**
- Splitting the body by the sheet alone in place of the Boolean, after solidcore's trim. A single
  ruled sheet does not divide these bodies: at the chain's inner end the corner is concave and
  material goes on behind it, so the piece taken off needs an end face where the body has none.
  The split refused all ten (`DoesNotDivide`), and the refusal alone cost 1.64 to 1.87G. About half
  of that was the crossings; nearly all the rest was the volume signs that order nested shells.
- Two things that did help and are in: sections that are only read against are solved without their
  proof, and each distance starts from the last one's foot.

**Ideas left.** None has been tried. The figures are the most each could save, from the table above, and
are estimates:
- Find why the one link takes 102 spans: about 0.33G, if it cost what its neighbours do (40 to 50M).
- Skip the room check for pairs the Boolean has already met completely: under 0.5G. It has to be shown
  that the Boolean covers such a pair, and the sheet against itself stays checked.
- Open the solid under the sheet to its chord wall and end caps, and split the body by that in place of
  the Boolean. Its cost is not known; the sheet alone, which refuses, cost 1.64 to 1.87G against the
  Boolean's 2.2G.

The first two leave the ten at about 4x. Reaching 1.5x needs the Boolean and the sheet replaced by
something much cheaper, as in solidcore, which trims at the creases without a Boolean.

**Follow-up:** PF851, for the ten rows and the slot.

### The first read of two blend bodies (PF729, 2026-12-03)

Reading a record proves each certified span of a blend face's net again. Instructions of the read, best
of three, against solidcore 08ddd4cd09's first read of the same body:

| Body | Ratio | Note |
|---|---|---|
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 7.7 | 26.1G; 35.6G before PF729 |
| `1207-fillet-bar-top-edge-after-boss-arc-round#3` | 1.9 | writing plus reading is no dearer than before PF729 |

Over the 29 bodies where solidcore has a surface to prove, the first reads together cost 0.32 times
its own. Solidcore also remembers its proofs within a session, so its repeat reads cost 2M to 42M;
scx proves them again each time. How to measure again is in research 88, "PF729 as built".

**Where the time goes.** In proving the spans. It has not been split by stage.

**Ideas left** (estimates, not measured): remember a proof by the record's bytes; the cheaper enclosure
planned as PF755 step 2.

**Follow-up:** PF890.

### The meshes of seven blend bodies (PF725 part 2, PF728 step B, 2026-12-03)

The meshes of fourteen blend bodies cost 5.8 to 1,134 times solidcore's. Seven are now within 1.5
times. These seven are not. One mesh at a chord of 0.005 of the box diagonal, instructions in user
code, best of 3, one thread, branch `pf728b` (main 365ed9321 merged) against solidcore 08ddd4cd09 at
the same chord. "Before" is main 7456151aa.

| Body | solidcore | Before | Now | Over solidcore, before / now | Triangles, before / now / solidcore |
|---|---|---|---|---|---|
| `cov-fillet-g2-oblique-three-edge-corner#3` | 62.5M | 3,042M | 255.2M | 48.7 / 4.1 | 10,734 / 3,194 / 370 |
| `14755-round-between-cone-and-plane-chamfers#0` | 12.9M | 14,743M | 41.5M | 1,134 / 3.2 | 6,182 / 326 / 162 |
| `3779-fillet-all-spline-spans#3` | 53.0M | 6,822M | 150.7M | 128.6 / 2.8 | 37,506 / 2,628 / 518 |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 18.6M | 15,538M | 43.0M | 842 / 2.3 | 28,250 / 462 / 266 |
| `every-fillet-after-fillet-front-r3-then-vertical-r2#3` | 12.0M | 10,169M | 22.7M | 846 / 1.9 | 35,518 / 166 / 150 |
| `3779-chamfer-all-spline-spans#3` | 31.1M | 1,001M | 58.5M | 32.2 / 1.9 | 10,868 / 876 / 240 |
| `report-drafted-peg-front-round-r2#3` | 13.5M | 635M | 25.4M | 47 / 1.9 | 3,452 / 572 / 210 |

**Where the time goes.** On the long thin strips (`cov-fillet`, both `3779`, the peg), in triangles:
the lattice has one side length in both directions, set by the worse one. On the other three,
merging the spans (the search and the proof together) is 43% of `14755-...#0` and 54% each of
`every-fillet-after-...` and `...-top-edge-after-arc-round-r1` (about 110 to 210 samples each).

**Ideas left** (estimates, not measured): a lattice with a side for each direction (PF728 step C, on
hold); meshing only the triangles round a fold again (PF852), which would help mostly `14755-...#0` and
the peg.

**Follow-up:** PF728 step C, PF852. The measurements are in research 88, "PF728 as built, step B".

### A chamfer on a hole through a pin (PF791, 2026-12-04)

Instructions of the operation alone, main 6c01f1025 against branch `pf791`. No corpus row; the body is that of
`scx-blend` `tests/seam_band.rs`, a hole of radius 1 drilled 1 off the axis of a pin of radius 3, its opening
chamfered 0.3.

| Case | solidcore | Before | Now | Over solidcore, before / now |
|---|---|---|---|---|
| `chamfer_beside_the_seam_equals_twin` | 6.45G | 82.1G | 117.3G | 12.7 / 18.2 |

The two rounds in that file cost 1.44 times solidcore's, where they cost 1.01 and 0.88.

**Where the time goes.** The edge is a fitted intersection curve with thousands of knots. A rail span used to
step over about ten of them, with a bound that was not proved there. It now ends at each: 9795 steps where there
were 662. The rest is the surface's certificate, span by span, which was already so on main.

**Ideas left.** Prove one rail span across several knots of a spine that is smooth enough there. A cheaper
certificate for the surface (PF755 step 2).

**Follow-up:** PF792, PF755. The measurements are in research 88, "PF791 as built".

### A round whose net is run on past both ends (PF891, 2026-12-04)

Instructions of the operation alone, branch `pf892`. Before, scx refused the case.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `4143-fillet-notch-rim-on-bspline-ramp#3` | 14.3G | 27.2G, refused | 142.5G, built | 10.0 |

**Where the time goes.** Three nets are certified in turn: over the rails, with the trace run on past one end, and
with it run on past both. The first two are refused when an end face's cut does not fit, and the next starts
from nothing. In a profile of the case, taken when the third net was longer than it is now, 46% is the series
arithmetic of the nets' certificates (`scx_surface::blend::net::ser`) alone. How the rest divides was not measured.

**Ideas left.** Keep the spans proved for one net in the next, which is the same net and more. Run on past both ends
at once, as solidcore does, which saves the second net. Find that the cut does not fit before the net is
certified. None has been tried.

**Follow-up:** PF755 for a cheaper certificate. The measurements are in research 88, "PF892 as built".

**PF1008 (2026-12-04).** One net now, run on past both ends before it is built, as solidcore does: 100.7G against main's 157.5G and solidcore's 17.6G (5.7 times; `pin-cost.sh` on the pin 08ddd4cd09). The ideas below for the second net are spent; the certificate's cost remains.

### A round on the larger end of a circle loft (PF717, 2026-12-04)

Instructions of the operation alone, user mode, release, one pinned core, main 365ed9321 against branch `pf717`.
solidcore is 08ddd4cd09. To measure again: the fillets difftest (`t_fillets::fillets_corpus_progress`) with
`SCX_FILLETS_ONLY=15858`, counting round the call of `scx_blend::blend_with`; for solidcore, the same round the
call in the recorder's `pin_run` (`record --all fillets`).

| Case | solidcore | Before | Now | Over solidcore, before / now |
|---|---|---|---|---|
| `15858-round-circle-loft-larger-end-rim#3` | 659M | 980M | 997M | 1.49 / 1.51 |

It was just under the limit, and is now just over it.

**Where the time goes.** The rim laps the cut of the loft's closed net, so the round is solidcore's sampled trace
(`Owed::TraceAtSeam`). The time was not split by stage. The change is that the net now has its period, and the
round runs on the net itself, where it ran on an unrolled copy.

**What was tried.** The certified trace and net, which the period makes possible. They hold, but cost 41.2G, 63
times solidcore.

**Ideas left.** None for the sampled trace: a profile of it comes first.

**Follow-up:** PF813, the certified trace there once the net's fit is cheap. The measurements are in research 88,
"PF717 as built".

### The cusp Roll-over on a cone (PF901 group 8, 2026-12-04)

scx `pf901g8` (main 9ebfdcf32 merged). Solidcore's figure is "PF22 as built"'s in research 88. Instructions of
the one blend call, user mode, one thread: the fillets difftest (`t_fillets::fillets_corpus_progress`) with
`SCX_FILLETS_ONLY=22151`, less the same run without the call.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| `22151-fillet-wing-cusps-tangent-chain-r2#5` | 10.106G | 21.168G | 2.09 |

On main it was refused, at 1.733G.

**Where the time goes.** Not split by stage. In a profile of the whole test run on the case, the largest single
item (about a quarter of the samples) is the series arithmetic that certifies a span of the round
(`scx-surface/src/blend/net/ser.rs`), and most of the rest is interval products. The body has two second-pass
chains, one at each cusp, and each is marched along the first pass's round and a cone toward a tangent end,
where the certified steps shorten.

**Ideas left** (estimates, not tried). Fewer spans near the tangent end: the closing piece is tried each time
the distance halves (research 88, "PF22-e as built"). Cheaper series for a cylinder and a cone, whose offsets
are closed forms.

**Follow-up:** none filed; the speed work comes after parity.

### A round down the end of a smaller round (PF840, 2026-12-04)

Instructions of the operation alone, user mode, release, one pinned core, main 145098129 against branch `pf840`.
solidcore is 08ddd4cd09. The case was refused before. Measured as in the entry above, with
`SCX_FILLETS_ONLY=report-peg-front-round-r1-5-then-concave-round-r3`.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `report-peg-front-round-r1-5-then-concave-round-r3#3` | 7.107G | refused | 13.778G | 1.94 |

The same shape with both rounds at r 2 is at 1.14 times solidcore.

**Where the time goes.** 95% is the march of the round's rails, and 91% the certificate of each span at a knot
(`knot_at_once`), in a profile taken before the saving below.

**What was tried.** Each link was traced twice, once for the first plan and once for the plan across seams. The
second now keeps every run that starts where it did. That took 2.9G off.

**Ideas left.** None tried on the march itself. Fewer spans for the same proven bound come first.

**Follow-up:** PF840d, post-parity. The measurements are in research 88, "PF840 as built".

### The concave round first, then the front (PF840b, 2026-12-04)

The op alone (recorder and difftest runs, one pinned core, instructions:u), main b35134fef against branch `pf840b`, solidcore 08ddd4cd09. Both cases were refused before, at 0.17G and 0.16G.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `report-peg-concave-round-then-front-round-r2#3` | 2.510G | refused | 34.532G | 13.8 |
| `report-peg-concave-round-r3-then-front-round-r1-5#3` | 4.272G | refused | 28.588G | 6.7 |

**Where the time goes.** A profile of the r 2 case puts about 60% in the blend net's series arithmetic under the certified rail march (`Tracer::march`, `knot_at_once`, `rail_span`, the station system's `system_series`), as in PF840 above, and about 10% in the volume (`scx_mass`), which the method counts with the op. The net's own fit is the pin's sampled one here (`Owed::VanishingNet`), so the certified net no longer costs anything.

**What was tried.** Nothing on the march: the same idea as PF840d (fewer spans for the same proven bound) applies.

**Follow-up:** PF840d, post-parity. The measurements are in research 88, "PF840b as built".

### The mass properties of threads, coils and lofts (PF765, 2026-12-04)

Instructions of the volume and area calls alone on one body, solidcore 08ddd4cd09 against scx 86c40c9af (the same
`scx-mass` as main since PF765). Each figure is the case's run with the calls less its run without them, in user
instructions, one process on one core. 535 corpus cases have more than 2M of it; 96 are over 1.5 times solidcore's.
Five of those have a solidcore figure near zero, so the difference did not measure it:
`5323-sweep-circle-along-polyline-turning-in-two-planes`, `5324-sweep-square-round-closed-path-from-mid-edge`,
`96-sweep-rectangle-round-a-mitred-corner` and the two `17422-tab-slot-laser` cases, 4M to 124M in scx. The other
91 are:

| Cases | Number | solidcore | scx | Over solidcore |
|---|---|---|---|---|
| threads and coils | 40 | 347G | 2168G | 6.2 |
| `2992-join-disk-and-36-twisted-loft-blades` | 1 | 24.9G | 2358G (about 262G after PF958) | 95 (about 10.5) |
| other booleans: lofts, spline revolves, tangent cuts | 17 | 29.5G | 170G | 5.8 |
| fillets | 33 | 8.3G | 95G | 11 |

The largest, and the highest ratios:

| Case | solidcore | scx | Over solidcore |
|---|---|---|---|
| `4726-fine-pitch-m48x0.75-thread-25-mm` | 30.1G | 254G | 8.4 |
| `4505-join-coil-through-cylinder-wall` | 5.4G | 216G | 40 |
| `016-external-m10-left-hand` | 22.8G | 148G | 6.5 |
| `001-external-m10-full` | 15.3G | 73.4G | 4.8 |
| `4879-cut-through-thickened-spline-revolve` | 1.27G | 34.0G | 27 |
| `4683-cut-mirrored-loft-with-tilted-last-section` | 0.45G | 13.4G | 30 |
| the eleven `18823` chamfers (each) | 0.24G | 6.6G to 7.3G | 27 to 31 |

All of them were slower before PF765 too, which took 17% off the booleans' total. The median of the 535 is
0.09 times solidcore's.

**Where the time goes.** From a profile of four whole runs. In the two threads and the blades nearly all of it is
the surface integral: the inner integral's samples (`Inner::at`, the Kronrod rule and the rounding terms) and, under
it, the net's value and first derivatives at each sample, one point at a time. The blades' nets spend about 45% in
the derivatives and 28% in the samples' own sums. In the `18823` chamfer about a third is the volume's enclosure
(`patch`, `tseries`, interval products) and the rest the same integral.

**What was tried.** PF765: one base line for each face and a short rule for the spans a few ulps wide. Building
`scx-mass` as one codegen unit took 1% to 6% off nine cases and was not adopted.

**Ideas left** (estimates, none measured). Evaluate a row of samples of one net together, since a row shares its
knot span and one parameter's basis. Stop the blades' nets being cut at every knot line where they are smooth enough for a longer span.

**PF958 (2026-12-04).** A face long in `v` is now taken in bands between its `v` breaks, as the pin does, and short
trim spans and ruled faces try a 5-point rule first. The volume and area calls of 2992 went from about 2,330G to
about 262G, both less the 69G of reading the case. That is still about 10.5 times solidcore's 24.9G, because the
blades' section edges carry 626,786 spans, so a blade face has about 16,600 trim pieces against about 190 in
solidcore. Each piece meets the accuracy at its first try, so the cost is the number of pieces. PF968 is about why the
sections are written with so many spans. The others in the table, the same calls: `4726` 279G to 200G, `4505` 271G
to 196G, `016` 157G to 112G, `001` 78.8G to 56.4G, `4879` 34.5G to 5.85G and `4683` 14.5G to 10.3G. These figures
include reading the case, so they are not comparable with the table's.

**Follow-up:** PF795, which is the enclosure's cells on blend nets whose `u` range passes a break line by a few
ulps. It covers part of the fillets here. PF930 covers the integral on threads, coils and lofts. The
measurements are in research 88, "PF765 as built".

### A chamfer round an arc hardly wider than its ball (PF901 group 11, 2026-12-04)

User instructions of the whole run of the case without its volume and area calls, one process on one core, branch
`pf901g11` (554560f02) against main 29c74e6cc. The figures include reading the case and the contract's check.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `chamfer-slot-back-wall-across-a-rounded-groove-0-4` | 1.126G | 0.067G, refused | 21.05G, built | 18.7 |

Its sister `...-0-2-fits`, which traces on its edges, is 2.763G against 1.133G (2.4 times), the same as before.

**Where the time goes.** The net on the tight arc has 1843 spans; the other two links have 3 and 34. In a profile
about 27% is the contract's orientation test (`scx_check::outward`), 25% the net's certified fit and 21% the march's
stations and spans. Nothing stands out apart from the number of spans.

**Ideas left** (none tried). The exact rational surface solidcore writes for a round between a plane and a cylinder,
which has no net to fit. Fewer spans where the centre's ellipse turns sharply.

**Follow-up:** PF929, the exact rational surface (after parity). The measurements are in research 88, "PF901 group 11
as built".

### A round whose ball touches beyond a narrow arc (PF900, 2026-12-04)

User instructions of the one call, without reading the case and the checks after it, on branch `pf900`. Solidcore
builds the call; scx refused it before.

| Call | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `round-slot-back-wall-across-a-rounded-groove-r0-9#25` | 1.835G | 0.001G, refused | 7.31G, built | 4.0 |

It is the slot and the path of the chamfer above, and the same ideas apply.

**Follow-up:** PF929, as above. The measurements are in research 88, "PF900 as built".

### A chamfer on a hole's rim that runs over a rounded edge (PF770, 2026-12-04)

A block with a rounded edge, a hole from above, and the hole's rim chamfered where it runs over the round
(solidcore's #24797). The hole stands 40 or 45 from the side. Instructions of the one blend call, user mode, one
core. To measure again: `a_holes_rim_40_from_a_rounded_edges_side_is_chamfered` and its neighbour for 45, in
`scx-offset`'s tests (`--ignored`), less the same test without the chamfer.

| Case | solidcore | scx | Ratio | Before |
|---|---|---|---|---|
| the hole 40 from the side | 8.18G | 318.1G | 38.9 | the same on main |
| the hole 45 from the side | 6.64G | 218.1G | 32.8 | refused (`Trace Folds`) |

**Where the time goes.** Measured with the hole at 45 only (3,073 samples of the test with their call stacks), as
parts of the blend call:

| Stage | Share |
|---|---|
| the two rails' pcurves on their cylinders, proved to lie on the rails (`geom::within`, `fitted_pcurve_gap`) | 50% |
| the net, built | 12% |
| the net's certificate | 11% |
| the march | 22% |
| the rest | 5% |

Each rail is proved once, against 5e-6. The test's full check then proves the same gaps again, which the table
leaves out.

**Ideas left.** On a NURBS support the proof bounds a fit's gap in closed form first (`compose`). On a cylinder it
goes straight to the search over interval jets. A closed form there, for a cubic pcurve on a cylinder, cone or
sphere, would close on the fit's own error as it does on a net (an estimate: not tried). PF755 is a cheaper
certificate for the net, which is a ninth of the call here.

**Follow-up:** PF927 for the pcurves' proof. The measurements are in research 88, "PF770 as built".

### Hollow elbows lofted through five and ten sections (PF524, 2026-12-04)

Instructions of the operation alone, user mode, one pinned core. solidcore is 08ddd4cd09. "Before" is the
figure of research 88, "N1e as built", against solidcore's 1.621G and 1.970G there; "now" is branch `pf524` at
9eb661127, against the figures in the table. To measure again: the booleans difftest
(`t_booleans::booleans_corpus_progress`) with `SCX_BOOLEANS_ONLY` set to the case, less a run that matches no case;
for solidcore, the recorder with and without the row.

| Case | solidcore | Before | Now | Over solidcore, before / now |
|---|---|---|---|---|
| `968-loft-hollow-elbow-60deg-5sections#6` | 1.584G | 24.45G | 11.46G | 15.1 / 7.2 |
| `968-loft-hollow-elbow-90deg-10sections#6` | 1.928G | 23.47G | 11.62G | 11.9 / 6.03 |

**Where the time goes.** At 60 degrees, by self time at an earlier tip of the branch: interval arithmetic 26%,
evaluating and enclosing NURBS surfaces about 28%, `scx-mass` about 16%.

**What was tried.** The bound of a pcurve is now composed once per piece instead of searched for, which is what
halved these.

**Ideas left.** None has been tried: they start from a new profile.

**Follow-up:** PF700. The measurements are in research 88, "PF524 as built".

**Then (PF700, 2026-12-06).** Measured again at main fed03b568 the same way, the cases were 15.94G and 20.61G
(10.1 and 10.7 times solidcore). Every critical trial of the loft against its bore ran out of its 256 boxes before
halving proved the pair apart; halving now runs first. After: 9.25G and 12.35G, 5.84 and 6.41 times solidcore.
Left: the Full check's own intersections, `Draft::fitted_loops_near`, imprint. The measurements are in research 88,
"ledger-ssi-27 port slice 1 as built".

### A round on a tube joint with its cylinders' own splits (PF898, 2026-12-04)

User instructions of one blend, one thread, release, as the difference of 21 blends and 1 in one process.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `16654-fillet-tube-joint-through-its-cylinders-own-splits-r4#20` | 0.64G | 1.43G, refused | 12.40G, built | 19.3 |

**Where the time goes.** A profile of the whole call, with its checks and volume, is mostly interval arithmetic and the
series of the round's net (`scx_surface::blend::net`): the net's interval proof is the cause.
Taking the splits out is not seen in the profile. It has not been split by stage.

**Ideas left:** none tried.

**Follow-up:** PF955. The measurements are in research 88, "PF898 step 1 as built".

### A bar's rim chamfered alone, out at its round end (PF936, 2026-12-04)

Instructions of the operation alone, main 77e55c3ac against branch `pf936` merged with it. scx refused both before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| chamfer of 1 on a rim 50 long | 34.8M | 48.3M, refused | 98.7M, built | 2.8 |
| the same, 4.5 long | 36.9M | 47.0M, refused | 96.1M, built | 2.6 |

The rounds of the same rims cost 0.16 and 0.17 of solidcore.

**Where the time goes.** By samples of the 50 long chamfer, 38% is the search for where a rail leaves its face
(`Tracer::first_exit`) and 25% the reading of the leaves at the ends (`leaves_in`), both mostly interval arithmetic.
Finishing the body is under 2%. About half of the cost was already spent on the refusal.

**Ideas left.** None has been tried. The rail of a chamfer between a plane and a plane or cylinder has a closed
form, which would need no search (an estimate, not measured).

**Follow-up:** PF755, a cheaper certificate for the rails. The measurements are in research 88, "PF936 as built".

### A blend capped at a smooth vertex (PF939, 2026-12-04)

Instructions of the operation alone, main 4828884d6 against branch `pf939`. scx refused these before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| a bar's arc rim alone, chamfer of 1 | 199.5M | 742.5M, refused | 746.1M, built | 3.7 |
| the same, round of 1 | 232.6M | 741.2M, refused | 745.1M, built | 3.2 |
| a 10-cube edge's split part, chamfer of 1 | 27.1M | 57.5M, refused | 58.5M, built | 2.2 |
| a line rim widening past the vertex, chamfer of 1 | 28.9M | 47.0M, refused | 48.6M, built | 1.7 |

**Where the time goes.** The cap adds under 2%. The rest was spent before the refusal: a chamfer of a whole cube
edge, with no cap, costs 41.9M and its round 1.5M. The chamfer's rail certificate is the cost, as in PF936. No
profile was taken of the arc rim.

**Ideas left:** as PF936's.

**Follow-up:** PF755. The measurements are in research 88, "PF939 as built".

### A root round ending flush with an overhanging cap (PF897, 2026-12-04)

scx `pf897` (53c4286f0) against solidcore 08ddd4cd09: fillets `cov-junction-boss-tilt-40-root-round#3`, a tilted boss's
root rounded 1.5. User-mode instructions of the one blend call, on one core of one machine, best of 3: on both sides,
eleven calls less one, less eleven loads less one, over ten (the difftest's and the recorder's `OPS` hooks, research
88 "PF897 as built").

| Call | solidcore | scx | Ratio |
|---|---|---|---|
| round 1.5 | 2.903e9 | 8.283e9 | 2.85 |

- Main refused this call (`PastFace`) after 7.154e9, already 2.5 times solidcore's whole call. The seam turn PF897
  added is a small part of the rest.
- Where the time goes, from a profile of the call: about 70% in the round's net, enclosing its spans
  (`scx_surface::blend::net::ser` products 23%, `scx_num::interval` products and `point_times` 24%, `patch::Jet2` 13%,
  `scx_curve::hull::blossoms` 10%). The round between a tilted cylinder and a plane is a net, not an exact torus.
- Tried: nothing.
- Ideas left (estimates): a cheaper enclosure of the net's series. The same hot spots lead the pocket rounds'
  profile in research 88 (PF511's measurement), so it would serve both.
- Follow-up: none yet.

### A cap at a slant and a join past a smooth crossing (PF973, 2026-12-04)

Instructions of the operation alone, main c870b6d1f against branch `pf973`, on the leaning block (chamfer 1). scx refused these before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| lean 4, the round's edge and the wall's | 330.0M | 444.3M, refused | 1388.5M, built | 4.2 |
| lean 0.1, the same | 308.6M | 544.0M, refused | 2189.2M, built | 7.1 |
| lean −4, the top's edge and the round's | 386.5M | 655.9M, refused | 2005.1M, built | 5.2 |
| lean −0.1, the same | 370.8M | 583.9M, refused | 2211.0M, built | 6.0 |

**Where the time goes.** A flat profile of lean 0.1 puts about 60% in interval series products (`blend::net::ser`
and `patch::Jet2` multiplication, `interval::point_times`), the blend net's certificate, as in PF936 and PF939. No call
graph was taken, so the split between the cap's cut and the rails is not known.

**Ideas left:** as PF936's.

**Follow-up:** PF755. The measurements are in research 88, "PF973 as built".

### A chamfer rolled on over the top to the End's plane (PF1002, 2026-12-04)

Instructions of the operation alone, main 8daa684aa against branch `pf1002`, on the leaning block (chamfer 1, the
top's edge and the round's). scx refused these before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| lean −4 | 2050.8M | 900.0M, refused | 3291.9M, built | 1.61 |
| lean −0.1 | 2166.9M | 554.7M, refused | 2176.2M, built | 1.00 |

**Where the time goes.** The run is traced as before, then the piece past the crossing is marched on the top, and
the End's cap cuts both. No profile was taken; the blend net's certificate leads PF973's cases on the same block.

**Ideas left:** as PF936's.

**Follow-up:** PF755. The measurements are in research 88, "PF1002 as built".

### A NURBS side lying in a plane (PF907 group 2, 2026-12-04)

Instructions of the operation alone (`coord/pin-cost.sh booleans <case>`), branch `pf907g2` ff86ce5cb. scx refused it before.

| Case | solidcore | Before | Now | Over solidcore |
|---|---|---|---|---|
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback#6` | 3.814G | 11.88G (whole case), refused | 17.394G, built | 4.56 |

**Where the time goes.** Most of the cost comes before this row's step: main already spends 11.88G on the whole case to
refuse it (3.33 times the pin, in the PF800 table below). The rim step on the plane's image adds about 5.6G. A flat profile
puts most of it in interval enclosures of the rational 3 x 7 patch (`Ivl` products, `piece_in`, `ders_basis`). No call graph
was taken, so the split between the survey that refuses first, the stretches' `pcurve_edge_gap` and the search of the rest
is not known.

**Ideas left (estimates):** skip the survey of a pair whose NURBS side the rim step takes whole; a cheaper enclosure of
high-degree rational pieces (shared with PF755).

**Follow-up:** none yet. The measurements are in research 88, "PF907 group 2 as built".

### Nets run on past every cut end (PF1008, 2026-12-04)

scx `pf1008` against solidcore 08ddd4cd09 and main 9f0b69e2, user-mode instructions on one core: solidcore's op with `coord/pin-cost.sh fillets <case>`, main and scx with `coord/case-cost.sh`.

| Case | solidcore | main | scx | Ratio |
|---|---|---|---|---|
| `1207-fillet-bar-top-edge-after-boss-arc-round#3` | 7.82G | 20.97G | 131.2G | 16.8 |
| `1207-fillet-bar-top-edge-after-boss-arc-round-r0-5#3` | 5.98G | 7.27G | 29.35G | 4.9 |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 7.35G | 62.31G | 185.8G | 25.3 |

**Why.** As solidcore does, the trace is run on past every end cut by one end face before the net is built, by half the trace's span, so that the end face's cut can run past where the rails leave (research 88 "PF1008 as built"). On these three the cut lies within the rails' span, so main's narrower net held it, and the net over the run-on part is built and certified for nothing. On the 1207 bar the run-on is 426 march spans and about 1600 more net spans than main's 2137; on the crease block, 1886 of its 5673 net spans stop at the bisection floor, all in the run-on part.

**Where the time goes.** In a profile of the 1207 r0-5 case, the net certificates' series arithmetic (`scx_surface::blend::net::ser` mul, add, sub) takes about 45%, the patch enclosures (`scx_nurbs_surface::enclose`) about 10%, as in PF891's entry.

**Tried.** Bounding the net only over the spans the face keeps (built: it keeps the crease block building) leaves the cost, since every span is still certified when the net is made. Nothing else was tried in the time.

**Ideas left** (estimates). Run on only as far as the end face's cut can reach: a span past the end whose sections all lie clear of the end face (for a plane, every section's hull on the far side) ends the run-on, since the cut is one curve from rail to rail and cannot pass it; on square ends that is one or two spans, and these three would cost about main's. Or certify the run-on spans only where a cut lies on them. A cheaper certificate (PF755) helps both.

**Follow-up:** PF1026.

### Shells across a smooth pole (PF1116, 2026-12-05)

scx `area-offset-gaps-6` against solidcore 08ddd4cd09, user-mode instructions on one pinned core, the whole test on each side (both parts built, four shells, their checks): solidcore's `tight_corner_filleted_parts_shell_in_both_directions` (release), scx's `tight_corner_parts_shell_in_both_directions` (test profile, opt 2). These shells were refused (`NoNormal`) before, so main has no figure.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| tight-corner box and #17346 pocket, shelled 1 in and 1 out | 310.6G | 1061.5G | 3.4 |

scx's shells alone: concave in 167.9G, out 181.3G; convex in 361.5G, out 336.0G.

**Where the time goes.** About 48% is the certified fit of the corner patches' offsets (`scx_surface::approximate::decide` over `procedural::offset::Source`); the pole factor's `m~` in box jets is about 10% of the whole. About 20% is reading the rounds (`scx_surface::gap::seam_angle`'s cones, offset-gaps slice 5), and `Offset::new` about 9%.

**Tried.** Nothing beyond the measurement (research 88, "offset-gaps port slice 6 as built").

**Ideas left** (estimates). A coarser first grid for the fit on the pole's band, where the factored surface is smooth; the seam cones' proof once per edge rather than once per reading.

**Follow-up:** PF1116, deferred until after parity.

### Sheets offset across a smooth pole (PF1107, 2026-12-05)

scx `area-offset-gaps-8` against solidcore 08ddd4cd09, user-mode instructions on one pinned core: solidcore's `tight_corner_face_offsets_in_both_directions` (release), scx's test of the same name (test profile, opt 2). Main refused these offsets (`NeedsEdgeCurves`), so it has no figure for the built case; it paid the offset's net (`offset_surfaces`) before refusing.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| tight-corner patch copied at 0 and offset by -0.5 and 0.5, on both parts, checked and measured | 49.9G | 634.0G | 12.7 |

scx's `offset_sheets` alone, each of the four offsets: 52.5G, of which the offset's certified net 29.4 to 30.2G (as main) and the three edge fits, the written loops and the stitch about 22.5G. The four together are 210G; the remaining 424G is the test reading the sheets back (check and area on the procedural offsets; the profile's top is the offset's series evaluation, `Ser<f64, 7>`, and memory moves, not attributed further).

**Where the time goes.** Each edge fit is 16 spans and about 19.2k certified evaluations of the offset in box jets; the net is PF1116's.

**Tried.** Nothing beyond the measurement (research 88, "offset-gaps port slice 8 as built").

**Ideas left** (estimates). The fit's first grid from the source edge's own knots and the offset's net spans rather than halving from one span; reading the sheets back from the fitted net with its bound instead of the definition.

**Follow-up:** PF1116 (the same surfaces), deferred until after parity.

### The revolved spline vase shelled inward (PF1469, rig 4567 #3, 2026-12-06)

scx `area-swap-misc12-1` against solidcore 303f928276, user-mode instructions on one pinned core, release, best of 3. solidcore: a probe calling `solidcore_ops::offset::shell` on the case's input record (open face 6, -2), minus the same run loading only. scx: the rig run of the case (`SCX_RIG_ONLY`) minus a run matching nothing, which also holds the contract check, the two saves and the truth volume: an upper bound on the op.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| shell/4567-shell-spline-revolved-vase#3 | 18.08G | 171.44G (upper bound) | 9.48 |

**Where the time goes.** Not split by stage. A flat profile has about 80% in interval arithmetic: `scx_nurbs_surface::enclose` (homogeneous and Taylor forms) from scx-ssi and scx-surface, which are the certified net fits and fold checks of the six offset faces and the sections of their nets. On main the case was refused.

**Tried.** Nothing beyond the measurement (research 88, "swap-misc12 slice 1 as built").

**Ideas left** (estimates). Split the cost by stage (fits, fold checks, sections, the rig's check) before any change; the faces whose edges all move alike might take the offset's revolution route (`Route::Revolved`) where it applies, without a fit.

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### The peg's concave round, then its front edge run up the round's end (SD140, scx-blend rails_cross, 2026-12-06)

scx `area-blend-pf7-2` (PF1800 merged in) against solidcore 303f928276: user-mode instructions on one pinned core, best of 3, the op alone (both rounds less the first round alone, same calls on both sides; the pin through the fork's `fork_9bebf34_tangent_end_cases` helpers).

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| concave r2, then front r2 | 1.864G | 3.021G | 1.62 |
| concave r3, then front r1.5 | 3.618G | 16.884G | 4.67 |

**Where the time goes** (wall-time split of the op by side-channel timers, noisy machine, shares only):
- **The long link is traced twice.** `trace_links` traces each link (`started`), then the `again` pass (rows PF896, PF1006, PF1017: a smooth joint whose rail crosses onto the other link's face moves the link's `to` at that joint) re-runs the whole link with `ask.run` though only its joint end moved. On both cases the front round's link up the concave round's end (edge 21) is marched in full twice: its leg toward the vanishing end is the same both times (r3/r1.5: 358 rail knots each time, of 924 in the op; r2/r2: 15 of 57), closing piece and `closing_on_faces` included; only the leg at the joint changes (back end 0.3685 -> 0.302 at r3/r1.5). About half of the trace, which is about 90% of the r2/r2 op and about 55% of the r3/r1.5 op. The pin traces the chain once.
- **The certified net** (r3/r1.5 only; r2/r2's net is the pin's sampled fit, `TraceContraction`): `closing_net` -> `to_nurbs_across` certifies the net up to the closing piece, where the supports turn tangent and the series widen (`net::decide`, `ser` arithmetic): about 20-30% of the op. The pin fits a sampled net there.
- **The march toward the vanishing end** steps at about 1.4% of what is left to the end (span bounds widen as the supports turn tangent), so the r3/r1.5 leg takes 358 knots (r2/r2: 15).
- **The room check** (`room::room`, `scx_check::faces_cross_pairs`): about 5% (r2/r2) and 8-10% (r3/r1.5); the pin has no such check.

**Ideas left** (estimates): (1) re-run only the leg whose end the `again` pass moves, keeping the other leg (its closing piece included): about half the trace, which would bring r2/r2 to about the pin's cost and r3/r1.5 to about 3.5x; (2) the certified net near a vanishing end is proof cost the pin does not pay (tier L, with the other net certification rows).

**Follow-up:** a post-parity speed row for (1), to be filed by the coordinator.

### SD194: #19680 run-on hole through an extruded spline's seam (PF1861, 12-06)

The w = 0 run-on hole (`seam_strip_19680`), refused before PF1861, now builds at 2.63x the pin's
op (instructions:u, op alone, best of 3): scx 5,137M against the pin's 1,955M. The field trace
splits toward the rim span along the seam (`zeros::Cell::rim_settles`). The same part's w = 1e-5
hole, whose route PF1861 does not change, is already 2.36x the pin (10,099M against 4,277M), so
most of the cost is in the near-seam boolean, not the split.

**Ideas left:** profile w = 1e-5 and w = 0 together, since they share the cost.

## Refused cases that cost more than before

scx refuses these before and after the change named, and the refusal now takes longer. They are here
whatever their ratio to solidcore, because a refusal should not get dearer. Each change was accepted for
what it corrects elsewhere.

### Marched ribs whose pcurves follow them (PF841, 2026-12-04)

Instructions of the whole case, main 365ed9321 against branch `pf841` (fb5e323a7).

| Case | Before | Now | Change |
|---|---|---|---|
| `round_runs_out_past_its_side_edge.rs::the_upright_round_runs_on_until_it_leaves_the_material#r0.5` | 1.010G | 1.052G | +4.2% |

**Where the time goes.** The ribs are marched, each step now with its pcurves read against the curve, before
the blend is refused.

**Ideas left.** Refuse before the march.

**Follow-up:** PF840. The measurements are in research 88, "PF841 as built". Three more cases rose by 1.3% to
2.0% with it, `report-fillet-concave-arc-and-front-top-edge-together` r5, r7 and base. PF791 refuses them sooner,
and they now cost less than half of what they did before.
They build since PF901 group 8, at 0.60 to 0.76 of solidcore's cost.

### A rim asked alone, run on and then refused (PF936, 2026-12-04)

Instructions of the operation alone, main 77e55c3ac against branch `pf936` merged with it.

| Case | Before | Now | Change | solidcore | Ratio |
|---|---|---|---|---|---|
| a bar's rim shorter than its run-on (4.35 long), chamfer of 1 | 47.0M | 70.7M | +50% | 358M, refused | 0.19 |
| the same, round of 1 | 47.1M | 70.9M | +51% | 1474M, refused | 0.05 |

**Where the time goes.** The plan used to refuse these at the vertex. It is now complete, and the blend goes on to
its ends, where the bar's is refused as its end is cut (`RunOut`). No profile was taken.

**Ideas left.** Compare the estimated run-on with the limit before tracing. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF936 as built". The upright round of 0.42 was in
this table, and is built since PF947.

### Proofs of field runs that refuse partway (PF968, 2026-12-04)

Case-cost of the whole case, main 2c2e66a6 against branch `pf968` 5208a23a, and `coord/pin-cost.sh` (scx at main) for solidcore's op.

| Case | Branch / main | solidcore op | scx run at main (op + contract check + volume) | Ratio at main (upper bound) |
|---|---|---|---|---|
| fillets `1207-fillet-straight-edge-ending-on-boss#3` | 1.55 | 0.416G | 0.520G | 1.25 |
| fillets `18823-chain-and-wall-window-s1p85-top5p1-d0p3616-bands-apart#3` | 1.57 | 1.186G | 17.086G | 14.41 |
| booleans `2552-thread-groove-cut-by-a-square-coil-in-a-bore#6` | 2.20 | not measured | | |
| booleans `396-loft-join-standing-on-a-box-face#6` | 1.76 | not measured | | |
| booleans `3936-loft-join-circle-to-rectangle-on-a-cylinder#6` | 1.68 | not measured | | |
| fillets `every-block-cylinder-crease-block-top-edge-r2-no-tangent-chain#3` | 1.61 | not measured | | |

Over the corpora the branch costs 0.755 of main. The scx column is the whole run (the op, the contract check and the volume), so the ratios are upper bounds, not op against op. For 18823 the op alone is the 4.72G in the PF830 table above; the 14.4 here is not a growth of the op on main.

**Where the time goes.** A field run's proof (`march::through`) is tried before the cubic is written. Where it refuses partway (`Uncertified`, about a third of the way along each run in 2552), the work is spent and the cubic is written as before. No profile by stage was taken.

**Ideas left** (estimates): make those runs prove (row PF968b), or stop at the first refused span sooner.

**Follow-up:** PF968b. The measurements are in research 88, "PF968 as built".

### A join read before a refusal (PF973, 2026-12-04)

Instructions of the whole case, main 0083992c2 against branch `pf973`.

| Case | Before | Now | Change |
|---|---|---|---|
| `18823-chain-and-wall-window-…-bands-overlap-refused`, four sizes (s1p75, s1p8, s1p9, s1p95) | 0.605G to 0.606G | 0.618G to 0.619G | +2.1% to +2.3% |

**Where the time goes.** The run ends on a cap at one end and a link at the other, so the planner now reads the
linked end's crossing with seams. Nothing it reads is kept, and the case is refused later as before. The read was
over both ends at first (+4.4%). It now covers only the linked end.

**Ideas left.** Ask `roll_on_next` before the read, which needs the crossing it reads. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF973 as built".

### A round that ends a few microns past a crease (PF947, 2026-12-04)

Instructions of the operation alone, main 46eaee8ed against branch `pf947` merged with it.

| Case | Before | Now | Change | solidcore | Ratio |
|---|---|---|---|---|---|
| the upright round of `bend_ends.rs` at r = 0.41743 | 166.6M | 170.8M | +2.5% | 1659M, built | 0.10 |

**Where the time goes.** By the code, the crease's contact with the round is asked again at 1e-9, and the stretch between
is certified, before the rib is refused as too short. No profile was taken.

**Ideas left.** Refuse a rib too short to make before its end is looked for again. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF947 as built".

### Rails that end at a spine's knots (PF791, 2026-12-04)

Instructions of the operation alone, main 6c01f1025 against branch `pf791`.

| Case | Before | Now | Change | solidcore | Ratio |
|---|---|---|---|---|---|
| `cov-fillet-exact-cylinders-touching-at-a-point-r1#3` | 1.665G | 1.892G | +13.6% | 16.019G | 0.12 |
| `report-peg-front-chamfer-d1-then-concave-chamfer-d2#3` | 0.708G | 0.715G | +0.9% | 0.806G | 0.89 |
| `cov-junction-boss-tilt-20-root-round#3` | 1.321G | 1.330G | +0.7% | 0.239G | 5.6 |

**Where the time goes.** A rail's certified span no longer runs across a knot of the spine, where its bound
did not hold. The march stops at each knot, and the span after it starts from a series of its own side. The
first case makes 349 steps where it made 326; the others make 1 to 6 more.

**Ideas left.** Prove one span across several knots of a spine that is smooth enough there.

**Follow-up:** PF792 for that, PF755 for a cheaper certificate. The measurements are in research 88, "PF791 as
built". Two more cases rose by 0.5%, `report-peg-front-round-then-concave-round-r2#3` and
`report-fillet-edge-tangent-at-one-end-into-cylinder#3`. PF840 builds both.

### A refused closed saddle, marched knot by knot (PF791, 2026-12-04)

Instructions of the whole case, main 1a6b1c8b4 against ae2b07e8a (PF791 merged).

| Case | Before | Now | Change |
|---|---|---|---|
| `wr697_end_and_join.rs::a_tee_s_closed_saddle_is_a_closed_join` | 2.02G | 57.4G | 28 times |

**Where the time goes.** The march of the rails. The edge is a fitted intersection curve with 6990 knots inside
the run, and each one now ends a step: 9409 steps where there were 252. The refusal
(`blend_corner_End(AtSmooth)`) is the same, and comes after the march.

**Ideas left.** Prove one span across several knots of a spine that is smooth enough there. Asking for the corner
first doesn't work as it is: whether a run vanishes at an end is read from its rails, and some ends of this kind
are turned into more edges to round, so the refusal isn't settled before the march.

**Follow-up:** PF792. The measurements are in research 88, "PF912 as built".

### A chord round on a pipe's branch, shelled (PF742, 2026-12-04)

User instructions, release build, branch `pf742` against solidcore 08ddd4cd09. Before, scx refused the shell. To
measure again: `pin_move_pm1_8c.rs` `a_pipe_with_a_chord_rounded_branch_shells_inward` in scx-offset, its blend and
its shell of -2 alone.

| Stage | solidcore | scx | Ratio |
|---|---|---|---|
| the round, 3 wide, on the pipe of radius 20 and the branch of radius 8 | 7.3G | 326.3G | 44.6 |
| the shell, 2 inward | 160.6G | 81.1G | 0.51 |
| both | 167.9G | 407.6G | 2.43 |

**Where the time goes.** All of the excess is in the blend, which the branch doesn't change. The junction is traced
as 11396 cubic spans over 50.8 mm. The march ends a step at each knot (PF791), and the net and the rails' checks
read every span. Before PF791 the blend was 159.4G.

**What has been tried.** Merging runs of the traced spans (branch `pf743`, parked): it makes the corpus 0.4% cheaper,
but a looser merge puts a test's areas 6.3e-9 off where 1e-9 is allowed.

**Follow-up:** PF743, PF792. The measurements are in research 88, "PF742 as built".

### Faces whose edges cross (PF560, 2026-12-04)

Instructions of one flat mesh of the recorded body at a chord of 0.5% of its box diagonal, main f91acf12a
against branch `pf560`.

| Case | Before | Now | Change |
|---|---|---|---|
| `cov-chamfer-outer-corner-edge-of-a-shelled-box-with-a-lip#3` | 0.419M | 0.438M | +4.5% |
| `report-chamfer-slanted-side-into-upright-corner#17` | 0.529M | 0.550M | +3.9% |

Their plans cost 4.8% and 5.0% more. Both bodies are wrong, and rightly refused. Four right bodies that were
refused as these are now mesh.

**Where the time goes.** Before a face whose chords cross is refused, a common point of the two edges is
looked for, to tell edges that cross from edges whose chords do. The share falls as the outline grows: on made
prisms with a crossing face it is at most 21% at 8 sides, and 4% to 7% at 2048.

**Ideas left.** None that keep the repair: the wireframe is already reused, and one refused face is looked at.

**Follow-up:** PF819 and PF820, which build the two bodies right, so that they mesh and these refusals are not
reached. The measurements are in research 88, "PF560 as built".

### Holes in a rim round whose top moves (PF677, 2026-12-04)

Instructions, best of 3, one core, main against branch `pf677` before its last merges. The first two are the
one op on a cylinder with a rounded rim, its top moved; the third is the whole test.

| Case | Before | Now | Change |
|---|---|---|---|
| a hole down the round, clear of the top's rail | 71.2M | 86.5M | +21% |
| the same with a radial hole in the round | 71.2M | 393M | 5.5 times |
| `draft_rounded_rim.rs::a_radial_hole_in_the_round_is_never_lost` | 418M | 1,749M | 4.2 times |

solidcore builds the first two, the first at 14,100M. In the third it loses the hole
(`bug:drafted-cylinder-loses-radial-hole`).

**Where the time goes.** Taking the round off used to be refused at once. It now succeeds, and making the round
again is what is refused: it swallows the mouth of the hole down the round (`Consumed`), or meets the side's
seam (`AtSeam`).

**Ideas left.** None known that tells these from the radial holes that now build, before the round is made again.

**Follow-up:** PF809, which would build the first two. The measurements are in research 88, "PF677 as built".

### Shells that try a bridge (PF87, 2026-12-04)

Instructions of the whole case, part 1 of PF87 against part 2. Two readings of one case differ by up to 1.5M
at start-up, so the change is given as the shell's own.

| Case | Before | Now | The shell's own rise |
|---|---|---|---|
| a box with a rounded top edge r 3, open at its top, 5.5 mm thick | 3.6M | 4.9M | 1.3M |
| the same with a hole down through the round, 5.5 mm thick | 9.7M | 10.5M | about 1M |
| the same with the hole, 3.5 mm thick | 9.7M | 10.6M | about 1M |

**Where the time goes.** The open face is bridged by shelling the body with that face closed, then cutting the
opening through (research 88, "PF87 as built, part 2"). Here the closed shell is refused as well. It runs only
after the shell as asked was refused, and only beside a round whose crest is on the open face.

**Ideas left.** An exact early test that the closed shell can't build. None is known that is cheaper than trying.

### The end section asked of its end face (PF819, 2026-12-04)

Instructions of the one blend call on one core, main 365ed9321 against branch `pf819c`.

| Case | Before | Now | Change |
|---|---|---|---|
| `blend_hollow.rs::a_round_past_an_inside_round_is_refused_as_breaking_through#r30` | 9.741M | 10.063M | +3.3% |
| `blend.rs::a_round_larger_than_its_faces_is_refused_with_the_size_that_fits` | 31.417M | 31.664M | +0.8% |

Five refusals of about 20k instructions also take 150 to 350 more.

**Where the time goes.** Before an end face is trimmed on the blend's end section, the section is asked to lie on
the face. Without that, a chamfer beside a shelled box's lip was built wrong. The second case asks it in each of
the 19 sizes tried for the one that fits.

**Bounded.** Once for each end of a blend, by the edges of the one end face. Only edges whose box is near the
section cost more than a box test.

**Ideas left.** Ask only at the size that is kept: a wrong trial size could then be reported as one that fits.

**Follow-up:** none. The measurements are in research 88, "PF819 as built".

### Bodies whose pcurves come with no bound (PF800, 2026-12-04)

Instructions of the whole case, main 1a6b1c8b4 against branch `pf800` (cc52f47dc).

| Case | Before | Now | Change |
|---|---|---|---|
| `report-fillet-curvature-three-edges-at-bar-corner-solver-residues-outside-setback` | 3.661G | 12.182G | 3.33 times |
| `every-fillet-after-fillet-curvature-front-then-side-r3-partial-chain` | 0.158G | 0.428G | 2.72 times |
| `1140-loft-hollow-tube-bands-halved-and-joined` | 0.219G | 0.526G | 2.40 times |
| `every-fillet-after-fillet-curvature-front-then-side-r3` | 0.449G | 0.991G | 2.20 times |
| `1140-hollow-lofted-tube-cut-in-half-and-joined` | 2.798G | 5.658G | 2.02 times |
| `1207-fillet-bar-top-edge-after-boss-arc-round-partial-chain` | 0.132G | 0.150G | +13% |
| `3604-cut-with-g2-swept-tool-along-projected-edge` | 18.442G | 19.733G | +7.0% |
| `report-peg-concave-round-r3-then-front-round-r1-5` | 0.535G | 0.564G | +5.5% |
| `report-peg-concave-round-then-front-round-r2` | 0.617G | 0.646G | +4.7% |

solidcore's cost was not measured for these.

**Where the time goes.** In opening the body, not in the operation. A file's pcurves come with no bound, and
each spline one is now measured against its edge and the distance recorded. Before, it was taken for exact,
and volumes were wrong by up to 2.5e-5 mm³. It is paid once for each body opened.

**What was tried.** Closed bounds for an edge's own curve on a cone, sphere or torus, and for pieces that
overhang a knot line. The points searched over the corpora fell from 1,992,195 to 195,285.

**Ideas left.** Keep the bounds in the file, so that a body scx wrote is not measured again.

**Follow-up:** PF804. The measurements, and the built cases that cost more, are in research 88, "PF800 as built".

### A cap or dome on a net with a pole, shelled (PF773, 2026-12-04)

A ball's octant with its round face as a NURBS patch, open at its three flats, and a cylinder with a half ball on it,
the half ball in two NURBS halves that meet at its pole, open at the bottom (solidcore's #24407). Both were refused
before. Instructions of the one shell call, user mode, one core. To measure again:
`a_nurbs_cap_with_a_pole_offsets_and_shells` and `a_cylinder_with_a_nurbs_dome_shells_inward` and `_outward` in
`scx-offset`'s tests, less the same tests without the shell. solidcore's dome is one face.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| the octant, 1 inward | 11.81G | 28.68G | 2.4 |
| the octant, 1 outward | 29.43G | 27.20G | 0.9 |
| the dome, 1 inward | 10.49G | 429.9G | 41 |
| the dome, 1 outward | 11.67G | 447.1G | 38 |

**Where the time goes.** In the octant 60% is the fit of the offset meridian and 25% the Boolean's survey of two
nets. In the dome 87% is the last check for faces that cross: four pairs of the new halves, which touch along their
shared edge and at the pole, are searched until the search gives up, and are left undecided.

**What was tried.** Leaving such a pair out of the search by the edge and the pole it shares. It was not done: the
pair could still cross somewhere else, and only the search would find it.

**Ideas left.** Divide the pole out of the search for two nets, as is now done for a net and a closed form. Both
halves are revolutions about one axis, so their meridians, which are curves in one half plane, decide the whole pair.

**Follow-up:** PF773. The measurements are in research 88, "PF773 as built".

### A loft from a circle to a rectangle, shelled open at both ends (PF772, 2026-12-04)

solidcore's #24967: six NURBS walls, 2 mm inward. It was refused before. Instructions of the one shell call, user mode,
one core. To measure again: `a_circle_to_rectangle_loft_shells_open_at_both_ends` in `scx-offset`'s tests, less the
same test without the shell.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| the loft, 2 inward | 100.3G | 422.3G | 4.2 |

**Where the time goes.** About 80% is the two checks for faces that cross, most of it in the last one, on the whole
shell. Two thirds of that one is four pairs of a wall and its own offset, two nets that lie 2 mm apart along their
whole length and are told apart by boxes. The fits of the offsets take 8% to 18%, and the sections under 2%.

**Ideas left.** Pairs of two inner walls were answered by the first check and are asked again by the last. A wall and
its own offset could be told apart by the offset's own proof, if the wall's curvature and extent show that no other
part of it comes within the distance.

**Follow-up:** none. The measurements are in research 88, "PF772 as built".

### A point in space placed on a loft section (PF123 slice 5, 2026-12-04)

`loft_section_point`, the reader a loft handle uses to put a dragged point back on its section. Instructions in user
space per pair of calls (a point beside the 100 mm square's first side and one outside a circle of radius 30), the
difference of 25 and 5 runs over 20, one core, branch pf123e against the pin's `loft_section_point`.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| a point by the square, a point by the circle | 1.7K | 4.0K | 2.3 |

**Where the time goes.** scx reads the section as the loft does (`pieces_in`, the segments put in the section's axes,
arcs and circles as angles) and asks the loft's own nearest point (`section::nearest`) for each piece. The pin reads
its segments as they are. Both are a few microseconds a call; a handle asks once a pointer move.

**Ideas left.** Keep the pieces of a section between calls, or read lines and arcs straight from the segments.

**Follow-up:** none. The measurements are in research 88, "PF123 slice 5 as built".

### The lens past a concave chain's end (PF997b, 2026-12-04)

Instructions of the operation alone (user instructions, one core), branch `pf997b` 4f9757a7a; before
from case-cost against main 889451f82.

| Case | Before | Now | solidcore | Ratio |
|---|---|---|---|---|
| `cov-fillet-exact-cylinders-touching-at-a-point-r1#3` | 3.786G, refused | 19.0G, built | 17.17G | 1.11 |

**Where the time goes.** Before, the run before the join and the end link were traced and then refused (`geom_past_end`).
Now the nets, the end cuts, the lens and the contract check follow. No profile was taken.

**Ideas left.** Profile the built case. Not tried.

**Follow-up:** none filed. The measurements are in research 88, "PF997b as built".

### Each weld piece's foot chained to the root (blend-feet slice 7, 2026-12-04)

scx before and after the chain (slice 6's tip 170fe0cf6, against slice 7), measured with `perf stat -e instructions:u` on one core, on the scx-weld `bead` test binary with `--exact <test>`. The pin's same cases are not in a corpus, so they have not been measured against solidcore. The pin runs the same chain, so this may not be slower than solidcore. It is here because the cost rose by more than half.

| Case | before | after | Ratio |
|---|---|---|---|
| rod_bead_is_the_section_turned_about_the_axis | 2.875G | 4.810G | 1.67 |
| rod_shaped_spans_take_less_than_square | 798M | 1178M | 1.48 |
| tapered_ends_take_a_third_of_their_zone | 693M | 794M | 1.15 |

**Where the time goes.** In the chain: for each proved piece, about 11 steps, each with one foot solve at the piece's middle and two Krawczyk tests (the held point, and the step's box over the piece), all over interval jets of the support. A profile is mostly interval products and jets. The edge's enclosures, once per box, were hoisted out (2.4% of the rod case).

**Ideas left** (estimates): share the held points and the lower steps between a piece and its halves, since they sit at different middles but the lower steps change little; prove adjacent pieces' lower boxes once over both; stop the per-component widening sooner where the first step already fails by far. Not measured.

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### A faces joint's strips proved again for each leg the room search tries (blend-feet slice 8, 2026-12-04)

These counts compare scx's slice 8 (98b5423cd, the scx-weld `beads` test binary) with the pin's same tests in `foot_blend_two_bodies` (the `blend` test binary, built with the goldens profile). Each is `perf stat -e instructions:u` on one core, run with `--exact <test>`. "Strips" is scx's test less the same test run with the strip proof switched off locally.

| Case | scx | scx strips | pin | Ratio |
|---|---|---|---|---|
| a hole under the strip between the stations | 2.05G | 1.69G | 209M | 9.8 (whole test) |
| a toe in a notch of the other part's face | 370M | not split | 140M | 2.6 (whole test) |
| a pocket in a curved face on the strip | 48.6G | | 138.6G | 0.35 |
| a pocket at the first leg tried | 24.4G | | 115.3G | 0.21 |
| an edge of a curved face beyond the root | 1.16G | | 3.29G | 0.35 |

The scx tests also build the bead that fits; the pin's refuse it. So the hole and notch ratios are the bound on how much slower scx is.

`small_legs_on_the_tee_are_proved_on_the_faces` is left out of the table. The pin's test runs `toes_on_bodies` alone (191M for three legs). scx's runs the whole build for each leg (19.8G), of which the strips are about 8M. The build's cost at legs of 0.5 to 0.1 is the proof route of slices 6 and 7: interval products, and `scx_surface::enclose` allocating its parts on plane supports. That is not this entry. A like-for-like split is still owed.

**Where the time goes.** The hole's supports are planes, so no cover is made. `Joint::room` halves the leg down to the strip's margin, and every leg it tries proves both strips again from the start. Each proof pairs every boundary edge of the face with every piece of the joint, then clears or halves each pair.

**Ideas** (estimates, not measured):

- Keep each pair's verdict across the legs. A pair cleared by distance or by the station plane at a leg stays cleared at every smaller leg, because the band only shrinks.
- On a curved support, make the cover once for the largest leg and narrow it, instead of making it again for each leg.
- Start the halving at the leg the stations' toes allow.

**Follow-up:** a post-parity speed row, to be filed by the coordinator.

### A line solved again against a face it was just solved against (certified-line-memo, area-surface slice 23, 2026-12-05)

The pin keeps, per thread, the enclosure middles of the last eight NURBS nets its certified line solves enclosed (`certified_line::shared_memo`, `NetMemo`, `LineNet::partials`), keyed by every word of the net. The next line an operation solves against the same face takes the middles the last solve computed. The answers are the same bit for bit; only the work differs.

2026-12-06 (SD361, enclosure-memo-1): every NURBS enclosure in scx now reads its piece's middle sums from the memo the surface holds (`scx_nurbs_surface` `Middles`), so lines shot at one face share them as the pin's do, with no thread-local state. Not measured on a line-solve case (none in the corpus is split into line solves on one face); the entry can go once one is.

**Follow-up:** none beyond the measurement. Ledger keys `certified_line::shared_memo`, `<NetMemo as Clone>::clone` and `LineNet::partials` are replaced by `Middles`.

### b27 partial roll-over march certification (blend-exec4 slice 1, 2026-12-05)

Found on 2026-12-05 (blend-exec4 port slice 1, PF1087 b), **deferred, measured.** The b27 partial roll-over now builds
at the pin's volumes for all nine radii, at 1.7x to 3.3x the pin's op cost (r 1.5: 12.7G vs 7.3G; r 1.94: 17.5G vs
5.4G). About half of scx's cost is the march's net-series certification (system_series/feet_series); clamping the
march to the spine's own limits already took about 35% off. These radii were refused before, so no built case got
slower. Post-parity: PF1134.

### Auto sweeps two-net joins (blend-corners5 slice 1, 2026-12-05)

Found on 2026-12-05 (blend-corners5 port slice 1), **deferred, measured.** Swept turns are now built where a net round
meets a wall extruded along the side edge. If the default (`Auto`) also swept a join between two such walls, the window
rim's joins (blend_replay `a_window_rim_of_two_cubics_rounds_through_its_near_tangent_joins`) would cost 7.7x
(d 0.02 to 0.2: 4.4G to 33.9G) and 2.3x (d 0: 88.8G to 206.9G). They would still build within the case's 1e-6 volume.
Nearly all of the extra cost is the net-series certification (`scx_surface::blend::net::ser`, `system_series`,
`de_boor`) of the two long nets. So `Auto` mitred a turn of two net rounds, and only an asked `Swept` swept it.
2026-12-22 (PF7014): `Auto` sweeps it. Measured again on that branch (release, the blend alone, instructions:u), the extra
cost is gone: d 0.02 under Sample 624M swept (`Auto`) and 694M mitred (`Mitre`, and `MitreFirst` the same to 0.01%), under
Prove 2373M and 2445M; d 0.2 under Prove 2396M and 2454M. One of the rim's two joins is swept; at the other no ball
passes. At d 0 the joins are too near straight to sweep and the three choices cost the same (483M, 1976M). Not measured
against the pin.

### The mitre of a cylinder and a spline net (blend-corners5 slice 2, 2026-12-05)

Found on 2026-12-05 (blend-corners5 port slice 2), **deferred, measured.** A cubic D boss's base mitre (a cylinder
round beside a spline extrusion's net round, `TurnChoice::Mitre`) now builds at the pin's volume, at 1.75x the
pin's op cost (scx 9.23 G, pin 5.28 G). The elliptic one is at 1.36x (11.94 G vs 8.80 G). Both ribs are marched
(`Owed::RibTangentEnd`) after the intersector declines, the same as for two nets. Both were refused before, so no
built case got slower. Post-parity; no row yet.

### A sheared cylinder read from STEP: the certified gaps on its rational net (io4 slice 1, 2026-12-05)

Found on 2026-12-05 (io4 port slice 1), **deferred, measured.** A `SURFACE_OF_LINEAR_EXTRUSION` of a circle along a
vector askew to its plane (the analytic test `a_circle_extruded_askew_builds_its_sheared_cylinder`) now builds as the
exact rational NURBS net of its extrusion, at 1,883M instructions against the pin's 664M (read, build and record
checks, one solid; about 2.8x). Nearly all of scx's cost is the generic certified edge-to-face gap and inversion on
the rational periodic net (`Bernstein2::mul_within`, `nurbs_invert`, rational tensor evaluation); the read adds
nothing of its own. The same body waited before, so no built case got slower. A spline-profile prism costs 15.8M
against the pin's 40.5M. Post-parity: PF1142.

### Sliver pieces traced to node squares (ssi5 slice 1, 2026-12-05)

Found on 2026-12-05 (ssi5 port slice 1, PF1148), **measured, for a ruling.** The order-independent field-side choice
makes the r1.5 the net side of the 012-loft-ribs pad pairs in both operand orders. Its extent passes a net knot by
0.0028, so a sliver piece lies between the crossing node (on the knot) and the rim. Its squares keep the piece's 1200:1
shape through the quadtree, so taking the node to node squares (diagonal within half the tolerance) needs 1024 node
squares and 1971 graph squares in that piece. booleans 012-loft-ribs-joined-to-a-rounded-pad: 1.78G on main, 3.86G
on the branch (on a test-profile build of the branch 5.16G, and 2.74G with main's operand order); 4092-loft-ribs-rounded-pad-union-panics 1.86G to
3.94G. Both are built on main and on the branch. Fix: split only a square's long side in `zeros` when its sides
differ by more than twice in space (a quadtree over anisotropic pieces). Not tried: it changes the core's square
keys and every trace's squares.

### The cone-wall round's Boolean B \ W (fillet corner p7 slice 1, 2026-12-05)

Found on 2026-12-05 (fillet corner p7 port slice 1, PF1174), **deferred, measured.** The cone-wall round (`scx_blend::cone_wall`) builds at the truth, but its op costs far more than the pin's. Built cases: TURN 0.1 r1 7.27 G against the pin's 1.58 G (4.6x); 0.2 r1 72.4 G against 3.15 G (23x); 0.2 r1.5 58.9 G against 2.71 G (22x); 0.4 r1.5 133.6 G against 3.36 G (40x); 0.4 r1.8 108.6 G against 3.53 G (31x). All of these were refused on main, at 0 to 0.34 G. The cases still refused in the Boolean now take 59 to 190 G to refuse, against 0 to 0.39 G on main: 0.2 r1.2 82.1 G, 0.3 r1.5 95.7 G, 0.4 r2 108.5 G, 0.6 r2 190.3 G, 0.2 r2 59.1 G, 0.3 r2 81.4 G. 0.4 r2.5, refused `Folds` on both sides, went from 0 to 485.6 G in slice 1 (the plan limited short of the fold, then failing); slice 2's exact early gate (the fold's centre still on the edge's side of the end face's plane) brings it back to 0 G. Timed by phase (0.4 r1.5): the plan 36 ms, the net 235 ms, writing W 9 ms, W ∩ slab 71 ms, and `B \ W` 10.0 s. The profile of that Boolean is spread over the general intersector and the NURBS enclosures (`scx_ssi::general`, `scx_nurbs_surface::enclose`, the net's series arithmetic), so the Blend face against the body's faces is the likely cost. No corpus case reaches it (case-cost: 980 cases, ratio 1.000). Post-parity: SD8 / PF1231. The chamfers on the same ruling (blend-trim2 slice 1, PF1290, refused `NotPlane` on main at its cost) take the same region: op only, instructions:u best of 3, TURN 0.4 d 1.5 6.91 G against the pin's 0.95 G (7.2x), 0.6 d 1.5 8.02 G against 0.50 G (16.0x).

Fillet corner p8 slice 1 (2026-12-05, PF1229 and PF1217) builds the six cases that were still refused in that Boolean, at the same order of cost: 0.2 r2 56.7 G against the pin's 1.51 G (37x), 0.3 r2 76.4 G against 3.56 G (21x), 0.4 r2 100.8 G against 3.94 G (26x), 0.6 r2 178.5 G against 4.92 G (36x), 0.2 r1.2 74.9 G against 3.41 G (22x), 0.3 r1.5 87.3 G against 3.26 G (27x). Still SD8 / PF1231.

SD8 slice 1 (cone-wall-cost-2, 2026-12-10): the caps stand on the edge's end faces' planes, at its ends, so `W` lies between them as written and the `W ∩ slab` Boolean is gone; each rail's crossing of a cap's plane is settled to rounding (`corner::crossing_settled`), since the cap's sections run to the rails' ends. Volumes bit-identical to main's on all 14 built cases. Op only, release (debug assertions off), instructions:u best of 3 on one pinned core, main then branch, against the pin's release probe: 0.1 r1 3.46 / 3.18 G (pin 1.40 G, 2.3x); 0.2 r1 4.06 / 3.78 G (2.19 G, 1.7x); 0.2 r1.5 6.21 / 5.73 G (2.11 G, 2.7x); 0.4 r1.5 6.42 / 5.92 G (2.16 G, 2.7x); 0.4 r1.8 7.13 / 6.61 G (2.46 G, 2.7x); 0.2 r1.2 5.36 / 4.98 G (2.53 G, 2.0x); 0.3 r1.5 6.52 / 6.03 G (2.31 G, 2.6x); 0.2 r2 6.70 / 6.18 G (1.19 G, 5.2x); 0.3 r2 7.25 / 6.73 G (2.63 G, 2.6x); 0.4 r2 7.72 / 7.19 G (2.75 G, 2.6x); 0.6 r2 7.68 / 7.14 G (3.58 G, 2.0x); chamfer 0.4 d1.5 2.44 / 2.27 G (0.90 G, 2.5x); chamfer 0.6 d1.5 and round 0.4 r1 do not reach `W` and are unchanged. Still SD8 / PF1231: the net built over the trace's run-on past the face (slice 2), and the certified net and `B \ W` proofs.

### A general chain crossing a mitre next to an arc: the stitch's gap search (kc-make6 slice 1, 2026-12-06)

Found on 2026-12-06 (kc-make6 slice 1, PF1536 rest), **deferred, measured.** `sweep_open` now builds a cubic,
Bézier or ellipse chain crossing the mitre plane at a corner next to an arc (refused before). The op costs: the S
cubic at a quarter then a line 94.3G instructions against the app's 441M (214x), two S cubics 180.5G against 956M
(189x), onto a bend 151.9G against 561M (271x). Nearly all of it is one or two joins in the stitch:
`scx_stitch::edges::tightened` searches both directed gaps of a joined pair to 1e-9 (`curve_curve_gap`), and the
arriving run's cut over the stretch where the runs meet is the trim's fitted curve (many knots), about 1e-7 from the
leaving run's exact cubic, so the search must close a bracket a hundredth of the gap it bounds. The same pair without
a gap (the chain wholly behind the plane, main) takes about 0.3 s, its fit within 1e-9. Fixes: an exact cut of the
lead's extrusion on the mitre plane (an affine image of the profile segment), or a relative width for `tightened`
when the lower bound is far above `GAP_WIDTH`. SD60.

**Resolved (stitch-gap-cost-2 slice 1, PF1623, 2026-12-11), with SD77 and SD87.** `sweep::gap::filled` now writes
each run's cut edge on its exact curve where one is known, before the gap faces copy them: where the runs meet, the
lead's image of the profile segment (an affine map of its exact form, the same curve on both runs); over a gap, that
image on the side with no arc, and an arc run's ruling where its wall is a cylinder about the axis or a plane square
to it; over a gap of no area (two arcs' tori cut through their mirror plane), the arriving run's own fit on the
leaving run's edge. The stitch then joins one curve on both sides. Op only, release, instructions:u best of 3 on one
pinned core, main then branch, against the pin's release probe (`sweep_sheet`, which sews over the gap): S cubic at
a quarter then a line 46.48G / 0.573G (pin 0.670G); two S cubics 87.63G / 1.487G (1.559G); onto a bend 78.58G /
0.275G (1.002G); ellipse not probed; bent chain tilted facing back, up then a quarter (SD77) 24.33G / 0.093G
(0.142G), its mirror 21.64G / 0.085G (0.130G); the arched chain on those paths (SD87) 19.42G / 0.266G (0.414G) and
24.05G / 0.253G (0.427G); between two arcs (KCM9-2) bent 72.38G / 0.188G (0.179G, 1.05x), arched 218.49G /
0.622G (0.950G). What is left of the arched cases' stitch is two rational quadratic rims at the path's joint (the
same arch built twice, one reversed), about 0.8 s each in a test build; not a mitre cut.

### A chamfered hole through a round, shelled: the offset nets' enclosures (shell-tan2 slice 1, 2026-12-06, SD110)

Found on 2026-12-06 (shell-tan2 slice 1, PF770), **deferred, measured.** #24797 at y 40 (a hole through a rounded
edge, its rim chamfered, shelled 2 inward closed and open) was refused at once on main; it now builds. The op (both
shells) costs 464.4 G instructions against the pin's 149.2 G (3.11x; one pinned core, best of 3, the run less the
run stopped before the shells, the pin's `shell` with its own proof). About 60% of the samples are the certified
offset nets' interval enclosures (`scx_nurbs_surface::enclose`, `ders_basis`, interval products) for the chamfer
parts' and the round's nets. Not tried: it is the net certification's general cost (as PF927), not this slice's
route. At y 45 the shell is refused after about 450 s (SD106, PF1677).

### The open shaft flat's fits run on across the seam: certified march and net (blend-seam-perf1 slice 1, 2026-12-06, SD46)

Found on 2026-12-06 (BRL7-1, PF1515), **partly fixed, measured.** SolidCraft #21938's shaft with a flat (pin test
`open_shaft_flat_end_refusals_name_the_interior_peak_that_fits`): the round fit 3.9704 and the chamfer fit 0.9774,
run on across the cylinder's seam, were refused before BRL7-1 and cost 509.0 G and 479.7 G instructions after it
(one pinned core, best of 3, the blend alone). blend-seam-perf1 slice 1 stopped the run on past the net's open ends
at its limit point (they crept 65,536 spans per end before a stall that drops the leg): 87.8 G and 58.5 G, against
the pin's 0.938 G and 0.634 G (94x and 92x). The round of 3 costs 14.87 G against 0.771 G (19x), unchanged.

What is left, by LBR profile of the chamfer fit: the past-end legs still take about 3,500 spans each before a span's
feet move less than the tolerance (about 38%); the certified net (about 29%: 1,433 spans per piece, every span wider
than about 2e-3 refused by the station's box test and cut, 1,477 failed tries per piece); the main march (steps held
to about 2e-3 by the box test's contraction, where the rails' own shape asks about 4e-2); the result's checks (about
12%). The march and the net are the certified rail and net cost on this plane and cylinder at a size near the
largest that fits (the pin's sampled trace takes tens of steps). Not tried: seeding the net's first cuts from the
trace's proved spans, and a box test over the run tight enough for the rails' own step; both are general certified
march and net work, not this case's route.

blend-seam-perf2 slice 1 (2026-12-06) ends a leg run on past a net's open end once the step there, taken for every
span the cap still allows, falls short of the leg's limit: the cap's same stall, at once (about 400 spans per leg
instead of 3,300). Chamfer fit 58.43 G -> 38.49 G (61x the pin), round fit 91.16 G -> 68.02 G (73x), round of 3
14.89 G unchanged (19x). Left: the certified net (1,433 spans per piece, 1,661 cut as over the allowance), the main
march (box-test steps of 1e-3 to 2e-3, whose certified bound is already half the tolerance), the ~400 spans still
crept per leg, and the result's checks.

### The mitre seam's closed-form round near the leg radius: the certified net to the closing knot (ledger-blend-33 slice 1, 2026-12-06, PF1862)

scx `area-ledger-blend33-1` against solidcore 303f928276: user-mode instructions on one pinned core, best of 3, the seam's blend alone (the kite's legs rounded `r = 2` mitred, then the apex edge and the seam rounded `R`; legs and seam less legs only; the pin by a probe of its `sequential_fillet_over_acute_convex_mitre_seam`).

| Case | solidcore | main | scx | Ratio to pin |
|---|---|---|---|---|
| 45 deg R 1.5 | 0.601G | 30.60G | 21.16G | 35 |
| 45 deg R 1.95 | 0.591G | 0.606G | 53.99G | 91 |
| 45 deg R 1.995 | 0.650G | refused (298.7G) | 47.95G | 74 |
| 30 deg R 1.99 | 1.039G | refused (300.5G) | 46.52G | 45 |
| 90 deg R 1.9 | 0.431G | 96.20G | 47.44G | 110 |

The full table is in research 88, "ledger-blend-33 slice 1". Against main every row costs 31-51% less, but 45 R 1.95 is 89x main: main's march closed that seam far from its tip, at 3.4e-10 off the pin's volume; the closed-form run certifies its net to within 6e-3 of the tip and lands on the pin's volume to 2e-15.

**Where the time goes** (perf, one run of 45 R 1.95): the certified net (`Blend::to_nurbs_across`) over the run up to the closing knot, its series arithmetic (`Ser::mul`) and the station solves (`station::solve_from`, Krawczyk). Near the tip the two offset cylinders turn tangent, so the stations' conditioning falls and the net's spans get fine; the closer `R` is to `r`, the thinner the offsets (radius `r - R`) and the worse.

**Ideas left** (estimates): (1) a known-centre net for exact-rail runs on a centre spine (option (b) of the 12-07 PF1862 ruling): each station read from the spine and the rails, not solved, so no Krawczyk proof near the tip; most of the op; (2) a looser knot rule (the pin's own closing piece is accepted where its balls stand within the tolerance, wherever the knot is) would trade the forward rail bound for cost.

### A step across an open NURBS arc: the offset gate's check over the ruled wall (ledger-offset-38 slice 1, 2026-12-06, SD193)

scx `area-ledger-offset38-1` against solidcore 303f928276: user-mode instructions on one pinned core, best of 3, the op alone (the case run with `offset_faces` less the run that only builds the imprinted block; the pin's ops `offset_faces` in a probe on the same block). A 40 x 30 x 10 block imprinted with a closed cubic blob about (36, 15), which runs out past the side x = 40; the top piece inside the blob, or the rest of the top, moved up or down 2.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| blob piece up 2 | 606M | 1259M | 2.08 |
| blob piece down 2 | 656M | 1885M | 2.87 |
| rest up 2 | 1032M | 1885M | 1.83 |
| rest down 2 | 1325M | 1260M | 0.95 |

Main refused all four (`TopologyChanges`), so no case got slower. The closed blob about (20, 15) costs 13-14M against the pin's 342-1051M.

**Where the time goes** (perf, blob piece down 2): about half is the offset gate's result check (`scx_offset::join::gated` -> `scx_check::findings::faces_cross`), interval enclosures of the ruled NURBS wall (`NurbsSurface::piece_in`, `homogeneous`, `ders_basis`) against its plane neighbours. The pin checks no crossing there.

**Ideas left:** (1) the wall is an exact extrusion: a closed-form cross test of a ruled net between a curve carried along a direction and the planes it stands on (its rulings along the planes' normal) would skip the enclosures; (2) as SD190, narrow the pairs the gate reads to the faces the step made and their neighbours.

### A foot box along a patch's side narrowed about its feet (ledger-num-2 slice 1, 2026-12-08, SD197)

scx `area-ledger-num2-1` against main, user-mode instructions on one pinned core, the scx-surface test program filtered to each test. `Search::feet` proves again, over `foot_along`, every piece of t whose foot box leaves the patch's clip (row PF2009: three proved feet and one more Krawczyk proof per such piece). The nurbs_hits tests without the new one: 35.85G -> 36.88G (+2.9%). lb56's rail against the inner wall: 101.66G (Undecided) -> 8.51G (decided).

| Test | main | branch | Ratio |
|---|---|---|---|
| a_circle_grazing_an_oblique_cylinder_within_tol_touches_it_once | 16.87G | 17.66G | 1.05 |
| a_circle_grazing_the_cylinder_on_its_edge_touches_it_once | 296M | 341M | 1.15 |
| a_line_tangent_to_the_cylinder_touches_it_once | 332M | 435M | 1.31 |
| a_line_along_a_straight_side_of_degree_two_and_past_it_overlaps_it_there | 65M | 97M | 1.49 |
| a_line_on_a_patch_up_to_its_crease_overlaps_it_to_the_crease | 46M | 80M | 1.75 |
| a_line_whose_feet_run_to_the_side_of_their_box_crosses_a_thread_band | 49M | 87M | 1.78 |
| a_line_beside_a_straight_side_of_degree_two_is_no_overlap | 23M | 43M | 1.92 |

**Ideas left:** (1) narrow only the pieces whose `delta` the old box leaves undecided (neither far nor near), so pieces that the old box already decides skip it; (2) carry each piece's narrowed box down to its halves, so it is proved once rather than once per level.

### Blend net series: exact zero partials kept exact (blend-series-cost-1 slice 1, 2026-12-06, SD4)

scx `area-blend-series-cost-1-1` against main 703de1d27, user-mode instructions on one pinned core, the whole difftest case (test profile). The net certificate's series (`blend::net::ser::Ser`) runs the supports' de Boor triangles in duals (`D1<Ser>`, `net/deboor.rs`), and a partial in a variable a value does not depend on (the `u` partial through every `v` step, the `v` partial of each `u` ratio) is an exact zero series. Each sum with it was rounded outward, so it became a widened series that every later product took in full. De Boor's two steps over series duals (`D1::ratio`, `D1::lerp`, through the `Triangle` trait; plain numbers keep the ring's operations) now keep such a partial an exact zero: exact arithmetic, so each enclosure is the same or narrower, and every certificate still proves what it proved. A first form made every `Ser` sum with an exact zero exact; it cut more (-10.2% and -13.1% on the first two cases) but changed decisions outside the triangle (`zero_speed_spine::a_curved_edge_with_no_speed_at_an_end_rounds_as_its_arc` refused `RunOut`, and two fillets pin cases moved), so it is narrowed to the triangle.

| Case | solidcore op | main | branch | Change |
|---|---|---|---|---|
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 5.45G | 187.33G | 181.49G | -3.1% |
| `1207-fillet-bar-top-edge-after-boss-arc-round#3` | 5.86G | 80.63G | 77.42G | -4.0% |

Of the crease block's 20% growth since SD4 was filed, the cause is not the net: it is SSI27-1 (PF700, scx-ssi `Survey::plan` halving every pair before the critical trial, 155.0G -> 198.1G at its merge), filed as SD288.

**Ideas left:** the rest of the first form's saving is in `feet_series`' own sums with exact zero series; taking it needs the decisions it moved understood first. `feet_series` solves the feet's coefficient `k` by running the whole system again to order `k + 1` (orders 2 to 6, then 6 again for the station), about 2.5 times the work of one system at full order; an incremental (relaxed) series would remove most of it, but it changes every enclosure's rounding. `decide` tries more spans that come out over than within (SD46's probe), and each try is a full certificate.

### Survey: a pair whose pieces meet is not halved (blend-series-cost-2 slice 1, 2026-12-06, SD288)

scx `area-blend-series-cost-2-1` against main 49431e48d, user-mode instructions on one pinned core, the whole difftest case (test profile). SSI27-1 (row PF700) halves every pair of the survey up to 64 times before the critical trial, so that pairs the trial cannot finish (a bent tube's walls) are dropped first; a crossing pair paid those tries and then its trial answered it anyway. `Survey::meet` now runs first: a Gauss-Newton descent on `S_A - S_B` from the pair's middles, which stops at a point of each piece within the coincidence of the other's (certified by interval jets). Every proof of apartness drops only pieces more than the coincidence apart in the reals, and some part of every halving holds both points, so such a pair can never be halved apart: its halving is skipped. No answer changes. On the crease block, of 2,790 pairs that reached the halving, 501 now meet (27,733 halving tries saved, about 55 each), 1,560 are halved apart as before (11,262 tries), and 729 are neither (41,321 tries: pieces about 1 mm long whose nearest points are 0.005 to 0.17 mm apart, which 64 parts do not prove; their trial answers them).

| Case | main | branch | Change |
|---|---|---|---|
| `every-block-cylinder-crease-top-edge-after-arc-round-r1` (fillets, whole case) | 182.68G | 166.19G | -9.0% |
| `1207-fillet-bar-top-edge-after-boss-arc-round*` (fillets, three cases) | 115.59G | 115.86G | +0.23% |
| `968-loft-hollow-elbow*` (booleans, two cases) | 12.641G | 12.732G | +0.72% |

The elbows' pairs are apart, so the descent finds no point and costs its few steps per pair before halving proves them (ssi units 6,588 -> 6,785 in `a_bent_tubes_walls_are_proved_apart_by_halving_before_the_trial`).

**Ideas left:** the 729 pairs neither met nor halved apart take more than half the halving tries left; halving them is wasted whenever their trial answers them, but which pairs those are is not known before the trial.

### An oblique skin within thousandths of the fold limit (PF4863, scx-paths sweep, 2026-12-16)

Resolved by `area-half-turn-1` (PF4864 and PF4863), against solidcore 45f4a1dfd5 and scx main
fd34ec727c. Counts are user-mode instructions on one pinned core, op only (the probe's own
setup subtracted), best of three. The scx probe ran in the dev profile (optimised, with debug
assertions on) and the pin's probe in release. The figures and the probes are in
docs/research/88, "PF4864 as built".

| case (cubic spans) | pin op | scx main | area-hairpin-refuse-1 | scx branch | branch / pin |
|---|---|---|---|---|---|
| hairpin rho 4, q 0.99, lean 50 | 1.06e9 built | 3.35e9 refused | 6.54e9 built | 1.41e9 built | 1.33 |
| ring 350, q 0.99, lean 50 | 1.56e9 built | 6.25e9 refused | 10.29e9 built | 2.78e9 built | 1.78 |

Three changes, in order of what they saved:

- **Quarter-turn rule** (`scx-make` `sweep/clear.rs`, PF4864): a certified rule for planar
  paths settles the self-clearance guard in 606 and 1,740 pairs, where it took 278K and 358K.
  `MOST_PAIRS` goes back to `1 << 15`.
- **No allocation in span evaluation** (`scx-paths` `space_path.rs`): `h_point` and the
  hodographs ran de Casteljau through a new `Vec` at each level. Placing the stations calls them
  about 600 times a station, through the arc-length inversion. They now work in place on a
  fixed array, with the same sums, so every result is bitwise the same. This saved 1.27e9 on the
  hairpin, and the probe's setup dropped from 0.16e9 to 0.06e9.
- **Coarse curvature search first** (`scx-paths` `bend.rs`): the fold check searched each span's
  greatest curvature to a quarter of the zone. A cubic quarter turn bending at 0.998 of the limit
  took 1,859 enclosures, because its curvature barely changes along it. A first search to
  `2^-13` of the limit is just as much a proof, and clears the span when its bound is under the
  limit. Only a span it does not clear is searched again to the fine gap. This saved 0.28e9 on
  the hairpin and 0.66e9 on the ring.

**Ideas left:** what remains is about half the curvature search and half the station placement.
`SpaceBezier::param_along` builds the length table again on every call, and bisects 60 times
where Newton's method would take about 5. Newton would move the stations by rounding, so it
was not done here.

### Survey: halving and the trial solve raced (survey-halving-cost-3 slice 1, 2026-12-06, SD288)

scx `area-survey-halving-cost-3-1` against main fccbb2f7e, user-mode instructions on one pinned core, the whole difftest case, built with debug assertions off. Where `Survey::meet`'s descent stops short of a meeting point, the pair no longer pays halving's 64 tries before the trial solve: `Survey::race` runs rounds of halving and of the trial solve, each on a budget doubling from 1 and each going on from where its last round stopped, and keeps whichever answers first (ruled 12-10, option (d)). The descent's stop reason could not choose the order: elbow and crease pairs stop alike (blend-series-cost-3, survey-halving-cost-2). "Trial first" is the order before SSI27-1 (PF700), measured on the same code with halving only after a trial that does not finish.

| Case | main | branch | Change | trial first |
|---|---|---|---|---|
| `every-block-cylinder-crease-top-edge-after-arc-round-r1` (fillets) | 202.85G | 177.89G | -12.3% | 177.50G |
| `report-peg-step-front-round-r2` (fillets) | 2.2992G | 2.3013G | +0.09% | 2.2436G |
| `round_runs_out_past_its_side_edge...#r0.42` (blend replay) | 2.5995G | 2.6101G | +0.41% | 2.5033G |
| `968-loft-hollow-elbow-60deg` (booleans) | 6.149G | 6.244G | +1.5% | 10.877G |
| `968-loft-hollow-elbow-90deg` (booleans) | 7.094G | 7.233G | +2.0% | 12.948G |

The crease block comes within 0.2% of the trial-first order, so the halving SSI27-1 added is gone from it; what stands between it and its 155.0G before SSI27-1 (test profile, an older main) is not this survey's order. The elbows keep PF700's gain (trial first is 1.74x and 1.79x the race); the bent tube's walls take 7,032 units (6,785 on main, 20,236 before PF700). What the others pay is the rounds that do not answer: a pair halving proves after a few parts first takes as many of the trial's boxes. Restarting each round instead (the ruling's first form) cost more: crease 178.73G, peg +3.5%, upright +6.8%, elbows +2.5% and +4.8%; with halving going on but the trial restarted, crease 178.25G, peg +1.4%, upright +3.0%, elbows +2.0% and +2.7%.

**Ideas left:** none in the order: the race is within 2% of main on the elbows and at the trial-first floor on the crease.

### A coil about a tilted post in contact (PF4304, scx-bodyq contact, 2026-12-15)

The scx and pin runs are on different machines, so the ratio is approximate.
- scx: `area-touch-coil-1` against main e01909b05f. User-mode instructions on one pinned core, least of 3, release test profile. Contact alone is the run less the run that stops before the call.
- solidcore: the pin's release probe, `Body::meets` on the same bodies, measured the same way.

Figures and cases: docs/research/88, "PF4304 as built".

| case | solidcore | scx main | scx | ratio |
|---|---|---|---|---|
| coil about a tilted axis (1, 2, 3), radius-2 post, apart | 1.32G | 159.0G | 5.08G | 3.9 |

The coaxial, across and touching cases are below the pin (0.10 to 0.44).

**Where the time goes:** the witnesses, about 321k units. Newton projections take about 150k, the line search's doubling about 160k, and its golden section the rest. With witnesses off, the branch and bound closes in 10k units, so the upper bound, not the lower, is what costs.

**Tried:**
- Gating the doubling like the golden section: halves the units, but the upper bound ends at 2.02 rather than 2.0.
- Skipping the face test for a foot in a cell proved inside: no change.

**Ideas left** (estimates):
- One witness a pair of faces rather than a pair of cells, re-run only when a cell's lower bound passes the best.
- A closed-form gap for a screw sweep's wall against a cylinder about another axis.

**Follow-up row:** to be numbered (asked at hand-back).

## Known, not accepted

Found by a survey of 40 costly cases on 2026-12-02, which found seven over the limit. Two were
fixed the same day (`4505-join-coil-through-cylinder-wall#6` and
`17167-cylinder-touching-a-torus-seam-r2-5#8`). These five were improved or looked at, and are still over it. The
ratios are the last ones recorded, for the operation alone. They have not been measured again since,
so later work may have changed them. The benchmarks will show where they stand.

| Case | Ratio in the survey | Last recorded | Research 88 |
|---|---|---|---|
| `cov-fillet-exact-cone-cylinder-sharing-a-ball-r1#3` | 66 | 42 | SD1b |
| `every-block-cylinder-crease-top-edge-after-arc-round-r1#3` | 220 | 29 | SD1b |
| `cov-fillet-exact-oblique-plane-cone-rim-r1-5#3` | 24 | 19 | SD1b |
| `1207-fillet-bar-top-edge-after-boss-arc-round-r0-5#3` | 25 | 9.6 | SD1b |
| `cone-side-broken-by-a-hole-shell-in-2-open-bottom` (offset) | 3.4 | 2.9 | SD3 |

For `every-block-cylinder-crease-top-edge-after-arc-round-r1#3`, about half the time left was in proving the blend's surface to
its tolerance, where solidcore samples it. PF755 step 2 is a cheaper proof.

Found on 2026-12-04 while measuring PF820. Instructions of the one blend call on one core. It was 163.8M (3.04) on
main 365ed9321, before the cheaper bracket of a rail's exit (research 88, PF819). The rest has not been profiled.

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| `report-chamfer-slanted-side-into-upright-corner#5` | 53.86M | 112.5M | 2.09 | PF903 |

Found on 2026-12-04 (PF123, slice 1). **The full check of twisted walls** does not finish. The body is a lofted ring
whose neighbouring walls are bent or twisted. It is not new: the solid loft of a square of side 10 to the same square
10 higher, turned by 0.35 rad, passes `Scope::Import` in 2.7 ms and had not finished `Scope::Full` after 40 s on main's
loft. The case below is the sheet from a square to its diamond. Times are of the check alone, in release.

| Case | solidcore | scx, `Import` | scx, `Full` | Follow-up |
|---|---|---|---|---|
| `a_sheet_to_a_turned_square_is_a_band` | 6.3 ms the first time, 0.5 ms after | 2 ms | over 40 s | PF945 |

- Where the time goes: `scx-check/src/cross.rs` asks for the whole intersection of two walls that share an edge. The
  general surface intersection (`NurbsSurface::taylor`, interval arithmetic, `scx_algo::krawczyk::contraction`) then
  subdivides along that edge, where the two touch everywhere.
- The solid lofts of research 88, "PF123 slice 2 as built", are the same: two rounded rectangles of other radii had not
  finished `Scope::Full` after 60 s.
- Fixed 12-05 (PF945, research 88 "PF945 as built"): at a crease whose pcurves are sides of the faces' boxes, a band
  along the edge on each face is proved to hold only the edge's own touch (`scx-check/src/cross/band.rs`), and only the
  rest is asked. The check alone, test profile, same machine:

| Case | before: time, work | after: time, work |
|---|---|---|
| `a_sheet_to_a_turned_square_is_a_band` | 17.2 s, 5.56M | 19 ms, 4227 |
| `a_sheet_through_closed_sections_is_a_band` | 41 s, 7.08M | 56 ms, 10196 |
| `closed_sections_are_turned_and_restarted` (the later square) | 40 s, 13.6M | 26 ms, 8946 |

- Left: where the two faces meet flat at the edge's ends (the halved zigzag of
  `open_sections_with_fewer_segments_are_halved`) no band is taken and the pair stays undecided; that test keeps
  `Scope::Import` (`UNBANDED`), as does the sheet through three rings of `sheets_through_circles_are_cones`, whose
  cones meet at a ring that is not a side of their boxes (15-50 s at `Scope::Full`). The other loft sheet tests that
  held to `Scope::Import` for this now use `Scope::Full`.

Found on 2026-12-04 (PF694, first part). **Two refused calls that now go further before they are refused.** Whole case,
user instructions, 536c5fb64 against 3c21b7cd3. Both are refused before and after. An edge that lies on a NURBS patch is
now answered, and the time goes to the certified searches after the old refusal. PF693 builds these calls and decides the
final figure.

| Case | Before | After | Alone in the difftest |
|---|---|---|---|
| `1140-loft-hollow-tube-bands-halved-and-joined` | 0.54G | 66.05G | 0.3 s to 10.3 s |
| `1140-hollow-lofted-tube-cut-in-half-and-joined` | 5.68G | 136.04G | 1.2 s to 23.4 s |

Found on 2026-12-04 while building PF907. Main refused this case. Instructions of the one call with the volume and area
of its result, on one core, on the branch from main 9eefedd00 (`scx-pin-record` with and without the recorded answer for
solidcore, the case's difftest run less an empty one for scx).

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| `5037-sweep-wall-round-rounded-rectangle-rim#6` | 4.026G | 11.358G | 2.82 | PF958 |

- Where the time went: 84% was in `scx-mass`, integrating the result's volume and area over its NURBS faces at 1e-8
  (`face.rs`, `kronrod.rs`). The rest, about 1.8G, is the Boolean and its checks. Solidcore's figure was not split.
- PF958 (2026-12-04): the volume and area calls on the result went from 10.49G to 1.14G, so the case is now about
  2.7G against solidcore's 4.0G. Most of it came from the bands of a face long in `v` (research 88, "PF958 as built").

Found on 2026-12-04 while building PF962. Main refused this call. Instructions of the four-edge chamfer up the front
of the stepped cove model, the cove one face (`scx-blend/tests/stepped_chamfers.rs`, `merged()`), the call alone, on
one core; solidcore's on its body of the same shape (research 88, "PF962 as built").

| Call | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| chamfer 1.0 | 306.5M | 609.6M | 1.99 | none yet |
| chamfer 0.5 | 336.9M | 467.3M | 1.39 | none needed |

- Where the time goes: not profiled. Main refused the call after 330.3M at 1.0.
- Tried: nothing.

Found on 2026-12-04 (PF693, the step). **A refused call that now goes further before it is refused.** Whole case,
user instructions (case-cost), 2c0cccc8a against main 569a02bad. Refused before and after. Two face pairs that meet
only at a corner are now answered as a touch (`Owed::BoundaryCurve`), so the Boolean goes on to pairs main never
reached. Follow-up: PF986.

| Case | Before | After | Ratio |
|---|---|---|---|
| `3604-cut-with-g2-swept-tool-along-projected-edge` | 19.0G | 180.0G | 9.47 |

- Where the time goes, timed per face pair with the step's two answers in: main refuses at the 11th pair. On the
  branch the step answers it and the 14th (64 ms each); the 15th pair, which main never reaches, takes 12.8 s in the
  certified search (`loops::Survey::plans`, its critical-point roots, `gap::pcurve_edge_gap`) and is answered; the
  17th is refused, then the step spends 0.98 s finding no answer for it.
- Ideas left: find why the 15th pair's critical-point survey costs 12.8 s; and make the step give up at once on a
  pair where no side of one patch runs along the other, before its search of the rest.

Found on 2026-12-04 while building Owed 99. Each spline edge on a NURBS or procedural face is now checked between its
samples (research 88, "Owed 99 as built"). In the Booleans corpus most of the new work is on given trim curves on
NURBS faces, which nothing bounded before. The corpus total went from 3254.1G to 3361.9G (1.033) and no row moved.
Each Booleans case was run before and after, one core, the process cost taken off; solidcore's is the call alone.

| Case | solidcore | scx before | scx after | Ratio after | Follow-up |
|---|---|---|---|---|---|
| `crashes/2992-join-disk-and-36-twisted-loft-blades#111` | 144.3G | 412.6G | 421.5G | 2.92 | PF988 |
| `sweeps/2005-closed-sweep-twisted-cut-inside-a-torus#6` | 11.8G | 5.0G | 13.1G | 1.11 | PF988 |
| `sweeps/3832-coil-cut-with-negative-pitch-inside-a-cylinder#6` | 12.3G | 0.66G | 1.23G | 0.10 | none needed |

- Where the time goes: in 2005, 16 given NURBS pcurves on NURBS faces are searched with `pcurve_edge_gap`. The
  extra work is spread out: the 15 largest increases make up half of the 108G, on lofts, sweeps and modelled threads.
  2992 was already 2.86 times solidcore before this change.
- Tried: nothing. A search can't be skipped up front: these are real spline edges with no other bound.

Found on 2026-12-04 (boolean port slice 1). **A refused case that now builds, far slower than solidcore.** The call
alone, user instructions, one core (pin-cost), solidcore at the current pin. The rim step now marches the curves from
the patch sides' starts (research 88, "boolean port slice 1 as built"), so the pair that refused is answered and the
cut builds. Follow-up: PF986.

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| `3604-cut-with-g2-swept-tool-along-projected-edge#6` | 6.8G | 238.2G | 35.2 | PF986 |

- Where the time goes: most of it was spent before this change too, when the call refused at 186.5G (whole case):
  the certified survey of the pairs the rim step is asked about (see the PF693 entry above, 12.8 s on one pair in
  `loops::Survey::plans`). The march from the starts and its certification add about 52G.
- Tried: nothing beyond the measurement; PF986 holds the survey's cost.

Found on 2026-12-05 (nurbs port slice 25), **deferred, not measured.** The skin's columns are each fitted on their own.
The pin's skin with end derivatives (`srf_adv::p5` `calc_matrix`, `skin_column`) factors the collocation matrix across
the sections once and solves every control column against it. scx's `scx_nurbs_surface::fit::interpolate_rows_on`
calls `scx_nurbs::fit::interpolate_on` for each column, which forms and solves the same matrix again. A loft has few
sections, so the matrix is small, and no case is known to be slow for this reason. The cheap fix is to factor once
per skin and reuse the factor, as the pin does. Post-parity; no row yet.

Found on 2026-12-05 (tess port slice 7), **deferred, not measured.** A size field's seeds are not laid at once. The
pin's `mesh_seeds` spaces a curved face's seed rows across (v) by the field and seeds a planar face from it; scx seeds
from the spec and lets the refinement rounds (up to 32 a face) meet a field that asks for much less. No caller of
`scx_tess::SizeField` exists outside scx-tess's own tests, in scx or in the pin's users, so no case is slower today.
Post-parity: PF565.

Found on 2026-12-05 (blend-removal port slice 19). **A refused case that now builds, far slower than solidcore.** The
op alone (the replay case with it, less without it), user instructions, one core, solidcore at the current pin. The
ring round on the B-spline extrusion (`wr605_ring_fillet_fixtures.rs` `nurb_fillet`, face 18) was refused
`PatchIntersectsFace` by the plan's box gate; with the ring's reach in pieces it builds and matches the pin. Follow-up:
row owed.

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| `wr605_ring_fillet_fixtures.rs::nurb_fillet_ring_fillet_removal_takes_material_away` | 0.067G | 2.206G | 33 | owed |

- Where the time goes: the build's certification of the extended B-spline geometry. `scx_surface::gap::compose`
  (`Node::judge`, `blossom`, `Scaled::times`), interval products, `Bernstein::mul_within`,
  `scx_nurbs_surface::enclose::piece_in` and `nurbs_invert::Piece::new` lead the profile. The reach pieces themselves
  are a small share (one patch box and four feet per patch). Before the change the refusal cost 0.194G.
- Tried: nothing beyond the measurement.
Found on 2026-12-05 (STEP assembly port slice 5). **Refused cases that now build, far slower than solidcore.** Test
binaries, one core, instructions:u, best of 3; solidcore at the current pin on another host. The pin's tests also
check the body and its mass properties, so the ratio is a floor. A full horn torus's meridian is now split at the
pinch pole (research 88, "STEP assembly port slice 5 as built"), so these build where they refused `pole_not_vertex`.
Follow-up: a PF row (asked of the coordinator).

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| full horn torus, meridian and parallel (scx 4 frames; pin the same 4 plus 2) | 25.9G | 1649G | 64 | PF row asked |
| full horn torus as a void in a cube | 3.6G | 414G | 115 | PF row asked |

- Where the time goes: the gaps step's certified edge-to-surface search beside the pinch pole
  (`scx_surface::gap::Series::jet`, interval `sin_cos` and products: about 90% of samples). The horn's tube runs
  through the pole, where the surface's jet bounds widen. The existing horn spike tests already pay this on main
  (`a_horn_torus_face_to_its_pole_is_the_spike_under_its_quarter_arc` 658G). With the parallel 0.14 rad from the
  pinch, or the slit alone closed by `torus_slit`, the search does not settle within the tests' budget (both tests
  stay ignored).
- Tried: nothing in the seam pass; the cost is in `scx_surface::gap`, outside this area.
- **Fixed (PF1152, STEP assembly port slice 10, 12-05).** The torus's distance is also taken through the
  curve's coordinates in a plane through the axis, smooth where a meridian meets it (research 88, "STEP assembly
  port slice 10 as built"). On one host: meridian and parallel 1621G -> 1.27G, void in a cube 407G -> 0.20G, the
  spike 646G -> 0.39G; all now below the pin. The two ignored tests build.

Found on 2026-12-06 (ssi49 port slice 1, PF1685). **Refused cases that now build, slower than solidcore.** A rod
whose end circle is a round thread's start rim, run into the thread (boolean54's G2). Op alone, one core,
instructions:u, best of 3, both kernels on one host (pin probe, rod along `+y`). Follow-up: an SD row (asked of the
coordinator).

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| union | 2.63G | 20.76G | 7.9 | SD row asked |
| rod less thread | 2.34G | 19.41G | 8.3 | SD row asked |
| thread less rod | 2.66G | 20.75G | 7.8 | SD row asked |

- Where the time goes: interval enclosures of the screw wall's net (`NurbsSurface::homogeneous` and `taylor`,
  `enclose::ders_basis`, interval products, `hull::blossoms`) from the cylinder x screw-wall SSI's certification and
  the gaps of the edges on the wall. The slice's own additions (the stretch node's bisection to the last bit,
  `sweep_rims`) add 0.04% (thread less rod: 20.744G before them, 20.752G after).
- Tried: nothing beyond the measurement.

Found on 2026-12-06 (offset-pf2 port slice 2, PF716). **Refused cases that now build, slower than solidcore.** A
sheet on a placed procedural offset (the offset trough of slice 1 turned in space), thickened 1. Op alone, one core,
instructions:u, best of 3, both kernels on one host (pin probe: the offset sheet transformed, then
`shell_brep_simple` with `create_offset_solid`). Follow-up: an SD row (asked of the coordinator).

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| placed offset trough thickened 1 | 14.1G | 425.7G | 30 | SD row asked |

- Where the time goes: the layers. `Surface::offset` folds an offset of an offset into one offset of the base only
  when the first is neither placed nor flipped (`folded`), so each layer of a placed offset is an offset of an offset,
  fitted through two levels of interval jets (`approximate::box_jet`, `procedural::base::base_eval`: about 90% of
  samples). The slice's own sweep on the fitted net is a small share. The unplaced case folds and costs 0.236G
  (0.024x the pin).
- Tried: nothing beyond the measurement. A fix: fold a rigid placement too (`place(B + d1 N) + d2 N' =
  place(B + (d1 ± d2) N)`, the sign the map's orientation), the nets mapped as `Offset::transformed` does.
Found on 2026-12-06 (offset-spheroid1 slice 1, PF1737). **Refused cases that now build, slower than solidcore.** A
bore of radius 3 through a spheroid (semi-axes 5 and 4), grown with rounded joins (`offset_faces(.., Join::Round)`
on both faces; the pin's `offset_solid(.., round)`). Op alone, one core, instructions:u, best of 3, both kernels on
one host (pin probe, the same ring revolved from a rational quadratic ellipse arc). Main refused it
(`offset_unsupported_kind`, 1.9M). Follow-up: an SD row (asked of the coordinator).

| Case | solidcore | scx | Ratio | Follow-up |
|---|---|---|---|---|
| grown 1 | 2.31G | 29.91G | 12.9 | SD row asked |
| grown 2 | 2.35G | 32.16G | 13.7 | SD row asked |
| grown 2.9 | 4.20G | 39.98G | 9.5 | SD row asked |

- Where the time goes (grown 1, stage timers, one run): the spheroid face's offset, the certified fit of its offset
  meridian (`scx_surface::offset_revolved`, interval products and `Bernstein2::mul_within`), about 40-70% of the
  op; the rolling-ball tubes on the offset net about 15%; the executive's gate on the result about 30%. The pin
  offsets the same face as a revolution of its offset generator (`SurfOfRevolution::create_offset_surface`)
  without a certificate.
- Tried: nothing beyond the measurement; the fit is scx-surface's shared revolved offset (CO22), outside this row.

### A held network at a tangent strength over circular-arc cross curves (SD150, scx-surfacing bridge, 2026-12-06)

scx `area-network1-1` against solidcore 303f928276: user-mode instructions on one pinned core, best of 3, the op alone (`boundary_surface` with it run less without; the pin's `network_surface` in a probe with the same curves and a cylinder `CrossFace`, fit 1e-5, cross 1e-3).

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| quarter cylinder r10 held G2, arcs 0.6 rad, σ 0.5, 1.3 and 2 (three builds) | 161.1M | 2.071G | 12.9 |
| two held plane edges at σ 3, cross lines moved onto their crossings (PF1823) | 48.1M | 47.0M | 0.98 |

Main refused the first case (`PastTolerance`) at 2.538G, so the branch costs less than main (-18%).

**Where the time goes** (perf, one run): `SpanCertificate::bound` on the cross arcs, about 64%. The curves are refitted at a strength (the placement bends), and the certificate halves each piece between the refit's nodes until the linear correspondence is within the zone: about four halvings a piece at 32 samples a span, each with a Newton foot. The fold check (`folds::check_folds`, σ 1.3 and 2, both surfaces' Bézier patches) takes about 26%. The pin fits by sampled checks and pays for neither proof.

**Ideas left** (estimates): (1) give the certificate nodes along the strand's own placement inside each piece (the map is known), not only by Newton feet: it would remove most of the halvings, perhaps half the op; (2) fewer refit knots along a family whose placement stays linear (its rows are lines here), which shrinks the fold check's patch count.

### Rounds that run out where their supports turn tangent (SD177, scx-blend trace, 2026-12-07)

scx `area-ledger-blend-26-1` against solidcore 303f928276: user-mode instructions on one pinned core, best of 3, the op alone (the round run less the body only opened; the pin's `fillet_edges` in a probe on the same `.smb`, r 0.5). Row PF1924, pin #24894.

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| brepForFillet2 edge 5, r0.5 | 7.18G | 243.9G | 34.0 |
| brepForFillet2 edge 7, r0.5 | 5.55G | 173.9G | 31.3 |

Main refused both in the trace. Built cases that now take the changed paths, the same outcomes, user-mode instructions of the whole case (every call, records read included; scx main against this branch, best of 3, one pinned core). Two paths are new. (a) A first span toward a vanishing end whose bound passes its own reach is cut by the aim. (c) A first span refused `NoSeries` at the least step is halved:

| Case | Path | main | branch | Ratio |
|---|---|---|---|---|
| `report-peg-concave-round-r3-then-front-round-r1-5` | (a) | 23.59G | 23.67G | 1.003 |
| `report-peg-concave-round-then-front-round-r2` | (a) | 29.00G | 29.09G | 1.003 |
| `t_fillets::the_peg_s_rounds_in_turn_run_on_over_a_fitted_end_arc` | (a) | 83.44G | 83.61G | 1.002 |
| `report-round-branch-tube-under-flange-ledge` | (c) | 45.42G | 47.84G | 1.053 |
| `t_fillets::deviation::a_round_flat_on_the_plane_beside_its_knife_edge_is_meshed_again` | (c) | 37.17G | 39.58G | 1.065 |
| `pt-62d2bfdbe5ba0d1b` (12 edges) | (c) | 92.09G | 101.90G | 1.107 |

(c)'s cost is the halved first spans and the finer steps after them.

**Where the time goes** (perf, edge 7): the blend net's series certification (`scx_surface::blend::net::ser`, its products and sums) about 70%, NURBS support enclosures about 10%. The march takes 8535 spans on edge 5 (477 back, 8058 on toward the vanishing end) and 4575 on edge 7, its steps shrinking toward the end where the supports turn tangent; the net is certified span by span.

**Ideas left:** (1) try the closing piece (`tangent_close`) earlier, from the span bound's growth, so the march stops well short of the end; (2) a net over fewer, longer pieces of the march where the rails stay smooth.

### A front round wider than the strip before a groove (SD196, scx-blend crease trim, 2026-12-06)

scx `area-ledger-blend65-1` against solidcore 303f928276: user-mode instructions on one pinned core, best of 3, the op alone (the blend run less the body only built; the pin's `blend(Round, Corners::Filled)` in a probe on the same part). Row PF2007: a plate 40 x 20 x 3 (vertical corners r 4) less a groove `-10 <= x <= 10`, `1 <= y <= 3`, `z >= 1`; its front top edge rounded, alone or with the back top edge at r 0.5 (`groove_overflow`).

| Case | solidcore | scx | Ratio |
|---|---|---|---|
| front r1.2 | 0.264G | 0.933G | 3.53 |
| front r1.2, back r0.5 | 0.818G | 2.040G | 2.49 |
| front r1.5 | 0.277G | 0.891G | 3.22 |
| front r1.5, back r0.5 | 0.846G | 1.998G | 2.36 |
| front r2.5 | 0.785G | 0.850G | 1.08 |
| front r2.5, back r0.5 | 1.349G | 1.956G | 1.45 |

Main refused all six after the same Boolean (`ran_past` reads the Boolean's changes), so the fix adds no work: the built cost is main's refused cost.

**Where the time goes** (perf, front r1.2): the crease region's Boolean, `B \ W` with `W` run on past both ends through the corner cylinders: interval NURBS evaluation in its certified curve hulls (`scx_curve::hull`, `Ivl` products) over half the op.

**Ideas left:** a run-on cut nearer the body (the cut past the body's box makes `W` long and its meetings with the corner cylinders long curves), not measured.

### A wrapped slot chamfered as deep as the slot (PF4220, scx-blend, 2026-12-06)

The scx and pin runs are on different machines, so the ratio is approximate.
- scx: `area-emboss-loop-1`, user-mode instructions on one pinned core, best of 3, release. The op alone is the chamfer run less the run that stops after the pocket and its floor edges.
- solidcore 22ba5d37ce: the engine's `solid.chamfer` on the same sketch (`solid.emboss`, deboss 0.2), measured the same way on another machine. It is the command, so it holds a little more than the op.

| Case | solidcore | scx main | scx | Ratio |
|---|---|---|---|---|
| chamfer 0.2 on the stadium slot's floor (cylinder r 22) | 11.81G built | 38.78G refused `Loop` | 32.70G built | 2.77 |

The fix adds no work: the built cost is below main's refusal.

**Where the time goes** (perf, scx): the round ends' blend nets on the wrapped (InVolume) walls. Over half the samples are series and interval products (`scx_surface::blend::net::ser`, `procedural::dual`, `Ivl` products), the certificate of the nets over the wall's procedural jets.

**Ideas left:** none tried.
