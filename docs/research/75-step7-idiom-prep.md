# 75 - Step 7: the idiom hunt ahead of the full Boolean, make, deform and repair

Written for solidcorex, 2026-11-28. Step 7 of 01 §10.2 is layers 7 and 8:

- `scx-boolean` in full (beyond the analytic slice of step 4);
- `scx-deform`;
- `scx-make` in full;
- `scx-repair`.

It is done when the Boolean suite passes, the Boolean algebra properties hold, and the difftest
judges every step-7 operation by outcome.

This note does for step 7 what 72 did for step 4 and 74 did for step 6. Steps 5, 6 and 7 overlap,
so every task below names the step-5 and step-6 rows it waits on, and a task that waits on nothing
can start now. For each crate the note gives:

1. what the pin does, its size, and who calls it;
2. the algorithms and the lessons the pin records;
3. the idiom hazards, with file and line;
4. which tests assert truth and which only assert the pin's output;
5. the performance traps;
6. the geometry it needs, and what can be built now on analytic geometry;
7. the proposed Rust shape.

§1.3 is the capability ledger. §7 is the task table and §7.1 the graph. §8 gives the truth tests per
task. §9 holds the open questions, §10 the case against this plan, §11 the proposed 04 rows.

- **Labels** (as in 57, 63, 72 and 74):
  - READ: read from the pin's code or docs.
  - MEASURED: counted here; the method is given.
  - JUDGED: a design judgement.
- **Pin paths.** `K/` is the pin kernel's `src/`, `O/` is `solidcore-ops/src/`. `B/` is
  `K/boolean/`, `TI/` is `B/topology_intersector/`, `PT/` is `K/topology/proto_topology/`,
  `PC/` is `K/primitive/primitive_creation/`. `A/` is the app's
  `crates/kernel/src/` in the pin's repository (the SolidCraft kernel crate that calls ops). Line
  numbers are at the pin commit of 63.
- **Nothing here was built or run on the pin.** It was read with grep, sed and wc only.

## 0. How the counts were made (MEASURED)

- Lines are `wc -l` per file, tests included. "Non-test" means above the file's `#[cfg(test)]`.
- A **swallow** is a non-test `.ok()`, `unwrap_or*`, `Err(_) =>` or `let _ =`, plus the pin's named
  status-ignoring helpers (`ignored`, `ignore_soft`, `ignore_failure`, `ignore_status`,
  `status_free`). Each was counted by grep and read where it is listed by line.
- A **literal** is a float literal below 1e-2 in non-test code.
- "Truth test" means the assertion is a closed form, an algebraic property, an independent oracle or
  a stated invariant. "Pin-output test" means counts, kinds, goldens or layout compared with the pin
  itself.

| Area | Pin files | Lines | Non-test swallows | Unit tests | Integration tests |
|---|---|---|---|---|---|
| Boolean (beyond the slice) | `B/` (33,434), `PT/` (20,024), `K/topology/brep/{cutting, planar_section}.rs` (2,028), `O/{boolean, split, trim}.rs` (2,639) | ~58,100 | ~240 (arena_pair 55, TI p1 30, imprint_ends 23) | ~250 | `O/../tests/boolean.rs` 78, `boolean_api.rs` 29, trim 17, split 19, kernel_cases 269 entries |
| Make: revolve, sweeps, prisms | `K/sweep/` (26,303 with loft), `PC/` (17,390; all of `K/primitive/` is 20,700), `K/prism/{extrude, sheet}.rs` (662 of the module's 19,613, of which 12,142 are in non-test files), `O/{sweep, prism}.rs` and helpers | ~44,400 | ~140 plus 28 `ignored` | ~280 | ops sweep 37 plus a 26-case closed-form table, prism 35, kernel sweep suite ~140 |
| Make: loft, skins, patches | `loft_sections`, `loft_rails`, `warp`, `skin_*`, `section_blend`, `K/nurbs/{certificate, gordon, n_sided}.rs`, `sheet.rs`, `O/{surface, blend_surface, network}.rs` | ~17,400 | ~60 | ~120 | loft_rails 13, section_blend 9, two rails 4, skin 11, section orders 23 |
| Deform | `K/surface/{b_spline_volume*, bend, twist, unbend, srf_in_volume}`, `K/surface/volume/`, `K/curve/crv_in_volume.rs` | 15,351 | ~100 | 85 | none |
| Repair | `K/heal/` (23,663), `O/heal.rs` (329); in the app `A/{repair, heal, fill, delete_face, tolerance_heal}.rs` (708, 207, 1,675, 1,283, 372) | 28,237 | ~70 | 66 | ops heal 18 |

## 1. Shapes common to step 7, and the rulings

### 1.1 What the pin does on every path (READ)

- **Retry on failure.** One ops entry retries: `union_copies` (`O/boolean.rs:183-226`) retries a
  union that fails in the radial sector search with the operands swapped under
  `Contract::Proved`, then with `rebuild_native` operands. `boolean` and `boolean_with`
  (:151, :160) do not retry, but every app union goes through `union_copies` (the app's
  `crates/smlib/src/core/boolean.rs:51`), so every union the app makes can take the retry. The
  kernel's `glue_all_or_none` (`B/api_brep.rs:433`) restores a snapshot and goes on unglued.
  `classify_remaining` (`B/merge/p4.rs:1397`) casts a ray at fractions 0.45678 and 0.456789 along an
  edge and moves to the next edge when that fails (:1481, :1483). The curve sweep drops the exact
  procedural definition with `.ok()` and fits one instead (`PC/p3/construct.rs:991, :1000`).
  `planar_sides` falls back to the skin on any error (`O/sweep.rs:1225-1314`).
- **Build in NURBS, then recognise.** Every revolve edge builds the B-spline surface of revolution
  first (`K/sweep/rotational_sweep_geometry.rs:867, :925`), then accepts the analytic candidate only
  if 16 sampled side lengths agree within 1e-3 relative (`analytic_revolution.rs:172`). The linear
  sweep builds a NURBS extrusion and recognises a plane or cylinder
  (`trans_sweep_geometry.rs:302-307`). Flat skin walls are found after the B-spline is built
  (`skin_flat_walls.rs:36`, WR-782).
- **Tolerance ladders.** The Boolean widens by 10, 4, 1.25 and 5 times a tolerance at
  `B/merge/p2.rs:1717`, `PT/p2.rs:3707`, `PT/p1/proto.rs:2911` and `proto.rs:40` (ED_TOL_FACTOR),
  with CBI_FUDGE 10 and LOCAL_TOLERANCE_RATIO 1000 in `PT/p3.rs:947, :2443`. `matched_tolerances`
  (`B/operand_tolerances.rs:57`, #3292) copies the coarse operand and checks it at Level2. The SMLib
  healer resets every tolerance from a model-size bucket (`K/heal/heal_data/p2.rs:3035-3058`) and
  grows edge tolerances to `gap_gain * gap` (:3138).
- **Global mode flags.** `set_doing_boolean` is saved and restored by hand at 13 sites
  (`K/sweep/topology_sweep/engine.rs:937-956`) and in the skin (`PC/p2/skin.rs:277-302`), where
  `set_editing(brep, true)` is never unset (:323). The app's heal holds a `static AtomicBool` and a
  `thread_local` (`A/tolerance_heal.rs:31-37`, outside the kernel), switched by the global
  `set_heals_tolerance_defects` (re-exported at `A/lib.rs:623`; the review cited :621, which is
  the `heal_tolerance_defects` re-export two lines above).
- **Positional bools and integer modes.** `MergeOptions::new(false, true, false, false, true)`
  (`O/boolean.rs:425`); `TopologyIntersector`'s ten bools and a `u64` lamina mode
  (`TI/p1.rs:1221-1230`); `cap_ends: i32` with four meanings (`K/sweep/api_brep.rs:280`); 22
  `which: i32` parameters in `proto.rs`; `HealerOpType` compared by `code()`.
- **Out-parameters for the faces made.** `create_curve_sweep` fills three `&mut Vec<FaceId>`
  (`construct.rs:826`), the skin four (`skin.rs:123-135`), and `ruled_surface_from_offset` four,
  including `missing_faces: &mut bool` (`PC/p3/ruled.rs:69`).
- **Reads through `&mut`.** `SweepAccess`'s reads take `&mut self` (`access.rs:207, 442, 446, 518,
  522, 526`); `gap.rs:1047, 1189` take `&mut Brep` to read gaps; `sheet.rs:149, 172` likewise;
  `classification.rs:130` copies the whole B-rep per vertex-face gap query.
- **Caps instead of budgets.** MAX_CELLS 4e6 (loft pairing), MAX_HALVINGS 12 and MAX_SEGMENTS
  65536 (loft certificate), DEFAULT_MAX_WIRES 257, MAX_SHRINK 20000 (screw), repetitions 4096
  (whole-body sweep), ten mark and repair passes in `manifold_boolean` (`p4.rs:1030, :2046`),
  1<<16 face and edge lists.

### 1.2 Rulings for step 7 (JUDGED)

These apply the house style of 04 row 107 and 01 §5 to what §1.1 found. Each is argued where the
crate section applies it, and the contested ones are in §9.

- **R1. One Boolean core.** Every Boolean-family entry (two-operand, n-ary, imprint, split, section,
  trim, interference, intersection) is a selection or a truncation of one pipeline: pairs,
  interferences, merged points, face-face, imprint, classify, build (BO1-BO4). The cellular merge
  is that pipeline over n operands without the final selection (04 row 16). No entry has its own
  intersector.
- **R2. No retry, no operand swap, no rebuild.** A failure is a typed cause the caller sees. The
  pin's one retry (`union_copies`, §1.1) exists because its radial sector search at a shared edge
  depends on operand order; scx's ordering of faces about a shared edge is a function of the
  geometry alone (BO12's proof covers it), so the union is right on its first run or
  `Unsupported` with the cause named. The result must not depend on operand order beyond the
  stated rule (`a`'s ids are kept); BO10 tests it, including the #20408 collars in both orders.
- **R3. No tolerance ladders.** Coincidence is `max(res, acc₁, acc₂)` (09 §4) everywhere in step 7.
  None of the pin's factors (10, 4, 1.25, 5, 100, 1000) is ported. A stage that needs room proves a
  bound and records the accuracy it reached (a `Raise`), never widens a test.
- **R4. Build exactly, never build-then-recognise.** Make constructs the analytic kind directly
  from the profile when one exists (as MK3 does for extrude): a line revolved is a plane, cylinder
  or cone; an arc revolved is a sphere or torus. Where no analytic kind exists the surface is the
  step-5 procedural kind (revolution, extrusion, sweep), whose evaluation is exact. A NURBS fit is
  built only where the operation is a fit (loft, skin, Coons, Gordon), and then with a certificate.
- **R5. Choose before building, not after failing.** Where the pin catches an error and builds
  another way, scx decides by a predicate on the input first (a path of lines and arcs takes the
  exact construction; anything else takes the general one). Both branches must be correct;
  neither is a fallback for the other's bugs.
- **R6. Caps become budget; certificates get a fixed budget.** Every loop the pin caps charges the
  operation's `Budget` and polls `Stop`. A certificate's halving limit is a fixed per-operation
  amount (01 §5.2) that yields `Unproven` with its bound, never a refusal and never a size taken
  from the remaining budget.
- **R7. `Made<R>` and `Done<C>` carry what the out-params carried.** Constructors return
  `Made<R> { body, faces: R }` with a typed face record per construction (`ExtrudeFaces` is the
  model). Operations return `Done<C> { body, changes, report }`; lineage is `Changes`.
- **R8. No global modes.** `set_doing_boolean`, `set_editing`, `set_make_analytics` and the app's
  static have no counterpart. A behaviour that changes the answer is a typed option on the call
  (01 §7.2), part of every memo key it feeds.
- **R9. Reads are `&Brep`.** No read takes `&mut`. Cached data (box trees, boundary trees) is filled
  by `scx-brep` on first read and charged the same whether warm or cold (01 §6.3).
- **R10. Sampled acceptance becomes a proof or a typed answer.** The pin's 16-sample revolve test,
  6×6 deform exactness grid, 5×5 fold grid on Coons sheets and 20-sample gap peaks are replaced by
  construction (R4) or by a certified bound (the loft and Gordon certificates, SU6's gaps). Where
  no proof exists the answer is `Unproven` with a bound, as for the fold check (Q9).

### 1.3 Capability ledger (READ the pin's pub items and ops entries; JUDGED homes)

"Row" is the task in §7 or an existing row. "Not ported" means the capability is a workaround that
the rulings remove, with the reason.

| Pin capability | Called from ops | scx home | Row or replacement |
|---|---|---|---|
| `boolean`, `boolean_union/difference/intersection` (`B/api_brep.rs:687-722`) | yes | `scx_boolean::boolean` | BO1-BO9 (built); NURBS faces BO23 |
| `boolean_with(.., Contract)` (`O/boolean.rs:160`; `Contract` at `O/body.rs:645`) | yes | no mode: `boolean` always gives what `Contract::Proved` gives (§2.6) | BO10b |
| empty-result refutation (`Witnesses::refute`, `O/boolean.rs:281`; `Error::EmptyRefuted`) | yes | a postcondition of every `boolean` with an empty result (§2.6) | BO10b |
| `boolean_with_options(Imprint)` (:785) | `O/boolean.rs:400` (returns `(Body, bool)`), `trim.rs:311` | `scx_boolean::imprint`; the bool is whether `Done.changes` is empty | BO13 |
| `split_face_by_curves` (`O/trim.rs:237`): curves on one face, the regions returned for picking | yes | `scx_boolean::imprint_curves` | BO13b |
| `trim_by_dropped_curves` (`O/trim.rs:438`): curves dropped onto faces, regions kept by points | yes | `scx_surface` drop (SF1), then `imprint_curves` and `keep` by points | BO16b |
| `boolean_with_options(Slice)` | `O/split.rs:368` | `scx_boolean::split` | BO15 |
| `split_faces` (`O/split.rs:282`): faces cut by several tools in turn, `Error::ToolStopsShort` | yes | `scx_boolean::split_faces` (one pass over all tools) | BO15b |
| `split_body_by_sheet` (`O/split.rs:506`): sides named by one sheet face's normal | yes | `split` with `Tool::Sheet { sheet, facing }` | BO15 |
| `boolean_with_curves` (:804) | `trim.rs:311` | `Done` of `imprint` carries the section edges in `changes` | BO13 |
| `union_all` (`O/boolean.rs:310`) | yes | `scx_boolean::boolean_all` | BO11, then BO12 |
| `merge_breps`, `boolean_lists`, `boolean_trees`, `non_manifold_boolean` | no | `scx_boolean::merge` (cellular) | BO12 |
| `piecewise_merge` (kernel sweep and offset only) | no | `merge` plus `select` | BO12; callers in MK8 and step 8 |
| `boolean_merge` (stitch, measure in ops) | yes | `merge` plus `select(Union)`; measure's uses move to bodyq | BO12 |
| `boolean_2d` (:902; `O/prism.rs:82`) | yes | `scx_boolean::planar` | BO17 |
| `split_body` (`O/split.rs:423`, two Booleans on copies) | yes | `split` returns both sides from one pass | BO15 |
| `trim_sheet` (`O/trim.rs:276`): regions kept by the points nearest them | yes | `scx_boolean::trim` with `keep: &[Point3]` | BO16 |
| `remove_faces`, `remove_feature_with_crossing_patches`, `remove_round_junction`, `remove_ring_groove` (`O/trim.rs:767, :656, :670, :821`) | yes | `scx-local` (step 8, defeature) | step 8 |
| `project_curves`, `face_section`, `drop_curves` (`O/sweep.rs:2039, :2097, :2167`) | yes | projection and drop in `scx-surface` (SF1); `face_section` is `section` scoped to a face | SF1, BO14 |
| `PlaneCutter`, `cut`, `do_cut` (`K/topology/brep/cutting.rs`) | no | `section` by plane | BO14 |
| `create_planar_section_curves`, `face_plane_section_curves` (`planar_section.rs`) | sweep only | `section` returning curves | BO14 |
| face/face and body/body intersection | no ops API | `scx_boolean::intersect` | BO18 |
| interference | none in the pin | `scx_boolean::interference` | BO19 |
| same-body refusal (`ptr::eq`, `split.rs:510`) | yes | the same-body shortcut | BO20 |
| caller-stated incidences | none in the pin | `boolean_given` and `Incidences` | BO21 |
| tangent patches (`resolve_tangent_patches`, `p4.rs:509`, #17118) | inside | stated facts, closed form, then tracing | BO22 |
| `matched_tolerances` (`operand_tolerances.rs`) | yes | not ported: coincidence rule (R3; 01 §1.3) | — |
| `glue_self_touching_edges` (WR-754) | inside | not ported as a pass: a body that needs it fails `finish` | — |
| `union_copies` retries | yes | not ported (R2) | — |
| `temporary_brep_transform` origin shift (`p1.rs:1369`) | inside | not ported: scx's evaluation is exact or certified at any origin; BO10 tests a far-origin recipe | — |
| `extrude`, `create_linear_sweep` | `O/sweep.rs:815` | `scx_make::extrude` | MK3 (built); draft walls step 8 taper |
| `revolve` (`directed.rs:61`, `PC/p3/sweeps.rs:474, :618`) | `O/sweep.rs:876` | `scx_make::revolve` | MK4 (analytic), MK4b (procedural) |
| `sweep_along_segments`, `cornered_sweep` | `O/sweep.rs:1011` | `scx_make::sweep` on line and arc paths | MK5 |
| `create_curve_sweep_with_placements` | `O/sweep.rs:1069` | `scx_make::sweep` general path | MK7b |
| `stations`, `fractions` (rotation-minimising frames) | `controlled.rs` | `scx_make::frames` | MK7a |
| `screw_sweep*`, with the radial law (`O/sweep.rs:1824-1871`) and joined walls (`Walls::Joined`, `K/sweep/screw.rs:53`, the app's `join_spline_walls`) | `O/sweep.rs:1831, :1903` | `scx_make::screw` with `Screw { law, walls }` | MK6 |
| `SweepControl` twist, end scale, one or two rails (`A/sweep_path.rs:46-68`) | app | `scx_make::sweep`'s `PathFrame` | MK7b |
| `sweep_whole` (whole-body sweep by silhouette, `engine.rs:1171`) | through `screw_sweep_with_body`, member | `scx_make::sweep_solid` | MK8 |
| `create_sweep_along_planar_path` (`PC/p2/planar_path.rs`) | no | `sweep` on a planar path (MK5) | MK5 (no Boolean needed) |
| `radial_sweep` (`local_operation.rs:404`) | through local ops | `scx_make::radial` | MK13 |
| `extrude_region`, `sheet_regions` (`K/prism/`) | `O/prism.rs:184, :231` | `scx_make::prism`, `scx_make::sheet` | MK14 |
| `face_on`, `sheet_on`, `create_planar_faces` (`sheet.rs`, `api_trim_ops.rs:242`) | `O/prism.rs:123` | `scx_make::face` | MK15 |
| `match_loft_sections` | `O/sweep.rs:1133` | `scx_make::loft::pair` | MK9 |
| `loft`, `loft_sheet`, `loft_to_point*`, `skin_with_ends`, `sweep_stations` | `O/sweep.rs` | `scx_make::loft` | MK10 |
| `loft_rails`, `sweep_two_rails`, warp | `railed.rs`, `birail.rs` | `scx_make::loft` with rails | MK10b |
| loft certificate (`K/nurbs/certificate.rs`) | `O/curve_knots.rs:53` | `scx_make::certificate` (01 §1.3) | MK10 |
| Coons (`sheet.rs:469`), `n_sided`, `gordon` | `O/surface.rs:251, :285`; `network.rs` | `scx_surface::{coons, n_sided, gordon}` (01 §1.3), faces by `scx_make::face` | MK11 |
| `ruled` (`O/surface.rs:340`), `reverse_sheet` (:366) | yes | `scx_make::ruled`; `reverse` as a Draft method | MK17 |
| `section_blend`, `section_blend_surface` | `railed.rs`, `blend_surface.rs:168` | `scx_make::blend` | MK12 |
| `blend_edges`, `fillet_sheets`, `fillet_crossing` (`O/blend_surface.rs`) | yes | `scx_make::blend` on SSI | MK12b |
| `ruled_surface_from_offset` (taper only) | no | step 8 taper | — |
| `create_taper_extrude*`, `taper_walls` | through extrude | step 8 taper | — |
| `BendVolume`, `TwistVolume`, `UnbendVolume`, `SrfInVolume`, `CrvInVolume` | none | volume maps in step 5; `scx_deform::deform` | DF1-DF3 |
| `BSplineVolume` (a stub upstream: always `SM_ERR`) | none | not ported until a caller exists | Q6 |
| `heal_short_edges_and_slivers` (`tolerance_defects.rs:1221`) | `O/heal.rs:183` | `scx_repair::heal` | RP1-RP4 |
| Repair Part step 1: rebuild a face SMLib refuses as its analytic surface (`A/repair.rs:11-14`) | app | `scx_repair::rebuild_analytic` | RP7 |
| Repair Part step 2: sew free edges within a gap (`A/repair.rs:15-18`, `stitch_no_worse` at :246) | app | `scx_repair::sew` over `scx-stitch` | RP5 |
| Repair Part step 3: patch free-edge holes, planar or G1 (`A/repair.rs:19-21`, `patch_holes` :582, `A/fill.rs:100` `patch_edges_with`) | app | `scx_repair::patch_holes` over MK11 | RP6 |
| `RepairOptions { gap, patch_holes, heal_first }` (`A/repair.rs:51`) | app | separate entries and an ordered `&[Step]` list (§6.5) | RP8 |
| faces on one surface and edges on one curve merged (`A/heal.rs`) | app, after operations | `scx-brep` Draft methods, called by the Boolean's build stage and by repair | BR11 |
| delete face with heal (`A/delete_face.rs`) | app | `scx-local` (step 8) | step 8 |
| SMLib healer (`heal_data/`, `gap.rs`, `face_props.rs`) | `heal_made` (`K/topology/brep/p10.rs:546`) on untrusted records, from `solidcore-convert/src/brep.rs:317` | not ported: it widens tolerances (R3); counted first (RP0) | RP0, Q7 |

## 2. `scx-boolean`: beyond the analytic slice

### 2.1 What the pin does (READ)

**Size and entries.** `B/` is 33,434 lines: `topology_intersector/` (p1 6,650, p2 3,589, p3 2,142,
curved_strip 2,078, coincident_strip 1,112, duplicate_edge_run 362), `merge/` (p4 3,000 with
kernel_adapter 2,548 and arena_pair 2,448, p2 2,483, p1 2,124, p3 1,950, p5 799) and `api_brep.rs`
1,636. The proto topology it builds on is another 20,024 (`PT/p2.rs` 6,958, `p1/proto.rs` 5,187,
`p3.rs` 3,873, `p2/imprint_ends.rs` 1,522). The ops entries are `O/boolean.rs` 557, `O/split.rs`
553 and `O/trim.rs` 892.

The ops layer calls `boolean` and `boolean_with` (`O/boolean.rs:151, :160`), `union_all` (:310,
pairwise level by level; the only n-ary entry), `boolean2d` (:361), `imprint` (:400), `slice` and
`split_body` (`O/split.rs:368, :423`), `cut_face`, and `trim_sheet` (`O/trim.rs:276`).
`boolean_merge` is also called by ops stitch (:476) and measure (:3076, :3314, :3377, :3611).
`piecewise_merge`, `boolean_lists`, `boolean_trees`, `non_manifold_boolean`, `merge_breps` and
the plane cutter have no ops caller.

**The ops pipeline** (`O/boolean.rs`):

1. `matched_tolerances` (`operand_tolerances.rs:57`, #3292): a trial copy of the coarser operand
   and a Level2 check, FEATURE_MARGIN 0.25 (:22).
2. `Witnesses::of` copies the other operand (:276).
3. `sm::boolean`, then `update_tolerances_after_boolean`.
4. An empty result is checked against vertex locations (`refute`, :281).
5. In `union_copies` only (:183-226): on a radial-sector failure (:231), retry with the operands
   swapped under `Contract::Proved` (:204-215), then with `rebuild_native` operands (:216-226).
   `boolean` and `boolean_with` run once; every app union calls `union_copies`. Its regression
   is `tests/boolean.rs:50-75`, the #20408 collars: two swept parts whose coaxial 1.3 mm collars
   overlap over 2 mm, joined to the sum of the volumes less π·1.3²·2.

**The kernel** (`merge_boolean_by`, `api_brep.rs` near :606) glues self-touching edges first
(WR-754), then runs `manifold_boolean` (`p4.rs:2257`) when both operands are manifold solids and
`non_manifold_boolean` otherwise. `manifold_boolean`: intersect, insert and relate (`TI/p2.rs:1386`),
then `mark_common` (up to ten passes, :1030), coincidence repair (ten attempts, :2046),
`classify_edge_faces`, `classify_remaining` by ray (:1397), delete faces, post-process.
`intersect_topology` (`TI/p2.rs:1530`) pairs faces by a spatial index (WR-527, #1526), checks
surface coincidence, crossings inside coincident pairs (#15718, #1794, #16146), intersects face
pairs (`TI/p1.rs:924`), probes curved strips (#18166) and drops duplicate edge runs (WR-647).

**Recorded lessons** are dense: 48 issue references in `PT/p2.rs`, 32 in `proto.rs` and `PT/p3.rs`,
28 in `TI/p2.rs`. The ones step 7 must answer:

- #372 (`p3.rs:1402`): a failed imprint leaves the operands half edited. scx's operands are `&Brep`,
  so this cannot happen.
- #17118, #16937 (`set_relationships`, `resolve_tangent_patches`): tangent patches. BO22.
- #16935 (`close_intersection_loop`), #432 (`fix_gaps`): curves that do not close. In scx a curve
  from the certified march closes by construction (SM7, SM8) or the pair is `Unsupported`.
- WR-452, WR-453 (`imprint_ends.rs`): extend a curve to its vertex, else move the end. In scx the
  ends are merged points (stage 3) and the imprint cuts at them; nothing moves.
- #16637 (`proto.rs:2283`): widen to absorbed points. Not ported (R3): a merged point is within
  coincidence or it is not.
- #11652, #21801 (`coincidence_bound`, `api_brep.rs:329`), #16640 (`certified_line_gap`): certified
  coincidence. scx has SU6's bounds.

### 2.2 Idiom hazards (READ)

Non-test counts: `&mut Kernel` / `&mut Brep` / swallows / bool fields.

| File | &mut Kernel | &mut Brep | Swallows | Bool fields |
|---|---|---|---|---|
| `merge/p4/arena_pair.rs` | 10 | 8 | 55 | 10 |
| `TI/p1.rs` | 15 | 4 | 30 | 40 |
| `PT/p2/imprint_ends.rs` | 0 | 0 | 23 | 4 |
| `PT/p3.rs` | 4 | 0 | 17 | 3 |
| `TI/curved_strip.rs` | 0 | 0 | 12 | 0 |
| `PT/p2.rs` | 3 | 0 | 11 | 7 |
| `merge/p4.rs` | 0 | 38 | 10 | 19 |
| `TI/p2.rs` | 14 | 0 | 10 | 10 |
| `merge/p4/kernel_adapter.rs` | 3 | 27 | 8 | 7 |
| `merge/p3.rs` | 27 | 13 | 3 | 10 |

The worst sites:

1. `merge/p1.rs:195`, `p4.rs:400-404`: `Err(_) => Ok(None)` through `ignore_failure` and `ignored`.
2. `p4.rs:1481-1483`: ray classification at magic fractions, and on failure the next edge.
3. `p4.rs:809`: `Err(_) => return Ok(false)`.
4. `TI/p1.rs:5025, :5472`: `Err(_) => continue`.
5. `TI/p1.rs:1221-1230`: ten bools and a `u64` lamina mode, set by `set_intersect_lamina_edges`
   (`kernel_adapter.rs:718`).
6. `TI/p1.rs:924`: `face_face_intersect_curves` takes `Option<&mut Vec<_>>` out-params.
7. `merge/p1.rs:105`: `MergeOptions` as five positional bools.
8. `api_brep.rs:433`: `glue_all_or_none` returns 0 on failure and the merge continues.
9. `operand_tolerances.rs:71-73`: a failed check reads as "not matched".
10. `kernel_adapter.rs:318, :542`: `let _ =` on tolerance sync and SSI clearing.
11. `proto.rs`: 22 `which: i32` parameters; `topo_dimension` returns `i32` (:342).
12. `O/split.rs:149`: `Error::Status(SM_ERR)`.

No statics, thread-locals or HashMaps in the kernel's Boolean files. The only shared mutable state
is an `Arc<AtomicU32>` (`kernel_adapter.rs:87`) and two `OnceCell`s (`arena_pair.rs:199, :287`).

scx's slice already avoids every one of these (04 rows 135-155). The hazards matter for step 7
because the entries the slice lacks (imprint, slice, trim, the 2-D Boolean) are the ones that set
the mode flags: each mode becomes its own entry (R1).

### 2.3 Truths and tests (READ)

Most traced tests assert validity, solid count or topology counts (`[6,12,8]` inline at
`O/boolean.rs:116`, `[12,27,18]` at `tests/boolean.rs:3680`). Those record SMLib's seam and merge
choices and are not ported as assertions (72 §8.1 rule: counts printed, not compared). The truth
tests to port:

1. `tests/boolean.rs:37` two overlapping boxes: volumes 15, 7, 1.
2. `:3585` `joins_as_both_less_the_shared`: inclusion-exclusion; used at :3633, :3672.
3. `:2948`, `:2990`: ten wedges cut, then joined, in turn; equal to the target less or plus them.
4. `:3528`: a symmetric cut through a half pipe is the same for every length past it.
5. `:500`: a union that fills a void is the whole box.
6. `:2791`: truly empty differences and intersections; lens and circle areas at `:746`, `:4455`.
7. `boolean_api.rs:381`: closed solids with analytic volume.
8. `boolean_api.rs:483`, `:509`: A − A is empty, also with STEP tolerances and for a bore minus its
   copy.
9. `boolean_api.rs:873` (closed form at :843), `:563`: a tiny sphere against a box edge; a shallow
   cap.
10. `tests/trim.rs:371` (slot area on a half cylinder), `:627` (chains cut in either order agree);
    inline `O/boolean.rs:477, :489, :503` (union_all against closed forms).

The pin tests commutativity once (the either-order flag in `joins_as_both_less_the_shared`). It has
no associativity, idempotence, absorption or De Morgan test. BO10 adds them.

### 2.4 Perf traps (READ)

- Up to three Boolean attempts, each with whole-body copies and `rebuild_native`; a witness copy per
  subtraction or intersection; a trial copy and a Level2 check per Boolean (`matched_tolerances`).
  None is ported (R2, R3).
- `split_body` runs two Booleans on copies (`split.rs:483-484`); `both_sides` copies per side
  (:383). BO15 runs one pass and selects twice.
- Proto-vertex creation scans linearly (`proto.rs:4224`, `PT/p3.rs:2360, :2478`): O(n²) in merged
  points. scx's stage 3 uses a spatial index (BO1).
- `split_faces` loops tools × faces (`split.rs:282`); `trim_sheet` sorts a row on every insert.
- Curves are classified against faces twice (`TI/p3.rs:1635-1638`).
- Fixed sampling: curved strip PIECES 32, EDGE_PIECES 16, COMMON_POINT_STEPS 32, MINIMAX_STEPS 64.
  scx replaces each with a certified bound or the march's own step control.

### 2.5 Geometry it needs

| Piece | Needs | Analytic now? |
|---|---|---|
| Face pairs on NURBS faces | SM9 (SM1, SM6b, SM8 for the general intersector) | no |
| Imprint of a curve with no exact pcurve | the step-5 pcurve fitter | no |
| Classify on NURBS faces | step 5's ray against NURBS (or `sides_along` alone where every piece has a section) | no |
| Plane against any surface (sections) | `scx_ssi::analytic` for quadrics; SM9 for NURBS | quadrics yes |
| Tangent contact by tracing | SM6b | stated facts and closed forms yes (SM2) |
| 2-D Boolean of coplanar regions | `scx-planar` crossings (PL1) and PL6 | yes |
| Interference | stages 1-2 and BW3's contact bounds | yes |
| N-ary and cellular merge | the slice's stages, generalised | yes |

### 2.6 Proposed shape (JUDGED)

All entries take finished `&Brep` operands of one document and `&mut Cx`, and return `Done<C>`.
`BooleanError` stays the crate's one error type; new causes are added to the existing
`BooleanRefusal`, `BooleanUnsupported` and `BooleanDefect` (04 row 135).

```rust
// The existing entry (BO1), unchanged.
pub fn boolean(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>)
    -> Result<Done<NoItems>, BooleanError>;

// N-ary: one operation over many operands, in the order given (BO11, then BO12).
pub fn boolean_all(first: &Brep, rest: &[&Brep], op: BooleanOp, cx: &mut Cx<'_>)
    -> Result<Done<NoItems>, BooleanError>;

// The cellular merge (BO12): every operand imprinted on every other, each cell labelled by the
// operands it lies in. A Boolean is a selection over cells.
pub fn merge(operands: &[&Brep], cx: &mut Cx<'_>) -> Result<Merged, BooleanError>;
pub struct Merged { pub body: Brep, pub changes: Changes, pub cells: Cells, pub report: Report<NoItems> }
impl Merged {
    pub fn select(&self, keep: &dyn Fn(Membership) -> bool, cx: &mut Cx<'_>)
        -> Result<Done<NoItems>, BooleanError>;
}

// Imprint (BO13): the tool's intersection with the target written into the target's faces and
// edges; nothing is removed. `Dimension` says what is imprinted: edges only, or edges and the
// tool's faces that lie on the target.
pub fn imprint(target: &Brep, tool: &Brep, what: Imprint, cx: &mut Cx<'_>)
    -> Result<Done<NoItems>, BooleanError>;

// Split (BO15): both sides from one pass. `Tool` is a surface (bounded by the body) or a sheet,
// whose sides are named by one of its faces' normals (`split_body_by_sheet`).
pub fn split(body: &Brep, tool: &Tool, cx: &mut Cx<'_>) -> Result<Done<Sides>, BooleanError>;
pub enum Tool { Surface(Surface), Sheet { sheet: Brep, facing: FaceId } }
pub struct Sides { pub front: Vec<RegionId>, pub back: Vec<RegionId> }

// Sections (BO14): the sheet (or wire, for a sheet operand) where a surface meets the body.
pub fn section(body: &Brep, by: &Surface, cx: &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError>;

// Trim a sheet by a sheet (BO16): the connected regions of `sheet`, cut where `by` meets it, that
// lie nearest the points in `keep` (as `trim_sheet` picks). A point as near two regions is
// Refused(AmbiguousPick { point }); a cut that separates nothing is Refused(DoesNotCut).
pub fn trim(sheet: &Brep, by: &Brep, keep: &[Point3], cx: &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError>;

// The 2-D Boolean of two coplanar sheets (BO17).
pub fn planar(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError>;

// Intersection without a build (BO18): the curves and points where two bodies meet, as a wire body.
pub fn intersect(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<Done<NoItems>, BooleanError>;

// Interference (BO19): a decided answer, never a body.
pub fn interference(a: &Brep, b: &Brep, cx: &mut Cx<'_>) -> Result<Interference, BooleanError>;
pub enum Interference { Apart { gap: Bracket }, Touch { at: Vec<Contact> }, Overlap { depth: Bracket } }

// Stated incidences (BO21): facts the caller asserts, each checked; a false one is Refused(FalseFact).
pub fn boolean_given(a: &Brep, b: &Brep, op: BooleanOp, facts: &Incidences, cx: &mut Cx<'_>)
    -> Result<Done<NoItems>, BooleanError>;

// Curves lying on one face (BO13b): imprinted, the regions they bound returned for picking.
pub fn imprint_curves(body: &Brep, face: FaceId, curves: &[Curve], cx: &mut Cx<'_>)
    -> Result<Done<Regions>, BooleanError>;

// Several faces cut by several tools in one pass (BO15b).
pub fn split_faces(body: &Brep, faces: &[FaceId], tools: &[Tool], cx: &mut Cx<'_>)
    -> Result<Done<NoItems>, BooleanError>;
```

- **Proof is the default, not a mode.** The pin's `boolean_with` takes `Contract::{Closed,
  Proved}` (`O/body.rs:645`): Closed checks topology only; Proved requires each solid operand
  proved valid and facing out, and the result proved likewise. scx has no `Contract` parameter.
  Operands are finished bodies (`scx-brep`'s `finish` holds the topology and the outward sense
  as data), and `boolean` always gives Proved's result: a solid result is a closed manifold that
  `finish` accepts and its outward sense is established from the operands' senses and the
  selection, not assumed. A result that cannot be established is a typed `Defect`, never a
  weaker result. The full geometric check stays outside the operation (04 row 107's result
  contract), and every test runs it.
- **The empty result is refuted (ported postcondition).** When the selection leaves no material,
  `boolean` checks the pin's witness before returning it: every vertex of each operand is
  classified against the other (charged to the budget, a cost linear in vertices), and one that
  shows material must remain (for a subtraction, a vertex of `a` strictly outside `b`; for an
  intersection, one strictly inside both) makes the result `Defect(EmptyRefuted { at })`. The
  pin returns this as an error to the caller (`Error::EmptyRefuted`); in scx it is a defect,
  because it means the pipeline is wrong, not the input.
- **The same-body shortcut** (BO20) is inside `boolean`: when `a` and `b` are the same `Brep`
  (`ptr::eq`, or equal body ids in one document after 04's id rules), union and intersection
  return `a` and subtraction the empty body, with no stages run. Two bodies that are equal but not
  the same are run through the pipeline; BO10's idempotence tests prove the pipeline gets them
  right.
- **Imprint: what exists and what is left.** `scx-boolean/src/imprint.rs` (1,227 lines) is the
  slice's stage 5, crate-private: it writes the interference and face-face results into
  `a.edit()`. BO13 adds the public entry that stops there (finishing the imprinted Draft with no
  selection), the `Imprint` choice (edges only, or edges and the tool's faces lying on the
  target), `Done.changes` as the pin's `(Body, bool)` (the bool is "changes not empty"), and
  tests. That is small, so BO13 runs before BO12 and accepts the rework when BO12 generalises the
  stage beneath it; the entry and its tests are unchanged by that rework.
- **Imprint order.** 01 says "imprint in a stated dimension order". The rule: vertices first, then
  edges, then faces, each in id order, so an edge's cut points exist before the edge is cut. That
  is already the slice's stage order; `imprint` stops after stage 5.
- **Membership** is a small bit set of operand indices, so a cell's label is exact. A cell that is
  `On` a coincident face carries the side of each operand's material, as BO4 already records.
- **Non-manifold results.** Sections, trims and the cellular merge produce sheets, laminas and
  regions that are not one manifold solid. `Unsupported(NonManifold)` stays only for what scx-brep
  cannot represent; everything 04 row 16 allows is built (BO25).

## 3. `scx-make`: revolve, sweeps, prisms, faces

### 3.1 What the pin does (READ)

**Revolve.** `analytic_revolution.rs` (1,041), `rotational_sweep_geometry.rs` (1,736) and
`PC/p2/rotational.rs` (366). A partial turn (`PC/p3/sweeps.rs:618`) splits curves on the axis
(WR-590), then runs the generic topology sweep with the rotational geometry; every edge builds the
B-spline surface of revolution, and the analytic candidate is accepted only if corners, start
tangent, turn sense and 16 sampled side lengths agree within 1e-3 (:172). A line perpendicular to
the axis gets a bilinear plane swollen by 1.1 (:907). A full turn (`:474`) tries the analytic
surface per curve and falls back to `SurfOfRevolution`, swallowing that failure (:579); spline ends
near the axis are snapped onto it (#17204); shells are stitched and nested (#478). Lessons: #545,
#1463 and #1490 (never inside out), #17085 (a cone below MIN_HEIGHT is refused), #1491.

**The topology sweep** (`topology_sweep/`, about 8,000 lines with `store.rs` 2,993, `engine.rs` 2,034
and `access.rs` 890) is the generic engine: a `SweepAccess` trait of about 60 methods, an
edge-to-face store, merge, and the whole-body sweep (`engine.rs:1171`) that runs HCR (0.001, 5°) to
find the silhouette, sweeps it, moves back faces and merges at 20°.

**Path sweeps.** `sweep_placed` (`O/sweep.rs:952`) tries a line path (linear sweep), an arc path
(rotational), a path of lines and arcs (`sweep_along_segments`, each piece built separately, then
`copy_faces`, planar caps and stitch) and otherwise the curve sweep (`construct.rs:869-1061`: a
traced NURBS net, the exact procedural definition kept if its bound is within ZONE_TOL_3D, else a
fitted one, both errors swallowed). The cornered sweep (`cornered.rs`, no ops caller) mitres by
rotation θ/2 stretched 1/cos(θ/2). The planar path (`PC/p2/planar_path.rs`) sweeps each piece,
trims mitres by `brep_intersect` and unions the pieces (WR-780, WR-793, WR-400). Stations
(`stations.rs`) give closed-form rotation-minimising frames on lines, arcs and helices; the
controlled sweep skins them cubically, uncertified (#13637), refusing corners and closed paths
(#13638, #13639). The screw sweep (`screw.rs`) shrinks spans by ×0.99 until the lift error is within
tolerance, carrying a `ScrewMotion` definition (#2572).

**Radial sweep** (`local_operation.rs:404`, cones only): outer and inner faces and annular caps
built separately, one stitch at the input bound, an outward check, then a Boolean subtract.

**Prisms and faces.** `extrude_region` (`K/prism/extrude.rs:37`), `sheet_regions`
(`K/prism/sheet.rs:115`, the only HashMap in these files), `create_planar_faces`
(`api_trim_ops.rs:242`), `face_on` (`sheet.rs:83`).

### 3.2 Idiom hazards (READ)

| File | .ok() | unwrap_or | Err(_)=> | let _ = | &mut Brep/Kernel | literals |
|---|---|---|---|---|---|---|
| `PC/p1/primitives.rs` | 7 | 3 | 0 | 0 | 67 | 4 |
| `api_primitives.rs` | 0 | 2 | 0 | 2 | 27 | 5 |
| `api_brep.rs` | 0 | 5 | 0 | 0 | 22 | 0 |
| `screw.rs` | 0 | 4 | 0 | 0 | 13 | 3 + ~10 inline |
| `store/classification.rs` | 13 | 0 | 0 | 1 | 3 | 0 |
| `PC/p3/construct.rs` | 6 | 3 | 1 | 3 | 0 | 0 |
| `O/sweep.rs` | 1 | 6 | 1 | 0 | 4 | ~25 |

Plus `ignored()` swallows: `analytic_revolution` 9, `primitives` 8, `PC/p3/sweeps` 5.

The worst sites:

1. `classification.rs:130`: copies the whole B-rep per vertex-face gap query; error swallowed.
2. `construct.rs:991, :1000`: exact and fitted definitions dropped by `.ok()`; `:731` a reskin
   failure ignored.
3. `rotational_sweep_geometry.rs:191`: `Err(_) => Ok(true)`, a failed line test reads as a line.
4. `engine.rs:155`: a failed cancellation check reads as "not cancelled".
5. `K/sweep/extrude.rs:98`: any error, including cancellation, becomes `InvalidInput`.
6. `PC/p3/sweeps.rs:579`: a face silently dropped.
7. `engine.rs:1219-1222`, `:1009`: HCR at 0.001 and 5°, merge at 20°; `planar_path.rs:641` stitch at
   0.01; `O/sweep.rs:134-149` PATH and DRAFT constants 1e-6 to 1e-12.
8. `rotational_sweep_geometry.rs:907, :967`: swell 1.1, normal agreement 0.8.
9. `access.rs`: six reads through `&mut self`; `bounding_box` (:620) with an out-param.
10. `api_brep.rs:280`: `cap_ends: i32` (none, at curves, at offset, both).
11. `TopologySweepOptions::self_intersection` stored and never read (`topology_sweep.rs:161`).
12. `set_doing_boolean` at 13 sites; `set_make_analytics`, `set_same`, `set_higher` setters.

### 3.3 Truths and tests (READ)

The truth tests to port (closed forms; the rest check face kinds, layout or the pin's own frames):

1. `tests/screw_sweep.rs:271` square tooth by Pappus, with the wall deviation within tolerance.
2. The ops 26-case closed-form table (`O/../tests/sweep.rs:188-505`, relative 1e-9 at :543):
   rectangles revolved full and quarter (:298, :302), a circle swept straight and along an arc
   (:307, :320), a bent path (:343), screw threads (:474, :492), extrudes and drafted frustums
   (:199, :224-281).
3. `tests/wr_590_revolve_splits_curve_on_axis.rs:85`: three faces and the Pappus volume.
4. `api_brep.rs:1735`: a whole sphere's volume.
5. `tests/sweep_cornered.rs:112` (area × length on an L), `:178` (the end-scale integral), `:363`.
6. `tests/sweep_stations.rs:74`, `:505`: the helix frame turns by its torsion (1e-12).
7. `tests/issue_2905_revolved_vase.rs:158`: the meridian volume.

### 3.4 Perf traps (READ)

- Every revolve edge builds the B-spline surface even when the analytic one wins, then samples 32
  lengths per side and 8 plane points. R4 removes both.
- The curve sweep fits the NURBS net and also builds the procedural definition.
- The whole-body sweep runs HCR and a merge per repetition, up to 4,096.
- The screw shrink loop runs up to 20,000 times, with an unbounded inner loop down to 1e-4.
- Segment and cornered sweeps build each piece as its own body, then copy and stitch globally. MK5
  builds one Draft with the shared section edges known.
- The planar path runs a Boolean union per piece and an SSI per mitre. MK5 cuts mitres by the
  closed-form intersection of each wall with the mitre plane.

### 3.5 Geometry it needs

| Construction | Surfaces | Analytic now? |
|---|---|---|
| Revolve of lines and arcs | plane, cylinder, cone, sphere, torus; exact pcurves (a meridian is a line in uv) | yes (MK4) |
| Revolve of other curves | the procedural revolution kind (step 5) | no (MK4b) |
| Sweep of a line-and-arc profile along a line-and-arc path | planes, cylinders, cones, tori; mitre edges are conics (plane against quadric, `scx_ssi::analytic`) | yes, when every wall is a quadric or torus (MK5) |
| Sweep along a general path, controlled sweep | the procedural sweep kind (step 5) | no (MK7b) |
| Screw sweep | the procedural sweep kind with a screw motion | no (MK6) |
| Whole-body sweep | HL5's silhouettes, the cellular merge, procedural kinds | no (MK8) |
| Radial sweep of cones | cones and planes | yes (MK13) |
| Prisms and sheets from planar regions | planes, cylinders (arcs) | yes (MK14) |
| Faces on surfaces | any `Surface`; iso-line edges are exact on every kind | yes (MK15) |

### 3.6 Proposed shape (JUDGED)

Constructors as in MK1-MK3: inputs are validated values (`scx_planar::Region`, `Frame`, `Span`),
the document is `&Document`, and the result is `Made<R>` with a typed face record.

```rust
pub fn revolve(profile: &Region, about: &Axis, turn: Turn, doc: &Document)
    -> Result<Made<RevolveFaces>, MakeError>;
pub enum Turn { Full, Partial { from: Angle, to: Angle } }
pub struct RevolveFaces { pub start: Option<Vec<FaceId>>, pub end: Option<Vec<FaceId>>, pub walls: Vec<Vec<FaceId>> }

pub fn sweep(profile: &Region, path: &Path, frame: PathFrame, doc: &Document)
    -> Result<Made<SweepFaces>, MakeError>;
pub fn frames(path: &Path, law: &FrameLaw, cx: &mut Cx<'_>) -> Result<Frames, MakeError>;
pub fn screw(profile: &Region, motion: &Screw, doc: &Document) -> Result<Made<SweepFaces>, MakeError>;
pub struct Screw { /* axis, pitch, turns, law: Option<RadialLaw>, walls: Walls { Pieces, Joined } */ }
pub struct PathFrame { /* orientation, twist, end scale, rails: Vec<Rail>, rail_fit: RailFit */ }
pub fn ruled(a: &Curve, b: &Curve, doc: &Document) -> Result<Made<FaceId>, MakeError>;
pub fn sweep_solid(tool: &Brep, path: &Path, cx: &mut Cx<'_>) -> Result<Done<NoItems>, MakeError>;
pub fn radial(cone: &RadialCone, doc: &Document) -> Result<Made<RadialFaces>, MakeError>;
pub fn prism(regions: &[Region], frame: &Frame, span: Span, doc: &Document)
    -> Result<Made<Vec<ExtrudeFaces>>, MakeError>;
pub fn sheet(regions: &[Region], frame: &Frame, doc: &Document) -> Result<Made<Vec<FaceId>>, MakeError>;
pub fn face(surface: &Surface, bound: &FaceBound, doc: &Document) -> Result<Made<FaceId>, MakeError>;
```

- **Profiles touching the axis.** A profile segment on the axis is not a face; its ends become
  pole vertices (a sphere's or cone's apex) with `OnChart` pcurves (SM1, SM1b). A profile curve
  that touches the axis at an interior point (a circle tangent to the axis, revolved to a horn
  torus) is split there and the touch point becomes a pole vertex shared by the two pieces' faces,
  as the pin does (WR-590, `PC/p3/sweeps.rs:181-194`, `split_curves_on_axis`). Only a curve that
  truly crosses the axis, so the body would pass through itself, is `Refused(CrossesAxis { at })`;
  the pin refuses the same case (`SweepFailure::EdgeCrossesRotationAxis`,
  `K/sweep/rotational_sweep_geometry.rs:364`). WR-590's test is ported as a build test (Q3).
- **The plane snap rule** (Q10). A profile line whose two ends lie at axial heights within the
  document's coincidence of each other revolves to a plane normal to the axis, at the start
  vertex's height; the end vertex lies within coincidence of that plane and its measured distance
  is recorded as the vertex's accuracy. Any other line revolves to a cylinder (both ends at one
  radius within coincidence) or a cone, however low. No height floor applies.
- **Caps.** `RevolveFaces::start` and `end` are `None` for a full turn. An open (uncapped) result is
  a separate constructor (`revolve_sheet`), never a `cap: bool`.
- **Mitres.** A corner in a line-and-arc path is a mitre plane through the corner bisecting the
  turn. Each wall meets it in a conic (or a line), computed in closed form; the wall is trimmed
  there with an exact pcurve. A path that turns back within its profile's reach is
  `Refused(PathTooTight)` with the radius that fits (a `Resize` remedy).
- **No stitching.** Like MK3, every construction knows its topology: the shared edges are made
  once and used by both faces, so `scx-stitch` is not called.
- **Errors.** `MakeError` gains the new causes in its existing `Refusal`, `Unsupported` and
  `Defect` (MK1). A construction that needs a step-5 kind not yet built is
  `Unsupported(NeedsKind { kind })`, so callers can see the boundary.

## 4. `scx-make`: loft, skins, patches

### 4.1 What the pin does (READ)

**Section pairing** (`loft_sections.rs`, 3,762): each section wound like the one before; vertices
paired by a cyclic least-cost alignment (distance after moving to the centroid and scaling to unit
area, plus tangent difference, `UNPAIRED` 0.1 per lone vertex), searched as a shortest path for
every start by divide and conquer (`best_walk`), capped at MAX_CELLS 4e6 and then a banded walk
of 8 passes. A lone vertex cuts the other section at the same share of length (#16943). Full
circles are cut at the neighbouring section's directions.

**The loft certificate** (`K/nurbs/certificate.rs`, 2,021): an upper bound on the distance from
the skin to a rail between stations, holding whatever nodes the untrusted projection gives. τ is
cut at both knot sets; the patch is restricted by de Casteljau and read along its diagonal by the
Farouki-Rajan product; the homogeneous difference `S_h W_r − R_h W_s` is bounded by its hull box
plus Higham γₙ terms; failing pieces halve (MAX_HALVINGS 12, MAX_SEGMENTS 65536). The rail loft
adds a station at each failing span's middle and re-skins, up to 257 wires, then refuses
(`RailPastStationCap`); no tolerance is loosened. Also `on_circle`, `turn_about_axis`,
`meridian_collapse`. Lessons #12920, #17790, #17907, #18018: why these are certificates and not
sampled tests.

**Rails and warp** (`loft_rails.rs`, `warp.rs`): one or two rails use an affine station map; three
or more fit an affine move then an inverse-multiquadric warp (#12188). The two-rail sweep is The
NURBS Book §10.4.

**Coons, Gordon, n-sided.** Coons (`sheet.rs:469`) makes opposite sides compatible and calls the
upstream patch; no certificate; folds are looked for on a 5×5 normal grid. The ops `boundary`
(`O/surface.rs:251`) takes three or four curves to a Coons patch with no stitch; five or more go
to `n_sided` (:256), whose patches are stitched into one sheet (`sheet_of`, `stitch_faces` at
:326). (The review said the Coons boundary stitches; it is the n-sided path that does.) MK11
builds the n-sided sheet with its shared sides known, so it needs no `scx-stitch`; RP6, which
sews a patch into a body, does. Gordon
(`K/nurbs/gordon.rs`) is `L1 + L2 − T` with crossings from curve intersections, refitting an
incompatible network by a monotone map doubling from 8 to 64 points per span, then certified and
refused past the tolerance. n-sided (`n_sided.rs`) fills N quads round a centre; G0 is certified,
G1 is not; rational curves are refused.

**Section blend** (`section_blend.rs`): Hermite end rows G0-G3, interior derivatives by finite
differences.

### 4.2 Idiom hazards (READ)

- `PC/p2/skin.rs:277-302, :323`: the global mode flags (§1.1).
- `skin.rs:123-135`: four `&mut Vec` out-params, `curves: &mut [Option<Curve>]`, a positional
  `cap_ends: bool`.
- `skin_flat_walls.rs:41, :51-57, :84-93`: `.ok()` chains; a failed replacement is skipped.
- `loft_rails.rs:1311, :1328`: projection errors dropped; `certificate.rs:514` falls back to the
  line midpoint (by design: the bound holds for any node).
- `O/sweep.rs:1269, :1310`: errors swallowed to fall back to the skin; `:1001` `Err(_) =>
  Error::Argument`.
- `loft_sections.rs:245, :326, :826, :1240-1259`: default directions and lengths by `unwrap_or`.
- `api_surface_ops.rs:177, :226`: approximation at a literal 0.001; `skin.rs:98` planarity at
  `tol*1000`.
- `loft_rails.rs:566, :1141`, `warp.rs:68, :222, :278`: collapse and pivot floors 1e-6 to 1e-12.
- `OffsetRuleOptions::surface_intersection: bool` (a mode); `create_coons_patch(tol, true, …)`.

### 4.3 Truths and tests (READ)

1. `gordon.rs:866`: a network of lines is the bilinear patch.
2. `O/surface.rs:543`: three arcs bound a sphere octant (side points at |r| = 10).
3. `O/../tests/sweep.rs:1359`: a loft through stacked circles is the cylinder (25π·12 to 1e-9);
   `:1334`, `:1398` closed-form centres and end weights.
4. `tests/loft_rails.rs:147`: similar sections on a straight rail give the frustum.
5. `tests/sweep_two_rails.rs:130`: diverging line rails scale the profile in closed form.
6. `tests/section_blend.rs:132`, `:47`: quadratic sections blend to the quadratic; two G0 sections
   give the ruled surface.
7. `certificate.rs:1658`, `:1678`: an exact arc is proved on its circle; a bulge is refuted.
8. `n_sided.rs:276`, `O/surface.rs:668`: a pentagon of lines fills flat.
9. `tests/skin_parallel_sections.rs:87`: the skin stays between its end planes.

The certificate is compared with an independent sample only through `sampled_off`
(`tests/loft_rails.rs:119`), which uses the kernel's own closest point. MK10's test samples with
the testkit's exact evaluation instead. Most `loft_sections` tests (37) assert the pin's pairing.

### 4.4 Perf traps (READ)

- Each rail-loft round re-skins every wire and projects every station onto every rail: about
  W·S·R closest-point calls per round, up to 257 wires. MK10 re-skins only the spans the new
  station changes where the interpolation is local, and certifies only those spans.
- Pairing visits up to 4e6 cells; a length bisection of 100 iterations per cut.
- Gordon rebuilds and recertifies on each refit doubling.
- `span_bound` allows 65,536 pieces per span, each with a projection.

### 4.5 Geometry it needs

All of §4 except pairing needs NURBS surface construction: global interpolation with given
parameters, skinning, knot insertion, degree elevation and compatibility, iso-curve extraction,
and Bernstein restriction and products for the certificate. `scx-nurbs` and `scx-nurbs-surface`
have evaluation and refinement; the interpolation and skinning are 01's "construction by
certified approximation" in step 5, which has no row yet (Q1). Pairing (MK9) needs only curves.
The Coons patch of four exact boundary curves needs only compatibility and the bilinear blend, so
it can start once knot insertion and degree elevation are in `scx-nurbs-surface`.

### 4.6 Proposed shape (JUDGED)

```rust
pub fn loft(sections: &[Section], how: &Loft, cx: &mut Cx<'_>) -> Result<Made<LoftFaces>, MakeError>;
pub struct Loft { /* rails, end conditions, closed, fit; #[non_exhaustive], with_* */ }
pub fn pair(sections: &[Section], budget: &mut Budget, stop: &Stop) -> Result<Pairing, MakeError>;
pub mod certificate { pub fn span_bound(/* skin, rail, stations */) -> Bound; }
pub struct LoftFaces { pub start: Option<FaceId>, pub end: Option<FaceId>, pub walls: Vec<Vec<FaceId>> }
```

- `Made::body`'s faces carry the certificate's bound as their recorded accuracy. A span the
  certificate cannot prove within the document's resolution under its fixed budget is recorded as
  a `Raise` with the bound reached (R6), never a refusal; `RailPastStationCap` becomes that.
  [Superseded 12-07 by PF1775: at-cap is a typed refusal (`LoftRefusal::RailPastStationCap`), for lofts; R6's budget principle stands.]
- `Pairing` carries its status: exact within the fixed per-operation cell limit (the pin's
  MAX_CELLS), else the banded answer, `Proven` when its walk avoids the band's edge and `Unproven`
  with its cost as the bound otherwise (Q5). The limit is a constant, not the remaining budget, so
  the answer is a function of the input.
- Flat walls are planes because the section pair is planar and coplanar with the rail, decided
  before the skin is built (R5), not by replacing a built B-spline.
- `scx_surface::{coons, gordon, n_sided}` return a `NurbsSurface` with its certified deviation, and
  `scx_make::face` bounds it.

## 5. `scx-deform`

### 5.1 What the pin does (READ)

**The app cannot deform a body today.** No kernel function maps a body through a volume and ops has
no deform entry. Evidence (grep for `BendVolume`, `TwistVolume`, `UnbendVolume`, `SrfInVolume`,
`CrvInVolume` followed by a constructor, outside their own files): seven sites, all under
`#[cfg(test)]` (`K/heal/stitch/bounds.rs:1762`, test module from :1548;
`K/curve/crv_on_surf.rs:2863, :2890, :2956`, from :2311; `K/curve/curve/p2.rs:4876`, from :4607;
`K/surface/surface/p5.rs:2725`, from :2661; `K/surface/surface/p2.rs:8414, :8614`, from :8023).
The other files that name the kinds match on them to read or evaluate. The pin has volume geometry kinds that are read from records and evaluated:
`BendVolume` (`bend_volume.rs`, 1,973), `TwistVolume` (1,208), `UnbendVolume` (1,671), `SrfInVolume`
(1,370), `CrvInVolume` (`K/curve/crv_in_volume.rs`, 1,978), the generic `Volume` chain
(`surface/volume/p1.rs` 3,278, `p2.rs` 2,057). `BSplineVolume` is a stub that always returns
`SM_ERR`: upstream builds without `USE_VOLUMES`, and the port follows the build
(`K/surface/b_spline_volume.rs:32-58`; `load_nlib_transform` at :191 always errs). Sheet-metal develop does not use the unbend
volume; it unrolls with its own maps: `Wrap` (`K/develop/fold.rs:60-90`, the neutral-arc wrap)
and `bent_across` (:412, a `Rigid3`), and no file in `K/develop/` names a volume. `api_transform.rs:152-157` refuses
to transform a standalone volume curve or surface.

**The maps.** Bend sends (u, v, w) to (u cos(v/d), u sin(v/d), w), singular on the axis; unbend is
its inverse; twist rotates about the axis by an angle proportional to height. A `Volume` holds an
orienting transform and a chain of next maps, with derivatives by the chain rule. Inversion is a
guess then a global or local point solve. Exactness is decided by sampling a 6×6 grid and
recognising three bend cases (plane normal to the axis → plane; plane parallel to the neutral
plane → cylinder; plane normal to the binormal → plane through the axis), their unbend inverses,
and one twist case (plane normal to the axis → rotated plane). Lessons: WR-45 (third-derivative
terms wrong upstream), WR-46 (sign of Duw), WR-59 and WR-60 (box bounds and trimming across the
period), #17549, WR-49, WR-33.

### 5.2 Idiom hazards (READ)

`volume/p2.rs` has 12 `unwrap_or`, mostly `unwrap_or(Vec3::UNDEF)` (:228, :254, :1021, :1106,
:810); `bend_volume.rs:178` and `unbend_volume.rs:177` map an error to `(Vec3::Z, false)`; `let _ =`
drops statuses at `bend_volume.rs:648, :741, :847`; `volume/p1.rs:404` drops a next map it cannot
copy. `EvalOptions` (`p1.rs:202`) has four behaviour bools; owner flags are integers. No statics or
`&mut Brep`.

### 5.3 Truths and tests (READ)

85 unit tests, none of which deforms a body. Truths to port: the closed-form maps
(`bend:1567`, `twist:1078`, `unbend:1488`), finite-difference derivatives (`bend:1580`, `twist:1089`,
`unbend:1500`, `p1:2918`, `p1:3053`, `p1:2660`) and box containment (`bend:1775`).

### 5.4 Perf traps (READ)

Every domain test copies the volume and builds a curve in it (`p1.rs:833-895`); compound
evaluation walks the chain per point; the exactness test costs 36 samples per call.

### 5.5 Proposed shape (JUDGED)

```rust
pub enum VolumeMap { Bend(Bend), Twist(Twist), Unbend(Bend) /* chain: Vec<VolumeMap> */ }
pub fn deform(body: &Brep, map: &VolumeMap, cx: &mut Cx<'_>) -> Result<Done<NoItems>, DeformError>;
```

- The maps are geometry: step 5's volume maps, in `scx-surface` (01 §1.1). `scx-deform` holds only
  the body operation.
- Each face goes to its exact image where one exists, decided by the face's kind and its frame
  relative to the map (R4, R10), never by sampling: the pin's three bend cases, their inverses, and
  the twist cases (a plane normal to the axis; a cylinder or cone coaxial with the twist axis maps
  to itself, which the pin misses). Lines map to lines or arcs by the same rule.
- Every other face becomes the procedural in-volume kind (step 5), evaluated exactly through the
  map. Its pcurves are unchanged: the map acts on 3-D, and a face's uv stays the source's.
- Topology is unchanged, so the body is the source's Draft with new geometry: no stitch.
- A body that meets the bend axis is `Refused(MeetsAxis)` (the map is singular there).

## 6. `scx-repair`

### 6.1 What the pin does (READ)

There are two healers, and neither uses a Boolean.

1. **The certified healer** (`K/heal/tolerance_defects.rs`, 1,286), solidcore's own, the one the app
   uses (`O/heal.rs:183` from the app's tolerance heal, used by STEP import and Repair):
   1. cut zero-length Bézier pieces from B-spline edges, accepted within the edge tolerance and
      within half of it to the faces;
   2. cluster vertices joined by edges shorter than their tolerance (union-find), target the
      cluster box's centre;
   3. squeeze an edge only if interval de Boor enclosures put its whole curve within its tolerance
      of that point, re-end neighbouring edges there (lines rebuilt, B-spline end control points
      moved), each new curve certified within half its tolerance of its faces (GAP_SHARE 0.5);
   4. collapse two-edge faces whose curves are certified coincident, keeping the larger tolerance;
   5. repeat 3-4 at most faces+1 rounds.

   Refusals are reported and never retried, and no tolerance grows. The ops wrapper heals a copy,
   runs the full check on both, and keeps the copy only if no tolerance grew, it fails fewer tests,
   and no failure class got worse (`O/heal.rs:236-311`).
2. **The SMLib healer** (`heal_data/`, `gap.rs`, `face_props.rs`; about 22,000 lines), ported for
   parity, called only by `heal_made` (`K/topology/brep/p10.rs:546`, from
   `solidcore-convert/src/brep.rs:317`) on untrusted records. It widens tolerances by a model-size
   ladder and by `gap_gain * gap`. How many corpus records it actually fixes is not known (RP0).

The app's **Repair Part** (`A/repair.rs`) runs, in order:

0. the certified heal above, when `heal_first` is set;
1. an analytic rebuild: cylinder, cone, sphere and torus faces that SMLib refuses on their NURBS
   form are rebuilt as the analytic surface (`A/repair.rs:11-14`);
2. sewing within the gap: free edges paired within `gap` are glued, through `stitch_no_worse`, with
   each glued edge's tolerance at least twice the gap (`A/repair.rs:17`, the stitch tolerance
   `widest * 1.05` at :244);
3. hole patches, when `patch_holes` is set: free loops filled by `A/fill.rs:100` (a plane face, or
   a patch meeting its neighbours G0 or G1), then sewn again.

The steps are chosen by `RepairOptions { gap, patch_holes, heal_first }` (`A/repair.rs:51`). Beside
it, `A/heal.rs` merges faces on one surface and edges on one curve, and `A/delete_face.rs` deletes
faces and heals the opening (step 8's `scx-local`).

### 6.2 Idiom hazards (READ)

- `tolerance_defects.rs`: 7 `&mut Brep` or `&mut Kernel`, `:380` a failed line becomes "no curve",
  `:447`, `:493`, `:905` errors become an infinite gap; `:548` a literal `1e-12 * size`.
- `O/heal.rs:239-240`: `.ok()` on lookups, so a removed entity skips the growth check.
- The SMLib healer: `ignore_status` 9 times; 18 `let _ =` in `p2.rs`; 42 bool or tri-state fields;
  `HealerOpType` by integer code; `gap.rs` reads through `&mut Brep`.
- The app's `static AtomicBool` and `thread_local`, switched by the global
  `set_heals_tolerance_defects` (`A/lib.rs:623`): whether import and Repair heal depends on a
  process-wide setting, not on the call.
- `RepairOptions`' two bools (`patch_holes`, `heal_first`) choose which steps run; with `gap` they
  make one entry with four behaviours.
- `A/repair.rs:17`, :244: the sewn edge's tolerance is set by a factor (2× the gap, 1.05× the
  widest), not by the gap measured.

### 6.3 Truths and tests (READ)

The 18 tests in `O/../tests/heal.rs` are truths: `heals()` (:481-527) asserts that the full check
passes, exact counts, no tolerance grew, and `|ΔV| ≤ area × largest bound`. Port all of them, in
particular :534, :575, :611, :632, :958, :827, :1062; :1402 tests the SMLib path and is ported
only if Q7 keeps it. The 66 kernel unit tests and the goldens assert the pin's state.

### 6.4 Perf traps (READ)

Two full checks per accepted heal; `collapse_short_edges` restarts the edge scan after each pass
with a linear `find` per edge (:728-750); faces+1 outer rounds.

### 6.5 Proposed shape (JUDGED)

Each repair the app runs is its own entry, so no option bool chooses a step (the pin's
`RepairOptions { gap, patch_holes, heal_first }`, `A/repair.rs:51`). The app's Repair Part is an
ordered list of steps, run in order, each step's `Done` the next step's input and its `Changes`
composed.

```rust
// The certified healer (RP1-RP3): short-edge clusters, slivers, empty pieces.
pub fn heal(body: &Brep, cx: &mut Cx<'_>) -> Result<Done<HealCause>, RepairError>;
// A face on a NURBS form that is exactly an analytic surface goes as that surface (RP7).
pub fn rebuild_analytic(body: &Brep, cx: &mut Cx<'_>) -> Result<Done<RebuildCause>, RepairError>;
// Free edges that pair within `gap` sewn (RP5), through scx-stitch.
pub fn sew(body: &Brep, gap: Length, cx: &mut Cx<'_>) -> Result<Done<SewCause>, RepairError>;
// Loops of free edges no pair explains filled by a patch and sewn in (RP6).
pub fn patch_holes(body: &Brep, cx: &mut Cx<'_>) -> Result<Done<PatchCause>, RepairError>;
// The app's Repair Part (RP8): the steps in the order given.
pub fn repair(body: &Brep, steps: &[Step], cx: &mut Cx<'_>) -> Result<Done<StepCause>, RepairError>;
pub enum Step { Heal, RebuildAnalytic, Sew { gap: Length }, PatchHoles }
```

- Items are the defects found (each short-edge cluster, each sliver, each empty piece, each
  free-edge pair, each hole, each face to rebuild) in id order, so the default reports the lowest
  failing one and `Skip` mode does the rest (01 §5.2). This replaces "reported and never retried"
  and the pin's "a heal that cannot run is skipped and the steps below go on" (`A/repair.rs:9-10`),
  which becomes `Skip` mode stated by the caller.
- **heal.** Every edit is certified locally (step 3's enclosure, the GAP_SHARE rule on SU6's
  bounds), so the result is valid by construction. The run-time check-compare of the ops wrapper is
  not ported; the tests assert it instead (Q8). No accuracy grows: a cluster that would need a
  larger accuracy is a `HealCause`. Lines and planes exactly; B-spline end control points moved; an
  arc re-ended stays an arc if both ends stay on its circle, which the enclosure decides.
- **sew.** Each pair of free edges whose certified gap is within `gap` becomes one edge, keeping one
  of the pair's curves, as the pin does. The kept edge's accuracy is the certified gap bound
  itself, recorded in `report.raised` with the pair: an accuracy the edge measurably has, which 01
  requires every writer to record before `finish`. The pin's factor (`SmBrep::GlueEdgesGeneral`
  gives at least twice the gap, `A/repair.rs:17`, and the stitch tolerance `widest * 1.05`, :244)
  is not ported (R3). The body's resolution and every other edge stay as they were. A pair beyond
  `gap` is a `SewCause::TooFar { gap: Bracket }` with a `Resize` remedy.
- **patch_holes.** A loop of free edges is filled: by a plane face when the loop lies on one plane
  within coincidence and its neighbours are that plane (exact, G0); otherwise by MK11's n-sided or
  Coons patch meeting the neighbours G1. G0 is certified; a G1 join that the certificate cannot
  prove is recorded `Unproven` with its bound (R10), the patch kept, as 01's Setback hole fill does.
  Extending the neighbours is not done (as in the pin). The patch is sewn in by `sew`'s rule.
- **rebuild_analytic.** The pin rebuilds a cylinder, cone, sphere or torus face that SMLib refuses
  on its NURBS form (`A/repair.rs:11-14`). scx accepts NURBS faces, so the reason is different:
  exact analytic faces make every later SSI and classify closed-form. A face is rebuilt only when a
  certificate proves its NURBS form is the analytic surface (MK10's `on_circle` and
  `turn_about_axis`, the same Bernstein bounds); a face the certificate refutes or cannot decide is
  left as it is and listed, never rebuilt by sampling.
- **Face and edge merge** (`A/heal.rs`: faces on one surface meeting along an edge become one; two
  edges on one curve meeting at a vertex nothing else uses become one) goes in `scx-brep` as Draft
  methods (BR11), not in the Boolean's build stage. Reason: the Boolean's build calls it at the end
  (SMLib's Booleans do the same), repair calls it, and step 8's local operations will; the lowest
  crate all three use is `scx-brep`, and the edit is pure topology over a test of equal surfaces
  and curves that `scx-brep` already defines. Faces split on purpose (the pin's split lines) are
  kept apart by a typed set of protected edges passed in, not a flag on the body.

## 7. Task table

Model: Opus where a correctness argument is the work (a proof of completeness, a certificate, an
order-independence argument); Sonnet where the work is porting tests, mapping or plumbing. "Edges"
names each new Cargo dependency; each must be legal under layers.txt after LY2.

| Id | Crate | Work | Needs | Edges | Model |
|---|---|---|---|---|---|
| LY2 | layers | layers.txt: `scx-deform` after `scx-hlr`, `scx-repair` after `scx-make`. 01's table is amended in this branch (rows for boolean, deform, make, repair; §7.2). New crates take test bodies from testkit | — | — | Sonnet |
| BO10 | boolean (tests) | The algebra suite on the testkit recipes (§8.1), including the coaxial shared-edge collar recipes in both operand orders and the #20408 collars (`tests/boolean.rs:50-75`) as a mandatory truth; judged by volume, area, the T10 oracle and the contract; run twice and compared by bits | — | — | Sonnet |
| BO10b | boolean | Fix what BO10 finds on the slice, before BO12 builds on it; with it, proof as the default (no `Contract`) and the empty-result refutation as a postcondition (§2.6) | BO10 | — | Opus |
| BO11 | boolean | `boolean_all`: n-ary union, subtraction and intersection as a balanced fold in operand order, work summed in order; port `union_all`'s closed-form tests | BO10b | — | Sonnet |
| BO12 | boolean | `merge` and `select`: the cellular merge over n operands (stages 1-6 generalised, membership per cell, two-sided faces and laminas by 04 row 16); `boolean` and `boolean_all` become selections; proof that a cell's membership, and the radial order of faces about a shared edge, depend on the geometry alone and not on operand order | BO10b, BO25 | — | Opus |
| BO13 | boolean | `imprint`: the public entry over the existing stage 5 (`imprint.rs`), finishing with no selection; the `Imprint` choice; `Done.changes` for the pin's `(Body, bool)`. Runs before BO12, rework accepted (§2.6) | — | — | Sonnet |
| BO13b | boolean | `imprint_curves`: curves lying on one face imprinted, the regions they bound returned (`split_face_by_curves`); curves with exact pcurves now, others after the fitter | BO13 | — | Sonnet |
| BO14 | boolean | `section` by a surface: sheet result for a solid, wire for a sheet; scoped to one face for `face_section`; plane against quadrics now, NURBS after SM9 | BO25 | — | Opus |
| BO15 | boolean | `split` by a surface or a sheet (sides named by a sheet face's normal): both sides from one pass; port `O/split.rs` tests that assert areas and volumes | BO12 | — | Opus |
| BO15b | boolean | `split_faces`: several faces by several tools in one pass; `Refused(ToolStopsShort { tool, face })` when nothing splits and a tool ends inside a face | BO15 | — | Sonnet |
| BO16 | boolean | `trim` a sheet by a sheet, keeping the regions nearest given points; `AmbiguousPick`, `DoesNotCut`; port `tests/trim.rs:371`, `:627` | BO12 | — | Opus |
| BO16b | boolean | `trim_by_dropped_curves`: curves dropped onto faces (SF1), imprinted (BO13b), regions kept by points | BO13b, BO16, SF1 | boolean → surface (exists) | Sonnet |
| BO17 | boolean | `planar`: the 2-D Boolean of coplanar sheets on `scx-planar` regions, faces built with exact pcurves | — | — | Sonnet |
| BO18 | boolean | `intersect`: the curves and points two bodies meet in, as a wire body (shells listing wire edges exist in `scx-brep`, `finish.rs:100, :182`), from stages 1-4 | — | — | Sonnet |
| BO19 | boolean | `interference`: apart (with a certified gap), touching (contacts), or overlapping (a certified depth); stages 1-2 with BW3's bounds | BW3 | boolean → bodyq (exists) | Opus |
| BO20 | boolean | The same-body shortcut; tests that equal but distinct bodies give the same results through the pipeline | BO10b | — | Sonnet |
| BO21 | boolean | `boolean_given` and `Incidences`: stated face-on-face and edge-on-face facts, each checked (`Refused(FalseFact)`), used to skip their SSI | — | — | Opus |
| BO22 | boolean | Tangent contact: stated facts, then closed form (SM2), then tracing (SM6b); lifts the BO7 limits on tangent pairs | BO21; tracing waits on SM6b | — | Opus |
| BO23 | boolean | NURBS faces: stage 4 on `General` (SM9), stage 5 pcurves by the fitter, stage 6 classify by step 5's ray against NURBS | SM9, the fitter, the NURBS ray | — | Opus |
| BO24 | boolean | Lift `Unsupported(Pcurve)` on analytic faces whose cut curve has no closed-form pcurve (a quartic on a torus) by the fitter | the fitter | — | Opus |
| BO25 | boolean | Non-manifold results: sheets, laminas, mixed regions in the build stage; `Unsupported(NonManifold)` kept only for what scx-brep cannot hold | — | — | Opus |
| BO28 | boolean | Box-disjoint composition for many tools (66 §11.2): tools whose boxes miss each other and every other tool's are set aside and applied as one combined cut with no tool-tool intersection, the rest go through BO11/BO12; a pattern of 1,000 separated holes must cost close to linear (from the 11-30 gist review) | BO11, BO12 | — | Opus |
| BO29 | boolean | `scx_boolean` fails on a cone minus an off-axis cylinder and on the ringed countersink blocks (5 PR2 offset operands, 81 §61) | PR2 | — | Opus |
| BO30 | boolean | A drum (cylinder, centre bore, eight radial holes) by successive subtraction: radial through-holes fail the first subtraction as `Defect(LooseSection)`; blind holes run more than 6 minutes with no answer under a 1e9 budget (uncharged work). Find the loose section; charge or bound the blind-hole work (found writing the README renders, 11-30) | README | — | Opus |
| BO31 | boolean | A through hole whose flat end touches the bore along a line (its start on the bore's tangent plane) is subtracted into a body that breaks the contract (`NonManifoldEdge`, 4 fins) instead of a `NonManifold` refusal (found in BO30, 11-30) | BO30 | — | Opus |
| BO31b | boolean | Seam-independent line touch: a flat end touching a curved face along a line off the face's seam is refused NonManifold today, but on the seam builds as a four-fin edge (75 "BO31 as built"); slit the face along the touching line so the off-seam touch also builds as a four-fin edge proved by `Contacts::Radial`, and a rotated input gives the same outcome; check 3665#6 and the drum siblings | BO31 | — | Opus |
| BO32 | boolean | Procedural faces in the Boolean: a screw sweep's helicoid walls (and other procedural faces) are refused `Unsupported:Nurbs` today, which blocks 18 of CO24's 21 screw cases (all cuts). Intersect and classify them certified per 04 §1 (12-01), or convert exactly to NURBS where the pin does; pin first (74 "CO24 as built") | CO24 | — | Opus |
| BO32b | ssi | Helix cuts of a procedural face: a rod about a screw's axis cuts its walls along helices, refused `SsiPair` `Uncertified`/`Unresolved` where a helix leaves its face (BO32 as built, Open). Find and fix the cause in scx-ssi, certified, with closed-form volumes; refuse what is left by a sharper name; pin first | BO32 | — | Opus |
| BO32c | bodyq | Classify against a procedural face: a body query's ray that meets a screw wall refuses `Unsupported:Nurbs` (scx-bodyq `pick`), so a rod about a screw's axis cutting a whole turn of thread is refused after its helices are certified (BO32b as built, Result). Cast the ray against the wall's certified net within its bound; certified or refused by name; closed-form volume `turns pi (36 - 30.25)` | BO32b | — | Opus |
| BO32d | boolean | The half roll less a ball whose pole is 1e-6 inside the roll's outside: since BO32b the curves certify, and at turns 1e-8 and 1e-3 the Boolean stops at `classify_seeds`, at 0.01 and 0.03 at `imprint_loops` (16 cases of `a_ball_with_its_poles_on_or_near_a_rolls_face_is_cut`, listed there as known). Find the cause (a missed small loop about the pole is the first suspect); build at the closed form or refuse by name | BO32b | — | Opus |
| BR11 | brep | Draft methods merging faces on one surface across an edge and edges on one curve at a free vertex, with a protected-edge set; called by the Boolean's build stage | — | — | Sonnet |
| SF1 | surface | Curves projected along a direction and dropped along the normal onto a surface (`project_curves`, `drop_curves`): closed forms now (a line or circle onto a plane, a line onto a cylinder or cone along its axis), the fitter for the rest. Home: `scx-surface`, because the map is curve against surface with no view and no topology; the restriction to a face's trim is `scx-bodyq`'s existing curve-onto-body projection (01 row for bodyq). Not `scx-hlr`, whose projections are view-dependent visibility | general curves wait on the fitter | — | Opus |
| DT4 | difftest | The step-7 outcome difftest: t_slice widened to every step-7 entry and constructor, each side judged against truth, pin defects in `pin_defects.rs`, work rows in `slice_work.txt` | BO11, MK4 (first rows); grows with each task | — | Sonnet |
| BB1 | bench | The perf rows of §8.3 before and after each step-7 task: work counts against the pin with side-channel instrumentation, no committed counters | DT4 | — | Sonnet |
| MK4 | make | `revolve` of line and arc profiles, full and partial: plane, cylinder, cone, sphere, torus built directly with exact and `OnChart` pcurves; segments on the axis and interior axis touches (WR-590, horn torus) become pole vertices; the plane snap rule; `Refused(CrossesAxis)` only for a true crossing; `revolve_sheet`; WR-590 ported as a build test | SM1b for poles (built) | — | Opus |
| MK4b | make | `revolve` of other curves onto the procedural revolution kind | step 5 procedural kinds | — | Sonnet |
| MK5 | make | `sweep` of a line-and-arc profile along a line-and-arc path: walls by kind, closed-form mitres, one Draft, no stitch; the planar path is this case | MK4 | make → ssi (mitre conics) | Opus |
| MK6 | make | `screw` on the procedural sweep kind: the radial law (`O/sweep.rs:1824-1871`), `Walls::{Pieces, Joined}` (the app's `join_spline_walls`), an exact cylinder for a profile line along the axis | step 5 procedural kinds | — | Opus |
| MK7a | make | `frames`: rotation-minimising frames in closed form on lines, arcs and helices, least rotation at corners; port the stations tests | — | — | Sonnet |
| MK7b | make | `sweep` along a general path and the controlled sweep on the procedural sweep kind, with `PathFrame`'s twist, end scale and one or two rails with `RailFit` (`A/sweep_path.rs:34-68`) | MK7a, step 5 procedural kinds | — | Opus |
| MK8 | make | `sweep_solid`: the whole-body sweep from HL5's silhouettes and the cellular merge | HL5, BO12, MK7b | make → hlr, make → boolean | Opus |
| MK9 | make | `pair`: section pairing by the cyclic least-cost alignment, exact within a fixed cell limit, else the banded answer marked `Unproven` (Q5) | — | — | Opus |
| MK10 | make | `loft` with the certificate: skinning through the step-5 constructor, `span_bound` ported, local re-skin per added station, `Raise` on an unproved span | MK9, step 5 surface construction | — | Opus |
| MK10b | make | Rails: one and two rails, the warp for three or more, the two-rail sweep; certified by MK10 | MK10 | — | Opus |
| MK11 | surface, make | Coons (four exact boundaries, compatibility, certified deviation), Gordon, n-sided (its sheet built with shared sides known: no stitch); `face` bounds them; G1 joins certified or `Unproven` | knot insertion and degree elevation in `scx-nurbs-surface`; Gordon also MK10's constructor | — | Opus |
| MK11g | make | Certified G1 inner joins for MK11's n-sided fill: the normal-continuity bound across each shared side proved by interval enclosure (`certify`), `Unproven` where the bound does not close; needed by research 80's BL14b corner fill | MK11, MK11b | — | Opus |
| MK12 | make | `section_blend` with Hermite ends G0-G3 | step 5 surface construction | — | Sonnet |
| MK12b | make | Sheets between sheets (`blend_edges`, `fillet_sheets`, `fillet_crossing`) | MK12, BO14, SM9 for NURBS sheets | — | Opus |
| MK13 | make | `radial`: the hollow cone built directly (outer, inner, annular caps) with no stitch or subtract | — | — | Sonnet |
| MK14 | make | `prism` and `sheet` over several planar regions; port `O/prism.rs` and `prism/tests.rs` truths | — | — | Sonnet |
| MK15 | make | `face` on an analytic surface by a uv box or a planar region in uv; iso-line edges exact (lines and circles) | — | — | Sonnet |
| MK15b | make, nurbs-surface | `face` on a NURBS surface: iso-curve extraction in `scx-nurbs-surface` (exact, by knot insertion to full multiplicity; `NurbsSurface::iso`, already built); bounds other than iso lines wait on step 5's curve-on-surface kind | MK15; knot insertion | — | Sonnet |
| MK16 | make (tests) | The closed-form make table: the ops 26-case table, Pappus, cornered and stations truths, against T9 | MK4, MK5 | — | Sonnet |
| MK17 | make | `ruled` between two curves (lines and coplanar arcs exact by kind; others a degree-1 NURBS after compatibility) and `reverse` of a sheet as a Draft method (`O/surface.rs:340, :366`) | knot insertion and degree elevation (for NURBS curves) | — | Sonnet |
| DF1 | deform | Crate; `deform` with the exact image rules of §5.5 on analytic faces; `Refused(MeetsAxis)` | step 5 volume maps (bend, twist and unbend only) | deform → surface, brep | Opus |
| DF2 | deform | Faces with no exact image onto the in-volume procedural kind | DF1, step 5 procedural kinds | — | Sonnet |
| DF3 | deform (tests) | Jacobian volume closed forms, bend ∘ unbend = identity, derivatives against finite differences in exact arithmetic, the pin's map tests | DF1 | — | Sonnet |
| RP0 | difftest | Count, over the corpus's untrusted records, what the SMLib healer (`heal_made`, `K/topology/brep/p10.rs:546`, from `solidcore-convert/src/brep.rs:317`) changes: records it alters, by defect class, and how many then pass the check that failed before. Its result decides Q7 finally | — | — | Sonnet |
| RP1 | repair | Crate; `heal` with items per defect; short-edge clusters and squeezes on lines and planes exactly | SU6 (built) | repair → surface, brep, check (findings) | Opus |
| RP2 | repair | B-spline ends: interval enclosures (`scx-nurbs`'s `eval_over`, built), control-point moves, GAP_SHARE certified on SU6; zero-length piece cutting | RP1 | — | Opus |
| RP3 | repair | Sliver collapse by certified coincidence | RP1 | — | Opus |
| RP4 | repair (tests) | Port the 18 ops heal tests as truths; one-defect recipes at δ = 10·acc, acc, acc/10 | RP1-RP3 | — | Sonnet |
| RP5 | repair | `sew` within a gap over `scx-stitch`: the kept edge's accuracy is the certified gap, recorded; `TooFar` past it | RP1 | repair → stitch | Opus |
| RP6 | repair | `patch_holes`: plane faces exactly; otherwise MK11's patch meeting the neighbours G1, `Unproven` where uncertified; sewn in by RP5 | RP5, MK11 | repair → make | Opus |
| RP7 | repair | `rebuild_analytic`: a NURBS face proved to be a cylinder, cone, sphere or torus goes as that surface; refuted or undecided faces listed and kept | RP1, MK10's certificate module (portable before the loft) | — | Opus |
| RP8 | repair | `repair(&[Step])`: the steps in order, `Changes` composed, `Skip` mode across steps; the app's Repair Part as a step list | RP1, RP5 (RP6, RP7 as they land) | — | Sonnet |

### 7.1 Graph and critical path

```
LY2 (first: before DF1 and RP1 create crates)
BO10 ──> BO10b ──┬─> BO11 ──> DT4 ──> BB1
                 ├─> BO20
                 └─> BO12 (with BO25) ──┬─> BO15 ──> BO15b
                                        ├─> BO16 ──┐
                                        └─> MK8 (HL5, MK7b)
BO13 ──> BO13b ──────────────────────────────────┴─> BO16b <── SF1
BO25 ──> BO14 ──> MK12b
BO17, BO18, BO21, BR11 alone;  BO21 ──> BO22 (tracing: SM6b);  BW3 ──> BO19
BO23 (SM9, fitter, NURBS ray);  BO24 (fitter)
MK4 ──┬─> MK5 ──> MK16
      └─> MK4b (procedural kinds)
MK7a ──> MK7b (procedural kinds) ──> MK8;  MK6 (procedural kinds)
MK9 ──> MK10 (surface construction) ──> MK10b;  MK11, MK12 (surface construction) ──> MK12b
MK13, MK14, MK15 alone;  MK15 ──> MK15b;  MK17 (knot insertion)
DF1 (volume maps) ──┬─> DF2 (procedural kinds)
                    └─> DF3
RP0 alone (decides Q7)
RP1 ──┬─> RP2 ──┐
      ├─> RP3 ──┴─> RP4
      ├─> RP5 ──> RP6 (MK11)
      ├─> RP7 (MK10's certificate module)
      └─> RP8 (with RP5)
```

- **Can start now (17 rows, plus a module):** LY2, BO10, BO13, BO17, BO18, BO21, BO25, BR11, SF1 (closed forms), MK4,
  MK7a, MK9, MK13, MK14, MK15, RP0, RP1, and MK10's certificate module on its own (for RP7).
  Checked against main: BO18's wire body exists (`scx-brep` shells list wire edges); MK15 is
  narrowed to analytic surfaces, because iso extraction on NURBS surfaces is not in
  `scx-nurbs-surface` yet (MK15b); RP2's B-spline enclosures exist (`scx-nurbs/src/eval_over.rs`)
  and SU6's gaps exist (`scx-surface/src/gap.rs`), so RP2 is ready once RP1 lands.
- **Startable once a step-7 or step-6 row lands:** BO10b, BO11, BO12, BO13b, BO14 to BO16b, BO19
  (BW3), BO20, BO22's stated and closed-form halves, DT4, BB1, MK5, MK16, RP2 to RP5, RP8.
- **Waits on step 5:**
  - BO23 on SM9, the pcurve fitter and step 5's ray against NURBS;
  - BO24, SF1's general curves and BO13b's general curves on the fitter; BO22's tracing on SM6b;
  - MK4b, MK6, MK7b and DF2 on the procedural kinds;
  - MK10, MK10b, MK12 on step 5's surface construction; MK11, MK15b and MK17 (NURBS curves) on
    knot insertion and degree elevation; RP6 on MK11;
  - DF1 on the volume maps.
- **Waits on step 6:** BO19 on BW3; MK8 on HL5.
- **The critical path to "done when"** is BO10 → BO10b → BO12 (with BO25) → BO15 and BO16, with
  DT4 growing beside it. BO10 can fail on main today; BO10b fixes what it finds before BO12 builds
  on the pipeline. The NURBS Boolean (BO23) is outside the analytic gate, as in step 4.
- **Step-8 families that can start early:**
  - `scx-mesh` (mesh to body; make, tess, mass): now, on MK3 and MK14.
  - `scx-sheetmetal` (develop, fold): once MK4 lands. The pin's develop uses its own maps
    (`K/develop/fold.rs:60-90, :412`), so it waits on no deform row; bends are cylinders.
  - `scx-taper` (draft walls, the pin's `taper.rs` and `taper_walls.rs` for line and arc profiles,
    which are exact): once MK5 and BO12 land; offsets of non-planar walls wait on step 5's offset
    kind.
  - `scx-local` (move, replace and delete faces with heal; the defeature removals `remove_faces`,
    `remove_feature_with_crossing_patches`, `remove_round_junction`, `remove_ring_groove`;
    `A/delete_face.rs`): once BO12, BO25 and BR11 land.

### 7.2 Amendments to 01 in this branch

LY2's design changes four rows of 01's crate table (`docs/01-architecture.md`), amended in this
branch:

- `scx-boolean` (row at :100): depends on bodyq, ssi, mass; the stitch edge is dropped (Q2).
- `scx-deform` (:102): the bend, twist and unbend maps (no B-spline volume, Q6); depends on brep and
  surface; no stitch (topology is unchanged) and no check (the result contract runs outside).
- `scx-make` (:103): adds ssi (MK5's mitre conics).
- `scx-repair` (:104): the certified heal, sew within a gap, hole patches and analytic rebuild, none
  needing Booleans; depends on stitch, check, make and surface (n-sided patches); the boolean edge
  is dropped. 01 placed it at layer 8 for Booleans it does not need; it stays at layer 8 because
  RP6 depends on make.

## 8. Truth tests per task

### 8.1 The Boolean algebra (BO10)

On every pair (A, B) and triple (A, B, C) of the testkit's Boolean recipes (T12) and convex recipes,
with `≡` meaning: equal volume and area to 1e-9 relative (by `scx_mass`, within the Estimate's
bound), the same T10 classification at 1,000 seeded points outside the band, the contract passing,
and the same count of shells and regions.

| Property | Statement | Notes |
|---|---|---|
| Commutativity | A ∪ B ≡ B ∪ A, A ∩ B ≡ B ∩ A | ids differ (`a`'s are kept); not compared |
| Shared-edge collars | for coaxial collars that meet along a shared circular edge or overlap over a length ℓ: A ∪ B ≡ B ∪ A, and vol(A ∪ B) = vol(A) + vol(B) − πr²ℓ, in both operand orders | the radial order at the shared edge, which the pin retries for (R2); the #20408 test (`tests/boolean.rs:50-75`) is mandatory: as a testkit recipe of its geometry now, and its own two records through DT4 once they can be read |
| Idempotence | A ∪ A ≡ A, A ∩ A ≡ A, for A and a translated copy A′ = A (two bodies) | the pipeline path, not BO20's shortcut |
| Self difference | A − A′ = ∅ | the pin's `boolean_api.rs:483`; also the empty-result refutation |
| Absorption | A ∪ (A ∩ B) ≡ A, A ∩ (A ∪ B) ≡ A | |
| Partition | vol(A − B) + vol(A ∩ B) = vol(A); (A − B) ∪ (A ∩ B) ≡ A | |
| Inclusion-exclusion | vol(A ∪ B) = vol(A) + vol(B) − vol(A ∩ B) | the pin's `tests/boolean.rs:3585` |
| De Morgan within a box X ⊃ A ∪ B | X − (A ∪ B) ≡ (X − A) ∩ (X − B) | |
| Associativity | (A ∪ B) ∪ C ≡ A ∪ (B ∪ C), same for ∩ | |
| Distributivity | A ∩ (B ∪ C) ≡ (A ∩ B) ∪ (A ∩ C) | |
| N-ary order | `boolean_all` over every permutation of 4 operands ≡ one another | BO11, BO12 |
| Rigid motion | T(A ∘ B) ≡ T(A) ∘ T(B) for a rotation and a far translation (1e6) | replaces the pin's origin shift |
| Determinism | every result encoded by `scx-record` is bit-identical over two runs | |

A property is asserted only where every Boolean it uses is built. A pair where one side is built and
another is `Unsupported` is counted and printed, so the suite measures coverage as well. The
collars and #20408 are the exception: they must pass before BO10b closes.

### 8.2 Per task

| Task | Truths | Pin tests to port |
|---|---|---|
| BO10b | every BO10 failure fixed or filed with a typed cause; an empty result with a witness vertex is `Defect(EmptyRefuted)` on a recipe built to provoke it | `O/boolean.rs` refutation tests; `boolean_api.rs:483, :509` |
| BO11, BO12 | §8.1 n-ary order; closed-form volumes of unions of k boxes and k cylinders; cells counted against the arrangement of the operands (a closed form for boxes); the collars in every operand order | `O/boolean.rs:477, :489, :503`; `tests/boolean.rs:2948, :2990, :500, :50` |
| BO13, BO13b | the target's volume unchanged; section edges lie on both operands (certified gap); faces split into the closed-form count for a box imprinted by a cylinder; regions bounded by curves have their closed-form areas | `wr_619_imprint_skips_collapsed_definition` (outcome only); `split_face_by_curves` tests asserting areas |
| BO14 | section areas in closed form: plane through a sphere, cylinder, torus, box; the section's boundary on both surfaces | `planar_section.rs` tests that assert curves; `face_section` tests |
| BO15, BO15b | vol(front) + vol(back) = vol(body); each side's classification by the half-space oracle; a short tool refused | `tests/boolean.rs:3528`; split tests asserting volumes; `ToolStopsShort` tests |
| BO16, BO16b | the kept regions' areas in closed form; a pick on the cut refused | `tests/trim.rs:371`, `:627`; `trim_by_dropped_curves` tests asserting areas |
| BO17 | 2-D areas by the shoelace and arc segment formula, in exact rationals where the inputs are | `boolean2d` tests asserting areas |
| BO18 | intersection curves of box and cylinder, sphere and sphere, plane and torus in closed form | `intersect_faces_read_only` (9) |
| BO19 | gap and depth brackets contain the closed-form distance and penetration of spheres, boxes | — |
| BO21 | a true fact gives the same result as no fact, in less work; a false fact is `Refused(FalseFact)` | — |
| BO22 | tangent sphere-in-cylinder, cylinder-on-plane: closed-form volumes; the contact curve on both | `tests/boolean.rs` tangent cases, `curved_sliver_coincidence` |
| BO23 | the 73 §9 NURBS truths (SM0) as Boolean volumes | BO5's tests turn into results (SM9) |
| BO25 | a section sheet's area; laminas counted against the closed form | — |
| BR11 | merged faces' area equals the sum; protected edges survive; the contract passes | `A/heal.rs` tests asserting outcome |
| SF1 | a circle projected onto a plane along a direction is the closed-form ellipse; a line dropped onto a cylinder along its axis is a line | `project_curves`, `drop_curves` tests asserting geometry |
| MK4 | Pappus: volume 2π·x̄·A and area 2π·x̄·L per profile; a full sphere, torus, horn torus and frustum; poles valid by the contract; a true crossing refused | ops table :298, :302; `wr_590` (a build test: three faces and the Pappus volume); `api_brep.rs:1735`; `issue_2905:158` |
| MK5 | area × length on straight runs, Pappus on arcs, the mitre's exact conic | `sweep_cornered.rs:112, :178, :363`; ops table :307, :320, :343 |
| MK6 | Pappus for a square thread, the wall exactly on the screw surface; a law's offsets at its turns | `screw_sweep.rs:271`; ops table :474, :492 |
| MK7a | torsion of a helix frame, identity on lines, rotation on arcs, to 1e-12 | `sweep_stations.rs:74, :505` |
| MK7b | a twisted square prism's volume (twist preserves area); an end scale s gives the frustum volume; rails as MK10b | the app's `sweep_path.rs` tests asserting volumes |
| MK9 | the optimum against a brute-force search on small sections; pairing invariant under rotation of the start vertex; a banded answer that avoids its band edge reported as proven | `fork_ea59e9c_section_orders` (23) as outcomes |
| MK10 | the cylinder through stacked circles; the frustum on a straight rail; the certificate's bound above an exact sample on every span | ops `sweep.rs:1359, :1334, :1398`; `loft_rails.rs:147`; `certificate.rs:1658, :1678` |
| MK11 | the bilinear patch of four lines; a sphere octant from three arcs; a flat pentagon | `gordon.rs:866`; `O/surface.rs:543, :668`; `n_sided.rs:276` |
| MK12 | two G0 sections give the ruled surface; quadratic sections give the quadratic | `section_blend.rs:47, :132` |
| MK13 | hollow cone volume in closed form | `local_operation.rs` radial tests asserting volume |
| MK14, MK15, MK15b | area and volume per region; iso edges on the surface exactly | `prism/tests.rs` (73) where they assert quantities; `O/../tests/prism.rs` (35) likewise |
| MK17 | the ruled surface between two parallel lines is the plane strip of closed-form area; reversing twice is the identity | `ruled`, `reverse_sheet` tests asserting outcome |
| DF1, DF3 | the bent block's volume ∫ (u/d) dV in closed form; bend ∘ unbend = identity on points to a stated bound; plane cases exact by construction | `bend:1567, :1580`; `twist:1078, :1089`; `unbend:1488, :1500`; `p1:2660, :2918, :3053`; `bend:1775` |
| RP0 | none: a count, printed and recorded | — |
| RP1-RP4 | the check passes; no accuracy grew; `|ΔV| ≤ area × largest bound`; counts in closed form | all 18 of `O/../tests/heal.rs` except `:1402` (Q7) |
| RP5 | a box with one face moved off by δ < gap sews to a solid whose volume is within area × δ; each sewn edge's recorded accuracy contains the closed-form gap; δ > gap is `TooFar` | the app's `repair.rs` tests asserting outcome |
| RP6 | a box less one face patched back: the exact volume; a cylinder's missing cap patched planar; a curved hole's patch with its G1 bound recorded | `A/fill.rs` and `fill_general_tests.rs` tests asserting areas or continuity |
| RP7 | a NURBS cylinder, cone, sphere and torus rebuilt as the analytic surface; a perturbed one refuted and kept | the app's repair rebuild tests |
| RP8 | the step list in order equals the entries composed by hand, bit for bit | — |

### 8.3 Work counts for Q5 and R2 on large and hard inputs

The perf rule asks for before and after counts of added work. Two rulings add work in some cases;
BB1 measures them, with side-channel instrumentation in local runs (no committed counters), and
reports each as a table against the pin.

- **R2 (no union retry).** What is measured: per union, the work units charged (`Report.work`) and
  wall time in scx, against the pin's total for the same union including every attempt
  `union_copies` makes, the operand copies, the witness copy, and `matched_tolerances`' trial copy
  and Level2 check (counted by wrapping those calls in the bench harness, not in the pin's code).
  Inputs: DT4's Boolean recipes; the #20408 collars and BO10's collar recipes in both orders (the
  cases that take the pin's retry); and the largest corpus unions. The expected result is less
  work in scx on every case the pin retries, because scx runs once. The risk measured is the cost
  of BO12's geometry-only radial ordering at shared edges (sorting faces about an edge by exact
  tangent comparison, then curvature where tangents agree): counted as comparisons per shared
  edge, with the worst case on the collars. A rise above 10% against the slice's baseline on
  recipes with no shared edges fails, as the t_slice work rule does.
- **Q5 (exact pairing within a fixed limit, then banded).** What is measured: cells visited per
  section pair, by the exact search and by the band, against the pin's count on the same sections;
  and how many corpus lofts reach the band at all. Inputs: every loft in the corpus, plus generated
  section pairs of 10, 100, 1,000 and 2,000 vertices. The exact search costs O(mn log n) cells; the
  pin's MAX_CELLS of 4e6 (`loft_sections.rs:80`) is kept as the fixed limit so the branch taken is
  the pin's, and scx's added work is the band's proof check (whether the walk touches the band's
  edge), linear in the walk. BB1 records the cell counts before MK9 (the pin) and after.

## 9. Open questions

**Q1. Step 5 has no rows for the fitter, the procedural kinds, surface construction, the volume
maps or the ray against NURBS. Who writes them?**

- Recommend: the coordinator asks for one step-5 widening note (like 73 for the SSI) that gives
  these five their rows before step 7's waiting tasks are briefed. Step 7's tasks cite them by
  name until then. Seventeen of this note's 56 rows (and MK10's certificate module) can start now,
  and about 20 more wait only on other step-6 or step-7 rows.
- Against: a planning note for five large pieces delays them by a review cycle. Mitigation: the
  analytic step-7 rows (§7.1, "can start now") keep builders busy for that cycle.
- Answered by 77 (11-28): `research/77-step5-widening.md` gives the five pieces their rows (§7)
  and the step-7 rows each one unblocks.

**Q2. Does `scx-boolean` depend on `scx-stitch`?**

- Recommend: no. layers.txt already orders boolean below stitch, and the slice builds without it
  (BO3: known topology, no stitch). Every step-7 entry builds its topology from the imprint, and the
  pin's uses of stitch inside the Boolean (`boolean_2d`'s `StitchFaces`, the planar path) are
  replaced by known topology (BO17, MK5). LY2 removes the edge from 01's table.
- Against: some later entry (trimming sheets that only nearly meet) may want to sew. Mitigation:
  such a case is two operations at the caller's level (stitch, then Boolean), and the Boolean
  stays lower. `scx-repair` does keep its edge to `scx-stitch` (RP5's sew), and adds one to
  `scx-make` for RP6's patches (§7.2).

**Q3. A revolve profile that touches or crosses the axis.**

- What the pin does (READ): WR-590 is an interior touch: the profile meets the axis at one point
  inside it and leaves on the same side, so the revolve is a horn torus pinched at a pole. The pin
  splits the profile at the touch (`PC/p3/sweeps.rs:181-194`) and builds both halves, giving three
  faces and the Pappus volume. A true crossing, where the profile passes to the other side, is
  refused (`K/sweep/rotational_sweep_geometry.rs:364`).
- Recommend: the same split by meaning. MK4 makes an interior touch a pole vertex shared by the
  faces on either side of it (no split into two bodies: one solid with a pole, which `scx-brep`
  holds), and refuses only a true crossing with `Refused(CrossesAxis { at })`. WR-590 is ported as a
  build test: three faces, the Pappus volume, the contract passing.
- Against: a touch the input states only to within coincidence may be a crossing by a hair.
  Mitigation: the decision is the sign of the profile's distance from the axis on each side of the
  touch, decided by certified bounds; a touch that cannot be decided is `Unproven`, never guessed.

**Q4. N-ary Booleans: a fold now and the cellular merge later, or only the cellular merge?**

- Recommend: BO11's balanced fold now (small, starts at once, gives DT4 rows), replaced by
  selection over BO12's merge when it lands; the fold's tests stay as the oracle for the merge.
- Against: two implementations of one entry is waste, and a fold's intermediate bodies cost
  memory and work. Mitigation: BO11 is a few dozen lines over `boolean`; BB1 measures fold against
  merge before the fold is removed.

**Q5. Loft pairing: the pin falls back to a banded walk past 4e6 cells, which may miss the optimum.
Keep it?**

- Recommend: keep both, with the answer's status stated. The exact search runs up to a fixed
  per-operation cell limit (the pin's 4e6, a constant of the operation, not the remaining budget,
  so the branch taken is a function of the input alone, R6). Past it, the banded answer
  (`loft_sections.rs:1161-1336`) is returned with its bound: `Proven` when its walk does not run
  along the band's edge (the pin's own test that the band held the optimum), otherwise `Unproven`,
  with its cost as an upper bound on the optimum. Not `Exhausted`: an answer exists and is good.
  It is deterministic because the band is computed from the input.
- Against: an `Unproven` pairing may be worse than the optimum, and callers must handle the status.
  Mitigation: 4e6 cells is 2,000 by 2,000 vertices, far past CAD profiles; §8.3 counts how many
  corpus lofts reach the band at all.

**Q6. Is `scx-deform` in step 7 at all?**

- Recommend: yes, but narrow: DF1 to DF3 on the bend, twist and unbend maps only, and no B-spline
  volume (a stub in the pin, with no caller). The body operation is new capability, the pin's app
  has none, so it is last in priority among step-7 rows.
- Against: a crate with no caller is speculative work, and 01's "done when" does not name deform.
  Mitigation: DF1 is small once the maps exist, and sheet metal may want bend-of-body later; if
  step 5's volume maps slip, DF moves to step 8 without blocking anything.

**Q7. Port the SMLib healer?**

- Recommend: no. It widens tolerances by model-size buckets and gap gains (R3), samples gaps
  (R10), and is reached only from untrusted record conversion. Its useful parts are queries that
  SU6 and `scx-check` already do, and its seam fixes are `finish`'s and stitch's jobs.
- Against: some imported records may need its fixes to become valid, and the converter
  (`scx-import-sc`) may then refuse designs the pin opens. Mitigation: RP0 counts, before this is
  final, how many corpus records `heal_made` changes and how many of those then pass the check;
  each class it really fixes becomes a typed repair item (RP rows), certified.

**Q8. Repair keeps the pin's run-time "check before and after, keep if better" gate?**

- Recommend: no. Every edit is certified, so validity follows by construction; the tests assert
  the full check on every result. A run-time check costs two full checks per repair and hides bugs
  by rolling back.
- Against: a certified local edit can still break a global property (two squeezed clusters making
  faces cross). Mitigation: RP4 includes the adjacent-cluster recipes, and an interaction found
  there becomes a typed cause checked before the edit, not a rollback.

**Q9. A Coons or n-sided patch that may fold: the pin samples a 5×5 grid. What does scx do?**

- Recommend: certify the normal's sign over the patch by the Bernstein form of the cross product's
  component along a reference direction (exact on polynomial patches). A patch that fails is
  `Refused(Folds)` with the uv where it fails; one the budget cannot decide is `Unproven`.
- Against: the certificate costs a degree-(2p−1)·(2q−1) Bernstein form per patch. Mitigation: it is
  computed once per construction, and it replaces a grid that can miss folds.

**Q10. The revolve's analytic candidates: what of a cone whose height is below the pin's
MIN_HEIGHT (#17085)?**

- What the pin does (READ): it does not refuse. Below the floor, or when any analytic construction
  fails, the candidate is dropped and the face keeps its revolution surface or B-spline
  (`K/sweep/analytic_revolution.rs:26-30, :333`).
- Recommend: no fixed floor, and every line or arc profile gets its analytic surface. The plane snap
  rule (§3.6): a profile line whose two ends lie at axial heights within the coincidence
  (max(res, acc₁, acc₂)) of each other revolves to a plane normal to the axis at the start
  vertex's height; the end vertex's measured distance from that plane is recorded as its accuracy.
  Any other line is a cylinder (both ends at one radius within coincidence) or a cone, however
  low.
- Against: a near-flat cone is ill-conditioned for later SSI. Mitigation: SM2 and SM4 handle it by
  certified bounds; a conditioning warning is recorded, never a refusal or a fallback surface.

## 10. Against this plan

- **The plan's analytic gate is narrow.** Most SolidCraft designs that need step 7 have NURBS faces
  (lofts, fillets from step 8's blends, imported splines), and BO23, MK10 and MK11 wait on step 5.
  Against that: the analytic rows build the pipeline that BO23 widens, and DT4 rows measure each
  widening. The step's "done when" is met on analytic recipes first, as step 4's was.
- **BO10 may find a long tail.** The algebra suite will pass on few pairs at first (coincident faces
  everywhere in A ∪ A′). That is its purpose. If it delays BO12 badly, BO12 starts on the subset
  that passes and BO10 failures become issues.
- **The cellular merge is a big rewrite of a working Boolean.** BO12 changes the core of the slice.
  Against that: the slice already classifies by connected piece sets with membership, so BO12 is a
  generalisation of stage 6's labels from two operands to n, and the slice's tests are its first
  oracle.
- **Differing from the pin where it is not truth** (Q3's single solid with a pole, Q5's status on
  the banded answer, Q10's cone where the pin keeps a B-spline) moves difftest outcomes. Each is
  recorded in DT4 as a by-design difference with its reason, never as a pin defect.
- **No sampling anywhere is ambitious.** R10 replaces every sampled acceptance with a proof. Where a
  proof is not yet available (G1 on n-sided patches, which the pin also does not certify), the
  answer is `Unproven` with its bound, which callers must handle.
- **Make in one crate is large.** Revolve, sweeps, lofts and patches together are about 60,000 pin
  lines. Mitigation: modules per construction, and the geometry (Coons, Gordon, n-sided, the volume
  maps) lives in `scx-surface`, so `scx-make` holds topology only.

## 11. Proposed 04 rows (ruled by the coordinator, for Brett's review)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-28 | Ruled 11-28 (coordinator), for review | **Step 7 plan.** `scx-boolean`'s entries (`boolean`, `boolean_all`, `merge`/`select`, `imprint`, `imprint_curves`, `split`, `split_faces`, `section`, `trim`, `planar`, `intersect`, `interference`, `boolean_given`) are one pipeline (R1), take `&Brep` and return `Done<C>` (`interference` returns a decided `Interference`); proof is the default of `boolean`, not a mode, and an empty result with a witness inside is `Defect(EmptyRefuted)` (a ported postcondition); no retry, operand swap or rebuild (R2: the pin's one retry is `union_copies`, which every app union goes through; BO12's geometry-only radial order at shared edges replaces it, and the #20408 collars are a mandatory truth); no tolerance ladder (R3). BO10b fixes what BO10 finds before BO12; BO13 runs before BO12, rework accepted. Face and edge merge are `scx-brep` Draft methods (BR11). Tasks: 75 §7 | The pin's modes and retries are the hazards; one pipeline means one set of proofs. Against: entries with different needs (2-D Boolean) may be faster alone; and the retry hides an order dependence BO12 must remove; BB1 measures both (75 §8.3) | 75 §1.2, §2.6, §8.3 |
| 11-28 | Ruled 11-28 (coordinator), for review | **Make builds exactly.** Constructors build the analytic kind directly where one exists (R4); otherwise the step-5 procedural kind; NURBS only where the operation is a fit, with a certificate. Choice by a predicate on the input before building (R5). `Made<R>` with typed face records replaces out-params (R7); no `cap: bool` or integer cap modes; no stitch in constructors, including n-sided patches (shared sides known). Added: `ruled` and `reverse` (MK17), the screw's radial law and joined walls (MK6), the sweep's twist, end scale and rails (MK7b), `face` on analytic surfaces now and NURBS after iso extraction (MK15, MK15b) | Removes build-then-recognise sampling and its fallbacks. Against: more code paths than one general sweep; each is small and closed-form tested | 75 §3.6, §4.6 |
| 11-28 | Ruled 11-28 (coordinator), for review | **Revolve splits at an interior axis touch and refuses only a true crossing.** A touch (WR-590, a horn torus) becomes a pole vertex in one solid; a crossing is `Refused(CrossesAxis)`, remedy `ChangeInput`; segments on the axis become pole vertices; WR-590 is a build test. No MIN_HEIGHT floor: the plane snap rule makes a segment perpendicular to the axis within coincidence a plane, every other segment a cone; the pin's kept revolution surface or B-spline is not ported | Matches the pin's meaning (it splits a touch and refuses a crossing) with exact surfaces. Against: a touch within coincidence of a crossing; decided by certified bounds or `Unproven` | 75 §3.6, Q3, Q10 |
| 11-28 | Ruled 11-28 (coordinator), for review | **Loft pairing is exact within a fixed per-operation cell limit, then banded with its status**: past the limit the banded answer is returned, `Proven` if its walk avoids the band's edge, else `Unproven` with its cost as the bound (never `Exhausted`); deterministic since the band is a function of the input. Certificates have a fixed per-operation budget and record `Raise` on an unproved span, never `RailPastStationCap` | Keeps the pin's good answer on large sections and states what is proved. Against: callers must handle `Unproven`; 75 §8.3 counts how many corpus lofts reach the band | 75 §4.6, Q5, §8.3 |
| 11-28 | Ruled 11-28 (coordinator), for review | **Repair is a list of certified steps.** Separate entries `heal` (the certified healer, items per defect, `Skip` mode, no accuracy grows), `rebuild_analytic` (only where a certificate proves the analytic surface), `sew` within a gap over `scx-stitch` (each sewn edge's accuracy is its certified gap, recorded; the pin's 2× factor not ported) and `patch_holes` (plane exact; else MK11's patch G1, `Unproven` where uncertified), and `repair(&[Step])` for the app's Repair Part, replacing `RepairOptions`' bools. No run-time check-compare gate; no global `set_heals_tolerance_defects`. The SMLib healer is not ported unless RP0's count of what `heal_made` fixes on the corpus shows a class worth a certified item | Certified edits make the gate redundant; steps make the options data. Against: imported records may need SMLib fixes; RP0 counts them first | 75 §6.5, Q7, Q8 |
| 11-28 | Ruled 11-28 (coordinator), for review | **Deform is narrow in step 7**: bend, twist and unbend maps (geometry in `scx-surface`), `scx_deform::deform` with exact images decided by kind and frame and the procedural in-volume kind otherwise; no B-spline volume; depends on brep and surface only. Supersedes 01's `scx-deform` row (01:102), amended in this branch | The pin has no body deform and a stub B-spline volume. Against: no caller; it is last in priority and may move to step 8 | 75 §5.5, Q6, §7.2 |
| 11-28 | Ruled 11-28 (coordinator), for review | **Layers (LY2).** `scx-deform` after `scx-hlr`; `scx-repair` after `scx-make`; no `scx-boolean` → `scx-stitch` edge; new edges: `scx-make` → `scx-ssi`, `scx-hlr`, `scx-boolean`; `scx-repair` → `scx-stitch`, `scx-check`, `scx-make`, `scx-surface` (no `scx-boolean`); `scx-deform` → `scx-brep`, `scx-surface`. 01's rows for boolean, deform, make and repair (01:100-104) are amended in the same branch | Matches layers.txt as it stands and the built slice. Against: a later Boolean entry may want to sew; it composes at the caller | 75 §7, §7.2, Q2 |
| 11-28 | Ruled 11-28 (coordinator), for review | **The Boolean algebra suite (BO10) is the step-7 gate's property half**: the §8.1 properties on every built pair and triple, including coaxial shared-edge collars in both operand orders and the #20408 collars (mandatory), judged by volume, area, the T10 oracle, the contract and run-twice bits | The pin has one commutativity check; properties catch what recipes miss. Against: it will fail widely at first; BO10b fixes the slice's failures before BO12, the rest become issues | 75 §8.1 |

## 12. What this note did not do

- It did not build or run the pin, measure any work count, or run any scx code.
- It did not read copyleft kernels; every algorithm named is from the pin (Apache-2.0 here) or a
  published source (The NURBS Book, Farouki-Rajan, Higham).
- It did not plan step 5's fitter, procedural kinds, surface construction, volume maps or ray
  against NURBS (Q1), nor step 8's families beyond naming their early starts.
- It did not check the testkit recipes' coverage of step-7 cases; DT4 and BO10 will.

## 13. As built

### 13.1 RP0 as built (11-28)

**What was run.** `crates/scx-difftest/examples/heal_count.rs` (`cargo run --release -p
scx-difftest --example heal_count`, deterministic, no counters in any library). Each record is
built twice through the pin's `solidcore-convert` (`to_kernel_body`): trusted (no healer) and
untrusted (`heal_made` runs). Both bodies go through the pin's `check_brep` at level 2
(pointers, then `AssertValid`), failures classed by the failing report's name. A record is
*altered* when the healed body differs in entity counts, vertex or edge tolerances, or the
record it converts back to. Records: every distinct body of the rig corpus
(`kernel_cases`, 1,484 bodies, 1,248 distinct; all of them are marked trusted there, so
none reaches the healer in the pin: each is healed here as if it were untrusted) and the pin's
STEP fixtures read by `solidcore-step` (4 solids). The NIST STEP files are not on the build
machines (the fetch script needs `unzip`); `SCX_HEAL_STEP_DIR` runs any directory of them.

| | rig corpus | STEP fixtures |
|---|---|---|
| distinct records | 1,248 | 4 |
| refused to build, with or without the healer | 0 | 0 |
| failing the check before the healer | 1 | 0 |
| of those, passing after the healer | **0** | 0 |
| altered by the healer | 177 | 3 |
| of which valid before | 176 | 3 |
| altered, tolerances only | 131 | 3 |
| altered, entity counts (topology) | 31 | 0 |
| altered, geometry or trims | 15 | 0 |
| passing before, failing after | **15** | 0 |

The one record failing before (three reports: Face has Coincident Edges, Coincident
Vertices, partially Coincident Edges) is not fixed: two of the three reports remain. The 15
that go from passing to failing all fail `Tolerance` after healing (the healed
bodies carry a tolerance the check refuses; e.g. `booleans/5322-cut-with-a-5000-mm-tool.json:b3`,
`fillets/16019-chamfer-1-on-the-top-rim-of-a-cylinder-r125.json:b1`).

**Recommendation for Q7: do not port the healer.** On this corpus it repairs no failing
record (0 of 1) and makes 15 valid records fail the check, while widening tolerances on 131
and changing the topology of 31 valid ones. The class worth a certified item: none shown.
For (keeping the question open): the corpus holds no record that reaches the healer in the pin
(all trusted) and only 4 STEP solids, so real untrusted input is not sampled; the NIST files
should be run once through `SCX_HEAL_STEP_DIR` before the row is closed, and a Q7 reversal
needs a class of failing records with a count. Against porting, in numbers: 15 regressions,
0 fixes.

NIST run (coordinator, 11-28): the 33 NIST MBE PMI STEP files (public domain; fetched by the pin's
pinned-hash script) through the same harness (`SCX_HEAL_STEP_DIR`). 33 records: none refused; 2 fail
the check before the healer (Bad Knot Count, Bad Repeated CPts) and both still fail after it; the
healer alters 32 (31 tolerances only, 1 geometry or trims) and turns no valid record invalid. Over
all three sets the healer fixes 0 of 3 failing records, so Q7 is ruled: not ported.

### 13.2 BO18 as built (11-28)

`scx_boolean::intersect(a, b, cx) -> Result<Done<NoItems>, BooleanError>` runs stages 1-4 of `boolean` (`interfere`, `face_face`) and stops; `crates/scx-boolean/src/intersect.rs`. The result is a `Draft::new()` body of no faces:

- each stage-4 `Section` is a wire edge on its curve over its span, between the vertices of its merged points; a closed section no merged point lies on gets one vertex at its start;
- each `Lying` piece (an operand edge on the other body) is a wire edge on the operand edge's curve over the piece, written once when the other operand's edge also runs along it (same end vertices and a midpoint within the zone);
- each `Touch`, and each merged point no edge ends at, is a lone vertex (touches deduped against written vertices within the zone);
- a coincident pair is a region, so only its boundary (the lying pieces) appears;
- one shell of the outside region per connected piece (union-find over vertices, shells in order of lowest vertex), since a shell must be connected: two circles apart are two shells; a lone vertex is a shell of its own; no contact is a body with no shells.
- lineage is `Origin::Operand(op, entity)` for both operands (the draft is not `a.edit()`, so `Origin::Face` of `a` has no meaning).

Decisions. Fresh draft against `a.edit()` with everything removed: for, the result is a new body and carries no `a` ids; against, ids of `a` are not preserved for callers that want to map back (they use the lineage). Dedupe by geometry against by `along`: `along` is only set for edges lying along an edge, but the same piece can also come from two faces of one operand, so geometry (ends plus midpoint) covers both; against, a quadratic scan over written edges (fine at the sizes here). Lone vertices from unused merged points are included: the other choice (touches only) would lose a point where only edges meet.

Truths (tests/intersect.rs, 12 tests): disjoint cubes, no shells; overlapping cubes, six lines of 0.5 and six vertices; cylinder through a plate, two circles of 2 pi in two shells; cylinder on a block side, arcs pi, pi and rulings 1, 1 in one shell; cylinder with a square plane, a unit circle; a tilted plate, two ellipses of semi-axes 1 and sqrt 2 (perimeter by quadrature); two unit spheres, circle of length sqrt 3 pi (two arcs); plane through a sphere's centre, 2 pi; tangent plane, one lone vertex at the closed-form point; plane through a torus's mid plane, 20 pi (the inner and outer circles of R = 5, r = 1.5); operand swap and repeat agree; shared cube face, four unit edges once each. The solid `contract` does not apply to a wire body; `finish` checks it.

Open: no pin test of `intersect_faces_read_only` (9) was ported (it needs the pin's face-level API); the NURBS and general-SSI pairs stay `Unsupported(SsiPair)` as in `boolean` (BO22/BO23).

### 13.3 BO13 imprint as built (11-28)

`scx_boolean::imprint(target, tool, what, cx)` (`imprint_op.rs`) runs stages 1 to 5 and
finishes the draft with no selection. Choices 75 left open:

- **The result is the target's part of the stage-5 draft.** Stage 5 writes both operands whole;
  the entry removes the tool's faces, then the edges, vertices, shells and regions only they
  held, and finishes. `Done.changes` is then the target's own edit (split faces with their
  pieces, cut edges, new vertices, section edges whose origins include the tool's faces as
  operand 1); the pin's `(Body, bool)` is `!changes.is_empty()`. For: the target keeps its
  material and sense, so volume and area are the target's; nothing needs classifying. Against: a
  caller wanting the tool's faces cut as well must swap the operands and call again.
- **`Imprint::Edges` or `Imprint::EdgesAndFaces`.** Both write every transversal section and cut
  the target's edges at the merged points. `EdgesAndFaces` also writes the tool's edges lying in
  the target's faces (stage 4's `lying` with no `along`), which is what splits a target face a
  tool face rests on into the part under it and the rest; `Edges` drops those. For the split: a
  block standing on a face is then imprinted or not at the caller's choice (tests: 7 faces
  against 6 with no changes). Against: the pin has one Imprint mode; BO12 may find the choice
  unnecessary once cells replace pieces, and the variant can then go.
- **No new counters, no new stage code.** The entry filters stage 4's list and reuses stage 5;
  the cleanup repeats the draft cleanup the stage-5 tests used.

Truth tests (`tests/imprint.rs`, closed forms): offset cubes give 9 faces, 21 edges, 14 vertices,
areas 3 x 1/4 + 3 x 3/4 + 3 x 1; a thin cylinder through a cube gives 8 faces, 14 edges, 10
vertices, two disks of pi/16 and two faces of 1 - pi/16; a block on a face, a block apart,
determinism and operand swap, and a refusal of another document. Volume is 1 throughout.

### 13.4 MK14 as built (11-28)

`scx_make::prism(&[Region], &Frame, Span, &Document) -> Made<PrismFaces>` and
`scx_make::sheet(&[Region], &Frame, &Document) -> Made<SheetFaces>`. `PrismFaces { solids:
Vec<ExtrudeFaces> }` is one record per region, in the order given; `SheetFaces { faces: Vec<FaceId> }`
one face per region. The solids are written by the same code as `extrude` (which now calls
`extrude_into`), so each is exactly what `extrude` makes of its region.

Decisions, with cases for and against:

- **One solid per region, in one body; not a union.** Each region has its own solid region and
  shell, and its own shell in the outside region. For: the pin joins separate extrusions by
  `union_all`, and the regions are apart (below), so the union is the same solids with no
  Boolean. Against: the pin's body is one `union_all` result whose solids could be re-ordered;
  ours are in input order, which is what a caller wants to index by. The outside needs a shell
  per solid because `finish` refuses a disconnected shell (`ShellNotConnected`).
- **Regions that overlap, touch or cross are refused, `Unsupported::RegionsMeet { first, second }`,
  not merged.** The pin first unites the regions in the plane (overlap normalised, volume 300
  for two overlapping 10 x 10 squares) and refuses pieces of the union that touch. No planar
  Boolean exists until BO17, so the merge cannot be done; a refusal is the honest answer and is
  `Unsupported`, not `Refused`, since the input is valid. For: nothing is guessed, and BO17 can
  add the merge as a wider entry later without changing this one. Against: a caller with
  overlapping profiles must unite them first. A region in another's hole, or beside it, is kept
  (the pin's islands).
- **Meeting is decided by `Region::new` on a probe, not by new geometry.** For `a` and `b`, the
  probe is `a`'s outer loop with every other loop of both as holes; its contact check (every
  pair of segments within the resolution, crossing before touching, between loops too) names a
  crossing or touch before nesting, so those two errors mean the boundaries meet. If the
  boundaries are apart, one start point of each region is classified against the other
  (`Region::classify`): inside or on the boundary means one lies in the other's material. For:
  no new predicate in `scx-planar`, exact and certified as `Region::new` is, a hole-in-hole
  island handled by classification. Against: it builds a throwaway region per pair, so the check
  is O(k^2) probes for k regions and each probe is linear in the segments of both.
  Measured (release, throwaway timers, whole circles on a grid, one probe per pair): `prism` of 4, 16, 64
  and 256 regions takes 0.13, 0.44, 3.6 and 28 ms against 0.09, 0.30, 1.2 and 2.6 ms for the same
  regions extruded one by one; the sheet's 0.03, 0.20, 1.9 and 27 ms is nearly all the check. So the check
  added is quadratic, small to about 64 regions and dominant at 256; a bounding-box prune of pairs is the
  fix if a caller passes hundreds of regions (not done: no such caller yet).
  A pair's one start point decides nesting only because the boundaries are apart (a region is
  wholly inside or wholly outside another's material).
- **A sheet's face has both sides in one shell**, a shell per face (the `scx-brep` sheet form);
  its front is the frame's +z side and the outer loop runs counter-clockwise about it, so
  `scx_mass` gives the regions' area and no volume. The sheet is `z = 0` of the frame; there is
  no height argument (a sheet's place is its frame's).
- **`Assembly` gained `sheets`, `begin_solid` and `sheet_face`**, and the outside shell and solid
  shell are `Option`s (a sheet has neither): `face` on a sheet is `Defect::NoSolid`. `error.rs`
  gained `Refusal::NoRegions`, `Unsupported::RegionsMeet` and `Defect::NoSolid`.

Tests (`crates/scx-make/tests/prism.rs`, 11): see the file's header for the pin tests removed on
purpose and why.

### 13.5 MK13 as built (11-28)

`scx_make::radial(&RadialCone, &Document) -> Result<Made<RadialFaces>, MakeError>` builds the hollow cone in one `Draft`: outer wall, inner wall and an annular cap at each end that is not a hinge, with no stitch, no outward check and no subtract. `RadialCone { frame, height, outer: [Length; 2], inner: [Length; 2] }` gives radii at `z = 0` and `z = height`; `RadialFaces { outer, inner, bottom: Option, top: Option }`. Counts: both ends capped 4 faces, 6 edges, 4 vertices; one hinge 3, 5, 3 (the walls share the rim and its vertex). Walls are cylinders when their radii are equal, cones otherwise; the inner wall is the same surface with `Sense::Reversed` and a loop run the other way round, so its front is the hollow.

Decisions.
- Hinge by exact equality of the radii. For: the pin's hinge case is the draft whose neutral plane is the end plane, equal by construction, and exact equality needs no tolerance (R3). Against: a caller whose radii agree to rounding gets a cap of width zero refused; the refusal is `Refusal::Annulus` and the caller can set them equal.
- A wall thinner than the resolution without being a hinge, an inner radius above the outer, and two hinges (no volume) are `Refusal::Annulus { outer, inner }`; inner radii must be above the resolution (an inner apex is not made; the pin refuses it too, `RadialRimsNotAnnulus`).
- A reversed `Cone` runs `v` along `-z`, so the inner wall's half-angle is the negated one; found by the exact-pcurve write refusing the first build.
- New `Dimension::InnerBaseRadius` and `InnerTopRadius`. Edits to `lib.rs` are the module and its re-export; `error.rs` gains the two dimensions and the `Annulus` refusal.

Truths (`tests/radial.rs`, 5 tests): the pin's `radial_sweeps_close_at_the_hinge_or_on_two_annular_caps` (hinge and both-capped, volume `pi h (300 - b^2 - b t - t^2) / 3`) and `a_cylinder_whose_top_rounds_...` (volume cylinder less frustum) against the difference of the frusta, at an axis-aligned and a tilted far frame; narrowing and widening cones, hinges at either end, a tube, crossing slopes. Each: counts, closed-solid structure with Euler-Poincare of genus 1, the BR8 oracle, volume, area and centroid to 1e-12 with the mass estimate's error within, face kinds, and membership of each face against the CSG difference of two frusta; determinism; size and annulus refusals. The pin's stitch, outward-check and attribute-copy parts have no counterpart (nothing to stitch; attributes belong to the caller of the local operation).

### 13.6 BO10 as built (11-28)

`crates/scx-boolean/tests/algebra.rs` (about 1,100 lines, 15 live tests, 12 ignored; the live ones run in about 10 s wall under nextest).

**Shape.** An expression over a pool of 11 placed parts (8 in general position: three boxes, a cylinder, a sphere, a rotated block, a cone, a torus; then a block sharing A's z planes, a block abutting A's x = 10 face, and a sphere centred on A's x = 10 plane) is built twice: as bodies through `boolean`, and as a testkit `Csg` oracle. Two expressions are equivalent when each result passes `scx_check::contract` (`Contacts::Radial`), volume and area agree to 1e-9 relative plus the Estimates' errors, solid-region and shell counts agree, and 1,000 seeded points classify as the oracle says wherever it is certain at 2C. Laws: commutativity, idempotence (two separately built bodies), self difference, absorption, partition, inclusion-exclusion and partition in volume, De Morgan in a box (both forms), associativity, distributivity, rigid motion (rotation plus a 1e6 translation), determinism (`scx_record::encode` bit-identical over two runs). N-ary order waits on BO11 and BO12. A case where any Boolean answers `Unsupported` is counted and printed per law (`--no-capture`), never asserted.

**Collars.** Coaxial r = 1.3 collars, bare and each on a block, overlapping over 2 or meeting in a ring, in both operand orders: union volume = vA + vB - pi r^2 l, intersection = pi r^2 l, both differences, one solid of one shell. They pass today. The #20408 case is the blocks-overlap-2 variant (its geometry: r = 1.3, l = 2); the pin's two records wait for DT4.

**Known failures.** The failing cases are listed in `KNOWN` as (cause, law, label); the live sweeps skip them and one ignored test per cause runs its cases and asserts they pass, so the suite keeps them. Causes: wrong-points (9, silent wrong geometry), seeds (28), loops (16), build (17), classify (10), loosespan (9), uvundecided (6), piece (1), contract-undecided (16 incl. far), contract-nobox (23 incl. far).

**Choices, for and against.**
- Case-granular known list with one ignored test per cause, against one `#[ignore]` per law: a whole-law ignore hides the cases that pass, and one per case is 135 tests. Cost: the table is data that BO10b must delete as it fixes.
- Judging each result against its own oracle as well as against its twin: a law could hold between two equally wrong results (both Booleans missing the same region); the oracle catches that.
- Sphere centre: the first pool put the sphere's centre on A's x = 10 plane, which fails with `Seeds` in every combination with a box. A sphere off every plane passes those, so the pool holds both: the general one for the laws, `sphereOnFace` as a real contact case.

### 13.7 MK7a frames as built (11-28)

`scx_make::{Path, Piece, Stop, Station, Rotation, Corner, FrameError, frames}` (`frames.rs`,
`tests/frames.rs`). `Path::new(&[Piece], &Document)` validates (1 to 1000 pieces; lines longer
than the resolution; arcs and helices off their axis, angle in (0, 1000 turns]; pieces meeting
within the resolution; a corner that doubles back refused) and measures once, so `frames(&Path,
&[Stop]) -> Result<Vec<Station>, FrameError>` cannot fail on the path. A `Station` is the point,
unit tangent and a `Rotation` (the transport from the path's start, columns, `apply`, `after`,
`inverse`, `defect`). Closed forms as the pin's: identity on a line, the angle run about the axis
on an arc, the screw then `psi = -b phi / sqrt(a^2 + b^2)` about the tangent on a helix, the least
rotation `t0 x t1` by the angle at a corner (none within `G1_TANGENTS` = 1e-8 of each other).
`Stop::Corner(j)` is the mitre plane (half turn, bisector tangent); `Corner` carries the angle,
the joint, the fraction and the stretch `1 / cos(angle / 2)`. Rodrigues runs on `fmath`
(deterministic across platforms; the pin used the platform's libm).

Decisions and cases:
- **Own `FrameError`, not `MakeError`.** 75 §3.6 writes `Result<Frames, MakeError>`. For: a frame
  law has no body, three of `MakeError`'s four kinds cannot occur, and a new `Refusal` variant
  would touch `error.rs` that MK4, MK9, MK13 and MK14 also edit. Against: one error type for the
  crate. The sweep (MK7b) adds `From<FrameError> for MakeError` when it needs it; no change here.
- **No `Cx`, no laws.** The signature is pure (`&Path`, `&[Stop]`): the work is closed form and
  O(pieces) per stop, no budget, scratch or cancellation to meter. Twist, end scale, orientation
  and rails are MK7b's (the pin's `Laws`, `Orientation`, `RailFit`, `railed`); `fractions` (the
  skin's one station per degree rule) is a SolidCraft convention for the skin and goes with the
  sweep. The pin's `Stop::Corner` mitre stretch is `Corner::stretch`, applied by the mitre's user.
- **Literals into the document.** The pin's `1e-9 (1 + |P|)` for "pieces meet" and for a line
  with no length is the document's resolution here; `G1_TANGENTS` stays a named constant (the
  procedural sweep's rule, which step 5 will own; the sweep must use the same one).
- **Axis by type.** `Piece` takes a `UnitVec3`; the pin's "unit within 1e-12" check and its
  re-normalising are gone.
- `Piece` and `Stop` are `#[non_exhaustive]`: MK7b may add pieces when step 5 certifies a
  spline path's frame (#2572).

Truths (`tests/frames.rs`, 10 tests, closed forms, 1e-12): the line is the identity; a planar
arc turns the frame by the angle run (point, tangent, frame); a whole helix turn leaves the
tangent and turns the frame by `-2 pi b / sqrt(a^2 + b^2)` (pin :74); at a quarter and a half
turn the start normal becomes `cos psi N + sin psi B`, right- and left-handed (pin :505);
parallel transport turns about no axis along the chord on tilted helices of both hands and a
tilted arc (skew part along the chord < 1e-9, pin :569); a right-angle corner is a quarter turn
with the mitre the eighth and stretch sqrt 2, a fraction at the joint is the second piece's
start (pin :166); the corner is the least rotation at 1, 30, 90, 135 and 179 degrees (new); a
corner then a helix compose (pin :536); a kink of 1e-10 is no corner and 1e-7 is one (pin :768);
refusals of a doubling-back path, a gap, no pieces, a degenerate or axis-start piece, a negative
angle, fractions outside [0, 1] or NaN, and a closed arc's whole-turn identity. Orthonormal
defect below 1e-13 throughout. Removed on purpose, with the file header listing them: the pin's
twist/scale, orientation, rail, `fractions` and limit tests (MK7b's laws), and the stretch
half of the corner test (checked as `Corner::stretch`).

Cost: new code only, no existing path changed. A station walks the pieces before it, one
`sin_cos` and about 40 flops per rotation composed; 1,001 stations of a helix (the transport
test) run in a few milliseconds in a debug build.

### 13.8 MK9 as built (11-28)

`scx_make::loft::{align, align_banded, pair}`. `align(first, second, &mut Budget, &Stop) ->
Result<Alignment, PairError>` pairs two closed loops of `scx_planar::Segment` (lines, arcs, whole
circles) given in one plane's coordinates. `Alignment { start, events: Vec<Event>, cost,
optimality }`. Its events run round both loops in order, from vertex 0 of the first and vertex
`start` of the second: `Pair { first, second }`, `FirstAlone { vertex, on }` or
`SecondAlone { vertex, on }`, where `on` is the other loop's segment the lone vertex lands on.
`pair(&[&[Segment]], ..) -> Pairing { alignments }` pairs each section with the next. It checks
every section before pairing any, and refuses a section wound the other way from the one before
it. `align_banded(first, second, cells, ..)` always runs the band. It is public so that the band
can be measured against the exact search. `MAX_CELLS = 4_000_000`. The cost, the
divide-and-conquer search over starts and the band are the pin's (`loft_sections.rs`). The area
and centroid are in closed form for arcs.

Decisions, with cases for and against:

- **The banded answer is always `Unproven`, against Q5 and the 04 row's "`Proven` if its walk
  avoids the band's edge".** That rule proves nothing. The band has one start, so a walk that
  keeps off the band's edge is least only among walks inside the band from that start. A cheaper
  walk can start elsewhere or run wholly outside the band.
  - The pin's own case shows this (in-module test
    `a_banded_walk_off_its_edge_is_not_the_optimum`). It pairs a 10 x 1 rectangle in 498
    segments with a 1.5 x 1 rectangle in 500, through a band of 40,000 cells. The band's walk
    keeps off its edge and matches the whole grid's walk from the same start, yet the search
    over every start finds a walk more than 1% cheaper.
  - On random star polygons (`the_band_is_an_upper_bound_on_the_exact_search`: 200 pairs of 20
    to 120 vertices, half-width n/10), the band finds the optimum in 97 of 200. It is up to
    108% above it in the worst case.
  - For: the status is never false, and the type already carries both values.
  - Against: every loft past the limit is `Unproven`, even when the band happens to be optimal
    (on regular shapes it is: `on_regular_shapes_the_band_finds_the_optimum`).
  - Considered and not built:
    - A cheap lower bound, `Σ_i` (the least cost of a step into row `i`): O(mn) time and linear
      memory. It would turn some `Unproven` answers into `Optimal` when bound and cost meet, but
      on these shapes it is far from tight.
    - An exact search confined to a band by a proof of the band's width (Ukkonen-style
      cut-offs). Its bound needs a least step cost, and UNPAIRED alone (0.1) gives a width near
      the whole grid.
  - Either can come later without changing the API. The 04 row should drop "`Proven` if ...".
- **A moved band is pinned to the walk's ends (truth over pin).** The pin re-centres the band on
  the middle of each row's run of the walk. When the walk runs along the last row for more than
  the band's width, the last row's centre falls short of the end. The end then lies outside the
  band, and the pin's walk fails with "unpaired".
  - Seen here on a random 27 x 102 pair with half-width 1, now in
    `the_band_is_an_upper_bound_on_the_exact_search`.
  - `settle` makes the centres run from the start on row 0 to the end on the last row, never
    back.
  - With that, each row's band meets the next and the end is inside. The band's walk is always
    found when h >= 1.
- **Exact means exact.** `the_exact_search_is_the_brute_force_optimum` (integration test, 600
  random star polygons of 3 to 7 vertices) checks against code that shares nothing with the
  search. That code recomputes each step's cost from the polygon's vertices (shoelace centroid,
  unit area) and enumerates every monotone walk from every start.
  - The search's cost equals the brute-force least to 1e-12 relative.
  - Its events form a walk round both loops, and their recomputed cost is the reported one.
  - The in-module `the_search_finds_the_brute_force_optimum` does the same over the module's own
    step costs for 1 to 6 vertices, with arcs and whole circles among them.
  - Turning either loop's numbering round leaves the cost unchanged to 1e-9.
- **Its own error type, `PairError`, not `MakeError`.**
  - Variants:
    - `Refused(PairRefusal)`: `Empty`, `NotFinite`, `Degenerate`, `NoArea` or `Winding`.
    - `UnsupportedSegment`.
    - `TooLarge`: even a band one column wide does not fit.
    - `Exhausted` and `Stopped`.
    - `Unreached` (`Defect`).
  - For: MK4, MK13 and MK14 edit `error.rs` at the same time, and the pairing has no solid to
    refuse. MK10 maps it into `MakeError` with the section index kept.
  - Against: one more error type for a caller of `pair` alone.
- **Work.** Each cell visited charges one unit to the caller's `Budget`, and the `Stop` flag is
  polled once per grid row. Which search runs depends on the fixed `MAX_CELLS`, not on the
  remaining budget, so the answer is a function of the input (R6).
- **Scope left to MK10:**
  - winding the sections alike;
  - carrying a shared frame from plane to plane (the caller gives every section in one plane's
    coordinates);
  - cutting segments where lone vertices land (the pin's placement by share of length);
  - splitting whole circles at the neighbouring section's directions;
  - merging runs of one curve.
- **75 §8.2's `fork_ea59e9c_section_orders` is a blend cross-section test, not loft pairing.**
  In its place are the pin's loft-pairing outcomes, as tests on the alignment:
  - square to diamond;
  - 5000-gons and a 3000-gon with a 5000-gon, in the band;
  - split 5000-segment rectangles pairing all four corners;
  - both comb cases of 1100 teeth, past the limit even for their corner polygons.

Measured (release on a 24-core build machine, throwaway timer; random star polygons):

| m x n | search | cells charged | ms |
|---|---|---|---|
| 10 x 10 | exact | 558 | 0.02 |
| 100 x 100 | exact | 76,835 | 2.0 |
| 500 x 500 | exact | 2.59 M | 67 |
| 1000 x 1000 | exact | 11.5 M | 306 |
| 1999 x 1999 | exact | 49.7 M | 1,476 |
| 2000 x 3000 | band, 8 passes | 41.6 M | 1,051 |
| 3000 x 3000 | band | 6.65 M | 161 |
| 5000 x 5000 | band | 7.49 M | 180 |
| 10000 x 10000 | band | 7.86 M | 198 |

- The exact search charges about 11 to 12 times the grid at 1000 to 2000 vertices (`m·n·log2 n`
  / 2 plus overlaps), at about 30 ns a cell.
- A band charges at most `BAND_PASSES` times `MAX_CELLS` plus the corner polygons' search, so
  about 1 s at worst.
- A band of a tenth of the grid on the same random shapes is 1% to 5% above the optimum.

Tests:

- `crates/scx-make/tests/pair.rs`: 14 tests.
- In-module: 3 tests (brute force over the module's costs, the half disc's closed-form area and
  centroid, and the band counterexample).
- None removed.
### 13.9 BO17 `planar` as built (11-28)

`scx_boolean::planar(a, b, op, cx)` (module `planar.rs`, tests in `planar/tests.rs`). It reads
each face of each operand as a `scx_planar::Region` in the plane of `a`'s first face, builds the
arrangement of the two boundaries and builds the result as a sheet of planar faces in a new
draft, loops given exact pcurves by `Draft::exact_loops`. No stitch (Q2), no 3-D stage.

Decisions where 75 left a choice:

- **Selection by sides, not by cells.** Every piece between cuts is grouped with the pieces on
  the same curve; each group knows the faces of each operand on its left and right (from the
  operands' own uses, whose loops keep material on the left, else by `Region::classify` of its
  midpoint). The result's boundary is the groups whose left and right differ in the operation's
  answer. For: no angular ordering is needed to decide anything but loop tracing; coincident
  and shared edges fall out; an operand of several faces sharing edges is its union. Against:
  a midpoint on an operand's boundary the other's pieces do not name is `PlanarUndecided`.
- **Arcs in pieces of a quarter turn or less** (a circle is four), each with its exact rational
  quadratic for `crossings` (which takes no arc past a half turn). The cut points of a meet are
  moved onto both curves by the closed form (line-line, line-circle, circle-circle, nearest
  root to the certified point): the certified `at` was 1e-6 off, which showed as 4e-8 relative
  area error. Joined back by chain at degree-2 vertices on one line or circle, so a union of two
  rectangles has 4 edges, a lens 2, a whole circle 1.
- **Tracing**: at a vertex with several kept pieces leaving, the first met turning clockwise
  from the way back, ties (within 1e-9 rad) by larger signed curvature. This is the one angle
  tolerance; it only orders pieces already known to leave one vertex.
- **One shell per result face** (a sheet shell must be connected; `finish` refuses a shell of
  faces apart or empty). An empty answer is a body with no faces.
- **Fresh draft, not `a.edit()`**: the result is mostly new faces and edges; lineage is
  `Origin::Operand(0|1, face)` for every face on the left of a result face's boundary.
  Edge and vertex lineage are Free.
- **Result plane** is `a`'s first face's frame (`b`'s when `a` has none); faces of `b` in the
  opposite frame are the same set.
- New errors: `Refused(NotCoplanarSheet)`, `Refused(BadProfile)`, `Unsupported(PlanarEdge)`,
  `Unsupported(PlanarUndecided)`.

Known limit: a result face whose hole touches its outer loop at a point (a disc tangent inside
a plate, subtracted) is not a `Region` and is `PlanarUndecided`; the answer needs a face with a
pinched loop, which `scx-planar` does not take. Two rectangles touching at a corner are fine; two discs tangent from outside are `PlanarUndecided` (open: not yet separated into the certified crossings of two tangent quarter arcs or the midpoint test).
Cost: all pairs of atoms with meeting boxes are crossed (quadratic in the worst case; the
perforated plate of 16 discs, about 80 atoms a side, runs in 0.3 s in debug).
### 13.10 BO21 as built (11-28)

`scx_boolean::boolean_given(a, b, op, &Incidences, cx) -> Result<Done<NoItems>, BooleanError>`
(`crates/scx-boolean/src/given.rs`); `boolean` is `boolean_given` with `Incidences::NONE`, one
pipeline (R1). `Fact` is `FaceOnFace { a, b }` (operand 0's face, operand 1's face) or
`EdgeOnFace { operand, edge, face }` (the face on the other operand); `Incidences` collects them
sorted and each once. A false fact is `Refused(BooleanRefusal::FalseFact { fact })`.
`scx_surface` gained `curve_on_surface(c, ce, s, se, res, budget, stop) -> Result<OnSurface, _>`,
`OnSurface::{Proved, Isolated, Leaves}`: `intersect_curve`'s answer, labelled by how it was had.

How a fact is used and checked:

- An edge fact (stated, or implied by a face fact: every edge of either face on the other's
  surface) sends stage 2's edge-face test through `curve_on_surface` in place of
  `intersect_curve`. On a plane the curve's height is bounded in closed form (a line's two ends;
  `|gamma| + hypot(alpha, beta)` on a conic; a few products on the open conics); within
  `tol - rounding` the answer is the overlap's clip with no root isolated, one budget unit against
  two a piece. Otherwise it is `intersect_curve`'s own isolation (`isolate`, the old body moved
  out unchanged).
- A stated edge fact is false when the roots show the edge leaving (`Leaves`), or when stage 2
  never pairs that edge and face and the same test, run on its own, says so; a fact on a missing
  edge or face, an edge with no curve, or a third operand is false too. An implied fact never
  refuses: one the bound does not prove is answered by the roots as without it.
- A face fact is false when stage 4 finds no coincidence of exactly those two faces. Stage 4
  still runs for that pair.

**Same result, the argument.** The only change a fact makes is `intersect_curve` replaced by
`curve_on_surface` for one edge and face. `intersect_curve` answers `Overlap` pieces
(`path.clip`) exactly when every event (roots, turns, the ends or the closed curve's probes) is
within `tol`, `Event::new` computing each distance in floats. A proof bounds the true height by
the computed bound plus its rounding, and each event's computed distance by the true height
plus its rounding; both roundings are a few steps on numbers no larger than the coordinates'
size `m` (curve, axes origin, surface size), and `rounding = 64 eps m` covers both with room. So
proved implies every event near, and the answer is the same `path.clip(c, target, se)` call,
the same bits. Not proved, it is the same function. Tested to the bit: `scx-surface`'s
`a_stated_curve_is_answered_as_intersect_curve_answers_it` (300 on-surface cases of every kind
at two tolerances, plane cases all proved, curved ones all isolated at equal work, and the
random pairs of 10 seeds) and `scx-boolean/tests/given.rs` (bodies compared by
`scx_record::encode`, changes compared, volumes against closed forms).

**A false fact cannot change a result silently.** A stated fact is judged by the very test that
answers without it, so a false one meets a disagreement and is refused, and no answer is built
from it. A proved fact is true by the bound. An implied fact is never trusted: unproved, it is
the plain test. So the result with facts is `boolean`'s result or a refusal.

Decisions (analysis and adversarial pass):

1. *A closed-form bound on planes only, not SU6's certified gap.* The first build used
   `curve_surface_gap` (any analytic kind). Measured, it took 5 points for a line on a plane
   against isolation's 2 units: the facts cost more work (387 against 366 on the stacked
   cubes). For: analytic isolation is itself a closed form (two Bernstein solves a piece), so no
   bound saves much and only a closed form undercuts it; the plane is where stated facts arise
   (mates, bosses, pockets). Against: curved coincidences (coaxial walls, BO22's tangent
   contacts) get no saving and no proof independent of the roots; BO22 can add the gap where
   isolation is ill-conditioned (a double root), where it is worth more points.
2. *Face facts are checked by running stage 4, not skipped.* For: the analytic pair is O(1) and
   decides the coincidence the build needs; trusting the fact would need the overlap's regions
   anyway. Against: a NURBS face pair would gain from skipping; that waits on BO23.
3. *Implied edge facts never refuse.* For: the caller stated the faces, not each edge; an edge
   of a coincident face that the bound misses (rounding near `tol`) is still on it as the roots
   say. Against: a face fact whose faces' edges leave each other's surface is only caught by
   stage 4, which does catch it.
4. *Unpaired stated edge facts are checked alone* (`judge_edges`, with stage 2's reach and
   resolution). For: else a fact on an edge far from the face is silently ignored. Against: one
   extra test per such fact (cheap; the NURBS case is `Unsupported` as stage 2 would be).
5. *Work may be less, never more*, so a budget that exhausts `boolean` may suffice for
   `boolean_given`; the result when both finish is the same.
6. *The rounding constant is an error-model argument* (`64 eps m`), not machine-checked; the
   test at 0.99 `tol` (proved) and 1.5 `tol` (leaves, as `intersect_curve`) brackets it.

Measured (throwaway prints and timers, removed; debug counts, release times):

| case | facts | edge-face isolations | work | time (release, us) |
|---|---|---|---|---|
| stacked cubes, union | one face pair | 41 -> 34 (7 proved) | 366 -> 359 | 229 -> 227 |
| stacked cubes, union | 8 edges | 41 -> 34 (7 proved in stage 2, 1 unpaired fact proved alone) | 366 -> 360 | 232 -> 236 |
| stacked cubes, subtract | 8 edges | 41 -> 34 (7 proved in stage 2, 1 unpaired fact proved alone) | 363 -> 357 | 175 -> 170 |
| boss on a plate | rim circle | 2 -> 1 (1 proved) | 38 -> 35 | 57 -> 56 |
| boss on a plate | disc face pair | 2 -> 1 (1 proved) | 38 -> 35 | 63 -> 63 |
| hole through the plate | 2 rims | 5 -> 3 (2 proved) | 75 -> 69 | 108 -> 108 |
| coaxial cylinders | wall pair, 2 rims | 12 -> 12 (curved: none) | 102 -> 102 | 156 -> 168 |

  Per call (release, 200,000 calls, line and circle on a tilted plane): `intersect_curve` 205-223 ns
  and 842-851 ns, `curve_on_surface` 65 ns and 100 ns. The Boolean's times move within the main
  box's noise (two runs differed by up to 25 % on one case): stage 2's isolations are a few
  microseconds of 60-240. So on analytic planes the facts save the roots, not the Boolean's time;
  they matter where the test is dear (BO22's tangent pairs, NURBS once BO23 lands).

Tests: `crates/scx-boolean/tests/given.rs` (10): a stated face pair, stated edges (union,
subtract, intersect), a boss on a plate (rim, disc, through hole), coaxial walls, false edge facts
(unpaired, crossing, beside true ones), false face facts (parallel, perpendicular), facts naming
what is not there, near the coincidence (0.25 and 0.9 zone judged as the test judges, 50 zones
refused), no facts is `boolean`, `Incidences` order. `crates/scx-surface/tests/intersect.rs` (+2):
the bit-for-bit comparison above and the line just off a plane. None removed.

Open: curved bounds (a cylinder's ruling and parallel have closed forms too) if a caller's
curved facts show up in profiles; BO22 reuses `OnSurface` and `Fact` for tangent pairs.

### 13.11 MK15 as built (11-28)

`scx_make::face(&Surface, &Bound, &Document) -> Result<Made<FaceId>, MakeError>` makes a
sheet of one face on a plane, cylinder, cone, sphere or torus; `Bound` is `Box(Extent2d)` or
`Region(Region)` (in uv). Code in `scx-make/src/face.rs`; tests in `tests/face.rs` (8).

- **The uv is the pin's, not the angle.** Every turned kind's `u` (and a sphere's or torus's
  `v`) is a rational quadratic parameter, one arc per quarter turn, so an iso circle's
  sweep is `Arcs::angle(u1) - Arcs::angle(u0)`, not `2 pi du`. The first build assumed
  proportional and the writer refused the loop (`LoopOpen`); the closed forms in the tests
  take their angles from the surface's own points (`atan2`, heights), not from `Arcs`.
- **Box.** Handles a whole period (the seam is one edge used twice), a pole (sphere
  `v = 0` or `1`, cone apex: a collapsed edge; snapped within 1e-12) and a torus's both
  ways, so the constructors' whole faces are boxes (`[0,1]x[0,1]` torus: 1 vertex, 2 edges).
- **Region.** On a plane it is `sheet` of the region (arcs exact). Elsewhere only lines
  along `u` or `v` are iso-lines, so any other segment, and any on a pole, is
  `Unsupported::Segment`; extent past a period or the domain is `Refusal::UvBox`.
  Case for also taking arcs in uv on a cylinder (helices, ellipses): not exact, so not
  built; they would need the fitted writer.
- **NURBS** is `Unsupported::NurbsFace` until MK15b.
- Errors added: `Refusal::UvBox`, `Unsupported::NurbsFace`.
- Not ported: the pin's face-reading tests (step 6) and NURBS faces (MK15b).

### 13.12 MK4 as built (11-28)

`scx_make::revolve(&Region, &Frame, Turn, &Document) -> Result<Made<RevolveFaces>, MakeError>` and
`scx_make::revolve_sheet(..) -> Result<Made<RevolveSheetFaces>, MakeError>` turn a line-and-arc
region in the frame's `x, y` plane about the frame's y axis. `Turn::{Full, Partial { from, to }}`
(radians, right-handed about y, zero at the region's plane). `RevolveFaces { start: Option<FaceId>,
end: Option<FaceId>, walls: Vec<Vec<Wall>> }`, walls `[loop][segment]` in the order given to
`Region::new`; `Wall::{OnAxis, Face(FaceId), Split { before, after }}`. Every wall is built
directly with exact pcurves: a line is a plane, a cylinder or a cone; an arc is a sphere (centre on
the axis), a ring torus, or a horn torus (its circle touches the axis); every surface's frame is
`(axis point at the piece's height, z = axis, x = the start radial)`, so the parallels are the
surface's u lines and each meridian its v line at `u = 0` or `u = sweep`.

Decisions, with cases for and against:

- **Touches by the zone, crossings refused.** A profile point within the resolution's zone of the
  axis is put on it; a segment whose both ends are on it is `Wall::OnAxis` and sweeps nothing; a
  vertex on it is a pole (a collapsed edge per cone, sphere or horn-torus face; a plane passes
  through it). A segment reaching more than the zone across the axis (its side-mapped radius
  minimum, an arc's interior included) is `Refused(CrossesAxis { at })`. For: the pin's meaning
  (it splits a touch and refuses a crossing) with no new predicate; the zone is what makes two
  points one in the finished body. Against (the adversarial row in 04 11-28): a touch within the
  zone of a crossing is decided by the zone, not by certified bounds or `Unproven`. The profile is
  exact data in a `Region` (lines and circles from `f64`s), so the only uncertainty is the rounding
  of a radius computation, many orders below the zone; `Unproven` would never fire. Recorded as a
  deviation.
- **Interior axis touch: split, or re-seam a whole circle.** An arc whose circle touches the axis
  at `T = (0, c.h)` with `T` inside the arc is split there into two pieces (`Wall::Split`, both
  horn-torus faces); a whole circle touching the axis is re-seamed to start at `T`, so it is one
  horn-torus face whose loop runs from the pole (WR-590's three-face partial turns and one-face
  full turn). An arc whose circle crosses the axis outside the arc (`|c.r - r| > zone` with
  `c.r < r`) is `Unsupported::SpindleTorus`: its surface is a spindle torus, which `scx-surface`
  does not have; the pin keeps a revolution surface there (not ported).
- **Horn torus support across crates.** `Torus::horn(frame, radius, sense)` (major = minor) and
  `Torus::pole() -> Option<Pole>` (`v = 1/2`, the centre). The pcurve writer, `check/geometry.rs`
  and the testkit oracle read the torus pole as they read the sphere's and cone's. The writer's
  pole-side rule changed from `side_v < pole.v` to `side_v < start.v`: the horn pole sits inside
  the torus's periodic v range (at `v = 1/2`, or `3/2` a period on), so only the pole use's own
  start v says which side of it the loop is on; for the sphere and cone, whose poles are at the
  ends of the v interval, the two rules agree. `scx_make::torus` still refuses a horn torus
  (`Unsupported::HornTorus`); the refusal is lifted by MK4b (13.33).
- **The plane snap rule at the mean height, not the start's.** A line whose ends are within the zone
  in height is a plane at their mean height; within the zone in radius, a cylinder at their mean
  radius. For the mean: each end is off by at most half the difference, not all of it, and the rule
  is symmetric in the segment's direction (a clockwise loop gives the same body). Against: 75 §3.6
  places it at the start vertex with the end's distance recorded as its accuracy; that distance is
  within the resolution, so `VertexRecord::accuracy` would be `None` either way. Deviation.
- **Orientation from the profile's side.** The side is `+1` when the region's far reach is on the
  frame's `+x`, else `-1`; each loop's walls are written for the solid on the left of the stored
  traversal and reversed (list and senses) for side `-1`. Each surface's sense follows from the
  piece's direction (`Forward` iff `o * dh > 0` for a cylinder or cone, iff the arc's turn agrees
  with `o` for a sphere or torus, the plane's normal against `o * sign(dr)`), so no orientation
  pass is needed.
- **A hole of a full turn is a void.** Its walls close on themselves apart from the outer loop's,
  so they get a void region's shell in front and a new shell of the solid behind
  (`Assembly::hollow`); a partial turn's caps join every loop into one shell. `revolve_sheet` puts
  each loop's walls in an outside shell of their own (`Assembly::sheet_shell`), since without caps
  the loops are pieces apart. `Assembly` also gained `sides` and `face_between`.
- **Caps** (partial turns) are planes through the axis, `z = D_from x Y` at the start and
  `Y x D_to` at the end, holding the region's loops at that angle.
- **Refused turns.** `Refusal::Turn { from, to }` for angles not finite, `to <= from`, a whole turn
  or more apart, or with the farthest point less than the zone from the other cap either way round.

Deviations from 75 §3.6 and its 04 row: the axis is the `Frame`'s y axis (no separate `Axis` type);
angles are `f64` radians (no `Angle` type in `scx-num`); caps are `Option<FaceId>` and walls a
`Wall` enum rather than `Vec<Vec<FaceId>>`, since an on-axis segment has no face and a split one
two; `revolve_sheet` takes a `Region` (closed loops), not an open path; touches by the zone, not
certified bounds; the plane snap at the mean height.

Measured (release, throwaway timers, best of 20 runs of 50, tilted frame): a 3 x 4 rectangle
revolved whole 21 us and a quarter turn 27 us (extruded: 13 us); a circle to a ring torus 9.7 us
against `scx_make::torus`'s 9.3 us; a half disc to a sphere 8.5 us against `sphere`'s 8.1 us;
WR-590's quarter turn 12 us. So a revolve costs what the matching primitive does, within 5%. The
cost added to existing paths is one comparison per pole lookup (`Torus::pole` in the writer and the
check) and the changed pole-side comparison; not measurable.

Tests (`crates/scx-make/tests/revolve.rs`, 16): a tube from a rectangle (plain and tilted frame,
full, quarter, 3.5 rad and almost-whole turns), the mirrored side, a solid cylinder (axis segment),
a cone to an apex and a frustum, a sphere from a half disc, a ring torus, a region with a round and
a square hole (voids for the full turn, genus 2 for partial), the plane and cylinder snaps, WR-590
(circle centre (5, 0) radius 5, quarter, half and three-quarter turns from 0, pi/2 and pi, and the
full turn), an arc split at its interior touch, the sheet, and the refusals (crossing by a line and
by an arc's bulge, spindle arc, eight bad turns); determinism; the given-order walls of a clockwise
loop. Each solid: Pappus's volume and area to 1e-9 with `scx_mass`'s estimate within it, face kinds
per segment, the closed-solid structure (fins, sides, exact pcurves, Euler-Poincare) and the BR8
oracle (the pinched WR-590 and split bodies: the oracle and exact pcurves, without the Euler count).
No pin test was removed. The pin's `issue_2905_revolved_vase` is a chamfer test on a captured
body, not a revolve test; its meridian (a circle of centre `(-16, 33)`, radius `sqrt 1690`, between
`z = 30` and `60`) is the far arc of a circle crossing the axis, an apple (spindle) torus, which this
revolve refuses as `Unsupported::SpindleTorus`. A real report needs it: the spindle surface is the
first open question.

### 13.13 SF1 as built (11-28)

`scx_surface::project_curve(&Curve, Extent1d, &Surface, along: UnitVec3, Resolution)` and `scx_surface::drop_curve(&Curve, Extent1d, &Surface, Resolution)` return `Result<Vec<Projected>, ProjectError>`. A `Projected { curve, extent, from, kept: Option<ParamShift> }` is one piece: the image curve over `extent`, the image of the source over `from`, run the same way, with `kept` the source-to-image parameter map where the image is an affine copy (`None` for the cylinder's arc, where only the ends and the order hold). `ProjectError` is `NeedsFitter { curve: CurveKind, surface: SurfaceKind }` (Unsupported, `projection_needs_fitter`: the one variant the step-5 fitter replaces), and the Refused `Along`, `Flattened`, `OnAxis`, plus `Image(CurveError)`. The module is `crates/scx-surface/src/project.rs`, with the closed-form table and the pin-vs-here table in its header.

Closed forms: onto a plane, every curve kind, through the projection affine and `Curve::transformed` (a circle to its exact ellipse on principal axes, a NURBS curve by its control points); onto a cylinder, a line parallel to the axis projected (0, 1 or 2 rulings) and a line dropped in a plane through the axis (a ruling per side) or square to the axis (an arc at its height); onto a cone, a line in a plane through the axis, projected along the axis or dropped (a generator per side). Every other pair is `NeedsFitter`.

Decisions.
- **The whole projection line, both signs.** For: one answer for a plane (the pin's SMLib projection is also unsigned), no split where the curve passes through the surface, and a caller wanting one side filters by the image's side. Against: a caller casting "down" onto a cylinder gets both rulings; the pieces are ordered by `s`, so the first is the near side.
- **A miss is `Ok(vec![])`, not an error.** For: a projection line that misses the surface is a final answer, not a failure (no failing default either way: the vector says what happened). Against: the pin's `Error::Empty` lets a caller `?` it; the face caller in `scx-bodyq` decides that, after its trim, where empty can also come from the trim.
- **No surface extent or uv box.** For: the analytic kinds are unbounded (but the cone's nappe, handled), and the face's trim belongs to `scx-bodyq` (75 SF1 row). Against: the pin's drop clipped to the face's uv box first; that is now the body's step.
- **A cone's apex part is left out of the drop**, not returned as a point: the feet there are the apex alone, not a curve. A piece whose image has no length is left out; when none is left the answer is `Flattened` (a line dropped square through a cylinder's axis, a circle seen edge-on).
- **Predicates within the zone over the extent** (parallel, meridian, square): R5, chosen before building, no fallback. Against: a line a hair outside the zone gets `NeedsFitter` though its image is nearly a line; the fitter answers it, which is what it is for.
- **`kept`.** An affine image keeps the parameter through a `ParamShift` (the plane's, rulings and generators: `NONE`), so a caller can map vertices; an arc's angle is not an affine function of the line's `t`, so it says `None` rather than a wrong map.

Truths (`crates/scx-surface/tests/project.rs`, 14 tests, plus 2 unit tests): a circle projected along z onto a plane tilted by beta is the ellipse with semi-axes r and r / cos(beta) about the centre's image; a tilted circle projected onto a level plane has semi-axes r and r cos(gamma); for 64 random circles, planes and directions the image keeps the conjugate-diameter invariants a^2 + b^2 = |u|^2 + |v|^2 and ab = |u x v|; a line dropped onto a cylinder in a plane through its axis is the ruling at the radius (and splits at the axis); a chord dropped onto a cylinder is the arc at its height with the closed-form ends. Every piece is sampled: each point on the surface and on the projection line through its source point, or equal to the kind's `closest` foot. Ported from the pin: `a_line_above_a_box_drops_to_its_foot_on_the_top`, `a_line_beside_a_cylinder_drops_onto_its_wall_at_the_radius`, the #20836 seam chord (its geometry; the seam split and the area are the body's), and `a_segment_projects_onto_a_box_s_record_face_at_its_index` (both levels). Not ported: `a_curve_over_nothing_of_the_face_is_refused` (a face concern; the analogue here is a miss being empty) and `rational_quarter_circle` (a record form, not geometry).
### 13.14 BR11 as built (11-28)

**What was built.** `scx-brep` `draft/heal.rs`: `Draft::merge_faces_across(edge, &protected, &doc)`
and `merge_faces`, `join_edges_at(vertex, &protected)` and `join_edges`, and `heal`
(faces, then edges, to a fixpoint). A protected set is a `&BTreeSet<EdgeId>`; an id that is not a
live edge is `Absent` before any write (the pin's out-of-range `Argument`). Reports are typed:
`FaceMerge { absorbed, survivor, removed }`, `EdgeJoin { absorbed, survivor, vertex }`, and
`Left { at, why }` for a candidate (equal surfaces or curves) that was left, `Why` one of
`Protected, Sides, Orientation, Loops, Pcurves(e), Fins, Interval, Uses`. Each merge is planned
read-only and then written, so a refusal writes nothing.

**Decisions, each with a case against.**

1. *Equal means `==`* on `Surface` and `Curve` (the test cells and `Changes` already use), not a
   geometric coincidence test. For: exact, no tolerance, and the pcurves carry over unchanged;
   pieces of one cut face or edge are equal. Against: two coplanar faces of different operands
   (different frames) are not merged; the Boolean's own merge, which asks the surface
   intersection, keeps doing that. A kernel-wide "same surface up to frame" test is open.
2. *A pair is merged by its twins* (every edge only the two faces bound), walking loops across
   them (the Boolean's splice). A connected group of mergeable faces (union-find over the
   removable twins) is merged at once, one loop walk a group, so a long strip is linear. A group
   goes pair by pair instead when a twin's two uses lie in different uv windows (a seam) or a
   protected, other-shell or one-sense edge lies inside it; the pair walk keeps seams and
   refuses what a group cannot. For: handles a disc in a plate (both loops vanish), collinear
   shared pieces and seams. Against: two code paths, and a dirty group is still quadratic.
   A first version merged pair by pair only: 17 s on the 4,102-face bar.
3. *Seams.* Twins are grouped by the uv offset between their two uses; the group in step with
   the first one in one window goes, the others stay as seams. A pair meeting across a seam only
   is written with `exact_loop`/`placed`. Against: windows are compared with 1e-7 in uv.
4. *Protected.* A protected edge is never removed and two faces sharing one never merge; two
   edges join only when both or neither are protected (the survivor is the lower id, the
   report names the absorbed one). Against: refusing every protected join would keep the
   `Id`s stable, but leaves a split line in many pieces and gives 16 edges where the pin gives
   15 (the pin's #21864 joins them too).
5. *Edge joins write no pcurve at a guess.* The two uses' pcurves must be equal Curve2 values
   running on (a turn on for circles and ellipses in uv); otherwise `Why::Uses`. Against: the
   wall of a cylinder whose seam lune has its window a turn off (`start` -2 pi) leaves its two
   circle arcs at the seam unjoined; closing that needs a uv shift of the rest of the loop
   (open, below). Rewriting with `write_pcurves` was rejected: it can fail after the edge is
   written.
6. *Joined accuracy* is the larger of the two, downgraded `Certified` to `Unproven` (a proof of
   each piece is not one of the whole); equal ones are kept.
7. *Survivor is the lower id*, so the result does not depend on which edge the walk met first.

**Tests (all in `tests/heal.rs`, 14).** Ported from the pin's `merge_tests.rs`: a split cube and
two unioned boxes (a lattice, 6 faces, 12 edges, 8 vertices, area `2(ab+bc+ca)`, volume `abc`,
the check passing), a box changes nothing and every planar generated kind changes nothing,
a picked edge keeps the faces apart (7, 15, 10), an unknown kept edge is refused before any
write, more than 4,096 kept edges (1,728 and 6,912 edges all protected), the 4,100-edge bar with
one kept cut. Not ported: `picks_near_nothing` and the point-list `MAX_POINTS` cap (ids are
typed, so neither failure exists); the stitch tests (`scx-stitch`). New: a disc in a plate, a
cylinder's wall, sides refused, one merge and one join by name, parts equal the whole.

**Measured** (a 24-core build box, unoptimised, whole test including the build and the check):
the 4,102-face bar, pair by pair 17.1 s, by group 4.2 s; the 20 x 20 x 20 lattice (2,400
faces, heal and parts) 0.25 s before, 0.21 s after. What is left of the bar's 4.2 s is the
edge joins: the bar has four 1,025-piece cube edges, and each of its ~4,100 joins rebuilds the
loops of its faces (clone and fin diff of a loop of about 1,000 uses). Joining a whole chain
at once would remove it.

**Open.** (a) join a chain of edges at once, linear in the chain; (b) the seam-window join
above (a generated cylinder's circles stay split at the seam lune, `Why::Uses`; for BO12 to
close with a uv shift of the rest of the loop); (c) merging coplanar faces of different frames (needs the intersection test of
`scx-ssi`, above this crate); (d) the Boolean's `build.rs` still has its own merge and join,
to be replaced by these calls (BO12).

### 13.15 RP1 as built (11-28)

**Built.** `crates/scx-repair`: `heal(&Brep, OnItemFailure, &mut Cx) -> Result<Done<HealCause>,
RepairError>` and `items(&Brep) -> Vec<Item>`. The one item kind so far is `Item::Cluster(Cluster
{ vertices, edges, survivor, reach, target })`. `RepairError` is 01 §5.1's shape: `Cause`, `Items`
(collect mode only), `Exhausted { item, work }`, `Cancelled`, `Defect`. Its `RepairCause` is
`OtherDocument` or `Heal(HealCause)`, and RP2-RP8 add their own causes beside `Heal`. There are 12
`HealCause` variants, each naming its entity: 6 refused (`Spread`, `TooLong`, `OffFace`,
`EndOffVertex`, `NotClear`, `NeighbourShort`) and 6 unsupported (`NeighbourKind`, `FaceKind`,
`Sliver`, `LoopVanishes`, `Pinch`, `NotFinite`). `scx-check` gains `Finding::VerticesWithinCoincidence
{ a, b, distance, allowed }` and its `Undecided` twin (research 74 §3.3's pair test, which `check`
did not have). These are found by binning the vertices in cubes of twice the widest reach and
testing neighbouring cubes, after the gaps and on the budget they leave; a pair the budget does not
reach is `Undecided { why: Exhausted }`, as a gap is (74 R6).

**How a cluster heals.**
- Vertices joined by a curve edge are clustered by union-find when their distance is certified
  within the larger reach.
- The survivor is the vertex of the largest reach (the lowest id on a tie). The target is the
  centre of the cluster's box, as in the pin.
- Edges with both ends in the cluster are squeezed: removed with their uses. Every point of the
  edge's curve must be within the survivor's reach of the target, enclosed over 16 interval pieces.
- Every other edge at the cluster must be a line on plane faces. It is rebuilt between its new ends
  over `[0, 1]`, and its pcurves are the line's projection.
- Each rebuilt edge is certified against the check's own allowances:
  - it is longer than its reach;
  - its end is at its vertex within `re + rv`;
  - the lift of each pcurve is within `min(re, rb)` of the line.
- The target is clear of every other vertex by more than the larger reach. The test uses the
  same cube binning, plus the targets of the items already done.
- No loop is left empty, with two or fewer lines, or passing the survivor twice.

**Choices, with the case for and against.**

1. **The pair finding covers every vertex pair, not only pairs an edge joins.**
   - For: it is the defect itself, and 74 §3.3 asks it of the whole body. A heal fixes what the
     check reports, so the finding must exist before the heal can be held to it.
   - Against: heal merges only pairs an edge joins. A pair with no edge between them stays a
     finding until a later item kind handles it (open question 1). The check now costs a sweep;
     see the measurements below.
8. **Cubes, not a sort along x.**
   - For: CAD bodies are axis-aligned. A block's faces put whole grids of vertices in one x
     slice, and the first build (an x-sorted window) tested those pair by pair: 3.33M units and
     139 ms at 9,602 vertices, 56% of the gaps' time. Cubes test only points within two sides of
     each other, and a pair within the reach lies in adjacent cubes, whatever the rounding.
   - Against: a body with one wide vertex makes the side large, and that brings back pair tests
     near it (still correct). Past 2^52 sides a body falls back to one cube, which tests every
     pair.
9. **Clearance after the gaps, out of budget = undecided.**
   - For: the check's contract is that a budget past the structure part never errors and never
     gives a false finding (`gaps.rs` and `structure.rs` tests). The first build charged
     clearance as a hard `Exhausted` before the gaps, and those tests failed.
   - Against: a pair left undecided for budget carries the bracket `[0, inf)`, which says
     nothing. A caller who wants the answer gives more budget.
2. **`heal` takes `OnItemFailure { Stop, Collect, Skip }` and has no rounds.** 75 §6.5 wrote
   `heal(body, cx)` with no mode.
   - For: 01 §5.2 makes the mode explicit and the default all-or-nothing. Each item is certified
     against the items done before it, so dropping a failing item cannot change a later item's
     answer. One pass is the fixpoint, and every `Skipped` is round 1.
   - Against: a heal that could only succeed after a later item lands (for example, a sliver that
     a later collapse removes) is not retried. RP3 may need rounds back, as a cap the mode states.
3. **No GAP_SHARE. The bound is `min(re, rb)`.**
   - For: the check's two use questions are "edge on face within `re`" and "use follows edge within
     `rb`". The pcurve is the exact projection, so one lift gap answers both. A heal certified this
     way passes the check by construction, with no factor to tune. The pin's 0.5 was a share of one
     tolerance.
   - Against: the bound is tighter than the pin's when `rb < re / 2`, so some clusters the pin heals
     are refused here. That is correct by the check, and no case in the tests needs it.
4. **Certifying the two ends certifies the whole line.**
   - For: the lift of a plane's projected line differs from the line by an affine function of the
     parameter, so its norm is largest at an end. The two ends are enclosed in intervals.
   - Against: this holds only for lines on planes. Curved neighbours need SU6's gaps (RP2), and are
     `Unsupported(NeighbourKind)` / `(FaceKind)` until then.
5. **The survivor keeps its accuracy, and face planes are kept rather than refit.**
   - For: "no accuracy grew" is the truth, and moving a face would need its other edges
     re-certified.
   - Against: a cluster whose re-ended edges leave a face by more than their reach is refused
     (`OffFace`). It is not healed by widening, which the pin's SMLib healer would do.
6. **A re-ended edge between two clusters is re-certified by the later one with both new ends.**
   - For: the plan stays per item, and the later certificate is about the final line.
   - Against: if the later item fails, the edge keeps the earlier item's line. That is still
     certified, since it was certified with the earlier ends.
7. **Edges.** repair → brep, curve, num, surface (normal dependencies); check, mass and testkit are
   dev-dependencies only.
   - For: RP1 code reads no finding at run time. The items are found from the body by the same
     test the check makes, and the tests hold each heal to `scx_check::check`.
   - Against: 75 §7 drew repair → check. RP8 or a caller that heals from findings would add it
     back.

**Tests.**
- `crates/scx-repair/tests/heal.rs`: 8 tests on constructed polyhedra.
  - The hip roof (ridge δ = 1e-4) heals to the square pyramid: 5/8/5. The check passes after; no
    accuracy grew; `|V − a²h/3| ≤ area × largest bound`. With the accuracy at δ/10 it has no item
    and is left unchanged. With the slanted edges at zone accuracy it is refused `OffFace`.
  - The chamfered prism heals its bottom pair and leaves its top pair, which would be a sliver.
    Stop, Collect and Skip each return their own answer.
  - Two chamfers share an edge between clusters.
  - Budget exhaustion is typed at its item, and so is the stop flag.
  - A body from another document is refused.
  - The heal is deterministic.
- `crates/scx-check/tests/clearance.rs`: 3 tests, at 10d, d and d/10 against the block's own
  distances, plus exhaustion. No test was removed.

**Measured.** These are throwaway timers (release build, not committed).
- `check` on testkit blocks, n = 5 / 10 / 20 / 40 (V = 152 / 602 / 2,402 / 9,602):
  - clearance adds V work units: 152 / 602 / 2,402 / 9,602, against 6,900 / 27,600 / 110,400 /
    441,600 before;
  - it takes 63-90 us / 0.30 ms / 1.3 ms / 6.0 ms, against the gaps' 3.9 / 15.4 / 61.3 / 244 ms
    (+1.5-2.5%).
  - The x-sorted first build took 2,172 / 22,142 / 256,482 / 3,329,762 units and 0.09 / 0.95 /
    10.8 / 139 ms.
- `heal` (Skip mode):
  - hip roof: 59 units, 11.5 us;
  - one chamfer: 115 units, 17.2 us;
  - two chamfers: 215 units, 29.8 us.
  - The check of the same bodies takes 116 / 207 / 244 us, so a heal costs about a tenth of one
    check. The pin runs two full checks per heal (75 §6.4).

**Open.**
1. Vertex pairs within coincidence that no edge joins: merging them changes topology, not edge
   ends. This is a later item kind, or ST1's identification.
2. Moving an edge can make it cross another face. No tube-clearance test is made, since 74 §3.3
   defines none, and the sweep covers only vertex pairs.
3. The cube grid is built per call, once in `check` and once in `heal`. A memo in `Scratch`
   could share it when a heal is followed by its check.

### 13.16 CN1 as built (11-28)

`CompatibleCurves::<D>::from_curves(&[NurbsCurve<D>]) -> Result<Self, NurbsError>` in `crates/scx-nurbs/src/compatible.rs` (77 §4.3, R77 row 4). Steps: each curve's knots are mapped affinely onto the first curve's domain (end knots exactly the first's ends, interior knots clamped inside; a curve already on that domain is borrowed, not copied); every curve is elevated to the highest degree with `NurbsCurve::elevate`; the union of interior knots (largest multiplicity over the curves after elevation) is inserted into each curve; if any input is rational the polynomial ones get unit weights. Inputs are `&`, the result is new, nothing is half done on an error. Inputs that already share a knot vector come back bit for bit. One new cause, `NurbsError::NoCurves` (Refused), for an empty slice; everything else refused is an existing cause: `Unclamped` (work needed and an end knot not of full multiplicity), `Unstable` or `Degree` (from elevation), `Multiplicity` (the mapping rounded two knots together).

Decisions.
- **No snapping.** Knots `0.5` and `0.5 + 1e-12` stay two knots (tested). For: the pin's averaging moves geometry unmeasured. Against: more knots on lofts of nearly aligned sections (77 §9 expects it).
- **Weights by homogeneous insertion and elevation**, not by a weight solve: exact up to rounding for any positive weights, so no rational case is refused for its weights. Polynomial curves among rational ones get weights of exactly 1.
- **Unclamped curves are refused when work is needed.** Insertion cannot reach the ends of an unclamped vector, so the knots could never be equal. Against: a surface net with unclamped rows that differ is refused; none exists in the corpus.
- **Per-knot insertion** (`insert_knot` copies the polygon per knot, O(k n)). For: reuses the checked single-curve edit. Against: a batch insertion would be O(n + k); not measured as a cost until MK10 lofts need it.

Work counts (the test family: 3 curves, degrees 1-5, mixed knot kinds and domains, summed over curves and families): knots in 1630, out 3819; control points in 1049, out 3096. The growth is elevation (each interior knot gains `q - p` copies) plus the union.

Tests (`compatible::tests`, 4): 1,000 parameters per curve of every sampled family evaluate as the source at the relabelled parameter to `1e-9 (1 + |x|)`, with knot vectors and degrees equal; unchanged inputs come back bit for bit; near knots stay two and polynomial curves get unit weights; the empty and unclamped refusals.

### 13.17 FT2 as built (11-28)

`scx_nurbs::fit` (77 §2, row FT2): `Param` and `parameters`; `averaging` and `approximation` knot
vectors; `interpolate` / `interpolate_on` at given parameters with `End` conditions; `least_squares`
and `weighted_least_squares`; one banded solver. Typed `FitError` (cause per variant, `kind()`,
`name()`); no flags, setters, out-params or failing defaults.

- **`End<N>`** is `Point` (G0), `Tangent{d1}` (G1), `Curvature{d1,d2}` (G2), `Hermite{d1,d2,d3}`
  (G3): parametric derivatives at the end, which the caller derives from a unit direction, a speed
  and a curvature. Every condition is stated; the pin's estimate of a missing end derivative from
  the data is not ported. Points are `[f64; N]` for any `N`, so a homogeneous fit is `N = D + 1`
  and `Spline::into_curve` / `NurbsCurve::from_homogeneous` finish it (replaces `FitPoint`).
- **Knots by averaging** use one rule for every pair of end orders `(a, b)`: the interior knots are
  the means of `p` consecutive entries of the parameters with the first repeated `a` more times and
  the last `b` more. It reproduces eq. 9.8 for `(0,0)` and the book's end-derivative knots for
  `(1,1)` (tested against hand values); the pin has five routines for these cases. Needs `a, b < p`.
- **Banded solve**: Givens rotations row by row (`band.rs`, private), `p + 1` entries per row of
  `R`, any number of right-hand sides at once. A square system (interpolation) and a rectangular one
  (least squares) use the same code; no pivoting, and no normal equations, so a fit's condition
  number is not squared (the pin forms `N^T N` and a dense LU). A pivot below
  `columns * EPSILON * max entry` is `Singular { column }` (a span without data, fewer data than
  unknowns): the named tolerance replaces the pin's `LU_TOL`.
- **Least squares** holds the end point and `order` derivatives by pinning the first and last
  `order + 1` control points (the `k`-th derivative at an end depends on `P[0..=k]` with a nonzero
  last coefficient), then solves for the rest.
- **Not ported** (decided): first derivatives at every point and the closed-curve conditions (CN3
  and MK12's), LU reuse between solves (`cpts_with_matrix`; a surface fit pushes its rows again),
  `square_to_plane`, and `approx_end_directions` (direction held, reach free). The last is FT3's:
  it needs the unknown reaches as two extra shared columns of the solve and is only meaningful with
  the certificate; the band solver takes them as a Schur step.

Tests (truth is the closed form, not the pin): samples of a polynomial of degree `d <= p` (p 1-6)
interpolate back to 2e-11 (relative to 1 + |value|) at 200 parameters, with and without its own end
derivatives; random data with every end combination up to G3 meets `C'`, `C''`, `C'''` to 1e-8
and passes through every point to 1e-10; least squares of exact data from a random spline on its
own knots gives the control points to 1e-10 (weighted, any positive weights: 1e-9), also with
Hermite ends held, and with perturbed data the held ends are still exact; the fit is a minimum
(200 random perturbations never lower the residual); a polynomial lies in the approximation-knot
space and is recovered; a homogeneous quarter circle; typed refusals; and a 20 000-point
interpolation (a dense matrix would be 3.2 GB).

**Cost** (throwaway counter and timer, release build, interpolation of `n + 1` points in 3D,
rotation-entry operations counted as `width + N` per rotation; nothing committed):

| p | n | rotations x (p+1+3) | per point | time |
|---|---|---|---|---|
| 3 | 100 / 1 600 / 25 600 | 791 / 13 454 / 212 065 | 7.9 / 8.4 / 8.3 | 32 us / 0.41 ms / 4.0 ms |
| 5 | 100 / 1 600 / 25 600 | 1 971 / 30 726 / 495 558 | 19.7 / 19.2 / 19.4 | 18 us / 0.27 ms / 5.4 ms |

Linear in the number of points (per-point work constant to 5% over a 256x range, and about
`p + 1` times its row width); a dense LU of the same system is `n^3/3 = 5.6e12` operations at
`n = 25 600` and `n^2` storage. Least squares adds the same per data row, plus the `O(p)` pinned
points. The pin's interpolation is dense (`RealMatrix`); its least squares is banded but through
normal equations.

For: one solver, no squared conditioning, linear time, every end condition linear and exact.
Against: the knot rule for `a >= p` is refused (a G3 end needs `p >= 4` by averaging; explicit knots
via `interpolate_on` accept `order <= p`); rotations cost about twice the flops of a Cholesky on
the normal equations at equal `n` (not measured against the pin; the factor is in `p`, not `n`).


### 13.18 MK10c as built (11-28)

MK10's certificate module on its own, without the loft: `scx_surface::certificate`. The public API:
- `Proof<P>`, one of:
  - `Proved { bound }`;
  - `Refuted { at, by }`, where `by` is a proved lower bound of the witness's distance and lies above the tolerance;
  - `Undecided { bound: Option<Length> }`, the bound reached.
- `on_analytic(&NurbsSurface<3>, &Analytic, Accuracy, &mut Budget, &Stop) -> Result<Proof<Point2>, SurfaceError>`, with `Analytic::{Plane, Cylinder, Cone, Sphere, Torus}` built by `Analytic::of(&Surface)`.
- `on_circle(&NurbsCurve<3>, &Circle, Accuracy, &mut Budget, &Stop) -> Result<Proof<f64>, _>`.
- `turn_about_axis(&NurbsCurve<3>, Point3, UnitVec3, Extent1d) -> Result<Turn, _>`, where `Turn` is `Positive`, `Negative` or `Undecided`.
- `span_bound(&NurbsSurface<3>, &NurbsCurve<3>, Node, Node, Accuracy, &mut Budget, &Stop) -> Result<SpanBound, _>`. `Node { t, uv }`; `SpanBound` is `Bounded(Length)` or `Unbounded`.

SU7's recognition certificate moved here from `recognize.rs`, which now calls the shared `prove`. RP7 gets a typed verdict for every kind, with no failing default.

Decisions.
- **Home crate: `scx-surface`, not `scx-make` as 01 had it.**
  - For:
    - The surface certificate is SU7's, already in `scx-surface`. It needs the analytic kinds, their axes and NURBS inversion, all of which live there. Putting it in `scx-make` would either duplicate it or make `scx-surface` call upward.
    - RP7 (`scx-repair`) and MK11's patch certification both use it. `scx-repair` sits above `scx-make` in the layers anyway, but nothing that only needs the certificate should have to pull in the constructors.
  - Against:
    - 01 named `scx-make`.
    - `scx-surface` gains about 1,900 lines (about 1,500 moved or new beside its tests) and so builds slower.
    - `span_bound`'s one caller, the loft (MK10), stays in `scx-make`.
  - The layers decide it: `span_bound` reads only a NURBS surface and curve, inversion and Bernstein forms. 01's `nurbs` row is amended.
- **R6 limits:**
  - `on_analytic` stops at 2^16 pieces in all;
  - `on_circle` at 2^12 pieces and 40 halvings of a span;
  - `span_bound` at 2^16 segments and 12 halvings.

  Past a limit the result is `Undecided` (or, for `span_bound`, the bound reached), never a refusal. Each piece charges one unit of the budget and polls the stop.
- **Refutation is rigorous.**
  - On a surface, a corner whose bound is past the tolerance becomes a witness only when its proved floor distance, less the corner's coordinate slack, is above the tolerance. The cone's floor uses both nappes: `|rho - |s|| cos`.
  - On a curve, a witness is a point read at a span's ends or middle, its distance less the evaluation's rounding.
  - The truth tests check that `by` is at most the closed-form distance at `at`.
- **No early exit for recognition.** `recognize`'s certificate no longer exits early on an unprovable piece. It now halves until each piece is proved, refuted or at a limit. A piece whose sampled distance is already within 1/64 of the tolerance is not halved (the pin's `NEAR`).

Deviations from the pin.
- `span_bound` returns the finite bound reached past its segment limit; the pin returned infinity. `Unbounded` is kept only for a piece with no bound at all: a weight not proved positive, or a diagonal of degree above 52.
- The pin's "sliver" term is replaced by a plain norm bound: `sqrt` of the sum of each coordinate's `max |N/D|`.
- `on_circle` bounds the distance from the circle itself, `hypot(|F/W^2| / (r + foot), |Z/W|)`. The pin ran two separate tests, one for the radius and one for the plane.
- `turn_about_axis` takes a `UnitVec3` and an `Extent1d`, where the pin refused a reversed interval at run time. It has no budget, since it makes one pass with no halving.
- New error `SurfaceError::OffRail { at }` (Refused) for a node outside the rail's domain.
- Not ported: `meridian_collapse` and `axis_foot`, which belong to step 8's blends.

Truths. There are 10 tests in `certificate/tests.rs`, judged against closed forms.

`on_circle`:
- The pin's `certificate.rs:1658` (an exact arc is proved, and is undecided at tolerance zero).
- `:1678`:
  - A 1e-4 bulge is refuted at 1e-7 with `1e-7 < by <=` its true distance.
  - It is proved at 1e-3 with a bound at least the largest of 1,001 samples.
  - Another radius, centre or plane is refuted.
- `:1709` (an arc 1e4 from the origin is proved at 1e-9).
- The budget is charged and the stop polled.

`turn_about_axis`:
- `:1575`: a quarter circle turns one way; it turns the other way about the opposite axis or reversed.
- `:1601`: a curve that turns back, or a radial line, is undecided; the part before the turn is proved.

`on_analytic`:
- The exact image of every kind is proved within 1e-9. This covers the plane, both senses of the cylinder and cone, the sphere and the torus, all in a tilted frame.
- A cylinder 0.01 wider is refuted with `by <= 0.01`.
- A cylinder with an interior control point moved out 1e-3:
  - At 1e-6 it is refuted, with `by` at most the closed-form distance at the witness.
  - At 1e-2 it is proved, with a bound at least the largest of 41 x 41 samples.

`span_bound`, on a cylinder of radius 10:
- A rail circle of radius 10.5 gives a bound in [0.5, 0.5005].
- A rail on the cylinder gives 2.2e-13.
- A free cubic rail's bound is at least its largest sampled distance.
- Nodes off either domain are refused with a typed error.

Costs, release build on the build server, timed with throwaway timers:
- **`span_bound`:**
  - The on-surface rail takes 1 segment in 6.7 us.
  - The free cubic rail takes 7 segments in 0.48 ms, about 70 us a segment.
  - The off-surface rail at a tolerance 5e-4 above the exact distance 0.5 takes 1,403 segments in 48 ms, about 34 us a segment. Each segment is one inversion of the rail's middle plus a diagonal of degree `du + dv` and its `max_ratio`. The segment count grows as the tolerance nears the true distance. MK10's caller should pass its loft tolerance, not the distance it expects.
- **`recognize`:** the suite takes 10 to 12 ms on base 8fe3f67 and 10 ms on the branch. No change is measurable on its tests: the halving that replaced the early exit is bounded by `NEAR` and the piece limit.

### 13.20 BR11b as built (11-28)

**What was built.** `join_edges` and `heal` (`scx-brep` `draft/heal.rs`) join a whole chain of
edges on one curve at once: a maximal run through free vertices (each the end of exactly two
joinable edges, both or neither protected) is planned as one join, so each affected loop is
rebuilt once per chain, not once per pair. `join_edges_at` is unchanged and is the primitive:
a vertex that is in no chain, a chain of one pair, a closed ring, and a chain with any
refusal (`Why::Uses` for pcurves that are not equal and running on, or a use of a chain edge
outside a whole run of the chain) go pair by pair, in the order of the vertices, exactly as
before, so the refusals are reported as before.

**Decisions, each with a case against.**

1. *The pair check is one function (`link`) used by the single join and the chain walk*, so a
   chain is exactly the pairs a single join would accept. For: no second set of rules. Against:
   the chain walk evaluates each link twice (walk, then plan), which is linear and small next to
   the loops.
2. *A loop's run must cover the whole chain* (forward in order, reversed in the other), else
   the chain falls back to the pair path. For: it cannot accept what the pair path would refuse
   (a use pair of two edges but not the third). Against: a loop that legitimately holds part of
   a chain (not possible at a free vertex, where the only two edges are the loop's way through)
   would be refused the fast path.
3. *Survivor is the lowest id of the chain*, as the single joins leave it (each takes the
   lower); accuracy is folded in chain order, the interval by the same `run_on` from the left.
   Against: the fold order differs from the vertex order the pair path takes, so a tie in
   accuracy between unequal records could pick another record; no test finds one.
4. *Reports*: one `EdgeJoin` per vertex of the chain, naming the edge on the far side from the
   survivor, in chain order; the single joins name the pair's higher id in vertex order, so
   `absorbed` of a middle pair may differ while the set of absorbed edges is the same.

**Tests** (`tests/heal.rs`, one new, 15 in all): `joining_a_chain_at_once_equals_the_single_joins`
joins by `join_edges` and by `join_edges_at` at every vertex in order, on four lattices (with
and without the protected line) and five cylinders, and requires the same number of joins and
the same dump of every face, edge (geometry and fins) and vertex record. All 14 earlier tests
pass unchanged.

**Measured** (a 24-core box, unoptimised, whole test including build and check; a throwaway
counter of loops rebuilt and their uses, not committed): the 4,102-face bar 6.2 s to 0.36 s (4.2 s
on a quieter run before), loops rebuilt 8,188 to 12, uses copied 7,375,455 to 13,383; the 20 x
20 x 20 lattice's `heal` 0.30 s to 0.25 s, loops 456 to 24, uses 19,380 to 1,236.

**Open.** The cylinder wall's face merge stays pairwise across the seam (not a natural part of
the chain; a seam group needs the uv-window shift of 13.14 (b)). A ring of edges (a circle in
pieces) still joins pair by pair, quadratic in its pieces.

### 13.19 FT1 as built (11-28)

`scx_nurbs::deviation` (77 §2.3, row FT1): `distance` and `distance_by_span` (`SpanDistance`) for the
same-parameter distance of two curves, `distance_floor`, and `interpolation_bound`; typed
`DeviationError` (cause per variant, `kind()`, `name()`), generic over the dimension `D`. Not
ported: `certified_hausdorff` (no row names it). The pin's 20 tests: 12 port as they stand (the
numbers-not-finite, overflow and underflow ones change their cause types), the 4 `certified_hausdorff`
tests and the clamped/degree-cap refusals go (a built `NurbsCurve` is finite, degree-checked, and
needs no clamped knots here; the rational-refusal test is replaced by rational tests below).

- **Bezier pieces by the blossom, not by inserting knots.** Each common span's piece of each curve
  is read from that span's `p + 1` local control points by de Boor's recurrence with the arguments
  `s`, `e` (every control point `p` convex combinations deep). The pin refines a copy of the curve
  at the other's breakpoints and extracts the pieces, charging every span for all the insertions
  (`gamma_(12 (I+1))`, `I` the whole curve's inserted knots). Here a point depends on its own span
  only, `gamma_(12 p)` of `2 M`: a span's bound does not grow with the knot count. A refinement of a
  curve against itself has bound at most `2 x floor` (test), and no clamped end is needed.
- **Rational curves** (new; the pin refuses them), through homogeneous points `(w P, w)`, the other
  curve with unit weights if it is polynomial. With numerators `A`, `B` and weights `Wa`, `Wb` of a
  span's two pieces, `a - b = (A Wb - B Wa) / (Wa Wb)`; the numerator is a Bezier piece of degree
  `pa + pb` with control points `n_k = sum_{i+j=k} C(pa,i) C(pb,j) / C(pa+pb,k) (A_i wb_j - B_j wa_i)`,
  so `|a - b| <= max |n_k| / (min wa * min wb)` (a Bezier weight function is a convex combination of its
  weights). No elevation. Rounding: each homogeneous coordinate carries `e` (blossom plus frame), the
  exact numerators differ from the computed by `4 s e + 2 s^2 gamma_(terms+10)`, `s` the net size plus
  `e`; the least weights are lowered by `e`, and a weight within `e` of zero is
  `WeightsLost`. Against: not the polynomial bound's tightness (below); a rational pair with
  identical weights could use the cheaper convex-combination bound `max |P_i - Q_i|`, not done since
  after a refinement or elevation weights agree only to rounding.
- **Floor** is polynomial only (`RationalFloor` otherwise): a rational bound divides by the second
  curve's weights, so no number is below every bound. The floor forms `a`'s errors at its own degree
  and the other's at degree 1 (the least), by the operations the bound uses, so no span's bound is
  below it to the bit; self-comparison is then above the floor by the degree term, not equal to it
  (the pin's equality held because its error did not depend on `p`).
- **Pin bound not certified, fixed or noted.** (1) The pin's `interpolation_bound` added a count
  `gamma_(12 p + 4)` that belonged to its own evaluation routine; here evaluation is the blossom the
  bound's own count describes, so count and code agree. (2) The pin's `size` for the evaluation is the
  largest coordinate in absolute position; kept (no frame move, the data points are in it). (3)
  the pin's norm factor `2` stands for `sqrt(3)`; here `ceil(sqrt(D))`, so any `D` holds. No case
  where the pin's polynomial bound was below the truth was found (a sampled search over 6 pairs and
  hundreds of spans); the changes are in how the rounding is counted.
- **Tests** (21): self, refinement, elevation (bound at least the floor, at most twice it, below
  1e-12); a moved control point bounded by the move and above the 2 000-point sampled distance; other
  degrees and knots on common pieces; a periodic (unclamped) curve's ends by the general basis;
  interpolation misses (0.5 exactly to 1e-12); non-finite parameters and points; overflow by name;
  the 1e-200 underflow case, both calls; size not place (1e9); other domains refused; the largest span
  is the distance bit for bit; spans are the breakpoint union in order; each span holds its sampled
  gaps (6 pairs); no bound below the floor, and the floor follows size; spans outside a moved point's
  support at rounding level; the circle (below); a rational curve against its refinement and
  elevations (< 1e-12); a moved rational point; weights near zero refused; spans count linear; error
  names and kinds.
- **Circle** (closed form): quarter circle as quadratic rational against the cubic through it at four
  parameters. Radial error `max ||C(t)| - 1| = 8.91e-3`; the sampled same-parameter distance is
  `9.31e-3`; the bound is `4.58e-2`, 5.1 times the radial error and 4.9 times the true distance, and
  at least both (asserted at most 8 times). The looseness is the degree-5 control polygon and the
  weights (least 0.707); subdividing the span would tighten it (not done: one call, one bound).

**Work per call** (release build, throwaway timer, cubic against a cubic with one moved point,
`n + 3` points): 100 / 1 000 / 10 000 / 100 000 spans take 0.13 / 1.24 / 12.7 / 121 ms, 1.2-1.3 us
per span at every size: linear in the spans. The polynomial per-span work is `(p + 1)` blossoms of
`p (p + 1) / 2` combinations (`O(p^3)`), plus one elevation per piece when the degrees differ. The pin
extracts after a refinement of a copy of the curve (`O(spans x points)` for the insertions).

**Tightness** (bound against the 20 000-point sampled distance, polynomial): moved control point
1.12, quadratic against cubic 1.11, a quartic pair 1.0000, a cubic against its elevation 1.08
(a moved point). Against itself or a refinement the bound is the rounding floor: 1.6e-13 on a net of
size 5 (sampled distance 1e-15).

Open: whether the rational bound should subdivide a span while the bound exceeds a caller's aim
(adaptive, so FT3 gets the tightness it needs on rational sources, at the cost of a variable work per
call); whether `certified_hausdorff` is wanted (CN4's `through`, PK1's net rounding use the same-parameter
distance only).

### 13.21 BO13b as built (11-28)

`scx_boolean::imprint_curves(body, face, &[Cut], cx) -> Result<Imprinted, BooleanError>`
(`imprint_curves.rs`; tests in `tests/imprint_curves.rs`). `Cut::whole(curve)` or
`Cut::over(curve, interval)`; `Imprinted { done: Done<NoItems>, regions: Vec<CutRegion> }`, a
`CutRegion` being a face of the result and a point inside it. The curves are read in the
plane of the face as lines and circles (arcs), each proved on the surface by
`scx_surface::curve_on_surface` (`Leaves` is `Refused(Cut(OffFace))`), crossed with the face
boundary and with each other by `scx_planar::crossings` (moved onto both curves by BO17's
`polish`), and the meets within coincidence are one point. Each curve is kept between its
consecutive points where its middle is inside the face (`Region::classify`). The kept pieces
are `Section`s over synthetic merged points (the face's vertex, the edges through the point
with their parameter, or the face), run through the same stage 5 as `imprint` with an empty
second operand, then `finish_target` (the cleanup `imprint` already had, now shared). So edge
cutting in the neighbouring faces, exact pcurves, face tracing, holes and lineage are not
rewritten; a section with no tool face derives from the face only.

Errors: `Refused(Cut(NoCurves | NoFace | OffFace | Misses | Overlap | Dangles))`,
`Unsupported(Cut(Surface | Curve))`.

Decisions, with cases for and against:

- **`&[Cut]` where 75 wrote `&[Curve]`.** A line has no ends and a projected curve (SF1) is
  a bounded piece, so the interval is part of the input. For: BO16b passes projections
  unchanged and a whole curve is still `Cut::whole`. Against: a second type. `Report<C>`
  has no item list, so the regions ride in `Imprinted`, not in `Done<Regions>`.
- **Planar faces only, lines and circles only.** For: every crossing is certified and the
  pcurves are exact, as BO17; the pin's own cases are planar sheets. Against: a circle on a
  cylinder wall has an exact pcurve and is common; it needs curve-curve crossing in the
  wall's uv, which waits for the step 5 intersector. Both are typed `Unsupported`, never a
  wrong answer; ellipses wait on BO17's arcs being widened.
- **Stage 5 reused with synthetic points, not a new tracer.** For: no second copy of edge
  splitting across faces, pcurve writing or hole placement; the face cut is the one
  `imprint` writes. Against: a fake `Interference` and `Section` (the second face is the same
  id, unused) tie this to stage 5's field layout; the empty operand is built per call.
- **A free end inside the face is refused (`Dangles`), as the pin.** Against: stage 5 would
  drop it silently. For: a dangling curve is almost surely the caller's error, and BO16b wants
  every projected curve to bound something. A curve that contributes nothing is `Misses`.
- **A curve that only slits (hole to boundary) is allowed**: one region, the face with the cut
  twice in its loop. The pin refuses it as `CurveDoesNotCut`. Against: nothing is bounded.
- **Shared stretch of two cuts is refused (`Overlap`)**; one with the boundary is dropped and
  its ends are points. Deduplicating two equal curves silently would hide a caller error.
- **Region point**: the middle of the widest stretch inside the face on a horizontal uv line
  through the box of its outer loop (first of 7 heights that has one), on the loop samples.

Truth tests: a disc cut from a cube face (pi/16 and 1 - pi/16; 9 vertices, 13 edges, 7
faces), a line (two halves; 10, 15, 7), two crossing lines (four quarters; 13, 20, 9), a
circle of radius 0.6 across the four sides (central area `pi r^2 - 4 (r^2 acos(d/r) - d
sqrt(r^2 - d^2))` and four equal corners; 16, 24, 10), nested circles (pi/100, 0.08 pi,
1 - 0.09 pi), a chord of a disc cap (segment area), a bounded curve equal to the whole line,
determinism, and the seven refusals; volume 1 and pi unchanged.
Added work: none to existing entries (the cleanup was moved, not changed); the new call costs
one `crossings` per atom pair with meeting boxes, quadratic in atoms (a few for these cases).

### 13.22 BO25 as built (11-28)

`scx_boolean::combine(a, b, &Rule, cx) -> Result<Done<NoItems>, BooleanError>`
(`crates/scx-boolean/src/boolean.rs`, `cells.rs`); `boolean` is `combine` with `Rule::of(op)`,
and `boolean_given` passes `Rule::of(op)` too, one pipeline. A `Membership` is the set of operands
a cell lies in (bits over operand indices). A `Rule { solid, faces }` says which cells are solid
(`solid: &dyn Fn(Membership) -> bool`) and which faces with the same state on both sides are kept
(`Faces::Boundary`: none, the regularised result; `Faces::Walls`: solid on both sides, each cell
its own region; `Faces::Closure`: walls and laminas or sheets, void on both sides;
`Faces::Where(fn)`: chosen by the two sides' memberships). `Rule::of(op)` is the Boolean;
`Rule::with(solid, faces)` any other.

What the build now holds (04 row 16):

- *Walls.* A face with solid on both sides, kept by the rule, is one face used by two shells
  of different regions. Shells come from union-find over the radial sectors about each edge
  (`cells::shells`), so two boxes sharing a face give two solid regions and one shared face; a
  cell-by-cell result of overlapping boxes gives three solid regions with the overlap's faces as walls.
- *Laminas and sheets.* A kept face with void on both sides is used twice by one shell of a void
  region; its free edges (one fin) are allowed only for these faces (`edges(m, free)`). Coincident
  faces of two boxes on a patch give a lamina when the rule keeps them; a plane's section of a
  box is a sheet.
- *Touches in a face.* Where the operands touch at a point inside a face (a sphere on a box, two
  tangent spheres, the seam cases), that point is a collapsed edge `[v, v]` with one fin, a
  `UseGeom::Point(uv)` loop of its own, in each kept piece that holds it inside (`cells::touches`).
  The six such recipes (tangent and seam spheres on boxes, two spheres, a box minus its inscribed
  sphere) were `Unsupported(NonManifold)`; they now build as solids with the contract passing.
  A touch that no kept piece of one of its faces reaches is not in the result (that face's
  material is gone there, the other face is smooth) and is skipped: a ball inside a cube
  touching one face and crossing another builds all three Booleans, and only the difference
  holds the point. This cleared every `non_manifold` answer in the algebra suite (`boxC` against
  `sphereOnFace`, which touches `boxC`'s y = -2 face from inside: 7 cases over five laws were
  skipped as Unsupported, now asserted).
- *Nesting.* Shells that share a face never contain each other; a void shell of zero volume lies
  in the void round it. A cavity wall whose box reaches past its holder's (a face's box encloses,
  a sphere's reaches past its poles) falls back to `holders_loose`, which tests containment of the
  cavity's points rather than boxes, only after the box test found no holder.

`Unsupported(NonManifold)` is left for exactly three things (the `BooleanUnsupported::NonManifold`
doc): two kept faces leaving an edge of three or more fins in one direction, or one with no
direction there (no normal at the edge's midpoint), so their radial order is undecided; a touch on
a piece's boundary (an edge or vertex of a kept face), where no point loop is the right form; and
scx-bodyq's own `NonManifold` for an operand where more than two regions meet at a place a query
reads. The last matters to BO12, which feeds wall bodies back in as operands.

Decisions (analysis and adversarial pass):

1. *The rule is closures over a `u64` membership, not an enum of the three Booleans.* For: BO12
   needs n-ary selections (at least one, exactly k, a chosen cell) and the predicate is the honest
   signature; `Rule::of` keeps the three. Against: a dyn call per piece (measured below, no cost
   seen) and a 64-operand cap; BO12 can widen `Membership` if it needs more.
2. *The regular path keeps the old shell builder; the radial one runs only when walls or laminas
   are kept.* For: no change to every regular result, no new cost there. Against: two shell
   builders, which BO12 may unify once its cells are general.
3. *`Faces::Closure` keeps faces only.* The closed intersection of boxes sharing an edge or a
   vertex is a wire or a point; `combine` builds no wires or lone points, so that result is empty.
   For: scx-brep holds lone vertices only in shells of their own and BO18's `intersect` already
   gives the wire; the regularised and wall results are what callers ask. Against: the closure is
   then not the topological closure in those cases; BO14 or a later row adds wires and points.
4. *A touch is a point loop, not a lone vertex of the shell.* For: it is on the face, so a query
   or a later Boolean finds it on the face's loops, and the difftest recipes (patch complexes) say
   the same. Against: a degenerate edge is one more form the checks must allow; the contract and
   recipes pass with it.
5. *`holders_loose` for cavity walls only.* A void shell (a lump in a cavity) still nests by
   boxes; with a loose box it could be placed outside. Open: no case seen; BO12 should decide on
   points for both.
6. *Recipe truths changed.* `scx-testkit`'s six touch recipes were `Unsupported(NonManifold)`; they
   are now `Built` with cells and volumes in closed form (truth over pin: the pin builds them too).

Measured (release, best of 7 x 5 runs, before / after, microseconds): plate-4 2970 / 2970, plate-12
120565 / 121667-122245, gear-60 87856 / 87342, box-box-union 124.2 / 122.2, sphere-and-box 45.2 /
44.3, coplanar-union 204.1 / 201.2, torus-minus-box 62.9 / 61.3, corner-contact-union 98.1 / 98.0,
edge-contact-union 207.5 / 207.3, disjoint-union 57.4 / 57.6 (box-cyl-hole noisy both sides, load
10-18). Added on the regular path: the rule's call per piece and, when nesting runs, each shell's
face ids and a sorted merge to test sharing; the touch and loose-holder work run only where the
Boolean used to fail.

Tests: `crates/scx-boolean/src/tests/nonmanifold.rs` (9): the spelt rules are the Booleans, boxes
sharing a face (closed intersection a lamina of area 1 with four free edges; walls two unit
regions and one two-sided face), a box on a box sharing a 1 by 1 patch, boxes sharing an edge (two
regions at a four-fin edge, closure empty) and a vertex (two outer shells at it, closure empty),
overlapping boxes cell by cell (three regions of 1.75, 0.25 and 1.75, six walls), a box in a box
cell by cell (the inner box's faces the outer cell's cavity wall), sections by a plane (a 2 by 2
square, a disc of pi r^2, free edges), the closure of a regular result is it.
`contacts.rs`: `point_contacts_are_built` (was the Unsupported check) asserts volume, cells and a
point loop per touch. Changed on purpose: `whole.rs`'s `non_manifold_results_are_unsupported`
(proved a ball on a cube was refused) is now `a_ball_on_a_cube_touches_it_at_a_point` (volume
1 + pi/6, two solid regions, contract); new `a_ball_touching_a_face_from_inside_and_crossing_another`
(the three volumes in closed form, a vertex at the touch only in the difference); `scx-boolean/tests/recipes.rs` and `scx-testkit/tests/recipe.rs`
judge the six recipes as built. `scx-difftest`'s `t_slice` counts a touch as truth's patch
complex does (a vertex of each sheet, a point loop of each patch) on both sides: scx's loop of one
collapsed edge, or a seam or pole vertex that is a touch; the pin's vertex loop, whose vertex its
Euler count had missed. The six recipes' work joins `slice_work.txt` (9 to 78).

Open: wires and points in `Closure` (BO14); void-shell nesting on points (BO12); scx-brep's sphere
face box past its poles is loose (a tighter box helps every nesting test).

### 13.23 CN2 as built (11-28)

`crates/scx-nurbs-surface` (77 §4.3, R77 row 4, CN1's `CompatibleCurves::from_curves` reused):

- `NurbsSurface::iso(axis, t) -> Result<NurbsCurve<D>>` (`iso.rs`): the curve where parameter `axis` equals `t`, along the other parameter (`iso(U, t)` is `v -> S(t, v)`; the pin's `Direction` names the free parameter, this names the fixed one, and `Direction::UV` is gone). The lines of the net along `axis` are taken as `CompatibleCurves`, `t` is inserted to multiplicity `p` (nothing when it already is one), and control point `k - p` of each refined line (`k` the last knot equal to `t`) is the curve's point; at an end of a clamped domain it is the boundary row, copied. Rational surfaces give rational curves from the homogeneous points.
- `NurbsSurface::restrict(&Extent2d) -> Result<Self>`: splits at each end of the box that is inside a domain; parameters are kept, so `S'(u, v) = S(u, v)` on the box and the domain of `S'` is the box. A box equal to the domain returns a copy bit for bit.
- `CompatibleSurfaces::from_surfaces(axis, &[NurbsSurface<D>])` (`compatible.rs`) with `axis()`, `knot_vector()`, `len()`, `surfaces()`, `get(i)`, `into_surfaces()`: every line of every source along `axis` goes through one `CompatibleCurves::from_curves`, then the lines are split back into surfaces; the other direction of each is untouched. Each result is its source with the `axis` parameter mapped affinely onto the first source's domain; rational if any source is.
- Typed causes (new): `NurbsSurfaceError::Restrict(RestrictCause::{Outside, Empty})` and `NoSurfaces`, all `Refused`. A `t` outside the domain or not finite, an unclamped end, and the lines' compatibility causes come as the existing `Edit { axis, cause }` over the curve cause. No input is changed (`&`), nothing is snapped.

Decisions.
- **Insertion, not the pin's local de Boor.** The pin runs the triangle on the one span (`O(lines p^2)`) and extrapolates outside the domain. Insertion on the lines costs `O(lines n)` per call (the polygon is copied) but is the checked edit of CN1/NS3, keeps the rational case in homogeneous form for free, and shares the multiplicity and domain checks. Against: a caller taking thousands of iso-curves of a large net (a Gordon network, MK11) pays `n/p^2` more; a local triangle can replace the body without changing the signature if MK11 measures it.
- **Outside the domain is refused**, not extrapolated: the pin's end-span continuation is a surface the net does not define.
- **`restrict` cuts, never snaps.** The pin's `extract_patch` moves cuts within `1e-6` onto knots; a cut a hair from a knot leaves both knots (more knots, exact geometry). A zero-width box is `Empty` (it has no area; the caller wants `iso`). Cost: up to four splits, each computing both pieces and dropping one (about twice the minimum); not measured as a need.
- **Compatibility over all lines at once**, not one representative line per surface: simple, and the union and the result are the same since the lines of a surface already share knots. Cost `O(sources lines)` curve edits where one line each plus a replay would do; a batch `from_curves` on `CompatibleCurves` inputs is the follow-up if MK15b shows it. A rational source's lines round-trip through `w P / w`, so already-compatible rational sources are not bit for bit (polynomial ones are, tested).
- **Domain mapping is CN1's:** the first source's `axis` domain; the caller who needs another maps the first.

Work counts (compatibility test family: groups of 3 surfaces over both axes, degrees 1-3, uniform, random and multiple knots, polynomial and rational, `axis` domains `[0,1]`, `[-2,1]`, `[5,5.5]`): knots along the axis in 326, out 588; control points in 1300, out 2848 (elevation to the highest degree plus the union, as in 13.16).

Tests (`construct_tests`, 11; truth is a closed form or the source): the iso-curve of the NURBS cylinder (9-point rational quadratic circle, radius 2.5, height 3) at 25 heights (ends, `1e-9` from each end, random) matches the analytic circle (each quarter's rational Bezier written out, turned by right angles) at 2001 parameters to `1e-14 (1 + |x|)` with radius `r` to `1e-14 r`, on the circle's own knots and degree; across the circle (`iso(U, t)`, at a knot, between knots and at the ends) it is a degree-1 line from the base point to the top; the bilinear patch's iso-curves are lines equal to the lerp of its edges to `1e-15`; random surfaces' iso-curves (every knot kind, polynomial and rational, parameters on and within 4 ulps of knots) evaluate as the source at 40 parameters to `1e-11` with the other direction's knots; `restrict` agrees with the source at 121 points on 100+ boxes (domain, half-domain, knot-adjacent, random) to `1e-10`, with the box as domain, source degrees and clamped ends; the whole domain restricts to the surface bit for bit; compatible surfaces evaluate as their sources (200 parameters each, relabelled), with equal knots, the highest degree, the other direction's knots kept, and inputs unchanged; already-shared polynomial knots come back bit for bit; refusals (empty, outside, not finite, unclamped, no surfaces) with their causes and unchanged inputs.

### 13.24 MK5 as built (11-28)

`scx_make::sweep(&Region, &Frame, &Path, &Document) -> Result<Made<SweepFaces>, MakeError>` sweeps a
line-and-arc region, placed in the frame's `x, y` plane, along an MK7a `Path` with no law: the
profile is carried by the path's rotation-minimising frame (`frames`, `Stop::At` at each piece's
start, `Stop::Corner` at each mitre, `Corner::stretch`; nothing re-derived). The frame's origin is
the path's start and its z axis the start's tangent. `SweepFaces { start: Option<FaceId>, end:
Option<FaceId>, walls: Vec<Vec<Vec<FaceId>>> }`, walls `[piece][loop][segment]` with segments in
the order given to `Region::new`; the caps are `None` for a closed path. The module is
`crates/scx-make/src/sweep.rs`; `frames.rs` gained the crate-private `Path::joints` (each piece
with its start fraction and corner).

Decisions, with cases for and against:

- **Walls by kind, chosen in a plan before anything is built** (R4, R5). A line piece is an
  extrusion: a profile line's wall is a plane, an arc's a cylinder. An arc piece is a partial
  revolve about the arc's axis (which lies in the profile's plane): a line's wall is a plane
  across the axis, a cylinder or a cone (MK4's snap rules: within the zone in height a plane at the
  mean height, in radius a cylinder at the mean radius, else the cone with the revolve's frame and
  half-angle), an arc's a sphere (centre on the axis), a ring torus or a horn torus; a spindle arc
  is `Unsupported::SpindleTorus` as in the revolve. For: no B-spline net, no sampling, no
  orientation pass; the sense of each surface follows from the profile's side. Against: the
  revolve's code is not shared (its plan is private and about the frame's y axis); the snap rules
  are restated, about 60 lines. Sharing waits for a second user of a "revolve about any axis" plan.
- **One draft, sections shared, no stitch.** Each joint's section (vertices and rim edges) is made
  once and used by the walls either side and by a cap; the edge along a piece is a line on a line
  piece and a circle about the axis on an arc piece. For: the pin's per-piece bodies plus copy and
  global stitch (75 §3.4) go, and nothing is matched by distance. Against: none found; the record is
  `[piece][loop][segment]` rather than the pin's flat face list.
- **Mitres in closed form.** At a corner between lines the section is the profile turned by the
  corner's half rotation into the bisecting plane and stretched by `Corner::stretch` along the turn
  (`to - from`). Its lines stay lines; its arcs are ellipses whose principal axes are the
  eigenvectors of the placement's Gram matrix (`psi = atan2(2 g12, g11 - g22) / 2`), semi-axes
  `r |ex'|`, `r |ey'|`, and both cylinders either side carry them (the writer's ellipse-on-cylinder
  pcurve). For: no Boolean, no SSI, no `scx-ssi` dependency (75 §8 listed one for "mitre conics";
  not needed). Against: a corner next to an arc piece would cut a cone, sphere or torus by its
  mitre plane in a curve that is not a conic (a torus's is quartic): `Unsupported::CornerOnArc`
  until the procedural kinds or a fitted curve can carry it.
- **Closed paths.** A path that ends where it starts (`Path::is_closed`) has as many sections as
  pieces, the last piece ending on the first section; no caps; each hole's walls line a hollow of
  their own (`Assembly::hollow`), as a full revolve's holes do. It may close smoothly or at a
  corner between two lines (the first section is then that mitre, built from the start's side: half
  the closing rotation backwards). A whole-turn arc is allowed only as the single piece of a closed
  path (a torus or, for a square, two cylinders and two annuli). The profile must come back to
  itself: the end's rotation (after the closing corner) moves the farthest profile point by at most
  the zone, else `Refused(ClosedTurned { off })`. For: the pin cannot close at a corner; an
  out-of-plane closed path needs the twist that makes it close, which is MK7b's law. Against: a
  closed path whose holonomy is a symmetry of the profile (a square turned by 90 degrees) is
  refused although its body exists; that needs the profile's symmetry, not the frame's, and is left
  open.
- **Refusals by closed form.** `TightArc { piece, radius, reach }` when an arc's radius does not
  exceed the profile's reach towards its axis (its support function in that direction: vertices, and
  an arc's centre plus radius where its normal lies within it) by more than the zone.
  `MitresMeet { piece }` when a line piece's length does not exceed the profile's reach along
  `n_out / (t . n_out) - n_in / (t . n_in)` (the two mitre planes' slants, `t` for an end with no
  corner) by the zone: a U's middle piece is refused, a zig's (parallel mitres) never is.
  `ArcTurn { piece, angle }` for an arc of a whole turn or more (within the zone at the widest
  radius) unless it is that single closed piece. `Placement { offset, tilt }` for a frame off the
  path's start (zone) or its z off the start tangent (`G1_TANGENTS`). `Path(FrameError)` for a
  closed path that doubles back where it closes. `Unsupported::HelixPiece { piece }` for a helix
  (the procedural kind; a zero rise is still a helix). `Defect::Station(FrameError)` if a station
  the plan asks for is refused (cannot happen for a valid path).
- **A profile touching an arc's axis is refused as tight**, not built with a pole as the revolve
  does. For: a pole needs collapsed rails and walls that end at a point on an arc piece, and the
  line pieces either side would then meet that piece at a section with a collapsed edge; the plan
  stays one shape per piece, and the case (a profile on the axis of its own bend) is one a revolve
  builds directly. Against: a deviation from MK4's behaviour
  for the same profile; recorded, open.
- **Not checked**: the swept body meeting itself across pieces that are not neighbours (a path
  that comes back near itself). The pin does not check it either; a later check would be a
  distance between non-adjacent pieces' tubes. Checked since issue 638 for a region square to a
  path with a corner or a closed one (`sweep::walls::crossing`): two pieces whose hulls are not
  shown apart have their finished walls asked by the body check's crossing test. After a proved
  crossing the path is cut at every corner and the runs united; where that cannot be done it is
  `Refusal::PiecesMeet` with the two pieces and the place. A pair the test does not decide is
  united the same way, or refused (`Refusal::PiecesUndecided`).

Pin shapes designed out: per-piece bodies plus copy and global stitch; the planar path's Boolean
union per piece and SSI per mitre; `cap: bool` (open paths always have caps and closed ones none;
an uncapped open sweep is a sheet body, left for a sheet entry if one is asked for); a G1-only path (corners are mitres here);
the try-chain that swallows a failed piece.

Deviations from 75 (§3.5, §7, §7.2): no `scx-ssi` dependency (mitre conics in closed form; 01's
`scx-make` row may drop it); a corner next to an arc piece is `Unsupported`, not built; closed
paths may close at a corner; the record is `[piece][loop][segment]`.

Measured (release, throwaway timers, best of 20 runs of 50, single lane): a 3 x 4 rectangle along
a line 15.7 us against `extrude` 14.3 us (+10%, the frame stations and the plan's maps); a circle
along a line 10.3 us against 9.8 us (+5%); a rectangle along a quarter arc 25.3 us against
`revolve`'s quarter turn 25.9 us; a circle 12.5 us against 12.2 us; an L of two lines with a
mitre 24.6 us (rectangle) and 16.6 us (circle, an ellipse mitre). No existing path changed:
`Path::joints` is new and the error variants are new arms.

Tests (`crates/scx-make/tests/sweep.rs`, 21), all against closed forms with the structure check
(two fins of opposite senses per edge, Euler-Poincare) and the BR8 oracle: a straight rod and a
tilted straight square (prism volume and area); a quarter arc (Pappus: a centred and an off-centre
circle, an off-centre rectangle with its annular-sector caps); an arc piece's kinds (plane, cone,
torus, cylinder) and its Pappus volume; line-arc-line rods; a five-segment profile's counts
(12 F, 25 E, 15 V) and kinds per piece; square Ls at 60, 90 and 120 degrees (`a^2 (L1 + L2)`,
mitre vertices at `hypot(a/2, a/(2 cos(theta/2)))`); a circle L whose mitre is the ellipse of
semi-axes `r` and `r sqrt 2`; a four-piece out-of-plane polyline tube (circle and square); a bend
then a corner; a square with a round hole along a bent path (genus 1); a closed square frame
(square and circle, four ellipse mitres); a closed frame with a hole (a hollow, four shells); a
whole-turn torus and square ring; determinism to the bit; and the refusals `TightArc` (and the
same circle moved off the axis built), `MitresMeet` (a U refused, a wider U and a short zig built),
`Placement` (offset and tilt), `HelixPiece`, `CornerOnArc`, `ArcTurn` and `ClosedTurned` (a
tetrahedral closed polyline, turned by 60 degrees). Truths from the pin's `sweep_cornered.rs` (75
§8.2) are the mitre-joined polyline tubes above; none are ported verbatim (they build through
the pin's stitch).

Open: the profile-symmetry closing above; the pole case; self-meeting across pieces; corners next
to arcs (procedural kinds or fitted mitre curves).

### 13.25 MK7b laws (11-28)

The first part of MK7b: the sweep's laws over MK7a's frames, everything that places the
profile at a station, and one public `sweep` shared with MK5 (§13.24). The walls of a sweep
with laws wait on step 5's procedural sweep kind (`Surface` has none). Code in
`scx-make/src/sweep/mod.rs` (laws, entry) and `sweep/rail.rs`, beside MK5's
`sweep/walls.rs`; tests in `tests/sweep_laws.rs` (19), MK5's 21 in `tests/sweep.rs`.

- `placements(&Path, normal: UnitVec3, &PathFrame, &[Stop], &Document) -> Result<Vec<Placement>,
  MakeError>`: a `Placement { from, at, m }` takes the profile's point `q`, drawn at the path's
  start, to `at + m (q - from)`. The shape laws are the pin's `shape(v) = k Rot(n, twist u) v`,
  `k = 1 + (end_scale - 1) u`, with `n` the profile's normal turned to point along `t0`. The
  orientation follows them: `Perpendicular` uses the frame's turn, `Parallel` uses none, and
  `Direction` uses `[t, r, t x r] [t0, r0, t0 x r0]^T`. At a `Stop::Corner` the columns are
  stretched by `Corner::stretch` along `to - from`, except for a parallel profile. With rails
  the map is the pin's `rail_map`. One rail gives `d` from the path to the rail, square to `t`.
  Two rails give `d` from the first rail to the second. The profile turns `d0` into `d`, sized
  by `|d| / |d0|`, evenly (`RailFit::Scale`) or only across (`Stretch`), and `at` puts the
  profile's point on the (first) rail onto it.
- `fractions(&Path, &PathFrame, &Document)`: SolidCraft's skin rule. It takes one station per
  degree of `|twist|` plus the tangent's turn (`Path::tangent_turn`, `a phi / sqrt(a^2 + b^2)`
  per helix) plus the corners' angles, at least a rail's control points less one, and clamps
  the count to `[MIN_SKIN_STATIONS, MAX_SKIN_STATIONS]` = `[16, 2048]`. The fractions are even
  in arc length with every joint included exactly. The rule is carried over, not derived; the
  kind's own bound replaces it.
- `sweep(&Region, &Frame, &Path, &PathFrame, &Document) -> Result<Made<SweepFaces>, MakeError>`
  is the one public sweep. `PathFrame::Shaped(Shape::PLAIN)` runs MK5's walls by kind
  (`walls::build`, its refusals and `Unsupported::HelixPiece` unchanged). Any other frame
  (twist, end scale, another orientation, rails) is checked with every station the skin would
  use, then answered `Unsupported::NeedsKind { kind: Needed::ProceduralSweep }`. The kind
  plugs in at the comment at the end of `sweep`, taking the profile's segments and the
  placements, and fills MK5's `SweepFaces` (`[piece][loop][segment]`, caps `Option`).
- A rail crosses a station's plane where the Bernstein coefficients of `(X - p W) . t` have a
  root. Each span is rational Bezier: one for a line, a quadratic per quarter for an arc, and
  the knots inserted to the degree for a clamped NURBS curve. The roots come from
  `scx_algo::bernstein_roots`, and the coefficients are zeroed within
  `gamma_5 (1 + gamma_6) size`. A rail's own end within the resolution reaches the plane. A
  root at a knot is one root, and the crossing must change sign over the rail. Anything else
  is `RailFault::{Short, Touches, Twice, InPlane, TooNear}`.
- Errors added: `Refusal::Law(LawFault)`, `Unsupported::NeedsKind { kind: Needed }` and
  `Unsupported::RailsAtCorner`. `Refusal::Path(FrameError)` and `From<FrameError>` are MK5's,
  shared. `frames.rs` gains one crate-private reader, `tangent_turn`; the skin's joints come
  from MK5's `Path::joints`.

Decisions and cases:
- **`PathFrame` is an enum, `Shaped(Shape) | Railed { rails: Rails, fit }`, and `Rails` is
  `One | Two`.** 75 wrote a struct with `rails: Vec<Rail>` beside twist and scale. For: the
  pin's refusals "rails set the twist and scale" and "more than two rails" cannot be written.
  Against: a caller with a twist and rails must choose, where the pin's error told them why.
  The pin refused that pair anyway, so nothing is lost.
- **The least angle lives in its orientation.** `Parallel { least_crossing }` and
  `Direction { along, least_sine }` replace the pin's always-present fields that only one mode
  read (a field ignored unless a mode is set). For: no dead fields. Against: the caller writes
  SolidCraft's 5 degrees and `1e-3` themselves; the docs name them.
- **The caller's twist and scale limits are not ours.** The pin refused past
  `max_twist_turns` and `end_scale_within`, which are SolidCraft's UI policy. Only the geometric
  limits are refused here: twist finite and at most `MAX_TURNS` turns, scale finite and
  positive. For: one rule, no policy setter. Against: a caller that forgets its own limit gets
  a 1000-turn sweep. That is legal geometry, and the skin clamps at 2048 stations.
- **`Rail` is closed-form `Line | Arc | Nurbs(Arc<NurbsCurve<3>>)`, not any curve.** The pin
  took any `&Curve` and converted it to NURBS, refusing one with no NURBS form at run time.
  For: each variant splits exactly into rational Bezier spans, so the crossing is the roots
  of a polynomial, not a march, and a rail with no exact form cannot be passed. Against: an
  ellipse or other kind must come as NURBS. A helix has no exact NURBS form, so a helical rail
  is not possible yet (the pin refused it too). That is an open question.
- **The resolution replaces the pin's `1e-9 (1 + |P|)`** where a rail's end reaches a plane,
  as in MK7a for pieces meeting.
- **A placement is a self-contained affine map** (`from`, `at`, `m`), not the pin's
  `Station::translation(first)` that needed the path's first point beside it. For: the kind
  and the tests read one value. Against: `from` repeats in every placement (24 bytes).
- **Rails along a path with a corner are `Unsupported::RailsAtCorner`.** The pin did the same.
  A mitre's plane across a rail has no single crossing rule yet.
- **`sweep` validates before it answers Unsupported.** For: a caller gets its real refusal
  (a rail stopping short) now, not after step 5, and the station work is exercised. Against:
  it does work whose result it drops. That costs about 1 ms for 2049 stations (below).
- **`fractions` stays SolidCraft's uncertified count.** For: the skin is the kind's to bound.
  Deriving a count now would be a bound for a surface that does not exist. Against: nothing
  proves 1 degree is close enough. The rule is recorded as residue.

Idiom hunt: there are no setters, out-params or failing defaults. `Shape::PLAIN` is a value,
not a fallible default. The pin's `Laws` (a `Default` of nine fields, `rail_fit` ignored
without rails, `min_crossing` and `min_across` ignored outside their modes, `rails:
Vec<&Curve>` checked for length at run time) is gone.

Truths (`tests/sweep_laws.rs`, 19 tests, closed forms, 1e-12 unless stated):
- On a straight path, twist and scale act linearly. `X` goes to `k_u (cos Tu, sin Tu, 0)`,
  `Z` is kept, a square's corner is turned and scaled, and a circle's radius is `10 k`
  (pin :138).
- A twist alone keeps the map orthonormal and the corner's angle at `pi/2 u`. This is the
  app's twisted prism's section; its volume waits for the walls.
- A diverging line rail scales by `(d0 + s x) / d0`, evenly or across (pin :238). An arc rail
  scales by `sqrt(R^2 - x^2) / R` (pin :268).
- **A rail is followed exactly** (new). Along a quarter arc, concentric arc rails of radii 13
  and 8 are crossed at `r (cos phi, sin phi)`, one or both. A line rail that rises out of the
  path's plane is crossed at its point on the station's plane, for both fits.
- Rails that stop short, touch, cross twice or lie in the plane are refused, and so are rails
  that meet the path. A polyline's vertex on a plane is one crossing, at a scale of 5/3. A
  cubic `x - 4 = -4 (1 - 2s)^2 (1 - s/2)` touches the plane `x = 4` and crosses `x = 3` twice
  (pin :291, :364, :387, :407).
- Two rails span the profile with `k = (4 + s x) / 4`, and the origin goes to `(x, 2 - 2k, 0)`
  (pin :420). Rails at a corner are `Unsupported` (pin :455).
- The parallel orientation is the identity map. The crossing is refused at 90 degrees, and at
  84 degrees it passes with 5 and fails with 7 (pin :627). The direction orientation along a
  helix takes `t0` to `t` and keeps the direction across, and a path along the direction is
  refused (pin :665).
- A profile normal against the path gives equal placements (pin :692).
- A right-angle corner's mitre is turned to the bisector and stretched by `sqrt 2` along
  `b`, with the scale at the corner's fraction. This is the stretch half MK7a left.
- The refusals (pin :706) are twist (infinite, NaN, 1001 turns), end scale (0, -1, NaN,
  infinite), least crossing and least sine out of range, a bad rail shape, and the frames'
  refusals coming through as `path`.
- `fractions` (pin :309): a quarter arc twisted a quarter turn gives 181 values; a line gives
  17; a helix with `a = 3, b = 4` gives 217 (216 degrees); a joint is included exactly; a rail
  of 40 points asks for 39 steps.
- `sweep` with laws refuses first and otherwise answers `NeedsKind`; with the plain frame it
  builds.

Removed on purpose, as listed in the test file's header:
- From `out_of_range_paths_laws_and_fractions_are_refused`, the "more than two rails" and
  "rails with a twist" cases. They proved the refusal, and the type now forbids both.
- `the_caller_s_twist_and_scale_limits_refuse_past_them`. It proved SolidCraft's policy
  limits, which are now the caller's.

Remaining for the later MK7b part, once step 5 adds the kind:
- the walls and caps of a sweep with laws on the procedural sweep kind, in MK5's
  `SweepFaces`;
- the volume truths: a twisted square prism keeps `area x length`, and an end scale gives the
  frustum's `h pi r^2 (1 + k + k^2) / 3`;
- the certified station count from the kind's bound, replacing `fractions`;
- a mitre's rail crossing (corners with rails);
- helical rails.

Cost: new code only, and no existing path changes. In a release build, 2049 placements along
a 20-turn helix with twist and scale take 0.39 ms (about 190 ns a station). Two line rails
take 0.82 ms (about 400 ns: two crossings and a frame). `fractions` takes 3 us. Measured
with a throwaway timer that was not committed.

### 13.26 CN3 as built (11-28)

`scx_nurbs_surface::fit` (77 §4.3, row CN3; FT2's `scx_nurbs::fit` and CN1's `CompatibleCurves` reused) and `NurbsSurface::bernstein_over` (`bernstein.rs`). Both passes of every fit are FT2's banded rotation solves; the tensor system is separable, so no matrix larger than one line's is formed.

API (all `Result<_, SurfaceFitError>`):
- `interpolate(&Net<[f64; D]>, u, v, (p, q))` and `interpolate_on(grid, &ku, &kv, u, v)`: the surface through a grid at given parameters (row `i` of the net at `u[i]`, column `j` at `v[j]`), knots by averaging or given. Rows (along u) are fitted by FT2 into `CompatibleCurves`, then their control columns along v.
- `interpolate_rows(&CompatibleCurves<D>, v, degree, &Edge, &Edge)` and `interpolate_rows_on(.., &kv, ..)`: skinning with given parameters, the curves being CN1's. Rational rows are fitted in homogeneous space (`w P` and `w`, two solves per column); the surface passes through the rows and is rational.
- `Edge<D>` is `Point` or `Held(Vec<End<D>>)`: one FT2 `End` per control point of a row, a derivative of that control column in v, all of one order (G1/G2/G3 boundary). Refused for rational rows (lifted by CN4, §13.28, which adds `Edge::Homogeneous` and drops `RationalEnds`).
- `least_squares(grid, u, v, (p, q), (nu, nv))`, `least_squares_on`, `least_squares_rows`, `least_squares_rows_on`: knots by `approximation`, corners held (the end points of every line are fixed).
- `grid_parameters(grid, Param) -> (u, v)`: FT2's `parameters` per line, averaged over the lines (lines with all points equal left out).
- `Edge`, `SurfaceFitError::{Fit { axis, cause }, Curves, Surface, EdgeCount, EdgeOrders, RationalEnds, Defect}` with `kind()` and `name()`; the frames inherit their cause's kind. Nothing is snapped, clamped or retried.
- `NurbsSurface::bernstein_over(&Extent2d) -> BernsteinForm<D>`: for a box inside one span (no knot strictly inside it) the Bernstein forms (`scx_algo::bernstein::Bernstein2`) of `w P` (or `P`) and `w` over the box mapped to the unit square, taken from `restrict` (CN2), whose Bezier control points are the coefficients. `BernsteinForm::{coordinates, weight, degrees, point, restrict}`; products, sums and derivatives are `Bernstein2`'s (and `Poly3`'s dot and cross). New cause `RestrictCause::Interior { axis, knot }`; the box checks of `restrict` are now `check_box`, shared. `scx-nurbs-surface` gains the `scx-algo` dependency (layers.txt already allows it).

Decisions.
- **Separable two-pass fit, not a tensor system.** For: linear in the grid, one code path with FT2, the same numbers as fitting each curve. Against: the least-squares result is the separable one with the four boundary curves fitted to the boundary data (the pin's), not the global minimum with corners only held; for exact data on the knot space they agree.
- **Ends only on the row fit (`Edge`), not on a grid.** The pin's first-derivatives-at-every-point surface and the twist they need are CN4's with the boundary conditions. For: no guessed twist. Against: a grid with prescribed boundary slopes needs the caller to fit the derivative curve itself.
- **Derivative ends on rational rows are refused** (`RationalEnds`) rather than interpreted in homogeneous space. For: no meaning invented. Against: rational skins with tangent ends wait for CN4. (Lifted by CN4, §13.28.)
- **A fitted weight that is not positive is `Surface(BadWeights)`**, not clamped (the pin clamps weights to `[1e-3, 100]`). Test: weights 1, .01, 1, .01, 1 at five rows.
- **Bernstein through `restrict`.** For: exact, one code path, rational for free. Against: `restrict` copies the whole surface per call, so all spans of a large surface cost `O(spans * net)`; a Bezier decomposition in one pass is the follow-up if MK10 loops over every span (scx-surface's own patch builder already does one).
- **Not ported:** `func_interp`'s own type (a `D = 1` grid does it), weighted surface fits, closed surfaces, per-point first derivatives, the pin's `i64` count arithmetic and its three overflow tests (they assert typed refusals of impossible counts; counts here are `usize` lengths of the data and cannot overflow a signed index).

Work (release, throwaway timer; degree (3, 3), square grids): interpolation of an `n x n` grid is `2n` banded solves of size `n` (`n` along u, `n` along v; `4n` rational), `n` = 20/40/80/160/320/640: 374/361/350/203/193/183 ns per grid point (150 us to 75 ms total), so linear in the grid. Least squares to a net of `n/4`: `n` solves of `n` rows by `n/4` unknowns then `n/4` of `n` by `n/4`; 332/365/408/347/445/706 ns per point; the rise at 640 is the column gather over a 10 MB grid, not the solves (per-row work is `O(p^2)`).

Tests (`fit_tests`, 12; truth is a closed form or the data): a bilinear patch from 4 corners, degrees (1,1), and from 5x4 and 7x9 uneven grids at degrees 1-4 x 1-3, at the data to `1e-12` and at 100 random parameters between to `1e-11`; random polynomial surfaces of degree `(p, q)`, p, q in 1-4, interpolated and least-squared (net sizes with and without interior knots, 3x oversampled) match at 200 parameters to `1e-9` / `1e-8`; circles (the 9-point rational quadratic) at 2, 4 and 7 uneven heights, v-degree 1-3, interpolated and least-squared, equal the closed-form cylinder at 300 parameters to `1e-12`, radius `r` to `1e-12 r`, rows equal the source circles; Held ends of order 1 and 2 on a bicubic reproduce it and its end derivative; the pin's `interpolation_hits_points` (5x4 chord grid, degrees (3,2)), `approximation_of_plane_is_exact` (9x7, net 5x4), `function_interpolation` (scalar grid) and `params_uniform_and_chord`, with its refusals (wrong knot count, net larger than the data); random spline samples interpolate back; typed refusals with unchanged inputs; the non-positive weight; Bernstein forms equal the surface on every span and an inner box of a polynomial and a rational surface (1e-11), the form of a cross product equals the cross of finite-difference partials, a form's `restrict` equals the form over the smaller box, and the interior, outside and empty refusals. Removed: none. The pin's three `huge_*` and `oversized_degrees` tests are not ported (above).

### 13.27 PK1 as built (11-28)

`scx_surface::Procedural` (`crates/scx-surface/src/procedural.rs`) and the new variant
`Surface::Procedural(Arc<Procedural>)` (77 row PK1, 77 §3.3). A `Procedural` is a
`Definition` and the exact rational net of that definition, built once in `Procedural::new` and
kept with the value; it has no `NetScope` and no setters.

- `Definition::Revolution(Revolution)`: `Revolution::new(&Curve, Extent1d, Point3, Vec3)`
  takes the generator over its range, an axis point and an axis direction. `u` is the turn in
  the quarter-arc parameter (63 D13), periodic over `[0, 1]`, with `u = 0` at the generator.
  `v` is the generator's parameter.
- `Definition::Extrusion(Extrusion)`: `Extrusion::new(&Curve, Extent1d, Vec3, Extent1d)`.
  `u` is the generator's parameter and `v` multiplies the vector over its range.
- Generators: a line; a circle or ellipse over whole quarter arcs, in the quarter-arc
  parameter of its angle so the net is exact in the same uv; or a NURBS curve over its domain.
  A parabola or hyperbola is `ProceduralError::Generator`.
- `ProceduralError` (`Copy`, `#[non_exhaustive]`, with `kind()` and `name()`): `Generator`,
  `Range`, `NotFinite`, `ZeroDirection`, `OnAxis`, `Flat` and `Net`. It is wrapped once as
  `SurfaceError::Procedural` (`procedural_failed`).
- `Procedural::{new, definition, net, bound, net_over, point, eval, jet, normal, domain,
  to_nurbs, reversed, transformed}`. `eval<T: Ranged>` is the definition in `f64` or `Ivl`.
  `jet<D>` gives the definition's partials in closed form.

**The net and its bound.** The control data are built twice, in `f64` and in outward
intervals, from the same closed formulas (quarter arcs of weight `1/sqrt 2`, which are exact
up to the one rounding of `sqrt 2 / 2`). Inside its knots' box, the net's point is a convex
combination of its rounded points with weights `N w~`. So
`|S~ - S| <= delta + eps / (1 - eps) * D`, where:

- `delta` is the largest `|P~ - P|`;
- `eps` is the largest `|w~ / W - 1|`;
- `D` bounds the spread of the exact points.

Each is taken from the interval build, upper end. `Procedural::bound` is that number. It
covers the rounding of the control data only; each side's own evaluation rounds on top.

**The per-call rule (77 §3.3).** Point, jet, normal, `eval_many` and `eval_grid` read the
definition, always. The calls that need control points read the net when the uv they cover
lies in the net's knots' box (`net_over`), and add the bound wherever the answer must hold the
definition:

- `box_over`: the NURBS box widened by the bound.
- `range_along`: the NURBS range ± `sum |d| * bound`.
- `hulls`: each NURBS hull widened by the bound.
- `invert`: the net's inversion, whose foot is on the net.
- `to_nurbs`: the net restricted.

Past the box, `box_over` and `range_along` enclose the definition (`analytic` cut at the
quarter arcs). `to_nurbs` builds a net over the quarter arcs that cover the extent, up to
two turns. Inversion past the box is `nurbs_invert` against the net, which is periodic in a
revolution's `u`.

**The other arms.**

- `chart` is `None`.
- `reversed` and `transformed` are exact and return the `UvMap`. An affine map keeps a
  revolution only where it is a similarity (`UvMap::similar`); otherwise it is
  `SurfaceError::NotSimilar` (the torus's rule).
- `gap` sends a procedural face to `Pending::NurbsSurface`, as a NURBS one.
- `intersect`'s closed forms, `pcurve_of` and `axial` refuse it (`SurfaceKind::Procedural`,
  `NotRevolved`).

**Wildcard audit (external `match` on `Surface` with a `_` arm).** Nothing builds a
`Procedural` yet; each site below is what such a face meets today.

Refuses with a typed error:

- scx-boolean `faceface.rs` 759: now refuses `Nurbs | Procedural` (`BooleanUnsupported::Nurbs`).
- scx-bodyq `cap.rs` 172: now refuses `Nurbs | Procedural` (`BodyqUnsupported::Nurbs`).
- scx-ssi `general::intersect`: refuses a procedural operand before any work, with the new
  `SsiError::Procedural { operand }` (`ssi_procedural`, `Unsupported`, no point). Without it,
  `general/patch.rs` 195 and 213 give no jet and the survey would split to the budget. A
  net-based patch jet with the bound is the follow-up.
- scx-surface `certificate/kind.rs` `Analytic::of`: `None`, as for NURBS.
- scx-make `extrude.rs` 374 (`Unsupported::Segment`), `revolve.rs` 435 (`Defect::Interval`)
  and `face.rs` 154 (`Unsupported::NurbsFace`).
- scx-bodyq `recognize/prism.rs` 512, 521 and 529 (`Unsupported`).
- scx-mass `patch.rs` 39 (`PatchFail::Kind`).
- scx-hlr `silhouette.rs` 372 (`Why::Freeform`).
- scx-step `geom.rs` 271 (`Waits::OtherSurface`).

Answers "no closed form", "none" or "unknown", so the caller takes its general or refusing path:

- scx-ssi `analytic/mod.rs` 229 (to `coaxial`, then `General`), `section.rs` 104,
  `coaxial.rs` 115 and 520, `quadric.rs` 57 and 192, `overlap.rs` 225, and `clip.rs` 448
  and 568 (`Region::new` `None`).
- scx-ssi `general/implicit.rs` 90 (no implicit form).
- scx-boolean `faceface.rs` 489, 598 and 638, and `planar.rs` 124.
- scx-bodyq `along.rs` 212 and `recognize/bores.rs` 114.
- scx-mass `face.rs` 428 (`Unknown`) and `breaks.rs` 36, 49 and 51. No breaks is moot,
  because the patch refuses.
- scx-hlr `visibility.rs` 1130 (`Ray::Unplaced`).
- scx-brep `cells.rs` 179 (not ruled, so the tighter hull is skipped) and
  `check/geometry.rs` 94 and 103 (no poles; a revolution's poles on its axis are not found,
  as a NURBS one's).
- scx-step `build.rs` 710 and scx-tess `curved.rs` 155 (`None`, the caller's NURBS path).
- scx-surface `recognize.rs` 227 (returned unchanged, deviation zero, which is correct).

Not on `Surface` (a wildcard on another enum): scx-make `face.rs` 168, scx-hlr
`visibility.rs` 1148 and scx-brep `check/geometry.rs` 115. No site answers wrongly; the only
changes outside scx-surface are the three refusals above.

Decisions (analysis and adversarial pass):

1. *Point plus axis, not a `Frame`* (77 §3 wrote `axis: Frame`). For: a revolution needs
   only the axis line. The generator fixes `u = 0`, so a frame's `x` would be a second,
   conflicting origin of the turn and one more thing to validate. Against: the analytic kinds
   all carry a `Frame` and `Sense`, so a procedural revolution does not share `Chart`
   machinery, and PK3a's screw may want the frame back. A frame is cheap to derive (axis
   plus generator foot).
2. *One bound for the whole net, not a bound per span* (77 §3.3's `spans: Vec<SpanBound>`). For: one number, one widening rule,
   and it is tiny (a few roundings of the size; the tests check under `64 eps * scale`).
   Against: a long net with one far span widens every box by the worst span's rounding.
   Per-span bounds are a later refinement if a measured case needs them.
3. *Quarter-arc turns.* `u` and a conic generator's parameter are the pin's quarter-arc
   parameter, not radians. For: the net is then exactly the definition in the same uv
   (rational quadratic quarters), so the net-or-definition rule needs no reparameterisation,
   and the torus already uses it (63 D13). Against: a caller with an angle must convert
   (`Arcs`), and the generator's own uv for a circle is not the curve's radians.
4. *A parabola or hyperbola generator is refused* (`ProceduralError::Generator`). For: each
   has an exact rational quadratic arc, but over a parameter that is not the curve's; mapping
   it is the same work as FT's conversions, and no step-6 row needs it yet. Against: a
   revolved parabola (a paraboloid) is a common surface. Converting the generator to NURBS
   first (`to_nurbs`) is the workaround until a row takes it.
5. *Net-or-definition by the net's box (`net_over`), not by bound against the query's zone.*
   77 §3.3 reads the net when its bound is within the query's zone. A PK1 net's bound is a
   few roundings, inside every zone, so the zone test would always pass and only the box is
   left to decide. For: one test, and the bound holds exactly there. PK2 and PK3b, whose
   bounds are real approximation errors, add the zone test. Against: a query just past the box (a periodic `u` past one turn) falls to
   the definition's slower enclosure. `to_nurbs` rebuilds over the covering quarters instead.
6. *`range_along` for a NURBS generator past the net: partials are `Ivl::whole()`.* For: the
   range itself is sound. Against: callers that read the partials get nothing; none does
   today.
7. *A non-similar map refuses a revolution (`NotSimilar`)* instead of 04 row 105's new
   `Procedural` or certified `Nurbs`. For: the torus does the same today, and the
   certified-record path is not built. Against: the caller loses the surface, not just
   the definition. The net transformed (exact for an affine map) is the follow-up.
8. *`Procedural::new` does not turn itself into an analytic kind.* A line coplanar with the
   axis is a cone, and a circle centred on it is a sphere. 77 §3.3's "analytic first" is the
   constructors' job (MK4), not this type's. For: a value is what its caller built, and the
   tests compare the two. Against: a caller can hold a procedural cone, which the closed-form
   SSI then refuses.
9. *`axial` answers `NotRevolved` for a revolution.* For: `axial`'s consumers want an
   analytic kind's frame. Against: a procedural revolution is revolved; when a consumer
   needs it, `axial` can read `Revolution::{origin, axis}`.

Tests (`procedural.rs`, 12). The three pin ports, from `surf_of_revolution/p1.rs`:

- :2349, `a_line_revolved_is_a_cone`;
- :2398, `the_sweep_iso_line_is_a_circle`;
- :2427, `a_generator_turns_and_a_copy_is_equal`.

Closed-form truths:

- an off-axis circle revolved is the torus, point for point against `Torus`;
- a skew line revolved is the hyperboloid `x^2 + y^2 - (z tan a)^2 = r^2`;
- an ellipse extruded is the elliptic cylinder.

The rest:

- the net against the definition within its bound, on a grid;
- the jet against the point by differences;
- boxes and hulls holding sampled points;
- `to_nurbs` inside and past the net;
- reversal and transform mapping every point;
- inversion finding points on the surface;
- typed refusals.

Measured: slice benchmarks, scx side only, as callgrind instruction counts (`slice_ic`), main
before against this branch. Nothing builds a `Procedural`, so the counts measure only what the
new arm adds to every existing kind's dispatch. The procedural paths sit in out-of-line
`#[inline(never)]` helpers. Every change is within code-layout noise (±0.3 percent), in both
directions:

| case | before | after |
|---|---:|---:|
| build/box-cyl-hole | 2,040,766 | 2,039,955 |
| parts/box-cyl-hole | 363,378 | 362,377 |
| mass/box-cyl-hole | 6,280,814 | 6,281,239 |
| mass_full/box-cyl-hole | 15,693,378 | 15,699,890 |
| classify/box-cyl-hole | 3,486,645 | 3,487,841 |
| tess/box-cyl-hole | 903,855 | 901,759 |
| wire/box-cyl-hole | 133,543 | 133,527 |
| make/torus-5-1.5 | 146,273 | 146,527 |
| tess/plate-4 | 5,029,301 | 5,014,011 |

### 13.30 MK16 as built (11-28)

Tests only: `crates/scx-make/tests/closed_form.rs` (7 tests), the closed-form make table over
`extrude`, `revolve`, `sweep` and `sheet`. Every case asserts volume and area (relative 1e-9, the
estimate's error within it), the first moment where the truth has one, face, curve-edge and vertex
counts, the Euler-Poincare count, regions and shells, the fin structure and the check contract
(`violations` empty). `sweep` is called through one helper (`sweep_along`), so MK7b's `&PathFrame`
changes one line. Nothing in `scx-make` changed.

Truths come from sources that share no code with the constructors: T9 (`scx_testkit::solid`:
extrusions, cylinder, cone, sphere, torus and torus sectors, carried to the case's frame, which is
also how a revolve's axis `y` and turn direction are matched), Pappus (T9's extrusion of the
profile gives `A` and `A x`; `int x ds` is chord length times mean `x` and the arc's
`r (cx t + r (sin a1 - sin a0))`, in the file), and the mitre argument (a profile whose area and
rim are centred on the path keeps area and perimeter times length through any corner of lines).

Tables:

- **Ops table** (the pin's 26 cases; 12 built here, one test): rectangle and circle extrudes, the
  circle in two halves and in a quarter and the rest, the half disc with a split arc, the ring
  section revolved whole and by a quarter, a circle along two lines end to end, along a quarter arc
  (T9's torus sector) and along a line then a tangent quarter arc (T9's cylinder plus a placed
  sector), a 4 x 3 rectangle round the closed rounded rectangle (9 pieces, no caps), and the planar
  face with a hole. Not ported, each waiting on a task: the drafted extrudes (5; a draft is
  `scx-taper`'s, step 8), the lofts (5; MK10 to MK12), the scaled stations (2; MK7b's laws) and the
  screw sweeps (2; MK6).
- **Revolve against T9** (plain and tilted frame): cylinder, cone, frustum, sphere, ring torus and
  its sectors at pi/2, pi and 3 pi/2, with first moments.
- **Pappus** (plain and tilted frame): nine profiles (rectangle, trapezoid, L, triangle, half disc
  off the axis, rounded rectangle, circle, rectangle with a round and with a square hole) by four
  turns (whole, a quarter, from -1 to 2.5, almost whole). Counts follow the rule stated on the test:
  a face per segment (and two caps), a whole turn a circle edge and vertex per profile vertex and a
  seam per segment but level lines, a partial turn three edges and two vertices per profile vertex.
- **Cornered**: five profiles (square, rectangle, circle, rounded rectangle, hexagon) along an L
  of 30, 60, 90, 120 and 150 degrees in three bending planes (two axis planes and an oblique one):
  T9's straight extrusion of the same length, counts `2n + 2, 5n, 3n` faces, edges, vertices (a
  circle 4, 5, 3), the vertices of each section on its plane (start, bisecting mitre, end) and the
  caps square to the end tangents through the end points.
- **Stations**: a line, a quarter bend and a line, for a circle and a square: the wall kinds per
  piece (cylinder, torus, cylinder; planes and cylinders), Pappus's volume, and each cap at the
  closed-form station. The pin's helix-frame truths (`sweep_stations.rs`) are MK7a's
  `tests/frames.rs`; a helix sweep is `Unsupported::HelixPiece` here.

Result: every case holds; no finding, nothing `#[ignore]`d. The two mistakes made on the way were
the test's own (a hole drawn counter-clockwise gives T9 a positive area; a full turn's seam count
excludes the level lines, whose plane annulus has none) and are in the rules above.

Runtime (debug, nextest, loaded machine): the four heaviest tests 1 to 5 s each, all 7 in about
5 s wall; the Pappus tables are 144 bodies, the cornered table 75.

### 13.31 VM1 as built (11-28)

77 §5's volume maps on their own, without DF1's deformation: `scx_surface::volume_map`, a new module (two lines in `lib.rs`). The public API:
- `Bend::new(Frame, neutral: Length) -> Result<Bend, MapError>` (positive and finite) and `Twist::new(Frame, pitch: Length) -> Result<Twist, MapError>` (signed, nonzero, finite; negative is left-handed). The frame's origin is on the axis, its x on the mid direction, its z along the axis.
- `VolumeMap::{Bend(Bend), Twist(Twist), Unbend(Bend), Chain(Arc<[VolumeMap]>)}`; a chain applies its maps in order.
- `map<T: Polar>(&self, Point3<T>) -> Point3<T>`: the closed form in `f64` or `Ivl`. `Polar` is a sealed `Trig` with `atan2`.
- `bound(&Extent3d) -> Option<Extent3d>`: `map` over `Ivl`.
- `inverse(&self, Point3) -> Result<Point3, MapError>`: closed form. `MapError::{BadNeutral, BadPitch, NotFinite, OnAxis, OutsideImage}`.
- `inverted(&self) -> VolumeMap`: bend and unbend swap, the twist's pitch is negated, a chain is reversed.
- `push(&self, p, t) -> Vec3` and `jacobian(&self, p) -> [Vec3; 3]`: closed-form first derivatives, chained through a chain.
- `image(&self, &Surface, near: Point3) -> Image`, with `Image::{Exact { surface, uv: Uv }, NotExact(NotExact)}`, `Uv::{Same, Moved}` and `NotExact::{NoRule, MeetsAxis, OnCut, OutsideDomain}` (non-exhaustive).

The image rules, in the map's frame. Each is a test on kind and frame within `ALIGNED` (16 eps, relative to the kind's size), never a sample:
- Bend:
  - a plane square to the axis is itself;
  - the plane `u = u0 > 0` is the cylinder of radius `u0`, Forward when its normal is `+x`;
  - the plane `v = v0` with `|v0| <= pi d` is the plane through the axis at `v0 / d`, with the same uv;
  - a plane with normal `(a, 0, c)` is the cone with its apex on the axis, opening along the half where `u` grows;
  - a cylinder along `y` centred at `u_c > rho` is the torus (major `u_c`, minor `rho`), and one centred on the axis is the sphere of radius `rho`. The sense is kept: the bend keeps orientation (its Jacobian determinant is `u / d > 0`).
- Unbend: the inverse of each bend rule. The half-plane of a plane holding the axis, and the nappe of a coaxial cone, are the ones `near` lies on. A half-plane at `pi` is `OnCut`.
- Twist: a plane square to the axis turns, with the same uv. A coaxial cylinder, cone or torus, and a sphere centred on the axis, are themselves (the pin misses the cylinder and cone).
- A chain carries the surface and `near` through each step. Its uv is `Same` only when every step's is.
- Everything else, NURBS included, is `NoRule`: PK4's in-volume kind or a certified fit.

Decisions.
- **`map` is generic over `Polar`, not `Ranged`.**
  - For: the unbend needs `atan2` and a square root, which `Ranged` lacks; `Trig` has the root but no angle. A sealed subtrait keeps the set to `f64` and `Ivl`.
  - Against: 77 §5.2 wrote `T: Ranged`; a jet ring cannot run the map until it gets `atan2`.
  - The interval `atan2` takes the four corners' angles, which bound a box off the origin and the cut. A box meeting the cut, holding the origin or holding a NaN gives `[-pi, pi]`. The twist over intervals clips `x` and `y` to the box's widest radius, which keeps a full turn within `sqrt 2` of the axis for the pin's unit box (dependency in `cos u - sin v` would otherwise double it).
- **`image` takes `near`, a point of the face.**
  - For: the unbend of a plane holding the axis is two planes, `v = d theta0` and `v = d (theta0 - pi)`, and a coaxial cone's two nappes unbend to two planes. Without a point there is no single answer. A chain maps `near` with the surface.
  - Against: 77 §5.2 wrote `image(&self, s)`; every caller must pass a point. DF1 has the face, so it has one.
- **`Image::Exact` carries `Uv`, and a not-exact image is `NotExact`, not `Procedural` or `Refused`.**
  - For: VM2 and DF1 must know whether the pcurves carry over. That is true only for the plane rules that are rigid motions of the plane (bend `v = v0`, twist and unbend planes). Building PK4's in-volume surface belongs to PK4, which is not built yet. A volume map refuses nothing about a surface; it only lacks a rule.
  - Against: the caller matches one more level; PK4 must add the `NotExact -> InVolume` step itself.
- **The bend's oblique plane is a cone at its apex.** The cone kind is both nappes, so any reference circle gives the same set. Placing it at the apex with the axis toward the image's nappe keeps the radius positive there and so the sense right without a point.
- **Derivatives are first order and closed form (`push`, `jacobian`), not jets.**
  - For: DF1's normals need `J^-T n`, which these give exactly. The finite-difference truths are the pin's.
  - Against: 77 §5.2 wants the map over jets so WR-45 (third order) cannot recur. That needs a jet ring with `Polar`; it is left open.
- **Tolerances.** `ALIGNED` (16 eps) for the image rules. `ON_AXIS` (4 eps of the point's size) for the bend's inverse. `CUT_MARGIN` (4 eps of `pi d`) past the bend's range for the unbend's inverse. A point on the cut (`y = +0`) inverts to `v = +pi d`, as the pin's first solution.

Tests (17, `volume_map/tests.rs`):
- The pin's truths: the simple maps, the maps in the frame at (1, 2, 3), the seam at `y = 0`, the finite-difference Jacobians, the bend box at `[1, 2] x [0, pi/2] x [0, 1]`, WR-59's boxes with their corner and pole, full periods, and the twist's full turn within `sqrt 2`.
- Map then inverse is the identity for every map in three frames, a chain included. The tolerance is `1e-13 (1 + d/u)`: the unbend's angle near the axis is conditioned by `d / u`.
- Every box holds a 7^3 grid of mapped points, for each map and a chain, across the cut too.
- Each image rule, both senses where a sense exists: the mapped points lie on the image within `1e-11` relative, by the image's own closed-form inversion. The image's normal there agrees with the source normal pushed forward, `J^-T n`. `Uv::Same` images give the mapped point at the same uv.
- `NotExact` cases: `MeetsAxis`, `OutsideDomain`, `OnCut` and `NoRule`. Construction refusals.

Costs, release build on the build server, throwaway timer, per point (map, inverse, box, Jacobian):
- bend: 43 ns, 417 ns, 399 ns, 145 ns;
- unbend: 388 ns, 42 ns, 420 ns, 50 ns;
- twist: 33 ns, 34 ns, 413 ns, 107 ns;
- a chain of a bend and two twists: 128 ns, 319 ns, 1.1 us, 771 ns.

The correctly rounded `fmath::atan2` is about 350 ns of the unbend's map and the bend's inverse. Against the pin's 36 samples per exactness test and a guess and point solve per inversion, every row is less work (77 §9): an image is one predicate and an inverse one closed form.

Deviations from 77 §5.2: `Polar` for `Ranged`; `image` takes `near`; `Image`'s shape (above); first derivatives, not jets. Not built: curve images (VM2) and DF1's `MeetsAxis` refusal of a body.

### 13.32 RY2 as built (11-28)

`scx_surface::intersect_curve` and `curve_on_surface` now answer a line, circle, ellipse, parabola or hyperbola against a `Surface::Nurbs` (77 §6.3, row RY2) in `crates/scx-surface/src/nurbs_hits.rs`; a NURBS curve against one is still `SurfaceError::NurbsIntersection`. The one public addition is `SurfaceError::Undecided { t }` (Unsupported, `intersection_undecided`): a box down to the floor that nothing dropped or proved. `scx-bodyq`, `scx-boolean` and `scx-hlr` read it as they read `NurbsIntersection` (unclean: a ray tries its next direction). `intersect.rs` gains two dispatch lines and nothing else.

How: each Bézier patch's certified hull grown by `tol` is a box in a balanced tree, culled against the curve's slab; on a surviving patch a box in `(u, v, t)` is enclosed by the patch polynomial about the curve's middle point. Where `g = (S_u x S_v) . C'` excludes 0, Krawczyk on `F = S - C` drops the box or proves one crossing. Where `g` holds 0 (grazing), Krawczyk on the foot system `G` proves one foot for every `t` in `T`, and the signed distance `delta(t)` along it is cut into far, monotone (one crossing at most) and turning pieces. Runs of pieces within `tol` read as the analytic arms do: Crossing, Tangent or Overlap.

Decisions.
- **`Undecided` its own variant, not `NurbsIntersection`.** For: the claims differ ("this pair is not built" against "this box could not be decided near `t`"), and `t` says where. Against: one more arm for callers; three callers map both the same way today.
- **A ray exactly through a pole is Undecided.** The foot system is singular at a degenerate edge (`S_v = 0`), so no Krawczyk box contains it; answering it would need the pole as a special point. For: unclean is honest and the ray caller already retries. Against: an exact pole hit is answered by retry, not here.
- **The foot proof before the floor check, about the Newton foot.** A grazing box at the floor is tried for its foot first, over a box about the Newton foot of the middle point (hulled with `U x V`), then over `U x V` grown by an eighth; a proved foot box is re-proved over its own growth while that halves it. For: the plain grown box is loose near a tangent (the cylinder tangent and the ruling were Undecided without it). Against: up to four more Krawczyk calls per grazing box.
- **Each piece of `T` searches its parent's foot box grown, not the whole `Y`.** The one foot over the parent lies in its proved box, so the child's foot does too. For: the ruling's two wide feet calls cost 13.5k and 32.8k pieces before; the whole ruling line is 1407 pieces now. Against: none found; it is a smaller box with the same claim.
- **A turning piece is one where `delta` is within `tol` throughout or the piece is at the floor**, not one where the slope is small: the slope enclosure is loose, and "small" spanned whole monotone pieces.
- **A box inside one already proved is skipped.** For: the patch's grown neighbours re-find the same foot. Against: a list scan per grazing box (short: one entry per proved foot).
- **No box tree over patches beyond the hull tree.** The counts below grow with the patches the ray meets, not the patch count; a tree would add build cost for no hull tests saved.

Added work per ray (release, tol 1e-6, throwaway counters, not committed; before, every such call was `NurbsIntersection` and did no work). The 24 sphere lines, the sphere refined by knot insertion in both directions:

| patches | hull tests | boxes | foot Krawczyk | `F` Krawczyk |
|---|---|---|---|---|
| 8 | 12 | 254 | 116 | 80 |
| 15 | 21 | 232 | 99 | 79 |
| 35 | 38 | 145 | 42 | 61 |
| 99 | 63 | 96 | 14 | 49 |
| 323 | 114 | 45 | 5 | 23 |

Hull tests grow with the patches the line passes near (about the square root of the count), and boxes fall as the patches flatten, so hull tests plus boxes per ray stay between 159 and 266; the hull tree is enough, and no further box tree is built. Grazing cases: the cylinder tangent takes 5 to 7 hull tests, 94 to 114 boxes, 68 to 101 pieces and 498 to 630 foot Krawczyk calls; the ruling 145 boxes, 1407 pieces and 4485 foot calls (47.6k pieces before the per-piece foot box, 897k before the tightening); the pole ends Undecided after 52 boxes.

Truths (`crates/scx-surface/tests/nurbs_hits.rs`, 7 tests): 24 lines through the NURBS sphere meet it at `|p| = r` (48 hits); a line through the seam and the knot lines meets each place once; a line tangent to the NURBS cylinder (on the seam, on a knot line, skew) touches it once as a Tangent; a line along a ruling of the bilinear saddle `z = uv`, clipped, is one Overlap and a crossing elsewhere is a Crossing at `u = 5/6`; a circle crosses the sphere twice; a NURBS curve is `NurbsIntersection`, and the budget and stop end the search typed; a line through a pole is Undecided or right. Changed: `nurbs_budget_and_stop_are_typed` in `tests/intersect.rs` (a circle on the NURBS sphere is now answered, empty; a NURBS line keeps the error). Nothing removed.

### 13.33 BO14 as built (11-28)

`scx_boolean::section(body, by: &Surface, cx) -> Result<Done<NoItems>, BooleanError>` and
`face_section(body, face, by, cx)` (`crates/scx-boolean/src/section.rs`), with
`SectionUnsupported::{Surface(SurfaceKind), Wire, Mixed, InPlane(FaceId), TouchBesideSheet}` and
`SectionRefusal::NoFace(FaceId)` under `BooleanUnsupported::Section` and
`BooleanRefusal::Section`.

- *The plane is a solid operand.* The half-space behind it, cut to a block: its face on the plane
  reaches twice the body box's half-diagonal past the box's centre, and its other five faces lie
  at least that far from the box, so stage 1 pairs only the plane's face with the body's faces. A
  plane farther than half-diagonal plus zone from the box's centre misses: a body of nothing.
- *A solid* goes through `combine` with no cell solid and `Faces::Where` keeping a piece whose two
  sides together lie in both operands and neither side is inside the block alone or with the
  body on its other side: the plane's pieces inside the body and the body's faces lying in the
  plane (either sense), never the body's faces behind the plane. The result is a sheet (void on
  both sides, free edges; scx-check's class `Sheet`). Where it keeps no face (the plane only touches
  along an edge, a tangent line, or at a vertex or tangent point), the result is the wire of
  stages 1 to 4 (BO18's writer, `intersect::wire`), so the closure's wires and points that 13.22's
  decision 3 left out are here. `run` is split into `staged`, which also returns stages 1 to 4,
  so this costs no second pass.
- *A sheet*, and *one face* of any body, give that wire directly: `interfere_only` keeps the
  stage-1 pairs of one face, then stage 4 and the writer.
- *Lineage.* The body is operand 0; the block is operand 1, and only its face on the plane can be
  an origin.

Tests (`crates/scx-boolean/tests/section.rs`, 15, every truth a closed form): a 10 mm box by x = 5,
area 100 and four edges of 10 on both the plane and the box (the pin's
`box_section_is_four_lines_ten_long`); the cube's diagonal hexagon, area (3 sqrt 3 / 2) s^2 with
s = 5 sqrt 2; a sphere at three heights, pi (r^2 - d^2) and boundary 2 pi sqrt(r^2 - d^2) on the
sphere; a cylinder across (pi r^2), through its axis (2rh) and at a slant (pi r^2 / cos theta); a
frustum across its axis; a torus at d = 0 and 0.5 (4 pi R sqrt(r^2 - d^2)) and through its axis
(two discs, 2 pi r^2); a miss; a plane on a face (that face, both senses); touches (a sphere's
pole as one vertex, a box edge as one line of 10, a box corner as one vertex, a cylinder's wall
line of h); a sheet's section as a wire (a line of 10, a chord of 2 sqrt 3); one face of a box at
z = 5 (four sides one line of 10, top and bottom empty: the pin's
`a_box_s_record_faces_section_at_their_index`, whose zero-normal case is the frame's own refusal
here); a sphere's face, its great circle; refusals (a sphere surface, a missing face, a sheet in
the plane); the touch beside a sheet; determinism. The pin's wound-NURBS test waits on SM9.

Work on the regular path: `run` returns what `staged` built and `interfere_given` delegates to
`interfere_pairs` over the same pairs, so no stage does more. A throwaway probe over 15 Booleans
and 5 intersections (box, cylinder, sphere, torus pairs) gave the same `Report::work` and the same
answers on main and the branch: box-box 121 per Boolean and 42 for `intersect`, box-cylinder 41
and 12, box-sphere 41 for `intersect`, total 486 over the Booleans that build. Its box against a
sphere centred on the box's corner is `Defect(Seeds)` on main and the branch alike (open).

Decisions (analysis and adversarial pass):

1. *The tool is a block, not a new half-space operand kind.* For: R1, the cut is the tested
   pipeline with nothing of its own; stage 1's boxes drop the five far faces; the BO25 test
   `sections_by_a_plane` already built a plane's section this way. Against: six faces and twelve
   edges built per call (microseconds), and a size read from the box: a body whose box
   understates it would be cut by a face too small. The box holds every face's box, so it does not.
2. *A touch beside a sheet is `Unsupported(TouchBesideSheet)`.* Where the plane crosses one solid
   and touches another part of the body (a box's top face and a ball's pole on one plane) the
   closure is a sheet with a point or wire apart from it. scx-brep holds lone vertices and wires
   only in shells of their own, and the sheet and the wire would need one builder. For: the answer
   is never a quiet drop. Against: such bodies (several lumps, a face flush with a tangent
   feature) are real; the check samples each tangent curve, lying edge and touch at one point
   and asks whether a sheet vertex or edge holds it, so a tangent curve that meets the sheet only
   at its middle would pass. Open: build sheet plus wire in one draft when a caller needs it.
3. *A sheet in the plane is `Unsupported(InPlane)`, not the sheet itself.* For: a sheet's section
   is a wire by contract; a face lying in the plane is two-dimensional. Against: the closure
   there is that face; a caller can test coplanarity first.
4. *Curved cutting surfaces wait.* `SectionUnsupported::Surface(kind)`: a tool body bounded by a
   cylinder or sphere needs the far faces' clearance argued per kind; NURBS waits on SM9 anyway.
5. *A wire body's section (points) is `Unsupported(Wire)`.* Stage 1 pairs faces; curve against
   surface is `scx-ssi`'s and has no Boolean-family entry yet.

### 13.34 FT3 as built (11-28)

`crates/scx-nurbs/src/fit` (77 §2, row FT3; the pin's `refit_within` and `approx_end_directions`), with the one-variable jet moved down to `scx-num`:

- `fit_within(&impl CurveFn<D>, &FitAim<D>, &mut Budget, &Stop) -> Result<Fitted<D>, FitError>` (`within.rs`): the clamped spline of `aim.degree` through the source's end points, leaving each given end along its direction, with the fewest spans the pin's halving search finds whose certified same-parameter distance `sup |F(t) - C(t)|` is within `aim.within`. `FitAim { within, degree, start, end }`; `Fitted { curve, spans: Vec<SpanBound>, bound, fits, start: Option<Held>, end: Option<Held>, ended: Ended }`; `SpanBound { span, bound, method: Method }`; `Held { reach, turn }`; `Ended::{Within, Cap, Floor, NoRoom}`.
- `CurveFn<const D>`: `domain`, `breaks` (where the source is less smooth; pieces are cut there), `eval<T: Trig>(t: T) -> [T; D]` (one code path for `f64`, `Ivl` and `Jet2`), `as_nurbs` (default `None`). `NurbsCurve<D>` implements it through `point_over` and its knots.
- `least_squares_along(knots, data, t, start, end) -> Result<Directed<N>, FitError>` (`along.rs`, the pin's `approx_end_directions`): least squares through the end data, each held end's leg along its unit direction, its length (the *reach*) free; `Directed { spline, start_reach, end_reach }`.
- `scx_num::jet::{Jet2, chord, norm, square, vector_bound}` (`jet/interval.rs`): SU6's interval jet `(f, f', f'')` with `Ring`, `Ranged` and `Trig`, and its chord bound, moved out of `scx-surface/src/gap.rs` (77 line 50). `gap.rs` now imports them; SU6's arithmetic is unchanged (the same fold order), so its bounds are the same bits.
- Named constants: `MAX_CONTROL_POINTS = 4096` (the cap; the pin's `most`, which its one caller passes as 4096), `MAX_PIECES = 256` (per span in the branch and bound), `CLOSE = 0.125`, `FLOOR_UNITS = 4.0`. No `1e-4` or other tolerance literal.
- Typed causes (new `FitError` variants, all `Refused` unless noted): `Aim`, `Degree`, `Directions`, `Direction`, `StartAgainst`, `EndAgainst`, `Domain`, `SourceNotFinite`, `Reaches`, and `Deviation`, `Exhausted`, `Stopped` carrying FT1's and the budget's causes with their kinds.

Decisions.
- **The pin's search, every bound certified.** One knot a round at the middle of the span with the largest bound (the first or last span while a held end's reach is not positive); samples only seed the least-squares fit, never accept it (04 fit rules, R10). The certificate per span: FT1's Bezier-hull `distance_by_span` for a polynomial B-spline source; for a rational one FT1's bound and, where that is past the aim, SU6's branch and bound too (the smaller kept); for any other source the branch and bound (chord bound on `g = F - C` and `|g|^2`, and the direct enclosure, the smallest, from `Jet2`s over each piece; the worst piece halved, a child never above its parent).
- **Knots nest across aims, by construction.** A span past the aim carries a bound that does not depend on the aim (FT1 and the branch and bound are deterministic, the heap's top is monotone, and the branch and bound stops early only on reaching the aim); a span within it carries one at most the aim. So the span halved is the same for every aim, and a looser aim's fit is one the tighter search passes through. Tested to the bit.
- **Rational sources: tighten, not subdivide; ranked by FT1.** FT1's rational bound is about 5 times loose on a circle's coarse spans and about 2 times on fine ones, where the weights hardly vary. For tightening: the branch and bound is already here for general sources and comes within `CLOSE` of the true distance. Against subdividing FT1 (splitting the source's spans so the weights vary less): no new code and cheaper per span, but its looseness falls only as the square of the split and never reaches the distance on a span of large weight ratio. The search halves by FT1's bound alone. The branch and bound only tries to end it sooner: it takes the spans FT1 leaves past the aim, closest first, and stops at the first it cannot bring within. It gives up on a span at once when `|g|` at a point is past the aim, or FT1's bound is within `CLOSE` of that `|g|`. So the fits are FT1's own sequence cut short, and the knots still nest. Running the branch and bound on every span past the aim every round (the first build) gave the same spans at 1e-6 and 1e-8 for 4 to 5 times the evaluations. Halving cuts a span's distance about 16 times, so a 2 times tighter bound rarely saves a span. Counts below.
- **The jets of a B-spline over a piece are in Taylor form**, about the piece's middle (`fit_over`: `C(m + s) = sum C^(k)(m) s^k / k!`, each derivative enclosed at the point, Horner in `Jet2`), not `point_over`'s basis form.
  - The basis form sums the absolute control points times the basis jets. Over a piece of width `w` in a span of width `h`, its second derivative is about `|P| w / h^3` too wide, so the chord bound's excess is about `|P| (w / h)^3`.
  - With at most `MAX_PIECES` pieces a span, that left a floor near 1.4e-7 on a circle of radius 10 that halving the spans did not lower. A tight aim ran to the cap, while the fit's true distance was 2e-15.
  - In Taylor form the excess is about `w^3 |C'''|`, the curve's own. One span of a cubic proves 6.8e-7 at width 3, 8.5e-8 at 1.5, 1.1e-8 at 0.75 and 1.3e-9 at 0.375 (true distance 2e-15).
  - A rational source is taken as `N / w`, each in Taylor form, divided in `Jet2` (`Homogeneous`). The fit's degree up to `TAYLOR_DEGREE = 18`; above it, the basis form.
- **A rounding floor for general sources.** No fit's branch and bound comes under half the width of the source's own enclosure at an end of the domain: the ends are breaks of every fit, and `g` is at least as wide as `F`. An aim under that stops after one fit (`Ended::Floor`), as the pin's floor does for a polynomial source; between it and the span-level `FLOOR_UNITS` rule, a tight aim runs on.
- **Variable projection for the reaches**, not the pin's dense normal equations of the whole system: the free points come from FT2's banded rotation solve, the two reaches from a 2 x 2 system on the residuals, so the condition stays the problem's.
- **`ends_held` and `EFF_ZERO_RAD` dropped.** Each held end reports its reach and the turn of its stored leg (`Held`); the caller who knows its angle judges them.
- **`within` is an `f64`**, not a `Length`: `D` is generic (2D pcurves are parameter-space).
- **`SpanBound` carries `method: Method`, not 77's `basis: Basis`.** The fitter does not know the caller's claim, and every bound it gives is proved; 77's "unproven" becomes a bound past the aim plus `Ended`.
- **`CurveFn::eval` bounds by `Trig`**, not 77's `Ranged`, so analytic sources use `sin`/`cos`.

Tests (`fit/within_tests.rs`, 12; the pin's within.rs tests ported and judged by closed-form truth, `|F - C|` at 65 points a span against each span's bound):
- 77's row:
  - `a_source_of_one_cubic_span_is_given_back_in_one_fit` (pin :554): one fit and one span, free, held at either end or both; also as a closed form proved by the branch and bound.
  - `closed_forms_are_refitted_within_a_ladder_of_aims`: circle, ellipse, helix, involute and parabola, free and held. Each bound holds and is within its aim, and the looser aim's knots are among the tighter's.
  - `two_halves_of_an_arc_refitted_with_the_shared_tangent_meet_g1`.
- The pin's: `pin_sources_are_refitted_within_a_ladder_of_aims` (:595), `the_cap_gives_the_last_fit_past_the_aim` (:674), `a_quadratic_with_both_directions_starts_on_two_spans` (:689), `a_direction_of_any_finite_length_is_read_as_its_unit` (:711) and `an_aim_below_the_floor_stops_after_one_fit` (:639; also a closed form under its rounding floor).
- New: `a_rational_circle_is_refitted_within_its_aims`, `jets_of_a_bspline_over_an_interval_enclose_its_derivatives`, `least_squares_along_gives_a_cubic_back` and `hostile_input_is_refused_never_a_panic` (every typed cause, the budget and the stop flag).
- No test removed; SU6's gap tests pass unchanged on the moved `Jet2`.

Counts (release, cubic, aims 1e-2 / 1e-4 / 1e-6 / 1e-8; spans; evaluations per fit, a point or a piece each; free ends; held ends within 1% of these):

| source | spans | evaluations per fit | ms at 1e-8 |
|---|---|---|---|
| circle r 10, `[0, 2]` | 4 / 8 / 32 / 128 | 73 / 175 / 766 / 4208 | 981 |
| ellipse 10 x 4, `[-1, 2.5]` | 5 / 16 / 64 / 128 | 99 / 328 / 1534 / 4585 | 1098 |
| helix r 5 pitch 2, `[0, 6]` | 8 / 32 / 64 / 256 | 130 / 543 / 1773 / 8627 | 3759 |
| the circle as a 30-point cubic B-spline (FT1) | 4 / 8 / 32 / 151 | 23 / 41 / 149 / 685 | 116 |
| rational half circle r 10 (FT1, ranked) | 10 / 22 / 72 / 263 | 55 / 134 / 352 / 1196 | 1139 |
| same, FT1 alone | 10 / 37 / 72 / 263 | 50 / 172 / 329 / 1189 | 1374 |
| same, branch and bound on every span past the aim | 10 / 22 / 70 / 263 | 120 / 375 / 1209 / 5787 | 4511 |

One fit per span added (the pin's search); every bound `Within` its aim.

Open questions.
- `scx-nurbs` `eval_over.rs` `derivs_over` builds the factor `p! / (p - k)!` in a `usize` and lifts it with `as f64`. It overflows from degree 21, and from 19 the factor is no longer an exact `f64` though it is lifted as a point. `MAX_DEGREE` is 31. FT3 keeps its Taylor form to degree 18; the fix belongs to that file (an `Ivl` factor or a checked product).
- The rational branch and bound's stop (`Enough`) is the only aim-dependent stop. It is sound because a rational search is ranked by FT1's bound, which does not depend on the aim; a pluggable certificate (FT5) has to keep that split.
- SU6 passes `h = b - a` unrounded to the chord bound (a possible half-ulp unsoundness); FT3's own calls round `h` up. Left in SU6 so its bits do not move.
- FT5 needs the certificate pluggable (a surface gap in place of `|F - C|`).
- The search is `O(n^2)` in the spans: each round refits and recertifies every span, one knot a round. The helix at 1e-8 takes 3.8 s for 256 spans. A local update, or several knots a round, would cut it, but the second changes the pin's search and the nesting argument; left for a measured need.
- Pieces that end on a fit knot include the neighbour's jets (`point_over` joins both sides at a knot): sound, slightly loose.

### 13.35 MK4b as built (11-28)

`scx_make::torus` builds a horn torus (radii within the resolution) instead of refusing it;
`Unsupported::HornTorus` is gone from `scx-make`, the testkit mirrors and the recipe tables;
`SpindleTorus` and `Refusal::SelfIntersecting` (minor above major by more than the resolution)
stay. The step-7 audit of what assumed minor < major follows.

- **The build.** As revolve's whole circle that touches the axis: one vertex (the pole at the
  frame's origin), the meridian circle through it (closed there, from tube angle pi once round,
  so `v` runs over `[1/2, 3/2]`), and a collapsed edge of the face's own at each end of that
  `v` range (the inner equator is both `v = 1/2` and `3/2`): 1 vertex, 3 edges, 1 face, exact
  pcurves. The radius is the mean of the two within the resolution, as revolve's. For: it is the
  shape revolve already builds and the check, the pcurve writer and the oracle already read.
  Against: one collapsed edge used in both senses would be a seam, but the check wants one fin
  per collapsed edge.
- **What the check says.** The contract passes (`Contacts::Refused` and `Radial`); the structure
  pass reports exactly one `VertexNotManifold { pieces: 2 }` at the pole and refuses it only
  under `Contacts::Manifold`. The body's genus is 1 (scx and the pin agree; the recipe states it and is `pinched`, so the manifold and mesh invariants are off). That is the truth: two lobes of the solid meet at the pole, a
  pinch. Not changed.
- **Mass.** Needed no change: the breaks put `v = 1/2` on a patch edge, and the volume and area
  match `2 pi^2 R^3` and `4 pi^2 R^2` to `1e-12` (tilted frames too). The testkit truth
  `solid::torus` now takes `minor == major` (it refused it).
- **SSI.** Read for `big - small`, `/ big`, `/ small`: the divisions are by `big` and `small`
  only; the Villarceau case's `cv = sqrt((big - small)(big + small)) / big` is 0 for a horn
  torus, which is the right limit (the two circles become the meridians). No change.
- **Tessellation (broke).** `face_need` refused a horn torus (`major <= minor`) and
  `Rules::of` took `rho = min(r, R - r) = 0`. Edge segments now bound by the tube's curvature
  alone; faces get `Kind::Round { pinch }` and `pinched_sag`: no one radius of curvature bounds
  a horn torus (the parallels' falls to 0 at the pole), so the meridian's bend (the sphere bound
  at the tube radius over the triangle's enclosing circle) and the parallels' radial deficit
  (`2 d sin^2(span / 4)`, `d` the largest circumference radius among the corners) are added.
  A first attempt, the least parallel radius over the corners, never passed the slivers along
  the meridian near the pole and refined to a duplicate point; the split bound fixes it. The
  ring torus path is unchanged (one `bool` test per triangle). The mesh oracle reports exactly
  one `NonManifoldVertex`, the pole, which the test expects for the horn case, and its fold limit
  is off for the horn: the fan round the pole is the tip of two needles (`rho = z^2 / 2R`) and
  turns by under a degree at a chord of 0.001, a property of the surface, not a fold.
- **Boolean (broke, refused).** A cut across a horn torus's face is `Defect(Build)` today: the
  imprint trace keeps one collapsed edge per pole vertex, and a horn pole has two (both lobes).
  It is now `Unsupported(HornPole { operand, face })` (name `horn_pole`) from the trace. A plane
  through the pole is the same refusal (it was `Defect(Seeds)`'s cousin). Follow-up: the trace
  needs the pole vertex's star in two uv sheets (key the poles by the arriving half-edge's `v`
  and order the star per sheet); not built. A horn torus wholly inside or clear of a block or
  cylinder works (union, intersection, difference volumes checked); a ring-torus control of
  the same shape passes.
- **Tests added.** `scx-make` round: `spindle_tori_are_refused_and_horn_tori_built` (replaces
  `..._horn_tori_unsupported`: the old test's three horn radii are now built) and
  `a_horn_torus_has_analytic_properties`; `scx-check` `a_horn_torus_is_a_checked_solid`;
  `scx-tess` curved gains a horn torus in `primitives` (closed, chord, crack and volume checks
  at three chords, two frames); `scx-boolean` horn.rs (four tests). The recipe `torus-horn`
  is `Built` with its closed-form truth; the difftest adapter drops its `HornTorus` arm.

### 13.28 CN4 as built (11-28)

`scx_nurbs_surface::skin` (77 §4.3, row CN4; CN3's `fit::interpolate_rows`, FT2's `interpolate_on` and `averaging`, FT1's `deviation::{distance, interpolation_bound}` reused).

API:
- `skin(&CompatibleCurves<D>, params, degree, &Skin<D>) -> Result<Skinned<D>, SkinError>`; `Skinned { surface, through }`, the sections being the surface's `u` rows at `params` along `v`.
- `Skin::Open { start: Edge<D>, end: Edge<D> }` (CN3's ends) and `Skin::Closed { coincidence: f64 }`; `MAX_CLOSED_DEGREE` = 7.
- `SkinError::{Fit(SurfaceFitError), NotClosed { gap, coincidence }, Coincidence { value }, TooFewSections { count, needed }, ClosedDegree { degree, most }, Seam, Gap(DeviationError), Through(DeviationError), WeightsLost, Defect { why }}` with `kind()` and `name()`; the frames inherit their cause's kind.
- `fit::Edge` gains `Homogeneous { points: Vec<End<D>>, weights: Vec<End<1>> }`; `SurfaceFitError::RationalEnds` is gone.

Decisions.
- **`through` is certified per control column.** `S(u, v_k) - C_k(u) = sum_i N_i(u) (X_i(v_k) - P_ki)` with `X_i` the curve of control column `i`; the basis is a partition of unity, so the largest FT1 `interpolation_bound` over the columns bounds the miss for every `u`. Rational skins bound the homogeneous columns (`dA`) and the weight columns (`dW`) and divide: `(dA + R dW) / (W_min - dW)`, with `R` the sections' reach and `W_min` their least weight, `WeightsLost` if the denominator is not positive. For: exact reasoning, FT1's rounding model, and no sampling. Against: it bounds the control columns, not the surface, so it can be larger than the true miss (rounding is all it measures for exact interpolation, 1e-14 to 1e-12 in the tests). Its cost is below.
- **Rational derivative ends lifted (CN3's `RationalEnds` refusal dropped).** On rational rows `Edge::Held(D_i)` means the boundary derivative is the rational curve of control points `D_i` on the row's own weights: the numerator's end is held at `w_i D_i` and the weights' ends at zero, so `S_v = sum N_i w_i D_i / sum N_i w_i` exactly (and the same for the second and third orders, since `W_v = W_vv = 0`). `Edge::Homogeneous` holds the homogeneous derivatives themselves (the pin's `create_skin_srf_boundary_derivs` meaning): it is what a rational neighbour's net gives across an edge. Polynomial rows under `Homogeneous` get unit weights, so the result is rational. For: both meanings are exact and documented. Held keeps CN3's polynomial meaning unchanged, and only the rational meaning is new. Against: Held cannot express a moving weight. Adversarial check: a caller who passes affine tangents on rational rows and expects the pin's homogeneous meaning gets a different surface, so the two are separate variants with different names, not one variant read two ways.
- **Per-point first derivatives and twist not lifted.** No 77 row needs them (MK12's ends are `Edge`s), and a guessed twist is the failing default 75 §1 forbids. Against: a grid with prescribed slopes still needs the caller to fit the derivative curves.
- **`Skin::Closed { coincidence }` carries the coincidence.** This deviates from 77's bare `Closed`. Layer 2 has no document tolerance to read, and R5 says the caller decides. The gap is FT1's certified `distance` of the first and last section. Bitwise-equal sections are 0 apart without it, since the certified bound carries about 3e-14 of rounding on unit data. A gap above the coincidence is `NotClosed { gap, coincidence }`, never a silent open skin. Within it, the last section is replaced by the first bit for bit, and `through` adds the gap. `f64`, not `Length`: the nurbs crates are unitless.
- **Closed is `C^(q-1)` across the seam, not the pin's C1.** For `r = q - 1`, `a = ceil(r/2)` derivatives are held at the start and `b = floor(r/2)` at the end on averaging knots. Both are the unknown seam derivatives `d_1..d_a`, and they are fixed by the `a` exact conditions `X^(k)(v_m) = X^(k)(v_0)` for `k = b+1..=r`. Superposition gives the solution: one base solve per column, plus `a` one-dimensional unit responses computed once, whose `a x a` residual matrix is inverted once with partial pivoting (`Seam` if it is singular). The last control value is then set to the first, so the seam's rows are equal bit for bit. For: the same smoothness as at every simple knot, no estimated derivatives (the pin's comes from a shifted interpolation), and the cost of an open skin. Against: the knots are the open averaging knots, not periodic ones, so the seam span is clamped (multiplicity `q + 1` at both ends), which is a seam in the knot vector though not in the shape. A periodic knot vector would need a cyclic banded solver that FT2 lacks.
- **Not ported:** the pin's `knot_tol` snapping (CN1's curves are compatible exactly), its weight clamp to `[1e-3, 100]` (a weight that is not positive is refused), its in-place mutation of the input curves, and its `dir` flag (`NurbsSurface::swapped` turns a skin).

Work (release, throwaway timer; `n` control points per section, `m` sections):

| sections | `interpolate_rows` | open skin | closed skin |
|---|---|---|---|
| poly n 8 m 16 q 3 | 13.2 us | 38.8 us (+193%) | 43.9 us |
| poly n 32 m 64 q 3 | 181 us | 592 us (+227%) | 611 us |
| poly n 128 m 64 q 5 | 1.17 ms | 3.93 ms (+235%) | 4.04 ms |
| rational circles m 128 q 3 | 199 us | 665 us (+235%) | - |

- The added work is the certificate: one `interpolation_bound` per control column (two for rational). It costs 1.8 to 2.4 times the fit, because each of those calls builds a curve and FT1's net and evaluates every parameter by de Boor.
- The closed seam adds 1 to 20% over the open skin. That is the gap's `distance`, `a` one-dimensional solves and an `a x a` back substitution per column.
- A shared-basis bound over many columns on one knot vector (one basis evaluation per parameter, the rounding model unchanged) would take most of the certificate's cost away. It is the follow-up if MK10's lofts make skins hot.
- Knots added against the pin: none. The `v` knots are averaging knots on the given parameters (the pin's), and `u` is CN1's exact union.

Tests (`skin_tests`, 13; truth is a closed form):
- Equal circles at 2, 4 and 7 heights on degree 1 give the cylinder.
- A radius linear in height gives the cone at degrees 1 to 3.
- Radii `1 + z/2 - z^2/5` at `z = 0, 1, 3` on degree 2 give the surface of revolution of that law. So do five sections at degrees 2 and 3.
- These tests hold to `1e-12` at 400 random points, with `through` at least the sampled miss and at most `1e-11`.
- A polynomial ring of 9 sections at degrees 1 to 5 and a torus of 13 rational sections at degrees 1 to 7 are closed: the seam rows are bitwise equal, and every column's derivatives up to `q - 1` agree across the seam to `1e-9` relative.
- A ring whose last section is lifted by `1e-10` is accepted within `1e-9`, and `through` covers the miss.
- Lifted by `1e-6` or `0.5` against a coincidence of `1e-7`, it is refused `NotClosed` with a gap in `[h, h + 1e-13]`.
- Rational `Held` tangents `(c x_i, c y_i, h)` on two circles at degree 3 give the cone, and `c = 0` gives the cylinder.
- A `Homogeneous` quarter-circle derivative on two polynomial segments gives the rational quarter cylinder (`|xy| = 1` to `1e-14`).
- `Homogeneous` with zero weight derivatives equals `Held` on polynomial rows.
- Ports of the pin's `srf_adv` cases, judged against the closed form: `skins` (the lines give the bilinear patch, and `S(1, 1) = (1, 0.3, 3)`), `interpolates_cross_sections`, `derivative_strips_add_rows` (6 columns, with the tangent held), and `rejects_bad_input` (degree 5 on 4 sections, and a wrong parameter count).
- One test checks the typed refusals and that the names are unique.

Removed, on purpose: the `RationalEnds` assertion in `fit_tests::refusals_are_typed_and_leave_the_inputs`. It proved that derivative ends on rational rows were refused. It is now a success assertion (the result is a rational surface), and `skin_tests` checks the meaning.

### 13.36 FT4 as built (11-28)

**Built.** `crates/scx-surface/src/gap/nurbs.rs` is the NURBS arm of `curve_surface_gap` and
`pcurve_edge_gap` (77 FT4). It runs through the same branch and bound (`search`) as the analytic
kinds, with two `Field`s: `PcurveOnNurbs` and `CurveToNurbs`.

- The surface over a uv box is cut at the knot lines inside the box. Each part is enclosed on its
  own polynomial piece by `NurbsSurface::partials_over_piece` (NS4) about the piece's middle, and
  the parts' enclosures are hulled.
- A pcurve's derivatives come from the chain rule over the box. The piece is then bounded as the
  analytic pcurves are (`vector_bound`).
- A curve against the surface takes each point's distance from `nurbs_invert::invert`'s certified
  nearest point. A piece is bounded through a uv correspondence: the two feet joined linearly, or
  either foot held. The smallest of the three bounds is kept.

API changes:
- `GapError::Pending` and `scx_surface::Pending` are removed workspace-wide. With them go
  `scx_check::Undecided::Pending` (and the `Pending` re-export) and `scx_step::Waits::NurbsGap`.
- `Short::Defect(&'static str)` is added: the nearest-point search inside the gap failed, which
  is the kernel's own fault (kind `Defect`, name `gap_defect`).
- `scx_bodyq::curve_lies_on_face` takes NURBS target faces. Where it had answered
  `Unsupported(Nurbs)`, it now gives the certified gap, and a gap defect maps to
  `Defect(Surface { face })`. Inside the trim it is `Undecided` until a NURBS surface has
  pcurves.
- `GapError::Procedural` is added (kind `Unsupported`, name `gap_procedural`), with
  `scx_check::Undecided::Procedural { edge, face }`. Main's PK1 had sent `Surface::Procedural`
  through `Pending` too. Its gap would be its exact net's, widened by `Procedural::bound`, but
  that needs the aim adjusted for the widening and the net's box checked against the face's
  domain, so for now it is refused by name. `curve_lies_on_face` keeps PK1's
  `Unsupported(Nurbs)` for a procedural face, now through the gap's error.

**Choices, with the case for and against.**

1. **Hull per knot piece, not one enclosure of the whole box.**
   - For: `partials_over_piece` is exact per polynomial piece, and a box crossing a knot line
     would otherwise need the rational form's global enclosure, which is far wider. Continuing an
     end piece past the domain covers pcurves enclosed a few ulps outside it, where
     `partials_over` refuses (the cylinder's boundary ruling test).
   - Against: a box crossing `k` lines in each direction costs `(k+1)^2` piece enclosures. After
     the first cuts, pieces cross at most one line, so the measured cost is small (below).
2. **Lipschitz bound across C0 knot lines.** `to_nurbs` circles have double knots in degree 2,
   which are C0 by knot structure. The chord bound needs `D''`, so a piece crossing such a line
   takes `min((|D(a)| + |D(b)| + h sup|D'|)/2, min(|D(a)|, |D(b)|) + h sup|D'|)` and the direct
   enclosure.
   - For: it is certified without any assumption of geometric smoothness.
   - Against: it converges linearly. Measured, it costs 16 to 124 pieces per call out of
     thousands, so it is accepted for now (coordinator, 11-28). An exact crossing cut for line
     pcurves is a possible follow-up.
3. **The point lower bound is padded by the search's gap.** `invert`'s foot is within
   `GAP_REL (diagonal + first incumbent)` of the true nearest point. The incumbent is bounded by
   `|q - centre| + diagonal/2` of the net box, so the pad is
   `2 (|C(t) - q| + eps) + |S(foot) - foot.point| + 8 EPS distance`.
   - For: it is the certificate `invert` gives, with no sampled acceptance.
   - Against: an aim tighter than about `1e-12` of the model's size ends in `Precision` (open
     question, kept by the coordinator).
4. **Three correspondences, the smallest bound kept.**
   - For: the linear one converges quadratically on smooth spans. The held ones keep a piece
     bounded where the feet jump: across a sphere's seam, or at a pole.
   - Against: there are three enclosures per piece. The linear correspondence still leaves a
     quadratic error against the true foot path, so the points needed grow as `w^-1/2` (below).
5. **`Pending` removed rather than left empty** (coordinator, 11-28): it has no dead variants.
   `scx-check`'s NURBS gaps are now proved or undecided like any others, and `scx-step` builds
   NURBS edges' gaps.

**Tests** (`gap/tests.rs`, against closed forms).
- A bilinear plane patch against a line at heights 2.5, 1e-6 and 0, and a slant line reaching 0.3.
- The rational sphere against a circle on it gives 0. Moved out radially by 1e-3 and 0.25, it
  gives `h`. This is tested on a short arc at `1e-9` and on the whole circle at `1e-6`.
- The NURBS cylinder's pcurve gap equals the analytic cylinder's within `1e-9`, for 0, 0.001 and
  1e-4. A boundary ruling gives 0 and 1e-5.
- Determinism: bracket and units are the same each call.
- `a_procedural_surface_is_refused_by_name`: both gaps give `GapError::Procedural` on a
  revolution, with nothing spent.
- Removed: `a_nurbs_surface_is_pending`, which proved a NURBS surface was `Pending`. This is on
  purpose, since FT4 lifts it.
- `scx-bodyq` `refusals_and_a_nurbs_target_face`: the NURBS target that was `Unsupported(Nurbs)`
  is now `OffSurface { by }`, with `1e-6 < by <= sqrt(57)`, the closed-form largest distance of
  the segment from the patch. A segment in the patch is `Undecided`, never refuted.

**Measured** (release, throwaway counters, aim width `1e-9`; "quarters" is how many of the
`to_nurbs` rational quarter arcs the range spans, so knot lines crossed are 0, 1 and 3).

| case | quarters | points | piece bounds | crossing C0 | units | time |
|---|---|---|---|---|---|---|
| plane patch, line at 2.5 / 0 | - | 5 / 5 | 4 / 4 | 0 | 246 / 80 | 0.59 / 0.03 ms |
| sphere, circle on it | 1 / 2 / 4 | 11,344 / 24,688 / 54,107 | 22,682 / 49,370 / 108,208 | 0 / 16 / 33 | 0.22M / 0.45M / 1.20M | 0.39 / 0.84 / 2.2 s |
| sphere, circle out 1e-3 | 1 / 2 / 4 | 7,196 / 14,905 / 34,870 | 14,386 / 29,804 / 69,734 | 0 / 20 / 43 | 0.54M / 1.12M / 2.76M | 1.6 / 3.3 / 7.9 s |
| cylinder pcurve, on | 1 / 2 / 4 | 1,655 / 4,093 / 8,231 | 3,304 / 8,180 / 16,456 | 0 / 16 / 100 | = points | 15 / 38 / 77 ms |
| cylinder pcurve, r 2.001 | 1 / 2 / 4 | 2,031 / 4,106 / 8,253 | 4,056 / 8,206 / 16,500 | 0 / 20 / 124 | = points | 19 / 38 / 78 ms |
| analytic cylinder, same pcurve | 1 / 2 / 4 | - | - | - | 5 (on), 127 / 248 / 513 (off) | 0.01 / 0.3-1.4 ms |

The linear correspondence gives the smallest bound on all but 25 to 36 of the sphere's pieces. The
cylinder's NURBS pcurve costs 15 to 330 times the analytic one, which has an exact chart shortcut.

- Cost is set by arc length and aim, not by knot count. Pieces that cross a C0 line (c0) are
  under 1% of the pieces.
- At width `w` the curve-to-surface points grow as `w^-1/2`; a whole circle at `1e-6` takes
  about 1/30 of the `1e-9` count.
- Tightness: at the end, the lower bound is within `3.3e-11` of the truth, from the search's
  pad. The upper bound is within the aim.
- Analytic arms: units are identical before and after on every path measured (sphere latitude
  5, off it 5, cylinder pcurve 513). Time, interleaved runs on a shared machine: sphere 11.3-19.3 us before, 17.1-17.7 us after; cylinder pcurve 1.73-2.29 ms before, 1.91-2.00 ms after. These are equal within the noise, and the arms are untouched apart from one `Option` match on the kind.

**Open.**
1. The `GAP_REL` pad limits how tight an aim can be (choice 3).
2. Linear convergence across C0 lines (choice 2).
3. The curve-to-surface arm costs one nearest-point search per point, 20 to 80 units, with
   `w^-1/2` points. A quadratic correspondence (a Newton step on the feet) would cut the count.
4. `curve_lies_on_face` on a NURBS face cannot prove the trim until a NURBS surface has pcurves.
5. The procedural arm: the net's gap widened by its bound, the aim tightened by the bound so
   the widened bracket still meets it (or undecided when it cannot).
### 13.37 VM2 as built (11-28)

Curve images under a `VolumeMap`, in `scx_surface::volume_map::curve` (a child of `volume_map`, re-exported): 77 §5.2's `image` for curves, after VM1 (13.31) and on FT3's `fit_within` (13.34).

Public API:
- `VolumeMap::image_curve(&Curve, over: Extent1d, aim: f64, &mut Budget, &Stop) -> Result<CurveImage, CurveNot>`.
- `CurveImage::{Exact { curve, over, param: CurveParam }, Fitted(Fit)}`; `CurveParam::{Same, Affine { scale, shift }}` (the image at `s = scale t + shift` is the map of the source at `t`); `Fit { curve, over, bound, spans: Vec<SpanBound>, fits }` (the cubic B-spline on the source's span, so the same parameter; `bound` is the largest certified span bound and is within the aim).
- `CurveNot::{BadSpan, MeetsAxis, OnCut, OutsideDomain, Unproven { bound, ended }, Fit(FitError)}` (non-exhaustive).
- In scx-num: `Trig::atan2(y, x)` (new method; `f64`, `Ivl` and `Jet2`). `Polar` in scx-surface is now `pub trait Polar: Trig {}` with a blanket impl, so VM1's `map<T: Polar>` and every caller keep working; the `Ivl` angle moved to scx-num unchanged.

Rules (a test on kind and frame within `ALIGNED`, never a sample), in the map's frame:
- Bend: a line along the axis, or along `u` at `v0` (`|v0| <= pi d`), is a line, same parameter. A line along `v` at `u0 > 0` is the circle of radius `u0` about the axis, `Affine { scale: speed / d, shift: v0 / d }` (the circle's parameter is the angle). A circle in a plane `v = v0` (normal along `y`) is the circle in the plane through the axis at `v0 / d`, same parameter (the map is an isometry of that plane).
- Twist: a line on the axis is itself. A line, or a circle, in a plane square to the axis is turned by `2 pi w / p`, same parameter. A line parallel to the axis and off it is not on a rule: it is a helix, fitted.
- Unbend: a line along the axis is the line along the axis at `(r, d theta)`. A line square to the axis and through it, over one side of it, is the line along `u` at `d theta`, `Affine { scale: +-|dir|, .. }` (the radius is the parameter, so the far side runs backwards); a span that meets the axis is `MeetsAxis`. A circle about the axis in a plane square to it is the line along `v` at `u = r`, same parameter, `OnCut` when the span reaches `pi` (a span of a turn always does).
- A chain is exact only when every step is, the span and parameter carried through; otherwise the whole chain is fitted in one (a helix then bent is one fit of the composite, not a fit of a fit).
- Everything else, NURBS included, is the fit: source `t -> map(curve(t))` as a `CurveFn<3>` over `f64`, `Ivl` and `Jet2`, with the NURBS curve's knots in the span as breaks. Ends are free (not held along the pushed tangent).

Decisions.
- **`over` replaces `near`.** A line and a circle have no end of their own and the fit needs a domain, so the span is an argument; the unbend picks its nappe from the span's middle, as `near` did for surfaces.
  - For: one argument does both jobs, and DF1's edge has its span.
  - Against: 77 wrote `image_curve(&Curve, near)`; every caller passes a span (an edge has one).
- **`atan2` joins `Trig` so the unbend can be fitted** (VM1 left a jet ring without `atan2`; the fit evaluates over `Jet2`).
  - For: an unbend of any curve is then fitted like a bend of one; the other route, refusing the unbend's fit, leaves DF2's unbend of a bent body with no way to carry a curved edge.
  - Against: a method added to `Trig` (three implementors), so scx-num is touched (wasm test run); `Polar` is now only a name. The `Jet2` angle is the chain rule on `Ivl`s: sound, loose near the origin, whole at it (so a fit near the axis or across the cut never proves).
- **A curve across the unbend's cut or axis is `Unproven`/`Fit(Exhausted)`, not detected by rule.** Its image jumps, so no span proves; the budget and the cap end the search. For: no sampling to decide a kind. Against: it costs the budget before refusing. A line through the axis and a circle about it are caught by rule (`MeetsAxis`, `OnCut`).
- **The bend's domain** is refused only by the rules (`OutsideDomain` for a constant `v` beyond `pi d`); a fitted curve is the bend's formula wherever it goes.
- **Ellipses, parabolas and hyperbolas have no rule**: the fit handles them within the aim. Added only if a caller's count says so (75 §13.31's "new rules only when needed").

Tests (`volume_map/curve/tests.rs`, 10; closed forms, the map applied pointwise, the bound at dense samples):
- a line under a twist is a helix: the fit against `(u cos a - v sin a, u sin a + v cos a, w)` at 601 samples, within the bound, at 1e-3 and 1e-6;
- exact lines and circles on the axis and square to it under a twist, skew frame, pointwise to `1e-12` relative;
- the bend's three line rules (the circle's radius and affine parameter checked) and its circle in a constant-`v` plane (and `OutsideDomain`);
- an arc off the rules under a bend, fitted, 801 samples within the bound;
- every unbend rule, both senses and both orientations, `MeetsAxis` and `OnCut`;
- a general line under an unbend, fitted (the `Jet2` angle);
- a fit across the cut is refused, never proved;
- chains: exact bend then twist (a line and a circle, `Same` and `Affine`), a twist then a bend fitted whole, a bend then its unbend of a general line equal to the line within `2e-8`;
- a NURBS curve under a twist, fitted over its knots.

Counts (release, throwaway timer; spans of the cubic, evaluations charged to the budget, one a point or a piece):

| source, map | aim 1e-3 | aim 1e-6 |
|---|---|---|
| line along the axis at (1.5, 0.5), twist of pitch 4, `t` in `[0, 6]` (a helix of radius 1.58) | 16 spans, 4,288 evaluations | 126 spans, 367,779 evaluations |
| circle of radius 1 at `u = 3`, `w = 1`, bend `d = 4`, a full turn | 13 spans | 64 spans |
| line `(1, 0.5, 0) + t (1, 1, 0.5)`, unbend `d = 2` | 6 spans at 1e-4 | 64 spans at 1e-8 |
| cubic NURBS of 6 points under a twist | | 68 spans |
| a twist then a bend of a line along the axis | | 32 spans |

The helix agrees with 13.34's note: the search is `O(n^2)` in the spans (each round refits and recertifies every span), and a tight aim on a long, curved image is the cost. A fitted edge at DF1's tolerance (1e-3 to 1e-4 of the part) is tens of spans and thousands of evaluations; the rules cost nothing but the frame's arithmetic. The tests run in debug in 13 s.

Deviations from 77: `over` for `near`; `Trig::atan2`; `CurveImage` is `Exact`/`Fitted` (no `Procedural`: PK4's in-volume curve is PK4's step, as for surfaces); ends of a fit are free (held ends along `push` of the tangent left for a caller that needs G1 at a vertex).

Open questions.
- A fit near the unbend's axis is conditioned by `d / u` and the `Jet2` angle is loose there: the budget decides, not a rule.
- The `O(n^2)` search (13.34's open question) is what a tight aim on a long curved edge pays.
- Held ends: DF1's edges meeting at a vertex of a fitted face may want G1 at the ends.

### 13.29 PK3a as built (11-28)

`Definition::Sweep(Sweep)` with `Motion::Screw(Screw)` in `scx_surface::procedural` (77 row
PK3a), the screw's motion, bounds and law in `crates/scx-surface/src/procedural/screw.rs`.
Ported from the pin's `surface::procedural_sweep` (`lift_error_bound`, `offset_error_bound`,
the radial law and its five tests); the pin's make-level `sweep::screw` walls are not ported
here (MK6).

- `Screw::new(origin, axis: Vec3, pitch, turn: Extent1d, law: Option<RadialLaw>,
  res: Resolution)`: the screw about the line through `origin` along `axis`, rising `pitch`
  per whole turn (right handed), over `turn` radians. It chooses its own stations: each
  stretch of the law (the turn cut at the law's angles inside it) is cut into equal spans of
  at most `pi / 4`, as many as make the certified gap no more than `res.approx()`. Accessors
  `origin, axis, pitch, law, stations, turn, approx, turn_at`.
- `RadialLaw::new(direction: Vec3, angles, offsets)`: the profile moved `delta(theta)` along
  `direction` (square to the axis) before the turn, `delta` piecewise linear over ascending
  `angles` and held past the ends; `offset(theta)` evaluates it.
- `Sweep::new(&Curve, Extent1d, impl Into<Motion>)`: the generator as for a revolution (line,
  whole quarter arcs of a circle or ellipse, NURBS) carried by the motion. `u` is the net's
  parameter across the turn, in radians, `Bounded(turn)`; `v` the generator's.
  `Motion` is `#[non_exhaustive]`, so a path motion can join it.
- New `ProceduralError` causes: `Law` and `ZeroPitch` (`Refused`), `TooFine { spans }`
  (`Exhausted`: more than 12,000 spans, or a net of more than 4,000,000 points) and
  `Inexact { bound }` (`Unsupported`, from `to_nurbs`).

**The definition and the net.** On a span of width `w` and middle `m` the definition's angle
is `theta(t) = m + 2 atan(a (t - m))`, `a = 2 tan(w / 4) / w`: the angle the net's rational
quadratic arc turns a point to at the same `t`, so net and definition are compared at the
same parameter and `theta(t_i) = t_i` at every station. The rotation is then exact in the
net; only the lift `lambda theta` and the law's offset `sigma theta` are approximated by the
net's quadratic rows. Their gaps are the same for every profile point, `|lambda| E_l` along
the axis and `|sigma| (w / 2) E_o` square to it, and `Screw::approx` is the largest
`sqrt` of their squares over the spans. Both are enclosed in rounded interval arithmetic
(`atan` by its alternating series with the remainder), never sampled. `Procedural::bound` for a
sweep is the net's rounding bound (as PK1) plus `approx`.

The jet is in closed form (`theta`'s derivatives from `q = 1 / (1 - i x)`, Leibniz for the
law term). At a station `theta` is continuous but its first derivative is not unless the
spans' widths agree, so the side picks the span.

**Per-call rule.** As PK1's for a NURBS generator: point, jet and normal read the definition;
`box_over`, `range_along` and hulls read the net plus its bound inside its box and the
definition (by intervals over the spans it meets) past it. `closed_form` is `None`. Inversion
runs on the net and then polishes the foot on the definition by Newton on `|S - p|^2`
(accepted only while the distance falls), then classifies it on the definition, so the foot
is the definition's to rounding and not the net's gap away. `to_nurbs` is refused with
`Inexact { bound }`. `reversed(U)` negates the axis and the stations; `transformed` keeps
the stations and needs a similarity (the scale multiplies the pitch and the law's offsets, a
reflection flips the pitch's sign).

**Truths tested.** The screw of a point is the helix `(3 cos theta, 3 sin theta, v + theta /
2)` and of a line along the axis the cylinder `x^2 + y^2 = 9`, both to `1e-14`; the law moves
the radius to `4 + delta(theta)`; the net is within the bound at every sample and a dense
look at the widest span finds at least half of `approx` (the bound is reached, not loose);
`approx <= res.approx()`; the jet against differences (first and second order); boxes and
ranges hold the definition; reversal, rotation, scaling and reflection map every point, a
shear is refused; inversion lands within `1e-9 * scale`. In `screw.rs`: the pin's five
(`atan_is_enclosed`, `the_lift_error_bound_is_its_maximum` against a dense sample of `E_l`
from its definition, `the_offset_error_bound_holds_and_is_tight`,
`hostile_definitions_are_refused`, `each_span_keeps_its_own_half_angle`) and three more
(`a_tau_interval_bounds_its_members`, `too_fine_is_exhausted`, `stations_hold_the_goal`).
No test was removed.

Decisions (analysis and adversarial pass):

1. *Typed refusals for every bad definition* (pin: one `bad(reason)` string). For: callers
   branch on the cause, and `TooFine` is honest `Exhausted` (a finer resolution, not a wrong
   input). Against: four more variants on a `#[non_exhaustive]` enum the callers mostly
   forward.
2. *`ZeroPitch` only without a law.* For: a zero-pitch screw with a law is a real surface (a
   spiral face in a plane of rotation), while without one it is exactly a `Revolution`, which
   has an exact net; refusing by name sends the caller there. Against: a caller building
   pitch from user input must special-case zero.
3. *The law's slope per span* (pin: one slope over the whole range). For: the pin's single
   slope bounds a two-stretch law with the wrong `sigma` on one stretch; the stations land on
   the law's angles so each span is on one stretch and its own slope is exact. Against: more
   groups to bound, a little more build time on long laws.
4. *Stations chosen from `Resolution::approx`* (pin: a tolerance argument and a 1% shrink
   loop). For: one source of tolerance, the document's; equal spans per stretch, grown by
   the gap's known order (`n^-3` lift, `n^-2` offset) in at most 64 rounds, then
   `TooFine`. Against: a caller cannot ask for a tighter screw than its resolution without
   building another `Resolution`.
5. *`tau` as an interval over a group of spans.* For: spans of nearly one width (same
   high bits) and one stretch share one enclosure over the hull of their widths, which is
   sound for every member and keeps the bound cost per group, not per span. Against: a group
   bound is a little wider than each span's own.
6. *`to_nurbs` refuses with `Inexact { bound }`* rather than returning the net. For: every
   other kind's `to_nurbs` is exact, and a caller that wants the approximation can take
   `net()` and `bound()` knowingly. Against: callers that only need a NURBS within tolerance
   (export, tessellation) must handle a refusal.
7. *A transform keeps the stations, so `approx` scales with the map.* For: the image is the
   same surface moved, point for point, with its uv kept (`UvMap::IDENTITY`). Against: a
   scaling up may leave the image's `approx` above the resolution; rebuilding with
   `Screw::new` restores it but changes the uv.
8. *Inversion polished on the definition.* For: the net's foot is up to `approx` off; the
   Newton steps put it on the definition to rounding. Against: a few jets per inversion.
9. *`ClosedForm` became an enum of the two closed kinds* (was a struct over a
   `&Definition`). For: no unreachable sweep arm; `closed_form()` is `None` for a sweep by
   construction. Against: none found.
10. *`Procedural::eval` takes `T: Trig`* (was `Ranged`): the screw needs sine and cosine of
    `u`. `f64` and `Ivl` are both `Trig`, so no caller changed.

Measured with a throwaway timer (release) on the existing kinds, before and after:
rev point 2.380 to 2.268 ms, box 135.2 to 131.1, along 132.2 to 130.8, invert 383.3 to 376.4, build 114.3 to 110.9; ext point 0.564 to 0.587, box 24.8 to 23.2, along 11.9 to 11.1, invert 245.8 to 238.2, build 11.2 to 10.9 (best of five runs alternated with a build of main). No added work on revolutions and extrusions: the only change on their
path is one match arm.

Open questions:

- A tighter box rule for sweeps: inside the net's box the box is the net's widened by the
  whole bound, which includes `approx`; the definition's intervals over few spans may be
  tighter.
- Whether `to_nurbs` should return the net with its bound (a typed `Approximate` result)
  instead of refusing.
- Whether the goal should be `Resolution::approx` or a separate tolerance argument.
- Whether a scaling transform should rebuild the stations to keep `approx` within the
  resolution.
- Evaluating a wide `Ivl` `u` crosses many spans one by one; a bound per range of spans may
  be needed for long screws.

### 13.38 MK12 as built (11-28)

`scx_make::{section_blend, Blended, SectionFrame, EndOrder, BlendError, BlendRefusal}` (`crates/scx-make/src/blend.rs`; scx-make gains the `scx-nurbs-surface` dependency, which layers.txt allows). CN4's `skin` with `Edge::Held` ends (13.28), CN3's tensor interpolation under it (13.26) and MK10c's `span_bound` (13.18) are reused; nothing in step 5 changed.

API:
- `section_blend(&[Vec<SectionFrame>], [EndOrder; 2], crown: [f64; 2]) -> Result<Blended, BlendError>`; `SectionFrame { p, leave, bend, bend_change }` (`SectionFrame::at(p)` for stations that hold nothing), `EndOrder::{G0, G1, G2, G3}`.
- `Blended { surface: NurbsSurface<3>, through }` with `section(i)` (the curve through section `i`'s stations), `count()` and `rail_bound(i, tol, &mut Budget, &Stop)`, which is `span_bound` of the surface against that section on the correspondence `u = i/(n-1), v = t`.
- `BlendError::{Refused(BlendRefusal), Station(FitError), Curves(NurbsError), Skin(SkinError), Defect}` with `kind()` and `name()`; `BlendRefusal::{Sections, Stations, Uneven, Crown, NotFinite, NoDirection, Meet, Derivative}`.

Construction. Each section is the curve through its stations (degree `min(3, stations - 1)`, parameters `s/(stations - 1)`, averaged knots), so all share one knot vector. The ends are derivatives at the stations (the pin's `leave * speed`, `bend * speed^2`, and `third_derivative` for the part of the third square to the tangent; the last section reads back, its odd derivatives negated). Interpolation is linear, so the control polygon of a derivative column is the same fit through the derivative vectors on the same knots: that is the `End` `Edge::Held` takes for each control point of a row. The skin runs along `u` at `i/(n-1)` and the result is `swapped()` so the sections are `u` rows as the pin has them.

Decisions.
- **The `u` degree is global: `min(max(c + c' - 1, 3), n + c + c' - 3)`** (`c`, `c'` the end conditions, G0 = 1). For: two G0 sections are degree 1 and give the ruled surface; two sections at G3 are degree 7, the pin's; the rows and conditions always give a determined system (`n + (c - 1) + (c' - 1)` control rows), and the end orders are below the degree. Against: the pin's `u` degree was the span maximum over a piecewise-Bezier net, so a long G0 run was piecewise (a Bezier span per section pair, a `degree`-fold knot at each section) there and is one global cubic here.
- **Interior sections are interpolated, with no finite-difference conditions.** The pin held a central first, second and third difference at every interior section and joined Bezier spans (C3 with four sections). That was SolidCraft's definition of the surface, not a surface with a truth of its own, and the skin is `C^(q-1)` at its simple knots anyway; for a family that is a polynomial of degree at most `q` in `u` it is exact where the finite differences needed the family to be that low-degree and the stations uniform. For: one constructor, certified `through`, no estimated derivatives. Against: shapes differ from the pin between sections, and a caller who relied on the finite-difference joints gets a global fit; the pin's interior tests (`interior_sections_hold_a_cubic_s_third_derivative`, `interior_joints_are_c3_from_four_sections_and_c2_at_three`) are not ported because they pin the definition. The sections are still passed through exactly.
- **G3 holds only the third derivative's part square to the tangent** (the pin's `third_derivative`; the rest is a reparametrisation and is zero). So a polynomial family is exact at G3 only when its own third derivative has no tangent part; the helix and circle truths below are stated on the square part. A first version of a cubic-family test assumed exactness and failed at 1e-5: the test was wrong, not the surface, and was removed.
- **No section or station cap** (the pin's 50 and 257). Work is linear in both, nothing is allocated in proportion to a cap, and a cap is a failing default to a caller one station over. The crown range `-0.9 ..= 3` is kept: it bounds the speed away from zero and from the chord's absurd multiples, and a value outside is `Refused(Crown)`.
- **Exact floors, as the pin's rewrite already had them:** a `leave` of no length at an end of order G1 or above is `NoDirection`, two neighbouring sections meeting at a station is `Meet`; neither is nudged.
- **The certificate is `through` plus `rail_bound`.** `through` is CN4's per-control-column bound of the miss at every `u`. `rail_bound` is MK10c's `span_bound` of the surface against a section curve, an independent proof from the surface's own patches (so it still holds after an edit), and the one MK12b will use for a rail on a blend. Not done: a certificate of the end derivatives (the tests check them against closed forms; a bound would need the Bernstein form of `S_u` against the held polygon, and nothing asks for it).
- **Not ported (MK12b's or later):** `SectionBlendDefinition`/`section_blend_surface` (the kept definition and re-certification under motions), `section_frames`, `section_frames_outward`, `point_frames` and `open_section_turns` (frames from faces and edges, which MK12b needs).

Work (release, throwaway timer in the test module, removed; helix sections of `stations` stations, mean of 50):

| sections x stations | G0 blend | G3 blend | bare `interpolate_rows` (CN3) |
|---|---|---|---|
| 4 x 9 | 31 us | 42 us | 4-6 us |
| 8 x 33 | 118 us | 256 us | 27 us |
| 16 x 129 | 916 us | 1,625 us | 184-189 us |

- The blend costs 4 to 5 times the bare row fit at G0 and 9 times at G3. The G0 part above the fit is the `n` section fits and `CompatibleCurves`, then CN4's certificate (1.8 to 2.4 times the fit, 13.28). The G3 part above G0 (+138 us at 8 x 33) is the six derivative columns fitted at the stations (three orders at two ends) and the Hermite solve's wider system. Nothing here is on a hot path yet; the shared-basis certificate CN4 names as its follow-up would take the dominant term away from every skin, this one included.
- Knots added against the pin: along `v` none (the same averaged knots on `s/(stations - 1)`); along `u` none beyond the averaging knots plus end multiplicities of the ends' orders, against the pin's `degree`-fold knot at every interior section (so a long run has far fewer control rows here).

Tests (`blend/tests.rs`, 6; truth is a closed form):
- Two G0 sections are the ruled surface `(1 - u) A(v) + u B(v)` to `1e-12` at 36 points; the surface is degree 1 in `u` and `through` is below `1e-11` (the pin's `section_blend.rs:47`).
- Five sections of five stations of the parabolic cylinder `(2v, t, t^2)` with its own G2 end frames (the crown chosen so the speed is the parameter's) give the cylinder to `1e-12` at 81 points, between stations as well as on them, and the end first and second derivatives are the cylinder's (the pin's `:132`).
- G3 ends on circles and on helices (whose curvature vector turns, so `bend_change` has a part square to the tangent), five stations on growing radii: at both ends the first and second derivatives and the square part of the third equal the helix's at the definition's speed, to `1e-9`.
- G1 leaves along `leave` at `chord / 3 * (1 + crown)` (two sections) and `* 2` (three sections), and arrives against its `leave`.
- The refusals by type (each crown bound accepted at its limit, NaN crown, infinite station, meeting sections, no direction at G1, a G0 end ignoring its frame), and the names unique.
- `rail_bound` of every one of four sections of a free G0 blend is below `1e-9` (`Bounded`), and `None` past the last section.

### 13.40 BO10b as built (11-28)

Fixes three of BO10's causes at the root (§13.6): wrong-points, seeds, and the contract and
far-contract NoBox / Undecided cases; most classify and build cases went with them.

**Root cause 1: a pcurve that encloses only in pieces.** A conic seen through a cone or
cylinder chart (`Curve2::OnChart`) is inverted by `of_direction`. Its interval enclosure over
a part whose 3-D box reaches the chart's axis is not finite. The face's boundary tree then had
no uv box, so the face, and the body, had no box. scx-bodyq answered a box-less body as all
outside: the rotated block with the cone (9 cases) came back with wrong points and no error.
scx-mass's strips met the same enclosure over a whole strip (NoBox), and so did the contract
(Undecided). Fixes:
- scx-brep `boundary`: a part with no finite box is halved, at most `SPLITS = 6` times
  (64 pieces), and its pieces are kept.
- scx-mass `enclose`: a strip's box is the union of its halves' boxes when the whole is not
  finite, with the same depth.
- scx-bodyq `classify_with`: a body with an unboxed face is `BodyqDefect::NoFaceBox`, not
  outside.
- scx-boolean `build`: a result with faces and no box is `Defect(Build)`, never returned.

turned with cone: union 401.4178, intersection 139.5025, differences 203.4975 and 58.4178,
which agree with inclusion-exclusion (343 + 63 pi - I). The contract proves all four.

**Root cause 2: a sphere's pole.** The cut through `sphereOnFace` passes through both poles.
Poles are collapsed edges whose uses are segments of the pole line in uv, so the pieces round
a pole meet only at that point.
- classify joined components across the pole edge and got pieces of both classes: Seeds.
  Collapsed edges are now not joins.
- splice then twinned the pole's two uses and dropped both, so `exact_loops` refused
  (`PoleNeedsEdge`). A collapsed edge inside a merge now has its use kept once where the walk
  crosses it.

**Tests.** `KNOWN` went from 135 cases to 37: build 1 (torus with boxB), loops 20, loosespan 9,
piece 1, uvundecided 6. Seven ignored per-cause tests are removed on purpose, because their
cases now run in the live sweeps: `known_wrong_points`, `known_seeds`, `known_classify`,
`known_contract_nobox`, `known_contract_undecided`, `known_far_contract_nobox` and
`known_far_contract_undecided`. Each asserted that its cause's cases pass. A new unit test,
`a_pcurve_that_encloses_only_in_pieces_is_boxed` (scx-brep), builds a cylinder band between two
`OnChart` rings. It asserts first that a quarter ring does not enclose, then that the band is
boxed and its sides are decided.

**Choices, for and against.**
- Halve only the parts that do not enclose, rather than raise the part count for every curve.
  For: a face whose parts all enclose does exactly the work it did before. Against: the depth
  cap (6) is a choice, and a pcurve that still does not enclose leaves the face unboxed. That is
  reported now, not silent.
- Guard in both bodyq and the Boolean. For: bodyq must never call an undecided body outside,
  and the Boolean must not return a body its own queries cannot answer for. Against: two
  places say the same thing; the bodyq one is the contract and the Boolean one is a refusal.
- Skip collapsed edges in classify's joins, rather than join through the pole's neighbours.
  For: a point is not a side. Against: a component bounded only through a pole now gets its
  class from its own seed. That is the meaning, but it is one more seed.
- Keep a pole's use once in splice, rather than drop both. For: `exact_loops` needs the edge
  where the walk crosses the pole. Against: it is a second special case in the twin walk.

**Added work.** Counted with throwaway atomic counters, not committed, over the algebra suite (one process, 15 live tests). Boundary parts: 229,038 enclosed. 269 (0.12%) did not enclose whole and were halved, adding 280 pieces; most were halved once. Before the fix each of these left its face unboxed, so the cost was a wrong or refused answer rather than time. Mass strips: 53,266 enclosed, 264 (0.5%) needed halving; before, each of those was `NoBox`. A part or strip that encloses whole does the same single enclosure as before. The classify skip is one match per edge. The build guard reads the body's cached box. The algebra suite runs in 20.7 s with one test thread in a debug build.

**Not chased (left in `KNOWN`).**
- loops (20): imprint's `Defect(Loops)` on X op (X op Y), where both operands share a
  cylinder, cone, sphere or torus surface: coincident faces, a separate cause.
- loosespan (9) and uvundecided (6).
- piece (1).
- build (1): torus against a box's union with it.

The causes and counts in §13.6 and the BO10 row are BO10's, and this section supersedes them.

### 13.42 BO11 as built (11-28)

`scx_boolean::boolean_all(first, rest, op, cx)` in `scx-boolean/src/nary.rs` (about 100 lines
over `boolean`).

**Shape.**
- Union and intersection fold all operands as a balanced tree: split at `len.div_ceil(2)` (the
  left half the larger when odd), fold left, then right, then combine. Five operands run
  `((0 1) 2) (3 4)`. Order is fixed, so the same operands give the same body and work.
- Subtraction is `first` less the balanced union of `rest`, in one final step.
- No `rest` is no Boolean: the body is `first` re-finished (`edit().finish`), empty `Changes`,
  work 0.
- Budget is the whole fold's: each step gets the limit less the work so far, and `Exhausted`
  reports the fold's limit. `Report.work` is the sum of the steps' work, in fold order.
- Operands of another resolution are refused up front as `OtherDocument` named by place in
  the call (`first` 0, `rest[i]` i + 1), not as a step's operand 0 or 1.

**Tests (13, `tests/nary.rs`).** Ported from `union_all`: two disjoint blocks (2), two
overlapping (3), a five-block half-overlap chain (3), a single body (unchanged, work 0). New:
the three Booleans of two operands equal `boolean` (work and faces); three disjoint cylinders
(6 pi, 9 faces); a plate less two bores (32 - 2 pi, 8 faces); three overlapping cubes
subtract (875), intersect (27) and unite (3 x 1000 - 125 - 27 - 512 + 27 = 2363 by inclusion-exclusion); four
blocks in all 24 orders (volume 2.2, 6 faces each); determinism; work equal to the steps
summed by hand for union and for subtraction; a budget of the total passes and total - 1
fails with `Exhausted { limit: total - 1 }` though each step alone fits; the other-document
refusal by place. Every result also passes `scx_check::contract`.

**Choices, for and against.**
- Subtract as first less one union of the tools, rather than first less each tool in turn.
  For: matches 75's "balanced fold", the tools' union is shared by none of the steps that
  touch `first`, and it is one cut of `first`. Against: unioning tools can fail or cost where
  a sequence of cuts would not (tools sharing a coincident face), and the union's work is
  spent before `first` is read. If a case shows this, BO12's selection replaces it anyway.
- Changes are the final step's only. For: no composition of `Changes` exists yet (RP8 plans
  one); inventing it here would be a second implementation. Against: the lineage names the
  final step's left operand, an intermediate body, not the caller's operands; a caller that
  needs lineage across all operands waits for BO12. Documented on the entry.
- Pass the whole budget down as a remainder, rather than a fresh budget per step. For: a
  caller's limit bounds the call. Against: a step's `Exhausted` is the fold's, so a caller
  cannot tell which step ran out.
- The pin's pairing carries an odd operand across a level; the half-split gives the same tree
  on powers of two and a larger left half otherwise. The pin's order is not the contract.
- No `Skipped` items and no warnings: `boolean` makes none, so the report is `Report::empty`.

**Added work.** None on existing paths: `boolean` is untouched. A fold of n operands runs n - 1
`boolean` steps; the intermediates' faces are what the later steps read (the cost BB1 will
measure against BO12's merge). Four blocks: three steps, summed work equal to the hand sum.

### 13.44 BO12 as built (11-28)

`scx_boolean::merge(operands, cx) -> Merged`, `Merged::select(rule, cx)`, `Merged::cells(cx)`
in `scx-boolean/src/merge.rs`; `Changes::then` in `scx-brep/src/changes/then.rs`. `boolean`
(through `combine`) is `merge(&[a, b])` then the selection `Rule::of(op)`.

**Shape.**
- **Cells by a fold.** `merge` folds the operands a tool at a time. The merge of operands
  `0..k` is a *walls body*: the selection `WALLS` (every cell in some operand solid, every
  face between two solid cells of different membership kept, `Faces::Walls`), so each cell
  is its own region and each region carries its cell's `Membership`. Stages 1 to 6 of that
  body against operand `k` cut every cell in two. A piece of the walls body lies between its
  two regions' cells, with bit `k` added on both sides (the piece is in `k`), neither (out)
  or the side `k`'s material faces (`On`); a piece of `k` lies in one region of the walls
  body, bit `k` added on its material side (`cells::Labels::sides`). The pick is the one of
  two operands generalised: sides of different solidity are a boundary (material on the
  solid side), sides of equal solidity stay only if the rule's `Faces` asks
  (`cells::pick`). For two plain operands this is exactly the old pick (checked case by case:
  `In`, `Out`, `On{same}`, `On{opposite}` for each side), so `boolean` is unchanged.
- **Lazy.** The last operand's stages 1 to 6 are kept unbuilt in `Merged` (`Meet`: the
  imprint, the classes and the touches). Each `select` builds from a copy of them;
  `boolean` hands the merge over (`into_select`) and copies nothing. `Merged::cells` is the
  walls selection with each region's membership.
- **Work.** One budget covers the merge (all its steps). A selection opens a fresh budget,
  charges the merge's work first, then its own build: its report counts both. For two
  operands the charges are the ones `boolean` made before, in the same order, so the work
  units are identical (measured below).
- **Lineage over every operand.** Each fold step's `Changes` are composed with the fold's so
  far by `Changes::then` (scx-brep): what one step makes and the next removes is in neither;
  a later origin naming an earlier step's new entity stands for that entity's origins, and
  one naming a merge survivor for it and what it took in; the step's operand 1 is renumbered
  to the fold's operand `k`; splits are re-derived from the composed origins and ordered by
  the same piece keys as within one edit. A selection's changes are against operand 0,
  operand `k`'s entities named as operand `k`.
- **Refusals.** `NoOperands` (empty list) and `TooManyOperands { count }` (over 64, the bits a
  `Membership` holds). `OtherDocument` names the operand by its place, before any step. An
  error while operand `k` is merged names operand `k` for the tool's entities and operand 0
  for the fold body's (`BooleanError::at_step`).
- **One operand.** `merge(&[a])` merges `a` against an empty body, so `select` and `cells`
  work uniformly (its union is `a`).

**Geometry alone (the proof).** (1) A cell's membership is the set of operands whose material
holds its points: each step decides bit `k` of a piece from the piece's class against `k`
(in, out, on), and of a region from where its pieces lie, never from `k`'s place in the list,
and the bits from earlier steps are carried by region, which is a set of points. So the
memberships of the final cells are a function of the point sets, and any order of the operands
gives the same cells with the same memberships once the bits are renumbered. (2) The radial
order of the faces about an edge is the cyclic order of their fins' angles about the edge's
tangent (`pinch`), which is a property of the faces' geometry at the edge; which fin the sort
starts from, and so which operand contributed it, rotates the cycle and does not reorder it.
(3) The ids differ by order (the fold names entities in the order it makes them), so the
claim is up to ids. The test `four_boxes_make_the_same_cells_and_radial_orders_in_every_order`
checks both: across all 24 orders of four boxes it compares the multiset of cell memberships
(renumbered to the input boxes) and, for every straight edge with three or more fins, the
cyclic ring of cells met on a small circle round the edge's midpoint (taken by point
classification, independent of the build's own radial sort). The build also checks it
internally: `region_cells` refuses (`Defect(Build)`) when two faces bounding one region
disagree on its membership, which is what a wrong radial order would produce.

**Tests.**
- `tests/merge.rs` (8, all new):
  - three boxes in general position, in all 6 orders: each of the 7 cells, selected alone
    (`Rule` solid on that membership), has its closed-form volume;
  - boxes sharing planes (coincident faces between operands): the same;
  - four boxes in all 24 orders: every nonempty cell present, the same count of regions per
    membership (renumbered to the input) and the same cyclic ring of cells about every edge of three or more fins (the proof
    above);
  - the union of four boxes in general position (volume by inclusion-exclusion over the 15
    intersections) and of coaxial collars (pi r^2 10), in every order;
  - two blocks with a collar between them, overlapping (2) and as a ring, in all 24 orders
    of the four operands (432 + pi r^2 8);
  - `boolean` equals `merge(&[a, b])` then `select(&Rule::of(op))` for three tool shapes and
    the three operations: equal changes, work, faces and volume;
  - one operand: its union is it (volume 8); an empty list is `NoOperands` and 65
    operands `TooManyOperands { count: 65 }`;
  - a selection's work is at least the merge's, and its changes name operand 0's faces by
    their own ids and operands 1 and 2's as those operands.
- `scx-brep/src/changes/tests.rs` (2 new, for `Changes::then`): an edit then an empty edit is
  the edit; what one edit makes and the next removes is in neither, the next's new face
  derived from it names the first body's face, and that face's split is re-derived.
- No test removed. The existing `boolean` suites (algebra, given, horn, mass_memo, recipes,
  section, the unit tests) pass unchanged.

**Measured (throwaway counters, not committed).** Two operands: every Boolean of the
scx-boolean suites before (main at the branch point) and after, by `Report.work`: algebra
2681 Booleans, 1 918 233 units both; recipes 258, 80 390 both; mass_memo 221, 53 599 both;
given, horn and section equal; the unit tests common to both equal per test. No two-operand
Boolean got slower in work units. Measured before main's BO22 merged; after it, `Meet` carries
stage 4's `FaceFace` (BO22's build reads its sections) in place of a copy of its touches, no
charge added, and the difftest slice passes against its recorded work (no bless).

n operands, `boolean_all`'s fold against `merge` then `select`, same volumes and faces in
every case:

| Case | fold | merge + select |
|---|---|---|
| chain of 2 blocks, union | 622 | 622 |
| chain of 3 | 1 244 | 8 086 |
| chain of 5 | 2 488 | 34 654 |
| chain of 8 | 4 354 | 103 606 |
| three cubes, union / subtract / intersect | 260 / 274 / 242 | 8 513 each |
| plate less two bores | 75 | 17 622 |
| three disjoint cylinders | 6 | 6 |
| 3 x 3 grid of blocks, union | 4 857 | 161 776 |
| plate less four bores | 146 | 89 118 |

The stages are cheap per step (a step of 16 against 6 faces: interfere 244, face-face 720,
imprint 66, classify 22). About 95% of the merge's work is the walls build signing every
shell of every intermediate: `cells::shells` hands `pinch::nest` no known signs, so each
shell's sign is a volume integral (`scx_mass::volume_sign`), 1.6k to 1.9k units a shell. The
fold's intermediates are manifold and never take that path.

**Choices, for and against.**
- A fold a tool at a time, not every operand imprinted on every other at once. For: stages 1
  to 6 are reused as they are (two bodies), the walls body is an ordinary `Brep` with regions,
  and two operands are the old `boolean` exactly. Against: n - 1 builds of intermediate
  bodies, each signing its shells (the cost above); an all-pairs imprint would build once but
  needs a stage 5 over many bodies, which does not exist.
- `Merged` lazy (last stages unbuilt) rather than eager `body`, `changes` and `cells` fields
  as 75 §6 sketched. For: `boolean` builds once, not a walls body and then a selection, so
  its work is unchanged; several selections share one merge. Against: `Merged` borrows the
  operands, and the cells body costs a build when asked (`Merged::cells`).
- `select(&Rule)` rather than a `keep` closure over memberships. For: `Rule` already says both
  which cells are solid and which faces between cells stay (BO25's `Faces`), so one type
  serves `boolean`, the walls body and the non-regularised selections. Against: the n-ary
  intersection needs a closure (`m == all bits`); `Rule::of(Intersect)` is two-operand only.
- Errors at a step name operand `k` for the tool's entities and operand 0 for the fold
  body's, rather than a new error naming the step. For: the caller's own numbering. Against:
  an entity of the walls body is named as operand 0 even when an earlier tool made it.
- A coincidence onto an entity the first edit made is dropped in `Changes::then`. For: it
  names nothing of the first body, which is what the composed changes are against. Against:
  a caller loses that a later operand lay on an earlier one's face; the coincidence of the
  earlier operand with the body is still kept.
- One operand merges against an empty body. For: `select` and `cells` need no special case.
  Against: one stage run against nothing (cheap: three disjoint cylinders, which meet
  nothing either, cost 6 units).
- `boolean_all` stays the fold, not a selection over `merge` (75 §7 said both become
  selections). For: the fold is 5 to 600 times less work on every case measured and its
  bodies are the same. Against: its changes are the last step's only; its documentation now
  points to `merge` + `select` for lineage over every operand. BB1 measures the two again
  once the follow-up below lands.

**Deviations from 75.** `Merged` has no public `body`, `changes` or `cells` fields (lazy,
above); `select` takes a `Rule`; `Merged::cells` returns `Cells { done, regions }`, the walls
body with each region's membership; `boolean_all` not routed through the merge.

**Open.**
- Shell signs in the walls build: the fold knows them (a cell cut by operand `k` gives shells
  whose side is known from the cell's) and the mirrored pairs, so `pinch::nest` could be given
  them and skip the volume integrals. Expected to remove most of the merge's work; then BB1
  decides between the fold and the merge for `boolean_all`.
- Void shells nested in a cell on points (BO25's nesting) are untested beyond the collar ring.
- A helper for the n-ary intersection rule (`Rule::all(n)` or similar), so callers do not
  write the closure.
- Sheet and lamina operands (not solids) are not merge inputs yet; the merge's operands are
  solids, laminas appear only as selected faces.

**Proposed 04 row.** | 11-28 | `merge` is a fold a tool at a time over walls bodies, lazy
until a selection; `boolean` is its two-operand selection with unchanged work; `boolean_all`
stays a balanced fold until the walls build stops signing shells by volume | (coordinator) |
75 §13.44: the fold is 5-600 times cheaper today; the merge gives lineage over every operand |

### 13.45 MK12b as built (11-28)

`scx_make::{blend_edges, fillet_sheets, fillet_crossing, Fillet, SectionBlendDefinition, point_frames, open_section_turns, section_frames, section_frames_outward}` and their types live in `crates/scx-make/src/sheet_blend/` (one module tree; `blend.rs` from MK12 is unchanged). scx-make gains the `scx-boolean` dependency, which layers.txt allows. It reuses MK12's `section_blend`, MK10c's `span_bound`, BO13b's `imprint_curves` and MK15's `face`. Nothing on an existing path changed.

API:
- `SectionBlendDefinition::new(sections, [EndOrder; 2], crown) -> Result<(SectionBlendDefinition, Blended), SheetBlendError>` (this also covers the pin's `section_blend_surface`), with `sections()`, `orders()`, `crown()`, `motions()`, `transformed(Affine)`, `rebuild()` and `recertify(&NurbsSurface<3>) -> Result<bool, _>`.
- `point_frames(&[Point3], leave, stations)`, `open_section_turns(&[[Point3; 2]], &Document) -> Result<Vec<bool>, _>`, `section_frames(body, chain, leave, min_in_plane, stations)` and `section_frames_outward(body, chain, toward, stations)` give `Vec<SectionFrame>` for `section_blend`.
- `blend_edges(BlendSide, BlendSide, stations, crown, &Document, &mut Budget, &Stop) -> Result<EdgeBlend, _>`. `BlendSide { body, edge, order }`. `EdgeBlend { made: Made<FaceId>, definition, through, seams: [Seam; 2] }`. `Seam { edge, gap: SeamGap::{Proved(Length), Unproved}, angle_at_stations }`.
- `Fillet::between(a, b, FilletSection::{Radius, Chord, Curvature}(Length), &Document) -> Result<Fillet, _>`. `Fillet { made, round: Round::{Cylinder, Torus, Sphere}, radius, setback, contacts: [Contact { curve, interval }; 2] }`.
- `fillet_sheets(a, b, section, &mut Cx) -> Result<FilletSheets { fillet, sheets: [Brep; 2] }, _>`.
- `fillet_crossing(a, b, [SheetSide::{Front, Back}; 2], section, &mut Cx) -> Result<FilletCrossing { parts: [Brep; 2], fillet: FilletSheets }, _>`.
- Errors: `SheetBlendError::{Refused(SheetBlendRefusal), Unsupported(SheetBlendUnsupported), Blend, Make, Boolean, Surface, Motion, Defect}`, with `kind()` and `name()`.
  - `SheetBlendRefusal` has 16 cases, among them `NoSharedEdge`, `SharedEdges`, `Angle`, `NoCrossing`, `Setback` and `OtherDocument`.
  - `SheetBlendUnsupported` names what is missing: `NurbsSheet` (SM9), `RollingBall`, `Curvature`, `SpindleTorus`, `CurvedImprint`, `ClosedSection` and `ClosedCorner`.

Decisions.
- **The definition keeps motions as affine maps on the rebuilt surface.** Motions are not pushed into the frames.
  - For: a non-uniform scale does not map a curvature vector to the mapped curve's, so frames could not carry it exactly. The map of the control points is exact.
  - Against: a long motion history is replayed at each rebuild. The pin folded motions into its stored frames, so a rigid motion cost nothing at rebuild.
  - `recertify` is bit equality with the rebuild in any of the 8 orientations of the parameter square, because a face may hold its surface turned and the turns are exact. It does not accept a surface that differs by rounding: a rebuild that is not bit-identical is a different surface.
- **`section_blend_surface` is folded into `SectionBlendDefinition::new`.** It returns the surface and its record together, so no surface is made without the record that rebuilds it. Against: a caller who wants only the surface uses `section_blend` (MK12) directly, which is still there.
- **Frames come from the pcurve's uv on the support face.** There is no station cap. `open_section_turns` judges a closed section by the document's resolution (R3) and refuses it as `ClosedSection` instead of guessing a seam.
- **`blend_edges` is a one-face sheet on the whole blend surface.** Its four edges are the surface's exact iso curves, with line pcurves written by hand, because `Draft::exact_loops` has no NURBS pcurve.
  - Each seam's gap is *proved*: `line_bound` of the surface's `u = 0` or `u = 1` side, that line alone, against the edge's exact NURBS form (a line's degree-1 form, a circle's rational quadratic arcs, or the restricted NURBS).
  - Ellipses and the other conics have no exact form here and are `SeamGap::Unproved`. That is a typed answer, not a sampled distance.
  - The tangent-plane angle across a seam is only *measured at the stations* (`angle_at_stations`), not proved. A bound needs the Bernstein form of the cross derivative, which MK12 also did not certify (13.38).
  - For: an honest certificate for the position and an honest label on the tangent. Against: a G1 caller gets no proved angle.
  - Between two closed edges the sheet is one band all the way round, with two closed rims and one seam (issue 911). The second rim's start comes from `ChainLine::nearest_start`, which `scx-surfacing`'s bridge had and now shares. Its way round is the one the sections carry over from the first rim: the bridge's rule by the rims' planes (`rings_run_against`) says the wrong way past a right angle, and the band crossed itself from 101.5 degrees on. A closed edge with an open one stays `ClosedSection`; a closed edge with a corner at its vertex is `ClosedCorner`, because the periodic cubic through the stations would round the corner off. Fewer than four stations round a closed edge are `RingStations`: three, the last the first again, lie on one line. The two ways round are weighed alike, each station's doubt bounded (the area swept, as a rim moves by the resolution, by the 17 of the section's directions that are read and the least turns between them, all of it where a direction is hardly there), so that one where the rims all but meet does not outvote the rest, and over every face beside an edge that leads as well as the best; where neither the sections nor the distances tell the ways apart (a hole in an upright plate over the middle of a tube) the band is refused as `BothWays`, and where two faces beside an edge lead as well to the other as `BothFaces`. One grant pays for the pairing, the frames, the sheet and the seams, and the stop is polled with every charge.
  - A band's gap is proved from station to station: one bound over a whole closed curve starts from a chord of no length and says nothing. Each bound reads the rim's and the band's spans along its own run alone, at most 64 of the rim's at once, paid for first.
- **Fillets are exact rounds and never a sampled rolling ball.**
  - Two planes along a line give a cylinder.
  - Two surfaces of revolution about a circle edge's axis give a torus, or a sphere when the centre is on the axis. Each face along the edge may be a plane square to the axis, or a cylinder, cone, torus or sphere about it, all within the resolution.
  - Everything else is `Unsupported(RollingBall)`, which names scx-blend's ball as the missing piece. A spindle torus (centre across the axis) is `Unsupported(SpindleTorus)`, and the curvature section is `Unsupported(Curvature)`, which waits on a G2 section generator.
  - A NURBS sheet is `Unsupported(NurbsSheet)`, naming SM9, with no fallback.
  - For: every round has a closed-form area, contact and normal, and the tests hold them to 1e-8 to 1e-12. Against: a large part of the pin's reach (two NURBS sheets) is refused until SM9 and the ball exist.
- **The round is its own body, not stitched to the cut sheets.** `Fillet::between` gives the round without trimming. A torus round between a cylinder and a plane is therefore usable even though trimming the cylinder is `Unsupported(CurvedImprint)`: BO13b imprints on planes only.
  - For: the parts are exact and checkable separately, and stitching is a step-6 sewing job (shared vertices within resolution). Against: the caller must sew the parts to get one sheet.
- **Trimming is an imprint followed by face removal, not BO14's section.** `fillet_sheets` imprints each contact (a whole line, or a circle whole or over its interval) and removes the regions that lie between the edge and the contact. A contact that leaves no strip, or nothing to keep, is `Refused(Setback)`.
  - For: it is exact on lines and circles and needs no half-space solid. Against: it only works on planes, while a section by the round's surface would generalise once BO14 handles curved surfaces.
- **The shared edge must coincide end to end** (ends and middle within the resolution, both lines or both circles). Partial overlap is `NoSharedEdge` and more than one coincident pair is `SharedEdges`. Neither case is guessed.
  - Against: two sheets whose edges overlap over part of their length must be split first.
  - In `fillet_crossing` the two sheets are cut along the planes' line and must cross over the same span. Otherwise the cut edges differ, and the result is `NoSharedEdge`.
- **The `Angle` refusal tests the angle at the round's size.** The sheets are folded onto each other or continuing flat when `r * theta` or `r * (pi - theta)` is within the resolution: the round would be thinner than the document can tell apart (R3).
- **`fillet_crossing` takes one-face plane sheets.** A curved one is `CurvedImprint` and a NURBS one is `NurbsSheet`. Each sheet is cut by the other's plane on its kept side, and `fillet_sheets` then runs on the two quarters.
- **Deviation from §7's table.** The row says `scx_make::blend` on SSI. The fillets use closed forms instead of an SSI trace, because every supported pair has a closed-form contact. The module is `sheet_blend`, so MK10 and MK6 can work in `blend.rs`'s neighbours without conflicts. BO14 is not used (see the trimming decision).

Work (release, a throwaway timer in the test module, since removed; mean of 50):

| call | time |
|---|---|
| `blend_edges`, 5 stations, G0 / G2 | 88 us / 80 us |
| `blend_edges`, 33 stations, G0 / G2 | 537 us / 700 us |
| `Fillet::between` (right corner, cylinder) | 7.5 us |
| `fillet_sheets` (the same, two imprints and trims) | 69 us |
| `fillet_crossing` (two cuts and the fillet) | 128 us |
| for scale: `scx_mass::area` of one plane sheet | 3.5 us |

Existing paths are unchanged (new modules only), so no work is added to them.

Tests (`crates/scx-make/src/sheet_blend/tests.rs`, 15, all closed forms; none removed):
- A right corner gives the quarter cylinder (area `25 pi` at r 5 over 10, the contacts on each plane, normals square to the sheets). A chord of `5 root 2` gives r 5. An open corner of 120 degrees spans `pi - theta`, with every round corner on a contact line.
- `fillet_sheets` cuts both sheets back to the contacts (150 each).
- A ring on a tube gives the torus quarter (area `2 pi * 5 * (15 pi / 2 - 5)`, with the contact circles), and trimming the cylinder is `CurvedImprint`.
- Crossing planes give the quadrant chosen: parts of 200, sheets of 140, round `(pi/2) * 3 * 20`, and `Back` turning the round to the other side.
- The refusals by type and their names.
- The G0 step blend is the flat strip: area `50 root 2`, in the plane `x - z = 10`, both seams `Proved` within the resolution, angle `pi/4` at the stations, 1 face and 4 edges.
- G1 leaves each sheet flat, plain and with the second sheet's edge turned. G2 holds them too.
- Too few stations and an edge with no face are refused.
- The definition rebuilds bit for bit, recertifies in a turned orientation, and follows a motion.
- Even `point_frames`, `open_section_turns` end to nearer end, and `section_frames_outward` square to the edge.

### 13.41 RY1 as built (11-28)

`intersect_curve` (and `curve_on_surface`) now answer a NURBS curve against a plane, cylinder,
cone, sphere or torus (77 §6.3 RY1). A NURBS curve against a NURBS surface stays
`SurfaceError::NurbsIntersection`. The new module is `scx-surface/src/intersect/nurbs_curve.rs`,
and the parent's `Path::of` dispatch gains one arm.

- **Per span.** Each Bézier span, in homogeneous form and in the kind's own frame, is substituted
  into the implicit form as a `Bounded` Bernstein polynomial with a rounding bound. The degrees are
  `p` for a plane's height, `2p` for a cylinder, cone or sphere, and `4p` for a torus. The roots
  are isolated with `bernstein_roots`, and each one is polished by three Newton steps. The turns
  are the roots of the derivative (`h g' - d h' g` for a rational span). These two isolations make
  up the two budget units a span charges.
- **Contacts.** The span's events (Root, Turn, End, and a Probe at each interior knot) go through
  the parent's `classify`. A hit is therefore typed exactly as an analytic one is, by the same
  `Tangent` and `Crossing` rules.
- **Knots.** A knot is one event, never two: neighbouring spans share the knot's point bit for bit.
  A sign change in the slope across a knot (a kink) is a Turn, so a polyline's V touching a plane
  is one tangent. A crossing at a knot is one crossing.
- **Overlaps.** A span whose polynomial is zero within its bound has its overlap proved by the gap
  certificate (`curve_surface_gap`). A run of such spans is one `Overlap`, clipped by the
  surface's uv box. A closed curve merges its end hits.
- **Undecided.** An uncertified root far from the surface, a flat span the gap cannot prove, or a
  depth-4 sign check that fails returns `SurfaceError::Undecided { t }`, never an empty answer.
  The variant is RY2's (13.32); RY1 widens its doc to NURBS-curve roots.
- **`curve_on_surface` against a plane.** It first takes the control net's height bound,
  `max (|z| + ez)/(h - eh)`, which costs one budget unit. A curve that bound proves in the plane is
  `Proved` without isolation.

Choices:

1. **Undecided rather than empty.** I chose `Undecided` for an uncertified root. For: an empty
   answer is a wrong miss. Against: a caller now has one more error arm, which bodyq, boolean and
   hlr map with `NurbsIntersection`.
2. **Kinks are read from the slopes' end coefficients.** For: this costs nothing extra and matches
   the truth of a polyline V. Against: a span with a zero end slope relies on the turn isolation
   instead. That case is tested with the cubic spline at its knot.
3. **The surface's own uv box clips an overlap run.** This matches the analytic `Overlap` contract.

The hlr fix: `silhouette.rs` `trim`'s face test now reads a foot farther than the face's `near`
as off the face. RY1 made this code reachable. Before RY1, a NURBS rim made the trim `Undecided`.
Now the rim splits the generators, and the NURBS patch's inversion clamps a foot to the patch
edge, which read every point past the edge as `Near`. The test is renamed
`a_rational_cylinder_is_recognised_and_trimmed_by_its_nurbs_rims` and now checks the truth: of
the two generators, the one at about 106.7 degrees runs on the face from `z = 0` to `0.5`, and
the one at about 286.7 degrees lies in the arc's 90 degree gap and is dropped. The old test
asserted that both were `Undecided::NurbsEdge`, which was a stand-in for not knowing.
HL3's outline test `nurbs_rims_and_freeform_faces_are_named_not_sampled` is renamed
`nurbs_rims_are_cut_exactly_and_freeform_faces_named`. The rational sheet's two NURBS rims
are now cut by the silhouette planes, not named `NurbsEdge`. The sheet faces the viewer from
either side, so the cut at about 106.7 degrees merges back. All four edges are whole
stretches, which is the truth. `plane_hits` maps `Undecided` to `NurbsEdge` as it maps
`NurbsIntersection`.
`rays.rs` is untouched; RY3 owns it.

Measured with throwaway counters, counting isolations per call, where an analytic piece counts
2:

| Case | Spans | Isolations | Analytic path |
|---|---|---|---|
| NURBS circle against each of the 5 kinds | 4 | 8 | 4 for the analytic circle, before and after |
| NURBS line | 1 | 2 | 2 for the analytic line, before and after |
| 7-span cubic spline | 7 | 14 | — |
| Quadratic line against a torus (degree 8) | 2 | 4 | — |
| Cubic grazing a cylinder | 1 | 2 | — |

The work is linear in the spans, and the budget charged equals the isolations. The analytic path
is unchanged: the same counts on main and on the branch, for the line and circle against all
five kinds.

Open questions:

- **A NURBS curve against a NURBS surface.** This is deferred, as 77 §6.3 says.
- **Degree-4p spans of high-degree curves.** These have not been measured for root-isolation
  depth. `RootLimits::DEFAULT` is used.

### 13.46 MK17 as built (11-28)

`scx_make::{ruled, RuledSide, Join, Which, RuledError, RuledRefusal, RuledUnsupported}` in `crates/scx-make/src/ruled/` (`mod.rs`, `planar.rs`, `nurbs.rs`, `tests.rs`), and `Draft::reverse_sheet(&Document) -> Result<(), ReverseError>` in `crates/scx-brep/src/draft/reverse.rs` (the pin's `reverse_sheet`). scx-brep gains the dependency `scx-nurbs-surface` (for `ParamAxis`; layers.txt allows it) and `transform.rs` makes `use_image` and `EdgeImage` `pub(super)` so the two edits share one pcurve mapping.

API:
- `ruled(a: &RuledSide, b: &RuledSide, join: Join, doc) -> Result<Made<FaceId>, RuledError>`. A `RuledSide` is a `Curve` and an `Extent1d`. `Join::{Same, Reversed}` replaces the pin's `reversed: bool`; reversed is the pin's meaning (b's end is joined to a's start).
- Errors: `Refused(Interval | Closed | NoArea)`, `Unsupported(Form | MeetingSides)`, `Compatible(NurbsError)`, `Surface`, `Make`, `Defect`. Each has `kind()` and `name()`.
- `Draft::reverse_sheet`: errors `NotSheet { face }`, `NonManifold { edge }` and `Pcurve(TransformError)`.

Decisions.
- **Exact by kind is a predicate made before building.** Both sides lines or circle arcs, every sampled point and each arc's plane within the resolution of one plane (Newell normal of the sampled ring): the face is on that `Plane`, bounded by the region of the two sides and two rulings (`Region::new` and `sheet`). Anything else is the NURBS surface.
  - For: parallel lines are a plane (closed-form area), coplanar arcs are an annular sector or a quarter disc, with analytic edges and no net. Against: the plane's uv is its own, not the ruled map's `(s, t)`; a caller who evaluates by `(s, t)` must use the NURBS case. The plane face is the same point set only when the four sides bound a simple region.
  - If `Region::new` refuses (crossing rulings, a bow tie, overlapping sides) the case falls through to the NURBS surface instead of refusing, because the ruled surface exists there.
- **The NURBS case reuses MK12b's exact forms** (a line's degree 1, a circle's rational quadratic pieces of at most a quarter turn, a NURBS curve restricted). The function is copied, not shared, to keep to my own module. Ellipses, parabolas and hyperbolas are `Unsupported(Form)` (their forms are not written here).
  - The two forms are made compatible by `CompatibleCurves::from_curves` (degree elevation, then the knot union, exact, no knot moved). The net is the two sections as two columns, degree 1 in `t`; the four edges are the surface's own iso curves with the parameter square's line pcurves (the writer `exact_loops` has none on a NURBS surface), as in `sheet_blend`.
  - The pairing is by the compatible forms' parameter. For lines it is the fraction of each range (the pin's `s`). For a circle against another curve it agrees with the angle only at the quarter-turn knots.
  - Where the two sides' weights differ, the homogeneous lerp moves points along their rulings: rulings and both sides are exact, `t` is not linear along them. The test checks the middle lies on the ruling, not at the lerp.
- **Closed sides and meeting sides are refused, not guessed.** A side whose ends are within the resolution is `Closed` (a cylinder or cone has its own constructor). On the NURBS case, sides meeting at an end make a collapsed edge on a NURBS face, which is not written (`MeetingSides`). Lines and arcs in one plane skip a degenerate ruling and so do not hit it.
- **`reverse_sheet` flips the normal and runs the loops the other way.** Each surface is `Surface::reversed(V)` (`S'(u, -v) = S(u, v)`, exact for every kind), the pcurves follow its `UvMap` through the transform's mapping, and each loop's uses are taken in reverse order with senses flipped, so the outer loop stays counter-clockwise about the new front. Edges, vertices, shells and sides are untouched. The pin swaps u and v; `reversed(V)` is exact and exists for the analytic kinds too, but it moves a NURBS face's `v` domain to `[-1, 0]`.
  - A face of a solid (sides in two shells, or a solid region) is `NotSheet`: with its sides kept the solid would be inside out. An edge of more than two fins is `NonManifold`: its radial order depends on the geometry, which this edit does not rewrite.
  - Against: a non-manifold sheet cannot be turned over whole yet (open: rewrite the order, or reverse per component).
  - The pin's second return value, the map of edge indices, is not needed: edges keep their ids.

Tests (13 in `scx-make`, all passing): `two_parallel_lines_are_a_plane_strip` (area `l w`, both joins), `a_trapezoid_between_unequal_parallel_lines` (area `(10 + 6) 5 / 2`), `coplanar_arcs_are_an_annular_sector` (`theta (R^2 - r^2) / 2`, sweeps 1.2 and 4), `a_line_and_an_arc_in_one_plane_are_a_planar_face` (a quarter disc, `pi r^2 / 4`), `a_ruled_surface_has_its_two_curves_as_sides` (the pin's test: a at `t = 0`, b at `t = 1`, straight between, both joins, to 1e-9), `two_skew_lines_are_a_bilinear_patch` (`S = (s, t, s t)` to 1e-12), `an_arc_and_a_line_out_of_its_plane`, `crossing_rulings_are_a_nurbs_patch`, `refusals_name_the_input`, `an_ellipse_side_is_unsupported`, `a_reversed_sheet_has_the_other_normal_and_reversing_twice_gives_it_back` (plane strip and NURBS: same points, normal dot -1, same edges with reversed order and senses, twice is the original surface and loops), `a_cylinder_face_reverses_and_comes_back`, `a_solid_is_not_a_sheet`. The pin's `ruled` test that asserted outcome is ported; its `Error::Argument` for a circle against a line is not (a circle is now a side; a full circle is `Closed`). The pin's `sheet_reverse.rs` tests on the record (edge map, record round trip, used-backward faces) are of the record layer, not ported.

Open: ruled on sides that meet off a plane (collapsed edge on a NURBS face); a ruled surface by `(s, t)` on the planar case; ellipse sides (an exact rational form).

### 13.39 BO22 as built (11-28)

Tangent contact through the Boolean (75 §7 row BO22): the stated-fact tier and the closed-form
tier, with the tracing tier (SM6b) left as a typed `Unsupported` at one hook. This lifts the BO7
limits on tangent pairs. A tangent line or circle that runs from edge to edge on both faces is
now built as an edge of four fins. Every other tangent contact is either built, because the
operation keeps one side or BO25 builds it as a point loop, or refused as `NonManifold`. Before
this, some of them came back with no error and the wrong body.

- **Bend order for tangent fins** (`pinch.rs`, `scx-check` `radial`). Two fins whose directions
  `d` lie within `TIED = 1e-9` rad leave the edge in one direction. They are ordered by bend
  `σ k_n(d)`: the face's normal curvature along `d`, signed by the sense of the use. The fin
  bending further counter-clockwise comes after. Two bends must differ by more than the sum of
  their slacks, each `4 k_max² ρ + 1e-9 max(k_max, |k_n|)`, where `ρ` is the edge's accuracy (or
  the body's resolution where it has none). The first term is the shift a lift within `ρ` of the
  edge makes, doubled for the change of curvature the jet does not bound. Bends that tie agree
  to second order, and those fins are refused as before. Only the wrap-round pair adds `TAU`.
  The check accepts any order whose gaps add up to one turn, so a tie across the wrap passes.
  `scx-check`'s radial test reads the same rule, so a pinched result passes the contract.
- **`Surface::normal_curvature(uv, approach, d) -> Option<NormalBend { along, largest }>`**
  (scx-surface, new; `NormalBend` exported, named apart from VM1's `VolumeMap` `Bend`). It
  works from the shape operator `S = I⁻¹ II`, with the largest principal curvature
  `|tr S / 2| + sqrt(((a − d)/2)² + b c)`, which is stable at umbilics. The textbook `sqrt(H² − K)` lost half its digits on the sphere. Test:
  `normal_curvature_is_the_closed_forms` (a cylinder of r 2, a sphere of r 3 and a torus (5, 1.5)
  at its outer equator, in both senses, to 1e-12).
- **Seam-keeping merge** (`build.rs`). When a merged periodic face's loops would wind round it
  (`exact_loops` gives `Winds`), the merge is retried with its seams kept, so a wall cut along a
  tangent ruling and joined again closes.
- **Closed-form touch** (`scx_ssi::analytic::touch`, dispatched from `quadric.rs`). A sphere of
  radius `rs` with centre `c`, against a cylinder or ring torus whose spine misses `c`: `q` is
  the spine's nearest point to `c` and `d = |c − q|`. The gap is `e = d − (rs + r)` outside and
  `e = r − rs − d` inside. Within the tolerance plus rounding the contact is one point,
  `q + (c − q) r / d`, given as a `Touch`; past it the faces are apart, which is an empty
  answer; anything else stays `General`. The pin calls these pairs `SsiPair`.
- **A tangent contact that ends inside a face** (`build.rs`, new rule). There are two shapes:
  - a `Contact::Tangent` section where the operation keeps both faces and one face's pieces do
    not use the section's edge;
  - a stage-4 lying piece inside the other face (`along` none) whose own edge is kept, with the
    other face kept too, where that face's pieces do not use it. Imprint now records these as
    `Imprint::lying`.

  In both, imprint dropped the edge as a dangling cut, and the result is
  `NonManifold { at: Face(of) }`. Before, this was a **silent lost contact**. A cylinder lying
  on a box's top along a ruling inside the face came back as two lumps that share no edge. So
  did two parallel cylinders offset along their axes, whose ruling is one wall's seam and so
  reaches the other wall as a lying edge, not as a section. The rule sits beside the touch
  handling, and `build` takes `&FaceFace`.
- **Merged pieces stay whole** (`build.rs` `merge`, `whole_shell`). `merge` returns each face
  it absorbed, with the survivor and the operand face it was a piece of. `whole_shell` counts a
  piece by its survivor, so an operand shell cut along a contact and merged back gets its sign
  without measuring. It refuses where a survivor took a face of another operand face.
- **The SM6b hook.** In `faceface.rs`, at `undecided`, a tangent pair with no stated fact and no
  closed form stays `Unsupported(SsiPair)`. The comment there names SM6b (tracing a tangent
  curve) as the tier that answers it.
- **Stated facts: no new `Fact` kind, and no SU6 gap.** I decided this by analysis and then
  tried to break it. BO21's facts state an edge on a face, and isolation judges them through
  `curve_on_surface` (`OnSurface`). A tangent edge stated on a tangent wall is just such a fact,
  and needs no tangency flag: isolation reads where the edge lies, not how the faces meet.
  `given.rs` `an_edge_on_a_tangent_wall_gives_the_same_answer` states l's seam edge on r's wall
  and gets the same union, of volume 80π. With r at 4.001, the same fact is `FalseFact`.
  - Against adopting SU6's gap bound (13.22's note, decision 1: "BO22 can add the gap where
    isolation is ill-conditioned (a double root)"): `curve_on_surface` isolates the roots and
    turns of the surface's implicit equation along the curve in closed form (Bernstein), and
    does not sample it. A curve lying on the surface makes that equation vanish identically, so
    every event is near and the fact is accepted without isolating any root. A double root is a
    curve touching a surface at one point, which a true lies-on fact never is. A false fact
    near a double root is refused, because isolation finds the turn's value above the
    tolerance. A second gate would judge the same fact twice.
  - The adversarial pass looked for a tangent fact that isolation would wrongly accept, one
    within tolerance at some points but not along the edge. It found none.

Tests. All volumes are closed forms, checked to 1e-9 relative. `src/tests/tangent.rs` (new)
runs each case in ∪, −, ∩ and the swapped −:

- a cylinder lying on a box's top: NonManifold, 1000, empty, 24π;
- the same cylinder under the top: 1000, NonManifold, 24π, empty;
- a sphere in a cylinder of its radius: 40π, 40π − 32π/3 with one pinched edge, 32π/3, empty;
- level parallel cylinders: 80π with one pinched edge, 40π, empty, 40π;
- parallel cylinders offset along the axis: NonManifold, 40π, empty, 40π;
- a cylinder of r 2 inside one of r 3: 90π, 66π with one pinched edge, 24π, empty;
- a ball inside a box touching its top: 1000, 1000 − 36π (a cavity meeting the top at a point,
  BO25's point loop), 36π, empty.

Other tests:

- `quadrics.rs` `a_sphere_touches_a_cylinder_or_torus_off_its_axis` checks the touch point and
  the gaps either side.
- `scx-check` `tangent_fins_bending_apart_pass_in_bend_order` covers bends apart, a swap, a tie
  within slack and a tie across the wrap.
- `tests/sliver.rs` ports the pin's `curved_sliver_coincidence` (two pie slices whose arc
  cylinders' axes lie 8.4e-5 apart and coincide over the sliver between the corners). Both
  tests are `#[ignore]`d: this is near-coincidence over a band, which neither tier answers. The
  first case's ∩ gives `Unsupported(Pcurve)`, the second's `Defect(Piece)`. Open below.

Tests removed or changed, on purpose:

- **Removed** from `unsupported.rs`: `cylinder_sphere_off_axis_meets_in_a_quartic_on_the_seam_and_off_it`
  and `torus_sphere_off_axis_meets_in_a_curve_with_no_closed_form`. They proved that the pin's
  pairs were refused as `SsiPair`. The closed form now answers those pairs, and `contacts.rs`'s
  point contacts judge them against the truth.
- **Changed** in `apart.rs`: the two sphere–cylinder tests now state the closed form's answer.
  Gaps of 0.8, 0.3, 1e-3 and 2e-5 give an empty `FaceFace`; gaps of 0 and ±5e-6 give one touch
  at (√2, √2, 5).
- **Changed** in `contacts.rs`: the three sphere point contacts are judged against the truth
  (`ssi: false`).
- **Changed** in `algebra.rs` `KNOWN`: four `loops` cases now pass and are swept:
  absorption-intersection cyl/boxB, cyl/flush and torus/flush, and absorption-union cyl/flush.
  All four failed at the merge base.
- **Changed** in `scx-testkit` `recipe/boolean.rs`: the truth of `seam-cylinder-sphere`,
  `off-seam-cylinder-sphere` and `seam-torus-sphere` goes from `Unsupported(SsiPair)` to built
  and pinched: two lumps touching at one point, 2 regions and 2 shells (genus 1 with the torus).
  The cells are not stated, because the touch lies on a seam. Their volumes stay the closed-form
  sums.
- **Changed** in `scx-testkit` `tests/recipe.rs`: the `boolean_api` count goes from 11 built and
  6 `SsiPair` to 14 and 3, and the three touches move to the built list.
- **Changed** in `t_slice`'s `scx_topology`: a torus face is genus 1 unless a kept edge cuts it.
  It used to need no bounds at all, so the touch's point loop made it genus 0 (chi 4, truth 1).
  A point loop does not cut a torus. `slice_work.txt` gains the three touches' baselines (7, 4
  and 9), written by hand; no other baseline moved.

Measurements (release, throwaway timers, not committed, main box under load):

- `analytic::intersect` for a cylinder of r 2 against a sphere of r 3, over 200k calls. Without
  the touch dispatch every case is `General`: touch 430 ns, crossing 379 ns, apart 369 ns. With
  it: touch 491 ns, now a `Touch`; crossing 410 ns, still `General`; apart 418 ns, now empty.
  That is 30-60 ns more per sphere pair, and it settles the touch and apart pairs that went on
  to `Unsupported(SsiPair)` before.
- Boolean, two parallel cylinders of r 2 and length 10, level and tangent, over 300 runs: ∪
  249 µs, − 153 µs, ∩ 146 µs (the same pair 9 apart: 40, 5, 6 µs). Before BO22 the ∪ was
  `NonManifold` and the others were refused or wrong, so there is no like-for-like before.
  - Merge plus fin ordering take under 1 µs: four `normal_curvature` calls per pinched edge,
    and the ordering runs only on tied directions.
  - The ∪ first took 2.45 ms, 2.3 ms of it in `shells`. The pinched edge leaves two face sets,
    and `whole_shell` could not see that a wall cut along the ruling and merged back was still
    a whole operand shell (the merged pieces were gone), so `pinch::nest` measured both signed
    volumes. `merge` now returns what it absorbed, and `whole_shell` counts a merged piece by
    its survivor, provided that survivor took nothing from another operand face. The sign is
    then the operand's, and the ∪ is 0.25 ms.

Open:

- A tangent line or circle that ends inside a face, with both sides kept, is refused rather than
  built (it would be a dangling edge, a wire, which closure does not keep yet).
- The curved sliver (`tests/sliver.rs`): near-coincident walls over a band need a coincidence
  test bounded over the band, not over the whole circles.
- Tracing (SM6b) for tangent pairs with no closed form, at the `faceface.rs` hook.

### 13.50 MK15b as built (11-28)

`scx_make::face` takes a NURBS surface. Code in `scx-make/src/face_nurbs.rs` (called from
`face`); tests in `tests/face_nurbs.rs` (7) and one in `scx-nurbs-surface`'s `construct_tests`.

- **Iso-curve extraction already existed.** `NurbsSurface::iso(ParamAxis, t)` (knot insertion
  to full multiplicity through `CompatibleCurves`, nothing moved, domain-end rows copied) was
  built with `restrict`; MK15b adds nothing to `scx-nurbs-surface` but a bit-exactness test
  of the domain-end curves. The 75 §7 row ("not built yet") was stale.
- **Bounds.** `Bound::Box` and `Bound::Region` (in uv), as for the analytic kinds. Every
  segment of the boundary must be a line along `u` or `v` (a rectilinear loop: boxes, an L,
  a frame with holes); anything else is `Unsupported::Segment`, to wait on step 5's
  curve-on-surface kind. A box or region past the domain is `Refusal::UvBox`; a coordinate
  within 1e-12 (relative) of a domain end is moved onto it.
- **Edges and pcurves.** Each segment is one edge: `iso(axis, t)` as `Curve::Nurbs` over the
  segment's span of the iso-curve's own parameter (which is `u` or `v`: nothing is
  reparametrised), and its pcurve `Line2` through `(0, v)` or `(u, 0)` over the same interval.
  They agree by construction. The edge and pcurve are written directly (the `ruled` pattern),
  because `Draft::exact_loops` has no closed form on a NURBS surface (`NeedsFit`).
- **Meeting boundaries.** Two vertices within the document's zone (a closed surface's seam
  taken whole, a side collapsed to a point) are `Unsupported::NurbsFace`: they would need
  merged or collapsed edges. A turn less a sliver of a closed NURBS cylinder is made.
  `Unsupported::NurbsFace`'s meaning narrowed to this; unclamped domain ends (no insertion
  reaches them) and procedural surfaces give it too.
- **Measured against truth.** Planar bilinear patch boxes: the quadrilateral of the box's four
  corners (half the diagonals' cross product) to 1e-10; edge ends are the corners and the
  vertices bit for bit. NURBS cylinder (nine-point ring): quarter, half and three-quarter
  at the knots are `pi r h` times the fraction; a half with a rectangular hole (u not on
  a knot, the angle from the surface's own points) and an L to 1e-10; edge points at radius `r`
  within 1e-12. Every face passes `scx_check::check` as class `Sheet`. A `to_nurbs` plane over
  a box is the rectangle.
- **Work before and after.** The analytic paths are untouched (an early return on the
  `Nurbs` arm; the 8 analytic tests pass as before). A NURBS face costs one `iso` per edge: a
  box four knot-insertion passes of the net's lines (two per direction); no counters added.
- **Removed on purpose.** `a_nurbs_surface_is_unsupported_for_now` (`tests/face.rs`): it
  proved a NURBS box was refused with `NurbsFace` until MK15b; the surface now makes a face
  and the refusal is tested on the seam instead.
- Open: a seam or pole on a NURBS face (merged and collapsed edges); iso-curves cached per
  `(axis, t)` when a region shares one.


### 13.47 RP2 as built (11-28)

RP2 lives in `crates/scx-repair/src/heal/ends.rs`, a submodule of RP1's `heal`, with small hooks in `heal.rs`. It extends RP1's heal to NURBS edges in two ways: re-ending a NURBS edge at a cluster's target, and cutting a NURBS edge's empty interior pieces. scx-repair gains the `scx-nurbs` dependency, which layers.txt allows. Lines take the same path as in RP1.

API:
- `Item::Pieces(EmptyPieces)` is new. `EmptyPieces { edge, pieces: Vec<Extent1d> }` is `#[non_exhaustive]` and exported from the crate root.
  - `items()` lists each edge's empty pieces first, then the clusters, in the pin's order: cutting pieces cannot merge vertices, but squeezing can remove the edge.
  - `heal()` takes both kinds. Each item is certified and accepted in turn, as before.
- `HealCause` has two new cases:
  - `PiecesSpread { edge, bound, allowed }` is Refused: the pieces' spreads, added up, exceed the edge's reach.
  - `Cut { edge }` is Unsupported: the cut knots do not make a curve.
- `NeighbourKind` now means "neither a line nor a clamped NURBS curve". `FaceKind` also covers a NURBS edge on a face that is not a plane.

How it works.
- **Interval enclosures.** These come from scx-nurbs's control points and from SU6. RP2 adds no new enclosure.
  - Squeezing a NURBS edge is decided with the convex-hull bound: every point of the curve is within the farthest control point's distance of the target. RP1 already took the smaller of this and the interval de Boor box (`eval_over`).
  - The diameter has an upper bound from the control-point box and a lower bound from the check's 9 samples. The upper bound is what lets the bound be a `Bracket`.
- **Control-point moves.**
  - A NURBS edge at a cluster is first trimmed to its interval (`split`), so that each end is an end control point.
  - The control point at the cluster moves to the target, and its weight is kept. Moving one point by `d` moves the curve by at most `d`, because the rational basis is a partition of unity.
  - The other end comes from the state, so a vertex merged by an earlier item is already in place.
- **Empty pieces.**
  - An empty piece is an interior Bezier piece between two C0 joints (knots of multiplicity `p`) whose control points all lie within the edge's reach of the piece's first point.
  - The cut keeps that first point. It drops the piece's other `p` points, which include the joint after it, removes the `p` copies of the end knot, and moves the later knots down by the piece's length.
  - On a rational curve, every weight after the piece is scaled by `w[first] / w[joint]`. A rational piece whose weights all scale alike keeps its shape, so curves with unequal weights can be cut too. The pin required equal weights.
  - Each cut moves the rest of the curve by at most the piece's spread. The spreads, added up, must stay within the edge's reach.
- **Certified on SU6's gaps, with no GAP_SHARE.** A reshaped edge is accepted only when all of the following hold for the curve as it will be stored:
  - each end is within `re + rv` of its vertex (`vertex_curve_gap`);
  - the diameter's lower bound is above `re`;
  - each use is on a plane;
  - each new pcurve lifts within `min(re, rb)` of the curve (`pcurve_edge_gap`, `Aim::Decide`).

  The new pcurve is the exact projection of the curve: the control points are projected, and the knots and weights are kept. An undecided gap that ran out of budget or was stopped gives `Exhausted` or `Stopped`. Any other undecided gap is `OffFace` with the bound reached.

Decisions.
- **No GAP_SHARE, as in RP1 (§13.15, decision 3).**
  - For: the check gives each gap its own allowance, so a certificate against the check's own question needs no share, and a healed body passes the check by construction.
  - Against: RP2 refuses some edges that the pin heals, namely those with `rb < re / 2`. That is the correct answer by the check.
- **An empty piece is judged by the edge's reach, not the pin's `zone / 10`.**
  - For: the check already treats points within the reach as one point (RP1's coincidence). A tenth of the zone is an arbitrary share, and the summed-spread rule keeps the cut within what the check allows.
  - Against: the pin cuts fewer pieces on edges with a large accuracy. A piece the size of the accuracy that a user drew on purpose is now cut. However, it is a point at that accuracy, so the check cannot tell it from one.
- **Unequal weights are cut by scaling the weights of the tail.**
  - For: the cut is exact: the later pieces keep their shape, which the unit tests check bit for bit before the cut and within the spread after it.
  - Against: the weights after the cut are no longer normalised to the pin's form, so a byte-for-byte comparison with the pin differs for rational curves (truth over pin).
- **The pieces come before the clusters, and an edge already reshaped is not reshaped again.** A cluster on an edge whose pieces were cut re-ends the reshaped curve, so one edge can take both kinds of item (`an_empty_piece_and_a_cluster_on_one_hip`).
- **End pieces are not cut.** Cutting an end piece would move a vertex, which is a cluster's job. Such a piece shrinks the edge's diameter, and if its vertices are within coincidence, RP1's cluster takes it.
- **Deviation: NURBS edges are re-ended on plane faces only.** A NURBS edge on a curved face is `Unsupported(FaceKind)`. The exact pcurve on a cylinder or a NURBS surface needs a uv step that RP2 does not build. The 75 table row leaves this open, and the §13.15 note that "curved neighbours need SU6's gaps (RP2)" is only half done: the gaps are used, but only on planes.

Open questions.
- A use bound that holds a certificate (`PcurveOnSurface`) goes stale when a pcurve is rewritten. This is true of RP1's lines as well. The bound is kept, as in RP1, because the new pcurve is certified within it, but its basis record still names the old curve.
- **scx-mass cannot measure these bodies.** A planar face bounded by NURBS pcurves has no box. The interval jet of a NURBS pcurve is too wide for the boundary's area sign to show: in the cubic case, at 64 parts per use, the derivative is still about 18 wide. So `Face::bounding_box` is `None`, and scx-mass refuses with `NoBox`. The tests therefore measure volume and area on dense polylines of the edge curves, which is exact for the input's straight segments and within `bound / 256^2` once healed. This is a gap in scx-nurbs's `jet_over`, or in scx-brep's area sign, and needs an owner: any body with NURBS edges on planes is affected, not only healed ones.
- When RP3 lands, the NURBS dispatch in `re_end` needs RP3's `collapsed_edge` check, the same as the line dispatch. I expect merge conflicts in `heal()` and `step()`; RP2 mirrors RP3's `step` shape so that the conflicts stay mechanical.

Work (release, a throwaway timer in the test module, since removed; mean of 200, hip roof with ridge `1e-4`):

| body | `items` | `heal` | `check`, for scale |
|---|---|---|---|
| lines (RP1's path) | 4.3 us | 18 us | 125 us |
| cubic hips | 0.8 us | 8.8 ms | 8.5 ms |
| rational hips | 0.8 us | 25.8 ms | 25.7 ms |
| one empty piece, no cluster | 0.8 us | 98 us | 223 us |
| empty piece and cluster on one hip | 0.9 us | 7.1 ms | 6.8 ms |

- For a NURBS hip, heal's time is SU6's `pcurve_edge_gap` on each reshaped use. That is the same lift gap the check itself runs on those uses, so a heal costs about one check.
- On a line body, the added work is one walk over the edges in `items()`, which matches each shape and allocates nothing for a line, plus empty maps in `apply`. The lines row's `items` time is the first row run and includes the warm-up.

Tests (none removed):
- **3 unit tests in `heal/ends.rs`.** An empty piece is cut, with equal and with unequal weights: the domain shortens by the piece's length, the first piece is bit-equal, and the tail is within the spread. A piece past the reach is kept.
- **7 tests in `tests/ends.rs`.** These are hip roofs whose hips are NURBS segments: cubic on uneven knots, and rational with uneven weights.
  - Cubic and rational hips heal to the pyramid in every mode. Each heal is checked for:
    - the check passing;
    - no accuracy growing;
    - counts of 5, 8 and 5;
    - each hip ending at the apex within 1e-12;
    - the volume within area times bound;
    - no items remaining;
    - the same result twice.
  - A NURBS ridge is squeezed by the hull bound.
  - A hip that needs more accuracy is refused as `OffFace` (Refused), and Skip mode skips it.
  - An empty piece is cut: the domain becomes `.8`, 5 points remain, and the check and the volume are unchanged.
  - An empty piece and a cluster on one hip both heal.
  - An empty piece with one unit less than the budget it needs is `Exhausted { item: 0 }`.
- **RP1's 8 tests in `tests/heal.rs` are unchanged and pass.**

### 13.57 MK10 as built (11-28)

`scx_make::loft` and `scx_make::loft_guided` (75 §7, row MK10; MK9's `align`, `align_banded` and `pair`, CN1's `CompatibleCurves`, CN4's `skin`, FT2's `grid_parameters` and MK10c's `span_bound` reused, nothing duplicated).

API:
- `loft(sections, &Loft, doc) -> Result<(Brep, LoftFaces), MakeError>`; `Loft { ends: [LoftEnd; 2] }`, `LoftEnd::{Free, Square { weight }}`.
- `Section::new(frame, segments)`: a closed planar wire of lines and arcs in a frame.
- `LoftFaces { start, end: Option<FaceId>, walls, certificate }`.
- `loft_guided(sections, &Loft, &dyn Guides, tolerance: Accuracy, doc, budget, stop)` gives the same faces with `LoftCertificate { through, wires, spans: Vec<RailSpan>, raised: Vec<Raise> }`.
  - `RailSpan { rail, wires: [usize; 2], nodes: [Node; 2], bound }`.
- `Guides { rails(), nodes(&Wire), station(span, f, skin_row) }` with `RailNode { t, u }`, `Wire { curve, at: WireAt }` and `WireAt::{Section(k), Station { span, f }}`. It is the seam for MK10b: the rails and the stations come from the caller, and the loft only skins and certifies.
- `MAX_WIRES` = 257.
- Errors:
  - `LoftError::{Refused(LoftRefusal), Pair, Unbounded { rail, span }, Exhausted, Stopped, Defect(LoftDefect)}`, under `MakeError::Loft`;
  - `LoftRefusal::{TooFewSections, Open, Degenerate, NotFinite, Weight, NoSide, StepInPlane, Tolerance, Node, Guide}`;
  - `LoftDefect::{Nurbs, Surface, Skin, Fit, Certificate, Matching}`.

Decisions.
- **The rail bound lives in the certificate and in `Raise` records.** Faces have no stored accuracy, so the bound of each span is returned in `RailSpan.bound`. Each wall whose bound is above the resolution is listed as `Raise { Entity::Face, before, after }`. Against: a caller that drops the certificate loses the bound. That is the same contract as MK12's `rail_bound`.
- **The tolerance must be at least the resolution.** A smaller tolerance is `Refused(Tolerance)`, since no stored geometry can be closer than the resolution. Against: a caller that wants a tighter rail must change the document.
- **Every span is recertified each round.** This deviates from 75 §4.4's local re-skin. A skin of degree 2 or more is global, so an added wire moves every span, and keeping the old bounds would be wrong. Against: the work grows with the rounds. On the bowed rail every span fails in every round anyway, so local recertification would save nothing there; the total is 1 + 2 + ... + 256 = 511 bounds.
- **A station is the middle of its span** in the rail's parameter. Its `v` is the middle of the span's `v`.
- **At the cap the loft raises instead of refusing.** When a span is still unproved at `MAX_WIRES` wires, the loft is returned with its proved bounds raised. `Unbounded { rail, span }` is kept for a span with no finite bound at all. Against: the result is less accurate than asked. The `Raise` says by how much.
- **The square-end side comes from the means of the control points.** The held tangent is `weight * |Q - P| / dv` along the end's normal, on the side of the next section. A step at or below the resolution is `NoSide`, and a step in the end plane is `StepInPlane`.
- **Sections are wound counter-clockwise by signed area**, so winding and facing do not change the solid.
- **An all-circle loft starts at angle 0 of the carried frame.** MK9's pairing has nothing to align there.
- **Walls are cut at quarter turns.** scx-brep's box encloses each edge in 4 parts. The interval enclosure of a whole rational span of more than a quarter turn reaches weight 0 and is infinite, so a face whose edge holds several conic spans has no box, and scx-mass reports `NoBox`. With the cut, the cylinder has 4 walls. Against: more faces than the pin. The real fix is boxes per span in scx-brep (open question).
- **The rail seam is handled by `crossed`**, so a node past the rail's seam pairs with the right span.
- **Plane walls (R5) are deferred.** Every wall is the skinned NURBS, even where the sections are coplanar.
- **No FT1 shared-basis bound.** Skin, with CN4's certificate, is about 2% of a guided loft; `span_bound` is the hot path.

Work (release, main box, throwaway timer):

| case | per loft |
|---|---|
| circles, 3, free | 77.7 us |
| circles, 3, square | 75.3 us |
| squares, 2, square | 44.8 us |
| square to circle | 54.5 us |
| squares, 8, free | 71.1 us |
| guided frustum (1 round, 2 wires, 1 span; skin 2.1 us, certificate 4.3 us) | 50.2 us |
| guided bowed rail to the cap (9 rounds, 257 wires, 511 `span_bound` calls) | 34.8 ms |

- On the bowed rail, skinning takes about 0.78 ms and the certificate about 32 to 34 ms, or about 64 us per `span_bound` (MK10c measured 34 to 70 us).
- Added work on existing paths: none. The loft is new, and `face_records` in `assembly.rs` is a shared helper.

Tests (`scx-make/tests/loft.rs`, 10; the truth is a closed form):
- Stacked circles loft to the cylinder (volume 300π to `1e-9`, 4 walls, 6 faces) with free, square and mixed ends.
- Shifted squares have their closed-form volume and centroids (800; x 7.55, 7 and 9 by Hermite with Gauss-Legendre).
- Centred squares follow their end weights at 5 weight pairs to `1e-8`, and the volume is monotone in the weight.
- A moved loft keeps its volume.
- Unlike sections loft to valid solids: square to circle, and triangle to square.
- Winding and facing do not matter.
- Bad input is refused with its cause.
- Similar sections on a straight rail are the frustum: bound at most `1e-6`, volume 7000/3, and the rail on the skin to `1e-9`.
- On a bowed degree-2 rail at tolerance `1e-3`, the loft reaches `MAX_WIRES`; on every span the bound is at least the rail's signed distance from the wall's plane; walls 0 and 3 are raised.
- A guided tolerance below the resolution is refused.
- Pin ports judged against closed forms: `sweep.rs:1359`, `:1334` and `:1398` (the cylinder, the squares and the frustum), and `loft_rails.rs:147` (the straight rail).
- No test was removed.

Open questions:
- Boxes per conic span in scx-brep, which would allow the walls to be whole and drop the quarter-turn cut.
- Plane walls for coplanar sections (R5).
- Local recertification when a skin is of degree 1, where a span only moves its neighbours.
- A cheaper `span_bound`, since it is 90% or more of a guided loft.

### 13.58 RP5 as built (11-28)

The sew within a gap, `scx_repair::sew`, over a widened `scx_stitch` (ST5's `sew`).

Public API:
- `scx_repair::sew(&Brep, gap: Length, OnItemFailure, &mut Cx) -> Result<Done<SewCause>, RepairError>`.
- `SewCause::{TooFar { edges: [EdgeId; 2], gap: Bracket, allowed: Length }, Ambiguous { edge, partners }, Undecided { edge, with: Entity, gap: Bracket, allowed }}` (non-exhaustive), with `kind()` (`TooFar` is `Refused`, the others `Unsupported`), `name()` and `resize() -> Option<Length>` (the bracket's upper bound when it is past `allowed`: the gap that would sew the pair).
- `RepairCause::{Gap { gap, limit }, Sew(SewCause), Stitch(StitchError)}`, `RepairDefect::Stitch(Box<StitchError>)`.
- In scx-stitch: `sew_within(&Brep, gap: Length, Want, &mut Cx) -> Result<Sewn, StitchError>`; `Sewn::inputs` (each cut or joined result edge and the input edge it is); `Want::Closed` (oriented as a solid when the result closes, sheets otherwise).

How it sews. The stitch runs as at coincidence except that, when a gap is given, an item's reach (vertex identification and the edge join's allowance) is widened to the gap for what lies on an edge with one fin. Two open edges of different pieces with the same ends join when their certified symmetric gap is within the larger reach, keeping one curve (the smallest reach, then the lowest midpoint, as before). The dropped faces are written by ST4a's `Draft::write_pcurves_projecting` (74 §40), with the join's allowance (the larger reach) as `within`: a use whose kept curve lies on the face is exact; otherwise it gets the pcurve of the kept curve's closest-point projection (`pcurve_of_projection`), its bound the certified gap `|S(p(t)) - C(t)|` (`Claim::PcurveOnSurface`, interval, to 1/64 of the zone). The kept edge's accuracy is raised to the largest such gap past its reach, `Measured`, into `report.raised` (once per edge) and an `AccuracyRaised` warning. The sew adds only the widened reach to the stitch; the writer and the raise are main's. Merged vertices are raised `Measured`, as in the plain stitch. The pin's factors (2 x gap, `widest * 1.05`) are not ported (R3): on the box fixture the recorded accuracy is the gap to within the search width (1/64 of the zone).

Items. Every pair the sew leaves, in order of the lowest input edge, one round:
`Ambiguous` and `Undecided` from the stitch's `Left`, and `TooFar`: two open result edges, each the other's nearest by certified symmetric gap (the larger of the two directed `curve_curve_gap`s), the gap past `gap` and within the ratio limit. An open edge with no partner within the limit is a boundary, not an item.

Decisions.
1. **ST4a's projecting writer, not a writer of the sew's own.** The branch first wrote each dropped use alone (a `drop_curve` per use, a period shift to start the use nearest its loop); ST4a landed the same idea for the whole face, keeping the bounds of unchanged uses, and the sew now goes through it. For: one writer of inexact pcurves in the stitch, the exact case first, joins in tolerance add no work. Against: none found; the face is all or nothing, so one use the projection cannot give refuses the join (as before).
2. **The uses carry the certificate (`PcurveOnSurface`); the edge is raised `Measured`.** What is proved is each use's lift against the kept curve, so that is where the certificate sits; the edge's own accuracy is the largest such gap, which it measurably has (ST4a's rule). For: the check reads the use's certificate and passes; no claim is made about the faces' intersection (`CurveToIntersection`, what scx-step records for its face gaps). Against: the edge's record says `Measured` where a certified bound exists one level down; a later rule may lift it, and may unify the two importers' claims.
3. **`Want::Closed`.** For: the repair cannot know before sewing whether the result closes, and `Changes` has no compose to chain an orient after; `Want::Solid` refuses an open result, `Want::Sheets` never orients. Against: a third `Want` that only the sew uses so far.
4. **The gap is capped at the ratio limit** (`MAX_ACCURACY_RATIO` x zone, 0.01 mm at the default zone), not the pin's 1 mm. For: an accuracy at the limit is a finding of the check's, so a larger gap would make a body the check refuses. Against: the app's own test sews 0.05 mm at the default; it now needs a document of zone 1e-4 (the port does that) or two steps.
5. **`TooFar` by mutual nearest.** For: a closed-form, deterministic rule with no sampling; a far pair is named once. Against: O(n²) pairs of open edges (box-pruned to the ratio limit, each a budget charge); a body with many open edges needs a grid, as the vertex identification has.
6. **`on_failure` as in `heal`** (75 §6.5's sketch has none). For: the repair's other entries take it, and RP8's `Skip` across steps needs it. Against: the sketch's signature differs.
7. **Resize is data** (`SewCause::resize`): there is no `Remedy` type yet.
8. **Only the projections `pcurve_of_projection` gives.** Planes, cylinders, spheres and tori (the closed forms); a cone past the tolerance, a NURBS face or a projection with no value refuses through `RepairCause::Stitch` (`Unsupported(Fit)`). For: certified with no fitter; FT3's `fit_within` can widen this later. Against: a NURBS or cone face pair within a gap is not sewn yet.
9. **Same-piece open edges are not joined** (the stitch's rule): a slit inside one piece stays open and is a `TooFar` or a boundary.
10. **Exhausted before any item is `{ item: 0, work: 0 }`.** The stitch's budget is the repair's; no item has been reached.

Tests (`scx-repair/tests/sew.rs`, the app's fixture: the 10 x 20 x 30 box's five lower faces stitched into an open box, the lid lifted by `delta`, gathered into one body; zone 1e-4 mm):
- the fixture has 16 edges, 8 of them open;
- `delta` 0.05, 0.01 and 0.002 sew (gap 0.08, 0.08, 0.005) to 6 faces, 12 edges, 8 vertices, no open edge, one solid region, `|V - 6000| <= area x delta`, the check clean (`Scope::Import`), the resolution kept; exactly four edges raised, each `Measured` to `[delta, delta + 1e-3 gap + zone]`, its use on the lid certified `PcurveOnSurface` to the same bound, and no other edge past the zone (the app's "only the four sewn edges carry the gap");
- `delta` 0.05 past gap 0.01: four `TooFar` in `Skip` (brackets holding `delta`, width within the search's, in edge order, `resize` past the gap and sewing at it), the first as `Stop`'s cause, all four as `Collect`'s items (the app's "a gap wider than asked for is not sewn");
- a closed block is returned as it is; gaps 0, -1, the limit, 2, NaN and infinity are `Gap`; another document's body is `OtherDocument`; the sew is deterministic; a set stop is `Cancelled`.

The app's other `repair.rs` tests are RP6's (holes) and RP8's (the "nothing to repair" refusal and the check-fails case: the steps list decides what an empty repair is).

Measured (`report.work` and throwaway timers, release, server build machine):
- The plain stitch and sew are unchanged: work of `stitch` and `sew` (`Want::Solid`) on exploded block (1 and 3), cylinder (3), sphere (4) and cavity (1) is 1,609, 14,617, 9,131, 28,027 and 3,226 on main and on this branch, each the same for stitch and sew. The gap path runs only when a gap is given.
- The box fixture (8 open edges, 0.05 mm gap): the plain sew at coincidence spends 65 and joins nothing; the sew within 0.08 spends 1,361 (0.44 ms), the four dropped-use bounds most of it; past the gap (0.01) it spends 693 with the `TooFar` search (0.73 ms, 28 pairs); a closed block spends 0 (2 us).

Open questions:
- A grid for `TooFar`'s candidates when a body has many open edges.
- Whether `fit_within` should write the dropped pcurve where no closed form exists (NURBS faces).
- Whether two open edges of one piece within the gap (a slit) should be sewn.
- Whether scx-step and the sew should record a face gap under one claim.

### 13.60 DF1 as built (11-28)

`scx_deform::deform(&Brep, &VolumeMap, &mut Cx) -> Result<Done<NoItems>, DeformError>` on VM1's maps (§13.31) and VM2's curve rules (§13.37). Topology, ids, senses and fins are kept; nothing is stitched. The public API:
- `scx_deform::{deform, NoItems, DeformError, DeformRefusal, DeformUnsupported, DeformDefect}`.
  - `DeformError::{Refused, Unsupported, Exhausted { limit }, Cancelled, Defect}`, with `kind()` and `name()`.
  - `DeformRefusal::{MeetsAxis, OnCut, OutsideDomain} { face, edge: Option<EdgeId> }`.
  - `DeformUnsupported::{Surface { face }, Curve { face, edge }, Wire { edge }, Loopless { face }, Pcurve { face, cause }}`.
  - `DeformDefect::{Pcurve, Overflow { entity }, Finish}`.
- In `scx_surface`:
  - `VolumeMap::exact_image_curve(&Curve, Extent1d) -> Result<Option<CurveImage>, CurveNot>`: VM2's rules alone, `None` where none applies, no fit tried and no budget spent;
  - one VM2 rule added: the unbend of a circle in a plane holding the axis, off it, is the circle in the plane `v = d theta` at the same parameter (the inverse of the bend's circle in a plane `v = v0`). Without it a bent rod's end circles have no way back, and bend then unbend is not the identity for the rod. `MeetsAxis` where the circle reaches the axis, `OnCut` where its half-plane is the cut;
  - `VolumeMap::stretch(&Extent3d) -> Option<f64>` (in `volume_map/stretch.rs`), a bound on the Jacobian's largest singular value over a box.

Decisions.
- **Edges take VM2's rules only, never its fit.** The brief's "exact closed-form curve images"; a fitted edge would also need a fitted pcurve, which the exact writer refuses, and a fit samples nothing but does cost a search per edge before the refusal. `exact_image_curve` gives the rules without the search. Against: a twisted seam, which VM2 fits within its bound, is refused here (open question 1).
- **An image whose parameter runs backward is reversed.** VM2's `CurveParam::Affine` may have a negative scale (a line along `-v` under the bend; the radial line on the far side under the unbend). The edge keeps its vertices and fins, so the image is `Curve::reversed()` over the negated span, `C'(s) = C(-s)`, and its pcurves are written again.
- **The domain is checked on the boundary edges, not on the face's interior.**
  - The bend's domain (`u > 0`, `|v| <= pi d`) is convex in the coordinates its rules read. Each surface rule that reaches the axis refuses by itself (the bent cylinder needs `u_c > rho`). A loop winding round the unbend's axis crosses its cut.
  - For: no sampling, one test per edge.
  - Against: the argument is per rule, so a new surface rule must keep it (noted in the module docs).
- **`near` is the middle of the first curved edge of the face's outer loop.**
  - For: it is fixed by the face alone and lies on it.
  - Against: a face with no curved edge has no point. Under a bend or unbend that gives `Unsupported(Loopless)`; the twist reads no point.
- **Pcurves are kept only where the face's uv is `Same` and every edge keeps its parameter**, because then `S'(p(t)) = M(C(t)) = C'(t)`. Otherwise `Draft::write_pcurves` writes them again from the new edges, and an `Unsupported` writer cause becomes `Unsupported(Pcurve)`.
  - For: correct by construction.
  - Against: a bent block's four moved faces are written again (about a third of its time, below).
- **Accuracy grows by `stretch` over the entity's box, by `Draft::transform`'s rule.** A certificate becomes `Unproven` and a bound under the resolution stays `None`. A chain's stretch carries its enclosure in the steps' own coordinates while they share a frame.
  - Without that, a world box turned back into a skew frame reached the unbend's axis, and bend-then-unbend as a chain was refused `MeetsAxis`. That was found by the identity test.
  - Against: steps in different frames still pass through a world box, so they can over-refuse near the axis (open question 2).
- **Budget:** one unit per face, edge and vertex, and one per use whose pcurve is written again. The stop flag is polled per face.
- **Refusals name the first face, in id order, whose loop meets the edge.** Wire edges with no rule are `Unsupported(Wire)`.

Truths (`scx-deform/tests/truth.rs`, 9 tests, all with `scx_check::contract` on the result and in a frame off every world axis):
- A block at `u in [8, 12]`, `v in [-6, 6]`, `w in [0, 3]` bent at `d = 10` is the annular sector: volume 144 and area 192 through `scx-mass` to `1e-9`, and every vertex equals `map`.
- A sector past half a turn (5 rad) has volume 40.
- A rod of radius 1 at `u = 10`, bent at `d = 8`, is the torus sector: `10 pi * 1.25` and `2 pi * 10 * 1.25 + 2 pi` (Pappus).
- Bend then unbend is the identity for the block and the rod, as two calls and as a chain. Vertices agree to `1e-12`, and volume and area are equal.
- A coaxial cylinder twisted: its wall's image is itself (`Exact`, `Moved`). The body is refused `Unsupported(Curve)` at its seam, a helix, named by a face that uses it.
- Refusals: through the axis (`MeetsAxis`), past `pi d` (`OutsideDomain`), and across the unbend's cut (`OnCut`). Each names a face of the body and an edge of that face.
- A budget of 5 gives `Exhausted { limit: 5 }`. A set stop gives `Cancelled`.

Rule and stretch tests in `scx-surface`: `a_circle_in_a_plane_holding_the_axis_is_laid_flat_by_the_unbend` (the new rule against the map at 65 points, both normals and senses, the bend taking it back, `MeetsAxis` and `OnCut`), `exact_image_curve_takes_only_the_rules` (`None` where VM2 would fit; the same image as `image_curve` where a rule applies), and `stretch_bounds_the_jacobian` (`volume_map/stretch/tests.rs`: the bound against `push` on a grid, growing near the unbend's axis and `None` on it). DF1's first curve-rule module and its seven tests were replaced by VM2's on the merge (VM2 covers the same rules, and the one it lacked is added above); no test of main's was removed.

Work, throwaway counters and a release timer on the main box (median of 2,000; measured before the move to VM2's rules, which run one rule per edge per step as before):

| case | faces / edges / vertices | surface rules | curve rules | pcurve rewrites | time |
|---|---|---|---|---|---|
| block, bend | 6 / 12 / 8 | 6 | 12 | 4 | 38 us |
| block, bend then unbend chain | 6 / 12 / 8 | 12 | 24 | 4 | 26 us |
| bent block, unbend | 6 / 12 / 8 | 6 | 12 | 4 | 22 us |
| rod, bend | 3 / 3 / 2 | 3 | 3 | 1 | 15 us |
| rod, chain | 3 / 3 / 2 | 6 | 6 | 1 | 13 us |

That is one surface rule per face and one curve rule per edge, for each step of a chain; there are no samples and no fits. The first row includes warm-up. For scale, the contract check on the bent block takes about 0.94 ms. The pin has no body deform to compare against; its 6x6 exactness grid per face (§2) is replaced by one predicate per face.

Deviations from §5.5:
- Faces and edges with no exact image are typed `Unsupported`, not the procedural in-volume kind (PK4, DF2).
- The refusals add `OnCut` and `OutsideDomain` to `MeetsAxis`.
- "A coaxial cylinder twisted is itself" holds for the surface. A body with a seam ruling is refused, because the ruling's image is a helix, which VM2 fits but DF1 does not take.
- The crate depends on `scx-num` and `scx-curve` (to reverse an image) as well as brep and surface.

Open questions:
1. Twisted rulings: take VM2's certified fit (the edge's accuracy grown to the fit's bound, the pcurve then needing a fitted writer), or a helix curve kind. Without one, no testkit body survives a twist.
2. Chains whose steps have different frames get a looser stretch box, and can be refused `MeetsAxis` near the axis when the body is valid. Should the stretch bound move to a per-edge closed form?
3. A face with no curved edge (a whole sphere or torus) under a bend has no `near`. The face's surface could supply one.
4. VM2's bend takes lines along the axis and along `u`, and the unbend lines along the axis and through it; a line in a plane `v = v0` at a slant (a wedge's edge) has an exact image too (a line, turned), but no rule yet, so such a body is `Unsupported(Curve)`.

### 13.43 BO20 as built (11-28)

`boolean(a, b, op, cx)` returns the closed form when `a` and `b` are the same `&Brep`
(`core::ptr::eq`), with no stage run: union and intersection give `a` again (built from
`a.edit()`, ids kept, `Done.changes` empty), and the difference gives the empty body (every
face, edge, vertex and shell of `a` removed from the draft, so `changes` lists them as
removed; only the outside region stays). `combine`, `boolean_given` and the other entries take
arbitrary rules and facts and are not shortcut. The resolution check still runs first
(`Refused(OtherDocument)`), so the shortcut never answers where the pipeline would refuse.

**Identity versus equality.** 75 §7 says "`ptr::eq`, or equal body ids in one document after
04's id rules". `Brep` carries no body id yet, so only `ptr::eq` is built; the id test is added
when bodies get ids. A clone, a second build and a translated copy are distinct operands and
run the pipeline.

**Tests** (`scx-boolean/tests/same_body.rs`, 4): same body under union and intersection keeps
ids, counts and the closed-form volume (block, cylinder, sphere, torus); same body minus itself
is empty and leaves the operand unchanged; the other-resolution refusal survives; and a clone
and a rebuilt body give the closed-form volume under union and intersection and an empty
difference through the full pipeline (no case was refused or failed).

**Choices, for and against.**
- `ptr::eq`, not structural equality or `Arc::ptr_eq` on the shared cells. For: cheap, no
  false positive; a clone is another operand, as 75 says, and BO10's idempotence tests cover
  the pipeline. Against: a caller holding a clone gets the slow path.
- The empty result is built from `a.edit()` with everything removed, not `Draft::new()`. For:
  `changes` reports the removals and lineage stays consistent with every other result. Against:
  linear in the body's entities (a removal each), nothing next to a pipeline run.
- The shortcut is in `boolean` only. For: the rule is then known to be a plain Boolean.
  Against: `combine(a, a, Rule::of(op))` takes the pipeline.

**Added work.** On the path where `a` and `b` are different, one pointer comparison. The
same-body path does one entity walk of `a` for a difference and none for union or intersection.

### 13.73 DF3 as built (11-28)

The truth suite for deform and the volume maps; tests only, no change to a crate's source. Two files: `scx-surface/tests/volume_exact.rs` (the maps' derivatives against exact arithmetic) and `scx-deform/tests/jacobian.rs` (the deformed bodies against the Jacobian's closed forms). Together with DF1's nine truths (§13.60) and VM1's pin ports (`volume_map/tests.rs`: `pin_simple_truths`, `pin_frame_truths`, `pin_seam_takes_plus_pi`, `jacobian_matches_differences`, `map_then_inverse_is_identity`), they cover the truth row's references.

Decisions.
- **The finite-difference check is exact, not tolerant.** The step is `h = 2^-20`, a power of two, so `p +- h` is exact in rationals. `f(p +- h)` is formed in `scx_testkit::{Rat, Bound}` from certified enclosures of sine, cosine and square root (`Bound`'s Taylor series to 200 bits, plus a short series for the rational remainder of an angle that is not a double), and the angle difference of the unbend from `atan` of `cross / dot` of the two end vectors, again a certified series. The check therefore adds no rounding. What is left between the closed-form `push` and the difference is the difference's truncation `h^2 / 6 f'''`, stated per map and per direction in the test, plus `1e-13` for the closed form's own `f64` rounding. For: a wrong sign, a missing `1 / d` or a swapped column is order one, against a bound near `1e-13`. Against: the third-derivative bounds are by hand (bend: `(u + 1) / d^3` along `v`; twist: `rate^3` times the distance to the axis along `w`; unbend: `6 / r^2`, `24 d / r^3`), so a test written with too loose a bound would pass; `the_exact_difference_is_sharp` checks that the harness rejects a Jacobian off by `1e-3` relatively, by `1e-6` absolutely, or with a column swapped.
- **The local coordinates are exact doubles** (`u, v = theta d, w` chosen as doubles, the frame axis-aligned with a double origin), so the difference's argument is not itself rounded. A skew frame is used where only closed-form comparisons are made (determinants, chain push, deform).
- **The determinant is checked at three levels:** the map's own `jacobian` (`det = u / d` for the bend, `d / r` for the unbend, 1 for the twist, in three frames), a 3-point Gauss quadrature of that determinant over a block (exact: the integrand is linear in `u`), and `scx-mass` over the deformed body. All three equal `(u1^2 - u0^2) / 2d * dv * dw` (the bent block) or Pappus's `pi r^2 L c / d` (the rod).
- **Bend then unbend is stated per vertex:** `64 eps ((|p| + 4) + (pi + 2) d + (|p| + 4) d / u)`, i.e. the angle `v / d` rounds to `eps pi`, is scaled back by `d`, and the local-frame conversion's `eps |p|` is seen at `1 / u`. Volume and area return to `1e-9` (the mass kernel's accuracy).

Truths.

| test | proves |
|---|---|
| `volume_exact::the_bend_jacobian_is_exact_to_the_differences_truncation` | `push`/`jacobian` of the bend equal the exact central difference, every column and component, over 4 neutral distances and 4 points (angles to 3 rad) |
| `volume_exact::the_twist_jacobian_is_exact_to_the_differences_truncation` | the same for the twist, 4 pitches (one left-handed) and 3 points |
| `volume_exact::the_unbend_jacobian_is_exact_to_the_differences_truncation` | the same for the unbend, with the radius and angle from certified square root and `atan` |
| `volume_exact::the_exact_difference_is_sharp` | the harness fails a Jacobian off by `1e-3` relative, `1e-6` absolute or with the columns swapped |
| `volume_exact::the_jacobian_determinant_is_u_over_d_one_and_d_over_r` | `det J` is `u / d`, 1 and `d / r` in the world, pin and skew frames |
| `volume_exact::a_chains_push_is_the_product_of_its_steps_jacobians` | a three-step chain's push is the steps' pushes in order, and bend then unbend pushes every basis vector to itself |
| `jacobian::a_bent_blocks_volume_is_the_integral_of_u_over_d` | six blocks (centred, off-centre, thin, far, wide, 2.5 rad): `scx-mass` of the bent body, the quadrature of `det J`, and the closed form agree; the volume ratio is the centroid's `u / d` |
| `jacobian::a_bent_rods_volume_is_pappus` | four rods: volume `pi r^2 L c / d` and area `2 pi r L c / d + 2 pi r^2` |
| `jacobian::the_unbend_takes_the_volume_back_by_d_over_r` | the unbent sector has the block's volume, and `det J` at its points is `d / r` |
| `jacobian::the_bent_blocks_faces_are_exact_planes_and_coaxial_cylinders` | the four planes hold every vertex of their face to `1e-12` and the two cylinders are about the bend's axis with radii `u0`, `u1` |
| `jacobian::bend_then_unbend_is_the_identity_to_the_stated_bound` | three blocks, as two calls and as a chain: every vertex within the bound above, volume and area to `1e-9` |

Ports of the pin's map tests (truth row): `bend:1567, :1580` (`simple_map_rolls_planes`, `simple_derivatives_match_differences`), `twist:1078, :1089`, `unbend:1488, :1500` are VM1's `pin_*` tests and `jacobian_matches_differences` (central differences at `h = 1e-6`, `1e-6` tolerance); this suite replaces the pin's tolerance by the exact difference. `p1:2660` (`lifts_match_the_chain_rule_of_linear_maps`) and `p1:2918` (`wr45_lift_third_derivative_srf_matches_finite_differences`) test the pin's jet-lift functions for a surface in a volume, which the idiom port does not have (it composes closed forms by `push`); what they prove, the chain rule over compound maps, is `a_chains_push_is_the_product_of_its_steps_jacobians`. `p1:3053` (`wr45_compound_volume_and_srf_in_volume_end_to_end`) needs `SrfInVolume`, which is PK4/DF2's; its compound-map half is the same chain test, its surface half is VM1's `*_images_by_rule` tests. `bend:1775` (`wr59_wide_angle_pseudo_box_contains_image`) is VM1's `pin_wr59_boxes`.

Runtime (release not needed; debug test profile, main box): the six `volume_exact` tests take 0.004 to 0.043 s each; the five `jacobian` tests 0.013 to 0.33 s (the rods, whose areas integrate a torus). Together under 0.7 s of test time. No source changed, so no added work.

Defects found (cases of this suite that deform refuses though the body is valid; each is an `#[ignore]` test with its cause, not a loosened bound):
1. `jacobian::a_thin_block_far_from_the_axis_is_bent`: a block `u in [30, 30.5]`, `w` 0.25 thick, at `d = 7` gives `Unsupported(Curve)`. `made::block` builds each edge's line from its vertices, whose direction leans off the axis by `eps |p| / length`; VM2's `ALIGNED` (16 eps) judges a direction alone, so a short edge far from the origin matches no rule, though its image would be right to `eps |p|`. A body from a STEP file has the same shape. The fix is to judge alignment by the position it moves the far end of the span (`angle * length <= ALIGNED * scale`), a VM2 change.
2. `jacobian::a_small_bent_block_is_unbent`: a thin block at `u = 2`, `d = 0.4`, in the skew frame, bent and unbent (two calls, and as a chain), gives `MeetsAxis` from the stretch bound: the world box of an edge, turned back into the map's frame, reaches the axis. A sector of 2 rad at `u` 3 to 4, `d = 1`, is refused the same way when unbent in a second call (its chain passes). This is §13.60's open question 2 reached with bodies a third the size of DF1's.
Neither is fixed here: both are in VM2's rules or DF1's `stretch` use, not a small change, and neither is a wrong result (each refuses by name). The identity and volume tests use cases clear of both.

Open questions:
1. Take the alignment test in VM2 as a length-weighted position test (defect 1)? It also governs the surface rules' `small(...)` tests and would need the same reading.
2. Per-edge closed-form stretch (defect 2 and §13.60 question 2): a bound from the edge's own curve in the map's frame, not a world box.
3. The `ignore`d tests are the acceptance for 1 and 2: remove the attribute when fixed.
### 13.53 FT7 as built (11-28)

`crates/scx-surface/src/approximate.rs` (77 row FT7; 01 C10). It is a new module with tests in `approximate/tests.rs`. It reuses FT3's `Jet2`, the chord-bound argument and the constants `CLOSE` and `FLOOR_UNITS`, plus CN3's `interpolate_on` and NS4's `partials_over_piece`. No other crate is touched.

Public API (re-exported at the crate root):

- **`SurfaceFn<const D>`**, the source trait:
  - `domain() -> Extent2d`;
  - `breaks(ParamAxis) -> &[f64]`: where the source may not be twice differentiable;
  - `eval<T: Trig>(u, v) -> [T; D]`: one code path for `f64`, `Ivl` and `Jet2`;
  - a provided `partials_over(u: Ivl, v: Ivl) -> SurfaceJet<[Ivl; D], 2>`.

  The default `partials_over` makes two `Jet2` evaluations. Each varies one direction and holds the other as an interval. The `(1, 1)` entry is the whole line and is never read. A procedural kind with a tighter enclosure overrides it; PK2's offset would use research 55's base-partials form.
- **`SurfaceFnF64<const D>`**: `domain` and `eval(f64, f64)`.
- **`approximate(&impl SurfaceFn<D>, &SurfaceAim, &mut Budget, &Stop) -> Result<Approximation<D>, ApproximateError>`**.
- **`approximate_sampled`**, the same for an `f64`-only source. Every bound it returns is `Bound::Unproven { sampled }`.
- **`SurfaceAim { within, degrees: (p, q) }`**.
- **`Approximation { surface: NurbsSurface<D>, cells: Vec<CellBound>, bound, fits, ended: Ended }`**:
  - `cells` lists every cell in u-major order;
  - `CellBound { uv: Extent2d, bound: Bound }`;
  - `Bound::{Certified { bound, method }, Unproven { sampled }}`;
  - `Ended::{Within, Cap, Floor, NoRoom}`.
- **`ApproximateError`**. Its variants are `Aim`, `Degree`, `Domain`, `SourceNotFinite`, `Knots`, `Fit`, `Surface`, `Exhausted`, `Stopped` and `Defect`, each with `kind()`, `name()`, a one-frame Display and `source()`.
- **Named constants**:
  - `MAX_CONTROL_POINTS = 65_536`: the cap over the whole net, 256 x 256;
  - `MAX_PIECES = 64`: boxes per cell in the branch and bound;
  - `SPLIT = 0.5`;
  - `SAMPLE_STEPS = 4`: 5 x 5 samples a cell on the f64 path.

Decisions.

- **The surface is polynomial and clamped, interpolated at the Greville points.** Each net is CN3's tensor interpolation of the source at the Greville abscissae of both knot vectors. Every fit has simple interior knots, and the source's own breaks are not forced into the fit.
  - For: this is one solve per round. Interpolating at the domain corners makes the rounding floor exact (see below), and the knots alone decide the fit.
  - Against: it is a few times off the best fit for its spans, which least squares would get closer to. Least squares, though, would need a sampling density, and a looser aim's fit would then depend on it.
- **The certificate is a branch and bound over uv boxes, research 55's interval Taylor model in tensor form.** On a box, with `g = F - S`, the bound is `|g| <= max |g(corners)| + hu^2/8 sup|g_uu| + hv^2/8 sup|g_vv|`.
  - Why it holds: `g` minus its bilinear interpolant is the linear-interpolation error along `u`, plus the `v` error at the two `u` ends interpolated. Both kernels are sign-definite, so no mixed partial is needed. This is why the default `partials_over` may leave `(1, 1)` whole.
  - The same bound is also taken on `|g|^2`, and so is the direct enclosure; the smallest of the three holds.
  - The fit's partials come from NS4's centred Taylor form, so their excess falls as the cube of the box. This is FT3's lesson.
  - The cell is cut first at the source's breaks. The worst box is then halved in the direction of its larger second-derivative term, and a child is never above its parent. It stops within the aim, within `CLOSE` of the largest `|g|` found at a point, or at `MAX_PIECES`.
  - The method is `Method::Interval`.
- **Several knots a round, per direction: the measured change from FT3.** Each cell's *rank* is the largest bound over its first boxes, which are its break-cut boxes before the branch and bound halves them. The rank does not depend on the aim, and it is at least the cell's certified bound.
  - The rank is split into a `u` share and a `v` share as that box's two second-derivative terms are.
  - A `u` span's rank is the largest `u` share over its column of cells, and a `v` span's rank the largest `v` share over its row.
  - Every span whose rank is at least `SPLIT` times the largest of either direction is halved at its middle.
  - The ranks depend only on the fit, which depends only on the knots. So the fit sequence is the same for every aim, and the aim decides only where the search stops: a looser aim's knots are among a tighter one's. This is tested in every ladder.
  - Against greedy (FT3's one knot a round, `SPLIT = 1`):
    - fits drop from O(spans) to O(log spans);
    - evaluations drop 1.6 to 66 times (counts below);
    - the cost is sometimes more spans than greedy reaches: the torus at 1e-6 has 32 x 57 against greedy's 32 x 32.
  - `SPLIT = 0.25` was measured too. It halves the plane's evaluations at 1e-8, but on the torus it gives more spans at 1e-2 and 1e-8 (4 x 4 against 2 x 4, and 128 x 256 against 128 x 227). 0.5 is kept as the middle.
- **One constant cap per fitter (77 Q6).** The cap is `MAX_CONTROL_POINTS` over the whole net, not a cap per direction. The search stops with `Ended::Cap` and the last fit before the next round would pass it.
- **Two rules for the rounding floor, as in FT3.**
  - The first stops on an aim under half the widest of the source's enclosures at the four domain corners. The fit interpolates there, and `g` is at least as wide as `F`.
  - The second stops when a cell past the aim is within `FLOOR_UNITS` widths of its point enclosures.
  - Either rule gives `Ended::Floor`.
- **The f64-only path runs the same search on the measured values.** The grid, the interpolation and the halving are the same. Each cell's value is the largest `|F - S|` at 5 x 5 samples. Its shares are the second differences across the middle lines, which play the part of `h^2/8 |g''|`. The f64 path has no floor rule, and its bounds are never certified (01 C10).
- **Against 01 C10.**
  - `eval` is bounded by `Trig` (FT3's `CurveFn`), not by `JetScalar`, and returns `D` coordinates.
  - The function returns `Approximation`, not a `(BSplineSurface, Vec<SpanCert>)` pair.
  - The f64 path is its own trait and function, not a flag.
  - The aim is an `f64` in the source's units.
  - `breaks` is new.
- **The budget is charged one unit per source evaluation.** A grid point and a point enclosure each cost one. A box costs two, because the default `partials_over` makes two jets.

Tests (`approximate/tests.rs`, 12). Every certified cell is checked against the truth on a 9 x 9 grid: the f64 same-parameter `|F - S|`, and the closed-form distance from the analytic surface.

- `an_affine_plane_is_one_cell_at_rounding`: one fit and one cell; the bound is under 1e-10.
- `a_curved_plane_is_within_every_aim`, `a_sphere_is_within_every_aim` and `a_torus_is_within_every_aim`:
  - the plane is checked against `|n . (S - o)|`, the sphere (r = 3) against `||S| - r|` and the torus (R = 5, r = 1.5) against the closed-form torus distance;
  - each is run on a ladder of aims from 1e-1 down to 1e-4 (1e-3 for the torus);
  - every result must be `Within` and certified, and each looser aim's knots must be among the tighter's.
- `a_torus_at_degree_two_and_five`.
- `an_f64_source_is_never_certified`: every cell is `Unproven`.
- `a_break_cuts_the_certificate`: the source is `u |u|`, run with and without its break given.
- `hostile_input_is_refused`: covers the aim, the degree, the domain, a source that is not finite, the budget and the stop flag.
- `an_aim_under_the_rounding_is_the_floor`: one fit, `Floor`.
- `the_cap_ends_the_search_with_the_last_fit`: a cap of 100 points.
- `the_default_enclosure_holds_the_partials`: checked against central differences.
- `errors_name_themselves`.

No test was removed.

Counts. Release build on the 24-core build box, single-threaded, cubic in both directions:

- the plane is `Curved` on `[0, 2] x [-1, 1]`, quadratic in `v`, so it has one `v` span;
- the sphere covers `[0, 1.5] x [-0.7, 0.7]`;
- the torus covers `[0, 1.2] x [-1, 2]`.

An evaluation is one point or one box jet. Every row ended `Within`.

| source | aim | spans (u x v) | fits | evaluations | ms | greedy (SPLIT 1): spans, fits, evaluations |
|---|---|---|---|---|---|---|
| plane | 1e-2 | 8 x 1 | 4 | 786 | 7 | 6 x 1, 6, 1,278 |
| plane | 1e-4 | 15 x 1 | 5 | 4,962 | 55 | 15 x 1, 15, 22,308 |
| plane | 1e-6 | 66 x 1 | 9 | 67,202 | 539 | 61 x 1, 61, 694,804 |
| plane | 1e-8 | 516 x 1 | 15 | 672,164 | 5,051 | 479 x 1, 479, 44,563,116 |
| sphere | 1e-2 | 2 x 2 | 2 | 809 | 5 | 2 x 2, 3, 1,597 |
| sphere | 1e-4 | 8 x 8 | 4 | 18,955 | 119 | 8 x 8, 15, 107,233 |
| sphere | 1e-6 | 32 x 32 | 6 | 329,349 | 2,050 | 30 x 32, 61, 6,201,138 |
| sphere | 1e-8 | 128 x 128 | 8 | 8,408,603 | 50,546 | 128 x 128, 255, 538,376,385 |
| torus | 1e-2 | 2 x 4 | 3 | 1,991 | 12 | 2 x 3, 4, 3,919 |
| torus | 1e-4 | 8 x 15 | 6 | 41,948 | 256 | 8 x 16, 23, 273,927 |
| torus | 1e-6 | 32 x 57 | 10 | 890,060 | 5,375 | 32 x 32, 63, 8,304,619 |
| torus | 1e-8 | 128 x 227 | 14 | 14,276,065 | 91,946 | did not finish in about 2 h (over 300 fits) |

At these counts an evaluation costs about 6 to 8 us, and each cell is recertified every round.

Open questions.

- **Time per span (77 §9, for PK2-4).** Re-proving every cell on every fit dominates. At 1e-8, a cell costs about 3 ms over the search.
  - The fit is a global interpolation, so every cell moves each round and none can be kept.
  - A cell that is already within the aim could skip its branch and bound and be bounded once at the end. That would make the search aim-dependent again, which is the FT3 trade.
  - Evaluating the cells in parallel would remove most of the wall time.
- **Spans are slightly above greedy's at some aims** (the torus at 1e-6: 1,824 cells against 1,024). A last round that halves only the cells still past the aim, or a finer `SPLIT` near the stop, could close the gap. It needs measurement against PK2's sources.
- **The default `partials_over` overestimates `F` near poles.** Both `Jet2` passes hold the other variable as an interval. No pole sources were measured; PK kinds that have one should override it.
- **The source's breaks are not knots of the fit.** A C1 source converges only as `h^2` at its break. Making the breaks double knots of the fit is a CN3 question.

### 13.56 RP3 as built (11-28)

**Built.** `crates/scx-repair/src/sliver.rs` and its use in `heal.rs`. The new item is
`Item::Sliver(Sliver { face, keep, gone, reversed })`, last in `items`, after RP2's empty pieces
and the clusters. A sliver whose edge an earlier item squeezed, rebuilt or reshaped (RP2) is
refused `Sliver`. The new
cause is `HealCause::NotCoincident { face, keep, gone, bound: Bracket, allowed: Length }`
(Refused). `HealCause::Sliver` stays, for the slivers that are not collapsed. 13.15's `heal` is
unchanged in signature, modes and budget rules.

**What a sliver is.** It is a face of one loop with two uses of different curve edges between the
same two different vertices, neither vertex in a cluster. The two curves' parameter midpoints must
be within the larger of the two edges' reaches. That is the check's coincidence of two vertices,
asked of the curves.

**How it collapses.** It collapses onto the edge it keeps:
- the face is removed;
- the use of `gone` on the face across moves to `keep`, with its sense flipped when the two run
  opposite ways, and its pcurve is `keep`'s line projected into the plane;
- `gone` is merged into `keep`.

A cluster whose item would leave a loop of two lines, both rebuilt by that item, collapses that
loop within the item, on the rebuilt lines.

**Certified.** A collapse is done only when all of these hold, checked in this order:
- `keep` is left with two uses, and the face across does not already use it (`Sliver`);
- every face across `gone` is a plane (`FaceKind`) and `keep` is a line (`Sliver`);
- the moved pcurve lifts within `min(re_keep, rb_use)` of the line (`OffFace`), certified at both
  ends as in 13.15;
- `keep` and `gone` are within `keep`'s reach of each other both ways (`NotCoincident`). This
  is the one search, so it runs last:
  - two lines run in step differ affinely, so the bound is the larger enclosed end gap;
  - for a line against a curve, the curve's midpoint off the line's carrier is an enclosed floor.
    If the floor is past the reach, the sliver is refused at once, with the bracket
    `[floor, inf)`;
  - otherwise it is `curve_curve_gap` both ways, aimed against the reach.

**Choices, with the case for and against.**

1. **An item needs the midpoint screen.**
   - For: a half-disc or any honest D face of two edges is a face, not a defect. Without the
     screen, `Stop` mode would fail on valid bodies with `NotCoincident`. The pin leaves faces it
     cannot prove and reports them, which for `Stop` amounts to the same as failing.
   - Against: a sliver whose curves meet at the midpoint but split apart elsewhere is an item and
     then refused, not left alone. The certificate, not the screen, decides it. So the screen is
     only a filter, and it can let through a face the certificate then refuses.
2. **Keep a line first, then the larger reach, then the lower id.**
   - For: the face across must take `keep`'s pcurve, and only a line on a plane is certified in
     closed form (13.15's rule 4). With a line kept, the arc's neighbour gets an exact line.
   - Against: when the arc is the truer edge, the body loses the arc's curvature, within the
     line's reach. A sliver of two curves is `Sliver` until RP2's gaps can carry a curve onto a
     plane.
3. **The pin's WouldGrow rule (`tol(gone) <= tol(keep)`) is not ported. The bound is against
   `keep`'s reach.**
   - For: the check asks whether the kept curve stands for the gone one within its own accuracy.
     The gone edge's tolerance plays no part in that. No accuracy grows.
   - Against: a gone edge with a wider tolerance than the kept one is collapsed here when the
     curves are close, where the pin would refuse it. That is correct by the check.
4. **No rounds. A sliver sharing a face or edge with an earlier collapse is refused `Sliver`.**
   - For: one pass stays the fixpoint of `Skip` (13.15 choice 2). A collapse is certified
     against the faces it edits as they stand.
   - Against: the pin would do such a sliver in its next round. Two slivers side by side need two
     heals. This answers 13.15's open question ("RP3 may need rounds back") with no: none of the
     cases needs them.
5. **A later cluster that squeezes or re-ends a collapsed edge is refused `NeighbourKind`.**
   - For: the collapse's certificate holds for the curves it saw.
   - Against: an order-dependent refusal. The items stay in the same order (clusters first) and
     the same answer comes every time.
6. **In-cluster collapse.**
   - For: a chamfer's top pair is the cluster's own doing. Leaving it as `Sliver` (as 13.15 did)
     left a valid-looking chamfered prism unhealed. The two lines are both this item's
     rebuilds, so they are certified over the same parameter.
   - Against: an item now removes a face and an edge it did not list. `Done.changes` names them.
7. **Refuse by a closed-form floor before the search.**
   - For: a search alone refused a D whose sagitta equals the chord's reach in 54,725 units and
     about 170 ms. Proving a gap is too large needs a lower bound, and a sup-inf search reaches one
     slowly. The midpoint's distance from the line's carrier is a floor that costs one unit, and a
     D with a sagitta of three zones is refused in a few units.
   - Against: the refusal's bracket has no finite upper end. A caller who wants the gap itself
     asks `curve_curve_gap`. A sliver whose curves split apart away from the midpoint still goes
     to the search.
8. **The 1e-5 D's input volume is not tested.** `scx_mass::volume` at 1e-9 stops with
   `StepControl` on the plane face whose loop has the 1e-5-sagitta arc. That is an open question
   of the integrator, not of the heal. The healed body's volume is tested.

**Tests.**
- `tests/sliver.rs` (5, plus one unit test of the line bound):
  - A D sliver (sagitta 1e-5, both reaches 1e-4) collapses onto its chord: 10/15/7 to 10/14/6.
    The check is clean, the volume is A²H, the chord keeps two uses, and `reversed` is set.
  - A half-disc (sagitta 0.5) is a face, not an item.
  - A D with a sagitta of three zones, over a chord whose reach is the zone, is `NotCoincident`
    by the floor. Its bracket starts past the allowance and encloses the true gap, `Skip` leaves
    it unchanged, and the refusal costs under 100 units. (An earlier version of this test had the
    sagitta equal to the reach. No certificate splits a gap that sits on the allowance, so it
    was replaced; see the open questions.)
  - The budget is typed at the item and the full budget is exact. The heal is deterministic.
- `tests/heal.rs`:
  - **Removed (on purpose):** `a_chamfer_heals_its_bottom_and_leaves_its_sliver_top`. It proved
    that the top pair failed as `Unsupported(Sliver)` in `Stop`, `Collect` (item 1, round 1) and
    `Skip` (bottom healed, one coincident pair left). That pair now heals.
  - **Its replacements:** `a_chamfer_heals_to_the_prism`, in which every mode gives 8/12/6 at
    A²H; and `a_chamfer_whose_top_cannot_follow_its_faces_fails_in_each_mode`, in which the top
    ring at the zone fails `OffFace` and keeps the Stop/Collect/Skip coverage.
  - **Changed:** `two_clusters_on_one_edge_certify_it_with_both_ends` used to expect two skipped
    items. It now expects a clean `Stop` heal to the prism.
  - **New:** `a_hair_step_box_heals_its_riser_away`, 12/18/8 to 10/15/7, with volume 1000 +
    50·step.

**Measured.** Release builds with throwaway timers, not committed. Each figure is the mean of
2,000 runs, or 50 for the 4,096-gon. Main is the merge base.

| body | `items` main / RP3 | `heal` work main / RP3 | `heal` time main / RP3 |
|---|---|---|---|
| hip roof | 0.70 / 0.78 us | 59 / 59 | 11.5 / 11.5 us |
| one chamfer (Skip) | 1.33 / 1.41 us | 115 (1 skipped) / 127 (whole) | 17.8 / 20.0 us |
| two chamfers (Skip) | 1.65 / 1.81 us | 215 (2 skipped) / 242 (whole) | 30.1 / 32.9 us |
| 4,096-gon prism (no item) | 1,506 / 1,478 us | 20,480 / 20,480 | 2,088 / 2,039 us |

- A body with no sliver does no added work. The sliver scan is in the noise against the cluster
  scan.
- A collapse costs 12 to 14 units, about 2 us, for two lines.
- Rerun after merging main with RP2 and RP5 in, on a loaded machine: every work count above is
  unchanged (59, 127, 242, 20,480; main 59, 115, 215, 20,480). The times were noisy on both
  sides, so the table keeps the quiet run.
- The D collapse (a line against an arc): 99 units, about 190 us, nearly all of it the
  `curve_curve_gap` search. The D refused by the floor: 31 units, 2.6 us. The D on the allowance
  (sagitta equal to reach): 54,725 units, 170 to 206 ms, bounded by the budget.

**Open questions.**
- A gap that sits on the allowance can be neither proved within nor proved beyond, so the search
  runs until it has spent 54,725 units. The budget bounds it, but a cheaper stop would help, such
  as a cap on the search's depth for each item that ends in `NotCoincident` with the bracket it
  reached.
- `scx_mass::volume` gives `StepControl` on a plane face bounded by an arc of 1e-5 sagitta
  (choice 8).
- A sliver of two curves stays `Sliver` until RP2's gaps can carry a curve's pcurve onto a plane
  (choice 2).
- RP5's `sew` and this collapse do not interact. `sew` joins open edges, and a sliver needs a
  closed face of two uses.

### 13.51 MK11 as built (11-28)

`scx_make::coons` (four sides, one face) and `scx_make::n_sided` (three to 64 sides, a sheet
of n faces round a centre). Code in `scx-make/src/patch/` (`mod.rs`, `coons.rs`,
`n_sided.rs`, `join.rs`, unit tests in `tests.rs`); the exact-form reader moved from
`ruled/nurbs.rs` to `scx-make/src/nurbs_form.rs` so both use it; tests in `tests/patch.rs`
(10) and 5 unit tests. Gordon is MK11b and is not built here.

- **Sides.** `PatchSide { curve, interval }`, the `RuledSide` shape. Each side's exact
  NURBS form (line degree 1, circle rational quadratic arcs, NURBS restricted), others
  `Unsupported::Form(k)`. Sides meet end to end in the order given, each either way: the
  first is turned toward the second, each later one kept or reversed to run on; a join (the
  closing one too) past the document's zone is `Refused(Gap { join, gap })`, a side whose
  ends meet `Refused(Closed(k))`, an interval past its curve `Refused(Interval(k))`. Corners
  are set to the middle of the two ends that meet (each moved at most half the gap), so a gap
  under the zone is closed and the certificate covers the move.
  - For: the pin's rule (it turns sides to run on), and one loop order is what a caller has.
  - Against: an explicit per-side sense would be one fewer guess; a loop of two sides that
    meet both ways within the zone is ambiguous. Kept the pin's rule; the ambiguity needs
    sides shorter than the zone, which `Closed` refuses.
- **Homogeneous Coons net by Greville abscissae.** Sides are worked as polynomial curves in
  `(w P, w)`, opposite pairs made compatible by `CompatibleCurves` (knot insertion and degree
  elevation, nothing moved), and the net written directly: `S_ij = lerp(b_i, t_i, xi_j) +
  (1 - eta_i)(l_j - L_j) + eta_i (r_j - R_j)`. The `v = 0` row is the bottom bit for bit
  (unit test on a rational cylinder); every border row or column is the side. A blended
  weight not positive is `Unsupported(Weights)`; all weights 1 gives a polynomial surface.
  - For: exact (no fitting, no sampling), the rational Coons patch of rational sides, one
    pass over the net; the pin's Gordon (`gordon.rs`, the Boolean sum of control nets)
    refuses rational curves, so arcs would not be exact there.
  - Against: homogeneous blending is not the Coons patch of the projected curves where the
    weights differ between opposite sides (the interior is a different, still smooth,
    surface). The sides, which are what is given, are exact either way.
- **Standard form (Moebius).** A rational side whose end weights are not 1 is
  reparametrised by `s -> rho s / (1 + (rho - 1) s)`, `rho = (w0/wn)^(1/p)`: knots mapped,
  control points scaled by the blossom `prod_j (1 + (rho - 1) s_(i+j))` and by `1/w0`. Same
  point set; the corners are then weight 1, so corner snapping and the corner bilinear term
  are exact. The certificate maps nodes back through `rho` to the given curve's parameter.
  - For: without it a corner weight not 1 makes the bilinear corner term a homogeneous point
    of the wrong weight, and the Coons sides would not meet the given curve.
  - Against: the certificate's correspondence starts linear and the map is not, so the bound
    proved for such a side is the zone's (9.9e-6 at d = 0.2), not near 0, though the sides
    are exact to 1e-12 by sampling. Accepted: the certificate's contract is "within the
    zone"; a Moebius-aware correspondence in `span_bound` is open.
- **n-sided as n Coons patches round a centre, written as one sheet.** Each side split at
  its (standard-form) middle into halves A and B sharing the middle's homogeneous point; the
  centre is the mean of the middles; inner sides are lines from each middle to the centre;
  patch `i` is the Coons net of `B_i`, `A_(i+1)`, the line to `i+1` reversed and the line to
  `i`. The sheet is built in one `Draft` with the shared edges known (`iso` curves of the
  patches, line pcurves over `[0, 1]`): nothing stitched, nothing compared by distance.
  Three sides go through `n_sided`, not a degenerate Coons patch.
  - For: the pin's construction (`n_sided.rs:276`), exact G0 by construction (the inner
    edge's two uses are one homogeneous line), no collapsed corner as a 3-sided Coons patch
    would have.
  - Against: straight inner lines to the centroid do not follow a curved boundary, so a
    sphere octant's interior is far from the sphere (below) and the inner joins are not G1.
    A centre and inner curves fitted to the boundary's tangents (Gregory/Hosaka-Kimura) would
    be G1 at the cost of being inexact or of higher degree; recorded open, not built (the
    pin does not do it).
- **Certificates.** Each side's distance from the patch by `span_bound` against the given
  curve (75 §13.18) between the corners; for n-sided, half A on patch `k - 1` and half B on
  patch `k`, the worse of the two. Returned per side in `CoonsFaces::sides` /
  `NSidedFaces::sides`.
- **G1 joins.** `Tangency::Within { angle }` or `Unproven { sampled }`, `G1_ANGLE` =
  `PARALLEL_ANGLE_RAD` (0.5 deg). The inner side is cut at both patches' knots; per piece
  (one budget unit, polls stop) the normals' angle at the middle is measured (past
  `G1_ANGLE`: `Unproven` at once), then both normals are enclosed over the piece by
  `partials_over` and the sine of their angle bounded by `|p x q|.hi / (|p| |q|).lo`; pieces
  past `G1_ANGLE` halve to depth 10, then `Unproven`.
  - For: never assumed; a proved bound or a measurement labelled as one.
  - Against: the sine bound cannot prove angles near 90 deg (not wanted here) and the depth
    limit may leave a truly tangent join `Unproven`; the measurement makes that visible.
- **Errors.** `PatchError { Refused, Unsupported, Compatible, Surface, Certificate,
  Exhausted, Stopped, Make, Defect }` with `kind()` and `name()`; `PatchRefusal { Gap,
  Interval, Closed, Count }`, `PatchUnsupported { Form, Weights, Centre }` (centre within
  the zone of a middle).
- **Faces.** The Coons face is `scx_make::face` over the surface's whole domain
  (`Bound::Box`, MK15b); the n-sided sheet writes the same iso-curve edges and line pcurves
  itself, because its edges are shared.
- **Measured against truth.** Four lines round a skew quadrilateral: the bilinear patch at 11 x 11 points to 1e-12,
  certificates under 1e-12, `scx_check` Sheet. A planar quadrilateral (sides given reversed)
  has half its diagonals' cross product as area, to 1e-9. Two arcs and two lines: every sample at radius `r` to 1e-12, `on_analytic` proves
  the cylinder, area `pi r h / 2` to 1e-9; the same from a NURBS quarter in non-standard
  weights `(1, c, d)`, `d` 0.2 and 4. Certificates at or above every sampled distance (searched and
  refined) on four cubic bulges, one with a gap under the zone. A gap past it is `Gap` with
  the right join and distance (the closing one too); 0, 1, 2 and 65 sides are `Count`. Flat regular pentagon: five faces,
  area `5/2 r^2 sin 72 deg` to 1e-9, all five joins `Within` with a bound under 1e-9, `scx_check` Sheet. Sphere octant
  from three quarter arcs, `r = 10`: sides on the sphere (certified, and sampled to 1e-9);
  each face meets the centre at radius `r sqrt(2/3)` (closed form), worst radial
  deviation measured 1.835 (the centre's, `r (1 - sqrt(2/3))`, 18% of `r`); `on_analytic` at half that distance refutes it (it cannot prove
  deviations past `r/8`); all three joins
  `Unproven`, sampled 0.204 rad (11.7 deg) at the pieces' middles, 0.207 by denser sampling. Stop and an empty budget give `Stopped` and
  `Exhausted`.
- **Work before and after.** Existing paths unchanged: the ruled reader is the same code
  moved (`ruled` maps `FormFault` to its own errors), all prior scx-make tests pass. Added
  work, by throwaway timers (release, 200 runs each, not committed): a Coons patch of four
  lines 31 us and of the cylinder 38 us, 4 budget units each (one `span_bound` segment per
  side); the flat pentagon 147 us, 15 units (10 segments, 5 join pieces); the sphere octant
  95 us, 9 units (6 segments, 3 join pieces, each `Unproven` at its first measurement).
- **Removed on purpose.** None.
- Open: a Moebius-aware correspondence in `span_bound` (tight bounds for non-standard rational
  sides); G1 inner curves for n-sided (Gregory-style centre and tangents; built by MK11g, 13.84); Gordon (MK11b).

### 13.54 FT5 as built (11-28)

**Built.** `crates/scx-surface/src/fit_pcurve.rs` (77 FT5; the pin's `drop_curve` and
`create_uv_trim_curve_fitted`): a B-spline pcurve in a face's uv, its image within an aim of the
edge's 3-D curve at the edge's own parameter, for the curves `pcurve_of` has no exact pcurve for.
FT3's search is made pluggable for it (`scx_nurbs::fit`).

API:
- `fit_pcurve(&Curve, &Surface, over: Extent1d, PcurveAim, Resolution, &mut Budget, &Stop) ->
  Result<PcurveFit, PcurveFitError>`: `pcurve_of`'s exact pcurve where there is one
  (`PcurveFit::Exact(Curve2)`), otherwise the fit (`PcurveFit::Fitted(FittedPcurve)`).
  Against 77 §2's sketch: no face extent (the face's own domain is read from the surface), the
  aim a `PcurveAim` in mm as FT3's `FitAim` is, `res` for the exact pcurve and the axis, and
  the exact pcurve returned rather than refused.
- `spline_pcurve(...) -> Result<FittedPcurve, PcurveFitError>`: always fits (for a caller that
  needs a B-spline: a writer, a sweep).
- `PcurveAim { within, degree }` with `PcurveAim::within(mm)` at `PCURVE_DEGREE = 3`.
  `FittedPcurve { pcurve: Arc<NurbsCurve<2>>, spans: Vec<SpanBound>, bound, fits }`.
- `PcurveFitError`, kind and name per variant: `EmptyInterval`, `Aim`, `CrossesPole { at }`,
  `OffSurface { bracket }`, `Jumps { at }`, `WideBand`, `PoleTangent`, `NotFinite` (Refused);
  `ProceduralFace` (Unsupported); `Defect { reason }`; `Fit(FitError)`;
  `Missed { ended, fit }` (the last fit, kept); `Exhausted`, `Stopped`.
- `scx_nurbs::fit::fit_within_by(&impl CurveFn<D>, &FitAim<D>, &mut impl SpanCertificate<D>,
  ...)`: FT3's search with the caller's certificate in place of the source's distance.
  `SpanCertificate::certify(fit, spans, within, ..) -> Vec<Certified>`, where
  `Certified { bound, lower, method, floor }`. `floor` ends the search (`Ended::Floor`). `lower`
  is a distance the span is known to reach. Once any span is known past the aim (`lower >
  within`), the round's bounds may be left loose or infinite, and every span ranks by `lower`.

The fit:
- **The uv source.** On an analytic face it is the closed-form chart inverse (`OnChart`), each
  periodic coordinate unwrapped by `pcurve_of`'s walk and lifted by the middle of the band it
  spans. A band of half a period or more is `WideBand`, and a curve meeting the axis inside the
  interval is `CrossesPole` (the caller splits there). An end on the axis takes the limit of
  both coordinates along the curve: `u` is the azimuth of the tangent leaving the axis, and `v`
  comes from the raw inverse.
- **On a NURBS face**, the source is `Surface::invert`'s certified nearest point at each sample,
  warm-started from a dense walk along the curve. The budget is held in a `Mutex` (the source evaluates through
  `&self`), capped at the caller's remaining budget and charged once the fit is made. The first fault is kept and
  returned in place of the fit.
  - The NURBS uv has no period. An end exactly on a closed seam takes the copy nearest the rest
    of the curve. A step of the walk over an eighth of the domain is halved, and still past it
    after `JUMP_HALVINGS` it is `Jumps { at }` (the caller splits there).
  - An end on a degenerate edge (a pole: `|S_u| <= 1e-9 |S_v|`) takes that coordinate from the
    foot `POLE_APPROACH` halvings inside.
- **The search** is FT3's, sampled in uv, fitted by least squares at the edge's parameters, one
  knot a round at the middle of the worst span.
- **The acceptance**: every span of the returned fit is certified by `pcurve_edge_gap` (SU6;
  FT4 on NURBS faces), in 3-D at the edge's parameter, to `Aim::Decide { allowance: within,
  width: CLOSE * within }`. `Short::Precision` is a floor.

**Choices, with the case for and against.**

1. **A round is first looked at by samples; only a round with none seen past is certified.** The
   plug evaluates `|S(p(t)) - C(t)|` at `SEEN = 16` points inside each span, less 64 ulps of
   the points' size. If any span is seen past the aim, the round's bounds are left infinite and
   the seen distances rank the spans. Otherwise every span is certified.
   - For: before this, the gap ran on every span every round. The spiric at 1e-3 spent 1.2 s
     certifying its last round and 0.6 ms on all the sampled rounds before it. A sample never
     accepts a span: acceptance is still the certified gap (04's "never sampled acceptance"
     holds). A seen-past span is truly past up to rounding, so a round it rejects would not
     have been accepted.
   - Against: a certified round that finds a span past (its bracket straddles or exceeds the
     aim) recertifies every span next round. At 1e-7 the spiric took 149 rounds and 530k
     units (below).
2. **`Certified::lower` and ranking by it**, an FT3 change. With a plug, the search had ranked by
   `bound`. A gap decided past the aim stops with an infinite upper end. The first infinite span
   then always ranked first and was halved until there was no room (knots 1e-14 apart at
   t = 5.0805, `Ended::NoRoom`), while the span really furthest past (lower end 9.4e-3) was
   never cut.
   - For: ranking by what each span is known to reach halves the span furthest past. Plugs
     that leave `lower` at zero rank as before (FT3's tests are unchanged, and
     `a_round_known_past_ranks_by_what_spans_reach` gives FT1's own fits).
   - Against: one more field on a public struct.
   - With FT3b (§13.55) the plug sits beside its verdict search: a plugged round asks the
     plug for every span (its bounds are the caller's, so the verdict's partial branch and
     bound does not apply), a round with a held end short asks nothing, and the fit returned
     is certified by the plug if its round was not. FT3b's every-span against verdict test
     runs unplugged, unchanged.
3. **The off-surface refusal is asked lazily.** The curve is looked at against the surface at
   `SEEN_OFF = 64` points by `invert`. If a point is seen off past the aim, or one cannot be
   inverted, the certified `curve_surface_gap` is asked at once (`OffSurface`, as before).
   Otherwise it is asked only if the search ends short.
   - For: proving a 480-span edge on the torus took 0.88 s and 61.6k units, which was 65% of
     the spiric's units at 1e-3. A curve off the surface is still refused before any fit when
     a sample shows it.
   - Against: a curve within the aim at all 65 points but off past it between them is fitted
     until the search ends short, and only then refused.
4. **The analytic uv is the pin's, so a helix is not a line in it (a deviation from 77).** 63
   D13's cylinder `u` is each quarter arc's rational parameter, stretched to a quarter of
   `2 pi r`, not the angle (at `u = 1` the point is at 0.4867 rad on `r = 2`). `to_nurbs` shares
   it exactly. 77's row asked that a helix fit a degree-1 pcurve in one span.
   - The test asks it of the curve that is a line in this uv, `S(1.1 t, 0.3 t)` within one
     quarter: 1 span, 1 fit, its points the line's.
   - The helix itself is fitted at degree 3: 15 spans at 1e-3, 52 at 1e-6.
   - Changing the uv to the angle would be a 63 D13 change (pin bits), not FT5's.
5. **Exact pcurves first** (`fit_pcurve` tries `pcurve_of`; a pole or `EmptyInterval` is
   refused as `pcurve_of` refuses it). Every other `pcurve_of` refusal falls through to the
   fit: off the surface but within the aim, no closed form, a closed form that misses, a chart
   check undecided.
6. **The plug's bounds depend on the aim** (`Decide` stops once decided). As FT3 warned, a
   looser aim's knots are then not always among a tighter one's. The spans only grow with the
   aim on the tests (23 / 50 spiric, 15 / 52 helix, 20 / 78 NURBS cylinder), but nesting is
   not promised for plugged searches.

**Tests** (`fit_pcurve_tests.rs`, 8; truth by closed forms):
- `a_spiric_section_of_a_torus_fits_within_each_aim`: the oblique-plane section of the torus
  (3, 1) at 0.25. The edge is a 480-point interpolant with tangent ends, its own error from the
  torus and from the spiric under 1e-8.
  - At 1e-3 and 1e-5: each span within the aim, the sampled image within the aim of the edge
    and of the closed form, the closed lift a whole turn of `u`, and the spans growing.
  - At `res` 1e-6, `fit_pcurve` gives the exact `OnChart`.
  - 1e-7 is measured, not tested (16 s under load; below).
- `a_helix_on_a_cylinder_fits_one_line` (choice 4).
- `a_circle_through_a_sphere_pole_fits_each_side`: across the pole it is `CrossesPole` at
  `t = 0`. Each side fits within 1e-6, with `u` at the pole the azimuth of the circle's tangent
  there, to 1e-9.
- `refusals_are_typed`: `OffSurface` with a bracket past the aim, `EmptyInterval`, `Aim`.
- `a_circle_on_a_nurbs_cylinder_fits_within_each_aim` (77's row): the cylinder's `to_nurbs` over
  `[0, 2 pi r] x [-1, 1]`, at 1e-3 and 1e-5 (1e-6 took 74 s in a debug build; it is in the
  table below).
  - The image is within the aim of the closed form, `v` is the height, `u` rises, and each end
    is on its own copy of the seam.
  - Started past the seam it is `Jumps` at `2 pi`, and each part fits within 1e-5.
- `a_meridian_to_a_nurbs_sphere_pole_fits`: the degenerate edge. `u` is constant, equal to the
  analytic sphere's to 1e-4, and the gap is within 1e-6.
- `a_line_on_a_nurbs_plane_fits`: uv the line's own.
- `scx-nurbs` `a_plugged_certificate_drives_the_same_search` (FT1's bound plugged gives FT3's
  own fits; a floor ends it; a bad count or bound is a defect) and
  `a_round_known_past_ranks_by_what_spans_reach`.
- Removed on purpose: the `NurbsFace` refusal assertion in `refusals_are_typed` (it proved a
  NURBS face was `Unsupported` before FT4; FT5's NURBS arm lifts it).

**Counts** (release, one test run alone, but on a host at load 22, so ms are indicative and units
exact; one fit per span, the pin's search):

| case | aim | spans | units | ms |
|---|---|---|---|---|
| spiric on the torus (480-span edge) | 1e-3 / 1e-5 / 1e-7 | 23 / 50 / 149 | 32.9k / 83.1k / 530k | 743 / 1735 / 16169 |
| uv line on the cylinder, degree 1 (400-span edge) | 1e-6 | 1 | 51.5k | 1313 |
| helix on the cylinder (240-span edge) | 1e-3 / 1e-6 | 15 / 52 | 6.9k / 75.4k | 103 / 1175 |
| circle to the sphere's pole | 1e-3 / 1e-6 | 1 / 4 | 91 / 1489 | 7 / 96 |
| circle on the NURBS cylinder | 1e-3 / 1e-6 | 20 / 78 | 51.7k / 718k | 96 / 2181 |
| meridian to the NURBS sphere's pole | 1e-3 / 1e-6 | 1 / 14 | 3.1k / 35.3k | 11 / 493 |

The spiric at 1e-3 went from 142.6k units (every round certified, eager precheck) to 94.6k
(sampled rounds, choice 1) to 32.9k (lazy refusal, choice 3). Spans and fits are unchanged.
Where a sampled edge's units dominate (spiric, uv line), the cost is the gap over the edge's
own knot pieces (SU6), not the search.

**Coordination.** ST4a's `pcurve_of_projection` (on main) is the exact closed-form pcurve of a
curve's projection, for a curve standing off the surface. FT5 does not duplicate it. FT5 fits
where no closed form exists, and `fit_pcurve` tries `pcurve_of` first. A caller wanting the
projection's form for an off-surface curve tries `pcurve_of_projection` before `fit_pcurve`.

**Open questions.**
- Tight aims recertify every span after each certified round that finds a span past the aim
  (spiric at 1e-7: 149 rounds, 16 s). Spans whose fit did not change could keep their bounds
  across rounds, or several knots could be added a round (FT3's open question; it changes the
  pin's search).
- Wide bands (`WideBand`, half a period or more) are refused, not split. FT6 or the caller
  splits.
- The cone's chart keeps the height, so an off-surface curve's uv source misses the cone's
  nearest point by `d tan` of the half-angle. Within the aim it fits, and past it the search
  ends short and is refused.
- `seen` pads 64 ulps of the points' size, which is not a certificate. It only rejects rounds
  and ranks spans, and no span is accepted by it.
- A NURBS face's inversions are charged after the fit (their samples cannot reach the caller's
  budget as they go; their own cell is capped at the caller's remaining budget). A fit can
  spend up to twice what remained before it is refused as `Exhausted`.

### 13.55 FT3b as built (11-28)

`crates/scx-nurbs/src/fit/within.rs`, `eval_over.rs`, `basis.rs` (§13.34's two open questions: the `O(n^2)` search and the `derivs_over` factor). The public API is unchanged.

- **The verdict, not the whole certificate, each round.** A round of the search needs every span's bound only for the fit it returns. Otherwise it needs three things: which span has the largest rank (the first of equals), whether that one is within the aim, and whether it is at the rounding. `Round::verdict` works out no more than that. `Round::spans` gives every span's bound for the fit returned, to the bit as before.
  - Polynomial sources (FT1's bound of every span) and rational ones (FT1 ranks them; the closest-first tries as in §13.34) run the whole certificate as before. It is worked out once a round, so the fit returned no longer runs the rational tries a second time.
  - Any other source: every span's branch and bound is started (`|g|` at each break enclosed once, shared by the two spans that meet there). Then the span whose bound so far is the largest (the first of equals) is stepped, again and again, until that span has finished. A span's bound so far never rises (a child is never above its parent), so the finished one's bound is at least every other span's final bound: it is the largest final bound and the first of equals. Ties are ordered as the certificate's `>` orders them (`-0.0` equal to `0.0`). If a bound so far is not a number, every span is run in full.
  - When a held end's reach is not positive, the round halves the first or last span with no certificate at all, as before (its bounds were never read).
- **`derivs_over` and `derivs_into` factors.** The factor `p! / (p - k)!` is now an exact `u128` product, checked (`31!` is under `2^128`). An `f64` gets the nearest double, the same bits as before wherever the old `usize` did not overflow. An interval gets an enclosure: the double itself when exact, else the double and its neighbour on the side of the integer. Before, the factor overflowed a `usize` from degree 21, and from degree 19 it was lifted as a point while not being exact. `TAYLOR_DEGREE` stays 18. Raising it is now sound but moves bits (open question).

Decisions.
- **Same bits, by construction.** Every fit, bound, count of fits and ending is the same as with every span certified every round. The search halves the same span every round, so knots still nest across aims by §13.34's argument, unchanged. Checked: a test-only `Work::Every` mode runs the old certificate-every-round search, and the two are compared to the bit. The bench also hashes every `Fitted` (all 30 cases below the same as on main).
- **Against recertifying only the spans whose points moved.** The fit is a global least-squares fit, and a new knot moves every control point (in its last bits at least), so every span's bound moves. No span's old bound is the new one's bits.
- **Against a local or banded refit.** Refitting a band around the new knot and keeping the rest leaves a different fit, not the least-squares one. Every span's bound and the later knots change. Measured need first.
- **Against starting a span's branch and bound from last round's pieces.** It ends on different leaves, so a span's bound changes bits.
- **Against trying the rational span of the largest rank first.** Built and measured: if the branch and bound cannot bring that span within the aim, the verdict is known without the closest-first tries. It saved under 6% at 1e-6 and 1e-8 and cost 10% more at 1e-4, where the closest-first tries stop sooner. Removed.
- **Not several knots a round**: no nesting proof (§13.34).
- **A budget or stop now runs out later.** Less work a round means a `Budget` that ran out before may now return a fit. Every fit returned is still one that the old search would have returned with a large enough budget.

Tests (`fit/within_tests.rs`, `eval_over.rs`; none removed):
- `the_verdicts_search_is_every_spans_to_the_bit`: `Debug` of the `Fitted` from the verdict search equals the certificate-every-round search, for no more evaluations. Cases:
  - circle and helix, free and held, 1e-2 to 1e-6;
  - involute capped at 12 (`Cap`);
  - the pin's polynomial sources and the same as an opaque `CurveFn` (no `as_nurbs`: the branch and bound with breaks);
  - the rational half circle, 1e-2 to 1e-8;
  - the circle under its floor (`Floor`).
- `falling_factorials_are_enclosed_to_max_degree`: `t^p` at 1 for degrees 3, 18-21, 25 and 31. The interval jet's derivatives enclose the exact `p! / (p - k)!` (rationals), and the `f64` jet and derivatives are its nearest double.

Counts (release, cubic, single-threaded; evaluations per fit, a point or a piece each; spans and hashes unchanged; before / after):

| source | aim | spans | evaluations per fit | ms |
|---|---|---|---|---|
| circle r 10, `[0, 2]` | 1e-2 / 1e-4 / 1e-6 / 1e-8 | 4 / 8 / 32 / 128 | 73 / 175 / 766 / 4208 to 71 / 139 / 628 / 3160 | 39 / 913 to 32 / 680 (1e-6 / 1e-8) |
| same, held | same | same | 73 / 164 / 751 / 4178 to 71 / 141 / 618 / 3166 | 38 / 911 to 30 / 686 |
| ellipse 10 x 4, `[-1, 2.5]` | same | 5 / 16 / 64 / 128 | 99 / 328 / 1534 / 4585 to 90 / 242 / 1194 / 2637 | 156 / 1005 to 119 / 557 |
| helix r 5 pitch 2, `[0, 6]` | same | 8 / 32 / 64 / 256 | 130 / 543 / 1773 / 8627 to 117 / 451 / 1065 / 5615 | 151 / 3556 to 85 / 2064-2260 |
| same, held | 1e-2 / 1e-4 / 1e-6 | 8 / 32 / 64 | 124 / 533 / 1747 to 107 / 448 / 1049 | 148 to 83 (1e-6) |
| involute, `[0, 1.5]` | 1e-2 / 1e-4 / 1e-6 | 4 / 8 / 32 | 80 / 202 / 917 to 77 / 156 / 673 | 49 to 34 (1e-6) |
| the circle as a 30-point cubic B-spline (FT1) | 1e-2 to 1e-8 | 4 / 8 / 32 / 151 | 23 / 41 / 149 / 685, unchanged | unchanged |
| rational half circle r 10 (FT1, ranked) | 1e-2 to 1e-8 | 10 / 22 / 72 / 263 | 55 / 134 / 352 / 1196, unchanged | unchanged |

The helix at 1e-8 is 2,208,625 evaluations in all before and 1,437,643 after. The milliseconds are from one loaded machine, single-threaded, so they move about 10% between runs; the evaluations are exact. The work left a round is the least-squares refit, its samples, starting every span's certificate (a point and a piece each) and refining the spans whose bound so far is above the largest final one, which near the end is most of them (their distances are within a few times of each other).

Open questions.
- The search is still `O(n^2)` in the spans: each round refits by least squares and starts every span's certificate. The savings are about a third on the analytic cases at 1e-8 and none for B-spline sources. A larger cut needs a different search, which changes the fits:
  - ranking spans by something cheaper but independent of the aim (nesting holds if so);
  - several knots a round (needs a nesting proof);
  - a local refit.
  Each wants its own analysis and adversarial analysis against the consumers' tests (FT5, FT7, VM2).
- `TAYLOR_DEGREE` could rise to `MAX_DEGREE` now that the factor is enclosed: a tighter bound for degrees 19-31, at the cost of new bits for those degrees.

### 13.48 DT4 as built (11-28)

`t_slice7` (`scx-difftest/tests/diff/t_slice7.rs`) runs 48 cases over the built step-7 entries
and constructors: `boolean`, `boolean_all`, `combine`, `boolean_given`, `imprint`,
`imprint_curves`, `intersect`, `section`, `planar`, `prism`, `sheet`, `revolve`,
`revolve_sheet`, `radial`, `torus`, `face`, `frames`, `section_blend`, `blend_edges`,
`fillet_sheets`, plus the pin's solid `blend` and the #20408 records. Each side is judged
against a closed form stated in the case (Pappus, cone and torus formulas, lens volumes,
inclusion-exclusion, ellipse length by Simpson, frames by their torsion), never against the
other side. The pin side is `solidcore-ops` (added as a difftest dependency and to xtask's
`PINNED`); where it has no matching entry the case says why and runs scx alone (18 cases).

Result: scx 45 pass, 1 known gap, 2 unreadable; pin 29 cases agree with truth, 2 findings.

- **Pin defects** (`pin_defects::slice7`): `revolve` of a circle touching the axis (horn
  torus, WR-590) ends `NotSolidBecause(Invalid)`, so volume and area have no answer.
- **By design** (`slice7_by_design`): none needed; the entries the pin lacks are listed as
  "no pin entry" with the reason.
- **scx gap** (`slice7_scx_gaps`, fails when it stops failing): `intersect` of two equal
  cylinders crossed at right angles stops at `Defect(LooseSection)`. Found by DT4; for the
  Boolean's owner.
- **#20408 records**: the pin reads both `.smb` files and its `union_copies` loses
  pi r^2 l = pi 1.3^2 2 of the volume sum, one solid, inputs unchanged (agrees with truth).
  scx has no SMLib record reader, so its side is `unreadable`; the same geometry runs in
  `scx-boolean/tests/algebra.rs`.
- **Work**: 23 `s7-` rows in `slice_work.txt` (`Report::work`, summed per case; a rise over
  10% fails; `SCX_BLESS_WORK=1` rewrites only the `s7-` rows from t_slice7 and t_slice keeps
  them). Nothing is counted in the crates. The pin has no work counter and is not compared.
  Baseline for BB1: e.g. all-union-chain-5-boxes 2488, combine-symmetric-difference 8269,
  planar-discs 235, imprint 92-108, section 29-88.
- **Time**: t_slice7 about 6 s; t_slice about 50 s unchanged.

Choices. Judging the pin through `solidcore-ops` rather than the kernel: for, it is the layer
apps call and has `union_all`, `boolean2d`, `extrude_planar_regions`; against, some entries
(frames, sections, fills) have no ops twin. Truth tolerance 1e-6 relative on both sides.
Open: the sheet blends and `blend_edges` have no pin twin; a solid-fillet scx twin and an
`.smb` reader would let the collar records run on both sides.

### 13.68 BB1 as built (11-29)

`crates/scx-bench/examples/step7_work.rs` (`cargo run --release -p scx-bench --example step7_work [r2|q4|q5]`)
prints the three tables of §8.3 against the pin. Nothing is counted in a library: scx's
`Report::work` and `Budget::used` are public values, the pin (read-only, no counter) is timed
through `solidcore-ops`, and its retry is read from outside: `union_copies` retried exactly when
one plain `boolean` of the same operands fails. scx-bench gains `solidcore-ops` and
`solidcore-record` as dev-dependencies (both pin crates, in xtask's `PINNED`). The BO12 radial
comparison counts came from a throwaway local patch of `pinch.rs`, run and reverted; they are
not in the tree. Release build, one lane, wall time is the median of 1 to 9 runs. Operands of
`blocks` rows are united before timing.

**R2 (no retry).** 34 union rows: the 25 DT4 union recipes the example can build on both sides
(extrusions skipped), 8 coaxial collar rows (bare and on blocks, overlap 2 and a ring, both
operand orders, r = 1.3) and the #20408 records.
- scx's work is 4 to 622 units, 0.09 to 0.8 ms. The pin's `union_copies` is 0.6 ms to 0.4 s, so
  it costs 1.5 to 3,300 times scx's time on every case scx builds (seam-cylinder-sphere is the
  largest: 0.41 s against 0.12 ms). Three recipes (`tpipe`, `seam-torus-box`,
  `seam-vertex-torus-box`) are typed `Unsupported(SsiPair)` in scx, the DT3 outcome; the pin builds them
  in 7 to 10 ms.
- **The pin retried on one input only**: the #20408 records. One attempt fails and the whole
  `union_copies` takes 3.9 s against 0.53 s for the failing attempt (7x). Every other row,
  including both orders of each collar recipe, builds on the pin's first try, so the geometry
  of the real case (swept parts) is what takes the retry, not a bare coaxial collar. scx cannot
  read the records, so its side is the algebra suite's geometry (work 95, 0.23 ms).
- **BO12's radial order**: over the whole R2 table `order_fins` ran 11 times, each on 4 fins,
  6 angle comparisons, and no run of tied directions reached the curvature compare. So the
  risk the plan names (comparisons per shared edge on the collars) is 6 per edge. No
  recipe without a shared edge moved against the slice baseline (the `s7-`/T12 work rows
  are unchanged; `t_slice` passes).

**Q4 (fold against merge).** `boolean_all` against `merge` + `select(union)`, a chain of
blocks overlapping their neighbours (work units, ms):

| operands | fold | merge + select | pin `union_all` |
|---|---|---|---|
| 3 | 1,244 / 3.2 | 7,452 / 7.0 | 24.7 ms |
| 5 | 2,488 / 4.2 | 32,752 / 28.1 | 46.9 ms |
| 8 | 4,354 / 7.6 | 99,802 / 80.3 | 162 ms |
| 16 | 9,330 / 16.1 | 449,322 / 348 | 162 ms |

The fold stays: the merge is 6 to 48 times the work (and, at 16, twice the pin's time); the fold
is linear in n. This answers Q4 for the union: BO12's open item (shell signs in the walls
build) must remove most of the merge's work before it is a candidate; `boolean_all` should
not be routed through it.

**Q5 (loft pairing).** Two regular n-gons (radii 10 and 12, turned a little), scx `pair` against
the pin's `match_loft_sections`; scx cells are `Budget::used` after the call; the pin's visited
cells are not exposed, so the grid size `(n+1)^2` is given.

| n | grid | path | scx cells charged | scx ms | pin ms |
|---|---|---|---|---|---|
| 10 | 121 | exact | 558 | 0.04 | 0.08 |
| 100 | 10,201 | exact | 80,832 | 5.2 | 7.3 |
| 1,000 | 1,002,001 | exact | 10,709,748 | 795 | 1,117 |
| 2,000 | 4,004,001 | banded, `Unproven` | 3,000,999 | 203 | 273 |

The branch is the pin's (`MAX_CELLS` 4e6 kept) and scx is 1.3 to 2 times faster on all four.
The exact search charges about 11 cells per grid cell (the starts). The pin reaches its band at
n = 2000 too and answers `Ok`; scx marks it `Unproven`. Corpus lofts were not counted: no
loft corpus exists in the tree (the rig corpus's records are bodies, not sections), so "how
many reach the band" stays open; with 4e6 cells needing 2,000 by 2,000 segments, none is
expected.

**Choices.** Wall time for the pin, because its work is not observable without editing it
(for: the pin stays untouched and the numbers are what an app sees; against: wall time moves
with load, so ratios above 1.5 are the finding, not the decimals). The example is not a gated
test: tables, no thresholds (the work rule of `t_slice`/`t_slice7` is the gate).
**Open.** Count lofts of a real corpus; the swept-part geometry of #20408 on the scx side
needs the sweep (MK5/MK6) or an `.smb` reader.
### 13.64 BO12b as built (11-29)

**What.** The walls build of the merge (`cells::shells`, BO12 and BO25's non-regular
selections) no longer signs every shell with a volume integral. `pinch::nest` takes a
`Measure`: the regular build passes `Measure::Volume` and is unchanged; `cells::shells`
passes `Measure::Support` and its mirrored pairs.

- **Supporting plane** (`pinch::supported`). A planar face with one side in the shell, and
  every other face of the shell in one closed half-space of its plane, signs the shell. A
  face counts as inside when it lies in the plane, or when its box (grown by twice the
  resolution, which covers the boxes' own growth) is inside. The open half-space beyond the
  plane holds none of the shell, so the face's far side reaches infinity without crossing
  the shell. The region's side is therefore the bounded one, and the shell is positive,
  exactly when the region lies towards the rest of the shell.
  - Candidates: for each of the six axis directions, the planar face reaching the shell's
    box there whose normal lies closest to that axis. At most six tests, each charging one
    unit per face.
  - `None` on a curved extreme (a sphere), or a tilted plane whose neighbours' boxes cross
    it. The volume integral is then measured as before.
- **Mirrored pairs.** Two sets of sides on one list of faces, with no lamina among them,
  bound one volume from either side. The second shell's sign is the first's turned over.
- **Lost-contact check (a fix found on the way).** BO22's check refused a walls step
  whenever a kept piece of a face existed while no kept piece used the lying or tangent
  edge. In a walls step, the pieces round such an edge are often all dropped: they are
  coincident with the last step's faces, which carry the edge. The check now refuses only
  where a kept piece runs across the edge's midpoint (`build::loses`, one inversion per
  piece, run only on the path that used to refuse). On main, every chain of boxes sharing
  their side planes (chain 3 to 8, the 3x3 grid) failed `merge` with
  `NonManifold { at: Face(0) }`. They now merge, with the closed-form volumes.

**Measured** (throwaway `budget.used()` prints in `staged` and `Fold::built`, plus a
throwaway comparison test; 0655da4 against this branch). In a throwaway build, every shortcut
sign was also checked against `volume_sign` across the whole `scx-boolean` suite:

- 1,225 shells were signed by a plane and 26 by a mirrored pair, with no mismatch.
- 4 fell back to the integral (curved sheets in the section tests).

| case | fold | merge + select before | after |
|---|---|---|---|
| chain 2 | 622 | 622 | 622 |
| chain 3 | 1 244 | refused (lost contact) | 1 710 |
| chain 4 | 1 866 | refused | 2 818 |
| chain 5 | 2 488 | refused | 3 946 |
| chain 8 | 4 354 | refused | 7 450 |
| chain 5, intersect | 1 860 | refused | 3 930 |
| three cubes (each op) | 242 to 274 | 8 513 | 401 |
| plate less two bores | 75 | 17 622 | 112 |
| three disjoint cylinders | 6 | 6 | 6 |
| 3x3 grid | 4 857 | refused | 11 228 |
| plate less four bores | 146 | 89 118 | 302 |

- Before BO22 merged, BO12 measured the refused rows at 8 086 (chain 3) to 161 776 (grid).
- Two-operand suites: unchanged in every file, both in Booleans and in units.
  - algebra: 2,804 Booleans, 1,998,869 units.
  - recipes: 258 / 80,390. mass_memo: 221 / 53,599. given: 23 / 5,041. horn: 15 / 334.
  - section: 26 / 1,649. same_body: 24 / 8,160.
- tests/merge.rs: 3,202,567 units, now 123,135.
- The crate's own tests: 227,770 units, now 205,045. The fall is all in the non-manifold
  selections (box in a box, cell by cell: 4,664 now 20; box on a box: 6,180 now 286).
  Adding the support tests added 171.

**boolean_all.** It stays the balanced fold. Merge + select is now 1.4 to 2.3 times the
fold's work on every case, down from 5 to 600 times, but it is not at or below it. The
remainder is the walls bodies themselves: each step meets the last walls body, which has
more faces than the fold's regular intermediate (the interior walls), so stages 1 to 5 cost
more. Sign work is now a few units per shell. The `boolean_all` docs give the new ratio.

**Choices, for and against.**
- A geometric sign test in `nest` rather than carrying signs from the fold (whole shells
  of the last step or the tool). For: it covers cut cells too (the fold can carry a sign
  only for a shell that survives whole), needs no bookkeeping across steps, and each
  answer is self-contained. Against: curved extremes still fall back to the integral, and
  it is a second way of signing to keep correct (the support tests check it against the
  integral on blocks, an L, a cavity, a bore, a cylinder, a sphere and tilted blocks).
- Only `cells::shells` uses it. For: two-operand totals must not change. Against: the
  regular path would also gain where it measures (`whole_shell` misses), see Open.
- Boxes, not exact face extents. For: they are cached and conservative, so a supported
  answer is always right. Against: tilted planar neighbours fail the test needlessly.

**Deviations.** The brief said to pass the fold's known signs. The plane test signs the
same shells and the cut cells besides, so no signs are carried across steps. The
lost-contact fix in `build.rs` was not in the brief; without it the n-operand table could
not be measured.

**Open.**
- The regular build could use `Measure::Support` too. It would lower the two-operand work
  where `whole_shell` misses; it was held back to keep the totals fixed.
- Faces of a tilted body: an exact extent of each neighbour along the plane's normal
  (vertices for straight edges, an edge bound for curves) would sign them without the
  integral.
- BB1 can now weigh the fold against the merge for `boolean_all` at 1.4 to 2.3 times
  the work, against lineage over every operand.

### 13.52 BO26 as built (11-28)

The box `[0,2]^3` against a ball of radius 1.2 on its corner `(2,2,2)` gave
`Defect(Seeds { operand: 1, face: 9 })` for all three Booleans (BO14's probe). The sphere's
poles lie on its frame `z`, so with the axis along `z` or `x` a pole lies on a box face, on
the section circle where the face cuts the sphere. Three faults showed up, one after the other:

- **Classify joined through a pole.** The sphere pieces either side of the section both touch
  the pole's collapsed edge. `classify` joined every piece sharing a draft edge, so the inside
  and outside pieces were one class, and seeding failed. A collapsed edge is one point; a
  section ending there parts the pieces that share it. `classify` now skips collapsed edges.
- **A face passing one pole twice.** The piece around the pole passes the pole once on each
  side of the seam. The trace gave it the face's collapsed edge both times, so the face used one
  edge twice in one sense (`StructureCause::RepeatedUse`). Its two fins could not be told apart.
  `imprint::pole_use` keeps the face's first use of the pole's edge. Each further use in the
  same sense gets a new collapsed edge at the pole vertex, derived from the first
  (`Origin::Edge`). The trace, the splice of one face and the `exact_loops` rewrite of a shifted
  face all call it.
- **Merge across a pole.** When the trace splits a region at the seam, the two pieces share
  only the pole's edge. `merge` took them as twins across it and cancelled the edge, which left
  a pole with no edge (`PoleNeedsEdge`). Now a collapsed edge is never a twin in `splice` and
  never a merge seam in `merge`.

The results now match closed forms (octant, quarter, half, caps and disc segments) and pass
`scx_check::contract`. The cases are a ball on the corner, on an edge's middle, and on a face's
centre, the last two with radius 0.9 or 0.99 (inside the half-width) and 1.01 (past it), each
with the axis along `z` and along `x` (`tests/corner_ball.rs`). The corner case is bitwise
deterministic over two runs.

Rejected:

- **Re-seaming the sphere so no pole lies on a section.** It would hide the fault for spheres
  only. A torus or a cone's apex on a section would still meet it, and the result's sphere frame
  would depend on the other operand.
- **Treating the pole's two passes as one use.** A face's fins are `(face, sense)`, so the brep
  cannot hold it.

`Unsupported(SsiPair)`, as found by the probe. Every case is a missing SSI kind, not a dispatch
bug; the closed-form pairs dispatch as they should:

- **Plane against torus, plane parallel to the axis but not through it** (spiric section, a
  quartic). Box against a torus with axis `z` at `(1,1,2)`, R 1, r 0.3, on face `y = 0`. The
  same torus with the plane `z = 0` holding its axis direction. Offsets of it, at `z` 2.1 and
  on the side `(2,1,1)`. A slab parallel to the axis at 0.5.
- **Plane against torus, oblique** (quartic). Box against a tilted torus. A slab top
  perpendicular to a tilted axis.
- **Cylinder against sphere, off-axis** (quartic). Off-axis by 0.3. Tangent inside at 0.5.
  (A sphere wholly inside the cylinder, `SsiPair` before BO22, now builds.)

Measured: the Boolean's `report.work` over the probe's 31 building cases, each for ∪, − and ∩,
before (main's `scx-boolean` sources) and after. Every one is unchanged: box-box 121,
box-cylinder 41 and 78, box-sphere on a face 24, inside 148, tilted on the corner 94, on an
edge 75, sphere-sphere 51/50/51, coaxial cylinder-sphere 53/10159/53, box-torus on the corner
112, and the slab and cylinder-sphere variants. Only the corner ball's union, `Defect(Build)`
before, does new work: 82, the same as its − and ∩. `pole_use` costs one set insert per pole
pass, and one added edge only when a face passes a pole again. `spliced` now takes the imprint
mutably for it. A refused first try (BO22's `Winds` retry) may leave pole edges that bound no
face, and the `edges` sweep removes them.

Open:

- **A tilted ball cannot be checked.** With the poles off every face, every Boolean builds, but
  the sphere pieces' oblique sections are `OnChart` pcurves. `Tree::build` (scx-brep
  `boundary.rs`) encloses a piece by `uv_box(point_over)`, which is None for `OnChart`. The face
  has no uv box, its region is unproved, and `contract` and the mass refuse it (`NoBox`,
  `Undecided`). This was there before BO26. `corner_ball` holds the tilted runs to building
  only.
- **Seam on a section.** A ball on a face's centre past the half-width, with its axis along
  `x`, has its seam meridian in the top face `z = 2`, on that face's section. The union's outer
  piece wraps (`Defect(Build)`, `FaceWraps`). It is left out of `corner_ball`.
- **`HornPole` on reuse.** A result face that passes a pole twice carries two collapsed edges at
  one vertex. Used as an operand, the imprint refuses it as `HornPole`. The poles map should
  take each pass's edge.
- **One `seen` set per cycle in the trace.** A piece whose hole and outer loop both pass one
  pole would use its edge twice. The set should be per face.
- **Cost.** A slab top tangent to a torus along a circle (`z = 0.3`), `NonManifold` before
  BO22, now builds, but its union costs 5961 work against 21 for − and ∩. Coaxial cylinder-sphere subtraction costs about 10k work, about 20k when tilted,
  against about 50 for its union and intersection. This was there before BO26.

### 13.65 RP4 as built (11-29)

**Built.** Three changes, tests first among them:
- `crates/scx-repair/tests/truths.rs` (20 tests) holds §8.2's truth row for the heal. It ports
  the pin's ops heal tests (`solidcore-ops/tests/heal.rs`), all 17 except `:1402` (Q7), and adds
  one defect of each kind at `10 acc`, `acc` and `acc / 10` plus two adjacent-cluster recipes
  (Q8). Each heal is held to the row: the check is clean, no accuracy grew, the volume moved by at
  most the area times the largest bound, and the counts are the closed form's.
- The sliver coincidence search has its own cap (13.56's first open question). `apart` runs on
  `Budget::new(SEARCH.min(remaining))` with `SEARCH = 1024` units, shared by both ways. When the
  cap runs out, the bracket reached is judged against the reach, so a gap that sits on the
  allowance ends `NotCoincident` with a bracket that straddles it. The op's budget still governs:
  the search's units are charged to it afterwards, and running out there is `Exhausted`.
- A cluster whose item squeezes a face's one loop whole now removes the face, when the face is a
  plane (`FaceKind` otherwise). Before, this was `LoopVanishes`. The case is the pin's
  triangular cap. Its region lies in the convex hull of its boundary, and every point of the
  boundary is within the survivor's reach of the target (`TooLong` certified that), so the face is
  a point the cluster records. Each edge's other use goes with its squeeze, so the shell stays
  closed. `LoopVanishes` stays for a loop squeezed whole on a face of several loops, or one that
  an earlier collapse touched.

The public API is unchanged, apart from the doc lines on `NotCoincident` and `LoopVanishes`.

**The recipes.** Each pin body is rebuilt from planar rings in the test. The pin sets one
tolerance on an entity that is longer than that entity (a 3e-4 edge at 1e-3), and a draft here
refuses that. So, as in 13.15, a short edge is recorded at 0.9 of its length and its vertices at
twice it. The pin's body tolerance becomes the document's resolution. Volumes are measured on a
dense polyline of each edge, because `scx_mass` refuses faces bounded by NURBS pcurves (13.47).
Lines are exact; a bowed edge's error is its bow over 256².

**Pin test to truth.**

| pin test | truth here | differs from the pin |
|---|---|---|
| `a_hair_step_heals_to_one_edge_between_its_two_tops` | 12/18/8 heals to 10/15/7: 2 cluster items, 2 squeezed and 1 merged edge, 5 edges re-ended (8 uses), riser removed, volume 1000 + 50·step | the low variant (riser corners below the step) is refused "off a face" in the pin; here its corners are not within coincidence, so it is valid and given back |
| `..._where_the_tolerance_covers_a_real_gap` | vertex 1 stands 2e-4 off its edges' ends at 1e-3. The check finds only the riser's ends, the heal gives 10/15/7, and the corner keeps its point and accuracy | the SMLib half is not ported |
| `a_hair_step_with_a_triangular_cap_heals` | 14/21/9 heals to 10/15/7: 4 short edges squeezed with the cap face, riser collapsed; also with the gapped corner | needed the vanishing face (above) |
| `a_spline_edge_with_a_piece_of_no_length_heals` | the 3e-8 middle piece is cut: 7 control points, domain [0, 2], 8/12/6, volume 1000 | none |
| `a_piece_longer_than_its_edge_tolerance_is_not_cut`, `a_body_with_nothing_the_heal_takes_is_given_back_unchecked` | a 3e-7 piece on an edge at 1e-8 (resolution 1e-9) is no item; the body is given back with its knots | the pin refuses `PieceTooLong`; here no accuracy says the piece is a point, so it is not the heal's |
| `a_body_that_passes_is_not_healed` | a step of 10 accuracies is a face; valid, given back, under 100 units | none |
| `a_block_notched_twice_the_tolerance_deep_is_valid` | depths 2e-5, 2.1e-5, 5e-5 at accuracies 1e-5 and 1e-7: valid, 16/24/10, notch volume 500·depth, given back | none |
| `a_u_whose_base_is_well_past_a_tight_tolerance_thick_is_valid` | bases 1.17e-6, 2e-6, 1e-5 at 1e-7: valid, closed-form volume, given back. With the edges at 1e-5 the check still passes and the heal gives it back | the pin's loose case is not in its test; here a thin wall is a wall (open question 2) |
| `an_edge_a_hair_longer_than_its_tolerance_is_not_squeezed` | a riser at 0.999 of the corners' reach heals; at 1.001 it is an edge and given back. With the riser's edges at 0.499 of the step: `OffFace`, gap in (allowed, step/2]; at 0.501 it heals | the pin's refusal is on edge length; here coincidence is the vertices' reach and the edit's certificate decides |
| `two_cuts_on_one_edge_are_bounded_by_their_sum` | two 3e-7 pieces at 4.5e-7: `PiecesSpread` with the sum, nothing cut (Skip leaves it); at 3e-6 both cut | the pin cuts the first and refuses the second; one item is one edit here (13.47) |
| `a_sliver_wider_than_..._or_losing_the_larger_tolerance_is_not_collapsed` | a quadratic bowed 1.01 of the chord's reach is `NotCoincident` (bracket above the reach); at 0.99 it collapses to 10/14/6, volume 500. The riser with either side at 1.8·step collapses, keeping that side and its accuracy | the pin's `WouldGrow` refuses one side; here the larger reach is kept (13.56 choice 3) |
| `the_sliver_collapse_stops_on_a_cancel_at_any_poll`, `squeeze_targets_stop_when_cancelled` | every budget below the hair step's whole work ends `Exhausted` at item 0 or 1, the whole work heals, and a set stop ends `Cancelled` | scx has budget units, not polls |
| `a_sliver_with_a_nan_tolerance_is_not_collapsed` | `Accuracy::new(NaN)` and a negative are `None` | no body can record a NaN |
| `a_cut_whose_curve_misses_its_vertex_is_refused_and_nothing_is_cut` | the two-span edge at 3e-6 with exact vertices: both cut, the curve ends on its vertices to the bit | the pin refuses `CutEnd`; a cut here keeps the end control points (13.47) |
| `a_squeeze_whose_neighbour_misses_a_vertex_is_refused` | far vertices exact: heals, and every edge ends on an exact vertex to the bit | the pin refuses; a re-ended line starts at its far vertex's point (13.15) |

**One defect at three sizes** (resolution 1e-9, acc 1e-6).
- A hip roof's ridge (vertices and edges at `acc`, the ridge below its length): at `10 acc` it
  is valid and given back. At `acc / 10` it heals to the pyramid, 5/8/5, volume 500/3. At `acc` it
  heals, because coincidence is `<=`.
- A bowed quadratic sliver (chord at `acc`, arc at `2 acc`, bowed by δ): at `10 acc` it is given
  back (no item; the midpoints are past both reaches). At `acc / 10` it collapses to 10/14/6. At
  `acc` it is the cap case: `NotCoincident`, in under 1,124 units.
- An empty piece (spread δ): at `10 acc` it is no item. At `acc / 10` and at `acc` it is cut,
  because the reach holds a spread equal to it.

**Adjacent clusters (Q8).**
- Two steps 10 steps apart: four clusters heal one after the other to 12/18/8 at the closed-form
  volume.
- Two steps 1.5 steps apart, nearer than the corners' reach: each side's four corners are one
  cluster, with its target in the middle of the strip. That target is off the top below and the
  top above by more than their edges' reach. Both clusters are refused `OffFace` before any edit,
  and Skip gives the body back with two skipped. That is the Q8 mitigation: the interaction is a
  typed cause checked before the edit, not a rollback.

**Choices, with the case for and against.**

1. **Cap the search per item at 1024 units, sharing the units between the two ways, and judge the
   bracket reached.**
   - For: on the D at the allowance it costs 1,056 units and 11.8 ms, against 54,725 units and
     about 1 s before. A gap 1e-12 of the allowance away from it is still decided, since the
     search costs about 75 units per decade of closeness. Gaps off the allowance spend what they
     spent before.
   - Against: a gap closer than about 1e-12 of the allowance, but truly inside it, is refused,
     not collapsed. The refusal is typed and its bracket straddles the reach, so a caller can see
     why.
   - Against: the cap is a constant, not a setting. 01 forbids global knobs, and the op's budget
     still bounds everything.
2. **Charge the search to the op's budget after it runs, and give `Exhausted` if that fails.**
   - For: `work` stays the true total, and a budget of `work - 1` is still `Exhausted` at the item
     (tested).
   - Against: the units reach the op's budget in one charge, not as they are spent. Capping the
     search by `remaining` first keeps it from overshooting.
3. **A face squeezed whole vanishes in the item; it is not refused.**
   - For: the pin heals the cap, and the certificate is closed-form: a planar region lies in the
     hull of its boundary. No new search and no new cause.
   - Against: an item now removes a face that is not a sliver. `Done.changes.faces.removed` names
     it.
   - Against: curved faces still refuse (`FaceKind`). Their region is not in the boundary's hull.
4. **Short edges sit below their length, vertices at twice it, as in 13.15.**
   - For: a draft refuses an edge whose accuracy reaches past its own length. That is a truth
     about the record, not about the heal.
   - Against: the recipes are not the pin's numbers to the digit. Each port says what it changed.
5. **Volumes on a polyline, not `scx_mass`.**
   - For: `scx_mass` refuses NURBS-pcurve faces (13.47's open question). The polyline is exact on
     lines and within `bow / 256²` on the bowed sliver, far inside the area-times-bound row.
   - Against: it is test code that duplicates a measure. It goes when `scx_mass` takes these
     faces.
6. **The `acc` row is a fixed answer, not "either".**
   - For: a deterministic heal has one answer at the boundary, and the test pins it: the ridge
     and the piece heal, the sliver is refused at the cap. The helper still checks that a healed
     body meets the row and that a refusal is typed `Refused` with the body untouched.
   - Against: a later change to `<=` versus `<` at the boundary fails the test. That is the
     intent.

**Measured.** Release builds, throwaway timers, not committed.

| case | work before / after | time before / after |
|---|---|---|
| D sliver on its allowance (chord 0.5S, arc 4S or 2S) | 54,725 / 1,056 (NotCoincident) | 0.97-1.08 s / 11.8 ms |
| D at 0.5-0.99999 of it | 107, 107, 185, 225, 305, 397 (unchanged) | 0.33-1.6 ms (unchanged) |
| D refused by the floor (1.00001, 1.001) | 31 / 31 | 7-20 us |
| hip roof, one chamfer, two chamfers, hair step | 59, 127, 242, 134 (unchanged) | 64-114 us |
| 4,096-gon prism | 20,480 (unchanged by construction: lines take the closed form) | |
| hair step with cap | refused `LoopVanishes` / 197 (healed) | 142 us |
| two steps 10 steps apart (4 clusters) | 260 | 217 us |
| two steps 1.5 steps apart (Skip, 2 refused) | 150 | 34 us |

- The vanish adds work only where the item was refused before: the check runs in the branch that
  used to return `LoopVanishes`.
- The table's bodies spend exactly what they spent on RP3.

**Open questions.**
- `SEARCH` is fixed at 1024 units. A body with many curved slivers at their allowances spends
  up to 1024 units each, and the budget bounds the total. A per-call setting needs a reason
  first.
- A thin wall whose faces are closer than their edges' reach (the U at 1e-5) passes the check.
  The heal has no item for it, and that looks right to me: a thin wall is a wall. If the record
  claims the faces coincide, a sliver-of-faces item would be a new kind (not in 75).
- A face of several loops squeezed whole by one item, or one an earlier collapse touched, is still
  `LoopVanishes`. None of the pin's cases needs more.

### 13.61 MK6 as built (11-28)

`scx_make::screw(region, frame, &Screw, doc) -> Result<Made<ScrewFaces>, MakeError>` in
`crates/scx-make/src/screw.rs` (row MK6), on PK3a's procedural sweep (§13.29). Ported from the
pin's `screw_sweep` (`O/sweep.rs:1824-1871`, the radial law) and the app's joined walls
(`join_spline_walls`).

- `Screw { pitch, turns, law: Vec<LawPoint>, walls: Walls }`, `LawPoint { turn, offset }`,
  `Walls::{Pieces, Joined}`. The region is in the frame's `x, y` plane and turns about the
  frame's y axis, as for `revolve`; `pitch` is signed (positive right handed), `turns` need not
  be whole, the law's points are in whole turns from the start (linear between, held past the
  ends; no points, no law).
- `ScrewFaces { start, end, walls: Vec<Vec<Vec<FaceId>>> }`: the caps, and each segment's wall
  pieces by `[loop][segment][piece]` at the segment's given index.
- `ScrewFault::{Pitch, Turns, Law, Axis, Coils, TooFine}` under the new
  `Refusal::Screw(ScrewFault)` (`name()` "screw").
- `scx_surface::Screw::path(p) -> NurbsCurve<3>`: the net's row through `p`, the edge both walls
  beside a profile vertex share.
- `assembly::face_records`: a face from hand-made loop records (the procedural walls'
  pcurves are their uv rectangles' sides, `Line2`s).
- `scx-nurbs` `point_over` and `jet_over` over a wide interval are taken about the piece's first
  control point (below).

**Walls.** One `scx_surface::Screw` carries every wall, so every wall's net has the same
stations and a vertex's path (its row) is exactly the edge of both walls beside it. A line along
the axis (its ends' radii within the zone) is an exact `Cylinder` on every piece where the law
holds its offset; the rows lie on it exactly (the turn is exact in the net) and the placed lines
are its rulings. Every other wall piece is the procedural sweep, a `uv` rectangle between two
stations. Every wall breaks at the law's angles (the surface creases there). A cylinder face
must stay under one turn, so with any cylinder the station nearest each half turn is a break too
(skipped within an eighth of a turn of a law break): for every wall in `Pieces`, for the
cylinder walls only in `Joined`, whose other walls run on with their paths split where a
cylinder's are. The ops example (a 1 x 1 square from radius 5 to 6, two turns at pitch 2) is 18
faces in `Pieces` (4 walls x 4 pieces + 2 caps) and 12 in `Joined` (2 cylinders x 4 + 2 helicoid
walls x 1 + 2 caps). The caps are the region placed at each end, in the meridian planes.

**Enclosures far from the origin (scx-nurbs).** The cylinder faces' chart pcurves are certified
(`chart_check::certify`) through the rows' `jet_over::<Ivl>`. For a screw placed at
`(1250, -2125, 600)` the enclosure of a radius-6 row over a box `1e-4` wide was 8 mm wide
(true change 6e-4 mm), so the band walk ran out of boxes (`Undecided { check: Band }`): each basis
interval's width was multiplied by `|P| ~ 2500`. A wide interval is now evaluated about the
piece's first control point `o`, `C = o + sum R_i (P_i - o)` (exact, the rational basis sums
to one; the differences taken in `Ivl`, so enclosed), and the derivatives are unchanged. A point
(an `f64` or an interval of one value) is not shifted, so the bit-for-bit contract with
`NurbsCurve::point` and `derivs` holds. New test
`enclosures_do_not_grow_with_the_distance_from_the_origin`.

**Truths tested** (`crates/scx-make/tests/screw.rs`, 11 tests, every body through the testkit
oracle at the screw's `approx`):

- `the_ops_example_is_18_faces_in_pieces_and_12_joined`;
- `a_square_thread_holds_pappus`: volume `A (Theta r_bar)` = `4 pi 5.5` to `1e-9` relative, in
  both modes (the flux of `z k` through every face by Gauss quadrature split at the stations;
  scx-mass does not measure procedural faces yet);
- `the_walls_lie_on_the_screw_surface` and, with laws, tilted frames, left hands, far sides,
  holes, circles and arcs, every edge undone by the motion lands on its profile segment within
  `approx`;
- `a_point_sweeps_a_helix`: the corners' paths at radius `c + delta` (exact with no law) and
  height `h + pitch theta / 2 pi` within `approx`, read at each point's own angle (the net's
  parameter is not the angle between stations);
- `a_line_along_the_axis_sweeps_its_cylinder`: the cylinders' radii, and the law's held
  stretches making cylinders at `r + delta`;
- `the_law_offsets_the_profile_at_its_turns`: the profile at each law point's turn is offset by
  its value;
- `left_hands_far_sides_and_tilts_keep_the_volume`, `a_hole_sweeps_an_inner_wall`,
  `circles_and_arcs_sweep_coils`, `a_partial_turn_may_be_taller_than_its_pitch`, `refusals`.

In scx-surface, `a_path_is_the_row_through_its_point`; in scx-nurbs, the enclosure test above.
No test was removed.

Decisions (analysis and adversarial pass):

1. *The axis is the frame's y, the region in its `x, y` plane* (pin: an axis argument). For: the
   same placement as `revolve`, so a profile drawn once serves both. Against: a caller with an
   axis must build a frame.
2. *The law in whole turns, an empty `Vec` for none* (pin: radians, an optional law). For: the
   ops input is in turns and the turns already bound it; an empty law is no law, not a refusal.
   Against: a caller with angles divides by `2 pi`.
3. *`Joined` still breaks at the law's angles.* For: the surface creases there (the offset's
   slope jumps), and a face across a crease is not smooth. Against: the app's joined walls
   are one face per wall; with a law, ours are one per law stretch.
4. *Cylinder half-turn breaks at the nearest station*, not at an exact half turn. For: the rows
   and every wall's net share the stations, so no wall is split off its knots. Against: pieces
   are not exactly half turns.
5. *`Coils` is conservative*: with a whole turn or more, a profile no less tall than `|pitch|`
   less the zone is refused, though a slanted profile might clear its next coil. For: the
   exact test needs the profile's intersection with its lifted copy. Against: some valid
   threads are refused (open).
6. *The oracle reads at `approx`* (`res.approx()`: `5e-6` mm at the default resolution, where
   the screw's gap is `4.8e-6` and the oracle's own default is `1e-7`). For: the paths are the
   net's rows, within the certified gap of the definition; `approx` is within the resolution,
   so no edge bound is recorded. Against: a check at the oracle's default would flag every
   procedural edge.
7. *The NURBS enclosure about a local origin* (above). For: a certified check's answer must
   not depend on where a model is placed; it is exact, adds a subtraction per term on wide
   intervals only, and measured faster (below). Against: it touches scx-nurbs, under every
   certified check; tighter enclosures may now decide boxes that were undecided.

Measured with throwaway timers (release, 20 builds or 2,000,000 calls each), the evaluator
alternated after, before, after its change:
`jet_over::<Ivl, 1>` of a two-piece rational degree-2 curve over boxes `0.01` wide, 0.77, 1.39,
0.72 us per call at the origin and 0.70, 1.33, 0.65 us at `(1250, -2125, 600)`; the ops example's
build 6.3, 35.1, 5.9 ms (`Pieces`), 6.4, 39.2, 6.2 ms (`Joined`); twenty turns `Joined` 64.6,
366.0, 60.2 ms. The tighter enclosures decide the certify walk's boxes sooner, which is most of
the build. The far-placed example did not build before (`Undecided { check: Band }`) and takes
6.8, 5.9 ms after. Within the build: the motion 4.6 us (103 stations), a wall's sweep and
procedural surface 197 us, a vertex's path 11 us (205 points); a full `revolve` of the same
square 19 us. The screw is a new operation, so there is no before for it.

Open questions:

- An exact `Coils` test (the profile against its copy lifted by the pitch).
- Build cost: the example takes about 6 ms, against 19 us for a revolve. The motion, sweeps
  and paths are under 1 ms of it; the rest is the assembly, which certifies the cylinder
  faces' chart pcurves along the long rows. A pcurve given from the helix's uv line with a
  certified gap could replace that walk.
- scx-mass for procedural faces (the volume test integrates itself).

### 13.59 RP8 as built (11-28)

The app's Repair Part as a step list, `scx_repair::repair`, composing the steps' changes with BO12's `Changes::then` (13.44; this branch first wrote its own composition, found main's after merging, and dropped it).

Public API:
- `scx_repair::repair(&Brep, &[Step], OnItemFailure, &mut Cx) -> Result<Done<StepCause>, RepairError>`.
- `Step::{Heal, Sew { gap: Length }}` (non-exhaustive, `Copy`); `StepCause { step: usize, cause: RepairCause }` (the entry's cause for each skipped item, tagged by its place in the list).
- `RepairError::Step { step, error: Box<RepairError> }`: the failing step's own error, `kind` and `name` those of the inner one. `RepairCause::NothingToRepair` (`Refused`). No change to `scx-brep`.

How it runs. The steps go in order, each on the previous body; every step is the entry of the same name called with the list's `on_failure`. The settings' budget is the list's: each step gets what the steps before it left, so `Exhausted` names the failing step and its `work` counts the whole list. `report.work` is the sum of the entries'; the loop itself charges nothing. Warnings, skipped items and raises are the entries', in step order. Skip mode is the call's mode, so it carries across steps; under `Stop` and `Collect` the first failing step ends the call. A list in which no step changed anything and none left an item is `NothingToRepair` (the app's "nothing to repair" refusal that RP5 left here); an item left in Skip mode is something to repair that could not be done, so the body comes back.

Composition. `repair` folds `done.changes` with `Changes::then(self, next, body, operand)`; `body` is the step's result. A step names its operands from 1 (a sew's pieces), so each step's operands are renumbered past the highest the earlier steps named (`operand(o) = o + base`, operand 0 kept), and two sews compose without a clash. Heal names none.

Decisions.
1. **Reuse BO12's `then`, not a second composition.** The first draft wrote `Changes::then(&self, &Changes)` with its own refusals; main's has splits from composed origins, operand renumbering and lineage through merges, so it was dropped with its tests (8 in `changes/tests/compose.rs`, which proved chained merges, made-then-removed, split pieces removed, refusals; the same truths are BO12's). For: one implementation. Against: `then` takes the final body, so the loop passes each step's result.
2. **Operands are numbered by the list** (the renumber closure above). For: a sew's operand 1 in step 3 is not step 1's. Against: the numbers name nothing a caller holds; they only keep lineage entries distinct.
3. **`on_failure` is one mode for the list**, not per step. For: it is what the pin's list meant ("a heal that cannot run is skipped and the steps below go on"), stated once. Against: a caller wanting Skip for the heal and Stop for the sew writes two calls.
4. **Budget as a remainder** (as BO's fold, 13.44): a limit bounds the call. Against: a step's `Exhausted` item index is the step's, so the step is named by `RepairError::Step`.
5. **Order matters and is the caller's.** A heal must come before a sew when a piece has a short-edge cluster: the stitch refuses a piece with two vertices within coincidence (`StitchRefusal::VerticesWithinCoincidence`), which comes back as `Step { step, Stitch(..) }`. The list does not reorder. For: the order is data. Against: the app's pin ran heal first by `heal_first`; the caller now writes `[Heal, Sew]`.
6. **Extension point.** RP3's sliver collapse, RP6's `patch_holes` and RP7's `rebuild_analytic` are each a `Step` variant, one arm of the loop in `repair.rs` and one `RepairCause` variant; none was on main when this was built.

Tests (`scx-repair/tests/repair.rs`, 7):
- The box-and-lid fixture of `sew.rs` and the same gathered with a hip roof whose ridge is a cluster (zone 1e-4 mm). Eight orders (heal; sew; heal, sew; sew, heal; heal, heal, sew; sew, heal, sew; sew, sew; heal, sew, heal) on both, in Stop and Skip, each equal bit for bit (body, changes, warnings, skipped, raises, work) to the entries run and composed by hand, or equal as the same refusal (sew before heal on the roof).
- The list's work is the sum of the entries'; a budget the heal fits in leaves the sew nothing and the list stops at step 1 with the sew's own `Exhausted`, `work` the heal's (a budget of exactly the total is not enough for the sew: its per-edge shares of a limited budget are smaller than unlimited work, so it leaves an `Undecided` item; a property of the entry).
- Composed changes carried over faces, edges and vertices equal the two edits carried in turn.
- Skip across steps: the sew's four `TooFar` items are tagged with step 1, the heal after it ran, two sews equal the entries by hand, the body keeps its eight open edges; Stop names step 1 with the lowest item; Collect gives four.
- Nothing to repair for empty, heal-only and heal-sew lists on a closed block; another document, a set stop, determinism.

Measured (`report.work`, box-and-lid plus hip roof, heal then sew within 0.08): heal 87, sew 239, list 326 = the sum. Before: no list; after: the loop charges nothing.

Open questions:
- Whether a `Remedy`-like type should choose a step order (a sew refused by a cluster naming a heal first).
- Whether the list should stop early under `Skip` when a step leaves everything it was asked.

### 13.78 SM9 as built (11-28)

Stage 4 of the Boolean traces a pair of faces no closed form covers with the general intersector, where it used to refuse it as `Unsupported(SsiPair)` (research 73 §25, row SM9). No public signature changes; one enum arm is newly reachable:
- `faceface.rs`: on a `General` pair, `apart` first, then `scx_ssi::general::intersect` over each face's uv box with whole periods replaced by the surface's period. An `SsiError` goes through `BooleanError::of_ssi`: budget and stop as themselves, every other cause `Unsupported(SsiPair { a, b, kinds, cause })`, so a refused pair stays a typed refusal carrying the intersector's own cause.
- `Found::traced` takes a branch whose certificate is within `Resolution::approx()`, joins arcs at seam and pole nodes, closes a rim-to-rim branch whose ends meet, and refuses a looser branch `SsiError::Uncertified` at its start.
- Stage 5 writes each traced curve's pcurves as `Curve2::OnChart`, exact on the analytic surface and certified by SM1b; the intersector's own uv B-splines are not used (deviation below).
- `contact.rs`: a face whose boundary test cannot place a point and which is bounded by a NURBS edge is `Unsupported::Nurbs` at that edge (step 5's named work), not `Defect(UvUndecided)`.
- `scx-nurbs` `point_over` and `jet_over` meet the basis-form enclosure with the centred form over a continuous span box, so SM1b's chart check and the face's uv box are tight on a curve of thirty thousand knots. No enclosure is wider than before; the f64 path is unchanged.

Decisions.
- **The bar is `approx()`, half the zone.** Edges are written with no accuracy. With the zone as the bar the later stages built bodies they then refused (`Defect(Build)`, the contract's `SignUndecided`, `LooseSection`), and tracing at half the resolution changed what touch means to the intersector. The tpipe passes at `4.99994e-6`; swapped it is refused `Uncertified` (open question 1).
- **`OnChart` pcurves, not "certified uv" (deviation from row SM9).** Exact by construction on the five analytic kinds and what every other section already writes; the intersector's pcurves are a second approximation to its tolerance and remain the route for NURBS faces, which stage 4 still refuses.
- **Tests judged on truth.** The tpipe is a `Built` boolean recipe with its truth volume. The algebra suite skips a point the classifier refuses for a NURBS edge and judges the rest, and judges on past the contract's `Mass(Unsupported(SignUndecided))` by the measures and points. One newly built case fails in the walls build and is listed in `KNOWN` under `build`: de-morgan torus/abut, where `pinch::nest`'s volume sign gets `SignUndecided` and maps it to `Defect(Build)`.

Tests.
- `scx-boolean/tests/recipes.rs`: `walls_meeting_in_a_traced_quartic_are_built` and `the_tpipe_swapped_has_the_same_volume_or_is_refused_uncertified`.
- `scx-testkit`: tpipe `Built` (one region, one shell, genus 0, cells stated); counts 15 built, 0 non-manifold, 2 `SsiPair`.
- `t_slice`: tpipe's work baseline (30,376) added; its classification is a recorded `ScxGap` (66 of 1,223 certain points, refused by `classify_point` at the NURBS edges).
- `tests::apart::a_block_touching_a_torus_keeps_the_touching_pair` takes the intersector's cause (`Unresolved` or `Uncertified` at the touch); clear by half the coincidence the pair may be proved apart.
- Removed on purpose: `tests::unsupported::tpipe_walls_of_unlike_radii_meet_in_a_quartic`, which proved the tpipe refused `Unsupported(SsiPair)` naming both walls in both orders; the pair is now built and its volume checked.

Measured (best of five, release, main against SM9 on one machine): every closed-form recipe does the same `report.work`; the 31 others total 235.4 against 237.5 ms (plate-12 113.4 to 114.4, gear-60 81.5 to 81.8); cylinder-sphere and torus-sphere unchanged. tpipe `SsiPair` in 0.008 ms becomes built in 248 ms (work 30,376); the two torus-box refusals cost 0.3 ms instead of 0.01 ms (the intersector's attempt).

Open questions (73 §25.5):
1. A certification tolerance passed to `general::intersect`, so stage 4 can ask for `approx()` (the field path certifies to the zone).
2. A block clear of a torus by half the coincidence is proved apart and the touch dropped; what the intersector owes a pair inside the resolution.
3. `scx-mass` cannot sign some shells beside a traced edge (the contract twelve times in the algebra suite; `pinch::nest` once, typed `Defect`); `pinch`'s mass errors should keep `Unsupported`.
4. `classify_point` across NURBS edges (244 algebra points skipped).

### 13.62 DF1b as built (11-28)

DF1b is the part of DF2 that needs no procedural kind (PK4): two VM2 line rules, so a body with slanted plane edges in planes of constant `v` (a wedge, a chamfered block) bends and unbends exactly. The fitted pcurve writer and the twisted seam stay with DF2 proper, since both need a decision on the fitted path.

The public API:
- Two VM2 rules in `scx_surface` (`volume_map/curve.rs`), both at the same parameter (`CurveParam::Same`):
  - bend: a line in a plane `v = v0`, at a slant, with `u > 0` over its span, goes to the line in the plane through the axis at `v0 / d`. The bend turns that plane rigidly about the axis. `MeetsAxis` where the span reaches `u <= 0`, `OutsideDomain` past `|v0| <= pi d`;
  - unbend: a line in a plane holding the axis, at a slant, on one side of it, goes to the line in the plane `v = d theta` (the inverse). The plane is read from the span's two ends, whose projections square to the axis must lie on one ray. So a line nearly along the axis is judged by where it is, not by a direction rounding cannot fix. `MeetsAxis` where an end is on the axis or the ends are on two sides of it, `OnCut` on the cut's half-plane, `None` off every such plane (fitted as before).
- `scx_deform`: `DeformUnsupported::Loopless` is removed. `DeformDefect::NoPoint { face }` (name `no_point`) takes its place.

Decisions.
- **Loopless faces: no surface point and no box test, because a finished body has no such face.**
  - The brief asked for `near` from the face's surface so loopless faces work. That was built (a surface point at the uv box's middle, and a box-against-domain test `VolumeMap::contains` in place of the boundary check). It was then removed, because no test body could be made.
  - `finish` refuses a face with no loop (`FaceWithoutLoop`). A sphere bounded by its two poles alone, as two loops of one collapsed use each, is refused by `exact_loops` (`NoCurveUse`). A hand-written record would fail `finish`'s closure check (`LoopOpenInUv`): each pole use runs a whole period in `u` where the surface's `u` speed is zero.
  - So every face of a `Brep` has a curved edge on its outer loop, and DF1's `Loopless` was unreachable. Its arm is now a typed defect.
  - For: no dead path, no untested API.
  - Against: if a later model admits seamless periodic faces (a whole torus with no seam), the surface point and the box test come back. They are about 60 lines, recorded here.
- **The new rules are reached only after the existing ones fail**, for lines that returned `None` before. Every exact path DF1 took is unchanged (counts below).

Truths (`scx-deform/tests/truth.rs`, now 11 tests, each with `contract` on the result and in a frame off every world axis):
- A wedge (a trapezoid prism, profile (8, 0), (12, 0), (11, 3), (9, 3) in `(u, w)`, `v in [-6, 6]`) bent at `d = 10` is its Pappus solid.
  - Volume is `A u_bar theta = 9 * 10 * 1.2 = 108`.
  - Area is `18 + (40 + 20 + sqrt10 * 11.5 + sqrt10 * 8.5) * 1.2`: each wall's length times its centroid's `u` times `theta`, plus the two end trapezoids.
  - Every vertex equals `map`. Unbend, as a call and as a chain, gives back the identity to `1e-12`, with equal volume and area.
- A wedge whose slanted side runs from `u = 2` to `u = -1` is refused `MeetsAxis`, naming a face of the body and an edge of that face.

Rule tests (`volume_map/curve/tests.rs`):
- `a_slanted_line_in_a_plane_of_constant_v_is_a_line_under_the_bend_and_back`:
  - in world and skew frames, the image against `map` along the line, and the unbend taking it back;
  - `MeetsAxis` for a span reaching `u <= 0`, `OutsideDomain` past `pi d`.
- `unbend_lays_a_slanted_line_holding_the_axis_flat`:
  - spans on each side of the line's origin, and with the origin across the axis from the span;
  - `MeetsAxis` across and onto the axis, `OnCut` on the cut;
  - `None` for a skew line.

No test was removed.

Work, throwaway counters (surface-rule calls, curve-rule calls, pcurve uses written) and a release timer, median of 2,000 runs on the main box under load 25-40. Procedural evaluations are 0 everywhere: there is no procedural kind.

| case | before (main) | after (df1b) |
|---|---|---|
| block, bend | 6 / 12 / 16, 92 us | 6 / 12 / 16, 89 us |
| block, bend then unbend chain | 6 / 12 / 24, 71 us | 6 / 12 / 24, 76 us |
| bent block, unbend | 6 / 12 / 24, 62 us | 6 / 12 / 24, 65 us |
| rod, bend | 3 / 3 / 4, 43 us | 3 / 3 / 4, 39 us |
| rod, chain | 3 / 3 / 4, 39 us | 3 / 3 / 4, 35 us |
| wedge, bend | `curve_image_pending` after 2 / 5 / 0, 4 us | 6 / 12 / 16, 94 us |
| wedge, chain | `curve_image_pending` after 2 / 5 / 0, 7 us | 6 / 12 / 24, 77 us |
| bent wedge, unbend | (no bent wedge) | 6 / 12 / 24, 66 us |

The DF1 cases' counts are identical, and their times move within the load's noise. The wedge costs what the block costs: one rule per face and edge, with the same pcurve writes. (§13.60's table counted pcurve-rewritten faces, 4 on the bent block; this one counts uses, 16.)

Deviations:
- No loopless-face path, for the reason above.
- The fitted pcurve writer and the twisted seam are left to DF2 proper, as the coordinator directed.

Open questions:
1. DF1's open question 3 (loopless faces) is closed: no such face exists in a finished body.
2. A line in no plane of constant `v` (its `v` changing along it, and `u` or `w` too) bends to a transcendental curve: a helix when `u` is constant, a spiral when `w` is. It has no rule, and it stays `Unsupported(Curve)` until DF2 proper takes the fit or PK4.

#### Helix images: no helix kind (DF1 open question 1)

Decided 11-28 (coordinator): there is no helix curve kind. A helix image stays VM2's certified FT3 fit, per 04 row 311 (curves stay `Nurbs` with a record). Whether DF2 takes that fit into a deform (a fitted edge and a fitted pcurve) is DF2 proper's question.

For a helix kind:
- Helices are common. They come from the twist of an axis-parallel line (any seam ruling), the bend of a slanted line in a plane `u = u0`, and MK6's screw edges.
- An exact helix has zero bound and closed-form evaluation. The fit at `1e-6` costs 126 spans and 367,779 evaluations.
- Its pcurve on a coaxial cylinder is an exact uv line.

Against (decisive):
- It reverses row 311 for curves.
- It adds an arm to every `Curve` match: `Curve::Ellipse` alone is matched in 38 files.
- Helix intersections are transcendental, so they would still need numeric solving.
- STEP AP203/214 has no helix entity, so export would fit anyway.
- It covers only helices: a bend of an oblique line, or a twist of an off-axis circle, still needs the fit. So the fit path is needed regardless, and a helix kind would be a second path beside it.

Revisit if:
- the fit's cost becomes significant in a real deform or screw workload; or
- MK6 or SP6 import needs exact helices.

### 13.76 DF2 as built (11-29)

DF2 proper takes VM2's certified fit into a deform where no exact rule names an edge's image. The edge becomes the fitted curve, every use of it gets a pcurve within the same reach of the image surface, and a periodic face whose seam the twist shears to a helix finishes. FT5 (`spline_pcurve`, §13.54) landed on main while DF2 was built, so the one writer function, `fitted_pcurves`, takes FT5's spline directly. The interim writer (a degree-1 chord spline) was built first and is recorded below as the alternative weighed.

The public API:
- `scx_deform` adds no public item. `deform` now finishes where it returned `Unsupported(Curve)` for an edge that VM2 fits within the aim. It still returns `Unsupported(Curve)` where the fit is unproven (`CurveNot::Unproven`) or fails for a reason other than the budget or stop. A fit that runs out of budget returns `Exhausted`, and a stopped one returns `Cancelled`.
- `scx_brep` `finish` (the geometry check) accepts a periodic face whose uv hull spans more than a period, provided every row across the periodic direction is at most a period wide (`widest_row`). Before, any hull wider than a period was `FaceWraps`.

Decisions.
- **The edge takes `VolumeMap::image_curve`, aimed at the resolution's approximation (`zone / 2`, 5e-6 mm by default).**
  - For: the fit's bound plus the stretched zone is still a reach the checker answers. The aim is the one tolerance the document already names for approximations.
  - Against: a fit costs evaluations and spans that an exact rule does not (counts below). A helix kind was weighed and declined in §13.62.
- **A fitted edge's accuracy is the stretched reach plus the fit's bound.** The reach is the record's scaled accuracy, or `zone x max(stretch, 1)` for `None`. The basis becomes `Unproven` with the sum when the old one was certified, and `Measured` otherwise.
  - For: the image curve is within `bound` of `M(C)`, which is within the stretched reach of the image faces, so the sum is a true reach.
  - Against: the sum is not one certificate, so it is not `Certified`. A later re-certification could prove a tighter gap.
- **The fitted writer is the projecting writer, then FT5's spline in place of each chart lift.**
  - `Draft::write_pcurves_projecting` places the loop, which puts a seam's two uses a period apart, and gives each fitted use its closest-point pcurve: a closed form, or else the chart lift `Curve2::OnChart`.
  - Each lift of a fitted edge is replaced by `spline_pcurve` at `PcurveAim::within(reach)` (degree 3), moved by whole periods so it starts where the lift starts. The writer's own placement moves pcurves by whole periods the same way. The use records the fit's certified bound (`PcurveOnSurface`, `Interval`). Where FT5 gives no fit (refused, missed, budget or stop), the lift stays with its own certified gap.
  - Why not keep the lift: `contract` refused the twisted rod as `Undecided` at the DF2 base (before BR12). The region sign's area enclosure took a lift's derivative through the 3-D fit's spans and was too wide: [-77, 164] at the last refinement against a true 37.7. A spline is enclosed by its control hull.
  - Alternative weighed (built first, replaced): a degree-1 spline through the lift's own points at doubling `n`, each certified by `pcurve_edge_gap`. It decides the region sign, since each piece is a line. But the helix's uv is not a line (next bullet), so the twisted seam needed 256 spans (gaps 0.053 at 1 span, 3.4e-4 at 64), where FT5's cubic needs 23. `fit_within` directly on the lift was also tried: its own certificate encloses the lift through the 3-D fit's spans and needed 186 fits.
  - Against: FT5's fit costs more work than the chord spline on this seam (counts below), and the degree-3 spline's region sign rests on BR12's control-hull enclosure.
- **The helix's uv is curved.** A cylinder's chart `u` is each quarter arc's half-angle parameter (`Arcs`: `tau = tan(phi/2)` about the arc's middle, linear in `u`), not the angle. So the twisted seam's pcurve is `u = u_mid + tan((phi(t) - phi_m)/2) / a` within each quarter: smooth across the breaks but curved, and no B-spline is exact. The untwisted rod's seam is a line in uv, one span.
- **The seam: `FaceWraps` reads each row, not the hull.**
  - A cylinder's seam twisted to a helix makes the wall a parallelogram in uv. For r = 2 and pitch 5 over height 3, it is a period (4 pi) wide in every row, sheared 7.5 along it, so its hull is 1.6 periods.
  - The new check runs only where the hull exceeds a period. It sums the signed crossings of the loops' sample polygons across each row: right side minus left, holes subtracted. A row is linear between two samples' rows, so the check reads each gap at two inner points and carries them to its ends. Rows within 1e-9 of the height are merged, so that a rim sampled flat to rounding does not make a sliver row whose crossings rounding decides. The first version, without the merge, read 1.5 periods on the twisted wall.
  - For: the two-turn wall is still refused (`face_wraps`, its rows two periods wide), and a sheared strip covers the cylinder once.
  - Against: a sample-polygon test, like the hull it refines. A loop whose samples miss a row's excursion is read narrower, as the hull test was.
- **A face whose uv is kept (`Uv::Same`) but has a fitted edge is rewritten.** The fitted edge's parameter is not the old one's image, so `S'(p(t)) = C'(t)` no longer holds for the old pcurve.

Truths (`scx-deform/tests/truth.rs`, 12 tests, each with `contract` on the result and in a frame off every world axis):
- `a_coaxial_cylinder_twisted_is_itself_and_its_seam_a_fitted_helix`: a rod of radius 2 and height 3 on the twist's axis (pitch 5).
  - The wall and caps are exact images (`Uv::Moved`), and the counts are the same.
  - The seam is a `Nurbs` helix within the aim of `map` at the same parameter, at 257 samples.
  - The edge's accuracy is above that gap and at most `zone x stretch + aim`.
  - Each use's pcurve is FT5's spline (`PCURVE_DEGREE`), its bound within the edge's reach.
  - Vertices equal `map`. The volume `pi r^2 h` and area `2 pi r h + 2 pi r^2` hold within `2 pi r h x aim`.
- `a_twisted_rod_untwisted_is_the_identity_to_the_bound`: twist then untwist, as two calls and as a chain.
  - The seam comes back to its line within twice the aim for the two calls, and within the aim for the chain, which is fitted once.
  - Vertices are within 1e-12. Volume and area are the rod's within `2 pi r h` times the bound.

Unit test (`scx-brep` `check/geometry.rs`): `a_sheared_strip_is_a_period_wide_in_every_row_and_two_turns_are_two`. It covers the sheared parallelogram, the same with a rim flat to rounding, the two-turn wall, and a hole read across `v`.

Removed on purpose: `a_coaxial_cylinder_twisted_is_itself_and_its_seam_is_refused`. It proved the twisted seam was refused as `Unsupported(Curve)` naming the wall and the seam. DF2 now fits the seam, and the first truth above takes its place, keeping its surface and count checks.

Measurements (release, on a shared build machine, a throwaway test not committed; work is the deform's budget units, time per call and noisy at this load):

| case | before (main b9dbcec7) | after |
|---|---|---|
| block bend | work 42, 35 us | work 42 |
| rod bend | work 12, 24 us | work 12 |
| rod unbend | work 12, 28 us | work 12 |
| rod twist (r 2, h 3, pitch 5) | `Unsupported(Curve)` | work 34,442, 64 ms. The fit: 18,202 work, 36 ms, 32 fits, 32 spans, bound 1.8e-6, seam 39 knots (cubic). Pcurves: 16,240 work, two uses of 23 cubic spans |
| twisted rod untwisted | (no twisted rod) | work 80,884, 0.76 s. The fit: 80,370 work, 0.70 s, 15 fits, 15 spans, bound 5.0e-6, seam 22 knots. Pcurves: 514 work, two uses of 1 span |
| block across the unbend's cut | `Unsupported(Curve)` | `Unsupported(Curve)` (unchanged) |

Exact paths keep their counts. With the interim chord writer, the twist's pcurves were 3,836 work but 256 spans per use. FT5's are 16,240 work and 23 spans.

Deviations:
- `finish` changed in `scx-brep` for the twisted seam (the brief named the seam, not where it is fixed).
- The brief said FT5 was not on main. It landed during the work, so the writer takes it rather than staying an interim function.

Open questions:
1. FT3's fit of a fitted curve (the untwist) costs about 80k work and most of the deform's time for 15 spans, with its bound at the aim (5.0e-6 of 5e-6). A fit that reads the source spline's knots, or a looser first guess, would cut it. That is VM2/FT3 code, not changed here.
2. Where FT5 gives no fit, the lift stays, and whether `contract` decides then rests on BR12's lift enclosure. No current truth reaches it.
3. The cylinder chart's half-angle `u` makes a helix's pcurve curved. A rational quadratic pcurve per quarter would be exact. Whether that is worth a closed form in `pcurve_of` is for FT5's owner.

### 13.72 BR12 as built (11-29)

Every pcurve kind now has a certified enclosure over a parameter range. Before, `Tree::build`
(scx-brep `boundary.rs`) boxed a piece by the interval evaluator, `point_over`, and the area
sign used `jet_over` over an interval. For a NURBS pcurve both were too wide or infinite, and
an `OnChart` pcurve went through its 3-D curve's interval evaluator.

How it works.

- **`Curve::enclose_over(a, b)` and `Curve::enclose_jet_over(a, b)`**, with the same pair on
  `Curve2` and on `OnChart`, are the new public calls. They take a range `a < b`, not an
  interval of `t`. Every other kind returns what `point_over` and `jet_over` (from above)
  returned, bit for bit.
- **A NURBS curve's control hull** (scx-curve `hull.rs`). On each knot span the range meets,
  the Bezier points over the span's part of `[a, b]` are the blossom values
  `f(a, ..., a, b, ..., b)`, each by de Boor's recurrence in `Ivl`. With every weight of a
  piece positive, the box of the points divided by their weights holds the curve.
  - The derivative is the hull of `p (Q[j+1] - Q[j]) / (b - a)`. For a rational piece it is
    `(A' - w' C) / w`, each factor its own hull.
  - A weight at or below zero, a range that is not finite, or a box that is not finite gives
    `None`. The caller then keeps the interval evaluator's enclosure, so nothing is
    loosened.
- **`OnChart`** applies the chart's inverse to the 3-D curve's `enclose_over` (or
  `enclose_jet_over`) box. The body of `jet_over` became `chart_jet`, which takes the 3-D jet
  as given, so `jet_over` is the same code and bits as before. A 3-D box that meets the
  chart's axis still encloses only in pieces. The halving already in `enclosed` and
  `strip_box` handles that (13.40).
- **Callers.**
  - In scx-brep: `enclosed` in `Tree::build`, `halve` (a new `Seg::enclose_range`), the
    generic arm of the area sign, and `cells.rs`'s edge box.
  - In scx-mass: `strip_box`.

Case for and against each choice.

- **The hull rather than a tighter interval evaluator.**
  - For: it is certified by convexity alone. It shrinks quadratically with the range, where
    the interval evaluator shrinks linearly from a width set by the basis functions'
    dependency. With positive weights it is never infinite, where an interval evaluation of a
    rational span of more than a quarter turn reaches weight 0.
  - Against: it costs `O(p^3)` per span and range, against `O(p^2)` for an interval de Boor.
    A range over many spans joins one piece per span.
  - Measured below: no change in the suites' total box cost.
- **The derivative hull for the area sign.**
  - For: it is the actual fix for the scx-repair truths' `NoBox`. There the boxes enclosed,
    but the sign of the area stayed undecided. Over AREA_REFINE its interval went from
    about ±4.5e9 to ±2.8e8, shrinking only as O(h). With the hull it decides at once.
  - Against: the rational form, `(A' - w' C) / w`, is wider than the true derivative's hull,
    because `C` and `w` are enclosed apart. It is sound, and it is tight enough here.
- **A new pair of calls, not a change to `point_over`.**
  - For: `point_over` takes an interval of `t`, which may come from another enclosure, and
    its other callers keep their bits.
  - Against: there are two ways to enclose a curve. The range form is the one for a
    parameter range.
- **Fallback, not refusal, for non-positive weights.**
  - For: a piece the hull cannot hold is no worse than before.
  - Against: such a piece can still leave a face without a box. None is in the suites.

Workarounds removed.

- **RP2's polylines** (13.47; `scx-repair/tests/truths.rs`, and RP4's copy in `ends.rs`).
  `volume` and `area` are now `scx_mass::volume` and `scx_mass::area`.
  - On the base (aefaf374), 7 of these tests fail `NoBox` with scx_mass: `a_cut_ends_on_its_exact_vertices`,
    `two_cuts_on_one_edge_are_bounded_by_their_sum`, and 5 hip-roof heals in `ends.rs`.
  - With BR12 all 27 pass.
  - `truths.rs` asks for relative accuracy 1e-12.
  - `ends.rs` asks for 1e-9. At 1e-12, the healed face of `a_nurbs_ridge_is_squeezed` (cubic
    ridge and hips) stops with `StepControl`: the integration, not the box. The test's bound
    is the area times the largest edge bound, about 1e-4 relative, so 1e-9 does not weaken
    it. This is listed below.
- **BO26's tilted ball** (13.52; `scx-boolean/tests/corner_ball.rs`). The tilted runs are
  now judged by `contract` and the mass, like the others, and `try_run` lost its `checked`
  flag.
  - They also pass on the base. The hold was stale: by the base, the `OnChart` sections
    already boxed (23 builds with `OnChart` or NURBS pieces, all boxed, in the base count).
  - BR12 did not lift it; it only found it.
- **MK10's quarter-turn walls** (13.57; `scx-make/src/loft/section.rs`, `quarter` removed).
  The circle loft's cylinder is one wall and three faces, as in the pin. The test
  `stacked_circles_loft_to_the_cylinder` now asserts 1 wall and 3 faces, not 4 and 6. Its
  volume, area and certificate checks are unchanged and pass.
  - This also passes on the base, so the cut was stale too. Most likely 13.40's halving had
    already boxed these edges.
  - The quarter-turn spans inside the loop curve (`loft/nurbs.rs`) and in `nurbs_form.rs`
    stay. They are the conic's representation, since a rational quadratic arc needs less
    than a half turn per span, not a box limit.

Remaining.

- **scx-mass at 1e-12 on the squeezed cubic ridge** gives `StepControl` (above). This is an
  integration limit of a thin face, not a box limit.
- **6 boundary builds in `scx-check`'s `contract.rs` have no box** in both counts. Their
  sign is decided; they are the tests' faces whose region has no box by design. They are
  unchanged.
- **A NURBS piece with a weight at or below zero** keeps the interval evaluator's
  enclosure.

Before and after. The counts come from a throwaway timer and counter round
`Boundary::made`, not committed. The run was `cargo test --release -p scx-mass -p
scx-check -p scx-boolean` on one machine.

| | box builds | time | failed | undecided | no box |
|---|---|---|---|---|---|
| base | 68,720 | 469.8 ms | 0 | 0 | 6 |
| BR12 | 68,720 | 463.7 ms | 0 | 0 | 6 |

- Builds with a NURBS or `OnChart` piece: 1,154 in 112.0 ms before and 1,155 in 109.8 ms
  after (algebra 1,120 and 1,121; corner_ball 23; unit tests 11).
- The added scx-repair binaries, which were not measurable before, take 431 builds in
  4.9 ms.
- No suite's count or cost moved beyond noise.

Tests.

- Added in scx-curve `hull.rs`:
  - `the_hull_holds_the_curve_and_shrinks`: over a two-span cubic and a rational quarter
    circle, the hull over four ranges holds 65 sampled points and derivatives each, and it
    narrows by more than 5 times from a range of 0.1 to one of 0.01.
  - `no_hull_without_positive_weights_or_a_range`.
- Changed:
  - `stacked_circles_loft_to_the_cylinder`, to one wall.
  - `corner_ball`'s `judge`, to check the tilted runs.
  - The truths' and ends' measures, to scx_mass.
- No test was removed.

### 13.74 RP5b as built (11-29)

The sew's `TooFar` search over a grid, not all pairs (`scx-repair/src/sew.rs`, private; no API change).

What changed. RP5 compared every pair of open edges' boxes (n(n-1)/2 budget charges) and ran the certified gap search on those within the ratio limit. Now `candidate_pairs(boxes, limit)` names the pairs: each open edge's box, grown by half the limit, is entered in a grid whose cell is the larger of the limit and the median box's longest side; two boxes within the limit share a cell. Pairs come out in `(i, j)` order from a set, so the loop that follows (the nearest partner by strict `<`, the first pair winning a tie, then the mutual and `i < j` rules) sees the same pairs in the same order as before and gives the same items. A box in more than 64 cells (a long edge) is paired with every other box. The box-distance test stays, so the grid is only a filter; the budget is charged per candidate pair, not per pair of the body.

Decisions.
1. **A grid, not a sweep over sorted boxes.** For: a sweep along one axis is quadratic for edges lined up on it (a row of patches), a grid is level in every direction; the cell size comes from the data, so the zone never decides it. Against: a median-sized cell is wrong for a body of very mixed edge lengths (long edges go to the all-pairs list; a body of mostly long edges is still quadratic).
2. **The budget charges candidates.** For: the charge follows the work done. Against: `report.work` of a sew with a `TooFar` search drops (below), and a budget set just under the old work now suffices: the work is a metric, not a result.
3. **The all-pairs scan stays in tests only.** `too_far_with` takes the pair source as an argument; production passes `candidate_pairs`, the unit tests pass every pair.

Tests (unit, in `sew.rs`; the 8 sew tests and 7 repair tests unchanged and pass):
- A split grid of n x n squares 0.05 mm apart (zone 1e-4, gap 0.01; 4 n² open edges, 2 n (n - 1) facing pairs): the items by the grid equal the items by all pairs, for n of 2, 4 and 8.
- 300 scattered boxes (some long) over 6 rounds: the candidates in order, once the box test is applied, are exactly the pairs of boxes within the limit.
- Candidates per open edge stay level as n grows (n of 4 and 16; 64 is an `#[ignore]` test, about 100 s).

Measured (throwaway counts in the tests; the box-and-lid fixtures of `sew.rs` have 8 open edges and are unchanged):

| n | open edges | pairs before | candidates after | `work` before | `work` after |
|---|---|---|---|---|---|
| 4 | 64 | 2,016 | 444 | 10,216 | 8,644 |
| 16 | 1,024 | 523,776 | 6,804 | 690,376 | 173,404 |
| 64 | 16,384 | 134,209,536 | 107,124 | 137,025,736 | 2,923,324 |

`work` here is the too-far search's alone (pair charges plus gap searches). Candidates per open edge: 6.9, 6.6, 6.5.

Open questions:
- A body of mostly long open edges (a few large faces) stays quadratic in the long list; a bounding-volume tree would cover it.
- The stitch's own cost on thousands of pieces is not measured here (the 64 x 64 test spends most of its 100 s building the patches).

### 13.63 PK4 as built (11-28/29)

PK4 (77 row PK4) adds the in-volume procedural kind: a surface carried through a volume map where no VM2 rule names an exact image.

What was built:

- **`scx_surface::InVolume`** and `Definition::InVolume(InVolume)`. The value holds the base surface, the `VolumeMap`, an affine `place` (the identity until the surface is transformed), a reversal flag per direction, the uv box the net covers, the aim, the fitted net and its bound.
  - The definition is `S(u, v) = place(map(base(±u, ±v)))`. Its uv is the base's, each reversed direction negated, so a face's pcurves carry over unchanged (77's "the face's pcurves unchanged").
  - `InVolume::new(base, map, over, aim, budget, stop)` fits the net once with FT7's `approximate` (bicubic, `SurfaceAim { within: aim }`) over `over`, the face's uv box. The bound is FT7's certified largest cell bound.
- **`VolumeMap::image_over(s, near, over, aim, budget, stop)`** is the `NotExact -> InVolume` step that 75 §13.31 left to PK4.
  - A rule's exact image is returned unchanged, with no fit and no budget spent.
  - `NotExact::NoRule` becomes `Image::Exact { surface: Surface::Procedural(in-volume), uv: Uv::Same }`.
  - A broken image (`MeetsAxis`, `OnCut`, `OutsideDomain`) is passed through: the in-volume kind does not mend a map that is invalid on the face.
- **Points, enclosures and jets read the definition.**
  - `eval<T: Trig>` cuts each direction of a box at the base's own breaks (an analytic kind's quarter arcs, a procedural base's cuts) and joins the pieces. A NURBS base cuts at its knots in the new `NurbsSurface::point_over`.
  - The partials come from the same code run in `Ser`, a truncated two-variable Taylor series to total order 6 (`procedural/series.rs`). Past order 6 the partials are NaN.
- **Two lower-level additions:**
  - `scx_nurbs::KnotVector::values_over(span, u)`: the basis of one span over any `Ranged` scalar.
  - `scx_nurbs_surface::NurbsSurface::point_over(uv, side)`: the point over any `Ranged` scalar, each direction cut at its knots. In `f64` it is `point` bit for bit.
- **`reversed` and `transformed` do not refit.**
  - `reversed` flips the direction, negates the box and reverses the net exactly, keeping the bound.
  - `transformed` takes any finite affine map. The net's control points are mapped, and the bound grows to `|A|_F b + delta`. `|A|_F` is the Frobenius norm of the linear part, and `delta` is the largest gap, in outward intervals, between a mapped control point (a rational one through its weight) and its exact image.
- **Errors:**
  - `ProceduralError::Fit(ApproximateError)` carries the fit's own kind (`Refused`, `Exhausted`, `Cancelled`, ...) and is its `source`.
  - `ProceduralError::NotWithin { bound, ended }` (`Exhausted`) is a search that ended past the aim (`Cap`, `Floor`, `NoRoom`).
  - `to_nurbs` refuses the kind with `Inexact`, as for a sweep, and `invert` polishes against the definition as for a sweep.
  - `ApproximateError::kind` became `const` so that `ProceduralError::kind` and `SurfaceError::kind` stay `const`.

Decisions:

- **The value is a struct, not 77's two-field variant `InVolume { base, map }`.**
  - For: a reversed or transformed surface must stay the same surface without a refit. A NURBS-free definition needs the flips and the placement to do that. The net, its box and its aim belong to the value, as a sweep's do.
  - Against: the variant is larger, and `Procedural` keeps its own copy of the net alongside the `Arc` in `InVolume`, so memory is duplicated (accepted for now).
- **The aim is an `f64` in model units, as `image_curve` and FT7 take it, not a `Resolution`.** DF2 picks the face's value.
- **One uniform bound.** FT7's per-cell bounds are not kept: `Procedural` has one bound. Per-cell bounds for `net_over` are a follow-up, if DF2's boxes show a need.
- **Points read the definition, not the net (77 §9's row says "the net for every query within its bound").**
  - For: measured, a definition point costs 0.05 to 0.11 us, about the net's 0.07 to 0.09 us, because the definition is the base's closed form plus the map's. Reading the net would only add its bound to every answer.
  - Against: none was measured. Boxes, hulls and inversion use the net through PK1's `net_over` rule, as for the other kinds.
- **The jets come from a forward series rather than the chain rule written out per map.**
  - For: one evaluator serves points, intervals and jets, so they cannot disagree. Nested maps and chains need no new code.
  - Against: about 1.2 to 4 us for a `jet<2>`, and the order is capped at 6.
- **Nested in-volume bases are allowed**, with no flattening of a chain of in-volume surfaces into one map chain.
- **`Image` gets no new variant.** It is not `non_exhaustive`, and `Exact { Procedural, Uv::Same }` says what the caller needs: an exact surface whose uv is unchanged.

Tests:

- `procedural/in_volume/tests.rs` has 8 tests, all against the closed form `map(base(uv))`:
  - `bent_oblique_plane_is_its_definition`: a plane with normal `(1, 1, 1)` under a bend. It checks `NoRule`, points, the net within its bound at aim 1e-6 over many spans, an interval box enclosing samples, and jets to order 2 against central differences.
  - `twisted_offset_cylinder_is_its_definition`: a cylinder off the twist axis, its box crossing quarter-arc breaks.
  - `line_along_twist_axis_is_the_helix`: the plane `x = 3` under a twist. Each line `y = c` parallel to the axis maps to `(3 cos t - c sin t, 3 sin t + c cos t, z)`, `t = 2 pi z / p`, to 1e-12.
  - `bend_then_unbend_is_the_base`: the chain bend then unbend gives the base's points to 1e-12.
  - `reversed_and_transformed_map_every_point`: both reversals, through their uv map, keep the net within the bound and keep the jets. A shear-and-scale map, not a similarity, maps every point with the net within the grown bound.
  - `image_over_keeps_the_rules`: a plane square to the bend axis and a cylinder coaxial with a twist stay exact (a plane, and the same cylinder with no budget spent). An oblique plane becomes the in-volume kind in the same uv.
  - `nurbs_base_is_its_definition`: a bicubic-by-quadratic NURBS base, with jets at two points.
  - `refusals_are_typed`: a negative aim gives `Fit(Aim)` `Refused`. A 10-unit budget gives `Fit(Exhausted)`. `to_nurbs` gives `Inexact`.
- `series::series_partials_match_closed_forms`: `sin(uv)`, `sqrt`, `atan2`, `1/u`, `cosh`, and NaN past the order.
- `scx-nurbs` `values_over_is_the_basis`: bit for bit against `basis`, an enclosure in intervals, and `None` off the spans.
- `scx-nurbs-surface` `point_over_is_point_in_f64`: bit for bit, rational and not, inside and outside the domain.
- `scx-nurbs-surface` `point_over_encloses_the_box`: boxes across knots, an infinite box, and NaN.
- The map round trips and the map derivatives are VM1's tests and are not repeated.
- The tests' aim is 1e-3, except the bent plane's 1e-6, so the debug build's fits take seconds. The three slowest take 7 to 13 s in debug.

No test was removed.

Measurements. Release build on the build box, on one core, `approximate` called directly on each truth's source. An evaluation is one point or one box jet (FT7's budget unit). Every row ended `Within`.

| truth | box | aim | spans (u x v) | fits | evaluations | ms | ms per span |
|---|---|---|---|---|---|---|---|
| bent oblique plane | 4 x 4 | 1e-3 | 1 x 1 | 1 | 208 | 2.6 | 2.6 |
| bent oblique plane | 4 x 4 | 1e-6 | 16 x 8 | 5 | 41,445 | 383 | 3.0 |
| twisted offset cylinder | 0.6 turn x 3 | 1e-3 | 30 x 4 | 9 | 16,174 | 162 | 1.3 |
| twisted offset cylinder | 0.6 turn x 3 | 1e-6 | 516 x 64 | 19 | 1,936,659 | 21,708 | 0.66 |
| twisted plane (helix) | 2 x 10 | 1e-3 | 1 x 8 | 4 | 1,296 | 15 | 1.8 |
| twisted plane (helix) | 2 x 10 | 1e-6 | 1 x 32 | 6 | 22,104 | 262 | 8.2 |
| bend then unbend | 4 x 4 | 1e-3 | 2 x 1 | 2 | 1,188 | 13 | 6.7 |
| bend then unbend | 4 x 4 | 1e-6 | 32 x 16 | 6 | 156,620 | 1,803 | 3.5 |
| bent NURBS | unit | 1e-3 | 14 x 4 | 6 | 32,568 | 456 | 8.1 |
| bent NURBS | unit | 1e-6 | 221 x 32 | 15 | 4,325,823 | 59,998 | 8.5 |

Per query, on the surface built at 1e-6:

| truth | definition point | net point | `jet<2>` | box enclosure |
|---|---|---|---|---|
| bent oblique plane | 0.05 us | 0.08 us | 1.2 us | 0.44 us |
| twisted offset cylinder | 0.07 us | 0.09 us | 2.0 us | 0.70 us |
| twisted plane | 0.05 us | 0.08 us | 1.3 us | 0.56 us |
| bend then unbend | 0.08 us | 0.07 us | 2.2 us | 0.62 us |
| bent NURBS | 0.11 us | 0.08 us | 4.1 us | 1.5 us |

**Queries that fall through to the definition.**
- By construction, every point, jet and enclosure query reads the definition. Box, hull and inversion queries inside the net's box read the net (PK1's rule).
- 77 asks for this count on SP6's corpus. That corpus has no in-volume faces until DF2 builds them, so there is nothing to count yet.

Deviations from 77:
- The value's shape (above).
- `Image` has no `Procedural` variant; `image_over` returns `Exact` with `Uv::Same`.
- Points read the definition.
- The aim is an `f64`.
- No in-volume curve kind: an edge's image is VM2's certified fit (`image_curve`), as 75 §13.31 planned.

Open questions:
1. **The fit over-refines where the definition's enclosures are loose.**
   - Bend then unbend is the identity on a plane, which one span fits. At 1e-6 FT7 still takes 32 x 16 spans.
   - The offset cylinder twisted takes 516 x 64 spans at 1e-6. A cubic's error falls as `h^4`, so scaling its 30 x 4 at 1e-3 predicts about 170 x 23, and it takes about 3 times that each way.
   - The cause is FT7's default `partials_over`: two `Jet2` passes with the other variable an interval. These lose the dependency through the map's and the arcs' rational formulas, so `sup |g_uu|` stays wide.
   - An in-volume override is the lever: the map's jets over the base's hull, or a `Ser` over intervals. So is 75 §13.53's per-cell skip.
   - The worst row costs 22 s at 1e-6. DF2 should measure its faces' aims before choosing.
2. **Per-cell bounds.** If DF2's boxes need a tighter `net_over` than the largest cell's bound, `InVolume` should keep FT7's cells.
3. **The duplicate net.** `Procedural` and `InVolume` each hold one: one `Arc` shared between them would halve the memory. That needs `Procedural`'s net to become an `Arc`, which touches PK1's kinds.
4. **Which aim DF2 passes.** The face's tolerance, or the body's resolution. The rows above suggest 1e-6 on a 4 x 4 face is affordable for planes and costly for offset round faces until question 1 is solved.

### 13.75 DF3b as built (11-29)

Fixes the two false refusals DF3 left as ignored tests (§13.73). Both ignored tests are now plain tests in `scx-deform/tests/jacobian.rs`, strengthened to check the volume; no bound anywhere was loosened.

**1. VM2's alignment is judged by position (`scx-surface`, `volume_map.rs`, `volume_map/curve.rs`).**
- Cause: `made::block` (and any body built from vertices) gives each edge a line from the two vertices, so the direction leans off its axis by `eps |p| / length`. `ALIGNED` (16 eps) judged the direction's angle alone, so a short edge far from the origin (u 30, length 0.25) matched no rule and the body was `Unsupported(Curve)`.
- Change: `leans_within(lean, reach, scale)` is `lean <= ALIGNED * max(1, scale / reach)`, i.e. the lean passes if its far end lands within `ALIGNED * scale` of the axis line (`lean * reach <= ALIGNED * scale`), and is never stricter than before. `reach` is the line's span (`|dir| * max |t|` over the edge's interval) or a circle's radius; `along_axis_over` applies it to the two off-axis components. Used for every line and circle direction test in the bend, twist and unbend curve rules (the unbend's plane-square and flat-circle tests too). Position tests (`small(.., scale)`) are untouched. The surface rules still judge a frame's axes by the angle: a frame is not built from vertices.
- For: a long edge keeps the old bound exactly (`reach >= scale` gives the bare angle); only a short edge is let through, and its image is the map of the line itself, so the lean's effect on the far end is under `ALIGNED * scale` times the map's own stretch, below what the recorded accuracy already grows by. Against: the position tolerance scales with `scale` (the origin's distance), not the edge's size, so a very short edge far away accepts a lean that would be a visible angle (1e-8 over 1e-6 passes); the angle test would call that a different line. It is still within rounding of its own coordinates, which is what the vertices carry.
- Test: `curve/tests.rs::alignment_is_judged_by_where_the_far_end_lands`: lean 6e-14 over a span of 0.25 at u 30 is a rule's image (ends equal the map of the line to 1e-12); the same lean over a span of 30 is `None`; lean 1e-6 over 0.25 is `None`. The lean is out of the plane `v = v0` so DF1b's slanted-line rule does not take it.

**2. The stretch bound comes from the edge's own enclosure (`VolumeMap::stretch_curve`, `deform`).**
- Cause: `deform` bounded an edge's stretch over `edge.bounding_box()`, a world box, which `stretch` turned into the map's frame. A world box of a tilted edge is wider than the edge in the map's frame; for a small sector in a skew frame (u 2, d 0.4) it contains the unbend's axis, and the body was `MeetsAxis` though no point of it is near the axis.
- The brief proposed treating an on-axis point as degenerate but valid where det J >= 0. That does not apply: the unbend's det J is `d / r`, infinite on the axis, and the map is undefined there, so a box that truly reaches the axis stays `None`. The fix is to stop enclosing more than the edge: `stretch_curve(curve, over, pad)` takes the edge's points in the first step's frame from their local form (a line `o + t d`, a circle `o + r cos t x + r s sin t y`, the frame's rotation applied to the constants in `f64`, `16 eps` slack for it, then `pad` for the edge's accuracy and the zone, rounded outward), so the interval carries only the parameter and no dependency across the rotation (the rotation applied to an interval world point widens a skew line by its whole span). The chain's carried enclosure then runs as before. Other curve kinds return `None` and `deform` falls back to the world box, so no case that worked before is refused.
- For: tight for lines and arcs; the unbend's axis is still refused where an edge truly reaches it (`stretch_curve` of a line on the axis is `None`). Against: an arc concentric with the axis is bounded by interval sine and cosine, which lose their tie (radius 2 over 1.5 rad gives `d / 0.14`, not the exact `d / 2`), so it is safe but loose.
- Tests: `stretch/tests.rs::a_curves_own_enclosure_is_tighter_than_its_world_box` (a bend-then-unbend chain's world box is `None`, the line's own enclosure gives 5.0; a line on the axis is `None`; an arc's bound is finite and above 1); `jacobian::a_small_bent_block_is_unbent` (two calls, a chain, and a 2 rad sector; the unbent volume equals the block's) and `a_thin_block_far_from_the_axis_is_bent` (volume equals the closed form).

**Added work** (release timer, 20,000 repeats, a 12-edge block at d = 10 in a skew frame; throwaway, not committed):

| path, per body | before: cached box + `stretch` | after: `stretch_curve` |
|---|---|---|
| bend | 1.84 us | 1.49 us |
| bend then unbend chain | 3.20 us | 2.89 us |

That is, 12 line edges: each takes one local enclosure (three interval multiply-adds and widenings) instead of a cached box read and the rotation of an interval box into the frame (nine interval multiply-adds), then the same `stretch_through`. The first read of an uncached box costs more than either. Circles add one interval `sin_cos` per edge. In the curve rules, `leans_within` adds one division per axis test (two or four per line or circle), no allocation; no rule is tried that was not tried before, and the fallback to the world box runs only for kinds with no local form or a `None`. Nothing was timed on the alignment change; its count is the two to four comparisons above.

**Tests run:** 329 in `scx-deform` and `scx-surface` pass (DF3's merge left 311 passing and 2 ignored), the two ignored among them; `diff t_surface` passes (5); no difftest group compares the volume maps (the pin's are ported as truths in `scx-surface`), so there is none further to run. `xtask fast` and workspace clippy were left to the coordinator's gate by instruction; clippy `-p scx-surface -p scx-deform --all-targets -D warnings` was run on the changed crates.

Open questions:
1. An arc about the unbend's axis has a loose bound (above). A closed form for `min r` over a circle in the map's frame would make it exact.
2. Surfaces' frame alignment still uses the angle (`along_axis`). A surface built from vertex-derived frames far from the origin would need the same reading with its extent as the reach.
### 13.77 BR12b as built (11-29)

BR12 left scx-mass stopping with `StepControl` at relative accuracy 1e-12 on the healed
face of `a_nurbs_ridge_is_squeezed` (13.72). BR12b finds the cause and removes it, and
`scx-repair/tests/ends.rs` now measures at 1e-12.

The cause.

- It is the outer integral, the K7 rule over the face's pcurves, not the strip or the inner
  integral. It fails on the squeezed ridge's pcurve, in its first knot span, by halving to
  the depth bound (48) at a piece of width about 1e-15 near `t = 3.4e-14`.
- The samples there are the integrand `-G d.x`. `G` and the point are stable, but the
  pcurve's derivative `d.x`, about 1e-4, wanders by about 2e-14 between neighbouring
  samples: 2e-10 of itself.
- The derivative is `Σ N'_i P_i`. The ridge's control points are about 7 from the origin and
  1e-4 apart, so the sum's terms are about `7 p / Δknot` and cancel to 1e-4. The sum keeps
  the terms' rounding, about 1e-14, which no halving resolves.
- The step control had no way to see it. The outer integrand reported no rounding, and its
  error modelled the derivative's rounding as `gamma(8) |d|`, a relative bound, which is
  10^5 times too small here. So the rules' difference (1.3e-29 on that piece) stayed above
  both the accuracy's share (5e-32) and the rounding pass's `64 eps` of the integrand's
  size (7.5e-33) at every depth.
- The coordinator's three guesses: not a step floor fixed in parameter (the depth bound is
  relative, by halving); close to the second, an estimate that stalls at rounding, but the
  rounding is the pcurve derivative's cancellation, not the strip box's; not the knots (the
  windows already end at every knot, and the curvature is resolved long before).

What was built.

- `derivative_rounding(curve, a, b)` in `face.rs` bounds a NURBS pcurve's derivative
  rounding over a window from its control polygon: on a span `Σ |N'_i| <= 2 p / g`, `g` the
  least `U[j + p] - U[j]` of the degree `p - 1` functions there, times the largest
  coordinate of the span's `p + 1` points, times `gamma(4 p + 8)` (the basis recurrences and
  the sum). A rational curve bounds the numerator's and the weight's derivatives alike and
  adds the quotient's terms, each over the least weight. It is computed once per window, so
  the samples pay one product each.
- The outer integrand writes `|G| times that bound` as its samples' rounding, for NURBS
  pcurves only. The kronrod rule already adds `2 half m` of a piece's largest rounding `m`
  to its error.
- `Tol::within_rounding`: where set, a piece also passes when the rules differ by at most
  `SAMPLE_PASS = 4` times the half width times `m`. The weights of each rule sum to 2 on
  `[-1, 1]`, so samples each off by at most `m` move the difference by at most `4 m half`.
  Only the outer pcurve integral sets it.
- 1e-12 is reachable on that face: the polygon rounding it adds to the stated error is far
  below the request, and the test's volume and area checks pass. No typed "out of reach"
  reason was needed.

Choices.

- **Bound the pcurve's rounding, do not change its evaluation.**
  - For: the hodograph form (differences of points, which are exact for close points)
    would remove the noise. But it changes the bits of every NURBS derivative in the
    kernel, in scx-nurbs, far outside this task.
  - Against: a thin pcurve far out still integrates to its rounding, not past it. Here
    that is far below the request, so the certificate is honest and the request is met.
- **Scope the new pass to the pcurve integral (`within_rounding`).**
  - For: the first build applied it to every integral. The inner integrand's reported
    rounding is a smooth size held by its largest, far above its values' noise. There the
    pass fired 2.9 million times across scx-mass. Far-out faces stopped reaching the
    noise retry and stated errors up to 500 times larger (`a_small_cube_very_far_out`
    1.4e-6 to 7.3e-4). Scoped, scx-mass and scx-check are the same bits.
  - Against: an integrand with a real noise bound elsewhere does not get the pass until it
    is set there too.
- **The polygon rounding always goes into the error, not only where the pass fires.**
  - For: the derivative's rounding is real at every sample. The old `gamma(8) |d|` left it
    out wherever the points are large against the derivative.
  - Against: stated errors on faces with NURBS pcurves grow by a rounding-sized amount.
    At 1e-9 the five hip-roof tests' summed stated errors grow by 1.2e-5 to 1.8e-4 of
    themselves, and the two sliver tests' by at most 2e-10 of themselves. Values, steps
    and strips are the same bits. This bound loosens on purpose: it was not honest before.
- **A pass, not a retry at a coarser accuracy (the face's `reachable` path).**
  - For: the noise belongs to a pcurve piece of one edge, not to the face's coordinates. A
    retry would hold every piece of the face to the noise and loosen its whole error.
  - Against: none found.

Before and after. Throwaway counters (not committed), with each test counting
kronrod calls, pieces (steps) and strip samples, and hashing every integral's value and
error bits. Run: `cargo test --release -p scx-mass -p scx-repair -p scx-check`.

| suite | calls | pieces (steps) | strip samples | sample passes |
|---|---|---|---|---|
| scx-mass, base | 556,642 | 5,459,052 | 10,878 | |
| scx-mass, BR12b | 556,642 | 5,459,052 | 10,878 | 0 |
| scx-check, base | 155 | 253 | 0 | |
| scx-check, BR12b | 155 | 253 | 0 | 0 |
| scx-repair, base (ends at 1e-9) | 88,560 | 98,790 | 12,656 | |
| scx-repair, BR12b (ends at 1e-12) | 207,476 | 235,018 | 14,924 | 2,256 |

- scx-mass and scx-check: every value and error is the same bits.
- scx-repair: the whole change is the five hip-roof tests in `ends.rs` asking for 1e-12.
  BR12b with `ends.rs` at 1e-9 has the base's calls, pieces, strips and value bits, with
  error bits changed in those five tests and in the two sliver tests (above).
- At 1e-12, per test (calls / pieces / strips / passes): cubic hips 21,769 / 24,721 /
  1,176 / 0; rational hips 128,169 / 146,489 / 2,352 / 2,232; the squeezed ridge 21,897 /
  24,849 / 1,176 / 24; a cluster on one hip 16,675 / 18,889 / 1,008 / 0; the empty piece
  8,259 / 9,339 / 322 / 0. On the base the ridge stops with `StepControl`.

Tests.

- Added in scx-mass `kronrod.rs`: `noise_within_the_reported_rounding_passes`. A line plus
  a deterministic noise of 1e-9, reported as rounding, asked for 1e-14. Without
  `within_rounding` it is `Fail::Step`; with it it is accepted, and the stated error covers
  the miss and stays within 16 times the noise.
- Added in scx-mass `face.rs`:
  - `a_short_pcurve_far_out_has_its_polygons_rounding`: a cubic Bezier 1e-4 long at
    (5, 7.07). Over 999 samples the derivative misses by more than `gamma(8) |d|` (the old
    model) and by less than the polygon bound, which is over 1000 times the old one.
  - `the_bound_covers_weights_and_ends`: a rational curve's bound is at least its
    polynomial one, a window past the domain is held to the end spans, and a window inside
    one span is held by that span.
- Changed: `ends.rs` measures volume and area at 1e-12, not 1e-9.
- No test was removed.

### 13.66 MK11b as built (11-29)

Builder MK11b: `scx_make::gordon(us, vs, doc, budget, stop) -> Result<Made<GordonFaces>,
PatchError>`, the Gordon surface of a network of u-curves and v-curves (row 981, the pin's
`nurbs::gordon`), in `crates/scx-make/src/patch/gordon.rs`. It reuses MK11's machinery:
`PatchSide`, each curve's exact NURBS form (`form_of`, extracted from `looped`), homogeneous
`NurbsCurve<4>`, `CompatibleCurves`, `span_bound` certificates and the whole-domain face.
`GordonFaces { face, us, vs, fit }` carries the face, one proved bound per given curve and
`GordonFit::Exact` or `Refitted { points }`. `MIN_CURVES` 2 and `MAX_CURVES` 64 a family (the
pin's limit). Coons' net writer moved into a shared `from_net` (positive weights or
`Unsupported(Weights)`, polynomial when every weight is 1), which both use.

- **Crossings: our own search.** No NURBS curve-curve intersector exists in the workspace,
  so the crossings are found by subdividing both curves' parameters under `point_over::<Ivl>`
  boxes: a pair further apart than the zone is dropped, the larger box halved until both
  diagonals are within the zone; the leaves are grouped into runs touching on both curves,
  and each run's crossing is the Gauss-Newton closest pair from its best leaf, clamped to the
  run; a run whose pair is further than the zone apart is a near miss. One budget unit per
  pair of boxes, polls stop. More than `MAX_LEAVES` (4096) leaves is `Touching { u, v }`
  (curves running together).
  - For: enclosures cannot miss a crossing within the zone; one search for lines, conics and
    free curves; the budget bounds it.
  - Against: a tangential crossing makes long runs and costs leaves; a general
    curve-curve intersector (Step 5's, when it lands) should replace it.
- **Network refusals.** `PatchRefusal::Curves { us, vs }` (family sizes),
  `Crossings { u, v, count }` (not exactly one crossing), `Touching { u, v }`, `Order(i)`
  (a curve's crossings neither rise nor fall), `Overhang(i)` (a curve runs past an outer
  curve of the other family by more than the zone), `PastTolerance { bound }`; per-curve
  indices count the u-curves first, then the v-curves. A curve whose crossings fall is
  reversed, not refused.
  - For: each refusal names the curve or pair at fault; reversing is lossless.
  - Against: one combined index is less obvious than `(family, index)`; it matches
    `Gap`'s join index style and keeps the enum small.
  - Overhang is refused, not trimmed. For: trimming changes the given curve and would need a
    subcurve proof. Against: networks drawn with overrun ends must be trimmed by the caller.
- **Exact path.** Common parameters are the means of the curves' own crossing parameters,
  ends exactly 0 and 1; each curve's parameter is mapped affinely onto `[0, 1]` (no standard
  form). Where every curve meets its crossings at the common parameters within the zone, and
  the homogeneous weights there are separable (`a_k w_C = b_l w_D`, checked to relative
  1e-10), the curves are scaled by `a_k` and `b_l` and `S = L1 + L2 - T` is built in
  homogeneous coordinates: `L1` the u-curves made compatible and skinned across `v`
  (`interpolate_rows`, degree `min(3, m - 1)`), `L2` likewise across `u`, `T` the tensor
  interpolant of the crossings at the same degrees and knots, the three made compatible and
  summed. Every given curve is then the surface's iso-curve, certified between crossings
  with the exact (affine) correspondence; a certificate past the zone falls to the refit.
  - For: lines, quadrics, arcs and conics come back exactly, rational included; the scaling
    is what makes arcs exact at their mid-points (weights `cos 45 deg` at both curves).
  - Against: no standard form, so a rational curve's crossings must already sit at
    compatible parameters; the pin also refuses rational curves.
- **Refit path.** Otherwise both families are refitted: each curve is reparameterised by
  the monotone cubic (Fritsch-Butland) from the common parameters to its own crossing
  parameters, sampled at `points` a span (the crossings themselves at the middles of the two
  curves' crossing points), and interpolated at its own degree as a polynomial curve
  (`fit::interpolate`). Each given curve is certified against the surface with nodes at every
  sample site (the map is not affine between crossings); the first failure doubles the
  points, 8, 16, 32, 64, then `PastTolerance` with the worst bound of the last round.
  - For: the certificate, not the fit, decides; the given curve is what is bounded.
  - Against: the pin refits only the incompatible family (deviation): refitting both keeps
    the crossings consistent at the common middles and costs one more fit per curve; a
    rational network that fails the exact path is approximated polynomially.
- **Errors.** `PatchError::Fit(SurfaceFitError)` (kind Defect, `patch_fit`): the skins' fits
  should not fail on validated data.
- **Measured against truth.** Lines on `z = x y` (middle v-curve given reversed): `Exact`,
  sampled surface on `z = x y` to 1e-12. Parabolas on `z = x^2 - y^2` (v-curves at
  `x = -1, 0.5, 1`, uneven): `Exact`, on the quadric to 1e-12. Three quarter arcs (`r = 2`,
  `z = 0, 1, 3`) and three lines: `Exact`, radius 2 to 1e-12 over the patch. A slanted
  quadratic v-curve on `z = x y` (crossings off the common parameters): `Refitted`, sampled
  iso-curves at every given curve within the zone. A flat 4 x 4 square grid: its square.
  Refusals: one curve a family `Curves`, a pair missing and crossing twice `Crossings` 0 and
  2, `Order(0)`, `Overhang(1)`; stop and an empty budget `Stopped` and `Exhausted`.
- **Work before and after.** Coons unchanged but for the shared `from_net` (same code moved);
  all prior scx-make tests pass. Added work, by throwaway timers (release, 50 runs each, not
  committed): a 3 x 3 network of lines 0.86 ms and 1723 budget units (`Exact`, net 3 x 3, worst bound 3.6e-14); the arcs-and-lines cylinder 2.25 ms, 4667 units (`Exact`); the slanted refit 49 ms, 2401 units (`Refitted { points: 8 }`, net 33 x 47, worst 3.9e-14); a flat 8 x 8 square grid 11.1 ms, 21102 units (`Exact`, net 8 x 8). The crossing search is nearly all of the units (about 190 box pairs a crossing, halving to the zone); the refit's time is its compatible skins and certificates with nodes at every site. Nothing existing pays any of it.
- **Removed on purpose.** None.
- Open: a Moebius-aware correspondence in `span_bound` is not needed here (the
  correspondence is affine, no standard form) but would let rational networks off common
  parameters stay exact; G1 inner curves (not touched; Gordon interpolates curves only);
  trimming overhangs; overlapping curves are caught only by `MAX_LEAVES`; replacing the
  crossing search by Step 5's curve-curve intersector, or switching it to Newton once a
  run is isolated (it now halves to the zone, the bulk of the units).

### 13.80 MK11c as built (11-29)

Builder MK11c: the Gordon crossing search (13.66) stops halving once a pair of pieces
isolates its crossing, in `crates/scx-make/src/patch/gordon.rs`. No API change; results
and bounds are bit-identical on every measured network.

- **Isolation by convexity.** A pair of boxes is kept as a leaf, not halved, when the
  squared distance `g(s, t) = |a(s) - b(t)|^2 / 2` is proved strictly convex over it: both
  curves C1 there (no knot of multiplicity at least the degree strictly inside either
  piece), and the Hessian's enclosure from `jet_over::<Ivl, 2>` positive definite
  (`F = a - b`, `h11 = |a'|^2 + a''.F`, `h22 = |b'|^2 - b''.F`, `h12 = -a'.b'`; `h11.lo > 0`,
  `h22.lo > 0`, `(h11.lo h22.lo - h12^2).lo > 0` in intervals). A strictly convex `g` has at
  most one minimum over the box, so one descent from the box finds it. Leaves that are small
  (both diagonals within the zone, as before) are still grouped into runs.
  - For: one interval jet a pair, no new dependency; the proof is the same kind as the gap
    test's (outward-rounded enclosures), and it holds for rational curves, so lines, conics
    and free curves share it. A crossing pair of lines is one pair of boxes.
  - Against (Krawczyk on the gradient): it proves a unique zero of `grad g` in the box, which
    needs the minimum inside; a crossing on a box's edge, or a near miss whose minimum lies
    just outside, fails Krawczyk and halves on, where convexity needs no zero inside and
    keeps the box. Krawczyk's Jacobian enclosure is this same Hessian, so it costs no less.
  - Against (cone test, non-overlapping tangent cones): proves at most one intersection, not
    one closest pair, so near misses within the zone would still halve to the zone; the
    closest pair is what the zone and `Order` read.
- **Candidates and joining.** Each convex leaf gives a candidate from `closest` over that
  leaf, each run of small leaves one from its best leaf as before; candidates further than
  the zone apart are dropped. Candidates are joined (union-find) when the enclosure of
  `|a(s) - b(t)|` over the box spanning their parameters is within the zone, and each joined
  group is one crossing, its closest candidate. This keeps a crossing on a split of the
  search (found by two neighbouring leaves) one crossing, and two crossings of one pair
  apart (a sup over a box spanning both is above the zone).
  - For: joining reads the same zone the search does; neighbours on a split reduce to one.
  - Against: two genuine crossings within one zone of each other on both curves join into
    one, which the small-leaf runs did as well (same as 13.66).
- **`closest`.** Gauss-Newton with an active set: a parameter at its bound whose step points
  out is held and the other solved alone; at most `CLOSEST_STEPS` (64) steps, each with
  backtracking halving (at most `CLOSEST_HALVINGS`, 40) until the distance falls.
  - For: a crossing at a box corner (curve ends, splits) converges instead of oscillating on
    the clamp; deterministic.
  - Against: two more constants; both far above what the tests use.
- **Overlapping curves.** Still `Touching { u, v }` at `MAX_LEAVES`. Where the curves run
  together their tangents are parallel, `h11 h22 - h12^2` is zero there and the Hessian is
  never proved positive definite, so the new test never keeps such a pair: the search runs
  to the leaf limit as before. The test does not catch overlap earlier. A cheaper refusal
  would need a separate overlap proof (e.g. the gap test failing with tangents enclosed
  parallel over a whole run), left open.
- **The refit's 49 ms: shared certificate.** Throwaway timers showed the slanted refit's
  time almost all in its certificates (about 48 of 50 ms a call; skins about 1 ms, curves
  17 us), and inside `span_bound` almost all in rebuilding, on every call, the Bezier
  patches of the whole 33 x 47 net and every patch's Bernstein forms, which a span between
  two neighbouring sites mostly never touches. New `scx_surface::certificate::SpanCertificate
  { new(surface, rail), bound(&mut self, a, b, tol, budget, stop) }` builds the patches, the
  rail's spans and the knot lines once (at the first span) and each patch's forms when a
  segment first lands in it; `span_bound` is now `SpanCertificate::new(..).bound(..)`, the
  same arithmetic in the same order, and Gordon's `bound` uses one certificate a curve.
  - For: nothing about the proof changes (same segments, same forms, same halvings and
    node searches), so it stays certified and bit-identical; `&mut self` says the cache grows.
  - Against: a patch's forms that cannot be built (`Defect`) are now reported only if a
    segment lands in that patch, not for any patch of the surface: truer (the bound never
    reads it), but a behaviour change on a defective net. A struct beside the function: the
    function stays for one-span callers.
  - Rejected: refitting a whole family at one degree (at least the cross degree) to shrink
    the net. Lines raised to degree 2 lose the parametric correspondence the certificate
    reads, and the slanted test failed with a bound of 1.0e-5 past its zone
    (`crossings_off_common_parameters_are_refitted`).
- **Measured against truth.** Every network's fit, per-curve bounds and surface (control
  points, weights, knots, `Debug`) were dumped before (main) and after and compared byte for
  byte: identical on all five. New tests: a crossing pair of lines is one box pair (budget 1),
  crossing at (0.5, 0.5) to 1e-12; a parabola crossing a line exactly on a split of the
  search is found once at (0.5, 0.5) to 1e-9 in under 100 units; overlapping lines give no
  crossing; `curves_running_together_are_refused` (a v-curve laid along a u-curve of the
  square network is `Touching { u: 0, v: 1 }`); `SpanCertificate` over four spans of a
  cubic rail against a cylinder matches `span_bound` per span, bound and budget used.
- **Work before and after.** Throwaway timers, release, min of 100 runs (20 for the refit),
  before = main 1c7c77df measured back to back on the same machine (main's DF3b enclosures
  already cut the units from 13.66's numbers); units include the certificates':

  | network | before | after |
  | --- | --- | --- |
  | lines 3 x 3 (`Exact`) | 1702 us, 1209 units | 106 us, 21 units |
  | parabolas 3 x 3 (`Exact`) | 2419 us, 1245 units | 945 us, 289 units |
  | arcs-and-lines cylinder (`Exact`) | 1921 us, 1031 units | 531 us, 165 units |
  | slanted refit (`Refitted { points: 8 }`, 33 x 47) | 48.4 ms, 1365 units | 3.5 ms, 237 units |
  | flat square 8 x 8 (`Exact`) | 13.6 ms, 6168 units | 1.5 ms, 240 units |

  Against 13.66's figures (1723, 4667, 21102 units) the units fall 82, 28 and 88 times. Other
  `span_bound` callers (blends, guided lofts, sheet blends, Coons) do the same arithmetic as
  before; they gain nothing until they share a certificate across spans.
- **Removed on purpose.** None.
- Open: overlapping curves still cost `MAX_LEAVES` box pairs before `Touching`; the other
  multi-span `span_bound` callers (`loft/guide.rs`, Coons' sides) could share one
  `SpanCertificate` a rail (main's node search, Newton then the patches' branch and bound,
  now reads the certificate's shared patches too); replacing the crossing search by Step 5's
  curve-curve intersector.

### 13.49 RP7 as built (11-28)

`scx_repair::{rebuild_analytic, rebuild_items, Rebuild, FaceRebuild, Outcome, RebuildCause}` in `crates/scx-repair/src/rebuild.rs`, with `RepairCause::Rebuild` and `RepairDefect::Surface` in `error.rs`. scx-surface gains `candidates(surface, over, accuracy, budget, stop) -> Result<Vec<Candidate>, SurfaceError>` and `Candidate { analytic, sampled }` in `recognize.rs`. These are `recognize`'s first two steps (fit each kind, refine with Levenberg-Marquardt) without its cut-off or certificate; `recognize` itself is unchanged. The certificate (`certificate/kind.rs`) gains a bound for cone pieces at the apex (below). scx-brep gains `GeometryCause::face() -> Option<FaceId>`. scx-repair gains the dependency `scx-nurbs` (for `Approach`) and the dev-dependency `scx-nurbs-surface`.

API:
- `rebuild_analytic(body: &Brep, on_failure: OnItemFailure, cx: &mut Cx<'_>) -> Result<Rebuild, RepairError>`.
- `Rebuild { done: Done<RebuildCause>, faces: Vec<FaceRebuild> }`.
- `FaceRebuild { face, outcome, work }`.
- `Outcome::{Rebuilt { surface, deviation }, NotInstalled { surface, deviation }, Refuted { candidate, at, by }, Undecided { candidate, bound }}`.
- `rebuild_items(&Brep) -> Vec<FaceId>`: the NURBS faces, by id.
- `RebuildCause::{Pcurve { face, cause: PcurveWriteError }, EdgeOff { face, edge, gap: Bracket, allowed }, Finish { face, cause: GeometryCause }}`, each with `kind()` and `name()`.

Decisions.
- **Only the certificate decides.** For each NURBS face, the surface restricted to the face's uv box (within its domain) gets `candidates` at the approximation tolerance (half the zone). Each candidate is reframed (below) and held to `certificate::on_analytic` at that tolerance, simplest kind first, and the first `Proved` is installed. If none is proved, the face is kept and reported with one of the candidates that failed: an undecided one if there is one, otherwise a refuted one, in each case the one with the least sampled distance. A `Refuted` outcome carries the certificate's witness `(at, by)`.
  - For: a face is rebuilt only on a proof and refuted only by a witness, as 75 §6.5 asks. The samples only choose what to ask.
  - Against: a refutation covers only the fitted candidates. It does not prove the face is no analytic kind at all, and the docs say so.
  - Why not call `recognize`: it returns only a proved surface or `None`. Its cut-off (64 accuracies from a sample) drops a perturbed face before any certificate runs, so there would be no witness to report, and its frame is not the one the face needs.
- **Plane included (deviation from 75's four kinds).** The candidate list starts with the plane, so a NURBS cap is rebuilt as a plane. This is the same certificate and costs one more candidate.
  - Against: 75 named four kinds. A caller that wants only the curved kinds cannot ask for that; a filter can be added if RP8 needs one.
- **The frame is the face's.** The certificate reads the kind's implicit form, which a turn about the axis does not change, but the uv chart does change with it.
  - The cylinder, cone and torus keep their fitted axis and origin, with x pointing away from the face's middle point. A face less than a whole turn then sits inside one period, off the seam.
  - The sphere's z goes through the face's pole, the point of a collapsed edge, so pole segments stay poles. With no pole, z is square to the middle point, which then sits on the equator.
  - The sense matches the NURBS normal at the box's middle: the kind's forward normal in closed form, against that normal. For the cone the forward normal is `r - z tan(half_angle)`; for the torus it is `w - core`.
  - For: the NURBS uv is the analytic uv only in the frame the form was built from (63 D13). Here the frame is chosen so the existing loops' winding and poles are kept.
  - Against: the rebuilt face's uv is not the old NURBS uv, so pcurves are always rewritten (next item).
- **Pcurves rewritten, no accuracy grows.** The surface is replaced by `edit_face`, and every use is written again by `Draft::write_pcurves_projecting`. That writer is exact where a closed form exists (lines and circles on the kind) and projected otherwise, with a certified gap. The search is allowed out to the largest edge reach plus the proved deviation.
  - A projected gap past that edge's own reach is `EdgeOff`, and a writer refusal is `Pcurve`. Either way the face is kept: its old surface and loops are restored from the body's record, and the outcome is `NotInstalled`.
  - A gap search that ends because the call's budget ran out or the call was stopped is `Exhausted` or `Cancelled` for the whole call, not an item failure.
  - `RebuildCause::Pcurve`'s kind is the writer's own.
- **A face the body's check refuses is put back, not the call failed.** The draft is finished once. If the check refuses it at a face the rebuild installed (`GeometryCause::face()`), that face is restored, its outcome becomes `NotInstalled` with `RebuildCause::Finish`, and the draft is finished again: at most once more per rebuilt face. A refusal anywhere else is a defect.
  - The case found: a whole-turn wall bulged by a tenth of the tolerance is proved a cylinder, but the bulge tilts the fitted axis a little off the seam. The seam's two projected pcurves are then not one iso line, and the face spans more than a period (`FaceWraps`, whose slack is 1e-9 of the period).
  - For: one face's geometry never sinks the other faces' rebuild, and the cause is typed and per face.
  - Against: a finish per refused face. The check that refuses is `finish`'s, so the cause is known only after all items are installed, and under `Stop` it is the first the check reports, not necessarily the lowest item.
- **The certificate proves a cone through its apex (scx-surface).** Before, a piece reaching the apex had no bound: the cone's factor `rho + s` vanishes there. Such a face was `Undecided` after `2^16` pieces (3 s for the apex test). The new bound for such a piece is its largest control point distance from the apex, each widened by its rounding. The apex is on the cone, and the piece lies inside its control points' hull because the weights are positive. The piece is halved only along the direction in which those distances vary most; halving round the apex leaves them where they are.
  - For: a NURBS cone with its apex is proved, in a budget of a few hundred pieces (363 units for the whole face, against 65536 pieces undecided before). The bound is sound with no new tolerance.
  - Against: near the apex the bound is the ball's, not the distance to the cone, so the deviation reported there is no tighter than the pieces' size.
- **Verdicts are outcomes, not failures.** A refuted or undecided face is listed in `faces` and never appears in errors or `skipped`. Only a proved face that cannot be installed is an item failure, and `OnItemFailure` decides what happens: `Stop` returns the first cause, `Collect` returns `Items`, `Skip` lists it in `skipped`. This follows RP1's `heal`.
- **Signature (deviation from 75 §6.5).** The call takes `on_failure` like RP1's `heal` (§13.15). It returns `Rebuild`, a `Done<RebuildCause>` plus the per-face verdicts. A bare `Done` cannot carry refuted and undecided faces without making them warnings or failures. RP8 takes `rebuild.done` for its step.
  - Against: it is not the uniform `Done<C>` 75 sketched. RP8 has to unwrap one field.
- **No retry, no ladder.** One candidate list, one certificate per candidate, one tolerance. A body with no proved face is given back as a clone with empty `Changes`; no draft is finished.
- **Budget.** The call charges one unit per face up front, then `candidates`' 25 + 81 + 30 per refinement, the certificate's one unit per piece, and the pcurve writer's own charges. Each face's `work` is its share of that.

Tests (14 in `scx-repair/tests/rebuild.rs` and 1 in scx-surface's certificate tests, `a_cone_through_its_apex_is_proved`: whole turn and part, both senses, proved at 5e-7 in under 4096 pieces, a wider angle refuted; all passing). Each curved face of a `made` body is put on its exact NURBS form over the face's box, so the truth is the closed form the body was made from. The frame is tilted (`z = (1, 2, 2)`, origin `(1, -2, 0.5)`). Every rebuilt body passes `scx_check` at `Scope::Import`, its volume and area match the closed forms to 1e-9 relative, and every deviation is within the approximation tolerance.
- `a_nurbs_cylinder_is_rebuilt_as_the_cylinder`: radius and axis to 1e-9.
- `every_face_of_a_nurbs_cylinder_is_rebuilt`: the caps come back as planes with the axis as normal.
- `a_nurbs_frustum_is_rebuilt_as_the_cone` and `a_nurbs_cone_with_its_apex_is_rebuilt`: axis and half-angle.
- `a_nurbs_sphere_is_rebuilt_as_the_sphere`: radius, centre and poles on the axis.
- `a_nurbs_torus_is_rebuilt_as_the_torus`: major, minor, centre and axis.
- `a_perturbed_cylinder_is_refuted_and_kept`: the middle control point is bulged by 1e-3 mm after a knot insertion. The outcome is `Refuted` with `by` above the tolerance, and the face and body are unchanged.
- `a_perturbation_within_the_tolerance_is_rebuilt`: a NURBS cap bulged by a tenth of the tolerance is rebuilt as a plane.
- `a_whole_turn_whose_fit_leaves_its_seam_is_not_installed`: the wall bulged by a tenth of the tolerance gives `Finish` with `FaceWraps` under `Stop`, `Items` under `Collect`, and `NotInstalled` under `Skip`, with the face and body unchanged.
- `a_body_with_no_nurbs_face_is_given_back`: 3 units of work, empty changes.
- `the_budget_and_stop_end_a_rebuild_typed`: the full budget less one gives `Exhausted` at item 0, and stop gives `Cancelled`.
- `a_body_of_another_document_is_refused`.
- `refuted_and_rebuilt_faces_mix_in_every_mode`: a perturbed wall and a NURBS cap. In all three modes the cap is rebuilt and the wall kept.
- `rebuild_is_deterministic`.

No test was removed. The app's rebuild runs on SMLib's refusal of a NURBS face (`A/repair.rs:11-14`), so its tests exercise that refusal path and are not ported. The truths here are closed forms.

Measured (throwaway timers, release build, main box, 20 runs after one warm-up; no counters committed):
| Body | Work (units) | Rebuild (ms) | Volume NURBS / rebuilt (ms) | Area NURBS / rebuilt (ms) | Check NURBS / rebuilt (ms) |
|---|---|---|---|---|---|
| Cylinder | 202 | 0.71 | 3.15 / 1.30 | 0.57 / 0.55 | 8.96 / 0.13 |
| Frustum | 203 | 0.36 | 2.88 / 1.27 | 0.55 / 0.57 | 11.53 / 0.14 |
| Cone with apex | 363 | 0.46 | 4.64 / 0.94 | 2.73 / 0.35 | 4.96 / 0.13 |
| Sphere | 205 | 0.51 | 18.57 / 7.66 | 14.63 / 4.06 | 11.17 / 0.13 |
| Torus | 246 | 0.58 | 20.18 / 7.89 | 0.24 / 0.16 | 42.85 / 0.05 |

- Work is the curved face's share; the call adds one unit per face.
- The cylinder bulged by 1e-3 mm costs 261 units and 0.64 ms and is refuted. Its nearest candidate is a cone with a near-zero angle, with the witness at uv (0, 0), `by` = 5.3e-5 mm.
- Once rebuilt, the body is cheaper downstream: volume is 2 to 5 times faster, and the check is 35 to 800 times faster.
- The certificate change adds work only to cone pieces that reach the apex (`s_min <= 0`). Every other piece takes the old path.

Open:
- `EdgeOff` and `Pcurve` are typed and handled, but no test body reaches them: every exact NURBS form here has closed-form pcurves on its kind. (`Finish` is reached and tested.)
- A whole-turn face whose fit is off its seam: write the seam's two pcurves as one iso line of the kind when the seam's curve is within its reach of that line. That would install the face instead of keeping it; it belongs to the pcurve writer.
- A filter on which kinds to rebuild (curved only), if RP8 wants one.
- Faces of a sphere with two poles use the first pole for z; a face with a pole that is not the kind's pole is not handled by the frame choice and would come back `Pcurve` (`PoleNeedsEdge`).

### 13.71 BO27 as built (11-29)

Two equal cylinders whose axes cross at right angles (the Steinmetz solid, DT4's
`meet-equal-crossed-cylinders`) stopped at `Defect(LooseSection)` for `intersect` and for all
three Booleans, whatever each frame's x direction. The SSI is right: for equal cylinders whose
axes meet, `miller_goldman` gives the two ellipses cut by the bisecting planes, cuts them at the
two branch points where they cross (the surfaces are tangent there), and returns the branch
points as `Tangent` answer points. The fault was in stage 4: `sections` cuts a curve only at
merged points, and a branch point inside both faces (on no edge) was none. Each ellipse piece
ended there at no merged point, which is `LooseSection`.

- **Branch points are merged points.** Stage 4 (`faceface::branches`) takes each branch
  point of a pair's answer (`Found::branches`: the closed forms' `Tangent` points, and the
  general intersector's `Crossing` nodes since SM9) that ends one of its open curves, lies
  inside both faces (`face_foot`,
  `UvSide::Inside`) and at no merged point the pair already has near. It makes it a merged point
  with no anchor and on both faces (`On::Face`), numbered after stage 3's, and adds it to the
  pair's near list, so the pieces end there. `face_face` now takes the `Interference` mutably and
  appends these points to its list, so imprint makes each one a vertex inside both faces. Four
  section edges meet at it, and the trace, the build and `contract` take that as it is. A branch
  point on a face's boundary is a stage-3 point already (an edge touching the other face). One
  outside a face ends no kept piece.

The results match the closed forms and pass `scx_check::contract`
(`tests/crossed_cylinders.rs`): ∩ volume `16 r^3 / 3` with area `16 r^2` and two vertices; ∪
volume `2 pi r^2 L - 16 r^3 / 3` with area `2 (2 pi r L + 2 pi r^2) - 16 r^2`; and `a - b` volume
`pi r^2 L - 16 r^3 / 3` with the area of `a`. These hold for r 1 and 1.7, over four pairs of
frame x directions (seams crossing the sections, through the branch points, tilted, and mixed),
and are bitwise deterministic over two runs. `a - b` is two pieces that touch at the two branch
points; `pinch` links them as it should. DT4's case passes `t_slice7`, and its gap entry is
gone.

Rejected:

- **Making the SSI return each ellipse uncut, with the branch points as plain points.** The
  pieces would then be closed curves through a point where two faces' vertices must be. The
  Boolean would still need the point as a merged point to split them, and the four pieces would
  only be found later.
- **Merging the branch point in stage 3.** Stage 3 sees edges against faces. A branch point
  lies on no edge, so it is known only once the pair's surfaces are intersected.

The neighbours, after merging SM9 (the general intersector answers the quartic
cylinder-cylinder pairs). Unequal radii 1 and 0.7 (frames `zz`), and axes offset by 0.3 with
radius 0.5 through radius 1 (frames `zx`), build all three Booleans. Their volumes match a
Simpson quadrature of the slice area to 1e-5 (`z = d - r cos t` makes the integrand smooth),
and they pass `contract` (`the_traced_neighbours_meet_quadrature`). With other frames, and
for equal radii offset or radii 1 against 0.99, they stop in SM9's ground: `Uncertified`,
`Unsupported(Pcurve)`, `Defect(Build)`, `Defect(Loops)`, `Defect(Seeds)`. The outcomes and work
are the same with and without BO27, so these are open rows for the general intersector's
owner, not this stage.

Measured: the Boolean's `report.work`, before (main's `scx-boolean` sources, with SM9) and
after, over 80 crossed-cylinder runs (5 geometries, 4 frames, `intersect` and ∪/−/∩) and 9
references. Only the 16 equal runs change (+44,480 in total). Every neighbour's outcome and
work is the same, and the references do not change: cylinder against block 170/170/170, block against cylinder
170/2942/170 (∪/−/∩). The 16 equal cases (four frames, by `intersect` and ∪/−/∩), all
`LooseSection` before, now do work: `intersect` 29 to 53, ∪ and ∩ 57 to 112, and − about 10.7k
to 11.6k. Stage 4 adds one filter over a pair's answer points. A branch point costs two
`face_foot` calls, and only where one ends a curve.

Open:

- **Cost of nesting.** The − results cost about 200 times their ∪ and ∩. All of it is in
  `build::shells` → `pinch::nest`, which measures volumes when a result has more than one shell
  set (here two pieces). The block-minus-cylinder reference (2942 against 170) and BO26's coaxial
  cylinder-sphere (§13.52) show the same cost, which predates BO27.
- **Traced neighbours by frame.** Unequal and offset crossings build under some frames and
  stop under others (`Uncertified`, `Pcurve`, `Build`, `Loops`, `Seeds`). This is the same with
  and without BO27, and belongs to SM9's owner.
- **`HornPole` on reuse** (§13.52 open) was not taken. It is in the imprint's pole map, not in
  stage 4.

### 13.71b BO27b as built (11-29)

**What.** A subtract that leaves more than one piece spent about 6k to 40k work against
about 50 for its union and intersection. Examples: the crossed cylinders (§13.71),
cylinder − block, and BO26's coaxial cylinder − sphere (§13.52). All of it went to
`build::shells` → `pinch::nest`, which signed each piece's shells by a volume integral.
`whole_shell` signs only a set that is an operand shell whole, and a cut piece never is.
BO12b's supporting-plane sign (§13.64) was used only by the walls build, held back from
the regular build to keep two-operand totals fixed. `nest` now always tries it before the
integral, and `pinch::Measure` is gone.

The sign of each unknown shell is found in this order:
1. the known sign (`whole_shell`);
2. a mirrored pair;
3. a planar face whose plane supports the shell (`supported`);
4. BO15's connected-set rule (`by_component`), which came in from main during this work and
   now runs in both builds;
5. only then `volume_sign`.

The holding test (a point in a shell, where the boxes leave a choice) is unchanged; it
was not the cost.

**Correct.** The plane sign uses cached, conservative boxes, so a supported answer is never
wrong where the boxes hold. A throwaway build also measured `volume_sign` for every shell
signed by a plane or by its connected set, and panicked on any mismatch. It ran over the
scx-boolean suite and the `t_slice` difftests: 1,312 shells were signed by a plane and 8 by
a connected set, with no mismatch. Every outcome and
every result's shell count is unchanged.

**Measured** (the Boolean's `report.work`; a throwaway probe test, not committed; main at
36428612 against this branch). Each cell gives intersect / ∪ / − / ∩; cylinders are length 6, crossed
along `x` and `y`:

| case | before | after |
|---|---|---|
| equal crossed, r 1, four frames | 29-53 / 57-112 / 10 653-11 574 / 57-112 | − 63-117, rest same |
| equal crossed, r 1.7, four frames | 29-53 / 60-112 / 12 672-14 212 / 60-112 | − 66-117, rest same |
| unequal 1/0.7 and offset 1/0.5/0.3 (frames that build) | 11 555-27 506 | same (one piece: nothing to nest) |
| cylinder r 1 − block 4³, axis through | 12 / 43 / 6 232 / 43 | − 49 |
| cylinder − sphere r 1.5, coaxial | 21 / 59 / 10 437 / 59 | − 65 |
| cylinder along `x` − slab 1 thick | 12 / 43 / 6 545 / 43 | − 49 |
| block − cylinder (one shell) | 12 / 41 / 41 / 41 | same |
| block − sphere inside (cavity, known signs) | 0 / 3 / 3 / 3 | same |
| sphere r 1.5 − slab | 14 / 51 / 39 719 / 51 | − 39 731 (falls back) |

`slice_work.txt`, blessed before and after: every row is unchanged except
`s7-combine-symmetric-difference`, 8 269 → 157. The committed row is lowered to match.
The sphere − slab rise of 12 is the connected-set pass, which costs one charge of the faces
and edges and settles nothing there: in the regular build each piece's two shells are a
mirrored pair, which that rule leaves to its partner.

**Choices, for and against.**
- **Reuse the plane test rather than add a point classification first.** For: it is
  already written and was checked against the integral by BO12b on 1,251 shells and here on
  1,312. It costs one unit per face per candidate (at most six) and needs no new code path.
  Against: a shell with no planar face at its box's extreme still pays the integral.
- **One way of signing for both builds (`Measure` removed).** For: no setter-like mode, and
  one rule to keep correct. Against: the two-operand totals now move, but only downwards and
  only where the integral ran.

**Open.**
- **Sphere − slab still pays the integral (39 719).** Each cap has a planar face at its box's
  extreme, but the cap's sphere face box is loose: its uv box spans the sphere's latitudes,
  so the box crosses the plane and the test cannot decide. An exact extent of the face
  along the plane's normal (the boundary's extent, plus the surface's own extreme points
  where they lie inside the face) would sign it. So would a ray-parity point test as a
  second tier. Either is a follow-up.
- Tilted bodies (§13.64 open) are unchanged: tilted planar neighbours' boxes fail the test
  needlessly and fall back.

### 13.71c BO27c as built (11-29)

**What.** BO27b left sphere − slab paying the volume integral (39 731 work). Each cap has a
planar face at its box's extreme, but its sphere face's cached box crosses the cut plane:
the uv box spans latitudes the cap does not reach. Tilted planar neighbours (§13.64 open)
failed the same box test for the same reason, a box that overhangs the face. `supported`
now gives a neighbour whose box crosses the plane a second, tighter look (`pinch::reach`)
before giving up on that candidate:
- **edges:** a line's endpoints exactly; a circle arc's exact range along the normal
  (`arc_along`, its two extremes where the arc passes them); any other edge by its box;
- **interior:** the face's uv box is cut into quarters, at most four levels deep. A part is
  dropped when `side_of_cell` puts it outside the face, when its range along the normal
  adds nothing, or when either partial along the normal excludes zero. Only a part that
  may hold a critical point and still reaches across the plane at full depth counts.

The extreme of a face along a direction lies on its boundary or at a point where both
partials vanish (at a pole the u partial is zero, so it is kept too), so dropping parts
whose partial excludes zero loses no extreme. Lines, arcs and parts are grown by the
face's accuracy plus the zone; edge boxes, already grown by both, by the face's accuracy.
Any missing box or range keeps the old answer (the box test).

The candidate extremes are now taken from the planar faces' boxes only. A curved face's
loose box used to set the shell's extreme past every planar face, so the cap had no
candidate at all.

**Correct.** The same throwaway build as BO27b measured `volume_sign` for every shell
signed by a plane or a connected set and panicked on a mismatch. Over the scx-boolean
suite and the `t_slice` difftests, 1 405 shells were signed by a plane (BO27b: 1 312), with
no mismatch. Every outcome and every result's shell count is unchanged.

**Measured** (the Boolean's `report.work`, subtract column; same throwaway probe as
§13.71b, main at fa23ff80 against this branch; intersect, union and intersection unchanged
in every row, and every crossed-cylinder row unchanged):

| case | before | after |
|---|---|---|
| sphere r 1.5 − slab 1 thick | 39 731 | 139 |
| tilted block 4³ − slab | 2 879 | 208 |
| tilted block − tilted slab | 3 802 | 326 |
| cylinder − tilted slab | 79 | 86 |
| sphere − tilted slab | 63 539 | 63 581 (falls back) |
| cylinder − block, block − cylinder, cylinder − sphere, cylinder − slab, block − sphere inside | 49 / 41 / 65 / 49 / 3 | same |

`slice_work.txt`, blessed before and after: every row unchanged, so it is not re-blessed.
The two rises are the cost of looking: `reach` charges one unit per edge and per part it
visits, and in those two cases it runs without settling a candidate it is given.

**Choices, for and against.**
- **Exact extent along the normal (chosen) rather than a ray-parity tier.**
  For: it extends the existing plane test, so the cross-check and the conservative-box
  argument carry over; it touches only `pinch.rs`; it uses only public `Face` and surface
  queries (`range_along`, `side_of_cell`); and it covers tilted planar neighbours too
  (tilted block − slab 2 879 → 208). Against: it needs a planar face at an extreme, so a
  shell of curved faces only (a lens) still pays the integral, and it is as good as the
  surface's partial enclosures.
- **Ray-parity tier (not chosen).** For: it would sign any shell, curved-only ones
  included, from one point. Against: the ray cast in scx-bodyq is crate-private and works
  on labels, so it would need a new public entry point; a ray through an edge or tangent
  needs retries in a new direction; and it adds a second way of signing whose answer must
  agree with the plane test's. It stays the follow-up for curved-only shells.
- **Closed form only where it is cheap.** Lines and circle arcs are exact; other edges
  keep their boxes, and the interior uses the surface's own range-along enclosures rather
  than a closed form per kind. For: one code path for every surface kind. Against: those
  enclosures are loose on small parts of a tilted sphere (below).
- **Extremes from planar faces only.** For: their boxes are tight, so the candidate is the
  real extreme planar face. Against: none found; a curved face's overhang is what `reach`
  now judges.

**Open.**
- **Sphere − tilted slab still falls back (63 581).** The edges and most parts pass, but at
  parts straddling the cut circle the partial enclosures from `range_along` are several
  units wide on a part 0.14 wide in u, so no partial excludes zero and the part counts as
  crossing. Tighter partials there (in scx-surface) or a deeper split near the boundary
  would sign it.
- Curved-only shells (a lens from two spheres) still need the ray tier.
- Cones and NURBS faces get the same treatment but are unmeasured.

### 13.69 MK10b as built (11-29)

The rail lofts and the two-rail sweep now plug into MK10's `Guides` seam (13.57). The guided loop
places the stations, certifies each rail's spans and raises a wall unproved at the cap; MK10b only
supplies the rails' nodes and the stations.

API (`scx_make::loft`).

- **`loft_rails(sections, &Loft, rails, RailFit, tolerance, &Document, budget, stop) ->
  Result<Made<LoftFaces>, MakeError>`**, with `MAX_RAILS = 16`.
- **`sweep_two_rails(profile, &[rail; 2], RailFit, tolerance, &Document, budget, stop) ->
  Result<Made<RailSheet>, MakeError>`**. `RailSheet { face, certificate: LoftCertificate }`:
  rail 0 is on the sheet's `u = 0` edge, rail 1 on `u = 1`.
- **New `LoftRefusal` variants**, each with its name: `Rails { count }`, `RailCrossing { rail, at:
  WireAt, fault: RailFault }`, `OffSection { rail, section }`, `RailsMeet { section }`,
  `Shrinks { span }`, `RailsInLine { span }`, `RailsTooClose { span }`, `Turning { span }`,
  `ProfileClosed`, `ProfileOffRails`, `RailsOpposite`, `ChordShrinks { f }`, `NoTravel { f }`.
- **Inside the crate.** `loft_guided` is split into `check_tolerance`, `guided` (the loop past its
  checks) and `rounds` (the loop on given starting wires and a given skin), so the sweep runs the
  same loop on its own wires and open skin. `sweep::rail::crossing_at` gives a rail's single
  crossing of a plane through a point.

How it works.

- **The guided point on a section** is the closest point of the section's placed pieces, read in
  closed form. A line piece projects; an arc reads its angle and turns it into the loft's own
  parameter through the conic spans the loft writes (equal spans of at most a quarter turn, each
  with `tan(a / 2) = (2 s - 1) tan(h / 2)`). So a node's `u` is the curve's own parameter, which
  the unit test checks to 1e-12 on arcs of a quarter, a half and two and a half quarters.
- **A station** `f` of the way across a span is the plain skin's row there. Each rail's guided
  `u` is taken `f` of the way between the span's two (the shorter way round the loop). The rail
  is crossed with the plane through that point, square to the sections' normals turned `f` of the
  way, and the crossing is nudged by the end nudges `f` of the way between.
- **One or two rails** move the row's control points by the pin's affine station map (weights
  kept). One rail turns and sizes about the row's centroid and shifts along the loft by the rail's
  lead. Two rails move with the first, turn and size with the line between them, and lean to
  follow the second.
- **Three or more rails** first refine the sections to `max(8, rails)` spans, then warp each
  station: one affine fit of the guided points, then an inverse-multiquadric field for the rest.
- **The two-rail sweep** is the NURBS Book §10.4 birail. The profile is put on `[0, 1]`, and run
  the other way if its start is on the second rail. Each rail's node is at `u = 0` or `u = 1`,
  with `t` mapped linearly from `f`. The skin is open, with `Edge::Point` ends and degree
  `min(3, wires - 1)`. The face comes from `nurbs_face`. A sheet left unproved at the cap carries
  one `Raise`, at the worst unproved bound.

Measured (release build, one thread, the new tests).

| case | wires | raised | time |
|---|---|---|---|
| frustum on one straight rail, 1e-6 | 2 | 0 | 113 us |
| four bulging rails on a square, 1e-3 | 3 | 0 | 3.87 ms |
| six rails on a circle frustum, 1e-6 | 2 | 0 | 203 us |
| birail planar strip (each orientation), 1e-6 | 2 | 0 | 30 to 71 us |
| birail diverging, Scale and Stretch, 1e-6 | 2 | 0 | 64 and 34 us |
| birail curved pair, 1e-3 | 5 | 0 | 1.65 ms |

Alongside, (a): `span_bound` (scx-surface `certificate/span.rs`) now decides a piece by Newton's
foot from the segment's middle, then by a certified branch and bound over patches built once
(256 pieces), and only then by the global inversion.

| | before | after |
|---|---|---|
| bowed loft | 34.09 ms | 16.44 ms |
| `span_bound` calls | 511 | 511 |
| global inversions | 511 | 0 |
| per call | about 64 us | about 16 us |
| frustum loft | 45.1 us | 39 to 42 us |

Alongside, (b): boxing whole conic spans in place of the quarter-turn cut. Measured on this
branch before BR12 landed:

| | bowed | frustum | CIRCLES3 per loft | CIRCLES3 measure | walls |
|---|---|---|---|---|---|
| with the quarter cut | 35.31 ms | 176.9 us | 199.3 us | 35.46 ms | 4 |
| without | 18.09 ms | 42.2 us | 27.06 us | 16.86 ms | 1 |

BR12 (13.72) made the same change on main, through `Curve::enclose_over` and NURBS control hulls,
and also covered `cells.rs`'s edge box. So this branch takes main's version and keeps only the
numbers.

Case for and against each choice.

- **The closed-form closest point, not a numeric foot on the loft's curve.**
  - For: it is exact, and the `u` it gives is the curve's own parameter, so a node needs no
    inversion.
  - Against: it depends on how `nurbs` writes arcs. The unit test pins that link.
- **One `Raise` at the cap, not the pin's `RailPastStationCap` refusal.**
  - For: it is MK10's rule. The caller gets the sheet with an honest accuracy, not nothing.
  - Against: a caller who wanted a refusal must read `raised`.
- **A reversed profile, not swapped rails.**
  - For: rail 0 stays on `u = 0`, as the caller named it.
  - Against: none found.
- **One profile curve** (the pin takes a list of curves). Several would need joining first.
  None of the truths uses more than one.
- **The skin's degree fixed at `min(3, wires - 1)`.** That is the loft's own rule (`Plan::skin`)
  with plain ends. A caller cannot choose it yet.

Tests (none removed).

- `tests/loft_rails.rs`, from the pin's `tests/loft_rails.rs`:
  - `:147` the frustum on one straight rail: volume `7000 / 3` to 1e-9 relative, two wires, the
    rail on the skin to 1e-9 sampled.
  - `:454` four bulging rails: certified within 1e-3, each rail within 1e-3 sampled.
  - `:498` six rails on a circle frustum: certified within 1e-6, sampled within 1e-6, and the wall
    on `r = 5 + z / 2` on a grid.
  - `:364` the refusals: tolerance, rail count, rails meeting, off the section, a short rail.
- `tests/sweep_two_rails.rs`, from the pin's `tests/sweep_two_rails.rs`:
  - the planar strip each way round (the closed form at `:130`): bounds at most 1e-9, the sheet
    `(10 u, 20 v, 0)` to 1e-9;
  - diverging rails: the far edge is the bump scaled by 2 across, and by 2 (`Scale`) or 1
    (`Stretch`) in height, to 1e-9;
  - the curved pair at 1e-3: stations added, nothing raised, the far corners exact;
  - refusals: a closed profile, one off the rails, rails starting opposite ways.
- The pin certifies at 1e-6, under the default 1e-5 resolution that `check_tolerance` refuses.
  The tests therefore run on a document of resolution 1e-7. No bound is loosened.

Open.

- The pin's several-curve profile for the two-rail sweep.
- A choice of skin degree for the rail lofts and the sweep.
- The four-rail case is the slowest (3.87 ms), against 113 us for one rail. Its sections are
  refined to eight spans and it takes a station, but how that time splits between the warp, the
  skin and the certificate is not measured yet.

Lint fix (MK10c, 11-29): the rail files now pass clippy. They use `scx_num::fmath` for `sin`,
`cos`, `hypot` and `powi` (01 §8.3), and plain products for squares; no result changed.

### 13.70 BO15 as built (11-29)

**What.** `scx_boolean::split(body, &Tool, cx) -> Result<Sides, BooleanError>` cuts a body
in one pass and selects twice (§2.4, §2.6). The tool is `Tool::Surface(&Surface)` (a plane)
or `Tool::Sheet { sheet, facing }`, whose sides are named by the face `facing`'s normal.
`Sides { done, front, back }` is one walls body that holds both sides as solid regions,
with the tool's pieces inside the body as the walls between them. `done` is a
`Done<NoItems>`, so the pieces' origins (operand 0 the body, operand 1 the tool) stay
readable. It replaces `split_body` (two Booleans on copies), `boolean_with_options(Slice)`
and `split_body_by_sheet`.
- Plane: the tool is section's block behind the plane, and the rule keeps the body's
  cells as solids with walls. Cell A (body only) is the front, and the cell in both is
  the back. A plane that misses the body leaves it whole, on the side of the box centre.
- Sheet: faces are kept where both sides are in the body, with no cells. Each region is
  named by the sheet pieces on its boundary, read from `changes.faces.origins`. The sheet
  is turned to agree with `facing` by a walk across edges that two faces share.
- Refusals, under `BooleanRefusal::Split(SplitRefusal)`:
  - `NotSolid`.
  - `NotSheet` and `NoFace(face)`.
  - `Unoriented(face)` for a sheet reached both ways.
  - `DoesNotDivide` for a region with no sheet piece, or named both ways. This covers a
    short tool, a nick, and a sheet that misses.
- A curved tool surface is `BooleanUnsupported::Split(SplitUnsupported::Surface(kind))`.

**Truths (§8.2), tests/split.rs, 11 tests.**
- vol(front) + vol(back) = vol(body), each side against its closed form. Cases:
  - a box at an axis plane and at tilted and oblique planes;
  - a cylinder (across and axial) and a sphere cap;
  - torus halves and caps of a hollow ball (bodies bounded only by curved faces);
  - a slotted body with two front regions;
  - an L cut by its own face extended.
- A half-space oracle on every vertex of each side.
- The body is unchanged afterwards.
- A box cut by an L sheet read from either face: the sides swap.
- Refusals: not solid, a sphere tool, not a sheet, a face that is not the sheet's.
- A sheet that ends inside the body or misses it does not divide the body. One that goes
  across does.

**Work (units, split against the pin's two Booleans: Subtract and Intersect with the
block).**

| case | split | two Booleans |
|---|---|---|
| cube, axis plane | 110 | 176 |
| cube, tilted through the centre | 236 | 394 |
| cube, tilted at a corner | 145 | 295 |
| cube, oblique | 186 | 327 |
| cylinder across | 37 | 54 |
| cylinder axial | 94 | 160 |
| sphere | 41 (17,473 before `by_component`) | 58 |
| slotted body | 202 | 2,677 |
| box by an L sheet | 142 | 244 |

Two-operand totals are unchanged: `region_cells` charges nothing, and the regular build
stays on `Measure::Volume` with its `whole_shell` signs, as the brief asked.

**Choices, for and against.**
- One walls body for both sides rather than two bodies. For: it is one pass, and the
  sides share the wall faces, so a caller that wants two bodies copies regions out (BO15b
  and its callers decide). Against: a caller must pick regions rather than take a body.
- The plane case uses section's block rather than a half-space operand. For: the block
  already exists and is tested (`section::tool` is now `pub(crate)`). Against: a far
  corner of the block depends on the body's box, as in section.
- `by_component` in `pinch::nest`, for shells that the supporting plane cannot sign. The
  sphere split had an outside shell bounded only by the sphere face, which went to the
  volume integral at 17,473 units. The rule works on each connected set of faces: exactly
  one of the set's shells faces the unbounded part, and it is negative. Two cases sign a
  shell:
  - Every other shell of the set is signed: the shell is negative if no other shell is,
    and positive if one is.
  - Another shell of the set is negative, or the shell's box falls short of a vertex of
    the set on some axis: the shell is positive, because the unbounded side's shell reaches
    every extreme point of the set.

  Passes repeat while they sign something, and each pass charges faces + edges. For: it
  is exact topology plus conservative boxes, so a derived sign is never wrong. Against: it
  is a third signing rule to keep correct. A throwaway check against `volume_sign` over the
  whole scx-boolean suite agreed on every derived sign (8 of 8). It runs only under
  `Measure::Support`, so only for `cells::shells` callers.

**Deviations.**
- `region_cells` (build.rs) used to demand that each region be a single cell, the
  outside included. A split's outside region borders void cells of both kinds (outside
  both operands, and in the block only). It now labels only solid regions by cell, and
  requires each void region's faces to face cells that the rule leaves void. Merge tests
  are unchanged.
- `Sides` carries `done` rather than a bare body, and `Tool` borrows its surface or sheet.
- Curved tool surfaces are not answered yet (unsupported, not refused). The plane is the
  only surface the block covers.
- Open question 2 (exact extents along the normal for tilted bodies) is not taken up.
  The tilted cube splits needed no fallback, because the supporting plane or
  `by_component` signed every shell. So it is listed below.

**Open.**
- Hollow-ball caps (the plane at z=4) still measure one shell by the integral, at 15,296
  units. Neither rule settles it: another shell of its set is still pending, and its box
  is not short of the set's vertices. Exact extents for curved faces (rather than boxes),
  or carrying `whole_shell` signs into `cells::shells`, would sign it.
- Open question 2, exact extents along the normal for tilted planar neighbours: a
  follow-up, with the curved-extent case above.
- Curved tool surfaces (a cylinder or sphere tool) need a block for the side behind the
  surface, or the sheet path on a face of the surface.
- Several tools in one pass (`split_faces`) is BO15b.

### 13.70b BO15b as built (11-29)

**What.** `scx_boolean::split_faces(body, &[FaceId], &[Tool], cx) -> Result<Done<NoItems>,
BooleanError>` cuts the asked faces of a body by several tools in one pass (§2.6, §7). It
replaces the pin's `split_faces` (`O/split.rs:282`), which cuts with one tool at a time,
each tool cutting every piece the earlier ones left. The tools are BO15's `Tool`: a plane
becomes section's block (`section::tool`), and a sheet is used as it is. `Done.changes`
names each asked face's pieces (`changes.faces.split_of(f)`) in place of the pin's count
per face. The body's material and outward sense are unchanged, and the tools' faces are
not in the result.

The pass has four steps (module doc of `split_faces.rs`):
1. Stages 1 to 4 of the body against each tool, over the face pairs whose body face is
   asked. Section ends are merged across tools within the coincidence distance.
2. Where two tools' sections cross on one face. When one of the two came from a plane,
   this is a closed form: the other's signed distance from that plane is affine along a
   line and `c + p cos s + q sin s` along a circle or an ellipse. Each root is kept if it
   lies on the plane's section. Otherwise, on a planar face, lines and circles go through
   `scx_planar::crossings`.
3. Sections with an end inside the face that nothing else reaches are dropped, repeatedly.
4. One stage-5 imprint of every section left, in the shape `imprint_curves` uses
   (sections `[face, face]` against an empty operand), then `finish_target`.

Refusals are under `BooleanRefusal::Split(SplitRefusal)`, new variants:
- `NoFaces`, `NoTools`, `NotBodyFace(face)` and `FaceTwice(face)`: the pin's
  `Error::Argument`, now typed. The pin's `MAX_FACES` and `MAX_TOOLS` caps are not
  ported; the budget bounds the work.
- `ToolStopsShort { tool, face }`, when no face is split and a tool ends inside one. It
  names the lowest such (tool, face).
- `ToolsOverlap { tools, face }`, when two tools cut a face along a shared stretch.

Crossings with no closed form and no planar path give
`BooleanUnsupported::Split(SplitUnsupported::Crossing { tools, face })`. A non-plane
surface tool is `Surface(kind)`, as in BO15. Sheets get BO15's checks (`NotSheet`).
Visibility only: `imprint_curves::{place, segment}` and `boolean::interfere_pairs` are now
`pub(crate)`.

**Truths (§8.2), tests/split_faces.rs, 10 tests.** In every case each asked face's piece
areas add up to the face's area, and the volume is unchanged.
- A cube's top by x=3 and y=4 (crossing): pieces 12, 18, 28 and 42; 9 faces.
- Every cube face by x=3 and x=7 (the pin's `faces_by_two_planes_in_turn`): pieces 30, 40
  and 30 on the four faces they cross, and the x faces whole; 14 faces.
- A cylinder (r 5, h 10):
  - by z=3 and z=7: caps 25π, side bands 30π, 40π and 30π;
  - by x=0 and y=0: cap quarters of 25π/4;
  - by z=5 and x=0, which cross on the curved side in closed form: caps in halves of
    12.5π, and each side piece within one quarter-band (checked on its vertices).
- A plane that misses: changes empty, 6 faces.
- The body is unchanged afterwards.
- A short tool, the pin's strip (x=5, y in [-1, 5], z in [-1, 11]):
  - on the top alone: `ToolStopsShort { tool: 0, face: top }`;
  - after a plane that misses: `tool: 1`;
  - on every face: the face y=0 split 50/50, and the top and bottom left whole (the
    dangling ends are dropped);
  - with y=5 added: the strip ends on that cut, so the top is in 25, 25 and 50.
- Refusals: no faces, no tools, a face twice, a face that is not the body's, a solid as a
  sheet, a sphere tool.
- On the cylinder side, x=3 and y=4 share the line (3, 4, z): `ToolsOverlap`.
- One pass against one tool at a time (the pin's way, each tool on the pieces left): same
  face count and the same piece areas per asked face, over six cases. Work is counted
  both ways, below, and the test asserts one pass ≤ one at a time.

**Work (units).** "One at a time" runs `split_faces` once per tool on the pieces left,
the pin's loop in our units. The pin's own path has no comparable counter. "BO15 per
tool" is the sum of one independent `split` per tool on the original body. BO15 calls
cannot be chained (a split's walls body is refused `NotSolid`), so that sum is the least
a sequence of BO15 calls would cost, and it splits the whole body, not the asked faces.

| case | one pass | one at a time | BO15 per tool |
|---|---|---|---|
| cube top, x=3 y=4 | 34 | 50 | 220 |
| cube top, x=3 y=4 x=7 | 49 | 82 | 330 |
| cube all faces, x=3 y=4 x=7 | 154 | 224 | 330 |
| cube all faces, five planes | 266 | 504 | 550 |
| cylinder all faces, x=1 y=2 | 115 | 154 | 204 |
| cylinder all faces, x=1 y=2 z=6 | 134 | 224 | 241 |

Where the five-plane case spends its 266 units (throwaway timers): 140 in stages 1-4
against 252 one at a time, and 86 in the single imprint against 252 one at a time.
Before the closed form, crossings went through `scx_planar::crossings` for every pair.
That step alone cost 376 and the total was 602, worse than one at a time. Existing
operations gain no work: the other changes are visibility only.

**Choices, for and against.**
- Every tool meets the asked faces as they are, and crossings are found between sections
  rather than by intersecting a tool with another tool's pieces.
  - For: each tool is intersected once, and the body is edited once.
  - Against: a crossing step that the pin does not need. It is closed form for planes
    and certified on planar faces, but other pairs wait (`Crossing`).
- Closed-form crossings against a plane's section, rather than planar crossings for
  every pair.
  - For: it cut the five-plane case from 602 to 266. It is exact, and it works on curved
    faces (the cylinder case).
  - Against: two paths to keep. The closed form needs one tool face to be a plane.
- Dangling sections are dropped rather than imprinted.
  - For: a section that cuts nothing off would leave a crack edge, and the pin's own
    `ToolStopsShort` treats such a section as no cut. The strip on every face splits
    y=0 and leaves the top whole.
  - Against: the pin leaves the crack edge when another face does split. A caller that
    wanted it would need it asked for.
- Unchanged body (empty changes) when nothing is crossed, rather than the pin's `None`.
  - For: `Done.changes.is_empty()` says the same thing, with one return type.
  - Against: a caller must test the changes rather than match an option.
- `ToolsOverlap` refused, rather than one stretch kept.
  - For: either choice of stretch would hide which tool cut it.
  - Against: the pin cuts with the first tool and the second then lies on an edge. Here
    that is a refusal.

**Deviations.**
- No lineage to the tools: sections reach stage 5 as `[face, face]`, and the tools' side
  of each point is dropped, so `changes` names pieces but not the tool that made each
  edge.
- `facing` is not read: a split of faces has no sides to name.
- A sheet target is allowed. The pin allowed any body too.
- A multi-face sheet crossing one body face leaves a degree-2 vertex inside that face,
  where the sheet's two faces meet.
- Stage 5 can leave a piece that runs over a cylinder's seam as two faces (the z=5 and
  x=0 case: 6 side faces where 4 regions are). Areas still add up. This is stage 5's
  behaviour, not this pass's: in the two cylinder cases compared, one at a time gives the
  same face count.

**Open.**
- Crossings between two non-plane tools, or on a curved face without a plane tool, wait
  for curve-on-surface crossings (or each section's uv curve into `scx_planar`).
- Seam-crossing pieces as single faces in stage 5 (merge across the seam edge).
- Tool lineage in `changes`, if a caller needs to know which tool made an edge.

### 13.70c BO15c as built (11-29)

**What.** `split_faces` (§13.70b) now says which tool made each new edge, and tools
whose cuts of a face are one stretch make one edge instead of being refused. The
signature is unchanged: `Done<NoItems>`.

**Idiom.** Lineage lives in `Done::changes`, declared with `Draft::derive`, as every
operation here does. `Done<C>`'s `C` only types skipped items, and `split_faces` skips
nothing, so `NoItems` stays. The origin used is the one stage 5 and `intersect` already
give a boolean's section edge for the tool's face: `Origin::Operand(operand, Face(g))`.
- Tool `i` is operand `i + 1`; the body is operand 0. This matches the operand numbering
  in the errors (§13.70b).
- For a sheet, `g` is the sheet's face the cut lies on.
- For a plane, `g` is the face on the plane of the block it is met as. That is
  `section`'s lineage (its module doc: "the block's face on the plane is its only face
  that can be an origin"). A caller keys on the operand; the face says nothing more for
  a plane.
- Each cut edge keeps stage 5's `Origin::Face(f)` (it is a piece of nothing; it lies on
  `f`). Each new vertex a cut ends at gets the same tool origins as the cut, so a
  crossing names both tools, and a vertex where a cut meets the face's edge names that
  edge (stage 5's `Origin::Edge`) and the tool. Pieces of the face and of its edges keep
  their own origins only: a tool makes no piece of them.

**Built.** After stage 5, before `finish_target`: stage 5's `sections` list is in the
cuts' order and `points` in the points' order, so each cut's edge and its new end
vertices are derived from its tools. An end that is a vertex the body already had is not
derived (`derive` refuses an entity the draft started with). No stage 5 change.

**One stretch, two tools (open question 3 of §13.70b).**
- *Rule.* When two tools' cuts of a face meet `Along` (closed form or planar overlap),
  they are one cut if they have the same ends (or are both a whole turn with none) and
  the points at 1/4, 1/2 and 3/4 of each lie on the other within the coincidence
  distance. Then the later cut is dropped before crossings are applied, and its tools
  join the kept cut's list, so the edge names every tool on it. Otherwise
  `ToolsOverlap` as before.
- *Why the test settles it.* `Along` already means one cut lies in the other's tool
  plane on the face (closed form, from an exact distance range) or that certified planar
  crossings found an overlap. Two such cuts are pieces of the face's section by that
  plane, a line or a conic on an analytic face. Two pieces of one such curve with the
  same ends and a shared inside point are the same piece. The other arc of a circle with
  the same ends fails the 1/2 point.
- *Adversarial.*
  - "Three tools on one stretch": pairs run in cut order and skip a dropped cut, so the
    first cut keeps all three. A dropped cut's crossing marks are the kept cut's too
    (same curve), so nothing is lost.
  - "Stopping short": a dropped twin no longer counts toward a point's degree, so a
    dangling shared stretch is still pruned and reported, naming the lower tool, the
    first such tool as before.
  - "The pin": one tool at a time, the second tool's cut lies along the first's edge.
    `split_faces` one tool at a time gives the same faces (tested on the rod, x=3, y=4).
  - "A partial overlap": merging one needs the overlap's ends in both parameterisations,
    new points there (face feet), each cut split, and care at near-tangent ends. That is
    not cheap and not clearly right at tolerance, so it is still refused, now documented
    as part of a stretch.
  - Cost: only when `Along` is found. Six curve points and six inversions. No pair that
    crosses or misses does more.

**Truths (tests/split_faces.rs, 12 tests, 2 new and 1 rewritten).**
- `each_cut_names_the_tool_that_made_it`: cube top by x=3 and y=4. Four new edges, each
  naming exactly its plane's operand (checked by its midpoint) and `Face(top)`. The one
  crossing vertex names operands 1 and 2. Each vertex on the top's edges names one tool
  and its edge. A strip sheet's cut names `Operand(2, Face(strip face))`.
- `tools_on_one_stretch_make_one_edge_of_both` (was `tools_that_share_a_stretch_are_
  refused`): rod side by x=3 and y=4.
  - The cuts at (3,4,z) are one edge naming both; three cut edges in all.
  - Piece areas match the angles, with the piece across the seam two faces (§13.70b).
  - The pieces match one tool at a time.
  - The same plane twice gives one set of cuts, each naming both.
- `tools_sharing_part_of_a_stretch_are_refused`: the strip (y 0 to 5) along the plane
  x=5 (y 0 to 10) on the cube top gives `ToolsOverlap { tools: [0, 1], face: top }`.

**Work.** `derive` charges no budget, and the twin test only runs on `Along`.
- *Units.* The six cases of `one_pass_matches_one_tool_at_a_time` give the same units
  as §13.70b: 34, 49, 154, 266, 115 and 134.
- *Time.* A throwaway timer (not committed) measured the lineage step against the whole
  call, 200 calls per case, debug build:

  | Case | `derive` calls | Lineage step (µs) | Whole call (µs) | Share |
  |---|---|---|---|---|
  | cube top, x=3 y=4 | 12 | 5.8 | 1654 | 0.35% |
  | cube top, x=3 y=4 x=7 | 21 | 8.0 | 2218 | 0.36% |
  | cube all, three planes | 60 | 20.9 | 3329 | 0.63% |
  | cube all, five planes | 156 | 52.0 | 5778 | 0.90% |
  | cylinder all, x=1 y=2 | 36 | 12.9 | 2508 | 0.51% |
  | cylinder all, x=1 y=2 z=6 | 63 | 23.6 | 3898 | 0.61% |

  Under 1% everywhere, within run-to-run noise of the whole call; each `derive` is one
  ordered-map insert, about a third of a microsecond.

**Deviations.** None beyond §13.70b's, less its first: lineage to the tools is there.

**Open.**
- A partial overlap of two tools' cuts is still refused (above).
- Seam-crossing pieces as single faces in stage 5 (§13.70b).

### 13.81 RP7b as built (11-29)

RP7b follows up three open questions from 13.49: the rebuild becomes a repair step, a whole-turn face whose fitted axis is off its seam now installs, and there is a search for a test that reaches `EdgeOff` or `Pcurve`.

**Step.** `repair::Step::Rebuild` runs `rebuild_analytic` as one entry of the step list. Its result goes through `widen(done, step, RepairCause::Rebuild)`, like the other entries. Its `Done` is the list's, so a refuted or undecided face is neither a change nor an item. A face that is not installed is a `Skipped` item with `RepairCause::Rebuild` as its cause.

**Order.** The order is decided by the caller's list, as for every step. The pin's Repair Part runs heal, then analytic rebuild, then sew, then hole patches (`A/repair.rs:9-21`), and the module docs say so. The rebuild goes before the sew for this reason: a sew writes the absorbed edge's pcurves by projection, and a projection has a closed form only on an analytic face. On a NURBS lid the sew alone ends `Stitch(Unsupported(Edges { why: Fit }))`. After `[Heal, Rebuild, Sew]` the lid is a plane again and the body is closed. The step list does not enforce this order.
- For enforcing it: a caller could get the sew-first failure without knowing why.
- Against enforcing it: RP8's runner says that order belongs to the list, and the error is typed and names `Fit`.

**Seam line.** The fix is in `Draft::write_pcurves_projecting`, in a private pass called `seam_pair` that runs after `placed`.
- **What was wrong.** 13.49 assumed the cause was a projected or `OnChart` seam that could not be shifted. That was wrong. Both of the seam's pcurves were exact `Line2` rulings. `ruling` takes the line's azimuth at the sample farthest from the axis. With the fitted axis off by about 1e-7 rad, that azimuth is about 1.2e-7 below where the caps' `AngleLine`s meet the seam's vertices. The face then spanned the period plus about 1e-8 relative, against the check's `WRAP_SLACK` of 1e-9, so the check gave `FaceWraps`.
- **When the pass acts.** It acts only in a closed direction where a loop uses one edge twice, in opposite senses, with both pcurves iso lines across that direction. It then reads the uses' ends. It moves the pair only when those ends span more than `period * (1 + WRAP_SLACK)`, which is the check's own test. A face the check passes is therefore written exactly as before.
- **Where the pair goes.** It goes to `c` and to `c` plus the whole periods between the two uses. `c` is the mean, over both uses, of where the uses before and after each one meet it.
- **How it is certified.** The moved uses are flagged as projected. The existing certification then bounds their gap with `pcurve_edge_gap` and records it as a `Certified` `PcurveOnSurface` bound. Each moved use is returned in `Projected`.
- **Within reach.** The rebuild's install holds each gap to the seam edge's reach. A gap past the reach would be `EdgeOff`. A search with no certified gap would be `Pcurve(Gap)`, and the face would keep its pcurves.

For and against putting the pass in the writer rather than in `ruling`:
- For the writer: `ruling` is exact by contract (`pcurve_of`) and has no vertices to align to. The writer sees the joints and can certify the move.
- Against the writer: every caller of `write_pcurves_projecting` gets the pass, including the stitch's sew. That is harmless, because a face the pass moves is one the check would refuse anyway.

Another option was to widen `WRAP_SLACK` to the zone over the radius. That was rejected because it would accept a face with uncertified seam pcurves.

**Tests (scx-repair).**
- `repair::the_rebuild_is_a_step_and_goes_before_the_sew`:
  - Through the step runner against the entries called by hand: `[Rebuild]`, `[Rebuild, Sew]`, `[Sew, Rebuild]` and `[Heal, Rebuild, Sew]`, under `Stop` and `Skip`. Six lists end done and two end in the sew's error.
  - The pin's order closes the body with the lid on a plane.
  - The list's work is the sum of its entries' work.
  - A sew first ends `Stitch(Unsupported(Edges { why: Fit }))`.
- `rebuild::a_whole_turn_whose_fit_leaves_its_seam_is_put_on_one_seam_line` replaces `a_whole_turn_whose_fit_leaves_its_seam_is_not_installed`. The removal is on purpose. The old test proved that a wrapping face was refused, put back and reported as `Finish(FaceWraps)` in every mode. The same face now installs. The `Finish` path keeps its handling, but no test body reaches it now. The new test checks:
  - `Rebuilt` as a cylinder, with the check clean;
  - the seam's two uses are iso lines exactly one period apart, to rounding;
  - each use has a certified bound above zero and within the zone.
- `rebuild::a_whole_turn_off_its_seam_is_rebuilt_wherever_the_bulge_is`: a bulge at the middle and a bulge beside a cap (which tilts the axis), at 0.1, 0.5 and 0.9 of the tolerance. All six install and pass the check.
- `rebuild::the_seam_line_is_written_only_with_its_gap_certified`: the install done by hand on the exact body with the fitted cylinder.
  - With an unlimited budget, the two seam uses come back as `Projected`, each with a gap within the zone (1.87e-7 mm), and the draft finishes.
  - With a budget of one unit, the search proves no finite upper end. The result is `PcurveWriteError::Gap(Undecided { why: Exhausted })` and the face keeps its loops.
  - A set stop does not refuse here: the first bracket already meets the search's aim, so the search never checks the stop.

**EdgeOff and Pcurve are still not reached through the rebuild.** A rebuild test reaches neither, and doing so is not cheap:
- Under the proof's tolerance (approx = zone / 2), the seam gap stays below about half the deviation: 2.3e-7 mm for a 5e-7 mm bulge. That is a quarter of the zone at most, under the seam edge's reach (at least the zone). A bulge large enough to push the gap past the reach is refuted first.
- A budget cut anywhere in the bulged case's 191 units ends `Exhausted`, never a partial bracket past the reach.
- A stop ends the call `Cancelled` before the install.
- The writer-level test reaches `PcurveWriteError::Gap`, which is the error the rebuild reports as `Pcurve`.

**Measured** (throwaway counters, not committed), over the `scx-repair`, `scx-brep`, `scx-surface` and `scx-stitch` suites (598 tests):
- `seam_pair` ran 11195 times, once per `write_pcurves_projecting`. Each run is one scan of the uses per closed direction, with no evaluation.
- In 23 runs a face had a seam pair, so 4 uses' ends were read: 184 pcurve point evaluations in all.
- 19 of those runs moved the pair, all of them in rebuilds of a face that would wrap.
- Before the change: none of these, because the pass did not exist. The added work on a face with no seam pair is one scan. On a face with a seam pair that the check passes, it is 2 point evaluations per use.

**Open.**
- A seam whose caps meet it at different heights' azimuths gets the mean. The gap is still certified, but the face can still span past the period by the difference between those azimuths and be refused by the check. No body here reaches that case.
- A seam pair on an `AngleLine` or `OnChart` seam (a sphere's or torus's meridian off its fit) is not handled. The pass takes only iso `Line2` pairs.

Proposed 04 row: "RP7b (11-29): `Step::Rebuild` in RP8's list. The pin's order is heal, then rebuild, then sew; a sew first on a NURBS face ends `Unsupported(Fit)`. The writer puts a wrapping face's iso seam pair on one line where its joints stand, certified, so a fit off its seam installs. There is no change on a face the check passes."

### 13.82 MK11d: sharing span certificates in the other callers (11-29)

Builder MK11d, on 13.80's open item: share one `SpanCertificate` a rail in the other
`span_bound` callers (`grep -rn span_bound crates/`): Coons' and the n-sided patch's sides
(`patch/mod.rs` `side_bound`), the guided loft's `certify` (`loft/guide.rs`),
`Blended::rail_bound` (`blend.rs`) and the sheet blend's `seam_gap` (`sheet_blend/edges.rs`).
Measured first, then decided: **no code change**; this section records why.

- **None of them bounds two spans of one rail.** Coons bounds each of its four sides once
  (one rail, one span, the whole side); the n-sided patch bounds each side's two halves on
  two different patches (two surfaces); the guided loft bounds each rail once on each span's
  restricted skin (a different surface every span, and a new skin every round);
  `rail_bound` and `seam_gap` bound one section or seam end to end. A certificate a rail
  shares its patches, rail spans and forms across that rail's spans, and here there is
  never a second span. 13.80's Open line ("could share one `SpanCertificate` a rail") was
  wrong for these callers; Gordon's refit, nodes at every site along one curve, was the only
  multi-span caller.
- **What they do repeat, the surface, is a small share of their time.** Throwaway timers in
  `span_bound` (release, not committed) over the callers' own tests: the time in
  `patches(surface)`, the only work that depends on the surface alone and so could be shared
  across rails, against the whole `span_bound` time:

  | test (caller) | calls | `span_bound` | `patches` | control points (most) |
  | --- | --- | --- | --- | --- |
  | four lines, bilinear (Coons) | 4 | 27 us | 5 us | 4 |
  | two arcs and two lines, cylinder (Coons) | 4 | 29 us | 6 us | 6 |
  | rational sides, cylinder (Coons) | 8 | 21.3 ms | 16 us | 6 |
  | side certificates vs sampling (Coons) | 4 | 46 us | 13 us | 16 |
  | flat pentagon (n-sided) | 10 | 220 us | 25 us | 4 |
  | sphere octant (n-sided) | 6 | 61 us | 14 us | 9 |
  | bowed rail, every span (guided loft, 1 rail) | 511 | 6.0 ms | 1.26 ms | 20 |
  | similar sections, frustum (guided loft) | 1 | 135 us | 6 us | 10 |
  | rail bound per section (`rail_bound`) | 4 | 304 us | 43 us | 20 |
  | sheet blends, three tests (`seam_gap`) | 2-4 | 36-97 us | 7-29 us | 10-30 |

  Forms are at most 39 us in any test (the bowed rail's 511 calls). Everything else is the
  segments' bounds and the node searches; the rational cylinder's 21 ms is its halvings'
  node searches, not the patches.
- **Decision: leave them on `span_bound`.**
  - For (a surface-level share, `patches` once a surface for every rail on it): Coons would
    save three of its four `patches` calls (10 us at most); a guided loft with several rails
    would save `(r - 1) / r` of its `patches` time a span (at most about a fifth of its
    certificate time on the bowed-rail figures); results would stay bit-identical (the
    patches depend on the surface alone).
  - Against: it is a second public type (or a `Cow` of patches inside `SpanCertificate`) for
    microseconds; the measured guided-loft test has one rail, so it would gain nothing there;
    the time that matters (the rational cylinder, the bowed rail's 511 spans) is in segments
    and node searches, which no sharing touches. Taken against: not built.
  - Not taken either: certifying the guided loft's spans on the whole skin with one
    certificate a rail. The restricted skin's Bezier patches are not the whole skin's (the
    wires are not at the skin's knots), so the bounds would change, not stay bit-identical.
- **Overlap.** No cheap overlap proof falls out: these callers do not search crossings, and
  the Gordon search's only early test would have to refuse long tangential runs, a policy
  change rather than a proof. Overlapping curves stay `Touching` at `MAX_LEAVES` (13.80).
- **Work before and after.** Unchanged (no code change); units and times as in the table.
- **Removed on purpose.** None.
- Open: if a many-rail guided loft or a many-side patch shows up in a profile, the
  surface-level share above is the cheap step; the guided loft's real cost is its rounds
  (every span re-certified on each round's new skin) and its node searches.

### 13.83 BO19 as built (11-29)

**What.** `scx_boolean::interference(a, b, cx) -> Result<Interference, BooleanError>`
says whether two solids are apart, touching or overlapping. It returns a decided answer
with its measure, never a body:
- `Interference::Apart { gap: Bracket }`;
- `Touch { at: Vec<Contact> }`, where `Contact::Flush(scx_bodyq::Flush)` is a patch of
  faces lying on one another and `Contact::Near(scx_bodyq::Witness)` is the two nearest
  points of a point or line contact;
- `Overlap { depth: Bracket }`, where the depth is the shortest translation of `b` that
  leaves the interiors disjoint.

The pin has no such entry; an app ran a Boolean and looked at the result.

**Idiom.** One answer type, typed refusals, no mode flags:
- `InterferenceRefusal::NotSolid(operand)`: a sheet, a wire or an empty body has no
  interior, and a sheet through a solid would read as touching. Another document's body
  is `OtherDocument` as in every Boolean.
- `InterferenceUnsupported`:
  - `AtCoincidence { gap }`: the gap is the coincidence to within a quarter of it, or to within what the
    coordinates tell where that is more (to within all of it until PF10096);
  - `Unsettled { a, b, why: FlushDoubt }`: a face pair `flush_contact` cannot settle;
  - `Query(BodyqUnsupported)`.
- `BooleanDefect::Query(BodyqError)` and `BooleanDefect::Interference` carry what should
  not happen.
- The budget's units and `Stop` as everywhere. `Exhausted` and `Cancelled` keep their
  own kinds.

**Built (`interference.rs`).**
- *Search.* One `scx_bodyq::contact` search (BW3's bounds) runs with
  `Aim::Decide { allowance: coincidence, width: coincidence }`.
  - Interiors disjoint and the gap's lower end above the coincidence: `Apart` with that
    bracket. Nothing else runs.
  - Gap's upper end within the coincidence: `Touch`. `flush_contact` (BW3c) names the
    patches with a non-empty overlap; with none, the search's witness is the one contact.
  - Interiors overlapping: `Overlap` with the depth below.
- *Undecided.* Where the search says `Interiors::Undecided` (boundaries that meet with
  no vertex or probe inside both and no separating plane, as a frustum seated in a
  countersink), the regularised intersection decides. Stages 1 to 6 build it as
  `boolean` does, and the interiors overlap when it has material. Material thinner than
  the coincidence is none there, as in every Boolean, so the answer agrees with the
  search's allowance. Otherwise the disjoint rules above apply.
- *Depth bracket.*
  - *Lower end.* Take a point inside both bodies. The candidates are the middle of the
    two boxes' overlap, then a quarter of the overlap from it along each axis, and the
    first inside both is used. The lower end is the sum of its clearances from the two
    boundaries, less twice the coincidence. Balls of those radii about it lie in `a`
    and in `b`, and two balls overlap until their centres are the sum of the radii
    apart. A clearance is the least over the faces of:
    - the exact distance where `closest_to_point` gives one;
    - else the larger of the distances to the face's box and to its whole analytic
      surface (each kind's closed-form `closest`).

    With no candidate inside both, the lower end is 0.
  - *Upper end.* The least push along a direction that parts the bodies' ranges. The
    directions are the axes, the line between the boxes' middles, and the normals of
    the planar faces meeting the overlap. A face's range along a direction is its
    surface's certified `range_along`, met with its box's range.
  - *Exactness.* Both ends are within a few coincidences of the depth for two spheres
    along an axis and for boxes square to the axes, nested or not.

**Adversarial.**
- *"Use stages 1-2."* The first build proved overlap only by an edge of one body crossing
  a face of the other (stages 1-2). The seated frustum has no such crossing: its
  boundaries meet only along the seat and its edge circles. The lowered frustum's
  crossings are all face against face. Stages 1-2 cannot decide either case, and the
  seated one is the brief's own touching case. The Boolean decides both, and runs only
  where the search could not (one in nine of the measured cases).
- *"Touching is not proven disjoint by flush patches."* A patch shows the materials lie
  on opposite sides of it, but only there. Nested cones need a global argument, and the
  intersection is that argument.
- *"The surface distance is not certified."* It is a float foot, and the lower end is
  rounded down by twice the coincidence to cover it. A face's distance is at least its
  surface's because the face is part of the surface. A cone's `closest` is the nearest
  point on the domain's nappe, which is where its faces lie.
- *"The box range can disagree with the surface range."* Both enclose the face, so they
  meet. If floating point ever makes them disjoint, the surface range is kept.
- *"Apart gaps are wide."* The bracket is the one that decided it. Two bodies decided
  apart by their boxes report `[box gap, inf)`. This keeps the apart path at the bounds
  test's cost. A caller wanting a narrow gap calls `scx_bodyq::contact` with
  `Aim::Width`.

**Truths (`tests/interference.rs`, 8 tests).**
- `spheres_apart_bracket_their_distance`: r=1 at the origin against r=2 at three places
  (along an axis, slantwise, 0.01 off contact), both orders. Each gap is the distance
  between centres less the radii.
- `spheres_overlapping_bracket_their_penetration`:
  - equal spheres 1.5 apart: 0.5, width under 1e-4;
  - three more cases, including r=3 holding the unit sphere off-centre: `r1 + r2 - d`,
    lower end above 0, both orders.
- `boxes_apart_bracket_their_distance`: face to face 1.5, edge to edge √2, corner to
  corner √14.
- `boxes_overlapping_bracket_their_penetration`: 0.5, 1.5 (nested) and 0.75, each width
  under 1e-4, both orders.
- `a_box_on_a_box_touches_over_their_overlap`: one `Flush`, area 1.5, `Chart::Plane`,
  both orders.
- `a_sphere_on_a_box_touches_at_a_point`: one `Near` whose two points are the tangent
  point (1, 0.7, 1), on a face.
- `a_frustum_in_a_countersink_touches_over_its_wall`:
  - seated: one `Flush` on the seat, `Chart::Cone`, area `3π√5` (`π(r0 + r1)` times the
    slant);
  - raised 0.5: the gap holds `0.5 · sin` of the cone's half-angle, `0.25 · 2/√5`;
  - lowered 0.5: the depth holds 0.5, since lifting it 0.5 seats it again.
- `operands_with_no_solid_or_of_another_document_are_refused`: a wire either side is
  `NotSolid(operand)`, named `interference_refused`. A body of another resolution is
  `OtherDocument`.

**Work.** Before BO19, the way to ask was a Boolean intersection, inspecting the result.
A throwaway timer and units print (not committed) ran 20 calls per case in a debug build
on the build server. "Search" is the bare `contact` call `interference` makes;
"Intersect" is `boolean(a, b, Intersect)`. Units of different operations count different
steps, so compare units only within a row's first two columns.

| Case | Search units | Interference units | Search (µs) | Interference (µs) | Intersect units | Intersect (µs) |
|---|---|---|---|---|---|---|
| apart, spheres | 0 | 0 | 69 | 9 | 1 | 234 |
| apart, boxes (edge to edge) | 0 | 0 | 29 | 15 | 6 | 279 |
| apart, frustum raised 0.5 | 48,981 | 48,981 | 1,350,904 | 1,338,823 | 73 | 933 |
| touch, box on box | 186 | 243 | 7,473 | 9,030 | 129 | 1,326 |
| touch, sphere on box | 371 | 388 | 21,325 | 24,432 | 28 | 545 |
| touch, frustum seated | 55 | 439 | 11,257 | 23,379 | 331 | 5,103 |
| overlap, spheres | 885 | 907 | 136,037 | 138,428 | 33 | 3,993 |
| overlap, boxes | 138 | 339 | 2,465 | 4,324 | 149 | 1,542 |
| overlap, frustum lowered 0.5 | 5,404 | 5,540 | 295,517 | 297,452 | 91 | 2,093 |

- *Apart.* Interference adds nothing to the search: 0 units more in all three cases. The
  first two are decided by the boxes.
- *Touching.* `flush_contact` adds 17 to 57 units (1.5 to 3 ms). The seated frustum's
  Boolean adds 384 units and 12 ms.
- *Overlapping.* The depth bracket adds 22 to 201 units (1.9 to 2.4 ms).
- *The search dominates.* Where the boxes overlap, BW3's search takes 1.6 to 1,450 times
  as long as the whole intersection. The worst is the raised frustum: two coaxial cones
  whose nearest points form a whole circle, so branch and bound cannot prune, and the
  lower end creeps up to 0.00035 against a gap of 0.224. That cost is the search's, not
  this method's, and is the first open question.

**Deviations.**
- Undecided interiors go to the Boolean (stages 1 to 6), not stages 1-2 alone (above).
- `Touch` lists flush patches, else the single nearest witness. Point or line contacts
  next to a patch, or several separate point contacts, are not listed.

**Open.**
- BW3's search on coaxial or other degenerate nearest sets (a circle of feet): a closed
  form for analytic pairs, or a pair gap from the surfaces' own `closest`, would turn
  1.35 s into microseconds. This is a bodyq follow-up.
- The depth's lower end is 0 when no candidate point lies inside both bodies (the
  lowered frustum, whose overlap is a thin conical shell). The upper end there is the
  axis push, 1.5 against 0.5.
- Enumerate all point and line contacts, not only the nearest, if the app needs them.
- An unsettled flush pair refuses the whole answer. It could instead return `Touch`
  with the pair named as unsettled.

### 13.81b RP7c as built (11-29)

RP7c follows up open question 1 of 13.81. A wrapping face's seam on `AngleLine` or `OnChart` pcurves (a refit sphere's or torus's meridians off their fit) is now handled the way 13.81 handled iso `Line2` seams: in the writer, certified, and with no change to a face the check passes. RP7c also records what a constructed case reaches of `EdgeOff` and `Pcurve`.

**What was wrong.** The rebuild puts a new surface under edges that stay the original exact circles and lines. On a bulged body the fitted sphere's or torus's centre and axis are a little off those circles. That fails in one of three ways, depending on the size:
- At 2.5 mm (sphere), a meridian's exact form runs past a pole by up to 1e-7 rad. `sphere_meridian` refused it as `CrossesPole`, and the face ended `Pcurve(CrossesPole)`.
- At 0.25 mm (sphere), the circle is farther off its fit than the exact forms' `NEAR` (1e-6 relative). The chart cannot carry a meridian that ends on the poles, so the face ended `Pcurve(NeedsFit)`.
- On a torus, at every scale, and on a cylinder at 0.04 mm: the seam's uses (exact iso lines, or `OnChart` once off by more than `NEAR`) and the cap circles' ends sit a few billionths apart across the period. A thin row of the face was then wider than a turn, and the check refused it as `FaceWraps`. On the small cylinder the two caps' circles start at azimuths that differ by about 1.6e-9, so the 13.81 pass could not put the seam where both caps meet it.

**Near forms (scx-surface).** `near_form(curve, surface, over, within) -> Option<Curve2>` is a new public function. It gives a circle's closed form on a cylinder, cone, sphere or torus when the circle stands within `within` of the surface, rather than within `NEAR`. The tolerance is `near = within / radius`, never below `NEAR`. It is the same parallel, meridian or tube circle `closed_form` would give, with the closeness checks taking `near` in place of `NEAR`. It keeps the circle's own parameter, so the certified parametric gap `|S(p(t)) - C(t)|` stays the circle's distance from the surface. A meridian past a pole by up to `near` is put back on the pole, which replaces the private `past_pole`.

`pcurve_of_projection` uses it in two places:
- for a `CrossesPole` refusal from the exact forms;
- when the chart gives nothing (`NeedsFit`).

Each result is held to the projection's reach, as before. `parallel`, `sphere_meridian` and `tube_circle` now take the tolerance as an argument. `closed_form` passes `NEAR`, and `POLE_SLACK` for the meridian, so `pcurve_of` is unchanged.

**The seam pass (scx-brep).** `seam_pair` in `Draft::write_pcurves_projecting` now works as follows:
- **When it acts.** It runs only when `check::wraps(domain, loops)` says a direction wraps. `check::wraps` is the check's own test on the check's own samples (`SEGMENTS` per use, the hull and then `widest_row`), factored out of `face_check` as `too_wide`. In 13.81 the pass compared the uses' ends against the check's test. That missed the torus, whose ends stay inside the period while its sampled rows do not. The new trigger is exactly the check's verdict, so a face the check passes is still written as before.
- **Refitting a seam use.** A seam use that is not iso is given `near_form` of its edge, lifted by whole periods to where it stands. Both uses of a pair must be iso once refit.
- **Placing the pair.** The pair is placed at `c` and `c` plus the whole periods between them, as before.
- **Turning the neighbours.** Each use joining the pair that runs along the direction (a cap's circle as an `AngleLine` of rate 0, or a `Line2` along it) is turned to meet the pair where it now stands. A `Line2` is shifted; an `AngleLine`'s start is moved by secant steps on the arc parameter, at most 8, stopping when the miss stops shrinking (`along_to`). A neighbour that is not of either kind is tried again on its near form. With the neighbours turned, every row is one period wide.
- **Rechecking.** Turning the uses along one direction can widen the other, so the directions are taken again while one still wraps, at most twice round (4 passes).
- **Certifying.** Each moved, refit or turned use is flagged projected. Its gap is certified and returned, as 13.81 does for the seam pair.
- **Gating.** The pass returns at once when no loop uses an edge twice, once each way. The check's verdict is computed again only after a direction acted.

`WRAP_SLACK` is private again. `check` exports `wraps` to the crate.

**For and against.**
- *A near form instead of widening `NEAR`.* For: `pcurve_of` stays exact by contract, and the looser form is only offered where a gap will be certified against the edge's reach. Against: two tolerances for one family of forms. `near_form` reuses `closed_form`'s helpers so that they cannot drift apart.
- *The check's own test as the trigger.* For: it cannot disagree with the check, and it caught the torus. Against: it costs 9 point evaluations per use on every seamed face, where the old ends test cost 2 (measured below). Only faces with a seam pay it.
- *Turning neighbours rather than moving the seam to a compromise.* For: two caps that meet the seam at different azimuths cannot both be met by one iso line; 13.81's open question 1 is exactly that case. Turning each cap by its own few billionths is certified like any other move. Against: the caps are rewritten as well as the seam, so there are more gaps to certify.
- *Secant steps in `along_to`.* `AngleLine2`'s arc parameter has no closed inverse. The steps converge in 1 or 2 iterations in every case here (58 iterations over 30 calls). If they stall, the best line found is kept, and the check's verdict decides the face.

**EdgeOff is reached.** `rebuild::a_wall_swollen_past_its_edges_is_kept_with_an_edge_off` builds the case:
- The body: the r 2 h 5 wall's NURBS form, swollen radially by 0.99 of the zone and bulged by 0.9 of the tolerance.
- The input is valid: the check is clean, because each edge is within the zone of the face.
- The proof passes, but the fitted cylinder stands farther from a cap circle than that edge's reach. The certified gap is [1.1685e-5, 1.1710e-5] mm against an allowed 1e-5 mm.
- The face is skipped as `RebuildCause::EdgeOff`, with the lower end of the gap past the reach, and is kept on its surface. The body stays clean.

This corrects 13.81's "still not reached". That search held the surface's offset from the edges at zero, and the swell is what breaks it: the proof's tolerance bounds the surface's distance from its fit, not the edges' distance from the fit.

**Pcurve is not reached.** Every route was tried and recorded:
- `OffSurface` cannot happen. The rebuild's `within` is the edge's reach plus the certified deviation, and every edge of a valid input lies within that of the fit.
- `Gap` comes only from a stop or a non-finite bracket. A stop ends the call `Cancelled` before the install. A budget cut anywhere ends `Exhausted`; budget sweeps of the bulged sphere, torus and cylinder gave nothing else.
- `Absent` and `Pending` cannot occur on a draft the rebuild made itself.
- `CrossesPole` within the reach is now taken by `near_form`. That was the only route reached before RP7c, on the 0.25 mm sphere as `NeedsFit`.
- What remains in theory is `NeedsFit` for an edge that is not a circle (a line or a NURBS curve) crossing the refit surface's axis or pole, which the chart cannot carry. No constructed body reached it. The made bodies' edges on spheres and tori are all circles, and a NURBS edge through a pole of a surface proved a sphere would need a body whose seam is not a meridian.

The writer-level test of 13.81 still covers `PcurveWriteError::Gap`.

**Tests (scx-repair `rebuild`).**
- `a_sphere_off_its_fit_is_rebuilt_with_its_meridians_near`: radius 2.5 (formerly `CrossesPole`) and 0.25 (formerly `NeedsFit`), at 0.5 and 0.9 of the tolerance. Each is rebuilt with nothing skipped and a clean check. The seam's two uses are V-axis `AngleLine`s, each with a certified bound within the zone.
- `a_torus_off_its_fit_has_its_seams_put_on_one_line_each`: 4/1 mm at 0.5 and 0.9, and 0.08/0.02 mm at 0.9 (formerly `FaceWraps`). Each is rebuilt clean, with its four uses all `AngleLine`s of rate 0.
- `a_small_wall_has_its_caps_turned_to_meet_its_seam`: a 0.04 mm by 0.1 mm wall bulged beside a cap (formerly `FaceWraps`). It is rebuilt clean, and every use ends where the next starts across the period, to rounding.
- `a_wall_swollen_past_its_edges_is_kept_with_an_edge_off`: as above.

No test is removed. Sweeps run during the work, which are not committed: every bulged sphere, torus and cylinder at scales 1 to 0.001, bulged 0.5 to 0.99 of the tolerance at the middle and beside a cap, rebuilds with a clean check.

**Measured** (throwaway counters, not committed), over the `scx-repair`, `scx-brep`, `scx-surface` and `scx-stitch` suites (686 tests):
- `seam_pair` ran 11195 times, the same count as in 13.81. Where no loop uses an edge twice, one scan returns at once with no evaluation. That is equal to 13.81's one scan.
- 29 runs had a seam. 14 of those were faces the check passes: one `wraps` each, 36 point evaluations (4 uses times 9). In 13.81 the cost there was 8 (2 per use), so these faces now cost 28 evaluations more.
- 15 runs changed a face, all of them rebuilds of a face that would wrap. They took 2 or 3 `wraps` calls (72 to 108 evaluations) and moved 46 uses in all. Each moved use costs one certified gap search, as a projected use does.
- `wraps` in total: 46 calls, 1656 point evaluations.
- `near_form`: 49 calls, from both the seam pass and `pcurve_of_projection`'s fallbacks.
- `along_to`: 30 calls, 58 secant iterations.
- Faces with no seam (planes, caps, open patches): no added work beyond the early return.

**Open.**
- `near_form`'s torus test for a tube circle accepts `|dist - major| <= near * major`, which is looser than the exact form's per-radius test. The gap is certified regardless, but a tighter bound would offer the form less often.
- The direction loop stops after 4 passes. No case here needed more than 3 `wraps` calls. A face still wrapping after 4 is refused by the check, as before.
- An `OnChart` seam that the check passes stays `OnChart`, by design (seen in the uncommitted sweeps on small tori at half the tolerance). The pass changes only what the check refuses.
- `Pcurve` through the rebuild needs a non-circle edge across a refit pole or axis. Building one would take a stitched or imported body.

Proposed 04 row: "RP7c (11-29): a wrapping face's seam on meridians or `OnChart` uses (sphere, torus, a small wall) is refit to its near closed form (`scx_surface::near_form`, a circle within the reach), put on one line, and the uses joining it turned to meet it, all certified. The trigger is the check's own `wraps`, so a face the check passes is unchanged. `EdgeOff` is reached by a swollen wall; `Pcurve` is not, and 75 §13.81b records why."

### 13.67 RP6 as built (11-28)

`scx_repair::patch_holes(&Brep, OnItemFailure, &mut Cx) -> Result<Patched, RepairError>` fills each loop of a body's open edges: a plane face where the loop is certified on one plane, otherwise MK11's patch (§13.51) joined in place, with the tangency to each neighbour measured. The public API:
- `scx_repair::{patch_holes, Patched, Hole, Fill, Join, PatchCause}`.
  - `Patched { done: Done<PatchCause>, holes: Vec<Hole> }`.
  - `Hole { item, edges, fill, faces, joins, inner }`: the item number, the hole's edges in loop order, `Fill::{Plane, Coons, NSided}`, the new faces, the joins to the neighbours and, for an n-sided patch, the joins between its own faces.
  - `Join { edge, faces: [FaceId; 2], tangency: Tangency }`, the patch's face first.
  - `PatchCause::{NotALoop { edges, vertex }, Patch { edges, cause: PatchError }, Pcurve { edges, cause: PcurveWriteError }}`, with `kind()`, `name()` and `edges()`; `RepairCause::Patch` and `RepairDefect::Patch`.
- `Step::Patch` in RP8's list (§13.59), added on the merge with main: `patch_holes` called with the list's mode and budget, its causes as `RepairCause::Patch`, as the list's module asked of RP6.
- In `scx-mass` (no API change), three fixes to the enclosure engine that the patched body needed, below.

Decisions.
- **Holes are loops of open edges in id order, and a vertex where open edges branch is `NotALoop`.** Each loop runs against the senses its neighbours use, so the patch uses each edge the other way, as a closed body does. Items are numbered by the lowest edge; Stop reports the lowest failure and Skip patches the rest.
  - For: which loop is meant at a branch is not guessed.
  - Against: two holes that touch at a vertex are refused together, though each is a loop on its own.
- **A plane fill is exact and changes nothing else.** The plane is that of a circle or ellipse in the loop, else the loop's Newell plane through its middle. Each edge is bounded from it in closed form (a line by its ends, a conic by its centre and axes, a NURBS curve by its control points), and the loop must be within the zone. The face uses the loop's own edges, its pcurves written by `Draft::write_pcurves_projecting`.
  - For: a box's top and a cylinder's cap come back as the faces they were.
  - Against: a loop just off a plane (beyond the zone) goes to MK11, which then makes a nearly flat Coons patch.
- **MK11's patch is joined in place, not sewn by RP5 (deviation from §7).** Its corners are mapped to the hole's vertices (each within the zone). Each hole edge takes the patch's side curve, its iso-curve to one rounding, so the patch's pcurves stay exact. An n-sided patch's halves replace the edge, its middle a new vertex. The neighbours' pcurves are written again on the new curves, and a patch running the hole the wrong way is turned over by `Draft::reverse_sheet`. A closed result is then oriented by `stitch(&[&joined], Want::Closed)`, which joins nothing.
  - For: the sew's fit failed on curved holes (a cylinder's arc against the Coons side, each on its own parameter). Here no curve is fitted, and the edge ids and vertices of the hole are kept.
  - Against: a neighbour on a NURBS surface has no exact pcurve for a new curve until BR9, so it gives `PatchCause::Pcurve`.
- **G1 is measured, not imposed.** For each join, nine stations are sampled. If the largest angle is above `G1_ANGLE` the join is `Unproven { sampled }`. Otherwise the edge is cut into four pieces, each enclosed (halved up to 10 times), and the join is `Within { angle }` when every piece proves it. Each enclosed piece is one budget unit. The patch is kept either way, as 01's hole fill does.
  - For: R10, a bound or an honest `Unproven`.
  - Against: both sides are read over the patch use's interval, which holds because the edge's curve is the patch's side; a join whose neighbour runs on a different parameter would need its own.
- **A rational pcurve is enclosed in pieces.** A neighbour's pcurve that is a rational line (weights `(1-t)+t`) has no finite `point_over` over `[0, 1]`, because the weight's naive enclosure is `[0, 2]`. `uv_box` takes the union over four sub-intervals, so the net exists and the enclosure proves the join.
- **Three `scx-mass` enclosure fixes.** The patched curved body's volume sign (the stitch's orientation) was `Undecided` after 131,072 cells (`CellCap`, about 40 s):
  1. `rough()` counted a NURBS surface's end knots as break lines. Every cell's rounded range straddled the domain's edge, so every cell took the cross-line branch, whose hull was infinite. End knots are no longer lines.
  2. In a Taylor span cell over a wide `u` range, the interval weight held 0, so the remainder was infinite and both widths `0 x inf = NaN`. `wt >= ws` was then false and the engine split only along `s`. Non-finite widths now alternate by depth.
  3. The running `lo` and `hi` drifted after huge finite cells were tallied in and out (lo -1003 against a true -982.83), so `done` never held. The drift is now counted per tally, and `lo` and `hi` are summed afresh from the cells when it passes `1e-9` of their size (at most every eighth growth of the cell list).
  - After: 139 cells. No existing enclosure changes its value; one changes its work (below).

Truths (`scx-repair/tests/patch.rs`, 9 tests, each patched solid checked by `scx_check`):
- A box less its top is patched with one plane face back to a solid of 6 faces and volume 6000.
- A cylinder less a cap is patched with a plane face on the circle, the volume `250 pi`.
- A rounded-corner extrusion less its fillet face is patched by a Coons patch (two arcs and two lines, MK11's exact cylinder): one face, four joins, the two to the tangent walls `Within` (`<= G1_ANGLE`; 1.6e-151 and 1.3e-5), the two to the caps `Unproven` at `pi/2`, and the volume `5 (200 - 16 + 4 pi)` to `1e-6`.
- A closed body is returned as it is, with no work.
- Holes meeting at a vertex are `NotALoop` under Stop, every item under Skip as `Items`, and a hole on its own is still patched.
- A body of another document is `OtherDocument`. A budget of 1 is `Exhausted`, and a set stop `Cancelled`.
- Patching is deterministic to the bit.
- `repair(&[Step::Patch])` is the entry run by hand (body, changes, work), and on a closed body `NothingToRepair`.

No test was removed. The `scx-mass` fixes are covered through the curved-hole test and the existing `scx-mass` and difftest `t_mass` and `t_slice` suites, with no direct `scx-mass` test added.

Work. Release timer on the main box, best of 21; units are the call's budget:

| case | fill | units | time |
|---|---|---|---|
| box less top | Plane | 1,259 | 269 us |
| cylinder less cap | Plane | 3,092 | 888 us |
| curved hole | Coons | 11,619 | 13.2 ms |
| closed body | none | 0 | 0.1 us |
| two holes at a vertex, Stop | refused | - | 1.7 us |
| two holes at a vertex, Skip | refused | - | 5.3 us |
| one hole beside them | Plane | 1 | 9.4 us |

Enclosure cells before and after the `scx-mass` fixes, as a multiset of the engine's runs over the `scx-mass` and `scx-repair` tests and difftest `t_mass` and `t_slice` (a throwaway counter):
- Every existing run is identical except `scx-mass/tests/knot_spans.rs::an_enclosure_across_a_c0_knot_holds_its_closed_form`, whose enclosure went from 3,694 to 2,660 cells (both holding 1.08533...) and whose two volume signs went from 253 to 208 cells each. That surface's end knots were counted as lines before.
- The curved hole's sign went from 131,072 cells (`CellCap`) to 139.
- The resum never fires on the existing runs.
- In total 630,061 cells before and 367,426 after.

Deviations from §7:
- The patch is joined in place, not sewn by RP5 (above).
- `scx-mass`'s enclosure engine is changed (three fixes), outside the crate the task names.
- A neighbour on a NURBS surface is `PatchCause::Pcurve` until BR9.

Open questions:
1. Holes that touch at a vertex: split them by the faces' sense round the vertex, as a closed body's loops are, instead of refusing?
2. The tangency reads both sides over the patch use's interval. Should `Join` carry each side's interval for a future fill whose sides are not the edge's curve?
3. Should the drift resum in `scx-mass` also run once before `CellCap` is reported, so a cap is never the drift's?

### 13.84 MK11g as built (11-29)

Builder MK11g, on the row (§7, line 982) and research 80's BL14b: certified G1 inner joins
for the n-sided fill. 13.51 built the pin's straight lines to the centroid, which are G0 by
construction but not G1 (the sphere octant's joins `Unproven` at 0.204 rad), so no
certificate could prove them; the construction changed first, then the certificate.

**Built.** `crates/scx-make/src/patch/hermite.rs` (new), `patch/n_sided.rs`, `patch/join.rs`,
`patch/mod.rs` (`PatchUnsupported::CentrePlane`, `patch_centre_plane`), tests in
`crates/scx-make/tests/patch.rs`.

- **Construction: bicubically blended Coons patches, G1 across the inner curves by
  construction.** Each face is the Hermite-blended Coons patch of its four sides and the
  cross derivatives along them (`hermite_net`, homogeneous R4, degree 4 in both directions).
  The centre is the mean of the side middles; the spokes `e_j` are the first harmonic of the
  middles about it, so `e_(j - 1) + e_(j + 1) = 2 cos(2 pi / n) e_j` and the centre has one
  tangent plane (`X`, `Y`); where `X x Y` is under the zone times the longer the input is
  `Unsupported(CentrePlane)` (middles on one line). Inner curve `L_j` is a quartic from the
  side middle (leaving along the side's cross direction towards the centre) to the centre
  (arriving along `-e_j`, no curvature there); straight where that is the line, as on a flat
  regular boundary. Across `L_j` the two faces' cross derivatives sum to
  `beta1 t L_j'(t)` with `beta1 = -2 cos(2 pi / n)` (G1, the Hosaka-Kimura/Gregory
  condition with linear `beta`), the centre twists taken with
  `lambda = cos / (1 + cos)` (n >= 3) so both faces' derivatives at the centre lie in its
  plane. Where the side is kinked or has a knot at its middle the halves' derivatives differ
  and `g H0` carries the difference; that join is then not G1 and comes out `Unproven`.
  - For: every non-kinked join is G1 by construction, so a certificate can prove it; exact
    on the boundary (the sides are the given curves, certified by `span_bound` as before);
    flat boundaries keep planar faces.
  - Against: degree 4 (10 knots each way against the pin's bilinear lines), which is most
    of the added time below; the boundary's own cross derivatives (G1 to the neighbouring
    faces) are free here (cubic between the ends), so meeting the neighbours G1 is left to
    BL14b, which can supply them. Taken.
  - Not taken: a Gregory patch (rational in the corners, not a NURBS face); a C1 macro
    patch split (more faces, still needs the same centre condition).
- **Certificate: Bernstein coefficients where a piece is a whole span of both patches.** The
  normal multiple along the side, `N = w Xu x Xv + w_v X x Xu + w_u Xv x X`, is a polynomial
  in the side parameter. Where the piece `[a, b]` is a whole v-span of this face and
  `[1 - b, 1 - a]` is exactly (by `two_sum`) a whole u-span of the face before, both faces'
  forms come exact from `NurbsSurface::bernstein_over`, the edge rows and their first
  cross rows give `N1` and `N2` as Bernstein polynomials with a running rounding bound
  (`scx_algo::bernstein::Bounded3`/`Poly3`), and
  `sin <= |coefs(N1 x N2)| / sqrt(min |coef N1|^2 * min |coef N2|^2)` with `N1 . N2 > 0`
  required. Elsewhere (a piece not on both faces' knots, or `1 - k` inexact) the second-order
  Taylor form of 13.51 (`partials_over`) is the fallback. Halving splits the forms
  (`Bounded::quarter`); the midpoint measurement, the early `Unproven` past `G1_ANGLE` and
  depth 10 are kept, one budget unit a piece.
  - For: the Taylor form needed 99 pieces (5.9 ms) on the octant and still reached
    `Unproven` near the corners; the coefficients prove every join in one piece at about
    1e-13, a hull bound with no derivative widening.
  - Against: the fallback stays for misaligned knots and is slower and weaker there (it may
    leave a G1 join `Unproven`); the bound needs `N1 . N2 > 0` coefficient-wise, so it
    cannot prove joins near 90 deg (not wanted).
- **Measured against truth.** Flat pentagon: all five joins `Within` 1.5e-154 (exactly
  planar), area as before. Sphere octant: all three joins `Within` 4.42e-13 (13.51:
  `Unproven` 0.204); the radial deviation of the interior is recorded as in 13.51 (the
  centre is still the middles' mean). Non-planar boundaries of 4 to 7 cubic sides (corner
  heights `0.15 r (1 + cos 2a)`, each side bulging in z): every join `Within` at or above
  its largest angle sampled at 65 points (measured about 1e-13; the scratch bulge and
  zig-zag cases in the table likewise). A side kinked at its middle: that join `Unproven` with its
  sampled angle, the others `Within`. Middles on one line: `Unsupported(CentrePlane)`.
- **Work before and after.** Throwaway timers (release, median of 100 runs, not committed);
  budget units unchanged in every case:

  | case | before | after | joins before | joins after |
  | --- | --- | --- | --- | --- |
  | flat pentagon | 86.0 us, 15 units | 199.9 us, 15 units | `Within` | `Within` 1.5e-154 |
  | sphere octant | 60.0 us, 9 units | 153.3 us, 9 units | `Unproven` 0.204 | `Within` 4.4e-13 |
  | square | 69.5 us, 12 units | 162.4 us, 12 units | `Within` | `Within` |
  | six-sided bulge | 143.4 us, 18 units | 244.0 us, 18 units | `Unproven` up to 0.238 | `Within` ~8e-14 |
  | five-sided bulge | 117.7 us, 15 units | 205.5 us, 15 units | `Unproven` | `Within` ~5e-14 |
  | seven-sided zig-zag | 97.7 us, 21 units | 270.7 us, 21 units | `Unproven` | `Within` ~9e-14 |

  Pentagon after, cumulative: construction 33 us, sheet +13, side bounds +30, joins +38.
  The added time is the degree-4 patches in construction, sheet and side bounds (the joins'
  share is a fifth); it is the cost of G1, not a search, and no unit count grew. With the
  Taylor certificate alone the octant was 5.9 ms and 99 units, which is why the Bernstein
  path was built on this branch.
- **Removed on purpose.** None. Updated: the sphere octant test now expects proved joins
  (13.51 expected `Unproven`).
- Open: a side with a knot or kink at its 0.5 split gives a non-G1 middle and an `Unproven`
  join (splitting at a smooth point instead would avoid it); the outer cross-derivative
  fields could be exposed for BL14b's G1 to the neighbours; pieces on the Taylor fallback
  are slow and may stay `Unproven`; patch shape for very irregular spokes is not measured.

### 13.79 PK4b as built (11-29)

PK4b gives the in-volume source (PK4) tighter enclosures for FT7's certificate. They are
built on FT7c, whose default enclosure is one evaluation over a bivariate interval jet of
total order 3, met with a centred form. Over a box, that jet repeats the box at every step of
the definition: bend, then unbend, or a bend of a NURBS base. So for those sources its widths,
not the fit, hold the bound up.

**What it adds.**
- `SurfaceFn::partials_over_tight` (default `None`). These are enclosures of the same
  partials, tighter but costlier.
- For `InVolume`'s source, they are the Taylor form about the box's middle. Terms below total
  order 4 come from the default enclosures at the middle (`partials_over` at the point, one
  evaluation over a point jet of order 3), which `over_box` computes when it asks for a take
  and hands to the source (`partials_over_tight(u, v, about, at)`), so a take costs one series
  evaluation and one point jet, not two series. Main's `partials_at` (order 2, what the
  centred forms read) is too short for the order-3 centre terms, so it is not reused. The order-4 terms come from the series over the box. The result is
  met with the box series' own enclosure. The box enters only the last terms,
  `O(h^(4-a-b))` for partial `(a, b)`.
- `Ser` (the truncated series) is generic over its storage width, so a series of order `n`
  holds `(n+1)^2` terms instead of a fixed 7 x 7. This changes no result. Against old FT7 it
  was about 1.8x per evaluation.
- In `over_box`, a box takes the tight enclosure, met with the default one, when two things
  hold. First, its default bound is past what the search needs: always for a cell's first
  boxes, so the rank stays independent of the aim, and otherwise past the larger of the aim
  and the close-to-the-points level. Second, its parent did not take it and fail. A take
  that leaves the bound above `TIGHTEN` = 0.5 of the default marks the box `Tight::Failed`,
  and its halves inherit that.
- What a box takes is kept for the whole search (`Certified::taken`, by the box's ends). A
  refit re-measures every cell, and a cell whose knots did not change meets the same first
  boxes again; it reuses the kept enclosures instead of asking the source again. Both
  outcomes are kept: a failed take still tightens the bound somewhat.
  The map is a plain ordered map, so `Measure::cell` and `search` now take the source by
  `&mut` (interior mutability is not allowed in the crate).

**Choosing the test.** Each variant was run in one binary, interleaved with main, taking the
best of 2. Variants that did not hold up:
- Always tightening: 1.5-2.8x slower on the rows that do not gain.
- A floor test (the bound recomputed with the source's enclosures shrunk to their midpoints,
  tightening when that is below half, a quarter or a tenth of the bound):
  - It does not predict the gain. The gain comes from interval dependency in the source's
    evaluation, which the cheap enclosure cannot see.
  - At 0.5 it kept the gains but cost 16-34% elsewhere.
  - At 0.1 it lost most of the gains.
- Tightening only when the floor reaches the need: +45% on twisted-cyl at 1e-3.
- First boxes only: no gain.
- A whole-search gate (stop once fewer than 1 in 8 or 1 in 4 of 16 or 32 takes helped): it
  lost the bent-NURBS gain. There, the large first boxes fail and the small boxes deep in the
  search are where it helps.

Inheriting the failure is the only test that kept both gains.

**Making the failed takes cheap (second round, coordinator ruling).** Side-channel counts
showed that on twisted-cyl and helix every take is a cell's first box and every one fails;
no child ever takes (they inherit the failure). Each take cost about 50-70 µs, 5-7 default
evaluations, and the slowdown equalled the time in takes (helix 1e-6: 70 takes, 3.5 ms).
Variants, each in one binary, interleaved, best of 3:
- Skip a box that failed in an earlier round (exact box): twisted-cyl at 1e-6 went from 131k
  to 160k evaluations. A failed take still tightens, so skipping it loosens the bound and
  splits more.
- Skip any box inside one that failed earlier: the slow rows matched main, but both gains
  were lost. The large boxes of the first rounds fail, and the small boxes later are where
  the form helps.
- Take lazily, only when a box reaches the top of the heap: worse everywhere. Nearly every
  first box that takes is one the search pops anyway, and the retake re-evaluates the box.
- Keep every take's enclosures by box and reuse them (built): twisted-cyl 1e-6 from +16% to
  +2%, the first-round rows a few percent.
- Reuse the centre series across a split's children: on the slow rows children never take,
  so this cannot help them. Using the default enclosures at the centre instead of a centre
  series gives the same saving to every take (built): about 35% of a take. A depth or order switch was
not tried (coordinator ruling: such a switch depends on the aim).

**Measured.** On the tree merged with main (whose box centre now reads `partials_at`), one
binary, interleaved, best of 3, light lane. Main is FT7c without the override. Times are
noisy at about ±5-10% (the faster PK4b times at equal evaluations are load). Every row ends
Within with a certified bound.

| row | aim | main spans / evals / ms | PK4b spans / evals / ms | time |
|---|---|---|---|---|
| bent-plane | 1e-3 | 1x1 / 64 / 0.9 | 1x1 / 66 / 0.9 | +0% |
| bent-plane | 1e-6 | 8x4 / 2,338 / 20.4 | 8x4 / 2,424 / 19.3 | -5% |
| twisted-cyl | 1e-3 | 31x2 / 3,367 / 36.6 | 31x2 / 3,531 / 37.6 | +3% |
| twisted-cyl | 1e-6 | 142x16 / 131,238 / 1,699 | 139x16 / 126,289 / 1,503 | -12% |
| helix | 1e-3 | 1x8 / 652 / 5.7 | 1x8 / 682 / 5.7 | +0% |
| helix | 1e-6 | 1x32 / 2,338 / 23.1 | 1x32 / 2,464 / 23.3 | +1% |
| identity | 1e-3 | 2x1 / 810 / 12.9 | 2x1 / 816 / 10.9 | -16% |
| identity | 1e-6 | 8x4 / 25,939 / 459 | 4x2 / 6,333 / 128 | 3.6x faster |
| bent-nurbs | 1e-3 | 8x2 / 6,747 / 228 | 8x2 / 6,791 / 180 | -21% |
| bent-nurbs | 1e-6 | 73x8 / 469,658 / 13,524 | 34x4 / 83,142 / 3,766 | 3.6x faster |

A second run of the formerly slow rows, best of 5: twisted-cyl 1e-3 36.8 / 37.4 ms (+2%),
1e-6 1,655 / 1,659 ms; helix 1e-3 6.5 / 6.4 ms, 1e-6 25.5 / 25.2 ms; bent-plane 1e-6
19.7 / 18.8 ms. Before the merge (same method, against the earlier main) twisted-cyl and
helix at 1e-3 were +14% and +12%.

The evaluation counts charge a tight take as 2 units, the same as a default box, though it
costs about 3-4 default evaluations; a reused take is not charged.

**Against the target.** The target was every row within about 10% of FT7c. It is met on the
merged tree: no row is more than +3% (twisted-cyl 1e-3), and the identity and bent-NURBS
gains at 1e-6 hold (3.6x). What limits the slow rows: each cell meets its first boxes
untried, and the rank needs them taken whatever the aim, so a source the form never helps
pays one failed take per first box of each new cell; that take is one order-4 series over the
box and one order-3 point jet. `Ser`'s arithmetic has no slack left (products skip exact
zeros, the compositions need the powers). Fewer takes there needs a rule that predicts
failure, and the tests tried (a floor, containment, a whole-search gate) each lost a gain; no
depth or order switch was added.

**Follow-ups.**
- FT7d: subtract FT7's fit term by term inside the Taylor form, so the fit's own enclosure
  no longer floors the bound at `h^3` where the error falls as `h^4`. This should help every
  row, not just the dependent sources, and is the bigger win. Done in FT7d (§13.79b).
- A predictor of failure that keeps both gains is open; the failed first-box takes remain
  the slow rows' only added work.
- Q2 (a per-cell bound) did not fall out cheaply and is not done.

**Tests.**
- `taylor_forms_hold_the_partials` (in_volume): over boxes of four truths, the forms (through
  `partials_over_tight`, given the default enclosures at the middle) hold the value and every
  partial to total order 3 at a 6 x 6 grid. They are no wider than the box
  series. For bend then unbend, `F_uu` is under half as wide.
- `interval_series_hold_the_point_series` (series): the interval series holds the point
  series.
- No test removed.

### 13.79b FT7d as built (11-29)

FT7d does PK4b's first follow-up (§13.79): the certificate subtracts FT7's fit term by term
inside the Taylor form, so the fit's own enclosure no longer floors the bound at `h^3` where
the error falls as `h^4`.

**What changed.**
- `SurfaceFn::partials_over_tight(u, v, about, at)` is replaced by
  `SurfaceFn::partials_over_deep(u, v) -> Option<SurfaceJet<[Ivl; D], 4>>` (default `None`):
  the source's partials over the box to total order 4, nothing more. The Taylor form moved
  out of the source and into the certificate, which is the only place both `F` and `S` are
  known. `InVolume`'s source gives its series over the box (order 4, coefficient `(i, j)`
  times `i! j!`).
- `g_taylor` in `approximate.rs` assembles `g = F - S` about the box's centre. Below total
  order 4 each coefficient is `(F^(i,j)(m) - S^(i,j)(m)) / (i! j!)`, both partials enclosed at
  the point (`partials_over` at the centre and `partials_over_piece::<3>` at the centre), so
  the difference is a narrow point interval and, where the fit matches `F`'s low-order terms,
  near zero. The order-4 remainder is `F`'s deep enclosure less `S`'s over the box
  (`partials_over_piece::<4>`). Each partial `(a, b)` of `g` is the form's derivative,
  `O(h^(4-a-b))` wide. It is met with `diff(F_over, S_over)` at order 3 and 4 and with the
  default difference.
- What a box keeps (`Certified::taken`) is the source's part only (`Deep { at, over }`): `S`
  changes with every refit, so the fit's jets are recomputed per take.
- A new gate, `REACH` = 64: a box whose default bound is past 64 times what the search needs
  does not take (first boxes, which need 0, still always do, so the rank stays independent
  of the aim). `TIGHTEN` and the inherited failure are unchanged.

**Why the gate (counts, throwaway side channel).** Without it FT7d's takes help far more
often than PK4b's (bent-NURBS 1e-3: 282 of 294 takes helped, against 0 of 24), so children
take too, and each deep series on that source costs about 0.21-0.25 ms, about 4 default
boxes. That row was +9% (187 / 171 ms, best of 3) although it used 31% fewer evaluations.
Bucketing every take by `was / need`: across all ten rows no take with the default bound
more than `2^7` times the need brought the box within the need; such a box is halved whatever
the take gives, and its deep series is not reused by its children (other boxes). Candidates,
one binary per variant, interleaved with main, best of 3:

| row | aim | no gate | 128 | 64 | 32 |
|---|---|---|---|---|---|
| bent-nurbs | 1e-3 | +8% | -3% | -2% | -14% |
| bent-nurbs | 1e-6 | -34% | -50% | -52% | -36% |
| identity | 1e-6 | -32% | -44% | -51% | -5% (4x2) |
| twisted-cyl | 1e-6 | -74% | -74% | -77% | -77% |

At 32 the boxes 32-64 times past the need, many of which a take decides, are halved instead
(identity 1e-6 back to 4x2 and 7,055 evaluations); 128 and 64 are close, and 64 is lowest or
within noise everywhere. Against: a box past the reach with a large gain is halved where a
take might have decided it; the counts show none on these rows, and the halves take. A
reach depends on need, as the existing test does, and not on the box's depth or order.

**Cases for and against moving the form into the certificate.** For: the term-by-term
subtraction needs `S`'s point jet and box jet beside `F`'s, which a source never sees; the
source's hook gets simpler (no `about`, no `at`); any source with a deep enclosure gains,
not only the in-volume image. Against: each take now costs two NURBS piece jets per refit
as well (`sfit`, about 0.01 ms per take), and a source can no longer meet its own form with
private knowledge (none does).

**Headroom and soundness (true error, 240 x 240 grid).** Every row's true error is below its
bound and its aim; twisted-cyl 1e-6 at 78x8 is 3.3e-7 (bound 9.8e-7), bent-NURBS 1e-6 at
40x8 4.6e-7, bent-plane 1e-6 at 8x4 3.9e-7, helix 1e-6 at 1x32 3.8e-7. The span sequences
change where the rank (the first boxes' bound) changes: twisted-cyl 1e-3 31x2 to 18x2 and
1e-6 139x16 to 78x8, identity 1e-6 4x2 to 3x2. Bent-NURBS 1e-6 goes from 34x4 to 40x8:
more spans, but fewer evaluations and less time, since the rank now splits it in `v` early
and each cell is certified with fewer boxes. Identity's true error is about 1e-14; its bound
stays at the order-4 remainder's width (the deep series of a bend-unbend).

**Measured.** Two binaries (main's take path is replaced, so it cannot be a switch in one),
run alternately per row, best of 3, light lane; the FT7d binary is the `REACH` sweep's at 64.
Every row ends Within with a certified bound.

| row | aim | main spans / evals / ms | FT7d spans / evals / ms | time |
|---|---|---|---|---|
| bent-plane | 1e-3 | 1x1 / 66 / 0.9 | 1x1 / 34 / 0.4 | -56% |
| bent-plane | 1e-6 | 8x4 / 2,424 / 22.8 | 8x4 / 1,718 / 18.7 | -18% |
| twisted-cyl | 1e-3 | 31x2 / 3,531 / 38.7 | 18x2 / 1,555 / 21.2 | -45% |
| twisted-cyl | 1e-6 | 139x16 / 126,289 / 1,296 | 78x8 / 27,745 / 301 | -77% |
| helix | 1e-3 | 1x8 / 682 / 5.3 | 1x8 / 310 / 4.2 | -21% |
| helix | 1e-6 | 1x32 / 2,464 / 19.2 | 1x32 / 1,334 / 12.4 | -35% |
| identity | 1e-3 | 2x1 / 816 / 14.3 | 2x1 / 696 / 9.4 | -34% |
| identity | 1e-6 | 4x2 / 6,333 / 110 | 3x2 / 3,564 / 54 | -51% |
| bent-nurbs | 1e-3 | 8x2 / 6,791 / 149 | 8x2 / 4,427 / 146 | -2% |
| bent-nurbs | 1e-6 | 34x4 / 83,142 / 3,716 | 40x8 / 52,019 / 1,777 | -52% |

Added work: per take, one `partials_over_piece::<3>` at the centre, one `::<4>` over the box
and the form (about 0.02 ms together on bent-NURBS 1e-6, 13,196 takes: 245 ms of 2,264 ms in
boxes before the gate); the deep series replaces PK4b's tight series at the same cost. The
evaluation counts charge a take 2 units as before.

**Tests.**
- Removed on purpose: `taylor_forms_hold_the_partials` (in_volume). It proved PK4b's source
  forms (`partials_over_tight`) held every partial to order 3 over four truths' boxes and
  were no wider than the box series; the source no longer builds a form.
- `deep_enclosures_hold_the_partials` (in_volume, replaces it): over the same four truths,
  the deep enclosures hold the point series' partials to total order 4 on a 6 x 6 grid, and a
  non-finite box gives `None`.
- `the_taylor_form_of_the_difference_holds_it_and_cancels_the_source` (approximate): for a
  torus and the torus plus a known cubic, `g_taylor` holds `g`'s closed-form partials to
  order 3 at points of the box; its value is under 1% of the width of the difference of
  the enclosures over the box where `g` is zero, and under 10% where it is the cubic (about
  the cubic's own variation across the box).

**Follow-ups.**
- Identity and bent-NURBS are held by the deep series' own width (interval dependency in
  the bend-unbend); a narrower order-4 remainder (subdividing only the remainder) is open.
- `s` (order 3 over the box) and `s_over` (order 4) are two piece jets where one would do on
  a take; folding them needs the default path to compute order 4, which costs the boxes that
  never take.

### 13.85 BO23 as built (11-29): stage 4 on NURBS faces; stages 5-6 not reached

BO23 was asked for whole (row BO23: stage 4 on `General`, stage 5 pcurves by the fitter,
stage 6 classify by step 5's ray; acceptance 73 §9's truths as Boolean volumes). Both
prerequisites exist on main (the fitter FT1-FT7, the NURBS ray RY1-RY3b). What is built is
stage 4; stage 5 was tried and left out, and the acceptance is not met. This section
records what was measured so the next task starts from it.

- **Stage 4 reads NURBS faces.** `faceface::pairs` refused any NURBS face as
  `Unsupported(Nurbs)` before the closed forms; now only a procedural face is refused there
  (the general intersector has no patch enclosure for one), and a NURBS face goes to the
  closed forms (all `General` for NURBS) and then to `general::intersect` as SM9's pairs do.
- **Windows cut back to bounded domains.** `one_period` now also cuts each bounded uv
  direction of the window to the surface's domain. A face's uv box is a rounded-out
  enclosure a few ulps past the domain (`[-2.2e-16, 1.0000000000000004]` on the NURBS
  sphere); past its knots a NURBS surface has no cells, so the patch enclosure refused the
  whole pair (`Unresolved` of the face box's size, 6.28 on a unit sphere), and an analytic
  sphere's NURBS image refused a `v` past its poles (the field path's second-partial bound,
  `Unresolved` of size 0 on the circle). Analytic recipes are unchanged: `slice_work.txt`
  is byte-identical with `SCX_BLESS_WORK=1` over `t_slice` and `t_ssi`.
- **Field path: a closed run closed twice.** `general::field::branch` appended a closed
  run's first vertex even when the run already ended on it; the zero-length span made the
  knot vector refuse and the branch came back `Unresolved` of size 0. It now appends only
  when the last vertex differs (the NURBS sphere turned so its seam is off the circle).
- **Where each case stops** (`crates/scx-boolean/tests/nurbs.rs`, test
  `nurbs_faces_reach_their_stage`; before BO23 every one was `nurbs` at stage 4):

  | case (NURBS twin of the analytic face, same uv) | stops at |
  | --- | --- |
  | unit spheres 1 apart, NURBS/analytic and analytic/NURBS (seam on or off the circle) | stage 5, `no_exact_pcurve` |
  | NURBS sphere cut by a block face x = 1/2 (cap) | stage 5, `no_exact_pcurve` |
  | bicylinder r 2 / 1.5 and tpipe, NURBS pipe; bicylinder both NURBS | stage 2, `nurbs`: an analytic edge against the NURBS pipe, the curve-NURBS search `Undecided` (t 0.2, 0.667) |
  | spheres NURBS/NURBS | stage 4, `ssi_pair` `Uncertified` at (0.5, 0, 0.866): on the circle at a seam |
  | analytic sphere against a NURBS block | stage 4, `ssi_pair` `Uncertified` on the circle at the block's plane face |

  `nurbs_volumes` (ignored) judges each against its closed form (lens `5 pi/12`, cap
  `pi/4 * 2.5/3`, bicylinder 26.1131656, tpipe 308.9567) and is the acceptance once stage 5
  passes.
- **Stage 5 by the fitter: tried, not kept.** A fallback was wired at the imprint's loop
  writers: the exact writer first, and on `NeedsFit` the fitting writer (`fitted_loops`,
  and a one-loop `fitted_loop` beside `exact_loop`), refusing any fit that would raise its
  edge since the Boolean reports no raises. Measured on the mixed sphere pair: each face's
  fit took 80-160 s (74 fits in the search for one circle arc; bound 4.8e-6 mm, proved,
  no raise) and then failed: with the seam on the circle `LoopOpen` gap 1.0 (the NURBS twin
  is closed but its u is bounded, not periodic, so an arc ending on the seam is placed on
  the far side), with the seam turned away `Defect(Trace)` after the fits. A case that
  refused at once as `no_exact_pcurve` would instead have run minutes into a defect, so
  the fallback is not on the branch.
- **Not reached:** stage 6's classify against NURBS faces (the ray, RY3) was never reached
  by any case.
- **Removed on purpose.** None.
- **Open, in order:** (1) the fitter's cost on a NURBS sphere's circle arc (74 fits, 80 s
  and more; FT6's search); (2) seam placement for a closed NURBS face whose domain is
  bounded (the pcurve writer and the imprint's trace need the face to be treated as
  closed in u, or the twin given a periodic domain); (3) the `Trace` defect after the fits
  with the seam away; (4) NURBS/NURBS `Uncertified` and `Unresolved` at seams and knots in
  `general::intersect`; (5) stage 2's curve-NURBS search (`nurbs_hits`) leaving a box
  `Undecided` for the branch cylinder's edges against the NURBS pipe (after main's
  `to_nurbs` turn and slack; before that merge these reached stage 5, and both-NURBS
  stopped at stage 4 `Unresolved` 8e-6 at both circles' knot u = 1/2); then the fallback goes back in and `nurbs_volumes` is un-ignored.

### 13.86 BO24 as built (11-29)

**What.** The Boolean's imprint used to refuse `Unsupported(Pcurve)` when a cut curve
on an analytic face had no closed-form pcurve. It now fits that pcurve with FT5/FT6.
Each fit is accepted only when its certified bound is within the edge's recorded
accuracy (D10's sum: the edge's reach plus the zone). No tolerance is raised.

**API.**
- `scx_brep::Draft::fitted_loops_alone(surface, loops, doc, budget, stop)`. This is
  FT6's `fitted_loops` without the final placement. It returns the exact loops and
  the `FittedUse`s, so the imprint's own ring builder can place them. One `Fitter`
  serves every loop, so a cut shared by two cycles is fitted once. `fitted_loops` is
  now this function followed by `placed`.
- The loop placer has a new private step, `unturned`. A loop that passes a pole twice,
  where one pass takes a whole turn, closes with that pass as no turn: the pole
  segment becomes a point and the later uses shift back by whole periods. Before, this
  loop was `PcurveWriteError::Winds`.
- In `scx-boolean`, `imprint::certified` refuses `Unsupported(Pcurve)` if any fit is
  unproven or would raise a tolerance. `imprint::loops_error` maps a writer error to
  the Boolean's error: the fitter's `Exhausted` becomes the Boolean's budget, `Stopped`
  becomes `Cancelled`, kind Unsupported becomes `Unsupported(Pcurve)`, and anything
  else is `Defect(Loops)`. `face` (the shared case) and `trace` both use the fitting
  writer.
- In `build::join_edges`, `apply_join` now returns `bool`. It skips a join whose joined
  curve the exact writer refuses as Unsupported (a band of half a period or more). It
  restores the kept edge's shape and ends, and the pieces keep their pcurves.

**Decisions.**
- *D1. Certified fits only, no silent raise.* `certified` refuses any fit with
  `!proved` or `raise.is_some()`.
  - For: the brief forbids raising a tolerance silently, and every fit is held to the
    edge's own accuracy.
  - Against: some bodies the fitter could carry at a coarser tolerance stay refused.
  - Rejected alternative: reporting the raise through a `Report.raised` field. That
    would make a mode the caller must read, and no caller asks for it yet.
- *D2. Skip the join rather than fit the wide-band joined curve.*
  - The case: on the offset-axis cylinders the two arcs of a cut each have an exact
    pcurve, but their joined curve's angle band is half a period or more. FT5 refuses
    that band (`WideBand`), and the exact writer refuses it as `NeedsFit`.
  - For: keeping the two pieces is exact, costs nothing, and is the same body.
  - Against: the result keeps one extra vertex and edge on that seam.
  - Rejected alternative: splitting the band inside the fitter. That is a larger change
    to FT5 and buys only a cosmetic merge.
- *D3. `unturned`.*
  - The case: a plane through a sphere's pole cuts a cap whose loop passes the pole
    twice. The placer's zero gap means a whole turn (`toward`), so one pass winds and
    the loop failed as `Winds`.
  - For: `unturned` is only reached where `Winds` was returned before, so a loop that
    closed before is unchanged. It acts only on a collapsed pole use whose turn is
    exactly the whole winding.
  - Against: a loop that really winds (a band around the axis) and also passes a pole
    could be unwound wrongly. Such a loop passes no pole, so this was judged
    unreachable, and the face check would catch it.
- *D4. One fitter across cycles.*
  - For: a shared cut is fitted once and gets the same pcurve on both sides.
  - Against: none found; the budget is counted once either way.

**Results** (release build; I − B is callgrind's instructions minus building the
bodies; work is the Boolean's budget units).

| Case | Before | After | I − B before → after |
|---|---|---|---|
| plane through sphere pole, a=0.3, ∩/−/∪ | `Unsupported(Pcurve)` | ok, 7120 work | 2.26M → 639.5M / 638.4M / 638.9M |
| same, a=0.7, ∩/−/∪ | `Unsupported(Pcurve)` | ok, 24463 work | 2.29M → 3309.1M / 3308.0M / 3308.4M |
| equal cylinders, axes offset 0.3, ∩, hint 0 | `Unsupported(Pcurve)` | ok, 26131 work | 3029.8M → 4304.0M |
| same, hint 1 / 2 / 3 | `Unsupported(Pcurve)` | ok, 26160 / 32011 / 26159 | 3545.7M → 6116.0M; 3753.3M → 7076.1M; 3285.9M → 5552.5M |
| same, − and ∪ (unaffected) | ok 26130 / 26131 | same | within 4k of 4302.8M / 4303.3M |
| cylinders r 0.7, ∩ / − (unaffected) | ok 16203 / 24481 | same | within 2.3k of 2724.5M / 4193.5M |
| torus with cylinder, ∩ / ∪ (unaffected) | ok 39469 | same | within 2.5k of 6071.0M / 5800.1M |

- Volumes are checked against truth, not against the pin.
  - Sphere cap: πk²(3r−k)/3 for −, 4πr³/3 − cap for ∩, 4000 + cap for ∪, within 1e-7.
  - Offset cylinders, ∩: Simpson quadrature of the lens area along the axis gives
    4.834111291866555, matched within 1e-5 (got 4.834111212).
- The pole edge's fitted bound is 4.98e-6 (a=0.3) and 4.96e-6 (a=0.7), proved, with no
  raise.
- The cylinder case fits nothing: its pcurves are exact, and only the join was refused.
- In a release sweep of the 69 explore runs, all 59 cases not listed above had the same
  outcome and work before and after. They cover crossed cylinders across radii and
  hints, torus with cylinder (including the 12.6M-work case), and torus with sphere,
  which stays `Unresolved`.
- The extra cost on lifted cases is the Boolean finishing where it used to refuse; the
  fitter's share is small next to SSI.

**Tests.** `crates/scx-boolean/tests/fitted_pcurves.rs`:
- `a_plane_through_a_sphere_pole_cuts_its_cap`: r=2, a ∈ {0.3, 0.7}, all three ops.
- `equal_cylinders_with_offset_axes_meet_quadrature`: four hints, ∩.

No tests were removed.

**Open.**
- No torus case was lifted. Its cut curves either have exact `OnChart` pcurves or stop
  earlier in SSI as `Unresolved`.
- `splice` still uses the exact writer. Its `NeedsFit` stays a safe
  `Unsupported(Pcurve)`, and no case here reaches it.
- The two ignored `sliver` tests (BO22's) still fail.
  - `pie_slices_whose_arcs_run_along_each_other_without_crossing_meet_in_the_wedge`
    fails as before: Intersect is `Defect(Piece)`.
  - `pie_slices_with_off_centre_arcs_and_overlapping_walls_meet_in_the_wedge` moved
    forward. Its Intersect was `Unsupported(Pcurve)` and now passes its volume check.
    It now stops at Subtract with `Unsupported(Mass(SignUndecided))`, which is the mass
    stage, not the pcurves (open).

### 13.85b BO23b as built (11-29): stage 2's seam sliver on NURBS cylinders

The cheapest of 13.85's blockers: the cylinder cases (`bicylinder` and `tpipe` with the pipe
written as NURBS) stopped at stage 2 as `nurbs`, the curve-NURBS search (`nurbs_hits`)
answering `Undecided` for the branch cylinder's seam line against the NURBS pipe.

- **Why the search could not decide.** The pipe's twin is `to_nurbs` over the face's uv box,
  whose `u` end is the turn `4 pi` (radius 2, arc-length `u`) rounded out by 2e-14. Since
  `to_nurbs` accepts a turn plus that rounding, `Arcs::bezier` opened a fifth span from the
  break at `4 pi` to the box's end: a patch 2e-14 wide (11 ulps) at the seam. The seam line
  crosses the pipe at `(2, 0, 1.5)`, exactly on the seam, so the root lies on that sliver's
  edge. The patch next to it proves the crossing; on the sliver, Krawczyk's box grown by an
  eighth is 2.5e-15 wide in `u`, about one ulp, so it cannot contract, the box reaches the
  floor and the whole call ends `Undecided`. Nothing was wrong with the line or with the
  mapping (`of_edge_face` reads `Undecided` as `nurbs` correctly; it is an unclean answer,
  not an empty one).
- **Fix: no sliver span from rounding.** `Arcs::bezier` now lets the arc before a break run
  on to an end that is past the break by no more than the slack `to_nurbs` allows past a turn
  (`4 eps (max(|lo|, |hi|) + length)`), at either end. The arc's `tau` is affine in `t`, so
  the arc's own formula past its break is as exact as it is before it; the weights `1 + x y`
  stay positive. A box within the slack of the turn now gives the four spans the exact turn
  gives. The ray is unchanged.
- **Decided: fix the image, not the ray.** For: the sliver is a defect of the image (a patch
  of no geometric size, which every consumer of the twin pays for: the ray, the patch
  enclosure, the hulls); the arcs are the one place that makes it; the change is local and
  exact. Against: a NURBS surface from a file can still carry a sliver knot span, and the ray
  would still be `Undecided` on a root at its edge. That case is left open (below): the ray
  could skip a box whose roots another patch has already proved, but that needs the proved
  boxes shared across patches, a larger change.
- **Work added.** None measurable: two comparisons per `bezier` call. A twin over a rounded
  box now has the exact turn's four spans, not five, so the ray's work on it is the exact
  box's. Throwaway count (`Budget::used`, radius-2 cylinder twin, `u` 2e-14 past the
  turn): the seam line 419 units then `Undecided` before, 363 and two crossings after (the
  exact box: 363 both times); a line off the seam 39 units in all four runs; 14 `u` knots
  before, 12 after. `slice_work.txt` is byte-identical with
  `SCX_BLESS_WORK=1` over `t_slice` and `t_ssi`.
- **Where each case stops**, before BO23b, after it on c6555ed7, and after the merge of
  main (which brought BO24's fit of a pcurve with no closed form, §13.86):

  | case | before | BO23b | merged with BO24 |
  | --- | --- | --- | --- |
  | spheres NURBS/analytic; cap | stage 5 `no_exact_pcurve` | same | stage 5 `imprint_loops` |
  | spheres analytic/NURBS; turned | stage 5 `no_exact_pcurve` | same | stage 5 `imprint_trace` |
  | spheres NURBS/NURBS; analytic sphere against NURBS block | stage 4 `ssi_pair` | same | same |
  | bicylinder NURBS pipe; tpipe NURBS pipe | stage 2 `nurbs` (`Undecided` at the seam) | stage 5 `no_exact_pcurve` | stage 5 `imprint_loops` |
  | bicylinder both NURBS | stage 2 `nurbs` | stage 4 `ssi_pair` `Unresolved` 8e-6 at `(2, 0, 1.5)`: both seams | same |

  With BO24 the pcurves on the NURBS faces are fitted, and the loops then fail as defects,
  as §13.85's own fitter attempt did (`LoopOpen` with the seam on the circle, `Trace` with
  it turned away). The test run (both tests' binary) takes 26 s after the merge, against
  0.5 s before it: the fits.
- **Tests.** `scx-curve` `arcs::a_turn_rounded_past_its_breaks_opens_no_sliver_span` (four
  spans, no sliver, end points on the circle, for the exact turn, `hi` 2e-14 past it, and
  both ends past). `scx-surface` `nurbs_hits::a_line_through_the_seam_of_a_box_rounded_past_the_turn_crosses_it`
  (two crossings at the radius; `Undecided` before the fix). Removed on purpose: none.
- **Stage 5 on the sphere twins: not built, the route found.** The sections a NURBS face
  meets come from `general::intersect` as `Curve::Nurbs` branches, each with a certified
  pcurve on both surfaces (`Branch::pcurves`, bounded by `Certificate::on_surface`).
  `faceface`'s `traced` keeps only the 3D curve, and stage 5 recomputes each pcurve: the
  exact writer's `pcurve_of` has no closed form for any curve on a NURBS surface
  (`closed_form` and `on_chart` both answer none there), so it was `NeedsFit`, and since
  BO24 the fitter fits it. Two exact routes: (A) keep the branch's pcurve on each face and
  let the draft take a given pcurve for an (edge, surface) use, judged by the certificate as
  the edge's accuracy is; (B) give a NURBS twin the chart of the analytic kind it is the
  image of, in the same uv (proved by rebuilding the image and comparing nets), so
  `on_chart` answers. (A) is general (every NURBS face, not only twins), reuses proved data
  and drops the fits' cost; (B) only serves twins and adds a recognition per chart call.
  Recommended: (A), as its own task (`scx-brep` pcurve writer API, `faceface` and the
  imprint carry the pcurves). Either way the loop defects come next: a closed NURBS face
  whose `u` is bounded needs its seam treated as the analytic face's is (the writer's
  periods come from `domain().u.period()`, none for a NURBS twin), or the twin a periodic
  domain.
- **Open.** The NURBS/NURBS cases' seam `ssi_pair`; a file's sliver knot span in the ray;
  stage 5 (A); stage 6 still not reached.

### 13.87 BO24b as built (11-29): the cost of the fitted pcurves

**What.** BO24's sphere-pole Boolean at a=0.7 took 2.98G instructions and 24,463 work.
Callgrind by function showed where it went:
- 98% was in `EdgeGap::certify` → `pcurve_edge_gap`.
- The fitter made 37 fits. 34 of them were turned down by the sampled pre-check, which
  is cheap. The last three rounds (35, 36 and 37 spans, 108 span proofs) ran the
  interval proof, at about 65 search pieces per span.
- 69% was the natural (direct) bound, `Surface::box_over`. On a sphere that cuts each
  box into 4 × 4 parts. It ran 19.8k times, once per `over` and once per `gap_at`, and
  never beat the jet bound (0 of about 13k `over` calls).

Three changes, none in the fitter's search or its aim:
- (A) `PcurveField::gap_at` evaluates the kind's interval formula on each arc the
  one-point uv box meets and hulls the results. Before, it cut that box, a few
  roundings wide, into `box_over`'s 16 parts. NURBS and procedural faces keep `direct`.
- (B) `PcurveField::over` takes the natural bound only where it could be the smaller
  one. Its magnitude is at least `|C(a) − C(b)| − max(|g(a)|, |g(b)|)`, because its
  boxes hold `S(p(a))` and `C(b)`. When the jet bound is no larger than that, the min
  is the jet bound, and the natural bound is not computed.
- (C) `EdgeGap::certify` proves spans in the order of what the samples saw, nearest
  the aim first. It stops at the first span not proved within the aim. The rest keep
  `bound = ∞` with `lower` set to the seen value. In scx-nurbs `plugged`, a round with
  an infinite bound now ranks spans by `lower`, as it already did for a span known past
  the aim. The `Certified.lower` doc says so.

**Decisions.**
- *(A)*
  - For: the result is the same enclosure up to rounding (the same formula `box_over`
    uses per part), at 1 to 4 evaluations instead of 16.
  - Against: the brackets can move at rounding level for every caller of
    `pcurve_edge_gap` (scx-brep pcurve, scx-check gaps, scx-repair ends). The checks
    below found no change.
- *(B)*
  - For: the result is exact. `min` gives the same value whether the natural bound is
    computed or not.
  - Against: two extra curve evaluations per piece. This is cheap next to a box
    evaluation, and the cylinder cases show no cost.
- *(C)*
  - For: a failing round used to prove all of its spans. Now it stops at the first
    failure, usually the first span tried. A round that passes still proves every
    span, so the accepted fit and its bound are unchanged (bit-identical:
    4.964527424477461e-6 at a=0.7, 37 fits).
  - Against: a round that stops early hands the search seen values instead of proved
    lowers. The pole run still made the same number of fits, but on other edges the
    search could pick a different span to halve. Such a fit is still certified in
    full before it is accepted.
- *Rejected: reusing one fit across the three ops.* Separate `boolean` calls share no
  state, and adding a cache across calls is out of scope.
- *Rejected: a better starting knot layout.* 34 of 37 rounds are already the
  sample-rejected cheap path. After (A)–(C) the cost is in the three proved rounds, and
  a better start would save at most the sample rounds.
- *Out of scope: fits on NURBS faces* (BO23c replaces them with SSI pcurves).

**Results** (release build, same machine for both; I − B is callgrind's instructions
minus building the bodies; work is the Boolean's budget units).

| Case | Work before → after | I − B before → after |
|---|---|---|
| sphere pole a=0.3, ∩/−/∪ | 7120 → 7120 | 576.6M / 575.6M / 576.1M → 203.9M / 202.9M / 203.4M |
| sphere pole a=0.7, ∩/−/∪ | 24463 → 20213 | 2984.4M / 2983.4M / 2983.9M → 419.5M / 418.6M / 419.0M |
| equal cylinders offset 0.3, ∩ hints 0–3 | 26131 / 26160 / 32011 / 26159, same | 4050.0M / 5764.4M / 6664.1M / 5261.8M, same within 3k |
| same, − / ∪ (unaffected) | 26130 / 26131, same | 4048.8M / 4049.3M, same within 3k |
| cylinders r 0.7, ∩ / − (unaffected) | 16203 / 16202, same | 2586.5M / 2430.0M, same within 3k |
| torus with cylinder, ∩ / ∪ (unaffected) | 39469, same | 5913.2M / 5660.4M, same within 6k |

- The pole edge's bounds are unchanged: 4.9756e-6 (a=0.3) and 4.9645e-6 (a=0.7),
  proved, with no raise. The volume tests in `fitted_pcurves.rs` pass unchanged.
- The work drop at a=0.7 is the gap search's budget for the span proofs that (C) skips.
- What is left at a=0.7 is mostly the jet bound per piece (sphere `Jet2` evaluation and
  the pcurve's `jet_over`) in the three proved rounds.

**Tests.** No tests were added or removed.

### 13.85c BO23c as built (11-29): the intersector's pcurves carried to stage 5

13.85b's route (A): a section from `general::intersect` keeps its branch's certified pcurve
on each face, and stage 5 writes it as given in place of a fit.

- **API.** `scx-brep` gains `pcurve::Given { edge, sense, pcurve, interval, bound }`, a
  pcurve the caller already holds for one use; `fitted_loops` and `fitted_loops_alone` take
  `given: &[Given]` after `loops` and write a listed use's pcurve as given (the fitter is
  not called for it), others as before. `write_pcurves_fitting` passes none.
- **Carry.** `faceface`'s `traced` keeps each arc's two pcurves when they are NURBS on the
  arc's own domain, joins them where the arcs join (when they meet in uv to 1e-12, else the
  pcurve is dropped and that use is fitted as before), drops a closed arc's pcurve that does
  not close, and turns them with the curve in `sections`. `Section::pcurves` carries them;
  the imprint lists both senses on each face as `Given`s with no record: faceface refuses a
  branch looser than half the zone, the fitter's own bar for writing no record. On a NURBS
  face stage 5 also lists each uncut boundary piece's operand pcurve (`restricted`), with the
  piece's record, so a closed NURBS face is never refitted from its 3D edges.
- **Splice.** `build`'s `spliced` rewrote twin pieces "a period apart" into one face over
  the seam; a NURBS twin has no period, so this ended `Unsupported(Pcurve)`. A face with no
  period now keeps the seam (the twins stay edges).
- **Where each case stops** (all three operations now run on the lens cases):

  | case | before (2df7ed05) | BO23c |
  | --- | --- | --- |
  | spheres NURBS/analytic Union, Subtract | stage 5 `imprint_loops` | volume to 1e-6 |
  | spheres NURBS/analytic Intersect; sphere cap | stage 5 `imprint_loops` | `build` (`LoopOpenInUv`, below) |
  | spheres analytic/NURBS (3 ops); turned | stage 5 `imprint_trace` | volume to 1e-6 |
  | spheres NURBS/NURBS; cap with NURBS block; bicylinder both | stage 4 `ssi_pair` | same |
  | bicylinder NURBS pipe | stage 5 `imprint_loops` | `build` (`LoopOpenInUv`) |
  | tpipe NURBS pipe | stage 5 `imprint_loops` | volume to 1e-6 |

  Six cases (eight runs) now close on 73 §9's volume. The three `build` cases keep a piece
  of the closed NURBS face that the seam crosses: the draft's closure check finds the loop
  open in uv by the whole `u` range (1 on the sphere twin, `4 pi` on the pipe), the seam's
  use and the circle's lying at opposite ends of the bounded `u`. That is the bounded-`u`
  seam itself (13.85b's second item), not built here.
- **Work.** Stage 5 on the nurbs test: 0 fits and 88 given uses (throwaway count); before,
  every one of those uses was fitted (BO24). `slice_work.txt` is unchanged by the branch:
  blessing the base and the branch over `t_slice` and `t_ssi` writes the same file (it
  differs from the committed one in five planar recipes, all lower: a stale baseline, not
  this change). The `nurbs` binary: 26.6 s before for 7 runs (the Intersect lens only;
  nearly all the fits), 15.7 s after for all 15 runs (19.8 s and 34 s on busier lanes). Timed per case
  (throwaway): the 15 Booleans take 3.6 s together; the rest is the 8 volume checks the stage
  test now makes (`scx_mass::volume` to 1e-9 on the NURBS results, 1 to 3.5 s each; at 1e-7
  barely less). So stage 5's cost is gone, and the binary's time is now the mass
  integrator's on NURBS faces, a separate cost.
- **Decided: carry, not refit.** For: the intersector has already proved each pcurve to half
  the zone; refitting recomputes a weaker copy at the fitter's cost, which was most of the
  binary's 26 s. Against: `Given` is a second way into the writer, and a given pcurve is trusted on
  the caller's word (here faceface's certificate); the `bound` field keeps a record where
  the caller has one. Decided: keep the seam on a face with no period, rather than giving the
  NURBS twin a periodic domain: the twin's `u` is the face's box, and a period would be a
  claim the surface does not make (a NURBS face from a file has none either).
- **Tests.** `nurbs_faces_reach_their_stage` runs every case and checks the volume of each
  that closes (`now: None`). Removed on purpose: `nurbs_volumes` (ignored), whose volume
  check the stage test now makes.
- **Algebra.** The two distributivity sections parked as `nurbsreach` (BO23 reaches them)
  end as before on this branch: `Defect(LooseSection)` (sphere/cyl/cone) and
  `Defect(Build)` (torus/sphere/turned); BO23c neither closes nor types them.
- **Open.** The bounded-`u` seam (`build`); the NURBS/NURBS `ssi_pair`; the mass
  integrator's cost on NURBS results; `nurbsreach`.

### 13.85d BO23d as built (11-30): the bounded-`u` seam and `nurbsreach`

13.85c's three `build` cases and the two distributivity sections parked as `nurbsreach`.

- **Split at the seam.** `build`'s `one_loop` joins a face's loops that pass one vertex,
  shifted by whole periods. On a closed NURBS face `u` is bounded (the sphere twin's
  `[0, 1]`, the pipe's `[0, 4 pi]`), so a kept piece the seam crosses has two loops that
  meet at the vertex in space but a whole `u` range apart in uv, and the draft's closure
  check ended `LoopOpenInUv`. Now, when the gap left after whole periods is more than
  `SAME_UV`, the other loop and the holes inside it go to a new face on the same surface,
  kept and derived as the first was: one face at each end of the `u` range. The face's
  domain is not touched (13.85c's decision stands: no period the surface does not claim).
- **One call, earlier.** `one_loop` now runs once, after the vertices are settled and
  before the shells, not just before finishing. `pinch::nest` finishes a copy of the draft
  while sorting shells; with the join still pending, that copy raised `VertexOnTwoLoops`
  on torus/sphere/turned's torus face, the `Defect(Build)`.
- **Join across a dropped seam.** sphere/cyl/cone's `Defect(LooseSection { faces: [0, 5] })`
  was two branches on the cone face of a Boolean result whose seam was gone: each ran rim
  to rim, and the two met only across where the seam had been, a point no node merges.
  `faceface`'s `traced` now joins an arc that ends on a rim to one that starts on a rim when
  their 3D ends agree to tolerance and, on each face, the pcurve ends meet in uv to 1e-12
  after a whole-period shift (the second pcurve moved, then joined); a joined arc whose ends
  meet is closed. The periods are taken only where the face's box spans a full period and
  no edge of the face is used twice: a face that still has its seam keeps the old path.
  Without that guard the join also fired on torus/abut (commutativity of intersection) and
  abut/torus (volume relations), which then failed `Undecided { face: 7 }`.
- **Where each case stops:**

  | case | before (9665c341) | BO23d |
  | --- | --- | --- |
  | spheres NURBS/analytic Intersect | `build` (`LoopOpenInUv`) | volume to 1e-6 |
  | sphere cap | `build` (`LoopOpenInUv`) | volume to 1e-6 |
  | bicylinder NURBS pipe | `build` (`LoopOpenInUv`) | volume to 1e-6 |
  | distributivity sphere/cyl/cone | `Defect(LooseSection)` | passes (both sides agree with the oracle) |
  | distributivity torus/sphere/turned | `Defect(Build)` | `Unsupported(Mass(SignUndecided))`, counted unsupported |

  The other `nurbs` cases and the rest of the suite are unchanged (269 tests pass).
- **torus/sphere/turned.** Built through, the left side `I(P(7), U(P(4), P(5)))` stops at
  `nest`'s shell sign: `scx_mass::volume_sign` gives `SignUndecided` on shell 1, whose torus
  loop crosses both seams. Every face area of that shell is certified; the enclosure stays
  at about ±1800 even with an unlimited budget, so the sign engine, not the Boolean, is what
  is left. It is now a typed refusal (`BooleanUnsupported::Mass`), not a defect.
- **Time** (same lane, `ALG_ONLY` throwaway filter, two runs each): sphere/cyl/cone 17.9 s
  and 16.7 s before, 44.7 s and 43.2 s after; torus/sphere/turned 6.1 s and 5.9 s before,
  13.5 s and 9.8 s after. Per step (throwaway timers): before, the case stopped in the left
  Intersect after 0.12 s and only the right side was judged (13.2 s); after, the left
  Intersect takes 1.3 s and its oracle judge 25.5 s, the right side the same 13.2 s. The
  added time is the judge of a result the base never built (the mass integrator on NURBS
  and cone results, 13.85c's open cost), not `rim_join` or the earlier `one_loop`.
  torus/sphere/turned's left Intersect: 0.90 s to `Defect(Build)` before, 5.1 s to the
  sign refusal after.
- **Work** (throwaway counters, whole `scx-boolean` suite plus `t_slice`/`t_ssi`): rim
  pairs whose 3D ends meet, 926 tried, 3 joined (14 tried and 1 joined in the two `nurbsreach` sections;
  the rest fail the uv test at once, two end evaluations each); faces split by `one_loop`, 3
  (the three `build` cases); `volume_sign` calls 65 before, 67 after, the 2 more all in the
  two `nurbsreach` sections, which now run (65 in the rest, as before). `slice_work.txt`
  blessed on the base and on the branch is byte-identical; `t_slice`/`t_ssi` made no
  counted calls.
- **Decided: two faces, not a periodic twin.** For: each face stays inside the surface's own
  `u` range, and no domain or period is invented. Against:
  one operand face becomes two result faces, so a later merge of the faces of one surface
  sees a seam edge it did not make. Decided: join across a dropped seam only on a face with
  no edge used twice. For: the join is then exactly the missing seam node; on a face with
  its seam the old node joins are complete. Against: a Boolean result that kept a seam
  edge on a face that is used once elsewhere would not get the join; none in the suite.
- **Tests.** The three `nurbs` cases are `now: None` and check their volume. Removed on
  purpose: the KNOWN entries `("nurbsreach", "distributivity", "sphere/cyl/cone")` and
  `("nurbsreach", "distributivity", "torus/sphere/turned")`, and the ignored
  `known_nurbsreach` test that ran them. They proved those two sections still ended in
  `Defect(LooseSection)` and `Defect(Build)`; the sweep now runs both (one passes, one is
  an unsupported refusal), so the parking is gone.
- **Open.** scx-mass's sign engine on a shell whose torus loop crosses both seams:
  `distributivity_of_intersection_over_union`, case "torus/sphere/turned",
  `I(P(7), U(P(4), P(5)))`, gives `Unsupported(Mass(SignUndecided))` (enclosure about
  ±1800 at any budget). Still open from 13.85c: NURBS/NURBS `ssi_pair`; the mass
  integrator's cost on NURBS results.

### 13.85e MA-nurbs as built (11-30): the sign beside traced edges, and the judge's cost

13.85d left two scx-mass items: torus/sphere/turned's `SignUndecided` (an enclosure of about
±1800 at any budget) and the cost of the oracle's judge on sphere/cyl/cone (25.5 s).

- **Cause 1: a constant end read as over a break line.** A span cell's `v` range was
  `va + [s0, s1] (vb - va)`. The columns put a constant end exactly on a break line (the
  torus's quarter lines), and the product rounds a hair past it, so every cell at that end
  was taken as over the line and enclosed by its range times its area, never by its series,
  however far it was split. `span_range` now hulls `v` at `s0` and `s1`, and `v` at `s = 0`
  (`1`) is `va` (`vb`) itself. Alone this took shell 1 from ±1800 to [-976, 1120].
- **Cause 2: a traced trim's joins held every cell at order 0.** A traced section is a
  degree-1 polyline of thousands of `C^0` knots (about 221k over the case's edges). A cell
  across a join of smoothness `k` dropped to order `k`, and to the range at `0`, so a cell
  held a series only once it lay between two knots: more cells than the cap. Now a cell
  across joins of smoothness below its order is the sum of one series per smooth run between
  them (each run's Taylor form and remainder are exact to its ends, as for a cell of its
  own, and each is charged as one), and the range branch is taken only over a break line.
  Refinement may raise such a cell's order or split it along `s`; along `t` it still splits
  at its middle join. Both torus shells then settle: shell 1 at [3.3e-3, 127.0] in 33434
  cells, shell 4 at [2.8e-4, 2.14] in 15653.
- **The chord between constant ends.** That alone settled the case but cost 107-122 s per
  contract (1.23M runs): the widest cells were whole quarter bands between two constant
  ends, at order 8 with about 28 runs each, all remainder. Between constant ends the
  integrand is `g(u(t), s) u'(t)`, so its integral over `t` is that of `g` over `u` from
  `u(t0)` to `u(t1)`, whatever the trim does between. A cell across joins with both ends
  constant now follows the chord `u0 + (t - t0) k` (`u0`, `u1` enclosed at the cell's ends,
  `k = (u1 - u0) / (t1 - t0)`, `v` unread), one smooth run, its break test on the hull of
  `u0` and `u1`. A cell with no joins keeps the trim: on a smooth trim the chord is no gain,
  and taking it there moved the floor test (`widths_fall_to_the_floor`, 1.33e-9 against
  1e-9) through the endpoint enclosures' width.
- **Where torus/sphere/turned stops now.** The left side's signs are certified and the
  judge passes it; the right side's Union of two results refuses
  `BooleanUnsupported::Nurbs { at: Edge(12) }`, a Boolean on an operand with a traced edge
  (step 5 work, 73 §25). The case is still counted unsupported, now as `nurbs`, not
  `mass_unsupported`.
- **Where the judge's time goes** (throwaway counters and timers; `perf` is unavailable):
  the contract's `volume_sign` enclosures, not the Kronrod estimates (volume and area about
  3.1-3.6 s per judge, 192058 K7 and 1568910 K15 pieces for the volume, unchanged). In the
  enclosure, a run costs about 43 µs at order 3 (coefficients about 13 µs, series about 30
  µs) and about 133 µs at order 8; the setup's one run per polyline segment is about 95% of
  the runs on sphere/cyl/cone.

  | case, per judge's contract | main (68c3576a) | multi-run only | MA-nurbs |
  | --- | --- | --- | --- |
  | sphere/cyl/cone, judge 1 | 4.9 s, 135650 series + 104985 range cells, `SignUndecided` (tolerated) | 10.0 s, 254000 runs, certified | 9.8 s, 202037 runs + 55 range cells, certified |
  | sphere/cyl/cone, judge 2 | 4.8 s, 126550 + 113419, `SignUndecided` | 11.6-21.7 s, 289516 runs | 8.4 s, 231348 runs + 38 range cells |
  | torus/sphere/turned, judge | not reached (`mass_unsupported`) | 107-122 s, 1.23M runs | 26.6 s, 378856 runs + 564 range cells |
  | torus shell 1 `volume_sign` | ±1800, `SignUndecided` | 1.17M runs, about 120 s | 328263 runs, 23.7-26.2 s |
  | case (`ALG_ONLY`, one light slot) | 49.8 s / 10.4 s | 62-88 s / 290-316 s | 70.1 s / 86-110 s |

  The judge on sphere/cyl/cone is slower than on main (contract 9.8 s and 8.4 s against
  4.9 s and 4.8 s): main gave up there after about 240k cell evaluations and the judge
  tolerated `SignUndecided`, so it never certified those shells; now it certifies them. The
  floor of the present design is one series per polyline segment per column. scx-mass's own
  suite is unchanged within noise (15.3-20.2 s before, 16.1-18.1 s after; no body in it has a
  traced trim). Added work elsewhere: none on trims with no joins (the per-run loop runs
  once); a range cell is now charged at order 1, not at the cell's order.
- **Decided: one series per run, not order 0 across a join.** For: each run's series is
  exact to its ends, so the cell is as tight as the cells it stands for, and its order can
  rise. Against: the cost per cell grows with its joins; on a polyline the setup is one series
  per segment. Adversarial check: a cell whose runs number in thousands is still split along
  `t` at its middle join, so no cell stays expensive and wide; the floor and joins tests
  still hold. Decided: the chord only for cells across joins. For: the endpoint enclosures
  add width a smooth trim does not need. Against: a smooth Const-Const cell with a wide
  order-8 remainder would gain from it too; none seen.
- **Sources.** Green's theorem in `uv` and the substitution rule (any calculus text); interval
  Taylor models with a remainder over the box (Moore, Kearfott and Cloud, *Introduction to
  Interval Analysis*, ch. 8; Makino and Berz on Taylor models); adaptive refinement of the
  widest cell, as before. The pin has no certified enclosure (its mass is estimated only), so
  there is nothing to keep from it here.
- **Tests.** `traced_mass` (scx-boolean): a cylinder off the axis through a sphere, a torus and
  a frustum, each loop crossing the other's seam; the contract certifies every shell's sign,
  the volume meets the quadrature truth (`integral_D h(rho) dA`, geometric in both directions)
  to 1e-5, and the enclosure refined to 1e-6 of the volume is `Reached` and holds the
  estimate. On main the torus case fails (`Settle` not `Reached`); the sphere and frustum
  cases pass on both. Unit tests: `a_spans_range_keeps_its_constant_end`, and the chord part
  of `a_cell_across_joins_holds_the_cells_between_them`. That test's old assertion that the
  coarse cell holds the fine sum became the two agreeing to within 1e-9: one series per run
  makes the coarse cell narrower than the 160 fine cells it is compared with. Nothing removed.
- **Open.** A cone to its apex through an off-axis cylinder is refused by the intersector
  (`SsiPair` `Unresolved` where the cylinder's seam meets the section), so the test uses a
  frustum. The judge's floor is one series per segment: a group of segments could instead
  follow its chord, with the region between path and chord bounded by the integrand's
  range times the fan area, but the traced pcurves are `OnChart` (curved in `uv`), so each
  run's bulge needs its own bound. Not built.

### 13.88 BO-defects as built (11-30): sub-coincidence dips and the spread touch

The three `Defect`s TP-boolean-a found (81 §26, Bugs), each with a strict twin `*_whole` in
`crates/scx-boolean/tests/ops_cases.rs`, now `#[ignore]`d no longer. The causes were found by
throwaway prints in `faceface::sections` and `lying`, and the prints were removed before the commit.
Sources: Jackson 1995 (local tolerances: an entity's tolerance is its own, and points within it
are one), the OCCT fuzzy-Boolean docs (an additional tolerance under which near-touches are
touches), springrep's touch rules and the component merge with a recorded spread (60 §3.1 T1),
the 04 rows SS4 and SS4 thin lens (a lens no deeper than the coincidence is a touch, in every
method), the 11-30 source re-check row (its Open item on merged points that record their spread)
and TP-bodyq-b (sub-coincidence penetration is a touch). The pin was the record of the cases, not
the answer.

- **Defects 2 and 3, one cause (`LooseSpan`).** An operand edge (a circle) dips across the
  other face's boundary by less than the coincidence. For the holes 5 - eps apart the depth is
  eps. For the cylinder at 100x and 1000x the edge's span angle rounds by about 2.6e-8 rad at
  any size, which is 1e-5 mm or more at r = 750 and 7500. Stage 2 gives a `Span` whose ends are
  the exact crossings of the boundary. Stage 3 merges the dip into one tangent point. The
  crossing lies a chord `sqrt(2 r depth)` from that point, more than `reach`, so `pieces`' stub
  rule (a width rule) keeps the piece. `judge` places it along the boundary edge, and its open
  end was `Defect(LooseSpan)`. The chord grows with the scale, so the answer changed class
  between 40x and 100x. **Fix:** `lying` drops a piece that runs along a boundary edge
  (`Verdict::Along`) and has one open end and one end at a tangent merged point (`touch_end`).
  By the depth rule that lens is a touch, and the tangent point already stands for it.
  **Result:** the holes' union is two solids with the closed-form volume for every eps, so
  `parallel_holes_..._whole` runs. The cylinder union refuses `non_manifold` at all five sizes,
  1, 10, 40, 100 and 1000 times, and the intersection is empty at every size, so
  `REST_REFUSED` gains the four 100x/1000x union rows. The twin's want was "the refusal or
  the answer the smaller sizes give", and the refusal is it. The case's comment named the
  block's top edge as the touching line. That was wrong: the line is z = 2.5 k across the
  face y = 7.5 k (the top edge is sqrt(62.5) k from the axis). The comment is corrected.
- **Defect 1 (`LooseSection`).** The sphere's radius is 6.8e-4 mm, 68 coincidences. Block
  edge E (x max, z min) runs 4.2e-6 inside the sphere across its seam, and stage 3 makes the
  dip one tangent point (gap 2e-6). The section of the sphere with the block face x = x max
  is a circle of radius 1.41e-4. Its arc rises 2.1e-5 above E and ends at the exact E-sphere
  crossings, while the sphere stays within 4.2e-6 of that plane inside the face. That leaves
  a kept piece whose far end is a crossing on E, 2e-5 from the tangent point: within the
  coincidence of E, but not of the point. Building it needs a merged point that records a
  spread of a few coincidences (60 §3.1 T1, the re-check row's Open item). The pin merged
  three points up to 2.17e-5 apart here. **Fix:** in `sections`, a kept piece with one open
  end is the new typed refusal when that end lies within `reach` of an edge through a tangent
  merged point of the pair, farther than `reach` plus the point's gap from the point, and the
  edge halfway between (in parameter) is still within `reach` plus the gap of the other
  side's surface, so the dip runs unbroken from the point to the end (`spread_end`, via
  `edge_foot` and `face_foot`). The measured end-to-point distances are 5.9e-5 to 7.6e-5,
  `sqrt(2 r depth)` for the dips. That is the refusal
  `BooleanUnsupported::TouchSpread { faces }`, name `touch_spread`. Any other open end stays
  `Defect(LooseSection)`. All three operations refuse it, so `GRAZE_REFUSED` lists them. The
  refusal is the same at every scale: the test is relative to `reach` and to the stage-3
  points, never to an absolute length.
- **Decided: drop the dip's span piece, not widen the stub rule.** For: the depth rule is
  about depth, and the tangent point is stage 3's record that the depth is below the
  coincidence. The test reads that record, so it holds at any size. Widening the stub rule
  to `sqrt(2 r reach)` would be a length test standing in for a depth one, and it would drop
  real short pieces on large curves. Against: a piece along a boundary edge that ends at a
  tangent point and is open for some other reason (a stage-2 miss) is now dropped silently.
  Adversarial check: such a piece runs along the boundary edge (every sample within
  coincidence of it), so the boundary edge carries the same geometry, and the face's own
  loop keeps it. Nothing is lost from the result.
- **Decided: refuse the spread touch, not build it.** For: the brief accepts a typed
  `Unsupported` that is the same at every scale. The case needs merged points with a spread,
  a stage-3 change that is open in 04 and touches every Boolean. Against: a tiny sphere
  grazed by an edge is a real modelling case, and the pin answers it. Adversarial check:
  could the piece be dropped, like the span? No. It is a section curve inside both faces
  that rises 2e-5 above E, two coincidences, so dropping it would lose a real piece of
  boundary. The refusal names the faces.
- **TP-boolean-b's twins (81 §34), merged in mid-task.** Two share the cause and are taken.
  (6) #18639, a box face `d` inside a cylinder wall: the edge circles dip `d` across the box
  face's boundary, so `touch_end` drops the span pieces (chords 1.4e-3 to 4.2e-3 at r = 1).
  Eight of the ten unions are now built with the sum of the volumes. The test's tolerance
  was 1e-8 relative to the exact union, tighter than the lens (5.1e-8 at d = 9e-6). By the
  depth rule the lens is a touch, so the test now allows the lens's volume
  (`segment(r, r - d)`) as well. The other two, r = 1 and d = 5e-6 in both orders, refuse
  `no_exact_pcurve`: a new loop needs a fitted pcurve, a separate gap listed in
  `WALL_REFUSED`. (1) The 3e-4 sphere's shallow cap and twice-crossed edge: the four failing
  placements are exactly the four whose edge dips less than the coincidence (5.8e-6, 9.7e-6,
  9.4e-6 and 8.8e-6). They are the spread touch and refuse `touch_spread` in all three
  operations (`SPHERE_EDGE_REFUSED`). The four deeper ones are built, as before. A first
  version of `spread_end` also caught the pointed cone turned 137 degrees. That piece's open
  end is 2.2e-8 from the tangent point: a missed cut, not a spread, so the distance floor
  was added and the cone stays `Defect(LooseSection)`. Cases (3) boss, (4) pocket and
  (7) grazing arc are different: their open ends have no tangent merged point (the boss's
  rim circle has no merged point at all; the pocket's and the arc's ends meet a vertex
  point, not a tangent one). They and (2) the pole `Build` and (5) the cone are left Open.
- **Work.** No added work on any path that succeeded before: `touch_end` and `spread_end`
  run only where the code returned a `Defect`. `touch_end` is one index lookup.
  `spread_end` costs one `edge_foot` (one budget unit) per edge listed on the pair's tangent
  merged points. `ops_cases` (nextest, the optimised test profile, 24 cores): before, 26
  passed and 3 twins failed in 4.4 s wall. After, 29 passed in 4.6 s wall, with the
  machine at load 22. The three twins take 0.01 to 0.14 s each, and the 4.4 s seam-drill
  test dominates both runs. The difftest `t_slice` groups (the only ones that call
  `scx-boolean`) are unchanged.
  `api_cases` after: 45 passed in 52 s wall. The two #18639 tests take 51 s each, now
  building eight unions. Before this work they took 47 s with every union a `Defect`. The
  other 43 tests take under 1 s.
- **Tests.** The three `ops_cases` `*_whole` twins run, so the strict and lenient forms
  agree. `REST_REFUSED` has 10 rows (from 6) and `GRAZE_REFUSED` has 3 (from 0). In
  `api_cases`, the shallow-cap and #18639 twins run, with `SPHERE_EDGE_REFUSED` (12) and
  `WALL_REFUSED` (2). No test was removed.
- **Open.** `TouchSpread` waits on merged points that record their spread (60 §3.1 T1, with
  a width cap). In 81 §34, these still fail: (2) the pole `Build`, (3) the boss's
  `LooseSpan`/`Trace`, (4) the pocket's `LooseSpan`, (5) the cone's `Loops`/`LooseSection`
  and (7) the grazing arc's `LooseSpan`. The #18639 `no_exact_pcurve` at r = 1, d = 5e-6 is
  also open. `algebra.rs::known_loosespan` (BO10b, the torus against a moved box) is a
  different `LooseSpan`, on a torus edge, and is unchanged by this work: it still gives 4
  `Defect(LooseSpan)` rows.

### 13.89 MK8 as built (11-30): `sweep_solid` by a covering of prisms

`scx_make::sweep_solid(body, &Motion::Translate(v), cx) -> Result<Swept, SweepSolidError>`
(`crates/scx-make/src/sweep_solid.rs`). It returns the solid that `body` fills as it moves by `t v` for `t` in
`[0, 1]`, which is the Minkowski sum `B + [0, v]`. `Swept { body, route, pieces }` names the covering used
(`Route::Planar` or `Route::Quadric`) and how many solids were united with the body. It adds the edges make → hlr
(`sweep_rim`, HL5) and make → boolean (`section` and `boolean_all`, BO12). Translation is built. Rotation and screw
motions are Open (below).

Sources:
- The pin's `sweep_whole` (topology_sweep/engine.rs:1171), as the reference. It takes the silhouette along the
  start tangent, copies the faces, sweeps the silhouette edges into faces and runs the piecewise merge.
- HL5 (74 §47) for the faces' leans.
- The sweep-envelope work of Blackmore, Leu and Wang: the boundary of a swept volume lies in the sweep of the body's
  boundary.
- The Cauchy/Cavalieri shadow formula for a convex body plus a segment, `V + |v| A(shadow)`, used as the truth.
- The classical diametral-plane property of quadrics: the midpoints of parallel chords lie in one plane.
- The 81 §34 bug list and BO-defects (§13.88), so that Boolean failures could be told apart.

**Construction.**
- **Planar route.** This route applies when every face that the motion does not slide along itself is planar. The
  result is `B` united with the oblique prism `f + [0, v]` of each leading face `f`.
  - Soundness: take a point `b + t v` outside `B`. The segment from `b` last leaves `B` on a leading face, so the
    point is in that face's prism. This holds for any polyhedron, convex or not.
- **Quadric route.** This route applies when the other faces lie on one sphere, cylinder or cone. The result is the
  union of:
  - `B` and `B + v`;
  - the prism of every planar face that is not along `v`;
  - the prisms of `B`'s section by the quadric's diametral plane conjugate to `v`. That plane passes through the
    centre, the apex or the axis, with normal `M v` for the quadric `(p - c)^T M (p - c) = k`.

  Soundness: every chord of `B` along `v` either ends on a planar face or has both ends on the quadric, and then its
  midpoint is in `B` on that plane. A point of the sum outside `B` and `B + v` is the crossing moved forward by less
  than `v`.
- **Building a prism.** The face's region is read in a frame whose `z` leans with `v`, using scx-boolean's planar
  reader, which is crate-private there. It is extruded to the height `v · z` and sheared by
  `p -> p + ((p - o)·z / h) w`, where `w = v - h z`, through `Draft::transform`. When `v` is normal to the face, no
  shear is applied.

**Decisions (proposed rulings).**
- **A covering by exact prisms and a union, not the pin's swept silhouette edges and a merge.**
  - For: every piece is an exact body from existing constructors (`extrude`, `transform`), and the union is BO12's.
    Non-convex polyhedra need no silhouette curves on faces and no face splitting. A sphere's capsule comes out with
    3 faces.
  - Against: the Boolean does more work (one prism per leading face), and the coplanar contacts expose a Boolean
    defect in tilted frames (Bugs). Curved bodies are limited to one quadric. Face lineage is not carried.
  - Adversarial check, three probes:
    1. A lens of two balls: chords run between two spheres and no single plane holds their midpoints. It is refused
       (`Quadrics`), and the test `two_spheres_are_not_swept_yet` covers it.
    2. A hollow shell of two concentric spheres has the same diametral plane but a different radius. It is refused,
       because `same` compares the whole quadric, not the plane.
    3. A concave quadric face, such as a bore, is accepted. That is sound: a line meets a cylinder or sphere at most
       twice, so no chord of material has both ends on a concave face.
- **A separate `SweepSolidError` rather than new `MakeError` variants**, as `BlendError` and `RuledError` do.
  - For: it carries the HL5, Boolean, transform and finish causes typed, without touching every `MakeError` match.
  - Against: one more error type to learn.
- **`Swept` rather than `Done<NoItems>`.**
  - For: `boolean_all`'s changes describe its final fold step only, against an intermediate body, so passing them on
    would mislead.
  - Against: the result has no lineage. That is Open, via `merge` and `select` (BO12) over the pieces, at 1.4 to 2.3
    times the work (§13.64).
- **Refuse an oblique prism of a face with a circular edge before any work (`ObliqueArc`).**
  - For: its wall is an elliptic cylinder, which is a refit NURBS, and the Boolean refuses that operand anyway, but
    only after 6.5 s (release) on the angled cylinder. The refusal now takes 0.02 ms.
  - Against: it will need lifting when the Boolean takes NURBS faces.
- **Trust HL5's `Along` only for a plane holding `v` or a cylinder along it.** Any other face it calls `Along`
  counts as across the motion.
  - For: HL5 judges a face that has no silhouette inside it at one rim point. In a union of two balls swept along
    `z`, it called the second sphere's face `Along` (Bugs).
  - Against: none found. These are the only surfaces a translation slides along themselves.

**Measured** (release, nextest, 5 runs each, throwaway timer, removed). No existing path changed: the work is a new
module, a dependency and re-exports, so the only added work is the function's own cost.

| case | pieces | ms |
|---|---|---|
| box 2x3x4, along z | 1 | 0.68 |
| box, generic `v` (3 leading faces) | 3 | 3.48 |
| sphere r 3 (capsule) | 2 | 2.03 |
| cylinder, across its axis | 2 | 4.27 |
| cylinder, along its axis | 1 | 0.33 |
| cylinder at an angle (refused `ObliqueArc`) | - | 0.02 |
| frustum, along its axis | 3 | 1.43 |
| frustum, across its axis | 2 | 289 |
| U block, d = 2 | 2 | 1.66 |

The frustum across its axis is slow because the diametral section's prism has walls tangent to the cone along a
generator, which is the Boolean's tangent plane-cone contact.

**Tests** (`crates/scx-make/tests/sweep_solid.rs`, 12, one ignored). Each volume is checked against a closed form,
never pin output, and each result is checked as a `Solid`.
- The box along 5 lines gives the Minkowski box `abc + |v_x|bc + |v_y|ac + |v_z|ab`. A tilted-frame version is
  lenient about the Boolean defect, and its `*_whole` twin is ignored.
- The sphere along 4 lines gives the capsule `4/3 pi r^3 + pi r^2 |v|`.
- The cylinder along its axis gives `pi r^2 (h + d)`.
- The cylinder across its axis gives its shadow `pi r^2 |cos g| + 2 r h sin g`, and at an angle it is refused.
- The frustum along and across its axis, in the world frame and (lenient) tilted.
- The U block along its opening gives `(7 + 5d) h` and `15 h`. It is not convex.
- `two_tilted_blocks_sharing_a_face` records the Boolean defect with no sweep at all.
- Refusals: still, tiny and non-finite motions, a torus, and two spheres.

**Bugs found (not fixed here).**
1. **Boolean, shared face in a tilted frame.**
   - What: a union of two tilted blocks that share a face exactly gives `Defect(LooseSpan)` for 2x3x4 against
     1x3x4, but works for 1.5x3x4. The same happens for the tilted box's and frustum's prisms (`LooseSpan`,
     `LooseSection`). In the world frame everything works.
   - It is none of 81 §34's open bugs 2, 3, 4, 5 and 7: those are sphere poles, a cylinder rim, a bore, a pointed
     cone and a grazing arc. It remains on main after BO-defects.
2. **HL5 lean.** A face whose silhouette pieces have their midpoints off the face is judged at its first rim's
   midpoint. That point can lie on the silhouette, giving `Along`; for example, face 3 of two unioned r 2 balls
   2.5 apart, along `z`. MK8 guards against it.
3. **Boolean cost.** It takes 6.5 s to refuse a NURBS operand face that it could reject on sight.

**Open.**
- Rotation and screw motions: the brief's box along an arc. The Pappus truth for the box `[r1, r2] x [0, b] x [0, h]`
  turned by `theta` about `z` is `V = b (r2 - r1) h + theta h (R^2 - r1^2) / 2`, with `R^2 = r2^2 + b^2`.
  - Why it is not built: it needs HL5's rotational rim (74 §47 open question 1). A finite set of planar sections
    does not cover a turn in general; a thin off-axis slab is a counterexample.
- Curved faces on more than one quadric, on a torus or on NURBS.
- Oblique prisms with circular edges, which wait for NURBS operands in the Boolean.
- Merging coplanar faces in the result.
- Lineage through `merge`/`select`.
- A difftest entry: the pin's `sweep_whole` is private behind `TopologySweep`, and difftest has no sweep harness
  yet.
- Bugs 1 to 3 above.

### 13.90 BO16 as built (11-30)

**Built.** `scx_boolean::trim(target, tool, keep, cx) -> Result<Done<NoItems>, BooleanError>`. It trims the sheet
`target` along the lines where the sheet `tool` crosses it, and keeps every region that one of the points in `keep`
lies nearest to. The tool's faces are not kept. Refusals are typed as `BooleanRefusal::Trim(TrimRefusal)`:
- `NotSheet(operand)`: either operand bounds a volume or has no faces;
- `NoPicks`;
- `NotFinite(i)`;
- `DoesNotCut`: there are no cut lines, no cut line separates two regions, or the tool ends inside a face (BO15b's
  `ToolStopsShort`);
- `AmbiguousPick(i)`: pick `i` lies as near two regions as the resolution can tell apart, for example on a cut or level
  with one.

Steps:
1. `split_faces` (BO15b) cuts every target face by the whole tool sheet in one pass (stages 1-5).
2. The cut lines are the edges whose lineage names a tool face (`Origin::Operand(1, Face)`).
3. Regions are the faces joined across non-cut edges, by union-find in face-id order.
4. Each pick takes its nearest faces through `scx_bodyq::pick_at`: exact distances to the trimmed faces, with an
   aperture that reaches the whole body. The pick is ambiguous when the second-nearest distinct region is within
   `coincident(res, acc_f, acc_g)` of the nearest one. There is no id tie-break.
5. The unpicked regions' faces are removed, along with edges and vertices left unused. The remaining faces are
   re-shelled with one outside shell per vertex-connected piece, and the draft is finished.
6. Lineage is the split's composed with the removal's (`Changes::then`). The budget is charged the split's work
   first, as `Merged::select` does.

Files:
- new `crates/scx-boolean/src/trim.rs`;
- `error.rs`, which gets the `Trim` variant, its name `trim_refused` and its Display arms;
- `lib.rs`, which exports `trim` and `TrimRefusal`;
- new `tests/trim.rs`.

No existing code path changed.

**Decisions (proposed coordinator rulings, 11-30).**
1. **Built on `split_faces` and regions, not on BO12's `merge`/`select` (deviation from the row's dependency).**
   - For:
     - Two sheets bound no volume, so every cell of a merge is the outside. A cell selection cannot tell the
       target's pieces from the tool's, nor one side of a cut from the other. The split already drops the tool's
       faces and names the cut lines in its lineage.
     - One pass of stages 1-5 is all that is needed.
     - This matches the shape of the pin's `trim_sheet` (`solidcore-ops/src/trim.rs:276`: imprint, regions by
       common edges, exact distances, `remove_faces`).
   - Against:
     - The row says "build on BO12". If `select` later learns faces-by-operand rules for laminas, trim could become
       one selection.
     - It is a second region-forming code path beside the cells.
   - Adversarial check: could a `Rule { faces: Where(..) }` over the merge do it? It still needs regions across non-cut
     edges and a nearest-point pick, which cells do not give. The merge would also intersect the tool with itself
     and keep its pieces only to drop them. Not worth it now.
2. **Ambiguity is a resolution test, not a tie-break.** A pick within `coincident` of two regions is refused rather
   than given to the lower id.
   - For: an id choice depends on build order, and a pick on the cut has no geometric answer. This is what the brief
     asks for.
   - Against: a caller with a pick at 1e-9 off the cut gets a refusal rather than the side it leans to.
   - Adversarial check: is the test too tight? Off-sheet picks nearer one side work (a test keeps 30 from (2, 2, 7)).
     A pick level with the cut at height 5 is refused, as it should be.
3. **A tool that only touches does not cut.** This covers:
   - a wall standing on the sheet with its edge on it;
   - a tilted square meeting it along one edge or at one point;
   - a tube's rim resting on it;
   - a far sheet;
   - a slit ending inside.

   All of these give `DoesNotCut`. A touching edge produces no edge that separates regions, so no region can be
   dropped.
   - Against: the pin's error for a slit is `CurveDoesNotCut` as well, so this agrees. A caller who wants the
     touching line imprinted uses `imprint`.
4. **Removal is written here, not borrowed from `scx-local::remove_faces`.** `scx-local` depends on `scx-boolean`, so
   using it would make a cycle. The removal is about 60 lines: drop faces, orphan edges and vertices, then re-shell
   by vertex-connected pieces.
   - Against: two removal paths. If `remove_faces` moves down to `scx-brep`, trim should call it.

C++/SMLib shapes checked:
- no out-params: the pin's `(Body, bool)`-like returns become `Done` plus typed refusals;
- no setters or failing defaults;
- picks are a slice, refused when empty.

**Sources.**
- The pin: `trim_sheet` and its tests (`tests/trim.rs:147`, `:185`, `:250`, `:371`, `:627`).
- BO15b's `split_faces` and lineage.
- `scx-local/src/remove.rs` (the re-shelling pattern).
- `scx-bodyq::pick_at`.
- No outside kernel was consulted: the design space is small (cut, group, pick, remove), and the pin's shape held
  up against the merge alternative in decision 1.

**Truth tests** (`crates/scx-boolean/tests/trim.rs`, 8 tests, areas by `scx_mass::face_area` to 1e-9 relative):
- **Port of `:627`.** On the square [0, 20]^2, the line y = 10 and a line x = 10 that ends on it are cut by a T-shaped
  tool of three faces. The kept areas are 200, 100 and 100, and the two quarters together are 200 in 2 faces.
- **Port of `:371`, adapted.** A half cylinder (r 10, height 40, 400 pi) is cut by a wedge sheet whose half-planes at
  pi/2 -+ atan(3/20) are the slot sides' rulings, closed by z = 12 and z = 28. The kept areas are:
  - inside: `32 r atan(a/d)`;
  - outside: `400 pi` minus that;
  - both picked: `400 pi` in 2 faces.

  The pin's slot also has round ends, whose term `2 pi r (sqrt(a^2+d^2) - d)` needs dropped curves. That term is
  BO16b's (Open).
- **Pin `:147`, the bent cutter.** The kept areas are 35, 65 and 100.
- **Plane trimmed by a cylinder sheet.** A tube of r 4 through the square [-10, 10]^2 keeps:
  - `16 pi` (the disk);
  - `400 - 16 pi` (the rest);
  - `400` in 2 faces (both, picked off the sheet).
- **AmbiguousPick.** Refused for:
  - a pick on the cut (2, 3, 0);
  - a pick level with the cut at height 5;
  - a pick 1e-9 off the cut;
  - the second of two picks (reported as index 1).

  Not refused: a pick off the sheet but nearer one side keeps 30, and two picks in one region keep it once.
- **DoesNotCut.** Six tools: standing wall, edge contact, point contact, rim, far sheet and slit.
- **Refusals.** `NoPicks`, `NotFinite(1)`, and `NotSheet` for a solid block as tool (operand 1) and as target
  (operand 0).
- **Lineage and repeatability.** A cut line names the tool face (operand 1); the kept face comes from the target's;
  the same ask gives the same work and faces; the target is unchanged.

**Work counts** (`report.work`; time per call in the optimized test profile on the 24-core build machine, 200 calls
each, throwaway timer not committed):

| case | trim work | trim time | `split_faces` alone work | `split_faces` time |
|---|---|---|---|---|
| square / wall (2 regions) | 22 | 186 us | 16 | 78 us |
| square / T tool (3 regions) | 44 | 189 us | 32 | 94 us |
| square / tube (disk) | 19 | 143 us | 12 | 43 us |
| half cylinder / wedge | 75 | 317 us | 65 | 145 us |

The pick's exact distances and the re-finish add 6-12 units of work and about 100-170 us over the split. Nothing is
added to any existing Boolean path: no shared code changed, so there is no before/after to give.

**Note from building the tests.** A test polygon wound clockwise about the normal it was given was accepted by
`Draft::exact_loops`, and `split_faces` then cut nothing on it, silently. That was a helper bug in my first wedge,
now fixed. Whether `exact_loops` should refuse such a loop is Open.

**Checks.**
- `cargo fmt`: clean.
- `cargo clippy -p scx-boolean --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-boolean -E 'binary(trim)'`: 8 passed.
- `xtask lint`: clean.
- No difftest entry: the pin's `trim_sheet` takes dropped curves and a different tool shape, and difftest has no
  trim harness. Compared code is unchanged.

**Open.**
- BO16b (dropped curves) and the slot's round-end term.
- Whether `select` should grow lamina rules so that trim becomes a selection (decision 1).
- `remove_faces` moving below `scx-boolean`.
- The pick re-finish could skip full validation of unchanged faces.
- `exact_loops` accepting a reversed outer loop.
### 13.91 MK8r as built (11-30): `sweep_solid` by a turn

**Built.** `scx_make::sweep_solid` now takes `Motion::Turn { origin, axis, angle }`, a right-handed turn about the
line through `origin` along `axis` (`crates/scx-make/src/sweep_turn.rs`). The covered bodies are stacks of
extrusions along the axis: every face is a plane parallel or normal to the axis, or a cylinder parallel to it.
- The levels are the body's vertex heights along the axis. In each slab between two levels the section at the
  mid-plane (`scx_boolean::section`, read by `face_region`) is one set of planar regions `P`.
- Below a whole turn the slab sweeps `P ∪ W(c)` over the leading pieces `c` of `P`'s boundary, united in the
  plane by `scx_planar::boolean`; each region is extruded over the slab, and the slabs are united by
  `boolean_all`. `W(c)` is bounded by `c`, the arc its end turns along, the turned `c` reversed, and the arc back
  to its start.
- A turn whose gap to a whole one moves no point by more than the resolution (`(2 pi - theta) reach <= zone`),
  and any turn of `2 pi` or more, sweeps a whole turn. It gives the exact annuli `[rmin, rmax]` of each region
  about the axis, merged where they overlap, or a disc where a region holds the axis.
- A negative angle is the positive turn about the reversed axis.
- `Route::Turn { whole }` records which case ran. `pieces` counts the extruded regions.
- `Motion::Screw` exists and is refused (`Unsupported::Screw`).
- New typed causes: `Refused::Turn` (a non-finite turn, a zero axis, or a turn that moves nothing by more than the
  resolution); `Refused::Pinch` (see the adversarial check below); `Unsupported::Turned { face }` (a face of
  another shape: a tilted plane, a cone, a sphere, a torus, NURBS, or a cylinder that is not parallel to the
  axis); `Unsupported::Screw`; and `SweepSolidError::Planar(RegionBooleanError)` from the planar union. The
  error kinds are: exhausted is `Exhausted`, stopped is `Cancelled`, undecided is `Unsupported`, and anything
  else is `Defect`.

**Why the covering is exact.** Take a point `q` of the swept solid outside `P`. It is `R_t p` for some `p` in
`P`. Follow the arc `R_s p` for `s` in `[0, t]`; it leaves `P` for the last time across a boundary piece where
`n . v > 0`, with `v(p) = (-p_y, p_x)` for a counter-clockwise turn. Such a piece is leading, and `q` lies in its
`W(c)`. Conversely every `W(c)` is swept by points of `P`, so the union is exactly the swept region. The rim
(`n . v = 0`) splits each boundary segment:
- on a line, at the foot of the perpendicular from the axis;
- on a circle, at the two points on the line through the axis and the circle's centre.
`W(c)` is a simple region for any `theta < 2 pi`. A circle about the axis meets `c`'s line or circle at most
twice, crossing it in opposite directions, so at each radius `c` gives one polar angle `alpha(rho)`. The turned
copy sits at `alpha(rho) + theta`, and the two never meet.

**Decision (proposed coordinator ruling): slabs, then an exact planar union.**
- For:
  - Every surface of the result is one the kernel holds exactly: planes and cylinders parallel to the axis, and
    planes normal to it.
  - The swept solid of an extrusion stack under a turn about the extrusion axis is itself an extrusion stack,
    so the 3D problem is exactly a family of 2D problems.
  - The 2D union is the exact certified planar Boolean, and the covering argument above proves the result.
  - It is fast: 0.15 to 1.7 ms per case (table below).
- Against:
  - It covers only faces parallel or normal to the axis. A tilted plane sweeps a cone or a cylinder along its
    rim line, but its skew edges sweep hyperboloids of one sheet, which no surface kind holds, so tilted faces
    are refused (`Turned`).
  - Each slab costs a section and a 3D union.
- Alternatives considered:
  - B: hand-built B-reps of the swept volume of each face, `S(f+)` in 74 §47's notation. These need the same
    hyperboloids, and meshing them into one shell is the hard part of every swept-volume paper.
  - C: the pin's `sweep_whole`. It cuts a silhouette along the start tangent at the box centre, then ruled
    side faces. 74 §47.3 shows this is wrong for a turn: the silhouette changes along the arc, and a thin
    off-axis slab's swept region is not the turn of any fixed section.
  - D: `k` turned copies and their hulls. This is not exact for any finite `k`.
- Adversarial check:
  - Thin off-axis slab `[5, 5.2] x [-3, 3]`. Its rim points lie inside edges (feet `(5, 0)` and `(5.2, 0)`).
    It gives the exact area for `theta` = 0.05, 0.3, 1.5 and 3. A fixed-silhouette sweep fails this case.
  - Box straddling the axis. Rims sit on both sides, and the swept region holds the axis. Exact for 0.7 and 2.0.
  - U block (non-convex, with a pocket). Exact for 0.1 and 0.8.
  - Near a whole turn, the gap pinches. The gap left between the trailing side and the turned copy narrows to
    `rho_min (1 - cos(2 pi - theta))` where the section comes nearest the axis. When that is within the
    resolution the true swept solid has a feature finer than the resolution. This is refused as
    `Refused::Pinch { angle, at }`: for the box at `r1 = 2` that is a gap of about `1e-3` rad. A turn short by
    0.01 or 0.05 is built exactly. A turn short by less than `zone / reach` is the whole turn. Between those
    lies a narrow band of refused angles; the honest alternative is a body carrying a sub-resolution sliver.

**Sources consulted.**
- 74 §47: the per-face `S(f+)` construction and its rotational rim open question.
- HL5 (the lean and the rim) and MK8 (75 §13.89: the covering-by-prisms argument this extends).
- The pin's `sweep_whole` (`TopologySweep`), as a reference and record of lessons; not followed (alternative C).
- Abdel-Malek and Yeh, swept volumes by Jacobian rank deficiency (CAD 1998): the envelope is where the motion's
  velocity is tangent to the boundary, which is our rim `n . v = 0`.
- Blackmore, Leu and Wang, the sweep-envelope differential equation (CAD 1997): the swept volume's boundary is
  the leading and trailing pieces plus the envelope; we use the leading half.
- Martin and Stephenson, envelope theory (CAD 1990).
- Truth: Pappus, and the polar integral `∫ m(rho) rho drho`.

**Bug found and fixed: overlapping regions of one operand in `scx_planar::boolean`.**
- The docs say regions of one operand may overlap. But `arrange` classified a boundary piece only against the
  sides with no member there. So a piece of one region's boundary that lay inside another region of the same
  operand was kept as boundary.
- Seen as `Undecided` on the thin slab, where the result's loops touched themselves. The same regions given as
  two operands worked.
- Fix: classify against every region whose boundary does not hold the piece, on both sides.
- To keep that from costing more, each region's box (the join of its atoms' boxes, which hold the arcs'
  control triangles) now rejects far points before `classify`.
- Regression test: `overlapping_regions_of_one_operand_cover_each_other` (union 7, then less a square 6.75, then
  a nested square 4). It exercises the mechanism above; it was not run against the unfixed code. The
  thin-slab sweep, which did fail before the fix, is the end-to-end check.
- Callers affected: `scx_boolean::planar` (a sheet's faces, disjoint, so no change in results) and
  `scx_bodyq::flush` (shifted copies in one operand, which may overlap, and are now united correctly).

Work counts, as `classify` calls summed over the tests named (throwaway counter, not committed):

| run | before | after |
|---|---|---|
| `scx-planar` `region_boolean` (17 tests) | 10568 | 4322 |
| `scx-bodyq` `flush_contact` (14) | 126 | 37 |
| `scx-boolean` `planar::` (16) | 1528 | 210 |
| `scx-make` `sweep_turn` (13) | n/a (failed) | 126 |

Without the box test, the fix alone took `region_boolean` to 649448 calls. That is why the box test is part of
it.

**Cost of the new code** (release, median of 21, server build):

| case | ms |
|---|---|
| box `[2,5] x [0,3] x [0,4]`, turn 1.0 (Pappus) | 0.35 |
| thin slab, turn 1.5 | 0.67 |
| box straddling the axis, turn 2.0 | 0.95 |
| box, turn `2 pi - 0.05` | 1.13 |
| box, whole turn (annulus) | 0.15 |
| cylinder r 1 at 4, turn 1.5 | 0.49 |
| stepped body (two slabs), turn 0.9 | 1.73 |

**Tests** (`crates/scx-make/tests/sweep_turn.rs`, 13; every result checked as a solid by `scx_check`, volumes by
`scx_mass` to `1e-7` relative):
- Pappus box about `z` (0.3, 1, 2.5, 4) and about a tilted axis; a negative turn equals the mirror turn.
- The truth integral against Pappus. The integral uses exact circle-edge crossings with a substitution that
  smooths the square-root ends at edge feet, and at least 1024 forced panels per knot interval. The plain
  adaptive rule had missed the narrow band near `rho = r1` where a near-whole turn's arcs close up, and gave a
  truth `9e-7` high. The kernel was right, as an independent midpoint integration confirmed.
- The thin slab, the straddling box, near a whole turn (with the `Pinch` refusal), and the U block.
- Whole turns: `2 pi`, `3 pi` and `-2 pi` equal `revolve` of the radial span; the straddling box gives the disc.
- A cylinder beside the axis gives `h (pi r^2 + 2 theta d r)`, and its whole turn the annulus. A coaxial
  cylinder is unchanged.
- A stepped body gives two slabs, with the sum of two Pappus volumes.
- Refusals: a tilted block and a sphere (`Turned`), a screw, a still turn, a non-finite turn and a zero axis.

**Bugs in my own first build, fixed.** A whole circle in a section had its start angle at the rim point, so it
was never split, and the cylinder swept nothing new. Whole circles now start at one rim point and are cut at the
other.

**Checks.**
- fmt clean.
- `cargo clippy -p scx-make -p scx-planar --all-targets -- -D warnings`: clean.
- nextest over `scx-planar` (all), `sweep_turn`, `sweep_solid`, `flush_contact` and `scx-boolean` `planar::`:
  222 passed.
- `xtask lint`: passed.
- Difftest was not run: no compared crate changed (`scx-planar` is not compared). The `scx_boolean::planar`
  callers' tests pass.

**Open.**
- Tilted planar faces, cones, spheres, tori and NURBS under a turn need hyperboloids of one sheet, or a
  general envelope surface (74 §47 open question 1). They are refused as `Turned`.
- Screw motion (`Unsupported::Screw`): its envelope surfaces are helicoidal.
- Surfaces of revolution about the axis itself (a coaxial cone or sphere slides along itself), which could be
  taken as their own section.
- The `Pinch` band near a whole turn.
- Lineage of the result's faces.
- A difftest entry: the pin's `sweep_whole` is private, and the difftest has no sweep harness.

### 13.92 BO16b as built (11-30)

**Built.** `scx_boolean::trim_by_dropped_curves(body, chains: &[impl AsRef<[Cut]>], keep: &[Point3], cx) ->
Result<Done<NoItems>, BooleanError>` in the new module `trim_dropped.rs` (tests `tests/trim_dropped.rs`, 14).
A chain is the curves that together bound something; each curve is a BO13b `Cut` (a line with its interval, a
circle whole or over an arc).

Steps, per face of the body in id order:
1. **Drop (SF1).** Each curve goes through `scx_surface::drop_curve` onto the face's surface. A piece whose box
   (grown by the zone) misses the face's box is not on the face. On a cylinder the foot keeps its height along the
   axis, so a curve whose height range misses the face's is skipped before its drop is built (a polygon above a can
   does not hit the wall's `NeedsFitter`).
2. **Imprint (BO13b).** All pieces on the face go to one `imprint_curves`. `Dangles(i)` takes chain `i`'s pieces
   off the face and retries; `Misses(i)` takes that piece off; an `Overlap` of two curves of one chain takes the
   chain off (a loop seen edge-on drops onto one segment run twice, as the square does on a wall). The result body
   is the next face's input; the changes are composed with `Changes::then`.
3. **Checks.** Every curve must have come near some face (`LandsNowhere`), and every chain must have cut some face
   (`DoesNotCut(chain)`).
4. **Regions and picks.** The cut lines are the edges with exactly two fins, both in pieces of one original face
   (recorded from `Imprinted::regions`; no origin-tagging of the body's own edges). `trim`'s `regions`,
   `picked_regions` and `without` do the rest (all three now `pub(crate)`; the pick block was moved out of `trim`,
   not changed). `without` also drops the solid and void regions, so a solid cut open is a sheet, as the pin's
   result and `scx_local::remove_faces`. For a sheet it removes none, so `trim` is unchanged.

Types: `Source { chain, curve }`; `DroppedRefusal` (`NoChains`, `EmptyChain`, `Unbounded`, `LandsNowhere`,
`DoesNotCut`, `Overlap`, `OnAxis`, `Unrepresentable`) as `BooleanRefusal::Dropped`; `DroppedUnsupported::NeedsFitter
{ source, face, curve, surface }` as `BooleanUnsupported::Dropped`. Picks reuse `TrimRefusal` (`NoPicks`,
`NotFinite`, `AmbiguousPick`). Names `dropped_refused`, `dropped_unsupported`. Two variants in `error.rs`, kept in
their own arms, for the FX4 merge.

**Decisions (proposed coordinator rulings, 11-30).**
1. **One imprint per face over all chains, with retry, not the pin's chain-at-a-time loop on pieces.**
   - For: a chain that ends on another's line cuts with it in either order with no waiting list; the order of
     chains cannot change the result; `imprint_curves` already crosses curves with each other. The faces keep their
     ids across steps, so the next face reads the previous result.
   - Against: a retry loop of up to one imprint per hanging chain on a face; the pin tries each chain on each piece
     once.
   - Adversarial check: can removing a hanging chain make a valid chain hang? Dangling means an end meets nothing
     of any candidate, so removing others cannot cure it, and removing it can only leave others that ended on it,
     which then also hang and go: the loop reaches a fixed point, never a cut that depends on order. Truth tests run
     both orders.
2. **Cut lines from the faces' lineage (two fins, one original face), not by tagging edges.** For: no mutation of
   the input, nothing to clear, and a boundary edge split by a cut is correctly not a cut line. Against: leans on
   faces keeping their ids across `imprint_curves` (checked: a missing face is a defect, not a guess).
3. **A chain that bounds nothing on a face leaves that face whole; a chain that bounds nothing anywhere, or a
   curve near no face, is refused** (`DoesNotCut`, `LandsNowhere`). Same as the pin, but typed and with the chain's
   index. The pin calls the two `CurveDoesNotCut` and `Unsupported`; the off-the-face segment on the triangle is
   `DoesNotCut` in both.
4. **Two different chains sharing a stretch on a face is refused** (`Overlap`), not merged. Against: two chains
   that flatten onto one stretch of a face seen edge-on would be refused though they are fine; recorded in Open.
5. **A line with no interval is refused** (`Unbounded`): a drop needs the extent; a whole circle is `0..2 pi`.
6. **Curved faces read only as far as their drop.** A cylinder or cone wall that a curve lands on is
   `Unsupported(Cut(Surface))` (imprint on a wall waits for the step-5 intersector), and a pair with no closed drop
   (an arc on a cylinder: the slot's round ends) is `NeedsFitter`. Never a wrong cut.

C++/SMLib shapes checked: the pin's `tolerance` argument, `MAX_CURVES` and `MAX_PICKS` caps, and `Error::Argument`
are not carried (a `Resolution` is the document's; the picks are a slice); no out-params, no failing defaults.

**Sources.** The pin's `trim_by_dropped_curves` and its tests (`tests/trim.rs:381-698`), BO13b, BO16, SF1 as built.
No outside kernel: this is a composition of three built pieces, and the open choices (grouping, cut-line
identification) were judged against the pin's tag-and-retry shape above.

**Truth tests** (14; areas by `scx_mass::face_area`, 1e-9 relative, no pin number): square cut from a sheet
(100 / 300 / both 400 in 2 faces); a circle (`16 pi`, `400 - 16 pi`); a line across (200 each); crossing chains
(four 100s; two picks 200 in 2 faces); a chain ending on another's line in both orders (200, 100, 100); the
triangle with a line past its edge (87.5 / 112.5); chains that bound nothing beside one that cuts, both orders
(`DoesNotCut` with the chain's index); floor and wall (the wall stays whole: 16, and 184 in 2 faces); a cut ending
on a shared edge (200 in 3 faces from any pick); a disc over a unit cube (`pi r^2` from top or bottom, `6 - 2 pi
r^2` in 6 faces from the top ring, `6 - pi r^2` in 7 faces from both, which checks regions joined across box
edges); a square over a cube (0.25; 5.5); the refusals (`NoChains`, `EmptyChain`, `Unbounded`, `NoPicks`,
`NotFinite`, `LandsNowhere`, `AmbiguousPick` on a cut and as pick 1, `DoesNotCut`, `Overlap`); a tube (`NeedsFitter`
for a coaxial circle, `Unsupported(Cut(Surface))` for a ruling, `LandsNowhere` at other heights); determinism.

**Not ported.** The pin's slot on a half cylinder and on a whole can (`:381`-`:418`, `:580`): they need the drop of
an arc onto a cylinder (`NeedsFitter`) and imprint on a cylinder wall; the slot's closed form
`32 r atan(a/d) + 2 pi r (sqrt(a^2 + d^2) - d)` stays the BO16b/BO16 round-end truth for when both land. The pin's
numeric argument tests (`tolerance` NaN or 0, `MAX_PICKS`) have no counterpart: those inputs do not exist here.

**Work** (`report.work`; optimized profile, 200 calls, throwaway timer not committed):

| case | work | time per call |
|---|---|---|
| sheet / square (2 regions) | 47 | 78 us |
| sheet / two crossing lines (4 regions) | 59 | 81 us |
| unit cube / disc (top and bottom imprinted) | 48 | 154 us |
| unit cube / square (4 sides tried, dropped) | 114 | 153 us |

Added to existing paths: none. `trim` and `without` are the same code for a sheet (the pick block moved into
`picked_regions`; `without` loops the body's regions, which a sheet has none besides the outside); the 8 `trim`
tests and the `tp_kernel_trim` tests pass with the same work.

**Checks.**
- `cargo fmt`: clean.
- `cargo clippy -p scx-boolean --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-boolean -E 'binary(trim_dropped) | binary(trim) | binary(tp_kernel_trim)'`: 30 passed.
- No difftest entry: the pin's function takes `Curve` chains with a tolerance and the difftest has no trim harness;
  no compared code changed.

**Open.**
- The slot's round ends: an arc dropped onto a cylinder (the fitter) and imprint on cylinder and cone walls.
- A cone's drop has no height invariant, so a curve far from a cone face is `NeedsFitter`, not skipped.
- Two chains flattened onto one stretch of a face seen edge-on are refused as `Overlap`.
- Ellipse images (a tilted circle dropped onto a plane) are `Unsupported(Cut(Curve))` from BO13b.
- An `Unbounded` line could take the face's reach as its interval, as `Cut::whole` does for an imprint.

### 13.93 BO28 box-disjoint tools as built (11-30)

The BO28 row of §7 (the many-tools task, filed 11-30 as BO26, which §13.52's corner-ball BO26 already used). `boolean_all` with
`Subtract` or `Union` and two or more tools now sets aside the tools whose boxes miss every other tool's
box, joins them into one multi-lump body with no Boolean between them, and applies that body to `first`
in one two-operand pass: one face-pair search, each tool's faces imprinted only on the body faces its box
meets, one classification flood and one build. The tools whose boxes meet another's still go through the
BO11 fold (their union, made first and joined last). `Intersect` and fewer than two tools are unchanged.

**What was built** (`scx-boolean/src/nary.rs`, `imprint.rs`).
- `Split::of(tools)`: an x-sweep over the tools' boxes (already grown by accuracy and resolution), sorted
  by their corner (min x, y, z then max x, y, z, by `total_cmp`). Two boxes meet unless
  `are_disjoint(.., 0.0)`, so touching boxes meet. A tool with no box meets every other tool. `None` when
  no tool is apart, and the call takes the fold exactly as before.
- `composed`: the apart tools in corner order, then the overlapping tools' fold union last; `compose`
  copies each part's regions, vertices, edges (with their radial fin order), shells and faces into the
  first part's draft by id maps and finishes it once. The copy charges one work unit per face copied
  against the budget, before the copy.
- `folded`: the old fold body, unchanged.
- `imprint::trace`: a clockwise cycle (a hole) is placed in the smallest counter-clockwise cycle around a
  point beside it; that test was every hole against every piece's crossings, so a face receiving k holes
  cost k^2 polygon tests (415 + 461 ms on the plate's two faces at k = 2304). Each piece's uv span is now
  taken once and a point outside it (below, above or right of every point, with a 1e-9 relative margin
  for the crossing's rounding, each period shift tried) skips the crossings. The span rules a point out
  only where the crossings do, so the pieces and every result are unchanged.

**Decisions.**
- *Order by box corner, not input order.* For: the composed body, and so the result, is the same for any
  order of the tools (tested under rotations and reversals). Against: the result is bit-equal to the fold
  only when the fold is given the same order; the fold itself is order-dependent in ids, so no order of
  input could match both. Adversarial: two tools with equal corners keep their input order (stable sort);
  equal corners mean coincident boxes, which meet, so they are never both apart.
- *Union and Subtract only.* For: both are "first op (union of tools)", which is what the composition
  builds. Against: Intersect of disjoint tools is empty, a shortcut not taken here (the fold already
  ends quickly on an empty body). Open.
- *The overlapping tools' union joined last, as one part.* For: one cut instead of two passes; their
  union's box may meet apart tools' boxes, which is harmless since the solids are disjoint. Against: that
  union can meet an apart tool's box after all (a tool apart from each overlapping tool's box can still lie
  inside the union's hull box); the joined body is still valid (the lumps are disjoint solids), only the
  face-pair search sees more candidates.
- *Charge per copied face.* For: the composition is visible in `report.work` and stops on the budget like
  every other stage. Against: it changes the work number of `boolean_all` on box-disjoint tools (the
  changed test below).
- *x-sweep rather than a box tree.* For: about 30 lines, deterministic, no allocation per query. Against:
  on a square grid it tests about N^1.5 pairs (each x-slab holds a column); at 2304 tools that is about
  0.1 M box tests, under 1 ms. A tree is the follow-up if a pattern makes the sweep show.
- *Span rejection in `trace` rather than an index.* For: a couple of compares per test, same answer by
  construction, no ordering change. Against: still k^2 compares (5 M at k = 2304, a few ms); an index
  over the spans would make it k log k. Open, not needed at these sizes.

**Sources.** Manifold's batch boolean (Apache-2.0; as summarised in 66 §11.2: operands whose boxes do not
overlap are concatenated, not intersected). The pin was not used for this step: the BO11 fold it
informed is kept for overlapping tools. Even-odd point-in-polygon with a bounding-box
precheck is the standard textbook form (O'Rourke, *Computational Geometry in C*).

**Work and time** (plate `[0,4n]^2 x [0,1]` minus n^2 bores r = 1; `report.work`; optimized profile on a
loaded 24-core machine, best of three, throwaway timers not committed):

| n | holes | work before | work after | ms before | ms after |
|---|---|---|---|---|---|
| 2 | 4 | 146 | 143 | 1.5 | 1.4 |
| 8 | 64 | 2570 | 2183 | 16.2 | 15.5 |
| 16 | 256 | 11018 | 8711 | 75.3 | 48.4 |
| 32 | 1024 | 47114 | 34823 | 390.7 | 201.5 |
| 48 | 2304 | 109066 | 78343 | 1100.5 | 494.3 |

Work after is 34 units per hole from n = 16 on (linear in n^2; before it was the fold's n^2 log n^2 tool
union plus about 31 per hole for the cut). Time after grows 4.2x from n = 16 to 32 and 2.45x from 32 to 48
for 4x and 2.25x the holes: about (n^2)^1.04. Before the `trace` change the composed cut alone spent
339 ms of imprint at n = 48 against 9.6 ms at n = 16 (35x for 9x holes). The remaining superlinear part is
build (about 70 ms at n = 48).

Added to existing paths: two-operand booleans gain one span per counter-clockwise cycle on a face cut by
`trace` (one pass over points `shoelace` already walks); no work units. `boolean_all` with tools whose
boxes all meet pays the x-sweep only (tested bit- and work-equal to the fold).

**Tests** (`scx-boolean/src/tests/nary.rs`, `tests/imprint.rs`).
- Changed: `work_is_the_steps_summed_in_the_folds_order`. Its two bores were box-disjoint, so they are
  now composed: the work is 3 (b1's faces copied) plus the cut, not the fold's union plus the cut. An
  overlapping pair was added that keeps the old assertion. Changed on purpose.
- New: `hole_grids_have_their_closed_form_volumes` (n = 2, 10, 32; `(4n)^2 - n^2 pi` at 1e-9 relative,
  6 + n^2 faces); `composed_cuts_are_the_folds_to_the_bit` (grids n = 2 and 5, and a union of three
  disjoint cylinders, against the fold in the same order: points, edges, fins, faces, sides, volume and
  changes, with shells named by their least face); `any_order_of_the_tools_gives_the_same_body`;
  `separated_and_overlapping_tools_mix` (4 apart and 2 overlapping bores, holes and bosses, volume with
  the lens closed form); `a_tool_touching_anothers_box_but_not_its_solid_takes_the_fold`;
  `tools_whose_boxes_all_meet_take_the_fold_unchanged`; `a_span_rules_out_only_what_the_crossings_do`.
- Removed: none.

**Checks.**
- `cargo fmt --all -- --check`: clean.
- `cargo clippy -p scx-boolean --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-boolean -E 'test(/^tests::(nary|imprint)::/)'`: 31 passed.
- `cargo xtask lint`: passed.
- `cargo test -p scx-difftest --test diff t_slice` (t_slice, t_slice7): `test result: ok. 4 passed`; `t_local`: `test result: ok. 2 passed`.

**Open.**
- Intersect of box-disjoint tools (empty) is not short-cut.
- `trace`'s hole placement is still k^2 span compares; an index over spans if a face ever takes tens of
  thousands of holes.
- Build is the next superlinear stage on hole grids (about 70 ms at n = 48).
- Lineage over the composed tools is the fold's (BO11); BO12 `merge` callers do not compose.

## BO30 as built (11-30)

**Case.** A drum (outer radius 30, height 20, bore 8) cut by eight radial holes of radius 3 at
mid-height, bore first then the holes one at a time under a 1e9 budget, through holes (from inside
the bore out past the wall) and blind holes (depth 12 from the outside). The README's scene was
dropped unrecorded, so the scene was rebuilt and swept: hole seam angle about its axis (0, 30, 45,
90, 137 and random), the holes' phase from the drum's seam (0, 7, 10, 22.5 and random), holes first
or bore first, bore flush or past the caps, holes pointing in or out, and 128 random drums (outer
15-50, bore, hole, height, depth all varied, including holes that overlap each other, holes touching
both caps, and blind ends at or near the bore).

**(a) Cause.** `Answer::traced` (faceface.rs) closes a traced arc into a loop when it comes back to
its own start: both ends on the boxes' rims at one point (before the seam-node joins), a seam node
met by its own start, or a seam node and a rim at one point (73 §27). A hole whose seam lies
anywhere but through the drum's seam point makes a fourth shape: the section loop crosses the drum's
seam twice (two seam nodes) and the hole's once (the rims), at three different points. The tracer
returns two arcs, rim to node and node to node to rim; the node joins make one arc whose two ends are
rims at one point, and no rule closed it. Stage 4 cut it at the merged points as an open curve and
the piece across its start ended at no point: `Defect(LooseSection)`. Seam 0 always built because the
hole's seam then passes through the drum's seam point on the section (the node-and-rim rule). The
same shape on the bore gave `LooseSection { faces: [6, 0] }` for phases off the drum's seam.

**Fix.** The last closing rule now takes any arc whose two ends are each a seam/pole node or a rim
and meet in space within the resolution's `approx`: in space it is a loop, closed as the other rules
close it, and stage 4 cuts it at its merged points as any closed curve. One condition widened in one
loop; no new path. Decision, For: one rule for every way a loop's ends can land on seams (it already
held for rim-rim before joins and node-rim after); the test is the same point test the other rules
use. Against: an arc from one node to a different node at one point would also close; two distinct
seam nodes at one point are one point of the curve, so closing it is right. Adversarial check: an
arc that truly ends (a crossing, an unjoined pole) is not a node end (`joins` filters node kinds) and
keeps its ends; an open arc whose ends are on rims far apart fails the point test. Sources: the three closing rules already
here (73 §27, 75 §13.85d), of which this is the missing case; the pin was not consulted for it
(a consistency fix, not a design choice).

**(b).** Not reproduced on aa5291d3. Every swept drum answers in seconds: before the fix the blind
drums with a seam off the drum's are refused at the first cut in about 25 ms (the same LooseSection);
after it they build, 40-60 ms a cut (release), and every drum in the sweep built or was refused by
name within 12 s including the 1e-10 volume. The budget answers at once when small (1e3: Exhausted
in 4.7 ms; 1e4: 8 ms; 1e5 and above builds). No uncharged loop showed, so nothing was profiled; the
README scene's exact frames are unknown. Named refusals seen: `NonManifold` where holes touch both
caps (`h = 2a`, true) or a blind end touches the bore (`depth = R - b`, true), and once
`Unsupported(Nurbs)` where neighbouring holes overlap at the bore (R 29.7, bore 8.2, hole 3.8).

**Times (release, one cut).** Through drum, seam 90: refused at cut 1 in 24 ms before, built 8 cuts
in 0.10-0.20 s each after. Blind drum, seam 90: refused in 26 ms before, 40-60 ms a cut after.

**Truth.** The drum's volume is the annulus less eight hole shares, each
`integral 2 a^2 cos^2 t (sqrt(R^2 - a^2 sin^2 t) - in) dt` (`in` the bore `sqrt(b^2 - y^2)` or the
blind end `s`), a periodic analytic integrand the trapezoid rule gives to rounding (256 nodes). Built
volumes (scx-mass at 1e-10) against it: through 47527.24537454235 (all seam/phase variants within
3e-15 relative), blind 49821.58605163937 (within 3e-16); the tests ask 1e-9 and the final body passes
`scx_check::contract`.

**Bug found (not fixed, new row BO31).** A through hole whose flat start lies exactly on the bore's
tangent plane (start 8 on bore 8, the hole's end disc touching the bore along a line) is subtracted
into a body that breaks the contract (`NonManifoldEdge`, 4 fins) instead of being refused
`NonManifold`; the next cut refuses. Pre-existing (same on aa5291d3 without this fix).

**Added work.** The closing loop already visits every traced arc; the change adds two curve point
evaluations for an arc whose ends are both rims or nodes, not already closed (before: only node+rim
arcs). Bounded by two evaluations per such arc against the march that made it (hundreds of points);
the existing cases' answers are unchanged (below) apart from one improvement.

**Checks.** `cargo fmt --all -- --check` clean. Booleans difftest (`t_booleans`, blessed): one line
changed, an improvement: `17167-cylinder-touching-a-torus-seam-r2-5#8` from `failed loose_section` to
`built truth+pin` (the same unclosed-loop shape on a torus seam); nothing worse. Clippy
(`scx-boolean`, `scx-difftest`, all targets, `-D warnings`) clean; `xtask lint` passed; nextest
`scx-boolean`: 471 run, 471 passed, 12 skipped (987 s).

**Tests.** New `scx-boolean/tests/drum.rs`: `a_drum_with_radial_through_holes_is_its_closed_form`
(30/20/8/3 seam 90; 26/17/7/2.5 phase 10 seam 137), `a_drum_with_blind_radial_holes_is_its_closed_form`
(30/20/8/3 depth 12 seam 90). Removed or weakened: none.

**Open.** BO30(b) as reported (over 6 minutes) is unreproduced: if the README scene is recovered, run
it under perf. BO31.
### 13.94 BO29 as built (11-30)

BO29 (row above, 81 §61): `scx_boolean` refused five PR2 offset operands, a cone less an off-axis
cylinder and the ringed countersink blocks. Two causes, one SSI and one in classification.

**Cause 1, SSI certificate (cone less an off-axis cylinder).** The cone's side meets the parallel
cylinder in a curve traced by the general intersector's field path, the cone on the pcurve side. The
branch's `on_f` bound charged the chord sag as `h^2/8` times the largest second partial of the surface,
with `h` the L1 uv step. The cone's u is in turns, so `|S_uu|` is about `(2 pi)^2 r`, and that was
charged to steps that move almost only in v. `on_f` came out 6e-4 against the 5e-6 bar, so the branch was
`Uncertified` at the rim. Fix (`scx-ssi/src/general/field.rs`): `jet_bounds` returns the three second
partial norms apart, and the sag of a span `d` is bounded by `|S_uu| du^2 + 2|S_uv| |du dv| + |S_vv| dv^2`
(Taylor along the span; each term rounded up). It is never larger than the old bound, so no branch that
was certified loses it. The on-n side is unchanged.

**Cause 2, classification of a coincident face piece (ringed countersink).** At base 3.99 the cone leaves
a ring 0.01 wide on the counterbore's ceiling. `inner_uv` found an inner point by scan lines over the
loops sampled at 16 points each; for a ring that thin the two 16-gons cross, no scan line had an inside
span, and the case was `Defect(Classify)`. Fix (`classify.rs`, `imprint.rs`): `inner_uv` retries at 16x
and 256x the samples, only when the 16-point scan found nothing. `ring` became `ring_of(lp, samples)`.

**Replay truth corrected.** `cone-side-broken-by-a-hole-shell-in-2-open-bottom` took the hole's disc up
to the top; the hole breaks out through the cone's side at z = 63/tan 18, so the truth was 29 mm^3 too
large. With the corrected truth the pin's former `differs:1.6e-4` is `truth`.

Decisions.
- Per-axis sag bound. For: rigorous (second-order Taylor along the chord), tighter only, a few flops per
  span. Against: the cone case could also pass by reparametrizing u in radians or by refining spans.
  Refining adds points everywhere; radians changes the surface API. Adversarial: a skew span (du and dv
  both large) gets the cross term `2|S_uv||du dv|`, so the bound does not drop below the true sag.
- Denser retry in `inner_uv`. For: zero work where 16 samples work, and the denser rings are the same
  loops, so the point found is still inside. Against: a thinner ring (under about 1/256 of the 16-chord
  sag) still refuses; an exact inner-point construction (offset of a loop edge inward) would not.
  Adversarial: a wrong inner point would give a wrong classification; the scan's span is between two
  crossings of one scan line on the denser polygon, and at 256x the polygon's sag is far under the ring
  width in the tested cases. A ring thinner than the sag still refuses (`Defect(Classify)`), never builds
  wrong.

Counts (seed 1ac522b8 against the branch, same host).

| measure | before | after |
|---|---|---|
| Boolean replay (offset operands) `scx input` | 5 | 0 |
| replay `scx truth` / `refused-as-truth` / `refused` / `unsupported` | 58 / 14 / 4 / 12 | 59 / 15 / 5 / 14 |
| replay pin `truth` / `differs` (truth fix) | 63 / 9 | 64 / 8 |
| t_booleans: built (3 cases) | failed classify_point x2, unsupported ssi_pair | built truth+pin x2, built pin |
| bbench `--no-pin` built / refused | 306 / 130 | 308 / 128 |
| algebra asserted / unsupported / failed | 969 / 203 / 0 | 1003 / 166 / 0 (+3 known) |

The five replay cases: the ringed countersink in 0.005 builds to truth; its three closes-a-face cases are
refusals (truth is a refusal); the cone case's Boolean now builds and the offset refuses with
`Local.Unsupported.Replace.Section` (an offset gap, not a Boolean one). bbench's two new builds are
`tangent/cone-hollowed-to-a-thousandth-wall` and `tangent/cylinder-bored-to-a-thousandth-wall`, graded
against their closed forms at 1e-6. The t_booleans cases are `1984-near-coaxial-pin-overlaps-bore-wall`,
`ladder/02-booleans/023-lips-1e-4-off-the-walls-joined` and
`fillets/16654-fillet-tube-joint-across-a-chamfer-crease-r1#12`.

Algebra: 37 cases left `unsupported` (ssi_pair). 34 assert. Three (turned/cone/torus, all on an earlier
result `I(P5, P6)` or `U(P5, P6)`) reach the known BO10b `Defect(Loops)` on a Boolean of an earlier
Boolean result; they were added to `KNOWN` under `loops` and run by the ignored `known_loops`, like the
other cases of that cause. They are refusals, not wrong bodies.

Added work on cases that already build: the field path does one extra pass over the branch's spans per
attempt (a quadratic form per span); `inner_uv` adds nothing unless 16 samples found no point, where the
case used to refuse. Algebra wall time 886 s before, 984 s after on the same lane, with 34 more cases
building (each of those is now a full Boolean instead of an early refusal).

**Tests.**
- New (`scx-boolean/tests/bo29_operands.rs`):
  `a_cone_less_an_off_axis_cylinder_through_its_side_and_top` (frustum less the hole's cylinder below
  the break-out less the integrated disc lens above it, 5-point Gauss-Legendre on 200 pieces, 1e-9);
  `a_countersink_whose_cone_leaves_a_thin_ring_on_the_counterbores_ceiling` (bases 4, 3.99, 3.999 against
  the closed form). Each result passes `scx_check::contract`.
- Changed: `t_offset_replay` truth of `cone-side-broken-by-a-hole-shell-in-2-open-bottom` (above);
  `booleans_count.txt` and `offset_replay_count.txt` re-blessed (improvements only); algebra `KNOWN` gains
  three `loops` rows (`associativity-intersection` and `associativity-union` turned/cone/torus,
  `distributivity` torus/turned/cone).
- Removed: none.

**Checks.**
- `cargo fmt --all -- --check`: clean.
- `cargo clippy -p scx-ssi -p scx-boolean -p scx-difftest --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-ssi`: 147 passed, 5 skipped.
- `cargo test --release -p scx-difftest --test diff -- t_booleans t_offset_replay t_ssi`: `test result: ok. 4 passed`.
- `cargo test --release -p scx-boolean --test algebra`: full run 55 passed, 3 failed (the three cases now in `KNOWN`); the three shards rerun after: `test result: ok. 3 passed`.
- `cargo nextest run --release -p scx-boolean` (lib + bo29_operands): 134 passed
- `cargo xtask lint`: passed.

**Open.**
- The cone replay case now stops in the offset (`Local.Unsupported.Replace.Section`).
- The three turned/cone/torus algebra cases wait on BO10b's `Defect(Loops)`.
- `inner_uv` could construct an inner point exactly instead of sampling denser.

## BO31 as built (11-30)

**Case.** BO30's drum (outer 30, height 20, bore 8, holes of radius 3 at mid-height) with a
through hole whose flat start lies on the bore's tangent plane, at the hole's phase 0. The end
disc touches the bore along a ruling 6 long that ends inside the bore's face, and the result keeps
material on both sides of it (two cusps meeting at the line): a non-manifold edge in exact
arithmetic, which the Boolean refuses by name off the seam (phases 22.5 and 180 were already
`NonManifold { at: Face(bore) }`).

**(1a) Why the body left the Boolean.** No net failed against the Boolean's own contract: by D5
it builds an edge contact as an edge of four fins in radial order, and such a body passes
`scx_check::contract` with `Contacts::Radial` (the default `Contacts::Refused`, which BO30's drum
test used, refuses every such edge by design; `tests/contacts.rs` asserts exactly that split). The
BO31 body passed `Contacts::Radial`, with the closed-form volume (51906.45543965052, rel 1e-16).
The cause of the difference from the off-seam case: BO22 refuses a tangent line that
ends inside a kept face, because the trace drops it. At phase 0 the ruling lies on the bore's
seam, so the contact is not a section. It is an edge of operand A (the seam) lying in operand
B's disc, checked by the `lying` loop, and the seam's two uses keep it as an edge of four fins
`[disc, bore, bore, disc]`. So the answer depends on where the bore's seam lies: built on it,
refused off it.

**(1b) The correct result.** The four-fin body, not a refusal. The point set is a regular solid
(two cusps of material meeting along the ruling), and the body describes it exactly: the
volume is the closed form and the radial contract proves the edge's order and sectors. D5
builds edge contacts this way on purpose. BO22's `NonManifold` for a line that ends inside a
face is a refusal of what the trace cannot keep (it drops the cut), not a ruling that such
contacts must be refused. The corpus settles it: `3665-join-extrude-column-on-floor-and-curved-walls#6`
(solidcraft issues 3665/3666) is the same shape, a column standing on a channel's floor and
tangent to both curved walls along rulings that end inside the walls (on their seams). Its
expected result is one body of volume `72000 - 3104 pi`, and scx builds it `truth+pin` as
four-fin seam edges.

**Fix tried and rejected.** A check in the `lying` loop (`ends_on_seam`) refused a seam contact
when, at one of its ends, the seam face's only other edges were the seam's own continuation.
It made every on-seam case `NonManifold`, consistent with off the seam, and the drum and
contact tests passed. But t_booleans failed: 3665#6 landed worse (`built truth+pin` to
`unsupported non_manifold`). Refusing a correct body that a user case needs, to match a
refusal that exists only because of a gap, is the wrong direction. Rejected: no library
change. Decision, For: keeps a correct, proved, truth-matching result, and the off-seam gap is
the thing to close. Against: the answer depends on where the face's seam lies (built on it,
refused off it), so a rotated input can turn a build into a refusal. Adversarial check: could
the on-seam body be wrong where the volume cannot show it (a slit carries no flux)? The radial
contract checks the fin order, the solid/void sectors and the order along the whole edge, and
finish checks that each use lies on the edge. The 3665 body also matches the pin's volume and
area. Sources: D5 and BO22 (04, `tests/tangent.rs`, `tests/contacts.rs`), scx-check's radial
contract (72 §14.37), and the rig's case 3665 with its analytic truth. The pin's answer is
the reference, not the reason.

**What the "contract break" was.** BO30's drum test checks its last cut with
`Contacts::Refused`, the contract for a manifold result. That is right for the drum, whose
holes touch nothing. The BO31 cut was a scene outside it, judged by the wrong contract. Every
Boolean result with an edge of four fins breaks `Contacts::Refused` by design (contacts.rs
asserts it at exactly that edge).

**(2) The net.** No Boolean returned a body that fails the contract it owes (`Contacts::Radial`
for a result with radial edges) in this sweep, in t_booleans, or in bbench's boolean group. The
Boolean does not run `scx_check::contract` on its result. BO30 measured the contract at about
1 s a cut, against 0.1-0.2 s for the cut itself, by the drum's eighth hole (release). Running
it on every result would cost several times the cut on cases that already build, so it is not
imposed. Proposal: an opt-in `Settings` switch (off by default) that runs
`contract(.., Contacts::Radial)` before `boolean` returns, for test and fuzz harnesses. The
nets that run already are unchanged: `pinch::radial` orders every edge of more than two fins
and refuses tied bends by name, and finish checks the topology.

**(3) Sibling sweep** (one cut each, phase 0 on the seam and off it; outcome at the seed, the same after this row, and under the rejected fix):

| case | op | seed (and now) | rejected fix |
|---|---|---|---|
| through hole starting on the bore's tangent plane, seams 0/90/37/127 | subtract | built, 4 fins, Refused breaks | `NonManifold` |
| blind hole ending on the bore's tangent plane, same seams | subtract | built, 4 fins | `NonManifold` |
| same, phase 22.5 and 180 (line off the bore's seam) | subtract | `NonManifold` | `NonManifold` |
| next cut on the four-fin body (radial hole at 90°) | subtract | built, 4 fins kept, radial passes | (not reached) |
| same holes, union / intersect (one side kept) | union, intersect | built, manifold | unchanged |
| boss whose flat end lies on the drum's tangent plane | union | built, 4 fins | `NonManifold` |
| same boss | subtract | built, manifold, volume exact | unchanged |
| blind hole starting on the outer tangent plane, inward | subtract | built, manifold | unchanged |
| cylinder lying on a flat face, ruling ending inside it | union | `NonManifold` | unchanged |
| same, subtract either way | subtract | built, manifold | unchanged |
| block face on a cylinder's tangent plane along its whole seam, rim to rim | union | built, 4 fins, radial passes | unchanged |

Only the seam cases return a body that the default contract breaks. All of them pass
`Contacts::Radial`, and the volumes are within 3e-16 of the closed forms. No sibling returns a
body that breaks the radial contract. BO30's note that the next cut refuses was not reproduced:
a plain radial hole cut next builds and keeps the four-fin edge.

**Counts.** No library change, so no added work. t_booleans at the tip: the blessed count
file, unchanged (the library is the seed's). bbench `boolean` (release, `--no-pin`): 37 cases, 17
without a recipe, scx 20/0/0 at the seed, unchanged. The rejected fix, measured for this decision
by throwaway counters: 2,728 calls of the check over t_booleans, 1 reaching the full vertex test
(3665#6, which it refused), and 27 calls over bbench's boolean group with 0 reaching it; bbench
20/0/0 either way.

**Tests** (`crates/scx-boolean/tests/drum.rs`, new):
`a_hole_whose_flat_end_touches_the_bore_along_a_line_is_four_fins_or_refused` (through and blind,
seams 0 and 90: phase 0 is one four-fin edge that `Contacts::Radial` proves, with the closed-form
volume; phases 22.5 and 180 are `NonManifold`),
`a_boss_whose_flat_end_touches_the_drum_along_a_line_is_four_fins_or_refused` (union: phase 0 four
fins with volume annulus plus boss, phase 22.5 `NonManifold`; the subtract is manifold with the
annulus volume), and
`a_block_touching_a_cylinder_along_its_whole_seam_is_four_fins` (union: one edge of four fins,
`Contacts::Radial` proves it, volume `64 pi 20 + 800`). Removed or weakened: none.

**Checks.** After merging main: `cargo fmt --all -- --check` clean; `cargo clippy -p scx-boolean --all-targets -- -D warnings` clean; `xtask lint` passed; nextest `scx-boolean --test drum`: 5 run, 5 passed (57 s). No library code changed, so t_booleans was not rerun at the tip. Under the rejected fix it failed on 3665#6 alone, as above. The contact, tangent and nonmanifold unit tests (26) passed under the rejected fix.

**Open.** BO31b: off the seam, a tangent line ending inside a face is refused because the
trace drops the cut (BO22). It should be kept as a slit edge of four fins, which is what the seam
case already builds. That gives one answer wherever the seam lies, and builds 3665's shape at
any rotation. When it lands, the tests above flip their off-seam rows to built. The opt-in
`Settings` contract switch in (2) is proposed, not built.

## BO31b as built (11-30)

**Built.** A tangent line that ends inside a kept face is now kept as a slit in that face
instead of refused, so the off-seam touch builds as the same edge of four fins as the on-seam
touch (75 BO31 as built). In `crates/scx-boolean/src/build.rs`, `loses` returns the kept piece
that would lose the contact (it returned `true`), and the new `slit` adds the contact edge to
that piece used both ways: a loop of its own `[e+, e-]` when both ends lie inside the piece, or
spliced into the boundary loop at the use that arrives at its one end on the boundary. The
pcurves come from `Draft::exact_loops` and are shifted by whole periods to meet the arriving
use (or the face's own uv of the contact's middle). After the build loop, each slit edge must
have four fins, two of them on the slit piece; else the contact is refused by name as before
(`NonManifold { at: Face }`). Refused too, where the slit has no place: both ends on the
boundary, an end the boundary passes twice, a closed line, or no exact pcurve. (A closed
circle never reaches `slit`: it cuts the face in two rather than dangling, see Tests.)

**How the pin solves it.** The pin (solidcore fork, `remove_slit_loops_where_solids_touch` in
`topology/brep/p3.rs`, tangency-labs/solidcore#746, a fork addition, not upstream) does the
reverse: it builds the zero-area slit loops, then removes those whose edges are each used twice
by the loop and also bound another face, and splits the shells joined only through them
("the regularized result is the solids touching there, each whole"). Measured by the
t_line_touch probe over the 16 scenes below: all build with volume to about 1e-16 and the right
solid counts, and record 0 edges of four uses, at phase 0 on the seam too. The contact is gone
from the topology: the face passes through the line with no edge there.

**Decision: the slit is kept as an edge of four fins, not removed as the pin does.** Departure
reason: unsound under the rulings. D5 and BO7 build an edge contact as an edge of four fins in
radial order, which `Contacts::Radial` proves; the pin's body has an unrecorded self-contact
(two faces meeting along a line no edge records), which the next operation cannot see and no
contract can check. It is also a post-pass that builds the loops to delete them. For: one answer
wherever the face's seam lies (the BO31 open item), the same body the seam case already gives,
checked by the radial contract and closed-form volumes; the work is one splice per newly built
contact and nothing on paths that already build. Against: a line ending inside a face now
builds where it was refused, so more results carry radial edges, and a caller that wants a
manifold body must handle them (as for the seam case since BO31); the 1e-5 sunk cylinder
(line 1e-5 off the face) still refuses, so the answer near the contact tolerance still depends
on the distance. Adversarial check: could a slit be built where the solids do not meet along
the line (a dangling edge, or a wrong split of shells)? The four-fin check refuses any slit
not beside two faces of the other side; the radial contract checks fin order and the
solid/void sectors along the whole edge; every newly built case is checked for volume against
a closed form and for its solid count (the boss and the lying cylinders are two solids, the
cavity one solid with a void). The pin's volumes and solid counts agree in all 16 scenes.
Sources: the pin (above); Weiler's radial-edge structure (the edge's ordered uses, the model
D5 follows); the BO7 and D5 rulings and BO22 (04, `tests/tangent.rs`, `tests/contacts.rs`).

**Work counts** (throwaway `eprintln!` counters, removed). `slit` runs only where the old code
returned `NonManifold`, so paths that built before do no added work: 0 calls in the clipped
sphere and sweep tests, t_booleans' blessed count file unchanged, bbench unchanged. `loses`
does the same work as before. Per newly built contact: one `exact_loops` and one splice. Calls
(applied/called): the tangent unit tests 1/1 each, the cone generator case 3/3, the cavity
1/1, the sunk cylinder 2/3 (the 1e-5 case has no exact pcurve), the resting cylinder 10/10,
its whole variant 10/10, two cylinders 6/6.

**Tests.**
- `tests/drum.rs`: the BO31 tests renamed to
  `a_hole_whose_flat_end_touches_the_bore_along_a_line_is_four_fins_wherever_the_seam_lies` and
  `a_boss_whose_flat_end_touches_the_drum_along_a_line_is_four_fins_wherever_the_seam_lies`:
  phases 0, 22.5, 90 and 180 all build one four-fin edge, proved by `Contacts::Radial`, with
  the closed-form volume. New
  `a_column_touching_both_channel_walls_is_four_fins_wherever_the_seams_lie` (3665#6's shape at
  the four phases): two four-fin edges, one solid, `72000 - 3104 pi` to 1e-9.
- `scx-difftest` `t_line_touch` (new): 16 scenes (through hole, blind hole, boss, 3665 column,
  each at the four phases); scx gated on four-fin count, solids, radial contract and volume to
  1e-9; the pin reported only (16 built to truth, 0 four-use edges).
- Expectation flips, refusal to built with stronger checks (none removed or weakened):
  `tests/tangent.rs` (cylinder on a box: union built, two solids; cylinder cavity touching the
  top: subtract built, renamed `..._is_four_fins_only_as_a_cavity`; parallel cylinders: union
  built, renamed `..._unite_at_one_edge`), new
  `a_torus_lying_on_a_box_touches_its_top_along_a_whole_circle_at_one_edge` (written to keep a
  `NonManifold` row, it showed the whole circle already builds: it cuts the top into a disc and
  a ring, one circular edge of four fins, volume `3600 + 8 pi^2`, no slit); with no
  `NonManifold` row left in `tangent.rs`, its `Want::NonManifold` and the helper
  `contacts::non_manifold` (used only there) are removed, on purpose: the remaining refusal is
  under test in `ops_cases` (the 1e-5 sunk cylinder); `api_cases`
  cone-on-a-face: the 3 refused unions build, now also checked for 2 solids; `ops_cases`:
  cavity touching the outside builds as one shell with one void region and 1 or 2 four-fin
  edges (the old `2 shells` assumed the slit-free body), the sunk cylinder refuses only at
  1e-5, the resting cylinder and two-cylinder unions all build as 2 solids.

**Bugs.** None in the new code found by the checks. Before merging main, three tests failed
with no `slit` call reached in any (so not this change): `api_cases`
`arcs_tangent_to_bowing_past_or_grazing_a_coplanar_box_face_join` (`no_exact_pcurve`),
`ops_cases` `a_bore_starting_at_a_clipped_spheres_rim_opens_the_bottom` (a wrong volume), and
scx-make `a_sweep_of_a_moved_body_is_the_moved_sweep` (two stale known entries now hold). All
three pass after merging main (its `scx-surface` intersect change).

**Checks.** After merging main: `cargo fmt --all` clean; `cargo clippy -p scx-boolean -p scx-difftest --all-targets -- -D warnings` clean; `xtask lint` passed. Changed tests: tangent and contacts unit tests 18/18; `api_cases`, `ops_cases`, `drum` pass; difftest `t_line_touch` 1/1 (16 scenes). t_booleans: passed, blessed count file unchanged, so no changed rows (3665#6 was already `built truth+pin`). bbench `boolean` (release, `--no-pin`): 37 cases, 17 without a recipe, scx 20/0/0, unchanged. Full unfiltered nextest of scx-boolean and scx-make after the merge: 867 run, 867 passed, 19 skipped.

**Open.** The opt-in `Settings` contract switch from BO31 is
still proposed, not built. Near the contact tolerance (the 1e-5 sunk cylinder) the line has no
exact pcurve on the face and stays refused.

## BO31c as built (12-01)

**Cause.** BO31b builds a tangent line ending inside a kept face as an edge of four fins. The
shell of `wr657-all-chamfered-shell--1-open-chamfer0-refused` (t_offset_replay, truth
refuse) is a Boolean of the body and its offset; that Boolean now built such an edge and
the shell returned it (volume off by 1.0) where it refused `Boolean.Unsupported.NonManifold`
before. An offset or a shell is a manifold solid: it cannot pass an edge contact on.

**Built.** `scx_boolean::manifold(&Brep)` refuses a body with an edge of more than two fins
as `BooleanUnsupported::NonManifold { at: Edge }` (one pass over the edges). scx-offset
checks every Boolean it builds with it: `by_boolean` (shell and thin wall) after
`boolean_given`, and `solid_boolean` for the Booleans of `terms` and `regions`. The case
refuses again as before; nothing else in t_offset_replay changes.

**Consumers checked.** Offset (shell, thin, terms, regions): now refuse. Local replace and
delete: refuse by name already (`NonManifold { edge }`). Blends: refuse by name already
(`NotTwoFaces`). Features: exit through the contract with an explicit `Contacts` choice.
STEP read: refuses by name (`Pending { waits: NonManifold }`). Booleans that are themselves
the result (frames cut, sweep unions, mesh unions, pattern) pass the Boolean's body on as
the Boolean does (BO31).

**Re-blessed.** t_step_replay `smlib/export/tests.rs::a_blind_hole_tangent_to_a_side_leaves_the_side_a_crack`:
unsupported `input_boolean_Unsupported` to unsupported `read_pending_NonManifold`. The
Boolean now builds the blind hole tangent to a side (four fins along the contact line), the
writer writes it, and the reader names the edge of four uses it cannot yet build.

## BO33b as built (12-01)

**Cause.** The body's check holds an edge whose use passes within the pole zone of its face's
surface (the use's reach plus the edge's, 2e-5 at default accuracies) to end at the pole
(`PoleNotVertex`), and an edge ending there to leave it along one meridian (`DogLeg`). With
the box face `y = -delta` at delta in (1e-5, 2e-5] the pole is no merged point (the
coincidence is 1e-5), so the section circle ran past both poles inside the zone with no
vertex: `draft.finish` refused all 3 ops at turn 0. At turn -pi/2 the seam crosses the face
beside the pole, so the section was cut there; for Intersect `join_edges` then joined the two
arcs across that two-fin vertex and the joined edge passed the pole again.

**Pin.** solidcore makes a proto vertex where the trace reaches the pole and moves the end's 3D
and UV control points onto the pole within that vertex's tolerance (`move_end_to_pole`,
#16637). That absorbs up to delta into a tolerance: a snap, departure D under BO24 (the
Boolean raises no tolerance), not ported. What is kept: the pole splits the section.

**Built.** Stage 4 `pole_points` (faceface.rs): for each curve of a pair and each pole of
either face's surface (a sphere's two, a cone's apex, a closed torus's) within the zone of the
curve and at no merged point, the curve's nearest point to the pole (closed-form inversion,
`cut_at`) becomes a new merged point on both faces when inside both, as `branches` adds
branch points. The sections cut there; the vertex lies beside the pole, delta from it, exact
on both surfaces, no tolerance raised, as the seam crossing at turn -pi/2 already did and the
check certifies. `join_plan` (build.rs) leaves a vertex within the zone of a pole of a face
the two edges bound. Backstop: a kept piece that still passes a pole within the zone with
neither end near it is refused `BooleanUnsupported::SectionBesidePole { faces }`
(`section_beside_pole`) instead of the draft's Defect.

**Tests.** `a_box_face_beside_a_spheres_poles_cuts_its_cap_whole` un-ignored: all 42 cases
build, the 12 former defects within 6.2e-10 of the cap's closed-form volume (Union, Subtract
within 5e-13). The non-strict twin is unchanged. Its 96-350 s is the test's validation near the
poles (each Boolean takes 1-9 ms here), XT12's.

**Counts.** t_booleans outcomes unchanged (363 rows identical); work +128 (+0.008%) before the conics' closed-form nearest point went unpriced (as `branches`' distances are; only a B-spline's foot search is charged): with that, t_slice7's 3-sphere unions keep their 66. The scx-boolean ignored known-failure lists (algebra `known_*`) are unchanged.

**Open.** A section reaching the zone on a face's boundary (point not inside both faces) is
refused by name, not built. The pole points are found per pole by inversion of the whole curve,
so a curve passing a pole's zone twice gets one cut there.
## BO32 as built (12-01)

**Pin.** The pin's Boolean reads a screw wall as its net: `curved_strip.rs` `net_of` takes
the procedural face's B-spline with `bound = definition.bound()`, and refuses a bound that
is not finite or is negative. The screw sweep itself is `sweep/screw.rs` (`screw_sweep`,
#2572). There is no separate procedural intersector in the pin.

**Built (scx idiom).** `geom::read_as(surface, uv, zone)` is the one reading. A procedural
face whose `net_over(uv)` covers its uv box, with the net's bound within the zone, is read as
its net (`Surface::Nurbs`, same uv), and the caller gets the bound as a gap.

Three places use it:
- the face-face stage (`faceface::traced_as`), where the analytic and general intersectors
  read the net;
- edge-face contacts (`contact.rs`);
- stated incidences (`given.rs`).

Each widens its reach by the gap. In the face-face stage, the intersectors get the net's
own accuracy (it is an exact NURBS surface), while the pair's reach and the found curves'
worst accuracy carry the bound. A net that cannot stand for the face (knots short of the uv
box, or bound past the zone) is refused as before (`Unsupported:Nurbs`).

Two follow-ons were needed downstream:
- **Imprint.** On a procedural face, each boundary piece keeps the operand's own pcurve, as
  on a NURBS face. The fitter has no chart for a procedural face (`FitCause::ProceduralFace`).
- **Merge.** Faces of two operand faces on one procedural surface (a `Walls::Pieces` screw
  wall's pieces) stay apart, as the operand had them. Joining them would need pcurves that
  no closed form writes.

**For.** This is the pin's method. One implementation per case: there is no second
procedural intersector. The net is `Certified` for the screw (rational arcs and a bounded
lift), or an `Unproven` fit's conservative upper bound (04 §1, 12-01). The bound is carried
into every reach that touches the face, so no edge is recorded tighter than it holds.

**Against.** The net is cloned once per procedural face in each pair that reaches the
face-face stage, and once per edge-face test on such a face. The net is stored inline in
`Procedural`, not in an `Arc`. Pieces left unmerged give more faces than a joined wall would.

**Adversarial check.** Could a wrong body pass? Every curve is found on the net within the
intersector's own certificate. The net lies within its bound of the definition, and that
bound is added to the reach and to the recorded accuracy. The kernel's finish check (recorded
bounds) passes on every built body. The testkit check passes at the zone (1e-5), and the
operand thread itself already fails the testkit default of 1e-7 by the net bound (4.8e-6).
Volumes match closed forms to 1e-6 relative.

**Validation (closed forms).** Square thread 5..6 × 0..1, pitch 2, 1 turn, both `Walls`:
- the slab `y <= 1.5` cuts the walls along rulings;
- Intersect and Subtract each give 5.5π;
- both build with procedural walls kept.

**Open.** A rod about the axis (r 5.5) cuts the walls along helices, and is still refused by
name: `SsiPair` `Uncertified`/`Unresolved`. The refusal comes where a helix leaves its face:
at a 3/4-turn wall's end, at a `Pieces` break, or at the rod's seam. The general
intersector's certifier (`march/certify.rs`) cannot close the last span's certificate
against the net there. This is in scx-ssi, outside the procedural path, and is the next
step for the 18 screw cuts.

**Work counts.**
- Non-procedural pairs: one match each, nothing else added.
- Procedural pairs: one net clone and the bound's addition each. They were refused at once
  before.

Before and after:
- 21 bbench screw cases: 0/21 built before and after. They are statically refused
  `Needs(SCREW)` while their tool recipes are unwritten.
- t_booleans (main bf8b5d74 → bo32): 251 built, 4 failed, 108 unsupported → 252, 4, 107.
  `4347-slab-joined-under-tapered-pyramid-base#6` goes from `unsupported nurbs` to built
  (truth+pin), re-blessed. No other line changes.

**Tests.**
- Added in `scx-make/tests/screw_boolean.rs`:
  - `a_plane_square_to_the_axis_cuts_the_thread_along_rulings` (built, volumes);
  - `a_helix_leaving_a_wall_is_refused_by_name` (named refusal over both `Walls` and
    3/4 and 1 turn).
- Changed or removed: none.

**Checks (after merging main bf8b5d74).**
- `cargo fmt --all`: clean.
- `cargo clippy -p scx-boolean -p scx-make --all-targets -- -D warnings`: clean.
- `xtask lint`: passed.
- Full nextest of scx-boolean, scx-make and scx-offset: 1097 passed, 24 skipped.
- Full nextest of scx-difftest (t_booleans blessed): 567 passed, 1 skipped.

## BO32b as built (12-01)

**Cause (measured).** The brief put the cause in the march certifier (`march/certify.rs`).
The pair is a screw wall's net against the rod's cylinder, and the cylinder has an implicit
form, so the field path (`general/field.rs`) traces it; the march never runs. Probing the
four cases (`Walls::Pieces`/`Joined` × 3/4 and 1 turn) found two causes, neither at the end
point itself:
- **Uncertified (`Joined`).** Every helix was found and every end was exact; the branch's
  distance from the cylinder (`on_surface`) came out at 1.06e-5 against a bar of 5e-6. The
  residual was 4e-15 and the cubic's deviation was dropped (all chords). The whole bound was
  the chords' bend: `1/8 h^2 |S''|`, with `|S''|` bounded once over the box of the whole
  branch. The helix runs most of a turn, so that box spans most of the cylinder's period,
  and the interval bound of the rational form's second partials there is 0.85 where the
  true `|S_uu|` is `1/r` = 0.18 (and `|S_uv|` 0.23 where it is 0).
- **Unresolved (`Pieces`).** A `Pieces` face's uv box ends 2 to 4 ulps past the net's knot
  at the half turn (`pi` against `pi + 2 ulp`). The survey then makes a sliver piece of
  that width beyond the knot. The helix crosses it, so the port on the knot found two
  partners within its slack (the sliver's two ports) and `link` refused it as ambiguous.

**Pin.** The pin's tracer (`intersect/surface_tracer.rs`) clips each step to the uv domain
(`domain.clip_line`, `clamp_point`) and ends the trace on the boundary iso, and its step
control reads the curvature where the step is. It certifies nothing, so there is no
certificate to port; the lesson taken is its locality: a step is judged by the surface
where it is, not over the whole curve.

**Built (scx idiom).**
- `field::bend_over`: when a branch's all-chords certificate passes the bar, the bend is
  bounded again over halves of the run, each half over the box of its own vertices (a
  chord lies in the box of its ends), down to 10 halvings. Each half's bound holds over its
  spans, so the larger of the two bounds the run, and the smaller of that and the run's
  own bound is kept. Nothing is loosened: every term is still a proved bound, and the bar
  and the Boolean's tolerance are unchanged. The 3/4-turn helix's `on_surface` goes from
  1.06e-5 to 4.8e-6 (bar 5e-6).
- `zeros::link`: a port within 64 ulps (of the extent's side, at least 1) of the extent's
  rim is on the rim (`RIM_ULPS`). The curve leaves the extent there; the sliver piece's own
  arc is of no length, and `branch` already drops a run of sliver chords.

**For.**
- The bend bound is exact in kind (a box bound of the same partials), only tighter, and
  only computed where the branch would otherwise be refused. Branches that already met the
  bar are built as before, bit for bit.
- A port within rounding of the rim is the rim: the extent and the knot are one line, set
  apart by the face's uv box being computed from its edges.

**Against.**
- `bend_over` halves by vertex count, not where the bound is loose; a branch that needs a
  fine box only in one place pays for halving everywhere (at most 2^11 box bounds).
- The rim test now has a width. A genuine port 64 ulps inside the rim would be read as a
  rim end; at that distance the curve's end moves by rounding only.

**Adversarial check.**
- *Could a wrong body pass?* The certificate is still a sum of proved bounds, each over a
  box holding the spans it covers; `jet_bounds` refuses (`None`) where the weights are not
  proved positive, and then the run keeps its own looser bound. The volumes match the
  closed form `turns pi (36 - 30.25)` to 1.5e-15 relative (`Pieces`) and 2.5e-14 (`Joined`),
  and the testkit check passes at the zone.
- *Could the rim width merge two real ends?* Only ports of degree one on a piece's outer
  line are bridged; the change skips bridging for a port already within rounding of the
  extent's rim, where no piece lies beyond except a sliver of that width.
- *Tolerance raised?* No: the bar, `res.approx()`, the floor and the zone are unchanged.

**Result.** Subtract(thread, rod r 5.5):
- 3/4 turn, both `Walls`: built, certified, volume `0.75 pi 5.75` to 1e-13 relative.
- 1 turn, both `Walls`: the helices are now found and certified (all four branches within
  the bar), and the Boolean goes on to place the rod's parts. A body query's ray then meets
  a screw wall and refuses by name: `Unsupported:Nurbs` at that wall (scx-bodyq `pick`).
  Open: classification against a procedural face (a ray against its net within the bound),
  row BO32c.

**Work counts** (local probes, not committed; t_booleans and t_slice):
- `bend_over` halvings: 28 over t_booleans and t_slice together (runs of 2119 to 3213 vertices,
  each halving two `jet_bounds` boxes and one pass over its vertices). It runs only on a
  branch whose all-chords certificate is over the bar; every other branch adds no work.
- Rim ports read on the rim by the new width (not exactly on it): 0 in both groups. The test
  adds four compares per port.
- t_booleans: 252/4/107 before, 253/4/106 after (built/failed/unsupported; `ssi_pair`
  refusals 7 to 6). t_slice: 530 pass, 0 fail, unchanged.

**Tests.**
- Changed in `scx-make/tests/screw_boolean.rs`: `a_helix_leaving_a_wall_is_refused_by_name`
  is replaced by `a_rod_about_the_axis_cuts_the_walls_along_helices`. The old test proved
  the helix cuts were refused by name (`SsiPair`) and never built wrong. The new one proves
  the 3/4-turn cuts build with the closed-form volume, procedural walls kept and the testkit
  check at the zone, and that the 1-turn cuts refuse by name (`Unsupported:Nurbs`). The
  removal of the old assertion is on purpose: those refusals are what this row fixes.
- Changed in `scx-boolean/tests/ops_cases.rs` (the builds below are checked against the
  closed-form volume to 1e-8, the contract and one solid; `cut_is_valid_solid` is as on
  main: an unbounded `faces_cross` in it did not finish in 45 min, see BO32d below):
  - `a_ball_with_its_poles_on_a_cylinders_seam_is_cut`: the two "roll's end edge" cases,
    refused `ssi_pair` before, now build; the expected refusals are now none.
  - `a_ball_with_its_poles_on_or_near_a_rolls_face_is_cut`: of 120 cases all refused
    `ssi_pair` before, 56 now build (delta 0 and 1e-6 in all frames and turns, -1e-6 at turns 0
    and 0.1); 48 (delta +-1e-4) still refuse `ssi_pair`; 16 (delta -1e-6 at turns 1e-8 and
    1e-3, 0.01 and 0.03) now refuse by name, `pole_edge_along` (BO32d below). The test's
    `expect_known` (16 known defects) becomes `expect` of the 64 named refusals, strict (no
    defect allowed).
- Changed in `scx-boolean/tests/nurbs.rs`: `nurbs_faces_reach_their_stage`, case "sphere
  cap, nurbs block" stopped at `ssi_pair` and now builds at the cap's closed form (0.6544979448
  against 0.6544984695, 8e-7 relative, within the test's 1e-6 for NURBS bodies); its `now`
  is `None`.
- Added or removed otherwise: none.

**Proposed 04 row** (revised by BO32d). `| 12-01 | Ruled 12-01 (coordinator), for review | BO32b/BO32d: helix cuts of a procedural face build certified. The field path bounds the chord bend again over halves of the run (each over its own box) only where the branch passes the bar; a port within 64 ulps of an extent rim is on it. No tolerance raised. An edge running from a pole vertex along the other face within coincidence to a crossing beyond the pole zone is refused by name (Unsupported PoleEdgeAlong, pole_edge_along) instead of reaching the imprint's defects. Tests changed: screw_boolean a_helix_leaving_a_wall_is_refused_by_name becomes a_rod_about_the_axis_cuts_the_walls_along_helices (3/4 turn built at the closed form; 1 turn refuses Unsupported:Nurbs, row BO32c); ops_cases a_ball_with_its_poles_on_a_cylinders_seam_is_cut (2 refusals now build) and a_ball_with_its_poles_on_or_near_a_rolls_face_is_cut (56 of 120 now build, 48 refuse ssi_pair, 16 refuse pole_edge_along, checked strictly; the gate runs a 12-case sample, the full sweep is every_case_of_a_ball_with_its_poles_near_a_rolls_face_is_cut, ignored); nurbs nurbs_faces_reach_their_stage (sphere cap, nurbs block now builds). None added. t_booleans 252/4/107 to 253/4/106 | 75 BO32b as built, 75 BO32d as built |`

## BO32d as built (12-01, wip)

**Cause (measured).** The 16 defects are not in the curves `bend_over` certifies. In every
roll case `bend_over` fires on one branch only: the ball against the roll's inner cylinder
(r 48, a closed loop about z 15 to 25), far from the poles. Its on-surface bound goes from
1.86e-5 to 2.96e-6 (bar 5e-6), at every delta. With it off that branch refused `ssi_pair`
first, which hid the next stage. The ball cut from the plain r 50 cylinder (no inner face,
`bend_over` never runs) gives the same 16 outcomes: `classify_seeds` at turns 1e-8 and 1e-3,
`imprint_loops` (`LoopOpen` gap 4.7e-6, `PoleNeedsEdge`) at 0.01 and 0.03, and builds at turns
0 and 0.1. So the defect is older than BO32b, on main's code, and was never reached.

At delta -1e-6 the pole (0, 50 - 1e-6, 26) is 1e-6 inside the roll, within coincidence, so
the pole vertex is a merged point. Near the pole the roll cuts the ball's cap in a curve
`y' = 1e-6 - x^2/100` (pole-local), which passes over the pole and back across the seam
meridian (at turn `a`, the ray `y' = x tan a`). The seam edge from the pole to that crossing
lies within 1e-6 of the roll's face all the way, but the stages read it as two points, the
pole vertex and a crossing on the seam edge at `t` from the pole: 1e-2 (turn 1e-8), 9.9e-4
(1e-3), about 1e-4 (0.01) and 3.3e-5 (0.03), all past the pole zone (2e-5). Between them a
section crosses where the edge lies along the face, and the imprint can't close the pole's
loops. At turn 0.1 the crossing is within the zone and merges with the pole; at turn 0 none
is found. With delta +1e-6 the curve never crosses the seam.

**Built.** `faceface::pole_edge_along`, after `pole_points` for each face pair: for a pole
of either face's surface with a merged point at a vertex there, any other merged point of
the pair on an edge from that vertex, beyond the zone and inside the other face (on none of
its edges or vertices), whose point halfway between them (by the edge's parameter) lies
inside the other face within the coincidence, is refused by name: `BooleanUnsupported::PoleEdgeAlong { operand, edge }`, `pole_edge_along`. This is a
named refusal, not a raised tolerance or a defect hidden in a test.

**For.** It refuses exactly the 16 cases and keeps the 56 builds (measured: the four failing
turns refuse at frame 0; turns 0 and 0.1 at -1e-6, +1e-6 and 0 build). It is a stated
geometric fact (an edge lying along a face from a pole), not a list of cases. A refusal is
an answer; the defects were the method failing.

**Against.** It doesn't build the case. The true fix is to read the edge piece from the pole
to the crossing as lying (a `Span`) through the pole's star, which is longer than this
sitting allows. The halfway test is one sample: an edge that leaves the face and comes back
between the two points could still be refused (a refusal, never a wrong body), and an edge
lying along only near its ends would pass on to the imprint as before.

**Adversarial check.** *Could a body built before now be refused?* Yes, and it was: without
the "inside the other face" condition, five pairs main builds were refused (corner_ball
`a_ball_on_an_edge_s_middle` and `_past_the_half_width`, a seam lying in a box face up to
its edge; tp_kernel_contact `a_lens_cut_from_a_dome_leaves_the_integrated_volume`;
tp_kernel_lump `a_sphere_cut_far_from_a_sealed_void_keeps_the_void`). There the lying
stretch ends on the other face's boundary, which the stages build. With the condition all
four pass and the roll test still refuses exactly its 16. *Wrong body?* No: it
only refuses.

**Work.** One `face_foot` per edge point that meets the test; nothing for a pair with no
merged vertex at a pole (a filter over that pair's merged points per pole).

**Instructions** (`perf stat -e instructions:u`, one core under `taskset`, back to back on
the same host, debug test binaries of main e8c2b23a and of this branch before the "inside"
narrowing, which only removes work):

| Test | Before | After | Change |
|---|---|---|---|
| `diff t_booleans` | 6.057e12 | 6.216e12 | +2.6% |
| ops_cases `a_ball_with_its_poles_on_or_near_a_rolls_face_is_cut` | 1.95e10 | 4.01e12 | x206 |

The roll test's cost is the 56 new builds plus the 16 refusals reaching `face_face`: on main
all 120 stop at `ssi_pair`. t_booleans' +2.6% is BO32b's `bend_over` and the one new build
there; not split further.

**`faces_cross` on a sample** (local probe, not committed; debug build): 10 of the new builds
(delta 0 at frames 0-3, +1e-6 at frames 0-3, -1e-6 at turns 0 and 0.1) with a budget of 2e7
units. None has a pair of faces crossing. Each has 1 or 2 undecided pairs, and five of the
ten spend the whole budget (106 to 133 s each in debug); the others spend 3.3e6 to 8.6e6 and
still leave the undecided pairs. Those pairs are most likely the ball's face against the
roll's face at the pole contact (a touch within coincidence), which the cross check can't
decide. A test asking for "none undecided" would fail every case, so none was committed.
Open: name the undecided pairs, and decide whether a pole touch should be undecided at all.

**Tests.** `a_ball_with_its_poles_on_or_near_a_rolls_face_is_cut`: the 16 known defects
(`expect_known`) become 16 expected `pole_edge_along` refusals, checked strictly with
`expect`. With 56 builds the 120-case sweep costs 4.01e12 instructions (236 s under nextest,
dev profile) against main's 1.95e10 (2 s), so the gate test is now a sample of 12 cases:
each refusal kind in two frames (`ssi_pair` at +-1e-4, `pole_edge_along`) and 8 builds across
every delta, frame and turn that builds, each judged on the contract and the closed-form
volume. 5.90e11 instructions, 31 s on one core (dev), 48 s under a loaded nextest, 22 s in
release. The full sweep stays as `every_case_of_a_ball_with_its_poles_near_a_rolls_face_is_cut`,
`#[ignore]`, run with `--run-ignored only`; it passes. No test removed.

**Open (wip at the time box).**
- Checks: fmt, clippy -D warnings, xtask lint pass. Nextest of scx-ssi, scx-boolean,
  scx-make, scx-offset and scx-difftest: 1851 run; the four regressions above were fixed by
  the narrowing and rerun (pass); after merging main 440827ff the full scx-boolean nextest
  passes (493) and so does the ignored sweep; `ec3_matrix
  shaped_and_railed_sweeps_with_a_short_piece_are_named_across_the_band` fails, and fails
  the same on main e8c2b23a. The full run was not repeated after the narrowing.
- The bounded `faces_cross` sample test (above).
- Build the lying piece through the pole's star, and lift the refusal.

## BO32e as built (12-01)

**Question.** BO32d (with BO32b's `bend_over`) raised `diff t_booleans` from 6.057e12 to
6.216e12 instructions (+2.6%), not split by call. Which calls pay it, and is any of it work
added to calls whose outcome is unchanged?

**Method.** A local, uncommitted counter in `t_booleans`' worker loop: a per-thread
`instructions:u` hardware counter (perf_event_open, user space only, inherited by child
threads) read around each call's scx side (`scx_run`: the Boolean plus the volume and area of
what it built) and, separately, around the pin's side. Both trees (before: 475323fc, the
merge's first parent; after: 77f1ca6e) built in debug as for BO32d, run on the same host at
the same time, each pinned (`taskset`) to its own set of 8 cores. A per-thread counter is
not disturbed by the other threads, so pinning to one core was not needed for the per-call
counts. Whole-test `perf stat -e instructions:u` of the same runs: 6.031e12 before, 6.190e12
after (+1.584e11), which is BO32d's +1.59e11 again. The outcome table each run writes
(`booleans_outcomes.txt`) was compared line by line.

**Split.** 363 calls.

| Part | Calls | Change (instructions) |
|---|---|---|
| (a) new outcome | 2 | +1.5880e11 |
| (b) outcome unchanged | 361 | -1.5e7 (179 up, 183 down, 1 equal; largest +1.4e6 and -7.6e6) |
| pin side (code unchanged) | 363 | -3.6e8 |

The 361 unchanged outcomes are byte-identical in the two tables (the scx line, volume and area
printed to 9 decimals, and the pin line). (b) sums to a small decrease, spread both ways with
no call above 1.4e6 up, which is below the run-to-run spread the pin's own side shows with
identical code (-3.6e8 in all, up to 1e7 on one call). `bend_over` and `pole_edge_along` add
no measurable work to any call whose outcome stayed the same.

**Top 10 calls by change** (scx side, instructions):

| Call | Before | After | Change |
|---|---|---|---|
| `ladder/06-threads/021-internal-rp-1-2#6` | 1.945e9 | 1.604e11 | +1.58e11 (new: `ssi_pair` refusal to built truth+pin) |
| `ladder/06-threads/023-external-1-2-npt#6` | 1.561e9 | 1.868e9 | +3.07e8 (new: `ssi_pair` to `nurbs`, a later stage) |
| `threads/4726-fine-pitch-m48x0.75-thread-25-mm#6` | 1.092e10 | 1.091e10 | -7.61e6 |
| `sweeps/2005-closed-sweep-twisted-cut-inside-a-torus#6` | 9.926e9 | 9.923e9 | -2.89e6 |
| `fillets/report-fillet-g2-corner-of-bar-running-into-cylinder-outside-setback#6` | 3.202e10 | 3.202e10 | -2.48e6 |
| `threads/4191-box-joined-over-modelled-thread#6` | 4.608e9 | 4.610e9 | +1.41e6 |
| `ladder/05-holes-and-taps/012-crossing-tapped-holes-offset#6` | 8.334e10 | 8.334e10 | -1.36e6 |
| `booleans/5126-join-menger-sponge-level-3#60` | 1.818e10 | 1.818e10 | -1.34e6 |
| `booleans/3455-join-of-64-separate-pegs#192` | 3.924e9 | 3.922e9 | -1.24e6 |
| `threads/5146-join-m23x1-threaded-shaft-onto-wider-base#6` | 2.148e9 | 2.149e9 | +9.75e5 |

**(a), the price of new builds.** All of the +2.6% is two calls whose outcome changed; 99.8%
of it is one new build, the internal Rp 1/2 pipe thread (021), which now builds and matches
both truth and the pin. Its 1.6e11 is 82 times its old refusal's cost. A perf record of that
call alone (DWARF call graphs, debug) puts the scx side's samples at: the test's own volume
of the built body 46%, its area 29%, the Boolean 25% (`meet` 14%, `interfere_pairs` 7%);
`bend_over` is 0.02% of the samples and `pole_edge_along` does not appear. So three quarters
of the new build's cost is the difftest measuring the threaded body's mass properties over
its NURBS and procedural faces, not the Boolean; about 4e10 is the Boolean itself (the pin
takes 2.4e10 for the same call). 023 now gets past `ssi_pair` and stops at `nurbs`, costing
3.1e8 more.

**(b), the cost on unchanged outcomes.** None measurable, so nothing to cut. `bend_over` runs
only where a branch's all-chords bound is over the bar (BO32b counted 28 halvings over
t_booleans and t_slice together), and `pole_edge_along` costs one filter per pair per pole
and a foot only for a candidate edge point; neither shows in any unchanged call.

**Decision: no code change.** For: a gate on the cheap preconditions (skip `bend_over`
when `on_n` alone is over the bar, or when `need <= 0`; skip `pole_edge_along` when neither
face has a pole) would cut work that the counts show is not there, and the first two would
change the `on_surface` value handed on with a branch over the bar, which the caller judges,
so the outcome tables would have to be proved again for no gain. Against: a branch over the
bar with `need <= 0` still pays the full 2^11 boxes; the corpus has no such call today.
Adversarial check: could the counter miss work (threads it does not see)? It inherits into
child threads, and the whole-test totals agree with the per-call sums (scx 1.008e12 to
1.167e12, +1.588e11; whole test +1.584e11).

**Checks.** Docs only; no code changed, so no fmt, clippy, nextest or difftest run was due
beyond the two measurement runs above (each `booleans_corpus_progress` passed:
`test result: ok. 1 passed`).

**Open.** If the corpus ever holds many threaded builds, the difftest's own volume and area
of procedural and NURBS bodies is where the time goes (scx-mass), not the Boolean.

## BO32c as built (12-01)

**Where the refusal was.** Not `pick` itself: the Boolean places a part by `classify_point`,
whose `rays::cast` asks `scx_surface::intersect_curve` for the ray's hits on every face. On a
procedural face (the screw wall) that returns `SurfaceError::NurbsIntersection`, which
`BodyqError::of_surface` names `Unsupported:Nurbs` at the face. `pick.rs` `face_hits` (the
dips of `pick`) has the same gap and is left as it is: no case here reaches it.

**The pin's method, in scx idiom.** The pin keeps a screw wall's face surface as its B-spline
net with the definition riding along; a caller whose tolerance is at or above the net's bound
reads the net, so its ray cast meets the net directly, the bound uncarried. scx keeps the
definition as the face's surface, so `rays::cast` reads it through `geom::cast_as` (the
Boolean's `read_as` rule, BO32): a procedural face whose `net_over` bound is within the
body's resolution zone is cast against that net, and the gap is carried with each hit.

**The certificate.** The net's hit search runs at the zone (no tolerance raised), and the
definition lies within `gap <= zone` of the net, so every meeting of the ray with the wall is
reported. Along the ray the definition's crossing lies within `gap / |n.d|` of the net's, so
a hit's coincidence becomes `c + gap / |n.d|`. A hit decides the region only when it is a
clean crossing inside the face, the net's and the definition's normals agree in sign and are
both off grazing (`|n.d| > 1e-6`), the slack `gap / |n.d|` is within the hit's coincidence,
and the hit lies past it from the point. Otherwise the ray is unclean and the next ray is
tried, then `nearest_region`, as for any other face: a ray grazing within the bound is never
read. An overlap's coincidence widens by `gap`. Non-procedural faces are unchanged
(`gap = 0`, same tests in the same order).

**Result.** Both walls (pieces, joined): a rod about the axis cutting a whole turn builds,
certified, at `pi (36 - 30.25)`; 3/4 turn unchanged.

**Tests.** `screw_boolean` `a_rod_about_the_axis_cuts_the_walls_along_helices`: the whole-turn
case changes from expecting the `Unsupported:Nurbs` refusal to `assert_cut` at the closed
form. Added `points_classify_against_the_walls_nets`: points in and out of the thread at the
half turn, and the pair `(0, 1.2, +-5.5)` of which exactly one is inside, classify against
the closed form, never `On` or an error. No test removed.

**Open.** `cast_as` is a second copy of the Boolean's `read_as` rule; fold both into
scx-surface if a third caller appears. `pick`'s dips on procedural faces still refuse.

## BO32f as built (12-01)

**What.** The Boolean's `read_as` and the body query's `cast_as` (BO32c) were one rule in
two copies. It now lives once in scx-surface (`read_as`, with `one_period`, moved from
scx-boolean's `faceface.rs` unchanged), and the Boolean's face-face, contact and given-curve
stages, the body query's ray cast and `pick`'s `face_hits` all call it. `geom::cast_as` is
gone.

**One difference between the two copies, now closed.** `cast_as` asked the net of the face's
box as it stood; `read_as` first cut it to one period or the domain (`one_period`, CO33,
BO23), so a face closing around a screw wall's profile, whose box is a few ulps past the
net's knots, is read through its net. The ray cast now takes that too. No outcome table
moved (below), so no corpus case lies in that gap.

**`face_hits`.** A procedural face's crossings are the net's, within its bound of the
definition (a hit's `depth` and `at` carry no more than that; no tolerance is raised). That
alone was not enough: a ray that crosses no face of a screw still refused at its dip
(`dip_toward_surface`: no offset surface of a net to meet), for every wall piece it did not
cross. A procedural face's dips are now ruled out by its certified hulls (`Surface::hulls`,
the net's bound added, so they hold the definition): a ray farther than `reach` from every
Bezier hull along one of sixteen directions square to it has no dip there, and the face goes
on to its boundary as any other. A ray that comes within `reach` of a hull still refuses by
name (`Unsupported:Nurbs` at the face), as before. Cost: one hull extraction and
16 x (patches) dot-range tests per procedural face the ray does not cross, only on faces
that refused before.

**Tests.** Added `a_pick_ray_meets_the_walls_through_their_nets` (scx-make `screw_boolean`):
rays along `+y` at `x = 0`, `z = +-5.5` meet the lower and upper walls at depths 5.5, 6.5
on one side and 6.5, 7.5 on the other (closed form, within 1e-5), on procedural faces, both
wall kinds. It refuses `Unsupported:Nurbs` on main. None changed or removed. New `face_hits`
builds: pick on a screw (this test) only; no corpus case reaches it.

**Checks and counts.** fmt, clippy -D warnings (scx-surface, -bodyq, -boolean, -make,
all targets) and xtask lint clean. Full nextest of scx-bodyq, -boolean, -make, -surface,
-offset and -difftest: 2695 run, 2694 passed, the one failure being the new test's first
draft (wrong ray, on a seam between wall pieces), fixed and rerun with `screw_boolean` 5/5;
nothing else failed. Difftest (also run on its own earlier: 567 of 567) unchanged, no count
file re-blessed. Instructions:u (`taskset -c 0-15`, main against branch, back to
back): `t_booleans` (the `diff` binary filtered) 6,189,557,699,096 against 6,189,919,546,026,
+0.006%; the scx-bodyq test binaries total 55,472,589,347 against 55,472,407,613, -0.000%
(largest per-binary: round_face +0.106%, ray_edges -0.157% on small counts).

**Open.** A ray within `reach` of a procedural face it does not cross (an aperture pick of a
screw) still refuses at the dip; it needs a certified distance from a ray to a net.
