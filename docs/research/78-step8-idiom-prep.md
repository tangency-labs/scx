# 78 - Step 8: the idiom hunt ahead of local operations, mesh, sheet metal and taper

Written for solidcorex, 2026-11-29. Step 8 of 01 §10.2 is four crates. Three are layer 9 and
one, after this revision, is layer 4:

- `scx-local`;
- `scx-mesh`;
- `scx-sheetmetal`;
- `scx-taper`.

It is done when each family is judged by outcome, with kept-face counts, and meshes survive a
round trip (01 §10.2, row 8). The four families do not depend on each other. They can run in
parallel.

**Revised 11-29 after review** (review-78, with the coordinator's rulings A-L of 11-29). What
changed:

- **Fillet identification and removal (ruling B).** One entry, `scx_local::blend::{identify,
  remove}`, owned by LO6 in step 8 for analytic rounds found by predicate: cylinder, cone, torus
  and sphere. 80's BL19 widens the same entry in step 9 with stored definitions and BL4. The
  change from 04:112 is cited and amended (§10 row 1).
- **The result contract (ruling D).** Operations do not run it; 04:106 stands. R11 and LO3 lose
  the contract call. `Defect` now means only a stage's own exact postcondition failing.
- **Distance proofs (ruling J).**
  - R13 says the vertex-to-body side is closed form and the face-to-mesh side is a certified
    branch and bound over the box tree, with its own count.
  - Reduction reports a deviation only as a certified upper bound, and otherwise reports none.
- **Edges and layers (ruling E).** One table of direct edges (§6.2), used verbatim in LY3, the
  04 row and 01, which is amended in this branch.
  - The face draft moved to `scx-local`. It was TA4 and is now LO11.
  - `scx-taper` is the tapered extrusion only, at layer 9 with no local edge.
  - `scx-sheetmetal` drops make and sits at layer 4.
  - `faceted_volume` moved to `scx-mass` (ME3).
- **Rows split into analytic-now and NURBS-later (ruling I):** LO3/LO3n, LO4/LO4n, LO8/LO8n and
  LO11/LO11n. Each later row names what it waits on.
- **Taper.**
  - TA2's seams come from the SSI's plane-cone section with `OnChart` pcurves, not from MK5,
    whose mitres cover line corners only.
  - Face draft break-through is decided by face-face intersection, not BO14, which sections by a
    plane only.
  - The false "the pin drops the sign" claim is removed. The pin's sign convention is kept.
- **Surface offset (ruling C).** LO4's `Motion::Offset` calls the analytic surface offset in
  `scx-surface`, which 80 names OF2a; it is no longer its own code.
- **No reblend in local (ruling F).** Q1's remedy points at 80's move-with-reblend entry.
- **3MF deferred (ruling G).** ME9 is out of step 8, and the fuzz-crate question goes to 04 §6.
- **LO5.** The gap predicate is written down. Q3's branch is described as the pin's patch method
  made exact, and LO5 gets a "change if".
- **Weld.** It is exact by default, with a stated weld distance as a request.
- **Quadratic loops.** They use the box tree (ME4, SH3, SH4), not budgets alone.
- **Smaller fixes.**
  - LO6's truth tests now use a sphere corner.
  - ME2 tests against one plane per face and records each vertex's accuracy.
  - LO7 keeps hole edges in the Draft, so the FT5 wait is gone.
  - ME1 ports the pin's `orient3`.
  - The citations are corrected (`IO/threemf.rs:1049`, `local_operation.rs:613`).
- **Questions.** Open questions carry their answers. Q2 and Q7 are closed by ruling, and the owner
  questions stay open.
- **IDs (ruling A).** 78 keeps LY3; 80's layers task is LY4.

This note does for step 8 what 74 did for step 6 and 75 did for step 7. Every task below names the
step-5, step-6 and step-7 rows it waits on. A task that waits on nothing can start now. For each
crate the note gives:

1. what the pin does, its size, and who calls it;
2. the algorithms and the lessons the pin records;
3. the idiom hazards, with file and line;
4. which tests assert truth and which only assert the pin's output;
5. the performance traps;
6. the geometry it needs, and what can start now;
7. the proposed Rust shape.

The rest of the note is laid out as follows:

- §1.3 is the capability ledger.
- §6 is the task table and §6.1 the graph.
- §7 gives the truth tests per task and the work counts each change must report.
- §8 holds the open questions.
- §9 is the case against this plan.
- §10 has the proposed 04 rows.
- §11 says what this note did not do.

- **Labels** (as in 57, 63, 72, 74 and 75):
  - READ: read from the pin's code or docs.
  - MEASURED: counted here; the method is given.
  - JUDGED: a design judgement.
- **Pin paths.**
  - `K/` is the pin kernel's `src/` and `O/` is `solidcore-ops/src/`.
  - `PC/` is `K/primitive/primitive_creation/`.
  - `D/` is `K/develop/`.
  - `MR/` is `K/mesh_reconstruction/`.
  - `A/` is the app's `crates/kernel/src/` in the pin's repository.
  - `IO/` is the app's `crates/io/src/`.
  - `SL/` is the app's `crates/smlib/src/`.
  - `T/` is the pin kernel's integration `tests/`.

  Line numbers are at the pin commit of 63 (`03e16c9ee7`).
- **Nothing here was built or run on the pin.** It was read with grep, sed and wc only. Four
  read-only surveys (one per crate) gathered the file and line facts. A sample of each survey's
  citations was checked by hand against the pin before use: `D/layout.rs:2618-2626`,
  `D/chart.rs:29-35`, `D/bead.rs:680-695`, `K/mesh_reduce.rs:1-7`, `MR/native.rs:289-300`,
  `PC/p2/taper.rs:365`, `PC/p3/ruled.rs:230`, `K/offset/draft.rs:1087`,
  `PC/p2/taper_walls.rs:1577-1580`, `K/blend/feature_executive.rs:180-191, :2972-2978`,
  `K/blend/fillet_removal.rs:1173`, `K/blend/identify_fillet.rs:508`, `O/trim.rs:862` and
  `K/topology/brep/dome.rs:1-12, :154`. Each checked citation said what the survey said.

## 0. How the counts were made (MEASURED)

- Lines are `wc -l` per file, tests included. "Non-test" means above the file's first
  `#[cfg(test)]`. Three files break that rule; they were split by hand:
  - `MR/mod.rs:26` is a `mod tests;` declaration;
  - `K/mesh_reduce/collision.rs:94` and `K/mesh_reduce/topology.rs:33` are test-only functions
    above the real test module.
- A **swallow** has the same meaning as in 75 §0: a non-test `.ok()`, `unwrap_or*`, `Err(_) =>` or
  `let _ =`, plus the pin's status-ignoring helpers (`ignored`, `ignore_status`, `keep_unported`).
- A **literal** is a float literal below 1e-2 in non-test code.
- A **truth test** asserts a closed form, an algebraic property, an independent oracle or a stated
  invariant. A **pin-output test** compares counts, kinds, goldens or layout with the pin itself.

| Area | Pin files | Lines | Non-test swallows | Unit tests | Integration tests |
|---|---|---|---|---|---|
| Local | `K/blend/{fillet_removal, identify_fillet, feature_executive}` with submodules, `K/topology/brep/{local_operation, side_extend, trim_extend, dome}.rs`, `K/offset/offset_faces.rs` (18,286); `O/{untrim, extend, dome, trim}.rs` with tests (2,789); `A/{delete_face, surface_extend, surface_untrim, dome}.rs` (2,334) | 23,409 | ~150 (`feature_executive.rs` 50, `fillet_removal.rs` 24 by the grep above; the rest per file in §2.2) | 154 | `extend_*` 16, `offset_history` 4, `kernel_cases` entries; none for defeature, fillet removal, dome or delete face |
| Mesh | `MR/` (4,562), `K/mesh_reduce*` (2,738), `O/{mesh, faceted}.rs` (362); app `A/meshbody.rs` (426), `IO/threemf.rs` (2,098), the STL code in `IO/lib.rs` (~120) | 7,662 kernel and ops, ~2,650 app | ~13 kernel and ops, ~50 app I/O | 61 | engine `mesh_convert` 41, `mesh_export_regressions` 1 |
| Sheet metal | `D/` and `K/develop.rs` (10,457), `O/develop.rs` (649) | 11,106 | 45 | 63 | none in ops; app `sheet_*` tests |
| Taper | `K/offset/draft.rs` (1,910), `PC/p2/{taper, taper_walls}.rs` (3,414), `PC/p3/ruled.rs` (402) | 5,726 | ~12 (including `Err(_) => {}` at `taper.rs:573, :790`) | 32 | `T/` taper and draft files 43 tests, ops `offset/tests.rs` draft cases 11 |

The survey also found three files that 01's crate table does not name. All three are in step 8's
scope (READ):

- `K/topology/brep/dome.rs` (845) holds the dome geometry.
- `K/topology/brep/trim_extend.rs` (973) grows a plane's trim for extend.
- `K/offset/offset_faces.rs` (2,086) is "move faces".

01's line counts for the four crates (9,374, 5,565, 7,358 and 773) were made before these files
were found; the table above replaces them for planning.

## 1. Shapes common to step 8, and the rulings

### 1.1 What the pin does on every path (READ)

- **Edit a copy, check, roll back.** Each family of edits recovers from failure in its own way:
  - `local_operation` uses `catch_unwind` with `with_rollback_untouched`
    (`K/topology/brep/local_operation.rs:597, :613`, inside :611-631).
  - The fillet chain uses `with_rollback_untouched` (`K/blend/fillet_removal/chain.rs:36-91`).
  - The defeature takes a whole-body `Brep::snapshot` on every call (`feature_executive.rs:706`).
  - Untrim works on a mapped copy (`O/untrim.rs:270-281`).

  After the edit, every path compares a `validation::standing` taken before and after
  (`local_operation.rs:644, :879-912`).
- **The editing flag.** A process-visible flag is saved and restored around edits:
  - `set_editing_enabled` at `local_operation.rs:828-831`, `feature_executive.rs:1146-1150` and
    `O/untrim.rs:198-201, :433-444`;
  - `k.fixes` switches that tests set first (`rig_fixes()`, `all_fixes()`, e.g.
    `O/untrim/tests.rs:125`, `O/dome_tests.rs:146`);
  - `linear_sweep_arc_is_cylinder`, which the mesh tests toggle (`MR/tests.rs:801-810`).
- **Cascades of strategies.**
  - `A/delete_face.rs:394-726` tries five strategies in turn:
    1. ring groove;
    2. round junction;
    3. sphere and plane neighbours;
    4. an app-side planar rebuild;
    5. the fillet chain, run when the planar rebuild fails with `Invalid`.
  - Mesh reconstruction tries straight extrusion on 16 axes, then shoulder parts, then a faceted
    body (`MR/mod.rs:166-183`).
  - The tapered extrude falls back from the offset method to `surface_intersection_method`
    (`PC/p2/taper.rs:603-620`).
  - The defeature's xor Boolean falls back to the primary face (`feature_executive.rs:2976`).
- **Acceptance by sample or by volume.**
  - "Moved no face" is decided by 9 points (WR-615, `offset_faces.rs` header).
  - Extend samples 9 points (`O/extend.rs:61`). Patch classification uses one point per face
    (`feature_executive.rs:2547` on).
  - A drafted wall breaking through a hole is found from 17 points per edge
    (`K/offset/draft.rs:1087`).
  - A wall's closing height is found by 64 steps and 100 halvings
    (`PC/p2/taper_walls.rs:1577-1580`).
  - Develop's torn ends are found from 64 samples and checked at 65 samples
    (`D/layout.rs:2011-2082, :2618-2651`). Bead creases are checked at 3 samples per piece
    (`D/bead.rs:680-695`).
  - Every mesh reconstruction is accepted by a volume difference, not a distance
    (`MR/mod.rs:619`, `curves.rs:545`, `parts.rs:283`, `faceted.rs:225`).
  - Mesh reduction claims no bound (`K/mesh_reduce.rs:1-7`).
- **Caps that downgrade.**
  - Mesh work caps (8M, 32M, 16M and 4M comparisons, `MR/mod.rs:241, :549, :641, :863`) fall back
    to a polygon or to no circle hints.
  - Develop's crossing caps return midpoints (`D/layout.rs:1557-1559, :1629`).

  In both, the answer depends on the size of the cap.
- **Errors classified by their text.** `MR/native.rs:289-326` (`certificate`) turns specific
  `SolidError` reasons, matched as strings, into `Ok(None)`. `O/sweep.rs` (~:853) maps errors by
  comparing the operation string.
- **Good shapes worth keeping.**
  - Develop's refusals are `Copy` enums with typed payloads (`D/refusal.rs:10-104`). It has no
    String errors, no globals and no `HashMap`. Its Hermite following of a curve through a map is
    proved with an h⁴ remainder bound (`D/hermite.rs`).
  - The dome is an exact rational cap with a star-shaped proof (`K/topology/brep/dome.rs:1-33`).
  - The face draft returns `Result<Result<T, DraftRefusal>>` and proves its hinge with rounded
    intervals (`K/offset/draft.rs:83-98, :317-373`).

### 1.2 Rulings for step 8 (JUDGED)

75's R1-R10 apply unchanged:

- R1: one pipeline;
- R2: no retry;
- R3: no tolerance ladders;
- R4: build exactly;
- R5: choose before building;
- R6: caps become budget;
- R7: `Made`/`Done`;
- R8: no global modes;
- R9: reads are `&Brep`;
- R10: proof or `Unproven`.

Step 8 adds five:

- **R11. The input is the rollback.** Every operation takes `&Brep` and builds one Draft, so there is
  nothing to roll back and no `catch_unwind`, snapshot or copy-for-safety. The pin's before/after
  `standing` comparison is not ported into the operation: operations do not call the result
  contract. It is applied where a result leaves the kernel, and tests prove every operation result
  (04:106, ruling D). Inside the operation, each stage checks its own exact postcondition. An
  example: the new edges about a vertex close one loop. A stage that fails it is a typed `Defect`
  naming the stage, never a silent restore.
- **R12. One local rebuild.** The following are one core: replacing a face's surface, moving a face,
  deleting a face with the gap healed, and removing a fillet. The core takes the affected faces,
  extends the surfaces around them exactly (LO1), intersects them again with their neighbours, and
  builds the new edges and vertices in one Draft (LO3).
  - The pin's per-strategy paths are not ported as strategies: the fillet removal's own SSI, the
    app's planar rebuild and its cascade.
  - The defeature's patch method survives in exact form as one branch of the core (Q3). Faces are
    built from the extended surfaces and selected by membership in BO12's merge. Classification by
    one point, the xor fallback to the primary face and the ignored stitch status are dropped.
  - Which branch runs, and which faces close the gap, is decided by a predicate on the input (R5,
    the gap predicate of §2.6). The answer is never "whichever strategy did not fail".
- **R13. A fit deviation is a request, not a tolerance.** Mesh reconstruction asks how far the body
  may lie from the triangles. That is a stated `Fit { deviation: Length }` spec on the call, like
  tessellation's chord spec. It must be at least the document's resolution. It never widens a
  coincidence test.
  - Acceptance is a two-sided distance proof, not a volume difference. It has two sides:
    - **Vertex to body.** Every mesh vertex lies within the deviation of the body. Each such
      distance is a closed form for planes and cylinders.
    - **Face to mesh.** Every face lies within the deviation of the mesh. This is a one-sided
      Hausdorff distance, a supremum over a continuous face of a minimum over triangles. It has no
      closed form. It is proved by certified branch and bound: the face's patches are tested
      against the triangles the box tree returns, the same machinery as the certified gap bounds
      in `scx-surface`.
  - When the budget or the fixed piece limit ends the branch and bound first, the result is
    `Unproven`, and no deviation is stated (R10, ruling J).
  - Coincidence inside the operation is still `max(res, acc₁, acc₂)` (09 §4).
- **R14. Recognition is an ordered list of proven forms, not a fallback chain.** Where an
  operation picks the most specific exact form (mesh: extrusion, then parts, then faceted), each
  form is tried by a decidable predicate. "Not this form" is a typed outcome
  (`NotRecognised { why }`) that moves to the next. Any error stops the operation. The order is
  stated on the operation, and the result names the form it took.
- **R15. Sheet metal keeps the pin's typed core and certifies its samples.** Develop's refusals,
  closed-form charts and Hermite proofs are the house style already. The sampled spots are
  replaced by the Hermite bound or by `Unproven`: the torn-end spline, bead creases, the uncertified
  `curve_through` and the chords on cones. Bare `usize` panel and joint indices become newtypes.

### 1.3 Capability ledger (READ the pin's pub items and ops entries; JUDGED homes)

"Row" is the task in §6 or an existing row. "Not ported" means the capability is a workaround that
the rulings remove, with the reason.

| Pin capability | Called from ops or app | scx home | Row or replacement |
|---|---|---|---|
| `remove_faces` (gap left open; `O/trim.rs:767` over `p5::remove_faces_notified`) | `O/dome.rs:43`, `O/blend_surface.rs:416-575`, `O/stop.rs:361`, `A/surfaces.rs:614` | `scx_local::remove_faces` over `Draft::remove_face` | LO2 |
| `local_operation`, `local_operation_simple` (`local_operation.rs:590`, its signature; `K/offset/offset_executive/p2.rs:2300`) | draft (`O/offset.rs:773`), move faces (`offset_faces.rs:991`) | `scx_local::replace_faces` | LO3, LO3n |
| `contract_complete_cone` (`local_operation.rs:87`, a radial sweep subtracted) | through `local_operation_simple` | not ported: a complete cone's replacement is a closed-form surface change in LO3 | LO3 |
| `offset_faces` move (`OffsetFacesExecutive::offset_faces`, `offset_faces.rs:1488`; `O/offset.rs:516`) | `A/route/modelling.rs:108`, `A/offset_backend.rs:222`, `A/surfaces.rs:802` | `scx_local::move_faces` without reblend; the offset surface is `scx_surface`'s (80 OF2a); move with reblend is 80's entry in `scx-offset` (Q1, ruling F) | LO4, LO4n |
| `FeatureExecutive` defeature (`feature_executive.rs:447-929`), `remove_feature_with_crossing_patches`, `remove_round_junction` (`O/trim.rs:656, :670`) | `A/delete_face.rs:36-45` | `scx_local::delete_faces` (R12) | LO5 |
| `remove_ring_groove` (`O/trim.rs:821`) | `A/delete_face.rs:380` | an instance of `delete_faces` (the ring's neighbours close the gap) | LO5 |
| the app's planar rebuild (`A/delete_face.rs:500-615`, three-plane meets, `fill_on_planes`) | app | an instance of `delete_faces` on planar neighbours; geometry in the app is not ported | LO5 |
| `delete_fillet_face`, `delete_fillet_faces` (`fillet_removal.rs:2156`; `chain.rs:36`) | `O/blend.rs:124` (`delete_fillet_chain`), `A/delete_face.rs:733` | `scx_local::blend::remove` over LO5 (one entry with 80's BL19, ruling B) | LO6 |
| `identify_fillet` and its helpers (`identify_fillet.rs:247-959`) | none (kernel only) | `scx_local::blend::identify(&Brep, FaceId)`, a read on exact analytic kinds (cylinder, cone, torus, sphere); stored definitions added by 80's BL19; the iso-curve circle fit is not ported | LO6, Q4 |
| `RingFilletRemoval` (`ring.rs:427`, 8 samples) | through `delete_fillet_face` | a ring is a chain whose ends meet; no separate class | LO6 |
| `untrim_face` (`O/untrim.rs:232`; `SL/core/trim.rs:49, :100`) | `A/surface_untrim.rs:82` | `scx_local::untrim` | LO7 |
| `extend_sheet` (`O/extend.rs:296`) with `extend_trim` (`trim_extend.rs:283`) and `extended_side` (`side_extend.rs:207`) | `SL/core/trim.rs:114`, `A/surface_extend.rs:350` | `scx_local::extend_sheet` | LO8, LO8n |
| the app's picked edges by 32 samples (`A/surface_extend.rs`, `PICK_SAMPLES`) | app | not ported: picks are ids or a `bodyq` pick (BW rows), never sampled | — |
| surface extension (`extended_sides`, `extended_by_distance`) | inside defeature, extend, side extend | `scx_surface::extend` | LO1 |
| `dome` (`O/dome.rs:26`, `dome_cap` at `dome.rs:154`) | `A/dome.rs:16, :20` | `scx_local::dome` | LO9 |
| `reconstruct` (`MR/mod.rs:115`; `O/mesh.rs:28`) | `crates/doc/src/eval.rs:15957` | `scx_mesh::reconstruct` (R13, R14) | ME4-ME6 |
| the faceted build (`MR/faceted.rs:46`) | through `reconstruct` | `scx_mesh::faceted` | ME2 |
| `faceted_volume` (`O/faceted.rs:32`, `Ok(None)` for curved faces) | `A/body.rs:1716` (an `Err` swallowed at :1718) | `scx_mass::faceted_volume`, `Refused(NotFaceted { face })` (it reads a `&Brep` and needs nothing from meshes) | ME3 |
| `reduce_mesh`, `reduce_mesh_with_cancel` (`K/mesh_reduce.rs:601, :613`) | `O/lib.rs:218`, `A/meshbody.rs:116` | `scx_mesh::reduce` with Budget and Stop; a deviation only as a certified upper bound, on request (ruling J) | ME7 |
| `read_stl`, `stl_binary`, `stl_ascii` (`IO/lib.rs:2017, :1194, :1217`) | app import and export | `scx_mesh::stl` | ME8 |
| `read_3mf`, `write_3mf*`, `weld` (`IO/threemf.rs:1022, :502-513, :134`) | app | deferred: a separate crate later, at parity with the pin (ruling G) | ME9 (deferred) |
| `develop`, `fold` (`D/layout.rs:124`, `D/fold.rs`; `O/develop.rs:35-52`) | `crates/doc/src/sheet_surface_*.rs` | `scx_sheetmetal::{develop, fold}` | SH3, SH5 |
| `crossings`, `curve_through`, `offset_contour`, `tear_slit` (`O/develop.rs:67-103`) | app | `scx_sheetmetal` 2-D tools; `curve_through` gets the Hermite bound | SH4, SH6 |
| bead functions (`D/bead.rs:944-1167`) | app (`sheet_surface_bead.rs`, `eval_more.rs:1729`) | `scx_sheetmetal::bead` | SH6 |
| `hermite` (`D/hermite.rs`, `O/develop.rs:384-470`) | app | `scx_sheetmetal::hermite`, used for every carried curve | SH2 |
| `same_circle`, `note_beside` (`D/holes.rs:19, :27`; `O/prism.rs:433-446`) | app | `scx_sheetmetal` holes; `note_beside` is layout for the app and is not ported | SH6 |
| face draft `draft` (`O/offset.rs:723`; `K/offset/draft.rs`) | `A/offset_backend.rs:276`, `SL/core/offset.rs:398` | `scx_local::draft_faces` over LO3 (ruling E) | LO11, LO11n |
| `DraftDefinition` procedural surface (`draft.rs:678`) | through draft; record round trip (`procedural_blend/convert.rs:1471`) | not ported: a drafted plane is a plane and a drafted cone a cone (R4) | LO11 |
| `create_taper_extrude*` (`PC/p2/taper.rs:201, :239`), `curvature_keeping_walls` (`taper_walls.rs:2218`), `circle_closing_at_apex` (:2265) | `O/sweep.rs:817` (`extrude(.., draft, corner, cap)`), `A/build.rs:869-912` | `scx_taper::extrude` for line and arc profiles | TA1, TA2 |
| `ruled_surface_from_offset` (`PC/p3/ruled.rs:69`) | taper only | the procedural drafted wall for general curves | TA3 |
| `surface_intersection_method` (`taper.rs:741`) | fallback inside taper | not ported (R2, R5) | — |
| the app's corner preview (`A/draft_corners.rs`) and the smlib plane tilt with the old hinge (`SL/core/offset.rs:398-480`) | app | not ported: one layer per job; the app calls TA1's corner rule | TA1 |
| `faces_under` picks faces from mesh triangles (`A/offset_backend.rs:302`) | app | not ported: a mesh never decides a model operation | — |

## 2. `scx-local`

### 2.1 What the pin does (READ)

- **Size.** 23,409 lines (§0). More than half of `local_operation.rs` is tests (2,113 of 4,183
  lines are non-test). The defeature is the largest piece: `feature_executive.rs` is 3,297 lines
  and `annular.rs` 542.
- **Replace a face** (`local_operation_on`, `local_operation.rs:635-912`):
  1. Measure the input's standing (:644).
  2. Build the new surfaces, or carry the given ones with `copy_and_add_analytics`. Orient their
     normals by dropping the old face's middle (WR-777, :707-723). When the drop fails, it falls
     back to the domain middle (:722).
  3. Refuse a cone moved past its apex (#21188, :729), an opened seam (:741) or a closing band
     (#19904, :752).
  4. Run the extended offset through `OffsetExecutive(LocalOperation)` at half the radius and half
     the tolerance, with `set_extend_convex_edges(true)` (:771-806; WR-666 at :777).
  5. Copy every face back (:830).
  6. Set alternating void flags (#18570, :838).
  7. Gate on `refuse_unsound` (:879-912).

  A complete cone takes another route: a radial sweep subtracted (:77-87).
- **Move faces** (`offset_faces.rs:1488`), in order:
  1. collect (:509);
  2. keep and mark (:685);
  3. take the features off through the defeature (:1188);
  4. move (:943, through `local_operation_simple`);
  5. reblend (:1079);
  6. restore (:743).
- **Defeature** (`FeatureExecutive::take_off`, `feature_executive.rs:726-873`):
  1. Partition the feature into its own body (:1135).
  2. Build patches with a `RebuildBrepType` integer mode (0-3, :180-191). The default extends
     every surface along the loop by twice the loop's box (:2379).
  3. Make a face per surface and xor it against a copy (:2960-2980).
  4. Merge the pieces with `piecewise_merge` and trim them by one point per face (:2547).
  5. Stitch and orient, with the status ignored (:2538).
  6. Validate the patch (WR-640, :2172), join, apply and restore.
- **Fillet removal.**
  - One face (`FilletRemoval::remove_face`, `fillet_removal.rs:461-521`): intersect the two
    tangent neighbours on surfaces widened by `expand_relative(2.0)`, seeded by the corner uvs
    (:1111). Then move the end edges, delete the fillet, grow the faces and glue the edges.
  - Chains (`chain.rs:36-91`): classify the spine exactly (cylinder, cone, torus), collapse the
    transverse edges and sew the rails.
  - A ring takes its own class with 8 samples (`ring.rs:127`). A ring is tested on a scratch clone
    before every removal (:2177).
- **Identify fillet** (`identify_fillet.rs`): circle fits through iso curves and cross-sections.
  It has no caller in ops or the app.
- **Untrim** (`O/untrim.rs:232-452`):
  - It takes `outer: bool` and `in_place: bool`, and `Holes` is an enum. It works on a mapped copy.
  - The new box is the B-spline's natural domain, or the loop's uv span for analytic surfaces. Kept
    holes are rebuilt by making edges in the face and deleting the split-off disc.
- **Extend** (`O/extend.rs:296`) chooses a route by kind:
  - one face;
  - trim grown in its plane (`trim_extend.rs:283`: neighbours carried along their end tangents;
    `REACH=100` refuses meetings shallower than about 0.01 rad; spline offsets are approximated
    within tol/10);
  - surface grown;
  - pieces;
  - merged;
  - side extended (`side_extend.rs:207`, at `10 * tol.max(1e-9)`, :58).
- **Dome** (`dome.rs`, #19532):
  - The cap is exact and rational, `S(t,s) = C + x(s)(B(t)-C) + y(s)n`, with one face per smooth run
    of the outline.
  - Star shape is proved by closed-form extremes on conics and the Bernstein sign hull on B-splines
    (`MAX_SUBDIVISIONS=8`, :72). The volume is (2/3)Ah.
  - Then the old face is removed and the cap sewn (`O/dome.rs:26-49`).
- **Delete face in the app** (`A/delete_face.rs:394-726`) is the five-strategy cascade of §1.1.
  Step 4 computes geometry in the app (three-plane intersections, snapping to the nearest corner,
  straight closing edges). That breaks the pin's own rule that kernel maths lives in the kernel
  (AGENTS.md:16).
- **Lessons recorded.**
  - WR-777, WR-666, WR-615, WR-605, WR-606, WR-640, WR-656;
  - #21188, #19904, #18570, #17414, #3218, #19532;
  - UB-277.

### 2.2 Idiom hazards (READ)

- **Swallows that change the result.**
  - `feature_executive.rs:2976`: a failed xor Boolean silently becomes the primary face.
  - `feature_executive.rs:2538, :2541`: the stitch status and `shrink_geometry` are ignored. The
    same stitch ignore is at :1753, :1781 and :1891.
  - `feature_executive.rs:2587, :2608`: a `points_in_face` error deletes a patch face or continues.
    A classification failure decides topology.
  - `feature_executive.rs:2824, :2834`: a failed box becomes an empty box.
  - `fillet_removal.rs:835, :1035, :1723-1725`: failed evaluations become `Point3::UNDEF` and
    `Vec3::UNDEF` sentinels that flow into geometry.
  - `fillet_removal.rs:1173`: `deviation.unwrap_or(0.0)` reports a perfect fit when the fit is
    unknown.
  - `identify_fillet.rs:508`: `cross_section.unwrap_or(9999)`, a magic sentinel.
  - `O/trim.rs:862`: `Ok(None) | Err(_) => Ok(false)` hides real failures behind "not mine". It is
    deliberate (its comment: "A failed probe says nothing about whether an ordinary fillet chain can
    come off"), but it is still a swallow, and R14's typed `NotRecognised` replaces it.
  - `fillet_removal.rs:1415-1798`: an `ignore_status` cluster inside `do_removal`.
- **Out-params.**
  - `fix_edge_chain_list(b, &mut Vec<EdgeId>, &mut Vec<usize>)` (`feature_executive.rs:2655`);
  - `manifold_boolean` writing `&mut manifold: bool` (:2963-2969);
  - `rebuild_hole(.., face: &mut FaceId, ..)`, which returns `Result<Result<()>>` (`O/untrim.rs:113-119`).
- **Positional bools.**
  - `crossing_pair` (`O/trim.rs:682`);
  - `round_junction` (`A/delete_face.rs:36`);
  - `outer`, `in_place` (`O/untrim.rs:232`);
  - `reverse` (`O/dome.rs:26`), where reversed is refused as "not yet" (`O/dome_tests.rs:397`);
  - `set_tolerance(.., true, true)` (`fillet_removal.rs:2140`).

  `FeatureExecutive` keeps ten bool fields as a state machine (`base_was_applied`, `feat_rebuilt`,
  `can_restore`, ...).
- **Integer modes.** `RebuildBrepType` 0-3 (:180-191). Refusal classes 130 and 131. `defect(why,
  status: i32)` (`offset_faces.rs:126`).
- **`&mut` taken for reads.**
  - `identify_fillet` takes `&mut Brep` (its header, :38-39);
  - `is_ring` needs a scratch clone (`fillet_removal.rs:2177`);
  - `point_in_face(&mut Brep)`;
  - `validation::standing(&mut copy)`;
  - `loop_uv_span(k, &mut w, ..)` (`O/untrim.rs:390`);
  - `outward_normal(k, &mut Brep, f)` (`dome.rs:499`).
- **Tolerance factors.**
  - Half the radius and half the tolerance for the extended offset (`local_operation.rs:771-806`);
  - `expand_relative(2.0)` (`fillet_removal.rs`);
  - twice the loop box (`feature_executive.rs:2379`);
  - `10 * tol` (`side_extend.rs:58`);
  - `REACH=100` and tol/10 (`trim_extend.rs:49`);
  - in the app, `size*1e-6`, `size*1e-7`, `q*10`, `size*0.05+1e-6` and points rounded into
    `HashMap` keys (`A/delete_face.rs:137`).
- **Sampled decisions.** WR-615's 9 points, `O/extend.rs:61`'s 9 samples, the ring's 8, one point
  per patch face, and the app's 32-sample picks.
- **String errors.** The app's `fail` builds `format!` strings (`A/delete_face.rs:31-33`).
  `O/untrim` overloads `Exception` for "hole refused" (:50) and `Empty` for a copy mismatch (:370).

### 2.3 Truths and tests (READ)

- **Truth.**
  - `O/dome_tests.rs`, nearly all 14 tests:
    - a box top gives 6000 + 4000 to 1e-9 relative, with the apex exact (:145);
    - the pentagon, slot and teardrop match (2/3)Ah (:169, :189, :311);
    - a half ellipsoid (:208) and a spherical cap (:227);
    - the refusals (:281-397).
  - `local_operation.rs:4017, :4042`: closed-form volumes. `:3955`: a quarter-disc area.
    `:2789-2827`: a face's own surface is unchanged. `:3297`: a refusal leaves the input untouched.
  - `trim_extend.rs:847-848`: exact meets (`2 + 5/3`, `4.5`).
  - `O/untrim/tests.rs:42-178`: areas 400, 400 and 100π (true values).
- **Pin output only.**
  - The 6 `fillet_removal.rs` tests (:2199-2364) and the 12 `feature_executive.rs` tests
    (:2989-3279) check error naming, attributes and helpers. No test checks that removing a fillet
    restores the box corner, or that a healed solid has the right volume. This is the family's
    largest gap.
  - The goldens unit `blend_feature_executive.rs` and the `kernel_cases` counts.
- **Not classified by the survey:** `A/delete_face.rs` (16), `A/surface_extend.rs` (9),
  `A/surface_untrim.rs` (8), `offset_faces.rs` (14), `O/extend.rs` (6), `side_extend.rs` (3),
  `ring.rs` (3), `chain.rs` (2). LO10 classifies them before porting.

### 2.4 Perf traps (READ)

- A whole-body snapshot per defeature (`feature_executive.rs:706`). Move faces runs it too.
- `local_operation` clones the notification records, runs `catch_unwind`, and takes a full
  standing before and after, on a whole copy (:611-631, :644, :879-912).
- Defeature surfaces are extended to twice the loop box, then every patch face runs a full xor
  Boolean (:2960-2980), then every patch-face pair is classified both ways (:2547).
- A whole-body clone before every fillet removal for the ring test (:2177).
- Untrim always copies the whole body (`O/untrim.rs:270-281`), and copies again when the face
  comes out.
- The app's cascade can run five strategies in series, each copying or rebuilding.

### 2.5 Geometry it needs

- **Surface extension** (LO1, new):
  - An analytic surface is unbounded, so extending it only widens its face's domain (exact).
  - A procedural kind carries its definition.
  - A B-spline surface continues its end spans' polynomial pieces past the knot range, which is
    exact: it is the same polynomial, not a fit.

  Neither `scx-surface` nor `scx-nurbs-surface` has extension on main (READ: no `extend` in
  either).
- **Intersections of the new surfaces with their neighbours.** The SSI slice is built: analytic
  pairs, and NURBS through SM9. Tangent meets wait on SM6b.
- **Pcurves of new edges.** Exact on analytic surfaces (`OnChart`, `scx-curve/src/chart.rs:220`,
  with plane, cylinder, cone, sphere and torus charts). On NURBS they wait on FT5 and FT6, so every
  row that builds edges on NURBS faces is split into an analytic-now row and a NURBS-later row
  (ruling I).
- **Faces from surfaces (MK15, built), the Draft (`Draft::remove_face`, BR11's heal, built), and
  the cellular merge and select** (BO12, built) for a heal that crosses other faces (Q3).
- **Offsets of moved faces.** Closed form for planes, cylinders, cones, spheres and tori. This is
  a surface function in `scx-surface`, one task that 80 names OF2a (ruling C). It needs no blend
  and can start now. LO4 calls it, and so does 80's OF2. NURBS offsets wait on PK2.
- **For the dome:** rational B-spline surfaces (`scx-nurbs-surface`) and the Bernstein hull
  (`scx-algo/src/bernstein.rs`). Both exist.

### 2.6 Proposed shape (JUDGED)

```rust
pub fn remove_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Done<Removed>, LocalError>;
pub fn replace_faces(body: &Brep, with: &[(FaceId, Surface)], cx: &mut Cx<'_>) -> Result<Done<Replaced>, LocalError>;
pub fn move_faces(body: &Brep, faces: &[FaceId], by: Motion, cx: &mut Cx<'_>) -> Result<Done<Moved>, LocalError>;
pub fn delete_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Done<Healed>, LocalError>;
pub fn untrim(body: &Brep, face: FaceId, keep: Untrim, cx: &mut Cx<'_>) -> Result<Done<Untrimmed>, LocalError>;
pub fn extend_sheet(sheet: &Brep, edges: &[EdgeId], by: Length, how: Continuation, cx: &mut Cx<'_>) -> Result<Done<Extended>, LocalError>;
pub fn dome(body: &Brep, face: FaceId, height: Length, shape: DomeShape, cx: &mut Cx<'_>) -> Result<Done<Domed>, LocalError>;
pub fn draft_faces(body: &Brep, faces: &[FaceId], neutral: Plane, pull: Dir3, angle: Angle, cx: &mut Cx<'_>) -> Result<Done<Drafted>, LocalError>;

pub mod blend {   // one entry; LO6 builds it, 80's BL19 widens it (ruling B)
    pub fn identify(body: &Brep, face: FaceId, cx: &mut Cx<'_>) -> Result<Recognised<FilletChain>, LocalError>;  // a read
    pub fn remove(body: &Brep, chains: &[FilletChain], cx: &mut Cx<'_>) -> Result<Done<Healed>, LocalError>;
    pub enum Recognised<T> { Found(T), NotRecognised { why: NotAFillet } }   // R14: typed, never None
    pub struct FilletChain { faces: Vec<FaceId>, kinds: Vec<RoundKind>, closed: bool, how: Identified }
    pub enum RoundKind { Cylinder, Cone, Torus, Sphere }       // Sphere: a vertex round joining chains
    pub enum Identified { ByPredicate /* step 8 */, /* StoredDefinition, Certified: added by BL19 */ }
}

pub enum Motion { Translate(Vec3), Rotate { axis: Line3, by: Angle }, Offset(Length) }  // Offset calls scx_surface's offset (80 OF2a)
pub enum Untrim { Outer { holes: Holes }, Holes(Holes) }      // replaces outer: bool
pub enum Holes { All, Kept(Vec<LoopId>) }                      // ids, not places among inner loops
pub enum LocalError {
    Refused(LocalRefusal),     // GapDoesNotClose { faces }, ConePastApex { face }, SeamOpens { face },
                               // ClosesBand { faces }, NotStarShaped { face }, NotPlanar { face },
                               // TouchesBlend { faces }, HoleShared { face }, BreaksThrough { face, hole },
                               // AngleTooSteep { face, clear: Option<Angle> }, ConeCloses { face }
    Unsupported(LocalCause),   // NurbsOffset (until PK2), TangentMeet (until SM6b), NurbsPcurve (until FT5, FT6), ...
    Defect(LocalDefect),       // a stage's own exact postcondition failed, naming the stage (R11)
}
```

- **One core (R12).** `replace_faces` is the core. The other entries are thin instances of it:
  - `move_faces` computes the moved surfaces and calls it. A translation or rotation is a rigid
    map of the surface. An offset is `scx_surface`'s closed-form offset (80 OF2a, ruling C). NURBS
    offsets wait on PK2 (LO4n).
  - `delete_faces` asks it to close the gap with the neighbours' extensions;
  - `blend::remove` is `delete_faces` over a chain;
  - `draft_faces` computes each drafted surface (a plane stays a plane, a cone a cone) and calls it
    (LO11).
- **Neighbours.** The core extends each neighbour (LO1) and intersects it with the others in the
  gap. It orders the new edges about each new vertex by the geometry, and builds one Draft. It
  then runs BR11's heal on the touched faces. It does not run the result contract (R11, 04:106).
- **The gap predicate** (R5; written here so that LO5 starts from it). Let G be the set of faces
  removed or replaced, and N the faces sharing an edge with G. Extend every face of N (LO1). The
  gap **closes simply** when three things hold:
  1. Every boundary edge of G lies on exactly two members of N, or on one member of N and the
     moved face.
  2. The meets of the extended members of N, cut at the vertices where three or more meet, form a
     set of closed loops.
  3. Those loops bound exactly one cell of the arrangement of N's extended surfaces inside the
     gap's box, and that cell meets no face outside G ∪ N. Each test is an exact SSI or
     classification query on the input.

  The gap **closes through other faces** when (1) and (2) hold and the cell meets other faces. That
  case is built through BO12's merge and select (Q3). Otherwise the answer is
  `Refused(GapDoesNotClose { faces })`, naming the faces of N whose meets do not close.
- **The Boolean branch is the pin's patch method, made exact.** It builds faces from the extended
  surfaces and keeps the cells by membership in BO12's merge. That is the pin's
  `remove_feature_with_crossing_patches` (`feature_executive.rs:2960-2980`, `O/trim.rs:656`) with
  exact faces and no point classification. It is not a different design, and it costs a merge.
  05 records `boolean_all` as 5 to 600 times cheaper than `merge` today, so §7.2 counts how often
  the corpus takes the branch.
- **Change if.** If LO10's corpus count shows that the refusals outnumber what the pin's cascade
  heals on the same entries, the predicate is revisited before LO6 lands.
- **No reblend (ruling F).** Moving faces next to a blend is `Refused(TouchesBlend { faces })`.
  The remedy names two routes: remove the fillets first (LO6), or call `scx-offset`'s move with
  reblend (80's entry, translate and rotate). The pin's take-off, move and restore of features is
  step 10's job.
- **Fillets (ruling B).** `blend::identify` takes a face and returns the chain through it. It
  covers cylinder, cone and torus rounds tangent to both neighbours, and sphere vertex rounds that
  join chains. Each is proved by exact predicates and `bodyq`'s continuity. A ring is a chain whose
  ends meet.
  - Faces built by scx's own blends carry `Definition::Blend`, but that record is 80's BL1 (step
    9) and depends on 04 §6 (#13789). So step 8 does not read it. BL19 adds it to the same entry,
    together with BL4's certificate, and adds no second API.
  - This amends 04:112, which rewrites recognition "against stored blend definitions". Step 8
    covers the analytic subset by predicate, and the stored-definition route follows in step 9
    (§10 row 1).
- **Results.** `Done<C>` carries lineage: each kept face's id, each new edge's parents, and each
  removed face. Kept-face counts, which the step's "done when" judges, read from `changes`.
- **The dome** is ported nearly verbatim. Its star proof's subdivision limit becomes a fixed
  per-operation amount that yields `Unproven` with its bound (R6). The cap is joined by known
  topology (the outline's edges are shared), not sewn. `reverse` becomes
  `DomeShape::{Outward, Inward}`, with `Inward` `Unsupported` until built. The cap face is a NURBS
  face whose top edge collapses to a pole. MK15b (built) makes NURBS faces by uv box. LO9 checks
  that a pole edge is accepted, and adds it there if not.
- **Untrim** takes `&Brep` and builds one Draft with no copy (R11). The holes are named by loop id.
  - In the Draft the kept inner loops keep their edges and pcurves unchanged. Only the outer loop
    is replaced, by the natural domain's boundary. Its edges are iso lines, exact on every kind
    (MK15, MK15b).
  - So the pin's hole rebuild (`O/untrim.rs:113-119, :270-281`, needed only because it works on a
    mapped copy) is not ported. LO7 waits on nothing.
  - The nested `Result<Result<()>>` becomes one typed error.
- **Face draft** (LO11, moved here from `scx-taper` by ruling E). It sits beside the core it
  calls.
  - The pin's interval hinge proof is ported. A drafted plane is a plane and a drafted cone a cone,
    built in closed form. The control-point moves and `DraftDefinition` are not ported.
  - "Breaks through a hole" is decided by face-face intersection: the SSI of the new wall's surface
    with each hole face's surface, trimmed to both faces by exact pcurve containment. That is
    built for analytic pairs.
  - It is not BO14's `section`. That cuts by a whole unbounded plane only (05: curved cutting
    surfaces are `Unsupported`), and the question is whether two bounded faces meet.
  - Hole faces on NURBS wait on FT5 (LO11n).
  - `largest_clear_angle` becomes the refusal's remedy payload: a certified lower bound, or `None`
    (Q12).

## 3. `scx-mesh`

### 3.1 What the pin does (READ)

- **Size.** 7,662 kernel and ops lines (§0): reconstruction 4,562, reduction 2,738, ops 362. STL
  (~120 lines in `IO/lib.rs`) and 3MF (`IO/threemf.rs`, 2,098) live in the app.
- **Reconstruction** (`reconstruct`, `MR/mod.rs:115`):
  1. Take a tolerance in 1e-6..=1 (:121).
  2. Weld on a cell grid with `epsilon = (size.max(1)*1e-7).min(tolerance*0.01).max(1e-9)` (:208).
     The formula is repeated at `mod.rs:394`, `curves.rs:445` and `parts.rs:131`.
  3. Require each edge to be used twice with balanced direction (:156-163).
  4. Rank normal axes by area. The keys are normals ×1e7, rounded (:145-152).
  5. Try a straight extrusion on each of the top 16 (:166-173). The loops are fitted by lines and
     arcs: a Kåsa fit for partial arcs (:776-809); a full circle through 3 sampled points, then
     every point checked against `epsilon*3` (:699-720). The extrusion is built by
     `native::extrude` (:602).
  6. Otherwise decompose at shoulders (`parts.rs`): cut planes, halves capped by spade's CDT
     (`cap.rs:13`), recursion to depth 8 with up to 24 attempts, and pieces unioned by the 3-D
     Boolean (:270-275).
  7. Otherwise build a faceted body (`faceted.rs:46`): coplanar flood fill at `COPLANAR=1e-7`
     (:25), shells and cavities by winding number, and the exact polygonal volume.

  Only planes and circular cylinders are ever fitted (`native.rs:173-184`).
- **Acceptance.**
  - Straight extrusion: `|rebuilt - original| <= perimeter*height*tolerance + epsilon*size²`
    (`mod.rs:619`).
  - Parts: `size²*tolerance*4` (`parts.rs:283`).
  - Faceted: `original*1e-6 + COPLANAR*size²` (`faceted.rs:225`).
- **Reduction** (`K/mesh_reduce.rs`):
  - Garland-Heckbert area-weighted quadrics (`quadric.rs:4-5`), half-edge collapses ordered by
    `BinaryHeap` on the cost's f64 bits (:538-559).
  - Guards: protected boundaries, 30° creases, normal seams, a flip guard at 0.95 (:331), a star
    limit of 128 (:173), and a BVH with exact expansion predicates against new self-intersections
    (`collision.rs`).
  - "No sampled or certified geometric error bound is claimed" (:1-7).
- **Faceted volume** (`O/faceted.rs:32`): an exact polygonal sum. A curved face gives `Ok(None)`.
  The app swallows its `Err` and integrates instead (`A/body.rs:1718`, #18458).
- **STL** (`IO/lib.rs:2017-2090`) and **3MF** (`IO/threemf.rs`): readers, writers and a welder.
  The welder uses an eps grid, fold cancelling and up to 8 T-junction passes (:134-269).
- **Lessons recorded.** #18458; #17446 and #14548 (`IO/lib.rs:823`); 3MF #8139, #3858, #9449,
  #2089, #2127, #2999. No WR numbers appear.
- **Lineage.** The app hashes `FACE_ORDER_VERSION` and the kind as 0/1 into lineage
  (`crates/doc/src/lineage.rs:621-629`). scx's own lineage is `Changes`, so this is not ported.

### 3.2 Idiom hazards (READ)

- **Errors classified by text.**
  - `MR/native.rs:289-326` turns string-matched `SolidError` reasons into `None`, so the next
    method runs.
  - `native.rs:243-256` turns a `TopologyFailure` chain into `Ok(None)`.
  - `native.rs:45` turns an invalid profile into "not an extrusion".
- **Silent downgrades.**
  - `curves.rs:233-325`: `fitted` returns `original` in six branches, including at the 4M cap
    (:265).
  - `mod.rs:863-864`: the 4M cap gives a polygon.
  - `curves.rs:111, :128`: the caps give no hints.

  The result depends on the cap.
- **I/O swallows (app).**
  - `IO/threemf.rs:1049`: an XML error in the `_rels/.rels` scan ends the scan, and the root part
    stays the default `3D/3dmodel.model` (:1034). It is a swallow, but it does not return a partial
    model.
  - `IO/lib.rs:2036-2042, :2072-2074`: bad STL facets are dropped.
  - `IO/lib.rs:2051-2052`: a wrong header count is replaced.
  - `IO/lib.rs:1199`: `u32::try_from(n).unwrap_or(u32::MAX)` writes a wrong count.
  - `IO/lib.rs:1203`: `unwrap_or_default` normals.
  - About 37 swallows in `threemf.rs`.
- **Mode switch.** `k.fixes.linear_sweep_arc_is_cylinder` is toggled in `MR/tests.rs:801-810`.
  `healer_enabled:false` (`topology.rs:299`).
- **Out-params.**
  - `recover(.., attempts: &mut usize, models: &mut BTreeMap)` (`parts.rs:124-125`), called with
    `&mut 0` (:29-30);
  - `propose(.., &mut Vec<Replacement>)` (`K/mesh_reduce.rs:367`).
- **Bools and integer modes.**
  - `half(.., positive: bool)` (`parts.rs:351`);
  - `Cone::new_cylinder_bounded(.., false, false, false)` (`native.rs:173-184`);
  - `star(.., require_interior: bool)` (`K/mesh_reduce.rs:212`);
  - `Line::create_line_segment(3, ..)` (`faceted.rs:135`);
  - i32 `shell_type`, `loop_type` and `eu_type` (`topology.rs:175-272`).
- **Literals.**
  - `COPLANAR=1e-7`, `COINCIDENT=1e-9` and `ZONE=5e-7` in mm;
  - `epsilon*3`, `*5`, `*8`, `*10` and `size²*tolerance*4`;
  - `PI/6+1e-8`;
  - a sweep in `[0.04, TAU-0.01]`;
  - a determinant guard of 1e-10;
  - 0.95 and `0.8660254037844386`;
  - the magic `2^54`.
- **Sampled.** The full circle through 3 samples. Every acceptance by volume. Reduction with no
  bound.
- **Order.** The kernel uses `BTreeMap` throughout and no random numbers. `cap.rs`'s `HashMap` is
  for membership only. `threemf.rs`'s open-side list comes from `half.keys()` (~:187) before a
  sort, which a port must check.

### 3.3 Truths and tests (READ)

- **Truth.** In `MR/tests.rs` (29 tests, 110 asserts), the closed-form volumes:
  - `(1000-16π)·15` (:151, :238);
  - 6000 (:247) and 1000 (:304);
  - `(82²-1600)·3` (:366) and `(900-196)·3` (:371);
  - `(240-8π)·5` (:422, :810);
  - 896π (:511, :521);
  - 4000/3 (:636), 4000 (:681), 800 (:717), 1000/6 (:766), 44 (:856), 1000 (:939);
  - 1068π (:1026).

  Elsewhere:
  - Reduction's invariants: a planar grid keeps its area and boundary (:1002), an interior fan
    keeps its boundary (:1022), a tilted grid keeps its plane (:1063), and normal seams are kept
    (:1079, :1092).
  - `O/faceted.rs:173` checks an exact volume.
  - The STL round trip checks a true volume (`IO/lib.rs:2296`).
- **Pin output only.**
  - Face counts: 9, 6, 1606, 8, 7, 18, `33·8` (:236-855);
  - ring sizes (:191);
  - fit segment counts (:249, :251);
  - `face_list().len() < N` bounds;
  - the gently curved scan's count (`K/mesh_reduce.rs:1116`).

  A face count follows from the fit's choices, so scx re-derives each one from the recipe (a
  slotted plate has 9 faces by construction) or drops it.

### 3.4 Perf traps (READ)

- Every side vertex is tested against every boundary segment, O(V·S), capped at 32M
  (`mod.rs:549-564`).
- `certify_nesting` runs pairwise planar Booleans, O(L²) (:627-690).
- Refits on growing runs are O(n²) (`mod.rs:850-864`, `curves.rs:233-265`). `straight_corners`
  copies and retains, which is O(n²) (:752-771).
- `parts.rs` recomputes the axes and epsilon at every recursion level and unions B-reps at each.
- Reduction runs `Vec::position` on incident lists and recomputes the star for each candidate.
- The 3MF welder runs up to 8 passes, each rebuilding its half-edge map.

### 3.5 Geometry it needs

- **Planar regions, the prism over several regions (MK14, built) and planar Booleans (BO17,
  built).**
- **The n-ary union (BO11, built)** for shoulder parts.
- **A constrained Delaunay triangulation.** `scx-tess/src/cdt.rs` has `pub(crate) fn triangulate`
  (:111) and no public entry (READ). ME5 makes one entry public. The caps of a cut half must be
  triangles, because the halves recurse as meshes, so MK14's planar faces do not fit.
- **Exact 3-D orientation.** `scx-num/src/predicates.rs` has `orient2d`, `orient2d_exact` and
  `incircle` but no `orient3d` (READ). The pin's reduction already has `orient3` and
  `orient3_exact` on expansions, with tests (`K/mesh_reduce/collision.rs:470, :497`, tests at :799
  and :937). ME1 ports them next to `orient2d` and keeps the tests.
- **The box tree** (`scx-algo/src/box_tree.rs`) for reduction's guard and for the distance proof.
- **Mass** (`scx-mass`) for the faceted volume (ME3 puts `faceted_volume` there).
- **No external crates.** layers.txt allows only the standard library in libraries (READ: its
  `[external]` list is empty). That rules out spade. It also rules out a zip reader and an XML
  parser, so 3MF is deferred to its own crate (Q7, ruling G).

### 3.6 Proposed shape (JUDGED)

```rust
pub struct TriMesh { positions: Vec<Point3>, triangles: Vec<[VertexId; 3]> }   // checked on build
pub fn weld(soup: &[[Point3; 3]], how: Weld) -> Result<TriMesh, MeshError>;
pub enum Weld { Exact, Within(Length) }          // Exact: bit-equal positions; Within: a request, at least the resolution
pub fn reconstruct(mesh: &TriMesh, fit: Fit, cx: &mut Cx<'_>) -> Result<Made<Reconstructed>, MeshError>;
pub fn faceted(mesh: &TriMesh, cx: &mut Cx<'_>) -> Result<Made<FacetedFaces>, MeshError>;
pub fn reduce(mesh: &TriMesh, target: Target, report: Report, cx: &mut Cx<'_>) -> Result<Reduced, MeshError>;
pub mod stl { pub fn read(bytes: &[u8]) -> Result<Vec<[Point3; 3]>, StlError>; pub fn write(..) -> Result<Vec<u8>, StlError>; }
// scx_mass::faceted_volume(body: &Brep) -> Result<f64, MassError>   (ME3; Refused(NotFaceted { face }))

pub struct Fit { pub deviation: Length }        // R13: a request, at least the resolution
pub enum Form { Extrusion { axis: Vec3 }, Parts { pieces: usize }, Faceted }  // R14: which form won
pub struct Reconstructed { pub form: Form, pub faces: Vec<FaceSource>, pub proof: Proof }  // Proven within fit, or Unproven
pub enum Report { Nothing, Deviation }          // R8: a typed option, Nothing by default
pub struct Reduced { pub mesh: TriMesh, pub deviation: Option<Length>, pub reached: usize }  // only a certified upper bound (ruling J)
pub enum MeshError {
    Refused(MeshRefusal),     // NonManifoldEdge { a, b }, OpenEdge { a, b }, Winding { triangle },
                              // DeviationBelowResolution, WeldBelowResolution, ClusterTooWide { vertex },
                              // TooManyTriangles, BadFacet { index }
    Unsupported(MeshCause),
    Defect(MeshDefect),
}
```

- **Weld.** `Weld::Exact` joins only bit-equal positions. That is the default, and it is
  order-independent by construction.
  - `Weld::Within(d)` is a request like `Fit`, and is refused below the resolution. It is defined
    as a union-find over all vertex pairs within `d`, with the pairs found by the box tree. A
    cluster whose diameter exceeds `2d` is refused by name (`ClusterTooWide`). The result does not
    depend on order or on grid cells.
  - The pin welds at `(size*1e-7).min(tol*0.01).max(1e-9)` (`MR/mod.rs:208`, repeated at :394,
    `curves.rs:445` and `parts.rs:131`). Files from other writers often need more than the
    resolution. Welding only at the resolution would refuse them as `OpenEdge`, so the caller
    states the distance.
  - The 3MF welder's fold cancelling and T-junction passes (`IO/threemf.rs:134-269`) are not
    ported in step 8. A T-junction is `Refused(OpenEdge)` with its vertices.
- **Recognition (R14).** `reconstruct` tries the forms in a stated order: extrusion, then parts,
  then faceted. Each form is a decidable predicate with a proof. "Not this form" is a typed
  `NotRecognised { why }` that moves on. Any error stops the operation; no string is matched.
- **Acceptance (R13).** Every form is accepted by the two-sided proof of R13.
  - The vertex-to-body side is a closed-form distance per vertex: point to line, arc, plane or
    cylinder.
  - The face-to-mesh side is the certified branch and bound over the box tree, with its own count
    in §7.2.
  - When the proof is not completed within the budget, the result is `Unproven` and states no
    deviation.
  - The volume test is dropped. The face count follows from the form, so a slotted plate is 9
    faces by construction.
- **Caps (R6) and complexity.** The caps become budget, and the quadratic loops behind them are
  replaced:
  - The side-vertex-to-segment tests (`MR/mod.rs:549-564`, O(V·S)) find their candidate pairs by
    the box tree.
  - Nesting candidates (`certify_nesting`, O(L²)) are found by loop boxes in the box tree before
    any planar Boolean.
  - The pin's caps that downgrade are not ported. When the budget runs out the operation stops
    with `Stop::Exhausted`; it never takes a cheaper form.
  - The fixed per-operation limits are ported as fixed (01 §5.2): parts depth and attempts, and
    `MAX_TRIANGLES = 50,000` (`MR/mod.rs:73`) as the stated refusal `TooManyTriangles`. It stays
    a refusal and does not become a budget, because it bounds the parts recursion.
- **Faceted.** Built exactly from the mesh's own vertices.
  - A triangle joins a face when its vertices lie within coincidence of **the face's one plane**,
    taken from the seed triangle and kept fixed. Neighbours are not compared pairwise, so a fine
    tessellation of a gentle curve cannot drift into one "planar" face.
  - Each vertex kept on a plane it misses records that distance as its measured accuracy, and so
    do its edges (04 §1, 11-26).
  - Cavities are assigned by exact winding (`orient3d`).
- **Reduction.** It keeps the pin's quadrics and guards, and moves the cancel closure to `Stop`.
  - With `Report::Deviation` it reports a certified upper bound: both one-sided Hausdorff
    distances between the input and the result, by branch and bound over the box tree.
  - It never reports the distance from removed vertices to the result. That is a lower bound
    (ruling J). With `Report::Nothing`, or when the bound is not reached within budget, `deviation`
    is `None`. §7.2 counts the cost (Q11).
- **STL** reads and writes with typed refusals for each bad facet and for a wrong count. Widening
  from f32 to f64 is exact. The binary writer refuses more than `u32::MAX` triangles.
- **3MF** is not in step 8 (ruling G, Q7).

## 4. `scx-sheetmetal`

### 4.1 What the pin does (READ)

- **Size.** `D/` and `K/develop.rs` are 10,457 lines. About 7,170 are non-test, and `layout.rs`
  alone is 2,940 of those. `O/develop.rs` (649) wraps the kernel thinly. Around it sit the record
  twin (520), the record converter (622), the kernel-api trait (382) and the app routes (830).
- **What a sheet is.**
  - The kernel does not recognise a body as sheet metal. The app builds a `Sheet { thickness,
    k_factor, panels, joints, corners, cuts }`, in `crates/doc/src/sheet_surface_convert.rs`
    (4,968) and `midsurface.rs` (2,641).
  - Each panel has a surface (`Plane`, `Cylinder { radius, material_inward }` or `Cone {
    half_angle, material_inward }`) and a region in that surface's parameters. Free-form panels
    cannot be expressed.
  - Joints are `Bend`, `Seam` or `Rip`.
- **Develop** (`D/layout.rs:124`):
  1. Lay the panels out by a BFS over bends and seams (`lay_out`, :407-456). The root is the panel
     with the most material (:393-402). Pieces with anchors go first and the others left to right.
  2. Bend allowance is `θ(R + K·T)` and setback per datum (`sheet.rs:346-366`). The anchor offset
     is the allowance less twice the setback (`layout.rs:101-109`).
  3. Charts (`chart.rs:39-131`):
     - a plane is unchanged;
     - a cylinder rolls affinely, and its arcs become exact conics;
     - a cone goes polar. Its rulings and circles map exactly; any other line becomes an
       Archimedean spiral, followed by Hermite cubics within `CHORD_TOL=1e-4` with the bound
       `h⁴/384·|c⁗|`. Any other curve on a cone becomes chords.
  4. Bend zones are carried by a `BendMap` with proved derivative bounds (:2096-2180). Outline zone
     ends are followed by proved Hermite pieces.
  5. Torn ends: breaks by 64 samples and 60 bisections, then a spline tried on 1..=16 spans and
     accepted at 65 samples (:2011-2082, :2618-2651).
  6. Rips: an exact offset on a plane with an even cut. Otherwise points are offset in the surface
     metric and passed through `curve_through`, a clamped cubic spline with no check (:718-804,
     :1676).
  7. Crossings: line/line in closed form, line/curve by Bernstein roots, curve/curve by hull
     subdivision, each with 20 Newton steps (:1323-1644).
  8. A closed ring of bends is reported in `Development.loops` as a mismatch, not refused
     (`flat.rs:91-102`).
- **Fold** (`D/fold.rs`): a BFS from the roots. `Bent::point`, `wrapped` and `unwrapped` are
  inverses (:104-158). The metric and tangent are in closed form (:477-511).
- **Hermite** (`D/hermite.rs`, SolidCraft #9245):
  - It proves cubic following of a curve carried by a map. The curve's derivatives are bounded to
    the fourth and combined with the map's by Faà di Bruno.
  - The remainder is `h⁴/384·f⁗·(1+64ε)`. Steps are halved on an explicit stack, up to `1<<14`
    pieces.
- **Beads** (`D/bead.rs`): a trapezoid with fillets on one planar panel, described as 26 faces of
  extruded and planar surfaces for the app to build. Creases are traced by cubic chains checked at
  3 samples per piece, up to 512 pieces (:644-704).
- **Contour** (`D/contour.rs`, #6790) offsets lines and arcs exactly, with closed-form corner meets
  and typed refusals.
- **Rule limits.** `MAX_PANELS=10,000` and `MAX_JOINTS=20,000` refuse ("never a truncation",
  `refusal.rs:27-28`).

### 4.2 Idiom hazards (READ)

- **Fixed roll K.** `ROLL_K = 0.5` (`D/chart.rs:35`) develops every roll and cone at mid-thickness,
  not at the sheet's `k_factor`. The rationale is DIN 6935, at :29-34. It is a design decision
  hidden in a constant (Q9).
- **Sampled acceptance.**
  - The torn-end spline (65 samples, in a span retry 1..=16, `layout.rs:2623`) and the torn-end
    breaks (64 samples).
  - Bead creases (3 samples per piece) with a loosened band: accepted silently anywhere between
    `CREASE_TOL=1e-7` and `CREASE_REFUSED=1e-4` (`bead.rs:680-695`).
  - `closest_param` (64 samples plus Newton, `seg.rs:340-401`).
  - `curve_through` (no check).
  - Chords on cones.
- **Wrong answers in place of refusals.**
  - `panel_across` returns 0.0 for curved panels, "not measured yet" (`layout.rs:2907-2911`).
  - `outline_end` returns a straight line when there is no `BendMap` or the carry is off
    (:2206-2217). `torn` returns straight when `normal.x ≈ 0` (:2026-2028).
  - `corner_cut` returning `None` drops a relief silently (:2715-2716, `filter_map` at :365-369).
- **Caps that truncate.** The roots and span crossings return midpoints at `ROOT_HALVINGS=60`,
  `ROOT_PIECES=4096` and `CROSSING_PAIRS=4096` (:1557-1559, :1629).
- **Fallback chain.** `join` tries a crossing, then carrying a forward, then carrying b back, then
  both, then a step line (:1195-1287).
- **Swallows.** 45 in non-test code:
  - `followed.get(j).copied().unwrap_or(false)` (:310);
  - `checked_rem(..).unwrap_or(0)` (:1063, :1075);
  - `unwrap_or(Vec2::ZERO)` in `clamped_rates` (:2668-2692);
  - `fold.rs:205, :229`, `unwrap_or(0.0)`.
- **Out-params.** `lay_out(&mut placements, &mut followed)` (:407); `add_zone(out: &mut
  Development)` (:1714); `seg(.., out: &mut Vec<Seg2>)` (`chart.rs:177`).
- **Bools.**
  - `join(.., twice: bool)` (:1195);
  - `carried(.., on_b: bool, ..)` (:2302);
  - `offset_contour(.., flip: bool, ..)`;
  - `mirror: bool` (`bead.rs:491`);
  - the fields `toward_material` and `material_inward`.
- **Bare indices.** Panels and joints are `usize`. `unrelieved` is an unnamed `(usize, usize,
  f64)` (`flat.rs:38`). `crossings` returns `(usize, f64, usize, f64, Vec2)` (`O/develop.rs:70`).
- **Literals.** 83 below 1e-2 in non-test code. Some are named (`layout.rs:27-43, :952-979`). Some
  are unnamed: `1e-12`, `1e-15`, `1e-13`, `1e-300` (:1333), a probe of `1e-4` (:2376), and factors
  such as `RIP_TOL·10` (:1092).
- **No String errors in the kernel and no globals** (READ). The String errors are at the app edge
  (`sheet_surface_convert.rs:2419`, `e.to_string()`). `develop(..).ok()?` and `fold(..).ok()?` are
  swallowed in the app (`sheet_surface_features.rs:3229-3230`).

### 4.3 Truths and tests (READ)

- **Truth.** `D/tests.rs` (36 tests) is headed "graded against closed forms: bend deductions,
  neutral lengths, sectors, folds and their inverses" (:1-2). By name these grade against truth:
  - an L bracket's bend deduction (:184) and its fold square (:788);
  - a hem's tangent anchors (:266);
  - a roll through its neutral surface (:570);
  - a cone to a sector at neutral radii (:617);
  - a hole in a roll as an exact ellipse (:712);
  - a ring of bends closing in space (:971);
  - a corner relief centred at the bends' crossing (:1110);
  - a rip along a known arc (:1371);
  - the folded-to-flat round trip (:1454).

  In the module files:
  - `fold.rs:533` (the metric's closed form);
  - `hermite.rs:475, :554`;
  - `chart.rs:355` (a line across a cone to its spiral);
  - `layout.rs:3087, :3122` (crossings);
  - refusal tests (`tests.rs:397-1824`, `chart.rs:387`, `bead_tests.rs:246`);
  - beads: footprint (`bead_tests.rs:73`) and flank angle (:383).
- **Property or pin output.**
  - `slit.rs:121` ("as the application cut it");
  - `O/develop.rs:574` (the ops slit equals the kernel's, a self-comparison);
  - by name, the torn-end, rip and free-end layout tests (:293-1765);
  - the bead's 26 faces (:104).
- **No truth test for the sampled paths:** `curve_through`'s accuracy, the crease band and the
  midpoint caps (READ, by absence). SH4 and SH6 add them.

### 4.4 Perf traps (READ)

- `crossings` is all pairs, O(n·m), plus a duplicate scan per hit (:1325-1343).
- `cut_by_rips` runs `closest_param` (64 samples plus Newton) for every segment.
- The torn-end spline evaluates up to 16 × 65 points, after 64 × 60.
- `most_material` recomputes areas in its loops, O(P²) (:220, :237). `corner_cut` scans the zones
  linearly (:2704).

### 4.5 Geometry it needs

- **Planes, cylinders and cones** with closed-form charts, metric and tangent (in the crate). Rigid
  motions in 2-D and 3-D (`scx-num`).
- **2-D curves.** Lines, arcs, conics, cubics and Béziers, with lengths, splits, closest points,
  areas and orientation. `scx-planar`'s `Segment` has `Line`, `Arc` and `Circle` only (READ,
  `segment.rs:14-39`). The other kinds are the crate's own until a second caller needs them in
  `scx-planar` (Q10).
- **Bernstein roots** (`scx-algo/src/bernstein.rs`) and Krawczyk (`krawczyk.rs`) for crossings and
  torn-end breaks. Both exist.
- **No Booleans, SSI, stitching or NURBS surfaces.** The caller joins the flat pieces with planar
  Booleans (`K/develop.rs:19-20`), which is BO17, built. Everything can start now.
- **So the crate depends on `scx-planar` and `scx-algo` only** (and `scx-num` through them).
  - It does not depend on `scx-make`: nothing in SH1-SH7 calls it.
  - By 01's longest-path rule that puts `scx-sheetmetal` at layer 4, beside `scx-sketch` and
    `scx-teeth`. Users of develop then do not pull in the Boolean (ruling E).

### 4.6 Proposed shape (JUDGED)

```rust
pub struct Sheet { thickness: Length, rule: BendRule, roll: RollNeutral, panels: Vec<Panel>, joints: Vec<Joint>, .. }
pub struct PanelId(u32); pub struct JointId(u32);                   // no bare usize
pub enum Material { Inside, Outside }                                // replaces material_inward: bool
pub struct RollNeutral { pub k: f64 }                                // Q9: default 0.5, stated, not hidden
pub fn develop(sheet: &Sheet, anchors: &[(PanelId, Rigid2)], cx: &mut Cx<'_>) -> Result<Development, SheetError>;
pub fn fold(sheet: &Sheet, dev: &Development, roots: &[Rigid3]) -> Result<Fold, SheetError>;
pub fn crossings(a: &[Seg2], b: &[Seg2], cx: &mut Cx<'_>) -> Result<Vec<Crossing>, SheetError>;  // named fields
pub fn offset_contour(segs: &[Seg2], by: Offset, side: Side, ..) -> Result<Vec<Seg2>, ContourRefusal>;
pub enum SheetError { Refused(Refusal), Unsupported(SheetCause), Defect(SheetDefect) }   // the pin's Refusal, kept
```

- **Refusals.** The pin's typed refusals are kept as they are (R15). `Refusal` stays `Copy`, and
  the user-facing words stay in the app.
- **Proofs instead of samples.** Every carried or followed curve goes through the Hermite proof:
  the torn-end ends, rips off planes (`curve_through`), bead creases, and any curve on a cone. Each
  is `Proven` with its bound, or `Unproven` with the bound reached within the fixed per-operation
  piece limit (R6, R10).
  - The span retry and the crease band are not ported.
  - Torn-end breaks are found by Krawczyk on the zone-end function, not by 64 samples.
- **Choice before building.** `join` picks its case by a predicate on the two ends: they cross;
  one reaches the other; neither reaches. Each case is built exactly, and none is a fallback for
  another (R5).
- **Caps (R6) and complexity.** Crossing candidates are found by `scx-algo`'s box tree over the
  segments' boxes, as `scx-planar` does. They are not all pairs (`layout.rs:1325-1343`, O(n·m) with
  `MAX_PANELS = 10,000`).
  - `most_material` computes each panel's area once (the pin recomputes it in its loops, O(P²),
    :220, :237).
  - `corner_cut` finds zones by the box tree.
  - Crossing caps charge `Budget`. At the fixed limit the answer is `Unproven` with the interval
    that remains, never a midpoint.
- **No wrong answers.** `panel_across` on a curved panel is `Unsupported(CurvedAcross)` until
  measured. A relief that cannot be cut is a refusal naming the corner, never a dropped relief.
- **Out-params.** They become return values: `Development` is built by value, and `chart` returns
  its segments.
- **Fold.** `fold` keeps its placements answer. Building the folded solid from a development is a
  `scx-make` composition (planar panels as prisms, bends as cylinder walls). It is outside step 8's
  scope until the app asks for it in the kernel (Q8). When it is wanted, it lives in a crate above
  `scx-make` (an ops-side composition, or a later row), so that `scx-sheetmetal` stays at layer 4.

## 5. `scx-taper`

### 5.1 What the pin does (READ)

- **Size.** 5,726 lines in four files, 4,664 of them non-test. `local_operation.rs` is a dependency
  (§2), not taper code. 01's 773-line figure counted only part of `draft.rs`.
- **Two capabilities share the name:**
  - **Face draft** moves existing faces of a body by an angle about a neutral plane
    (`O/offset.rs:723`, `draft(body, order, faces, neutral_origin, neutral_normal, pull, angle)`).
  - **Tapered extrusion** builds a new body with drafted walls (`O/sweep.rs:817`, `extrude(..,
    draft, corner, cap: bool)`).

  They share a name and nothing else. By ruling E the face draft is ported into `scx-local` (LO11,
  §2.6), beside the core it calls, and `scx-taper` is the tapered extrusion only. This section
  still reads both, because the pin keeps them together.
- **Face draft on planes** (`K/offset/draft.rs:317-373`; #2485, #2488):
  - The face turns about the hinge where its plane meets the neutral plane, with direction `n×N`.
  - The angle comes from Rodrigues with `sin φ = sin θ / sin α`.
  - The hinge's conditioning and its lean side are proved in rounded intervals (`HINGE_CONDITION =
    1/1048576`, :98).
  - The header says the old hinge (the face's internal point, axis `n×pull`) is wrong for an
    oblique pull (:1-56). smlib still uses the old hinge (`SL/core/offset.rs:458-480`).
- **Face draft on cones and cylinders** (:380-670): NURBS control points are moved radially, with
  `R(h) = R0 + h·tan(atan t − sθ)`. The pin or hole sense comes from `net_sense` (:416). The result
  is certified again with `lies_on`. A pin narrows and a hole widens (test :1441).
- **The face rebuild goes through `local_operation`** (§2.1). `drafted_through` checks 17 points per
  edge for holes broken out by the new wall (#19686, :1087-1125). `largest_clear_angle` names the
  largest angle that would work, computed in plain doubles (#20767, :928, doc :920).
- **Tapered extrusion** (`PC/p2/taper.rs:494-625`; WR-662, UB-112, #2756, WR-521, #22149):
  1. Offset the planar composite by `height·tan(angle)`.
  2. Make a ruled surface from each offset curve to its generator (`PC/p3/ruled.rs:69`).
  3. Stitch the faces and add caps.
  4. Refuse corners whose walls cross before the full height (`walls_meet`, #18452, 100 halvings).
- **Exact walls** (`curvature_keeping_walls`, `taper_walls.rs:2218`; WR-722, #16639, #17265,
  WR-571): plane and cone walls, conic seams and rational quartic pcurves. Closing events (apex or
  ridge) are found by 64 section steps and 100 halvings (:1577-1580). A circle past its centre
  builds the cone to its apex (:2265, #22149).
- **Fallback** (`surface_intersection_method`, :741): untrimmed offsets, `piecewise_merge`, delete
  the extraneous faces, union. The face count grows quadratically (#2756).

### 5.2 Idiom hazards (READ)

- **The angle's sign is kept, but its range is two rules.** `PC/p2/taper.rs:358-362` picks the
  offset side from `draft_angle_deg < 0.0`, and the doc at :180-183 says "only the sign picks the
  side (positive inward, negative outward)". The `abs` at :365 only makes the distance positive.
  (Corrected 11-29: this note said the sign is dropped. It is not.)
  - The real defects are two. First, 90° to 180° is not the outward taper, as the doc itself
    records (`DOC-5`). Second, the limit is stated twice: ops' `DRAFT_LIMIT = PI/2 − 1e-6` and the
    app's `FRAC_PI_2 − 1e-3`.
  - The angle crosses three unit changes: radians in ops, degrees at `O/sweep.rs:148`, and radians
    again in the kernel.
- **Swallows.**
  - `draft.rs:946`, `Err(_) => return Ok(None)`;
  - `draft.rs:555`, any status error becomes `ConeCloses`;
  - `taper.rs:573, :790`, `Err(_) => {}`;
  - `taper.rs:634, :656`, cap failures `_ => {}`;
  - `taper_walls.rs:877-881`, `.ok()`;
  - `taper_walls.rs:980`, "GetEnds' status is ignored";
  - `O/offset.rs:771`, `drafted_through(..).ok().flatten()`;
  - `local_operation.rs:1550, :1736, :1756, :1858`.
- **Out-params.**
  - `create_taper_extrude(.., normal: &mut Vec3)` (`taper.rs:201`);
  - `ruled_surface_from_offset(.., generators: &mut [BSplineCurve], unmarried: &mut [bool],
    missing_faces: &mut bool, offset_curve: &mut BSplineCurve)` (`ruled.rs:69`).
- **Integer modes and bools.**
  - `end_caps: i32` with modes 0-3 (`taper.rs:186-201`);
  - `cap_ends: i32`, `corner_type: bool`, `fillet_corner: bool` (`K/sweep/api_brep.rs`);
  - `cap: bool` (`O/sweep.rs:817`);
  - `outward: bool` (`draft.rs:580, :678`);
  - `sense` and `lean` as f64 holding ±1 (:380).
- **A unit bug.** `ruled.rs:230` compares a squared distance with a linear tolerance:
  `(*p-*q).length_squared() < tol`.
- **Literals.**
  - `approx_tol = 0.001·tol` and `same_point_tol = 10·approx` (`taper.rs:300-301`);
  - a Z snap at 0.98 (:321);
  - `0.05*(hi-lo)+1e-3` (`taper_walls.rs:2020`);
  - ops' `DRAFT_LIMIT = PI/2 − 1e-6` against the app's `FRAC_PI_2 − 1e-3` (two limits for one
    rule).
- **Sampled.** 17 points per edge (`draft.rs:1087`) and 64 section steps (`taper_walls.rs:1577`). A
  wall that closes and reopens between two steps is missed.
- **Duplicated layers.** The smlib plane tilt, the app's corner preview (`A/draft_corners.rs`),
  smlib's sweep bypassing ops (`SL/core/sweep.rs:286`), and the app building the foot itself
  (`A/smlib_sweeps.rs:761-809`).
- **A mesh deciding a model operation.** `faces_under` picks faces from mesh triangles
  (`A/offset_backend.rs:302`).
- **A panic boundary.** `catch_unwind` in `local_operation` (:597, :613).

### 5.3 Truths and tests (READ)

- **Truth.**
  - All 19 `draft.rs` tests (:1299-1882) compare against closed-form planes and cones and check
    that certifying again gives 0.
  - `T/taper_profile_line_keeps_its_nurb.rs` checks the frustum's closed form (:80, :85).
  - `T/fork_3ae7bfa_drafted_cone_wall.rs` checks closed-form volumes (:125-529).
  - `T/issue_1449_taper_corner_rules.rs` checks a triangle's apex at the incentre with volume 2
    (:215-216), a ridge volume (:240), a quarter disc (:322) and a rectangle (:340).
- **Pin output.** `assert_rel(v, 6555.9139, 1e-7)` (`issue_1449:396`, `issue_479:42`), face counts
  14 and 5, and the goldens units. TA2 derives 6555.9139 from the profile's closed form, or drops
  it.
- **Mixed.** `hang_taper_extrude_past_centre.rs` (11, one ignored at ~100 s), `wr_571`, `issue_1776`,
  `wr_645`, `issue_968`, `issue_2878` and ops `sweep.rs`.

### 5.4 Perf traps (READ)

- `walls_meet` bisects 100 times and recomputes the whole composite offset at each step
  (`taper.rs:701-714`).
- 64 section steps × 100 halvings per wall per event (`taper_walls.rs:1523-1766`).
- The fallback's face deletions grow quadratically (#2756).
- The face draft rebuilds every face through the extended offset on a clone and checks standing
  twice. `largest_clear_angle` loops over every face and vertex. `drafted_through` classifies 17
  points per edge.

### 5.5 Geometry it needs

- **An exact planar offset of line and arc regions with events** (TA1, new). `scx-planar` has no
  offset (READ). Events have closed forms:
  - a line's offset moves linearly with height;
  - an arc's radius reaches zero at `h = r / tan θ`;
  - line-line, line-arc and arc-arc events are linear or quadratic in `h`.

  The closing heights are therefore roots of known polynomials, not samples.
- **Seams between walls.** Adjacent drafted walls meet in a line (plane and plane) or in a conic
  (plane and cone, at a line-arc corner; cone and cone, at an arc-arc corner).
  - The 3-D seam is the SSI's analytic section: `scx-ssi/src/analytic/section.rs:285` gives plane
    ∩ cone as an ellipse, parabola or hyperbola (built). Cone ∩ cone on a shared axis direction,
    which drafted coaxial arcs give, is a circle or a line pair.
  - Its pcurves are `OnChart` on the cone's chart (`scx-curve/src/chart.rs:220`, the `Cone`
    kind), built through `scx-surface`'s `pcurve_of`. The pin uses rational quartic pcurves here
    (`taper_walls.rs`); `OnChart` is exact and needs no fit.
  - MK5 is **not** the source. Its mitres are for the corners of a sweep path between two lines,
    and "corners next to arcs" are `Unsupported` (05; `scx-make/src/sweep/walls.rs:21-26`).
  - Two cone walls of different axes, from arcs that are not coaxial, need a general analytic pair.
    If the SSI's analytic slice does not cover it, TA2 refuses it as `Unsupported(ConeConeSeam)`
    and names the corner.
- **Caps:** MK14, built.
- **For general curves**, the drafted wall `S(t, z) = C(t) + z·(k + tan θ · n(t))` needs the
  planar offset of a curve as a procedural kind. That waits on PK2 (or its curve twin), and the
  pcurves on FT5.
- **For the face draft** (now LO11 in `scx-local`): LO3's face replacement, rounded intervals
  (`scx-num`), and face-face intersection for "the new wall breaks through a hole" (§2.6). It is
  not BO14, which sections by a plane only.

### 5.6 Proposed shape (JUDGED)

```rust
pub fn extrude(region: &Region, frame: &Frame, span: Span, taper: Taper, doc: &Document) -> Result<Made<TaperFaces>, TaperError>;

pub struct Taper { pub angle: Angle, pub corner: Corner }   // signed as in the pin: positive leans inward (narrows), negative outward
pub enum Corner { Extend, Round }                            // replaces corner_type/fillet_corner bools
pub enum TaperError {
    Refused(TaperRefusal),   // WallsMeet { at: Length, between: (EdgeId, EdgeId) }, AngleOutOfRange, ClosesWall { face }
    Unsupported(TaperCause), // GeneralCurve (until PK2, FT5), ConeConeSeam { corner } (if the SSI slice lacks the pair)
    Defect(TaperDefect),
}
// The face draft is scx_local::draft_faces (LO11, ruling E).
```

- **Angle and ends.**
  - The angle is a signed `num::Angle` end to end, with degrees only at the ops edge. The pin's
    sign convention is kept (positive inward), so there is no by-design difference for the
    difftest here.
  - The range is one rule, `|angle| < 90°`, refused outside as `AngleOutOfRange`. That removes
    `DOC-5` and the two limits.
  - The ends are the existing `Span` (MK3). There is no `end_caps` mode and no `cap` bool: a sheet
    of walls is a separate `walls` entry when a caller asks for one.
- **Tapered extrusion of line and arc profiles.**
  - The walls are planes and cones built directly (R4).
  - The seams are the SSI's analytic sections with `OnChart` pcurves (§5.5), not MK5.
  - The closing events come from TA1's closed-form roots (no section steps).
  - A wall closing past its apex is a cone to its apex, as #22149 does.
  - Walls that meet before the full height are `Refused(WallsMeet { at })`, with the exact height.
  - There is no fallback method (R2).
- **Corner rule.** TA1's corner rule is the single source. The app's preview calls it rather than
  copying it.

## 6. Task table

Model: Opus where a correctness argument is the work (a proof, a certificate, an exact event solve,
a core others build on). Sonnet where the work is porting tests, mapping or plumbing. "Edges" names
each new direct Cargo dependency. Every edge is in §6.2's table, which LY3, the 04 row and 01 use
verbatim. Rows that need unbuilt step-5 work are split into an analytic-now row and a NURBS-later
row (suffix `n`) that names what it waits on (ruling I). TA4 is retired: the face draft is LO11 in
`scx-local` (ruling E).

| Id | Crate | Work | Needs | Edges | Model |
|---|---|---|---|---|---|
| LY3 | layers | layers.txt: `scx-sheetmetal` after `scx-planar`; `scx-local`, `scx-mesh`, `scx-taper` after `scx-repair` (no order among the three). Checks that 01's rows and edge paragraph (amended in this note's branch) match §6.2. 80's layers task is LY4 (ruling A) | — | none (layers.txt only) | Sonnet |
| LO1 | surface | `extend`: an analytic surface's face domain widened (exact); a procedural kind carries its definition; a B-spline surface continued by its end spans' own polynomial pieces (exact, no fit); `Continuity` is reported, not requested | — | — | Sonnet |
| LO2 | local | `remove_faces`: faces removed with the gap left open, over `Draft::remove_face`; a solid becomes a sheet; `Done` names the open edges; port `A/surfaces.rs:2355` | LY3 | local → brep | Sonnet |
| LO3 | local | `replace_faces`, the core (R11, R12), **analytic faces**: neighbours extended (LO1), new edges and vertices from the SSI's analytic slice, `OnChart` pcurves, ordered by geometry, one Draft, BR11's heal on touched faces; each stage's own postcondition as `Defect`; no result-contract call (04:106); refusals `ConePastApex`, `SeamOpens`, `ClosesBand`, `GapDoesNotClose`; no rollback, no `catch_unwind`, no editing flag; NURBS or tangent neighbours `Unsupported` by name | LO1 | local → ssi, surface, curve | Opus |
| LO3n | local | LO3 on NURBS neighbours and tangent meets | LO3; FT5, FT6 (pcurve fitter on NURBS); SM6b (tangent meets) | — | Opus |
| LO4 | local | `move_faces` by `Motion` over LO3 on analytic faces: rigid motions of the surface; `Offset` by `scx_surface`'s closed-form offset (80 OF2a, ruling C); faces next to a blend refused (`TouchesBlend`, remedy names 80's move with reblend); port `local_operation.rs:4017, :4042` volumes | LO3; OF2a for `Offset` | — | Sonnet |
| LO4n | local | `Motion::Offset` on NURBS faces | LO4, LO3n; PK2 | — | Sonnet |
| LO5 | local | `delete_faces` with heal over LO3: the gap predicate of §2.6 decides the branch; ring grooves, round junctions and planar neighbours are instances; the through-other-faces branch is the pin's patch method made exact, through BO12's merge and select (Q3); counts per §7.2; "change if" per §2.6 | LO3, BO12 (built) | local → boolean | Opus |
| LO6 | local | `blend::identify` and `blend::remove` (the one entry, ruling B): chains of cylinder, cone and torus rounds and sphere vertex rounds, tangent to both neighbours by exact predicates and `bodyq` continuity; `Recognised::NotRecognised { why }`, never `None`; rings as chains whose ends meet; `remove` = LO5 over the chains; the first truth tests of fillet removal (§7.1). Stored definitions and BL4 are added to this entry by 80's BL19 | LO5 | local → bodyq | Opus |
| LO7 | local | `untrim` with `Untrim` and `Holes` by loop id; one Draft, no copy; kept holes keep their edges and pcurves, the outer loop replaced by the natural domain's iso boundary (analytic and NURBS); port `O/untrim/tests.rs` truths | LY3 | local → make (MK15, MK15b) | Sonnet |
| LO8 | local | `extend_sheet` with `Continuation` for **line and arc edges**: plane trims grown exactly, neighbours along their end tangents, surfaces through LO1, sides through LO3; picks by id; port `trim_extend.rs:847-848` and the `extend_*` tests asserting geometry | LO1, LO3 | — | Opus |
| LO8n | local | `extend_sheet` on spline edges | LO8; PK2, FT5 | — | Opus |
| LO9 | local | `dome`: `dome.rs` ported nearly verbatim (exact rational cap, star proof with a fixed limit and `Unproven`), joined by known topology; `DomeShape`; the cap face through MK15b, with its pole edge checked; port `O/dome_tests.rs` | LY3 | local → nurbs-surface | Sonnet |
| LO10 | local, difftest | Classify the unclassified local tests (§2.3); the local family in difftest by outcome: volumes, kept-face counts from `changes`, the result contract applied by the test; the ops draft cases (`O/offset/tests.rs:2606-3181`) as outcome checks once LO11 lands; LO5's refusal count against the pin's heals; run twice and compared by bits | LO2 (grows with each row) | — | Sonnet |
| LO11 | local | `draft_faces` (was TA4), **analytic faces**: the pin's interval hinge proof ported, drafted planes and cones in closed form, rebuilt through LO3; break-through by face-face intersection (SSI analytic pair, trimmed by exact containment on both faces), not BO14; `AngleTooSteep` with `largest_clear_angle` as a certified lower bound or `None` (Q12); port the 19 `draft.rs` tests | LO3 | — | Opus |
| LO11n | local | LO11 with NURBS neighbours or NURBS hole faces | LO11, LO3n; FT5 | — | Opus |
| LO12 | local | `delete_faces`: a gap whose neighbours lie on one plane, cylinder or cone closes by merging them into one face, as the pin does (PR6: 12 of 13 differs, now `GapDoesNotClose:NoMeet`); trace the NoMeet cause first | LO3 | — | Opus |
| LO13 | local | `delete_faces`: a void or face touching the healing face at one point is refused by name (`PatchIntersectsFace`); also the 3 PR6 `MeetsOtherFaces` rows answered unsupported | LO12 | — | Sonnet |
| LO14 | local | `delete_faces` across spherical corners and rounded outlines (PR6: 9 unsupported rows answering `Junction`, `Surface`, `MixedLoops` or `NeighbourCount`) | LO12 | — | Opus |
| ME1 | mesh, num | `TriMesh`, `weld` with `Weld::{Exact, Within}` (union-find over box-tree pairs, `ClusterTooWide`), the manifold check with typed refusals; the pin's `orient3`/`orient3_exact` (`K/mesh_reduce/collision.rs:470, :497`) ported to `scx-num` as `orient3d`/`orient3d_exact` with their tests | LY3 | mesh → algo, brep | Sonnet |
| ME11 | mesh | The two-sided distance proof (R13): vertex-to-body closed form per kind (line, arc, plane, cylinder); face-to-mesh one-sided Hausdorff by certified branch and bound over the box tree; mesh-to-mesh both ways for ME7; `Unproven` with no deviation at the budget or piece limit | ME1 | — | Opus |
| ME2 | mesh | `faceted`: the faceted body from the mesh's own vertices; one plane per face from the seed triangle, every vertex tested against it, the worst distance recorded on the vertex and its edges; cavities by exact winding; accepted by ME11 | ME1, ME11 | — | Opus |
| ME3 | mass | `scx_mass::faceted_volume(&Brep)`: the closed-form polygonal sum in a fixed order; `Refused(NotFaceted { face })`, not `Ok(None)`; port `O/faceted.rs:173, :189` | — | — | Sonnet |
| ME4 | mesh | Extrusion recognition: axes by area, the straight-extrusion predicate, side-vertex/segment pairs and nesting candidates by the box tree (not O(V·S) and O(L²)), loops fitted by lines and arcs, accepted by ME11, the prism by MK14; `NotRecognised` typed; budgets in place of the caps | ME11, MK14 (built) | mesh → make, planar | Opus |
| ME5 | mesh, tess | Shoulder parts: cut planes, halves capped by a public CDT entry in `scx-tess` (`cdt.rs:111` made `pub`), recursion with fixed depth and attempts, pieces joined by BO11; each part accepted by ME11 | ME4, BO11 (built) | mesh → tess, boolean | Opus |
| ME6 | mesh | `reconstruct`: the stated recognition order (R14), `Form`, `Proof` and per-face triangle sources in the result, `Fit` checked against the resolution, `MAX_TRIANGLES` as a refusal; port `MR/tests.rs` volumes and re-derive or drop the face counts | ME2, ME5 | mesh → mass | Sonnet |
| ME7 | mesh | `reduce`: quadrics and guards ported, `orient3d` and the box tree, `Budget`/`Stop` in place of the cancel closure; `Report::Deviation` gives ME11's certified mesh-to-mesh upper bound, otherwise `None` (ruling J, Q11); port the invariant tests | ME1, ME11 | — | Opus |
| ME8 | mesh | `stl::read`, `stl::write`: binary and ASCII, typed refusal per bad facet and for a wrong count, exact widening, refuse more than `u32::MAX`; port `IO/lib.rs:2296`'s round-trip volume | ME1 | — | Sonnet |
| ME9 | — | **Deferred, not in step 8 (ruling G).** 3MF in a separate crate later, at parity with the pin: deflate read and write, the Production extension's `p:path` parts, components and transforms; std-only or under a fuzz crate class still open in 04 §6 | — | — | — |
| ME10 | mesh, difftest | The mesh family by outcome: round trips (body → tess → reconstruct → volume within the fit; STL write → read bit-equal), the pin's closed forms, run twice by bits | ME6, ME8 | — | Sonnet |
| SH1 | sheetmetal | `Sheet` with `PanelId`, `JointId`, `Material`, `BendRule`, `RollNeutral` (Q9); the pin's typed refusals; rule checks | LY3 | sheetmetal → planar, algo | Sonnet |
| SH2 | sheetmetal | Charts (plane, roll, cone) and the Hermite proof ported; every curve on a cone through the proof (no chords); 2-D segment kinds and measures (Q10) | SH1 | — | Opus |
| SH3 | sheetmetal | `develop` core: layout BFS, `most_material` with each area computed once, allowance and setback, anchors, bend zones by `BendMap`, ring mismatches; `Development` by value (no out-params); port the closed-form tests | SH2 | — | Opus |
| SH4 | sheetmetal | Rips, reliefs, torn ends and crossings: crossing candidates by the box tree, torn-end breaks by Krawczyk, ends by the Hermite proof, `curve_through` certified or `Unproven`, `join` by predicate, crossing caps as budget; refusals in place of dropped reliefs and `panel_across`'s zero | SH3 | — | Opus |
| SH5 | sheetmetal | `fold`: placements, the inverse pair, typed roots; port `tests.rs:788, :854, :919, :971, :1454` | SH3 | — | Sonnet |
| SH6 | sheetmetal | `offset_contour` (exact, `Side` not `flip`), beads (creases by the Hermite proof; no crease band), `tear_slit`, `same_circle`; port `bead_tests.rs:73, :383` | SH2 | — | Sonnet |
| SH7 | sheetmetal, difftest | The sheet-metal family by outcome: flat lengths and areas against closed forms, fold ∘ develop round trips, run twice by bits | SH4, SH5 | — | Sonnet |
| TA1 | planar | `offset` of line and arc regions up to the first event, plus the named closings (apex, ridge) that TA2 builds; event heights by closed-form roots of their linear and quadratic polynomials, certified as in research 71; the corner rule (`Corner`) as the single source | — | — | Opus |
| TA2 | taper | `extrude` with `Taper` for line and arc profiles: plane and cone walls; seams from the SSI's analytic sections (plane ∩ cone, `section.rs:285`) with `OnChart` pcurves, not MK5; events from TA1; cones to their apex; `WallsMeet` at the exact height; the pin's sign convention, one range rule; port the closed-form taper tests, derive 6555.9139 | TA1, MK14 (built) | taper → make, planar, ssi, surface | Opus |
| TA3 | taper | General profile curves on the drafted-wall procedural kind | TA2; PK2, FT5 | — | Opus |
| TA5 | taper, difftest | The tapered-extrusion family by outcome: volumes, face counts by construction, the result contract applied by the test | TA2 | — | Sonnet |

37 rows in step 8 (ME9 deferred; TA4 retired into LO11).

### 6.1 Graph and critical path

```
LY3 (first: before any new crate is created; one short branch)
LO1 ──┬─> LO3 ──┬─> LO4 (OF2a for Offset) ──> LO4n (PK2)
      │         ├─> LO5 ──> LO6 ══> 80's BL19 widens it
      │         ├─> LO11 ──> LO11n (FT5)
      │         ├─> LO8 ──> LO8n (PK2, FT5)
      │         └─> LO3n (FT5, FT6, SM6b)
LO2, LO7, LO9 alone;  LO10 grows with LO2..LO11
ME1 ──┬─> ME11 ──┬─> ME2 ──────────┐
      │          ├─> ME4 ──> ME5 ──┴─> ME6 ──┐
      │          └─> ME7                     ├─> ME10
      └─> ME8 ───────────────────────────────┘
ME3 alone (in scx-mass)
SH1 ──> SH2 ──┬─> SH3 ──┬─> SH4 ──┐
              │         └─> SH5 ──┴─> SH7
              └─> SH6
TA1 ──> TA2 ──┬─> TA3 (PK2, FT5)
              └─> TA5
```

- **Can start now, without LY3:** LO1 (`scx-surface`), ME3 (`scx-mass`) and TA1 (`scx-planar`).
  All three crates exist. 80's OF2a (`scx-surface`) can also start now; LO4's `Offset` waits on
  it.
- **Can start as soon as LY3 lands** (LY3 is a layers.txt change and goes first): LO2, LO7, LO9,
  ME1 and SH1. Checked against main:
  - `Draft::remove_face` exists (`scx-brep/src/draft.rs:407`);
  - BR11's heal exists (`draft/heal.rs:875`);
  - MK14, MK15 and MK15b are built;
  - `scx-algo` has the box tree, the Bernstein hull and Krawczyk;
  - `scx-nurbs-surface` has rational surfaces.
- **Startable once a step-8 row lands:** LO3, LO4, LO5, LO6, LO8, LO10, LO11, ME2, ME4-ME8, ME10,
  ME11, SH2-SH7, TA2 and TA5.
- **Waits on built step-7 rows only:** LO5 on BO12; ME4 on MK14; ME5 on BO11; TA2 on MK14 and the
  SSI's analytic section. All of these are built. TA2 no longer waits on MK5, and nothing waits on
  BO14.
- **Waits on step 5 or the SSI (the `n` rows):**
  - LO3n: FT5, FT6 and SM6b;
  - LO4n: PK2;
  - LO8n: PK2 and FT5;
  - LO11n: FT5;
  - TA3: PK2 and FT5.
- **Waits on a ruling:** nothing in step 8. ME9 is deferred.
- **The critical path to "done when"** is LY3 → LO3 (after LO1) → LO5 → LO6, with LO4 and LO11
  off LO3. The mesh path is ME1 → ME11 → ME4 → ME5 → ME6 → ME10, and the branch and bound in ME11
  is its hardest row. Sheet metal and the tapered extrusion are shorter and run beside them. The
  `n` rows are not on the step's "done when", which is judged on the analytic families.

### 6.2 Direct edges, layers and the 01 amendment (one table; LY3, the 04 row and 01 use it verbatim)

| Crate | Layer | Direct edges (01 style: the meaningful ones) | Why each new edge |
|---|---:|---|---|
| `scx-local` | 9 | make, mass, boolean, bodyq, ssi, surface, curve, nurbs-surface, brep | make: faces from surfaces (MK15, MK15b) for LO7. boolean: BO12's merge and select (LO5). bodyq: continuity (LO6) and containment (LO11). ssi: meets (LO3, LO11). surface: extension (LO1), offset (OF2a), `pcurve_of`. curve: edge curves and `OnChart`. nurbs-surface: the dome cap (LO9). brep: the Draft (LO2). mass was already ruled |
| `scx-mesh` | 9 | make, boolean, tess, mass, planar, algo, brep | make: MK14 prisms (ME4). boolean: BO11 (ME5). tess: the CDT (ME5). planar: regions for MK14 (ME4). algo: the box tree (ME1, ME4, ME7, ME11). brep: the faceted body (ME2). mass was already ruled |
| `scx-sheetmetal` | 4 | planar, algo | planar: regions and segments. algo: Bernstein roots, Krawczyk, the box tree. make dropped: nothing calls it (ruling E) |
| `scx-taper` | 9 | make, planar, ssi, surface | make: caps and the body (MK14). planar: TA1's offset. ssi: the seams (plane ∩ cone). surface: cone walls and `OnChart` pcurves. No local edge: the face draft is in `scx-local` (ruling E) |

01 is amended in this note's branch to match:

- **Rows 105-108.**
  - `scx-local` holds "... untrim, extend, dome, face draft (move faces without reblend)". It
    depends on the list above.
  - `scx-mesh` holds "... mesh reduction with a certified deviation on request, faceted bodies,
    STL (3MF deferred)", and drops "and their exact volume", which goes to `scx-mass`.
  - `scx-sheetmetal` moves to layer 4.
  - `scx-taper` holds "tapered extrusion".
- **The `scx-mass` row** adds "the volume of a faceted body".
- **The edge paragraph after the table** gains a paragraph naming the step-8 edges.
- **The `offset` row of 01 §1.3's kernel map** sends `draft` to `scx-local`.
- **Step row 01:1357** says "Layers 4 and 9".
- **Not changed:** the kernel-lines column. §0's figures count tests and use another method, so
  they replace 01's figures for planning only.

## 7. Truth tests per task, and the work each change must count

### 7.1 Per task

| Task | Truth tests (closed form, property, oracle or invariant) | Pin tests to port as specs |
|---|---|---|
| LO1 | an extended plane, cylinder, cone, sphere and torus evaluate on their closed forms past the old domain; a B-spline's continuation equals the end span's polynomial at sampled checks and by coefficient identity | — |
| LO2 | the sheet's area is the solid's area less the removed faces'; the open edges are exactly the removed faces' boundary | `A/surfaces.rs:2355` |
| LO3 | a box face replaced by a parallel plane at distance d: volume `A·(h+d)`; a cylinder face replaced by a larger radius: the closed-form volume; the refusals leave the input unchanged (by construction: `&Brep`); each result passes the result contract applied by the test | `local_operation.rs:3955, :4017, :4042, :2789-2827` |
| LO3n | a B-spline face replaced by a parallel copy: closed-form volume change; a tangent meet at a fillet's end | — |
| LO4 | a box face translated by d, a face rotated by θ about an edge (the wedge's closed form), an offset of a cylinder face; a face next to a round refused naming the round | `offset_history.rs` tests asserting geometry |
| LO5 | a boss deleted restores the plate's volume and area; a pocket deleted likewise; a ring groove deleted restores the cylinder; a boss whose neighbours' extensions cross a far face takes the merge branch and restores the plate; a gap that cannot close is refused naming its faces | `A/delete_face.rs` tests that assert outcome (after LO10's classification) |
| LO6 | a box with one edge rounded at r: removing the round restores the box (volume, 6 faces, 12 edges); a chain around a top face; a box corner with three equal rounds and their sphere: removing all restores the box; a boss's base torus round: removing it restores the cylinder on the plane; `identify` returns exactly the recipe's chain from any of its faces, and `NotRecognised` for a non-round face | none: the pin has no truth test here (§2.3) |
| LO7 | untrimmed areas 400, 400 and 100π; a hole kept (its edge ids unchanged) and a hole removed; a NURBS face untrimmed to its natural domain; the body unchanged elsewhere | `O/untrim/tests.rs:42-178` |
| LO8 | a plane's edge extended by d gives area `A + L·d`; the exact meets `2 + 5/3` and `4.5` | `trim_extend.rs:847-848`, `extend_plane.rs` |
| LO9 | (2/3)Ah on the box, pentagon, slot and teardrop; the half ellipsoid and the spherical cap; the refusals | `O/dome_tests.rs` (14) |
| LO11 | a box side drafted about its bottom edge: the wedge's closed form; a cylinder drafted to the frustum's closed form; a pin narrows and a hole widens; a draft whose wall meets a hole face refused naming both | `draft.rs:1299-1882` (19) |
| ME1 | `orient3d` against exact rational arithmetic on random and degenerate inputs; `Weld::Exact` and `Weld::Within` are idempotent and order-independent (shuffled input, same mesh); a cluster wider than `2d` refused | `K/mesh_reduce/collision.rs:799, :937` |
| ME11 | a cube's mesh against the cube: proven at 0 plus rounding; a mesh displaced by a known d inside one face: the bound is at least d and at most d plus the stated slack; an exact Hausdorff oracle on small inputs never exceeds the reported bound | — |
| ME2 | a cube's faceted body has 6 faces and volume 1000; a cube with a cavity has the difference; every vertex lies on the body; a fine tessellation of a gentle cylinder does not become one plane | `MR/tests.rs:939` |
| ME3 | a polyhedral volume against its closed form; a curved face refused by name | `O/faceted.rs:173, :189` |
| ME4 | a tessellated slotted plate gives `(1000-16π)·15` within the fit and 9 faces by construction; every vertex within the deviation (the proof checked independently) | `MR/tests.rs:151, :238, :247, :304, :366, :371` |
| ME5 | the stepped parts' volumes (4000/3, 4000, 800, 896π, 1068π) | `MR/tests.rs:511-1026` |
| ME6 | body → tess → reconstruct gives the body's volume within the fit, for every MK14 prism recipe; the form named | — |
| ME7 | a planar grid keeps its area, boundary and plane; seams kept; on small inputs the reported deviation is at least an exact Hausdorff oracle's (an upper bound, never under); `Report::Nothing` gives `None` | `K/mesh_reduce.rs:1002-1092` |
| ME8 | write then read is bit-equal; a bad facet refused by index; the round-trip volume | `IO/lib.rs:2296` |
| SH1 | rule refusals (thickness, K) | `tests.rs` refusal cases |
| SH2 | a line across a cone flattens to its spiral within the proved bound; the quarter circle within its bound | `chart.rs:355`, `hermite.rs:475, :554` |
| SH3 | the L bracket's bend deduction, the hem's anchors, the roll at its neutral radius, the cone's sector, the ring of bends' mismatch | `tests.rs:184-971` |
| SH4 | a rip along a known arc cuts the arc; a torn end's break at its closed-form root; `curve_through` on a circle within its proved bound | `tests.rs:1110, :1371` |
| SH5 | the L bracket folds square; the roll folds onto its cylinder; folded → flat → folded is the identity within the proved bound | `tests.rs:788, :854, :919, :1454`, `fold.rs:533` |
| SH6 | a contour offset's corners at their closed-form meets; the bead's footprint and flank angle | `contour.rs` tests, `bead_tests.rs:73, :383` |
| TA1 | a square's offset at height h is the square `(a - 2h·tan θ)²`; a disc's radius reaches 0 at `r / tan θ`; a triangle's apex at its incentre | `issue_1449:215-216, :322, :340` |
| TA2 | frustum volumes (square and circular profiles), the triangle's apex volume 2, the ridge volume; a positive angle narrows and a negative widens, as in the pin; a line-arc corner's seam lies on both walls (an ellipse on the plane and the cone); walls that meet refused at the exact height | `taper_profile_line_keeps_its_nurb.rs:80, :85`, `fork_3ae7bfa…:125-529`, `issue_1449` |
| TA3 | a drafted ellipse wall against the procedural kind's closed form | — |

### 7.2 Work counts each change reports (MEASURED by the builder, side-channel)

These follow the rule that every change carries before and after counts of the work it adds:

- LO3 and LO5: SSI calls and faces touched per operation, against the pin's whole-body standing
  and patch Booleans, on the local corpus entries.
- LO5: how often the merge branch is taken, and its merge cost against `boolean_all` on the same
  inputs (Q3).
- LO11: face-face intersection calls against 17 points per edge.
- ME11, and ME2/ME4-ME6 through it: closed-form vertex distances, branch-and-bound pieces and
  box-tree queries, against the pin's volume integrations.
- ME4: candidate pairs from the box tree against the pin's O(V·S) side tests and O(L²) nesting
  Booleans.
- ME7: the deviation's branch-and-bound pieces as a share of the reduction's own work (Q11).
- SH2: Hermite pieces for curves on cones, against the pin's chords.
- SH4: Hermite pieces and Krawczyk steps against the pin's samples (16 × 65 and 64 × 60).
- SH4: crossing pairs tested, box tree against all pairs.
- TA2: root solves per wall against the pin's 64 × 100.

## 8. Open questions

Status after the 11-29 review:

- **Answered** means the coordinator's rulings (A-L) or the review's accepted answer settle it.
- **Open for the owner** means it touches an owner decision (04 §1) or the scope 01 states. A
  recommendation is kept, and the question stays open.

**Q1. Moving faces next to a blend: where does reblend live?** **Answered (ruling F).**

- What the pin does (READ): `offset_faces` takes the features off, moves, reblends and restores
  (`offset_faces.rs:509-1079`). Reblend needs the blend machinery (`scx-blend`, layer 10).
- Answer: `scx-local::move_faces` does not reblend. Faces next to a blend are
  `Refused(TouchesBlend { faces })`. The remedy names two routes: remove the fillets first (LO6),
  or call `scx-offset`'s move with reblend. 80 adds that entry for translate and rotate, not only
  offset. It composes remove, move and reblend in layer 11.
- Against: users expect one "move face" that keeps fillets. Mitigation: the ops entry calls 80's
  composition once it exists. Until then the refusal names the blend faces.

**Q2. Where does the face draft live?** **Answered (ruling E):** in `scx-local`, as LO11 beside
the core it calls.

- There is no `scx-taper → scx-local` edge, and `scx-taper` is the tapered extrusion only.
- The earlier recommendation (the face draft in `scx-taper`) would have put `scx-taper` at
  layer 10 by 01's longest-path rule, not "layer 9". The tapered extrusion would then have pulled
  in the local core for no geometric reason.

**Q3. A heal whose extended surfaces cross faces outside the gap's neighbours.** **Answered
(accepted with amendments).**

- What the pin does (READ): `remove_feature_with_crossing_patches` builds patches, xors them and
  trims by point classification (`O/trim.rs:656-756`).
- Answer: LO5 decides by the gap predicate of §2.6, written down before LO5 starts. When the cell
  meets other faces, the same pipeline builds the healed region through BO12's merge and select.
- That branch is the pin's patch method made exact: exact faces, selection by membership, no
  point classification and no xor fallback. It is not a different design.
- §7.2 counts how often the corpus takes it, and its merge cost against `boolean_all` (05: 5 to
  600 times cheaper today). The "change if" of §2.6 applies.

**Q4. Fillet identification has no ops caller. Port it?** **Answered (ruling B).**

- Do not port the iso-curve circle fits (`identify_fillet.rs`). `blend::identify` reads exact
  analytic rounds by predicate in step 8: cylinder, cone and torus rounds tangent to both
  neighbours, and sphere vertex rounds, proved by `bodyq`'s continuity.
- Stored-definition recognition (`Definition::Blend`, 80's BL1) and BL4's certificate join the
  same entry in step 9 through 80's BL19, with no second API. This amends 04:112 (§10 row 1).
- Imported B-spline rounds: SU7's recognition turns a B-spline that is a cylinder or torus into
  that kind first. True free-form rounds wait on BL19's certificate.

**Q5. Is the mesh fit deviation a tolerance argument?** **Open for the owner** (it touches 04 §1's
rule against per-operation tolerances). Recommendation: no.

- It is the operation's request (R13), the same as the tessellation chord (04:206), and is stated
  as `Fit { deviation }`. It is refused below the resolution, and so is `Weld::Within`.
- Coincidence inside the operation stays `max(res, acc₁, acc₂)`. The deviation never widens a
  coincidence test. It bounds the distance between two different objects, the mesh and the body.

**Q6. Reconstruction fits only planes and cylinders. Widen?** **Open for the owner** (scope).
Recommendation: step 8 matches the pin's forms.

- Cones, spheres and tori are a later row, outside the "done when". They are allowed by truth over
  pin, because they make the body more exact.
- The faceted form still bounds such parts within the fit.

**Q7. 3MF.** **Answered (ruling G):** deferred, and not part of step 8.

- It goes in a separate crate later, at parity with the pin: deflate read and write
  (`IO/threemf.rs:540`), and the Production extension's `p:path` parts, components and transforms
  (:9-10, :832-838).
- A core-only reader with stored writes would narrow what the pin reads and writes. The pin's app
  uses `zip`, `quick-xml` and `flate2` for this.
- Whether a fuzz crate class may be added to layers.txt, or the fuzzing is a std-only generator in
  the testkit, is an open 04 §6 question (§10 row 6).

**Q8. Building a `Sheet` from a body, and the folded solid.** **Open for the owner** (01's row says
"of sheet metal parts").

- What the pin does (READ): the app does both (`sheet_surface_convert.rs`, `midsurface.rs`, 7,609
  lines).
- Recommendation: step 8's `scx-sheetmetal` takes a `Sheet` and returns a development and
  placements, as the pin's kernel does. 01's wording is amended to say so.
- Recognising a sheet from a body (thickness pairs) is a later row after BW7's thin places. The
  folded solid, when wanted, is a composition above `scx-make`, so that `scx-sheetmetal` stays at
  layer 4.

**Q9. Rolls and cones develop at a fixed K of 0.5, not the sheet's K.** **Answered (accepted).**

- It becomes a stated `RollNeutral { k }` on the `Sheet`, defaulting to 0.5, with the DIN 6935
  rationale (`D/chart.rs:29-34`). Results are unchanged by default.

**Q10. Develop's 2-D curves (conics, cubics, Béziers) are not in `scx-planar`.** **Answered
(accepted).**

- Keep them in `scx-sheetmetal` until a second caller needs them (TA3 may), then move them into
  `scx-planar` with their measures.

**Q11. Should reduction report a deviation?** **Answered (ruling J).**

- Only as a certified upper bound: both one-sided Hausdorff distances, by ME11's branch and bound.
  It is a typed option (`Report::Deviation`, R8), off by default.
- The distance from removed vertices to the result is a lower bound and is never reported.
  Otherwise `deviation` is `None`.
- §7.2 counts the cost as a share of the reduction.

**Q12. `largest_clear_angle` is computed in plain doubles.** **Answered (accepted).**

- A refusal's remedy carries a certified lower bound on the angle that works, computed in
  intervals over the faces' vertices, or `None`. It is dropped if it costs more than the draft.

## 9. Against this plan

- **One local core is a large first task.** LO3 carries replace, move, delete and fillet removal. If
  it is slow to land, the critical path stalls. Mitigation: LO2, LO7 and LO9 land first and do not
  need it, and LO3 starts on planar neighbours, where every meet is a line.
- **No fallback cascade may refuse what the pin heals.** The app's five strategies heal some gaps
  by luck of the order. LO5 refuses them with the faces named. LO10's corpus count shows how many,
  and each is an issue, never a hidden retry.
- **The distance proof costs more than a volume compare.** The vertex side is linear in vertices
  with the box tree. The face side is a branch and bound whose cost depends on how close the fit
  is to the deviation; it is not linear. Mitigation: §7.2's counts, and `Unproven` at the budget
  instead of a cheaper test.
- **3MF is deferred** (ruling G). Users who import 3MF through the kernel wait for the separate
  crate. The app keeps its reader until then.
- **Truth over pin moves outcomes.** Examples: refused reliefs where the pin drops them;
  `Unproven` where the pin accepted a sample; a `Weld::Exact` default that refuses files the pin
  welded silently. Each is recorded in the difftest as a by-design difference with its reason.
  The taper angle's sign is not among them: the pin keeps the sign, and so does scx.
- **Sheet metal is mostly 2-D and app-shaped.** Its kernel is thin over a large app conversion.
  Porting only the kernel leaves 01's "sheet metal parts" half met (Q8).

## 10. Proposed 04 rows (amended 11-29 to the review's verdicts and the coordinator's rulings)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-29 | Proposed 11-29, amended after review-78 | **Local operations are one rebuild (R11, R12).** `replace_faces` is the core. `move_faces`, `delete_faces`, `blend::remove` and `draft_faces` are instances of it, over exact surface extension (LO1) and the SSI, in one Draft from `&Brep`. There is no rollback, `catch_unwind`, snapshot or editing flag. Operations do not call the result contract (04:106 stands); a stage's own postcondition failing is a typed `Defect`. A gap predicate (78 §2.6) chooses the branch. The through-other-faces branch is the pin's patch method made exact, through BO12's merge and select (Q3), and is counted against `boolean_all`. The app's five-strategy cascade and the fillet removal's own SSI are not ported. `move_faces` does not reblend: `Refused(TouchesBlend)`, remedy 80's move with reblend (Q1). `Motion::Offset` calls `scx-surface`'s analytic offset (80 OF2a). **Fillet identification and removal are one entry, `scx_local::blend::{identify, remove}`:** step 8 recognises analytic rounds (cylinder, cone, torus, sphere) by predicate; 80's BL19 adds stored definitions and BL4 to the same entry in step 9. This amends 04:112 (recognition "rewritten against stored blend definitions") to: analytic subset by predicate in step 8, stored definitions in step 9. Change if: LO10's corpus count shows more refusals than the pin's cascade heals. Tasks: 78 §6 | One core means one proof and no strategy order deciding results. Against: some gaps the pin heals by luck are refused; LO10 counts them | 78 §1.2, §2.6, Q1, Q3, Q4; 04:106, 04:112; 80 BL19, OF2a |
| 11-29 | Proposed 11-29, amended after review-78 | **Mesh reconstruction is accepted by a distance proof (R13, R14).** `Fit { deviation }` is a request at least the resolution, never a coincidence tolerance. Forms are tried in a stated order (extrusion, parts, faceted) by decidable predicates. "Not this form" is a typed outcome, errors stop the operation, and no error is matched by text. Acceptance is two-sided: vertex to body in closed form, and face to mesh by certified branch and bound over the box tree (ME11). A proof not finished within budget is `Unproven` with no deviation. The volume test is dropped. Quadratic candidate searches use the box tree, and caps that downgrade become budget. `MAX_TRIANGLES` stays a refusal. The weld is exact by default, with a stated `Weld::Within(d)` request defined by union-find. Reduction reports a deviation only as a certified upper bound, on request (`Report::Deviation`), else `None`. `faceted_volume` moves to `scx-mass` and refuses non-faceted bodies by face | The pin's volume test passes bodies that are wrong locally, and its caps make answers depend on budget size. Against: the face side's branch and bound costs more; §7.2 counts it | 78 §3.6, Q5, Q11 |
| 11-29 | Proposed 11-29, amended after review-78 | **Sheet metal keeps the pin's typed core and certifies its samples (R15).** Refusals are kept. Panel and joint ids are newtypes. The torn-end spline, bead creases, `curve_through` and curves on cones go through the Hermite proof, or are `Unproven` at a fixed piece limit. Crossing candidates come from the box tree; caps are budget, never midpoints. `join` chooses by predicate. A curved `panel_across` and an uncuttable relief are refusals, not 0.0 or a dropped relief. The roll K is a stated `RollNeutral` defaulting to 0.5 (Q9). Step 8 takes a `Sheet`; building one from a body is a later row (Q8). `scx-sheetmetal` depends on planar and algo only (layer 4) | The pin's develop is already close to house style; its samples are the gap. Against: the app conversion stays in the app for now | 78 §4.6, Q8, Q9 |
| 11-29 | Proposed 11-29, amended after review-78 | **Taper builds exactly.** `scx-taper` is the tapered extrusion only. Line and arc profiles get plane and cone walls built directly. Seams come from the SSI's analytic sections (plane ∩ cone) with `OnChart` pcurves, not MK5. Closing events are solved in closed form over an exact planar offset (TA1), not sampled. The angle keeps the pin's sign convention (positive inward) under one range rule, `|angle| < 90°`, which removes `DOC-5` and the two limits. There is no `end_caps` mode, `cap` bool or fallback method. General curves wait on PK2 and FT5. The face draft is `scx_local::draft_faces` (LO11): the pin's interval hinge proof, planes and cones in closed form, rebuilt through LO3, break-through by face-face intersection (not BO14, which sections by a plane only, nor 17 points). `DraftDefinition` is not ported | Removes the 64-step event sweep that can miss a closing, and the double angle limit. Against: the exact event solve is new code; TA1's closed-form truths cover it | 78 §5.6, §2.6, Q2, Q12 |
| 11-29 | Proposed 11-29, amended after review-78 | **Layers (LY3).** `scx-sheetmetal` goes after `scx-planar` (layer 4). `scx-local`, `scx-mesh` and `scx-taper` go after `scx-repair` (layer 9). There is no edge between them. Direct edges, verbatim from 78 §6.2: local → make, mass, boolean, bodyq, ssi, surface, curve, nurbs-surface, brep; mesh → make, boolean, tess, mass, planar, algo, brep; sheetmetal → planar, algo; taper → make, planar, ssi, surface. 01's rows, the edge paragraph, the kernel map's `draft` line and step row 01:1357 are amended to match (done in 78's revision branch; LY3 checks them). 78 keeps LY3; 80's layers task is LY4 | Each edge is a capability that needs it (04 §1, 11-26: split by real dependencies). Against: sheet metal leaves "layer 9" in step 8's heading; the step row says layers 4 and 9 | 78 §6, §6.2, Q2 |
| 11-29 | Proposed 11-29 for 04 §6 (open), after review-78 | **3MF is deferred out of step 8, to a separate crate at parity with the pin** (deflate read and write, the Production extension). **Open:** may layers.txt gain a `[fuzz]` crate class (as `[bench-external]` does for benchmarks), so that a hand-written inflate and XML reader are fuzzed with a standard fuzzer? Or is fuzzing a std-only generator in the testkit? | A core-only reader would narrow what the pin reads; a container in `scx-mesh` would make every reconstruction user carry it. Against: kernel users of 3MF wait | 78 Q7, ME9; review-78 finding 15 |

6 rows.

## 11. What this note did not do

- It did not build or run the pin, measure any work count, or run any scx code.
- It did not read copyleft kernels. Every algorithm named comes from the pin (Apache-2.0 here) or a
  published source: Garland-Heckbert quadrics, Shewchuk's predicates, DIN 6935.
- It did not classify the app's local tests or the engine's mesh tests (LO10, ME10 do).
- It did not plan the app's sheet conversion (Q8), reblend (Q1, 80's entry), reconstruction beyond
  planes and cylinders (Q6), or 3MF (Q7, deferred).
- It did not check the testkit's recipes for step-8 coverage. LO10, ME10, SH7 and TA5 add what is
  missing.

## 12. LO1 as built (11-29)

`scx_surface::extend` is built: a surface over a wider face domain, exactly, with no fit. Underneath it, `scx-nurbs` gains the continuation of a curve by its end pieces, and `scx-nurbs-surface` gains the same for a surface.

Public API:
- `scx_surface::extend(&Surface, Extent2d) -> Result<Extended, SurfaceError>`.
- `Extended { surface: Surface, joints: Vec<Joint> }`.
- `Joint { axis: ParamAxis, at: f64, continuity: Continuity }`.
- `#[non_exhaustive] Continuity::SamePiece`.
- `SurfaceError::NotExtendable { axis, kind }` (`Unsupported`, name `extension_unbuilt`).
- `NurbsSurface::extended(Extent2d)`, `NurbsCurve::extended(Extent1d)` and `CompatibleCurves::extended(Extent1d)`.

Behaviour.
- **Analytic kinds.**
  - A plane, cylinder, cone, sphere or torus comes back as itself, with no joints. Its face domain is the caller's (the face holds its loops).
  - The ask is checked against the kind's domain. Past a sphere's pole, past a cone's apex, or more than a period around is `OutsideDomain`. A single value in a direction is `EmptyExtent`, as `restrict` does.
- **NURBS.** At the high end `b` of a direction, with `k` the last non-empty span:
  - The knots `U[..=k]` are kept. Then `b` follows `p` times (the joint) and the new end `e` follows `p + 1` times.
  - The points whose knot window ends at or before `b` are kept bit for bit. For clamped end knots, that is every old point.
  - The `p` new points are the end piece's blossom `f(b^(p-j), e^j)`, computed by de Boor's recurrence with one argument per level. A rational curve uses its homogeneous points, so a conic stays on its conic.
  - Where the end knots are not clamped, the last `p` old points are replaced by the blossom of their window, clamped at `b`.
  - The low end is the same construction on the reversed curve (negation is exact).
  - A surface does this along every line of its net in that direction (`edit_lines`).
- **Procedural kinds** carry their definition:
  - A line generator's range is widened.
  - A conic generator goes out to the whole quarter arcs that cover the ask, at most a turn (a whole turn makes the direction periodic). It is the same conic, exactly.
  - A NURBS generator is continued as above and reports a joint at each old end it passes.
  - An extrusion's `v` is widened. A revolution's turn is periodic, so only more than a period is refused.
  - A sweep's generator direction is extended as a generator, with the net-size cap (`TooFine`) checked again.
  - A sweep's turn and a surface carried through a volume map are `NotExtendable`.
  - The net is built again by `Procedural::new`.
- **Unchanged inputs.** An ask inside the domain gives the same `Arc` back, with no joints and no work.

Decisions.
1. **Keep the source bit for bit, joint at multiplicity `p`.**
   - For: the pin's lesson (Natural mode keeps the source's net and knots). The surface on its old domain evaluates exactly as before, so faces, pcurves and vertices on it do not move by a rounding.
   - Against: the representation shows a knot of multiplicity `p` where the surface is smooth, which a reader of knots could take for a crease. Hence `Joint` and `Continuity::SamePiece`: continuity is reported, never inferred from multiplicity.
   - The alternative was to re-knot the end span over the union and remove the joint knot. It is one polynomial either way, but it rounds every old point of the end span. Rejected.
2. **Continuity is reported, with one variant now.**
   - For: the row says "reported, not requested", and every continuation built here is the same piece.
   - Against: a variant set of one looks like ceremony. It is `#[non_exhaustive]` so a later fitted mode (the pin's Tangent, Curvature, Ruled) adds G1/G2 variants without a break.
3. **No rounding bound on the new points.**
   - For: each de Boor level rounds once, as evaluation does, and the error grows with the extension's length against the end span's knots.
   - Against: a caller cannot read a bound off the result. LO3 extends by face-sized amounts, and the tests show 1e-12 relative agreement with the source's own past-domain evaluation at three times the span. A caller that needs a stated distance measures it.
   - Change if: LO3 needs a certified bound. The new points then come with an interval evaluation of the same blossom.
4. **A non-positive continued weight is refused (`NurbsError::Weight`), not clamped.**
   - For: a rational piece's denominator may vanish past the domain, and the pin refuses non-positive weights too.
   - Against: a positive weight at the control points is sufficient but not necessary for a positive denominator, so a few extensions that would evaluate fine are refused. That is the safe side.
5. **A conic generator rounds out to whole quarter arcs.**
   - For: the net's exact quarter-arc controls (63 D13) need whole quarters, and `Profile::new` already rounds out to them.
   - Against: the definition's range may be wider than the ask. That costs nothing, since the face's loops bound it.
6. **The sweep's turn and `InVolume` are named refusals.**
   - For: a screw's turn could be lengthened by its stations, but its law and `TooFine` cap need care, and `InVolume`'s net is a fit with no exact continuation.
   - Against: LO3 refuses these neighbours. They are rare in local operations (78 §2.5 names analytic and B-spline neighbours).
7. **`extend` is a free function**, as the plan names it (`scx_surface::extend`), not a `Surface` method.
   - For: it matches the plan's map and keeps `Extended` beside it.
   - Against: `restrict` is a method. A method can forward later if callers want one.

Tests:
- `scx-nurbs` `extend.rs`, 6 tests:
  - Continuation of a clamped cubic, polynomial and rational, past both ends: the old net and the old-domain evaluation bit for bit, the joints' multiplicity, and the source's past-domain evaluation to 1e-12. The rational weights keep the denominator positive out to the box; the first draft's weights made it vanish there, and the continuation rightly refused them.
  - Unclamped end knots (the blossom branch).
  - Coefficient identity on a cubic polynomial written as a Bezier curve: the new points equal its blossom at `(1, 1, e)`, `(1, e, e)`, `(e, e, e)` from the coefficients, and the continuation is the polynomial.
  - A rational quarter circle continued over `[-1.5, 2]` stays on the unit circle (1e-14).
  - A vanishing denominator is refused, naming the weight.
  - `CompatibleCurves::extended` equals each curve's, bit for bit.
- `scx-surface` `tests/extend.rs`, 3 tests:
  - The five analytic kinds are themselves, and their points over wide boxes lie on the implicit form.
  - Pole, apex, period and empty asks are refused.
  - A rational sphere patch (`Sphere::to_nurbs`) extended in both directions: four joints, `SamePiece`, bit for bit on the old domain, the source's own continuation past it, every point on the sphere, and an ask inside gives the same `Arc`.
- `scx-surface` `procedural.rs`, 3 tests:
  - An extended line revolution is its cone `r = 2 - z/3`.
  - A NURBS-generator extrusion extended in u and v: joints at the old u ends, bit for bit on the old domain, the end piece past it.
  - A partial-circle revolution extended to a whole turn (periodic) matches the old closed form, while more than a turn or more than a revolution's period is refused.
- `error.rs`: `NotExtendable`'s kind, name and message.
- No test is removed.

Work added: none on any existing path; only `extend` and the new `extended` calls do work. A call does work only when it extends:
- Per continued end of a line of the net: at most `2p` blossoms of `p(p+1)/2` affine combinations each (cubic: 36 per end), plus a copy of the net's points.
- A procedural kind builds its net again, as `transformed` does.
- An ask inside the domain clones an `Arc` and nothing else.

Open questions:
- Whether LO3 needs a certified bound on the extrapolated points (decision 3).
- A sweep's turn continued by its screw's stations (decision 6), when a sweep neighbour shows up in LO10's count.
- Whether `extend` should also take the face's current box and return only the new strips (cheaper for LO3's SSI). For now LO3 intersects the whole extended surface.

## LO2 and LO7 as built (11-29)

Branch `lo2`. `scx-local` has its first code: `remove.rs` (LO2), `untrim.rs` (LO7) and `error.rs`.
Dependencies added: scx-brep, scx-make, scx-num and scx-surface (normal); scx-check, scx-curve,
scx-mass, scx-nurbs, scx-nurbs-surface and scx-planar (dev). `layers.txt` lists crates in order
and has no edge table, so it needed no edit; `cargo xtask layers` passes. 01's edge row for
`scx-local` already names make, brep and surface.

### What was built

- **`remove_faces(&Brep, &[FaceId], &mut Cx) -> Result<Removal, LocalError>`.** One `Draft` from
  `body.edit()`:
  1. `Draft::remove_face` for each face named;
  2. the edges only those faces used go, and the vertices only those edges ended at;
  3. what is left becomes a sheet: both sides of each face are put in one shell of the outside
     region (one shell for each connected piece), and the solid and void regions and their
     shells go.

  `Removal { done, open }`: `done` is the usual `Done`, `open` the edges that bounded a removed
  face and a kept one, ascending. A face of a body that was a sheet already is not written when
  its piece is still the shell it was in (the changes show it).
- **`untrim(&Brep, FaceId, Untrim, &mut Cx) -> Result<Untrimmed, LocalError>`** with `Untrim::
  {Outer { holes }, Holes(holes)}` and `Holes::{All, Kept(Vec<LoopId>)}`. `LoopId` is the loop's
  place among the face's loops (0 is the outer one). One `Draft`, no copy:
  - kept holes are carried into the face record as they are: the same edges (ids unchanged),
    vertices and pcurves;
  - the outer loop is replaced by the boundary of `scx_make::face` over the natural box: a NURBS
    surface's own domain (MK15b), else the face's `uv_box()` (the hull of its outer loop, MK15).
    Its vertices and edges are grafted into the draft as new entities, exact pcurves included;
  - removed holes go with their edges unless another face uses one, and with the vertices only
    they ended at;
  - only the face's record is written; no other face is.
  `Untrimmed { done, face, removed, kept, copied_out }`.
- **A face of a solid is copied out**, as the pin does (`in_place: false`): the other faces are
  taken away by the same routine as `remove_faces`, and the face, now a sheet of its own, is
  untrimmed. The face keeps its id and the input is not touched.
- **Errors** (`LocalError`): `Refused` (`OtherDocument`, `NoFaces`, `EveryFace`, `NoFace`,
  `NotAHole`, `NoOuterLoop`, `NothingToUntrim`), `Unsupported` (`WireOrVertex`, `Boundary(MakeError)`,
  `NoUvBox`, `SharedBoundary`), `Defect` (`Full`, `Absent`, `Make`, `Boundary`, `Finish`). Each
  has a computed kind. No status number, no string.

### Decisions, with cases for and against

1. **`remove_faces` flattens the whole body to a sheet.**
   - For: the pin's kernel has one body kind at a time and does the same; it is one rule, with no
     question of which solid a region belongs to; a solid with a hollow, whose lining would
     otherwise bound a solid that no longer exists, needs no case.
   - Against: a body of two solids loses both when a face of one is taken. The caller who wants
     one solid's faces removed splits first. Recorded in the module docs.
2. **A body with a wire edge or a lone vertex is `Unsupported(WireOrVertex)`** rather than
   guessing a shell for the wire. For: no guess. Against: a few legal bodies are refused; none
   of the tasks' truths has one.
3. **`Holes::Kept` names the holes that stay (78 §2.6), so `Holes::All` is `Kept(vec![])`.** To
   untrim the outer loop and keep every hole one lists them all (`LoopId::holes_of` gives the
   list). For: it follows 78's types, and a hole to keep is what the caller has in hand. Against:
   "outer only" is longer to say than the pin's `Along(&[])`. A `Holes::None` variant would fix
   that and is a one-line change.
4. **A solid's face is copied out by reusing `remove_faces`'s routine on the same draft**, not by
   a second construction. For: one tested routine, one draft, the face keeps its id. Against: the
   draft does the removal's writes (counts below) before the face's own.
5. **A sheet's outer loop is replaced only when no other face uses its edges**
   (`Unsupported(SharedBoundary)`). For: the new boundary would not meet the neighbour, and the
   sheet would come apart. Against: untrimming the outer boundary of one face of a connected sheet
   is refused; the pin lets it through and leaves the neighbours.
6. **The natural box of an analytic face is the hull of its outer loop (`Face::uv_box`),** as the
   pin takes the union of its trims' boxes. For a disc on a plane that is the bounding square
   (areas 400 and 400 - 16 pi, to 1e-12 relative). A hull of enclosures could be larger than the
   exact span for a loop of arcs on a curved surface; every test here has an exact box. Not
   measured further.

### Truths (tests)

All pass on the build machine. Areas are the closed forms to 1e-12 relative on planes and 1e-10 on
curved faces.

- `remove`: a box without its top is 5 faces, area 500, 4 open edges; two adjacent faces (shared
  edge gone, 11 edges, 6 open); five faces round the bottom (one face, 4 edges, 4 vertices, area
  100); four sides taken (two shells, 8 open edges); a sheet loses a face in place (no face is
  rewritten); a cylinder's cap (area less the disc, one rim open); order and repeats do not
  change the result; refusals. Every result: the check's class is `Sheet`; area = solid's less the
  removed faces'; open edges = the independent boundary computation; the kept faces' surfaces and
  loops equal the input's.
- `untrim`: the pin's three: a sheet 20 x 20 with a round hole r 4 (400; 400 - 16 pi kept), a
  block's top copied out (400), a quarter cylinder with a window (100 pi); a disc back to its box;
  an L on a cylinder back to the box (100 pi); a flat NURBS patch with a hole back to its natural
  domain (400 and 384); a kept hole's loop is equal to the input's (edge ids and pcurves); a
  removed hole's edge and vertex are gone; the other face of a two-face sheet is equal to the
  input's and the changes name one replaced face; the input is untouched; refusals.
- **Removed on purpose, from the pin's tests:** `lists_out_of_id_order_untrim_the_face_asked`
  proved that a mapped copy renumbered the record's indices; the loop here is a place in the face
  record, so the case does not exist. The three `corpus_*` cases compared counts against the
  pin's rig's raw record; counts here are asserted against the closed forms instead. `a_hole_of_
  a_solid_stays_in_place` (an in-place untrim of a solid's hole is `Unsupported` in the pin): a
  solid's face is copied out here, so the case is `a_solids_face_is_copied_out_as_a_sheet`.
- A test caught a wrong expectation of mine: the cylinder's `u` is the pin's rational quarter
  arcs, proportional to the angle at the quarters only, so a window's area is `r` times its
  angle (read off the surface's points) times its height, not `du dv`.

### Counts (throwaway `Changes` counters, not committed)

Work added per call, in Draft writes (faces replaced / removed; edges created / removed;
vertices created / removed). "Before" is the pin's: a whole-body copy for untrim
(`O/untrim.rs:270-281`, and again when the face comes out) and a hole rebuild by making edges
and deleting a split-off disc. Here no body is copied and no kept hole is rebuilt.

| call | input | faces | edges | vertices |
|---|---|---|---|---|
| remove the top of a box | 6 faces, 12 edges | 5 replaced (sides), 1 removed | 0 | 0 |
| remove 4 sides of a box | 6 faces, 12 edges | 2 replaced, 4 removed | 4 removed | 0 |
| remove 1 more from a sheet | 5 faces, 12 edges | 0 replaced, 1 removed | 1 removed | 0 |
| untrim, outer + hole kept (disc) | 1 face, 2 edges | 1 replaced | 4 created, 1 removed | 4 created, 1 removed |
| untrim, outer + hole gone | 1 face, 2 edges | 1 replaced | 4 created, 2 removed | 4 created, 2 removed |
| untrim, hole gone | 1 face, 2 edges | 1 replaced | 1 removed | 1 removed |
| untrim a solid's top, hole gone | 4 faces, 6 edges | 1 replaced, 3 removed | 5 removed | 3 removed |

`remove_faces` writes each kept face once (its sides) when the body was a solid, and nothing but
the removals when it was a sheet already. It reads the input's removed faces' edges and each
piece's faces once: linear in the faces and uses touched, with no search.

### Not done

- The corpus-case counts of the pin's `untrim` (rig raw counts) are not compared: LO10 does the
  family's difftest.
- No `Holes::None`, no lineage for the grafted outer loop (its edges and vertices are `Free`).
- NURBS faces whose natural boundary meets itself (a seam) are `Unsupported(Boundary(..))`, as
  MK15b says.

## LO9 as built (11-29)

`scx_local::dome` (`crates/scx-local/src/dome.rs` with `dome/{outline,star,spline,cap}.rs`), 19
tests (14 of the pin's `O/dome_tests.rs` ported, plus a bottom-face dome, the MK15b pole check
and three proof unit tests).

- **API.** `dome(body: &Brep, face: FaceId, height: Length, shape: DomeShape, cx: &mut Cx)
  -> Result<Done<Domed>, LocalError>` (since LOe; built returning `DomeError`). `DomeShape::{Outward(Profile), Inward(Profile)}` with
  `Profile::{Elliptical, Spherical}`: the plan's `Outward/Inward` replaces the pin's `reverse`
  bool and the profile stays as the pin's `DomeShape`. `Inward` is `Unsupported(Inward)`.
  `Domed` is an uninhabited skip cause. It was built with a local `DomeError::{Refused(DomeRefusal),
  Unsupported, Unproven { edge, limit }, Defect, Stopped}`, since `LocalError` did not exist yet;
  LOe folded it in ("LOe as built").
- **Built in one Draft of the input**, no stitch. The face goes; each smooth run of the outline
  gets a cap face on the body's own edges and vertices; new are one meridian edge per corner
  (one seam for a smooth outline), one collapsed pole edge per cap face, and the apex vertex.
  Lineage: each cap face derives from the removed face.
- **Circle and ellipse edges are replaced by their exact rational form** (same interval, same
  ends). A cap pcurve on an angle-parametrised edge is not a line, and a NURBS surface has no
  closed-form pcurve for it (`pcurve_of`). Lines and B-spline edges keep their curves; the cap's
  pcurve there is an affine line. The faces beside a replaced edge get their pcurves again
  (`Draft::write_pcurves`, OnChart on analytic walls). For: every cap use is an exact line. Against:
  an edge's parameter changes (angle to rational); a caller holding a pcurve of the old edge must
  re-read.
- **Parametrisation by arc length.** The cap's `u` follows each edge's arc length. Without it
  (u in edge-parameter lengths: a 20 mm line over `[0,1]` beside a 5 mm arc over a quarter
  turn) `scx_mass::volume` of the slot dome was 5e-8 relative off the closed form, with a stated
  error of 1e-10, at every requested accuracy; with it 6e-14. Finding for scx-mass: a speed jump at
  a C0 knot of a rational face is not caught by its error estimate.
- **Star proof.** The pin's, ported; the limit is `MAX_SUBDIVISIONS = 8` per span. New: a three-way
  verdict. `Mixed` (proved not star: a span's end coefficients of opposite sign, trusted above 1e-9
  of the span's largest, or two spans of opposite sign) is `Refused(NotStar)`; `Unproven` (limit
  reached) is `DomeUnsupported::Unproven` naming the edge (`DomeError::Unproven` as built). The pin called both not-star. A negative
  overall sign cannot happen (the cap runs counter-clockwise about the outward normal) and is
  `Defect(Orientation)`.
- **Other deviations from the pin.** Only `Surface::Plane` faces (a flat NURBS face is
  `NotPlanar`). The centroid is by Gauss-Legendre (24 nodes per span) on Green's integrals, not
  scx-mass (it has no face centroid). Faces between two solids or two voids are
  `Refused(NotOnSolid)`. A flipped-sense face domes outward (sides swapped, traversal reversed).
- **MK15b and the pole (note 23).** `scx_make::face` refused a NURBS side collapsed to a point
  (`NurbsFace`); now it makes a pole: both ends one vertex, a collapsed edge, a line pcurve. The
  dome does not call `face`, because `face` returns a separate sheet with its own edges and the cap
  must share the body's. A test rebuilds each box-dome cap face with `face` on its own surface and
  box and compares areas (1e-9). Seam closure (a whole smooth outline) stays unsupported in `face`.
- **Counts.** Edges: scx counts the pole as an edge, the pin does not, so the circle top gains
  2 edges (seam, pole) and the box top 8 (4 meridians, 4 poles); faces and vertices as the pin
  (+0/+1 and +3/+1). Work per call (proof spans examined / cap control points): box 4/24,
  pentagon 5/30, circle 4/27, teardrop 5/33, slot 7/45. Nothing existed before to compare with.
  Test times in debug: 0.4 s to 3 s, all in `scx_mass`.
- **Truth.** All volumes (2/3)Ah to 1e-9 relative (box, pentagon, slot, teardrop, half ellipsoid,
  spherical cap), apex height exact, every sampled cap point below the apex, `scx_check` class
  Solid. Unit tests: a double root stays `Unproven` after exactly `1 + 2 * 8` spans; a simple root
  is `Mixed`.

## ME1 and ME3 as built (11-29)

Branch `me1`. Built against the revised rows above: ME1 in `scx-mesh` and `scx-num`, ME3 in
`scx-mass`.

### What was built

- **`scx_num::predicates::orient3d` and `orient3d_exact`.** This is the home of the pin's
  `orient3`/`orient3_exact` port (`K/mesh_reduce/collision.rs:470, :497`). The code is
  Shewchuk's adaptive `orient3d` (stages A to C over the crate's error-free transformations,
  then stage D, `orient3d_exact`, over its expansions), written next to `orient2d` rather than
  copied from the pin. The pin's tests are ported (`collision.rs:799, :937`): 1000 random cases
  where the filtered answer equals the exact one, a nearly collinear triple that the filter
  must not call flat, an exactly coplanar point, a degenerate repeat, and the scale extremes
  `1e-200` and `1e200`. Further tests check every result against exact arithmetic on random and
  degenerate inputs: dyadic lattice points, whose determinant is computed exactly in `i128`
  (the rational value scaled by a power of two). The sign follows Shewchuk and `orient2d`: the sign of
  `det[a - d; b - d; c - d]`. That is the reverse of the pin's `orient3(a, b, c, d)`, which is
  `det[b - a; c - a; d - a]`. A port of ME7 that calls it must swap the sign or two arguments.
  The ported tests state this.
- **`scx_num::exact_sum::TripleProducts`** (new, public). An exact running sum of `a · (b × c)`
  over expansions, with `add`, `sub`, `sign`, and `divided_by(d)`, which rounds the exact
  quotient once.
- **`scx_mass::faceted_volume(&Brep) -> Result<f64, MassError>`** (ME3). The closed-form
  polygonal sum: a fan from the origin over each loop, each face signed as `volume` signs it
  (solid behind minus solid in front). The faces are summed in id order and the loops in
  stored order. The sum is formed exactly by `TripleProducts`, and the result is that exact
  volume rounded once. This is an honest bound: within one unit in the last place of the
  volume the stored vertices enclose, wherever the body lies and however the terms cancel. No
  deviation is reported. A face that is not a plane, or that has a use whose edge is not a
  line, is `Refused(NotFaceted { face })`, naming the first such face in id order.
- **`scx-mesh`** (new, after `scx-repair` in layers.txt; workspace and default member).
  - Dependencies: `scx-algo` (the box tree), `scx-brep` (the document's resolution) and
    `scx-num`. 78 §6.2 grants mesh → make, boolean, tess, mass, planar, algo and brep. ME1
    uses only algo and brep (and num, below every layer). The others are added by the tasks
    that use them.
  - Public API:
    - `TriMesh`, with `positions()`, `triangles()` and `check_closed()`;
    - `VertexId` and `TriangleId`, each with `index()`;
    - `Weld { Exact (default), Within(Length) }`;
    - `weld(soup: &[[Point3; 3]], how: Weld, doc: &Document) -> Result<TriMesh, MeshError>`;
    - `MeshError::Refused(MeshRefusal)` and `Corner { triangle, corner }`.
  - **`Weld::Exact`** joins corners whose coordinates are bit-equal, with `-0` read as `0`.
    One sort; independent of order by construction.
  - **`Weld::Within(d)`**:
    - It is refused (`WeldBelowResolution`) when `d` is not finite or is below
      `doc.resolution().zone()`.
    - The distinct points go into the box tree as point boxes. `self_pairs(d)` gives the
      candidates, and a pair is joined when its rounded squared distance is at most `d²`.
      The vertices are the union-find classes: a property of the point set, not of order or
      grid cells.
    - A class whose diameter exceeds `2d` is `ClusterTooWide { vertex }`, naming the lowest
      such vertex. The test: a fast accept when the class's box diagonal is within `2d`, a
      reject when a box side exceeds it, and otherwise every pair.
    - Every vertex takes the point of its class's first corner in soup order, exactly, and
      the vertices are numbered in that order. So no two vertices lie within `d` of each
      other, and welding a weld's own soup changes nothing (tested for both modes).
    - A near miss beyond `d`, with no chain to the other corner, stays a distinct vertex. It
      is not refused. (Tested: a closed tetrahedron with one apex `2d` off welds open, with
      5 vertices.)
  - **Manifold check.** An edge used by one triangle is open. An edge used twice the same way
    is `Winding { triangle }`, naming the later one. An edge used more than twice is
    `NonManifoldEdge { a, b }`, naming the lowest. A vertex whose triangles form more than
    one fan is `NonManifoldVertex { vertex }`. An open mesh is accepted;
    `check_closed()` gives `OpenEdge { a, b }`.

### Truth tests

- `scx-mass/tests/faceted.rs`. Each body is on a dyadic grid, so the exact volume is a double
  and the test is equality:
  - the tetrahedron, 1/6;
  - the octahedron with r = 1.5, 4.5;
  - the box with corner (1, -2, 3) and sides 2, 3, 4, 24 (the pin's `faceted.rs:173`);
  - each of these again shifted by (1048576.25, -3, 7.5), and a unit box at
    (1e9, -1e9, 5e8), 1;
  - a cylinder, refused by its first face (the pin's `:189` case).
- `scx-mesh/tests/weld.rs`:
  - the tetrahedron, cube and octahedron welded exactly to 4, 8 and 6 vertices, closed,
    satisfying Euler, and the same under `Within`;
  - numbering by first corner, and `-0` treated as `0`;
  - a cube soup with every corner jittered by up to `d/4`: 36 vertices exactly, and 8, closed,
    under `Within(d)`, each at its first corner's point; both welds idempotent;
  - a reordered soup (triangles reversed, corners rotated) giving the same classes under both
    modes;
  - single-precision duplicates of a cube near 1000: not 8 vertices exactly, 8 and closed
    under `Within(1e-3)`;
  - a chain of corners 0.9d apart: 3 corners (1.8d) are one class, refused later as a
    non-manifold vertex; 4 corners (2.7d) are `ClusterTooWide { vertex 0 }`;
  - `Collapsed`, `NonManifoldVertex`, `NonManifoldEdge`, `Winding` (a flipped face, a lone
    repeat), `OpenEdge`, `NotFinite`, and `WeldBelowResolution` for 1e-6, 0, -1, NaN and
    infinity, with the resolution itself accepted.

### Deviations from 78's shape, with for and against

- **`weld` takes `doc: &Document`.** 78 §3.6 writes `weld(soup, how)`. The resolution check on
  `Within` needs the document. For: the refusal is the one Fit uses, read from one place.
  Against: the exact weld does not need it. Alternative: `Weld::Within` built by a checked
  constructor taking the document.
- **`Collapsed { triangle }` is a refusal.** A triangle two of whose corners weld together is
  not listed in 78. For: the pin drops such slivers silently, and a dropped triangle changes
  the surface without saying so. Against: a mesh with slivers from an exporter is refused
  under `Within` rather than cleaned. A later `Weld` option could drop them and report them.
- **Names.** `TooLarge { triangles }` stands for 78's `TooManyTriangles` (it is the `u32`
  corner limit, not `MAX_TRIANGLES`). `NotFinite { at }` and `NonManifoldVertex { vertex }`
  are added. `DeviationBelowResolution` and `BadFacet` are not built yet, because ME11 and ME8
  own them. `MeshError` has only `Refused` for now.
- **Cost when points crowd.** Within `d` the box tree finds a handful of pairs per point, but
  points packed closer than `d` give quadratic pairs, and the width check measures every pair
  of a class that has no fast answer. These are bounded by the cluster itself (a class wider
  than `2d` is refused), but a soup with many points inside one `2d` ball costs `O(m²)` in
  that ball. A fix, if counts show it matters, is a cap on pairs per site as a budget refusal.
- **The `2d` boundary uses rounded arithmetic.** It uses the same rounded squared distance as
  joining. A class within an ulp of `2d` may go either way. This decides a refusal, not a
  geometric answer, so it is not routed through an exact predicate.

### Counts (1M-triangle UV sphere weld)

Measured on the 1M-triangle UV sphere (500,002 distinct points, 3,000,000 corners, release, best
of 5, one thread). Before: no weld existed, so there is no earlier cost to compare; the added work
is the weld itself.

| Mode | Box-tree pairs | Pairs within d | Vertices | Time per 1M triangles |
|---|---|---|---|---|
| `Exact` | none (one sort) | none | 500,002 | 564 ms |
| `Within(1e-5)` | 0 | 0 | 500,002 | 680 ms |
| `Within(1e-4)` | 7,152 | 6,000 | refused, `ClusterTooWide` | not timed |

At `1e-4` the polar rings hold points 3.9e-5 apart, so chains of them span more than `2d`: the
refusal is the intended answer, not a defect. Sites are the distinct bit patterns (500,002). The
box-tree pairs and sites were counted by a throwaway side-channel in the bench; no counter is in
the repo.

## LO3 as built (11-29)

`scx_local::replace_faces` is built for analytic faces among analytic neighbours. Faces are given new surfaces and the body is closed around them, with its topology kept: the faces, edges, vertices and loops stay, and only geometry moves.

Public API:
- `scx_local::replace_faces(&Brep, &[(FaceId, Surface)], &mut Cx) -> Result<Done<Replaced>, LocalError>` (since LOe; built returning `ReplaceError`). The body is read only, so a refusal leaves it as it was.
- Built with a local `ReplaceError { Refused, Unsupported, Defect, Stopped }`; LOe folded it into `LocalError` ("LOe as built").
- `ReplaceRefusal`: `Repeated`, `ConePastApex` (the pin's #21188), `SeamOpens`, `ClosesBand` (the pin's #19904), `GapDoesNotClose`.
- `ReplaceUnsupported`: `NotAnalytic` (a NURBS or procedural face, new surface or neighbour: LO3n), `TangentMeet`, `NoClosedForm`, `Collapsed`, `NonManifold`, `Seam` (a seam on a new sphere or torus), `Orientation`.
- Defects are `LocalDefect`s: `Absent`, `Curve`, `Surface`, `Pcurves`, `NoBox`, `Finish` (`ReplaceDefect` as built). A missing face is `LocalRefusal::NoFace` and another document `LocalRefusal::OtherDocument` (`NoSuchFace` and `Resolution` as built).
- `Replaced`, the uninhabited skip cause.

Behaviour. `G` is the set of replaced faces.
1. **Orient.** Each new surface is oriented by the old face, at the face's first vertex where both normals exist.
   - A cosine below -1e-3 reverses the new surface (`reversed(ParamAxis::U)`).
   - A cosine within ±1e-3 is `Unsupported::Orientation`.
   - The pin's WR-777 took the old face's middle instead. A vertex is on both closed forms here, so no projection is needed.
2. **Edges.** Every edge with a fin on `G` gets its curve from `scx_ssi::analytic::intersect` of its two faces' new surfaces, over a work box. The box is the body's box grown by its diagonal, by twice the farthest a vertex of `G` stands from its new surface, and by 1.
   - A pair with no closed form is `Unsupported::NoClosedForm`.
   - A seam of a cylinder or cone becomes the new surface's `u` start ruling. A seam on a plane is `SeamOpens`.
3. **Vertices.** Every vertex of a changed edge is put where one of its edges' curves meets a surface of one of its faces that the curve is not on (`scx_surface::intersect_curve`).
   - The curves are tried in order: an unchanged edge first, then a seam, then a new edge.
   - The surfaces of `G` are tried first, and the hit nearest the old point is taken.
   - The cone's apex is checked first (`ConePastApex`). The point must then lie on every one of its faces' surfaces within `res.xsect()`, or the result is `GapDoesNotClose`.
4. **Intervals.** Every edge of a moved vertex gets its interval between its new ends.
   - A changed edge takes the first section piece through both new ends. A tangent piece is `Unsupported::TangentMeet`.
   - No piece through the ends, a coincident pair, or ends that cross is `GapDoesNotClose`. A closed edge whose section is only points is `ClosesBand`.
   - Its curve is reversed where the tangent runs against the old edge, and a closed edge takes a full period.
5. **Finish.**
   - `write_pcurves` runs on every touched face.
   - `heal` runs with every untouched edge protected.
   - Then `finish`.
   - The result contract is not run (R11).
6. **Edge cases.**
   - A face given its own surface is no change, with no work.
   - A face named twice is `Repeated`.
   - A body made at another resolution is `LocalRefusal::OtherDocument`.

Decisions.
1. **No rounding bound on extrapolated points** (LO1's open question, decision 3).
   - For: analytic extension is the identity (LO1). Every new curve and vertex is a closed-form intersection or a curve-surface hit, so no extrapolated point exists to bound. NURBS neighbours are `Unsupported` by name.
   - Against: LO3n will extend NURBS faces by face-sized amounts.
   - Moves to: LO3n. There, the continued points come with an interval evaluation of the same blossom if a certified distance is needed.
2. **Topology kept; faces that vanish or appear are refused.**
   - For: the analytic cases of LO3's callers (offset a face, move a face, change a radius) keep their topology when the gap closes. A closing the topology cannot follow is a named refusal: `GapDoesNotClose`, `ClosesBand` or `ConePastApex`.
   - Against: a face moved far enough to swallow a neighbour (the pin rebuilds there) is refused rather than done. That is a later row's work, under the same entry.
3. **Orientation by a vertex normal, with a square-on case `Unsupported`.**
   - For: a vertex lies on the old surface and on the new one's closed form, so the comparison is exact and needs no projection.
   - Against: a new surface square to the old at every vertex has no sense to follow. It is named, not guessed. 78 does not list it; it is added here.
4. **The vertex curve order: unchanged edge, seam, new edge.**
   - For: an unchanged edge's curve is exact already, so the vertex lands on it with one curve-surface hit, and the unchanged neighbour keeps its curve bit for bit.
   - Against: where every edge at a vertex changes, the vertex comes from a new section meeting a third surface. That is still exact, but it is one SSI curve deeper.
5. **The error type is local** (`ReplaceError`, like LO9's `DomeError`), not 78's shared `LocalError`.
   - For: LO2 owned `error.rs` while this was built, and a local type kept the branches apart.
   - Against: 78 names one error for scx-local. LO2's `LocalError` is now on main, so `ReplaceError` and `DomeError` fold into it in one follow-up.

Tests: `crates/scx-local/tests/replace.rs`, 14 tests. Volumes come from `scx-mass`, standing from `scx-check`.
- A box top moved to a parallel plane, at d = 3, -4 and 0.5: the volume is `100(10 + d)`, the body is a valid solid, it has 6 faces and 12 edges, and the work is 8.
- A box top whose new plane's normal points inward is turned by the old face (volume 1200).
- A box top and a side together (10·12·13).
- A cylinder wall to radius 7.5 and to radius 3 (`πr²·10`, work 4).
- A cylinder cap moved (`π·25·14`).
- A cylinder wall to a frustum (`πh/3·(25 + 15 + 9)`).
- A face given its own surface: no change, work 0.
- Refusals:
  - A top moved below the bottom: `GapDoesNotClose`.
  - A cone past its apex: `ConePastApex`.
  - A cone closing the top rim: `ClosesBand`.
  - A seam on a new plane: `SeamOpens`.
  - A face named twice: `Repeated`.
- Unsupported:
  - A NURBS surface: `NotAnalytic`, by name.
  - A side replaced by a cylinder tangent to its neighbour: `TangentMeet`.
- No test is removed.

Work added: none on any existing path; only `replace_faces` does work. Per call, the work is one SSI call per changed edge and one curve-surface call per moved vertex (reported as `Report` work). That count is:

| Case | SSI | curve-surface | Faces given pcurves |
|---|---|---|---|
| Box top | 4 | 4 | 5 |
| Cylinder wall radius | 2 | 2 | 3 |

The pin's replace runs an extended whole-body offset and checks the body's standing before and after. Here, only the touched faces get pcurves, and only the touched edges are healed.

Open questions:
- Fold `ReplaceError` (with LO9's `DomeError`) into LO2's `LocalError`: done by LOe.
- Topology changes (a face that vanishes or a new face), under LO3 or a later row.
- Seams on a new sphere or torus, and collapsed edges (poles) on a moving face, are `Unsupported`. They are taken up when LO10's count shows them.
- `Orientation` is beyond 78's list. It should be confirmed or folded into a refusal.

## SH1 as built (11-29)

Branch `sh1`. `scx-sheetmetal` depends on `scx-planar` and `scx-num` (allowed edges: planar, algo;
algo is added by SH4 when the box tree is first used, not before). About 1,300 lines with tests.

**What it is.** `Sheet::new(thickness: Length, rule: BendRule, roll: RollNeutral, parts: SheetParts)
-> Result<Sheet, Refusal>` is the one gate. A `Sheet` that exists is immutable and has passed every
check; its parts (`Panel`, `Joint`, `Anchor`, `Bend`, `Rip`, `Corner`, `Cut`) are plain data until
they are given to it. The checks run in a documented order and the first failure is the one
returned: work limits, thickness, each panel, each joint (anchors, panels, kind), corners and cuts.

- `PanelId`, `JointId`: `u32` newtypes, `new(index)`, `index()`, `Display`. `Sheet::panel_ids()`
  and `joint_ids()` give them in order. A sheet that does not have the id answers `NoPanel` or
  `NoJoint`.
- `Material { Inside, Outside }` replaces `material_inward: bool`; `BendSide { TowardMaterial,
  AwayFromMaterial }` replaces `toward_material: bool`.
- `BendRule` (K from 0 to 1, checked where made) and `RollNeutral` (the same bounds; `Default` is
  0.5; Q9). `RollNeutral::neutral_offset(material, thickness)` is the closed form SH2's chart
  reads: `+K T` outside, `-(1-K) T` inside. `BendRule::allowance(bend, thickness)` is `θ(R + K T)`;
  `Bend::setback(thickness)` is the pin's.
- `Refusal` is the pin's, kept `Copy`, with ids in place of `usize`. `SheetError { Refused,
  Unsupported(SheetCause) }` wraps it with `kind()` (01 §5: `TooLarge` is `Exhausted`).

**Truth.** The rule refusals are judged against the stated bounds, not the pin's output: thickness
must be above 0 and finite (NaN, 0, -0, negative, both infinities, `-MIN_POSITIVE` refused;
`MIN_POSITIVE` builds); K must be in the closed interval [0, 1] (NaN, -0.1, 1.5, `1 + ε`, both
infinities refused; 0 and 1 build and the bracket's zone is `θ(R + K T)` wide at both, the pin's
closed form). The same bounds apply to the roll K. The pin's own cases are a subset. Setback is
checked against `(R+T) tan(θ/2)` and `R tan(θ/2)`.

**Choices, with cases for and against.**

1. *Plain data parts and one gate, or validating constructors for each part.* Chosen: one gate.
   For: every refusal names a `JointId`/`PanelId`, which exists only once the part sits in a
   sheet; no state is checked twice; the sheet is the only type develop and fold take. Against:
   a loose `Bend` with NaN fields can be held; it cannot reach develop. Adversary: constructors
   would make `Anchor` unrepresentable when non-unit, but then `NotUnit` loses its joint id and
   zero-length directions need a second error type.
2. *`RollNeutral { pub k }` (the plan's shape) or a private field behind `new`.* Chosen: private
   with a checked `new` and `Default`. For: a roll K of 7 or NaN is then no sheet, with
   `RuleRefusal::RollK` (new, an extension of the pin's `RuleRefusal`), instead of reaching a
   chart. Against: one line longer than the plan's struct.
3. *Where thickness is checked.* Thickness stays a `Length` on `Sheet::new` (checked there,
   `Thickness`); the K values are checked where `BendRule` and `RollNeutral` are made, so
   `RuleRefusal::KFactor` is returned from `BendRule::new` rather than `Sheet::new`. Against: the
   pin refused both from `develop`. For: the sheet is never built with one, so fold and develop
   cannot meet it.
4. *Panel region.* `Option<scx_planar::Region>` for now (lines and arcs, validated). The pin's
   `Region2` holds conics and cubics; SH2 decides how far to widen it (Q10), and `Panel` may
   gain a variant then. Rip `curves` (exact edge segments) are left out for the same reason; SH2
   adds them with its 2-D curve kinds.
5. *`ZoneEnds` carries `length`* (the pin's `Bend.length`): it is what the zone ends are
   measured within. Radii, lap, relief and corner sizes are `Length`; angles and surface
   parameters stay `f64` (there is no angle type in `scx-num`).
6. *`SheetError::Defect` is not built.* Nothing in SH1 can fault; SH3 adds it with the first
   code that can (the enum is `#[non_exhaustive]`). `Unsupported(CurvedAcross)` is defined for
   SH3's `panel_across`.
7. *Extensions to `Refusal`* beyond the pin: `NoJoint` (a corner naming a missing joint, which the
   pin indexed unchecked) and `RollK`.

**Not in SH1.** `Lap::cuts` (the miter's closed form) moves with SH3, which reads it; charts,
Hermite, develop, fold, 2-D curve kinds; `ConeApex`, `CutUnplaced`, `ConeSpiral`, `Rip*Outline`,
`TornEnd`, `OutlineEnd`, `OutlineFit`, `NoFrame` and `Roots` are carried as variants for the rows
that raise them.

**Work added.** None on any existing path (a new crate's first code). `Sheet::new` is linear in
panels, joints, corners and cuts; at the work limits (10,000 panels, 20,000 joints) the tests
build in under a second.

## LOe as built (11-29)

scx-local has one error type, as §2.6 planned: `dome` and `replace_faces` return `LocalError` like `remove_faces` and `untrim`. `DomeError`, `ReplaceError` and `ReplaceDefect` are gone.

Shape:
- `LocalError { Refused(LocalRefusal), Unsupported(LocalCause), Defect(LocalDefect), Stopped }`. `kind()` stays computed: `Stopped` is `ErrorKind::Cancelled`, new with the fold.
- A cause any operation can meet is a variant of the shared enum, once:
  - `LocalRefusal::NoFace(face)` replaces `DomeRefusal::NoSuchFace` (which named no face) and `ReplaceRefusal::NoSuchFace`.
  - `LocalRefusal::OtherDocument` replaces `ReplaceRefusal::Resolution`.
  - `LocalDefect` gains `Curve`, `Surface`, `Pcurves` and `NoBox`. With its `Full`, `Absent` and `Finish`, these replace the dome's and the replacement's copies. `Finish` holds the cause unboxed, as LO2's did.
- An operation's own causes stay typed, nested as one variant per operation:
  - `LocalRefusal::Dome(DomeRefusal)`, `LocalRefusal::Replace(ReplaceRefusal)`.
  - `LocalCause::Dome(DomeUnsupported)`, `LocalCause::Replace(ReplaceUnsupported)`.
  - `LocalDefect::Dome(DomeDefect)` (`Absent` of a cap part, `Nurbs`, `Surface`, `Lineage`, `Orientation`). The replacement has no defect of its own left.
- `DomeError::Unproven { edge, limit }` becomes `DomeUnsupported::Unproven { edge, limit }`, kind `Unsupported`. The limit is the kernel's fixed one, not the caller's, so it is not `Exhausted`.
- `From` impls lift each per-operation enum, `TableFull`, `Absent`, `CurveError` and `SurfaceError` into `LocalError`. `SurfaceError::Stopped` lifts to `Stopped`, so `?` works throughout.
- `LocalRefusal` loses `Copy`, since `ReplaceRefusal` holds face lists. It keeps `Clone` and `Eq`.

Decisions.
1. **Shared causes flat, operation causes nested.**
   - For: a caller matching "no such face" or "stopped" matches one variant whatever the operation. A caller handling one operation's refusals matches its enum, and each enum's variants stay named as built.
   - Against: two places to look. The rule is simple, though: a cause that two operations share goes up into the shared enum.
2. **No `Exhausted` for the star proof.** See the shape above.

Tests:
- `tests/dome.rs` and `tests/replace.rs` now match `LocalError` paths.
- One test added, `replace.rs` `errors_are_the_crates_one_type_with_computed_kinds`: a missing face is `LocalRefusal::NoFace` with kind `Refused`, a NURBS surface has kind `Unsupported`, and `Stopped` has kind `Cancelled`.
- No test is removed.

Work added: none. Only types change, and no computation is added or removed on any path.

## SH2 as built (11-29)

Branch `sh2`. `scx-sheetmetal` gains four modules: `seg` (the 2-D segment kinds and their
measures), `outline` (the sheetmetal region type), `hermite` (the proof, public) and `chart`
(plane, roll, cone). Still depends only on `scx-planar` and `scx-num`. About 2,000 lines with
tests.

**What it is.**

- `Seg { Line, Arc, Conic, Cubic, Bezier }` (`#[non_exhaustive]`). Ends are data, never
  computed: `point_at(0)` and `point_at(1)` give them back exactly. An arc carries its centre,
  ends and a `Sense`, as planar's arc does; a Bézier carries a `Vec` of degree 1 to
  `MAX_BEZIER_DEGREE` (9). `check() -> Result<(), SegFault>` (`NotFinite`, `Degenerate`,
  `ArcRadius` past `ARC_RADIUS_TOL` = 1e-9 relative, `Weight`, `Degree`), `start`, `end`,
  `reversed`, `derivative`, `split_at` (the cut point written once, so the halves meet
  exactly; a conic's halves are put back in standard form), `hull` (an arc's axis extremes
  included), `control_points`.
- Measures carry a proved rounding bound: `Measure { value, within }` with `plus` and
  `sign() -> Option<bool>`. `area_term` is Green's term in closed form for every kind (a
  conic's by the pin's `conic_factor`, with acosh taken through `ln`); `length(tol)` is closed
  form for a line and an arc, and for the curved kinds is enclosed between chord and control
  polygon, halved evenly until the two meet within `tol` or at 4,096 pieces (`within` says how
  close it came).
- `Outline { outer, holes }` (private fields; `new`, `outer`, `holes`, `loops`, `area`,
  `TryFrom<&scx_planar::Region>`, a whole circle becoming two arcs from its seam). `new` checks
  every segment, exact closure, and decides each loop's direction by its area, turning a loop
  given the other way round; `OutlineError { in_loop: LoopId, at, fault: OutlineFault { Empty,
  Seg, Open, Undecided } }`.
- `hermite`: `ROUNDING` (64ε), `MAX_PIECES` (2¹⁴), `Rates` and `rates(&Seg)` (the four
  derivative bounds and the slack of reading the segment), `fourth` (Faà di Bruno),
  `remainder` (`h⁴/384 · f⁗`), `even_steps`, `nodes` (even steps, then halving where a step
  misses), `cubic` (the Hermite piece).
- `Chart { Plane, Roll { radius }, Cone { shift, scale } }`, made by `Chart::of(&Surface,
  thickness, RollNeutral)` or `Sheet::chart(id)`; `point`, `param`, `push`, `follow(&Seg, Aim)
  -> Followed { segs, deviation }` and `flatten(&Outline, Aim) -> Flat { outline, from,
  deviation }`. `Aim` is a checked distance, 1e-4 mm by default (the pin's `CHORD_TOL`).
- `Panel.region: Option<Outline>`, `Cut.region: Outline`, and `Rip.curves: (Vec<Seg>,
  Vec<Seg>)`, the exact edge segments on each side. `Sheet::new` checks the curves: not finite
  is `RipNotFinite`, any other fault or a gap between consecutive curves is the new
  `JointRefusal::RipCurve`.

**Every curve on a cone through the proof.** A line of one angle (a ruling) maps to a line and a
line of one distance (a ring) to arcs about the apex of at most a half turn each (falling to the
proof where a tiny turn's ends do not read back as that turn). Every other segment is followed by
cubic Hermite pieces: the step count starts at `even_steps` of the whole segment's bound, and
any step that misses is halved, each step's bound taken with the distance from the apex over that
step. A line's fourth derivative uses the closed form `|sΔy|³ √((sΔy)² R² + 16 Δx²)`; any other
segment composes its `Rates` with the chart's `g_k = s^{k-1} max(sR, k)`. `deviation` is the
largest proved bound, slack included. No chords anywhere.

**Truth.** Judged against closed forms, not the pin's output.

- A line across a cone (scale ½, from (100, 0) to (200, 1)) is the spiral `r = 100 + 100t`,
  `θ = t/2`: 7 pieces, bound 5.59e-5 (6 pieces would give 1.04e-4), each checked at nine points
  against the spiral at the same place; worst seen within the bound. One chord would be 13.22 mm
  off.
- The quarter circle as a rational quadratic: rates 4.11882, 12.2289, 50.865, 290.12 (derived in
  the test's doc); `remainder(1/32) = 7.21e-7`, `remainder(1/16) > 1e-5`; halving from one step
  gives 32 pieces, even steps 17 (bound 9.05e-6); every piece checked against the closed form at
  the same parameter and against the unit circle.
- Slack: the 2-D adaptations of the pin's three cases (line 10·ROUNDING, arc, quarter conic
  `4(2+√2)·ROUNDING`).
- An arc on a cone against `F(100 + 10 cos φ, 10 sin φ)`; a ruling-and-ring region against the
  annular sector's area `½ · 1.5 · (82² − 52²)`; a roll's half circle as conics on the ellipse
  `((x−10)/3)² + ((y−4)/12)² = 1`, area 18π; the plane chart the identity; the apex refused; the
  piece limit recording a bound above the aim.
- Segments: the unit circle's area π, the quarter wedge π/4, a square less a disc `1 − π/16`,
  lengths π/2, π, 3 and 5 inside their enclosures; ends, splits and reverses exact; each
  `SegFault` and `OutlineFault` named; a planar circle converts to two arcs.

**Choices, with cases for and against.**

1. *Region type (Q10): widen `Panel.region` to planar's `Region`, or a sheetmetal type.* Chosen:
   the sheetmetal-owned `Outline` for `Panel.region`, `Cut.region` and the flat output. For: the
   pin's panels and cuts are free-form (conics, cubics, Béziers), which planar's `Region` (lines,
   arcs, circles) cannot hold; one type serves as input and as the flattened output, whose cone
   pieces are cubics; Q10's ruling keeps the types in sheetmetal until a second caller wants
   them; planar regions still come in through `TryFrom`. Against: `Outline` does not check
   crossings, touches or nesting as `Region::new` does, so a self-crossing outline is held (SH4's
   crossing code is where it would be caught); flat cubics cannot go straight into planar
   Booleans; planar has its own curve type coming (`Curve2`), and two 2-D segment enums may need
   to merge later.
2. *Arcs carry their ends as data* (the pin carries angles). For: exact joints survive every
   point map; the same shape as planar's arc. Against: an arc's angles are recomputed by atan2
   where needed, and the ends must lie on one circle within `ARC_RADIUS_TOL`.
3. *Length enclosed rather than Gauss-Legendre.* For: a stated bound. Against: chord and polygon
   close as h², so 1e-12 is out of reach (4,096 pieces reach about 1.5e-8 on the quarter circle);
   `within` reports it honestly.

**Deviations from the pin.**

- No 3-D `smooth_pieces`: the proof runs on 2-D segments through the chart.
- No chords on a cone; no `PARAM_TOL` (rulings and rings are exact equalities, anything else
  goes through the proof).
- At `MAX_PIECES` the bound reached is recorded (owner rule 11-26) instead of `ConeSpiral`;
  `ConeSpiral` now means only that no finite bound was had.
- `nodes` starts from an even count: 17 pieces for the quarter circle against the pin's 32 from
  halving one step (both tested).
- Slack's levels factor is 2·degree (de Casteljau) instead of the pin's 5·p (which counted knot
  insertion, absent for a 2-D segment): the quarter conic's slack is `4(2+√2)` against the pin's
  `10(2+√2)` rounding units.
- No tangent fallback to the X axis and no `closest_param` (SH4).

**Work added.** On existing paths: `Sheet::new` checks each rip's curves, one `check` per curve
and one point comparison per joint between curves; with no curves (every existing caller) it is
one emptiness test per rip. Nothing else on an existing path changes. The proof's cost per curve,
against the pin (release build on a loaded box, load about 60, so times are indicative; aim
1e-4 mm, 2,000 repetitions each):

| curve on a cone | pieces (proved) | bound | pin's chords | time per curve |
|---|---|---|---|---|
| line (100,0)–(200,1), scale ½ | 7 | 5.59e-5 | 7 (same proof) | 1.6 µs |
| arc r 10 at x 100, quarter, shift 1 | 73 | 9.64e-5 | 556 | 24 µs |
| arc r 50 at x 500, half | 909 | 9.99e-5 | 1,111 | 172 µs |
| arc r 5 at x 50, three quarters, scale 0.7 | 139 | 9.74e-5 | 1,667 | 32 µs |
| conic quarter r 20 at x 200, w √½ | 396 | 9.91e-5 | 3,954 | 43 µs |
| conic w 3 at x 100 | 651 | 9.98e-5 | 3,013 | 66 µs |
| cubic S at x 100, span 30 | 285 | 9.94e-5 | 4,096 (cap) | 53 µs |

The pin's chord counts are its own formula (`polyline(CHORD_TOL / reach)`), which had no proof
behind it; the pieces are fewer in every case and each is proved. About 0.2 µs per piece.

**Open questions.**

- The whole segment's `Rates` are used on every sub-step, which is pessimistic for a conic of
  uneven weight (the w = 3 case); splitting first and taking rates per part would cut pieces.
- A cone's flat wider than a full turn overlaps itself; nothing checks it (SH4 or develop).
- `Outline` holds crossing loops (choice 1).

## SH3 as built (11-29)

Branch `sh3`. `scx-sheetmetal` gains three modules: `rigid` (`Rigid2`), `bend` (`JointFrame`,
`Side`, `BendMap`) and `develop` (`develop`, `Development` and its records). `chart` takes rates
per part (SH2's first open question). Still depends only on `scx-planar` and `scx-num`. About
1,800 new lines with tests.

**What it is.**

- `Rigid2` (private fields, finite by construction): `IDENTITY`, `new(angle, shift)` and
  `onto(from, from_dir, to, to_dir)` (both `Option`), `angle`, `shift`, `vector`, `point`,
  `then`, `inverse`, `seg` (exact for every kind: an arc's centre moves with its ends and keeps
  its sense, a conic keeps its weight) and `outline`.
- `JointFrame` (a joint in the flat: the `a` anchor, the joint's direction, the way toward `b`):
  `from_a`, `from_b`, `place_a`, `place_b`, `at`, `read`. `BendMap::of(bend, T, rule)` (a bend
  at its sharp; `None` for a hem): `in_zone(past) = (R + K T) atan(past / r)`, `bounds` (its
  first four derivatives' bounds), `carry` and `carry_rate` for `Side::A` or `Side::B`. Built
  and tested here; its reader is SH4's free-end relief.
- `develop(sheet, anchors: &[(PanelId, Rigid2)], aim: Aim) -> Result<Development,
  SheetError>`. In order: anchors checked (`NoPanel`, the new `Refusal::AnchoredTwice`); the
  parts SH4 builds refused (below); every panel flattened by its chart and the anchors moved
  with it; each joint's offset (`allowance − 2 setback` for a bend, 0 for a seam, none for a
  rip); the panels ranked once by area (each computed once), name, id; a breadth-first walk
  per piece from its anchored panel in rank order, then from the best-ranked unplaced panel at
  the identity; free pieces laid beside the held ones, left to right, lowest edges level,
  `max(10 T, PIECE_GAP)` apart; then each joint: a loop's `Mismatch { joint, distance, angle }`
  where a bend or seam was not followed by the walk, and a bend's zone and trims; then the
  sheet's cuts by their panel's placement.
- `Development` (private fields): `placement(id)`, `placements()` (every panel has one),
  `panel(id) -> Option<&FlatPanel>` (none for a panel with no region), `pieces()`,
  `anchored()`, `zones()`, `trims()`, `loops()`, `cuts()`, `deviation()` (the charts' largest
  proved bound). The records are plain data: `FlatPanel { outline, from: Vec<Vec<EdgeFrom>> }`
  (`EdgeFrom::Own(index)`, `#[non_exhaustive]` for SH4's rip edges), `Zone { joint, region,
  near, far, panels }`, `Trim { panel, joint, region, line }`.
- `Lap::cuts(turn, T) -> (Length, Length)` in closed form (moved from SH1): a mitre cuts both
  sides `(gap/2 + max(σ T sin(θ/2), 0)) / |cos(θ/2)|`, nothing at a lean of `LAP_ALONG_TOL` or
  less; `Cut(a, b)` is `(a, b)`.
- `Sheet::new` also refuses a `ZoneEnds` edge that ends before it starts.
- Errors: `SheetCause::{Rip, Relief, Corner, CurveInBand}` (stepping stones for SH4) and
  `SheetError::Defect(SheetDefect::{Zone, Trim})` for a zone or trim that fails its own outline
  check (01 §5's method fault).

**Rates per part (SH2's open question 1).** A curve on a cone other than a line or an arc is cut
in halves (`Seg::split_at(0.5)`) while the halves' own starting counts, each from its own
`Rates`, sum to fewer than the whole's, at most `MAX_CUTS` = 8 deep. Each part is proved alone
against `aim` less what its cuts carried: each cut's rounding is generously `8 · ROUNDING` of
the furthest control point times the chart's rate (`cut_slack`), and that times the depth is
added to the part's recorded deviation. Lines and arcs, whose rates are even, stay whole.
Release build on the main box (load about 13), aim 1e-4 mm, the SH2 rows:

| curve on a cone | pieces before | after | bound after | time before | after |
|---|---|---|---|---|---|
| line spiral | 7 | 7 | 5.59e-5 | 1.42 µs | 1.37 µs |
| arc r 10 quarter | 73 | 73 | 9.64e-5 | 15.0 µs | 12.2 µs |
| arc r 50 half | 909 | 909 | 9.99e-5 | 174 µs | 146 µs |
| arc r 5 three quarters | 139 | 139 | 9.74e-5 | 36.6 µs | 22.3 µs |
| conic quarter w √½ | 396 | 160 | 9.87e-5 | 46.0 µs | 41.7 µs |
| conic w 3 | 651 | 127 | 9.88e-5 | 69.3 µs | 41.3 µs |
| cubic S | 285 | 159 | 9.98e-5 | 56.2 µs | 52.9 µs |

The w = 3 row takes a fifth of the pieces in 60% of the time. The line and arc rows run the same
code as before (their time differences are load). Every curve's bound stays proved: each part's
bound is its own proof plus the slack its cuts carried.

**Truth.** Judged against closed forms (`tests/develop.rs`), the pin's fixtures with its numbers
recomputed:

- The L bracket (quarter turn at its sharp, `R` 2, `T` 2, K ½, the flange drawn in its own
  turned chart): the setback is `(R + T) tan(π/4)` = 4 and the zone `BA = 3π/2`, so the flange
  starts at `8 − BA` (the bend deduction `2 · 4 − BA`); one zone from 4 to `4 − BA`, area
  `100 BA`; the base's trim from its tangent line past the sharp, the flange's past both its
  ends; no loops; deviation 0.
- Either root: the base placed from the flange is the flange placed from the base, undone, to
  1e-12.
- The hem (half turn at its tangent lines, `R` 0.01): the flange starts `π (0.01 + K T)` on; at
  its sharp the sheet is refused.
- A slanted zone end: the trapezium `BA (90 + 95) / 2`. A notched end: the kept tail's trim runs
  past the panel; with no relief it stops at the zone's ends.
- The ring of four walls: one loop at joint 2, distance `4 (40 + BA − 8)`, angle below 1e-12;
  three joints, no loop.
- The roll: the wall at `40 + π/2 (r + K T) + 30` with the material outside, `r − (1 − K) T`
  inside. The cone: two arcs at `90 + d` and `40 + d`, `d = K T / tan ½`, sweeping `±2π sin ½`,
  and its rulings single lines. The tube of two half rolls: one loop; a rip is `Rip(1)`.
- Free pieces beside the held one, `10 T` on and level; the most material keeps the frame with
  no anchors. A cut moves with its panel.
- `BendMap`: the sharp lands at the zone's middle (`3 atan 1 = BA / 2`) from either side, each
  tangent line on itself, a rate stretched by `3/4` across at the tangent line. `Lap::cuts`:
  `T + gap/√2`, `gap/√2`, `gap/2`, 0 at a half turn. `Rigid2` exact on all five kinds and
  undone. Each refusal and each stepping stone named.

**Choices, with cases for and against.**

1. *`aim` a parameter, no `Cx`.* The plan's signature takes `cx: &mut Cx`, which lives in
   scx-brep, above this crate's layer. For: the crate stays at layer 4, and the only thing
   develop needs from a context is the cone's aim. Against: no budget or cancellation; the
   piece limits (`MAX_PIECES`, `MAX_CUTS`) bound the work instead. Adversary: a sheet of many
   cone panels cannot be cancelled mid-way; it is linear in the panels and each is bounded, so
   a caller holding a `Cx` can check it between calls. Revisit if a budget enters scx-algo.
2. *Rates per part by halving.* For: 5× fewer pieces on w = 3, every bound still proved, no
   change for lines and arcs. Against: the proof of a cut curve no longer matches the pin's one
   piece list; the cut slack is a generous bound, not a measured one. Adversary: a curve whose
   halves never get cheaper is tried once per level at most (the split stops at the first level
   that does not help).
3. *`AnchoredTwice`.* The pin took the last anchor of a panel named twice. For: two frames for
   one panel are a caller's mistake, never a choice. Against: one more refusal.
4. *Every panel has a placement.* For: `placements()` is a plain slice; a panel with no region
   still carries its joints and is placed by them. Against: none found; the pin's `Option` was
   never `None` after layout.
5. *`Development` private, its records plain data.* For: the development is a result (no
   setters, nothing to keep consistent by hand), its records are values the reader takes apart.
   Against: accessor boilerplate.
6. *A closing joint with no frame refuses (`NoDirection`) rather than being skipped.* For: a
   silent skip would drop a mismatch. Against: unreachable for a checked sheet (anchor
   directions are unit), so it is defensive.
7. *Ranking once.* `most_material` re-ran per piece in the pin; ranked once it is `O(P log P)`,
   with the id as the last tie so nothing depends on order but that tie.
8. *Stepping-stone causes until SH4* (`Rip`, `Relief`, `Corner`, `CurveInBand`). For: SH3 never
   returns a half-built flat (the pin dropped what it could not cut). Against: four variants SH4
   removes; `CurveInBand` only for curves other than lines and arcs, whose band extents are
   closed form here.
9. *`SheetDefect`.* A zone or trim built from checked parts that fails `Outline::new` is the
   method's fault, never the sheet's. Against: unreachable in the tests (it is the check on the
   method).
10. *`ZoneEnds` order.* An edge ending before it starts made an inside-out zone; refused at
    `Sheet::new`.

**Deviations from the pin.** `Cx` left out (choice 1); `aim` added. The free-end relief
(`Relief::Outline`) and the rest of the reliefs, rips and corners are refused (SH4). A trim
against an arc's band uses the arc's extremes along the joint only where its centre lies in the
band (closed form otherwise); curves refuse. Rates per part (choice 2).

**Work added.** No existing path changes except `Sheet::new`'s two comparisons per bend
(`ZoneEnds` order) and the chart's split test on curves other than lines and arcs, which pays
for itself on every row measured (table above). `develop` is new: one flatten per panel, one
area per panel, one sort, a linear walk, two panels read per joint. No quadratic loop.

**Open questions.**

- A cone's flat wider than a full turn still overlaps itself unchecked (SH4).
- `MAX_CUTS` = 8 is not tuned; only the SH2 rows were measured.

## TA1 as built (11-29)

`scx-planar` gains `offset` (`src/offset.rs`): the exact planar offset of a line and arc region
up to its first event, and the closing that TA2 builds on.

**API.** `Draft::new(angle) -> Result<Draft, OffsetError>` (`angle()`, `slope()` = tan θ);
`Corner { Extend (default), Tangent, Round }`; `offset(&Region, Draft, Corner) -> Offset`;
`Offset::first_event() -> Option<&Event>`; `Offset::section(height) -> Result<Section, OffsetError>`.
`Event { height, bracket, proved, kind }` with `EventKind { Apex { point }, Ridge { from, to },
WallsMeet { at, between }, Apart { at, between } }` (non-exhaustive; `between` names the
as-given segments). `Section { outer, holes }` holds `Segment`s. `OffsetError { AngleOutOfRange,
HeightOutOfRange, PastEvent }`, all `Refused`. Height 0 returns the region's own loops.

**How it works.** Each segment moves left of its oriented direction by d = h·tan θ (positive
inward, as the pin): a line to n·x = c + d, a circle to ρ = r − s·d. Each corner is decided once
from its turn: smooth (vertex moves along the normal), overlap or `Extend` (the carriers' meet, on
the branch through the corner), or a gap filled by `Corner` (`Round`: a circle of radius |d| at
the corner; `Tangent`: the arc's end tangent lines). Every event is a root of a polynomial of
degree at most 2 in d: a piece shrinking to nothing, a vertex reaching another piece, two
pieces touching, a meet's two branches parting, a radius reaching 0. Roots are closed form
(stable quadratic, two Newton steps), certified by an interval sign change on a widening
bracket (`proved: true`) or as a pseudo-zero where the interval value holds 0 (`proved:
false`). Candidates are tried in order of height; the first whose moved positions really meet
within the resolution is the event. At that height a single ring whose vertices all lie within
the resolution of a point is an `Apex`, and of a segment is a `Ridge`.

**Truths (tests/offset.rs, 16 tests).** The square of side a is the square of side a − 2h·tanθ
at h; a disc's radius reaches 0 at r/tanθ; the 3-4-5 triangle at 45° closes at its incentre
(1, 1) at h = 1 (issue_1449:215-216), and a scalene one with `Round`; the strip closes on its
ridge at b/(2t), a − b long; the 2 × (2 + δ) rectangle closes at 1 on a ridge δ long, an apex
when δ is below the resolution (:340); the quarter disc closes at its inscribed centre under all
three corners (:322); a circular segment closes at its inscribed circle; an outward rectangle
keeps its corners (and grows four quarter arcs under `Round`); the half disc drafted outward
keeps 2, 4 or 4 pieces under `Extend`, `Tangent`, `Round` with closed-form corner points; a
concave arc corner parts under `Extend` at (√50 − 5)/2/tan30° and never under the gap rules;
a hole meets the outer loop; a disc hole touches the outer side; a notch vertex splits the far
side; the angle and height refusals. All are judged against closed forms, not the pin.

**Cost** (release, this machine, throwaway timers not committed). `offset` with its event
search: triangle 2.3 µs, square 6.5 µs, quarter disc 4.1 µs, 16-gon 56 µs, 64-gon 0.92 ms,
256-gon 14.7 ms. One candidate (three evaluations, roots, polish) costs about 0.23 µs; an
n-gon has about n² candidates. `section` costs 0.1 µs to 3.9 µs. There is no scx code before
this to compare with; the pin's sweep evaluates the profile at 64 heights.

**Decisions** (each with the case for and against).

- *`Corner` has three variants, `Extend`, `Tangent` and `Round`*, against §5's `{Extend,
  Round}`. For: the pin's line-arc gap is the tangent extension, and TA2's walls need it to
  match the pin's faces; one enum is the single source. Against: one more variant for TA2 to
  build walls for.
- *A local `Draft` type, not `num::Angle`*, which does not exist. For: the range rule lives in
  one constructor. Against: a later shared angle type would replace it.
- *First event only.* For: TA1's scope, and TA2's multi-event case is the `WallsMeet` refusal
  (WR-571). Against: continuing past a split needs a restart from the section, which TA2 or
  later will add.
- *Events beyond the pin's apex and ridge* (split, touch, apart, radius) are found and named.
  For: missing one gives a self-crossing section; the pin's sweep can miss them. Against: more
  candidates per call.
- *Certify by sign change, or pseudo-zero; verify by float positions within the resolution.*
  For: a near-tangent touch has no sign change, and the position check rejects roots of the
  carriers that are not on the pieces. Against: verification is a float test at the resolution,
  not a proof (open point below).
- *A condition that already holds at height 0* (an inserted gap piece at its own corner) has its
  root at 0 taken as exact, so rounding cannot split it into roots ±√ε away. Against: a real
  event within rounding of 0 is lost, which is below the resolution anyway.
- *No candidate past the reach where 64ε·|d| exceeds the resolution.* For: there a meeting
  cannot be told from a near miss (an outward half disc gave a pseudo-zero at 7·10¹⁷).
  Against: a reach limit of about 4.5·10¹⁰ at the default resolution.
- *All pairs, O(n²) candidates.* For: simple and exact. Against: 14.7 ms at 256 sides; a box
  tree over the swept pieces is the follow-up.
- *Closing tolerance is the resolution* where the pin uses its own reach. For: one tolerance
  named by the region. Against: a near-square rectangle closes as an apex, not a short ridge,
  when δ is below it.
- *A corner is smooth when its turn is within tol/diameter.* For: scale-free. Against: a
  heuristic constant at the boundary.
- *No preview API for the app yet*; `section` is the source.

**Open.** Should verification be certified (interval positions) instead of float within the
resolution? Should the box tree come before TA2 or after a profile of real taper inputs?

## ME11 as built (11-29)

`scx-mesh` has the two-sided distance proof of §3.6 and R13. It is new code; nothing in the crate measured distance before, so every count below is added work.

What was built:
- `closed.rs` (private): closed-form point distances, each an enclosure `Reach { lo, hi }`. To a segment, a triangle (Ericson's regions), a plane, a cylinder, and an arc of a circle (foot point when it falls on the arc, ends otherwise).
- `distance.rs` (private, re-exported):
  - `vertex_distances(mesh, body, stop) -> Result<Vec<Distance>, MeshError>`: each vertex's enclosure to the body. One box-tree query per vertex, then a closed form per near face: the face's surface when the foot is inside the face (by `contains_uv`), else its edges. Warm-started from the previous vertex's bound.
  - `face_to_mesh(body, mesh, Aim, &mut Budget, &Stop) -> Result<Proof, MeshError>`: one-sided Hausdorff from the faces to the mesh by branch and bound. Pieces are uv cells of a face (a convex polygon plus σ, the cell's sagitta). A piece's upper bound is the smaller of a Lipschitz bound (probe distance plus the piece's radius) and a clip bound, plus the pad and the face's accuracy. Its lower bound comes only from genuine probes. A max-heap by upper bound (then sequence number) splits the worst piece until the aim is met.
  - `mesh_to_mesh(from, to, ...)` (pieces are triangles, split at the midpoint of the longest edge) and `mesh_hausdorff(a, b, ...)` (both ways on one budget), for ME7.
  - `prove_fit(mesh, body, Fit, &Document, ...)`: both sides against a stated `Fit { deviation }`.
  - `Aim::{Below(d), Within(w)}`; `Distance { lower, upper }`; `Proof::{Proven { deviation, lower }, Exceeds { at_least }, Unproven { why }}`; `Short::{Exhausted(Exhausted), PieceLimit, Precision}`; `MAX_PIECES = 2^20`, `CLIP_TRIANGLES = 48`.
- `error.rs`:
  - `MeshError::Unsupported(MeshCause)` with `MeshCause::{FaceKind { face }, EdgeKind { edge }, Unbounded { face }}`.
  - `MeshError::Stopped` (kind `Cancelled`).
  - `MeshRefusal::{DeviationBelowResolution, Empty}`.
- Dependencies: `scx-curve`, `scx-surface` (both below layer 9; `cargo xtask layers` passes). Dev-dependency `scx-testkit`.

The clip bound. The Lipschitz bound alone never gets below the piece's radius, so it cannot prove an exact fit. For each piece, the nearest triangles (by the probe's box-tree query, at most `CLIP_TRIANGLES`) cut the piece's polygon along their prism side planes. Each part lies over one triangle, or over none. Its bound is the smallest, over the owning triangle and the `BEST_OF = 8` nearest, of the largest vertex distance to that triangle's plane or edges. The distance to one triangle is convex, so its maximum over a convex part is at a vertex. Dropping a triangle only loosens the bound, which is why truncating to 48 is safe.

Trimmed cells. A plane cell the face boundary crosses would otherwise be bounded over the whole cell, including uv area off the face. Its polygon becomes the hull of:
- the corners not `Outside` by `contains_uv`;
- each line edge's pcurve clipped to the cell (Liang–Barsky);
- each arc's run in the cell, split at quarter turns and at the cell sides, each sub-arc held by its ends and its tangent apex at `r / cos(h)` with a relative pad of 1e-12.
An empty hull drops the piece. An arc not in the face's plane falls back to the full cell.

Split rule. A cell splits across u when the clip bound is the better one and σ is at least half the gap between the clip bound and the probe's lower bound (the curvature, not the size, keeps it open). Otherwise it splits across its longer side.

Decisions.
1. **The vertex side charges no budget.**
   - For: it is one box-tree query and a closed form per near face per vertex, linear in the mesh with no search. `Stop` is polled every 1024 vertices.
   - Against: a caller's budget does not bound the whole proof. 16,386 vertices took 887 ms on a loaded box (54 µs each), which is within what a stop poll covers.
2. **Own `Distance` type in `Length`s,** not `Ivl`.
   - For: callers get units; the type is the crate's public word for an enclosure.
   - Against: one more pair type next to `Ivl`.
3. **Pad of `2^-44` times the largest coordinate,** added to every closed form's upper bound and subtracted from every lower.
   - For: covers the rounding of the f64 closed forms (each a few dozen operations) with margin; one rule for every shape.
   - Against: not a proof of the rounding by itself. At a 1000 mm scale it is 6e-11 mm, six orders below the resolution, so the slack costs nothing visible.
4. **Clip bound by prism partition, best of 8.** See above.
   - For: it is what proves the exact cube at 1e-12 in 6 pieces; the Lipschitz bound alone never closes.
   - Against: cost per piece (up to 48 triangles cut, `MAX_PARTS = 64`). Without the best-of-8 minimum a sliver part along a prism side was bounded by the far triangle at about 10 mm on a unit cube.
5. **`CLIP_TRIANGLES` keeps the nearest 48 instead of refusing the clip.**
   - For: at a fan hub (n = 256 prism caps) more than 32 triangles are near every probe, and refusing the clip left those pieces on the Lipschitz bound until the piece limit.
   - Against: a fixed constant. It is safe at any value (fewer triangles only loosen), so it is a speed knob, not a correctness one.
6. **Trimmed hull for boundary plane cells.**
   - For: the prism-16 test went from 50,896 pieces to 3,456; prism 256 went from the piece limit (1,048,577 pieces, about 40 s) to 6,880 pieces.
   - Against: planes only. A trimmed cylinder cell still bounds the full cell (wall cells are rarely trimmed in step 8's bodies).
7. **Split across u by curvature.**
   - For: on a cylinder wall the sagitta, not the cell's width, keeps the bound open; splitting the long side (often v) does nothing for it.
   - Against: a heuristic order of splits. Any split order is correct; only the piece count changes.
8. **`Unproven { Precision }` when a vertex's enclosure straddles the fit.**
   - For: no deviation is stated that is not proven, as R13 asks.
   - Against: it should be unreachable outside a pad-width band around the fit.
9. **`MeshError::Stopped` is an error, not a `Short`.**
   - For: the caller asked to stop; it matches `LocalError::Stopped` (LOe) and every other crate's kind `Cancelled`.
   - Against: a stopped proof cannot report its partial bound.
10. **Each root query is warm-started** from the previous root's bound plus the distance between probes.
    - For: box-tree queries start small; the faces are walked in order.
    - Against: none found; a bad hint only widens the first query.
11. **Mesh side is vertices only,** as the 04 ruling says.
    - For: a vertex's distance to the body is exact in closed form.
    - Against: a triangle's interior can be farther from the body than its vertices (a concave body). The face side catches a body that bulges away from the mesh, not a mesh that bulges away from a concave body between its vertices. Open question 3.

Truths (`tests/distance.rs`, 12 tests; plus unit tests in `closed.rs` and `distance.rs`):
- `cube_mesh_against_the_cube_is_proven_at_zero`: vertex side ≤ 1e-11; face side `Below(1e-9)` proven with deviation ≤ 1e-11, lower 0, in 6 pieces; `prove_fit` at 1e-4 proven; `mesh_hausdorff` of the mesh with itself proven in 24 pieces.
- `an_apex_displaced_by_d_inside_a_face_is_bounded_in_d_and_d_plus_slack`: one face's centre lifted by d = 0.01 as a pyramid. The vertex side is [d, d + 1e-11]; the face side encloses the exact 5d/√(25 + d²) within 1e-4; the fit at 2d is proven and at d/2 exceeds.
- `a_face_moved_by_d_is_measured_as_d_from_the_face_side` (d = 0.25).
- `an_inscribed_prism_against_its_cylinder_is_the_sagitta`: n = 16; both sides within 1e-3 of the sagitta; the fit at twice the sagitta is proven, at half it exceeds.
- `sampled_mesh_to_mesh_oracle_never_exceeds_the_bound` (12 random octahedron pairs) and `sampled_face_oracle_never_exceeds_the_bound` (6 jittered cubes): an exact point-to-triangle oracle over dense samples is never above the reported upper bound, and the lower bound is within the grid spacing of the oracle's maximum.
- `a_deviation_below_the_resolution_is_refused` (half the zone, NaN, infinity), `a_face_with_no_closed_form_is_unsupported_by_name` (a sphere), `an_empty_mesh_is_refused`, `a_spent_budget_is_unproven_with_no_deviation`, `a_stop_is_an_error`, `the_search_is_deterministic`.
- No test is removed.

Deviations from the plan's wording.
- The prism truth is n = 16 with a slack of 1e-3, and the cube's fit is 1e-4. 1e-6 is below the 1e-5 resolution and is refused, as R13 says.
- The exact oracle is a dense-sample oracle (exact point-to-triangle distance at every sample), since an exact Hausdorff between a face and a mesh has no closed form. It checks that no sample's true distance exceeds the bound; it is a lower bound on the true Hausdorff.
- Faces are planes and cylinders, edges lines and circles. Other kinds are `Unsupported` by name; ME5's NURBS forms need the closed forms widened (follow-up).

Counts (release, main box under load 60+; before is zero, as nothing existed):

| case | result | pieces | box-tree queries (candidates) | time |
|---|---|---|---|---|
| cube, fit 1e-4 | proven, 1.14e-12 | 6 | 6 nearest (62), 6 clip (60) | 2.6 ms |
| prism 16, fit 2·sagitta | proven | 172 | 172 nearest; clip 4,816 candidates | 181 ms |
| prism 16, `Within(sag/10)` | proven | 572 | — | 307 ms |
| prism 64, fit 2·sagitta | proven | 932 | — | 841 ms |
| prism 64, `Within(sag/10)` | proven | 12,284 | — | 1.73 s |
| prism 256 (1,024 triangles), fit 2·sagitta | proven, 7.46e-4 | 6,880 | 6,689 nearest (122k); clip 514k candidates | 6.0 s |
| prism 256, `Within(sag/10)` | proven | 226,184 | — | 16.2 s |
| Hausdorff prism 64 vs 65 | proven | 890 | — | 183 ms |
| Hausdorff prism 256 vs 257 | proven | 2,052 | 2,052 nearest (1.39M) | 1.85 s |
| vertex side, 34 / 514 / 16,386 vertices | — | — | one per vertex | 2.2 / 31.6 / 887 ms |

Before the trimmed hull and the nearest-48 truncation, prism 256 and the 256 Hausdorff both hit the piece limit (about 40 s). No profile was taken (`perf` is not permitted on the box).

Not done / open:
1. **Per-piece cost.** About 0.9 ms a piece at n = 256. The fan triangles of a cap have long thin boxes that overlap many cells, so each clip query returns hundreds of candidates. Splitting fan triangles' boxes, or a tighter per-triangle bound before the clip, are the candidates. Follow-up branch, since nothing yet calls it.
2. **Trimmed cylinder cells.** Wall cells at the cap boundary bound the full cell.
3. **Triangle interiors on the mesh side.** The ruling's vertex side misses a mesh that leaves a concave body between vertices. A triangle-to-body branch and bound (the face side's machinery reversed) closes it; this needs a ruling on whether R13 asks for it.
4. **NURBS and other face kinds** for ME5 and ME6's forms.

## SH4 as built (11-29)

Branch `sh4`. `scx-sheetmetal` gains three modules: `cross` (where segments meet), `rip` (a
rip's bands and the outlines it cuts) and `relief` (torn and outline ends, slots, obrounds,
corner reliefs, `panel_across`). It now depends on `scx-algo` too (`BoxTree`,
`krawczyk_region`), still layer 4. About 2,600 new lines in the modules and 450 in tests. SH3's
stepping stones `SheetCause::{Rip, Relief, Corner, CurveInBand}` are gone; `SheetCause` keeps
only `CurvedAcross`.

**What it is.**

- `cross::crossings(a, b, budget)`: the pairs of edges whose boxes (each widened by
  `ON_OUTLINE`) meet, from a `BoxTree` of each run; each pair is charged to the budget. Lines
  with lines, lines with arcs and two arcs meet in closed form; an arc and a curve by putting the
  curve into the arc's circle (one Bernstein polynomial); two curves by halving under
  `CROSSING_PAIRS`. Roots by Bernstein halving under `ROOT_PIECES`. Each meeting is followed onto
  both edges by Newton and kept once. Out of work: `Unresolved`, never a midpoint. Also
  `square_to` (the roots of the rate along a way), `nearest`, `place_on`, `part`, `extremes`,
  `reach`.
- Rips: `rip_bands` works the cut out on the panel's own surface (as the pin's metric) and
  carries it into the neutral chart. A straight edge on a plane or a roll is cut by a line or an
  arc, exactly (the roll's chart is affine). Anything else is the pin's clamped spline
  (`curve_through`), recorded `FitBound::Unproven(None)`. `cut_by_rips` replaces each rip's
  stretch of the panel's outline with the new edge. `join` picks its case by a predicate
  (`Meet`, `Cross`, `Reaches`, `Reached`, `Both`, `Step`) and builds that one. The new edge's
  origin is `EdgeFrom::Rip(joint)`. The `JointId::new(0)` fallback for a panel with no rip is
  gone (a `let … else` skips it).
- Torn end (`relief::torn`): in the tear frame the corner is the zero of
  `g(φ) = n_y cos φ − σ n_z sin φ` inside the bend. The closed form is
  `φ* = atan2(n_y, σ n_z) mod π`, proved by one 1-D `krawczyk_region` step (its width is about
  3e-15 on the truth case). Each run between breaks is followed by cubic Hermite pieces. Their
  fourth derivative is bounded in closed form by `hypot(b, c) · L⁴` and aimed at `TEAR_TOL` =
  1e-3. The result is `Proven(bound)`, or `Unproven(Some(bound))` past the piece limit.
- Outline end (`relief::outline_end`): the panels' outlines carried into the zone by SH3's
  `BendMap` (closing SH3's open reader). Each carried piece is followed by Hermite pieces with
  `hermite::fourth` of its rates and the map's bounds, aiming at `TEAR_TOL / 2`. Rounding is
  checked against `TEAR_TOL / 4`. The ends are stitched, and the worse bound goes into the
  record.
- `Development::fits()` lists one `Fit { joint, what: Fitted::{Rip(panel), ZoneEnd(index)},
  bound: FitBound::{Proven(f64), Unproven(Option<f64>)} }` for each carried curve that is not
  exact. `FitBound::worse` combines two bounds.
- Reliefs: the slot and the obround are cut past the end of a Keep tail with a band extent. A
  zero width is refused as `JointRefusal::ReliefWidth`. The pin pushed an `unrelieved` record.
- Corner reliefs (`corner_cut`): round is two arcs; square is a polygon centred where the two
  zones cross. A corner with no zone, or whose bends run alike, is `Refusal::Corner(index)`.
  The pin cut nothing. `SheetDefect::{Panel, Corner}` covers method faults.
- `panel_across` of a curved panel is `Unsupported(CurvedAcross)`, where the pin returned 0.
  It is asked lazily, only where a slot runs on past the panel, so curved panels without slots
  still lay out.
- Band extents: lines and arcs keep SH3's closed forms. A curve is skipped when its box lies
  outside the band. Otherwise its ends and `square_to` points inside the band count, plus its
  `crossings` with the band's two lines.
- Cone overlap (SH3's open item): `Chart::flatten` on a cone refuses
  `PanelRefusal::ConeOverlap` where the outline's angular span times the cone's scale passes a
  full turn. The tolerance is `OVERLAP_TOL / radius`.
- Work: `CROSSING_WORK` = 2²⁴ units per `develop`, one `Budget`. Past it the joint gets
  `JointRefusal::CrossingsUnresolved`, whose `kind()` is `Exhausted`.

**Truth.** Closed forms in `tests/develop.rs` and unit tests:

- A rip along a known arc (a half disc r 25 and its ring, cut 0.5): the disc's area is
  `π 24.5² / 2`, and it has exactly one arc of r 24.5 with `EdgeFrom::Rip`. The ring's area is
  unchanged.
- The tube of two rolls ripped `Cut(0.5, 0.25)` (it replaces the test that expected
  `Unsupported(Rip)`): neutral radius 24. The first roll starts at `24 · 0.25 / 25` across, and
  the second is `24 (π − 0.02)` high. The edges come from `Rip`.
- A torn end with `n ∝ (1, ½, ½)`: the break is at `φ* = π/4`. One cubic ends at that corner,
  and samples of every piece lie within the recorded bound of a dense evaluation of the closed
  form.
- An outline end on a slanted side `x = 100 + y/6`: the near end is at `100 + 4/6`. Samples lie
  within the bound of `BendMap::carry` of the side.
- Slot and obround past a Keep end at (0, 80): the slot is x 80..82, from y 5 down to
  `−(BA + 14)`. The obround's area is `2(long − 1) + π/2`. A zero width gives `ReliefWidth`.
- Corner relief: centred at `(96 + BA/2, 4 − BA/2)`, the zones' crossing. The round one has
  area 16π and the square one 64. Relief `[0, 0]` gives `Refused(Corner(0))`; `Notch` cuts
  nothing.
- Cone past a full turn: a rectangle reaching `y = 2π / sin ½ + 0.01` gives `ConeOverlap`.
- A cubic side in a band trims exactly as the plain bracket's line does. A free `Outline` end on
  square panels has no fits, 4 segments and area `100 BA`.
- `cross` unit test: two 64-edge zigzags plus two half arcs and a cubic. The box tree's
  crossings are exactly those of a brute-force pass over every pair, and it tests 184 of 4,288
  pairs.
- `rip` unit test, `curve_through` on a circle r 25, a quarter turn: the spline deviates
  1.6e-2, 1.0e-3 and 6.3e-5 for 5, 9 and 17 points, the h⁴ rate. This is measured, not proved,
  which is why the rip's fit is `Unproven(None)`.

**Measured against the pin's samples.** The pin's torn end bisects 64 samples with 60 halvings
each (3,840 evaluations) and checks a spline of up to 16 spans at 65 samples. Here, on the truth
case, there is one Krawczyk step and 2 + 2 Hermite pieces, bounds 1.75e-4 and 8.8e-5. The
outline end takes 3 Hermite pieces, bound 4.8e-4.

**Choices, with cases for and against.**

1. *Box tree for crossings, not all pairs.* For: 184 of 4,288 pairs on the zigzag test, the same
   answer. Against: building two trees costs more than testing a handful of pairs. The SH3
   cases never call it (see work added), and the rips in the tests have 1 to 3 edges a side.
   Adversary: a pair the tree misses would drop a crossing. The tree's contract is exact
   (scx-algo), the boxes are widened by `ON_OUTLINE`, and the brute-force test agrees.
2. *`corner_cut` zones by direct lookup, not the box tree.* A corner names its two joints, so
   their zones are found by joint id. For: exact, `O(zones)` per corner with no tree. Against: a
   sheet with many corners is `O(corners × zones)`. Adversary: the pin also looked up by joint,
   and corners are few. Revisit with a profile of a many-corner sheet.
3. *`join` by predicate.* The pin tried a crossing, then each edge carried on, then both, then
   a step: each a fallback for the one before. Here the predicate picks one case, and that
   case is built exactly or refused. For: no answer depends on which attempt failed first.
   Against: the predicate's limits (`CROSSING_LIMIT`, `MITER_LIMIT`, in gaps) are the pin's
   numbers, not derived.
4. *`curve_through` kept and recorded `Unproven(None)`.* For: the pin's result, honestly
   labelled. No bound on the offset curve of a curved panel's rip exists yet, and inventing one
   would be worse. Against: a non-closed-form rip carries no number. Adversary: a caller that
   needs a bound sees `None` and can refuse. Straight edges on planes and rolls, the common
   cases, are exact.
5. *Closed-form band extents kept for lines and arcs.* For: no crossing work on any SH3 case
   (counted: 0 charges). Against: two code paths. They agree on the bracket with a cubic side
   (test).
6. *`panel_across` lazily.* For: a curved panel is refused only where its across-width is
   actually read (a slot running on). Against: the same sheet lays out or refuses depending on
   relief data. That is the honest dependency.
7. *Cone overlap by the outline's box.* For: one hull per cone panel, no new work elsewhere.
   Against: a curve's box is its control points', so a curve that bulges toward the seam is
   judged by its control polygon. That is conservative (it may refuse a panel that just fits).
   Open.
8. *The rip cut measured on the panel's surface.* As the pin's `fold::metric`. For: the cut is
   what is removed from the material. Against: on a roll it differs from the neutral width; the
   truth test states it in the neutral radius (24 against 25).

**Deviations from the pin.** These are refusals where the pin returned a value:
`panel_across`'s 0, `unrelieved`, a corner with no zone, and a crossing search out of steps.
Exact cases replace splines where a closed form holds. `Fit` records are new.

**Work added.** `develop` on the SH3 cases (release, main box under load, 2,000 calls each;
before is main at 9bb406bd, after is this branch):

| case | before | after | crossing charges | Krawczyk | Hermite pieces |
|---|---|---|---|---|---|
| bracket | 2.56 µs | 2.13 µs | 0 | 0 | 0 |
| bracket, kept tail | 2.61 µs | 1.48 µs | 0 | 0 | 0 |
| ring | 5.58 µs | 4.34 µs | 0 | 0 | 0 |
| roll | 1.52 µs | 1.19 µs | 0 | 0 | 0 |
| cone | 1.10 µs | 0.92 µs | 0 | 0 | 0 |
| tube | 1.18 µs | 0.96 µs | 0 | 0 | 0 |

No SH3 case calls `crossings`, Krawczyk or the Hermite proof. The added work there is one
`Budget` and the corner loop, and the time differences are load. The cone's flatten adds one
outline hull. Crossing work appears only with rips, curved sides in a band and free ends: 1 to
3 pairs per call in the tests.

**Open questions.**

- A proved bound for a rip's edge on a curved panel (the offset curve): needs the surface's
  offset in the chart, not yet built.
- The cone-overlap box is conservative for curves (choice 7). Exact extremes of the angle would
  need `square_to` on the polar angle.
- `CROSSING_WORK`, `CROSSING_LIMIT` and `MITER_LIMIT` are not tuned. Only the test sheets were
  measured.

## TA2 as built (11-29)

New crate `scx-taper` (layer 9): `extrude` for line and arc profiles, built on TA1's offset.
`scx-planar`'s offset gains the plan TA2 reads and a pruned event search.

**API.** `scx_taper::extrude(&Region, &Frame, Span, Taper, &Document) ->
Result<Made<TaperFaces>, TaperError>` with `Taper { angle, corner }` (`const fn new`), `Span`
and `Corner` re-exported. `TaperFaces { start, end: Option<FaceId>, walls: Vec<Vec<FaceId>>,
corners: Vec<(SegmentRef, FaceId)> }`: the caps (no end cap when the solid closes), each loop's
walls in segment order, and the walls a corner rule inserted, named by the segment ending at
the corner. `TaperError { Refused(TaperRefusal), Unsupported(TaperUnsupported),
Defect(TaperDefect), Full(TableFull) }`, all non-exhaustive: `TaperRefusal { AngleOutOfRange,
Resolution, Span, WallsMeet { at, point, between }, CornerParts { at, point, between } }`,
`TaperUnsupported { GeneralCurve, Seam }`, `TaperDefect { Build, SeamMissing, Plan }`.
In `scx-planar`: `Offset::plan() -> Vec<PlanRing>` (`PlanRing { in_loop, pieces }`,
`PlanPiece { carrier: PieceCarrier, src, base, end: Option<Joint> }`, `PieceCarrier { Line {
normal, c }, Circle { centre, radius, sense } }`, `Joint { at, plan: JointPlan }`),
`Offset::joints_at(height)` (joints up to and including the first event),
`offset_within(region, draft, corner, reach)`, `Offset::reach()` and
`OffsetError::PastReach`.

**How it builds.** The span's sign gives the up direction; heights run from the start along
it. The first event at or below the end (within the resolution) is taken: an `Apex` or a
`Ridge` closes the solid at its height; `WallsMeet` is refused as `WallsMeet` and `Apart`
as `CornerParts`, both at the event's exact certified height and point. Each piece's wall
is a plane through its base segment leaning by the slope, or a cone about the vertical
through its arc's centre, built to its apex if the section closes there. The cone's axis is
the frame's z times the arc's sense, its half angle `atan(−σ·t)`, so v is the height.
Seams are straight where the joint moves on a line (line-line, and smooth joints). Where a
line meets an arc, the seam is the SSI's analytic section of the cone by the line's wall
plane (`section_by_plane`). Where two arcs meet, it is the section by the circles' radical
plane, which holds both circles at every height. Pcurves are `OnChart` from `exact_loops`,
not MK5. Top vertices are the joints at the closing height (`joints_at`), merged into one
apex or clustered onto the ridge's two ends. Caps are the region's own loops at the start
and the section at the end.

**Truths (tests/extrude.rs, 15 tests, all against closed forms or integrals).**
- Square frusta at ±10° and 30°: positive narrows, negative widens.
- A rectangle at ±10° has 6 faces, and 10 outward with `Round`.
- A descending span and a tilted frame give the same volume.
- Circular frusta at ±15° and 0°, and a circle closing to its apex (π r²·h/3).
- A square with a round hole.
- The 1-1-1 triangle closes at its apex with volume 2.
- A strip closes to its ridge: 5 faces, 6 vertices and the ridge volume. A ridge 10⁻¹² long
  closes as an apex.
- The half disc under `Extend` (4 faces) and `Round` (6), and under `Tangent` with volume
  6555.9139, derived: π/2·(400h + 20kh² + k²h³/3) + 2·(10kh² + k²h³/3) at h = 10,
  k = tan 3°, = 6555.913913831365.
- A quarter disc closes at its apex (s, s, s), s = 10/(1 + √2).
- A line-arc corner's seam lies on both walls (y = d, r = 20 − d along it).
- A dumbbell's walls meet and are refused at the exact height 0.5; the solid just below
  matches 34H − 17H² + 4H³/3.
- Angles at or past 90°, and NaN, are refused.

Every built solid is checked closed (each edge two fins, a collapsed apex edge one) and
classified solid. `tests/offset.rs` adds `reach_stops_the_search` and
`a_far_pair_is_found_past_the_first_window` (TA1's 16 pass unchanged).

**Tests changed on purpose.** The pin's `a_ridge_on_the_far_end_is_still_refused`
became a ridge built at the span's end. The section's closing at the end height is the
same solid, and refusing it was the pin's sampled sweep failing to tell it apart (the
crate docs list this).

**7.2 work count.** Per wall, the pin samples 64 sections and bisects each closing 100
times: 6,400 evaluations of the whole section. Here each candidate costs one closed-form
root and two Newton steps, plus one certify and one verify per event tried (1 for every
case below except the slot plates, where 11 and 51 inserted corners are tried first). The
pruning cuts the candidates from O(n²) to about those whose swept boxes meet.

**Profile and the box tree.** On real taper inputs (release, this machine, 20 repetitions,
throwaway counters and timers, not committed) the all-pairs search was 57 % to 97 % of
`extrude` from about 100 pieces up:

| case | pieces | candidates | roots | `offset` ms | `extrude` ms |
|---|---|---|---|---|---|
| square | 4 | 12 → 12 | 12 → 12 | 0.005 → 0.009 | 0.032 → 0.045 |
| plate, 4 × 3 holes | 16 | 366 → 135 | 222 → 55 | 0.038 → 0.026 | 0.191 → 0.153 |
| plate, 10 × 10 holes | 104 | 16,162 → 188 | 6,162 → 52 | 1.49 → 0.034 | 2.58 → 1.45 |
| plate, 20 × 20 holes | 404 | 244,612 → 5,014 | 84,612 → 1,574 | 22.3 → 0.49 | 25.6 → 5.5 |
| gear, 60 teeth | 120 | 14,280 → 14,280 | 14,280 → 14,280 | 2.71 → 2.9 (see below) | 3.37 → 0.67 |
| gear, 250 teeth | 500 | 249,500 → 249,500 | same | 61.7 → 52 to 58 | 63.4 → 2.5 |
| 10 slots | 44 | 3,342 → 105 | 602 → 25 | 0.24 → 0.016 | 0.54 → 0.34 |
| 50 slots, `Round` | 204 | 76,662 → 2,726 | 6,962 → 754 | 5.94 → 0.24 | 7.26 → 1.59 |
| 50 slots, outward | 208 | 80,336 → 2,477 | 21,206 → 622 | 6.57 → 0.20 | 8.08 → 1.63 |
| gear, 250 teeth, outward | 500 | 249,500 → 61,580 | 0 → 0 | 37.5 to 43.8 → 17.0 to 19.4 | (not timed) → 2.4 |

`offset` is the unbounded call; `extrude` builds the whole solid and, after the change,
searches only up to its span. Certify and verify calls are unchanged: 1 per case, and 11
or 51 on the slot plates. Counts are exact. Timings under 0.5 ms vary by up to half from run
to run on this loaded machine. The outward gear's "before" count follows from the all-pairs
set, which does not depend on the direction.

The gears stay all-pairs. Their tooth tips move about 13 times faster than the walls, so
every swept box crosses the part within a few windows. A window that would pair nearly
everything is caught before it is swept: if at least 3/4 of the pairs of boxes overlap in x
(counted in O(n log n) from the sorted left ends), the search takes every pair not already
taken, by plain loops, and sets the window to the whole reach. The counts set the threshold.
The gears' dense rounds overlap in x for 99.8 % (60 teeth) and 99.9 % (250) of pairs; every
other round of every case stays at or below 49.7 % (the outward 250-tooth gear's plateau;
the square is 50 %, plates and slots at most 43.7 %), so 3/4 leaves a wide margin both
ways, where 1/2 would have flipped the outward gear. No case changes its candidates or roots;
plates and slots never take the fallback. The plain loops keep the base's order (all
vertex-piece pairs, then all piece-piece), since like polynomials in a row mispredict less.
Candidates sit in a min-heap popped only inside the window (a full sort each round cost
13 ms on the 250-tooth gear; a sorted vector tried in its place cost 65 ms against the heap's
52), and a pair is new in a round when its boxes meet over this window but did not meet over
the last one, with the last window's boxes carried forward. That test needs no seen-set
(which cost 30 ms there).

Timed against the base in interleaved runs (min of 7 per pass, six passes, medians), the
60-tooth gear is 2.9 ms against the base's 2.6 to 2.9 ms: three runs gave +13 %, +2 % and
+12 % (median; +9 % on the min) while the base alone ranged 2.54 to 2.96 ms between runs, so
the gap sits at the noise. Callgrind, which does not depend on load, counts less work: 7.04
G instructions against 7.63 G (−7.8 %), 1.05 G conditional branches against 1.41 G (−26 %)
and 43.1 M mispredicts against 42.1 M (+2.2 %; 46.9 M before the pair order was restored).
The 250-tooth gear is 9 % faster and the outward one 54 % faster. Forcing all pairs from the
first window ran 2.80 ms against the base's 2.84 to 2.90, so the early rounds cost about a
tenth of a millisecond. Tighter arc boxes (the arc's own box in place of its circle's) were
not tried: the gears are lines only, so they could not help them. `extrude` never takes the
unbounded path.

So the search now prunes. Candidates of a piece or vertex alone (collapse, parting, radius 0)
are always taken. Vertex-piece splits and piece-piece touches are taken only for pairs whose
swept boxes meet while d runs over a window `[0, e]`, found by sweep and prune along x.
Linear vertices sweep the box of their two ends. A meet vertex lies within max(radius,
offset of the chord's midpoint) of its circle's centre, and both move linearly. A line
piece lies in its ends' boxes, an arc in its circle's box. Boxes are padded by the
resolution plus 10⁻⁹ of the size. The window starts at a 64th of the size and grows fourfold
(or only to the next unverified candidate) until a candidate inside it is certified and
verified. A pair meeting at some d ≤ e has boxes that meet over `[0, e]`, so the event is
the same first event the all-pairs search found. `extrude` passes the span (plus the
resolution) as the reach, so an outward taper with no event stops at the span instead of
growing the window to the 64ε limit.

**Decisions** (each with the case for and against).

- *Radical-plane seams for two arcs, no cone-cone SSI.* For: two cones about parallel axes
  with the same slope meet in a plane curve, the radical plane's section, exact and closed
  form. Against: it needs both walls to share the slope, true here by construction but not a
  general cone-cone section.
- *A ridge or apex at the span's end is built* (pin: refused). For: it is the same solid.
  Against: it changes a pin result (truth over pin).
- *A span past the closing builds to the closing*, with no end cap. For: the solid ends
  there; refusing would reject valid input. Against: the caller gets a shorter solid than
  the span. `TaperFaces::end` is `None` and says so.
- *`Defect(Plan)`* for an offset plan that does not match its joints. For: it is our bug,
  not the input's. Against: a single coarse defect name.
- *An arc wall's swept box is its full circle's box.* For: simple and rigorous. Against:
  looser than the arc's own box, so short arcs pair more than needed.
- *`offset_within` and `PastReach`.* For: TA2 never needs events past its span, and an
  unbounded outward search costs O(n²) at the 64ε limit. Against: one more entry point.
  `offset` stays unbounded.
- *Fourfold window growth, not a full BVH.* For: the windows stay small for the usual case
  of an early event, and boxes are rebuilt in O(n) per round. Against: log(reach/size)
  rounds when there is no event; a candidate tried in an earlier round is never re-tried.
- *No surface-intersection fallback* (the pin's corner fallback). For: exact walls close
  every line and arc corner; anything else is `Unsupported(Seam)` by name. Against: corner
  kinds outside lines and arcs are refused rather than approximated.

**Open.** Should verification be certified (interval positions)? This is TA1's open point
and still stands. Should the arc's swept box be the arc's own box, if the slot-plate counts
matter? Should multi-event tapers (continuing past a split) come in TA3 or later?

## SH6 as built (11-29)

Branch `sh6`. `scx-sheetmetal` gains four modules: `contour` (`offset_contour`), `bead` (a
bead's section, footprint, crown, flank angle and its 26 faces with proved creases), `slit`
(`tear_slit`) and `holes` (`Circle`, `same_circle`). It adds about 1,600 lines in the modules
and 680 in tests, and no new dependencies. Nothing touches `fold` (SH5 runs in parallel), so
the bead functions that need a `Fold` wait for it (deviations).

**What it is.**

- `offset_contour(segs, depth, thickness, side: ContourSide, smooth) -> Result<Vec<Seg>,
  ContourRefusal>`. It moves a profile of lines and circular arcs by a depth through the sheet,
  keeping it end to end. Every joint is a closed form. Two lines meet at
  `corner + depth·(n₁ + n₂)/(1 + n₁·n₂)`. A line beside an arc meets where the shifted line
  and the shifted circle cross nearest the corner, and two arcs where the two circles cross.
  An arc's radius moves by the depth, and its ends stay on its circle. At a smooth joint the
  shared point is the next arc's radial point, so every joint is one point. `ContourSide::{Right,
  Left}` replaces `flip: bool`. It is not called `Side` because `bend::Side` already has that
  name. Each refusal names its piece or joint: `Empty`, `NotFinite`, `Piece{fault}`,
  `FreeForm`, `ZeroLength`, `TurnsBack`, `CornersMiss`, `LineTooShort`, `RadiusTooSmall`,
  `ArcTooShort`.
- Beads. `Bead { panel, start, end, from: BeadFrom::{Near, Far}, section: BeadSection }`.
  - `BeadShape::new(b, t)` checks the section in the pin's order, and each refusal states the
    value that would fit: `ShallowFlanks{min_depth}`, `NoCrown{min_width}`,
    `TooShort{min_length}`, `GentleBend{rise}`, and so on.
  - `footprint()`, `crown()`, `bead_footprint`, and `bead_flank_angle` (refuses `CrownWidth`).
  - `faces() -> Result<(Vec<FormFace>, CreaseWork), BeadRefusal>` returns the 26 faces in the
    panel's frame (chart x, chart y, depth): crown, three pieces each side, three each ramp, on
    the `Skin::{Raised, Under}`. Each face carries a `BeadPart` label (`Crown`, `Across{side,
    piece}`, `Along{end, piece}`) in place of the pin's index arithmetic and bools. Bends are
    `FormSurface::Cylinder{origin, axis, radius}` and slopes and the crown are `Plane`.
- Creases by the Hermite proof, not sampling. Where a bend meets the ramp's bend or slope, each
  crease span is exactly `C + A cos s + B sin s` (a planar ellipse). A mitre of two equal bends
  has `A = (r, r, 0)`, `B = (0, 0, r)`. An arc beside a slope has `A = (r, 0, 0)`,
  `B = (0, k r, r)`. Two slopes meet in an exact `Line`. The proof steps:
  - its fourth derivative is bounded in closed form by `σ_max([A B])·Δs⁴`, plus rounding;
  - SH2's `hermite::even_steps` gives the piece count against `CREASE_TOL` (1e-7) less the
    rounding slack;
  - `hermite::remainder` gives the bound recorded on each `FormEdge::Chain{ctrl, bound}`;
  - one `sin_cos` gives each point and rate;
  - when the chain's ends are snapped to the shared vertices, the snap distance is added to the
    bound;
  - a span whose proved bound passes `CREASE_TOL` (rounding alone, on a huge bead) is refused as
    `Crease{off}`.

  There is no 1e-4 crease band: the pin accepted up to 1e-4 at 512 pieces. SH4's `cross` module
  is not needed, because every crossing here is a closed form. The `hermite` scalars are reused,
  and the cubic pieces are built in 3-D locally, since `hermite` is 2-D.
- `tear_slit(from, to, depth, ends: &Anchor, at, outline, place) -> Option<[Point2; 2]>` and
  `same_circle(Circle, Circle, tol)`: as the pin, over `Outline::outer` and named tolerances
  (`ON_END`, `MIN_REACH`).

**Truth** (`tests/{contour,bead,slit}.rs`, closed forms):

- Contour:
  - a sharp line-to-arc corner meets at `√80` / `√120` along, on the shifted circle r 9 / 11;
  - two arcs meet at `(5 ± k, 5 ∓ k)`;
  - two lines meet at `(9, 1)`;
  - a 60° turn lies 0.7 from both lines on either side;
  - refusals are tested by piece and joint;
  - depth 0 returns the input.
- Bead (the pin's `bead_tests.rs:73`, `:383`):
  - the footprint is `2(5 + tan π/8)` wide about x 50, and runs from `40 − tan(β/2)` to
    `360 + tan(β/2)`, with `β = atan(2/6)`, to 1e-12, counter-clockwise;
  - the crown is `10 − 2(2 + 2 tan π/8)` by `320 − 2(6 + 2 tan β/2)`;
  - `bead_flank_angle(2, 10, 6) = π/4`, and crowns of 10 and −1 are refused;
  - the 26 faces are distinct by (part, skin), and the crown stands 2 and 1 out of its face on
    either side;
  - the left base bend's cylinder is at `x = 50 − xf`, r 1;
  - on a diagonal bead, every crease's cubic pieces lie within their recorded bound of both
    faces' own surfaces (cylinder or plane, 65 samples a piece), and every face loop closes;
  - a 1e7-radius bead is refused as `Crease`.
- Slit:
  - a flange slit reaches from its depth back to the far corner;
  - nothing reaches out where nothing should;
  - `same_circle` within and past its tolerance.

**Measured against the pin's samples** (side-channel count: a scratch patch ran the pin's loop
on each span and was not committed). The pin starts at n = 2 pieces and doubles. Each round
builds every piece from 6 point reads (two ends, plus two central-difference reads for each
rate) and checks 3 samples a piece, 9 reads a piece a round, stopping when the sampled worst is
≤ 1e-7. The `bead_tests.rs:73` bead (Near or Far; the diagonal bead is the same) has 8 curved
spans:

| | pieces | point reads (sin + cos) | per span (n) |
|---|---|---|---|
| pin (sampled, no bound) | 80 | 1,296, plus 432 Bézier evaluations | 8, 8, 16, 8, 8, 16, 8, 8 in 3–4 rounds |
| here (proved) | 58 | 66 | 5, 8, 10, 6, 6, 10, 8, 5 in one pass |

Every proved bound is between 6.1e-8 and 9.3e-8. On the span where the pin's own samples come
nearest the tolerance (8.8e-8), the proof gives 9.3e-8 with the same 8 pieces.

**Choices, with cases for and against.**

1. *Hermite proof, not sampled doubling.* For: a bound, not an estimate. 20 times fewer reads
   and fewer pieces on the truth bead. Against: the bound is conservative, since `σ_max` takes
   the worst of the span; a span could get more pieces than a sharp estimate. Adversary: the
   pin's samples at u = ¼, ½, ¾ can miss a worst point, so its 1e-7 is not a guarantee, and its
   1e-4 band accepted 1,000 times the tolerance. Here the bound is a remainder theorem on an
   exact closed form.
2. *Exact rates, not central differences.* `B cos s − A sin s` is exact, while the pin's
   `δ = 1e-5·Δs` difference carried about 1e-10 relative error into every control point.
3. *Faces in the panel's frame, not mapped through a fold.* For: SH6 stays out of `fold.rs`.
   Against: the pin's `bead_form` (faces on the folded part) waits for SH5. `Place` keeps the
   orientation, so carrying the faces through a `Rigid3` is all that remains.
4. *One point per contour joint.* The pin kept an arc's own angles at a smooth joint, so the
   arc's end and its neighbour's could part by rounding. Here the joint is one point and the
   arc's end sits on its circle. Against: an arc's sweep can change by rounding at such a joint
   (kept nearest the drawn sweep).
5. *Heights within `HEIGHT_TOL` (1e-9) merge,* as the pin's dedup. The profiles are G1, so
   merging two breaks that close moves a crease end by at most that much, and the snap adds
   that move to the bound.

**Deviations from the pin.**

- Not ported, and why:
  - `bead_form`, `bead_outline` and `bead_note` wait on `Fold` (SH5);
  - `bead_against`, `segment_in_region` and `line_in_chart` need containment over `Seg` and
    `Rigid3`, so they follow SH5;
  - `note_beside` is the drawing's layout (78 §4);
  - the pin's slit test "as the application cut it" compared the function with itself and is
    dropped.
- Refusals where the pin returned a value: a free-form contour piece (the pin returned it
  unshifted), a zero tangent read as no shift, a crease past 1e-7 (the pin accepted up to 1e-4),
  and impossible internal states (`Unspanned`).
- Types: `Cylinder` in place of the pin's padded `Extruded` skins. Enums (`BeadFrom`, `Skin`,
  `CentreSide`, `BeadEnd`, `BeadPiece`) in place of bools and indices.

**Work added.** No existing path calls the new modules. The bead's crease work is 66 `sin_cos`
reads and 58 pieces, against the pin's 1,296 reads and 80 pieces (table above). `offset_contour`
does one closed-form crossing per joint, as the pin did.

**Open questions.**

- Each crease span is an ellipse. An exact rational quadratic (one conic per span) would replace
  the Hermite pieces with no bound at all, if the face's edge type takes conics.
- `bead_form` and `bead_against` once SH5's `Fold` and `Rigid3` containment land.

## SH5 as built (11-29)

Branch `sh5`. `scx-sheetmetal` gains the `fold` module: one call that places a development's
panels and bends in space, with each map between the flat and the folded sheet and its
inverse. About 470 new lines in the module, 120 for `Rigid3` and 110 on `Surface`; 530 in
`tests/fold.rs`. Still layer 4. Building the folded solid from these placements is a scx-make
composition and is not here (78:1007).

**What it is.**

- `fold(sheet: &Sheet, dev: &Development, roots: &[(PanelId, Rigid3)]) -> Result<Fold,
  SheetError>`. A breadth-first walk from each root over the bends and seams (a rip holds
  nothing), each joint followed once. A joint not followed closes a ring and is reported in
  `Fold::loops()` as a `Mismatch` (distance at the `b` anchor, angle between the frames).
- `Fold` answers `panel(PanelId) -> Option<&FoldedPanel>`, `panels()`, `bend(JointId) ->
  Option<&Bent>` and `loops()`. Every panel is placed: an unplaced one is a refusal, not a
  `None` in a vector.
- `FoldedPanel`: `place()` (its surface's frame in space), `surface()`, `point(p, depth)`,
  `surface_point(q, depth)`, `param(p)`, `flat_point(q)` (the inverse of `param`, a roll's or a
  cone's angle taken within half a turn of its region's middle) and `axis() -> Option` (`None`
  for a plane).
- `Bent`: `point(p, depth) -> Option`, `at(along, phi, depth)`, `along(p)`,
  `straight_across(a, b)` (`ACROSS_TOL` = 1e-9), `wrapped(p) -> Option<(along, phi)>`,
  `unwrapped(x) -> Option<Unwrapped { flat, depth, deeper }>`, `axis()`, `angle()`,
  `flat_way()`.
- `Rigid3` (in `rigid.rs`, beside `Rigid2`): private fields, `frame(origin, x, y) -> Option`
  checked to `FRAME_TOL` = 1e-9, `IDENTITY`, `origin`, `x`, `y`, `z`, `vector`, `point`, `then`,
  `inverse` (the exact transpose, total) and `angle_to`.
- `Surface` gains `embed(q, depth) -> (Point3, Vec3)`, `tangent(q, dir) -> Option<UnitVec3>`
  and `metric(q) -> [f64; 3]`, all public. SH4's private `rip::metric` is now
  `Surface::metric`.
- One `bend::Wrap { sign, sheet, setback, neutral }`, built by `Wrap::of(bend, thickness,
  rule)` from `BendSide`, with `at` and `across`. SH4's torn end (`relief::torn`) used its own
  copy and computed `neutral` separately; it now uses this one. The arithmetic is unchanged.
- Refusals: `Refusal::Roots(usize)` is gone. In its place are `RootedTwice(PanelId)`,
  `Unrooted(PanelId)` and `OtherDevelopment`, plus the existing `NoPanel` for a root off the
  sheet. A bend or seam whose anchor has no frame on its surface (a cone's apex) is
  `JointRefusal::NoFrame`, and one whose direction has no length in the flat is
  `NoDirection`.

**Truth.** Closed forms in `tests/fold.rs`, tolerance 1e-9 on parts some 100 mm across (every
map is a closed form and its inverse, so the bound is rounding):

- The metric (the pin's `fold.rs:533`): a plane gives [1, 0, 1]; a cylinder of radius 40 gives
  [1, 0, 1600]; a 30° cone 80 from its apex gives [1, 0, 1600], and 10 from it [1, 0, 25].
  Their own points agree: on the cylinder (5, 0) to (12, 0) is 7 and (5, 0) to (5, π) is 80; on
  the cone (80, 0) to (100, 0) is 20 and (80, 0) to (80, π) is 80. The tangents along and round
  are square, a depth moves square off the surface by itself, and the cone's tangent round the
  apex is `None`.
- The L bracket (pin 788), toward and away from the material, `side` ±1, with the flange drawn
  in a chart turned 1.1 rad and shifted. The flange point 30 along and 20 in lands at
  (30, side · depth, side · 20) at depth 0 and T. The bend axis is at y = r, z = side · r, with
  r = R + T toward and R away, along −side · x. Each zone end lands where its panel's edge does,
  at both depths. Halfway round, the metal at a depth is `r − side · depth` from the axis.
- The roll (pin 854): a floor, a quarter roll of r 30 and a wall, joined by seams, material
  inside and outside. No loops and no bends. Both seams land as one at depth 0 and T. The wall's
  top is at (50, 70, ±60). The roll's middle is 30 from its axis, which runs along ±x.
- The cone (pin 919), half angle 0.5, region (40, 0.5)–(90, 5.5), material inside and outside.
  `param` of the flat point of q is q. The point is q.x from the apex, the depth-T point is T
  off it, and `flat_point(q)` is the flat point.
- The ring (pin 971): four walls and four quarter bends. Flat, it has one loop. Folded, the
  closing bend misses by under 1e-9 in distance and in angle. No roots gives `Unrooted(0)`.
  Roots on 0 and 2 give `RootedTwice(2)`, the same panel twice gives `RootedTwice(1)`, and a
  root on panel 9 gives `NoPanel(9)`.
- Any panel can root its piece: the bracket rooted at the flange, where the base's root put it,
  gives the same base and bend. A tube of two rolls joined by two rips is two pieces. One root
  gives `Unrooted(1)`; two fold it.
- Folded → flat → folded (pin 1454), toward and away, at three zone points and depths 0, 0.4T
  and T. `unwrapped(point(p, d))` gives back p and d, and `deeper` matches the finite-difference
  rate of `point` in depth (step 1e-6, within 1e-6). `point(unwrapped(x))` is x. On the floor
  and the roll, `flat_point(param(p))` is p. On the roll, `param(flat_point(q))` is q, q.y + 2π
  lands on the same flat point, and `point(flat_point(q), T)` is `surface_point(q, T)`.

**Pin tests not ported.** None of the five named tests is dropped; each is ported by closed
form above. The pin's 1536 has a fold half (a bad rule refused by `fold`). It is moot here:
`Sheet::new` refuses the rule, so no `Sheet` with one exists for `fold` to see. The develop half
was ported in SH1. The pin's 1168 fold half (the torn end folded keeps off its plane) is not in
the row and is not ported. It is listed as open.

**Choices, with cases for and against.**

1. *Typed roots `&[(PanelId, Rigid3)]`, not `&[Rigid3]` in piece order.* For: a root says which
   panel it places. The pin's roots were matched by position to `Development::pieces`, each
   placing its piece's first panel, so a caller had to know the pieces' order and their first
   panels. A count mismatch was the only error. Here each wrong root is named
   (`RootedTwice`, `Unrooted`, `NoPanel`), and `fold` does not read `pieces()` at all.
   Against: it differs from 78's proposed `roots: &[Rigid3]` (78:978), and the caller writes
   the panel id. Adversary: could a root on the "wrong" panel of a piece fold differently? No.
   The test roots the bracket at the flange and gets the same fold to rounding, because every
   joint's transfer is exactly invertible (`Held::a_from_b`).
2. *`Rigid3::angle_to` by `atan2(|Σ aᵢ × bᵢ| / 2, (Σ aᵢ · bᵢ − 1) / 2)`.* For: exact near 0,
   where the pin's `acos` of the trace is about 1e-8 off. That made the ring's angle mismatch
   read 1e-8 rather than 0. Against: three cross products more per loop. Loops are few.
   Adversary: near π, `sin` → 0 and `cos` → −1, and atan2 gives π exactly. The sine is the
   rotation vector's length for any rotation, so the identity holds across the range.
3. *`Bent::wrapped` and `Bent::point` return `Option`.* The pin answered a turn of 0 where the
   neutral radius is 0 (R = 0 and K = 0), so every point of a zone of no width folded onto the
   `a` tangent line. For: a zone of no width names no turn, and the caller sees that. Against:
   one more `Option` on a hot path. Adversary: `Sheet::new` accepts R = 0, K = 0, so the case
   is reachable. It is the honest answer, not a hypothetical.
4. *`embed` total.* The pin returned `Option` only to keep its callers' `?` chains (78's
   hazard). Every surface kind has a point and a normal at every parameter. For: no failing
   path where none exists. Against: none found. `tangent` stays `Option`, because round a
   cone's apex the direction really has no length.
5. *`metric`, `embed` and `tangent` public on `Surface`.* For: they are the surface's closed
   forms, which the fold, the rip's cut and any later layer (the folded solid's faces) all
   read. SH4's private copy of `metric` is gone. Against: three more public functions to keep.
   Adversary: could they drift from the charts' flattening? The fold tests check `param` and
   `flat_point` against `embed` on every surface kind.
6. *One `Wrap` for the fold and the torn end.* For: one place that reads `BendSide` and one
   formula for the bend's metal, where the pin had two. Against: `relief.rs` now depends on
   `bend.rs` for it. It already depended on `bend` for `BendMap` and `JointFrame`.
7. *Every panel placed, or refused.* The pin's `places: Vec<Option<Rigid3>>` read a missing
   place as 0 in `unplace` and `middle` (`fold.rs:205`, `:229`). Here the walk ends with
   `Unrooted(first unplaced)`, and `Fold` holds one `FoldedPanel` per panel. For: no silent
   zero. Against: none.
8. *`middle` from the region's box.* A roll's or cone's angle for `param` and `flat_point` is
   taken nearest the middle of its region's box in y. For: one hull pass per panel. It is what
   SH4's cone-overlap check reads, and it puts the seam half a turn from the material.
   Against: a region with no outline gets 0, which is harmless because `param` of a roll is
   affine and a cone's `param` only picks among the flat's equal angles. Adversary: a region
   that spans more than a whole turn round its axis is accepted by `develop` (a roll's chart is
   affine; a cone is refused only past a whole turn in the flat, `2π / sin(half angle)` round
   its axis). Such a region overlaps itself in space, and one surface point then has two flat
   points. `flat_point` returns the one within half a turn of the middle, and
   `param ∘ flat_point` is the identity only up to a whole turn. That is stated in its doc. Open:
   whether `develop` or `fold` should refuse a panel that overlaps itself in space.

**Deviations from the pin.**

- The roots are typed (choice 1).
- `Roots(usize)` is replaced by three refusals that name the panel, plus `OtherDevelopment`
  for a development of another sheet. The pin indexed one with the other's numbers.
- The pin returned silent answers in three places, and each now gives a different answer:
  - `wrapped` returned 0; it is now `None`.
  - `unplace` and `middle` read a missing place as 0; such a panel is now refused.
  - `angle_to` was off by up to 1e-8; it is now exact.
- `Rigid3` has private fields and an exact `inverse`.

**Work added.**

`develop` on SH3/SH4's cases (release, best of 5 × 2,000 calls; before is main at b59c91e1 in
its own worktree, after is this branch, run back to back in one lane):

| case | before (start) | after | before (end) |
|---|---|---|---|
| bracket | 1.52 µs | 1.44 µs | 1.44 µs |
| bracket, kept tail | 1.59 µs | 1.49 µs | 1.49 µs |
| ring | 4.34 µs | 4.28 µs | 4.08 µs |
| roll | 1.20 µs | 1.13 µs | 1.12 µs |
| cone | 0.91 µs | 0.85 µs | 0.87 µs |
| tube | 0.99 µs | 0.85 µs | 0.92 µs |

`develop` does no new work. Its only changes are the torn end reading the shared `Wrap`, with
the same arithmetic, and the rip reading `Surface::metric`, with the same closed form. No SH3
or SH4 case reaches the torn end. The differences are load (the before column was run twice,
at the start and the end).

`fold` cost (release, best of 5 × 20,000 calls, rooted at panel 0):

| case | panels | joints followed | per call | per panel |
|---|---|---|---|---|
| bracket | 2 | 1 bend | 0.34 µs | 0.17 µs |
| bracket, kept tail | 2 | 1 bend | 0.33 µs | 0.17 µs |
| ring | 4 | 3 bends, 1 loop | 0.94 µs | 0.24 µs |
| roll | 3 | 2 seams | 0.41 µs | 0.14 µs |
| cone | 1 | none | 0.12 µs | 0.12 µs |
| tube (two rolls, two seams) | 2 | 1 seam, 1 loop | 0.44 µs | 0.22 µs |

Per panel, `fold` does one `Sheet::chart`, one hull pass over the region's outer segments and
one `Rigid2` inverse. Per bend or seam, it builds two anchor frames (one `embed` and one
`tangent` each), one `Wrap::across` for a bend, and three `Rigid3` compositions. Each joint is
followed once. There is no search, iteration or allocation beyond the output vectors, the
walk's queue and the panels' touch lists. On every case, `fold` takes between a seventh and a
quarter of `develop`'s time on the same sheet.

**Open questions.**

- The pin's 1168 fold half: the torn end, folded, should keep off its plane by the
  proportional offset within the fit bound. It needs a world-to-bend frame test. Not in this
  row.
- A panel whose region spans more than a whole turn round its axis overlaps itself in space
  (choice 8). Nothing refuses it yet.
- `ACROSS_TOL` and `FRAME_TOL` are the pin's 1e-9, stated in mm and unitless. They are not
  derived from a part's size.
- `Fold` holds placements only. The folded solid (faces from `embed`, the bend sectors from
  `Bent::axis`) is the scx-make composition 78:1007 assigns.

## ME11b as built (11-29)

ME11 left two things open: the mesh side checked only vertices, and a 1,024-triangle prism took 6 s to prove. ME11b closes the first and cuts the second. Everything stays in `scx-mesh/src/distance.rs`.

What was built:
- `mesh_to_body(mesh, body, Aim, &mut Budget, &Stop) -> Result<Proof, MeshError>`: the one-sided Hausdorff distance from the mesh to the body over every point of every triangle, not just the corners. It uses the branch and bound that `mesh_to_mesh` uses, with the body's faces as the target. Pieces are triangles, split at the midpoint of the longest edge. The lower bound comes from the probe's closed-form distance to the nearest face (the same closed forms as `vertex_distances`). The upper bound is the smaller of:
  - the Lipschitz bound;
  - the least cover bound over the faces near the piece.
  An empty mesh is refused (`MeshRefusal::Empty`).
- The cover bound of one face over a piece (`FaceGeom::cover`) is the smaller of:
  - The rim bound: the largest corner distance to one of the face's line rims. The distance to a segment is convex, so its maximum over the polygon is at a corner.
  - The surface bound: `h + spill`.
    - `h` bounds how far every point of the piece is from its foot on the surface. For a plane, `h` is the largest corner height. For a cylinder, `h = max(ρmax − r, r − ρmin)`, where `ρmin` is the axis's distance to the hull of the projected corners. It is refused when the polygon reaches the axis.
    - The spill bounds how far the feet's shadow leaves the face, in the face's flat coordinates: the plane's own uv, or the cylinder unrolled by arc length.
- The spill. Every rim lies at most `e` inside the convex shadow. Line rims count, and so do circles on a plane, taken as full circles. On a cylinder, axial lines count, and so do circles round the axis, lifted a turn either way. The shadow's centroid must be inside the face at depth `r > e`. The points of the shadow deeper than `e` then form one convex set that no rim crosses, so they lie inside the face. Shrinking the shadow toward the centroid by the share `e / r` reaches them. So the spill is `e·R / r`, where `R` is the farthest corner from the centroid. A relative slack of 1e-14 of the coordinates is taken off `r` and added to `e` and `R`. A rim of any other kind (a circle not parallel to the plane, a cylinder rim that is neither axial nor round the axis) gives no surface bound, and the piece falls back to the rim and Lipschitz bounds.
- Seams. An edge that one face uses twice is left out of that face's rims.
- `prove_fit` now runs `mesh_to_body` with `Aim::Below(d)` and then `face_to_mesh` with `Aim::Below(d)`, both on one budget. If the mesh side is not proven, that result is returned and the face side is not run. The vertex pass is no longer part of the fit.
- Speed (the target side, shared by `face_to_mesh`, `mesh_to_mesh` and `mesh_hausdorff`):
  - **Strip boxes.** Each target triangle goes into the box tree as up to `STRIPS = 32` boxes, one per strip cut parallel to its shortest side, with `k = clamp(long / short, 1, 32)`. Each box is the hull of its strip's four corners, grown by 1e-14 of the triangle's size. An owner map turns boxes back into triangles, and a per-query stamp returns each triangle once.
  - **Staged nearest.** The nearest-triangle query first tries a sixteenth of the hint (at least the pad), widening fourfold up to the full hint while nothing is found, then the found bound. Every triangle within the tolerance is measured, so the least lower bound is still a lower bound.
  - **Clip order.** The clip's candidates are ranked by a plain-float point-to-triangle distance from the probe (Ericson's regions, NaN last), and the nearest `CLIP_TRIANGLES` are kept (`select_nth_unstable_by`, then sort). Previously they were ranked by box distance. Any subset is sound, so this ordering only affects speed.
  - **Early exit.** Both best-of loops in the clip stop at the first triangle that brings the part's bound under the current best.
  - The leftover debug `eprintln!` in `face_to_mesh`'s clip is removed. It wrote a line per piece and called `side_of_cell` twice.
- Dev-dependency `scx-planar`, used to build the extruded L's region in the tests.

Decisions.
1. **A second branch and bound for triangles, not denser vertex sampling.**
   - For: a proof has to be sound for every point. Sampling interiors only moves the gap. The search, heap, budget and `Proof` are the ones `mesh_to_mesh` already uses.
   - Against: `prove_fit` now meters mesh-side pieces as well, 4n of them for an n-gon prism at twice the sagitta (1,024 of 7,906 at n = 256). They are cheap: 19 ms of the 1.46 s.
2. **Cover bound: surface foot plus spill, not just the rim bound.**
   - For: the rim bound alone never proves a triangle lying flat in a face's interior. Its distance to the nearest rim is the triangle's size, not its distance to the face. With the surface bound, a flat triangle in a face is bounded by the rounding, and a facet's chord by its sagitta: the cube is proven in 12 mesh pieces, prism 256 in 1,024.
   - Against: more closed-form code per face kind (planes and cylinders), and other kinds fall back to the Lipschitz bound.
3. **The spill is `e·R / r` with a deep centroid, not `e`.** Two counter-examples were found in adversarial review of earlier drafts:
   - **Hole.** A plane face with a hole a little smaller than the shadow has every rim shallow, but the shadow's middle is off the face. Requiring the centroid to be inside the face and deeper than `e` rules this out.
   - **Acute corner.** A rim that cuts off a sharp corner of the shadow is shallow, but the corner can be long. The first draft, with spill `e`, was unsound there. The homothety factor `R / r` bounds it.
   - For: sound, by the convexity argument above. The bound is `O(e)`, so it tightens as pieces shrink.
   - Against: it can be loose for a thin shadow with an off-centre deep point. The search splits such pieces further.
4. **The vertex pass is dropped from `prove_fit`.**
   - For: the mesh side's lower bounds come from probes at triangle centres, and its upper bound covers the corners, so it implies the vertex check.
   - Against: an `Exceeds` caused by a far vertex is now found by search, not in closed form. That costs pieces, not soundness. `vertex_distances` stays public.
5. **Mesh side first in `prove_fit`, face side only once it is proven.**
   - For: a mesh that leaves the body is the cheaper side to find (prism 256: 1,024 pieces, against 6,882 for the face side).
   - Against: when the mesh side exceeds, the result carries only that side's `at_least`.
6. **Strip boxes, at most 32 per triangle.**
   - For: a cap fan's long triangles had boxes as large as the cap, so every query near the hub returned all of them. Strips track the triangle to within its short side.
   - Against: up to 32 boxes per triangle, plus an owner map. A 1,024-triangle prism has about 33k boxes. A per-query stamp keeps the answers deduplicated.
7. **Staged nearest.**
   - For: the warm-start hint from the previous root can be far larger than the true distance (Hausdorff 256: 1.38M candidates measured, 31.8k after).
   - Against: up to two extra queries when the hint is tight. On the cases below the saving in candidates outweighs them.
8. **Clip candidates ranked by a plain-float distance.**
   - For: box distance ranks a long fan triangle near the probe even when the triangle is far away. Ranking by the true distance keeps the triangles that bound the part. The face side's fit on prism 64 drops from 932 to 812 pieces.
   - Against: a few floating-point operations per candidate. It is only an ordering, so rounding cannot make it unsound.
9. **Trimmed cylinder cells are not done (Q2).**
   - For: the made cylinders' walls are full strips with no trimmed cells, so the gain here is nil. Doing them means arc pcurves on a curved cell, which is not cheap.
   - Against: stays open for bodies whose cylinder walls are trimmed.

Truths (`tests/distance.rs`, 14 tests; no test removed):
- New: `a_chord_across_a_concave_notch_is_found_by_the_mesh_side`. The body is an L extruded to height 1. The mesh is its exact triangulation plus a fin with corners on the two walls either side of the notch, (2, 0.9, 0.1), (0.9, 2, 0.1) and (2, 0.9, 0.9). The fin's edge across the notch is 0.45 from the body at its middle. The test asserts:
  - every vertex distance ≤ 1e-11;
  - `face_to_mesh` proves ≤ 1e-11;
  - `mesh_to_body` with `Within(1e-3)` encloses 0.45;
  - `prove_fit` at 0.1 exceeds;
  - `prove_fit` at 0.5 is proven.
  Main's `prove_fit` used only the first two sides, so it proved the fit at 0.1. This test fails on main.
- New: `sampled_mesh_side_oracle_never_exceeds_the_bound`. Ten seeded random triangles (slivers among them) each against the L and a unit cylinder. An exact point-to-face oracle is evaluated on a 40-step grid. It never exceeds the upper bound, and the lower bound is within the slack plus grid spacing of the oracle's maximum.
- Widened:
  - `cube_mesh_against_the_cube_is_proven_at_zero`: `mesh_to_body` `Below(1e-9)` is proven ≤ 1e-11 in 12 pieces.
  - `an_inscribed_prism_against_its_cylinder_is_the_sagitta`: `mesh_to_body` encloses the sagitta in 4n pieces, and `Within` holds it to the slack.
  - `an_empty_mesh_is_refused` covers `mesh_to_body`.

Deviations.
- `prove_fit` no longer runs the vertex pass, and its budget now counts mesh-side pieces. Callers that sized a budget from ME11's counts need about 4n more for an n-gon prism.
- `Short::Precision`'s doc now reads "the piece that keeps the aim open cannot be split finer in floating point". The vertex-straddle case it named is gone with the vertex pass.
- The debug `eprintln!` that ME11 merged in the clip is removed.

Counts (release, `cargo test --release`, main box). Before is main at db6a03b2 with throwaway counters, measured under heavy load: its prism 256 fit took 11.35 s here against ME11's recorded 6.0 s, so compare candidates and pieces first. After was measured at low load. "Near" is the nearest-triangle query's candidates, "clip" the clip query's candidates (before ranking to 48). Fit pieces after are mesh side + face side.

| case | pieces before | pieces after | near before → after | clip before → after | time before → after |
|---|---|---|---|---|---|
| cube, fit 1e-4 | 6 | 12 + 6 | 62 → 12 | 60 → 60 | 5.6 → 1.8 ms |
| prism 16, fit 2·sagitta | 172 | 64 + 172 | 1,756 → 444 | 4,816 → 4,668 | 411 → 42 ms |
| prism 16, face `Within(sag/10)` | 572 | 572 | 3,124 → 1,404 | 13,384 → 12,960 | 689 → 73 ms |
| prism 64, fit 2·sagitta | 932 | 256 + 812 | 10,880 → 1,898 | 56,586 → 58,292 | 1.78 s → 181 ms |
| prism 64, face `Within(sag/10)` | 12,284 | 12,060 | 51,724 → 20,214 | 149,636 → 147,848 | 3.89 s → 482 ms |
| prism 256, fit 2·sagitta | 6,880 | 1,024 + 6,882 | 122,137 → 26,130 | 514,432 → 467,259 | 11.35 s (6.0 s in ME11) → 1.46 s |
| prism 256, face `Within(sag/10)` | 226,184 | 226,208 | 900,240 → 279,873 | 1,799,609 → 1,503,462 | 15.67 → 5.96 s |
| prism 256, mesh side `Below(2·sag)` | — | 1,024 (2,560 cover calls) | — | — | 18.9 ms |
| prism 256, mesh side `Within(sag/10)` | — | 1,026 | — | — | 18.4 ms |
| Hausdorff prism 64 vs 65 | 522 | 522 | 88,816 → 2,537 | 84,861 → 84,571 | 188 → 50 ms |
| Hausdorff prism 256 vs 257 | 2,052 | 2,052 | 1,392,097 → 31,791 | 1,299,656 → 1,299,038 | 1.92 s → 646 ms |
| vertex side, 34 / 514 / 16,386 vertices | — | — | — | — | 2.2 / 31.3 / 902 → 1.9 / 27.5 / 919 ms |

Every deviation and lower bound that both columns report is identical to the last digit, except the cube's fit, which now states the larger of the two sides (1.45e-12 against 1.14e-12). The face side's piece counts move by up to 13% (prism 64 fit), and in both directions, because the clip keeps a different 48 triangles. Per piece, the prism 256 fit went from about 0.9 ms (ME11) to 0.18 ms, mesh side included. The time is now mostly the clip's cuts and the 467k candidates it ranks.

Not done / open:
1. **Clip candidates.** The clip still sees about 60 box-tree candidates per face-side piece at n = 256 (467k), but clips at most 48. A tighter pre-filter (the plain distance against the part's bound) would cut the ranking work. Only time is affected; soundness and piece counts are not.
2. **Trimmed cylinder cells** (Q2), as above.
3. **NURBS and other face kinds** on both sides, for ME5 and ME6. They are still refused by name. Once their closed forms exist, a face kind with no cover bound would fall back to the rim and Lipschitz bounds. That costs pieces, not soundness.


## SH7 as built (11-29)

**What it is.** `t_sheet`, a module of the difftest (`crates/scx-difftest/tests/diff/t_sheet.rs`).
It runs the sheet-metal family by outcome:
- scx's `develop` and `fold`, and the pin's, on the same parts;
- each judged against closed forms, never against the other side;
- scx's side run twice and compared bit for bit.

scx-sheetmetal is a new dev-dependency of scx-difftest. No source in scx-sheetmetal changes.

**One fixture, two builders.**
- Each case's part is written once (`Fixture`: panels as faces and corner lists, joints as anchors and a bend or a seam).
- It is built as `scx_sheetmetal::Sheet` and as the pin's `develop::Sheet`.
- Every measure reads one trait, `Laid`, that both sides answer, so the two sides are asked the same questions through the same code.
- A pin answer that contradicts truth must be covered by a `pin_defects::sheet` entry with its reason. An entry that covers nothing fails.

**Cases and truths (19 cases, 133 scx checks).**
- **L bracket.** 12 cases: a quarter, 60° and 120° turn; R 2 and 0.5; toward and away from the material. Truths:
  - the flat length is `60 + 20 − 2 r tan(θ/2) + θ (R + K T)`, with `r` the drawn face's radius (`R + T` toward, `R` away);
  - the zone is `θ (R + K T)` wide;
  - the folded flange point 30 along and 20 out lies at `(30, −20 cos θ, ±20 sin θ)`, and its far face is `T` along the flange's normal `(0, ±sin θ, cos θ)`;
  - the bend's angle is θ, and there are no loops.
  - Round trips:
    - each zone end lands where its panel's edge does, at both depths;
    - `unwrapped ∘ point` is the identity at depths 0, 0.4T and T, at nine zone points;
    - `flat_point ∘ param` is the identity on the flange's corners and middle.
- **Floor, quarter roll, wall** (r 30, material inside and outside). Truths:
  - the roll's flat is `r_n π/2` wide, with `r_n = 30 ∓ T/2`;
  - the flat length is `40 + r_n π/2 + 30`;
  - the flat area is `100 (40 + r_n π/2 + 30)`;
  - the seams land as one at three points and two depths;
  - the wall's top is at `(50, 70, ±60)`;
  - the roll's faces are 30 and `30 ∓ T` from its axis;
  - `flat_point ∘ param` is the identity on the roll.
- **Cone** (half angle ½, region 40–90 by ½–5½, material inside and outside). Truths:
  - the flat area is the annular sector `½ ((90 + s)² − (40 + s)²) · 5 sin ½`, with `s = ±(T/2) / tan ½`;
  - a point `q.x` along a ruling lies `q.x` from the apex, and its far face `T` off it;
  - `flat_point ∘ param` is the identity.
- **Ring** of four walls and quarter bends. Truths:
  - one flat loop, missing by `4 (40 + BA − 2 setback)`;
  - folded, one loop that misses by 0 in distance and in angle;
  - the zones total `400 BA`.
- **Helical strip** (new; see the whole-turn finding below): the parallelogram (0, 0), (20, 0), (110, 6π), (90, 6π) on a roll of radius 50, material outside. That is three whole turns, a pitch of 30, the strip 20 wide. Truths:
  - the flat area is `20 · 6π · 51`;
  - every flat corner, folded, lands on its surface point;
  - the far edge is `30 − 20 = 10` from the near edge a turn on;
  - the faces are 50 and 52 from the axis.
- **Torn end, folded** (the pin's 1168 fold half; new). The bracket's quarter bend, torn at its far end along `n · p = 0` with `n ∝ (1, ½, ½)` in the bend's frame. Truths:
  - folded, every point of the torn cubic pieces keeps its metal, through the whole thickness, off the plane by `c0 + (c1 − c0) φ/θ`;
  - this holds within the fit's bound, 1e-3.
  - The bend's frame, with the base where it lies, is the world's `(x, z, −y)`.

**Run twice.**
- Each scx case is developed and folded twice.
- The `Debug` text of the `Development` and the `Fold` must be equal, and every measure's bits must be equal.
- Rust prints an `f64` shortest round-trip, so equal text is equal bits.

**Results.**
- scx holds every truth, and its two runs agree to the bit on all 19 cases.
- The pin holds every truth on all 19, so `pin_defects::sheet` is empty.
- That includes the folded torn end and the helical strip, which no pin test asked of it.
- To check that the checks bite, three truths were moved by hand in a throwaway run:
  - the flat length by 0.1% of the setback;
  - the strip's turn gap by 1e-6;
  - the torn end's frame with its y turned over.
- All 14 affected cases then failed on both sides (12 brackets, the torn end, the strip).

**The whole-turn question: `develop` does not refuse it, on purpose.**

The question was whether a roll's or a cone's region spanning more than a whole turn round its axis should be refused. Such a region overlaps itself in space: on the cylinder or the cone, one point of space carries two flat points.

*For refusing:*
- A rectangle `0 ≤ y ≤ 3π` on a roll is metal laid twice through the same place, and no part is made that way.
- It is a cheap check: the outline's box span in y, as the cone's overlap check reads it.

*Against (decisive):*
1. A region whose box spans more than a turn need not overlap itself. A helical strip does not: the parallelogram `t_sheet` folds runs three turns at a pitch of 30 and is 20 wide. That is the spiral-wound duct, a common sheet part, whose flat is exactly that parallelogram. A box test refuses it wrongly.
2. The true test asks whether the region meets its own translate by `2π k` in y, a region-against-region intersection. The same question for two different panels (two flanges folded into each other) is a collision check. `develop` makes no collision check, and the pin made none.
3. The flat is right in either case. `develop` answers for the flat, and the flat of a region past a turn is exact; only the folded solid is in question. Self-contact in space belongs with the folded solid's checks, beside panel-against-panel contact.

*The adversary's answer:* "then the 3π rectangle folds silently into overlapping metal." Yes, as two flanges folded into each other do today. Refusing only the one-panel case, by a box, would turn away real parts to catch a case the other checks do not catch either.

*So:*
- No refusal is added.
- The helical strip stays as a case, so a later box refusal would fail `t_sheet`.
- `FoldedPanel::flat_point` already states that a whole turn is one surface point.

**The cone's `ConeOverlap` (SH4) has the same box shape.**
- It refuses where the box's flat angle passes a turn.
- A helical strip on a cone past a turn in the flat can lie clear of itself, so it too would be refused wrongly.
- It is not changed here: no case reaches it, and the fix (the region against its own turned copy in the flat) belongs with the work above. It is listed as open.

**The pin's 1168 fold half.**
- It is in, as the `bracket-torn-end` case, on both sides.
- It was cheap because `Laid` already gave `bend_point` and `turned`.
- The bend's frame for the base where it lies is the world's `(x, z, −y)`.
- The pin's own test used its corner fixture; here it is the bracket with SH4's tear plane, whose develop half is `a_torn_end_breaks_at_its_closed_form_corner`.

**Choices, with cases for and against.**
1. *In the difftest, not in scx-sheetmetal's tests.*
   - For: the row names the difftest. The pin runs beside scx on the same parts, so a pin contradiction becomes a recorded finding rather than lore. It follows `t_slice7`'s outcome pattern: truth from closed forms, each side judged on its own.
   - Against: default-members hides the difftest, so `cargo test` in the workspace skips it; CI and the gates run it. The sheet-metal crate's own tests (SH3–SH5) stay where they are and still run by default.
2. *One fixture and one `Laid` trait for both sides.*
   - For: the measures are written once, so the two sides cannot drift into different questions.
   - Against: each side's adapter is some 100 lines.
   - Adversary: could an adapter hide a disagreement? Each adapter only renames, apart from the pin's box, which samples 65 points per segment; that is exact for the line-bounded flats measured here.
3. *Bits by `Debug` text.*
   - For: `Development` and `Fold` derive `Debug` and print every `f64` shortest round-trip, so equal text is equal bits. No `Bits` impls are needed for sheet-metal types.
   - Against: a field left out of `Debug` would escape. None is: both derive it.
4. *No work rows.*
   - `develop` and `fold` keep no counter, and adding one to the crate would break the rule of no counters in the crates.
   - Their cost was measured by time in SH3–SH5 and is unchanged here (no source change).

**Deviations.** None in scx-sheetmetal: no source changes. scx-difftest gains a dev-dependency on scx-sheetmetal.

**Work added.**

| what | before | after |
|---|---|---|
| `develop`, `fold` | — | unchanged: no file under `crates/scx-sheetmetal/src` changes |
| difftest test time | — | `t_sheet` 0.01 s (debug, one thread), 19 cases run twice plus the pin once |
| difftest build | — | scx-sheetmetal was already in the workspace; the difftest links it (no new third-party crate) |

**Open questions.**
- A folded panel that meets itself or another panel in space is not checked anywhere (the whole-turn finding). It belongs with the folded solid.
- `ConeOverlap`'s box test refuses a cone helical strip that is clear of itself in the flat. Replacing it with the region against its own turned copy is open.
- `t_sheet` covers planes, rolls, cones, bends, seams and a torn end. Rips, cuts, corner reliefs, slots and SH6's modules are not yet asked by outcome against the pin.

## ME7 as built (11-29)

`scx-mesh::reduce` is solidcore's `mesh_reduce`, ported, with exact guards. Its signature:

```rust
pub fn reduce(mesh: &TriMesh, normals: Option<&[[Vec3; 3]]>, target: Target, report: Report,
              budget: &mut Budget, stop: &Stop) -> Result<Reduced, MeshError>;
pub enum Target { Triangles(usize) }
pub enum Report { Nothing, Deviation { within: Length } }
pub struct Reduced { pub mesh: TriMesh, pub normals: Option<Vec<[Vec3; 3]>>, pub deviation: Option<Length> }
```

New refusals: `MeshRefusal::NormalsCount`, `NormalNotFinite` and `PrecisionNotPositive`. New error: `MeshError::Exhausted`. `scx_algo::BoxTree` gains `refit(item, box) -> bool`, which is O(depth) after the first call builds its parent links once in O(n).

How it differs from the pin:
- **The algorithm is kept.** Quadrics are taken relative to the first position. The queue is the same banded heap with deferral. The rank and the target rule are the same. Each step collapses one endpoint into its best neighbour, and the result has the remaining input positions in input order.
- **Guards.** Crossings use exact `orient3d`/`orient2d` from scx-num in place of the filtered expansions. This changes one pin expectation, and the truth is now exact: a sliver 1e-17 above a triangle no longer conflicts with it. Box queries use tolerance 0, because closed boxes keep touching faces, in place of 64ε padding. The BVH is replaced by a `BoxTree` that is refitted.
- **Hazards removed.** The out-param `propose(.., &mut Vec)` is gone: `candidate` returns `Option<Collapse>`. The bool-mode `star(.., require_interior)` is gone: `load_interior` fills a reused link buffer. Incident lists unlink by a slot index with `swap_remove` instead of `Vec::position`. The star is no longer rebuilt for each candidate: the common-neighbour test binary-searches the link once loaded, and `to`'s star is never built. The 128-face star cap is dropped.
- **Literals.** The fold cosine 0.95 is the named `FOLD_COS`, and the crease cosine is `CREASE_COS`, documented as 30°. The `1e-14` face-normal floor is replaced by a derived bound: `FaceNormal` carries `48ε/L + 4ε`, and an angle test passes only with that bound counted against it. The `2^54` cost scale is replaced by `BAND_SHIFT`, the top bits of the cost.
- **Seams.** Two corner normals agree only in exactly the same direction: the cross product is zero by exact orient2d on each component, and the sense is the same. The pin allowed 32ε after scaling. A near-equal pair such as (0.6, 0, 0.8) against (3, 0, 4) is now a seam. This keeps a vertex and never makes a wrong mesh. A change of length alone is still not a seam.
- **Degenerate faces** protect their corners instead of refusing the whole mesh. Topology refusals belong to `TriMesh`.
- **The retained normal** at `to` is that of its lowest-id face, used when all of its corner normals agree.
- **Budget and Stop.** Each queue pop and each exact pair test is charged one unit and polls `stop`. A budget spent during the reduction gives `Err(Exhausted)`. A budget spent during the proof gives `deviation: None` (ruling J).
- **`Report::Deviation { within }`** runs ME11's `mesh_hausdorff` with `Aim::Within(within)`. `Proven` gives `Some`, anything else `None`, and nothing collapsed gives `Some(0)`. The judged `Reached` count is dropped: it equals `mesh.triangles().len()`. Budget and stop are parameters, matching the rest of scx-mesh, in place of `Cx`.

Tests. `reduce/guard.rs` has the pin's guard tests, including `coplanar_separation_matches_existing_edge_checks` against its legacy edge oracle, plus a same-three-ids case and a `tiny_crossing` case. `reduce/quadric.rs` and `reduce/protect.rs` hold the quadric and protection tests. `tests/reduce.rs` covers:
- a planar grid keeps its area (64), boundary vertices, boundary length, plane and winding
- a tilted plane keeps its input positions on 2z = 3x − y
- an interior fan collapses to 2 triangles whose corner normals follow their vertices
- per-corner seams keep the mesh unchanged
- a seam at one end of an edge is kept, while a length change alone reduces
- a curved scan reaches its target
- at targets 100, 60 and 20, the deviation is at least a sampled Ericson oracle both ways, and within `within` + 5% of it
- `Report::Nothing` gives `None` and the same mesh
- results are deterministic
- malformed normals and precisions are refused
- a stop gives `Stopped` and a 3-unit budget gives `Exhausted`
- a budget that covers only the reduction gives the same mesh and `deviation: None`

Pin tests removed on purpose:
- `cancellation_stops_after_reduction_has_started` proved that the closure was polled during the loop. It is replaced by the stop and budget tests; the callback count has no counterpart.
- `orientation_filters_match_expansions`, `structural_zero_orientations_match_exact` and `orientation_extremes_fall_back_and_duplicates_are_zero` proved the filtered expansions. Those are gone, and exact `orient3d` is tested in scx-num (ME1).
- `index_refits_removed_and_moved_faces`, `construction_permutation_keeps_bounds_with_stable_ids`, `overlap_traversal_short_circuits_and_matches_query_after_refits`, `oversized_bvh_refuses_before_reading_triangles` and `cancellation_interrupts_overlap_traversal` proved the pin's BVH. It is gone; `BoxTree::refit` has `refitted_queries_match_brute_force`.
- `malformed_meshes_are_refused`, `accepts_open_and_closed…` and `rejects_invalid_topology` proved topology checks that now live in `weld`/`TriMesh`, and are covered there.

Counts (Q11 and §7.2). These are release builds on the main box under load. The input is a scan, z = 0.002·r² + 0.05·sin(0.7x), on an n×n grid. Units are budget units: reduction units are pops plus exact tests, and proof pieces are `mesh_hausdorff` pieces at `within` 1e-3. "Cand" is candidates evaluated. "Star faces" is the incident faces of both endpoints over all candidates, which is what the pin rebuilt for each candidate and ME7 does not.

| triangles → target | units | cand | star faces | proof pieces | piece share of units | reduce | with proof | deviation |
|---|---|---|---|---|---|---|---|---|
| 512 → 256 | 13,775 | 128 | 1,396 | 782 | 6% | 3.7 ms | 70 ms | 0.0040 |
| 512 → 64 | 21,153 | 512 | 7,319 | 900 | 4% | 3.5 ms | 179 ms | 0.058 |
| 8,192 → 4,096 | 225,361 | 2,048 | 22,826 | 12,350 | 5% | 35 ms | 848 ms | 0.0040 |
| 8,192 → 1,024 | 304,804 | 4,037 | 44,005 | 10,636 | 3% | 45 ms | 1.15 s | 0.031 |
| 32,768 → 16,384 | 898,949 | 8,193 | 91,676 | 49,344 | 5% | 139 ms | 3.41 s | 0.0040 |
| 32,768 → 4,096 | 1,216,484 | 15,271 | 167,390 | 42,908 | 4% | 180 ms | 4.71 s | 0.029 |

The pieces are 3–6% of the reduction's units, but each piece costs far more than a pair test: with the proof on, the time grows about 20 to 26 times. Pairs dominate the reduction's units, at about 75 to 100 exact tests for each candidate. The pin was not rebuilt to compare times, because the pin workspace is not built here. Its per-candidate star rebuild and `Vec::position` scans, the work counted in "star faces", are gone.

Open:
1. **Proof cost.** `Report::Deviation` costs 20 to 26 times the reduction. Collapse-local bounds, such as each collapse's quadric error or a per-patch Hausdorff, could replace a whole-mesh proof, but they would need their own soundness argument. For now the caller opts in.
2. **Exact pairs per candidate (~90).** In a flat region the patch box meets many faces. A tighter patch, such as the fan's own boxes instead of their union, would cut this. Only time is affected.
3. **Seam strictness.** Exact direction equality keeps vertices whose normals differ only by rounding from different sources. A caller with such normals gets less reduction, never a wrong mesh. A derived tolerance in the style of `FaceNormal` is possible if that bites.
4. **ME11b's clip pre-filter** (open Q1) is not touched: ME7 calls `mesh_hausdorff` and does not reach the clip.
## ME4 as built (11-29)

`scx-mesh` recognises a closed mesh that is a straight extrusion of a planar profile and
rebuilds it as an MK14 prism, accepted by ME11's proof. It is new code in the crate; the
counts below compare its box-tree queries with the pin's pairwise loops.

What was built:
- `extrusion.rs` (private, re-exported):
  - `extrusion(&TriMesh, Fit, &mut Cx) -> Result<Recognised<Extruded, NotExtrusion>, MeshError>`.
  - `Recognised<T, W>::{Found(T), NotRecognised { why: W }}`, generic so ME5 and ME6 reuse it.
  - `Extruded { made: Made<PrismFaces>, frame: Frame, span: Span, proof: Proof }`.
  - `NotExtrusion::{NoCaps, Flat, Side { triangle }, Boundary { vertex }, OffProfile { vertex },
    LoopsMeet { vertex }, Profile(PlanarError), RegionsMeet { first, second }, Exceeds { at_least }}`
    (`#[non_exhaustive]`). The cause returned is the one for the axis of largest area.
  - `AXIS_KEY = 1e7` (the pin's normal key).
  - Steps: axes by area (normals keyed into one hemisphere; an axis only when triangles face
    both ways along it; every such axis tried, largest area first); caps and walls by the
    straight-extrusion predicate; the lower cap's boundary chained into loops; each loop fitted
    (`fit_loop`: a whole circle by Kåsa, else collinear corners removed and circular runs
    replaced by arcs, the rest lines); every wall vertex against the fitted segments by the box
    tree; nesting by ray parity over the raw segments' box tree and `orient2d`; `Region::new`
    certifies the fitted loops; `scx_make::prism` builds one solid per region; `prove_fit`
    accepts.
- `error.rs`: `MeshError::Make(Box<MakeError>)`, and `MeshError::Exhausted(Exhausted)` (added
  by ME7 at the same time; the two merged into ME7's form).
  `MeshError` is now `Clone + PartialEq`, no longer `Copy + Eq` (`MakeError` is neither).
  `weld.rs` builds its `TooLarge` refusal by closure for that reason.
- `Cargo.toml`: `scx-make` and `scx-planar` (layer 4 → 3 and 2, inside 01's edges for
  scx-mesh), dev-dependency `scx-mass` for the volume truths.

Decisions (for / against):
1. **A wall's thickness along the axis is at most the fit's deviation** (twice the projected
   area over the longest projected side). The pin uses 3ε of the part's size. For: the proof
   would refuse anything thicker anyway, and the tolerance is the caller's stated one, not a
   size guess. Against: a mesh noisier than its stated fit ends at `Side` rather than at
   `Exceeds`; both are `NotRecognised`.
2. **ε is the resolution** (`tol.zone`) everywhere the pin derived one from the bounding box:
   cap heights, the arc fitter's slack, the `ON_CIRCLE` floor. For: one documented source.
   Against: none found on the ported cases.
3. **Every two-faced axis is tried** (no top-16). The work is charged; a wrong axis ends at
   its first wrong triangle, so the cost is at most one pass per axis.
4. **Arc runs grow by galloping, then bisection** (`longest_arc`), not one point at a time
   with a 4M refit cap. This assumes "fits within the deviation" is monotone in the run's
   length, which holds for points on one circle and for a run that leaves it, but is not
   proved for noisy input: a longer run that fits after a shorter one failed is missed, and
   the loop keeps lines there (still correct, maybe more faces).
5. **The pin's caps are budget** (R6): `MAX_TRIANGLES`, `MAX_BOUNDARY`, `MAX_LOOPS`, the 32M
   side-vertex cap, the 16M nesting cap and the 4M refit cap are gone. One budget from `cx`
   is charged per triangle classified, boundary edge chained, point fitted per try, box-tree
   candidate tested and ray candidate decided, and the proof draws on the rest of it.
6. **The volume test is dropped** (§3.6); `Proof::Unproven` is still `Found`.
7. **`MR/tests.rs:238` at 64/72**: the caps are annuli whose outer rings are subdivided
   independently (64 and 72 points) and must give one extrusion. The pin's 64/68 went
   through `reconstruct`; the predicate here is the same.
8. **20 × 20 perforated plate ends `Unproven`**: recognition charges 49,445 units and the
   test grants 50,000, so the proof stops on the budget (16 s in debug instead of minutes).
   The faces and the volume are still checked by construction. The 7 × 7 plate and the
   slotted plate are proven in full.

Idiom hunt (pin shapes not ported):
- `extrusion(...) -> Result<Option<Brep>>` and `nest_regions -> Result<Option<..>>`: `None`
  for every failure → `Recognised::NotRecognised { why }`, typed.
- `fit_loop` returned a bare loop with no fit bound → each segment is fitted within the
  stated deviation and ME11 accepts the whole.
- `resolve_slivers(&mut Vec<..>)` out-parameter: belongs to the weld domain; not needed here
  (ME1's weld refuses stray zero-area triangles).
- `TriMesh::volume` with `unwrap_or(Vec3::ZERO)` → the volume test is dropped.
- `&mut Kernel` handed down every call → `&mut Cx` (budget, stop, document).
- `scx-planar::fit` (DX4's fitter, merged alongside) fits a free-form curve with a proved
  bound; ME4 fits a ring of mesh vertices, which has no curve to bound against, so the two
  do not share code. ME11 then proves the whole prism against the mesh.
- Errors classified by message text → `MakeError` causes matched by variant
  (`Unsupported::RegionsMeet`, `Unsupported::Profile`).

Truths (`crates/scx-mesh/tests/extrusion.rs`; the pin's `MR/tests.rs` rows named):
- `a_plate_with_a_hole_is_its_prism` (`:151`): the truth's plate (an L-shaped outline of six
  sides round a hole of radius 4, the hole a 96-gon), 15 thick, fit 0.01: `Proven` (deviation
  0.00994, lower 0.00214); 9 faces by construction (two caps, six sides, the hole's
  cylinder, which is checked for radius and axis); volume
  `(1000 − 16π)·15` within the fit; every vertex within the deviation by ME11's
  `vertex_distances`, checked apart from the proof.
- `caps_tessellated_differently_are_one_extrusion` (`:238`).
- `a_box_is_a_prism` (`:247`).
- `triangles_of_no_area` (`:304`): refused by ME1's weld as typed.
- `a_fit_that_crosses_its_square_is_not_a_profile` (`:328`, the 12-gon crossing):
  `NotRecognised { Profile(..) }`.
- `a_plate_of_20_by_20_holes_is_a_prism` (`:366`), `a_plate_of_7_by_7_holes_is_a_prism`
  (`:371`): faces `6 + 4n²`, volume exact.
- `a_taper_is_not_an_extrusion`, `a_coarse_ring_stays_a_polygon`,
  `refusals_and_endings_are_typed` (open mesh, deviation below resolution, budget, stop).
- Unit tests in `extrusion.rs`: coarse polygons are not rounded, a twelve-gon fits its circle,
  a partial circle becomes one arc, straight corners keep the corners.
- Removed tests: none (the pin's tests were never in this crate).

Work counts (debug build, loaded machine; throwaway counters, removed before commit). "Pin
V·S" is wall vertices × fitted segments, the pin's `MR/mod.rs:549` loop; "pin L²" is its
pairwise nesting. Candidates are the segments the box tree returned and that were tested.

| mesh | triangles | loops | raw / fitted segments | wall-vertex queries | candidates | pin V·S | rays | ray candidates | pin L² | recognition | proof |
|---|---|---|---|---|---|---|---|---|---|---|---|
| box | 12 | 1 | 4 / 4 | 18 | 30 | 72 | — | — | — | 0.9 ms | 0.2 s |
| holed plate (96) | 784 | 2 | 150 / 7 | 300 | 504 | 2,100 | 2 | 5 | 4 | 2.2 ms | 27.9 s |
| holed plate (1024) | 8,208 | 2 | 1,542 / 7 | 3,084 | 5,148 | 21,588 | 2 | 5 | 4 | 9.2 ms | 162 s |
| perforated 7 × 7 | 1,216 | 50 | 256 / 200 | 512 | 1,272 | 102,400 | 50 | 427 | 2,500 | 18 ms | 50.8 s |
| perforated 20 × 20 | 8,652 | 401 | 1,764 / 1,604 | 3,528 | 9,728 | 5,658,912 | 401 | 7,029 | 160,801 | 128 ms | budget (16 s) |
| perforated 40 × 40 | 33,292 | 1,601 | 6,724 / 6,404 | 13,448 | 38,256 | 86,120,992 | 1,601 | 49,805 | 2,563,201 | 581 ms | not run |

On the large perforated plates the box tree tests 0.17 % (20 × 20) and 0.044 % (40 × 40) of the
pin's side-vertex pairs and 4.4 % and 1.9 % of its nesting pairs (the pin's 32M side-vertex
cap alone would have refused the 40 × 40 plate); the pin's 50-loop cap refuses both. Recognition charges 214,189 units on the 40 × 40 plate,
about linear in the triangles (49,445 at 20 × 20). On the
holed plates the profile has 7 fitted segments, so V·S is small either way and the box tree
saves a factor of 4. Recognition is milliseconds; ME11's proof is the whole cost (measured
before ME11b merged; see below).

After merging ME11b (the proof over every triangle point, with strip boxes and staged
nearest), whole test times in debug: the holed plate 13.3 s (was ≈ 28 s), the 7 × 7 plate
35 s (was ≈ 51 s), the 20 × 20 plate 7.7 s (its proof still ends on the budget). ME4's code
did not change: it calls `prove_fit` through the public API only.

Open questions:
- Proof cost: still seconds against recognition's milliseconds (the 7 × 7 test is 35 s in
  debug). A release-build figure and a budget for the 7 × 7 proof are open.
- Galloping assumes monotone fits (decision 4). A noisy run could be missed; the cost is
  extra faces, not a wrong body. A proof of monotonicity, or a bounded linear scan after a
  failed gallop, is open.
- The 20 × 20 test's budget sits 555 units above recognition's charge; a change to what
  recognition charges must move it.
- Loops of one region that touch at a vertex (`LoopsMeet`) and regions that meet
  (`RegionsMeet`) are refused, not split; the pin went to the general reconstruction there.

## ME8 as built (11-30)

Branch `me8`, from main b63dc7f5. `scx_mesh::stl` (`crates/scx-mesh/src/stl.rs`), tests in
`crates/scx-mesh/tests/stl.rs`.

### API

- `stl::read(&[u8]) -> Result<Vec<[Point3; 3]>, StlError>`: binary or ASCII, facets in file order.
- `stl::write(&[[Point3; 3]], Format::{Binary, Ascii}) -> Result<Vec<u8>, StlError>`.
- `StlError` (all `Refused`, `kind()` and `name()`): `TooShort { len }`, `Count { declared,
  present, extra }`, `NotFinite { facet }`, `Expected { facet, word: Word }`, `ExtraVertex { facet }`,
  `TooMany { facets }`, `OutOfRange { facet }`. It is its own type, not a `MeshError` variant: the
  stl module's causes are file causes (a count, a word), and the caller of `read` has no mesh yet.
  The plan's `StlError` name is kept.
- The facets are a soup, so `weld` (ME1) is the next call; a read that welds into a closed box
  is a test.

### Rules

- **Format.** Binary iff the length is exactly `84 + 50 n` for the header's `n` (a header that
  begins `solid` is common in binary files). Else ASCII iff the first word is `solid` and the
  next line's first word is `facet` or `endsolid`. Else a binary count error (or `TooShort`).
  Only an ASCII file whose length equals `84 + 50 n` for the number its bytes 80..84 spell is
  misread, and the length rule decides it.
- **Wrong count.** The pin replaced a wrong or zero count by the facets that fit (`:2051`). Here it is
  `Count { declared, present, extra }`, with a partial facet's bytes in `extra`.
- **Bad facet.** A non-finite vertex coordinate is `NotFinite { facet }` in both formats (the pin
  dropped the facet, and any `|x| >= 1e9`; the size limit is not a validity rule and is not kept).
  ASCII structure faults are `Expected { facet, word }` (the word the grammar needed, or a number
  that did not parse) and `ExtraVertex`. A file with no `endsolid` is `Expected { word: EndSolid }`:
  a cut-off file is refused rather than read as shorter. The first fault by file order is named.
- **Normals** are ignored on read (garbage is common and the winding decides); they are present
  in ASCII and must parse as numbers.
- **ASCII reader** works on bytes (a Latin-1 name reads), ignores case, takes CRLF, a missing final
  newline and several solids in a row, and parses numbers straight to `f64`.
- **Memory.** A binary reservation is `records.len()` over the bytes present, and a count the
  bytes do not hold is refused first: a header claiming `u32::MAX` facets over 84 bytes allocates
  nothing (tested). ASCII grows by facet, bounded by the text.
- **Write.** Binary rounds each coordinate to nearest `f32` (the format's precision) and refuses a
  coordinate that overflows it (`OutOfRange`) or any non-finite one; ASCII writes `{:e}`, the
  shortest text that reads back as the same `f64`. More than `u32::MAX` facets in binary is
  `TooMany` (the count check is tested directly; a 4-billion-facet array is not built). The
  normal is the unit normal in `f64` (zero for no area). The binary header is `scx binary STL`
  padded with spaces (it does not begin `solid`).

### Decisions (proposed coordinator rulings)

1. *Binary write narrows with round-to-nearest, no report of the loss.* For: the file format is
   `f32`; the only exact route (refusing a non-`f32` point) would refuse nearly every body; ASCII is
   the exact route and is bit-equal. Against: a caller may not expect 1e-7 relative movement. Check:
   the volume test bounds the binary volume's change by `3 * 2^-24` of the box. A later
   `Written { max_narrowing }` is cheap if wanted.
2. *Own error type, `Refused` only.* For: causes are file causes and name facets by index; `read`
   runs before any mesh exists. Against: a caller combining reads and welds handles two error
   types; `From<StlError> for MeshError` can be added when ME10 needs it.
3. *Missing `endsolid` is refused.* For: truncation is the commonest hostile or accidental fault and
   the only sign in ASCII. Against: a few exporters omit it. Check: the error names the facet
   count so a caller can see how far it read.
4. *Count mismatch refused, not repaired.* For: the pin's repair hides truncation (a count of 0 with
   data is accepted, and a count too high reads what is there). Against: some writers leave 0
   (streamed output); they now get `Count { declared: 0, present: n }`, which names the fix.

### Sources

The pin (`IO/lib.rs:1194, :1217, :2017`, tests `:2270, :2296`) as reference and lessons; the
STL layout as the format is commonly documented (80-byte header, `u32` count, 50-byte
records, 2-byte attribute; ASCII `solid`/`facet`/`endsolid` grammar). No other source was consulted and no code from other kernels (the format is 40 lines). Kept from the
pin: the length rule for binary and a `solid`-headed binary file. Dropped: silent drops, count
repair, the `1e9` limit, the `u32::MAX` clamp on write.

### Tests (`tests/stl.rs`, 14, plus 1 unit)

Binary bit-equal for `f32` points (with `-0`, `MIN_POSITIVE`, `1e30f32`); ASCII bit-equal for `f64`
(`f64::MAX`, `5e-324`, `1/3`, `-0`); the round-trip volume of the 10 x 20 x 30 box (port of
`IO/lib.rs:2296`) equal to 6000 exactly in both formats (integer coordinates, so the sum is
exact), ASCII bit-equal to the in-memory volume for 0.1 x 0.7 x 1.3 and binary within `3 * 2^-24`
of the closed form; welded to 8 vertices, 12 triangles, closed; widening of `0.1f32` exact; bad
facets 0, 5, 11 named, first of two named, ignored normal; counts too high, too low, zero, partial
facet, trailing byte, under 84 bytes; `u32::MAX` header over 84 bytes; `solid`-headed binary;
every ASCII fault by index; Latin-1 names, upper case, CRLF, several and empty solids, trailing
junk; write refusals (`NotFinite { facet: 12 }`, `OutOfRange`); unit normals; determinism. The pin's
`stl_quirks_read_cleanly` is not ported: it asserts the drops and the count repair that are removed on
purpose (a NaN normal, a zero count with data and non-finite facets read "cleanly" there; here the
NaN normal still reads, and the others are refused by index).

### Cost (release, 1M facets of a 708 x 708 grid; two runs)

| | bytes | write | read |
|---|---|---|---|
| binary | 50 MB | 46-69 ms | 22-42 ms |
| ASCII (irregular `f64`) | 240 MB | 1.1-1.6 s | 0.60-0.76 s |

No existing code path changes, so there is no before/after work to count.

### Open

- `TriMesh` to a soup (`write` takes `&[[Point3; 3]]`) is a small helper ME10 may want.
- ASCII read allocates a facet at a time with no up-front reservation; a pre-count of `facet`
  words would save the growth reallocations if the 0.6 s matters.
- A caller-set cap on facets read (the pin had 20M) is not built: the bound is the bytes.

## LO5 as built (11-30)

`scx_local::delete_faces(body, faces, cx) -> Result<Done<Deleted>, LocalError>`: the faces
`G` are taken out and the gap is closed by the neighbours `N`, in the input's one `Draft`,
without the result contract (R11). The neighbours' uses of edges on `G` are chained end to
start into gap cycles, grouped by connected piece of `G`, and each piece closes in one of two
exact ways or is refused by name.

- **Loop drop.** Every cycle of the piece is a whole loop of one neighbour and that loop is a
  hole (the single-loop record's `is_bounded_region()` is `Some(false)`): the loop is taken
  off and the neighbour's own surface covers the gap. Nothing is computed, so the neighbour
  may be any surface, NURBS included. A boss, a blind pocket and a through hole close so.
  A whole loop that is an outer loop is `GapDoesNotClose { why: OuterBoundary }`; a loop
  whose sense does not show is `Unsupported(LoopSense)`.
- **Collapse.** One cycle over three or four distinct plane, cylinder or cone neighbours,
  with exactly one spoke edge (off `G`, fins on the two runs it joins) at each junction and
  no other edge inside a run. Three runs: the first spoke's hit with the third surface is the
  apex, checked on all three; the junctions merge there. Four runs: for each opposite pair
  `(n_t, n_t+2)` the junction pairs move to where spoke `t` meets `n_t+2` and spoke `t+2`
  meets `n_t` (each point checked on the pair's other spoke), and the new edge is the
  closed-form section of the pair through both points, from B to A, forward in `n_t` and
  reversed in `n_t+2`; a periodic section takes the arc whose middle is nearer the old
  junctions' centroid. Every spoke takes its new interval from LO3's `edge` (refused when it
  would run backwards or shrink to a point). Exactly one candidate must close: two is
  `Unsupported(Ambiguous)`, none `GapDoesNotClose { why: NoMeet }`. A chamfer and a frustum's
  top close so; a box top (opposite walls parallel) and a prism top (three walls parallel to
  each other's spokes) are refused.
- **The §2.6 predicate** is kept conservative: a face outside `G ∪ N` whose box meets the
  hull of the deleted faces' boxes and the closing patch (the neighbour's surface over the
  dropped loop's pcurve box, or the new points, the spokes' added parts and the new edge) is
  `Unsupported(MeetsOtherFaces)`. The Boolean branch (Q3, BO12) is not built.
- LO3's engine is reused, not copied: `Work`, `NewCurve`, `section`, `hit`, `foot`, `fins`,
  `work_box`, `extent`, `edge`, `absent` and `is_analytic` became `pub(crate)` (visibility
  only). LO3's tangent, no-closed-form and non-manifold causes are said as the deletion's own.

Decision (proposed coordinator ruling): **heal by exact closure of the neighbours (loop drop
or collapse to their closed-form meet), refuse with a typed cause otherwise; no cap.**
- For: every result is exact geometry already on the neighbours' surfaces or their
  closed-form meets, so truth tests are closed forms; the loop drop covers the commonest
  features (bosses, pockets, holes) with no computation at all; refusals name why (`NoMeet`,
  `OuterBoundary`) or what is not built yet, never a string; deterministic (BTree orders,
  candidates in fixed order, lowest id survives).
- Against: narrower than the pin's cascade (ring grooves, round junctions, crossing patches
  through FeatureExecutive, the planar three-plane rebuild over any count) and than the
  Boolean-backed defeaturing that OCCT documents; a cap (a new face over the hole) would heal
  more cases, but it changes the body's face set rather than restoring the shape without the
  feature, which is not what deletion means for LO6's blend removal.
- Adversarial check: (1) a candidate that closes but on the wrong side: the spoke-interval
  check refuses a spoke that would reverse, and points A and B must differ, but no
  material-side test is made yet, so a four-run case where only the wrong pair meets would be
  built; it is still a valid closed solid, and the result is held to scx-check by the tests.
  Open: the material-side test (`MeetsBehind`). (2) a loop drop with something else inside
  the hole: any face there meets the patch box and is refused. (3) two pieces sharing a
  junction or loop: refused as `Interacting`. (4) box conservatism over-refuses near other
  features; counts belong to LO10's corpus (the §2.6 change-if).

Sources: the pin (`kernel/src/delete_face.rs` and the ops cascade in `solidcore-ops`, as
reference: its planar rebuild drops loops that run wholly along deleted faces, which is our
loop drop, and moves corners to three-plane meets, which our collapse generalises to analytic
pairs with typed refusals instead of strings); Venkataraman and Sohoni on blend recognition
and suppression (a feature's gap closed by extending the adjacent faces to their mutual
intersection, the cell bounded by them); OCCT's `BRepAlgoAPI_Defeaturing` documentation
(docs only: adjacent faces extended and re-intersected, built on the general fuse; removal
that cannot be healed reported); Parasolid's and ACIS's public descriptions of delete-face
with heal (grow or shrink the neighbours, or cap). springrep (MIT/Apache-2.0) has no face
deletion to read.

Cost (opt build, one call; work = SSI calls + curve-surface hits):

| case | work | time |
|---|---|---|
| boss (block ∪ box), 5 faces | 0 | 67 µs |
| blind pocket, 5 faces | 0 | 47 µs |
| through hole wall | 0 | 47 µs |
| chamfer, one face (4 runs) | 4 (2 hits + 1 section for the walls, 1 missed hit for the caps) | 212 µs |
| frustum top (3 runs) | 1 | 66 µs |

No existing path changes work: LO3's items changed visibility only, and its tests' exact work
counts (box top 4 + 4, cylinder 2 + 2) still hold.

Tests (`crates/scx-local/tests/delete.rs`, 8): boss, pocket and through hole back to the
block's 1000; chamfer back to 1000 with the new edge on x = y = 10 from z = 0 to 10; frustum
top to the tetrahedron's 100 with the apex at (2, 2, 6); each result `Class::Solid` and its
record bytes equal over two runs; box top refused `GapDoesNotClose { NoMeet }`; triangular
prism top refused; empty and every-face input refused.

Open: the Boolean branch for closures through other faces (Q3, BO12); the material-side test;
four runs meeting at one point; five or more runs (a slot end), two runs (a ring groove),
repeated neighbours and mixed cycles; spheres and tori as collapsing neighbours; NURBS
neighbours in a collapse (`LO3n`); §7.2's merge-branch count waits for that branch.

## LO11 as built (11-30)

`scx_local::draft_faces(body, faces, neutral, pull, angle, cx) -> Result<Done<Drafted>,
LocalError>`: each face's surface is turned by `angle` toward the pull about its line or circle
on the neutral plane. The result is rebuilt through LO3's `replace_faces` with the new
surfaces, then checked for break-through. Angle 0 returns the body unchanged with work 0. The
types already rule out a non-unit, NaN or zero pull (`UnitVec3`). Angles that are not finite,
or reach a quarter turn, are `AngleOutOfRange`.

- **Plane.** The pin's interval hinge proof is ported in `Ivl`.
  - `n . p` beyond `PLANE_ACROSS_PULL` is `PlaneAcrossPull`, and `p . N` under
    `PULL_ACROSS_PLANE` is `PullInNeutralPlane`.
  - `m = N - n (n . N)` must have `m . N` proved positive and conditioned (width within
    `2^-20` of its value). Otherwise the result is `PlaneParallelToNeutral`, or
    `HingeAlongPull` when the lean's sign is unproved.
  - The hinge is the face plane's trace on the neutral plane. The new outward normal is
    `n cos phi + l sin phi`, with `sin phi = sin theta / sin alpha`, so it meets the pull at
    exactly `sin theta`.
  - `sin theta > sin alpha` is `AngleTooSteep { face, clear }`. Here `clear` is `asin(sin alpha)`
    rounded down, a certified lower bound (Q12). The test checks that the bound itself is
    not refused.
- **Cylinder and cone.**
  - The axis must lie along the pull (`AXIS_ALONG_PULL`, else `AxisNotAlongPull`) and cross
    the neutral plane (else `AxisInNeutralPlane`).
  - The new half-angle is `half - s_p s theta`. Here `s_p` is the sign of the effective axis
    (frame z times sense) along the pull, and `s` is +1 for a pin and -1 for a hole. The
    surface turns about the circle where the old one meets the neutral plane.
  - The frame's axes and sense are kept to the bit. A half-angle of exactly 0 is a
    `Cylinder`, and a quarter turn is `ConeCloses`.
  - A neutral plane at the apex, within the resolution, or past it is
    `NeutralPlanePastApex`. The apex's height `-r/k` differs from the stored slope by a
    rounding, so the exact apex plane computed a 1.8e-15 circle until the resolution was
    used.
- **Break-through.** `replace_faces` judges every face sharing a vertex with a drafted face.
  Each other face `g` is then checked against each drafted `D'` on the result in two ways:
  - where the boxes meet, by the closed-form `analytic::intersect` of the two surfaces over
    their uv boxes. Each section is cut where it crosses an edge, found by a curve-surface
    hit against the edge's other face and kept when it lies on the edge's interval
    (period-aware). Each piece's middle, each cut and each isolated point is then tested
    with `contains_uv` on both faces.
  - by a vertex band test: one of `g`'s vertices lies strictly between `D`'s old and new
    surfaces, with its foot on `D'`.
  - Either one is `BreaksThrough { face, hole, clear }`, which names both faces. `clear` is
    a certified lower bound on the angle at which `D'` first reaches `g`'s box: corner
    ratios in `Ivl` with directed rounding for planes, and the `(h, rho)` rectangle for
    cones.

Decisions:

- **Break-through by exact section, not points.**
  - For: no sample count to tune, and a thin face between samples cannot hide.
  - Against: it needs both surfaces analytic. Non-analytic `g` is
    `Unsupported(NotAnalytic)`, and non-coaxial pairs with no closed form are
    `Unsupported(NoClosedForm)`, where the pin would silently skip.
  - Adversarial check: the pocket case. The section of the side and the floor runs only
    through the pocket's opening, so no `contains_uv` midpoint is on the side, and it is not
    refused (the pin's own test 19).
- **`contains_uv` returning `None` counts as on.**
  - For: an unknown is refused, never passed silently.
  - Against: it may over-refuse at tangencies. Counts belong to LO10's corpus.
- **`clear` also on `BreaksThrough`.** This is an addition to the plan row. The caller can
  retry at an angle proved clear of that face's box.
- **`LocalRefusal` lost `Eq`**, because `DraftRefusal` carries `Option<f64>`. No crate
  outside scx-local matches on it.
- **Material side from topology** (`out_sign`: which side's shell is solid), not from
  proving the evaluated normals. The pin's `the_proved_sense_is_the_evaluated_normals` and
  `a_sign_within_its_rounding_is_not_proved` have nothing to test, and were dropped on
  purpose.

Cost (work = SSI calls + curve-surface hits, from throwaway counters; the pin counts point
evaluations, each followed by a face classification):

| case | replace work | break-through work | pin's `drafted_through` |
|---|---|---|---|
| cube side, 5 degrees | 8 | 0 (boxes miss) | 17 x 4 = 68 points |
| oblique hinge | 8 | 0 | 68 |
| pin or hole wall, 5 degrees | 4 | 0 | skipped (not two planes) |
| side near a hole, 5 degrees | 8 | 0 (side box to 38.25, hole to 38) | 17 x 7 = 119 |
| side near a hole, 30 degrees (refused) | 8 | 7 | 119 |
| pocketed side, 5 degrees | 16 | 0 | 17 x 8 = 136 |

LO3's existing paths are unchanged. Its helpers were already crate-visible (LO5), and none was
duplicated.

Tests (`crates/scx-local/tests/draft.rs`, 14). Every success is held to its closed-form
volume, `Class::Solid` and equal record bytes on a second run.

- Truth cases:
  - the cube side becomes the wedge plane through (10, 0, 0) with normal (cos 5, 0, sin 5),
    V = 1000 - 500 tan 5, with work equal to `replace_faces`';
  - an oblique hinge, V = 1000 - 700 tan phi;
  - a pin narrows to the frustum (5, 5 - 10 tan 5) and a hole widens;
  - a pin pulled against its axis;
  - a drafted cylinder keeps its source axis;
  - a cone's generators turn, cancelling to a cylinder at theta = half.
- Refusals:
  - cone neutral planes past or at the apex are refused, and the 15 frustum is not;
  - a cylinder off the pull;
  - steeper than the hinge, with `clear` within 1e-12 below `asin(sin alpha)`;
  - an ill-conditioned hinge;
  - a face that is no side (four plane causes plus the sphere);
  - bad calls (angles, no faces, a repeated face, angle 0).
- Break-through:
  - a side 3 from a hole at 30 degrees is refused, naming the side and the hole wall, with
    `clear` in `(atan 0.1 - 1e-6, atan 0.1]`; at 5 degrees V = 32000 - 20 pi - 8000 tan 5;
  - the pocket: 5 degrees gives 31500 - 7000 tan 5, and 30 degrees is no break-through.
- 13 of the pin's 19 `draft.rs` tests are ported. Dropped on purpose:
  - `hostile_directions_are_refused`, which the types prevent; its angle cases live in
    `bad_calls_are_refused`;
  - `a_moved_input_is_refused_and_a_moved_draft_certifies`,
    `a_drafted_face_refuses_a_scale_that_is_not_uniform` and
    `a_draft_goes_through_its_record_and_certifies_again`, because `DraftDefinition` is not
    ported (R4: a drafted plane is a plane);
  - the two proved-sense tests above.
  - The cone-apex test is new.

Open:

- NURBS hole faces (LO11n, waiting on FT5).
- Non-coaxial cone or cylinder pairs in break-through (`NoClosedForm`).
- Over-refusal counts at tangent sections (LO10 corpus).
- The pin's `drafted_through` point (`at`, `depth`) is not reported. The refusal names the
  faces and the bound instead.

Sources: the pin (`crates/solidcore/src/offset/draft.rs`, as reference: the interval hinge
proof, `THROUGH_POINTS = 17`, and its tests); standard draft-angle geometry (a plane turned
about its parting-line trace, and a cone's half-angle shifted by the draft); LO3 and LO5 as
built. No kernel source beyond the pin was read.

## ME2 as built (11-30)

`scx_mesh::faceted(mesh: &TriMesh, fit: Fit, cx: &mut Cx<'_>) -> Result<Faceted, MeshError>`,
with `Faceted { made: Made<FacetedFaces>, proof: Proof }` and `FacetedFaces { faces:
Vec<FaceSource> }`, where `FaceSource { face, triangles }` names each face's mesh triangles. A
closed mesh becomes a body of planar faces through the mesh's own vertices, accepted by ME11's
`prove_fit`. New typed endings: refusals `ShortEdge { a, b }`, `NoVolume { triangle }`,
`ShellsMeet { vertex }`, `InsideOut { triangle }`; unsupported `FlatTriangle { triangle }`,
`FoldedFace { triangle }`; `MeshError::Defect(MeshDefect::FitExceeded { at_least })`.

Decisions (each argued against the alternatives; sources at the end):

1. **Faces join at the resolution, not at the fit.** Each face keeps its seed triangle's plane
   (its first corner, normal and first side as the frame); a neighbour joins when the rigorous
   upper bound of each of its three corners' distance to that one plane is within the zone.
   For: Q5's ruling (fit is a request, never a coincidence test); 3.6 says "within coincidence";
   neighbours are never compared with each other, so a fine tessellation of a gentle curve
   cannot drift into one face (the cylinder test: 256 strips of a 4096-gon, each strip's
   sagitta 2.9e-7 and its neighbour's far corner 2.4e-6 off its plane, become 86 faces of at
   most the angle whose sagitta is the zone). Against: a mesh made in another writer's float
   noise above the zone gets one face per triangle; the caller then reduces or rewelds first.
   The pin joins at an absolute 1e-7 (`COPLANAR`, `MR/faceted.rs:25`), not the document's
   resolution, and compares every corner to the seed plane as here.
2. **`faceted` takes a `Fit` and returns the proof** (78's shape had `faceted(mesh, cx)`).
   For: acceptance by ME11 needs an aim, and ME4's `extrusion` already takes one and returns
   its proof; the caller sees `Proven` or `Unproven`. Against: the body does not depend on the
   fit, only the acceptance; a caller who wants no proof pays for it. Kept: R13 says every form
   is accepted by the proof.
3. **Join tests orientation and pinching as well as distance.** A triangle joins only if its
   corners in the plane's `(u, v)` turn counter-clockwise by exact `orient2d` (on the very
   `(u, v)` the pcurves are made from), and it adds no second wedge at any corner (a corner
   already on the face must meet it across one of the triangle's two sides there). For: each
   face is then a disc with holes whose boundary passes each vertex once, so loops chain
   without choice, no vertex is on two loops (finish's `VertexOnTwoLoops`), and no triangle
   folds back over another (a fold would bound the wrong area). Against: a face that would be
   pinched at a vertex is split into two faces on one plane; coplanar neighbours are not
   merged afterwards. The pin has neither test and walks strands by rotating through the
   triangles at each vertex (`MR/faceted.rs:353`); that handles a pinch but has no answer for a
   fold.
4. **Accuracy records.** A vertex records its largest distance to the planes of the faces it
   bounds and an edge the largest of its ends' distances to its two faces' planes, both
   `Basis::Measured` (no `Claim` states a vertex or edge on a surface; `CurveToIntersection`
   does not fit); a use's bound is certified (`Claim::PcurveOnSurface`, `Method::Interval`, as
   scx-blend and scx-step record theirs) from its ends' distances plus a rounding pad of
   2^-48 of the largest coordinate, since the distance to a plane is affine along a line. Each
   is kept only above the zone. For: 04 §1 (11-26), a record states its basis honestly.
   Against: `Measured` is weaker than a claim; a `Claim` for "vertex on surface" is open.
   Sides shorter than their reach are refused (`ShortEdge`) before finish would report
   `EdgeTooShort`.
5. **Shells and nesting by exact predicates.** Shells are the components through shared
   sides; each faces out or in by the sign of its exact signed volume (`TripleProducts`), zero
   refused as `NoVolume`. Nesting: a ray along +x from one vertex of each shell, crossings
   counted by exact `orient2d` in (y, z) with simulation of simplicity (the ray start moved by
   (ε, ε²)), and exact `orient3d` for whether the crossing lies ahead; a crossing at the start
   itself is `ShellsMeet`. Depth is the number of containers, the parent the container one
   shallower; even depth must face out, odd in, else `InsideOut`. For: decided exactly, so a
   vertex near a face cannot flip containment, and islands in cavities nest to any depth.
   Against: one ray per shell finds a touch only at its start; shells that touch or cross
   elsewhere are not detected (see open). The pin sums a float solid angle against 0.5
   (`MR/faceted.rs:335`), picks the smallest container by volume and nests cavities only one
   level deep.
6. **`Exceeds` is a defect.** The body lies within the zone of the mesh by construction and the
   fit is at least the zone, but ME11 adds each face's accuracy into its upper bound, which can
   reach about twice the zone; at fit = zone the proof may end `Unproven`, never `Exceeds`. So
   `Exceeds` is the operation's own fault (`MeshDefect::FitExceeded`), not a refusal.
7. **The volume test is dropped** (as 3.6 says): the pin compares the rebuilt volume to the
   mesh's at 1e-6 relative (`MR/faceted.rs:220`); the two-sided proof is stronger.

Tests (`crates/scx-mesh/tests/faceted.rs`, 5): a 10 mm cube (1 and 4 by 4 grids per side) has
6 planar faces, 12n edges and `faceted_volume` 1000, no vertex records, every vertex within the
zone of the body (`vertex_distances`), sources covering every triangle once, proven; a cube with
a 4 mm cavity has 12 faces and 936; an island in the cavity plus a separate cube give 945 with 3
solid regions, nesting by winding not order; the gentle cylinder (above) and a 64-gon at radius
100 (66 faces); the pin's `MR/tests.rs:939` (a cube 1e9 from the origin: 6 faces, every vertex
one of the mesh's positions); refusals and endings: deviation below the resolution, open edge,
inside out (an inverted cube; a solid inside a solid), shells meeting, short edge, flat
triangle, exhausted, stopped. Removed tests: none.

Cost (test profile, optimized with debug info, loaded machine; throwaway timers, removed). Build
is the faceting up to `finish`; proof is ME11's `prove_fit` at fit 1e-3 (0.05 in brackets).

| mesh | triangles | faces | build | proof |
|---|---|---|---|---|
| box, 91 by 91 grid per side | 99,372 | 6 | 0.14 s | 22-29 s (26 s) |
| UV sphere r 10, 224 rings | 199,808 | 97,378 | 0.98 s | 19 s (20 s) |
| cylinder r 1, 4096 strips, h 1 | 16,384 | 1,367 | 0.05-0.16 s | 72-93 s (46 s) |

Work added by the build: each triangle is tested against a face's plane once per side by which
a face reaches it (three closed forms and one `orient2d`), so at most three tests per triangle;
loops are one sort of the boundary sides; nesting is one ray per shell against the triangles of
the shells whose box holds its start. One budget unit per triangle tested or counted. Total
budget used with the proof: 513,974 units (box), 1,100,792 (sphere), 124,621 (cylinder). The pin
does the same plane tests; its winding is every triangle of every outer shell per cavity.

Open:
- ME11's proof is the whole cost, and long thin triangles cost it most (the cylinder: 16k
  triangles take longer than the 100k box). Its per-piece cost is ME11's open item.
- Self-intersecting meshes, and shells that touch or cross away from their ray start, are not
  detected; the result would overlap itself. A box-tree triangle-pair check is the natural
  addition (with ME5's validity work).
- Nesting tests each shell's ray against every shell whose box holds it: O(S²) box pairs on
  meshes with many shells.
- Coplanar faces split by the pinch rule are not merged.
- No `Claim` for a vertex or edge on a surface; the records are `Measured`.
- ME11 adds face accuracy into its bound on top of the measured distance, which double counts
  for faceted bodies; the proof can end `Unproven` at fit equal to the zone.

Sources: the pin's `MR/faceted.rs` (seed plane, 1e-7 joining, strand rotation, float solid
angle at 0.5, volume check) and `MR/tests.rs:939`; Shewchuk, "Adaptive Precision
Floating-Point Arithmetic and Fast Robust Geometric Predicates" (1997) for `orient2d` and
`orient3d`; Edelsbrunner and Mücke, "Simulation of Simplicity" (1990) for the ray through a
side or corner; Jacobson, Kavan and Sorkine-Hornung, "Robust Inside-Outside Segmentation using
Generalized Winding Numbers" (2013) for the float solid-angle alternative not taken; the public
Parasolid documentation on tolerant edges and vertices for recording a local accuracy rather
than widening the global one.

## ME5 as built (11-30)

**Built.** `scx_mesh::parts(mesh, fit, cx) -> Result<Recognised<Parted, NotParts>, MeshError>`:
a closed mesh is cut at its planar shoulders into pieces. Each piece is an extrusion (ME4).
The pieces' prisms are joined by `scx_boolean::boolean_all` (BO11, Union), and the union is
accepted by `prove_fit` (ME11) against the whole mesh.

- `Parted { body, pieces: Vec<Extruded>, cuts: Vec<Cut>, proof }`. `Cut { normal, height }` is the plane `p · n = h`.
- `NotParts` is `#[non_exhaustive]`, and the search returns the first reason it met:
  - `NoShoulder`;
  - `Piece { why: NotExtrusion }`;
  - `Cap(CdtError)`;
  - `Half(MeshRefusal)`;
  - `Depth`;
  - `Attempts`;
  - `Exceeds { at_least }`.
- Constants: `MAX_DEPTH = 8`, `MAX_ATTEMPTS = 24` (counted over the whole search) and `MAX_TRIANGLES = 50,000`.
- New errors:
  - `MeshRefusal::TooManyTriangles`;
  - `MeshError::Boolean(BooleanError)`, raised when the union does not finish;
  - `MeshDefect::SectionOffPlane`.
- `extrusion` is split into a checking front and `extrusion_on`. The latter is crate-visible and charges a caller's budget, so the search charges one budget for everything.
- `scx-tess`: `cdt` is now a public module.
  - `cdt::triangulate(points, segments, &mut Budget) -> Result<Vec<[u32; 3]>, CdtError>` is documented, with an errors section.
  - `Fault` became `pub enum CdtError` (`#[non_exhaustive]`, `kind()`, `Display`, `Error`, `From<Exhausted>`). It has three new input refusals, all checked up front: `NotFinite { point }`, `TooLarge { points }` and `NoSuchPoint { segment }`.
  - `Duplicate { first, second }` now names the two point indices.
  - `face.rs` and `curved.rs` map the new variants to the same defect as before.
- Deps: mesh → boolean, tess (01 already rules both).

**Decisions (proposed rulings).**
1. *Shoulders by axis group, clustered by height; only stepped axes measured.* Triangles are
   grouped by their normal's hemisphere key (ME4's `AXIS_KEY`). Along the group's axis, flat
   triangles (corner heights within the zone) are clustered into bands no wider than the zone. A
   group with two or more clusters measures the mesh's extent along its axis. Each cluster
   lying strictly inside that extent (by more than the zone at both ends) is a cut, ranked by
   area.
   - For: there is one sort and one vertex pass per stepped axis, and cylinder wall strips (one
     cluster each) cost nothing. Ties are deterministic (key, then height). Nothing is dropped
     by a cap.
   - Against: the pin takes only the top 6 axes and 8 cuts per level, with an area floor of 1e-3
     of the total. Without those limits a mesh with many small ledges can spend its attempts on
     them.
   - Adversarial check: `MAX_ATTEMPTS` already bounds the search, and largest-first ordering
     puts real shoulders first. A floor would make the answer depend on a tuned ratio (R6).
     Kept.
2. *Crossings as a function of the edge.* Each edge that crosses the plane is cut once, keyed by
   (lower id, higher id) and computed from the lower end, then projected onto the plane. Vertices
   within the zone of the plane are projected onto it.
   - For: both triangles sharing an edge get the same vertex exactly, so the halves are
     manifold by construction. The pin welds crossings on an ε grid instead.
   - Against: projecting a vertex lying in the zone moves it by up to the zone. That is inside
     every fit, since a fit is at least the resolution.
3. *One CDT per section, used twice.* The open edges of the lower half are triangulated once in
   the plane's frame (`Frame::new(plane point, n, hint(n))`, no added points). The triangles go
   counter-clockwise to the lower half and reversed to the upper half.
   - For: the two caps match exactly, and the cost is half that of capping each half alone.
   - Against: the pin clips and fans each polygon and caps with spade. Spade is ruled out
     (layers allow no external crates), and a fan is wrong for non-convex sections.
   - Adversarial check: a section whose loops touch at a vertex gives a non-manifold half. That
     is refused as `NotParts::Half`, not mis-built.
4. *Depth 0 is not tried as an extrusion.* R14's order (`reconstruct`, ME6) tries the extrusion
   first, so `parts` would repeat that work. Pieces at depth 1 and below try `extrusion_on`
   first.
5. *Union errors stop the operation (R14).* `Exhausted` → `MeshError::Exhausted`, `Cancelled` →
   `Stopped`, and any other error → `MeshError::Boolean`. The union runs on a step `Cx` whose
   settings carry the remaining budget, and its `report.work` is charged back.
6. *Every piece keeps its own ME4 proof; the union is proven again.*
   - For: the result's proof covers the body that is actually returned, including the merged
     shoulder faces.
   - Against: the proof is done twice (see the counts below). This is Open.
7. *Caps not ported.* The pin's 32 components and 256 faces become budget (R6).
   `MAX_TRIANGLES` stays a refusal (78 §3.6).

**Sources.**
- The pin's `MR/parts.rs` (cut candidates, `half`, `components`, the 24/8 limits) and
  `MR/tests.rs:466-1026`.
- 78 §3.6, R6, R13 and R14.
- Shewchuk's predicates, used through `orient2d` in the CDT.
- No other kernel's code or docs were read for this row: no permissive clone was at hand, and
  this builder has no sub-agents to fetch one. Decisions 2 and 3 depart from the pin on
  correctness grounds alone (an exact shared crossing instead of an ε weld; a CDT instead of a
  fan). Checking them against Manifold's split-by-plane (Apache-2.0) is Open.

**Tests** (`crates/scx-mesh/tests/parts.rs`, 7). Truths are derived in the test, not copied:
- Two stepped cylinders: 144π·4 + 64π·5 = 896π. Three steps: 576π + 300π + 192π = 1068π.
- Rings are 96-gons, each with its own angular phase, and x, y rounded to f32.
- Volume bound: Σ 2π·r·h·5e-5, the first-order effect of a radius error of 5e-5. The f32 rounding is under 2e-6.
- What each stepped case checks:
  - the piece and cut count, the cut planes, and that larger shoulders are cut first;
  - the proof `Proven` within the fit;
  - every mesh vertex within the fit of the union, by the closed-form distances;
  - face count 5 or 7, which needs BO11 to merge the coplanar shoulder.
- Both meshes are also turned by 0.43 about (1, 2, 3), moved, and rounded to f32 again. They
  still part, and their volumes are within the same bound.
- Octahedron (8·r³/6 = 4000/3), the cube trimmed by x + y + z ≤ 30 (30³/6 − 3·10³/6 = 4000) and
  the 20×10×4 box (800):
  - `NotParts::NoShoulder`;
  - the faceted body's `faceted_volume` within 1e-9 relative of the truth.
- Typed refusals and endings: deviation below the resolution, open edge, `TooManyTriangles`
  (8n triangles with n = 6,251), budget 1,000 → `Exhausted`, stop → `Stopped`.
- CDT tests updated for `Duplicate { first, second }`, `NotFinite`, `NoSuchPoint` and the
  kinds.

**Work counts** (throwaway instrumentation, not committed; test profile):

| case | attempts | search units (shoulders, cuts, caps, piece extrusions + proofs) | union units | union time | final proof units | final proof time |
|---|---|---|---|---|---|---|
| 896π axis-aligned | 1 | 7,946 | 65 | 0.4-0.6 ms | 2,217 | 0.34-0.36 s |
| 1068π axis-aligned | 2 | 15,471 | 170 | 0.8-0.9 ms | 2,908 | 0.50-0.83 s |
| 896π turned | 2 | 29,566 | 104 | 0.3-0.7 ms | 2,191 | 0.30-0.53 s |
| 1068π turned | 6 | 90,883 | 288 | 1.0 ms | 2,902 | 0.54 s |

The proofs dominate. The union costs about 1 ms. Turned meshes spend some attempts on cuts
whose pieces fail.

Existing paths:
- `extrusion` has the same loop and the same charges, only moved into `extrusion_on`. No added work.
- `triangulate` gains one O(n + s) validation pass (finiteness, segment indices, size). It charges no budget units, and the scx-tess CDT, face and curved tests pass unchanged.
- No difftest was run: scx-tess is not compared code, and its triangulation output is unchanged.

**Bugs.** None found in BO11. The coplanar shoulder faces merged as hoped (5 and 7 faces).

**Checks:**
- `cargo fmt --all --check`: clean.
- `cargo clippy -p scx-mesh -p scx-tess --all-targets -- -D warnings`: Finished.
- nextest, parts and extrusion binaries: 17 passed. scx-tess cdt, face and curved tests: 47 passed.
- `xtask lint`: passed.

**Open.**
- Drop the per-piece proofs, keeping only the union's (about half the proof cost), or keep
  them as evidence per piece.
- Shoulder flatness is judged against the zone. The turned f32 meshes pass because their
  rounding (under 2e-6 at these coordinates) stayed within one cluster. Coarser noise needs a
  fit-scaled band or the pin's `shoulder_direction` refit. That is a 78 Q5 question (the fit is
  a request, not a tolerance).
- Shoulders on non-planar steps (cones, fillets) and NURBS pieces wait on Q6.
- ME6 wires `parts` into `reconstruct` after `extrusion` (R14).

## ME6 as built (11-30)

**Built.** `scx_mesh::reconstruct(mesh, fit, cx) -> Result<Reconstructed, MeshError>` tries the
forms in R14's order: `extrusion` (ME4), then `parts` (ME5), then `faceted` (ME2). Each is
accepted by ME11's `prove_fit`. A form that is not recognised passes to the next; any error
stops the whole.

- `Reconstructed { body, form: Form, faces: Vec<FaceSource>, proof: Proof }`.
- `Form` is `#[non_exhaustive]`:
  - `Extrusion { frame, span }`;
  - `Parts { pieces: Vec<Piece>, cuts: Vec<Cut>, extrusion: NotExtrusion }`;
  - `Faceted { extrusion: NotExtrusion, parts: NotParts }`.
  Each later form carries the typed reasons the earlier ones were declined.
- Checks up front, in this order: the fit (finite and at least the resolution, else
  `DeviationBelowResolution`); closedness (the mesh's own refusals); no triangles (`Empty`);
  more than `MAX_TRIANGLES` (`TooManyTriangles`, a refusal, 78 §3.6). Faceted's `Exceeds` stays
  `MeshDefect::FitExceeded`.
- One budget from `cx` covers every form, every proof and the sources. To share it,
  `parts_on` and `faceted_on` are now crate-visible, next to ME5's `extrusion_on`.
- Per-face sources (`sources.rs`, crate-private):
  - The faceted body keeps its exact build sources.
  - For a fitted body, each triangle goes to one face: the smallest by the key (normal line
    more than 60° off, centroid's foot outside the face, centroid distance from the surface,
    face id). Candidates are the faces whose box meets the triangle's box widened by the
    deviation. When none meet, the widening is ×4 more, then all faces.
  - The `FaceSource` doc now says which meaning applies.
- ME5's first Open item (decision 3 below):
  - `parts` searches with no per-piece proof and proves the union once.
  - `extrusion.rs`: recognition is split from proof. `first_axis` is generic over the
    acceptance step; `extrusion_unproven` returns the crate-private `Swept`.
  - `Parted.pieces` is now `Vec<Piece { made, frame, span }>`, public. It was `Vec<Extruded>`,
    which carried a proof that is no longer computed.
- `TooManyTriangles`'s wording now names reconstruction.
- No dependencies added. The row's "mesh → mass" was not needed; the volumes are the tests'.

**Decisions (proposed rulings).**
1. *Result shape: `Reconstructed { body, form, faces, proof }`, with the declined forms' reasons
   in `Form`.* This replaces the plan's `Made<Reconstructed>` and
   `Form { Extrusion { axis }, Parts { pieces: usize }, Faceted }`.
   - For: a caller learns why the mesh was not an extrusion or parts without re-running them.
     The extrusion keeps its frame and span, and parts keeps its pieces and cuts. `faces` is
     the per-face table the row asks for, with one shape for every form.
   - Against: the result is larger. `Made`'s `faces` slot would have held the same table.
   - Adversarial check: `Made<R>` pairs a body with a recipe's face map. Here the map is the
     same type for all three forms, so a plain field states it with no generic.
2. *Sources for a fitted body by normal line, then foot side, then distance.*
   - For: a triangle at a rim is within the deviation of both a cap and a wall, but only one
     of them faces its way. The order is total (face id last), so the result is deterministic.
     The cost is 1–6% of a form's time (counts below).
   - Against: the normal test uses the line, not the sense, so on a plate thinner than the
     deviation both caps qualify and the distance decides. A 60° cone is a parameter.
   - Adversarial check: R6 forbids tuned caps that change the answer. Here 60° only orders
     candidates and never refuses, and every triangle is placed. The round-trip tests check
     the partition against the tessellator's own `face_of`: every recognised face holds
     triangles of one tessellated face, and no tessellated face is split.
   - Alternative weighed: the efficient-RANSAC assignment rule (Schnabel, Wahl and Klein 2007:
     distance ε and normal angle α thresholds; recalled, not re-read). That rule leaves points
     unassigned, so it was rejected: every triangle must have a face.
3. *Drop per-piece proofs; prove the union once; rerun with per-piece proofs only if the union
   exceeds* (ME5 Open item 1).
   - For: the union is the returned body, and its two-sided proof covers every point the
     piece proofs covered (a point inside another piece is not on the result).
     Serial parts tests, before → after:
     | Test | Before | After |
     |---|---|---|
     | 896π | 0.672 s | 0.348 s |
     | 1068π | 1.065 s | 0.512 s |
     | turned pair | 1.514 s | 0.724 s |
   - Against: when ME4's fit accepts a piece that the proof would reject, the old search moved
     on to the next cut and the new one only finds out at the union. The rerun restores the
     old outcome, so nothing is recognised less often. That case pays for the search twice.
   - Adversarial check: every existing parts test still finds the same pieces, cuts and face
     counts. No test makes the rerun happen (Open).
4. *`MAX_TRIANGLES` refused before any form, not just parts.* Otherwise a mesh over the bound
   would skip parts and go to faceted, so the form would depend on the triangle count. One
   refusal keeps R14's order the same for every mesh.
5. *The fit is a request (04 Q5).* It is passed to the proof only. Faceted keeps its
   resolution-wide coincidence test. Cones, spheres and tori are left to ME6q (04 Q6).

**Work counts** (optimized test profile, tests run serially, throwaway `Instant` timers
in `reconstruct`, not committed):

| Case | Triangles | Form | Recognise + prove | Sources |
|---|---|---|---|---|
| tessellated box | 12 | extrusion | 1.1–2.5 ms | 0.09–0.34 ms |
| disc | 216 | extrusion | 112–140 ms | 0.9–3.4 ms |
| plate with hole | 196 | extrusion | 153–164 ms | 0.7–4.4 ms |
| field of 4 regions | 480 | extrusion | 243–263 ms | 2.0–10.6 ms |
| stepped 896π (plain, turned) | 768 | parts | 268–323 ms | 3.0–16.8 ms |
| stepped 1068π (plain, turned) | 1152 | parts | 423–461 ms | 5.2–27.8 ms |
| radial damage (faceted) | 768 | faceted | extrusion 0.06 ms, parts 0.8 ms, faceted 317 ms | exact |

- Within each pair, the first sources call is the slower one.
- The proof still dominates every case.
- No work was added on existing paths: `extrusion` and `faceted` charge the same, and `parts`
  does fewer proofs (above).

**Tests** (`tests/reconstruct.rs`, 10; parts 7 and extrusion 10 still pass unchanged).
- The truth row (§7.1 ME6): MK14 prisms are tessellated at chord 0.01, welded and
  reconstructed, in a plain frame and a frame tilted about (1, 2, 3) at (125, −212.5, 60). The
  prisms are:
  - a box;
  - a disc;
  - a plate with a hole;
  - a field of four regions, including a disc island in a hole.
- For each round trip:
  - the form is `Extrusion`;
  - the volume is within 2·area·(proven deviation + chord) of `solid::extrusion`'s `Σ A·h`;
  - the sources cover every triangle once;
  - the partition matches the tessellator's `face_of`.
- Pin cases, each truth derived in closed form here:
  - Stepped cylinders, plain and turned (`MR/tests.rs:505`, `:515`, `:981`): `Parts` with 2
    and 3 pieces, 896π and 1068π within Σ2π·r·h·5e-5.
  - Radial damage of 0.4 (`:525`): `Faceted`, at the mesh's own exact signed volume, with both
    declined reasons typed.
  - Octahedron 4000/3 with 8 faces, and chamfered cube 4000 with 7 faces (`:628`, `:640`).
  - Cavity and disjoint shell (`:770`): 4/3·(1000 − 8 + 27), 24 faces.
  - Box at 1e9 (`:932`): `Extrusion` with a span of 10, 6 faces of 2 triangles each.
- Refusals and endings: a fit below the resolution, a NaN fit, an open mesh, no triangles,
  `TooManyTriangles`, `Exhausted`, `Stopped`.
- Dropped from the pin's file, on purpose:
  - the collinear sliver (`:721`): ME1's weld refuses a zero-area triangle;
  - cap triangulation (`:540`, `:581`): this belongs to scx-tess's `cdt`;
  - the budget and refusal cases tied to the pin's analytic caps (`:358`, `:815`, `:839`,
    `:860`, `:896`): those caps are budget here (R6);
  - the cases already ported in `extrusion.rs`, `parts.rs` and `faceted.rs`, which were not
    repeated.

**Bugs.** None found.

**Checks.**
- `cargo clippy -p scx-mesh --all-targets -- -D warnings`: clean.
- nextest `--test reconstruct --test parts --test extrusion`: 27 passed.
- fmt and `xtask lint`: clean.
- Difftest not run: scx-mesh is not compared.

**Sources.**
- The pin's `mesh_reconstruction/mod.rs` (order, tolerance range, kinds) and `tests.rs`
  (shapes).
- 78 §3.6, R6, R13, R14, §7.1, and ME5's as-built Open.
- Schnabel, Wahl and Klein, "Efficient RANSAC for Point-Cloud Shape Detection" (2007),
  recalled, for the assignment rule weighed in decision 2.
- No other kernel's code was read.

**Open.**
- No test reaches the parts rerun (union exceeds while every piece passes ME4's fit). A mesh
  that triggers it is wanted.
- Sources for cones, spheres and tori come with ME6q (04 Q6). `score` returns none for those
  surfaces today, so they never win a triangle.
- ME5's other Open items stand, including the Manifold split-by-plane comparison.
## ME11p as built (11-30)

ME2 measured `prove_fit` at 22-29 s for a 99k-triangle box, about 50 s for a 200k-triangle
sphere, and 46-93 s for a 16k-triangle cylinder of 4096 strips. ME11p makes it fast without
changing what it certifies. Each bound is still a rigorous upper bound (rounded up, with the
same pad and face accuracy). The proof's outcomes and the existing tests are unchanged. No
public signature changed.

Where the work went (side-channel counters, removed):
- **Box.** 17k face pieces, each refined until it lay over at most 48 triangles so the clip
  bound could retire it. That meant 7.5M clip candidates for six planar faces that lie exactly
  on the mesh.
- **Cylinder.** The two caps are faces with 4096 rims each. Every distance and cover bound
  measured all 4096 rims; the mesh side made 5.8M face cover calls.
- **Sphere.** The mesh side took three quarters of the time. Alternate pole-fan triangles put
  the nearest-face hint far from the next probe, so each query measured about 450 faces.

Changes, each argued for and against and then checked adversarially:

1. **A third piece bound, the shadow bound** (face to mesh). Take the triangles near a
   piece `Q` whose corners all lie within height `H` of `Q`'s plane, and cast them onto that
   plane. Their boundary chain is their sides less those a neighbour runs the other way,
   matched by vertex number. A point's winding number is the signed count of shadows that
   hold it, computed with exact `orient2d` and a simulated perturbation on a side. If it is
   nonzero, some mesh point lies straight above or below, no farther than the highest cast
   corner. The existing `spill` treats the chain as rims and nonzero winding as inside, and
   bounds how far a point of `Q` can be from a covered point. The bound is `Q`'s height plus
   the spill plus the highest corner. `H` is `d` under `Below(d)`, else the Lipschitz bound.
   The clip is skipped when the shadow bound retires the piece. The shadow gives up as soon as
   one cast triangle's height alone would keep it from retiring the piece.
   - For: a planar face over any number of triangles is one piece. The box needs 6 face
     pieces instead of 17k, and its deviation drops from 8.6e-4 to 1.5e-12, which is the
     rounding. Tang et al. use the same idea when they cull a whole triangle group once its
     bound already meets the goal.
   - Against: each piece the shadow does not retire pays one more box-tree query and a height
     check per near triangle. On the inscribed-prism test that was 2,754 shadow attempts and
     8,359 height checks, against the clip's 18,880 candidates and 128,665 cuts, with
     unchanged piece counts. Paired times stayed within noise (0.161 to 0.150 s; 0.204 to
     0.214 s).
   - Adversarial: could the chain miss a hole or a fold-back?
     - A hole leaves its rim in the chain.
     - A fold-back cancels its count to zero, so `spill` sees an Outside point or a deep chain
       edge and fails.
     - A triangle above `H` is not cast. Its sides then stay in the chain, so its shadow
       counts as uncovered.
     - An edge shared by three or more triangles keeps its net count, which is handled
       correctly.
     - Tests cover a hole (`a_hole_in_the_mesh_is_not_covered_by_its_shadow`; it fails if the
       chain is dropped) and a fold-back and a shared corner (unit tests).
2. **Rim trees.** A face with more than 16 rims keeps a box tree over them (segment hulls,
   and the full circle box for arcs).
   - Distance to a face: when the point's foot lies Inside, only the surface is measured. When
     the foot lies Outside, the nearest rim is found by an expanding search that starts from
     the surface distance.
   - Cover bound: only rims within reach of the piece are passed to `spill`.
   - For: a 4096-rim cap costs a few rims per query. Against: one tree per many-rimmed face,
     built once per `prove_fit`.
   - Adversarial: `spill`'s rounding slack counts only the rims it is given, so fewer rims
     means less slack. This is sound, because each rim distance is itself rounded up.
   - The unit test `a_rim_tree_finds_what_every_rim_finds` compares indexed and plain faces,
     face by face. Distances must match exactly; cover bounds must agree within 1e-10. It fails
     when the tree's filter is widened wrongly.
3. **Staged nearest face, nearest-first cover with early exit** (mesh to body).
   - The nearest-face query starts at a sixteenth of the hint and widens fourfold.
   - The cover bound tries the probe's nearest face first. It then tries only faces whose
     boxes lie within the best bound so far of the piece's box, and stops once a face retires
     the piece.
   - For: sphere cover calls fell from 2.9M to 0.2M. Against: under `Below(d)` the reported
     deviation can be any value at or below `d`, not the least, because the search stops at
     the first face that suffices. The result `Proven` is unchanged.
4. **Under `Below(d)`, the clip is capped at `d`.** No triangle farther than `d` can bring a
   point under it.

Not done:
- **Long-axis splitting.** After change 1, thin cylinder strips are retired by the shadow
  bound whole, so splitting is not needed.
- **A BVH shared across calls.** Each `prove_fit` builds one `Target`, so there is nothing to
  share.
- **Metro-style sampling** (Cignoni et al.). It is not certified. It remains the test oracle.

**ME2's open note (face accuracy counted twice) is not a real double count.**
- A face's accuracy bounds stored-to-exact. The measured distance bounds stored-to-mesh. So
  exact-to-mesh is at most their sum (09 §3), and adding both is the correct bound.
- Every bench case ends `Proven` at fit equal to the zone (1e-5), because faceted bodies here
  carry no records above the zone.
- An edge-based bound would be tighter only where faceted records exist. Left open.

Measurements: release build, `prove_fit` alone after `faceted`. Pieces are budget units (face
pieces plus mesh pieces). Times are noisy: machine load was 5-45.

| case | triangles | faces | fit | before | after | pieces before / after |
|---|---|---|---|---|---|---|
| box, 91×91 per side | 99,372 | 6 | 1e-3 | 20.3 s | 0.14 s | 116k / 99,378 |
| sphere, 224×448 | 199,808 | 97,378 | 1e-3 | 49.7 s | 3.4-8.5 s | — / 297,208 |
| sphere | | | 1e-5 | — | 4.2-7.1 s | — / 299,552 |
| cylinder, 4096 strips, h 1 | 16,384 | 1,367 | 1e-3 | 80.5 s | 0.47 s | 41,425 face / 1,367 face (17,751 total) |
| cylinder, 4096 strips | | | 0.05 | — | 0.58 s | 3,419 face / 1,367 face |
| cylinder, 256 of 4096 strips, h 0.05 | 1,024 | 89 | 1e-3 / 0.05 / 1e-5 | 1.52 / 0.24 / 10.98 s | 0.055 / 0.073 / 0.041 s | face 2,803 / 99 / 40,801 → 123 / 99 / 89 |
| cylinder, 64 strips, r 100 | 256 | 66 | 1e-3 | 0.1 s | 0.004 s | face 554 → 66 |

- Every case ends `Proven` at all three fits, including fit = zone.
- Existing tests:
  - Piece counts on the inscribed-prism test are unchanged (2,780).
  - The gentle-cylinder extrusion test went from 2.22 to 0.10 s, and the 7×7 plate from 1.98
    to 1.36 s.

Tests added (`tests/distance.rs`, 3, plus 3 unit tests and a third body in the sampled
oracle):
- `a_finely_meshed_cube_is_proven_one_piece_per_face`: 6 face pieces, deviation ≤ 1e-11.
- `a_hole_in_the_mesh_is_not_covered_by_its_shadow`.
- `tiny_triangles_about_a_many_sided_prism_meet_the_nearest_rim`: 200 random cases near a
  40-gon prism's 40-rim caps.
- The 40-gon prism added as a third body to `sampled_mesh_side_oracle_never_exceeds_the_bound`.
- Unit tests: the winding count at a shared side or corner, a fold-back cancelling, and the
  rim tree against every rim.

No tests were removed or weakened.

Sources:
- Tang, Lee, Kim, "Interactive Hausdorff Distance Computation for General Polygonal Models"
  (SIGGRAPH 2009): culling against the goal and nearest-first traversal.
- Cignoni, Rocchini, Scopigno, "Metro: Measuring Error on Simplified Surfaces" (1998):
  sampling, not taken.
- Edelsbrunner and Mücke, "Simulation of Simplicity" (1990).
- Shewchuk's adaptive predicates (`orient2d`).
- The winding number of a closed chain as a coverage count.
- ME11 and ME11b as built (the clip, the spill).

Open:
- Under `Below(d)`, the reported deviation is any certified value ≤ `d`, not the least.
  Callers that want the least use `Within`.
- An edge-based bound for faceted records (see above).
- Sphere cost is now mostly the mesh side: 200k triangle pieces, each against its nearest
  faces.

## LO8 as built (11-30)

**Built.** `scx_local::extend_sheet(sheet, edges, by, how, cx) -> Result<Done<Extended>, LocalError>`
in its own module (`crates/scx-local/src/extend.rs`; LO11 shares the crate). It grows a sheet
past the picked boundary edges (picked by `EdgeId`) by the distance `by`, for line and arc
edges on plane and cylinder faces.

- `Continuation { Natural, Tangent, Curvature }`. Every analytic surface continues as itself,
  so all three give the same result today (a test checks this). The surfaces go through LO1:
  `scx_surface::extend` over the work box returns them unchanged and with no joints, and the
  code checks that.
- `Extended {}` carries nothing. The result is `Done`'s new body and its report.
- Typed errors:
  - `LocalRefusal::Extend(ExtendRefusal)`: `NoEdges`, `NoEdge`, `Repeated`, `NotBoundary`,
    `NotPositive`, `BelowResolution`, `PastCentre`, `NeverMeets`, `WallsDisagree`, `Flips`,
    `Crosses`.
  - `LocalCause::Extend(ExtendUnsupported)`: `Surface`, `Curve`, `Neighbour`, `Vertex`,
    `Unchecked`.
- Each picked edge gets a closed-form *wall*, which is the surface its moved copy lies on. With
  `o = t × N` (t is the loop direction, N the face normal):
  - plane + line: the line moves by `d·o`, and the wall is the plane through it with normal `o`;
  - plane + circle: the radius becomes `r ± d`, and the wall is the cylinder of that radius
    (`PastCentre` if the new radius is under tolerance);
  - cylinder + cross-section circle: the circle moves along the axis, and the wall is the plane
    normal to the axis.
- Vertices:
  - two picked edges: the new curve meets the other edge's wall;
  - one straight neighbour: the reach runs along its line (side extension through the
    neighbour, LO3's case);
  - one curved neighbour on a plane: a tangent line is inserted from the old vertex (LO3's
    tangent continuation);
  - a seam end: every 1-fin edge at that vertex is picked automatically (closure), and the point
    must lie on every picked wall (`WallsDisagree` otherwise);
  - anything else is `Unsupported(Vertex)`.
- Plane faces' new loops are checked as an `scx_planar::Region`, which gives `Crosses` on a
  self-crossing. scx-planar moved from dev-dependencies to dependencies (layer order holds;
  `xtask lint` passes).

**Decisions (proposed rulings).**
1. *Walls in closed form, not the pin's general REACH/offset.* For: on lines and circles the
   moved edge and its wall are exact, so plane trims are grown exactly (the brief asks for
   this) and the only numerical step left is one curve–surface intersection per vertex.
   Against: every new surface kind needs its own wall rule. Adversarial check: a sheared
   neighbour (the trapezoid) and an arc meeting a line (the arch) both land on the closed-form
   points `2 + 5/3`, `4.5` and `√(50+50√2)`. NURBS edges are refused as `Unsupported(Curve)`,
   never approximated, so an unsupported kind cannot give a wrong answer.
2. *Reach only forward, nearest hit.* The intersection runs over `[t, t ± L]`, with L the
   work-box diagonal over the speed (or one period). A hit counts only if it lies outward of the
   old point by more than the tolerance. For: a backward hit would shrink the sheet, and taking
   the nearest hit is deterministic. Against: a neighbour that would meet the wall only past
   the box is refused. Adversarial check: the half arch's side meets nothing forward and is
   refused with `NeverMeets(neighbour)`; it is refused, not reported Unsupported, because the
   geometry has no answer.
   *Exception (#4016): an inner corner*, where the angle inside the sheet is more than 180
   degrees. There the moved edge meets the neighbour between its ends: the sheet grows though the
   neighbour gets shorter, so the reason above still holds. The nearest hit on the neighbour's own
   stretch counts, and a neighbour the edge moves to the end of, or past, is refused with
   `UsedUp(neighbour)`. Level and outer corners are as before.
3. *Seam closure.* Picking one edge at a seam vertex picks the other 1-fin edges there. For: on
   an extruded arch, growing only one leg's top would tear the seam. Against: the caller gets
   more than they named. The automatic picks show in the report's counts, and a vertex with two
   or more seams is `Unsupported(Vertex)`.
4. *No heal.* The pcurves of every touched face are rewritten, then `finish` runs. For: the
   change is local and exact, so healing has nothing to fix, and running it would hide bugs.
   Against: none found. The input is unchanged (tested).
5. *Crossing check only on planes.* For: the region check on planes is exact and cheap.
   Against: a curved face could self-cross unseen. Such faces are reported as
   `Unsupported(Unchecked)`, never passed silently, and this is an open item.
6. *A leg's outer edge may be grown.* The pin refuses this case. Here it gives the closed-form
   box `[-5,-10,0, 5,0,10]` with area `+50`. Truth over pin: the result is a valid sheet.

**Work counts** (throwaway timers, removed before commit; debug build). Work is one
curve–surface intersection per vertex. Nothing is added to existing operations.

| case | intersections | time per call |
|---|---|---|
| rectangle side | 2 | 19 µs |
| quarter disc, bottom line | 2 | 23 µs |
| quarter disc, arc | 2 | 20 µs |
| arch top (with closure) | 4 | 52 µs |

**Tests** (`crates/scx-local/tests/extend.rs`, 14 tests, every truth re-derived in closed form):
- rectangle side: area `72 + 5L`, counts (1,4,4), input unchanged;
- two picked sides: 14×13;
- trapezoid: meets `2 + 5/3` and `4.5` (the pin's `trim_extend.rs:847-848`), with its area and
  boxes;
- sides crossing at +7: `Flips`;
- arched sheet: top `√(50+50√2)`, area `5√(R²−25) + R²·asin(5/R)`, bottom `+50`;
- half arch: top `5 + 5√3`; the side is refused with `NeverMeets`;
- quarter disc tangent edge: `25π + 50`;
- disc 5 → 8: `64π`; a radius-2 hole shrunk by 1: `400 − π`; shrunk by 3: `PastCentre`;
- the three continuations are equal;
- quarter cylinder: `125π`;
- arch on legs: counts (3,10,8); z ∈ {0,15}; area `1.5·(100+50π)`; the outer leg side gives
  `+50`;
- J tip: 58 → 62 at +2, `Crosses` at +4;
- bad distances and edges; a ruling is `Unsupported(Curve)`.

No tests were removed.

**Bugs found.** One test bug: the arc's top is not a vertex, so the box's y1 is 0, not 5.

**Checks.**
- `cargo fmt --check`: ok;
- `cargo clippy -p scx-local --all-targets -- -D warnings`: clean;
- `cargo nextest run -p scx-local -E 'binary(extend)'`: 14 passed;
- `xtask lint`: passed.

No difftest or wasm run was needed: no compared crate changed.

**Sources consulted.**
- The pin as a record of cases: `trim_extend.rs` (the 847-848 meets), `side_extend.rs`,
  `extend_plane.rs` and the ops-layer extend.
- Background, from standard texts and not re-read for this task: Hoschek–Lasser (*Fundamentals
  of CAGD*) and Patrikalakis–Maekawa (*Shape Interrogation*). An offset of a line or a circle in
  its plane is again a line or a circle, and an analytic surface is extended by itself.
- No other kernel's code or documentation was read for this task.

The pin's general offset-and-reach is replaced by closed-form walls (decision 1). It is kept
only as the list of cases to cover.

**Open.**
- Cylinder rulings, and cone, sphere, torus and NURBS faces (LO8n). Tangent and Curvature
  continuations matter only on NURBS (through LO1's joints).
- A crossing check for curved faces.
- A vertex with two or more seams.
- Neighbours that would meet only past the work box.

## LO4 as built (11-30)

`scx_local::move_faces(body, faces, by: Motion, cx) -> Result<Done<Moved>, LocalError>`: each
named face's surface is mapped, then LO3's `replace_faces` closes the body around the new
surfaces. Nothing is rebuilt here: the operation is the surfaces, one refusal and the mapping of
three causes.

- **`Motion`.** `Translate(Vec3)`, `Rotate { point, axis: UnitVec3, angle: f64 }` and
  `Offset(Length)`. The plan wrote `Rotate { axis: Line3, by: Angle }`; there is no `Angle` type
  and `draft_faces` takes radians, so the point, a unit axis and radians are used (`Line3` would
  also have pulled `scx-bodyq`'s type into the signature).
- **Rigid motions** are `Surface::transformed(&Affine)` (`Affine::translation`, `Affine::rotation`):
  an exact image for every analytic kind. A motion that leaves a surface equal returns the body
  as it was with work 0 (LO3's own rule); a slide of a plane within itself or of a cylinder along
  its axis is rebuilt without changing the volume.
- **`Offset`** is `Surface::offset` (80 OF2a) by `out * d`, with `out` the face's material side
  from topology (`out_side`, the one LO11 uses; its `out_sign` now wraps it). Positive grows the
  solid at that face. A sheet's face has no side: `MoveRefusal::NoMaterialSide`. A collapse is
  `OffsetCollapses { face, at }` (the cylinder's `at` is -5 for r 5), overflow
  `OffsetOverflow`, a spindle torus `Unsupported(SpindleOffset)`, a NURBS or procedural face
  `Unsupported(NurbsOffset)` before anything is fitted (LO4n, PK2).
- **`TouchesBlend { faces }` (ruling F).** There is no blend record in step 8 (80's BL1), so a
  blend is read from the body: an edge with exactly one of its two faces moved, a curved analytic
  face on one side, and normals within `TANGENT_ANGLE = 1e-8` rad all along it (the proof
  `scx_bodyq::tangent_all_along`; `Undecided` counts as tangent, as LO11's `contains_uv = None`
  counts as on). The refusal names the curved faces. Planes alone never cost a proof. The remedy
  is in the doc and in `Display`: remove the fillets first (LO6) or move with reblend (80's entry
  in `scx-offset`). `scx-local` gets its `scx-bodyq` edge from 01's table (already listed).
- **Fix in LO3 found by the port.** The pin's round moved out (`:4017`) meets the side
  `x = 20` at `y = 15 +- w`, and the side moved in (`:4042`) meets the round at the same
  `+- 0.995`: the old vertex is the tangent point, so the two hits are equidistant and
  `min_by` took whichever came first. In the first case it took 13.995 and returned a body that
  checks as `Solid` with its round sticking out past its side (V 7908.56 against 7905.88); the
  second case passed only because the first came first. `hit_toward` now breaks a tie within the
  resolution toward the mean of the old corners of the curved faces around the vertex ("the
  round's side"), else of the replaced faces; with no tie it is the old nearest hit. No extra
  intersection is made.

Decisions:

- **Blend by tangent edge, not by recognition.**
  - For: it needs only the proof that exists; it covers cylinder, cone, torus and sphere rounds
    alike; moving a blend with its tangent neighbours together is not wrongly refused.
  - Against: a curved face tangent across one edge only (no fillet) is refused too, and LO6's
    `identify` will say more precisely what a fillet is. LO6 can narrow the predicate.
  - Adversarial check: the plan's "faces next to a blend" would refuse the pin's two cases; they
    are the volume truths of the row. Here `move_faces` refuses both (`TouchesBlend`, naming the
    round) and the same volumes are proved by putting the surface the motion gives on the face
    through `replace_faces`, so the closed forms are still the test of the core.
- **A blend moved with its tangent sides** (round and both sides offset together) is not torn,
  and is refused by LO3 as `TangentMeet` (the new edges are tangent meets, SM6b). Tested by name;
  not supported yet. An edge whose two faces move by one rigid map could be carried over without
  a section; that is a possible LO3 improvement.
- **Offset sign.** Along the outward normal, not the surface's natural normal, so the one rule
  holds for both senses of a hole or a pin.

Cost (throwaway `eprintln` per proof, removed): tangency proofs per `move_faces`, none for
planes alone (all box cases), 2 for a cylinder or cone wall (the two rims; the seam has one face
on both sides and is skipped), 1 for the side next to the round, 4 for the round itself (two
tangent lines, two rims). `replace_faces`'s work is unchanged (its existing assertions, e.g.
`cylinder_to_a_larger_radius` at 4, pass); the tie-break adds a mean of corner points per
vertex.

Tests (`crates/scx-local/tests/move_faces.rs`, 16; every success is held to its closed-form
volume, `Class::Solid` and equal record bytes on a second run):

- box top translated (1200, 700), side translated, slid in its own plane (1000);
- the wedge: x = 10 turned about its bottom edge by 5, -5, 20 degrees, V = 1000 + 500 tan a;
- the top turned about its mid line, V = 1000;
- offsets: top, bottom with east, every face (12^3, 2^3);
- cylinder wall offset +1, -1, 2.5 (pi r^2 h), a cap, a sideways translation, a slide along the
  axis, collapse at -5, and the wall turned 20 degrees (pi r^2 h / cos a, an ellipse rim);
- frustum wall offset by d is radius + d sqrt(1.04);
- the pin's `:4017` (V = 20 (375 + A), tangent edges at (20, 15 + w) and (15 + w, 20)) and
  `:4042` (V = 20 (19.9 * 20 - 4.9 * 5 + Q), edge at (19.9, 15 + sqrt(0.99))), each with the
  `TouchesBlend` refusal naming the round and the volume through `replace_faces`;
- a side far from the round moves freely; a blend with its sides waits on `TangentMeet`; zero
  motions are no change with identical bytes; a sheet has no offset side and its rigid move is
  LO3's `NonManifold`; bad calls; NURBS offset by name; the error text names the remedy.

The pin's `:4017` and `:4042` ran under two "fix sets" (`UpstreamFixes::default` and `all`);
there are no fix sets here, so each runs once. The pin's other `tangent_edges` and
`a_refusal_leaves_the_input...` tests are not ported (the second is no longer a property:
the input is `&Brep`).

Open:

- Offsets and rotations of a sphere or torus wall: LO3 refuses their seams and poles.
- NURBS offsets (LO4n, PK2); tangent-meet outputs (SM6b); a rigid carry of edges between two
  faces moved by one map.
- LO6's recognition may narrow `TouchesBlend`'s predicate.
- Sources: the pin (`local_operation.rs:4017, :4042`, `offset_faces.rs` for the tangent-blend
  notion), 78 §2.6, 80 OF2a as built. No other kernel source was read.

## LO3s as built (11-30)

From LO4's Open: `replace_faces` (and so `move_faces`, `draft_faces`) takes sphere and torus
walls, with their seams and poles, and `move_faces` carries the edges between faces moved by one
rigid map instead of meeting them again.

Built (`crates/scx-local/src/replace.rs`, `motion.rs`; no public signature changed):

- **Seams of a sphere or torus.** A seam of a replaced face becomes the new surface's iso line
  at its `u` start, in closed form: a sphere's meridian circle; a ring torus's meridian circle,
  or for the seam that runs along `u` (found by the old edge's `u` at its start and middle) its
  parallel at the `v` start. A cylinder's or cone's ruling as before. A horn torus, or a seam on
  another kind, is `ReplaceUnsupported::Seam`; a new surface open in `u` is
  `ReplaceRefusal::SeamOpens`.
- **Poles and lone vertices.** A vertex whose every edge is a seam or pole of one replaced face
  is that face's own point: the sphere's pole on the old one's side, the cone's apex, the ring
  torus's seam crossing; it must lie within the tolerance of its foot or the gap does not close.
  Its collapsed edges stay collapsed. A pole at a vertex that must be met by a curve stays
  `Collapsed`. Edges with one fin (a pole's) no longer read as `NonManifold` in the vertex
  walks.
- **Sections** of a sphere or torus with its neighbours are SSI's closed forms (a plane's
  circle on a sphere; circles of a plane across or along a torus's axis; coaxial pairs; a
  Villarceau plane's circles); a spiric section is `NoClosedForm`.
- **Orientation of a sphere or torus** is by its sense, not by sampling: its normal points away
  from its centre (or its tube's) for one sense. Sampling a vertex was wrong for a ring moved
  farther than its tube radius (the old vertex foots on the new ring's inner side, and the
  surface was flipped: found by `a_ring_given_a_new_torus`). Planes, cylinders and cones keep
  the sampled rule.
- **Rigid carry.** `replace_carrying(body, with, Option<Carry>, cx)` (crate-private;
  `replace_faces` passes `None`). `Carry { map: Affine, faces }`: an edge whose fins are all
  carried is the old curve under `Curve::transformed` with its interval shifted; a vertex whose
  faces are all carried is `map.apply` of its point; a carried face is not reoriented; a carried
  seam or pole needs no seam rule. An edge carried with an end that is not is the carried curve
  cut at the end met, never turned. The work box is built only when something is still met.
  `move_faces` passes the map for `Translate` and `Rotate`; `Offset` has none.

Decision (proposed ruling): **carry lives in the replace planner, fed by `move_faces`.**

- For: only the caller knows the map; recovering one from surfaces is ambiguous (a plane's
  image is any motion in its plane, a sphere's any rotation about its centre). In the planner
  it reuses vertex placing, edge cutting, pcurves and healing; in `move_faces` it would copy
  them. The public `replace_faces` signature is unchanged.
- Against: another caller replacing faces with rigidly moved surfaces (a pattern, a mate)
  gets no carry until the input is public; a crate-private parameter is a second entry.
- Adversarial check: could carry give a wrong body where meeting again was right? Only if an
  edge's faces are all carried but its image is not on both images. A rigid map maps the
  intersection of two surfaces onto the intersection of their images, so it is exact; every
  vertex with an uncarried face is met as before. A carried edge whose end is met keeps the
  carried line, which lies on both carried faces by the same argument.

Decision: **sphere and torus orientation by sense**, above. For: exact and independent of where
the new surface stands. Against: a caller wanting a hollow (inward) sphere must give the
reversed sense, as `Sphere::new` takes it; that is the surface's own definition.

Work counts (intersections per call, `ssi` sections + `cs` curve-surface hits, throwaway
`eprintln`, removed). Every existing LO3, LO4 and LO11 test (replace, move_faces, draft,
extend binaries) gives the same counts before and after, call for call: no added work.
Carry, measured on the new tests with the map withheld:

| case | without carry | with carry |
|---|---|---|
| box top + east translated | 7 + 6 | 6 + 6 |
| all six box faces translated | 12 + 8 | 0 |
| round + both tangent sides translated | `TangentMeet` | 8 + 8 |
| every face of the rounded block, translated or rotated | `TangentMeet` | 0 |
| whole sphere or ring, translated or rotated | met again, not the moved body | 0 |

New cases' own cost: a whole sphere or ring given a new surface 0 (lone vertices, seam
circles); a hemisphere cut by a new plane 1 + 1; a hemisphere given a new sphere 1 + 1; a half
ring cut by a plane or given a new torus 2 + 2; a dome turned about its centre 1 + 1.

Tests (every success held to its closed form, `Class::Solid` and equal record bytes on a second
run):

- `tests/round_walls.rs` (new, 11): a ball r 5 to r 7 and to r 4 elsewhere (4/3 pi r^3); a ring
  (10, 2) to (12, 3) and moved (Pappus 2 pi^2 R r^2); a hemisphere cut at h = 2, -2, 4.5 (cap
  pi (r - h)^2 (2r + h) / 3, 2 intersections); a hemisphere given r 6, a raised centre, and both
  faces at once; a half ring cut at h = 1, -1, 1.9 (2 pi R (r^2 acos(h/r) - h sqrt(r^2 - h^2)));
  a half ring to minor 3 and lowered; a tilted plane on the torus is `NoClosedForm`; sphere,
  dome, ring and half-ring offsets; a dome turned about its centre; a whole ball and ring
  translated and rotated equal `Draft::transform`'s body record by record with 0
  intersections; a new sphere on a turned frame.
- `tests/move_faces.rs` (+3, 19): the round moved with both tangent sides by (1, 1, 0) is
  20 (441 - 25 + 25 pi / 4), its surface and tangent edges the old ones under the map; every
  face of the rounded block translated and rotated equals `Draft::transform`'s body with 0
  intersections; box top + east translated (1560) and all six (1000, 0 intersections).
- `a_blend_moved_with_its_tangent_sides_waits_on_the_tangent_meet` (Offset) is unchanged: an
  offset has no map. No test removed or weakened.

Checks: `cargo fmt --all -- --check` clean; `cargo clippy -p scx-local --all-targets -- -D
warnings` clean; nextest on replace, move_faces, draft, extend, round_walls: 73 passed;
`cargo run -q -p xtask -- lint`: "lint: passed". No difftest (scx-local is not compared).

Sources: the pin's `local_operation.rs` (it rebuilds every moved face by an extended offset that
intersects again, orients by the old normal, and its `keeps_seams`/`SeamOpened` lesson that a
seam's two lines must lift to one curve, kept here as `SeamOpens`); public kernel documentation
on transforming faces (Parasolid's face transform and OCCT's `BRepBuilderAPI_Transform`, as
recalled, not re-read this session): edges shared only by transformed faces go with the map,
others are recomputed; Pappus's theorem and the cap formula for the truths. Carry departs from
the pin: fewer intersections, and exact where meeting again would be a tangent meet.

Open:

- A Villarceau section on a body: SSI makes the circles, but no test body has a face meeting a
  torus on a Villarceau plane.
- A public carry input on `replace_faces` (or a rigid-map replacement entry) for other callers.
- Horn torus seams and poles; NURBS walls (LO3n); offsets of a blend with its sides still wait
  on SM6b.
## ME6q as built (11-30)

**Built.** The quadric half of reconstruction ME6 left Open (04 Q6): bodies with cones, spheres and
tori, accepted by `prove_fit` as before.

- `scx_mesh::revolution(mesh, fit, cx) -> Recognised<Revolved, NotRevolution>`: a closed mesh as one
  solid of revolution, rebuilt by MK4's `revolve` from a fitted profile of lines and arcs (planes,
  cylinders, cones, spheres, tori). `reconstruct` tries it after parts and before faceted (R14's
  order: extrusion, parts, revolution, faceted).
  - `Revolved { made, frame, proof }`; `Form::Revolution { frame, extrusion, parts }` carries the
    declined reasons as the others do; `Form::Faceted` gains `revolution: NotRevolution` (API
    change). `NotRevolution`: `NoVolume`, `TooManyRings`, `NoProfile`, `Branches`, `OpenProfile`,
    `Profile(PlanarError)`, `Refused(Refusal)`, `Unsupported(Unsupported)`, `Exceeds { at_least }`.
    `MAX_RINGS` (2048) is the one fixed limit.
- The distance proof takes cone, sphere and torus faces (`revolved.rs`, crate-private), in all three
  of its sides (`vertex_distances`, `face_to_mesh`, `mesh_to_body`); nothing else in `prove_fit`
  changed. A collapsed edge (pole, apex) is a point rim.
- Triangle sources (`sources.rs`) for the three kinds, by the ME6 rule: normal line within 60
  degrees, foot side, distance, face id. Every triangle is in one face.

**Recognition** (`revolution.rs`; the plan had no row for it, since 78 §3.6 knew planes and cylinders).
1. *Axis.* The volume centroid and second moments of the mesh (exact tetrahedra sums; `Matrix`'s
   Jacobi): a solid of revolution has its axis through the centroid along the one eigenvector whose
   eigenvalue differs from the pair of the others. The three are tried most distinct first. A
   near-isotropic tensor (a ball, a cube) tries the ball first: the 3D least-squares sphere (Kåsa)
   through the vertices, accepted within a twentieth of the fit, its profile one arc pole to pole.
   The moments' axis is a chord's worth off for a tessellation (asymmetric lattices), so it is made
   exact when the mesh has a circle: vertices in coarse rings about it (a fifth of the fit) give the
   largest ring of at least eight points that lie on one 3D circle within a twentieth of the fit; that
   circle's centre and plane normal are the axis (rounding exact for a tessellation).
2. *Rings and profile.* Vertices within a hundredth of the fit (at least the resolution) of one
   another in `(radius, height)` are one ring (grid cells joined by neighbours). Every vertex lies on
   the surface, so every ring lies on the profile. The rings are chained by their minimum spanning
   tree (Prim, deterministic); a ring with three neighbours is `Branches`. The ends are a pole (on the
   axis), a cap (a triangle all of whose corners are in the end ring: a flat face square to the axis)
   or free; pole and cap ends close along the axis, two free ends close on each other (a torus's tube),
   one free `OpenProfile`.
3. *Fit and body.* ME4's `fit_loop` (whole circle, collinear runs merged, circular runs as arcs) at
   the resolution when the axis is exact, at a twentieth of the fit when it is the moments'; then
   `Region::new` and `revolve(.., Turn::Full)`; `prove_fit` accepts (`Exceeds` is `NotRevolution`).
   Poles and the axis segment are MK4's.

**The proof on the new kinds** (the module `revolved`).
- *Vertex side.* The surface's own `closest` is the distance, and says when the foot is not one point
  (axis, a sphere's centre, a torus's core circle: then only rims, as the cylinder's axis case did).
  A foot outside a face puts the face's nearest point on its boundary because a surface of revolution
  has one interior minimum of distance from a point: the squared distance to the point at angle
  theta and meridian point m is `|x|² + |m|² - 2 h_x h_m - 2 rho_x rho_m cos(theta - theta_x)`, which
  grows with the angle off the point's own meridian plane, so interior minima lie in that plane, where
  the distance to a line or circle has one. A foot `Near` the boundary is taken as inside: a seam is a
  boundary in uv but not in space (found: before, a vertex on a seam got the distance to the nearest
  rim, or infinity with no rim).
- *Face side.* A cell's corners are a planar trapezoid (the two circles of equal `v` have parallel
  chords); the surface lies within `rho_max c_u² / (2 rho)²` (the arc over its chord) plus, on a sphere
  and torus, the meridian arc's `c_v² / 4 r`. First cells are cut at the quarter turns of `u` (and `v`
  where it is an angle), so both sagittas are of at most a quarter turn. Halving goes across the larger
  sagitta, else the physically longer side; cylinders and planes keep ME11b's rules.
- *Mesh side.* For a convex polygon with corners `v_k` and any unit direction `u` in the plane
  square to the axis, a point `x = sum l_k v_k` has `u . x_ab <= rho(x) <= sum l_k rho(v_k)` and linear
  height, so its meridian image lies in the hull `H` of `(u . v_k,ab, h_k)` and `(rho_k, h_k)`: a sliver
  of width `O(e²/rho)`. Over `H` the distance to the meridian is bounded by its corners (a line: affine;
  a circle: largest at a corner, smallest at the hull's nearest point), and so are the foot's `u` (the
  corners' angles) and `v` (affine on a cone, an angle about a point outside `H` on a sphere and torus).
  The foot box is proved inside the face by `side_of_cell`; a box that may meet a rim, the seam or a
  pole gets no bound and the piece is split (so no spill bound for these kinds yet; see Open).

**Decisions (proposed rulings).**
1. *Quadrics enter as a revolution form, not as new surface kinds in extrusion or parts.*
   - For: a cone, sphere or torus appears in reconstruction only on a solid of revolution that MK4
     already builds exactly, so no new construction is needed; the form's decline is typed like the
     others; the proof is the only judge, so every heuristic below can only decline.
   - Against: a part with a cone boss on a plate is not a revolution and stays faceted. Reaching it
     needs segmentation, per-face quadric fits and a B-rep assembly (Open).
   - Adversarial check: an octahedron, a chamfered cube, the radial damage and the cavity pair are
     all declined by the proof or earlier (`Exceeds`, `Branches`); no existing test changed form.
2. *Axis by moments plus a ring circle, ball by sphere least squares; not by normals.*
   - Sources weighed: Schnabel, Wahl and Klein (2007) detect cylinders, cones and tori from minimal
     normal sets with RANSAC (recalled, not re-read); Pottmann and Randrup (1998, rotational surface
     approximation by the null space of the normal lines' Plücker coordinates, recalled). Normal lines
     need vertex normals that carry the chord's error, and their null space is degenerate for exactly
     the shapes here (a sphere: every line through the centre; a cylinder: the lines at infinity).
   - For: moments are exact sums, deterministic, and need no normals; a tessellation's circles are
     exact, so the refined axis makes the arcs exact (a torus's volume is within a millionth of
     `2 pi² R r²` after one false start at 1.5e-6 with the moments' axis alone).
   - Against: the moments' axis is a chord off, and a ball (isotropic) needs its own case; a mesh with
     no circle of eight (a scan) falls back to a fit at a twentieth of the fit.
   - Adversarial check: the first version used the moments' axis alone and fitted rings noisily
     (1,733 rings for a sphere about a wrong axis, fitted arcs and lines in hundreds of faces); the
     ring-circle axis and the ball case replaced it.
3. *The profile by minimum spanning tree over rings, not by the mesh's edges.*
   - For: scx-tess lattices join non-adjacent rows (seam samples, edge samples and interior rows
     interleave on one meridian), so the edges give chords and branches; the tree is the curve's order
     for points sampling it, whatever the triangulation joins.
   - Against: a profile that comes back near itself (a thin wall between two rings closer than the
     rings along the curve) may be chained across; the proof then declines it, it never accepts it.
   - Adversarial check: the first version took the mesh's adjacency and a closure by a joining edge;
     a frustum closed on itself (`Profile(Undecided)`). Ends are now decided by caps and poles.
4. *The proof's new bound has no spill.* The plane's and cylinder's cover bounds are `h + spill`, spill
   from the rims inside the shadow. For revolved faces the foot box is checked by `side_of_cell`
   instead, which has no spill but needs no new rim algebra for circles about other axes.
   - For: one lemma serves all three kinds and the proof's rigour is the existing `side_of_cell`
     certificate; the closed form `closest` is the vertex side.
   - Against: a triangle that touches a rim (every boundary triangle) has no surface bound and is split
     until its Lipschitz bound holds, so boundary pieces dominate the counts below.
5. *A seam foot (`Near`) is inside.* Applies to planes and cylinders too; only seams of other kinds ever
   reach it today (sound before, loose).
6. *Existing tests touched, none removed or weakened.* `distance.rs`'s `a_face_with_no_closed_form_is_unsupported_by_name` used a
   sphere as its unsupported kind; it now uses a NURBS patch of a sphere's uv box, the test's own point
   (an unsupported kind is `FaceKind` by name) unchanged. `reconstruct.rs`'s faceted case matches
   `Form::Faceted { extrusion, parts, .. }` for the new field.

**Work counts** (optimized test profile, tests serial, throwaway `Instant` timers in `reconstruct`, not
committed; the machine ran at load 50, so timings move by tens of percent between runs). ME6's existing
cases on the merged tree, before (main) and after, microseconds:

| Case | Triangles | Form | Before: recognise + prove / sources | After |
|---|---|---|---|---|
| tessellated box | 12 | extrusion | 533-943 / 160-645 | 331-486 / 102-337 |
| disc | 216 | extrusion | 112,265-135,979 / 1,120-4,403 | 105,978-136,980 / 1,083-4,115 |
| plate with hole | 196 | extrusion | 101,012-101,720 / 1,046-5,612 | 89,224-93,855 / 914-5,331 |
| field of 4 regions | 480 | extrusion | 210,367-220,098 / 2,552-13,348 | 202,509-210,032 / 2,456-12,588 |
| stepped 896π | 768 | parts | 266,523-310,992 / 3,863-20,960 | 246,803-293,328 / 3,714-20,523 |
| stepped 1068π | 1152 | parts | 421,228-484,502 / 6,846-34,820 | 413,777-425,006 / 6,872-32,807 |
| radial damage | 768 | faceted | parts 1,188, faceted 98,487 | parts 1,035, revolution 928, faceted 85,494 |
| octahedron | 8 | faceted | faceted 667 | revolution 601, faceted 321 |
| chamfered cube | 16 | faceted | faceted 1,229 | revolution 3,439, faceted 456 |
| cavity + disjoint shell | 24 | faceted | parts 1,168, faceted 1,288 | parts 1,181, revolution 47, faceted 1,960 |

- No work was added on the extrusion and parts paths (found before revolution is tried) or on plane
  and cylinder proofs (the `Near` arm only tightens a seam's bound; ME11p's counts are unchanged).
- Added work: the revolution attempt on a mesh that reaches it, 0.05-3.4 ms on these (0.9 ms on 768
  triangles); it ends at its first decline (ring count, branch, open profile) or at one proof against a
  wrong body (`Exceeds` found early).
- The new forms (made bodies tessellated at chord 0.01, fit 0.05; pieces are `Budget` units of one side):

| Body | Triangles | Faces | mesh to body pieces | face to mesh pieces | reconstruct |
|---|---|---|---|---|---|
| frustum 6, 3, 8 | 562 | 3 | 13,890 | 808 | 0.51 s |
| cone to apex 5, 9 | 98 | 2 | 11,094 | 477 | 0.27 s |
| sphere 7 | 6,950 | 1 | 14,646 | 3,884 | 1.17 s |
| ring torus 8, 2 | 19,346 | 1 | 40,876 | 7,286 | 4.85 s |
| turned part (6 faces) | 6,014 | 6 | 36,184 | 2,957 | 7.90 s |

  The proof dominates (the recognition is milliseconds). Boundary pieces dominate the mesh side (the
  98-triangle cone has 113 pieces per triangle, its fan triangles touching the apex and rim).

**Tests** (`tests/quadrics.rs`, 11, all by closed form derived here; every previous scx-mesh test passes,
125 in all before these 11 and the parts file unchanged).
- Round trips, each in a plain frame and one tilted about (1, 2, 3): a frustum (`pi h (R² + R r + r²)/3`),
  a cone to its apex, a sphere (`4/3 pi r³`), a ring torus (`2 pi² R r²`) and a turned part of every
  kind (a plane, a torus fillet, two cylinders, a cone and a sphere dome, `pi ∫ rho² dh` integrated in
  the test). Each is `Form::Revolution`, proven within the fit, the volume within a millionth of the
  closed form (the quadrics are exact), the face kinds and counts as made, every triangle in one face,
  and the partition equal to the tessellator's `face_of` in both directions.
- The proof: vertices of made bodies zero from them and the body proven against its own tessellation;
  bodies offset by 0.2 (sphere, torus, frustum) exceed the fit with a lower bound between 0.1 and the
  offset plus the chord, `mesh_to_body` and `face_to_mesh` each within `Aim::Within` of that offset
  (lower at least the wall's offset, upper at most offset plus chord); the mesh against the exact body
  within the chord to a tenth of a micron.
- Declines: a torus with a vertex pushed 0.4 is `Branches` or `Exceeds` (typed) and `reconstruct`
  falls to faceted; a box is not a revolution.

**Bugs.** One in ME11b's seam handling (decision 5), sound but loose. Otherwise none.

**Checks.** `cargo clippy -p scx-mesh --all-targets -- -D warnings`, `cargo fmt --check`, `xtask lint`,
nextest of the whole of scx-mesh (see the hand-back for tails). Difftest not run: scx-mesh is not
compared; wasm check not needed (scx-num, scx-algo and scx-nurbs untouched).

**Sources.** The pin's `mesh_reconstruction` (planes and cylinders only; its forms and tolerances as
lessons); `scx_num::Matrix` (the Jacobi and LU solvers, ports of SMLib's); Kåsa's circle fit (the
extrusion's own); Schnabel, Wahl and Klein (2007) and Pottmann and Randrup (1998), recalled, as weighed
in decision 2. No other kernel's code was read.

**Open.**
- Mixed bodies (a cone boss on a plate, a fillet on a prism): not revolutions, so faceted. They need
  segmentation of the mesh into regions, per-region quadric fits (RANSAC of Schnabel et al., or the
  rings' lemma per face) and a B-rep assembly with exact edges.
- Profiles with several loops (a revolved cavity, a washer inside a washer) and spindle tori
  (`Unsupported` by MK4).
- A rim-touching spill bound for revolved faces: boundary pieces are most of the mesh side's count.
- A mesh whose rings are noisy (a scan): fitted at a twentieth of the fit, so arcs may become lines;
  per-face refit would restore them. One vertex off the profile is `Branches`: an outlier-tolerant chain.
- Partial faces of the new kinds (a sector, a trimmed sphere) are covered by the cell and `side_of_cell`
  logic but tested only on whole-turn faces; a horn torus has no test.
- The parts rerun path (ME6 Open) is still not reached. A mesh was tried that the predicate accepts with
  a lean of 0.045 per wall: ME4's wall test (a triangle's height over its longest side) already sees
  the lean plus the chord's sagitta, which is what the proof sees, so the two agree; a case needs a
  piece the predicate takes for a reason the proof does not (a different height or nesting error).

## TA3 as built (11-30)

TA3 landed as its first clean sub-step: the drafted wall as a procedural kind in
`scx-surface`, for any generator the procedural framework takes (line, circle, ellipse over
whole quarter arcs, NURBS curve over its domain). Wiring general curves into
`scx_taper::extrude` is not in this step (Open, below): `scx-planar` has only line, arc and
circle segments, and TA1's offset events are closed-form for those alone.

What was built (`crates/scx-surface/src/procedural/draft.rs`, tests in `draft/tests.rs`):

- `Definition::DraftWall(DraftWall)`, `DraftWall::new(generator, range, up, slope, heights,
  res)`, re-exported with `MAX_DRAFT_PIECES` (4096). The surface is
  `S(u, v) = place(G(u) + v (k + t n(u)))`, `n = unit(k x G')` the generator's left normal
  looking down `k`, `t` the signed slope (positive leans left: inward for a counter-clockwise
  outer loop, as TA1 and TA2 sign it). `u` is the generator's parameter (a conic's quarter-arc
  parameter, as an extrusion's), `v` the height. Accessors `up`, `slope`, `heights`, `range`,
  `aim`, `fold`, `place`.
- A point reads `G` and `G'` together in one dual-number evaluation over the caller's scalar,
  so `f64`, `Ivl` enclosures and the `Ser` jets are the same code; the unit normal's
  components are clipped to `[-1, 1]` as the offset kind's are.
- **Fold check, exact and certified.** With `c = k x G'` and `w = k . (G' x G'')`, the wall
  keeps the generator's side exactly where `Phi(u, v) = |c|^3 - v t w > 0` (derived in the
  module docs; for a plane curve `|G'|^3 (1 - v t kappa)`: the wall folds where the offset
  reaches a radius of curvature on its side). `Phi` is linear in `v`, so only the two ends of
  the heights are checked, and the check is one-dimensional in `u`: pieces cut at the
  generator's breaks, natural and centred enclosures (the generator read in a dual of a dual
  of a dual), bisection. A piece whose middle is not positive even as a point is refused,
  `ProceduralError::SelfIntersecting { at, radius }` with the radius of curvature there;
  `|c|^2 <= 0` (tangent along `k`) is `NoNormal`; past the cap the wall is kept as
  `Fold::Undecided`. Nothing is sampled. The formula holds for a generator off the plane square
  to `k` too, so none is refused for that.
- **Net**: `FT7`'s certified fit at degrees (3, 1): the definition is linear in `v`, so only
  `u` is split; aim `res.approx()`, the generator's breaks as breaks, the work bounded by
  `FT7`'s cap; an unfinished certificate keeps the net as `NetProof::Unproven`.
- Every `Procedural` arm: `point`/`eval` (closed form), `jet` (order-`series::MAX` series, side
  aware: `Profile::point_on` picks a NURBS generator's span by `Approach`), `domain`, `cuts`
  (the generator's arcs in `u`, none in `v`), `to_nurbs` refuses (`Inexact`), `invert` polishes
  on the definition, `reversed` (in `u`: generator reversed and slope negated; in `v`: `up`
  and heights negated, slope kept; both exact, net reversed), `transformed` (any affine map,
  `place` composed, the net mapped by `base::mapped_net` with no refit, as a path sweep's),
  `extended` (generator by `Profile::extended`, heights by union, fold check and fit rerun).

Decisions:

1. **A new variant, not an `Offset` of an extrusion or a `Sweep` motion.**
   For: the lean depends on the generator's normal, which neither carries; the variant states
   the definition (`k`, `t`, heights) a taper and a later reader need, and its fold condition is
   exact and one-dimensional. Against: one more arm in every `Procedural` match. Adversarial:
   could an `Offset` of the extrusion serve? It moves along the surface normal, not
   horizontally, so its sections are not the planar offsets: wrong surface, not just a
   different parameterisation.
2. **Fitted net (FT7), not a closed-form one.** For: an ellipse's offset is not rational
   (degree-8 algebraic), so no exact NURBS image exists; the cubic fit is certified and
   reuses one engine. Against: a circle's or a line's wall has an exact image (cone, plane),
   which the fit only approximates within the aim. Adversarial: special-casing the circle
   here would duplicate what TA2 already does with an analytic `Cone`; a taper should keep
   making lines and arcs as planes and cones, and use this kind for the rest (Open).
3. **Fold check from `Phi`, linear in `v`, instead of a two-dimensional curvature enclosure
   (as the offset kind's).** For: exact for every generator, one-dimensional, its cost
   independent of the heights; it reports the true radius. Against: it decides only local
   folds; two far parts of the wall meeting (a taper's event) is not decided here.
   Adversarial: could a valid taper wall be refused? Only where some section's offset passes a
   radius of curvature on its side, which is a cusp in the section, so the wall is not a
   regular surface there; TA1's event logic must stop before it anyway.
4. **Slope sign: positive leans left.** For: matches TA1/TA2 (inward for counter-clockwise
   outer loops), and it is the sign a reversal flips. Against: an outward lean on an outer
   loop is negative. Adversarial: the test `a_circle_wall_is_the_cone` covers all four
   (sense x sign) cases against the cone.
5. **`place` composed, no refit, on transform.** For: exact (the points are the mapped
   definition's), costs one net map; the fold check holds under any invertible map. Against:
   `place` is one more field. Same as the path and offset kinds.

Sources: Farouki and Neff, "Analytic properties of plane offset curves" (CAGD 1990) for the
offset cusp at a radius of curvature and the non-rationality of conic offsets; Pottmann and
Wallner, *Computational Line Geometry*, for constant-slope ruled surfaces as developable
walls; Hoschek and Lasser on ruled surfaces; the Steiner formula for parallel convex sets (any
convex geometry text); Gauss's AGM for the ellipse perimeter. These from standard knowledge,
not re-read for this step. The pin's `ruled_surface_from_offset`
(`PC/p3/ruled.rs:69`): a ruled B-spline between the generator and a degree-reduced
approximate offset curve, with out-params and no fold check beyond stopping a cone at its
apex; not ported. No other kernel's source was read.

Cost (throwaway timers and a piece counter, removed; a 20-core build host, test profile at opt-level 2):

| wall | fold check | pieces | net at 2e-2 | ctrl | net at 1e-3 | ctrl |
|---|---|---|---|---|---|---|
| ellipse 4 x 2, t 0.3, h 3 | 2.7-5.8 ms | 84 | 0.24 s | 527 | 1.41 s | 1955 |
| ellipse, 95% of the fold height | 2.9 ms | 92 | 0.23 s | 527 | 1.43 s | 1955 |
| ellipse, 99.9% of the fold height | 4.9 ms | 156 | 0.23 s | 527 | 1.46 s | 1955 |
| circle r 3, t 0.4, h 5 | 2.9 ms | 92 | 0.085 s | 171 | 0.28 s | 459 |
| NURBS quarter circle | 9.3 ms | 39 | 0.057 s | 15 | 0.38 s | 99 |

All certified within the aim. The fit dominates; the fold check grows slowly toward the fold
(quadratic convergence of the centred form). No existing path gains work: the changes to
existing code are the new match arms, `Profile::point` delegating to the new `point_on` with
`Approach::Above` (the same call as before), and `path::profile_breaks` made `pub(super)`.

Tests (`procedural::draft::tests`, 9, each against a closed form):

- `an_ellipse_wall_is_the_ellipse_offset`: every base point on `x^2/a^2 + y^2/b^2 = 1`, and
  `S(u, v) - S(u, 0) - v k = -t v unit(x/a^2, y/b^2)` to 1e-13; clockwise leans outward; net
  within its bound.
- `a_circle_wall_is_the_cone`: `|p_xy| = r -/+ t z` for both senses, both slope signs, and a
  rational quadratic NURBS quarter circle.
- `a_line_wall_is_the_plane`: `y = t z`.
- `the_jet_is_linear_in_height`: `S_v = k + t n` with `n` unit and square to `k`, `S_vv = 0`,
  `S_u` against a central difference.
- `the_fold_is_refused_at_the_least_radius`: ellipse 4 x 2, least radius `b^2/a = 1`: kept at
  95% (`Fold::Clear`), refused at 105% with `radius` in `[1, 1.05]` at a major vertex;
  outward to h = 50 never folds; negative heights with a negative slope fold the same way.
- `drafted_prism_volumes_are_steiners`: section areas by Green's theorem over the wall's jets
  (24-point Gauss per quarter arc, 2 points in `z`, exact for a quadratic) against
  `A h - L t h^2/2 + pi t^2 h^3/3`, `L` by the AGM, to 1e-11 relative, for an ellipse inward,
  a circle and a flat ellipse outward.
- `reversal_and_transform_map_every_point`, `extension_widens_the_heights` (and a refusal when
  the heights grow past the fold), `bad_data_is_refused` (zero direction, non-finite slope, a
  line along `k` as `NoNormal`).

Bug found while testing: none in the kind. A test-side AGM loop ended on `|c| < 1e-17`, which
rounding can keep from ever holding; replaced by a fixed 16 steps.

Open:

- **Wiring into `scx_taper::extrude`** for general profile curves: needs ellipse and NURBS
  segments in `scx-planar` (regions, offsets), TA1 events for general curves (the local fold
  height comes from this kind's `Phi`; curve-curve meets of offset sections need a certified
  planar offset-intersection), seams between general walls (FT5's pcurves on fitted surfaces)
  and caps from offset curves. Lines and arcs should stay planes and cones.
- Multi-event tapers (TA2's Open) are still not built.
- The 1e-3 ellipse fit at 1.4 s is the cost to watch; a dedicated conic-offset net (exact
  degree in `v`, rational in the conic's angle where possible) could cut it.
- Global self-intersection of a wall (far parts meeting) is not decided by the kind.

## TA3b as built (11-30)

TA3b wires TA3's `DraftWall` into `scx_taper::extrude`: a tapered extrude of a region with
ellipse arcs and cubic Béziers among its lines, arcs and circles now builds a closed solid,
with lines kept as exact planes and arcs and circles as exact cones.

What was built:

- **`scx-planar` segments.** `Segment::Ellipse { centre, major, ratio, start, end, sense }`
  (`Segment::ellipse`) and `Segment::Cubic` (`Segment::cubic`, four control points), with
  `point_at`, `derivative_at`, `ellipse_angles` and `reversed`. `Region::new` takes them:
  closure, contacts and winding by certified subdivision (`general.rs`), the area by Green's
  theorem in closed form (ellipse) and exactly for the cubic (three Gauss points on its
  degree-5 integrand). New refusals:
  `Degenerate::Turns` (a cubic not proved to turn less than a half turn, so not known
  simple) and `EndOffCircle` widened to an ellipse end off its ellipse. The offset
  (`OffsetError::GeneralCurve`) and the Boolean (`RegionBooleanError::GeneralCurve`) refuse
  general segments by name; the join moves their ends onto a snapped point like an arc's.
  `Segment` was already `#[non_exhaustive]`, so downstream matches keep their wildcard arms.
- **`walls_apart(region, offset, reach) -> Clearance`** and **`smooth_joint`**. The
  certificate that no two moved segments meet over the span: piece pairs are bisected until
  their boxes are more than `2 reach` apart, or their *swept* boxes (each piece's box plus
  `[0, 1] offset` times the enclosure of its unit left normals) are more than the resolution
  apart, or the two pieces lie on one chain of smooth joints and a path between them keeps its
  tangents within an open half turn (so no section between them can close). The swept boxes
  are not used for lines at a line-line corner, whose meet the corner itself decides.
  `Clearance::Undecided` names the pair.
- **`scx_taper::extrude`** sends a region with any general segment to `extrude/general.rs`;
  line, arc and circle regions take TA2's path unchanged. Each loop's joints are planned
  first: at a smooth joint the top vertex is `p + d N`, with `N` the unit sum of the two left
  normals (a tangent joint moves along its common normal); at a corner of two lines it is the
  meet of the moved lines; any other joint is refused (`Seam`). Each line becomes TA2's plane
  wall and each arc or circle its cone wall (a line moved to zero length, or an arc shrunk to
  zero radius, is `WallsMeet`). Each ellipse arc or cubic becomes a `DraftWall` face. Its
  generator is an exact `Curve::Ellipse` when the arc's ends are on the axes (whole quarter
  turns, the conic `Profile` TA3 takes), otherwise the rational quadratic NURBS arc
  (Piegl-Tiller), and a cubic's Bézier as a degree-3 NURBS. On a descending span the reversed
  segment is the generator. Seams are straight lines from bottom to top vertex. A drafted
  face's pcurves are the lines of its `(u, v)` box: bottom `v = 0` forward, right seam
  `u = u1`, top `v = H` reversed, left seam `u = u0`. The top cap is the offset profile: the
  plane cap bounded by the walls' top rims (the drafted wall's rim is `net.iso(V, H)`), built
  by the `caps` helper that TA2's path now shares.
- **Refusals.** `TaperRefusal::Folds { segment, at, radius }`: the wall's fold check
  (`ProceduralError::SelfIntersecting`) mapped to the height `radius / |t|`.
  `TaperUnsupported::Undecided { between }`: `walls_apart` undecided, or the fold check's
  `Fold::Undecided`. Multi-event tapers are not searched for.

Decisions (proposed coordinator rulings):

1. **An exact conic generator for axis-ended ellipse arcs, NURBS otherwise.** For: the fit on
   the conic is far faster (half ellipse at 1e-3: 0.5 s against 14 s for the rational NURBS
   arc) and its points are exact; a profile's ellipse is almost always split at its vertices.
   Against: two generator paths, and an arc between arbitrary angles still pays the slow fit.
   Adversarial: could the conic path give a different surface? No: both are the same curve,
   and `DraftWall`'s definition depends only on the curve and its normal. The NURBS path is
   covered by the cubic and the mixed profile.
2. **Straight seams only; non-line corners refused.** For: at a smooth joint the two walls
   share the joint's normal line, so the seam is that ruling, exactly. At a line-line corner
   both walls are planes and the seam is their meet. Against: a corner between a line and an
   ellipse (or two curves) is refused (`Seam`), although its seam exists (a space curve, the
   section of a plane and a drafted wall). Adversarial: is a smooth joint's seam really
   straight? Both walls' rulings at the joint are `k + t n` with the same `n`, so yes.
3. **A clearance certificate instead of an event search.** For: certified, cheap (the
   ellipse with a hole: 5 ms), and the refusal names the pair. Against: it can refuse a
   valid taper whose walls pass close without meeting (`Undecided`). Adversarial: can it
   accept walls that meet? Swept boxes contain every moved point of the piece over
   `[0, offset]`, so boxes proved apart cannot meet. The chain rule holds because a section
   whose tangents stay within an open half turn is a graph over a line and cannot meet itself.
4. **Folds as a refusal at the radius over the slope.** For: exact from TA3's `Phi`, and the
   reported height is where the wall stops being regular. Against: a caller wanting the
   largest valid height must compute it. Adversarial: the fold test refuses at 105% of
   `1/t` and builds at 95%, for two slopes.
5. **The default resolution for drafted faces.** For: the volume truth is met to 3e-9 at
   1e-5. Against: a 4-face ellipse prism takes about 5 s to build at that resolution (the
   net fit), which is the cost to cut (Open).

Sources: Farouki and Neff, "Analytic properties of plane offset curves" (CAGD 1990), for
offset cusps at a radius of curvature; Pottmann and Wallner, *Computational Line Geometry*,
for constant-slope ruled walls; Steiner's formula for parallel sets, extended to a mitred
corner (`tan(θ/2)` per corner of turn `θ`) and smooth turning (half the turn) for the mixed
profile; Gauss's AGM for the ellipse perimeter; Piegl and Tiller, *The NURBS Book*, ch. 7,
for the rational quadratic conic arc. These are from standard knowledge. The pin's general
taper was not ported, and no other kernel's source was read.

Work counts on the existing line, arc and circle path, before and after (by reading the
changed call sites, since no float operation was added there):

| step | before | after |
|---|---|---|
| `extrude` routing | — | one O(n) scan of segment tags (`is_general`) |
| caps | inline | the same calls, moved into `caps` |
| `Region::new` | degenerate checks | plus one tag match per segment |
| winding, area | per segment | plus one `is_general` check per segment |
| contacts | per pair | plus a tag match per pair (the `Shape::General` arm) |

No intersection, fit or proof was added to that path, and TA2's tests pass unchanged.

General path cost (test profile, default resolution 1e-5 unless stated): ellipse 4 x 2
extrude 4.8 s (one half wall's fit dominates), check 0.2 s, mass 3 s. The ellipse volume's
relative error is 2.4e-7 at 1e-3, 5e-8 at 1e-4 and 2.9e-9 at 1e-5 (truth 31.070462124050422
at t 0.5, h 1.8). `walls_apart`: 0.007 s for the planar test's five cases.

Tests (truths in closed form; every body has two fins of opposite sense on each edge and
checks `Class::Solid`):

- `scx-taper/tests/general.rs`: `a_tapered_ellipse_prism_has_steiners_volume` (4 x 2 at
  slopes 0.5 and -0.3, on a descending span and on a tilted frame both ways, against
  `A h - L t h^2/2 + pi t^2 h^3/3` with `L` by the AGM, to 1e-7);
  `an_ellipse_with_a_round_hole_matches_its_integral` (minus the hole's frustum);
  `a_mixed_line_arc_cubic_profile_matches_its_offset_integral` (8 faces, `c = 2 + pi/2`,
  inward and outward, with the cubic's length by Simpson);
  `past_the_fold_height_the_taper_is_refused` (least radius 1: built at `0.95/t`, refused as
  `Folds` at `1.05/t` with radius in `[1, 1.05]`, for t = 1 and 0.5; outward to height 3
  builds).
- `scx-planar/tests/general_segments.rs`: ellipse area and classification, the mixed area
  against independent quadrature, `Degenerate::Turns`, an ellipse end off its curve, a
  touching hole, the offset's refusal, and `walls_apart_follows_the_lean`.

Check tails: `cargo clippy -p scx-planar -p scx-taper --all-targets -- -D warnings` clean;
`nextest -p scx-planar -p scx-taper` 195 passed; `scx-difftest t_slice` (it builds
planar regions) 4 passed, 0 failed; `xtask lint` passed.

Open:

- Multi-event tapers with general segments (apex, ridge, walls meeting partway): no event
  search, only the clearance certificate.
- Corners other than two lines (line-ellipse, curve-curve): the seam is a space curve.
  `Corner::Round` corners that open.
- The rational NURBS fit for ellipse arcs between arbitrary angles is slow (about 14 s for
  a half at 1e-3); a dedicated conic-offset net would cut it and the 5 s default build.
- Offset and Boolean of general segments (refused by name); `scx-make`'s turned sweep
  treats a general segment as a defect.
- The general tests take 14-80 s each in the test profile (the fits).

## ME-mix as built (11-30)

**Built.** `scx_mesh::mixed` and `Form::Mixed`, tried in `reconstruct` after the revolution and before
the faceted body (R14's order: extrusion, parts, revolution, mixed, faceted). A closed mesh that is no
one prism, no shoulder parts and no one solid of revolution is cut along the rims of its planar faces'
holes into pieces that each are one, the pieces' exact bodies are joined by BO11 Booleans, and the whole
is accepted by `prove_fit` alone.
- Segmentation: planar regions grown as ME2 grows faces (seed plane, corners within the resolution, no
  fit tolerance). What no region holds is curved surface, fitted per piece by ME4's extrusion and
  ME6q's revolution recognisers, now also callable without a proof (`extrusion_unproven`,
  `revolution_unproven`; `revolution_on` is the same code with the proof as its accept step).
- Holes: a region's boundary loop turning clockwise about its normal (a pinched region is passed over),
  largest area first. The cut floods from the region without crossing the rim (a rim that does not
  separate is passed over), caps the rim with one `scx_tess::cdt::triangulate` in the plane (no added
  point), counter-clockwise for the base and turned over for the feature, so both halves share the cap.
  Positive feature volume is `Join::Add` (union), negative is turned inside out and `Join::Remove`
  (difference).
- Recursion: pieces not recognised are cut again, to ME5's `MAX_DEPTH` 8 and `MAX_ATTEMPTS` 24; the
  first hole whose two sides both resolve is kept. Public: `mixed`, `Mixed { body, assembly, proof }`,
  `Assembly::{Piece, Joined { base, feature, join, cut }}`, `Join`, `MixedPiece`, `PieceForm` and
  `NotMixed` (`NoHole`, `Piece`, `Cap`, `Half`, `Inside`, `Depth`, `Attempts`, `Join`, `Exceeds`), both
  `#[non_exhaustive]`. `Form::Faceted` gains `mixed: NotMixed` (an API change; existing matches use `..`).

**Decisions (proposed rulings).**
1. *CSG feature cuts, not direct assembly from fitted faces and their meets.* For: every piece is a form
   with an exact builder already proven (MK14 prism, MK4 revolve), and BO11 computes the meets exactly,
   so no new edge or vertex solver is needed; the cut is fully determined by the mesh (a rim of a planar
   face), so the decomposition is deterministic. Against: it only finds features whose foot is a hole
   in a planar face; a fillet between two curved faces, a blend, or a boss on a cylinder wall have no
   such rim; each join is a Boolean (milliseconds here, but more on big assemblies). Adversarial check:
   could a wrong decomposition be accepted? No: the assembled body is proven against the whole mesh, so
   a wrong cut can only cost time or decline. Could the right body be missed? Yes, for the cases above;
   they are Open, not wrong.
2. *Kinds fitted per piece, not per region by RANSAC.* For: on a tessellation the recognisers' fits are
   exact (closed-form rings and loops), RANSAC adds randomness (needs a fixed seed for determinism) and
   thresholds. Against: per-piece fitting needs the piece to be a whole form; a scan's noisy regions
   would want robust per-region fits. Adversarial: a region-level RANSAC would still need an assembly
   step, which is the hard part, so it does not replace decision 1.
3. *A Boolean failure declines (`NotMixed::Join`).* Unlike ME5, where a union error stops the whole,
   here the cut, not the mesh, proposed the assembly, so a refusal says the proposal was poor. Against:
   it can hide a Boolean bug; the error is kept typed in the reason for that reason.
4. *The whole mesh is not tried again at depth 0* (R14 already tried it), and the pieces are recognised
   without proofs: one proof on the assembly, as ME6 decided for parts.

**Sources.** Variational shape approximation (Cohen-Steiner, Alliez and Desbrun 2004), read through the
CGAL 5.4 Surface_mesh_approximation documentation: Lloyd clustering of planar proxies (L2 and L2,1),
seeding and teleportation, anchors at vertices of three or more regions joined by chords. Its limits
(planar proxies only, a one-sided error, parameter dependence) are why regions here are grown by
coincidence at the resolution and the error is the two-sided proof. Schnabel, Wahl and Klein (2007,
efficient RANSAC) recalled only (the paper could not be fetched), weighed in decision 2. The pin's
`mesh_reconstruction` (planes and cylinders, no mixed bodies) as reference only. No kernel code read.

**Work counts** (fit 0.05, chord 0.01, test profile; units are `Budget` charges of the mixed attempt;
throwaway timers, not committed).
- Extrusion, parts and revolution paths: no added work (found before mixed is tried; the revolution
  refactor runs the same steps).
- Added on meshes that reach the faceted body (the mixed attempt only):

| Mesh | Triangles | mixed units | time |
|---|---|---|---|
| octahedron | 8 | 12 | 4 µs |
| chamfered cube | 16 | 45 | 10 µs |
| cavity + disjoint shell | 24 | 36 | 10 µs |
| radial damage (stepped) | 768 | 174,308 | 2.4 ms |
| cone boss, one vertex pushed 0.4 | 472 | 4,248 | 21 ms |
| torus, one vertex pushed 0.4 | 19,346 | 29,331 | 7.4 ms |

  The radial damage case charges twice its faceted body's units (85,494) but in 2.4 ms: the pieces'
  recognisers decline early on cheap units.
- New forms: cone boss 472 triangles, 12.9k units, 0.32-0.44 s; dimple 990, 13.7-14.2k units,
  0.39-1.37 s; boss plus dimple 1,450, 165k units, 0.76-0.98 s. The proof and Booleans dominate.

**Tests** (`tests/mixed.rs`, 6, closed forms derived in the file). A plate 20 x 20 x 4 with a cone
boss (`1600 + 112 pi / 3`, the frustum above the plate from radius 4 to 2 over height 4), a block with a
spherical dimple (`1600 - 52 pi / 3`, a cap of height 2 of radius 5) and a cylinder boss
(`1600 + 36 pi`; R14 finds it as parts first, and `mixed` alone also finds it as two prisms), each in a
plain frame and one tilted about (1, 2, 3): proven within the fit, volume within a millionth, face
kinds and counts as made, every triangle in one face, partition equal to the tessellator's `face_of`
both ways, and a second run equal to the bit (body, faces, proof). A plate with a cone boss and a
dimple is two cuts deep. A cone boss with a vertex pushed 0.4 falls to faceted with `mixed` typed; a
box is `NoHole`; a fit below the resolution is refused. No test removed or weakened.

**Bugs.** None found in existing code.

**Open.**
- Direct B-rep assembly for meets that are not a planar hole rim: fillets and blends between curved
  faces, features on curved walls, a through hole whose rim is shared by two planes.
- Per-region kind fitting (RANSAC or ring lemma per region) for scans and noisy meshes.
- Per-piece proofs to localise an `Exceeds` (as ME6's rerun, still unreached).
- The radial-damage case's 174k units: a cheaper early decline when no piece can be a form.
## LO6 as built (11-30)

`scx_local::blend::{identify, remove}`, ruling B's one entry:

- `identify(body, face, cx) -> Result<Recognised<FilletChain>, LocalError>`;
- `remove(body, chains, cx) -> Result<Done<Deleted>, LocalError>`.

The types are as §2.6 sketches them: `Recognised::{Found, NotRecognised { why }}` (never
`None`), `FilletChain` with private fields behind `faces()`, `kinds()`, `closed()` and
`how()`, `RoundKind::{Cylinder, Cone, Torus, Sphere}`, and `Identified::ByPredicate`
(`non_exhaustive`, so BL19 can add its variant). `NotAFillet` names each reason:

- `Kind`;
- `NoRails`;
- `RailsOffTwoSides`;
- `NotTangent { edge }`;
- `TangencyUndecided { edge }`;
- `FullRound { span }`;
- `BallOffRound { edge }`.

**The predicate, read on the body alone.** A face is a round when all of these hold:

1. Its surface is a cylinder, cone or torus.
2. It has rails: edges running along the spine.
   - On a cylinder or cone, any line edge is a rail (on either surface it can only be a
     ruling).
   - On a torus, a rail is a circle coaxial with the torus (a parallel).
   - An edge to a face on the same surface (a split wall) is not a rail.
   - Each rail is proved tangent all along by `scx_bodyq::tangent_all_along` within LO4's
     `TANGENT_ANGLE`. A refuted proof gives `NotTangent`; an undecided or exhausted one gives
     `TangencyUndecided`.
3. The rails sit at exactly two places across the section. On a cylinder or cone that is the
   angle about the axis; on a torus it is the tube angle `atan2(h, rho - R)`. Rails within
   `zone / radius` of each other count as one place.
4. The face's section spans less than half a turn, measured from one side to the other on
   the face's side. Which side is the face's: it lies left of its use, seen from the front of
   the surface, so `n x t·sense` at a rail points into it. A half turn or more (a slot's end,
   whose supports are parallel) is `FullRound`: those supports meet nowhere, so no edge was
   rounded.

A sphere is a ball when it is tangent across every edge to a round of its own radius
(within `zone`).

The chain is the set of faces reached by walking from the face across transverse edges into
other rounds or balls. A step joins in three cases:

- the faces are tangent across the edge (a smooth join, such as a line round into an arc
  round);
- the two rounds have the same radius and share a support (BL9's mitred turn);
- the step reaches a ball of the round's radius.

A transverse edge to anything else is an end. The faces come back in ascending id order, so
the chain is the same value from any of its faces. `closed` means no round in the chain has
an end, as for a ring or a loop of turns. A ring is not a class of its own (the pin has
`RingFilletRemoval`).

**Removal** is LO5 over the union of the chains' faces. Building it needed a third closure
in `delete_faces`, the **ring**:

- The case: the piece has two cycles, each of one closed edge, on two distinct analytic
  neighbours (not tori).
- The new edge is the closed piece of the neighbours' closed-form section nearest the gap,
  run as a full period from the new vertex.
- The two cycle vertices merge onto that edge. Each carries at most one spoke (a seam),
  extended by LO3's `hit` and `edge`.
- The senses are read from the old rails' directions, and they must come out opposite.

This closure only takes cases that LO5 refused before as `MixedLoops`, so no path that
succeeded before does more work.

LO5's conservative patch test was also loosened by a resolution-sized margin:
`are_disjoint(hull, -4 zone)` replaces `0.0`.

- Why: face boxes are grown by the zone, so two faces that only touch overlap by twice it.
  The disc's outer wall, which ends on the boss's base plane, refused every ring at that
  height.
- What is unchanged: a true overlap of 4e-5 mm or more is still refused. LO5's tests all
  pass, `MeetsOtherFaces` cases included.

### Decisions

- **Exact kinds and proven tangency, no circle fits.**
  - For: the pin's `identify_fillet` samples iso curves and cross sections and fits circles,
    with a `9999` sentinel for "no section" (`identify_fillet.rs:508`). It takes `&mut Brep`
    and has no caller in ops or the app. On analytic faces the radius and axis are exact, and
    tangency has a certified predicate (LO4's).
  - Against: this reads only analytic rounds. A NURBS or procedural round is `Kind` until
    BL19 reads stored definitions. That is ruling B's split.
  - Adversarial check: a full hole wall split into quarters passed the first draft's
    predicate (its rails were the joins between quarters, which are tangent and 90 degrees
    apart). The same-surface rule now excludes it, and a test holds `NoRails`.
- **The span test, not a support-angle test.**
  - For: the section the face covers is what tells a fillet from a full round, and it can be
    read at one rail with no extra intersection.
  - Against: a round over 180 degrees between supports that converge again is refused. No
    constant-radius blend of two faces does that.
- **Turns join without a proof; smooth joins need one.**
  - For: a mitre is not tangent (BL9's bisector plane), so a tangency proof would wrongly
    end the chain there. The rule "same radius and a shared support" is exactly BL9's case.
  - Against: two separate same-radius rounds that happen to touch at a shared support would
    merge into one chain. The result is still a valid set of fillets to remove, only
    grouped differently.
- **`remove` returns `Done<Deleted>` (§2.6 wrote `Done<Healed>`).**
  - For: the deletion is LO5's, and `Deleted` is its uninhabited skip type. A second name
    would add nothing.
  - Against: none found.
- **`remove` trusts its chains.** They are `identify`'s output on this body. Faces that are
  not rounds are deleted as LO5 would delete them.
  - For: the body is read once, and LO5's refusals already guard the geometry.
  - Against: a forged chain removes any faces. BL19's certified chains can carry a check.

Sources consulted:

- The pin's `identify_fillet.rs` (circle fits, not ported), `fillet_removal.rs`, `chain.rs`
  and `ring.rs`. `ring.rs` samples eight points on a scratch clone; here it is replaced by
  the exact rail test and the ring closure.
- Venkataraman, Sohoni and Kulkarni on blend recognition and suppression (CAD 2001). They
  use rails, cross-section and support tangency as the predicate, chains by adjacency, and
  ends at non-blend faces. The predicate here keeps that structure, with exact kinds in
  place of their sampled sections.
- Public documentation of OCCT's `BRepAlgoAPI_Defeaturing`, used for its removal-by-
  extension model, which LO5 already follows.
- Public documentation of Parasolid (`PK_FACE_find_blend`-style recognition, `delete_blends`)
  and ACIS (blend removal by chains). Docs only.

### Counts and tests

Added work, measured with a throwaway counter that was then removed:

- The cost of `identify` is tangency proofs, memoised per edge.
- One edge round: 2 proofs.
- A line and arc chain of 2: 4.
- Four top turns: 8.
- A ball corner: 9.
- All twelve block edges and eight balls (20 faces): 48 per call.
- Planes and other non-round faces cost nothing.
- LO5 paths that succeeded before do no added work. The ring closure costs one closed-form
  section plus at most two curve-surface hits.

Tests in `crates/scx-local/tests/blend.rs`, held to closed forms, `Class::Solid` and the
same bytes on a second run:

- a cube edge round is one open chain, and removing it gives 1000 with counts [6, 12, 8];
- planes are `Kind`;
- a concave round in an L comes off back to the sharp L (64 x 5);
- slot ends are `FullRound`;
- a quartered hole wall is `NoRails`;
- a boss-base torus is a closed ring, and removing it gives the sharp boss on the disc,
  236 pi.

Round trips in `crates/scx-blend/tests/identify.rs` (new dev-dependency `scx-local`; the
layers allow it). In each, `one_chain` checks that `identify` from every face gives exactly
the faces `blend` made:

- a block edge at r = 0.5, 2 and 4.5 is removed back to 1000 with 6 faces;
- a cylinder rim torus at three radii is a closed ring, removed back to 100 pi;
- the four top turns are one closed chain of 4;
- a ball corner is the same 4-face chain (3 cylinders and a sphere) from each face;
- all edges give a closed chain of 20;
- a tangent line and arc give a chain of [Cylinder, Torus].

The pin has no truth test here.

Checks:

- fmt is clean;
- `clippy -p scx-local -p scx-blend --all-targets -D warnings` is clean;
- `nextest -p scx-local`: 131 passed, 1 skipped;
- `nextest -p scx-blend --test identify`: 6 passed;
- `xtask lint` passed.

### Open

- **Removing chains past one round or ring.** The four-turn chain, the ball corner and the
  line and arc chain are identified exactly, but `remove` refuses each by name (LO5's
  `MixedLoops` or `NeighbourCount`). The tests hold that refusal. The plan's truths "a chain
  round a top face" and "three rounds and their sphere" need a contraction closure:
  - each round collapses to its supports' meet edge;
  - each turn rib and each ball collapses to a vertex at the three-support meet;
  - the junction vertices merge.

  The natural home is a fourth `delete_faces` closure over a chain's support graph.
- Split rounds (one fillet in two faces along a ruling) read as `NoRails`. Joining
  same-surface faces into one logical round would fix it. Cones are never taken as one
  surface by `same_surface`.
- LO4's `TouchesBlend` could use `identify` to narrow "tangent analytic neighbour" to "a
  round". It was left as is.
- BL19 adds stored definitions (`Identified` grows) and BL4's certificate. `remove` could
  then check its chains.

## LO10 as built (11-30)

A clean first sub-step: `t_local` in scx-difftest (`tests/diff/t_local.rs`), the local family by outcome.

**Built.** Seven cases on a 30 x 20 x 10 block (and a 20 x 20 x 10 block with a round hole r 4; a 10 cube with a boss): `move_faces` (top out, top in, wall out), `remove_faces` (top), `untrim` (top hole), `dome` (box top), `delete_faces` (boss). Each states closed-form truths: volume `ab(c+d)`, area of the box, the box less a face, the untrimmed square 400, the dome `abc + (2/3)ab h`. Kept faces are read from `changes.faces.removed` (input faces less removed) and checked as counts. The result contract is applied by the test: `scx_check::contract` for solids, class `Sheet` for sheets. Each scx run is made twice and compared by bits (measures, `scx_record::encode`, `Report::work`). Work rows `lo-<case>` live in `slice_work.txt` (10% rise fails; `SCX_BLESS_WORK=1` rewrites them; `t_slice`'s own bless keeps `lo-` rows). The pin side runs `offset_faces`, `remove_faces`, `untrim_face` and `dome` of `solidcore-ops` on the same parts. `delete-boss` is scx alone (the pin's delete is the app's `A/delete_face.rs`, not in `solidcore-ops`). `pin_defects::local()` is empty: the pin agrees with truth on all six.

**Result.** scx passes 7 of 7; the pin agrees with truth on 6 of 6. Work: moves 8, dome 28, remove, untrim and delete 0. No existing difftest entry changed; existing code paths are untouched (no added work).

**Classification of the unclassified tests (§2.3).** Not done in this step.

**Decision (proposed ruling).** Work rows share `slice_work.txt` under the `lo-` prefix (For: one baseline file, one bless idiom. Against: three tests rewrite one file; mitigated by prefix filters).

**Open.** Classify `A/delete_face.rs`, `surface_extend.rs`, `surface_untrim.rs`, `offset_faces.rs`, `O/extend.rs`, `side_extend.rs`, `ring.rs`, `chain.rs` tests; `extend_sheet`, blend, replace and `draft_faces` cases; the ops draft cases (`O/offset/tests.rs:2606-3181`) wait for LO11; LO5's refusal count against the pin's heals; more delete cases (grooves, round junctions).
## TA5 as built (11-30)

TA5 adds the tapered-extrusion family to `scx-difftest` as `tests/diff/t_taper.rs` (`scx-taper`
joins the dev-dependencies; `pin_defects::taper` is the empty record list). It changes no library.

**Cases (16).** Each states closed-form truths, never output of either side:
- square frusta at 10, -10 and 30 degrees, a 6 x 3 rectangle, and circular frusta both ways, by the
  prismatoid formula `h/6 (A0 + 4 Am + A1)` (exact for a section area quadratic in height);
- a circle's cone (`pi r^2 h/3`, no end cap), the 3-4-5 triangle's pyramid (volume 2, inradius 1),
  a 3 x 2 strip's ridge (7/3);
- rounded outward corners by Steiner's formula `A h + P t h^2/2 + pi t^2 h^3/3` (rectangle, half disc);
- the half disc under `Tangent` (integral of `pi r^2/2 + 2 r k z`, the pin's 6555.9139, derived)
  and `Extend` (integral of the offset region's area);
- the dumbbell just below its neck's closing height, `A0 H - P H^2/2 + 4 H^3/3`;
- a square with a round hole and a descending span (scx alone: the pin's drafted extrude takes one
  loop and has a direction, not a span).

**Judged by the test.** Volume at 1e-6 on both sides; face counts (6, 10, 3, 2, 4, 5, 6, 7) against
construction, and the faces `TaperFaces` names (walls, corners, caps) must equal the body's; the
result contract, `scx_check::contract(.., Contacts::Refused)`, applied by the test since operations do
not run it (04, 27 Nov); two builds equal in answer bits and in `scx_record::encode`. `t_taper_refusals`
checks `WallsMeet` at height 0.5 with its point, and `AngleOutOfRange` at +-90 degrees, 2 rad, NaN.
`t_taper_controls` checks that a wrong volume, a wrong face count and a pin volume off truth are caught.

**Result.** 16 scx pass; the pin agrees with truth on 14 and on the 2 others has no entry; no pin
findings, so `pin_defects::taper` stays empty (a stale entry would fail). Run time about 4 to 7 s.

**Decisions.** (1) Truth by the prismatoid formula rather than the integral where the section area is
quadratic, an independent form from `scx-taper`'s own tests' `rectangle_volume`. For: a different
derivation; Against: two forms to keep. (2) No work rows: `extrude` keeps no counter and none is added.
(3) Pin cases use `solidcore_ops::sweep::extrude` with `end cap` true and the pin's corner kinds
(Curvature = Extend, Tangent, Round).

**Work counts.** No library code touched: none added.

**Open.** General-profile (TA3b) cases are not in the difftest: the pin has no general drafted
extrude, and the ellipse build takes seconds at 1e-5. Multi-event tapers stay open as in TA2.
## ME10 as built (11-30)

**Built.** The mesh family judged by outcome, in two places. Nothing in `src/` changed, and
no existing test or difftest entry was touched.

- `crates/scx-mesh/tests/outcome.rs` (6 tests). A body made by `scx_make` (a block, a
  cylinder, a cone frustum, a sphere, a ring torus, each in a plain and a tilted frame) is
  tessellated at a 0.01 chord, written as STL, read back, welded and reconstructed at a 0.05
  fit. The volume is judged against `scx_testkit::solid`'s closed form within
  `2 A (deviation + chord)`, `A` the closed-form area, the deviation the proof's own
  certificate. Each body is checked through:
  - ASCII STL: the soup read back equals the soup written bit for bit, its weld equals the
    original weld (positions and triangles by bits), and the reconstruction of the file has
    the same fingerprint (form, every face's triangle list, the proof's bounds, the volume)
    as the mesh's own;
  - binary STL: each coordinate moves by at most half an `f32` ulp, the narrowed points are
    a fixed point of write-then-read, and their reconstruction meets the same volume bound;
  - run twice: the second reconstruction of the same mesh and the second ASCII write are
    equal by bits.
  An octahedron of integer coordinates (exact in both formats) is faceted with 8 faces and
  volume `4/3 r³` to 1e-9, in both formats.
- `crates/scx-difftest/tests/diff/t_mesh.rs` (`t_mesh`). Every constructor recipe of T12 that
  builds and states an area (17: blocks, cylinders, cones, a sphere, tori, extrusions) is
  made by scx, tessellated at 1% of `cbrt(V)`, and welded. scx reconstructs it, and the pin's
  `reconstruct_mesh` takes the same triangles. Each side is judged against the closed
  form (the pin at the requested fit), never against the other. scx's checks must all pass:
  the volume bound, two runs equal by bits, and the ASCII file reproducing the soup and the
  reconstruction. The pin's misses would be printed, not failed; it has none (17 of 17 within
  truth). The horn torus (major radius not over the minor) welds to a pinched vertex: scx's
  typed `NonManifoldVertex` refusal is the accepted outcome there (the pin welds it
  anyway and its volume is within truth).
- `t_slice.rs`: `scx_build`, `scx_frame` and `mm` became `pub(crate)` for `t_mesh`; `scx-mesh`
  is a new difftest dependency (layers allow it).

**Decisions (proposed coordinator rulings).**
1. The fit for the difftest is `1.5 x chord`, not a fixed 0.05. For: the tessellator
   states vertices within the chord of the body, so the proof's pass is not luck on small
   and large recipes alike. Against: a recipe with a tiny chord is limited by the
   resolution floor (taken as `max(fit, 1e-3)`). Adversarial check: all 16 that weld pass with
   the certified deviation below the fit.
2. The pin is printed against truth, not defect-registered. For: its volume test is the
   thing R13 replaces; none of the 17 contradicts truth, so there is nothing to record.
   Against: a future pin finding would not fail the run. A `pin_defects` entry is the route if
   one appears.
3. A horn torus's weld refusal is accepted by name, restricted to a torus whose major radius
   is no more than its minor. A refusal on any other recipe fails.

**Work counts.** No existing code path changed: none added. New cost: `outcome.rs` takes
about 21 s optimized (the torus is 15 s of it: three reconstructions per frame); `t_mesh`
finishes in about 4 s on 17 recipes.

**Checks.** See the hand-back; fmt, clippy on `scx-mesh` and `scx-difftest`, nextest of
`outcome`, `t_mesh` and `xtask lint`.

### Open

- Prism recipes through `Boolean` steps (non-constructor recipes) are not run: most are not a
  single prism or revolution, and a faceted reconstruction of a curved body is refused by
  design. A planar-only subset could be added.
- A pin finding, should one appear, needs a `pin_defects` entry.

## LO8n as built (11-30)

**Built.** `scx_local::extend_sheet` now also grows cylinder rulings, cone parallels, any circle
on a sphere and torus parallels, each exactly. The signature is unchanged. NURBS faces, spline
edges, cone rulings, torus meridians and circles off a cone's or torus's axis still refuse with
typed causes.

- **Distance.** An edge moves `by` measured along the surface: the geodesic distance, which is
  straight-line distance on a plane. For every supported kind the curve at that distance is
  again an iso-curve, found by symmetry:
  - cylinder ruling: turned `by/r` about the axis. The wall is the plane through the axis and
    the new ruling.
  - cone parallel: moved `by` along the generators, so the height changes by `by/√(1 + k²)`.
    The wall is the plane square to the axis.
  - sphere circle, about any axis through the centre: its polar angle about that axis changes
    by `by/R`. The wall is the plane square to that axis.
  - torus parallel: its tube angle changes by `by/r`. The wall is the plane square to the axis
    where `|cos w| ≥ 1/√2`, and otherwise the coaxial cylinder through the new parallel.
- **New refusals.**
  - `ExtendRefusal::Wraps(EdgeId)`: a ruling or tube turned a full period or more, or a
    neighbour arc grown to a full turn.
  - `PastCentre` now also covers an apex, a pole, or a parallel reaching a torus's axis.
  - `ExtendUnsupported` documents now say exactly which kinds are refused and why: `Surface`
    for NURBS or procedural faces, `Curve`, and `Neighbour` for a NURBS neighbour on a curved
    face.
- **Neighbours on curved faces.** A conic neighbour (line, circle, ellipse, parabola or
  hyperbola) is lengthened along its own curve. On a plane, a curved neighbour still gets the
  tangent line.
- **Reach.** The reach now orders hits by how far they advance along the neighbour's
  parameter, not by Euclidean distance; for lines the two orders agree. Where the wall meets
  the surface in a second curve (a torus's, or a cylinder ruling's plane through the axis),
  only hits on the new curve count. The two-picked meet is checked the same way.
- **`span`.** An unpicked periodic neighbour (an arc grown at its ends) is now unwrapped
  outward from its old interval. This replaces a tangent-sign test that would have reversed an
  arc grown by more than 90°. That case was unreachable in LO8, because cylinder rulings were
  refused.
- **Crossing check on curved faces.** A curved face's loops are checked as a `Region` in uv
  when every pcurve is straight there (`Curve2::Line` or `AngleLine`) and each loop closes in
  uv. Crossings, touches and holes outside or inside other holes are refused as `Crosses`. Any
  other curved face is still not checked, as in LO8.

**Decisions** (proposed rulings, each with an adversarial check):

1. *Uniform geodesic distance, exact, instead of the pin's "across the side at its middle".*
   The pin (`surface/extend.rs` `extended_by_distance`) grows a whole box face by a distance
   measured at the middle of the side. Its `trim_extend` handles planes only.
   - For: on every supported kind, the curve at constant geodesic distance is an iso-curve, so
     the result is exact and the same along the edge. It reduces to LO8's straight-line rule on
     a plane, and it agrees with LO8's cylinder-circle case, where the axis direction is a
     geodesic.
   - Against: on a cone or torus, a box side's midpoint distance and the geodesic distance can
     differ from the pin's numbers.
   - Adversarial check: is the cone's slant move the geodesic distance? Generators are
     geodesics square to the parallels, so yes. The test checks the frustum area
     `(π/4)(r0 + r1)·slant` and the rise `4·cos 30°`. A sphere circle off the pole axis is
     moved about its own axis, where great circles are the square geodesics. The torus
     meridians are geodesics square to the parallels. Truth over pin.
2. *Refuse what has no closed form.* Cone rulings, torus meridians and circles off a cone's or
   torus's axis are `Unsupported(Curve)`.
   - For: their geodesic parallels are not iso-curves. For example, a cone ruling's parallel is
     a straight line in the development that misses the apex, which is a non-planar curve on
     the cone. No curve kind we have holds them exactly.
   - Against: a user may want "turn by angle". That is a different operation, and it is listed
     as Open.
3. *Conic neighbours on curved faces carry on as themselves.*
   - For: an irreducible algebraic curve that meets an algebraic surface in infinitely many
     points lies in it, so the whole conic of an arc on the face lies on the surface. The tangent
     line used on planes would leave a curved surface.
   - Against: this gives `C∞` continuation rather than the plane's `G1` tangent. That is the
     same as the surface's own continuation, so it is consistent.
   - Adversarial check: the torus and sphere tests carry meridian arcs (circles) round to their
     walls, and their areas match the closed forms.
4. *Torus wall chosen by slope, plus a filter for the second component.*
   - For: a plane `z = z'` crosses a meridian badly near the tube's top, and a cylinder crosses
     it badly near the equator. Switching at 45° keeps every crossing at 45° or more.
   - Against: both walls meet the torus in two circles. The on-new-curve filter, a curve
     inversion per candidate hit, resolves this.
   - Adversarial check: the test moves the lower parallel to `w = -0.3` (plane wall, which also
     meets the inner circle) and the upper one to `π/4 + 0.5` (cylinder wall), and checks the
     box and area. Without the filter, a cylinder ruling turned 5 rad met the opposite ruling
     and produced a defect (`LoopOpen`); with it, the case is the `Wraps` refusal.
5. *Filter only where the wall meets the surface twice* (torus faces, cylinder rulings).
   - For: on LO8's planes and cylinder circles the wall meets the surface in the new curve
     alone, so LO8's paths do exactly the same work as before (table below).
   - Against: a future wall kind must declare itself here. The doc comment on `filter` says so.
6. *Curved-face crossing check in uv, partial.*
   - For: it catches the J case on a cylinder (`a_tip_grown_into_its_own_cylinder_face_is_refused`),
     which LO8 let through silently.
   - Against: uv is not mm. The zone is applied in parameter units, so a near-touch in 3D can
     be missed. Faces whose loops cross a seam, and non-straight pcurves, are skipped rather
     than reported as `Unchecked`. Reporting them would refuse every full-turn face, including
     LO8's own cylinder cases.
7. *NURBS faces and spline edges stay unsupported.* No uniform distance across a NURBS face is
   defined in closed form. The pin's middle-of-side rule is a convention, not a truth.

**Sources.**
- The pin as the record of cases: `trim_extend.rs`, `side_extend.rs`, `surface/extend.rs`
  (`extended_by_distance`), the ops-layer `extend.rs` and the kernel's `surface_extend.rs`.
- Standard differential geometry, from memory and not re-read: do Carmo, *Differential Geometry
  of Curves and Surfaces*, on geodesic parallels and surfaces of revolution (meridians are
  geodesics, square to the parallels).
- Patrikalakis–Maekawa, *Shape Interrogation*, on geodesic offsets on surfaces, also not
  re-read.
- No other kernel's code or documentation was read. The closed forms are textbook.

**Work counts** (throwaway counters, per extend test: surface/curve intersections and curve
inversions, at 441084b4 and after; never committed). On every LO8 path the counts are
unchanged:

| test | before (x, inv) | after (x, inv) |
|---|---|---|
| rectangle (4 calls) | 8, 20 | 8, 20 |
| trapezoid (4) | 8, 20 | 8, 20 |
| arch from any pick (4) | 14, 41 | 14, 41 |
| arc offset (2) | 4, 11 | 4, 11 |
| quarter cylinder up (1) | 2, 6 | 2, 6 |
| tangent neighbour (1) | 2, 4 | 2, 4 |
| J tip (2) | 4, 10 | 4, 10 |
| others (plane) | same | same |
| new: ruling (2) | refused | 4, 14 + filter |
| new: cone (3), sphere (2), torus (5) | refused | 2, 6 / 1, 4 / 10, 54 |

The curved-face uv check adds one `Region::new` on the uv polygon, for curved faces only.

**Tests** (`crates/scx-local/tests/extend.rs`, all closed form).
- `a_ruling_turns_round_its_cylinder` replaces `a_ruling_is_unsupported`. This is on purpose:
  the old test proved that the ruling was refused, and the ruling is now built. The new test
  checks the area `10·(π/2 + 0.5)·20`, the new ruling at angle `-0.5`, and `Wraps` at 5 rad.
- `a_cone_s_parallel_moves_along_its_generators`: the frustum area and rise, `PastCentre` past
  the apex, and the ruling as `Unsupported(Curve)`.
- `a_sphere_s_cap_grows_down_its_meridians`: a seam and a pole, the area `2πR²(1 - sin lat)`,
  and `PastCentre` past the far pole.
- `a_torus_s_parallels_move_round_its_tube`: the plane and cylinder walls, both edges picked,
  the area `(π/2)·r·[R w + r sin w]`, `Wraps`, and the meridian as `Unsupported(Curve)`.
- `a_tip_grown_into_its_own_cylinder_face_is_refused`: the uv crossing check.

**Checks.**
- `cargo fmt --all -- --check`: clean.
- `cargo clippy -p scx-local --all-targets -- -D warnings`: clean.
- `cargo nextest run -p scx-local -E 'binary(extend)'`: 18 passed.
- `cargo run -q -p xtask -- lint`: passed.
- No compared crate changed, so no difftest was run.

**Open.**
- Spline edges on planes. The design: a certified offset fit (`scx_nurbs::fit::within` on
  `C + s·d·perp(C')/|C'|`), a fold check by an interval enclosure of `1 - sκd`, a procedural
  extrusion wall, and the edge's accuracy recorded.
- NURBS faces: a defined distance first, then LO1's Tangent and Curvature joints.
- "Turn by angle" for cone rulings and torus meridians.
- Curved faces whose loops cross a seam, or have curved pcurves: no crossing check yet.
- A vertex with two or more seams, and neighbours that meet only past the work box (as in LO8).

## LO3n as built (11-30)

Row LO3n (ruling I's NURBS-later half of LO3): `replace_faces`, and so `move_faces` and
`draft_faces`, takes NURBS faces and NURBS neighbours, and tangent meets. Procedural surfaces
stay refused by name.

Built (`crates/scx-local/src/replace.rs`; `error.rs` maps `CurveError::Stopped` to
`LocalError::Stopped`; the public `replace_faces` signature is unchanged):

- **`ReplaceUnsupported`.** `NotAnalytic` is gone. In its place:
  - `Procedural { face }`, for a procedural old surface, new surface or neighbour;
  - `Section { edge, cause: SsiError }`, for a traced section the general method could not
    finish, or one whose certificate is looser than the bar;
  - `Undecided { vertex }`, for a vertex whose only hits were NURBS-on-NURBS or undecided;
  - `ClosedTraced { edge }`, for a closed edge whose traced curve is not periodic.

  `TangentMeet` and `NoClosedForm` stay: the first for a tangent meet that no crossing places,
  the second for analytic pairs with no closed form (spiric sections). The enum is now
  `Clone, Copy, PartialEq`, since `SsiError` is not `Eq`. scx-offset's join maps `Procedural`
  where it mapped `NotAnalytic`.
- **Sections.**
  - Two analytic surfaces: the closed form, as before.
  - A pair with a NURBS side: `scx_ssi::general::intersect` over the same work box. It is
    asked for a quarter of `Resolution::approx` (`TRACE_ASK`). Every branch must certify
    within `approx`, the boolean's bar (`faceface.rs` `traced`), or the edge is refused
    `Section { cause: Uncertified }`.
  - Each branch becomes a `Curve::Nurbs` piece with its contact.
  - A traced curve is inverted by `Curve::invert_within` (the certified Bezier search, under
    the call's budget and stop). The plain `invert` refuses NURBS curves.
- **Extension.**
  - A bounded NURBS surface on a replaced face, or on a face around a touched edge, is
    extended by its own width on each side (`scx_surface::extend`, LO1; the same surface,
    bit for bit, on its old domain). Sections and hits may then leave the old patch, as a
    neighbour must when the replaced face moves out.
  - An extension refused (a rational one) leaves the surface as it is.
  - After the pcurves are written, a face whose pcurves all stay inside its own domain keeps
    its own surface. The test encloses each pcurve over eighths of its interval, with a slack
    of 1e-9 of the domain's width. Otherwise the face keeps the extended surface.
- **Vertices.**
  - Among the candidates (unchanged edge, carried, seam, new section), the first crossing
    hit wins. The first tangent hit is kept as a fallback.
  - A NURBS-on-NURBS hit (`SurfaceError::NurbsIntersection`) or an undecided one is passed
    over. It becomes `Undecided { vertex }` only when nothing else places the vertex.
  - A traced curve's hit range is clipped to its own domain.
  - On a fillet's end, the round's tangent side meets the round's edge tangentially, but the
    end face crosses it cleanly. So the vertex is placed by a crossing, and the tangent meet
    needs no refusal.
- **Turning an edge.**
  - Where the new curve's direction at the start is within a thousandth of square to the old
    run (`|cos| <= SQUARE`), the dot product does not tell the run. This is a tangent meet's
    circle leaving its vertex across where the old line ran.
  - A periodic curve then takes the arc whose middle is nearer the old edge's middle.
  - A bounded curve runs on from its start (`t1 > t0`).
- **Pcurves.**
  - A NURBS face, or a face with a NURBS edge curve, gets `Draft::write_pcurves_fitting`
    (FT5/FT6). Its degree raises go into `Report::raised`.
  - Other faces keep `write_pcurves`.
- **Domain-corner feet.** The work extent skips them when both directions are bounded or
  periodic. The whole domain is the extent, and a corner foot on a NURBS patch is
  `Unsupported`.

### Decisions

**Analytic pairs stay closed form only; a NURBS side is traced.**
- For: the closed forms are exact and cost no march. The general method is what the boolean
  already trusts for NURBS pairs, held to the same certificate bar.
- Against: a spiric section (torus with a plane off its axis) is still `NoClosedForm`, though
  the general method could trace it.
- Adversarial check: could a traced edge be wrong but accepted? Only if a branch's
  certificate lied. The bar is the boolean's, and the certificate states what was proved,
  never sampled. A loose branch is refused, not used.
- Open: route `NoClosedForm` pairs to the tracer.

**The trace is asked for a quarter of the bar.**
- For: asked the whole `approx` (5e-6 at the default resolution), the field path's bound on
  the NURBS side of the Bezier top came to 1e-5 (twice the ask), and the edge was refused.
  Asked a quarter, every traced case certifies.
- Against: more chords (about twice as many vertices on a curved section) on every traced
  edge.
- Adversarial check: a retry ladder (ask `approx`, then a quarter only if loose) costs a
  wasted trace on exactly the cases that need it, and is two code paths. The quarter is
  deterministic and is a constant.

**NURBS surfaces near the change are extended by their width.**
- For: a neighbour must reach the moved face. One width each way covers any move smaller than
  the patch. LO1's continuation is exact on the old domain, so nothing already built moves.
- Against: a wider patch means a longer traced curve (30 mm for a 10 mm edge on the Bezier
  top) and more march.
- Adversarial check: a face that did not need the extension keeps its own surface, so the
  body grows no wider surfaces than it needs. A face that needs more than a width is
  refused (`GapDoesNotClose`), not silently clipped.
- Open: extend to the face's work box instead of a whole width.
- Pin lesson (`local_operation.rs`, `continued_planes`): the pin replaces a B-spline it cannot
  extend (a pole) by its plane. We refuse instead, by name. That is truth over pin: a plane is
  not the face's surface.

**Tangent meets: a crossing places the vertex.**
- For: on a tangent meet, the old edge's curve along the meet touches the tangent face, so a
  hit on it is ill-conditioned. The other edge at the vertex crosses its face cleanly.
- Against: a vertex whose every candidate is tangent still takes a tangent hit. It is exact
  for closed forms, but less well conditioned.
- Adversarial check: the half-cylinder end, and a round offset with its tangent sides (the
  former `TangentMeet` cases), close to their closed-form volumes, and check `Solid`.

**The ambiguous-turn rule.**
- For: at a square turn, the arc nearer the old edge's middle is the one on the old edge's
  side of the vertex. This holds whenever the move is smaller than the edge.
- Against: a move larger than half the edge could pick the other arc.
- Adversarial check: the resulting body is checked by its volume in the tests. A wrong arc
  folds the face, and the check's `Solid` class fails.

**Procedural surfaces stay refused.**
- For: `general::intersect` refuses them at once (`SsiError::Procedural`). A NURBS stand-in
  would not be the face's surface.
- Against: drafted walls (TA3) and offsets are procedural, so moving such a face waits.

**Sources.**
- The pin: `local_operation.rs` (`continued_planes`, `is_own_surface`, the pyramid-side
  case), its lesson on unextendable B-splines.
- Piegl and Tiller, *The NURBS Book*: knot insertion (ch. 5), behind LO1's continuation,
  and the convex-hull property behind the pcurve domain check.
- Patrikalakis and Maekawa, *Shape Interrogation for CAD/CAM*, surface intersection (ch. 5)
  and its tangential cases: why a crossing curve conditions the vertex better than a
  tangent one.
- The boolean's own traced-section rule (`scx-boolean` `faceface.rs`), for the certificate
  bar.

### Counts and tests

Work counts per test, from a serial run of the scx-local and scx-offset tests. They were
taken with a throwaway counter, since removed. `ssi` is sections (closed form or traced),
`trace` is traced sections (a subset of `ssi`), and `cs` is curve-surface hits.

| | before | after |
|---|---|---|
| all tests, `ssi` | 2030 | 2068 |
| all tests, `cs` | 1594 | 1650 |
| all tests, `trace` | 0 | 22 |

The difference is all in the new and changed tests below. Every other test gives the same
counts, call for call, so no work is added on any existing path.

| test | ssi | trace | cs |
|---|---|---|---|
| `a_nurbs_top_raised_is_the_taller_block` | 4 | 4 | 4 |
| `a_bezier_top_adds_its_closed_form_volume` | 4 | 4 | 4 |
| `a_bspline_face_replaced_by_its_parallel_copy_...` (2 cases) | 12 | 12 | 12 |
| `a_nurbs_side_is_extended_to_meet_a_raised_top` (2 cases) | 8 | 2 | 8 |
| `a_tangent_meet_at_a_half_cylinder_end_...` | 4 | 0 | 8 |
| `a_blend_offset_with_its_tangent_sides_...` (was refused at 10 ssi, 8 cs) | 20 | 0 | 32 |

Tests added:
- `replace`:
  - `a_nurbs_top_raised_is_the_taller_block`: the NURBS image of z = 12 gives V = 1200.
  - `a_bezier_top_adds_its_closed_form_volume`: V = 100 (10 + c/9).
  - `a_bspline_face_replaced_by_its_parallel_copy_moves_the_volume_by_its_area`: the truth
    row's B-spline case, ΔV = 100 d for d = 2 and -1.5.
  - `a_nurbs_side_is_extended_to_meet_a_raised_top`: V = 1300. At V = 700, the side keeps
    its own surface.
  - `a_tangent_meet_at_a_half_cylinder_end_has_its_closed_form_volume`: the truth row's
    fillet end, V = 500 + 125π, vertices at (5, 0, 10) and (5, 10, 0).
  - `a_procedural_top_is_unsupported_by_name`.
  - All are checked `Solid` where they build.

Tests removed or changed on purpose:
- `replace::nurbs_surface_is_unsupported_by_name`: removed. It proved a NURBS top was refused
  `NotAnalytic`. A NURBS top is now answered (the first two tests above).
- `replace::tangent_meet_is_unsupported`: removed. It proved the half-cylinder side was
  refused `TangentMeet`. That case is now built to its closed-form volume.
- `move_faces::a_blend_moved_with_its_tangent_sides_waits_on_the_tangent_meet`: replaced by
  `a_blend_offset_with_its_tangent_sides_is_the_offset_section`. It proved an offset of a
  round and its tangent sides was refused. It now gives 20 (405 + 9π), with the rerun
  bit-equal.
- `replace::errors_are_the_crates_one_type_with_computed_kinds`: its `Unsupported` kind is
  now shown by a procedural top instead of a NURBS one.

### Open

- Spiric and other `NoClosedForm` pairs through the tracer.
- Extension to the work box instead of a whole width; rational NURBS that `extend` refuses.
- NURBS-on-NURBS curve-surface hits (`SurfaceError::NurbsIntersection`), today passed over:
  a vertex met only by two NURBS faces and a traced curve is `Undecided`.
- Procedural faces (drafted walls, offsets): wait on a general method for them.

## LO4n as built (11-30)

Row LO4n (ruling I's NURBS-later half of LO4): `move_faces` with `Motion::Offset` on a NURBS
face. The refusal was one line in `motion.rs` (`!is_analytic(face.surface())` returned
`NurbsOffset`); LO3n had already made `replace_faces` take NURBS surfaces, so the work is what
the offset hands it.

Built (`crates/scx-local/src/motion.rs`; `replace.rs` one retry):

- **The offset.** A NURBS face's surface is offset by PK2's certified `Definition::Offset`
  (`Surface::offset`, OF2) along the outward normal, and the face's new surface is the offset's
  fitted net (`Offset::net`, a `Surface::Nurbs`), the same shape every NURBS face has, so
  `replace_faces` traces against it as for any NURBS face. The net is held to the document's
  approximation tolerance: the aim is `approx`, and the offset is accepted only if its proof is
  `Certified` and its bound is within the aim; otherwise `Unsupported(OffsetUnproven)`.
- **The box.** The base surface is continued by a quarter of its width on each side (LO1
  `extend`; where that refuses, as for a rational surface whose weight would go negative, the
  surface's own box), and the offset is made over that box.
- **Errors.** `MoveRefusal::OffsetFolds { face, radius }` (PK2's `SelfIntersecting`: a distance
  past a radius of curvature, with the least radius found); `MoveUnsupported::OffsetFit` (no
  normal at a corner, the fit or fold limits, the budget, a nest past three offsets) and
  `OffsetUnproven`; the stop is `LocalError::Stopped`. `NurbsOffset` stays for procedural
  faces and for a NURBS face with an unbounded uv box. An offset that collapses is not
  possible for a NURBS surface (it folds first).
- **One retry in `replace_carrying`.** When the first plan is refused `Section { cause:
  Uncertified }` and a surface was continued, the plan is made again with no continuation:
  the sections are cut over each surface's own domain, and a hit past it is the existing
  `GapDoesNotClose`. Before this a continued fit net of a curved face (the polynomial
  continuation past the margin, which is not the offset) could not certify and the move was
  refused; the retry leaves that only to the cases that need the continuation.

### Decisions

**The net stands in for the offset (a fitted NURBS face), not a procedural face.**
- For: the face then has the kind LO3n already traces; the stand-in is within `approx` of the
  exact offset by PK2's certificate (the same tolerance at which the kernel identifies points),
  and every closed-form truth below holds to a millionth.
- Against: the face carries a fitted net and not the offset's definition. A later move of the
  same face offsets the net again (a fit of a fit, each within `approx`), where the
  definition's own folding (OF2) would add the distances exactly. The second move's net bound
  is not the sum of the two, since the definition is not kept.
- Adversarial check: could a traced result be wrong but accepted? The new surface is the net, so
  the sections certify against the net exactly; the net's gap from the true offset is PK2's
  certified bound, at most `approx`. Past the box the net is a polynomial continuation, not the
  offset: a move large enough to cut there would put a vertex on a surface that is not the
  offset. The margin (a quarter width) bounds that, and a continuation that does not certify
  falls back to the face's own domain, so the failure is the gap refusal. A move that meets the
  neighbours inside the margin is exact to the bound.
- Open: a procedural-surface route through `replace_faces` (the definition with its net per
  query, as PK1 intends) would keep the exact offset and fold nested offsets.

**A margin of a quarter width, not the whole width.**
- For: the first form (the box as it was) failed on a plane's NURBS image: the continuation
  `replace` adds puts knots on the old edges, and a section that runs along an edge lies on a
  knot line, which the tracer left `Unresolved`. Offsetting over a wider box makes the edge
  interior to one piece. A whole width fails for a periodic cylinder patch: a width of a
  half-cylinder patch is a half turn each side, past a turn, and the net overlaps itself (the
  trace then fails `Uncertified`).
- Against: a move whose neighbours meet the new surface past a quarter width from the face is
  `GapDoesNotClose`, not answered. A cost, too: the fit is over 2.25 times the area.
- Adversarial check: the plane truths (offset 2 and -3 of a top, 1.5 of a side) and the
  half-cylinder (offset 0.5) are met inside the margin, and the full block volumes agree to the
  closed forms. A margin that depends on the move (a distance over the least angle between the
  face and a neighbour) is the better rule, and Open.

**Aim `approx`.**
- For: it is the kernel's own identity tolerance for geometry; the net's certified bound is at
  most that.
- Against: the cost is steep for a curved rational face (PK2's measure): see Counts.
- Adversarial check: a looser aim (1e-4 or 1e-3) cuts the fit by 3 to 10 times, but the
  stand-in then differs from the true offset by 20 to 200 times the tolerance; the truth tests
  would still pass at their 1e-5 relative bar, which is why it is no test of the choice. Kept
  at `approx` until PK2's fit is cheaper.

**Procedural faces stay refused by name.** The offset of a procedural face is a nest the
traced sections do not read (`general::intersect` refuses procedural operands); `NurbsOffset`.

**Sources.** PK2's as-built note (Taylor-model offset with a fold enclosure) and OF2's folding; Patrikalakis and
Maekawa, *Shape Interrogation for CAD/CAM*, offset surfaces (ch. 11: the offset is regular
only inside the curvature radius, the fold check); Piegl and Tiller, *The NURBS Book*, for the
continuation behind LO1. The pin was not read for this row: the design is PK2's, and the
certificate is the judge.

### Counts and tests

Existing paths. The analytic `Offset`, `Translate` and `Rotate` arms are unchanged except
that the offset arm tests `Surface::Procedural` before `is_analytic` (one discriminant
compare per face); the NURBS arm was a refusal before. `replace_carrying`'s retry runs only
where the first plan returned `Section { cause: Uncertified }` with a continuation in play,
which was a refusal before, so no plan that succeeded before does any more work. Every other
`scx-local` and `scx-offset` test gives the same results (the `scx-local` suite and
`scx-offset` pass unchanged); no counter was added to the repo.

New work, per call (optimized test profile, one machine, loaded):

| case | cost |
|---|---|
| NURBS image of a plane, 10 x 10 offset | about 0.1 s per offset, whole move (PK2's plane fit is 23 budget units) |
| half-cylinder round, radius 1, height 2, offset 0.5 | about 28 s (the rational fit at aim 5e-6) |
| half-cylinder round, radius 5, height 10, offset 1 | about 96 s |
| same surface fitted at aim 1e-3 / 1e-4 / 1e-5 / 5e-6 (box 4.6 x 15) | 18 s / 37 s / 114 s / 199 s |

The cost is PK2's fit (`FT7`), not the move's: the move adds one offset per face, one trace
per edge and the fitted pcurves.

Tests (`crates/scx-local/tests/move_faces.rs`):
- `a_nurbs_plane_offset_is_the_parallel_block`: the cube's top as the NURBS image of its plane,
  offset by 2 and -3 (volumes 1200 and 700), and its east side by 1.5 (1150); each `Solid`,
  second run bit-equal.
- `a_nurbs_cylinder_wall_offset_is_the_cylinder_of_the_larger_radius`: the round of a half
  cylinder (radius 1, height 2) as the NURBS image of its cylinder, offset by 0.5: V = pi
  (1.5)^2 within 1e-5, `Solid`.
- `a_nurbs_offset_past_the_radius_of_curvature_is_refused_by_name`: the same face offset by
  -1.2: `OffsetFolds`.
- `a_procedural_offset_is_unsupported_by_name`: a procedural top, `NurbsOffset`.

Removed on purpose: `a_nurbs_offset_is_unsupported_by_name`. It proved a NURBS top was
refused `NurbsOffset`; a NURBS top is now offset (the plane test above), and its refusal of
the procedural kind is proved by the last test.

### Open

- A sphere NURBS patch cannot be a face of a body through the constructors here (a seam and a
  pole, both refused by LO3n for NURBS faces: `Seam`), so the sphere truth is PK2's own
  (OF2); the move is tested on the plane and the cylinder.
- Margin by the move's distance and the neighbours' angle; the offset over the face's work
  box only.
- Keep the offset's definition on the face (the procedural route above), so a second move
  folds exactly.
- A tangency check for NURBS blend faces: `touches_blend` skips non-analytic faces, so a
  NURBS round moved with its tangent neighbours is not refused as a blend.
- PK2's cost at the document tolerance for curved rational faces (above).

## LO11n as built (11-30)

`draft_faces` drafts planes, cylinders and cones as LO11 does; what LO11n adds is the
neighbours and hole faces around them.

- **NURBS neighbours** need nothing new in draft. The rebuild goes through `replace_faces`,
  which traces a pair with a NURBS side (LO3n).
- **NURBS hole faces.** The break-through check now traces the drafted wall against a NURBS
  hole face with the same call and certificate bar as `replace_faces`. The shared code is
  `replace::Work::trace`, factored out of `traced`, which keeps its own calls.
- **Edge cuts.** Each traced piece is cut where it crosses an edge of either face, as before,
  and the midpoints and cuts are tested inside both faces. One case is new: the piece (a
  NURBS curve) against a NURBS neighbour's surface. Here the edge's own curve is met with
  the pair face's surface instead, and the hits are inverted onto the piece. If that edge
  curve is NURBS too, the result is the typed `DraftUnsupported::EdgeCut { face, other, edge }`.
  A failed trace is `DraftUnsupported::Section { face, other, cause }`.
- **Faces still refused.** A NURBS or procedural face to be drafted stays `NotAnalytic`, and
  so does a procedural hole face.

`touches_blend` (LO4) now also reads blends through BL19's stored path. A procedural face on
`Definition::Blend` whose stored read gives a round (`blend::stored_supports`, the same
`stored` the reader uses) is torn when the face across the edge is one of its supports. No
proof runs.

### Decisions

**NURBS hole faces by the certified trace, not by sampling.**
- For: one bar for every NURBS section in scx-local. A section is held to `approx` (the `to_intersection` and `on_surface` certificates) or refused `Section { cause: Uncertified }`. The refusal still names both faces.
- Against: it costs a trace per NURBS face whose box the new wall reaches. The pin samples points (68-136) on the wall instead.
- Adversarial check: can a certified trace miss a meet that sampling would find? A branch missing inside the boxes would be a trace defect that every boolean would share. Sampling misses thin crossings by construction.

**Edge cuts by the edge's curve where the piece cannot be met.**
- For: the analytic path is unchanged; the fallback runs only where `intersect_curve` returns `NurbsIntersection`.
- Against: the edge curve's hits are taken onto the piece by inversion, with a 16-tol foot test. A hit near the piece's ends could fall either side of the span.
- Adversarial check: the cuts only split the piece for midpoint tests. A missed cut can merge two pieces of the section, one inside both faces and one outside. The merged midpoint test could then pass a meet, or refuse one. Kept at the same foot tolerance the analytic path uses for edge hits.
- Left typed: NURBS against NURBS both ways (`EdgeCut`). No curve-curve intersector exists here to meet the two pcurves on the drafted face. That is the only certified route left, and it is Open below.

**`touches_blend` follows identify, not a new tangency test.**
- For: one reading of "a round" across scx-local (BL19). A plain NURBS face is `NotAFillet::Kind` to `identify`, so the move does not call it a blend either. No proof is added on any NURBS move path.
- Against: an imported B-spline fillet, with no stored definition, is still moved and torn without a refusal.
- Adversarial check: a stored blend beside a moved support was refused before too, but late and wrongly named: `replace_faces` refused it as `Unsupported(Procedural)`. It now gets `TouchesBlend { faces: [round] }` with LO6's remedy.

**Drafted NURBS faces stay `NotAnalytic`.**
- No closed-form drafted surface exists for a general NURBS wall. TA3's `DraftWall` is the route, and wiring it in is a separate row.

**Sources.**
- LO3n and LO4n (this doc) for the traced sections and their certificate.
- Patrikalakis and Maekawa, *Shape Interrogation for CAD/CAM*, ch. 5 (the SSI-tracing behind `general::intersect`, and why a sampled meet test is not a proof).
- Piegl and Tiller, *The NURBS Book* (the NURBS images used as truth bodies).
- The pin's draft check (`K/offset/draft.rs`), read as reference. It samples points on the wall against the hole faces; that approach is not kept, for the reason above.
- BL19 (research 80) for the stored-blend read.

### Counts and tests

Existing paths are unchanged in work. Draft's `report.work` was taken with a throwaway print, base `47034144` against this branch, on every existing draft test:

| test | before | after |
|---|---|---|
| cone apex / cone about the pull | 4 / 4, 4 | 4 / 4, 4 |
| pocket's empty space | 16 | 16 |
| steeper than its hinge | 8 | 8 |
| hole near the side | 8 | 8 |
| drafted cylinder / pin narrows / pin against its axis | 4, 4 / 4, 4 / 4 | the same |
| side about its line / oblique neutral plane | 8 / 8 | 8 / 8 |

- **Analytic curves.** `invert_within` is `invert` for them.
- **`traced` refactor.** It makes the same calls as before.
- **`touches_blend`.** It adds one discriminant match per face beside a changed edge, and no proofs.

New cases:
- the NURBS-walled hole refused: 8 calls, the same as the analytic hole;
- the oblique draft past it: 11 calls, of which replace makes 8 and the check makes 3 traces;
- the wedge among NURBS neighbours: 8 calls.

Tests (`crates/scx-local/tests/draft.rs`; the truths are in closed form):
- `a_side_drafted_among_nurbs_neighbours_is_the_wedge`:
  - setup: the cube with top, bottom and three sides as NURBS images of their planes (trimmed patches, pad 2), and side x = 10 drafted 5 degrees;
  - result: V = 1000 - 500 tan 5, the wedge plane, `Solid`, a second run bit-equal;
  - a NURBS side to be drafted is `NotAnalytic`.
- `a_draft_through_a_nurbs_walled_hole_is_refused_naming_both`:
  - setup: a 40 x 40 x 20 block with a square hole [36, 38] x [19, 21], its four walls NURBS images;
  - at 30 degrees: `BreaksThrough` naming the side and a wall, with `clear` just under the named wall's truth (atan 0.1 for the near wall and the y walls, atan 0.2 for the far wall);
  - at 5 degrees: V = 32000 - 80 - 8000 tan 5.
- `an_oblique_draft_past_a_nurbs_walled_hole_traces_and_keeps_clear`:
  - setup: the hole at [36, 38] x [2, 4], with the neutral plane 0.6 y + 0.8 z = 0;
  - at tan phi = 0.08: the side's box reaches three walls, so they are traced, but none meets inside both faces; V = 30640, and the work is at least replace's + 3;
  - at tan phi = 0.15: `BreaksThrough` naming a wall.
- `a_nurbs_section_across_a_traced_nurbs_edge_is_refused_typed`:
  - setup: the holed block with its top also NURBS;
  - result: `EdgeCut` naming the side and a wall.
- In `crates/scx-blend/tests/identify.rs`, `moving_a_support_of_a_stored_g2_round_is_refused_naming_the_round`:
  - setup: a G2 round of radius 2 on the block's top front edge;
  - raising the top: `TouchesBlend { faces: [round] }`;
  - lowering the bottom: the rounded block's V + 100, `Solid`.

`with_nurbs_image` moved to the shared test module (`common`), with `with_nurbs_image_over` for a patch wider than its face. No test was removed.

### Open

- **NURBS against NURBS edge cuts (`EdgeCut`).** Needs a certified curve-curve intersection of the two pcurves on the drafted face, or a curve-surface intersector for NURBS pairs.
- **Patch-corner trace.** A section that ends exactly at the corner of a NURBS patch's domain is left `Unresolved` by the trace. An example is a tilted plane through the corner of an untrimmed image, as in the cube's front image at the hinge (found here and kept off the truth with trimmed patches). This is LO3n's trace, not draft's.
- **Blends without a definition.** A NURBS face with no stored definition is not read as a round by `touches_blend`. An imported B-spline fillet is moved without a refusal (identify reads it as `Kind`).
- **Drafting NURBS faces.** This goes through TA3's `DraftWall`.

## LO12 as built (11-30)

`delete_faces` now closes a gap whose two neighbours are one surface by fusing them into one face. Wrong bodies stay impossible: the identity test is exact, and anything it does not prove stays a named refusal.

### Why NoMeet fired (traced before building)

- **V notch, V groove, notch across two blocks, two grooves (four-run collapses).** One opposite pair of runs is two pieces of one plane (the front, or the top either side of a groove). `meet_edge` finds nothing for that pair, because a coincident pair has no section. It finds nothing for the other pair either, because those runs are parallel walls. With no candidate, `collapse` answered `NoMeet`. For the notch and the groove, the two pieces even had `==` surfaces. For the two-block notch, the two pieces were one plane in different frames.
- **Ring groove, the issue_3218 square, vee, round, tapered and bore grooves, and the free step and sleeve grooves (rings).** The rails' neighbours are coaxial cylinders or cones with different frame origins. Their section is `Coincident`, not `Pieces`, so `ring` answered `NoMeet`. None of these pairs is `==`.
- **Two grooves.** The case also had a harness bug. A face box carries the zone, so the selector's `hi.z - lo.z > 1e-6` also picked the three top pieces. Deleting the whole top leaves the four side walls, which never meet, so `NoMeet` was right for that input. The pin's test picks the four walls by their planes. The replay now asks for walls more than 1 high and checks that it gets exactly 4 (`picked`). The test is not weakened: the input now matches the pin's.

### Built

- **`one_surface(a, b)` (private).** It decides on the stored numbers, exactly (Shewchuk expansions, `scx_num::expansion`), whether two surfaces are one point set with the same normal everywhere:
  - planes: equal normals, and `n · (o_b - o_a) = 0`;
  - cylinders: one axis line (directions equal or opposite, and `d × (o_b - o_a) = 0`), equal radii and senses;
  - cones: one axis line, equal slope and sense read along the first axis (`axis_reversed`'s rule), and `r_b - r_a - k (d · (o_b - o_a)) = 0`;
  - anything else: false.
- **Collapse fuse (`fuse_pair`).** It is reached only when a four-run collapse found no meeting pair, where it used to refuse. For a pair of opposite runs `a`, `c` on one surface:
  - run `b`'s face gets a new edge on spoke `a`'s curve from its junction to the next one;
  - run `d`'s face gets the same on spoke `c`'s curve;
  - face `c` takes, in place of its own run: the first new edge back, run `a`'s edges reversed (kept as the seam), and the second new edge back;
  - the spokes are left open to the heal.

  It returns `None` (and the old `NoMeet`) when a spoke is closed or its line misses the next junction by more than the tolerance. Two pairs fusing is `Ambiguous`. A junction or spoke already moved by another closure is `Interacting`.
- **Ring fuse (`ring_fuse`).** It is reached only when the rails' section is `Coincident`.
  - One rail is kept, and the other neighbour uses it in place of its own. The sense is checked by tangents against the kept side's use; a mismatch falls back to the other side.
  - When both rails carry a spoke, both must be seams of their faces. The far seam is run on to the kept vertex through `extend` and its vertex merged. Unequal spoke counts are `Junction`.
- **`apply`.**
  - `LoopEdit::new` holds a list of `Ins::{New, Old}` per position, so a loop can take new and kept edges together.
  - `Plan` gains `kept` (gap edges not removed, whose ends are not removed either), `open` (edges the heal may join) and `fuse` (pairs).
  - Fused groups take their least face's stored surface (union-find by `FaceId`, deterministic), get their pcurves rewritten, and the existing `Draft::heal` merges them across the kept edges, which it already does for `==` surfaces.

### Decisions (proposed rulings)

1. **Exact identity on stored numbers, not a distance test (the pin uses `is_point_on_plane` within tolerance).**
   - For: the brief asks for it; a yes is a proof, so a fused face is never a guess; it costs a few expansion products and only on paths that used to refuse.
   - Against: surfaces meant to be one but rounded apart are refused. The tapered groove is the case: its two cones' radii are 5.8 and 7.0, 12 apart along the axis at slope `tan(atan 0.1)`, and `5.8 + 0.09999999999999998 * 12 != 7.0` exactly, so the row stays `NoMeet`.
   - Adversarial check: could a tolerance near-miss be fused wrongly? No, because nothing near is fused. Could an exact yes be wrong? Only if the normal test missed a sense flip. Planes compare the stored normal; cylinders compare the sense (their normal is radial times sense whatever the axis direction); cones flip slope and sense together exactly as `Cone::axis_reversed` does.
2. **Fuse through the heal rather than splicing loops by hand (the pin splices).** Retargeting one face's surface and its pcurves lets `Draft::heal`'s existing merge on `==` surfaces do the topology, so there is one merge path for every op.
   - For: no second loop-splicing routine.
   - Against: the fused group takes one face's frame, so the other face's uv parametrisation changes. The pcurves are rewritten exactly, so nothing downstream reads the old frame.
3. **Reached only where the old code refused** (collapse with no candidate, ring with a `Coincident` section).
   - For: no added work on any path that built before.
   - Against: a gap that has both a meeting pair and a one-surface pair takes the meet, as before.

Sources: the pin (`delete_face.rs` `fill_on_planes`, `heal_ring_groove`; reference for the cases and the lesson that the pieces must merge, not its tolerance test), Shewchuk's adaptive-precision predicates (the expansions already in `scx_num::expansion`), and scx's own `Draft::heal` and `write_pcurves` contracts.

### Rows moved (replay count file, re-blessed)

| Row | Before | After |
|---|---|---|
| V notch, V groove | differs NoMeet | match-truth (8000, 6 faces) |
| two surfaces (notch across two blocks) | differs NoMeet | match-truth (8000, 6) |
| two grooves beside one strip | differs NoMeet | match-truth (12000, 6); harness selection fixed |
| ring groove | differs NoMeet | match-truth (500 pi, 3) |
| issue_3218 square, vee, round | differs NoMeet | match-truth |
| issue_3218 free step, free sleeve groove | differs NoMeet | match-truth |
| issue_3218 bore | differs NoMeet | unsupported `MeetsOtherFaces` (the conservative box test: the shaft's own box holds the bore's patch) |
| issue_3218 tapered | differs NoMeet | differs NoMeet (rounded cones, decision 1) |
| rib shoulders reach 0.5, 1.0 | refused-by-name NoMeet (the pin refuses) | match-truth (the slab, volume 300, the row's own truth note) |
| ball wholly inside the missing material | refused-by-name NoMeet | unsupported `MeetsOtherFaces` (the fill would cross the ball) |

So 10 of the 12 differs now match their closed forms, 1 is a named unsupported, and 1 stays a named refusal. Two pin refusals now build their truth. The count file has 2 differs left: tapered, and LO13's `cavity_z-0.1`. Every built row also passes the result contract in the replay.

### Work and time

Added work on existing paths is none by construction: `one_surface`, `fuse_pair` and `ring_fuse` run only where the old code returned `NoMeet`. `apply`'s additions are loops over empty sets when nothing fused. The timings below are wall times over 20 runs on one build machine, debug test profile, single-threaded:

| | Before (median) | After (median) |
|---|---|---|
| The nine pre-LO12 scx-local delete tests | 12.8 ms | 12.9 ms (within noise) |
| The whole replay | 49.6 ms | 53.3 ms (11 more rows now build and are checked) |

### Tests

In `crates/scx-local/tests/delete.rs`, each run twice for identical record bytes, `Class::Solid`:

- `a_v_notch_deleted_fuses_the_front_into_one_face`: 8000, 6 faces;
- `a_ring_groove_deleted_fuses_the_shaft_into_one_face`: 300 pi, 3 faces;
- `a_v_notch_between_two_planes_is_refused`: the front's pieces half a unit apart stay `NoMeet`.

No test was removed or weakened. In the replay, the two-grooves selector was tightened to the pin's four walls.

### Open

- **The tapered groove.** Cones rounded apart by about 4e-16. Closing it needs either cones stored by apex and slope (so equal cones compare equal) or a certified "same surface within the representation's rounding" proof. Both are larger than LO12.
- **The bore groove.** `MeetsOtherFaces` comes from the face-box hull test, which is §2.6's conservative predicate. A tighter test (the patch against the other faces' surfaces) would let it build.
- **Closed spokes in a collapse fuse** (a notch whose spokes are circles, round a cylinder) are not fused: `straight` takes only open curves.

## LO13 as built (11-30)

`delete_faces` now names the retained face a heal would meet. A face outside the gap that crosses a surface the heal extends, or touches it at a single point of the deleted faces' own box, is `DeleteRefusal::PatchIntersectsFace { face }`. A face lying wholly in the material the heal adds is `DeleteRefusal::PatchEnclosesFace { face }`. Both name the least such face and are named after the pin's two failures.

### Is the pin's refusal right?

- **One-point touch (cavity z = -0.1).** Yes, so we refuse. The cavity's pole lies on the plate plane the heal extends, with material below the cavity and the new face above it. The healed solid would have zero thickness at that point, a non-manifold pinch. The kernel's solids are two-manifold, so no exact solid exists; building it (what scx did before) gave a face touching another at a vertex. This is not a case of truth over pin: the pin's answer is the truth.
- **A face crossing the patch (cavity z0, the blocked sleeve's lip).** The healed face would pass through the retained one: no solid. Refuse.
- **A face swallowed whole (the ball in the groove, the cavity at z0.25).** The pin refuses (`PatchEnclosesFace`). A body built over an island of other material would be two shells overlapping, not a solid; refuse. Only the ball is certified here; the z0.25 cavity needs a sphere-side proof (below) and stays unsupported.
- **The bore groove (`MeetsOtherFaces`).** Not changed. The pin builds it, so it should build; it needs a patch-extent test, not a certificate.

### Built

- `plan` first finds `near` faces: those whose box meets the closing hull at all (the old test keeps its `-4 zone` rounding room, which is why a one-point touch used to pass).
- `patch_meets` tests each near face, ascending, against the piece's carriers: the plane, cylinder or sphere neighbours, each with the side the deleted faces lie on (their vertex farthest from it). Certificates only:
  - a vertex of the face on the carrier (within the intersection tolerance) and inside the deleted faces' box: touch;
  - vertices strictly on both sides of a carrier, for a face whose box already overlapped the hull beyond the rounding room (the old `MeetsOtherFaces` set): crossing;
  - every vertex and every box corner strictly on the material side (distance to a plane, cylinder or sphere is convex, so its maximum is at a corner): swallowed.
  A face with no certificate falls to the old box test, as before.

### Decisions (proposed rulings)

1. **Certificates from vertices and box corners, not a full patch-versus-face intersection.** For: exact where it answers, cheap, and a miss only keeps the old `MeetsOtherFaces`. Against: a retained face with a vertex on a carrier inside the deleted faces' box, but outside the actual patch, is named though it would build (rare: such a vertex must sit in the gap's box). Adversarial check: the first try used the whole closing hull and wrongly refused the plain ring groove's end caps (their vertices lie on the carrier cylinder); the gap's own box is what shipped, and `a_ring_groove_deleted_fuses_the_shaft_into_one_face` holds it.
2. **Two new named refusals, not one.** The pin has both. For: callers can tell a crossing from a swallowing. Against: one more variant. Both are `#[non_exhaustive]`.

Sources: the pin (`DefeatureFailure` and `issue_3218_defeature_limits.rs`, for the cases and names only), 2-manifold validity of solids (a zero-thickness pinch is not a manifold).

### Rows moved (replay count file, re-blessed)

| Row | Before | After |
|---|---|---|
| cavity z-0.1 (one-point touch) | differs, built where the pin refuses | refused-by-name `PatchIntersectsFace` |
| cavity z0 | unsupported `MeetsOtherFaces` | refused-by-name `PatchIntersectsFace` |
| sleeve blocked alone | unsupported `MeetsOtherFaces` | refused-by-name `PatchIntersectsFace` |
| ball inside the missing material | unsupported `MeetsOtherFaces` | refused-by-name `PatchEnclosesFace` |

No row got worse. The count file has one differs left (the tapered groove). Still unsupported `MeetsOtherFaces`: cavity z0.25 and the bore groove.

### Work and time

- Whole replay (82 cases): 55 ms in this run against 53.3 ms recorded for LO12's tip (one run each, noise-level; not a median).
- Added work on a delete that heals: one more pass over the faces with a box test (the `near` filter). With no near face, which is every healing call in the nine pre-LO12 tests and the 70 replay rows that build, nothing else runs: no carrier is built, no vertex read. Counts: faces scanned +1 pass; carriers built 0; vertex reads 0 on those calls.

### Tests

In `crates/scx-local/tests/delete.rs` (a shaft with a groove, a ball as a second shell, poles on the x axis):

- `a_ball_touching_the_healing_cylinder_at_one_point_is_refused_by_name`
- `a_ball_through_the_healing_cylinder_is_refused_by_name`
- `a_ball_wholly_inside_the_missing_material_is_refused_as_swallowed`
- `a_ball_clear_of_the_healing_cylinder_does_not_stop_the_heal` (volume `pi 25 12` plus the ball's, so the new test code does not refuse a clear body)

No test removed or weakened.

### Open

- Cavity z0.25 (a sphere carrier's removed side, where the box-corner proof does not hold) and the bore groove stay `MeetsOtherFaces`.
- The touch certificate is not clipped to the patch's real extent (decision 1).

## LO14 as built (11-30)

Pin parity for `delete_faces` on the nine PR6 replay rows that answered `Junction`, `Surface`, `MixedLoops` or `NeighbourCount`.

### Built

- **Band closure** (`band`, `band_try` in `scx-local/src/delete.rs`). The gap is a band of runs between one cap face and a ring of side faces. Each junction between two side runs has exactly one spoke (the off-gap edge shared by the two side faces). The spoke is extended to meet the cap's surface. Each side meets the cap along the section through its two spoke points, trimmed by `arc` to the run's own side.
  - *Closed form:* two cycles, one of them the cap face's whole loop.
  - *Open form:* one cycle of at least five runs [cap, end, sides.., end]. Each end face ends the band. There the end spoke is hit with the next side's surface, the hit is checked to lie on the neighbouring spoke, and the two junctions merge into one vertex. Every rotation of the cycle is tried; more than one success is `Ambiguous`.
  - Bands are reached only where the old code failed: several cycles, which was `MixedLoops`, or collapse's `NeighbourCount` with count ≥ 5. They refuse (fall back to the old error) when any of these holds:
    - a sphere or torus side;
    - a second spoke at a junction;
    - an off-gap edge inside a run;
    - the cap or end face among the sides;
    - a tangent section.
- **Per-piece zones for `patch_meets`.** A band's reach is several boxes (the spokes' extensions and the new edges), not one hull. The LO13 meet test now uses those pieces, each joined to the deleted-face boxes it meets. Non-band closures keep the single hull: the zone test is `!split || ..` and short-circuits.
- **`NoClosure::Unbounded`.** The gap is a single circle round a cylinder neighbour's own axis, found by an exact `on_axis` test. The cylinder runs past it without end, so no closure exists. This is a named refusal, where the pin also refuses.
- **`DeleteRefusal::RepeatedFace { face }`.** A face listed twice is refused. Without this, `#repeated` (eight rims, one listed twice) would build once eight-rim bands exist, a body where the pin refuses.
- **Harness.** `delete_open_rim_of_step_block_keeps_the_unselected_bore` now selects the pin's rim, the tangent chain from (10, 0, 8), which stops at the sharp corners on x = 0. Before this it also rounded the x = 0 edge.

### Decisions

1. **Bands only on the old failure paths.**
   - For: calls that already heal do no new work and give byte-identical results.
   - Against: a band shape that collapse could also take never reaches `band`. No such case is known, and collapse needs 3 or 4 runs, a band at least 5 open or 2 closed.
   - Adversarial check: could a band build where the pin refuses? Only `#repeated` and the cylinder cap are pin refusals among the touched rows, and both now refuse by name ahead of the band.
2. **The spoke meets the cap, not a fitted patch.**
   - For: it is exact for analytic faces, the pin's rebuild gives the same vertex, and truth is the restored primitive.
   - Against: it cannot heal ball corners (two spokes at a junction) or sphere strips. Those stay `Junction` and `Surface`.
   - Adversarial check: two spokes would need a 3-star miter vertex. Not attempted; it stays a named refusal.
3. **Refuse a repeated face rather than de-duplicate it.**
   - For: pin parity, and a repeated id is a caller error that silently de-duplicating would hide.
   - Against: lenient callers must de-duplicate first.
   - Adversarial check: every workspace caller (`scx-local` blend removal, `scx-offset` thin and blends) builds its list from a set, so none passes repeats.
4. **The open form ends only at a merged junction pair** (the end face's two spokes meet at one point on the cap).
   - For: this is the section-plane case, it is checked exactly, and otherwise the row refuses.
   - Against: an end face whose spokes don't meet (a skew end) is not healed.
   - Adversarial check: a mismatch returns `None`, and that row keeps its old error.

Sources: the pin's `delete_face` and `fillet_removal_check` tests, for which rows the pin heals or refuses (reference only, no numbers copied), and this doc's LO6/LO12/LO13 closures, whose `extend`, `arc`, `section` and `patch_meets` the band reuses. No outside source was consulted for this step: the band follows the same neighbour-extension model as the earlier closures.

### Rows moved (defeature replay)

| Row | Before | After |
|---|---|---|
| issue1557_delete_closed_fillet_ring_keeps_the_floor | unsupported MixedLoops | match-truth |
| removes_the_eight_top_rim_rounds_and_keeps_all_four_upright_rounds | unsupported MixedLoops | match-truth |
| removes_an_open_chain_between_two_ends_on_a_section_plane | unsupported NeighbourCount | match-truth |
| deleting_a_planar_cylinder_cap_explains_the_healing_limit | unsupported NeighbourCount | refused-by-name Unbounded |
| #repeated | unsupported MixedLoops | refused-by-name RepeatedFace |

Totals: 82 cases. Unsupported went from 37 to 32, match-truth from 32 to 35, refused-by-name from 11 to 13. Differs stays 1 and match-pin stays 1. No row got worse.

Unchanged: `#ball_corner` (Junction), `#strip` (Surface), `delete_open_rim…` (MixedLoops), `#seven_of_eight` (NeighbourCount).

### Work and time

- Healing calls on the old paths do no added work: the band code runs only after the old error, and the zone test short-circuits on `!split`.
- New band cost per call: one section and one or two spoke hits per side, plus one spoke hit per end.
- The whole replay took 53–111 ms in four warm runs (noisy, 82 cases). LO13 recorded about 55 ms.

### Tests

New in `scx-local/tests/delete.rs`. The band tests check volume against the closed form, Class::Solid and identical bytes on two runs:
- `a_step_round_the_top_deleted_gives_the_prism_back` (closed band, 8 runs, 2640 + 40π, faces/edges/vertices 10/24/16);
- `half_a_step_deleted_closes_at_the_section_at_both_ends` (open band, 1320 + 20π, 8 faces);
- `a_cylinder_cap_deleted_is_refused_as_unbounded`;
- `a_face_listed_twice_is_refused`.

The replay count file was re-blessed for the five improvements only. No test was removed or weakened.

### Open

- `#ball_corner`: needs a 3-star miter vertex where two spokes meet a junction.
- `#strip`: sphere neighbours; the pin also rebuilds the corner balls.
- `delete_open_rim…` still reports MixedLoops after the harness fix. The bore loop on the top face is the likely second cycle that the band shape does not take (cap with a hole). Not diagnosed further.
- `#seven_of_eight` stays unsupported, not refused. The pin refuses; a named refusal would need to prove that no closure exists.
