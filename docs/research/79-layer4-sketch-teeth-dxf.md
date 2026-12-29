# 79 - Layer 4: the idiom hunt ahead of `scx-sketch`, `scx-teeth` and `scx-dxf`

> **Revised 11-29 after review** (`review-79.md`, plus the coordinator's rulings on 78-80). What
> changed:
>
> - `round_face` stays in `scx-bodyq`, where BW11 already ported it. `seat` and `shaft_spline`
>   planning stay in `scx-teeth`, where their geometry is computed. Nothing moves to
>   `scx-features` (§3.1, §3.7, Q5).
> - The f64 "cancellation" claim for `inv` and `u - atan u` is dropped. The stated gain is tighter
>   enclosures near the base circle (§3.2, §3.3).
> - TE2 solves the 2×2 system `fillet(phi) = flank(v)`. The old `g(phi)` is undefined below the
>   base circle.
> - The task table has new prerequisite rows:
>   - SK0: the `Trig`/`Ranged` split in `scx-num`;
>   - TE0: the `Ivl` soundness basis;
>   - DX6 to DX9: elliptical arcs, degree trig, the recognition port and end-joining.
> - SK2 now stays in `scx-num`. SK3 is split. DX1 is described as it is being built.
> - Added: a capability ledger (§1.3) and a proposed 06 entry for code derived from the
>   application (§9.1).
> - The seven 04 rows are amended to the review's verdicts, and the open questions are marked
>   answered.

Written for solidcorex, 2026-11-29. Step 5 of 01 §10.2 (01:1354) widens the geometry of layers
1 to 4. It names three crates that nobody has started. All three sit on `scx-planar` (01:88-90):

- `scx-sketch`: constraint residuals over dual numbers and their solver, and sketch arc
  arithmetic (01 counts 363 lines);
- `scx-teeth`: gear and spline tooth profiles and involutes (11,826 lines);
- `scx-dxf`: DXF read and write of 2-D paths (no pin count; the pin's reader and writer are
  application code).

Step 5's gate for them is "difftest per function; certified bounds checked; … DXF corpus".

This note does for these three what 72, 74 and 75 did for steps 4, 6 and 7. Each task names the
step-5 rows of 77 it waits on, and a task that waits on nothing can start now. For each crate the
note gives:

1. what the pin does, its size, and who calls it (the application included);
2. the algorithms and the lessons the pin records;
3. the idiom hazards, with file and line (the classes of research 57);
4. which tests assert truth and which only assert the pin's output;
5. the performance traps;
6. what `scx-planar`, `scx-num`, `scx-algo` and `scx-nurbs` already provide;
7. the proposed Rust shape.

§1 gives the rulings shared by the three crates and the capability ledger (§1.3). §2 to §4 are the crate sections. §5 is the task
table and its graph. §6 gives the truth tests per task, §7 the open questions, §8 the case against
this plan, §9 the proposed 04 rows and §10 what this note did not do.

- **Labels** (as in 57, 63, 72, 74 and 75):
  - READ: read from the pin's code or docs, or from this repository's code and docs.
  - MEASURED: counted here; the method is given in §0.
  - JUDGED: a design judgement, or analysis done here.
- **Pin paths.**
  - `K/` is the pin kernel's `src/`, and `O/` is `solidcore-ops/src/`.
  - `A/` is the application's `crates/kernel/src/` in the pin's repository (the SolidCraft kernel
    crate that calls ops). `AS/` is the application's `crates/sketch/src/`, `AI/` its
    `crates/io/src/`, and `AD/` its `crates/doc/src/`.
  - The application crates are licensed MIT OR Apache-2.0 (the pin repository's workspace
    `Cargo.toml`, READ), so reading them is within 04's licence rule.
  - Line numbers are at the pin commit of 63.
- **Nothing here was built or run on the pin.** It was read with grep, sed and wc only.

## 0. How the counts were made (MEASURED)

- Lines are `wc -l` per file, tests included. "Non-test" means above the file's first
  `#[cfg(test)]`. `K/teeth/involute.rs` has inline test items at :673, :680 and :1047, so its
  non-test count is a lower bound.
- A **swallow** is a non-test `.ok()`, `unwrap_or*`, `Err(_) =>` or `let _ =`. Each was counted by
  grep, and the ones that matter are listed by line below.
- A **literal** is a float literal of the form `NeM` below 1e-2 in non-test code.
- Unit tests are `#[test]` counts per file or directory.
- "Truth test" means the assertion is a closed form, an algebraic property, an independent oracle
  or a stated invariant. "Pin-output test" means counts, kinds, goldens or layout compared with the
  pin itself.

| Area | Pin files | Lines | Non-test swallows | Literals | Unit tests |
|---|---|---|---|---|---|
| Sketch residuals | `K/eval/constraint.rs` (362), `O/constraint.rs` (53) | 415 | 0 (but see §2.2: one NaN default) | 13 | 2 in `K/eval/tests.rs:2063-2135`, none in the files |
| Sketch arcs | `O/sketch_arc.rs` (156), `K/math.rs:1140-1300` | ~316 | 0 | 12 in the math block | 6 in `O/sketch_arc.rs` |
| Teeth (all of `K/teeth*`) | `teeth.rs` (175) and 13 files under `K/teeth/` | 11,812 in files, 24,715 with `K/teeth/tests/` | 72 (fit 23, shaft_spline 20, outline 11, bspline 4, seat 3, five others 2 or fewer each) | 65 | 130 in `K/teeth/tests/` (~12,900 lines) |
| DXF (pin) | `O/dxf.rs` (8), `O/dxf/{import 20, export 182, export/bounds 129}`, `K/prism/{arc_conversion 1,305, bounds 111, transform 71}` | 1,826 | 0 | 6 | 10 of the 73 in `K/prism/tests.rs` touch conversion |
| DXF (application) | `AI/dxf.rs` (4,172) and `AI/dxf/*` (1,214), `AI/dxf_out.rs` (3,625) and `AI/dxf_out/*` (4,480), `AI/sketch2d.rs` (83) | 13,574 | 20 in `AI/dxf.rs` | — | 113 in `dxf.rs`, 70 in `dxf_out.rs`, 25 in `crates/io/tests/dxf_paths.rs` |
| Sketch solver (application) | `AS/` (`solver.rs` 4,546, `wire_solve.rs` 2,076, `linalg.rs` 335, `sparse.rs` 449, `redundancy.rs` 245, `decompose.rs` 1,103, `loci.rs` 1,393, `construct.rs` 351, `profiles.rs` 3,704, `offset.rs` 475, …) | 51,159 (`find crates/sketch/src -name '*.rs' \| xargs wc -l`; the first draft's 51,908 had no stated method) | not counted | — | not counted |

The teeth files, non-test lines (to the first `#[cfg(test)]`) / swallows / literals:
`teeth.rs` 120/1/2, `bound.rs` 421/0/3, `bspline.rs` 206/1/0 (510 with tests), `fit.rs` 1,244/11/6
(2,240), `involute.rs` 672/0/5 (1,266), `master_spline.rs` 595/2/3, `mesh.rs` 723/2/3, `outline.rs`
1,561/11/12, `pair.rs` 221/0/0, `round_face.rs` 774/2/5, `seat.rs` 355/3/2, `section.rs` 700/0/6,
`shaft_spline.rs` 1,039/20/6, `straight.rs` 1,232/1/12. The whole-file swallow counts (72 above)
include a few test-gated helpers, such as `bspline.rs:209` (MEASURED).

## 1. Shapes common to the three crates, and the rulings

### 1.1 What the pin does on every path (READ)

- **Fixed epsilons decide geometry.** `1e-9` for a unit vector or a coincident point, `1e-12` for a
  circumcentre determinant or a solver denominator, `1e-6` for "square to a radius" and "same
  plane" (§2.2). In teeth, `1e-9 * (1 + r)` closes a join (§3.2). In DXF, `1e-9` mm is the least
  arc tolerance (`K/prism/arc_conversion.rs:184`).
- **Platform transcendental functions.** `f64::tan`, `sin_cos`, `atan2`, `acos` and `sqrt` appear
  in `K/eval/constraint.rs`, `K/teeth/involute.rs:43, :74, :186, :278, :1221` and
  `K/teeth/straight.rs:172`. Teeth makes up for this with its own interval series
  (`K/teeth/bound.rs`: "Nothing here trusts the platform's `sin`, `cos`, `atan` or `hypot`").
- **`Option` where a typed reason exists.** The arc helpers return `None` for four different
  causes. `K/prism/arc_conversion.rs:1152` `bulge_arc` returns `Option<Seg2>`.
- **String errors.** `PathRefusal { piece, reason: String }` (`K/prism/arc_conversion.rs:22`) and
  `IoError::Invalid(String)` (`AI/lib.rs:341`).
- **Samples standing in for proofs.** A 4,096-step scan finds where the teeth fillet meets the
  flank (`K/teeth/involute.rs:558`). The outline holds flanks as point chains (`Piece::Curve`).
  The application's sketch solver differentiates by central differences (`AS/solver.rs:7`).

### 1.2 Rulings for these crates (JUDGED)

- **R1. No fixed epsilon decides a branch.** A branch is decided either by an exact predicate
  (`scx-num/src/predicates.rs`'s orientation and in-circle tests, READ) or by a certified enclosure. The
  resolution (04) is the only length scale, and it is an input.
- **R2. Typed errors with the 04 kinds** (Refused, Unsupported, Exhausted, Cancelled, Defect),
  each with a cause enum. No `String` reasons, no `Option` for a refusal, and no NaN default.
- **R3. Budget and Stop** go on every loop that grows with the input or iterates to convergence:
  the solver, outline certification, the fit, INSERT expansion and the tokenizer over a file.
  Work units are deterministic (04).
- **R4. `scx_num::fmath` only.** No platform `sin`, `cos`, `tan`, `atan`, `acos` or `hypot`, and
  no FMA. Every evaluator is generic over `scx_num::Trig` (READ: `scx-num/src/trig.rs:133`), so
  one body serves `f64`, `Ivl` and the jets.
- **R5. Exact first.** The truth is the exact definition: a closed-form involute, a bulge arc, a
  DXF spline's own control points. A point chain or a fitted B-spline is a view derived on request
  and carries its certified bound. It is never the stored value.
- **R6. Truth over pin.** Where the pin's value is approximate and an exact or better-rounded one
  is correct, the result changes. The difftest records the difference as `better` and gives the
  closed form that decides it (04, 11-27). A `better` label needs an output difference beyond
  rounding that a difftest can show. A form that only tightens an enclosure is not labelled
  `better`; it is justified by the convergence it buys (§3.3).
- **R7. Accuracy is reported only as a certified upper bound.** Where no bound is certified,
  nothing is reported (coordinator ruling J).
- **R8. Counts are work, not refusals.** Caps such as `MAX_TEETH`, `MAX_CURVE_POINTS`,
  `MAX_ENTITIES` and `MAX_BLOCK_DEPTH` become Budget charges (`Exhausted`), not `Refused`.
  Only a geometric impossibility is refused, and it carries the cause that makes it so (04: valid
  input never refused).

### 1.3 Capability ledger (READ the pin's pub items, ops entries and application callers; JUDGED homes)

"Row" is the task in §5 or an existing row. "Not ported" means the capability is a workaround that
the rulings remove, and the reason is given.

| Pin capability | Called from | scx home | Row or replacement |
|---|---|---|---|
| `Dual`, `Num`, `V<T>` (`K/eval/constraint.rs:8-60`) | `AS/wire_solve.rs:797-839` (seeding), `AS/wire_dual.rs` (re-export only) | `scx_sketch::Grad<N>` over the split `scx-num` traits | SK0, SK1 |
| residuals `size`, `unit`, `circumcenter`, `circumradius`, `point_on_line`, `point_on_circle`, `plane_distance`, `plane_angle`, `plane_reversed`, `plane_angle_residual` (`K/eval/constraint.rs:235-310`) | wire solve | `scx_sketch` residuals over `T` | SK1 |
| `weight` (:236) | wire solve | a per-iteration constant of the solve (Q3) | SK1 |
| `O/constraint.rs`: `of`, `point_on_curve`, `circle_points`, `arc_circle_points`, `same_plane`, `plane_normal`, `plane_point` | `AD/project.rs:2166`, wire solve | `scx_sketch`; `same_plane` decided exactly or with the resolution as input | SK1 |
| `O/sketch_arc.rs`: `unit_between`, `left_normal_between`, `tangent_arc_centre`, `bisector_centre`, `is_square_to_radius`, `circumcentre`, `three_point_circle`, `arc_third_point` over `K/math.rs:1140-1300` | UI inference, tools, dimensions | `scx_num` `_2d` helpers, already present (`scx-num/src/math.rs:1089-1290`; `three_point_circle_2d` already exact), reworked in place; `scx-sketch` re-exports | SK2 |
| 2-D solver: LM core (`AS/solver.rs`, `linalg.rs`, `sparse.rs`) | application | `scx_sketch::solve` | SK3a |
| constructive decomposition (`AS/decompose.rs`, `loci.rs`, `construct.rs`) | application | `scx_sketch` | SK3b |
| least motion ("small steps preferred", `pinned` elimination; `AS/solver.rs` module doc) | application | an objective option of `solve` | SK3c |
| sketch profiles: loop finding (`AS/profiles.rs`) | application | `scx_planar` (regions from a sketch's curves) | SK3d |
| sketch offset (`AS/offset.rs`) | application | `scx_planar` offset of a region (01's planar row), not `scx-sketch` | out of 79; recorded for the planar row |
| redundancy and rank (`AS/redundancy.rs`) | application | `scx_sketch` | SK4 |
| `teeth::involute` (`inv`, `External`, `Flank`, `Fillet`, `HubFlank`, bend/held/off) | ops `shaft_spline`, convert, record | `scx_teeth` exact pieces | TE1, TE2 |
| `teeth::bound` (proved series enclosures) | teeth | replaced by `Trig` over `Ivl` once TE0 settles the soundness basis; ported otherwise | TE0, TE1 |
| `teeth::outline` (`Role`, `Piece` incl. `Spline { degree, knots, control }`, `Outline`, `points`, `points_of`, `space_section`) | ops, application | `scx_teeth::Outline`; `Piece::Spline` becomes the `nurbs` view, not a piece | TE3, TE6 |
| `teeth::straight` (straight-sided splines, serrations, hubs, pairs, play) | ops | `scx_teeth` | TE4 |
| `teeth::master_spline`, `teeth::pair`, `teeth::mesh` | ops | `scx_teeth` | TE5 |
| `teeth::section` (`outline_loop`, `cutter_section`, `space_region`, `chamfer_section`, `chamfer_plane`, `tooth_at`) | ops `shaft_spline` | `scx_teeth` (2-D sections; plane frames from `scx-num`) | TE6 |
| `teeth::fit`, `teeth::bspline` | teeth | not ported: FT3 `fit_within` gives certified spans | TE6 |
| `teeth::shaft_spline` (`SplineNumbers`, `plan`, `fit_to_shaft_within`, `module_for_major_radius`, `same_size`, `tool_margin`, `cutter_radius`) | ops `shaft_spline` | `scx_teeth` (planning from numbers) | TE8 |
| `teeth::seat` (`RoundFace`, `SeatFrame`, `seat_frame`, `start_candidates`, `off_cylinder`, `axis_gap`, `chord_gap`, …) | ops `shaft_spline`, `teeth::round_face` | `scx_teeth`; one `SeatFrame` type shared with `scx-bodyq` | TE8 |
| `teeth::round_face` | ops `round_face`, `A/round_face.rs` | `scx_bodyq::round_face` | built (BW11, 74 §34; 01:229) |
| ops `shaft_spline` (864 lines: wrappers over `teeth::seat`, `teeth::section`, `teeth::shaft_spline` plus record conversion) | application | `scx-features` composes the cut and delegates the geometry to `scx-teeth` (01:245 unchanged) | step 8 |
| `K/prism/arc_conversion.rs` (`admit_path`, `path_shapes`, `recognized_path`, `exact_piece`, `arc_degrees_certified`, `encoded_scalar`, writer-side `bulge_arc`, `bulged_edge_points`, `EllipseSupport`) | ops `dxf::export`, `dxf::import` | `scx_planar` | DX3 (needs DX8) |
| `K/prism/{bounds, transform}.rs`; ops `dxf::export::bounds` (`union_bounds`, `supporting_circle`, `ellipse_bounds`, `bulged_bounds`, …) | ops | `scx_planar` exact boxes | DX3 |
| ops `dxf::import`: `scale_point`, `collapsed_coordinate`, `ellipse_support` | application reader | `scx_dxf` (scaling exact or reported; collapse decided exactly) and `scx_planar::EllipseArc2` | DX2, DX6 |
| loop recognition used by conversion (`loop_circle`, `loop_ellipse`, `conic_ellipse`; `profile::{Loop2, Seg2}`) | `arc_conversion.rs` | `scx_planar` (01 assigns loop recognition there) | DX8 |
| application reader `AI/dxf.rs`, `AI/dxf/*`, `AI/sketch2d.rs` (reader `bulge_arc`) | application | `scx_dxf::read` | DX1, DX2 |
| application writer `AI/dxf_out.rs`, `AI/dxf_out/*` | application | `scx_dxf::write` | DX4 |
| DXF insert end-joining and simplify (`crates/engine/src/cmd/sketch_import.rs:478`: `tolerance` default 1e-4 mm, clamp 1e-9..10; Douglas-Peucker `simplify`) | application | `scx_planar` join (gap as input, each join reported) and simplify as an option | DX9 |

## 2. `scx-sketch`

### 2.1 What the pin does (READ)

- **Residuals.** `K/eval/constraint.rs` is forward-mode automatic differentiation:
  - `Dual { v, d: [f64; N] }` with `N = 18` (:9), and a trait `Num` (num, val, sqrt, atan2;
    :21-29) implemented for `f64` and `Dual`;
  - a 3-vector `V<T>`;
  - residual functions generic over `Num`: `size`, `weight` (:235), `unit` (:240), `circumcenter`
    (:246), `circumradius`, `point_on_line` (:259), `point_on_circle` (:269), `plane_distance`
    (:278), `plane_angle` (:283), `plane_reversed` (:289), `plane_angle_residual` (:296), and the
    operand helpers `circle_points`, `arc_circle_points`, `same_plane`, `plane_normal` and
    `plane_point`.
- **Ops wrapper.** `O/constraint.rs` re-exports these and adds `point_on_curve`.
- **Sketch arcs.** `O/sketch_arc.rs` wraps the 2-D arc helpers in `K/math.rs:1140-1300`:
  `unit_2d`, `unit_between_2d`, `left_normal_between_2d`, `tangent_arc_centre_2d` (:1163),
  `bisector_centre_2d` (:1187), `is_square_to_radius_2d` (:1196), `circumcentre_2d` (:1203),
  `three_point_circle_2d` (:1224) and `arc_third_point_2d` (:1257).
- **The solver is not in the pin.** The 2-D sketch solver is application code:
  - `AS/solver.rs` (4,546 lines) is Levenberg-Marquardt on a dense or sparse Jacobian from
    **central differences** (`AS/solver.rs:7`). It uses `MAX_ITERS` 500 (:39),
    `MAX_COMPONENT_VARS` 4,000 (:48), `TOL` 1e-9 (:50), `ACCEPT` 1e-6 (:52), `SLIDE_WEIGHT` 0.01
    (:68) and `MIRROR_AXIS_WEIGHT` 1e8 (:71). It splits components by union-find, eliminates
    constructively, and returns `SolveStatus::Failed` with the geometry unchanged.
  - `AS/wire_solve.rs` (2,076) is the 3-D wire solve, the user of the duals. It uses `TOL` 1e-10
    (:32), `MAX_ITERS` 200 (:36), `MAX_WIRE_VARS` 1,500 (:38), `WORK_BUDGET` 4e9 multiply-adds
    (:45), `MAX_STEP` 0.05 (:49), `MEET` 1e-9 (:57) and `ARC_TOL` 1e-3 (:59).
- **Callers.** `A/services.rs:20, 21, 34, 35` re-export `solidcore_ops::{constraint, dxf,
  shaft_spline, sketch_arc}`. Then:
  - `sketch_arc` is called from the UI's inference, tools and sketch dimensions;
  - `constraint` from `AD/project.rs:2166` (`same_plane`), `AS/wire_dual.rs:3, 6` and
    `AS/wire_solve.rs:29`.
- **The lesson** (#10608, recorded at the pin's numeric-difference sites): central differences
  lose digits at large coordinates. Duals give the derivative to rounding at any offset.

### 2.2 Idiom hazards (READ)

| Where | What | Class |
|---|---|---|
| `K/eval/constraint.rs:58-60` | `Dual::var(v, i)` silently gives no derivative for `i >= N` | failing default |
| `:136` | `sqrt` derivative set to 0 below `1e-150` | tolerance fallback (a wrong derivative, not a refusal) |
| `:142` | `atan2` derivative dropped when `r2 <= 1e-300` | tolerance fallback |
| `:236` | `weight(l) = T::num(l.val().max(1e-9))` drops the derivative of the weight and floors it | silent approximation (JUDGED: a Gauss-Newton scaling, but undocumented as such) |
| `:242`, `:262` | `unit` and `point_on_line` floor the length at `1e-12`; `point_on_line`'s `(p-a)×d / max(|d|, 1e-12)` (:259-264) has no limit as `b → a` (it depends on the direction of approach) | tolerance fallback; no limit exists |
| `:246` onward | `circumcenter`, `circumradius` unguarded: collinear points give inf/NaN, and `point_on_circle`'s doc says "collinear circle points yield nonfinite residuals, which the caller's solver rejects" | NaN residual path |
| `:291` | `plane_reversed` (f64 only, not generic; :288-292) with `-1e-9 * max(len, 1)` | fixed epsilon decides a sign |
| `:310` | `plane_angle_residual` switches formula at `pi/2 - 1e-9` and returns a `Vec<T>` whose length depends on the branch | fixed epsilon; shape changes with value |
| `:341-350` | `same_plane` with a `1e-6` mm height | fixed epsilon |
| `O/constraint.rs:22` | `point_on_curve` returns `vec![T::num(f64::NAN)]` for malformed operands | failing default (NaN residual) |
| `K/math.rs:1143, :1170, :1177, :1233, :1269` | `1e-9` decides coincidence, a chord along the tangent, a radius and a sweep | fixed epsilon; `Option` for 4 causes |
| `K/math.rs:1197` | `is_square_to_radius_2d` with `1e-6` on a dot product | fixed epsilon |
| `K/math.rs:1209` | `circumcentre_2d` refuses `|d| < 1e-12` (scale-dependent: the determinant is an area) | fixed epsilon on a quantity with units |
| `K/math.rs:1237` | `asin` of a clamped ratio | silent clamp |
| `AS/solver.rs:68, :71` | `SLIDE_WEIGHT` 0.01, `MIRROR_AXIS_WEIGHT` 1e8: penalty weights in place of exact elimination | magic weights |
| `AS/solver.rs:7` | central differences | sample standing in for a derivative |

- **Already ported here.** `scx-num/src/math.rs:1089-1290` already holds `unit_2d` …
  `arc_third_point_2d`. They are checked by `scx-difftest/tests/diff/t_math.rs` (READ).
  - `three_point_circle_2d` is already exact: expansions, one rounding, sweep
    `2 atan2(|a×b|, -(a·b))`, no `asin`. It is recorded as `pin_defects::three_point_circle_2d`
    in `scx-difftest`.
  - The other helpers keep the pin's `1e-9`/`1e-12`/`1e-6`, so those hazards are in this
    repository now.
  - `crates/scx-algo/tests/xplat_pin.rs` calls `circumcentre_2d` and `three_point_circle_2d`.
    `scx-algo` cannot dev-depend on a crate above it, so the helpers cannot leave `scx-num`.

### 2.3 Truths and tests (READ)

- `K/eval/tests.rs:2063`, attachment residuals: values in closed form, and the derivative entries
  (`d[2] = 1`, `d[1] = -1`) exact. This is a truth test.
- `K/eval/tests.rs:2094`, plane measures: `atan2(3, 4)` and its derivative `4/25`, the
  circle-points identity `(x-1)² + (y-2)² = 25`. Truth.
- `O/sketch_arc.rs`, 6 tests: unit circle centre and radius, sweeps of `1.5 pi` and `pi/2`. These
  are closed forms, checked within a `1e-9` "near". Truth, with a loose bar.
- `same_plane`'s two asserts in `K/eval/tests.rs` test the `1e-6` threshold itself. Pin-output.

### 2.4 Perf traps (READ, JUDGED)

- Central differences cost `2n` residual evaluations per Jacobian. A forward dual of width `N`
  costs one evaluation of `N`-wide arithmetic per `N` columns (JUDGED). The pin's fixed `N = 18`
  is enough for one constraint's local variables. A whole sketch's Jacobian is assembled by
  seeding each constraint's own variables, which is what `AS/wire_solve.rs:797-839` does (READ;
  `AS/wire_dual.rs` only re-exports the kernel `Dual`).
- Dense LM is `O(n³)` up to 4,000 variables per component (`AS/solver.rs:48`). The sparse path
  exists in `AS/sparse.rs`. A port keeps both and chooses by fill (JUDGED).

### 2.5 What is already here (READ)

- `scx_num::Ring` (lift for `f64` and `Ivl`), `Point2<T>`/`Vec2<T>`/`Point3<T>`/`Vec3<T>` generic
  (`UnitVec2` and `UnitVec3` are not), and `fmath`.
- `Trig` over `f64`, `Ivl` and `Jet2` only. **`Trig: Ranged`**, and `Ranged` requires `ends`, `clip`,
  `join`, `undefined`, `gap` and `sqr`. Those mean nothing for a forward dual, so `Grad` cannot
  implement `Trig` until the two are split (SK0). `Trig` itself has only `sin_cos`, `sinh_cosh`,
  `sqrt` and `atan2`.
- `scx_num::jet`: fixed-order jets in one or two variables. There is **no `n`-variable gradient
  dual**.
- `scx_algo::LocalSolveNd<const N>` (closure solver with a `jacobian`), the global solve and
  Krawczyk.
- `scx_planar`: exact orientation, `Segment`, `Region`, tangents (`tangent_segment_circle`,
  `tangent_circles`).

### 2.6 Proposed shape (JUDGED)

```rust
// scx-sketch
/// Forward gradient over N seeded variables. `Elem` is the transcendental half of today's
/// `Trig`, split from `Ranged` by SK0 (name to be settled there).
pub struct Grad<const N: usize> { pub v: f64, pub d: [f64; N] }
impl<const N: usize> Elem for Grad<N> { /* fmath values, exact derivative rules */ }

/// Residuals written once over T: f64 for values, Grad for Jacobians, Ivl for certificates.
pub fn point_on_line<T: Elem>(p: Point3<T>, a: Point3<T>, b: Point3<T>)
    -> Result<[T; 3], Degenerate>;
pub fn plane_angle<T: Elem>(start: Point3<T>, end: Point3<T>, n: Vec3<T>) -> Angle<T>; // n unit by contract

/// Arc arithmetic with typed causes decided by exact predicates (in scx-num, beside the
/// existing `_2d` helpers; re-exported by scx-sketch).
pub fn tangent_arc(from: Point2, dir: UnitVec2, through: Point2) -> Result<Circle2, ArcRefusal>;
pub fn three_point_arc(a: Point2, b: Point2, c: Point2) -> Result<Arc2, ArcRefusal>;
pub enum ArcRefusal { Coincident, Collinear, ChordAlongTangent, SweepNotProper }

/// The solve (only if Q1 takes it): exact Jacobians, Budget and Stop, deterministic order.
pub fn solve(system: &System, start: &Values, budget: &mut Budget, stop: &Stop)
    -> Result<Solved, SolveError>;
pub struct Solved { pub values: Values, pub residual: f64, pub rank: Rank }
pub enum SolveError { Exhausted { best: Values, residual: f64 }, Cancelled,
                      Inconsistent { residual: f64, rows: Vec<RowId> } }
```

- **Residual degeneracy without floors.**
  - `point_on_line` with `a == b` has no limit: the unnormalised cross product vanishes for every
    `p`, and the normalised one depends on the direction of approach. It is `Degenerate`, decided
    exactly (`a == b`). Below that the residual is evaluated as is, and conditioning is recorded
    only as a certified bound (R7).
  - `circumcenter`/`circumradius` with collinear points (`orient` of the three is 0, exactly) are
    `Degenerate`, not inf or NaN.
  - `sqrt` and `atan2` at 0 take the one-sided limit only where it exists. Otherwise the residual
    reports `Degenerate`, and the solver drops the row for that step with a record (JUDGED).
- **`weight`** becomes an explicit per-iteration constant: frozen at the step's start, so it has
  no derivative by construction (the Jacobian is consistent), and documented as such (Q3).
- **Arc decisions.**
  - "Coincident" is `from == through` exactly, and "collinear" is `orient2d == 0` exactly.
  - Below that, a valid but ill-conditioned arc is returned with its conditioning recorded
    (04: valid input never refused, a lost accuracy recorded).
  - The `asin` clamp goes away: the half-sweep is `atan2(half-chord, sagitta-side)`, which is
    total.
- **The `_2d` helpers stay in `scx-num`** and are reworked there to these signatures. The reason is
  that `scx-algo`'s xplat test calls them and cannot reach a crate above it. `scx-sketch`
  re-exports them.
  - The rework builds on the already exact `three_point_circle_2d`.
  - The difftest keeps the pin comparison. A refusal-band difference is recorded `better` only
    where the exact predicate decides a case that the pin's epsilon got wrong (§6, SK2).

## 3. `scx-teeth`

### 3.1 What the pin does (READ)

- **Scope** (module doc, `K/teeth.rs`): "Splined shafts and the hubs that fit them, from plain
  numbers."
  - Involute external teeth are generated by a rack with a round tip, which gives an involute
    flank, a trochoid root fillet and undercut. The internal (hub) space is broached.
  - Straight-sided splines and serrations are exact lines and arcs (`straight.rs`).
  - Master splines (`master_spline.rs`) make one tooth different so a hub goes on one way only.
  - **No spur or helical gear as such.** 01's "gear and spline" overstates the pin (Q4).
- **The flank and fillet are exact closed forms** in `K/teeth/involute.rs`:
  - `inv(a) = tan a - a` (:42).
  - `Flank::point(v)` (:184): parameterised by rack height `v`,
    `phi = (s/2 - v/(sin a cos a))/r`, `P = R(phi)·(r + v, v cot a)`.
  - `Fillet::point(phi)` (:274) is the trochoid traced by the rack tip's round,
    `P = R(phi)·(r + v_c·lam, -w·lam)` with `w = r·phi - u_c` and `lam = 1 + rho/len`.
  - `HubFlank::point(roll)` (:932) is the involute by unwound length,
    `rho = sqrt(rb² + L²)`, `psi = c - L/rb + atan(L/rb)`.
  - Each has `bend()`, interval enclosures of `P'` and `P''` over a parameter range (:201, :465,
    :948). `held()`/`off()` (:221, :229) bound how far a platform-computed point is from the true
    one, using `bound.rs`'s own rounded series.
- **The approximations are all in representation and search**, not in the curves (JUDGED from
  the above):
  1. **The output is samples.** `Piece::Curve { points }` (`outline.rs:59`; the enum starts at
     `:31` and also has `Spline { degree, knots, control }`) holds a flank as a
     point chain whose chords are certified within the tolerance (`outline::sampled`,
     `outline.rs:894`, starting from 8 pieces and halving). `MAX_CURVE_POINTS` is 50,000 and
     `MAX_OUTLINE_POINTS` 8e6.
  2. **B-splines are fitted.** `fit.rs` (2,240 lines) turns the point chains into B-splines,
     greedily by least squares, sampling the source at `tol/40`. `bspline.rs` (510) is its own
     B-spline evaluator.
  3. **The join is found by scanning.** Where the fillet meets the flank is found by 4,096 steps,
     then 200 bisections, then a `1e-9·(1 + r)` closure check (`involute.rs:558-588`).
  4. **The arc count is proved by a loop**: `ARC_ROUNDS` 64 rounds of sag bounds
     (`outline.rs:291, :324`).
- **Planning and the seat** (corrected after review).
  - `shaft_spline.rs` plans a spline from `SplineNumbers` into a `SplinePlan` and refuses with
    `PlanRefusal` naming the quantity. Its module doc says the planning half "knows numbers and
    outlines, not a body, a command or a cut".
  - `seat.rs` (355): "A round face is plain numbers ([`RoundFace`])". It holds seat frames, start
    candidates and axis and chord gaps from numbers.
  - `round_face.rs` (774) reads no body either: "The body itself is not read here. A caller that
    holds it (`solidcore-ops`) answers probes". It is **already ported** as
    `crates/scx-bodyq/src/round_face.rs` (BW11, 74 §34; 01:229), with its own `SeatFrame`.
  - None of the three reads a body, so all of them can sit low. `seat` and `shaft_spline` planning
    stay in `scx-teeth`, where their geometry is computed (01:209 unchanged; coordinator ruling K).
  - Ops `O/shaft_spline.rs` is a wrapper: each entry converts records and calls
    `kernel::seat::…`, `kernel::section::…` or the planner (e.g. :159, :182, :216). It is what 01
    sends to `scx-features` (01:245), and it computes nothing itself.
  - `section.rs` turns outlines into profile segments for sweeps, with Bézier pieces whose degree
    is lowered within the tolerance. `mesh::gap` measures how close two placed parts come (point
    to chord), and `Pair::through_a_cycle` checks the fit.
- **Errors.** `SolidError::Failed` carries `TeethFailure`, which is either
  `OutOfRange { what: &'static str, … }` or `Invalid(Why::…)` with named causes (`CurveTooFine`,
  `OutlineNotFinite`, `PiecesDoNotJoin`, `CrossingCheckTooIntricate`, …; `outline.rs:143, :700,
  :902, :1024`). The errors are typed, but `what` is a string.
- **Callers.**
  - Ops `O/shaft_spline.rs` (864 lines), `solidcore-convert/src/shaft_spline.rs` (737),
    `solidcore-record/src/shaft_spline.rs` (1,036).
  - The application, through `A/services.rs` (`shaft_spline`) and `A/round_face.rs`; then
    `AD/{shaft_spline, eval_shaft_spline, walk, document}.rs` and the engine's
    `schema/shaft_spline.rs` and `cmd/shaft_spline.rs`.
  - 01 sends ops `shaft_spline` to `scx-features` (01:245), and the kernel `teeth` module, planning
    and seat included, to `scx-teeth` (01:209).

### 3.2 Idiom hazards (READ)

| Where | What | Class |
|---|---|---|
| `K/teeth/involute.rs:42-43` | `inv(a) = a.tan() - a`. In f64 this loses relative accuracy of `inv` only: `base()` holds `a` in [1°, 50°], and `inv` is summed only with `s/(2r) = O(pi/z)` (`half_angle` :544, `half_at_base` :1017). The absolute error, about eps·a, is absorbed and no output moves beyond rounding. Over `Ivl` the dependency between `tan a` and `a` widens the enclosure to O(w), not O(a²w) | loose enclosure near the base circle (not an f64 precision defect; corrected after review) |
| `involute.rs:91-98, :932-935` | `roll - roll.atan()`, `roll/rb - atan(roll/rb)`: the same; f64 results are added to `half_at_base`, and the interval form widens near the cusp | loose enclosure |
| `teeth.rs:165-172`; `base()` | `MAX_TEETH` 2,000, `MAX_CURVE_POINTS` 50,000, `MAX_OUTLINE_POINTS` 8e6 as refusals; pressure angle held to [1°, 50°] | work caps as refusals (R8); a domain needing a geometric argument |
| `involute.rs:43, :74, :186, :278, :1221`; `straight.rs:172` | platform `tan`, `sin_cos`, `acos` | not cross-platform (R4) |
| `involute.rs:558-588` | join by a 4,096-step scan: a double crossing inside one step is missed; then 200 bisections; then `1e-9·(1 + r)` | sample standing in for a proof; fixed epsilon |
| `fit.rs:555, :1150, :1183` | `unwrap_or(f64::NAN)` on knot and solution reads | failing default |
| `fit.rs:560, :1269` | `unwrap_or(0.0)` on values and matrix entries | failing default |
| `fit.rs:631`; `:2004, :2029` | `Err(_) => (NOTHING, NOTHING)`; `Err(_) => Err(f64::INFINITY)` | swallowed error |
| `fit.rs:1286-1299` | banded LU through the SMLib `RealMatrix` setters, every status swallowed by `.ok()?` | setters; out-params; swallows |
| `fit.rs:528` | `range_typed(…).unwrap_or((0.0, 1.0))` | failing default |
| `outline.rs:188, :799` | `unwrap_or([NAN, NAN])` for a point | failing default |
| `outline.rs:1321-1322` | knot ends `unwrap_or(0.0)`/`(1.0)` | failing default |
| `bspline.rs:361, :380` | `unwrap_or(INFINITY)`; `unwrap_or([Ivl::whole(); 2])` | failing default (the second is sound but hides a cause) |
| `seat.rs:123, :258`; `round_face.rs:389, :640` | frame and inverse statuses dropped by `.ok()` | swallow |
| `shaft_spline.rs:494-514, :569, :603-604, :639, :921` | standard values as `Option::unwrap_or` (30° pressure angle, addendum 0.5, dedendum 0.85, tip radius 0.4, flank 90°, …) | defaults hidden in a parser (JUDGED: standard values are right, but should be a named constructor) |
| `shaft_spline.rs:699-730` | the same defaults repeated as literals | duplicated default |
| `TeethFailure::OutOfRange { what: &'static str }` | quantity named by a string | stringly cause |
| `involute.rs:573`; `outline.rs:675` | `for _ in 0..200`, `for _ in 0..80` | fixed iteration caps outside any budget |

### 3.3 Involute closed forms against the pin (READ, JUDGED)

| Quantity | Closed form | Pin | Verdict |
|---|---|---|---|
| Involute of the base circle | `x = rb(cos t + t sin t)`, `y = rb(sin t - t cos t)`; polar `r = rb/cos a`, `theta = inv a` | exact, by rack height (`Flank`) or unwound length (`HubFlank`) | keep the parameterisations (they suit the rack and the hub); evaluate with `fmath` over `Trig` |
| `inv a = tan a - a` | `a³/3 + 2a⁵/15 + 17a⁷/315 + 62a⁹/2835 + …`. The coefficients are positive, so a truncation needs a written tail bound (from the Bernoulli form, valid for \|a\| < pi/2) | `tan a - a` | **f64: keep** `fmath` `tan a - a` (no output difference beyond rounding). **Generic `T`: change**: below a cut-off the series with its tail bound added to the enclosure, for tight `Ivl`/jet enclosures. Over `Ivl` the branch is chosen from `ends()`; both branches are sound, so the choice affects only tightness. No `better` label (R6) |
| `L/rb - atan(L/rb)` | `u³/3 - u⁵/5 + u⁷/7 - …` with `u = L/rb`: alternating for \|u\| < 1, so the first omitted term bounds the truncation | direct | as for `inv`: f64 keeps the direct form; the generic evaluator uses the series near the cusp |
| Trochoid root fillet | the rack tip round's envelope (above) | exact | keep |
| Fillet-flank join, undercut | a root of `fillet(phi) - flank(v) = 0` in `(phi, v)`. The first draft's `g(phi) = angle(F(phi)) - half(\|F(phi)\|)` is undefined below the base circle, because `half_angle` is `None` there (:544), and that is exactly where undercut fillets run | scan of 4,096 steps, 200 bisections, `1e-9·(1+r)` check (:558-588) | **change**: 2×2 Krawczyk over `Ivl` boxes in `(phi, v)`, where both curves are defined; `NoJoin` only when every box is excluded |
| Base, pitch, tip, root radii; tooth thickness `s = m(pi/2 + 2x tan a)` | closed forms | closed forms (`involute.rs:686-781`) | keep; truths for TE1 |
| The flank as a curve | transcendental: no exact rational form exists | point chain, or a fitted B-spline | **change**: the exact `CurveFn<2>` is the piece; points and NURBS are views with bounds (R5) |

### 3.4 Truths and tests (READ, JUDGED)

- 130 `#[test]`s in `K/teeth/tests/` (MEASURED). Files: `basics` (1,757 lines), `fit` (2,717),
  `hostile` (2,698), `involute` (1,563) and others.
- **Truths available** (textbook gear geometry; JUDGED):
  - base radius `m z cos a / 2`;
  - tooth thickness at any radius from `inv`;
  - the undercut limit `z_min = 2(h - x)/sin²a` for a sharp rack of addendum coefficient `h`;
  - the flank's normal passes tangent to the base circle (the involute's defining property);
  - the trochoid is the rack tip's path;
  - the outline is invariant under rotation by `2pi/z`;
  - the hub and the shaft clear by the stated form clearance.
- **Pin-output tests to expect** (JUDGED, to be sorted in TE1 and TE6): point counts of
  `Piece::Curve`, B-spline knot counts from `fit`, and the work counters `FAILED_SOLVES` and
  `VISITED` (`fit.rs:1245-1257`, `bspline.rs:205-220`). These assert the representation, which
  R5 replaces.
- `hostile` asserts refusals of bad numbers. Its cases port as typed refusals, by cause.

### 3.5 Perf traps (READ, JUDGED)

- A tooth outline as point chains can reach 8e6 points (`MAX_OUTLINE_POINTS`). Exact pieces are
  about six per tooth flank side (flank, fillet, tip arc, root arc; JUDGED). Every downstream
  consumer (section, mesh gap, sweep) then works on pieces, not points.
- `fit.rs` samples at `tol/40` and refits greedily. FT3's `fit_within` certifies each span from
  the source's jets instead (READ: 05's FT3 row, "every span certified").
- The join costs 4,096 + 200 evaluations per tooth form. A 2×2 Krawczyk is expected to take tens
  of interval evaluations once the enclosures are tight near the base circle (JUDGED; this is what
  the series forms in §3.3 buy). TE2 measures the count against the pin's before going ready.
- `mesh::gap` on point chains is point-to-chord. On exact pieces it is a certified curve distance
  (Bézier-hull or Krawczyk), whose cost is set by the aim rather than by the chain length.

### 3.6 What is already here (READ)

- `scx_nurbs::fit::fit_within` on any `CurveFn<D>` (FT3, built 11-28): `eval<T: Trig>`,
  `domain`, `breaks`. A teeth piece implements `CurveFn<2>` and gets a certified NURBS at any aim
  for free. FT1's `deviation` and FT2's interpolation are built too.
- `scx_num::Trig` over `f64`, `Ivl` and `Jet2`. It can replace `bound.rs` (421 lines) and the
  hand-written `bend`/`held`/`off` enclosures (the jet of the generic evaluator over `Ivl` is the
  enclosure) **only once TE0 settles the soundness basis**:
  - `bound.rs` encloses `sin`, `cos` and `atan` by its own rounded series, which is proved.
  - `scx-num/src/trig.rs` says `Ivl` soundness "rests on fmath's accuracy, which is measured, not
    proved".
  - Research 70 records proofs of `fmath`'s correct rounding.

  Either the `trig.rs` sentence is stale, or the replacement would weaken the fillet-separation
  proof.
- `scx_bodyq::round_face` (BW11), with its `SeatFrame`: the pin's `teeth::round_face`, already
  here.
- There is no procedural 2-D curve in `scx-planar`: `Region` and `Segment` take lines, arcs and
  circles, and `Curve2` takes lines, conics and Béziers. 77 plans `scx-surface` `Procedural` with a
  NURBS net. So exactness ends at `scx-teeth`'s 2-D pieces, and bodies take the `nurbs` view with
  its certified bound until `scx-planar` accepts a procedural curve.
- `scx_algo` Krawczyk, for the join. `scx_planar::Segment` (lines, arcs, circles) for the
  straight-sided teeth and the arcs of involute teeth.

### 3.7 Proposed shape (JUDGED)

```rust
// scx-teeth (depends on scx-planar, scx-nurbs, scx-algo, scx-num)
pub struct InvoluteRack { pub module: Length, pub teeth: u32, pub pressure_angle: Angle,
    pub addendum: f64, pub dedendum: f64, pub shift: f64, pub tip_round: f64, pub thinning: Length }
impl InvoluteRack { pub fn standard(module: Length, teeth: u32) -> Self; } // the named defaults

pub enum Piece { Segment(Segment), Flank(Flank), Fillet(Fillet), HubFlank(HubFlank) }
impl CurveFn<2> for Flank { /* exact, fmath, generic over Trig */ }   // and Fillet, HubFlank

pub struct Outline { pub tooth: Vec<Piece>, pub teeth: u32 }          // repeated by exact rotation
pub fn external(r: &InvoluteRack, budget: &mut Budget, stop: &Stop) -> Result<Outline, TeethError>;
pub fn hub(r: &InvoluteRack, fit: &HubFit, budget: &mut Budget, stop: &Stop)
    -> Result<Outline, TeethError>;

/// Views, each with its bound.
pub fn points(o: &Outline, aim: Length, budget: &mut Budget, stop: &Stop) -> Result<Chain, TeethError>;
pub fn nurbs(o: &Outline, aim: &FitAim, budget: &mut Budget, stop: &Stop)
    -> Result<Vec<Fitted<2>>, TeethError>;

pub enum TeethError { Refused(TeethRefusal), Exhausted, Cancelled, Defect(&'static str) }
pub enum TeethRefusal { OutOfRange { what: Quantity, value: f64, low: f64, high: f64 },
    NoJoin, FilletsCross, PiecesDoNotJoin }   // geometric causes only; counts go on the Budget (R8)

// Planning and the seat, from numbers (TE8)
pub fn plan(n: &SplineNumbers) -> Result<SplinePlan, TeethError>;
pub fn seat_frame(face: &RoundFace, pick: Point3, start: Option<Point3>) -> Result<SeatFrame, TeethError>;
```

- **Nothing moves to `scx-features`** (Q5, corrected after review).
  - `round_face.rs` is already in `scx-bodyq`.
  - `seat.rs` and `shaft_spline.rs`'s planning stay in `scx-teeth` (TE8).
  - **One `SeatFrame`.** `scx-bodyq` already defines one. TE8 moves it down to `scx-teeth` and
    `scx-bodyq` imports it. The edge `scx-bodyq → scx-teeth` is legal, because `scx-teeth` sits
    after `scx-planar` and before `scx-bodyq` in layers.txt. This keeps one type, not two.
- **Not ported.** `bspline.rs` and `fit.rs`: `scx-nurbs` replaces them. `bound.rs`: `Trig` over
  `Ivl` replaces it once TE0 is settled; otherwise it is ported as the proof source for `Ivl` trig.
- **What remains to port** is about 7,200 non-test lines: involute (672, a lower bound), outline
  1,561, straight 1,232, section 700, mesh 723, master_spline 595, pair 221, teeth.rs 120, seat
  355 and shaft_spline 1,039 (MEASURED from §0's table; JUDGED to shrink once pieces are exact).
- **Where exactness ends.** The pieces are exact in 2-D. Bodies take the `nurbs` view with its
  certified bound (77) until a procedural 2-D curve is accepted by `scx-planar`.

## 4. `scx-dxf`

### 4.1 What the pin does (READ)

- **The pin has no DXF parser.** `O/dxf.rs` and `O/dxf/` (339 lines) wrap
  `K/prism/arc_conversion.rs` (1,305). Its module doc: "Bounded conversion of borrowed planar paths
  to lines, circles, arcs in degrees, ellipses, splines and polylines with bulged edges, certified
  against a caller's scalar encoding … Moved from SolidCraft's DXF writer and reader without
  changing arithmetic."
  - `admit_path` (:182), `path_shapes` (:216), `recognized_path` (:256), `exact_piece` (:327),
    `bulge_arc` (:1152, writer side: refuses `|b| > 1`, used at :836, :1221 and `AI/dxf_out.rs:429`),
    `bulged_edge_points` (:1211), `arc_fields_finite` (:1250);
    `MAX_PATH_ITEMS` 200,000 (:152).
  - `arc_degrees_certified` (:441) and `gamma_lower` (:870) carry a rounding certificate for arcs
    written in degrees. `encoded_scalar` (:598) checks that a value survives the file's decimal
    encoding.
  - 01 assigns arc conversion to `scx-planar` (01, `prism` row).
  - It imports `profile::{Loop2, Seg2, MAX_BEZIER_DEGREE}` and `recognition::{conic_ellipse,
    loop_circle, loop_ellipse, …}`. 01 assigns loop recognition to `scx-planar` too, but none is
    ported yet (DX8).
- **The reader and writer are application code**, hand-written with no DXF crate.
  - Reader `AI/dxf.rs` (4,172) and `AI/dxf/{source_import, text_entity, text_value}`:
    - ASCII only; binary is refused (:32-33), and DWG is detected and refused (:35-37).
    - Entities: LINE, CIRCLE, ARC, LWPOLYLINE, POLYLINE/VERTEX, POINT, ELLIPSE, SPLINE, TEXT and
      MTEXT. INSERT is expanded, nesting included (`MAX_BLOCK_DEPTH` 16, :1436;
      `MAX_WORK = 4·MAX_ENTITIES`, :1442). Paper space is skipped.
    - The OCS: a non-default extrusion is "admitted as neutral … but projection refused"
      (test :2430).
    - Units: `$INSUNITS` read by `units_scale` (:69).
    - Elevation (group 30) and thickness (39) are refused (tests :2430, :2855).
    - Group values are taken as UTF-8 strings. Files before R2007 are code-page encoded
      (`$DWGCODEPAGE`), and there is no decoding.
  - Writer `AI/dxf_out.rs` (3,625) and `AI/dxf_out/*`: R12-style lines, circles, arcs and points,
    with free-form curves as polylines. The flat pattern adds ELLIPSE and SPLINE. Profiles are
    documented in the pin's `docs/formats/dxf-profiles.md`.
  - `AI/sketch2d.rs`: `MAX_DRAWING_BYTES` 64 MiB (:61), `MAX_ENTITIES` 1e6 (:59), and the reader's
    `bulge_arc` (:65). It handles any bulge, makes a line for `|b| < 1e-12`, and returns `None` for a
    chord under `1e-12`. This is a different function from the writer's in `arc_conversion.rs`.
  - Inserting a drawing into a sketch (`crates/engine/src/cmd/sketch_import.rs:478`) joins ends
    within `tolerance` (default 1e-4 mm, clamped to 1e-9..10). It can also simplify line runs by
    Douglas-Peucker. Real files rarely close exactly, and `Region::new` decides closure on the
    exact points.
- **Callers.** `A/services.rs` re-exports `dxf`. The sheet-metal flat pattern export has 4 kernel
  cases (`cov-export-dxf-*.json`).

### 4.2 Idiom hazards (READ)

| Where | What | Class |
|---|---|---|
| `AI/dxf.rs:69-78` | `units_scale`: codes 1 → 25.4, 2 → 304.8, 5 → 10, 6 → 1000; everything else → 1.0 = mm. Code 4 (mm) is correctly 1.0. **0, unknown and the other codes (3 miles, 7 km, 8 µin, 9 mil, 10 yd, 13 µm, 14 dm, …) silently become mm** | failing default (silent unit change) |
| `AI/dxf.rs:72` | the parse failure of the units value dropped by `.ok()` into the default | swallow |
| `AI/dxf.rs:187, :197` | absent paper-space flag taken as 0; absent layer as `"0"` | DXF's own defaults (JUDGED: correct per the format, keep as named defaults) |
| `AI/dxf.rs:826` | group defaults `(230, 1.0)` etc. | format defaults (keep, named) |
| `AI/lib.rs:341` | `IoError::Invalid(String)`; 123 `Invalid(` sites in `AI/dxf.rs` (MEASURED) | String errors |
| `K/prism/arc_conversion.rs:22-27` | `PathRefusal { piece, reason: String }` | String error |
| `K/prism/arc_conversion.rs:184` | arc tolerance must be at least `1e-9` mm | fixed floor (JUDGED: should be the resolution) |
| `K/prism/arc_conversion.rs:1152` | `bulge_arc -> Option<Seg2>` | `Option` for a refusal |
| `AI/dxf.rs:32-37` | binary DXF refused | valid input refused (04: never refused) |
| `AI/dxf.rs` test :2430 | a non-default extrusion (OCS) refused for projection | valid input refused for `(0,0,-1)`, which is an exact mirror (JUDGED) |
| `AI/dxf.rs` tests :2430, :2855 | elevation (30) and thickness (39) refused | valid input refused |
| `AI/sketch2d.rs:65` | `|b| < 1e-12` taken as a line; chord `< 1e-12` gives `None` | fixed epsilon; `Option` for a refusal |
| reader | names and text taken as UTF-8; no `$DWGCODEPAGE` | valid pre-R2007 files refused or names corrupted |
| `crates/engine/src/cmd/sketch_import.rs:478` | end-joining with a fixed default tolerance, in the application | a library mechanism held by the application |
| reader | each group pair held as `(i32, String)` | allocation per group (perf, §4.4) |

### 4.3 Truths and tests (READ, JUDGED)

- `K/prism/tests.rs:2666-3010`: about ten conversion tests (degree phase errors, quadrants and
  wraparound, encoding round trip, a translated conic keeping its rational form, a bulge's
  cardinal extremum). These are truths: properties and closed forms.
- `AI/dxf.rs` has 113 tests, `AI/dxf_out.rs` 70, and `crates/io/tests/dxf_paths.rs` 25
  (MEASURED). Most assert parse outcomes on hand-written snippets. They are mixed truth (a
  LWPOLYLINE bulge of 1 is a half circle) and pin-output (refusal messages, layout of the written
  file).
- The 4 sheet-metal DXF kernel cases compare written files: pin-output.
- **Truths for a DXF crate** (JUDGED): `read(write(p)) = p` on exact pieces whose scalars the
  encoding carries; a bulge `b` is a sweep of `4·atan(b)`; an INSERT of scale `s` and rotation `r`
  maps lengths by `s`; units convert by the spec's table; OCS `(0,0,-1)` mirrors x.

### 4.4 Perf traps (READ, JUDGED)

- A `(i32, String)` per group pair allocates once per line of a 64 MiB file. Zero-copy `&str`
  tokens over the input buffer avoid it (JUDGED).
- INSERT expansion grows with the product of the nesting (16 levels). The pin caps total work at
  `4·MAX_ENTITIES`. Here that work goes on the Budget, and a block is expanded lazily as a
  transform plus a reference where the caller allows (JUDGED).

### 4.5 What is already here (READ)

- `scx_planar::Segment` (line, arc, circle), `Curve2` (line and conic arcs as rational quadratic
  Béziers) and `Region::new` (validated, oriented loops).
- `scx_nurbs::NurbsCurve<2>` with checked constructors, and FT2 interpolation (for SPLINE fit
  points).
- `scx-p21`, a format reader with typed errors: the pattern to copy. 01:1288 states a fuzz rule
  for readers, but the repository has no fuzz harness, and layers.txt's `[external]` list is
  empty. DX1 uses `proptest` property tests instead (a popular dev-dependency).
- **Missing** (each a new row):
  - an elliptical arc type: no `EllipseArc2` in `scx-planar` (DX6);
  - degree-argument trig: `fmath` has no `sind`/`cosd`. DXF ARCs store angles in degrees and no
    endpoints, so without exact multiples of 90° an `ARC 0..90` does not end exactly on its
    neighbour (DX7);
  - the loop recognition that arc conversion imports (DX8);
  - end-joining (DX9).

### 4.6 Proposed shape (JUDGED)

```rust
// scx-dxf (depends on scx-planar, scx-nurbs, scx-num)
pub fn read(bytes: &[u8], budget: &mut Budget, stop: &Stop) -> Result<Drawing, DxfError>;
pub struct Drawing { pub units: Units, pub code_page: Option<CodePage>, pub entities: Vec<Entity>,
                     pub blocks: Blocks, pub skipped: Vec<Skipped> } // TEXT, HATCH, … returned raw
pub struct Entity { pub geometry: Geometry, pub layer: RawName, pub elevation: f64,
                    pub thickness: f64, pub extrusion: Vec3 }        // never refused for these
pub struct RawName(pub Vec<u8>);                       // bytes; decoded by the code page on request
pub enum Units { Unitless, Known { code: u16, metres_per_unit: f64 } } // no silent mm
pub enum Geometry { Segment(Segment), Ellipse(EllipseArc2), Spline(NurbsCurve<2>),
                    Path(Vec<Segment>) }               // bulged polylines as exact arcs
pub struct DxfError { pub line: u64, pub cause: DxfCause }
pub enum DxfCause { Malformed(Malformed), Unsupported(Unsupported), Exhausted, Cancelled }

pub fn write(paths: &[Path2], style: &WriteStyle, budget: &mut Budget, stop: &Stop)
    -> Result<Vec<u8>, WriteError>;                    // certified encoding, from scx-planar
```

- **Reading.** ASCII first, then binary (the binary format is documented and small; Q7). DWG is
  `Unsupported(Dwg)`. Values are raw bytes, so a code-page file is never refused and its names are
  never corrupted.
- **Bulges.** Any bulge is read. `b == 0` exactly is a line. A sweep above 180° (`|b| > 1`) is
  valid. A zero chord is a typed refusal of that vertex pair.
- **Elevation and thickness** are returned, never refused: elevation as a z offset, thickness as an
  attribute.
- **ARC angles** go through DX7's degree trig, so quadrant endpoints are exact.
- **Joining** is not the reader's job. `scx_planar::join` (DX9) takes the gap as an input
  (resolution-based by default), reports each join, and is the step between `read` and
  `Region::new`.
- **The OCS.** Extrusion `(0,0,±1)` is exact. Any other extrusion is
  `Unsupported(OutOfPlane { normal })` naming the entity (Q8).
- **Units.** Returned as read. The caller decides how to place them (Q10).
- **Arc conversion and the encoding certificate** live in `scx-planar` (01), ported from
  `K/prism/arc_conversion.rs` with typed refusals. `scx-dxf` calls them.
- **Never panics** on any input. DX1 proves this by `proptest` over random and mutated byte
  streams, with size and work on the Budget.

### 4.7 Corpus candidates (JUDGED; nothing downloaded; each licence to be confirmed from the source before any file is taken)

| Source | Licence as recalled | Use |
|---|---|---|
| Generated recipes in `scx-testkit` | ours | **primary**: every entity kind, units, OCS, nesting, bulges, hostile inputs, by generator, so the property tests and the corpus share one source |
| ezdxf (Python library) test and example files | MIT (to confirm) | **per file**: a project's licence covers what the project wrote. Test directories often hold user-submitted or vendor-produced drawings of unknown origin, and those are out |
| `dxf` Rust crate test files | MIT (to confirm) | small conformance snippets, provenance checked per file |
| Files written by FreeCAD or LibreCAD | the software is copyleft; the geometry we write with it is ours (JUDGED; 04's rule covers code, not output) | interop round trips generated locally. Exporters can embed header and table content copied from bundled template files (style, linetype and hatch tables), so each exporter's output is checked for template-sourced sections, or cut down to the entity section. Installing either is a system-package install and needs approval first |
| AutoCAD DXF Reference (Autodesk) | proprietary document, freely published | cited as the specification only; no files |
| Public-domain drawing sets | none named | not planned on until a named set with a stated licence is found |
| A 50-digit reference for TE1's `inv` test | none named | needs a named source or tool, with its licence, before TE1's test is written; otherwise the series' own tail bound with rational arithmetic is the reference |

Everything without a permissive licence that we can confirm (NC, ND, SA or terms-of-service
bound) is out (04, 11-27). No candidate above is taken until its licence and provenance are read
and recorded next to **each file**.

## 5. Task table

Revised 11-29 after review. Model: Opus where a correctness argument is the work, Sonnet where the
work is porting, mapping or plumbing. "Edges" names each new Cargo dependency, and each must be
legal under layers.txt.

None of these rows needs unbuilt step-5 or step-7 work: no general SSI march, no Boolean stage, no
pcurve fitter on NURBS. FT1, FT2 and FT3 are built. So no row is split into an analytic part now
and a NURBS part later (coordinator ruling I).

| Id | Crate | Work | Needs | Edges | Model |
|---|---|---|---|---|---|
| SK0 | num | Split the transcendental half of `Trig` (`sin_cos`, `sinh_cosh`, `sqrt`, `atan2`) from `Ranged` into its own trait (`Elem`, name settled here), so a forward dual can implement it. Keep `Trig = Elem + Ranged` for `f64`, `Ivl` and `Jet2`, so no `T: Trig` caller changes. Run the wasm32-wasip1 tests (scx-num change) | — | — | Opus |
| SK1 | sketch | Create the crate (layers.txt after `scx-planar`). `Grad<const N>` implementing `Ring` and `Elem` with `fmath` values and exact derivative rules: no `1e-150`/`1e-300` cut-offs; a typed `Degenerate` where the limit does not exist (coincident line points, collinear circle points, decided exactly); `var(i)` with `i >= N` a typed or compile-time error. The residual library (§1.3's rows) written once over `T: Elem` for `f64`, `Ivl` and `Grad`. `point_on_curve` refuses malformed operands by type. `plane_angle_residual` has one shape. `plane_reversed` generic. `weight` frozen per iteration | SK0 | sketch → num, planar | Opus |
| SK2 | num | Arc arithmetic reworked **in place** in `scx-num/src/math.rs:1089-1290`, because `scx-algo`'s xplat test calls it. `Result<_, ArcRefusal>` decided by exact predicates. Total `atan2` half-sweeps in place of the `asin` clamp. Built on the already exact `three_point_circle_2d`. Ill-conditioned arcs returned, with conditioning only as a certified bound (R7). `t_math` difftest kept; a band difference is labelled `better` only where the predicate decides a case the pin's epsilon got wrong. `scx-sketch` re-exports the helpers when SK1 lands. Run the wasm32-wasip1 tests | — | — | Sonnet |
| SK3a | sketch | The 2-D solve core: LM over SK1's residuals with exact `Grad` Jacobians, dense and sparse paths by fill, components by union-find in a deterministic order, Budget and Stop, typed `SolveError` | SK1 | sketch → algo | Opus |
| SK3b | sketch | Constructive decomposition and elimination ahead of LM (`AS/decompose.rs`, `loci.rs`, `construct.rs`). Penalty weights (`SLIDE_WEIGHT`, `MIRROR_AXIS_WEIGHT`) replaced by exact elimination where a constraint is linear | SK3a | — | Opus |
| SK3c | sketch | Least motion as an objective option of `solve` ("small steps preferred", `pinned` elimination) | SK3a | — | Sonnet |
| SK3d | planar | Profiles: regions found from a sketch's curves (`AS/profiles.rs`), on `scx_planar::Region` | DX9 (shared joining) | — | Sonnet |
| SK4 | sketch | Rank and redundancy: the Jacobian's numerical rank with its gap reported as a certified bound or not at all, redundant and conflicting rows named (`AS/redundancy.rs`'s job) | SK3a | — | Sonnet |
| SK8 | sketch | Orientation memory across drags and edits: a solve keeps the turn and side of each cluster the previous solution had (PR4: 6 replay rows differ, 81 §62) | PR4 | — | Opus |
| SK9 | sketch | A distance near zero treated as coincidence, through solve and the rank analysis (3 rows), and the rank drop at tangency (touching loci count dof 1 where the pin counts 0; 2 rows) | PR4 | — | Opus |
| SK10 | sketch | Missing constraint and curve kinds: circle and arc with radius, Tangent, Radius, Equal first (about 90 pin tests), then Parallel, Perpendicular, Angle, Concentric, the distances, ellipse, conic, spline (247 unsupported replay rows) | PR4 | — | Opus |
| SK10b | sketch | First the 5 sketch_replay `differs` (scx gives other points, dof or a conflict where the pin solves): each a wrong answer to fix, or a different valid root the replay must accept by its own rule. Then SK10 slice 2: Tangent (line-arc), the point/line/circle distances, Diameter, Radius, Angle, Parallel, Perpendicular, Equal, Pierce, PatternRadius; and translate the replay scenes still marked Arc/Circle missing now that SK10 slice 1 has them (about 100 rows). | SK10 | — | Opus |
| SK10c | sketch | The rest of SK10b: translate the 23 replay scenes still marked Arc/Circle missing, then SK10 slice 2: Tangent (line-arc), the point/line/circle distances, Diameter, Radius, Angle, Parallel, Perpendicular, Equal, Pierce, PatternRadius. Pin first: each kind's residual and seeding as solidcore writes them, each one equation with exact derivatives. Before/after scoreboard; no row costlier. | SK10b | — | Opus |
| SK10d | sketch | The rest of SK10c: first the 6 short-reference angle rows that differ by name (the pin's direction-based reference row, #11001), then Tangent forms (8 rows), Pierce (4), the Equal/PatternRadius adapter mappings, LineAngle and SlotOverallLength. Pin first; one exact-derivative row per kind; before/after scoreboard; no row costlier. | SK10c | — | Opus |
| SK11 | sketch | Wire SK3d `scx_planar::find_profiles` into the sketch replay: the 51 rows marked profile detection compare regions found from the solved curves with the pin's. Replay-side only unless a real gap shows. | SK3d, SK10 | — | Sonnet |
| SK12 | sketch | Tangent touches in `find_profiles`: a line or circle tangent to a circle within the resolution (a solver's residual either side of exact) is one touch point of both, decided in closed form with outward-rounded intervals; what cannot be certified is refused by name. Then the tangent-profile replay rows SK10d reverted (`solver_tangencies_split_profiles`), checked against closed-form areas. Pin first (#588). | SK11, SK10d | scx-planar, scx-difftest | Opus |
| TE0 | num (docs + tests) | Settle the soundness basis of `Trig` over `Ivl`. Either show it uses research 70's proved `fmath` rounding (and correct `trig.rs`'s "measured, not proved"), or record it as measured. If it is measured, `bound.rs`'s proved series is ported as the enclosure source for TE1/TE2 | — | — | Opus |
| TE1 | teeth | Create the crate (layers.txt after `scx-planar`). `Flank`, `Fillet` and `HubFlank` as exact `CurveFn<2>` over `T: Trig` (`fmath`). f64 `inv` keeps `fmath` `tan a - a`. The generic evaluator uses, near the base circle, the `inv` series with a written tail bound and the alternating `u - atan u` series, branch chosen from `ends()` over `Ivl`: tighter enclosures, no `better` label. Radii and thickness closed forms. `TeethRefusal` with a `Quantity` enum, geometric causes only; `MAX_*` counts on the Budget (R8). The pressure-angle domain argued as geometric or widened | — (FT3 built); TE0 before `bound.rs` is dropped | teeth → num, nurbs, planar | Opus |
| TE2 | teeth | The fillet-flank join and the undercut by a 2×2 Krawczyk on `fillet(phi) - flank(v) = 0` over `Ivl` boxes (replacing the scan at `involute.rs:558-588`). `NoJoin` only when every box is excluded. The fillet separation proof (`involute.rs:396`) ported over the generic evaluator. Interval-evaluation count measured against the pin's 4,296 | TE1, TE0 | teeth → algo | Opus |
| TE3 | teeth | `Outline` of exact `Piece`s, repeated by exact rotation. External and hub (broached) forms. All fixed loops (`0..200`, `0..80`, `ARC_ROUNDS`) on the Budget. Port the `basics`, `involute` and `hostile` tests that assert truths, by cause | TE1, TE2 | — | Opus |
| TE4 | teeth | Straight-sided splines and serrations (`straight.rs`) on `scx_planar::Segment`, exact; `acos` through `fmath` | TE3 (the `Outline` type) | — | Sonnet |
| TE5 | teeth | Master splines, `Pair` and `mesh::gap` on exact pieces (a certified curve distance, not point to chord) | TE3, TE4 | — | Sonnet |
| TE6 | teeth | Views: `section` (`outline_loop`, `cutter_section`, `space_region`, `chamfer_section`) to `scx-planar` segments. `points` by certified chords (`outline::sampled` kept as a view). `nurbs` by FT3 `fit_within` with each span's bound; `Piece::Spline` becomes this view. `fit.rs` and `bspline.rs` not ported; each removed pin-output test listed with what it proved, and the removal stated as deliberate. Span counts measured against the pin's | TE3 | — | Sonnet |
| TE7 | docs | Amend 01: `scx-teeth`'s line count to ~7,200 (round_face excluded, already in `scx-bodyq`); its description to "spline (and later gear) tooth outlines, their planning and seats"; the `InvoluteRack::standard` defaults named. Correct the `scx-planar` row's dependencies (it depends on `scx-algo` and `scx-num`, not `curve`) | — | — | Sonnet |
| TE8 | teeth | `seat.rs` and `shaft_spline.rs` planning ported into `scx-teeth`: `SplineNumbers` to `SplinePlan` with `InvoluteRack::standard`'s defaults named once (replacing the literals at `shaft_spline.rs:494-514, :699-730`); seat frames, start candidates and gaps from numbers. `scx-bodyq`'s `SeatFrame` moves down to `scx-teeth` and `scx-bodyq` imports it (one type) | TE3 | bodyq → teeth | Sonnet |
| TE9 | teeth | External and internal spur gears from the same rack generator (Q4). Truths: base radius, contact ratio, `z_min`. Helical gears are left to `scx-features` sweeps | TE3 | — | Opus |
| DX1 | dxf | **Being built.** Create the crate (layers.txt after `scx-planar`). Tokenizer over the input bytes with values kept as raw bytes (no UTF-8 assumption); sections, tables, blocks, entities; `DxfError { line, cause }`; size, entity count and nesting depth as Budget limits (`Exhausted`), not refusals; `proptest` no-panic properties over random and mutated byte streams in place of a fuzz target (no fuzz harness exists). Binary DXF after ASCII (Q7) | — | dxf → num, planar, nurbs | Sonnet |
| DX6 | planar | `EllipseArc2` (centre, major axis, ratio, parameter range) with exact evaluation, boxes and the conversion `ellipse_support` needs | — | — | Sonnet |
| DX7 | num | Degree-argument `sind`, `cosd` (and `sincosd`) in `fmath`: exact at multiples of 90°, correctly rounded elsewhere by argument reduction in degrees, cross-platform; proofs in research 70's style. Run the wasm32-wasip1 tests | — | — | Opus |
| DX8 | planar | Loop recognition and profile types that arc conversion imports: `Loop2`, `Seg2`, `MAX_BEZIER_DEGREE`, `loop_circle`, `loop_ellipse`, `conic_ellipse` (01 assigns recognition to `scx-planar`) | DX6 | — | Opus |
| DX9 | planar | End-joining: pieces whose ends lie within a stated gap (resolution-based default) are joined, each join reported with its gap; optional Douglas-Peucker simplify within a stated distance. The step between a reader and `Region::new` | — | — | Sonnet |
| DX2 | dxf | Entities to geometry: LINE; CIRCLE; ARC through DX7 (exact quadrant ends); LWPOLYLINE and POLYLINE with any bulge as exact arcs (`b == 0` a line; zero chord a typed refusal); ELLIPSE as `EllipseArc2`; SPLINE (control points as given; fit points by FT2 interpolation, flagged); INSERT with exact transforms and lazy expansion; OCS `(0,0,±1)` exact; elevation and thickness returned; the full `$INSUNITS` table returned as `Units`; names decoded by `$DWGCODEPAGE` on request; other entities returned raw in `skipped` | DX1, DX6, DX7 | — | Sonnet |
| DX3 | planar | Arc conversion and the scalar-encoding certificate in `scx-planar`, ported from `K/prism/arc_conversion.rs`, `bounds.rs` and `transform.rs`: typed `PathRefusal` causes, the resolution in place of the `1e-9` mm floor, the writer-side `bulge_arc` as a `Result` (kept distinct from DX2's reader semantics); port the ten conversion tests | DX8 | — | Opus |
| DX4 | dxf | Writer: paths to R12 and R2000 entities through DX3's certified encoding; free-form curves as SPLINE (or polylines within an aim when the profile asks); round-trip property tests | DX1, DX3 | — | Sonnet |
| DX5 | testkit | The DXF corpus: generators for every entity kind, units code, OCS, elevation, thickness, code page, nesting depth, bulge (including `|b| > 1`) and hostile case; `read ∘ write` identity; external files only with licence and provenance recorded per file (§4.7, Q11) | — (generators) | — | Sonnet |

### 5.1 Graph

```
SK0 ──> SK1 ──> SK3a ─┬> SK3b
                      ├> SK3c
                      └> SK4
SK2                           (re-exported by SK1 when it lands)
DX9 ──> SK3d
TE0 ──────────┐
TE1 ──────────┴> TE2 ──> TE3 ─┬> TE4 ──> TE5
                              ├> TE6  (FT3 built)
                              ├> TE8
                              └> TE9
TE7
DX1 (being built) ──┬────────────> DX2
DX6 ─┬──────────────┤
DX7 ─┼──────────────┘
     └> DX8 ──> DX3 ──┐
DX1 ──────────────────┴> DX4
DX5 (generators now; files per Q11)
```

- **Can start now** (revised): SK0, SK2, TE0, TE1, TE7, DX6, DX7, DX9 and DX5's generators. DX1 is
  already in progress. DX8 follows DX6.
- **Waits:**
  - SK1 on SK0; SK3a on SK1; SK3b, SK3c and SK4 on SK3a; SK3d on DX9;
  - TE2 on TE1 and TE0; TE3 on TE2; TE4, TE6, TE8 and TE9 on TE3; TE5 on TE3 and TE4;
  - DX2 on DX1, DX6 and DX7; DX8 on DX6; DX3 on DX8; DX4 on DX1 and DX3.
- **Critical paths:**
  - teeth: TE0/TE1 → TE2 → TE3 → TE6 (the views feed `scx-features`' spline bodies);
  - dxf: DX6 → DX8 → DX3 → DX4.

## 6. Truth tests per task

| Task | Truths | Pin tests to port |
|---|---|---|
| SK0 | every existing `T: Trig` test passes unchanged; a type implementing only `Elem` compiles against the residual bounds | none |
| SK1 | `Grad` derivatives against the exact symbolic derivative at random points, and at offsets of 1e6 (the #10608 case) to rounding; residuals zero on constructed solutions; one residual body gives the same value for `f64`, `Grad.v` and inside the `Ivl`; `a == b` and collinear circle points give `Degenerate`, never NaN | `K/eval/tests.rs:2063, :2094` |
| SK2 | the circle through three points passes through each, checked exactly in rationals; a tangent arc's centre on the normal; sweeps of `pi/2`, `pi`, `3pi/2`; collinear points refused only when `orient2d == 0`; `xplat_pin` still passes | `O/sketch_arc.rs`'s 6 tests, tightened from `1e-9` to rounding bounds |
| SK3a | a triangle with three distances solves to the closed-form triangle; rigid-motion invariance (moving every start point moves the solution identically); the same system solved twice gives the same bits; inconsistent distances report `Inconsistent` with the rows | none from the pin (application tests, sorted as truth or output) |
| SK3b | a system that is fully constructive solves with zero LM iterations to the constructed values | none |
| SK3c | with least motion on, an under-constrained point moves the minimum distance to satisfy a new constraint (closed form for one point and one line) | none |
| SK3d | regions found from a closed set of segments equal the hand-built `Region`s | `AS/profiles.rs` tests asserting geometry |
| SK4 | a square with one redundant distance reports that row; a free point reports two degrees of freedom | none |
| TE0 | the `Ivl` enclosures of `sin`, `cos` and `atan` contain the exact values at the hard cases recorded in research 70 | `K/teeth/bound.rs` tests |
| TE1 | base radius `m z cos a / 2`; tooth thickness at the pitch circle `m(pi/2 + 2x tan a)`; the flank normal tangent to the base circle at every sample; f64 `inv` against a reference over the pin's domain [1°, 50°] within a written ulp bound (reference per §4.7's last row); the series enclosures contain the closed form and are narrower than the closed form's interval near the base circle | `K/teeth/tests/involute.rs` truths |
| TE2 | the undercut appears exactly below `z_min = 2(h - x)/sin²a` (sharp rack, addendum coefficient `h`); the join lies on both curves inside its Krawczyk box; `NoJoin` only with every box excluded | `involute` join tests |
| TE3 | `2pi/z` rotational symmetry exact; closed outline; hub minus shaft clearance equals the stated form clearance on the flanks | `basics`, `hostile` by cause |
| TE4 | straight flanks parallel to the stated offset; serration angle exact | `straight` tests asserting geometry |
| TE5 | the gap of a pair with stated clearance `c` is `c` within the aim; the master tooth fits one way only | `pair`, `mesh`, `master_spline` truths |
| TE6 | every `points` chord within the aim of the exact piece; every `nurbs` span's bound holds against the exact piece at dense parameters | `fit` tests that assert a bound (the rest listed as removed) |
| TE8 | the plan's module from a major radius inverts `module_for_major_radius`; a seat frame's origin lies on the face's axis at its end; the standard defaults equal the cited standard's values | `shaft_spline` and seat tests asserting geometry |
| TE9 | base radius, contact ratio of a standard pair, undercut below `z_min` | none (textbook) |
| DX1 | random and mutated byte streams never panic (`proptest`); valid files from generators parse to their recipe; oversized input gives `Exhausted` | none (new) |
| DX6 | the ellipse arc's points satisfy the implicit equation to rounding; its box contains dense samples | none |
| DX7 | `sind`/`cosd` exact at every multiple of 90° over a wide range; correctly rounded against a reference elsewhere; identical bits on wasm32 | none |
| DX8 | a loop of arcs forming a circle is recognised as that circle; an ellipse polygon from its exact points is recognised within its certificate | `K/prism/tests.rs` recognition cases |
| DX9 | ends within the gap join, ends outside do not, each join reported with its gap; simplify keeps every input point within the stated distance | `sketch_import` tests asserting geometry |
| DX2 | bulge `b` gives sweep `4 atan b` for every `b` including `|b| > 1`; INSERT scale and rotation compose exactly; units convert by the spec's table; OCS `(0,0,-1)` mirrors x; ARC 0..90 ends exactly at `(r, 0)` and `(0, r)` from its centre; elevation and thickness returned | `crates/io/tests/dxf_paths.rs` truths |
| DX3 | the arc-degree certificate holds on quadrant edges and wraparound; an encoded scalar round-trips | `K/prism/tests.rs:2666-3010` |
| DX4 | `read(write(p)) = p` on exact pieces the encoding carries | the writer tests asserting geometry |
| DX5 | (the corpus is the truth source for DX1-DX4) | — |

## 7. Open questions

All answered 11-29: the review's recommendations, accepted by coordinator ruling L, with rulings
K and B to I applied. None is left for the owner.

**Q1. Does the 2-D constraint solver come into `scx-sketch`?** **Answered: yes.**

- The library exposes all mechanisms (04), and the application switches once at the end, so the
  solver must exist in the library.
- It is ported as separately gated rows (SK3a to SK3d, SK4), and the residual library stays usable
  on its own.
- Constructive decomposition and least motion are mechanisms, not UI policy, and are included.
- The model, dimensions and inference stay in the application.

**Q2. The width of the gradient dual.** **Answered:** `Grad<const N>`, with N chosen per
residual family at compile time, not the pin's global 18.

- `var(i)` with `i >= N` is an error. The pin silently ignores it (`K/eval/constraint.rs:57-61`).
- Per-constraint seeding is as in `AS/wire_solve.rs:797-839`, and the Jacobian is assembled
  sparse.
- Measure the cost before choosing a sparse seeded form.

**Q3. `weight`'s dropped derivative.** **Answered:** freeze the weight at each step's start and
document it as Gauss-Newton scaling. Do not differentiate through `max`. Measure the full
derivative on SK3a's truths before changing the default.

**Q4. Gears.** **Answered: yes, as a later row (TE9).**

- Spur and internal involute gears are standard CAD features (04: all mechanisms).
- The truths are textbook closed forms.
- Helical gears come from `scx-features` sweeps.
- TE9 does not block the spline port.

**Q5. `round_face`, `seat` and `shaft_spline` planning to `scx-features`?** **Answered: no**
(coordinator ruling K).

- `round_face` is already in `scx-bodyq`.
- `seat` and the planning compute their geometry from numbers and stay in `scx-teeth` (TE8).
- `scx-features` composes ops `shaft_spline`'s cut and computes no geometry (01:128, 01:245).

**Q6. Where the standard spline defaults live.** **Answered:** `InvoluteRack::standard(module,
teeth)` in `scx-teeth` names them once (30°, 0.5, 0.85, 0.4).

- The constructor cites the standard and its edition.
- TE8 replaces the repeated literals at `K/teeth/shaft_spline.rs:494-514, :699-730`.

**Q7. Binary DXF.** **Answered: read it**, at low priority after ASCII. It is valid input. The
tokenizer works on bytes, so both forms share the entity layer.

**Q8. OCS extrusions other than `(0,0,±1)`.** **Answered:** `Unsupported(OutOfPlane { normal })`,
with the raw entity returned. The arbitrary-axis transform is a later row. Elevation and thickness
are separate and never refused.

**Q9. TEXT, MTEXT, HATCH, DIMENSION.** **Answered:** returned raw in `skipped`, never dropped.

- HATCH boundary loops are geometry and are worth parsing early.
- Text layout stays in the application.

**Q10. Unknown or zero `$INSUNITS`.** **Answered:** `Units::Unitless`, with the full code table
mapped.

- Code 4 (mm) was already correct in the pin. The defect is the other codes defaulting to mm.
- A documented `Units::or_millimetres()` helper serves the application's convention.

**Q11. External corpus files.** **Answered:** generated recipes first (DX5). External files only
with licence and provenance recorded per file, and exporter output checked for template content
(§4.7). No tool is installed without approval.

## 8. Against this plan

- **Exact pieces cost every consumer a curve kind.** Section, sweep and export must handle `Flank`
  and `Fillet` rather than points.
  - Answer: exactness ends at `scx-teeth`'s 2-D pieces. `scx-planar` and bodies take the `nurbs`
    view with its certified bound (77's `Procedural` holds a NURBS net) or certified chords.
  - A procedural 2-D curve in `scx-planar` is a later decision, not assumed here.
- **The series forms change no f64 bits.** f64 `inv` keeps `tan a - a`. The series serve only the
  interval and jet evaluators, where they tighten enclosures near the base circle. TE2 must show
  that this cuts its evaluation count, or the series are not worth their code.
- **Taking the solver (Q1) is the largest item and the least pinned.** SK3a to SK3d are gated
  separately. Without them, `scx-sketch` is SK1 plus the re-exported SK2, and that is a complete
  crate.
- **`scx-dxf` has no pin oracle for parsing.** The difftest judges only DX3 (arc conversion).
  Answer: DX5's generators and the round-trip property are the truth, as for `scx-p21`.
- **Dropping `fit.rs` loses the pin's tuned knot placement for teeth.** Answer: FT3's certified fit
  replaces it. TE6 measures span counts against the pin's on the same outlines before ready (the
  perf rule).
- **Moving `SeatFrame` down (TE8) touches a built crate.** Answer: one type is the point. The edge
  is legal, and `scx-bodyq`'s users see a re-export.

## 9. Proposed 04 rows (amended 11-29 after review)

| date | status | decision | why/against | ref |
|---|---|---|---|---|
| 11-29 | Proposed 11-29, amended after review | **Tooth flanks and fillets are exact in 2-D.** `scx-teeth` holds involute flanks, hub flanks and trochoid fillets as exact `CurveFn<2>` pieces evaluated with `fmath` over `Trig`. Near the base circle the generic evaluator uses the `inv` series (with a written tail bound) and the alternating `u - atan u` series for tight enclosures; f64 keeps `tan a - a`. Point chains and B-splines are views carrying certified bounds; bodies take the `nurbs` view until `scx-planar` accepts a procedural 2-D curve | The pin's curves are exact but stored as samples or fits, and the involute has no rational form. The series buy Krawczyk convergence, not f64 digits (no output moves). Against: two forms per quantity | 79 §3.3, §3.7, TE1, TE2 |
| 11-29 | Proposed 11-29, amended after review | **`scx-teeth` holds outlines, their planning and seats; nothing moves to `scx-features`.** `round_face` stays in `scx-bodyq` (built); `seat` and `shaft_spline` planning port into `scx-teeth`, with one `SeatFrame` shared with `scx-bodyq`; `fit.rs` and `bspline.rs` are replaced by `scx-nurbs`; `bound.rs` is replaced by `Trig` over `Ivl` only if TE0 shows that enclosure is proved | None of the three reads a body (their module docs), and `scx-features` computes no geometry (01:128). Against: `scx-bodyq` gains an edge to `scx-teeth` | 79 §3.1, §3.7, TE0, TE8 |
| 11-29 | Proposed 11-29, amended after review | **Sketch residuals are written once over the transcendental trait split from `Ranged`.** `f64` for values, `Grad<N>` for exact Jacobians, `Ivl` for certificates; no derivative cut-offs, no NaN residuals, no central differences; coincident line points and collinear circle points are a typed `Degenerate`, decided exactly | #10608: numeric differences lose digits far from the origin; `Grad` cannot implement `Ranged`. Against: dual arithmetic costs more per evaluation; an `scx-num` trait change | 79 §2, SK0, SK1 |
| 11-29 | Proposed 11-29, amended after review | **Sketch arc arithmetic returns typed refusals decided exactly, in `scx-num`.** The `_2d` helpers stay in `scx-num` (`scx-algo`'s xplat test uses them) and are reworked in place, building on the already exact `three_point_circle_2d`; coincidence and collinearity by exact predicates; conditioning reported only as a certified bound | Fixed `1e-9`/`1e-12`/`1e-6` epsilons decide unit-bearing quantities. Against: refusal bands differ from the pin's | 79 §2.6, SK2 |
| 11-29 | Proposed 11-29, amended after review | **The DXF reader refuses nothing valid and invents no units.** Values are raw bytes, with names decoded by `$DWGCODEPAGE` on request; ASCII then binary; DWG `Unsupported`; units returned as read (`Unitless` when absent, the full code table mapped); any bulge (including above 1); ARC angles through exact degree trig; elevation and thickness returned; OCS `(0,0,±1)` exact, others `Unsupported` with the normal and raw entity; unhandled entities returned raw; size and work on the Budget; typed errors with the line; never panics (property-tested). End-joining is a separate `scx-planar` step with the gap as input | The application maps unknown units to mm and refuses binary, mirrored, elevated and thick entities; real files do not close exactly. Against: callers must choose units and a gap | 79 §4, DX1, DX2, DX7, DX9 |
| 11-29 | Proposed 11-29, amended after review | **Arc conversion and the encoding certificate live in `scx-planar`**, with typed causes, the resolution in place of the `1e-9` mm floor, and the loop recognition it imports ported first; the writer-side `bulge_arc` stays distinct from the reader's | 01 already assigns arc conversion and recognition there; DXF and others call it | 79 §4.1, DX3, DX8 |
| 11-29 | Proposed 11-29, amended after review | **The DXF corpus is generated recipes plus permissively licensed files** whose licence and provenance are read and recorded beside **each file**; exporter output checked for template-sourced content; no tool installed without approval; specifications cited, not copied | 04's licence bar (11-27); a project's licence covers only what it wrote. Against: fewer real-world quirks | 79 §4.7, DX5 |

### 9.1 Proposed 06 entry: code derived from the application

To add under 06's "Rules that follow":

- **Files derived from SolidCraft application code** (the pin repository's `crates/*`, licensed
  "MIT OR Apache-2.0" at its workspace root) may be ported into Apache-2.0 crates, taking the
  Apache-2.0 side of the dual grant.
  - Each such file carries a derivation header naming the application source path and the pin
    commit, the attribution "derived from SolidCraft, MIT OR Apache-2.0", and a statement of
    changes.
  - The root `NOTICE` gains a line for SolidCraft's copyright.
  - Nothing under the pin repository's `LICENSE-BRAND` (brand assets) is taken, and anything
    listed in its `THIRD-PARTY-LICENSES` is checked before a file is ported.
  - This covers SK3a to SK3d and SK4 (`crates/sketch`), DX1, DX2 and DX4 (`crates/io`), and DX9
    (`crates/engine`).

## 10. What this note did not do

- It did not build or run the pin or any scx code, and measured no work counts.
- It did not read copyleft code. The DXF corpus candidates were not visited or downloaded, and
  their licences are recalled, not confirmed.
- It did not sort the 130 teeth tests one by one into truth and pin-output. TE1, TE3 and TE6 will.
- It did not read the application's sketch solver beyond its constants, its module docs, its file
  sizes and its use of the duals.
- The 11-29 revision applied `review-79.md`'s blocking and should-fix findings and the
  coordinator's rulings. Its new claims (§1.3, §2.2, §3.1, §4.1, §4.2) were read at the pin with
  grep and sed.

## 11. DX1 as built (11-29)

`scx-dxf`, new crate on `scx-planar` in `layers.txt` (it depends only on `scx-num` so far; DX2 adds `scx-planar` and `scx-nurbs`). The tokenizer and the section structure; no entities.

Public API (all non-exhaustive where a variant may be added):
- `Tokens::new(&[u8]) -> Result<Tokens, DxfError>`, `Tokens::next_group(&mut Budget, &Stop) -> Result<Option<Group<'a>>, DxfError>`, `format()` (`Format::{Ascii, Binary { wide }}`) and `line()`.
- `Group { code: i32, value: Value<'a> }`; `Value::{Text(&'a [u8]), Int(i64), Real(f64)}`. Text is the raw bytes of the line (or of the binary string), never decoded: the file's code page (`$DWGCODEPAGE`) is a later reader step, and bytes that are not UTF-8 are not an error.
- `value_kind(code) -> Option<ValueKind>` (`Text, Real, Int16, Int32, Int64, Flag`): the reference's "group code value types" table.
- `Reader::new`, `Reader::next_item(&mut Budget, &Stop) -> Result<Option<Item<'a>>, DxfError>`, `Item::{Section(name), Group(g), EndSection}`: `SECTION`, its group 2 name, the groups, `ENDSEC` and `EOF`; comments (999) between sections are skipped.
- `DxfError { line: u64, cause: DxfCause }` with `kind()`; `DxfCause::{Malformed(Malformed), Unsupported(Unsupported), Exhausted, Cancelled}`; `Malformed::{BadCode, BadInteger, BadReal, MissingValue, Truncated, UnterminatedText, UnknownGroup { code }, SectionWithoutName, NestedSection, EndWithoutSection, UnclosedSection, GroupOutsideSection { code }}`; `Unsupported::Dwg`.

Behaviour.
- **ASCII.** Two lines per group, `\n` or `\r\n` (a lone `\r` is not a line end), a UTF-8 byte order mark skipped, spaces and tabs around a code or a number ignored, a final line without a line end read, trailing blank lines and a Ctrl-Z ignored. Numbers are read as files write them (`+5`, `-.5`, `5.`, `1E-3`); `nan`, `inf`, an overflowing integer and text are `BadReal` or `BadInteger`. A group code with no type in the reference is read as text in ASCII (its line is a line whatever it holds), and `UnknownGroup` in binary, where the type fixes the length.
- **Binary.** After the 22-byte sentinel, a code (2 bytes from R13, or 1 byte with 255 escaping a 2-byte code before it) and a value by its type: zero-terminated text, a little-endian double (finite only), 16, 32 or 64-bit integer, a one-byte flag. The width is not announced: the first two bytes read as one 2-byte code that the reference defines make the file wide, otherwise narrow. A file starts `0 SECTION` or a comment (999), so real files are never in doubt; a narrow file whose first group is code 2 with an empty text reads wide (documented, tested around).
- **`line`** is the code's line in ASCII (1-based) and the group's place (1-based) in binary.
- **Limits are the Budget, not refusals.** A group costs 1 unit and 1 more per 64 bytes it spans, so a 2 MB value costs 31,000 and a file's work is a function of its bytes. Nothing refuses by size, count or nesting; `Stop` is looked at every 1,024 groups. Elevation (38), thickness (39) and a bulge of any size (42, including `|b| > 1`) are ordinary reals here: nothing in the tokenizer judges a value.
- **Deterministic and total:** the same bytes give the same groups or the same error, and no input panics.

Decisions.
1. **Raw text, typed numbers** (review point 2). For: code pages are the reader's business, and the tokenizer stays allocation-free and total. Against: every consumer decodes; `Value::Text` offers no `as_str`. A later accessor can add one without changing the type.
2. **A reader layer in DX1** (`Reader`, `Item`), beyond bare tokens: the row asks for sections, and section errors (`NestedSection`, `UnclosedSection`, `GroupOutsideSection`) are typed and placed. Tables, blocks and entities are DX2's, over `Item`. Against: the pair of types may change with DX2; both are small.
3. **Unknown ASCII codes are text, unknown binary codes an error.** For: ASCII lines are self-delimiting, so a file with a code the reference lacks (a vendor's) still reads; binary has no way to find the value's end. Against: a typo reads as text, to be judged by the reader that wants the group.
4. **No `Iterator`**: `next_group` takes the budget and stop, so it is a method, not `Iterator::next`.
5. **The test generators live in the test file**, not in `scx-testkit` (01:1288's "same generators"): the recipe is a list of groups written as ASCII and as both binary widths. A move into testkit is for DX2's entity recipes, when `scx-testkit` may depend on `scx-dxf`.
6. **No-panic coverage is `proptest`**, as the review asked, not a `cargo-fuzz` crate (none exists in the repo): 512 cases each of arbitrary bytes, DXF-alphabet text, binary behind the sentinel, and mutated valid files, plus a deterministic xorshift version of the same over 4,000 files, plus hand-made malformed cases. `proptest` is added to `layers.txt` `[external]` (dev-dependencies only; the list was empty): **this loosens a rule and is for the coordinator to accept or revert** (reverting means deleting the `proptest!` block and the dev-dependency; the xorshift test and the hand-made cases stay).

Tests (`scx-dxf/tests/tokens.rs`, 15, one an `#[ignore]` measurement):
- A drawing in the reference's layout (`$ACADVER`, `$INSUNITS`, a LINE, an LWPOLYLINE-ish mix of every value type, xdata, a comment) reads back as written from ASCII (LF and CRLF) and from binary in both widths, and the three give the same section items.
- The type table at 32 codes (10 real, 70 16-bit, 90 32-bit, 160 64-bit, 290 flag, 1071 32-bit, ...) and 6 codes with no type.
- Real-world quirks: a BOM, CRLF and LF mixed, padded codes and values, no final line end, a Ctrl-Z; numbers as files write them.
- Every cause with its line: bad code (and 7 odd code lines), bad real (`abc`, `nan`), bad integer (`1.5`, overflow), a missing value, section structure (5), a DWG, binary truncation by group, unterminated text, an unknown group, a non-finite double, a binary sentinel cut short.
- The budget: each of 4 limits below the work ends the read `Exhausted`, a set stop `Cancelled`; a 2 MB non-UTF-8 value is read whole and costs more than its bytes / 64.
- Any recipe of groups round-trips in ASCII and both binary widths (proptest); arbitrary, DXF-alphabet, binary-tail and mutated inputs never panic, read the same twice, and spend at most the budget plus the bytes / 64 (proptest, and the xorshift version).

Measured (release, server build machine, a generated 10 MB file of LINE entities, groups read through `Reader` and the reals summed): ASCII 10,000,056 bytes, 850,169 items, 15.2 ms, 659 MB/s; binary 10,000,051 bytes, 1,147,205 items, 7.3 ms, 1,372 MB/s (best of 5). The pin's reader allocates a `(i32, String)` per group; this one allocates nothing.

Open questions:
- Whether `scx-testkit` should hold the group generators now (it would have to depend on `scx-dxf`).
- A `Value::as_str` or a code-page decoder, in the reader that learns `$DWGCODEPAGE`.
- Whether the width guess should look further than the first group before settling.
- Whether `proptest` belongs in `[external]` (decision 6).

## 12. DX7 as built (11-29)

`scx_num::fmath::{sind, cosd, sincosd}` (new `fmath/degrees.rs`): the sine and cosine of an angle in degrees.

Public API: `sind(x: f64) -> f64`, `cosd(x: f64) -> f64`, `sincosd(x: f64) -> (f64, f64)`, all `#[must_use]`, total (NaN for NaN and infinities).

Value. `sin(pi x / 180)` and `cos(pi x / 180)` of the exact double `x`, correctly rounded (nearest, ties to even). So:
- **Exact at every multiple of 90 degrees of any size**: `sind(180) = +0`, `sind(270) = -1`, `cosd(90) = +0`, `cosd(180) = -1`, also for `1e300` where that is a multiple of 90 (the reduction below is exact). Zeros: `cosd`'s is `+0`; `sind` is odd, so `sind(-x) = -sind(x)` and `sind(-0) = -0`.
- The rational values `sind(30) = 1/2`, `cosd(60) = 1/2` come out exact: `sin(pi q)` is rational for rational `q` only at 0, `+-1/2`, `+-1` (Niven), all doubles, so no result is a halfway point and rounding is decided.
- An `ARC` of 0 to 90 degrees ends on `(r, 0)` and `(0, r)` exactly, which is DX2's need.

Method (the full argument is the module's doc, in research 70's style).
1. **Exact reduction in degrees.** `a = |x| = 90 n + r`, `|r| <= 45`, `r` a double with no rounding. Below `2^52`: `k = round(a fl(1/90))`, `r = a - 90 k` (one correction step when `|r| > 45`; `90 k` is exact since `90 k < 2^53`, and the difference is exact because `a`'s unit in the last place is at most 1/2 there). From `2^52`: `a` is an integer `m 2^s`, so `a mod 360` is `(m mod 360)(2^s mod 360) mod 360` in integers (`s <= 971`), and `n`, `r` come from the residue.
2. **`y = r pi/180` as a double-double**: `pi/180` is the double-double `C` (relative error `2^-110`), `r C_hi` is one exact `two_prod`, plus `r C_lo`: `y` within `2^-103 |y|` of the true value, relative only (no absolute term, so tiny `y` loses nothing).
3. **The existing kernels, unchanged**: `fast_sin`/`fast_cos` (error `2^-62`) with the Ziv test, then `Precise` (`2^-82.6`) with its ball test, then multi-precision (`accurate::sin_quadrant_deg`: `y` from the 640-bit `pi/2` over 90 times `r`, then the series). Their bounds were derived for a reduction error of `2^-104 |y| + 2^-127.3` (and a closeness to multiples of `pi/2` of `2^-66.4`): ours is `2^-103` relative and no closeness loss, so the test margins hold; the ball's radius is relative only.
4. **Small arguments.** `cosd` is exactly `+-1` when `|r| < 2^-26` (`1 - y^2/2` rounds to 1). `sind` below `|r| < 2^-900` scales `r` by `2^200` (exact), forms `y` in range, and rounds scaled back through `dd::round_scaled_or`, also when the result is subnormal. (Changed 2026-12-27: the limit is `2^-45` and the test is `dd::round_scaled_if`; the bounds in 3 are now those of research 70, section 4.3.)

A defect found in `dd::round_scaled` on the way, fixed here: its subnormal tie correction tested `lo * hi > 0.0`, and a product of a tiny `hi` and `lo` underflows to zero, so a tie whose `lo` said "below" rounded up. Replaced by comparing the signs (`lo != 0 && (lo > 0) == (hi > 0)`). Reached by `sind(8.58e-308)` (the true value 303121733222963.4858 grid units, `hi` alone exactly 963.5). The other users (`exp`, `powf` near the subnormals) give `hi` near 1, where the product does not underflow, so no result of theirs changes (the 540 `t_` difftest cases and the 342 `scx-num` and `scx-planar` tests pass unchanged).

Decisions.
1. **Correctly rounded for `pi x / 180`, not "exact at the multiples and within an ulp elsewhere".** For: one rule a caller can state, and it needs no new kernel: the reduction is exact and the existing proven kernels do the rest. Against: it costs the rounding tests (below).
2. **The reduction is in degrees**, not `x * pi/180` then the radian reduction. For: `x * pi/180` rounds, so `sin` of it is not exact at 180 degrees (the case DXF needs); degrees are exact. Against: one reduction per function, not shared with `sin`.
3. **`sincosd` shares the reduction and computes each value by its own quadrant**, as `sin_cos` does.
4. **Cases for and against zero signs.** `+0` for `cosd` zeros, odd for `sind`. For: C's `sinpi`, `cospi` convention, and `sind` odd as `sin`. Against: `sind(180) = +0` while `sin(pi)` is not 0; unavoidable.
5. **`proptest` is not used;** the tests are the same seeded generators as the rest of `fmath` (`fast_check`), so the wasm run covers them.

Tests (in `fmath/degrees.rs`, so the wasm32 run covers them; 5):
- 2,035 vectors from `docs/research/79-data/degrees_reference.py` (own code: exact rational reduction, Machin's `pi`, 200-digit series; nothing downloaded) match `sind`, `cosd`, `sincosd` bit for bit: every multiple of 15 and 30 degrees to `+-720`, `90 2^j` for every `j`, multiples of 90 up to `2^46 * 90`, 300 values within 6 ulps of multiples of 90, 500 uniform, 500 log-uniform from subnormals to `1e307`, 150 integers to `2^70`, 150 random bit patterns, and the edge doubles.
- Exact at every `90 k` for `|k| <= 2000`, at `90 * 2^j` for `j` to 960, and the rational values at 30 degrees.
- Oddness, evenness, zeros and NaN, and `sincosd` equal to the pair.
- The reduction is exact (`90 n + r = a`, `|r| <= 45`, the residue form past `2^52`).
- The three phases agree bit for bit on arguments of every scale (the double-double kernel against the multi-precision phase, and the dispatcher against both), including `|r| < 2^-900`.
- wasm32-wasip1: `cargo test --target wasm32-wasip1 -p scx-num -p scx-algo -p scx-nurbs --lib`, with the vectors above: exit code 0; `scx-num` 229 passed (the 5 degrees tests among them, so the 2,035 vectors match bit for bit on wasm32), `scx-algo` 95, `scx-nurbs` 84, 0 failed.

Measured (release, server build machine, 2 million arguments in `[-720, 720]` degrees, best of 5, ns per call): `sin` 18.4, `cos` 18.4 (the radian functions at the same angles) against `sind` 24.3, `cosd` 20.0, `sincosd` 32.3. About 1.1 to 1.3 times a radian call; the extra is the reduction and the product by `pi/180`.

Open questions:
- `tand` (and the inverse functions in degrees, `atan2d`) if DX2 or DX8 need them.
- How often `sind` leaves the fast kernel for the double-double one (not counted here; `sin` does about 1.5% of arguments in `[-4, 4]`, and the test margin is the same).

## 13. DX6 as built (11-29)

`scx_planar::{EllipseArc2, EllipseArcError}` (`ellipse_arc.rs`), and `scx-curve` joins `scx-planar`'s dependencies (the layer table already has it below).

Public API.
- `EllipseArc2::new(centre: Point2, major: Vec2, ratio: f64, start: f64, end: f64) -> Result<Self, EllipseArcError>`: as DXF's `ELLIPSE` gives it (centre, the major semi-axis as a vector from the centre, minor over major, parameters in radians). The sweep is `end - start` modulo a turn into `(0, 2 pi]`.
- `centre()`, `major()`, `ratio()`, `start()`, `sweep()`; `point(t)`, `start_point()`, `end_point()`; `bounding_box() -> Option<Extent2d>`; `residual(p) -> f64`; `to_curve() -> Result<(Ellipse2, Extent1d), EllipseArcError>`.
- `EllipseArcError::{NotFinite, ZeroMajor, Ratio, ZeroSweep, Curve}` (all `Refused`, with `kind()`, `name()`, `Display`).

Behaviour.
- `P(t) = centre + major cos t + ratio perp(major) sin t` with `perp(x, y) = (-y, x)`, evaluated by `fmath::sin_cos` (the same bits everywhere), counter-clockwise. The values given are held as given and nothing is normalised.
- **Box**: the hull of the two ends and of the arc's extreme points where the arc reaches them (`t = atan2(-ratio my, mx) + k pi` for `x`, `atan2(ratio mx, my) + k pi` for `y`), with values `centre +- hypot(mx, ratio my)` and `centre +- hypot(my, ratio mx)`, widened by 8 units in the last place of the arc's scale. A parameter slack of `1e-9` rad on membership is harmless: the curve is flat at an extreme.
- **`residual(p)`** is `(u/a)^2 + (v/b)^2 - 1` along the axes; the `ellipse_support` conversion the application's reader needs is `to_curve` (the curve layer's `Ellipse2` and the parameter interval), whose `point(t)` is the arc's up to rounding.
- A zero sweep (`end == start`) is a typed refusal: a whole ellipse is `0` to `2 pi`, as DXF writes it.

Decisions.
1. **Parameters as given, no normalisation of the axes** (a DXF `ELLIPSE` with ratio 1 is a circle: allowed, not converted to a `Segment::Arc`; the recognition is DX8's). For: lossless, and DX2 stays a data mapping. Against: a circle written as an ellipse is two types for one curve until DX8.
2. **The box is widened, not certified.** For: the extremes are closed forms (an `atan2` and a `hypot`), so the box is the arc's true box to rounding, `8 ulp` of scale covering the roundings of `point` and `hypot`. Against: not a proof (an enclosure from `scx_curve`'s jets would be): the tests show it contains 2,001 samples of each of 3,000 random arcs.
3. **`bounding_box` is `Option`** (overflow of a coordinate), not a panic or a NaN box.
4. **`residual` is not a membership test.** Rounded evaluation; a caller deciding "on the ellipse" uses the resolution.

Tests (`scx-planar/tests/ellipse_arc.rs`, 7): the axis points against closed forms (a 3-4-5 major axis, ratio 1/2); the sweep rules; the five refusals; 3,000 random arcs (scales `1e-3` to `1e4`) whose 41 points each satisfy the implicit equation within `1e-14` (largest scaled residual `5.1e-15`); the same arcs' boxes contain 2,001 samples each and exceed their extremes by less than the sampling's own miss; a whole ellipse and a quarter have the exact boxes; `to_curve` matches `Ellipse2::point` within `1e-13` of scale.

Measured: `point` is one `sin_cos` and four multiply-adds; no counters are added to any other path.

Open questions:
- Whether a certified box (`scx_curve`'s enclosures) is wanted for the Boolean's profile tests.
- DX8's recognition of an ellipse arc with ratio 1 as a circular arc.

## 14. SK0 as built (11-29)

`scx-num::trig` gains `pub trait Elem: Ring + Neg<Output = Self>` with the four functions of `Trig` (`sin_cos`, `sinh_cosh`, `sqrt`, `atan2`, the same signatures and `#[must_use]`s), and one blanket `impl<T: Trig> Elem for T` whose functions call the `Trig` ones (`#[inline]`). `Trig` and `Ranged` are unchanged, as are their impls for `f64`, `Ivl`, `Jet2` and scx-surface's `Ser`. A residual written over `T: Elem` runs on all four, and on a ring of points with derivatives that implements `Elem` alone (SK1's `Grad<N>`).

Choices:

1. **A blanket impl, not a supertrait.** The row's wording, `Trig = Elem + Ranged`, reads as `trait Trig: Elem + Ranged {}` with the functions moved onto `Elem`. That breaks callers, checked with rustc against both shapes: `<Ivl as Trig>::atan2(y, x)` (jet/interval.rs, volume_map tests) is E0576, `Trig::sin_cos(t)` (conic.rs, the trig tests) is E0782, and `x.sqrt()` on a concrete ring in a module that imports `Trig` but not `Elem` is E0599, since a supertrait's methods need the supertrait in scope. The blanket keeps `Trig`'s own methods, so every such caller reads as before, and makes every `Trig` ring an `Elem`: `Trig = Elem + Ranged` holds as sets of rings, not as a trait declaration. For: no caller changes (the row's truth); existing `Trig` paths do not pass through `Elem`, so their code is the same. Against: the four functions are declared twice (once per trait, with doc links between them); a module that imports both traits and calls one on a concrete ring must name the trait (`Trig::sqrt(x)`, E0034 otherwise; generic `T: Trig` or `T: Elem` code is unaffected), which today is no module; a ring that is `Ranged` and wants `Elem` must implement `Trig` (implementing `Elem` directly conflicts with the blanket), which is the intended shape anyway. A downstream ring (scx-sketch's `Grad`) implements `Elem` with no coherence conflict, since it is a local type that is not `Trig`.
2. **Name `Elem`**, as 79 and the 04 rows use it. For: settled by the plan; short in bounds (`T: Elem`). Against: says less than `Transcendental`; the module doc and the trait doc say what it is.
3. **`Elem: Ring + Neg`**, the same base as `Ranged`. A residual needs `lift` and the four operations; `Ring`'s two ranged functions (`range_ends`, `join_padded`) have point defaults, so a dual pays nothing for them.

Tests (`scx-num/src/trig.rs`, 2 new; none removed; every existing test unchanged):
- `a_dual_runs_a_residual_through_elem`: a one-variable forward dual that implements `Ring + Neg + Elem` and not `Ranged` runs a residual written over `T: Elem` (the distance to a point on an ellipse plus its polar angle minus a `sinh` term, so all four functions); value within 1e-14 and derivative within 1e-13 of the closed forms at four parameters.
- `trig_rings_run_the_residual_as_trig`: the same residual over `f64` through `Elem` equals the `Trig`-written one bit for bit, over `Ivl` equals it exactly and encloses the `f64` value.

Count: no work added. No existing path calls through `Elem`; the blanket functions are `#[inline]` forwards. Timing of a `Trig`-generic evaluator (`sin_cos`, `sinh_cosh`, `sqrt`, `atan2`) over `f64`, `Ivl` and `Jet2`, release, best of three rounds, before/after: the three monomorphised evaluators disassemble to the same instructions at the same addresses in both builds (355 lines, `diff` empty), so the change adds no instruction to a `Trig` path. Wall time on a loaded machine (2M calls, 0.5M for `Jet2`), best of three: `f64` 80.1 / 66.8 ns, `Ivl` 254.7 / 211.5 ns, `Jet2` 811.8 / 700.5 ns; the gap is load and warm-up (the "before" run went first, its first round at 172 / 593 / 1,746 ns), not code, as the identical disassembly shows. Same sums in both runs.

## 15. TE0 as built (11-29)

**Outcome: `Trig` over `Ivl` is proved, given research 70's bounds; `bound.rs` is not ported as a proof source.** `trig.rs`'s "measured, not proved" was out of date: it was written when `fmath`'s accuracy was a measured table, before research 70 gave every function a rounding test with a proved radius. The argument, now in `trig.rs`'s module doc:

1. Each `fmath` value the enclosures use (`sin_cos`, `sinh_cosh`, `atan2`) is within one ulp of the true value at its double argument. Every phase of `fmath` returns only through a rounding test whose radius is at least twice an error bound proved in research 70 §2 and §4, so a kept value is the correctly rounded one. The last phase (`big::ziv_on`) is a 512-bit value within `2^(48 - 1 - 512)` of the truth, relative, rounded once to nearest: within half an ulp plus `2^-465`, even where no test decides it. Only that last fallback weakens "correctly rounded" to "within an ulp"; no input is known to reach it undecided.
2. `ring::wide` moves each end out by `1e-15 |v| + 1e-300`, over `9 * 2^-53 |v|`. An ulp is at most `2^-52 |v|` (normal) or `2^-1074` (subnormal, under the `1e-300` term). The widening's own two roundings take back under `1.01 * 2^-53 |v|`, so each widened end lies past the true value with over `5 * 2^-53 |v|` to spare.
3. The ends are doubles, so the functions are taken at exact arguments. The functions are monotone between the points the enclosure adds:
   - sine and cosine between the critical points `n pi/2`, found with a margin of `4 eps |q|` past the two roundings of `q = x / HALF_PI`;
   - `sinh` everywhere, and `cosh` either side of zero (low end 1 when the interval holds zero);
   - the angle over a box that avoids the cut, between its corners. A box that meets the cut gives `[-pi, pi]` widened.
4. The square root is IEEE's (correctly rounded), moved out by `Ivl::checked`.

Research 70's bounds are written proofs, not machine-checked ones; that is the remaining trust, and it is the same trust every `fmath` caller already places in them. `bound.rs`'s series exist because the pin's tooth code called the platform's libm, whose accuracy Rust leaves open. `fmath` replaces that libm, so the reason for them is gone. For TE1/TE2 the enclosure source is `Trig` over `Ivl`; TE1's near-base-circle series remain, for tightness only (its row).

**A defect found and fixed: an overflowed end was a NaN.** `wide(inf, ..)`, from `sinh` or `cosh` of an argument past about 710.48, computed `inf - inf`. The lower end was then NaN, an interval that holds nothing, so an exclusion test on it (`0` not in `F(X)`) would pass where it must not. (`cosh` was rescued by its `max(1)`; `sinh` was not.) `wide` now gives such an end `f64::MAX` (`f64::MIN` for an upper end of `-inf`): the true value is a real past it. The fork's `sm_Wide` has the defect too. So difftest `t_interval::r_wide` carries a `pin_defect` (`pin_defects::r_wide`) that holds scx to the new ends on those inputs and compares the pin everywhere else. Choices:
- For: the fix is in `wide`, the one place every overflowing end passes, not in `sinh_cosh` alone.
- Against: `ring::wide` is the fork's function, so it now differs from the pin on infinite inner ends. That is a correction by truth over pin, recorded as a pin defect.

Other choices:
1. **Proved, not measured.** For: the bounds exist and are written out in research 70. The widening margin is a factor of 4.5 over the 1-ulp bound, so the argument does not hang on a tight constant. Against: the proofs are on paper; a wrong bound in research 70 would carry through. The mitigations are the CORE-MATH worst-case tests (0 misrounded, `fmath_worst.rs`) and `trig_enclosure.rs` at the same inputs.
2. **No `atan` in `Trig`.** `atan x` is `atan2` over the box `x` by `[1, 1]`, which the truth test checks. A separate `atan` saves two of four corner evaluations; that is for TE1 to ask for if it measures a need.
3. **Huge arguments stay `[-1, 1]`.** Above about `7e15` (where `q`'s critical-point count leaves 2^52) the sine and cosine give `[-1, 1]`: sound but loose. No tooth angle comes near.

Tests:
- New file `scx-num/tests/trig_enclosure.rs`, 7 tests (none removed). The truth is `scx_testkit::mp`'s correctly rounded value, decided at up to 4096 bits by interval arithmetic and independent of `fmath`. An enclosure must reach that value's neighbour on each side, or a bound the function cannot pass.
  - At CORE-MATH's worst cases for `sin`, `cos`, `atan`, `atan2`, `sinh` and `cosh` (about 1,000 inputs each, the ones `fmath_worst.rs` checks), each input is tried as a point interval and as the interval of its two neighbours. Sine and cosine also count how many enclosures are narrower than `[-1, 1]`.
  - Every critical point `k pi/2` for `|k| <= 3000` reaches its `±1`, and the other function holds 0 there.
  - `sinh`/`cosh` of `[711, 712]` and `[-712, -711]` give `[MAX, inf]`, `[-inf, MIN]` and `[MAX, inf]`, and a point just past overflow holds.
  - 600 random intervals (centres `1e-6` to `1e4`, widths from an ulp to several turns) hold the sampled true values.
- `tests/enclosure.rs`'s note on `acos_s`/`sin_cos_s` said "the C library's result … an assumption on the library, tested here, not proved". It now points to `fmath` and this argument.

Count: `wide` gains two comparisons with predictable branches per call (four per `Ivl` `sin_cos` or `sinh_cosh`, which call `wide` twice); no other work is added, and the proof changes no code. Timing of `Ivl` `sin_cos` and `sinh_cosh` over 4M intervals, release, the light lane on a loaded machine, two alternating before/after runs, best round: `sin_cos` 60.1 / 53.6 ns, `sinh_cosh` 53.2 / 47.9 ns; round-to-round spread was about 10%, so the change is below what this machine can resolve. The same sums in every run. The new truth tests take 2.1 s at most (the `atan`/`atan2` file, the multi-precision references).

## 16. TE1 as built (11-29)

New crate `scx-teeth` (layers.txt after `scx-planar`, before `scx-dxf`), depending on `scx-num` and `scx-nurbs`. Derived from the pin's `teeth/involute.rs` (headers record the changes); the series module and its test are written here.

Public API.
- `series`: `inv(a) = fmath::tan(a) - a` and `roll_angle(u) = u - fmath::atan(u)` in f64 (re-exported at the root); `inv_over<T: Trig>` and `roll_angle_over<T: Trig>`, which take the series when `ends()` is a range (not one point) inside `[-1/4, 1/4]` (`SERIES_REACH`) and the closed form otherwise.
- `InvoluteRack { module, teeth: u32, pressure_angle (radians), addendum, dedendum, shift, tip_round, thinning }` with `cut() -> Result<RackCut, TeethError>`. `RackCut` holds the worked-out tooth: `pitch_radius`, `base_radius`, `pitch`, `tip_radius`, `root_radius`, `tooth_thickness`, `is_undercut`, `tip_half_angle`, `half_angle_at(R) -> Result`, `flank_height(R)`, `flank() -> Flank`, `fillet() -> Fillet`.
- `HubSpaces { module, teeth, pressure_angle, space_width, minor_radius, major_radius, fillet_radius }` with `form() -> Result<HubForm, TeethError>`. `HubForm`: the circles, `half_at_base`, `half_at_minor`, `form_radius`, `rolls`, `round_centre`, `flank() -> HubFlank`.
- `Flank` (by the rack point's height `v`), `Fillet` (by the angle of rolling `phi`) and `HubFlank` (by the length unwound `L`): each a `CurveFn<2>` with one evaluator generic over `T: Trig` (no other bound, so SK0's trait split does not touch it), `breaks() = &[]`, and an f64 `point`.
- `TeethError::Refused(TeethRefusal)` (with `kind()` = `ErrorKind::Refused`), `TeethRefusal` with `OutOfRange { what: Quantity, value, low, high }`, `Overflow` and eleven geometric causes, and `Quantity` naming the thirteen numbers.

Decisions, with the case for and against.
1. **The pressure angle is on the whole open quarter turn `(0, pi/2]` in radians, not the pin's `[1°, 50°]` in degrees.** For: both ends are geometric: at 0 the rack's flanks are vertical and the cotangent in the flank is infinite; `FRAC_PI_2` is below `pi/2` as a double, so the base circle never shrinks to a point, and every steep angle that cannot be cut is refused by its cause (89° and `FRAC_PI_2` are `TipRoundsOverlap` with the usual tool). Against: angles above 50° are untested in practice and reach a regime (long, nearly radial flanks) the pin never produced; nothing there is wrong, only unusual. Radians because the crate's other angles are radians; a caller with degrees converts once.
2. **The pin's caps that were not geometric are gone** (module ≤ 1000, addendum/dedendum/shift/round ≤ 5 modules, `MAX_TEETH`, `MAX_LENGTH`), with **`Overflow`** for sizes past the doubles' range. For: R8 puts counts on the Budget, and TE1 runs no loop that needs one; the geometric refusals catch every shape that cannot be cut (a tall addendum is `PointedBelowTip`, a deep dedendum `RootInsideAxis`). Against: `Overflow` is a representational refusal, not a geometric one; it is the one non-geometric cause, kept because the alternative is a NaN in a public number. Two teeth deep enough to reach the axis are refused as `RootInsideAxis` (the pin refused any count below 3); a single tooth that can be cut is accepted.
3. **No slacks on the comparisons.** The pin's `1e-9 m`, `1e-12 r` and `1 + 1e-12` are gone; every refusal is an exact comparison of closed forms. Against: a case on the boundary flips with the last bit; that is the truth of the doubles given, and TE2's Krawczyk join decides what it needs with intervals.
4. **The flank stays in the pin's rack parametrization** `R(phi)(r + v, v cot a)`. It has no cancellation near the base circle (it is trigonometric in a linear `phi` and linear in `v`), so it needs no series, and its enclosures hold the f64 points (tested). The hub flank is polar, `sqrt(L^2 + rb^2) (cos psi, sin psi)` with `psi = c - roll_angle_over(L/rb)`. For: the Cartesian form `R(c - u) rb (1, u)` adds about `2 w sin` of the turn's width near the cusp, while the polar one with the series is 26,000 times narrower at `L = 1e-3` (7.6e-11 against 2.0e-6, measured). Against: two forms of one involute in one crate.
5. **The series hold derivatives through a jet.** The tail term `Theta a^k + D (k(k-1)/2) a^(k-2) (a - c)^2` holds the value and both derivatives of the tail for any jet of the argument (the proof is in `series.rs`'s module doc; a test pushes `t` and `t^2` through and checks against the derivatives in closed form). Against: the second term widens a jet's value by `d k(k-1)/2 |a|^(k-2) (a - c)^2`, which is far below the tail itself (`k >= 23`).
6. **The branch is chosen by `ends()` alone, with no label.** f64 and any ring of one point never take the series (`lo < hi` fails), so the f64 generic form is the closed form (`s/c - a`, within 2 ulp of `inv`, tested), and an `Ivl` or jet takes it only inside the reach. Against: an `Ivl` of zero width takes the closed form; it is then exactly the f64 value, which is right.
7. **The f64 `inv` keeps `tan a - a`.** On `[1°, 50°]` the subtraction is exact (Sterbenz), so the error is at most half an ulp of `tan a` (written bound, tested at 4,001 points against a double-double Taylor reference: worst 0.500 ulp of `tan a`, 3,449 ulp of `inv` itself near 1°). Against: relative accuracy near 1° is about 4e-13. No output depends on more (the flank does not use `inv`; the tip half angle and hub half angles add it to numbers near 1).
8. **The test reference is built in the test file** (Taylor series summed in double-double to `1e-40`), as §4.7's last row allowed instead of a named external tool. It is checked against two hand values. Against: it shares no code with the crate but its double-double arithmetic is the test's own; an error there would show as a disagreement with the half-ulp bound, which it does not.
9. **`tip_round`, `module` and `thinning` are plain `f64`** (lengths in model units, as 01's units rule keeps geometry); `teeth` is a `u32`. Against: a `Length` type would catch mixed units at the call; none of the crate's neighbours uses one.
10. **The undercut tooth is untrimmed in TE1.** The flank starts on the base circle at `v_base = -r sin^2 a`, and the fillet runs to the rack flank's tangent point; where they cross (and the fillet separation proof) is TE2's. `NoFlankLeft` is decided in closed form, `|P(v)|^2 = (r + v)^2 + (v cot a)^2` against the tip radius, and the tip half angle is the closed form `s/(2r) + inv a - roll_angle(sqrt(ra^2 - rb^2)/rb)` rather than the angle of a computed point.
11. **The fillet uses `sqrt(w^2 + vc^2)`, not `hypot`**: `hypot` has no `Trig` form, and the values are lengths of model size where overflow cannot occur once `cut()` has checked them finite.
12. **No Budget in TE1**: no loop in the crate runs on data. The pin's `MAX_*` counts that cap work belong to TE3's loops.
13. **`scx-planar` is not yet a dependency**: TE1 uses nothing of it (cargo warns on an unused one); layers.txt already orders `scx-teeth` above it for TE3's outline.

Tests (19; `tests/involute.rs` 13, `tests/series.rs` 6). Truths: the circles and thickness in closed form over ten cases (`rb = m z cos a / 2`, `s = m(pi/2 + 2x tan a) - thinning`); `inv(20°)` and its monotony; the flank in polar form is the involute at every sample (`angle = s/(2r) + inv a - inv(acos(rb/R))`, 1e-11), `half_angle_at` and `flank_height` agree; the flank normal is tangent to the base circle at every sample (`|P . T| = rb` from the jet's first derivative); each piece's `Ivl` enclosure holds its points over eight sub-ranges; the fillet meets the flank with a continuous tangent where the tooth is not undercut; a sharp rack undercuts exactly below `z_min = 2(h - x)/sin^2 a` (four racks, teeth 3 to 79); the rack rolled past the shaft touches every flank and fillet point and never passes through (the test's own rack model, 4,000 steps plus a ternary refinement) and cuts away an undercut flank's foot; every refusal by its cause (17 rack, 10 hub). The hub flank's involute form, end radii and normal tangency, and its enclosure narrower than the closed form near the base circle. Series: f64 `inv` within half an ulp of `tan a` on `[1°, 50°]`; f64 generic forms against the functions; the enclosures hold the reference and are narrower than the closed form's at 15 start/width pairs inside the reach (`a = 1e-3`, width `1e-6`: 1.0e-12 against 2.0e-6); across zero; past the reach the closed form bit for bit; jets hold the derivatives.

From the pin's `teeth/tests/involute.rs`: the circles, `inv`, the polar-form check, the fillet's smooth join, the rack model and the refusals were ported as truths; the outline, hub-from-shaft (`hub_for`) and fillet-proof tests are TE2's and TE3's.

Measured (release, server build machine, one flank point, 2 million points; throwaway timer, not committed): one flank point is 30 ns in f64, 108 ns over an `Ivl` (3.5 times) and 728 ns as a `Jet2` (value and two derivatives, 24 times); a fillet point 24 ns and 117 ns; a hub flank point 59 ns and 161 ns with the closed form, 467 ns over an `Ivl` where the series is taken (2.9 times the closed form, for an enclosure 26,000 times narrower). Steady rounds 2 to 4 of 5; the machine was loaded (load 42), so the absolute numbers are high and the ratios are the useful part. The pin's hand-written `bend`/`held` enclosures are replaced by the generic `Ivl` path; the count of interval evaluations is TE2's to measure against the pin's 4,296.

Open questions:
- Whether the pressure angle should stay on the whole quarter turn (decision 1) or keep a documented practical range in the ops layer only.
- Whether `Overflow` should be one of `TeethRefusal`'s causes or a separate `TeethError` kind (decision 2).
- TE2 should decide whether the external flank near the base circle (undercut cusp) wants a polar evaluator as the hub flank has; the rack form has no cancellation there, so measured widths suggest not.

## 17. DX9 as built (11-29)

`scx_planar::{join, simplify}` (module `join.rs`), the step between a reader's loose pieces and `Region::new`. Nothing in `scx-dxf` or the sketch crates is touched.

### 17.1 What exists

- `join(pieces: &[Segment], res: Resolution) -> Result<Joined, JoinError>`. `Joined { chains, joins }`. A `Chain` holds `segments` (in order, each starting exactly where the one before ends), `members` (`Member { piece, reversed }`, the input index and whether the chain runs it backwards) and `closed`. A `Join` holds the two `EndRef { piece, end }`, the `gap` (the distance between the two ends as given) and `at` (the point both became).
- `simplify(segments, dist: Length, closed: bool) -> Simplified { segments, complete }`.
- `JoinError::NotFinite { piece }` (kind `Refused`, name `join_not_finite`). Nothing else refuses: pieces that do not join are returned open.

### 17.2 Rules

- **The gap is the resolution** (`Resolution`: how close two things must be to be one), so it has no default and no clamp of its own: the caller passes the resolution it will build the region at. The pin's fixed `1e-4` mm default and `1e-9..10` clamp live in the application.
- **Nearest first.** Candidate end pairs (two pieces' ends within the gap) are taken in order of distance, then end index. Each end joins at most one end. An end with several candidates takes the nearest free one and the rest stay open, so a T is not a join.
- **A pair closes a chain or connects two.** A piece never closes on itself (its own two ends), and a circle has no ends; a whole circle is a closed chain of one with no joins.
- **Joints made exact.** The two ends become their midpoint (computed from the lower end index first, so both sides get the same bits), so a joined chain closes at any resolution, `Region::new` included. Each end moved by half the gap at most. For: `Region::new` snaps the next start to the previous end anyway, and the exact joint makes the chain independent of the resolution it is later built at. Against: an arc's end moves off its circle by up to half the gap, and `Region::new` still checks the arc against its resolution (`EndOffCircle`).
- **Order does not matter.** The pieces' order and directions change only the order of chains and the direction each runs (the least piece of a chain runs forward). The joints are the same points.
- **Simplify** replaces each run of lines that meet end to end (the end of one is exactly the start of the next) by Douglas-Peucker's fewest vertices, so every input vertex, and every point of every input edge, is within `dist` of the output. Arcs and circles are kept and end a run. A closed loop of lines only is split at its vertex farthest from the first, so the loop keeps at least three corners; a loop that would drop below that is left as given. A `dist` that is not positive and finite changes nothing. The pin's work budget is kept (64 distance tests per vertex plus 100,000); a run past it is kept as drawn and `complete` is false.

### 17.3 Decisions, for and against

- **Exact joint test is `hypot <= gap`, not exact arithmetic.** For: the gap is a modelling tolerance, not a predicate on exact geometry. Against: a pair whose true distance differs from the gap by the last bit may fall either side. 3-4-5 ends at gap 5 join (the test), and the report names the rounded distance.
- **Joined by a grid of the gap's size.** For: O(n log n) for the usual drawing. Against: many ends within one gap of each other (a thousand pieces ending at one point) cost their square in candidate pairs. A drawing like that is a defect to report, and the pin's fixed-gap merge has the same shape.
- **Joining is by ends only, never to the interior of a segment.** A T-junction stays open; splitting a segment at a meeting is `scx_planar::crossings`' job.
- **No direction is read from a reader.** Pieces may be reversed freely, as DXF has no direction.

### 17.4 Tests (`scx-planar/tests/join.rs`, 13)

- `ends_within_the_gap_join_and_ends_outside_do_not`: the pin's gappy square (ends miss by 5e-5): at 1e-4 one closed chain with four joins; at 1e-6 only the exact corner joins.
- `the_gap_is_inclusive_and_each_join_reports_its_distance`: ends 5 apart (3-4-5) join at gap 5 with `gap == 5` and the midpoint, and not at 4.999.
- `a_joined_chain_has_exact_joints_and_builds_a_region_at_any_resolution`: every joint equal to the bit, `Region::new` at 1e-9 area 100, where the input itself is `Open`.
- `order_and_direction_of_the_pieces_do_not_change_the_chain`: 40 seeded shuffles and reversals give the same four joint points, the least piece forward, and a region.
- `arcs_circles_and_open_chains`: a D (line and semicircle) closes, a circle is a closed chain of one, a stray pair is an open chain.
- `a_piece_never_closes_on_itself_and_a_t_takes_only_the_nearest`.
- `a_piece_that_is_not_finite_is_refused`.
- `a_straight_run_becomes_one_line_and_gaps_and_arcs_end_a_run` and `douglas_peucker_keeps_the_ends_and_what_the_distance_cannot_reach` (the pin's two simplifier tests).
- `every_input_point_stays_within_the_distance`: 30 seeded noisy runs at three distances, every vertex and every edge midpoint within `dist` of the output, fewer segments, ends kept, pieces meeting.
- `a_closed_loop_keeps_three_corners_and_its_seam_is_not_special`, `a_distance_that_is_not_positive_changes_nothing`, and `join_then_simplify_then_a_region` (400 loose pieces of a circle of radius 20, joined, thinned within 0.01, and built).

### 17.5 Added work

Nothing existed before in `scx-planar` (the pin does this in the application). Release build, throwaway timer in an uncommitted test (not committed), mean of 20 calls, a ring of `n` loose line pieces whose starts are nudged by 1e-6, joined at 1e-4 and then thinned within 0.01 (the ring has radius 20 and keeps 128 segments at every `n`):

| n | `join` | `simplify` |
|---|---|---|
| 400 | 227 us | 39 us |
| 4,000 | 2.50 ms | 405 us |
| 40,000 | 26.2 ms | 3.88 ms |

Both are linear in `n` (about 0.6 us per piece to join, 0.1 us per vertex to thin) on a drawing whose ends do not pile up.

Open questions:
1. The reader (DX1) reports units and layers, and a caller chooses the resolution. Whether pieces from different layers may join is the caller's (it passes one layer's pieces).
2. Joining an end to another segment's interior (a T) is not done here.

## 18. DX8 as built (11-29)

`scx_planar::{Seg2, Loop2, Bezier, MAX_BEZIER_DEGREE, MAX_BEZIER_CTRL, ProfileError}` (module `profile.rs`) and `scx_planar::{loop_circle, loop_ellipse, conic_ellipse, LoopCircle, LoopEllipse, DirectedEllipseArc}` (module `recognition.rs`), ported from the pin's `prism/{profile,recognition}.rs` for DX3 to import. `EllipseArc2` (DX6) and every item DX2 reads are untouched; the change is additive (two modules, two `mod` lines, exports).

### 18.1 What exists

- **`Seg2`** (`#[non_exhaustive]`, `Copy`): `Line { a, b }`, `Arc { centre, radius, start, sweep }` (angles in radians, positive sweep counter-clockwise), `Cubic { p0..p3 }`, `Conic { a, apex, b, w }` (a rational quadratic with end weights 1) and `Bezier(Bezier)`. Points are `Point2`. `start()` and `end()` give `Option<Point2>`: `None` for an arc whose centre, radius or angles make a non-finite point. `reversed()` and `is_line_or_arc()`.
- **`Bezier`**: degree 1 to `MAX_BEZIER_DEGREE` (9), checked by `Bezier::new(&[Point2])` (`ProfileError::BezierDegree`, kind `Refused`). The tail past the degree is zero, so equality is the controls'. `degree()`, `controls()`, `start()`, `end()`, `reversed()`.
- **`Loop2 { segs }`** with `reversed()`. A loop of segments, each assumed to start where the one before ends: nothing is checked here.
- **`loop_circle(&Loop2) -> Option<LoopCircle { centre, radius }>`**: one directed turn of arcs on exactly one centre and radius, with the joins and the accumulated sweep agreeing at the stored angles' floating-point resolution. No trigonometric endpoint and no world-space tolerance.
- **`loop_ellipse(&Loop2) -> Option<LoopEllipse { centre, major, ratio }>`**: one turn of an ellipse from conics. Four pieces of weight `1/sqrt 2` keep the pin's common-parallelogram rules; any other partition needs exact stored joins and reconstructs one fixed ellipse, with the vertices and tangent controls fitting cells no larger than half an ulp of the local semi-extent and the required weights inside their stored rounding cells. The major axis has `x > 0` (or `x = 0`, `y > 0`) by convention.
- **`conic_ellipse(a, apex, b, w) -> Option<DirectedEllipseArc { centre, major, ratio, start, end }>`**: the ellipse one conic lies on, with a directed, unwrapped parameter interval (`end < start` runs clockwise), for `1e-9 < w < 1 - 1e-6`, after a certificate that the local displacements are not lost to rounding. The ratio is never clamped.
- The double-double `EllipseScalar` with its outward radius (`plus`, `times`, `divided_by`, `square_root`, `sign`, `rounds_to`, `fits`) and `ellipse_local_resolution` are crate-private, the home DX3's representability test imports.

### 18.2 Decisions, for and against

- **`Option`, not a typed cause.** Each function answers "recognised" or "keep the original pieces" and the pin has about sixty places that answer `None`. For: a caller never acts on why (it keeps the piece), and a cause per site would be sixty variants no caller reads. Against: a refusal says nothing about itself; DX3's `PathRefusal` causes are for admission (bad input), not for a recognition miss, so the two stay apart.
- **`DirectedEllipseArc` is a new type; `EllipseArc2` is not reshaped.** `EllipseArc2` is counter-clockwise with a sweep in `(0, 2 pi]` and DX2 reads it. The recognition needs a direction and an unwrapped end. For: DX2 and DX6's tests stay as built. Against: two ellipse-arc types until DX3 maps one to the other; DX3 decides the ordering at its call (it swaps `start` and `end` for a clockwise arc, as the pin does).
- **`Seg2` is data as the path gives it; `Bezier` is checked.** For: `Seg2::Bezier { n, p }` with any `n` and an unused tail would need `start`/`end` to fail (the pin returns `Vec2::UNDEF`), so the degree is validated once. Against: DX3's admission of degrees 4 to 9 (cubics are a variant of their own) is a policy it still states.
- **`start()`/`end()` are `Option`**, not a NaN point, for the pin's `UNDEF`.
- **libm replaced by `scx_num::fmath`** (`sin`, `acos`, `atan2`, `hypot`, `sin_cos`) and the FMA by `eft::fma`, so the recognition is the same on every target; the bits can differ from the pin's in the last place, so the tests judge by closed forms (1e-12) and exact stored-value rules, not by the pin's outputs.
- **Not ported**: `certified_round_wall_turn` (a producer's helper for extruded walls, not read by arc conversion); `Seg2::{cubic_contains, spans, point_at, homogeneous}`, `Loop2::{signed_area, is_closed}` and `Region2` (areas are `Region`'s; DX3 reads none of them).

### 18.3 Tests (`scx-planar/tests/recognition.rs`, 13), against closed forms

- `a_bezier_has_a_degree_from_one_to_nine`, `segments_report_their_ends_and_reverse`.
- `a_loop_of_arcs_forming_a_circle_is_that_circle`: 1 to 4 arcs, three centres and radii (to `1e12` at `(1e12, -1e12)`), six start phases, every rotation and both directions, and phases from different turns.
- `what_is_not_a_circle_is_not_recognised`: gaps, overlaps, retracing, opposite senses, a doubled or four-times-wrapped turn, a line in the loop, sweeps of 0, past a turn by `1e-13` and non-finite, non-finite starts and radii, a radius one ulp off, a centre `1e-15` off, and the `2^49` phase where a rounding cell must not close an 0.125 rad gap.
- `four_quarters_on_conjugate_diameters_are_their_ellipse` (area `|u x v|` and the implicit equation on 5 points per quarter) and `quarters_that_are_not_an_ellipse_are_refused`, including the `2^52` asymmetry.
- `an_ellipse_in_unequal_pieces_is_recognised_through_every_rotation_and_direction`: `x^2/225 + y^2/400 = 1` in three and four pieces on integer controls, major `(0, 20)`, ratio `3/4`, at three centres (to `2^52`), two scales, rotated and reflected, and the inclined form with major `(80, -60)`.
- `distinct_supports_gaps_retracing_and_repeats_are_refused`, `large_world_coordinates_use_local_cells`, `hostile_partitions_are_declined` (weights, non-finite controls in every position, scales 0, `1e-200`, `1e200`, collinear controls, an antipodal first piece).
- `a_conic_gives_its_ellipse_with_the_direction_it_runs` (a thin ellipse keeps its `5e-13` ratio) and `a_conic_at_weight_w_is_the_ellipse_of_its_quadratic` (the closed forms for `w` = 0.2, 0.5, 0.6, 0.8 on `(0,-2)`, `(4,0)`, `(0,2)`, and the rotated, scaled, mirrored `w = 3/5` case).
- `a_conic_that_is_not_an_ellipse_or_not_resolved_is_declined`: 16 weights at and past the guards, non-finite controls in every position, degenerate and overflowing controls, a very small real ellipse (a conservative miss), and the `2^52` lost-displacement cases.

Ported: the pin's recognition tests (`tests.rs:1482-2600`) for these three functions. Not ported: the nine area and arithmetic tests of `EllipseScalar` (`2482-2650`), which belong with DX3's certificate that reads it.

### 18.4 Added work

Nothing existed before (the pin does this in the kernel's prism). Release build, throwaway timer in an uncommitted test (not committed), mean of 20,000 calls (200,000 for `conic_ellipse`):

| call | time |
|---|---|
| `loop_circle`, 1 arc | 637 ns |
| `loop_circle`, 4 arcs | 536 ns |
| `loop_circle`, 1,000 arcs | 56.6 us |
| `loop_ellipse`, 4 quarters (`1/sqrt 2`) | 64 ns |
| `loop_ellipse`, 4 general pieces (`x^2/225 + y^2/400 = 1`) | 45.4 us |
| `conic_ellipse` | 1.0 us |

The quarter case is a few comparisons; the general case runs the double-double reconstruction per piece (about 11 us each). `loop_circle` is linear (57 ns per arc): its first call includes one cold start.

Open questions:
1. DX3 maps `DirectedEllipseArc` to its ordered `(t0, t1)` as the pin does; if DX2 wants the same direction on `EllipseArc2`, that is a separate change.
2. `ellipse_local_resolution` and the `EllipseScalar` operations are crate-private until DX3 reads them.

## 19. DX3 as built (11-29)

Arc conversion, the scalar-encoding certificate, conservative bounds and the planar transforms, in `scx-planar`: `arc_conversion.rs`, `bounds.rs` and `transform.rs`, ported from the pin's `prism/{arc_conversion, bounds, bounds/bulges, transform}.rs` on DX8's types. `EllipseArc2` and everything DX2 reads are untouched; the change is additive (three modules, `mod` lines and exports, and a `pub(crate)` on DX8's `Vector2` helper trait).

### 19.1 What exists

- **Conversion.** `path_shapes(PlanarPath, PathStyle, ScalarEncoding) -> Result<Vec<PathShape>, PathRefusal>`, with `admit_path`, `admit_piece`, `exact_piece` and `recognized_path` as the pin splits them. `PathShape` is `Line`, `Circle`, `Arc` (degrees, counter-clockwise), `Ellipse` (centre, major, ratio, `t0`, `t1`), `Spline` (degree, clamped knots, controls, optional weights; original values kept) and `BulgedPolyline` (`Vertex { at, bulge }`, `closed`). `PlanarPath::{Open(&[Seg2]), Closed(&Loop2)}`; `PathStyle::{Exact, Polyline, Arcs { tolerance: Resolution }}`.
- **The certificate.** `ScalarEncoding { length, dimensionless, min_ellipse_ratio, turn_snap_radians }` is the caller's round trip: a result is accepted only when what the writer would decode is still distinct, positive and finite where it must be. The arc-degree certificate (`arc_degrees_certified`, on `EllipseScalar` double-doubles and the enclosure of `180/pi` by `16 atan(1/5) - 4 atan(1/239)`) bounds the degree conversion by one canonical turn's roundoff (`gamma_2 * 360`), so an unreduced phase cannot enlarge it, and also certifies the directed span, so a wrap cannot select a different arc.
- **Packing.** An arc is packed into a polyline bulge only when the support residuals of the serialised vertices and bulge are within `gamma_21` (centre) and `gamma_19` (radius), by interval arithmetic with outward ulps; otherwise the arc is written exactly. An arc past a half turn is split at its midpoint angle and both halves must qualify.
- **`PathRefusal { piece: Option<PieceRef { index, total }>, cause: PathCause }`**, `PathCause` `#[non_exhaustive]` with 29 variants (each pin reason string is one), `kind()` (the four budgets `Exhausted`, the rest `Refused`), `name()` and a `Display` that keeps the pin's words. The piece is always the original index, also after a split.
- **`bulge_arc(Vertex, Point2) -> Result<Seg2, BulgeError>`**, the writer's reading: `|b| <= 1`, so a half turn at most. `BulgeError::{NotFinite, Straight, PastHalfTurn, ZeroChord, Geometry}`. `bulged_edge_points` gives the ends and the directed cardinal extrema (at most six points).
- **Bounds** (`Bounds { min, max }`): `supporting_circle`, `point_bounds`, `ellipse_bounds` (outward L1 axis bounds) and `bulged_bounds(vertices, closed, max_vertices, max_work)` (whole supporting circles, interval arithmetic that refuses nonzero subnormals, work charged before the scan). `BoundsRefusal { cause: BoundsCause }`, 18 causes.
- **Transforms**: `scale_point`, `scale_value`, `transform_anchor` and `transformed_point` (one rounding by `eft::fma`), `scaled_positive`, `scaled_axis`, `chord_coordinates`.
- **The writer's field checks**: `arc_fields_finite`, `axis_nonzero`, `finite_span`, `finite_degrees`, `distinct_degrees`, `ellipse_support` (`EllipseSupport::{Valid, InvalidMajor, CollapsedMinor}`).

### 19.2 Decisions, for and against

- **Typed causes, one enum for conversion and another for bounds.** The pin shares `PathRefusal { reason: String }` for both and its tests compare strings. For: a caller matches a cause; the two domains have different budgets. Against: 47 variants in all; each is one pin reason, none is new.
- **The resolution replaces the `1e-9` mm floor** by `PathStyle::Arcs { tolerance: Resolution }`: a `Resolution` is finite and above zero by construction, so the check the pin made (`tolerance_mm >= 1e-9`) has nothing left to refuse. For: the tolerance is the caller's modelling choice, in the unit the kernel already uses for "one place". Against: a tolerance of `1e-300` is admitted (it only labels an upstream fit; `admit_path` reads nothing else from the style).
- **The writer-side `bulge_arc` refuses `|b| > 1` and is kept apart from DX2's reader**, which takes any bulge. They share no function. For: a writer states a bulge only up to a half turn (an arc past it is split first, as `polylines` does); a reader has no such limit and must read what is written. Against: two bulge-to-arc constructions in the workspace. They differ in domain, and a reader's is a few lines.
- **`PathShape` is not generic** over the vector type. The pin made it generic for a field-for-field record conversion; here the record layer reads `PathShape` as it is.
- **The pin's `Seg2::Bezier { n, p }` degree check** (4 to 9, because a cubic is its own piece) stays in admission as `PathCause::BezierDegree`; `Bezier` itself (DX8) accepts 1 to 9.
- **libm replaced by `fmath`** (`tan`, `atan`, `sin_cos`, `atan2`, `hypot`) and `mul_add` by `eft::fma`, so every number is the same on every target. The certificates do not assume a libm accuracy (the intervals enclose the real arithmetic on the stored `f64`s), so the change does not weaken them; the tests judge by closed forms and exact rules, not by the pin's bits.
- **Not ported**: `PlanarPath` fitting (the pin's caller fits; `PathStyle::Arcs` only labels it), and the pin's `Region2`, areas and member code that share its `tests.rs`.

### 19.3 Tests

`tests/arc_conversion.rs` (17): the pin's twelve `arc_conversion_regressions` with their refusals as causes (a tiny arc and a collapsed wire angle; a large phase for both orientations; the source addition residual; quadrants, wraparound and small arcs in exact degrees; a refused line end; polylines and centres as the encoding writes them; a one-sided angle refusal; a refused ellipse parameter keeps the rational controls; a translated conic at `2^52`; a refused spline control; non-finite decoded scalars; the directed cardinal extremum), and closed-form cases beyond them: a bulge `tan(pi/8)` is the unit circle's quarter, a negative bulge runs clockwise, a semicircle has bulge 1; the writer's bulge refuses zero, past 1, a zero chord, non-finite and an overflowing support; a closed loop of arcs converts to its circle and four conic quarters to their ellipse (semi-axes 5 and 2 about `(3, -2)`, ratio 0.4, `t0 = 0`, `t1 = 2 pi`); a closed square of lines is one closed polyline and a gap opens it; admission names the original piece for eight causes, the arc style admits any positive resolution, and the budgets are `Exhausted`.

`tests/bounds.rs` (7): the circle's box against its closed form widened by one ulp, an ellipse's box containing 720 points of the ellipse and meeting the L1 bound, a bulged polyline holding the whole circle (a semicircle of bulge 1 gives `[-1, 1]` in `y`), each refusal domain named, the pin's chord-coordinates case, and the one-rounding FMA transform.

`src/recognition_scalar_tests.rs` (4, in the crate because `EllipseScalar` is crate-private): the pin's four `EllipseScalar` arithmetic tests (the pin has four; DX8's note counted nine, which were these four and its recognition cases) against closed forms: exact dyadic residuals are retained (`(1+2^-27)(1-2^-27) = 1-2^-54`), quotients and roots are certified (`1/3` with its `1/(3 * 2^54)` correction between two dyadics), uncertainty and subnormal underflow are refused or enclosed, and the weight cells are asymmetric about a power of two.

### 19.4 Added work

Nothing existed before; the pin does this in the application. Release build, throwaway timer in an uncommitted test (not committed), mean of the calls:

| call | time |
|---|---|
| `exact_piece`, a line | 14 ns |
| `exact_piece`, an arc (the degree certificate) | 1.75 us |
| `exact_piece`, a conic to its ellipse | 1.20 us |
| `path_shapes`, a closed loop of 4 arcs to a circle | 0.77 us |
| `path_shapes` `Exact`, 100 / 1,000 arcs | 177 us / 1.81 ms |
| `path_shapes` `Polyline`, 100 / 1,000 arcs | 256 us / 2.97 ms |
| `bulge_arc` | 62 ns |
| `bulged_bounds`, 1,000 vertices | 442 us |

So a conversion costs about 1.8 us per arc (the certificate's double-double work, 1.75 us) and 3.0 us per arc when packed into a polyline (it adds the support residual intervals); both are linear. `bulged_bounds` costs 0.44 us per bulged edge.

Open questions:
1. DX4 chooses the real `ScalarEncoding` for DXF (a decimal spelling's round trip) and the `PathStyle::Arcs` fitter's place; neither exists here.
2. `PathShape::BulgedPolyline` keeps the pin's rule that a closed run takes the closing flag only when its first vertex is its last end, bitwise; a path whose arcs end on computed points never closes. A writer that wants those closed passes the stored ends through `scx_planar::join` first (DX9).

## 20. TE2 as built (11-29)

`scx-teeth` now trims an undercut tooth where its root fillet crosses the flank, and proves the root fillets apart. It depends on `scx-algo` for Krawczyk's operator (layers.txt already orders `scx-algo` below it). New modules `join.rs` (derived from the pin's `Cut::crossing`) and `separation.rs` (derived from `involute.rs`'s separation proof and `bound.rs`), both at 03e16c9e; headers record the changes.

Public API.
- `InvoluteRack::cut(&self, budget: &mut Budget, stop: &Stop) -> Result<RackCut, TeethError>` (TE1's `cut()` took nothing). It works the tooth out, joins it, then proves the separation.
- `RackCut::join() -> Join`. `Join::Tangent { phi, v }` is the rack flank's tangent point in closed form. `Join::Crossing { phi, v, proved: [Ivl; 2] }` is the middle of the box proved to hold the one root. `Join::at() -> (phi, v)`. `#[non_exhaustive]`.
- `RackCut::flank()` and `fillet()` are trimmed at the join: the flank runs from the join's height, the fillet to the join's angle.
- `TeethError` gains `NotProved(Proof)` (kind `Unsupported`), `Exhausted` and `Stopped`, with `From` for scx-num's budget types. `Proof` is `{ Join, FilletSeparation }`. `TeethRefusal` gains `NoJoin`, `CutThrough` and `FilletsCross`.

How the join works.
- The unknowns are the fillet's angle of rolling `phi` and the flank's height `v`. The search box is every angle of the fillet × the heights from the base circle up to the height its largest radius reaches (closed form over `Ivl`).
- Boxes go on a stack, the box of least angle first. Each box is first narrowed: the flank's height at a radius is closed form on the flank's side of the cusp, `v = (sqrt((1 + k^2) q - k^2 r^2) - r)/(1 + k^2)`, `k = cot a`. So `v` is cut to the heights at the fillet's radii `q = |F(Phi)|^2` over the box's angles. The box is dropped where no height is left, or where the two pieces' polar angles over it differ by an amount strictly between 0 and 6 (that is not a whole number of turns).
- On the narrowed box, widened by an eighth on each side, `G = F(phi) - P(v)` is evaluated as `Jet2` and Krawczyk's operator is formed about the middle.
  - Dropped if `G` misses zero or `K ∩ Y` is empty.
  - Proved if `K` lies strictly inside `Y`.
  - Otherwise cut to `K ∩ Y` when that halves it, else halved along the larger image.
- The least angle's proved root is the join. Its box is then tightened by the operator while it shrinks, at most 16 steps. `NoJoin` only when every box is dropped.
- `NotProved(Join)` when a box cannot be halved, when a proved root's box meets the edge of the whole box, or when two roots' angles overlap.
- Every piece evaluation (`Ivl` or `Jet2`) charges one unit and checks the stop.

Decisions, with the case for and against.
1. **The radius narrowing is what makes the 2×2 search cheap.** Without it, the fillet's long thin box in `(phi, v)` meets the flank's cusp. There `P'(v_base) = 0` and the Jacobian is singular. Over the 356 undercut cases of the corpus below, the plain search took median 484, p90 1,696 and max 123,526 units, and two cases ran past 200,000. With the narrowing: median 262, p90 442, max 2,640, none unproved. For: the narrowing is exact (closed form, outward-rounded) and adds no new kind of proof. The system the operator proves is still the 2×2 of the row. Against: `height_at` is a second form of the flank, by radius; it is used only to drop and cut boxes, never as the answer.
2. **The undercut is decided over `Ivl`.** `v_tangent - v_base` is formed from the same doubles. Where rounding cannot order the tangent point and the base circle, the tooth is not undercut and is joined at `(phi_tangent, max(v_tangent, v_base))`. This happens at exactly `z_min` (30°, depth 1.25, 10 teeth): the exact f64 compare called that tooth undercut by one ulp, and the crossing then sits at the cusp, where no proof can work. For: the fillet and flank points there meet within `1e-12 r`, which is tested. It replaces the pin's slack `1e-12 r` with the arithmetic's own uncertainty, a few ulps. Against: a tooth undercut by a few ulps is reported as not undercut. The undercut is within rounding, so either answer is the doubles' truth.
3. **The order of refusals differs from the pin.** The pin ran joined → separation → `NoFlankLeft` → `PointedBelowTip`. Here every closed-form refusal comes first, then the join, then `NoFlankLeft` on the join's height, then the separation. For: the cheap closed-form causes are named before any search. Against: an input that is both pointed and cut through is refused as `PointedBelowTip` here and as `CutThrough` by the pin.
4. **The separation proof is ported over the generic evaluator.** The wedge `0 < theta < pi/z` is tested over the fillet's stretch with the Taylor form about the middle, intersected with the end forms. A stretch is halved where neither proves nor refuses. `MAX_SEPARATION_PIECES` is gone: the budget replaces it.
5. **Budget and stop are parameters of `cut`.** The pin's fixed caps (4,096 scan steps, 200 bisections, the piece cap) are gone. A spent budget is `Exhausted` and a set stop is `Stopped`; the tests use `Budget::unlimited()`.
6. **The series are not used in the join.** See the measurement below.

Tests: 13 new, 32 in all (TE1 had 19): `tests/involute.rs` 13 → 20, plus 6 new unit tests.
- Truths:
  - The crossing lies on both curves inside its proved box: the box holds `(phi, v)`, the two enclosures over it overlap, the box is under `1e-12` in angle and `1e-12 r` in height, fillet points before the join are inside the tooth (`half_angle_at`) and just after are outside.
  - The join's pieces meet within `1e-12 r`. An undercut join is a `Crossing` above the base circle; any other is a `Tangent` with a smooth tangent.
  - A sharp rack just below `z_min` is joined with a proved crossing (three racks).
  - At exactly `z_min` it is joined at the flank's foot (three cases).
  - `z_min` itself stays TE1's test, teeth 3 to 79.
  - `NoJoin` only with every box excluded: a unit test where the flank's radii never reach the fillet's.
  - The cut-through boundary: four families bisected on shift; at ±1e-3 the kept tooth's fillet stays clear of the tooth's middle and the lost one's crosses it, by the test's own rolled-rack model. The bisection stops where the separation is `NotProved` within rounding of the touching shift.
  - A deeply undercut tooth is `CutThrough`.
  - A fillet near the wedge's edge is proved or named `NotProved`, never wrong.
  - The separation decides as dense sampling does, over 880 corpus cases: more than 600 checked, none differing.
  - A spent budget or a set stop ends the cut, the join and the separation.
- Also: the external tooth is exactly what the rack leaves, with whole trimmed pieces checked.
- Removed: none.

Measured: 880 racks (teeth 6 to 80, pressure angles 14.5° to 30°, shifts −0.8 to 0.8, tip rounds 0 to 0.4); release build, throwaway harness, not committed. Units are piece evaluations.
- **Join: 356 undercut racks.** Min 140, median 262, p90 442, max 2,640, mean 306. The pin's crossing is 4,296 point evaluations every time (4,096 scan steps and 200 bisections), each with a `half_angle` evaluation besides. That is about 16 times fewer evaluations at the median and 1.6 times fewer at the worst case. Each unit here is an `Ivl` or `Jet2` evaluation, and TE1 measured those at 3.5 and 24 times an f64 point. So at the median the join's arithmetic is about even with the pin's scan, and it returns a proved box instead of a `1e-9 (1 + r)` closure.
- **Separation.** Median 26 units (not undercut) and 33 (undercut), max 78. The pin allowed up to 4,096 pieces.
- **Wall time.** All 880 cut attempts (join and separation) took 0.14 s in total.
- **§8, whether the series cut the count:** they do not, in TE2. Three variants of the narrowing's flank angle were run over the 356 joins:
  - the flank's own `atan2` form: total 109,078 units;
  - the involute angle from the radius with the series near the base circle: 108,862, which is 0.2% fewer and the same median and maximum;
  - the same angle in closed form: 109,082.
  - Why: the radius narrowing does the work, and the remaining boxes are small enough that the closed form's cancellation near the cusp costs almost nothing. The join keeps the flank's own form, which also needs no proof that `inv(a)` from the rounded `sin` and `cos` describes the same curve.
  - The series' remaining user is `HubFlank` (TE1 decision 4: 26,000 times narrower at `L = 1e-3`). Whether they stay is for TE3's hub outline to show.
- **TE1's open question** (a polar evaluator for the external flank near the cusp): not needed. The rack form plus the radius narrowing proves every corpus crossing, the nearest 1.6e-4 pitch radii above the base circle.

Open questions:
- Whether the series earn their code. They do not cut TE2's count (§8); they stay for `HubFlank` until TE3 measures the hub outline.
- Decision 3's order: whether ops wants the pin's order of causes where two apply.
- Whether `NotProved` should keep `ErrorKind::Unsupported`, or have a kind of its own.

## 21. DX2 as built (11-29)

`scx_dxf::read`: DXF entities to geometry. `scx-dxf` now depends on `scx-planar` and `scx-nurbs` (both below it in `layers.txt`). Nothing in `scx-planar` changed.

### 21.1 Public API

- `read(bytes, &mut Budget, &Stop) -> Result<Drawing, DxfError>`, ASCII or binary.
- `Drawing { units: Units, version, code_page: Option<CodePage>, layers, entities, skipped, blocks }`, with `layer(id)`, `encoding()` and `decode(&RawName)`; `Blocks` (by name, ASCII case not significant; `find`, `index_of`, `get`, `IntoIterator`); `Block { name, base, base_z, flags, entities, skipped }`.
- `Entity { geometry, layer: LayerId, elevation, thickness, normal: Normal, paper_space, line }`; `Normal::{Up, Down}`.
- `Geometry::{Point, Segment, Ellipse(EllipseArc2), Path { segments, closed }, Spline { curve: NurbsCurve<2>, source, closed, fit_points }, Insert}`; `SplineSource::{Control, FitPoints}`.
- `Skipped { kind, line, reason, groups: Vec<RawGroup>, paper_space }`; `SkipReason::{NotCurve, OutOfPlane { normal }, Sloped, Degenerate, PolylineKind, SplineKind, SplineFit(name)}`.
- `Units::{Unitless, Known { code, metres_per_unit }, Unknown { code }}` with `from_code`, `code`, `name`, `metres_per_unit`, `factor_to`, `as_millimetres`. The whole `$INSUNITS` table (codes 1 to 24).
- `RawName(Vec<u8>)`, `CodePage`, `Encoding`, `decode(bytes, Encoding)`, `DecodeError`.
- `Drawing::expand(&mut Budget, &Stop) -> Result<Expanded { entities, refused }, DxfError>`; `Refused { line, cause: RefusalCause, block }`; `Insert::transform(base, normal, column, row) -> Transform2` (`apply`, `apply_vec`, `then`, `matrix`, `translation`, `uniform_scale`, `is_mirroring`) for a caller that places lazily.
- `DxfError` gained causes (`Malformed::{MissingGroup, WrongType, DuplicateGroup, BadValue, GroupOutsideRecord, VertexCount, VertexOrder, ZeroChord, MissingSeqend, Ellipse(EllipseArcError), Spline(SplineFault), BadBlock, BlockStructure, DuplicateBlock}`, `Unsupported::ArcCentreOverflow`), each with the line.

### 21.2 Behaviour

- **Every coordinate is in drawing units, unscaled, in the world plane.** An entity in an object coordinate system of extrusion `(0, 0, c)`, `c < 0`, is mirrored in x at read (negations: exact), the sense of arcs and circles reversed. `normal` keeps what the file said. Any other extrusion returns the record raw (`OutOfPlane`, the normal as given with the format's defaults for absent components).
- **Bulge.** `b == 0` is the line. Otherwise the arc from `p0` to `p1` with centre `mid + perp(p1 - p0) (1/b - b)/4` and the ends the vertices as given (so a path's joints are exact, and closing uses the last vertex's bulge). `(1/b - b)/4` is `(1 - b^2)/(4b)` without the `b^2` that overflows: it is 0 at `|b| = 1` (centre exactly the midpoint), negative past a half circle, so the sweep is `4 atan b` for every `b`. Coincident vertices with `b != 0` are `ZeroChord` (the read fails, with the line); a centre beyond the doubles (a `b` near zero on a long chord) is `Unsupported::ArcCentreOverflow`. No epsilon anywhere (the pin takes `|b| < 1e-12` as a line).
- **ARC** angles go through `sincosd` (DX7): quadrant arcs end on `(r, 0)`, `(0, r)`, `(-r, 0)`, `(0, -r)` from the centre to the bit (tested at 0 to 360, negative and over-360 angles). Equal start and end points are `Degenerate` (raw).
- **LWPOLYLINE** by group order (10 starts a vertex, 20 its y, 42 its outgoing bulge); the vertex count (90) must match. **POLYLINE** with its `VERTEX` and `SEQEND`: 2-D (OCS, elevation from the header) or 3-D at one height (WCS); fitted polylines, polygon and polyface meshes are raw (`PolylineKind`), a 3-D polyline off one height is raw (`Sloped`).
- **ELLIPSE** is an `EllipseArc2` as written (parameters in radians, absent `41`/`42` the format's whole ellipse, `0` to `2 pi`); extrusion down becomes the negated parameter range (the arc runs the other way about a normal that points down), exact.
- **SPLINE.** Control points, knots and weights as given (`NurbsCurve::new` checks them; its reason is the `SplineFault`). With no control points, fit points are interpolated by `scx_nurbs::fit::interpolate` (chord-length parameters, degree from group 71 or 3 capped at points less one, an end tangent from groups 12 and 13 scaled to the data's chord length) and the spline is flagged `SplineSource::FitPoints`. Periodic splines and closed fit splines are raw (`SplineKind`).
- **INSERT** is `Geometry::Insert` and stays a reference. `Drawing::expand` places it (below). Attributes after an insert (`ATTRIB`, `SEQEND`) are read and returned raw.
- **Other records** are returned raw with their groups (`NotCurve`): nothing is dropped. Paper space (group 67) is a flag on the entity.
- **Elevation and thickness** are in world coordinates: a `Down` entity's OCS elevation `e` is world `-e`, its thickness extrudes down (`-t`). Lines, ellipses and splines are WCS entities: their height is the common z of their points.
- **Names** (layers, blocks) are bytes. Layers are interned (case-insensitive, the first spelling kept, `0` first). `Drawing::decode` uses UTF-8 from `$ACADVER` `AC1021`, otherwise the `$DWGCODEPAGE` (ASCII, ISO 8859-1, Windows 1252, UTF-8 have tables; another code page is `UnsupportedCodePage`, never guessed) and ASCII when the file declares none; the format's `\U+XXXX` escape is decoded in all.
- **Defaults** are the format's, each named where used: layer `0`, a z of 0, scale 1, rotation 0, a 1 by 1 array, an ellipse from `0` to `2 pi`, a normal of `(0, 0, 1)`, a spline degree of 3 for fit points, a base point at the origin. A required group that is absent (a radius, an end point) is `MissingGroup`; a group twice in a record is `DuplicateGroup`.

### 21.3 Expansion

- **Placement** is `p -> R(rot) S p - R S base + at + R (i dx, j dy)`, and `x -> -x` last for an INSERT whose own extrusion is down. `R` is `sincosd`, so a quarter turn is the exact matrix. Heights map `z -> sz n z + (elevation - sz n base_z)` with `n` the insert's normal sign; thickness scales by `sz n`.
- **Composition** is by matrix product, with the similarity scale and the mirror tracked, not recovered from the entries. For quarter turns and dyadic scales every step is exact (tested to the bit through two nested inserts).
- **Under a similarity** a line is its two images, an arc or circle keeps its form with the scaled radius (a mirror reverses the sense; the ends are mapped, not recomputed), a spline's control points move with knots and weights unchanged, an ellipse arc keeps its ratio and parameters (the major axis mapped; a mirror negates the parameters).
- **Under unequal scales** a circle or arc becomes an `EllipseArc2` from its conjugate diameters (`R S e1`, `R S e2`): when they are perpendicular (a scale then a rotation: always, for a single insert) the axes are exact, otherwise the principal axes come from the closed-form angle `t0 = atan2(2 u.v, |u|^2 - |v|^2)/2`. A `Path` with an arc becomes separate entities.
- **Resolution.** Names match without regard to ASCII case. An unknown block, an external reference (block flags 4 and 8), a cycle (found along the chain of blocks being expanded, the cost of the walk on the budget) and a placement with no ellipse-arc image are `Refused` with the line and the block, the rest expanded. An entity on layer `0` in a block takes the insert's layer. Expanded entities are world `Up`.
- **Work** is on the budget: 1 per frame visited (each entity and each array cell), plus the segments or control points of what is placed, plus each step of a cycle walk. The walk is a stack, not recursion, so a deep chain of blocks cannot overflow the call stack.

### 21.4 Decisions, for and against

1. **A record that is not geometry is `skipped` with a reason, not an error** (tilted extrusion, sloped line, degenerate, meshes), in place of Q8's `Unsupported(OutOfPlane)`. For: one tilted circle should not fail a file of 10,000 entities, and the raw groups plus a typed reason carry everything the error would. Against: a caller that treats `skipped` as ignorable loses the typed refusal; `Drawing::skipped` must be looked at. The reasons are an enum, so a caller can match.
2. **`Units::Unknown { code }` apart from `Unitless`** (Q10 said both are `Unitless`). For: a code of 99 is not "unstated", and `as_millimetres` can say `None` for it instead of a unit. Against: one more case for a caller that treats the two alike; `Unitless` and `Unknown` can be matched together.
3. **Elevation and thickness in world coordinates**, `normal` kept. For: a caller wants where the plane is; the negation is what the arbitrary-axis rule gives. Against: the number differs from the group's for `Down` (-5 for a written 5): the written value is `normal.sign() * elevation`.
4. **Mirror at read, not carried.** For: every geometry is in the world's xy, so the caller needs no OCS, and the negation is exact. Against: the file's own form is gone for `Down` entities (recoverable: `normal` plus the exact negation back).
5. **A bulge by the centre formula and no epsilon.** For: the sweep truth holds for every `b`, and `b = +-1` gives the exact midpoint. Against: a `b = 1e-12` is an arc of radius `~1e12` chord, which a Region test later has to treat as nearly a line (the pin makes it a line at `1e-12`); the policy for "nearly straight" is the caller's, not the reader's.
6. **`ZeroChord` fails the read** (the plan's "typed refusal"), where a degenerate polyline of fewer than two vertices is raw. For: a bulge on coincident points is contradictory, not merely empty. Against: one such vertex pair fails a file; a `skipped` record would not.
7. **A group twice in a record is `DuplicateGroup`** (the pin does the same). For: no silent choice of one. Against: a vendor file that repeats one (not seen) is refused.
8. **Layers interned by ASCII-case-insensitive name.** For: no allocation per entity, and AutoCAD's names are case-insensitive. Against: the entity does not carry its name, so it needs the drawing (`Drawing::layer`).
9. **Layer `0` in a block inherits the insert's layer on expansion** (AutoCAD's rule). For: it is what the file means. Against: a caller wanting the raw layer can use the unexpanded block; the choice is not a parameter.
10. **Lazy expansion as a separate call that never fails for one bad insert.** For: the caller who wants a transform and a reference does not pay; one missing block does not hide the rest. Against: `refused` must be looked at (as `skipped`).
11. **A full-sweep ellipse is passed to `EllipseArc2::new` as `0` to `2 pi`** when a placed arc's sweep is a turn, since `start + sweep - start` can round to `2 pi +- 1 ulp`, which `new` reads as a sliver. For: no change to `scx-planar`. Against: a full ellipse placed loses its original start parameter. Removed in §23 by `EllipseArc2::from_sweep`.
12. **Fit-point splines** (the tangent scale, the degree cap, chord length) are this crate's reading and flagged. For: AutoCAD's own fit uses a chord parameterisation; a curve through the points beats a raw record. Against: the curve is not the file's own; the tangent magnitude (the data's total chord length for a parameter on `[0, 1]`) is a guess of the speed.
13. **Code pages: four tables, others typed.** For: ASCII, Latin 1, Windows 1252 and UTF-8 cover the files in the West; anything else is said, not guessed. Against: ANSI 932, 936, 1251 (Japanese, Chinese, Cyrillic files) decode to nothing here; a table each is a later row.
14. **`Entity.line` is the line of the `0` group** (a group's place in binary), so ASCII and binary reads differ only there.
15. **No extra work on the budget for reading.** The tokenizer's charge (1 per group and 1 per 64 bytes) is the budget of `read`: every later step is a constant per group (a record's groups are held once, each field found by one scan of the record). Against: a record with `n` groups looks up each of about ten fields in `O(n)`, so a `LWPOLYLINE` of a million vertices is ten scans: measured in 20.6 at no cost that shows.

### 21.5 Tests (`scx-dxf/tests/entities.rs`, 41, one an `#[ignore]` measurement; `tokens.rs` unchanged)

- **Bulge**: 14 bulges of both signs (up to `1e8`) on three chords: the ends are the vertices as given, the radius is `chord (1 + b^2)/(4|b|)`, and the sweep is `4 atan |b|` to `1e-12`; `b = +-1` gives the midpoint centres exactly; `b = 0` is a line; closing uses the last bulge; coincident vertices; the overflow case; a proptest of 256 random bulges and chords (an arc or a typed refusal, ends as given).
- **ARC**: six quadrant arcs end exactly on the axes from the centre (`1.5, -2.5`, `r = 4`) and consecutive quadrants share their joints to the bit; a 40-degree arc at four other angles.
- **OCS, elevation, thickness**: `Down` mirrors a circle, an arc, a bulged polyline and a point to the bit with the sense reversed; elevation and thickness for `Up`, `Down`, a line and a `LWPOLYLINE`; a tilted extrusion and a sloped line raw with their reasons and all their groups.
- **POLYLINE**: vertex records with bulges equal the `LWPOLYLINE` path; no `SEQEND`; mesh raw with its vertices; 3-D at one height and sloped.
- **ELLIPSE** and **SPLINE**: the whole ellipse's start point is the centre plus the major vector exactly; `Down` is the same curve as a `41`/`42` of the negated range (21 points); control points, knots and weights as given (a parabola's midpoint exactly, a rational quadratic's `1/3`); fit points are on the curve at their chord parameters (to `1e-12`), two fit points are a line; faults and periodic raw.
- **Units**: all 24 codes against their exact rationals (the parsec against `648000/pi` astronomical units), conversions between them, `Unitless` for absent and `0`, `Unknown` for 25, 99 and -1.
- **Names**: Windows 1252 bytes decode (`Façade`), `AC1021` reads the same name as UTF-8, `\U+00E9`, no code page, an unsupported code page.
- **INSERT**: a scale and quarter turn about a base point (exact points); three nested levels with quarter turns and dyadic scales (exact); similarity keeps arcs and circles (radius scaled, mirror reverses the sense); unequal scales make ellipses whose points satisfy the implicit equation and whose ends are the image ends (three rotations, and a mirror); a 3 by 2 array along rotated axes (exact); a `Down` insert's mirror and height composition; layer `0` inheritance; unknown, cyclic and external inserts reported with the rest expanded; attributes raw; zero scale; duplicate block names; the expansion on the budget and the stop (`4^12` cells ends `Exhausted` at 10,000 units).
- **Whole files**: the same drawing from ASCII and from binary; faults with their line; the budget and the stop; 3,000 mutated files (ASCII and binary) never panic and read the same twice, and expand the same twice.

### 21.6 Measured (release, throwaway timer in the ignored test `read_throughput_on_a_generated_file`, not a counter in the library)

Best of 5, on the main build machine under other jobs' load (so the figures are upper bounds). The file is generated: LINE, ARC, CIRCLE and a 4-vertex bulged LWPOLYLINE per round, 40 layers, a handle on some.

| Input | Bytes | Result | Time | Rate |
|---|---|---|---|---|
| ASCII, 1,000,000 groups | 8,279,096 | 108,112 entities | 47.5 ms | 174 MB/s |
| binary, the same | 8,907,599 | 108,112 entities | 26.4 ms | 338 MB/s |
| one `LWPOLYLINE`, 200,000 vertices (every third bulged), ASCII | 4,155,627 | 200,000 segments | 19.1 ms | 218 MB/s |
| `expand`: a 50 by 50 array of a 10-line block, rotated 30 degrees | | 25,000 entities | 1.2 ms | |

The tokenizer alone read 10 MB of ASCII in 15 ms (DX1), so the entity layer costs about twice the bare tokens on this mix (the bulge and arc arithmetic, the allocation of the geometry, the field scans). The 200,000-vertex polyline, whose ten scalar lookups each scan the whole record, costs no more per byte than the small entities.

### 21.7 Added work

None existed before in solidcorex. Against the pin's reader: no allocation per group (DX1), one `Vec<Group>` reused per record, one copy of a name per distinct layer, and the geometry itself; the pin's `(i32, String)` per group and its second parse into `f64` per field are gone.

### 21.8 Open questions

1. Whether `Drawing::skipped` should be an error for a caller's chosen reasons (a `read_strict`), or left to the caller to look at.
2. An additive `EllipseArc2::from_sweep` in `scx-planar` (decision 11).
3. Tables for the East-Asian and Cyrillic code pages.
4. Periodic and closed fit-point splines (needs a periodic fit in `scx-nurbs`), and the fitted-polyline kinds.
5. Whether the tangent scale for a fit spline (decision 12) should be a parameter of a later `read_with`.
6. HATCH boundary loops (Q9: "worth parsing early"): not in DX2's row, returned raw here.
7. Tilted extrusions (the arbitrary-axis transform) are raw here.

## 22. DX4 as built (11-29)

The DXF writer in `scx-dxf` (`write.rs`, `number.rs`): planar paths to R12 and R2000 entities through DX3's certified conversion, every real spelled exactly. `scx-dxf` now depends on `scx-planar` (DX2's change had already added it); `layers.txt` allows it.

### 22.1 What exists

- **`write_dxf(paths: &[PlanarPath], &WriteOptions) -> Result<WrittenDxf, WriteRefusal>`**, and **`write_shapes(&[PathShape], &WriteOptions)`** for shapes already converted by `scx_planar::{path_shapes, exact_piece}`. `WriteOptions { version: Version::{R12, R2000}, free_form: FreeForm::{Exact, Polyline { aim }}, join: Option<Resolution>, layer, max_bytes }` (default R2000, exact, joined at the default resolution, layer `0`, 256 MiB).
- **`WrittenDxf { text, joins: Vec<PathJoin>, max_deviation, counts: EntityCounts }`**: the ASCII file, every join with its gap (indices are the path's own pieces), the largest distance a written arc of a joined chain stands from its source, and the entities by kind.
- **The file**: `HEADER` (`$ACADVER` `AC1009` or `AC1015`; for R2000 `$HANDSEED`), `ENTITIES`, `EOF`. R2000 entities carry a handle (group 5), `AcDbEntity` and their subclass markers; R12 entities are bare. Layers, blocks, units and the objects section are not written: DX4's file model is this and no more.
- **Entities**: LINE; CIRCLE; ARC (certified degrees); ELLIPSE and SPLINE (R2000; flags 8 planar, plus 4 rational; knots, weights, controls, the normal `(0, 0, 1)`); a polyline as LWPOLYLINE (R2000) or POLYLINE, VERTEX and SEQEND (R12), with the closed flag and a bulge on each vertex whose bulge bits are not `+0`.
- **`spell_real(x) -> Option<String>`** and **`dxf_encoding() -> ScalarEncoding`** (`number.rs`).
- **`WriteCause`**: `Path(PathRefusal)` (DX3's, naming the original piece), `Join(JoinError)`, `NeedsVersion { shape, version }` (`Unsupported`), `AimTooFine`, `ApproxBudget` (`Exhausted`), `Deviation { deviation }`, `Layer`, `OutputBudget` (`Exhausted`); each with `kind()`, `name()` and a `Display`; `WriteRefusal { path, cause }` adds the path's index.

### 22.2 Decisions, for and against

1. **The encoding is the exact decimal, not a rounded grid.** `spell_real` is Rust's shortest round-trip digits (the `Debug` form: positional for `[1e-4, 1e16)`, exponent outside), with a point forced into an exponent mantissa and an upper-case `E` (`1.0E-7`). `Tokens` parses with Rust's correctly rounded `str::parse::<f64>`, so `parse(spell(x)) = x` bit for bit for every finite `x`, `-0.0` and the subnormals included. For: nothing is lost and no scalar needs a tolerance (the encoding's callbacks accept every finite value, so DX3's certificates refuse only what is not finite or the format's limits). Against: files are longer than the pin's twelve-decimal ones (a line is 103 bytes against about 90) and other readers that take `strtod` read them fine but a reader limited to 15 digits would round (the DXF reference gives doubles; the longest spelling here is 26 characters). The pin's rounded grid was a writer accuracy limit (`length_decimal`, 1e-9 mm), which this does not have.
   - **Proved by test, not assumed**: 200,000 random bit patterns and 24 boundary values (the largest and smallest normals, the subnormals, `-0.0`, `0.1 + 0.2`, `1e22`, `1e23`) read back to the same bits through `Tokens`; and a sample of 20,000 shows no shorter mantissa reads back.
   - The format's limits are the encoding's: the ellipse ratio floor `1e-6` (the reference gives `0.000001`) and no turn snapping (`turn_snap_radians = 0`: a parameter just short of a turn is written as it is).
2. **The `PathStyle::Arcs` fitter is not here and not in DX3: it belongs in `scx-planar` as its own operation (`fit`, row to be filed).** For: fitting free-form curves by lines and arcs within a distance is geometry (the sketches and the teeth profiles want it too) and has no DXF in it; `PathStyle::Arcs { tolerance }` only states that the caller fitted first, and DX3 refuses an unfitted free-form piece with `FreeFormNotFitted`. Against: until it exists a caller that wants arcs from a spline has no way to; for the DXF writer that case is the R12 case, handled by `FreeForm::Polyline { aim }`, which is exact on the distance it states and not on arcs. The pin's fitter (`prism/fit.rs`, sampled, "not an analytic, uniform error certificate") is not ported: it would need its own certificate.
3. **Stored ends go through `scx_planar::join` before conversion, and a chain becomes one polyline.** The lines and arcs short of a turn of each path are chained at `join` (a `Resolution`; `None` turns it off); a chain of two or more pieces is one LWPOLYLINE or POLYLINE, closed when the chain closes, its joints the joined points (midpoints, so each end moved by at most half the gap), each join reported. A single piece stays its own LINE or ARC through `exact_piece` (certified degrees). For: this is what DX3 asked for ("a writer would pass the stored ends through `join` first"), because an arc's ends are computed from its angles and so never meet a line's stored end to the bit. Against: DX3's own polyline packing (`PathStyle::Polyline` and its support-residual certificate) is not used for joined chains, since that certificate needs the stored ends to be the arcs' computed ends. The chain is judged instead by the fidelity of each written arc: the arc rebuilt from the written vertex, bulge and next vertex (`bulge_arc`) is compared with the stored one at its ends and its midpoint, the largest distance is `max_deviation`, and above the resolution the path is refused (`Deviation`). An arc past a half turn is split at its midpoint angle, each half with bulge `tan(sweep / 8)`; a semicircle has bulge exactly `+-1`.
4. **R12 has no ELLIPSE or SPLINE, so they are refused, or written as a polyline within a stated aim.** `NeedsVersion` (`Unsupported`) is the default; `FreeForm::Polyline { aim }` writes either version as straight edges every point of whose curve is within `aim` of the polyline. The guarantee is closed form, not sampled: an ellipse arc by parameter step `h = sqrt(4 aim / a)` (a chord stands at most `a h^2 / 8` from the arc, `a` the semi-major length bounding `|P''|`, so at most `aim / 2`); a Bézier piece (conic, cubic or higher, positive weights) by de Casteljau subdivision in homogeneous coordinates until every control is within `aim / 2` of the segment between the piece's ends (distance to a segment is convex, so the piece, in the hull of its controls, is too). An aim `aim / 2` not above 64 ulps of the coordinates' scale is `AimTooFine`; more than 200,000 edges is `ApproxBudget`. The one-sided bound (curve to polyline) is what is stated and tested.
5. **Handles from `0x100`, one per entity; the seed is written after the entities are.** For: no entity can collide with a handle the format reserves. Against: a file this writer makes is not a complete R2000 drawing (no tables or objects): AutoCAD may repair it on opening, and a reader that needs the layer table would not find it. That file model is not DX4's.
6. **`write_shapes` is public.** For: a caller that converted with `path_shapes` (and its own recognition) writes the result, and the property tests state `read(write(shape)) = shape` on the shape itself. Against: a second entry that does no admission or joining; its refusals are the writer's own (version, aim, layer, budget).

### 22.3 Tests (`scx-dxf/tests/write.rs`, 14)

`read(write(p)) = p`, with the reading done by `Reader` over the written text and a small entity decoder (DX2's `read` is checked once, below):
- `a_reals_spelling_reads_back_to_the_same_bits` and `the_spelling_is_the_shortest_that_reads_back` (above).
- `every_shape_reads_back_bit_for_bit_in_both_versions`: 400 random shapes per version (line, circle, arc, polyline with bulges, and for R2000 ellipse and spline with weights), each compared by value and by `Debug` text (so `-0` is not equal to `0`); 50 together with unique increasing handles and a seed above them.
- `pieces_read_back_as_their_certified_conversion`: 300 random paths of lines, arcs of both senses, whole turns, conic quarters and Béziers of degree 4 to 8, written with no join, read back equal to each piece's `exact_piece(.., dxf_encoding())`.
- `a_run_whose_ends_miss_by_less_than_the_resolution_closes_with_its_joins_reported` (the pin's gappy square at 5e-5: one closed polyline in both versions, four joins each with its gap, each vertex a join point; at 1e-6 only the exact corner joins; with no join, four LINEs).
- `a_stadium_of_lines_and_arcs_closes_into_one_bulged_polyline_close_to_its_source` (bulges exactly `+1` for the two semicircles, radius 2 within the resolution, `max_deviation` at most `1e-4`), `an_arc_longer_than_a_half_turn_is_split_and_a_lone_arc_is_an_arc_entity`, `a_closed_loop_that_is_a_circle_or_an_ellipse_is_written_as_one`.
- `free_form_pieces_as_polylines_stay_within_their_aim` (conic quarter, hyperbolic conic of weight 2, cubic and degree-4 Bézier, two versions, aims 0.1, 1e-3 and 1e-5, 401 curve points each within the aim of the written polyline) and `an_ellipse_arc_as_a_polyline_stays_within_its_aim_and_a_whole_one_closes`.
- `r12_has_no_ellipse_or_spline_and_says_so`, `refusals_are_typed_and_name_the_path_and_the_piece` (a conversion refusal names path 1 and piece 1 of 2; six invalid layer names; the byte budget; `AimTooFine`; NaN), `the_file_is_sections_the_reader_reads`, and `the_entity_reader_reads_the_written_geometry_back` (DX2's `read` gets the line to the bit, the circle, the arc, the ellipse, and the closed joined square as one closed path of 4 segments).

### 22.4 Added work

Nothing existed before. Release build, throwaway timer in an uncommitted test (not committed), mean of the calls. Per entity inside a 1,000-entity file (R2000, with handles and subclass markers), and the same alone as a whole file:

| entity | bytes | per entity | whole file of one |
|---|---|---|---|
| LINE | 103 | 0.89 us | 1.67 us |
| CIRCLE | 89 | 0.62 us | 1.32 us |
| ARC | 139 | 0.95 us | 1.64 us |
| ELLIPSE | 153 | 1.30 us | 1.96 us |
| SPLINE (cubic, 4 controls) | 269 | 2.61 us | 3.26 us |
| LWPOLYLINE, 10 vertices | 507 | 4.00 us | 4.42 us |

The whole-file figure is dominated by the header, two section pairs and the `Vec`/`String` allocations (about 0.7 us).

Whole paths of `n` arcs of 0.01 rad on one circle (their computed ends meet to the bit):

| call | 100 arcs | 1,000 arcs |
|---|---|---|
| `write_dxf`, joined into one polyline (R2000) | 132 us | 1.59 ms |
| the same in R12 (POLYLINE, VERTEX, SEQEND) | 138 us | 1.77 ms |
| `write_dxf`, no join (an ARC entity each, certified degrees) | 330 us | 3.26 ms |

So joining costs about 0.5 us per arc, the polyline about 1.3 us per arc, and an ARC entity about 3.3 us per arc (DX3's degree certificate is 1.75 us of it). A free-form piece as a polyline within `1e-3`: a conic quarter 21.7 us, a degree-4 Bézier 75.6 us.

Open questions:
1. The fitter (decision 2): a row for `scx_planar::fit`, a certified line and arc fit of a free-form curve within a stated distance, if a caller needs arcs from a spline.
2. The file model (layers, `TABLES`, `BLOCKS`, units, `OBJECTS`) so a file opens in AutoCAD without repair: DX4 writes entities only.
3. TEXT and MTEXT, with the code page and the `\U+XXXX` encoding, are the pin's `text_encode` and not ported.


## 23. DX5 as built (11-29)

`scx_testkit::dxf` (new module, no new dependency: `scx-num` only), the generated DXF corpus; `crates/scx-dxf/tests/corpus.rs`, which reads it; and, with it, `EllipseArc2::from_sweep` in `scx-planar`.

### 23.1 What exists

- **Writers.** `ascii(&[G])`, `binary(&[G], wide)` (2-byte codes, or 1-byte codes as R12 writes them), over `G = (i32, V)`, `V::{T(Vec<u8>), I, R}`. The binary integer widths are the reference's table, restated in the testkit so the writer and the reader under test share no code. Reals are written in Rust's shortest round-trip form, so every real survives ASCII exactly.
- **Truth.** `Case { name, groups, outcome }` with `Outcome::Drawing { units, entities: Vec<Expect>, skipped, names, expanded, counts }` or `Outcome::Error(cause)`. `Expect { shape, layer, z, thickness, down }` is in the file's own terms: `Shape::{Point, Line, Circle, Arc { c, r, a0, a1, exact }, Path { verts with bulges, closed }, Ellipse, Spline, FitSpline}`. Nothing is in library types: what a case says is closed form (quadrant ends as `c +- r`, a bulge's radius `chord (1 + b^2)/(4|b|)` and sweep `4 atan b`, an ellipse's `c + M cos t + rho perp(M) sin t`, a nested insert's ends by scale, quarter turn and shift).
- **Generators**, each deterministic in its seed (`scx_num::hash::Rng`): `units_cases` (codes 0 to 24, 25, 99, -1 and absent: 29), `entity_cases` (9 kinds by 6 draws, each with extrusion, elevation and thickness varied: 54), `bulge_cases` (14 bulges of both signs, to `1e4`, in 2, 3 and 4 vertices, open and closed, up and down: 42), `code_page_cases` (8: Windows 1252 with the euro, trademark and Y-diaeresis, ISO 8859-1, ASCII, none, UTF-8 from `AC1021`, `AC1027`, the `\U+` escape), `nesting_cases` (depths 1, 2, 3, 5, 8, 16 and 40 with quarter turns and scales 1/2, 1 and 2, then 3 by 2 arrays at each quarter turn: 11), `skipped_cases` (text, hatch, a tilted circle, a sloped line, one vertex, a zero-sweep arc, a polygon mesh, a periodic spline: 8), `hostile_cases` (zero chord, vertex count, missing, zero, negative and doubled radius, no `SEQEND`, a zero scale, a duplicate block: 9), and `random(seed, n)`: `n` entities of every kind in one file. `corpus(seed, randoms, per)` is all of them (221 cases at `(0xD5, 60, 25)`).
- **The check** (`scx-dxf/tests/corpus.rs`, 3 tests and an ignored timing): every case is read from ASCII, binary with 2-byte codes and binary with 1-byte codes, and each read is compared with the truth: entity by entity (geometry, layer, elevation, thickness, normal), the skipped list, the units (code by exact rational), the names (bytes and decoded text), the expanded lines (exact equality) and counts, or the named error cause. Five more seeds (50 drawings of 40 entities each, and the named cases again) run in the second test. The third checks determinism, that the seeds differ, and that all ten shapes, large bulges and extrusion down occur.

### 23.2 `EllipseArc2::from_sweep` (scx-planar, additive)

`from_sweep(centre, major, ratio, start, sweep)` holds the sweep as given, in `(0, 2 pi]`; `EllipseArcError::SweepRange` is new (the enum is non-exhaustive). `scx-dxf`'s placement uses it, so the special case that passed a placed full ellipse as `0` to `2 pi` is removed: a full sweep is exactly `2 pi` from any start (the 79 §21 decision 11 against is gone). Mirrored arcs use `start' = -(start + sweep)` and the same sweep. Nothing existing in `scx-planar` changed; its test file gains one test (the sweep held at a start of 0.1, the same arc as `new` where the difference is exact, and every refusal).

### 23.3 Decisions, for and against

1. **The corpus is generated, files follow Q11.** No file is downloaded; no licence question arises. For: the truth is closed form per case, and a downloaded file has none. Against: generated files have none of the oddities of real exporters (xdata, `102` groups, handles on every record, dictionaries): the generators write no handles. A real-file tier needs a named, licensed set (Q11) and is left.
2. **Truth in the file's terms, the consequence in the checker.** An extrusion down is a flag on the case, and the checker negates x, reverses the sense and negates elevation and thickness. For: a case reads as the drawing it describes. Against: the mirror rule lives in the checker (once, in closed form), so a bug in it and one in the reader could agree; the rule is pinned by the exact-ends cases in `entities.rs` (DX2).
3. **The testkit does not depend on `scx-dxf`.** For: no cycle with the dev-dependency (the layer rule), and a reader's bug cannot reach its own corpus. Against: the group-code type table of the binary writer is written twice.
4. **Nested inserts use quarter turns and scales 1/2, 1, 2 and dyadic shifts, so the composition is exact** and compared with `==`. For: the truth is exact. Against: arbitrary angles are covered by `entities.rs` (tolerance), not here.
5. **A bulged path is written as a `LWPOLYLINE` for an even vertex count and as `POLYLINE` with `VERTEX` and `SEQEND` for an odd one.** For: both forms in one generator with no extra parameter. Against: a form is tied to a count (the equality of the two forms is DX2's test).
6. **Random numbers are multiples of 1/64**, so that sums are often exact and a reader that rounds shows. Against: it samples less of the doubles; the bulges and `entities.rs` use arbitrary ones.

### 23.4 Measured (release, throwaway timer in the ignored test `corpus_timings`; main build machine under other jobs' load)

| | |
|---|---|
| the 221-case corpus: generate | 3.4 ms |
| write all three forms (784,058 bytes) | 5.9 ms |
| read and check all three forms | 15.4 ms |
| 10,000 random entities: generate / write (ascii and binary) | 18.3 / 27.2 ms |
| ... read ascii (1.57 MB) / binary (1.47 MB) | 19.9 / 10.3 ms |
| 100,000 entities: generate / write | 168 / 252 ms |
| ... read ascii (15.7 MB) / binary (14.7 MB) | 194 / 121 ms (81 and 121 MB/s) |

The non-ignored corpus tests take 0.07 s and 0.17 s (debug).

### 23.5 Open questions

1. A real-file tier (Q11): a named permissively licensed set, with licence and provenance recorded per file, would add the oddities the generators lack.
2. DX3's and DX4's writer (`read(write(p))` identity) will want the same `Shape`s; `entity_groups` is the shape-to-groups writer to share.
3. Fit-point splines are checked only to pass through their points (the truth for the curve between them is the interpolation's, not the file's).

## 24. FT-fit as built (11-29): `scx_planar::fit`

The fitter DX4 left open (79 §22.2 decision 2): a free-form planar piece as lines and circular arcs, with a *proved* two-sided bound. `scx_planar::{fit_piece, fit_path, FitOptions, Fitted, FittedPath, FitError}` (module `fit.rs`), and `PathStyle::Arcs` in DX3's `path_shapes` now calls it, so DX3 no longer refuses a free-form piece with `FreeFormNotFitted` when the caller asks for a fit.

### 23.1 What exists

- **`fit_piece(&Seg2, &FitOptions) -> Result<Fitted, FitError>`** for a `Conic`, a `Cubic` or a `Bezier` of degree up to 9 (positive weights). `FitOptions { aim: Resolution, max_pieces, max_work }` (`FitOptions::new(aim)`: 4,096 pieces, 4,000,000 boxes). `Fitted { pieces: Vec<Seg2> (lines and arcs), bound, tangent_gap, cuts, inflections }`.
- **`fit_path(&[Seg2], &FitOptions) -> Result<FittedPath, (usize, FitError)>`**: lines and arcs pass through unchanged, each free-form piece is fitted, every output piece carries the index of the original piece.
- **`FitError`** (`#[non_exhaustive]`, `kind()`, `name()`, `Display`): `NotFinite`, `NotFreeForm` (`Unsupported`), `Weight`, `Singular { t }` (no tangent), `AimUnreachable { at, best }`, `Budget` (`Exhausted`).
- **`PathCause::Fit(FitError)`**: the arc style's refusal, naming the original piece. `PathCause` and `PathRefusal` lose `Eq` (a `FitError` holds an `f64`); nothing compared them with `Eq`.

### 23.2 The method

1. **Cut at inflections** (a cubic or a higher Bézier): sign changes of `cross(B', B'')` on a grid of `64 degree` samples, each bisected 80 times (a zero sample is skipped and the root found between the signed samples either side). A conic has none. The cut is for conditioning; the bound does not depend on it, so a missed close pair is only refined further.
2. **Each range `[ta, tb]` tries, in turn,** one line (`P0 -> P1` when `P1` is on the tangent at `P0`), one arc (through `P0` and `P1`, tangent at `P0`, its end tangent within `1e-9` rad of the curve's), then a **G1 biarc** by the equal-tangent-length construction: with unit end tangents `T0`, `T1`, `V = P1 - P0`, `c = T0.T1`, `T = T0 + T1`, the junction is `J = (A + B) / 2` with `A = P0 + d T0`, `B = P1 - d T1` and `d` the positive root of `2 (1 - c) d^2 + 2 (V.T) d - V.V = 0` (taken as `V.V / (V.T + sqrt(...))` where that does not cancel). Both arcs are tangent to `AB` at `J` (`|AP0| = |AJ| = d`), so the biarc is G1 at `J`, an S-shape included. A candidate must have each arc sweep at most a quarter turn and the two together at most a half turn, so the chain is simple. Otherwise the range is halved (the tangent at the cut is the curve's, so the neighbours are G1).
3. **Certified or refused.** A candidate's range is bounded as below; it is kept when the bound (plus a margin for the stored angles' trigonometry, 16 ulps of the arc's coordinate scale) is within the aim and the bound is under the least radius.

### 23.3 The proved bound (two-sided)

The curve over a range is held as interval homogeneous Bernstein controls (restricted to the range by interval de Casteljau, then halved exactly at `1/2`). On a piece of the range, the distance from the curve to the candidate is at most the least of:
- **the carrier**, where the box of the piece's projected controls (which holds the piece: positive weights) lies in the arc's wedge, so the nearest point of the circle is on the arc (two interval cross products of the right sign): `|rho - r| <= |rho^2 - r^2| / r`, `rho^2 - r^2 = P / W^2`, `P = (X - cx W)^2 + (Y - cy W)^2 - r^2 W^2` (a Bernstein polynomial from the controls by interval products); the largest coefficient bounds `|P|` and the least weight control bounds `W`. A line: `f = N / W`, `N` linear in the controls.
- **the end caps**: the distance to an end of the arc over the box.

A piece is halved until its bound is within the aim (depth 34, or the work budget, ends it). That is *curve to arcs*. The other way is a projection argument: the chain is simple (sweeps above) and the aim is below its least radius, so the nearest-point map is continuous on the aim-tube of the chain; the curve lies in the tube and runs from one end of the chain to the other, so its image covers the chain: every point of the chain is within the aim of the curve. The trigonometry of the stored angles (`fmath`, about one ulp) is covered by the margin. `Fitted::bound` is the largest bound proved.

Why the polynomial and not the interval enclosure of the points: the first version bounded `|rho - r|` from interval boxes of the curve and needed a box of width `aim / |B'|` everywhere (a circle's quarter at `1e-6` was out of budget); the residual polynomial is exactly zero for a circle and its Bernstein bound converges at the rate of the true residual, so a conic quarter on its circle is one box.

### 23.4 Decisions, for and against

- **Biarcs with the equal-tangent-length junction, not a search for the best one.** For: closed form, always exists for `V != 0`, G1, and the certificate does not care which biarc it is. Against: the one-parameter family has better members; a better junction would need fewer pieces (the counts below are not minimal, and dyadic halving costs up to a factor 2 more).
- **One arc before a biarc, only with an end tangent within `1e-9`.** For: a circle's arc is one arc (the pin's truth), and G1 holds to that angle. Against: a curve that is a circle but for `1e-8` rad of tangent takes two arcs; `Fitted::tangent_gap` reports the angle used.
- **The reverse direction is an argument, not a computation**; the tests measure it independently (below). For: a computed reverse bound would need the curve's closest point to each arc point (a root problem per arc); the projection argument costs one inequality (`bound < r`) and the simple chain. Against: its premise (the chain is simple) is why each arc is limited to a quarter turn and the pair to a half; wider arcs would need their own argument.
- **Budget typed**: `max_pieces` and `max_work` refuse with `Budget` (`Exhausted`); an aim no halving to depth 34 reaches is `AimUnreachable`, never a silent coarser fit.
- **Not done**: a closed free-form curve whose ends meet is fitted as an open piece (the ends are exact, the tangent at the seam is not forced to match); a piece with a cusp is refused (`Singular`) where it has none at the ends, and an interior cusp is not detected (the bound would fail there and the refinement runs to the depth limit: `AimUnreachable`).

### 23.5 Tests (`scx-planar/tests/fit.rs`, 6, and one changed in `tests/arc_conversion.rs`)

The pin's fitter is `prism::fit::fit_loop`, a mesh-node loop as a circle or a polygon (a tolerance, no proof; the conversion that calls it certifies afterwards): its truths (a circle fits back as a circle, a straight run is one side) are the first test. SolidCraft's free-form line and arc fitter is not in the pin ("not an analytic, uniform error certificate" in DX3's note), so the free-form tests are by truth:
- `a_circles_arc_fits_back_as_one_arc`: quarter circles of radius 1, 7.5 and 0.01 (and centres off the origin) fit as one arc whose centre, radius and sweep are the circle's to `1e-12`, bound within the aim, `tangent_gap < 1e-9`, no cuts; a straight Bézier of 5 controls is one line.
- `a_conic_quarter_fits_within_its_aim_with_the_pieces_the_method_proves`: an ellipse quarter (5 by 2), a parabola and a hyperbola (weight 2) at aims `1e-1` to `1e-6`: the bound is within the aim, finer aims never need fewer pieces, the measured deviation (600 curve points against the pieces, 13 points per piece against the curve, refined from every local minimum) is within the proved bound both ways, the pieces start and end at the curve's ends, meet to `1e-12` and are tangent-continuous to `1e-9`.
- `a_bezier_with_an_inflection_is_cut_at_it`: the symmetric S cubic has one inflection, at `t = 1/2` to `1e-12`; arcs before it turn one way and after it the other; a piece ends at `(1.5, 0)`; a convex cubic has none; a degree-5 wave has at least two.
- `the_bound_is_proved_on_random_curves_and_never_below_the_measured_deviation`: eight seeded random Béziers of degree 3 to 7 at aims `1e-2` to `1e-4`.
- `refusals_are_typed` (a line, a negative weight, NaN, coincident controls, the two budgets, an aim of `1e-300`) and `a_path_passes_lines_and_arcs_through_and_names_the_source_piece`.
- `arc_conversion.rs::admission_names_the_original_piece_and_the_style_has_no_floor` now expects the arc style to fit a cubic into lines and arcs (it expected `FreeFormNotFitted`) and an aim of `1e-300` to be `PathCause::Fit` naming piece 1.

### 23.6 Counts against a polyline, and cost

The pin has no free-form fitter to count against; the comparison is DX4's polyline within the same aim (the number of straight edges the flatness bound needs). Release build, throwaway timer in an uncommitted test, mean of 5 fits; "measured" is the two-sided deviation on the test's dense samples.

| curve | aim | pieces (arcs) | polyline edges | proved bound | measured (curve to arcs / arcs to curve) | fit time |
|---|---|---|---|---|---|---|
| circle quarter, r = 1 | 1e-2 / 1e-4 / 1e-6 | 1 / 1 / 1 | 16 / 128 / 1,962 | 5.5e-3 / 8.6e-5 / 6.7e-7 | 2.2e-16 / 4.6e-16 | 34 / 32 / 45 us |
| ellipse quarter 5 x 2 | 1e-2 | 8 (8) | 29 | 9.8e-3 | 4.5e-3 / 4.5e-3 | 0.49 ms |
| | 1e-4 | 30 (30) | 256 | 1.0e-4 | 4.6e-5 / 4.6e-5 | 2.8 ms |
| | 1e-6 | 148 (148) | 2,814 | 9.9e-7 | 4.8e-7 / 4.8e-7 | 17.5 ms |
| parabola 4 x 4 | 1e-4 | 48 | 346 | 9.8e-5 | 4.9e-5 / 4.9e-5 | 4.6 ms |
| | 1e-6 | 232 | 3,712 | 1.0e-6 | 4.9e-7 / 4.9e-7 | 24.7 ms |
| hyperbola, w = 2 | 1e-4 | 64 | 296 | 9.9e-5 | 1.2e-5 / 1.2e-5 | 4.9 ms |
| | 1e-6 | 252 | 3,242 | 1.0e-6 | 3.2e-7 / 3.2e-7 | 24.3 ms |
| S cubic (one inflection) | 1e-4 | 60 | 310 | 1.0e-4 | 4.7e-5 / 4.7e-5 | 7.3 ms |
| | 1e-6 | 256 | 3,144 | 1.0e-6 | 4.1e-7 / 4.1e-7 | 34 ms |
| arch cubic | 1e-4 | 52 | 256 | 9.9e-5 | 4.7e-5 / 4.7e-5 | 6.5 ms |
| | 1e-6 | 240 | 3,566 | 9.9e-7 | 4.6e-7 / 4.7e-7 | 33 ms |
| quintic wave (two inflections) | 1e-4 | 80 | 314 | 1.0e-4 | 5.0e-5 / 5.0e-5 | 27 ms |
| | 1e-6 | 348 | 3,814 | 1.0e-6 | 4.9e-7 / 4.9e-7 | 144 ms |

Arcs take 4 to 19 times fewer pieces than straight edges (3.6 at `1e-2`, 8 to 19 at `1e-4` to `1e-6`) (a fit of `n` arcs is `O(aim^(-1/3))` against a polyline's `O(aim^(-1/2))`), at about 0.1 to 0.4 ms per piece to prove. The bound is about twice the measured deviation (the dyadic halving stops at the first piece that passes, so the typical piece is inside the aim by half; the bound is the worst piece, and near the ends the cap bound is first order in the box). A circle's quarter takes one box of its polynomial and about 30 near its ends (`34 us` to `45 us`), whatever the aim.

Open questions:
1. A wider arc (to a half turn) and a better junction would cut the counts; each needs its own simplicity argument.
2. `FreeForm::Arcs { aim }` in DX4's writer (R12 has no SPLINE or ELLIPSE): the writer converts from pieces and would call `fit_path` before `exact_piece`; not wired.
3. A closed curve's seam tangent and an interior cusp.

## 25. DX10 as built (11-29)

The file around the entities (`scx-dxf/src/file.rs`; `write.rs`), closing §22's open question 2: DX4 wrote entities only, and `write_dxf` and `write_shapes` now write, by default, a file with what the format needs besides them. TEXT and MTEXT (§22 open question 3) are not touched.

### 25.1 What exists

- **`WriteOptions { file: FileModel, units: Units, .. }`** (both new, `Copy` kept). `FileModel::Complete` is the default; `FileModel::Entities` is DX4's file unchanged in structure (a header and the entities). `units` is `$INSUNITS`; the default is `Units::Unitless` (0): the writer does not know what the numbers are, so it says so.
- **R2000 (`AC1015`), complete**, in the reference's order:
  - `HEADER`: `$ACADVER`, `$DWGCODEPAGE` (`ANSI_1252`: every byte written is ASCII), `$INSBASE`, `$HANDSEED`, `$CLAYER`, `$INSUNITS`, `$MEASUREMENT` (0 for the inch, foot, mile, microinch, mil, yard and the four US survey units, 1 for the rest of the table, absent for an unstated or unknown unit), and `$EXTMIN`/`$EXTMAX` when there are entities.
  - `CLASSES`: `ACDBDICTIONARYWDFLT`, `ACDBPLACEHOLDER`, `LAYOUT`.
  - `TABLES`, all nine, the empty ones included: `VPORT` (`*Active`, looking down on the extent, centred on it, a height of 1.1 times the larger of its height and width over 1.5, so the file opens zoomed to fit), `LTYPE` (`ByBlock`, `ByLayer`, `Continuous`), `LAYER` (`0` and the entities' layer, each with lineweight -3 and the `Normal` plot style), `STYLE` (`Standard`), `VIEW`, `UCS`, `APPID` (`ACAD`), `DIMSTYLE` (`Standard`; the record's handle is group 105), `BLOCK_RECORD` (`*Model_Space`, `*Paper_Space`, each naming its layout).
  - `BLOCKS`: `*Model_Space` and `*Paper_Space`, each a `BLOCK` and an `ENDBLK` owned by its block record (the paper space's with group 67).
  - `ENTITIES`: every entity carries its owner (group 330, the model-space block record).
  - `OBJECTS`: the root dictionary (`ACAD_GROUP`, `ACAD_LAYOUT`, `ACAD_PLOTSTYLENAME`), an empty group dictionary, the layout dictionary with the `Model` and `Layout1` `LAYOUT` objects (each pointing at its block record, which points back), and the plot style dictionary (with default) holding the `Normal` placeholder.
- **Handles.** The file model's are fixed below `0x100` (a layer after layer `0` from `0x30`); entities run from `0x100`; `$HANDSEED` is the next free one.
- **R12 (`AC1009`), complete, is the minimal form kept**: `HEADER` (`$ACADVER`, `$INSBASE`, `$CLAYER`, `$INSUNITS`, the extent), `TABLES` with `LTYPE` (`CONTINUOUS`), `LAYER` (`0` and the entities' layer) and `STYLE` (`STANDARD`), `ENTITIES`, `EOF`. No handles, as before.
- **`scx_testkit::dxf::{FileStructure, R2000_STRUCTURE, R12_STRUCTURE, check_structure, pairs}`**: the structure as data (sections in order, tables with the records each must hold, blocks, classes, root dictionary keys, layouts) and a checker that adds: counts in group 70 equal the records, `ENDTAB`/`ENDSEC`/`BLOCK`/`ENDBLK` balance, every entity's layer is in the layer table, handles are unique, every owner and pointer (330, 340, 350, 390) resolves, `$HANDSEED` is above every handle, every entity's owner is the model-space block record, the root dictionary reaches the layout dictionary and each layout is a `LAYOUT` whose block record points back, `Normal` is a plot style, and R12 has no handles.

### 25.2 Where the truth comes from, and what it is not

The structure is kept as data in the testkit from the format reference's list of what a drawing holds (the section order, the nine tables, the two blocks, the root dictionary and layouts), and cross-checked against the pin's writer, which opens in AutoCAD and records two lessons the reference states less plainly: a strict reader refuses a file that leaves an empty table out (the pin's #9144), and R2000 wants a lineweight and a plot style on every layer (hence `ACAD_PLOTSTYLENAME`, `Normal` and the `CLASSES`). No port of the pin's shape: its `Out` and handle scheme are its own; this writer's fixed handles and one-pass assembly are different.

**Not verified against AutoCAD itself.** No AutoCAD, and no ODA or other consumer of the format, is available in this environment. What is checked is that the file is internally consistent by the checker above, that DX2's `read` reads it (the units, version, blocks and entities), and that it has the same structure as the pin's writer. Whether AutoCAD opens it without a repair message is for Brett to try: a file from `write_dxf` with one entity of each kind is the test.

### 25.3 Decisions, for and against

1. **`Complete` is the default, with `Entities` kept.** For: a caller who writes a file wants one that opens; the bare form is a test and diagnostic form. Against: the default output of every existing caller changes (4.4 KB more for R2000); tests and callers that read the section list had to follow (DX4's `entities` decoder now ignores the other sections and its section-list test names both forms).
2. **One layer in the tables, the options' layer.** For: that is what the writer takes (one `layer` option); the table carries `0` and it. Against: a multi-layer drawing needs per-shape layers in the API, which is not here; the tables are written from a list so it is a small change.
3. **The extent is a box that encloses, not a fit.** For: `$EXTMIN`/`$EXTMAX` and the `*Active` view need only hold the drawing (an arc's box is its disc's, an ellipse's the disc of its major semi-axis, a spline's its control hull, a bulge's the disc about the chord midpoint at the arc's radius plus the chord). Against: the view is larger than a fitted one for arcs; AutoCAD recomputes it on a zoom to extents.
4. **Units are `Unitless` unless the caller says.** For: no invented unit (04's rule). Against: a caller that forgets writes a file that is unitless, which AutoCAD reads as the unit of its settings.
5. **`$MEASUREMENT` only from known units.** For: no guess. Against: an unstated unit leaves the default (English).
6. **The R12 minimal form has `$INSUNITS`.** For: units survive in R12 too (DX2 reads it). Against: a strict R12 reader may not know the variable; LibreCAD and QCAD write it in R12, and AutoCAD ignores unknown header variables, but this is not tried here.
7. **A smaller `DIMSTYLE` than AutoCAD's own.** For: the pin writes a name and a flag, and AutoCAD fills the defaults (a long list copied from memory is a worse risk). Against: not tried here.
8. **Layout object values** (sheet 420 by 297, plot flags 16, 32, 128, 512, 1024) are the pin's. For: they are known to open. Against: arbitrary; the layout is not meant to be printed from.

### 25.4 Tests (`scx-dxf/tests/corpus.rs`, 2 new; `tests/write.rs`, 1 changed)

- `a_written_file_reads_back_to_the_corpus_truth_in_both_versions`: 40 rounds per version of 8 random entities from `scx_testkit::dxf::entity` (R12: line, circle, arc, polylines; R2000 adds ellipse and spline, rational included), turned into `PathShape`s, written, read with DX2's `read` and compared with the corpus checker (`check_entity`: geometry, layer, elevation, thickness, normal; the quadrant arcs' exact ends, the bulge radius and sweep `4 atan b`), and where the round is lines, circles and arcs only, the written entity groups equal `entity_groups(truth)` numerically bit for bit after the handle, owner and subclass groups are removed.
- `the_written_file_has_the_structure_the_reference_lists`: four (layer, units) pairs (`0` with 0, `Walls` with 4, `A-B C` with 1, `walls` with 24) in both versions against the structure data, read by `read` (units, version, the two blocks); the checker rejects a handle twice, a dangling owner, a missing record and a block record that does not point back; the bare form fails the structure and is under a fifth of the size.
- `the_file_is_sections_the_reader_reads` (`write.rs`): the R2000 sections are `HEADER, CLASSES, TABLES, BLOCKS, ENTITIES, OBJECTS`; the bare form's are `HEADER, ENTITIES`.
- 74 tests in `scx-dxf` pass (the 72 of before and these two), 288 with `scx-testkit`'s.

### 25.5 Added bytes and time

Release build, a throwaway timer in an uncommitted test (not committed), best of two runs on the main build machine under other jobs' load (the second run's times were about 1.5 times the first's, so only the differences between rows of one run mean anything). "Entities" is `FileModel::Entities`, "Complete" the default. Per entity inside a 1,000-entity file (bytes and microseconds), and the whole file of one entity:

| R2000 entity | per entity: bytes | per entity: bytes, complete | file of one: bare | file of one: complete | fixed overhead |
|---|---|---|---|---|---|
| LINE | 100 | 107 | 403 B | 4,799 B | 4,396 B |
| CIRCLE | 88 | 95 | 396 B | 4,778 B | 4,382 B |
| ARC | 116 | 123 | 424 B | 4,806 B | 4,382 B |
| ELLIPSE | 153 | 160 | 513 B | 4,923 B | 4,410 B |
| SPLINE (cubic) | 269 | 276 | 571 B | 4,967 B | 4,396 B |
| LWPOLYLINE, 10 vertices | 279 | 286 | 641 B | 5,051 B | 4,410 B |
| R12 LINE | 64 | 64 | 314 B | 649 B | 335 B |
| R12 CIRCLE / ARC | 50 / 66 | 50 / 66 | 305 / 321 B | 640 / 656 B | 335 B |
| R12 POLYLINE, 10 vertices | 527 | 527 | 836 B | 1,171 B | 335 B |

- **Fixed overhead** (the file model): about 4.4 KB for R2000, 335 B for R12, independent of the entities. Time: the whole file of one entity went from 4.5 us to 24.6 us (R2000 line) and 2.8 to 4.7 us (R12); about 20 us and 2 us in the run's own units (the earlier quieter run, before the pin's lessons were added, gave 13.6 us). It is paid once per file.
- **Per entity**: R2000 +7 bytes (the `330` owner group, `330\n1F\n`); R12 +0. Time per entity inside a 1,000-entity file is the same to within the noise (R2000 line 1.42 us bare against 1.04 us complete in the one run; 0.77 and 0.77 in the quieter one). The extent bookkeeping (a box per entity, a handful of comparisons) is in both rows and is not separable from the noise. The header the bare form writes grew by `$INSBASE`, `$CLAYER`, `$INSUNITS` and the extent, so the bare file of one is 73 B larger than DX4's (330 B) and the DX4 per-entity table of §22.4 is unchanged to within 3 bytes.

### 25.6 Open questions

1. **Brett: open one file from `write_dxf` in AutoCAD** (R2000 and R12) and report any repair message; decisions 6 and 7 are the likeliest causes.
2. Per-shape layers in the writer's API, and then one `LAYER` record each (decision 2).
3. Linetypes beyond `Continuous` and layer colours (the pin has DASHED and HIDDEN with colour per layer).
4. `$EXTMIN`/`$EXTMAX` and the view as a fit (certified boxes from `scx_planar`) rather than an enclosure.
5. TEXT and MTEXT (§22 open question 3), the `STYLE` table's use by text, and the `\U+XXXX` encoding on the write side.

## 26. TE3 as built (11-29)

`scx-teeth` now makes the outline of a toothed part: one tooth of exact pieces, repeated by exact rotation, for a shaft and for the broached hub that fits it. It depends on `scx-planar` for `Segment` (layers.txt already orders it below). New module `outline.rs`, derived from the pin's `outline.rs` at 03e16c9e; `hub_for` and `HubFit` are in `hub.rs` (from the pin's `involute.rs`). Headers record the changes.

Public API.
- `Outline`: private fields; `teeth()`, `tooth() -> &[Piece]`, `gap() -> f64`, `turn(k) -> [cos, sin]`. Built only by the crate. (79 §3.7 had pub fields; private ones keep the gap a proof of the pieces it covers.)
- `Piece` (`#[non_exhaustive]`): `Segment(scx_planar::Segment)`, `Flank(Flank, Side)`, `Fillet(Fillet, Side)`, `HubFlank(HubFlank, Side)`; `start()`, `end()`. `Side { Lower, Upper }`: lower is the curve mirrored in the x axis and run as its parameter rises, upper the curve as given and run as its parameter falls. Both run counter-clockwise.
- `RackCut::outline()`, `HubForm::outline()`, and `external(rack, budget, stop)`, `hub(rack, fit, budget, stop)`.
- `HubFit { side_clearance, hub_addendum, tip_clearance, hub_fillet_radius, form_clearance }` (the pin's `Fit`) and `hub_for(&RackCut, &HubFit) -> Result<HubSpaces, TeethError>`.
- `RackCut::pressure_angle()` and `RackCut::form_radius()` (the radius of the join).
- `TeethRefusal` gains `HubReachesFillet` and `HubRoundsReachTips`. `Quantity` gains `SideClearance`, `HubAddendum`, `TipClearance` and `FormClearance`.
- Removed: `pub mod series` (`inv_over`, `roll_angle_over`, `SERIES_REACH`). `inv` and `roll_angle` stay at the root, from a private module.

The tooth.
- The window runs from `-pi/z` to `pi/z`: the middle of one space to the middle of the next (for a hub, the middle of one of its teeth to the next). Its ends come from `sincosd(180/z)`, so they are mirrors bit for bit.
- External: half root arc, lower fillet, lower flank, tip arc, upper flank, upper fillet, half root arc. The root arcs are left out only where the rack's tip rounds meet (`uc == pitch/2`).
- Hub: half minor arc, lower hub flank, lower round, root arc, upper round, upper hub flank, half minor arc. With sharp corners there are no rounds; where the rounds meet there is no root arc.
- All arcs are `Segment::arc(.., Sense::Forward)`, with ends computed once in `f64`.

Decisions, with the case for and against.
1. **The rotation is exact.** `turn(k)` reduces `j = k mod z`, mirrors to `z - j` when `2j > z`, and takes `sincosd(360 j / z)` (360 j < 2^41 is exact; one rounding in the quotient). So the turn depends only on `k mod z`, the turns to `k` and `z - k` are mirrors bit for bit, and quarter and half turns are exact. For: the `2pi/z` symmetry is a property of the definition, not of a sampled chain. Against: each turn is one correctly rounded `sincosd`, not a product of one-tooth turns. Its error does not grow with `k`, which is the point.
2. **Closure is a proved bound, reported.** `gap()` bounds the distance between the true ends of each pair of neighbouring pieces, and between the last end and the next tooth's first start turned by the enclosure of `2pi/z`. The curve ends are enclosed over `Ivl` through the pieces' own evaluators. No allowance refuses; `Overflow` only if a point or the gap is not finite. Measured: at most `1e-13` of the outer radius on every test case and on the 1,500+ accepted plausible shafts (asserted at `1e-13` on the named cases, `1e-12` on the random ones). For: it replaces the pin's `1e-9 (1 + size)` join check with the arithmetic's own uncertainty. Against: a caller who wants a threshold applies it.
3. **No fixed loops remain in TE3.** The row's `0..200` was the join (gone in TE2). `ARC_ROUNDS` (64 chords per arc) and the `0..80` crossing tree belong to the points view, which is TE6's. The outline's own work is constant per tooth, so there is nothing to put on the Budget: `external` and `hub` take one only for the cut.
4. **`hub_for` keeps the pin's rules without its slack or caps.**
   - `minor = r - hub_addendum m`, `space_width = s + side`, `major = ra + tip`.
   - `HubReachesFillet` when `minor < form_radius + form` (exact compare).
   - Then `form()`.
   - Where the rounds reach past the hub's form radius and the shaft's tips are beyond it: `HubRoundsReachTips` when `tip_half + side/(2r) > centre_angle + acos((ra^2 + c^2 - rho^2)/(2 ra c))`. That is, the turned tip corner lies inside the round's circle.
   - Dropped: the pin's `1 + 1e-12` on the reach, the 5-module cap on the hub addendum, and the length caps.
   - For: each refusal is a stated geometric cause, and the tests find each boundary exactly. Against: at the boundary the decision is within a few ulps.
5. **The clearance truth, as stated and tested.** On every radius where both flanks exist, the hub's flank is the shaft's turned by exactly `side/(2r)`. They are the same involute, so the gap along the common normal is `rb side/(2r)` everywhere on the flanks: the pin's "play" `side cos a / 2`. The hub's tips keep the form clearance: `minor - form_radius >= form`, with equality to a few ulps at the largest hub addendum accepted. Reading "hub minus shaft clearance equals the stated form clearance on the flanks" this way is mine; say if a different statement was meant.
6. **The series are removed (TE2's open question).** See the measurement.
7. **`NotProved` stays on `ErrorKind::Unsupported`**, as asked.

Measured. The series against the closed form `u - atan2(u, 1)` for `HubFlank`. Throwaway harness, release build, not committed. `scx_nurbs::fit::fit_within` at degree 3 on the spline-shaft hub (module 1.5, 20 teeth, 30°), varying the minor radius:

| minor | aim | spans | evals series / closed | ms series / closed |
|---|---|---|---|---|
| `rb` (from the base circle) | 1e-6 | 16 | 6,004 / 6,226 | 13.7 / 10.6 |
| `rb` | 1e-9 | 126 | 556,398 / 563,775 | 1,308 / 1,020 |
| `1.001 rb` | 1e-9 | 64 | 132,520 / 136,855 | 284 / 250 |
| `1.01 rb` | 1e-9 | 64 | 140,263 / 143,203 | 287 / 257 |
| `1.03 rb` | 1e-6 / 1e-9 | as above | identical | identical |
| typical (`r - 0.75`) | 1e-6 / 1e-9 | 8 / 32 | identical | identical |

- The series save 1 to 4% of evaluations and cost 10 to 30% more time where they act. The span counts are the same.
- They act only below `u = 1/4`, a minor radius under about `1.03 rb`. Typical hubs never take them.
- A single point's enclosure (the outline's gap proof) never takes them.
- The enclosure over a short range is far narrower with them (over the first `1e-3` of a domain from the base circle, 3.4e-6 against 1.9e-2), but the fit's certificate does not need that.
- So they go, with their five tests (below) and about 160 lines. TE1 decision 4's 26,000-times narrowing is true and unused.

Work added per outline: constant per tooth. External: 2 `f64` piece evaluations to place the arcs, 8 for the finite check, 8 `Ivl` evaluations for the gap, and 1 `Ivl` `sin_cos` for the seam. Hub: 2, 4 and 4, and 2 `f64` `sin_cos` for the round centres. The pin's outline sampled every piece to points (up to 64 chords per arc and the curves to a tolerance) and built the crossing tree. That is TE6's view now.

Tests: 38 in all (32 before). `tests/outline.rs` adds 10. `tests/series.rs` adds 1: `roll_angle` within half an ulp of `atan u` on `(0, 1/4]` against the double-double reference.
- Truths:
  - The turn is exact: periodic, mirrored bit for bit, exact quarter and half turns, and inside the `Ivl` enclosure of the true `2pi k/z` (z from 6 to 4,096, and `u32::MAX` teeth where accepted).
  - Every outline is a closed chain from root to tip (9 shafts). The kinds are in order, every joint and the seam are within `gap() <= 1e-13 ra`, the window's ends are mirrors, the radii are `rf..ra`, and the area is counter-clockwise. The polar angle may turn back on an undercut fillet, so the pin's angle order is checked by area instead.
  - A hub outline is a closed chain with rounds that touch, for rounds 0.3, 0 and 0.05. Each round meets the flank at right angles to the radius (tangent) and touches the major circle, `|c| + rho = major`.
  - The hub's flank stands off the shaft's by `side/(2r)` at every radius (8 shafts × 4 clearances, `1e-12`).
  - The form clearance is met exactly at its limit (bisection on the hub addendum, 8 shafts × 3 clearances).
  - The rounds are refused exactly where they reach the turned tip corner. This is the pin's three (side, tip) cases. At the bisected limit the corner is `rho` from the round's centre to `1e-9`, and `1e-6` past it is `HubRoundsReachTips`.
- Ported by cause:
  - `a_hub_follows_its_shaft`, with the refusals now named.
  - The crossing test: `involute_outlines_are_accepted_only_when_they_do_not_cross_themselves`. It uses the pin's grid and the `x12` shaft (refused), and 1,000 random shafts rather than 3,000, each traced against a dense-sample oracle within the tooth and against the next tooth.
  - `plausible_numbers_give_sound_outlines_or_a_refusal`, with more than 1,500 accepted.
  - A hostile sweep through `external`, `hub`, `hub_for` and the outlines, including 0, 1 and `u32::MAX` teeth on a finite Budget.
- Removed on purpose, with the series:
  - `the_series_hold_the_closed_form_and_are_narrower_near_zero` proved the series held the closed form and were narrower near zero.
  - `the_series_hold_across_zero_and_away_from_it_the_closed_form_is_kept` proved the switch to the series was sound across zero, and that away from zero the closed form was kept.
  - `jets_through_the_series_hold_the_derivatives` proved the tail bound held the jet's derivatives.
  - `f64_generic_forms_match_the_functions` proved the generic forms equal `inv` and `roll_angle` over `f64`. `HubFlank` now writes `u - atan2(u, 1)`, which is `roll_angle` bit for bit since both `atan`s are correctly rounded.
  - `near_the_base_circle_the_hub_flank_enclosure_is_narrower` proved the flank's enclosure narrower with the series.
- Pin tests not ported, by owner:
  - Points, chords, `radii`, tolerances, the crossing tree (`Ring`), `outline_crossings` and spline views: TE6.
  - Pairs, `through_a_cycle`, mesh gaps and the round-reach pair checks: TE5.
  - The planner's word lists in `hostile.rs`: not truths.

Open questions:
1. No proof that an accepted outline does not cross itself. Fillets are proved apart (TE2), and the oracle finds no crossing on 1,000+ shafts. A certified piece-to-piece check would be TE5's curve distance.
2. The full round (`uc == pitch/2` exactly) is reachable only by exact arithmetic, so the no-root-arc branch is untested. When `uc` is a few ulps below it, the root arc is a few ulps long. A consumer must read a `Forward` arc whose ends are within rounding as short, not as a full circle.
3. Decision 5's reading of the clearance truth.
4. `NotProved` stays on `Unsupported` (TE2's question, still open).

## 27. SK2 as built (11-29)

The 2D arc helpers of `scx_num::math` (`unit_2d`, `unit_between_2d`, `left_normal_between_2d`, `tangent_arc_centre_2d`, `bisector_centre_2d`, `is_square_to_radius_2d`, `circumcentre_2d`, `three_point_circle_2d`, `arc_third_point_2d`), reworked in place. The names and the `[f64; 2]` arguments are kept, so `scx-algo`'s xplat test and every caller still read them; only the return types changed.

### 27.1 What exists

- **`ArcRefusal`** (`kind()` is `Refused`, `name()`, `Display`, `Error`): `NotFinite`, `Coincident` (equal doubles), `Collinear` (`orient2d` zero, exactly), `ChordAlongTangent` (the direction's dot with the chord zero, exactly), `NoDirection` (a zero direction), `SweepNotProper` (outside `(0, 2 pi)`), `RadiusTooSmall` (`4 r^2 < |c|^2` exactly, or `r < 0`), `NoSize` (neither radius nor sweep), `Unrepresentable` (the result is beyond the doubles). Every cause is decided from the input doubles exactly; none is a length or area floor.
- **Results with certified bounds.** `ArcPoint2 { point, bound }`, `ArcCircle2 { centre, radius, centre_bound, radius_bound }`, `ThreePointArc2 { circle, sweep, sweep_bound }`. Each value is the true value of the construction from the input doubles to within its bound. A float filter returns its own value when its certified bound is at most `2^-42 |v|`; otherwise a double-word tier, and otherwise the exact path (computed in `expansion` and rounded once, bound `EPSILON |v|` plus the subnormal step); see 27.4. The sweep is `2 atan2(|a x b|, -(a . b))`, bound `4 EPSILON` from the exact cross and dot, or the filter's wider bound. Every decision (refusal, side, chosen middle) is the exact one on every tier. An ill-conditioned arc (three points a hair off one line, a direction a hair off the chord) is returned, with its huge but valid circle and the bound on it.
- **Signatures.** `unit_2d -> Option` (the zero vector or not finite: there is one cause, and the callers' `unwrap_or` idiom stays); `unit_between_2d`, `left_normal_between_2d -> Result<[f64; 2], _>`; `tangent_arc_centre_2d -> Result<ArcCircle2, _>`; `bisector_centre_2d`, `circumcentre_2d`, `arc_third_point_2d -> Result<ArcPoint2, _>`; `is_square_to_radius_2d -> Result<bool, _>` (`SQUARE_TOL`, the pin's `1e-6`, is public; the decision is `(d . w)^2 <= tol^2 |d|^2 |w|^2`, exactly); `three_point_circle_2d -> Result<ThreePointArc2, _>`.
- **Half-sweeps.** `arc_third_point_2d` with a sweep takes the cursor's side by `orient2d` and puts the middle at `(s + e + c' tan(sweep / 4)) / 2`: total for every sweep in `(0, 2 pi)`, where the pin's `asin` clamp is not. With a radius, it picks among the four middles (`r +- k` either side) the one nearest the cursor, with the small offset as `(|c|^2 / 4) / (r + k)` so it does not cancel.
- **Built on `three_point_circle_2d`.** `circumcentre_2d` and `three_point_circle_2d` share one exact `circle_parts` (one `orient2d`, the exact cross, the exact centre numerators).
- **Removed** (dead after the rework): `dot_2d`, `along_2d`, `midpoint_2d` (private), `Approx::clearly_below`.

### 27.2 Tests

`scx-num/tests/arc_2d.rs`, 9 tests, each against `scx_testkit::rat`: unit vectors and their refusals (`f64::MAX` components included); the circle through three points is the exact circle within its bound, on near-collinear, tiny (`1e-300`) and huge triples; sweeps of `pi/2`, `pi` and `3 pi/2`; points on one line refused only when `orient2d` is zero (a point one ulp off gives a circle); the third point by radius and by sweep, nearest the cursor, with a sweep up to the double below `2 pi`; the tangent arc touches its direction at its start; the bisector centre; square to a radius at and across the `1e-6` decision. The pin's six `sketch_arc.rs` tests are among them, tightened from `1e-9` to the bounds. In `math.rs`, two tests check the tiers against the exact paths: the float filters on random and near-degenerate inputs (each filtered value within its bound plus the exact rounding of the exact one, each decision equal), and the double-word tier on 2,000 circles and bisectors whose centre is near the origin against large coordinates, where the float filter cannot bound the value. `xplat_pin`'s `circles` hash is regenerated (`0x888052b0ab1ddfad`; the others unchanged), the same natively and on `wasm32-wasip1`.

### 27.3 Against the pin (`t_math`)

The nine `t_math` tests are kept; scx's result is mapped to the pin's shape (`.ok()`, the circle as `(centre, radius)`, the arc as `(centre, radius, sweep)`). Every difference is a named pin defect in `scx-difftest/tests/diff/pin_arc.rs` (and `pin_defects.rs` for `three_point_circle_2d`), judged against exact rational truth computed in the test by a different route.

| test | inputs | exact | within tolerance | pin defects | of them `better` |
|---|---|---|---|---|---|
| `unit_2d` | 125 | 72 | 35 | 18 | 16 |
| `unit_between_2d` | 3,125 | 2,028 | 895 | 202 | 103 |
| `left_normal_between_2d` | 3,125 | 1,944 | 999 | 182 | 78 |
| `tangent_arc_centre_2d` | 3,125 | 1,540 | 559 | 1,026 | 115 |
| `bisector_centre_2d` | 3,125 | 1,679 | 1,013 | 433 | 71 |
| `is_square_to_radius_2d` | 3,125 | 2,236 | 0 | 889 | 5 |
| `circumcentre_2d` | 3,125 | 1,416 | 997 | 712 | 113 |
| `three_point_circle_2d` | 3,125 | 990 | 942 | 1,193 | 181 |
| `arc_third_point_2d` | 3,125 | 2,018 | 164 | 943 | 791 |

0 mismatches, with the filters in (the exact and within-tolerance split moves with which tier answers; the defect totals per test and the `better` list are the exact-only build's; within `three_point_circle_2d` two defects now count as ill conditioned, 260 where it was 258). **`better`** is used only where the exact predicate decides a case the pin's epsilon decided wrongly: the pin refused a valid input at a floor, or picked the wrong branch. All 1,473 are listed, one per line with the input, in `79-data/sk2-better.tsv`:

- `unit_2d` 16, `unit_between_2d` 103, `left_normal_between_2d` 78: the pin's `1e-9` length floor refused a non-zero vector.
- `tangent_arc_centre_2d` 33 at the chord floor (`|w| <= 1e-9`) and 82 at the along-the-chord floor (`|n . w| <= 1e-9 |w|`).
- `bisector_centre_2d` 71: the chord floor.
- `is_square_to_radius_2d` 5: the radius floor (the pin answered "not square" for a short radius).
- `circumcentre_2d` 113: the area floor refused points not on one line.
- `three_point_circle_2d` 105 at the area floor, 27 at the chord-to-radius floor, and 49 where the pin's `asin` chose the short arc for the long one or the reverse.
- `arc_third_point_2d` 754 where the pin refused a sweep at or below `1e-9`, 21 at its chord floor, and 16 where it put the middle on the wrong side of the chord.

The other defects are not labelled `better`, because the pin's answer there is out of range or out of contract rather than decided wrongly: the pin overflowed or returned a non-finite value where scx gave the true finite one (unit 2, `unit_between` 99, `left_normal` 104, tangent 240, bisector 105, circumcentre 391, three-point 457, third point 69, square 4); scx refused with `Unrepresentable` where the true centre is beyond the doubles and the pin returned a value (bisector 9); the pin's plain `f64` was ill conditioned and off by more than the tolerance (tangent 55, bisector 33, circumcentre 208, three-point 260, third point 2); and the input is outside the pin's contract: a non-finite input (tangent 616, bisector 215, square 819, third point 81) or a zero direction (square 61).

The pool reached no sweep at or above `TAU - 1e-9`, no radius under half the chord, and no square decision inside the `1e-6` band; `arc_2d.rs` covers each.

### 27.4 Added work per call

Each helper runs, after its finite and coincidence checks (double comparisons):

1. **A float filter** (`Fe`): the same construction in `f64`, each value carrying a certified bound on its distance from the true value of the input doubles, by the standard running error analysis (each step adds `2^-53 |v|`, its bound arithmetic covered by a factor `1 + 8 EPSILON`, plus sixteen of the smallest subnormal for underflow; an overflow leaves an infinite or NaN bound, which decides nothing). A sign (the cross product for collinearity and the side, `n . w` for the chord, the square test's difference, `4 r^2 - |c|^2`) is taken only when the value is farther from zero than its bound, which replaces `orient2d` and the exact signs on that path. A value is returned only when its bound is at most `2^-42 |v|` (or `2^-1000`). For the sweep, the half-angle `atan2(y, x)` moves by at most `delta / (max(|x|, |y|) - delta)` for a bound `delta` on `x` and `y`, plus `atan2`'s own rounding. For a radius, the nearest of the four middles is accepted only when it is nearer than every other by more than both bounds and the exact path's own rounding, so the choice is the exact path's; ties fall through.
2. **A double-word tier** (`Dw`), for a circle centre or bisector point whose sign the filter decided but whose coordinate it could not bound: the numerator `t d + n` (or `m L + turned along`) in `hi + lo` arithmetic from `two_sum` and `two_prod` with a certified bound (per step `8 u^2 (|a| + |b|)` for a sum, `16 u^2 |a| |b|` for a product, twice what the steps lose), then one `Fe` division. Inputs up to `2^200`, so nothing overflows.
3. **The exact path**, as before (27.1), for whatever neither certifies.

Time, release, min of 5 runs over 1,000 random triples in `[-10, 10]^2`, 200 repetitions, throwaway timer not committed, pin and scx in the same run (a loaded build machine); "before" is the exact-only build above, with its own run's pin:

| helper | pin | scx before | scx after | after / pin |
|---|---|---|---|---|
| `unit_2d` | 6.1 ns | 12.8 ns | 14.5 ns | 2.4 |
| `unit_between_2d` | 5.5 ns | 14.3 ns | 17.4 ns | 3.2 |
| `left_normal_between_2d` | 6.2 ns | 15.2 ns | 17.5 ns | 2.8 |
| `tangent_arc_centre_2d` | 22.7 ns | 1,876 ns | 63.3 ns | 2.8 |
| `bisector_centre_2d` | 7.4 ns | 1,904 ns | 17.1 ns | 2.3 |
| `is_square_to_radius_2d` | 20.8 ns | 3,243 ns | 38.0 ns | 1.8 |
| `circumcentre_2d` | 4.1 ns | 2,714 ns | 27.7 ns | 6.8 |
| `three_point_circle_2d` | 25.5 ns | 3,296 ns | 62.4 ns | 2.4 |
| `arc_third_point_2d`, by sweep | 16.1 ns | 706 ns | 44.2 ns | 2.7 |
| `arc_third_point_2d`, by radius | 59.3 ns | 1,512 ns | 91.0 ns | 1.5 |

The unit vectors were already plain `f64` (unchanged code; the spread is the machine). Every helper but one is within 3.2 times the pin. `circumcentre_2d` is 6.8: the pin's is the bare formula (about ten operations and a division, no finite, coincidence or collinearity check), and scx's 24 ns over it is those checks and the bound. With the float tier alone, `circumcentre_2d` took 94 ns, `three_point_circle_2d` 146 ns and `bisector_centre_2d` 29 ns: 2.4% (circles) and 0.6% (bisector) of these inputs fell to the 2.7 us exact path (27.5 item 7), and the double-word tier takes them instead.

How often each tier falls through on the `t_math` pool, counted on distinct inputs (the 25,125 inputs of the nine tests; side-channel counter, not committed). The pool is built to be hard (scales from subnormal to `1e300`, nearly collinear and coincident points, non-finite values), so these rates are an upper end. Inputs refused by the checks before the filter are not counted.

| helper | reach the filter | float tier misses | double-word certifies | exact path |
|---|---|---|---|---|
| `tangent_arc_centre_2d` | 2,177 | 539 | — | 539 (24.8%) |
| `bisector_centre_2d` | 2,289 | 709 | 38 | 671 (29.3%) |
| `is_square_to_radius_2d` | 2,169 | 409 | — | 409 (18.9%) |
| `circumcentre_2d` | 2,112 | 869 (355 on the sign) | 207 | 662 (31.3%) |
| `three_point_circle_2d` | 2,108 | 992 | 95 | 897 (42.6%) |
| `arc_third_point_2d`, by sweep | 1,549 | 40 | — | 40 (2.6%) |
| `arc_third_point_2d`, by radius | 29 | 8 | — | 8 (27.6%) |

On the timing pool every sign is decided by the float filter and every value by the float or double-word tier.

### 27.5 Decisions, for and against

1. **Kept in place, with the `_2d` names and `[f64; 2]`.** For: `scx-algo`'s xplat test and the pin-shaped callers keep compiling; SK1 re-exports. Against: `Point2`/`Vec2` types would say more; that is SK1's to wrap.
2. **More refusal causes than the brief's coincident/collinear.** `NotFinite`, `NoDirection`, `RadiusTooSmall`, `NoSize`, `Unrepresentable` are each a distinct exact condition a caller acts on differently. Against: a larger enum.
3. **The bound is the result's forward rounding only.** Each value is the exact construction from the input doubles rounded once, so the certified error against that construction is one rounding. Against: it says nothing about sensitivity to the inputs (a near-collinear triple's circle moves a lot when a point moves an ulp); see 27.6.
4. **`unit_2d` stays `Option`.** One cause, and every caller's idiom is `unwrap_or`.
5. **Contract changes.** A non-finite input is `NotFinite` and a zero direction `NoDirection`, where the pin computed through them (`is_square_to_radius_2d` answered `false` for a non-finite input and `true` for a zero direction).
6. **Filtered values are returned with their own wider bound, not proved equal to the exact rounding.** Proving that the filtered value rounds to the same double as the exact one needs double-double on every call, and without FMA (baseline x86-64 decides it at run time; `wasm32` has none) that costs most of what the filter saves. The filter's value is returned when its certified bound is at most `2^-42 |v|`, which is inside the difftest's relative `1e-12`, and every decision is the exact one. Against: a value may differ from the exact-then-round double in its last ten bits, so results depend on which tier answered (deterministically, from the inputs alone: the same on every platform, `xplat_pin` checks it).
7. **A double-word tier for circle centres and bisector points.** On the timing pool the float filter left 2.4% of circle centres and 0.6% of bisector points to the 2.7 us exact path, each a coordinate near zero against large inputs (`t + n / d` cancels). The double-word numerator certifies these at about 30 ns. Against: more code with its own bound derivation (in the code, with twice the room; the `math.rs` test checks it against the exact path). Rejected: a looser threshold (`2^-40` still misses 0.4%), and a bound relative to the input scale (it fails a per-coordinate relative check against truth).

### 27.6 Open questions

1. Whether callers (inference, snapping) want a condition number with each result as well: a certified bound on how far the construction moves per ulp of input. It is cheap from the same expansions (the denominators are exact), but no caller asks yet.
2. **The exact path's cost.** Inputs that reach it (near-degenerate ones; 3 to 43% of the hard `t_math` pool, none of the timing pool) still pay 0.7 to 3.3 us, mostly heap allocation in `Expansion`. Expansions on the stack (fixed-length for these degree-4 constructions) would cut that, if a profile ever shows it.
3. `is_square_to_radius_2d` keeps the pin's dimensionless `1e-6`; when SK1 lands, the tolerance belongs to the caller's angle resolution.

## 28. TE4 as built (11-29)

`scx_teeth::straight` makes straight-sided splines and serrations, and the hubs that fit them, as `Outline`s of exact `scx_planar::Segment` pieces (lines and arcs, ends computed once in `f64`). Derived from the pin's `straight.rs` at 03e16c9e; the header records the changes. New module `straight.rs` (about 900 lines with the turning play) and 12 truths in `tests/straight.rs`.

Public API (`scx_teeth::straight`, not re-exported at the root: `hub_for` would clash with the involute's).
- `TipCorner { Plain, Chamfer { size }, Round { radius } }`, `StraightFit` (the pin's `Fit`).
- `StraightSpline`, `StraightHub`, `Serration`, `SerratedHub { shaft, fit }`, each with `outline() -> Result<Outline, TeethError>`; `Serration::sharp_tip_radius`; `SerratedHub::major_diameter`, `minor_diameter`.
- `hub_for`, `serration_hub_for`, `turning_play`, `serration_play`.
- `TeethRefusal` gains `MinorNotBelowMajor`, `FlankMissesCircles`, `ChamferTooLarge`, `OuterRoundTooLarge`, `TeethMeetAtRoot`, `MinorClearanceTooLarge`, `HubRootRoundsTooClose`, `HubTipsTooClose`, `TurnsFreely`; `Quantity` gains `MajorDiameter`, `MinorDiameter`, `ToothWidth`, `FlankAngle`, `ChamferSize`, `MajorClearance`, `MinorClearance`. The pin's other causes are the existing `PointedBelowTip` (also where a round or chamfer takes the whole tip), `NoFlankLeft`, `SpacesMeetAtTips` and `RootRoundsOverlap`.

The tooth. The window is TE3's, `-pi/z` to `pi/z`, centred on the tooth (for a hub, on its space): half root arc, lower inner round, lower flank, lower outer corner (chamfer line or round), tip arc, then the upper half. The upper half is built once and the lower is its mirror reversed, bit for bit (`y` negated, sense flipped by the mirror and again by the reversal). A spline's flank is a line of one `y`, exactly `+-tooth_width/2`. A serration's flank normal is `sincosd(flank_angle/2)`, through the point of the mean circle at `sincosd(90/z)`; at 90 degrees the pair is exactly perpendicular.

Decisions, with the case for and against.
1. **Order of corners by cross product, not angle.** The pin took `atan2` of each corner and compared angles to `0` and `pitch/2` with `1e-12` and `1e-15` slacks. Here a corner is before the window's end when `cross(corner, edge) > 0`, and on or above the axis when `y >= 0`; an arc with equal ends is dropped, a reversed one refused. For: no platform trig and no slack on a decision. Against: at the boundary the choice is within a few ulps (a tooth whose two corners meet exactly on the axis keeps or drops a zero-length tip arc by one rounding).
2. **The rounds' turn is not checked.** The pin's sweeps were `wrapped(angle)`; the cross-sign checks I first wrote are redundant with `crossing` (its `along < 0` puts the centre on the right side of the flank's foot), so they are not in. A round that takes the whole tip fails the tip's `y >= 0` test as `PointedBelowTip`. The pin's `MinorRoundTooLarge` is unreachable for the same reason (the flank meets the minor circle before the round is laid) and is `FlankMissesCircles`. For: no dead variant. Against: a round larger than half the tooth is reported as "pointed", not as a round too large.
3. **`hub_for`'s corner test keeps `16 eps` of the hub's radius** where the pin kept `1e-9 (1 + r)`. The side clearance is met exactly by construction, so a fit whose least clearance is the side meets the test with equality up to the rounding of the points compared. For: `1e-9` was a hundred-thousandth of a micron on a 10 mm shaft and larger than the clearances asked for on a 1e-6 mm part. Against: a fit exactly on the limit may be refused by one ulp. The limit is found by bisection in the test and the measured least gap there is the clearance to `3e-5` (the oracle's own sampling).
4. **The turning play is ported on outlines**, not on the pin's `Pair` (TE5's). `first_touch` is the pin's search: a corner of one part reaching a line or round of the other, a round touching a line or round, each a closed form on a circle about the axis. The angles come from `fmath` (`atan2`, `acos`, `sin_cos`); the turns of the neighbouring teeth are `Outline::turn`'s exact ones. The tolerances stay as named constants (`ON_PIECE = 1e-9` of the outlines' size for a contact on a piece's end, `GRAZE = 1e-12` for a tangent cosine just past 1): they are about where contact lies on a piece, and TE5's certified distance replaces them. For: the play keeps working until TE5. Against: the two constants are the pin's, uncertified.
5. **No tolerance argument, no caps.** `outline()` takes nothing: the chord tolerance was for points (TE6's view). `MAX_TEETH` and `MAX_LENGTH` are gone; teeth count from 2, lengths above 0 up to what squares and sums can hold (`v^2 <= f64::MAX/16`, else `Overflow`).
6. **`spline_pair` and `serration_pair` are not here.** They build the pin's `Pair`, which TE5 defines.

Measured. Throwaway timer, release build, 6 teeth, 28/23 mm: one outline is 5 pieces (sharp), 9 (chamfered or rounded) per tooth in about 0.7 us; the hub 9 pieces. The turning play is 0.4 to 0.9 ms (same algorithm as the pin: 5 teeth of pieces, every corner against every piece; the `atan2` and `acos` are the correctly rounded `fmath` ones). Work added per outline: constant per tooth, no loop on data (so nothing for the Budget): at most two `crossing`s (a square root each), 2 round centres, the window's `sincosd`, and `Outline::new`'s check (8 `Ivl` lifts per piece pair and 1 `Ivl` `sin_cos` for the seam). The pin's outline also cut every arc to points and built the crossing tree (TE6's view now). No existing path gained work: `error.rs` grew variants only.

Tests (12, all in `tests/straight.rs`; the pin's 11 are by cause):
- Spline flanks are lines of constant `y` at exactly `+-half` the width, the corner `x` the closed form to `4e-16`, the tip arc `asin(half/ro)`.
- The chamfer is at 45 degrees to the flank (`1e-14`), starts the stated size down it and ends on the major circle; the rounds touch flank and circle (centre at `rho` from each).
- Serration: the two flanks meet at the stated angle (45, 60, 90 degrees, `1e-12` degrees), cross the mean circle at a quarter pitch (`1e-14` of the radius), the sharp tip is where the flanks meet, the flank is the half angle to the axis; at 90 degrees the flanks are perpendicular to `8 eps`.
- Every outline closes within `gap() <= 1e-13` of the tip radius, runs counter-clockwise, and its lower half is the upper mirrored bit for bit.
- The hub: space width, major and minor diameter are the fit's numbers to the bit; a serrated hub's flank is parallel to the shaft's and `side` off at right angles; the least gap from dense samples of the shaft to the hub's exact segments is the least clearance (within `2e-4`, the sampling) for 4 splines x 3 fits and 3 serrations x 2 fits.
- The play against the closed form (`asin((c+s)/R) - asin(c/R)` for the sharp spline, the least corner turn for the chamfered one), and against the distance falling to the sampling at the play and staying open at 0.97 of it, both ways of turning.
- The rounds are refused where the measured gap falls to the clearance (bisection on the hub's root and tip rounds; at the limit the gap is `0.05` within `3e-5`, beyond it `1e-3` less).
- Each refusal by its cause; hostile sweep (3,000 draws through every function, finite and sound or refused); the plausible grid (more than 300 splines made, 150 fitted, 100 serrations).

Removed on purpose: the pin's `spline_pair`, `serration_pair` and its play-by-trying (turn the hub in a `Body` mesh until the gap closes) tests: they proved the same play against the meshed gap, and the mesh and `Pair` are TE5's. Their truth (play equals where the gap closes) is kept above against an oracle built here (exact segment distance).

Open. (1) TE5 should replace `ON_PIECE` and `GRAZE` with a certified contact test. (2) Whether `PointedBelowTip` should split for a round or chamfer that takes the tip.

## 29. TE5 as built (11-29)

`scx_teeth` now has `mesh` (`Body`, `gap`), `pair` (`Pair`, `Part`, `Motion`) and `master` (master splines), all on the exact pieces of TE3 and TE4; `straight` gains `spline_pair`, `serration_pair` and a turning play that no longer uses TE4's tolerances. Derived from the pin's `mesh.rs`, `pair.rs` and `master_spline.rs` at 03e16c9e (headers record the changes).

Public API.
- `mesh`: `Material`, `Body` (`of_outline`, `from_segments`, `turned`, `placed`, `reach`, `teeth`, `material`), `gap(a, b, aim, budget, stop) -> Result<Gap, TeethError>`, `Gap { Apart { low, high, at }, Overlapping { low, high, at }, Meeting { within } }` with `low`, `high`, `is_apart`.
- `pair`: `Part { body, axis }`, `Motion`, `Pair { first, second, motion, second_start, cycle }` with `second_at`, `gap_at`, `gap_with_hub_turned`, `through`, `through_a_cycle`, and `Gaps { least, least_at }`.
- `master`: `Form`, `Circle`, `Span`, `Placement`, `MasterSpline`, `placement`, `replaced_period`, `master_pair`, `master_spline`, `MOST_ANGLE`.
- `straight`: `spline_pair`, `serration_pair`, `Play { turn, gap }`, `play_of_pair`, and `turning_play` / `serration_play` now `(shaft, fit, aim, budget, stop) -> Play`. `ON_PIECE`, `GRAZE` and `first_touch` are gone.
- New `Quantity` values (`Aim`, `Turn`, `Steps`, `Angle`, `Tooth`) and `TeethRefusal` causes (`PartsOverlap`, `NoCornerOnCircle`, `NotAShaftAndHub`).

The certified distance. A part is its outline's pieces, each with its tooth's exact turn (`Placed`); the part's own placement is `sin_cos` of an angle plus a shift, so the placed part is the one those doubles define. `gap` returns an interval `[low, high]` with `high - low <= aim` (plus a widening of 128 eps of the parts' size and the arcs' stored-end deviation, both measured) for the distance between the two boundaries.
- Lines and arcs against lines and arcs: closed forms on the doubles (ends to the other piece, the stationary points of the interiors along the line of centres and the foot of a perpendicular, crossings give 0). A clearance along a flank, between concentric arcs, or between two lines at any angle is then found at once, whatever the aim.
- Any other piece (involute flank, fillet, hub flank): a branch and bound over ranges of its parameter on `Ivl` enclosures of the piece evaluated by the same `CurveFn` evaluator that gave its points, nearest lower bound first, ending when the nearest unvisited lower bound is within the aim of the best upper bound (a point pair's `Ivl` box). Each split is a unit of the `Budget`.
- Which side: where `low > 0` the boundaries do not cross, so one lies wholly in the other's region or outside it; a winding number of the other's polyline (cut until the point is more than four chord sags away) says which, and for the material (`Inside`, `Outside`) gives `Apart` or `Overlapping`. A point too near the loop to tell, and any `low = 0` (a crossing, a touch, a gap below the widening), is `Meeting { within }`.

Decisions, with the case for and against.
1. **Unsigned interval, three cases, not the pin's signed distance.** The pin gave a negative depth for an overlap, from points in material, and the depth was only as good as the reach. For: every case is certified, nothing is guessed from a reach. Against: an overlap's depth is not given (a caller wanting one turns the part back until `Apart`).
2. **Closed forms for lines and arcs, branch and bound only for the curves.** A first version ran the branch and bound for every piece: parallel lines at a diagonal, and concentric arcs, stay within the aim of their least distance along their whole length, so the ranges to split were as many as their length over the aim, and in pairs (5 million units gone before a 6-tooth spline's play). For: the straight and circular parts, which TE4 made, cost nothing per aim. Against: the closed forms are on doubles and widened, not on enclosures; and two involute curves at a constant offset (a hub's flank on its shaft's) still cost ranges in pairs, about length times clearance over aim squared: the 20-tooth involute pair of the tests, clearance about 0.026 along every flank, costs 0 units at aim `1e-1`, 4 at `3e-2` (the aim is the clearance: the first bound ends it) and 689,280 at `1e-2` (13 s in a debug build); a second-order box (the mean-value form on a jet, oriented along the curve) would make it the square root.
3. **The turning play is a certified search, not a closed-form first contact.** The distance `low` at a turn bounds how far the hub may turn: no point of it moves more than `low` for `low / reach` radians, `reach` the hub's farthest radius (an `Ivl` bound). So each step is a certified clear turn and the search ends where `low <= aim`: `Play { turn, gap }` says the hub is clear for every turn short of `turn` and within `gap` of touching there. Turning the other way is the same by symmetry. For: no tolerance on where on a piece the contact lies (TE4's `ON_PIECE` = 1e-9 and `GRAZE` = 1e-12 are gone), and it follows the pieces it is given (rounds included). Against: it gives a lower bound of the turn only; the true play is at most `gap` over the contact's speed above it (about `aim / 10` radians here, tested against the closed form). It costs more than the pin's first contact (below).
4. **The master spline works on a list of placed pieces, not an `Outline`.** A flank or fillet cannot be rebuilt at another angle: its tooth's turn is data of the piece (`Placed::turn`), so keeping a piece and turning it is the same thing. `Outline` stays the one-tooth type of TE3 and TE4; a master body is one tooth all the way round (`teeth() == 1`, cycle a whole turn). A period starts at the first piece whose start is on the circle within 64 eps (the pin took `1e-6 (1 + r)` and the nearest); the replacing arc runs between two stored joints, and a neighbouring arc about the axis on the same circle (16 eps) is joined into it. For: nothing is rebuilt, so nothing drifts. Against: `Body::turned` composes the tooth turn with the placement turn in doubles (two roundings), where the pin turned each piece once.
5. **`gap_with_hub_turned` is the way to turn a hub on its shaft.** `Pair` with `Motion::Turning { ratio: 1.0 }` turns both parts, as in the pin (the gap does not change), so the play and the master truths turn the hub by `second_start`.
6. **No caps.** The pin's `MAX_POINTS`, `MOST_WORK`, `MOST_TURNING_WORK`, `MAX_STEPS`, `MAX_LENGTH` and the reach are gone: the aim is the caller's, the work is a `Budget`, and a part placed where there is no number is `Overflow`.

Measured (throwaway timers and counters, release build, never committed). The turning play of TE4's 6-tooth 28/23 spline, fit 0.05 / 0.3 / 0.2 with rounds 0.2 / 0.3:

| Case | TE4 (first contact, closed form) | TE5 aim 1e-6 | TE5 aim 1e-9 |
|---|---|---|---|
| sharp | 0.43 ms | 0.92 ms, 6 gaps | 1.17 ms, 9 gaps |
| chamfered, rounded root | 0.94 ms | 1.25 ms, 7 gaps | 1.64 ms, 10 gaps |
| rounded tip and root | 0.83 ms | 1.25 ms, 7 gaps | 1.76 ms, 10 gaps |

The play is 1.5 to 2.2 times as slow as TE4's. The work it adds: a certified gap per step (6 to 10), each the closed forms over the pieces whose bounding circles come nearer than the best upper bound (about 120 microseconds a gap, from the ends' distances first so most of the 54 x 54 pairs are skipped by their circles), one winding number of each outline's polyline, and a body's own deviation and size worked out once at construction. A first version with no circle prune and the winding test at the gap's tolerance cost 14 to 300 ms for the same play (the polyline cut to the distance of the contact); the winding now cuts only until the test point is four sags clear. The plausible-grid test, which asks the play of one fit in eight, is 10 s in a debug build. TE4's `first_touch` was never certified; this one is, at the cost above, and gains the pair's gap at every turn as a by-product.

Tests (`tests/pair.rs`, 9; `tests/straight.rs` as before with the play on the new function):
- Truths of `gap`: two circles apart, a circle in an opening (apart) and in a solid (overlapping), crossing circles (meeting), squares side to side and corner to corner, each the closed form within the aim; no aim and a spent budget refused.
- The gap of a pair with stated clearance `c` is `c` within the aim: spline and serration pairs with all three clearances `c` (0.02, 0.05, 0.3 and 0.02, 0.05), the interval holds `c` and is no wider than twice the aim; with unequal clearances, the least.
- Turning: the hub is apart at 0.9 of the play and not at 1.05 of it, either way; the pair looks the same at a pitch.
- An involute pair (the spline shaft of 79 §26, side clearance 0.06): the gap is certified on the curves and holds `side cos(a) / 2`; a coarser aim's interval holds the tighter one; the work grows as the aim falls.
- The master tooth fits one way only: both forms, four angles each, the pair is apart with the clearance kept at the fit and not apart at any of the five other pitches; the arcs are a pitch long on the stated circles; an ordinary pair fits at every pitch. `placement` against hand values (100 degrees on 6 teeth: tooth 2, middle 2, turn -20 degrees; wide tooth: 1, 1.5, +10), refusals, a shaft and hub in the wrong places refused.
- Removed on purpose: the pin's `pairs.rs` and `measure*.rs` tests of the chord measure's reach, work cap and crossing test (they proved properties of point chains and their caps, which are gone), and `master_spline.rs`'s tests that held a master outline's `Role`s and point chains. Their truths (the clearance is kept, the tooth fits one way, the arcs are on the circle) are the ones above, by cause.

Open. (1) A second-order box for two curves at a constant offset (the mean-value form on jets, oriented along the curve) would cut the work on involute pairs at fine aims from length times clearance over aim squared to about its square root; until then an involute pair is measured at an aim near its clearance, a straight one at any aim. (2) Whether `Meeting { within }` should say a crossing from a touch. (3) A master spline of an involute shaft is checked here by its gap only; TE6's section views will show it as a body.

## 30. TE5b as built (11-29)

`mesh::gap`'s branch and bound bounds a range of a piece by more than its axis-aligned box. Each `Chunk` keeps the `Jet2` of the piece over the range (the value and the velocity's enclosure) and the unit tangent and normal at its middle. Its extent along any unit direction `a` is the intersection of the box's and the mean value form `a . P(m) + [lo - m, hi - m] (a . P')`: with `a` the curve's own normal, `a . P'` varies by curvature times the range's width, so the extent is second order in the width where a box is first order. The lower bound of two ranges is the largest gap of their extents along the box's axes and the two chunks' tangents and normals (a gap is taken off by eight roundings, the axes being doubles). Nothing else changed: the upper bounds are the midpoints', the closed forms for lines and arcs are as in 79 §29.

For: two curves at a constant offset (a hub's flank on its shaft's) are separated by their common normal at every range, so once the ranges are `sqrt(aim / curvature)` wide every pair is within the aim of the best bound and none is split further. Against: each range costs a `Jet2` evaluation (a few `Ivl` evaluations) where a box cost one; the SAT bound is only as good as the tangent is near the curve's direction, so a range with a vanishing velocity (a cusp, `Jet2` whole) falls back to the box.

Measured (units are `Budget` charges, the 20-tooth involute pair of the tests, clearance about 0.026; time is the whole `the_gap_of_an_involute_pair...` test, three aims and a tight and loose gap, the optimized test profile):

| Aim | 79 §29 (boxes) | oriented |
|---|---|---|
| 1e-1 | 0 | 0 |
| 3e-2 | 4 | 7 |
| 1e-2 | 689,280 | 2,264 |
| test time | 1.99 s | 0.63 s |

The spline turning play (lines and arcs only, no branch and bound) is untouched: 1.2 to 1.8 ms (TE5: 0.9 to 1.8 ms; a run-to-run spread). Every `tests/pair.rs` and `tests/straight.rs` test passes unchanged; `tests/pair.rs` now asserts under 20,000 units at aim `1e-2`.

Open. Pieces are still searched on the aim itself: a pair of curves that are not parallel but graze (the work is then the square root of the aim as for any second-order bound) is not measured.

## 31. SK1 as built (11-30)

The crate `scx-sketch` (layers.txt after `scx-planar`; it depends on `scx-num` only, since nothing in SK1 needs `scx-planar`). Rulings asked: §1.2 R1, the §1.3 rows marked SK1, the SK1 rows of §5 and §6.

### 31.1 What exists

- **`Grad<const N>`** `{ pub v: f64, pub d: [f64; N] }`, `Ring` and `Elem`. `constant`; `var::<I>` with `I >= N` a compile error (a `const` assertion; a `compile_fail` doctest); `seed(v, i)` and `seed_point(p, first)` return `SeedOutOfRange { index, width }` for a run-time index past the width. `v` is computed by exactly the `f64` operations (`fmath::sin_cos`, `sinh_cosh`, `atan2`, the `f64` root), so `Grad::v` is the `f64` residual bit for bit. Derivative rules are the exact ones, rounded once per operation: the quotient as `(a' - q b') / b` with `q` reused; `atan2` as `(x/h)/h y' - (y/h)/h x'` with `h = fmath::hypot(y, x)`, so no square underflows or overflows. There is no cut-off: where the derivative does not exist (root at 0, `atan2` at the origin, a length at the zero vector) every component is NaN and the residuals refuse the result.
- **`Scalar: Elem`** (`f64`, `Ivl`, `Grad<N>`): `DERIVATIVES`, `bounds()` (a point's `(v, v)`, an interval's ends), `hypot3` (the `f64` length is naive inside `[2^-500, 2^500]` and scaled by `2^-+600` outside it; the `Ivl` length is a tight sum of squares; the `Grad` length takes the `f64` value with `d = sum (x_i/h) x_i'`), and `representable()`.
- **Errors.** `Degenerate { CoincidentLinePoints, CollinearCirclePoints, ZeroVector, RunAlongNormal, PointOnCircleAxis }` and `ResidualError { Degenerate, Unrepresentable, AngleOutOfRange }`. Each has `Display` and `Error`.
- **Residuals** (`scx_sketch::residual`), written once over `T: Scalar`, each returning `Result`:
  - `unit`, `circumcenter` (the pin's formula), `circumradius`;
  - `point_on_line -> [T; 3]` (`(p - a) x (d / |d|)`; the direction is made a unit first so the cross product does not underflow at `1e-300`);
  - `point_on_circle -> [T; 2]` (height and radial error);
  - `point_on_curve(p, &CurveOperands::{Line{a, b}, Circle{a, b, c}}) -> OnCurve::{Line([T; 3]), Circle([T; 2])}`;
  - `plane_distance`, `plane_angle -> (angle, |run|)`;
  - `plane_reversed -> Option<bool>`;
  - `plane_angle_residual(start, end, normal, reversed, value, Weight) -> [T; 3]`;
  - `Weight` (`new(len)`, `of_vector`, `mean`) is a plain `f64` that the caller computes once per iteration.
- **Exact decisions on points.** These apply when the operands are points: every `f64` and `Grad` operand, and an `Ivl` operand with equal ends.
  - Coincident line points: the values are equal.
  - Collinear circle points: a float filter on the three cross components (Shewchuk's `ccwerrboundA`, floored at `FILTER_FLOOR`), then three `orient2d` projections that are all zero.
  - Zero vector: an exact zero length.
  - Reversal: the exact `dot_sign` of `(end - start) . n`.
  - A run along the normal, under `DERIVATIVES` only: the exact `cross_is_zero`.

  Ranges skip these decisions, and the enclosure stays sound (dividing by a range that holds zero gives the whole line). `scx-num::predicates` gains `dot_sign(a, b, v) -> Ordering` and `cross_is_zero(a, b, v) -> bool`, each a filter followed by an exact `Expansion` sum.
- **Operands** (`scx_sketch::operand`):
  - `plane_point`, `plane_normal` (`frame.z()`);
  - `circle_points` and `arc_circle_points` (with `fmath` trig);
  - `same_plane(a, b, Resolution, reach: Length)`, which tests `|(o_b - o_a) . n_a| + reach |n_a x n_b| <= zone`;
  - `lift`, `lift_vec`, which replace the pin's `of`;
  - the pin's `size` is `Scalar::hypot3`.
- **`scx_sketch::arc`** re-exports SK2's arc arithmetic (§5.1).

### 31.2 Decisions

1. **A local `Scalar: Elem`, not bare `T: Elem`.**
   - For: exact degeneracy decisions need a point's value (`bounds`), the residuals need a length that neither overflows nor underflows (`hypot3`), and the refusal of a NaN derivative needs `representable`. `Elem` stays as SK0 left it.
   - Against: one more trait, which SK3a's solver must name.
   - Adversarial check: could `Ranged` serve? No, because `Grad` has no range, and adding `bounds` to `Elem` would change `scx-num` for one consumer.
   - Proposed ruling: keep it local. Move it to `scx-num` only if a second crate needs it.
2. **No cut-off; an undefined derivative is NaN, refused as `Unrepresentable`.** Where a residual can reach such a point, it decides the point exactly first and gives a typed `Degenerate`.
   - For: the pin's `1e-150`/`1e-300` floors gave a zero derivative at a radius of `5e-200`, where the true derivative is `1.2e199`. The tests check that value, `sqrt(1e-300)`, lengths at `2^-700`, `2^700` and `2^-1030`, and a quotient at `1e-150`.
   - Against: a NaN inside a `Grad` that the caller does not pass through a residual is silent.
   - Adversarial check: every public residual ends in `finish`, which checks `representable`. A bare `Grad` is the caller's own arithmetic, as with `f64`.
   - Proposed ruling: accept.
3. **`PointOnCircleAxis` is decided on the evaluated in-plane offset `w`, not exactly on the inputs.**
   - For: exactness would need the circumcentre exactly (a rational with a degree-6 denominator), and only `w == 0` exactly makes the derivative undefined. A nonzero `w` has a finite, honest derivative.
   - Against: a point a few ulps off the axis gives a huge but finite derivative, not a refusal.
   - Adversarial check: the function is continuous there, and only its derivative blows up. The solver's step control, not this residual, owns that.
   - Proposed ruling: accept, Open below.
4. **`plane_reversed` is exact, with no `1e-9` band.** It returns `Option<bool>`: on points it is exactly `dot < 0`, and on ranges it is `None` when the sign is not decided.
   - For: the run `(1, 4, -3)` against the normal `(0, 0.8, -0.6)` has the exact dot `-2^-52`, and it is reversed. The test asserts it.
   - Against: a caller that relied on the band to call a near-square run "not reversed" now sees whichever sign is true.
   - Adversarial check: the band lived next to `plane_angle_residual`'s two shapes, and the one shape below removes the reason for it.
   - Proposed ruling: accept.
5. **`plane_angle_residual` has one shape: `[r0, r1, r2]`.**
   - At `value == FRAC_PI_2` exactly, it is `(unit(run) - n) w`, which has a derivative at the solution, where `angle - pi/2` does not.
   - At every other value, it is `[(angle - value) w, 0, 0]`.
   - Outside `[0, pi/2]`, it gives `AngleOutOfRange`.
   - For: SK3a sees one width for every constraint.
   - Against: the switch is on the bits of `value`. `90f64.to_radians()` is `FRAC_PI_2` (the test asserts this), but a value computed some other way may miss it by an ulp and take the first form.
   - Proposed ruling: accept. Record the exact-bits contract in the doc comment (done).
6. **`same_plane` takes the resolution and a reach** in place of the pin's `1e-6`/`1e-9`.
   - For: §1.3 says "decided exactly or with the resolution as input". The test is the worst-case distance of a point within `reach` of `a`'s origin to the other plane.
   - Against: the callers must now say how far the sketch reaches.
   - Proposed ruling: accept.
7. **`Weight` is a frozen `f64`, not a `T` (Q3).** A weight carried in `Grad` would put the derivative of the scaling into the Jacobian, which is the pin's moving objective.
   - Proposed ruling: accept.
8. **Circle residuals lose range past about `|coordinates| 1e+-70`**, because the circumcentre squares `n . n`, which is the fourth power of the coordinates. There the result is typed `Unrepresentable`, never wrong. Rescaling is SK3a's job (it owns the problem's units).
   - Proposed ruling: accept, Open.

### 31.3 Tests

`tests/grad.rs` (6) and `tests/residual.rs` (10, the two ported pin tests among them), the `scx-num` predicate test, and two doctests. They cover:
- derivative rules against closed forms at random points, and a chained composite;
- line, circle and plane partials against their closed forms, also at the `1e6` offset (#10608; the derivatives are bitwise equal to those at the origin);
- the circle's translation, rotation and homogeneity invariances;
- zero residuals on constructed solutions;
- `f64 == Grad.v` bit for bit, and `f64` inside the `Ivl` result, on points and boxes;
- every `Degenerate` and its typed refusal, including a circle 1 ulp off collinear (it gives a circle), `unit` at `3e-300`, and `point_on_line` at `1e-300`;
- the pin tests `eval/tests.rs:2063` and `:2094`, ported, with their exact equalities kept.

No difftest group was added or run. The `scx-num` change only adds two functions; no compared path changes.

### 31.4 Cost

These are throwaway timers on an unloaded 20-core build host, release build, best of 5 over 4,096 random point sets × 200, in ns per evaluation. They were never committed.

| | f64 | Grad | Grad / f64 | central difference (2N f64) / f64 |
|---|---|---|---|---|
| `point_on_circle`, N = 12 | 29.6 | 400 | 13.5 | 27.0 |
| `point_on_line`, N = 9 | 4.5 to 5.3 | 136 to 181 | 26 to 40 | n/a |
| collinear check (3 `orient2d`) alone | 14.2 | | | |
| `cross_is_zero` | 2.7 | | | |

- A full exact Jacobian row costs about half as much as central differences, which are inexact. The line's ratio is large only because its `f64` body is a handful of operations: seeding nine `[f64; 9]` values and copying them dominates.
- A reciprocal-and-multiply quotient was tried and gained nothing (390 against 400 ns), so it was dropped.
- Before the float filter, the collinear refusal took 19 of the circle's 26 ns. The filter skips it except near collinearity.

### 31.5 Sources

- The pin: `eval/constraint.rs` (the residual formulas and `Dual`), `eval/tests.rs` (the two ported tests), `O/constraint.rs` (operand helpers), and `plane_height` in geom.
- Shewchuk 1997, "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates" (the filter bounds).
- Griewank and Walther, "Evaluating Derivatives" (the forward-mode rules).
- The scaled Euclidean norm of Blue (1978) and LAPACK's `dnrm2`, as an idea only, not code.
- No other kernel's code was read.

### 31.6 Open

- `PointOnCircleAxis` is decided on the evaluated offset (31.2.3).
- The circle's range is about `1e+-70` (31.2.8).
- The exact-bits contract of `FRAC_PI_2` (31.2.5).
- `Ivl` operands with nonzero width never give `Degenerate`. A range whose box holds a degenerate configuration gives a whole or wide enclosure instead. This is sound, but SK3a's certificates must read wide as "not proved".

## 32. TE9 as built (11-30)

TE9 adds `scx_teeth::gear`: external and internal spur gears from the one `InvoluteRack`, and the mesh of a pinion with either kind of wheel in closed form. Sources: textbook gear geometry as general knowledge (the involute function, the working pressure angle from the tooth thicknesses, the contact ratio from the line of action, `z_min = 2/sin^2 a`, the trochoid condition for internal pairs, in the form found in Litvin's *Gear Geometry and Applied Theory* and the usual gear handbooks); none of these texts was opened for this work, and every formula is checked by a construction in the plane or by certified gaps, not by the texts. The pin was not used (it has no gear mesh).

API.
- `InvoluteRack::spur(module, teeth)`: the ISO 53 profile A rack (20°, addendum 1, dedendum 1.25, tip round 0.38).
- `InvoluteRack::internal() -> Result<InternalGear, TeethError>`: the internal gear cut by the same rack. Its tooth is the rack's space: `pitch/2 + 2 x m tan a - thinning` on the pitch circle; tips an addendum (plus shift) inside it, roots a dedendum (less shift) outside it, the root fillet the rack's tip round. It is built as a `HubSpaces`/`HubForm` (the hub already is an internal involute outline), so `outline()` gives the same `Outline` and `Piece`s and `turn(k)` places it. A positive shift thickens the internal gear's teeth and moves its tips toward the axis (texts differ on this sign; it is stated in the module docs).
- `Wheel::{External(&RackCut), Internal(&InternalGear)}` and `mesh(pinion, wheel, centre_distance) -> Result<GearMesh, TeethError>`: working pressure angle and pitch radii, backlash on the pitch circle and normal to the flanks, path of contact on the line of action, base pitch, contact ratio.
- `tight_centre_distance(pinion, wheel)`: the centre distance with no backlash, from `inv a_w = (z1 c1 ± z2 c2 ∓ π)/(z2 ± z1)` (`c` half the tooth, or for an internal gear half the space, as an angle on the base circle) through `inv_inverse`, the involute function inverted to the nearest double by bisection on the bit pattern.
- Refusals (`TeethRefusal`): `BasePitchesDiffer`, `InternalNotLarger`, `TeethJam`, `NoTightCentre`, `NoContact`, `InvoluteInterference { of }`, `TipReachesFillet { of }`, `TipReachesRoot { of }`, `TrochoidInterference`, with `Member::{Pinion, Wheel}`; `Quantity::CentreDistance`.

Decisions.
- One rack for both kinds (Q4). For: the internal gear's tooth is exactly the rack's space read inside out, so one set of numbers, one shift and one thinning describe both members; the hub outline already existed. Against: an internal gear "cut by the rack" is a fiction (it is shaped by a pinion cutter), so a real shaper-cut ring's root differs from this one's; the fillet here is the rack's tip round on the hub, stated as such.
- `JAM_SLACK = 64 ε` relative to `R1 + R2`. A standard pair at exactly `m (z1 + z2)/2` computes a backlash of a few roundings below zero. For: refusing it as `TeethJam` would refuse the textbook pair; the slack only accepts pairs whose backlash is zero to rounding, and the backlash is then reported as 0. Against: a pair jammed by less than 64 ε is accepted as touching; the certified gap check (`Pair`) is the place to see it.
- Order of checks: argument ranges, then the members (same rack, ring larger), then the working angle, jam, contact, involute interference and tip on fillet (pinion, then wheel), tip on root, and last, for internal pairs, the trochoid. For: each later check assumes what the earlier ones proved (a working angle exists, the path is real), so the first refusal is the cause and is named. Against: a pair failing two ways reports only the first.
- Trochoid interference by the textbook closed form `(z1/z2) θ1 + inv a_w - inv a_a2 >= θ2`, with `θ` the half angles where the tip circles cross. For: a closed form costs nothing and the boundary it gives agrees with certified gaps through a cycle (tested: refused pairs' parts meet or overlap as placed, the first accepted pair runs clear). Against: it is a tip-corner check; a tip round or a cutter-made tip is not modelled, so near the boundary it may refuse a pair a rounded tip would clear.
- An internal pair jams farther out, not nearer in. The backlash of an internal pair falls as the centre distance grows (`dj/da_w = -2 a tan^2 a_w`), the opposite of an external pair; nearer in it loses contact (`NoContact` below `rb2 - rb1`). Tested both ways.
- Finding: ISO 53 profile A's form circle (where the tip round meets the straight flank) is exactly where a standard external mate's tip meets the involute, but an internal mate of addendum 1 reaches deeper, so every standard ISO internal pair is refused as `TipReachesFillet { of: Pinion }` or `InvoluteInterference { of: Pinion }`. This is the theory, not a defect: internal pairs in practice use a shorter ring addendum or a pinion with a smaller tip round. The tests run internal pairs with a pinion of tip round 0.1 and a ring of addendum 0.8, and assert the ISO refusals by name.

Truths tested (`tests/gear.rs`, 9 tests): base radius `r cos a` for both kinds at 14.5° to 30°; contact ratio equal to a construction of the line of action cut by the tip discs in the plane, for external and internal pairs, shifted and thinned; the tight centre distance has zero backlash and is the textbook one; backlash equals the thinning on the pitch circle, and moving the centre by `da` changes the normal backlash by `2 da sin a` (sign reversed for internal); undercut exactly below `z_min = 2/sin^2 a` for a sharp rack at several angles, and below `2 (h - x)/sin^2 a` for the ISO rack with its tip round; accepted external and internal pairs placed as `Pair`s run clear through a cycle with the certified least gap equal to half the normal backlash per side to the aim; a pinion of 30 in a ring of 32 to 37 is refused by `TrochoidInterference` and the 32 pair's parts meet as placed, a ring of 38 is accepted and the 40 pair runs clear; every other refusal by name; `inv_inverse` within rounding of the true inverse.

Work (new code only; throwaway timers, the optimized dev profile on the 24-core build machine, means over 200,000 calls): `mesh` is a closed form of a few trigonometric calls, 165 ns for an external pair and 289 ns for an internal one (the trochoid check); `internal()` 135 ns; `tight_centre_distance` 1.4 µs and `inv_inverse` 1.8 µs (at most 64 halvings on the bit pattern, each an `inv`). For scale, cutting a 40-tooth `RackCut` costs 15.5 µs. Existing paths are unchanged: the only edit outside the new module makes `HubForm::base` crate-visible, which adds no work.

Open. Profile shift for internal pairs is given by the sign convention above; a ring made by a pinion cutter (its own trochoid root and tip) is not modelled. Helical gears are left to `scx-features` sweeps.

## 33. SK3a as built (11-30)

The 2-D solve core in `scx-sketch` (`system`, `solve`, and a private `chol`). It still depends on `scx-num` only: the plan's edge `sketch → algo` is not needed, because nothing in the solve uses `scx-algo`. Rulings asked: the SK3a rows of §5 and §6, and §31.6's last Open item.

### 33.1 What exists

- **`System`** holds variables (`var`, `fixed_var`, `point`, `fixed_point` give `Var` and `PointVar`) and constraints (`add(Constraint) -> Result<ConstraintId, SystemError>`). A fixed variable keeps its start value. `SystemError::{UnknownVar, BadDistance}` refuses a variable from another system and a negative or non-finite distance when the constraint is added, not during the solve.
- **`Constraint`**: `Coincident`, `Distance`, `Horizontal`, `Vertical`, `PointOnLine` (SK1's `point_on_line`, its in-plane component) and `PointOnCircle` (SK1's `point_on_circle`, the radial error). Each constraint's rows are evaluated by one generic body over `Scalar`: in `f64` for the values, in `Grad<4|6|8>` for the exact Jacobian row (one forward pass per constraint, the width its variables need), and in `Ivl` for the certificate. A distance of 0 has the two rows of `Coincident`, because `|b - a|` has no derivative where the constraint is met.
- **`solve(&System, start, Resolution, &mut Budget, &Stop) -> Result<Solved, SolveError>`**.
  - `Solved { values, residual, bound: Option<Length>, components: Vec<Component> }`.
  - `Component { first, constraints, unknowns, rows, path: Path::{Dense, Sparse}, fill, iterations, jacobians, trials, dropped, end: End::{Zero, Stationary} }` reports what each component cost.
  - `SolveError`:
    - `Start(StartError::{Length, NotFinite})`;
    - `Degenerate { constraint, cause: ResidualError }`;
    - `Inconsistent { best, residual, unmet: Vec<Unmet { constraint, residual }> }`;
    - `Exhausted { best, residual, limit }`;
    - `Cancelled`.

    It implements `Display` and `Error`.
- **Components.** Union-find runs over the free variables, and a union keeps the lower root. A component is numbered by its first constraint and solved in that order. Its columns follow variable order and its rows follow constraint order. A constraint on fixed variables only is checked but not solved. A free variable with no constraint keeps its start value.
- **Factorisations** (`chol`).
  - Dense: lower Cholesky of `JᵀJ + μI`, in place.
  - Sparse: the structure is found once per component, by greedy minimum degree on the normal matrix's graph. The candidates sit in a `BTreeSet` of `(degree, index)`, so ties go to the lower index (deterministic). Each new `μ` then gets a left-looking numeric factorisation with permuted solves.
  - A pivot that is not positive or not finite rejects the trial, and `μ` grows.

### 33.2 Decisions

1. **Levenberg's damping `μI`, not Marquardt's `μ diag(JᵀJ)`.**
   - For:
     - Every variable is a length and every residual is a length, so `J` has no units and `I` is the natural metric.
     - Of the steps that fit equally, `μI` takes the shortest, so whatever the constraints leave free moves least. This is the pin's lesson, where a point held on a line slid along it under a scaled damping.
     - A zero column (a variable whose rows were all dropped) makes no singular system.
     - `μI` commutes with rotations, which the rigid-motion test needs.
   - Against: Marquardt's scaling is invariant to per-variable units. Angle or parameter unknowns (SK3b) will need a per-variable scale `D`, and `μDᵀD` is the general form.
   - Adversarial check: the triangle, lattice and circle cases converge in 5 to 16 steps without it (33.4).
   - Proposed ruling: accept. Add `D` when a non-length unknown arrives.
2. **`μ` update by the gain ratio (Madsen, Nielsen and Tingleff 2004 §3.2; Nielsen 1999), not the pin's fixed ÷3 / ×4.**
   - The rule:
     - `μ0 = τ trace(JᵀJ)/n`, with `τ = 1e-3`;
     - `ρ = (F - F_new) / (½ hᵀ(μh - g))`;
     - on acceptance, `μ ← μ max(⅓, 1 - (2ρ - 1)³)` and `ν ← 2`;
     - on rejection, `μ ← μν` and `ν ← 2ν`;
     - `μ` is floored at `ε/2 · trace`.
   - For:
     - The update is continuous in `ρ`, so `μ` does not oscillate between accept and reject the way fixed factors do.
     - The doubling `ν` reaches a usable `μ` in log steps after repeated rejections.
     - The trace, unlike the pin's or MNT's `max diag`, is invariant under rotation.
   - Against: there is one more state variable (`ν`), and `ρ` is noise when the predicted decrease is at rounding level; a non-positive predicted decrease is taken as `ρ = 1`.
   - Adversarial check: Nocedal and Wright (ch. 10.3) give the trust-region form (Moré's) as the alternative. It needs a secular-equation solve per step, about 2 to 3 factorisations, for a gain that matters only when the steps are far from Gauss-Newton. Sketch starts are usually close, so it was not taken.
   - Proposed ruling: accept.
3. **Acceptance: a strict decrease of `F = ½|r|²`, finite.** A trial at which a residual refuses (degenerate, or not representable) is rejected like a rise.
   - For: `F` strictly decreases, so the solve terminates without any iteration cap. The pin's `MAX_ITERS = 500` is gone, and `Budget` owns the limit.
   - Against: there is no `ρ > 0.25`-style acceptance threshold. The gain-ratio update makes a poor step shrink `μ` little, so a threshold adds nothing here.
   - Proposed ruling: accept.
4. **The end: `F == 0`, `g == 0`, or `|h| <= 2^-50 (|x| + s)`; no tolerance.** Here `s` is the component's size (its largest distance and its coordinate spread). The test runs on every computed step, so repeated rejections end too. The caller's `Resolution` then judges the result: every residual within the zone is `Solved`, and anything else is `Inconsistent`, with the unmet constraints in order.
   - For:
     - The pin's absolute `TOL = 1e-9` mixed "when to stop" with "is it solved", and it was wrong for a sketch of size `1e4` or `1e-3`.
     - Here the iteration runs to rounding, and the resolution decides only the verdict.
   - Against:
     - An inconsistent system at a stationary point with a weak Hessian converges slowly. On 1-1-3 the stop comes within `1e-10` of the least-squares point, since the steps reach rounding before the point does.
     - `Inconsistent` cannot tell a conflict from a local minimum. That is SK4's rank work, and the variant's doc says so.
   - Proposed ruling: accept, Open below.
5. **Normal equations with Cholesky, not QR.**
   - For: they keep sparsity, and they cost half of QR's flops on dense tall systems.
   - Against: they square the condition number. This affects only the step, not the residuals the verdict reads, and the damping bounds it.
   - Proposed ruling: accept.
6. **Dense or sparse by predicted work.**
   - Dense below 96 unknowns.
   - At 96 or more, the minimum-degree structure is built, and the sparse path is taken when 4 times its multiply-adds `Σ c_j²` is under the dense `n³/6`.
   - For: the measured crossover on rigid lattices lies between 70 unknowns (dense 293 µs, sparse 339 µs) and 126 (dense 1,341 µs, sparse 837 µs).
   - Against: one family of systems sets the threshold. A dense, fully coupled sketch of 100 unknowns builds a structure only to throw it away, which costs one symbolic pass, well under one dense factorisation.
   - Proposed ruling: accept.
7. **Budget and Stop.** One unit is charged per trial step (a factorisation plus a residual evaluation) before the step, and `Stop` is polled at every trial.
   - For: the unit is the solve's dominant cost, and an exact count makes "this budget completes, one less does not" testable.
   - Against: a trial on a 3,000-unknown sparse component costs about 10,000 times a trial on a triangle. `Budget` measures steps, not time.
   - Proposed ruling: accept.
8. **Derivative-only refusals drop the row for that iteration.**
   - SK1's `Grad` refuses where the value exists but the derivative does not: a distance whose two points coincide, or a point on a circle's axis.
   - Such a row contributes its value to `F` and a zero row to `J`, counted in `dropped`.
   - An `f64` refusal at the start is `Degenerate { constraint, cause }`, checked for every constraint before any work.
   - For: the point is not degenerate, only the linearisation is, and the other rows steer away (tested).
   - Against: if every row of a component drops, `g = 0` and the solve ends `Stationary` where it started. The verdict then reads the residuals honestly.
   - Proposed ruling: accept.
9. **The certificate (§31.6's Open).** Each constraint is evaluated over `Ivl` at the returned values.
   - `bound` is `Some(max |enclosure|)` only when that is within the zone.
   - A refusing, non-finite or wider enclosure is `None`, "not proved". It is never `Degenerate`, and it never turns a solution into an error.
   - Proposed ruling: accept.

### 33.3 Tests

`tests/solve.rs` (13) and two `chol` unit tests:
- The 3-4-5 triangle from three distances and a horizontal: `B = (5, 0)`, `C = (3.2, ±2.4)` within `1e-12`, on the side of the start. It is certified, dense, 4 × 4.
- A point on the circle through three fixed points, level with a fixed point: `(0.8, 0.6)`.
- Rigid-motion invariance: rotating by 0.7 and translating the start moves the solution with it, within `1e-9`, and the centroid stays near the start (least motion).
- The same 12 × 12 lattice solved twice gives the same bits and the same reports.
- Distances 1, 1, 3:
  - the result is `Inconsistent`, with all three rows in order and every residual `1/3 ± 1e-9`;
  - `best` is collinear with `|AB| = |BC| = 4/3` (the closed-form least-squares point).
- An unmet constraint on fixed points is `Inconsistent`.
- Budget:
  - exactly the solve's trial count completes with identical values;
  - one unit less is `Exhausted` with the limit, the best values and their residual;
  - zero units return the start.
- A stop that is set gives `Cancelled`.
- A point on the line through two coincident points gives `Degenerate { 1, CoincidentLinePoints }`. A wrong start length and a NaN start are typed.
- A zero distance between coincident points still solves.
- `SystemError` cases.
- A 12 × 12 rigid lattice (286 unknowns) solves on the sparse path to the exact square lattice, within `1e-9`, and is certified.
- Components are numbered and solved in constraint order.
- `chol`: the sparse and dense solves agree within `1e-12` on a random SPD pattern, and an indefinite matrix is refused while a larger `μ` solves it.

No difftest group was added. The pin's solver has no difftest entry, and its outputs are not truths for these cases.

### 33.4 Cost

These are throwaway timers on the main build box, release build, best of 20, never committed.
- "Rigid" is an m × m lattice with every edge and both cell diagonals, start offsets up to 0.8 on a spacing of 10.
- "Flex" is the same lattice without diagonals (underdetermined).

| system | unknowns | rows | path (fill) | steps | Jacobians | trials | time |
|---|---|---|---|---|---|---|---|
| 3-4-5 triangle | 4 | 4 | dense (10) | 5 | 6 | 6 | 4.0 µs |
| 1-1-3 inconsistent | 6 | 3 | dense | | | | 13.7 µs |
| rigid 3 × 3 | 16 | 21 | dense (136) | 7 | 8 | 8 | 32 µs |
| rigid 5 × 5 | 48 | 73 | dense (1,176) | 9 | 10 | 10 | 138 µs |
| rigid 8 × 8 | 126 | 211 | sparse (1,889) | 10 | 11 | 11 | 850 µs (dense 1,341) |
| rigid 12 × 12 | 286 | 507 | sparse (6,101) | 12 | 13 | 13 | 3.0 ms (dense 15.4) |
| rigid 16 × 16 | 510 | 931 | sparse (13,737) | 13 | 14 | 14 | 8.0 ms (dense 101) |
| rigid 40 × 40 | 3,198 | 6,163 | sparse (150,349) | 16 | 17 | 17 | 179 ms |
| flex 16 × 16 | 510 | 481 | sparse (7,949) | 7 | 8 | 8 | 3.1 ms (dense 58) |
| flex 30 × 30 | 1,798 | 1,741 | sparse (40,497) | 8 | 9 | 9 | 23.6 ms |

- Steps grow by about one each time the lattice doubles, and every case converges quadratically once close.
- On these systems no trial was rejected (trials = Jacobians) and no row dropped.

### 33.5 Sources

- Madsen, Nielsen and Tingleff, "Methods for Non-Linear Least Squares Problems" (2004), §3.2 (the damping update, the gain ratio and the stopping tests).
- Nielsen, "Damping Parameter in Marquardt's Method" (1999).
- Nocedal and Wright, "Numerical Optimization", ch. 10 (Levenberg-Marquardt as a trust region; normal equations against QR).
- George and Liu, "Computer Solution of Large Sparse Positive Definite Systems" (minimum degree, left-looking Cholesky).
- The pin's `sketch/src/solver.rs` and `sparse.rs`, as reference and lessons: the identity damping, union-find components and the minimum-degree tie rule. Its damping schedule, `TOL`, `MAX_ITERS` and dense fallback were not kept.
- No other kernel's code was read.

### 33.6 Open

- No `rank` in `Solved`. Telling a conflict from a local minimum, and naming redundant rows, is SK4.
- A per-variable scale `D` for non-length unknowns (33.2.1).
- The slow final convergence on inconsistent systems (33.2.4). An inconsistent `best` is the least-squares point to about `1e-10` relative.
- Rescaling of very large or small sketches for the circle's `1e±70` range (§31.6). The solve does not rescale yet.
- More constraint kinds (angle, tangency, the plane residuals) arrive with SK3b and the features that need them.

## 34. SK4 as built (11-30)

Rank and redundancy in `scx-sketch` (`rank`, one new module, plus a small hook in `solve.rs`). Still `scx-num` only. Rulings asked: the SK4 row of §5 and §6, and §33.6's first Open item.

### 34.1 What exists

- **`rank::analyze(&System, values, Resolution, &mut Budget, &Stop) -> Result<Analysis, RankError>`**, usable at any values (a solved point, a start).
  - `Analysis { unknowns, rows, rank, components: Vec<ComponentRank>, redundant, conflicting: Vec<Redundancy>, gap: Option<Gap> }`, with `dof()` (`unknowns - rank`, the free variables including unconstrained ones) and `certified()`.
  - `Redundancy { constraint, by }`: a constraint all of whose rows lie in the span of earlier rows, and the earlier constraints whose rows combine to it.
  - `Gap { above, below }`: a lower bound of the rank-th singular value and an upper bound of the next.
  - `RankError::{Start, Derivative { constraint, cause }, Exhausted, Cancelled}`. One Budget unit per Jacobian row.
- **`SolveError::Inconsistent` gained `stationarity: Stationarity::{Dependent, Stalled, Undecided}`**, from `analyze` on the returned point (the error path only).
  - `Dependent`: rank certified and some row dependent. A first-order conflict, which is a stationary point (conflict, saddle or local minimum).
  - `Stalled`: rank certified and every row independent. `Jᵀr = 0` then forces `r = 0`, so the point is not stationary: the iteration stopped at rounding.
  - `Undecided`: no certified rank, or the analysis was refused (budget, stop, a derivative-less row).
- **Redundant against conflicting.** A dependent constraint is redundant when its residual is within the zone and conflicting when it is not (the pin's rule). A constraint on fixed variables only has a zero row and is redundant or conflicting by its residual with `by` empty.

### 34.2 Decisions (proposed rulings)

1. **Singular values by one-sided Jacobi, not QR with pivoting or the Gram matrix.**
   - For: high relative accuracy (Demmel and Veselic 1992) and a simple a priori bound; deterministic cyclic sweeps; no squared condition number (an eigenvalue solve on `JᵀJ` would lose the small values the gap is about).
   - Against: about `6 n² m` flops per sweep set, so 128 unknowns on 213 rows takes 0.11 s and 288 unknowns 1.5 s. A bidiagonal QR is several times cheaper.
   - Adversarial check: the cost is paid only when asked for and on the `Inconsistent` path, and the work is capped (decision 5). Accepted.
2. **The gap is `Some` only when it is certified.**
   - The tolerance `E = |J|_F (64 (m + n + 8) u + zone/size)`, `u = 2^-53`.
     - The first term is an a priori allowance for the rotations' rounding and the entries' (one forward pass each). It is generous, not interval-verified.
     - The second is the first-order change of the rows when the points move by the zone. Positions are only known to the zone.
   - Rank is `#{σ > 2E}`. `Gap { above: σ_r - E, below: σ_{r+1} + E }` is given only when `above > below` (so `σ_r > 4E` is needed) and the row walk found as many independent rows as the rank. Otherwise the rank is reported with `gap: None`.
   - For: a number inside the uncertain band is not given as a count. The scan test finds hairs on both sides and a band with none.
   - Against: the zone term makes the rank a rank at the resolution. A sketch much smaller than `zone / σ` has rank 0.
   - Adversarial check, found while building: the first version used the rounding term only, and the 1-1-3 solve then read `Stalled` (full rank). The solve stops about `1e-10` from the collinear least-squares point (§33.2.4), where the three rows are not yet dependent; their smallest singular value is `1e-10`, far above rounding and far below the zone. Positions known to the zone are what make it dependent, so the zone term is principled and matches the pin's `1e-6` relative.
   - Proposed ruling: accept. The "certified" claim is a priori, not interval-verified (Open).
3. **Redundant rows by an ordered row walk, the rank by the singular values.** The walk (modified Gram-Schmidt, twice) is the pin's idea. It also gives the support: each orthonormal direction carries its expression over the independent rows, so a dependent row's combination is read off without a solve. A term counts when `|a_j| |b_j| > 2E`. The two counts must agree for a gap to be reported.
   - For: the row order names the later row as the redundant one, which is what a user expects (the one added last).
   - Against: which of a dependent set is named depends on the order; how many does not.
4. **`Dependent` means first order only.** Rank cannot tell a conflict from a saddle of a feasible system: A and B fixed 4 apart, P between them, both distances 3. The rows are dependent and the residuals unmet, yet P off the axis solves. A test records this limit. What rank does show is the non-stationary case (`Stalled`). The brief's "where rank shows it" is exactly that. Telling a saddle from a minimum needs second derivatives or a probe along the null space (Open).
5. **Work cap `SVD_WORK = 4·10^6`** on `min(m,n)² max(m,n)`. Past it the rank is the row walk's and the gap is absent (`Undecided` in the hook), so an inconsistent large sketch costs at most about 0.13 s extra.
6. **The hook spends the caller's Budget** (one unit a row). If it is spent, the verdict is `Undecided`: the error is the same, only without the extra detail.

### 34.3 Tests (`tests/rank.rs`, 10; one existing test pattern gained `..`)

- The unit square (A fixed, B, C, D free, six rows, six unknowns): rank 6, 0 degrees of freedom, certified, nothing redundant.
- The square plus `|CD| = 1`: the extra row, and only it, is redundant, with earlier rows named; the same from a rough start after the solve. With `|CD| = 1.5` it is conflicting.
- A free point has 2 degrees of freedom; a level constraint to a fixed point leaves 1.
- 1-1-3: `Inconsistent` with `Dependent`, rank 2 of 3 rows, the third named as conflicting by the first two.
- The saddle limit (decision 4).
- The gap scan: a hair-thin pair of rows, 9 decades at ×1.5. Whenever a gap is given the rank is right for the hair, and some hairs fall in the uncertain band.
- Determinism (equal results twice), budget (`Exhausted`), stop, wrong-length start, constraints on fixed points only.
- A 160-point chain is over the work cap: rank 320 by the walk, no gap.

### 34.4 Cost

- **On `solve`'s success path nothing is added**: the analysis runs only where `Inconsistent` is returned. Trials, Jacobians and residual evaluations are unchanged by construction: `solve`'s loop was not touched, and the counts of §33.4 hold (the 3-4-5 triangle 6 trials, the 12 × 12 lattice 13).
- **On the `Inconsistent` path**: 1-1-3 solve 19.3 µs including the analysis, which is 2.0 µs of it (4 variables of 6 are free; 3 rows).
- Analysis alone, throwaway timers, release, best of 20, on lattices with both diagonals, so overdetermined with redundant rows:

| lattice | unknowns | rows | redundant | analysis |
|---|---|---|---|---|
| 3 × 3 | 18 | 23 | 5 | 115 µs |
| 5 × 5 | 50 | 75 | 25 | 2.8 ms |
| 8 × 8 | 128 | 213 | 85 | 112 ms |
| 12 × 12 | 288 | 509 | 221 | 1.5 s (now capped: rank by walk only) |

### 34.5 Sources

- Demmel and Veselic, "Jacobi's method is more accurate than QR" (1992), for the singular values.
- Golub and Van Loan, "Matrix Computations", the rank decision by singular values and Weyl's perturbation bound.
- The pin's `crates/sketch/src/redundancy.rs`, as reference and lessons: the ordered row walk, "a constraint none of whose rows adds rank is redundant", the residual that separates redundant from conflicting. Its `1e-6` pivot, `MAX_REDUNDANCY_VARS = 400` and `1e-6 * big` support cut-off were not kept.
- No other kernel's code was read.

### 34.6 Open

- A verified gap: an interval Jacobian and a verified singular value bound (Rump-style) in place of the a priori allowance.
- A cheaper singular value method (bidiagonal QR, or preconditioning by the row walk's triangular factor) to lift the work cap.
- Saddle against conflict: a second-order test (Hessian along the Jacobian's null space) or a probe step.
- Named rows for rank-deficient *columns* (which variables are free) beyond the count. The null space is available from the same factorisation.

## 35. SK3b as built (11-30)

Construction and elimination ahead of LM in `scx-sketch`: a private `reduce` module, the solve rewritten over the unknowns it leaves, and four constraint kinds. The crate still depends on `scx-num` only. Rulings asked: the SK3b rows of §5 and §6. `rank` and redundancy stay with SK4.

### 35.1 What exists

- **`solve` constructs first.** `solve` is now `solve_with(.., Prepare::Construct, ..)`. `Prepare::AsGiven` is SK3a's solve, bit for bit: on every system in 33.4 it gives the same values and the same component reports as the SK3a commit (hashed and compared in a throwaway harness).
- **`Solved::construction`** (`Construction { placed, eliminated, unknowns }`) reports what construction and elimination did. `Solved::components` lists only what LM still solved, so a fully constructive system has none: zero LM iterations.
- **Three steps** in `reduce`, in this order:
  1. **Classes.** `Coincident`, a zero `Distance`, `Horizontal`, `Vertical`, `HorizontalDistance` and `VerticalDistance` each say "one coordinate equals another plus a constant". A union-find with offsets (`x_v = x_root + off_v`, the lower root wins) joins them.
     - A class with a fixed member is known, from its lowest-index fixed member. Any other class keeps a single unknown, its root's.
     - These rows leave LM. The verdict still checks them, so two fixed members that disagree are `Inconsistent`, with the exact residual.
  2. **Construction**, point by point (Owen 1991; Fudos and Hoffmann 1997). An unknown point is placed at the intersection of two loci anchored on known points. The loci are:
     - a known coordinate of the point's class: a vertical or horizontal line;
     - `Distance` to a known point: a circle;
     - `PointOnLine` with the other two points known: a line (the point may hold any role);
     - `PointOnCircle` with the circle's three points known: their circumcircle;
     - `Midpoint`, or `Symmetric` across a known axis: a single point.

     How a placement is made:
     - A point locus decides at once. Otherwise the first intersecting pair of loci gives at most two candidates (circle-circle, line-circle, line-line), computed in forms that do not square the radii.
     - Every locus filters the candidates within the zone, so a third locus picks the branch.
     - When two candidates survive, the one on the start's side of their bisector is kept (`dot_sign`, exact). A start exactly on the bisector leaves the point unplaced.
     - The placement is kept only if every constraint on the point whose points are now all known holds within the zone; otherwise it is undone. Placing a point wakes the points that share a constraint or a class with it (a FIFO worklist), so the pass runs to a fixed point.
  3. **Affine elimination**, where a constraint is linear in one unknown point once its other operands are known:
     - a point on a known line slides on it, so its two coordinates become one unknown: its signed distance from the start's foot along the line;
     - a midpoint follows its ends (or an end follows the midpoint and the other end);
     - a mirror image across a known axis follows its source: `q = Rp + t`, `R = 2uuᵀ - I`.

     Each bound coordinate is an affine function of at most four unknowns. The constraint leaves LM, and the verdict still checks it.
- **The LM over unknowns.** Each variable is a constant or `c + Σ w_k z_k`. The Jacobian goes to the columns by the chain rule: per constraint, a list of `(local variable, column, weight)` entries. Components are found by union-find over the columns, and a variable bound to several columns joins them.
  - An identity map evaluates to `z_k` itself and its weight is `1.0`, so `AsGiven` reproduces SK3a's arithmetic exactly.
  - A trial updates only the component's unknowns and variables. SK3a copied the whole value vector per trial.
- **The constraint kinds**, one generic body each as in SK3a:
  - `HorizontalDistance { a, b, distance }`: `x_b - x_a - d`, a signed offset;
  - `VerticalDistance`: the same in `y`;
  - `Midpoint { m, a, b }`: two rows, `m - (a + b)/2`;
  - `Symmetric { p, q, a, b }`: two rows. One is the signed distance of `(p + q)/2` from line `ab` (SK1's `point_on_line`). The other is `(q - p)·u`, with `u` the unit along `ab`.

  A non-finite offset is `SystemError::BadDistance` when the constraint is added.

### 35.2 Decisions

1. **Point-by-point propagation (Owen's triangle step, Fudos-Hoffmann's cluster rule restricted to one known cluster), not the full cluster-merging decomposition.**
   - For:
     - It needs no virtual bonds and no floating-cluster bookkeeping, and every placement is verified against all its constraints, so a wrong placement cannot get through.
     - It makes every rigid lattice of 33.4 and the mixed sketch of 35.3 fully constructive.
     - Its cost is linear in constraints times the number of times a point is woken.
   - Against:
     - A rigid sketch with no fixed point, or one whose construction needs a three-cluster merge (Owen's case where no point has two known loci) gets nothing from this pass and falls to LM.
     - So does a cluster built in its own frame and then placed.
   - Adversarial check:
     - A pass that places one point at a time can place it on the wrong branch where the full decomposition would see the whole triangle. The branch rule takes the start's side of the bisector of the two candidates. For a triangle on a known base that is exactly Owen's "keep the start's orientation" rule, and a third locus overrides it when one exists.
     - An undecidable start (on the bisector) is left unplaced rather than guessed.
   - Proposed ruling: accept. Cluster merging is Open (35.6).
2. **Exact elimination in place of penalty weights; the pin's `SLIDE_WEIGHT` and `MIRROR_AXIS_WEIGHT` have no counterpart.**
   - SK3a never had the pin's per-variable damping weights. The constraints they softened are linear once their operands are known, so they are eliminated outright:
     - a slide is one unknown along the line;
     - a mirror image is an affine function of its source.
   - For:
     - The lines and mirrors hold exactly, not to the zone: `y = 0` and `q_x = -p_x` bit for bit in 35.3.
     - LM gets fewer unknowns and rows (6 → 2 unknowns, 5 → 1 row in the slide-and-mirror test).
     - Nothing remains to tune.
   - Against:
     - A mirror across a *free* axis is not linear and stays an LM row.
     - The pin's heavy `MIRROR_AXIS_WEIGHT` also expressed "the axis should not drift", which is a least-motion preference. That belongs with SK3c's motion policy, not with SK3b.
   - Adversarial check:
     - A slide's unknown starts at 0 at the start's foot, so least motion along the line is kept.
     - Coordinates a slide along an axis leaves fixed become constants (the zero weight is dropped), not unknowns with zero columns.
   - Proposed ruling: accept. The free-axis "no drift" preference goes to SK3c.
3. **A class takes its root's start (the lowest-index member's), not the least-motion mean of its members.**
   - For: it is exact and cheap, and a class of free coordinates has one obvious representative.
   - Against: SK3a's LM moved both ends of a free `Horizontal` toward each other. SK3b keeps the first point and moves the second all the way.
   - Adversarial check: a user dragging the second point would expect the second to move, which this does. Dragging the first moves the second too, an ordering choice. A drag-aware choice of representative is SK3c's least-motion policy.
   - Proposed ruling: accept for now; revisit in SK3c.
4. **Construction is not charged to `Budget`; `Stop` is polled once before it.**
   - For:
     - The pass is polynomial (each point is woken at most once per placement of a neighbour, and each wake is a bounded loci scan).
     - On the 40 × 40 lattice it takes under 3 ms where LM took 214 ms.
     - `Budget` stays "one unit per LM trial".
   - Against: a caller with a tiny budget cannot interrupt construction itself.
   - Adversarial check: the SK3a budget test now needs `AsGiven`, since `Construct` leaves the triangle no trials. A zero budget no longer fails a fully constructive system. That is correct: no work it counts is done.
   - Proposed ruling: accept.
5. **A reduced start at which an LM residual refuses falls back to `AsGiven`.**
   - For: a slide's foot or a placed point can land on another point and make a residual undefined where the given start was fine, so the fallback never turns a solvable system into a `Degenerate`.
   - Against: there is one more residual pass over the active rows (`O(constraints)`).
   - Proposed ruling: accept.
6. **Binding eligibility is conservative.** A target is bound only if:
   - both of its coordinates are free unknowns of their own, in distinct classes, that nothing references yet;
   - its map does not read itself;
   - the map has at most four terms.

   So a chain of midpoints binds, but a cycle does not.
   - For: no fixed-point iteration over bindings, and each one is decided once in constraint order.
   - Against: some linear systems (two midpoints sharing ends both ways) keep an unknown LM could have dropped.
   - Proposed ruling: accept.

### 35.3 Tests

`tests/construct.rs` (10) and one added to `tests/solve.rs`:
- **The truth.** A sketch with every SK3b kind is fully constructive:
  - A fixed at the origin;
  - B by offset 6 and horizontal;
  - C at distance 5 from both;
  - M the midpoint of AC;
  - D on BC under M's vertical;
  - E the mirror of C across AB;
  - F on the circle ABC, 7/8 above A.

  It solves with no LM component (zero iterations), placed 5 and eliminated 4. The values match the closed forms: `B = (6, 0)` and `C = (3, 4)` exactly; `M = (1.5, 2)`, `D = (1.5, 6)`, `E = (3, -4)` and `F = (6.125, 0.875)` (centre `(3, 7/8)`, radius `25/8`) within `1e-12`. It is certified.
- **Branches.**
  - Two starts on one branch give the same bits.
  - A start across the bisector gives the mirrored branch, including `F = (3 + √429/8, 7/8)` on the mirrored circle.
  - A start exactly on the bisector is not guessed. LM stays on the mirror line and reports it. A start `1e-300` off it is constructed.
  - A third locus overrides a start on the wrong side.
- **Elimination.**
  - Slides on two axes plus a mirror leave 2 unknowns and 1 row (6 and 5 as given). The lines and the mirror hold exactly.
  - A fixed class that disagrees is unmet by exactly 1, on the right constraint.
  - A one-locus point is left to LM.
- **The new kinds.** Their residuals on fixed points are `1, 1, 0.5, 0.125`. Non-finite offsets are refused.
- **The lattice.** The 12 × 12 rigid lattice is constructed point by point: 143 placed, no LM.
- **Tests changed** (on purpose, assertions kept): five SK3a tests that assert LM's structure or work now call `solve_with(.., Prepare::AsGiven, ..)`, because construction leaves those systems no LM work:
  - the triangle's components;
  - the budget;
  - the coincident-start drop;
  - the sparse-path lattice;
  - the components' order.

  The triangle's mirrored case, the free-triangle invariance, 1-1-3, fixed `Horizontal` and the degeneracy tests run under `Construct`. No test was removed.

### 35.4 Cost

These are throwaway timers on the main build box (loaded, load average 13-17), in a release build, best of 20 (5 for the largest), never committed. They cover the 33.4 systems, comparing `AsGiven` (identical to SK3a, same hashes) with `Construct`. Steps and trials are LM's.

| system | unknowns given → left | steps | trials | time given | time construct |
|---|---|---|---|---|---|
| 3-4-5 triangle | 4 → 0 | 5 → 0 | 6 → 0 | 4.6 µs | 2.4 µs |
| 1-1-3 inconsistent | 6 → 6 | same | same | 14.3 µs | 15.6 µs |
| rigid 3 × 3 | 16 → 0 | 7 → 0 | 8 → 0 | 35 µs | 13 µs |
| rigid 5 × 5 | 48 → 0 | 9 → 0 | 10 → 0 | 131 µs | 25 µs |
| rigid 8 × 8 | 126 → 0 | 10 → 0 | 11 → 0 | 948 µs | 82 µs |
| rigid 12 × 12 | 286 → 0 | 12 → 0 | 13 → 0 | 3.57 ms | 0.22 ms |
| rigid 16 × 16 | 510 → 0 | 13 → 0 | 14 → 0 | 9.5 ms | 0.42 ms |
| rigid 40 × 40 | 3,198 → 0 | 16 → 0 | 17 → 0 | 214 ms | 2.96 ms |
| flex 16 × 16 | 510 → 508 | 7 | 8 | 3.35 ms | 3.59-3.86 ms |
| flex 30 × 30 | 1,798 → 1,796 | 8 | 9 | 24.3 ms | 25.1 ms |

- **Added work** on systems construction cannot reduce:
  - Flex lattices pay the pass (each point is tried once and fails) plus a sparse fill that the changed column set moves from 7,949 to 8,466 (16 × 16): +7 to +15 % at 16 × 16, +3 % at 30 × 30.
  - 1-1-3 (no fixed point) pays about 1 µs.
- **The SK3a path itself** (`AsGiven`) does the same arithmetic. A trial now copies only the component's values, not the whole vector. Its times match the SK3a commit's within noise: 4.9, 37, 151, 1008 µs, 3.9, 10.1, 226, 3.5 and 26.9 ms measured on the same run.

### 35.5 Sources

- J. C. Owen, "Algebraic solution for geometry from dimensional constraints", ACM Symposium on Solid Modeling Foundations (1991): triangle decomposition, and branch choice by keeping the sketch's orientation.
- I. Fudos and C. M. Hoffmann, "A graph-constructive approach to solving systems of geometric constraints", ACM TOG 16(2) (1997): cluster formation and point placement from two known loci.
- C. M. Hoffmann, A. Lomonosov and M. Sitharam, "Decomposition plans for geometric constraint systems" (2001), and Hoffmann's 2005 survey "Constraint-based computer-aided design": the cluster-merging step left Open, and the root-identification (branch) problem.
- Bouma, Fudos, Hoffmann, Cai and Paige, "Geometric constraint solver", CAD 27(6) (1995): the line/circle locus intersections and degree-of-freedom counting.
- The pin's `sketch/src/decompose.rs`, `loci.rs`, `construct.rs` and `solver.rs`, read for reference and lessons:
  - its weights `SLIDE_WEIGHT = 0.01` and `MIRROR_AXIS_WEIGHT = 1e8` show what had to become exact;
  - its loci list matches ours.

  Its cluster bookkeeping and weights were not kept.
- No other kernel's code was read.

### 35.6 Open

- **Cluster merging** (Fudos-Hoffmann's three-cluster rule, Owen's recursive split). It would serve sketches with no fixed point, or whose rigid parts must be built in their own frames and then placed. Today those go to LM whole.
- **Angle, tangency and the plane residuals as loci** (a ray at a known angle, a circle tangent to known circles), as their constraint kinds arrive.
- **Least motion** for classes and branch-free choices (35.2.2-3), with SK3c.
- **The flex-lattice overhead** (35.4): skip the pass when no point has two loci (one scan), and keep the SK3a column order for an unchanged component.
- **Redundant and conflicting class rows** (two fixed members of a class): the verdict reports them unmet; SK4's `rank::analyze` (§34) names them at the returned values. Whether the solve itself should name them is open.

### 35.7 The component contract (04, SK-arch)

The owner's SK-arch ruling (04, 11-30) keeps interactive speed-ups open without building them. `SK3b` adds an API shape and tests for it, and no new machinery. Each point holds as follows.

1. **Warm start.** `solve`, `solve_with` and `solve_part` take their start values from the caller and keep nothing between calls. A drag step can start from the last solution.
2. **Public components.**
   - `System::parts()` returns the independent `Part`s. A part is the constraints joined through the free variables they read, in first-constraint order, with its constraints and variables ascending. A constraint on fixed variables only is in no part; the whole solve still judges it.
   - `solve_part(system, part, start, ...)` solves one part alone:
     - It reads and judges only that part's constraints. The rest of the system is not read, and an error elsewhere in the system does not refuse it.
     - Only the part's variables move.
     - Construction, elimination and LM run on that selection (`reduce` takes the per-constraint selection; a variable no selected constraint reads keeps its start value and gets no column).
   - The whole solve runs the same steps with every constraint selected. Construction and elimination are local (a step reads only constraints and variables of its own part), and an LM component is never larger than a part. So merging each part's `vars()` from its own solve gives the whole solve's values.
   - Test `parts_solved_alone_in_any_order_merge_to_the_whole_solve_bit_for_bit` checks this on a three-part sketch: one constructed part, two LM parts, and a fixed-only constraint. It runs under both preparations and in three orders, and checks the values bit for bit. It also checks that the parts' components, concatenated in part order, equal the whole's components, and that their `Construction` counts add up to the whole's.
3. **Budget per component.**
   - Each LM component runs on its own budget of what the caller's budget had left when the solve started. It is then charged to the caller's budget in component order.
   - So a component's work, and where it stops, do not depend on which components ran before it.
   - The caller's verdict is the first component, in component order, whose own run or whose charge passes the limit. `Exhausted.best` holds:
     - the earlier components solved;
     - that component at its best iterate;
     - the later components at their start values.
   - An inconsistent solve's `stationarity` (SK4, §34) analyses only the selected parts, so `solve_part` neither reads nor charges the others there either.
   - The SK3a budget tests are unchanged and still pass (an exact limit completes; one less refuses; 0 returns the start).
   - Test `the_budget_is_charged_per_part_whatever_the_order` checks:
     - each part's charge is the same in either order;
     - the whole solve's charge is their sum;
     - a limit one short fails on the last part, with the earlier parts' values equal to the full solve's.
   - Construction is not charged (35.2). It is bounded by the system's size.
4. **No shared mutable state.** scx-sketch has no `static`, `Cell`, `RefCell`, `Mutex` or atomic (checked by grep). The only shared flag is the caller's `Stop`, which is read only to stop. Test `the_solver_types_are_plain_data` asserts that `System`, `Part`, `Solved`, `SolveError` and `Construction` are `Send + Sync`.
5. **Stable ids.**
   - `Var` and `ConstraintId` are indices into a system that only appends, so an edit that adds keeps every existing id.
   - Test `adding_a_part_keeps_ids_and_the_old_parts_solution` adds a new part to the sketch and checks:
     - the new ids follow the old ones;
     - the old parts are unchanged in `parts()`;
     - the old variables solve to the same bits.
   - Removing or changing a constraint is not an operation yet. When one arrives, it must keep the ids (tombstones, not renumbering) for this point to keep holding.

No point fails. The open item is the one 04 names: SK5, which re-solves only the edited part with work counts per drag step.

## 36. TE8 as built (11-30)

TE8 ports `seat.rs` and the planning half of `shaft_spline.rs` into `scx-teeth`. New modules `seat` and `shaft_spline` (both `pub`); `scx-bodyq` imports the one `SeatFrame`. Sources: the pin's two files and their tests, read for reference and lessons; ISO 4156-1 (30 degree fillet root basic rack; the proportions were read from a secondary table, RoyMech's reproduction of it, whose columns are garbled, and cross-checked against ANSI B92.1's diameters `(N+1)/P` and `(N-1.8)/P` for a fillet root external spline); no other kernel's code.

### 36.1 API

Seat (`scx_teeth::seat`).
- `RoundFace::new(axis_point, axis, radius, start, end) -> Result<RoundFace, TeethError>` checks the numbers once: an axis with a direction (stored as a `UnitVec3`), a radius above 0, finite positions, `end` above `start`. Fields are private with getters. No later call has a size or a direction to refuse.
- `SeatFrame { plane: Frame, inward: Inward, room, at }` and `Inward { Along, Against }` (with `sign`, `flipped`) are the types `scx-bodyq` had, moved here. `scx_bodyq::{SeatFrame, Inward}` are re-exports, so there is one type; `far_end` now uses `Inward::flipped`.
- `seat_frame(&face, pick, start) -> Result<SeatFrame, TeethError>`; `angle_zero(UnitVec3) -> Result<(x, axis)>` (infallible by a stated proof: the axis is at least `1/sqrt 3` along the world axis it matched; the `Err` is unreachable for a unit axis); `start_candidates(&face, pick, Cutting::{Shaft, Bore}) -> Result<[Point3; 4]>` (the pin's `bool` and `Option`); `off_cylinder`, `nearer_start`, `moved_out`.
- Measures: `axis_gap`, `chord_gap`, `centre_angle`, `copy_turn(from, to, Sense)`, `turned_sense(plane, min, max, from, to) -> Option<Sense>` (the pin's `turn_tells_sense` and `lies_turned_back` as one answer; `None` where the turn does not tell), `quarter_turn_in(Inward, Sense)`, `lies_inward -> Result<bool>`.
- Not ported: `into_frame` (it is `scx-bodyq`'s `into_seat`, same map), `points_apart` (a `Point2` distance), and the `Transform`/`line_point_distance`/`Extent3d` wrappers (plain sums here).

Plan (`scx_teeth::shaft_spline`).
- `plan(&SplineNumbers, &mut Budget, &Stop) -> Result<SplinePlan, PlanError>`.
- `SplineNumbers { form: SplineForm, teeth, length, make: SplineMake, master: SplineMaster, cutter_diameter, end_chamfer, entry_chamfer }`. `SplineForm::{Involute(InvoluteNumbers), Straight(StraightNumbers), Serration(SerrationNumbers)}` carries only its own numbers. `SplineMake::{Shaft, Hub { diameter }, Both { hub_diameter }}`, `SplineMaster::{None, ToothOut { angle }, WideTooth { angle }}`, `Chamfer { size, shape: ChamferShape::{Equal, Across(d), Angle(deg)} }`. Straight forms reuse `StraightFit` and `TipCorner`. Lengths are in the caller's unit; angles in degrees; angles of a result in radians.
- Defaults, written once: `InvoluteRack::standard(module, teeth)` (with `STANDARD_*` constants), `HubFit::standard(side, tip)` (`STANDARD_HUB_ADDENDUM`), `Serration::DEFAULT_FLANK_ANGLE`. `InvoluteNumbers`' `None` means the standard's.
- `SplinePlan { pair, made, master: Option<MasterPlaced>, tooth_pitch, tooth_at, hub_arc_on_shaft, end_chamfer, entry_chamfer, shaft_seam, hub_seam, spaced_teeth }`; `SplineMade` as the pin's, plus `module`, with `turning_play: Option<f64>` (involute only, radians).
- `PlanError::{Refused(PlanRefusal), Teeth { change: Option<SplineQuantity>, cause: TeethError }}`, `.change()` and `.kind()`. `SplineQuantity` names the number to change; the pin's string tables are `match`es on the typed causes (`blame`).
- Helpers: `module_for_major_radius(teeth: u32, addendum, shift, radius)`, `fit_to_shaft_within(&SplineNumbers, radius)`, `same_size`, `tool_margin`, `cutter_radius`. Also new in the teeth modules: `hub::spline_pair(&RackCut, &HubFit)` and `Pair::shaft_and_hub` (the pin's involute `spline_pair`; TE5 had left it).
- New `TeethRefusal::NoAxis`; `Quantity::{FaceLength, Coordinate}`.

### 36.2 Decisions

1. **The standard is ISO 4156-1's 30 degree fillet root rack: addendum 0.5, dedendum 0.9, tip round 0.4. The pin's dedendum was 0.85, which no standard has.** For: the three values agree with the table and with ANSI B92.1's major and minor diameters (the test checks `2 ra = (z+1) m` and `2 rf = (z-1.8) m` from the built tooth); naming them once makes the next change one line. Against: a spline planned with an omitted dedendum is 0.05 m shallower in the root than the pin's (documents saved with the default move); the 0.9 and 0.4 were read from a secondary reproduction with an ambiguous column layout. Adversarial check: ANSI's fillet root minor diameter `(N-1.8)/P` is independent of that table and gives 0.9 too; but its fillet radius is not 0.4 in every edition, so 0.4 rests on ISO alone. Proposed ruling: accept; confirm the table against the ISO text when it is at hand; FE4 decides whether a saved record with an omitted dedendum keeps 0.85 by writing it in.
2. **A tagged `SplineNumbers` in place of the flat record of options.** For: a number cannot be given without what it belongs to, so `HubDiameterWithoutHub`, `MasterAngleWithoutMaster`, `ChamferShapeWithout`, `ChamferBothShapes`, every `Required` but module and major diameter, and `NotANumber` for most numbers are gone by construction; the standard's defaults are not scattered. Against: FE4 converts its record (with options) into this shape, and a record number that does not apply to its kind is dropped in that conversion rather than ignored here. Alternative kept out: a flat struct with `Option`s and a private `resolve()`; it would keep the pin's refusals and need tests for each.
3. **The count is charged to the budget before anything is built** (2 per tooth: the pair's bodies and the spaced-teeth list). Found by the hostile sweep: `u32::MAX` teeth asked for 3.3 TB (`Body::of_outline` expands every tooth). Against: an unlimited budget still allocates what it asks for; that is the caller's choice.
4. **`MOST_MM`, the least length of 1e-3 and the "up to the next hundredth" rounding of the rim are gone.** A length is finite and above 0; a thin hub is told the exact diameter it must exceed (`NoRim { above }`).
5. **The plan keeps the exact pair; the pin's `fit.rs` fits and `flank_tolerance` are TE6's views.** The straight kinds' turning play is not in the plan: it needs an aim, and `straight::turning_play` takes one. For: no literal tolerance enters the plan. Against: `SplineMade.turning_play` is `None` for them; FE4 asks `straight::turning_play` itself where it reports it.
6. **Kept as named constants, to be judged by the owner (Open):** `SAME_SIZE_SHARE` (1e-3), `LEAST_SAME_SIZE` (1e-3), `TOOL_MARGIN_SHARE` (0.1), `LEAST_TOOL_MARGIN` (1e-3), `LEAST_RIM` (0.5), `TELLING_TURN` (1e-3). Each is a modelling choice of the caller's (what counts as the shaft's size, how far a tool overreaches, how thick a hub's rim is, when a turn tells its sense), not a geometric decision; the pin wrote them as literals.
7. **`angle_zero` and `start_candidates` cannot fail; `RoundFace` is validated at construction.** The pin's `LEAST_LENGTH` of 1e-9 (a shorter axis had no direction) is gone: a direction exists or it does not.

### 36.3 Tests (`tests/seat.rs` 8, `tests/shaft_spline.rs` 12)

Truths, not pin output:
- Seat: the origin lies on the face's axis at the end the start (or pick) is nearer, within `1e-13` of the scale, for 300 askew faces with and without a start; the plane is square to the axis; the face runs on from the free end for its whole length the way `inward` says (the far end of the face is reached); the pick lands on the cylinder at its own height; closed-form start candidates at `1/2, 3/4, 9/10` of the radius (shaft) and `3/2, 5/4, 11/10` (bore); `angle_zero` is a unit vector square to the turned axis on the positive side of the matched world axis (2,000 random axes); `centre_angle` of a box about angle `a` is `a`; refusals are typed (zero, NaN, infinite axis; radius, length, coordinates); hostile magnitudes never panic.
- Plan: the standard's defaults equal ISO 4156-1's values, written out in the test on their own, with ANSI's diameters from the built tooth; a given number replaces only its own default; the plan's module from a major radius inverts `module_for_major_radius` (4 cases: the module equals the inverse and the tips lie on the radius to `1e-12`); `same_size` fits; the reported diameters and gaps are the geometry's (tip gap equals the tip clearance, root radius `r - dedendum m`, turning play `side/(2r)`); a serration's sharp tip diameter equals the closed form `D_mean (cos q + sin q)`; the master spline's tooth, turn, opposite tooth, spaced teeth and seams follow from the count of teeth; chamfers (`tan 60 = sqrt 3`); the hub rim and cutter boundaries are exact; every refusal names its number; the budget and stop are the caller's; 300 random involute numbers give a plan or a refusal (over 50 accepted); hostile numbers never panic.
- Ported by cause from the pin's `tests/seat.rs` (its 8 tests) and `hostile.rs`'s planner sweep. Not ported: the word lists of `hostile.rs` (not truths), `into_frame` tests (that map is `scx-bodyq`'s `into_seat`, whose tests stand), `points_apart` (removed), and the refusals for numbers that cannot be given any more (decision 2). No test was removed or weakened; `scx-bodyq`'s 18 `round_face` tests pass unchanged.

### 36.4 Work

No existing path does more work: the additions to `rack.rs`, `hub.rs`, `pair.rs` and `straight.rs` are new functions or constants; `scx-bodyq`'s `SeatFrame` is the same struct moved (the only change in its code is `Inward::flipped` in `far_end`, the same branch). New code, throwaway timer (`#[ignore]` test, not committed), optimized dev profile, 200 plans each, unlimited budget:

| case | per plan | budget units |
|---|---|---|
| involute, 20 teeth | 121 us | 74 (40 for the teeth, the rest the separation proof) |
| involute, 20 teeth, master spline | 277 us | 74 |
| straight-sided, 8 teeth | 29 us | 16 |

Seat functions are a few dozen flops each (no timing taken).

### 36.5 Open

- The ISO 4156-1 table should be read from the standard itself; the flat root rack (0.5, 0.75, root radius 0.2) is a second preset FE4 may want (`InvoluteRack::standard` names only the fillet root).
- The straight kinds' turning play is not in `SplineMade` (decision 5).
- The six constants of decision 6.
- Memory per tooth of `Body::of_outline` (about 780 bytes per tooth at `u32::MAX`) is charged by count here; a body that stores the tooth once and the count would remove the proportionality.
- FE4 maps its record onto `SplineNumbers`; `PlanError::change()` is the number it highlights.

## 37. TE7 as built (11-30)

TE7 amends `docs/01-architecture.md`'s crate table; no code. Each number was checked against the tree at 819e2333.
- `scx-teeth`: description now "spline (and later gear) tooth outlines, their planning and seats", with the `InvoluteRack::standard` numbers named (§36: ISO 4156-1 30 degree fillet root, addendum 0.5, dedendum 0.9, tip round 0.4, no shift, no thinning). Line count 7,512 (`wc -l crates/scx-teeth/src/*.rs`; tests not counted, as for the other rows); the plan's "about 7,200" was written before TE8's `seat` and `shaft_spline` landed. `round_face` is not in the crate (it is `scx-bodyq`'s). Dependencies column: planar, algo, num, nurbs (the Cargo.toml's four; the row said planar only).
- `scx-planar`: the row's instruction was to drop `curve`, but `crates/scx-planar/Cargo.toml` depends on `scx-algo`, `scx-curve` and `scx-num`, and `ellipse_arc.rs` (DX6) uses `scx_curve::Ellipse2`. The row now reads "curve, algo, num" (it had only `curve`): the plan's claim that `curve` is not a dependency is out of date. Its line count (14,915) is the pin's figure and was left alone; the crate's source is 13,949 lines.
- No ruling is involved.

## 38. TE6 as built (11-30)

Branch `te6` (seed `ae7ba642`). `scx-teeth` gains the views of an exact outline: `points` (certified chords), `nurbs` (FT3 spans with their bounds), and `section` (profile segments for the tools). New files `chords.rs`, `spline.rs`, `section.rs`, `view.rs` and `tests/views.rs`; `lib.rs` gains four `mod` lines and three `pub use` lines. No existing function changed, so no existing path gained work.

### 38.1 What exists

- **`Piece::sampled(aim, budget, stop) -> Chain`** and **`Outline::points(aim, ..) -> Sampled`** (`outline::sampled` kept as this view). A `Chain` is points plus a `bound`: every point of every chord is within `bound <= aim` of the exact piece.
  - A line is its two ends.
  - An arc is `n` chords, each at most a quarter turn, with `n` the least count such that `r (w/2n)^2 / 2` (an upper bound of the sagitta `r (1 - cos(w/2n))`) plus a rounding margin (`16 eps` of the coordinate scale plus the two ends' radius difference) is within the aim. `n` is charged on the budget before any point is made.
  - A curve is halved in its parameter (an explicit stack, left to right, also cut at its `breaks`). An interval is accepted when `h^2/8 sup |C''|` (the second derivative from `Jet2` over the interval) plus the worse vertex's distance from its interval enclosure is within the aim. The vertices are `f64` points of the curve, so neighbouring pieces share ends.
  - The outline's chain joins the pieces, drops each tooth's last point (it is the next tooth's first to within `Outline::gap`, which the bound counts), and turns tooth `k` by the exact `Outline::turn(k)`; the rotation adds `16 eps` of the largest radius to the bound.
- **`Piece::nurbs(within, degree, ..) -> Option<Fitted<2>>`**: FT3's `fit_within` on the piece as the outline runs it. A private `Run` adapter is a `CurveFn<2>`: `Lower` is the curve mirrored (same parameter), `Upper` is the curve at `-t`. So every span's `SpanBound` is the same-parameter distance from the exact piece, and no mirroring or reversing of a fitted spline is needed. `None` for a segment. `Piece::Spline` is gone (it was removed in TE3); this is its view.
- **`Piece::draw(within, ..) -> Drawn`**: a segment as itself (bound 0), a curve as the cubic spans of its degree-3 fit (every interior knot raised to multiplicity 3, controls cut in fours), each a `Segment::Cubic`. A span whose legs are not in one open half-plane (the condition `Segment::Cubic` states) or has a zero leg is `ViewError::SpanTurns`; a fit that ends short of the aim is `NotWithin { ended, bound }`. `Drawn` has `segments`, `bound`, `joints` (where two spans of one curve meet), `reversed`, `from_segments`.
- **`section`**: `outline_loop(&Outline, turn, within, ..) -> OutlineLoop` (segments, joints, `LoopPiece { kind, top, middle, corner, first, segments }`, and a `bound`); `cutter_section(floor, root, cutter_radius, out_to)`; `space_region(floor, out_to)`; `chamfer_section(&EndChamfer, margin, outside)`; `chamfer_plane(&Frame, Sense, seam) -> Result<Frame, FrameError>`; `tooth_at -> Option<u32>`; `MOST_SPACE`. `floor` is `&[Drawn]`, from the corner of the tooth after the space down round to the corner before it.
- **`ViewError`** and **`SectionRefusal`** (`view.rs`), `ChamferRefusal` (`section.rs`): every cause named; budget and stop pass through.

### 38.2 Decisions (proposed coordinator rulings)

1. **Chords by our own jets search, not FT3 at degree 1.** For: a degree-1 least-squares fit has vertices off the curve, so neighbouring pieces would not share ends; the search gives points on the curve with the proof `h^2/8 sup |C''|`; no LSQ solve. Against: a second certificate to keep. Adversarial: is the vertex enclosure term needed? Yes: a chord of rounded vertices is within the vertices' error of the true chord, and `Ivl` gives it. Measured against the pin (38.4): at a fine aim ours takes up to about 1.4 times the pin's points, because `sup |C''|` over an interval is an enclosure, not the true supremum; at coarse aims ours takes fewer. Kept: the bound is proved, and the count is a property of the aim, not of a sample.
2. **A `Run` adapter instead of mirroring and reversing fitted splines.** For: the bound is against the piece as run, by construction; `Ivl` and `Jet2` pass through unchanged. Against: the two flanks of a tooth are fitted twice (the pin fitted one and mirrored it). Open 1.
3. **Cubic spans from a degree-3 fit, not Bezier pieces of any degree.** For: `Segment` has lines, arcs and cubics, and the 79 §3 row says `scx-planar` segments; no degree lowering (`profile_pieces`) is needed. Against: a higher-degree fit would need fewer spans. `nurbs` takes any degree for callers that want it.
4. **Floors are `&[Drawn]` and the corners are the floor's ends.** For: the pin passed `after`, `before` and a floor that could disagree; one source of truth. Against: a caller builds the floor from loop segments (`Drawn::from_segments`).
5. **A space too wide for a cutter is `SectionRefusal::TooWide`**, not `Ok(None)`; `tooth_at` is `None` for no teeth. For: a cause, not a flag. Against: a caller that always falls back to `space_region` writes one `match`.
6. **`Role` is `Kind`** (line, arc, flank, fillet, hub flank), plus `LoopPiece::top` for an arc about the axis within `16 eps` of the largest such radius. For: the outline knows geometry; "tip" and "root" are the caller's words, and a hub's arcs swap them. Against: `shaft_spline` will map kinds to its roles itself.
7. **No floors on short pieces.** The pin dropped lines under `1e-12 (1 + |p|)` and arcs under radius `1e-9` or sweep `1e-12`; here a piece is never dropped, and a zero-length one is the caller's to see.

### 38.3 Tests (`tests/views.rs`, 16, all pass)

- Chords: every piece of five outlines (shaft 20, undercut shaft 7, shifted shaft 10, sharp tool, hub 20) at three aims, 3,000 exact points per piece within the chain's `bound`, `bound <= aim`, first point is the piece's start; a finer aim never gives fewer points; an arc takes the chords its closed-form sagitta needs (quarter circle, four aims; vertices on the circle to `1e-13`; a clockwise half turn takes at least two chords).
- Outline points: tooth `k` is tooth 0 turned by `turn(k)` vertex for vertex (bit equal), every exact point of every tooth within the bound of the closed chain, counter-clockwise.
- Spline: for the same five outlines at degrees 2, 3 and 5, `Ended::Within`, bound at most the aim, the fit starts and ends on the piece's ends, and every span's bound holds against the exact piece at 401 parameters inside it (dense). A looser aim never needs more spans.
- Draw: pieces are joined cubics sharing ends bit for bit, every exact point is within the bound of the dense chain of the cubics, `reversed().reversed()` is the piece.
- Sections: `tooth_at` closed forms; the loop is closed within its bound, counter-clockwise, the turned loop is the rotated one with the same area, tops are at `2 pi k / z`, a shaft of 20 has 40 flanks; the disc of radius `out_to` equals the outline's area plus `z` space regions plus `z` top rings (to `2e-6`), on four shafts; the cutter section's middle is `pi/z`, its corners are mirrors, its walls reach `out_to` on the middle line, its axis is square to it; refusals by cause (too wide at 170.5 degrees but fine at 169, no width, circle inside, not finite, empty floor), and a region's area against sector minus triangle; the chamfer section against its closed form (triangle of area 1, 4 with margin, the bore, the step), five refusals; the chamfer plane's axes.
- Determinism: every view twice is equal, budget use included.

**Pin tests not ported (removed on purpose).** `teeth/tests/fit.rs` has 20 tests; the representation they assert (a fitted `Piece::Spline` in the outline, the pin's own B-spline evaluator, solver and certificate) is gone, so:
- `fitted_splines_stay_within_the_tolerance_of_the_true_curve_and_keep_its_joins` (bound against the true curve: now the span-bound test; joins kept smooth: Open 2), `an_external_fitted_tooth_is_what_the_rack_leaves` and `the_claim_holds_against_dense_points` (same bound, now against the exact piece), `the_certificate_bounds_every_spline_on_its_parameters_and_refuses_the_others` (FT3's own tests), `a_coarser_tolerance_never_fails_where_a_finer_one_succeeds` (now `a_looser_aim_never_needs_more_spans`), `the_degree_is_a_parameter_and_every_spline_is_its_bezier_segments` (degrees 2, 3, 5), `the_bezier_segments_of_a_turned_flank_share_their_ends_bit_for_bit` (`drawn_pieces_are_joined_cubics`), `the_fit_is_the_same_on_every_run` (determinism test) are replaced by the tests named.
- Removed with the pin's machinery, none proving something the exact outline lacks: `the_least_squares_solver_solves_and_refuses_what_cannot_be_solved` (FT2's tests), `a_failed_solve_refuses_and_nothing_is_solved_again` (the `FAILED_SOLVES` work counter), `the_proved_fit_is_never_looser_than_the_old_one` (against the pin's earlier fit), `profile_pieces_lower_a_high_degree_within_the_tolerance` and `profile_pieces_refuse_what_they_cannot_hold_in_typed_words` (no degree lowering), `a_fitted_shaft_and_hub_keep_their_gap_within_twice_the_tolerance` (gaps are measured on exact pieces, TE5).
- Not ported, Open 2: `the_source_decides_which_joins_are_smooth`, `smooth_joins_stay_smooth_whether_or_not_a_piece_is_a_mirror_image`, `the_two_flanks_of_a_tooth_are_mirror_images`; `what_cannot_be_fitted_is_refused` and `hostile_numbers_never_panic` and `a_sweep_of_plausible_teeth_gives_sound_splines_or_a_refusal` are covered in part by the refusal and five-outline cases above, not by a proptest sweep.
- `teeth/tests/section.rs` has 9: `an_angle_belongs_to_the_tooth_whose_top_is_nearest`, `an_outline_is_one_loop_with_its_pieces_in_order`, `a_cutter_section_follows_the_space_and_keeps_its_arcs`, `a_space_too_wide_for_one_cutter_ends_square`, `an_involute_space_region_closes`, `a_chamfer_section_takes_off_the_corner` and `a_chamfer_plane_runs_through_the_axis` are ported as truths above; `a_spline_of_a_high_degree_becomes_pieces_a_profile_holds` is removed (no degree lowering); `an_outline_that_is_no_profile_is_refused_as_data` cannot be built (an `Outline` holds only pieces it can draw; `NotDrawable` is for a future segment kind).

### 38.4 Measured

Throwaway timers on the second build machine (release), the pin's `External::outline(tol/50)` then `fit::fit(tol, degree 3)` against our `Piece::nurbs(tol, 3)`, one tooth, spans per curve piece in tooth order (fillet, flank, flank, fillet), bound reached by ours in brackets; the pin's own fit time includes its source outline.

| shaft, tol | pin spans | ours (bound) | pin fit | ours | budget units |
|---|---|---|---|---|---|
| 20 teeth m2, 1e-2 | 1 3 3 1 | 2 1 1 2 (9.7e-3) | 1.9 ms | 0.6 ms | 286 |
| 20 m2, 1e-3 | 3 5 5 3 | 4 2 2 4 (9.0e-4) | 8.8 ms | 4.9 ms | 958 |
| 20 m2, 1e-4 | 5 6 6 5 | 9 4 4 9 (8.9e-5) | 39 ms | 10 ms | 3,692 |
| 7 m3 undercut, 1e-4 | 8 5 5 8 | 7 4 4 7 (9.9e-5) | 35 ms | 5.8 ms | 2,896 |
| spline 20 m1.5 30 deg, 1e-4 | 3 4 4 3 | 6 1 1 6 (9.8e-5) | 8.9 ms | 2.8 ms | 1,478 |
| 120 m0.5, 1e-4 | 3 4 4 3 | 6 1 1 6 (9.7e-5) | 5.2 ms | 2.4 ms | 1,310 |

Flanks take fewer spans (a flank is nearly a quarter-wave of one involute), fillets up to twice as many: the pin's fit holds the end directions to the neighbours (so fits the fillet's smooth join with fewer controls), ours holds only the ends. The pin's bound is against its own polyline plus the source share of the aim; ours is against the exact piece, so the aims are not the same aim (ours is the stricter statement). Total time is 2 to 6 times lower.

Points on the whole outline (`Outline::points` against the pin's `outline(tol).points().len()`), points and budget units for ours: shaft 20 m2 at 1e-2: 1,200 (1,432 units) against 820; at 1e-3: 2,600 against 2,200; at 1e-4: 8,980 against 6,580; 120 teeth m0.5 at 1e-2: 3,240 against 4,080; at 1e-4: 18,600 against 12,720. Time: 0.06 to 1.3 ms against 0.15 to 1.2 ms. So the counts are within a factor of 1.45 either way; the pin's chords are not an interval proof.

Work added on existing paths: none (new methods and modules only). A chain's work is its budget units (one per interval tested, two per vertex, `n` per arc), counted before any allocation for an arc.

### 38.5 Sources

Hoschek and Lasser (distance of a curve from its chord, `h^2/8 sup |C''|`); Piegl and Tiller (Bezier extraction by knot insertion to multiplicity `p`, A5.1); the `Jet2` chord bound already in `scx-num` (SU6, FT3); the pin's `outline.rs`, `section.rs` and `fit.rs` for reference and lessons (the tooth template turned per tooth, the middle-line construction of the cutter section, the chamfer's closed form). No other kernel's code was read.

### 38.6 Open

1. **Fit one flank and mirror it**, halving the fit work (the `Run` adapter fits the lower and the upper flank separately; their spans are symmetric but not bit mirrors).
2. **G1 at joins.** The pin held a fit's end directions to the neighbour where the source ran smoothly (fillet into flank). `FitAim::start` and `end` can take the tangent of the neighbour (the curves' own derivatives are exact); until then the fits meet within the aim, not tangentially, and the fillet takes more spans than the pin's.
3. **Not ported here:** `Outline::radii`, `space_section` (and `space_section_of`), `outline_crossings` and the crossing tree (`Ring`); `radii` and `space_section` read the outline's pieces and belong with the seat work (TE8) or `scx-features`; the crossing tree has no caller until the pin's `outline_crossings` tests are ported.
4. A tighter chord bound (a second-order box in the normal direction of the chord) would cut the points at fine aims to about the pin's count; not done, the proof is the point.
5. A sweep (proptest) of plausible teeth through all three views.

## 39. SK3c as built (11-30)

Least motion as an objective of the solve in `scx-sketch`: a private `motion` module, `Objective`, and `solve_for` / `solve_part_for`. The crate still depends on `scx-num` only. Rulings asked: the SK3c rows of §5 and §6, and §35.6's "least motion" Open item.

### 39.1 What exists

- **`Objective::{Feasible, LeastMotion}`** (default `Feasible`). `solve`, `solve_with` and `solve_part` are `Feasible`, bit for bit as before. `solve_for(system, start, resolution, prepare, objective, budget, stop)` and `solve_part_for` take the objective.
- **`Solved::motion: Vec<Refinement>`**, in part order and empty for `Feasible`. `Refinement { first, vars, rows, iterations, trials, moved, end: MotionEnd::{Converged, Stalled, TooLarge} }` reports what each part's refinement cost and ended as. `moved` is `|x - x0|` over the part's free variables.
- **What least motion means.** Among the solutions of a part, the one nearest the start `x0`, with every free variable weighted 1 (every variable is a length):

  ```text
  minimise ½|x - x0|²   subject to   c(x) = 0
  ```

  Fixed variables are constants. The first-order condition is `x - x0 = -Jᵀλ`: the displacement is a combination of the constraints' gradients.
- **The method** (`LeastMotion` runs it after the normal solve, per part, on the part's whole problem):
  1. The normal solve (construction, elimination, LM) gives a solution within the zone. A part left outside the zone is not refined; the verdict reports it as before.
  2. Every free variable of the part becomes an unknown again. What construction and elimination bound or merged is released, and fixed variables stay constants. This is what the pin's "`pinned` elimination" feeds: exact elimination is SK3b's, and refinement is the numerical step that follows it.
  3. Each step linearises at `x`, with SK1's exact `Grad` rows, and factors `JJᵀ` (the constraints' Gram matrix) once by a pivoted Cholesky that drops dependent rows. It then takes two moves:
     - the **normal step** `-J⁺c`, the shortest move that satisfies the linearised constraints;
     - the **tangent step** `-(I - J⁺J)(x - x0)`, the move along the linearised constraints that shortens the distance to `x0` most. Its length is the reduced gradient's.
  4. The tangent step is scaled by `t = 1, ½, ¼, ...` (up to 30 halvings) until the trial keeps the residuals no larger than they were or half the step, and the reduced gradient shrinks. One budget unit is charged per linearisation.
  5. The iteration ends when a whole step is below rounding (`Converged`), or when no `t` is accepted or a derivative does not exist (`Stalled`). The returned point is the last accepted iterate within the zone and no more than the zone farther from `x0` than the normal solve's own point.
- **A fixed point of the iteration has `c = 0` and a zero reduced gradient**, so it satisfies the first-order condition exactly, whatever the constraints' curvature. The curvature changes only how fast it converges.
- **A part with more than 1,000 rows** keeps the normal solve's solution, with `end: TooLarge` and zero trials. The Gram matrix is dense.
- **Budget, Stop and parts.** Each part's refinement runs on its own budget of what was left after the LM components and is then charged in part order, as the LM components are. A halt in refinement leaves the part at its last accepted iterate within the zone, so `Exhausted.best` is always a solution. `solve_part_for` refines one part and the parts merge to the whole solve bit for bit (test).

### 39.2 Decisions

1. **Refinement after the feasible solve, not an objective inside LM.**
   - For:
     - LM's damping already prefers short steps, but it does not minimise them. On a nonlinear constraint it ends within the zone at a point that is not the nearest.
     - SK3b's construction and elimination break least motion on purpose (a class takes the root's start, 35.2.3; a binding keeps its source's start). A refinement over the unreduced problem repairs all of them in one place and cannot be defeated by a future elimination.
     - `Feasible` is untouched: no added work and no changed bits.
     - It starts from a solution, so the start is in the basin and the verdict is already known.
   - Against: two phases cost more than one. A part is linearised about 7 to 19 times on top of LM's 6 to 8 (39.4).
   - Adversarial check: an objective term inside LM (a weak pull `ε|x - x0|²`) would be one phase, but it biases the solution off the constraints by `O(ε)` and needs `ε → 0` continuation to reach the zone. The exact conditions above do not.
   - Proposed ruling: accept.
2. **Tangent and normal steps with a reduced-gradient line search, not Newton on the Lagrangian and not an ℓ1-merit SQP.**
   - For:
     - It needs only first derivatives, which `Grad` gives exactly. No Hessian of a constraint is needed.
     - Accuracy is set by the reduced gradient (tested to `1e-13` on a nearest-point-on-circle case), not by a function value.
   - Against:
     - The tangent step ignores curvature, so convergence is linear, at the ratio of the move to the radius of curvature, and a long move needs halvings. The nearest point on a circle of radius 2 from 5 away takes steps of `t = ½`.
     - It finds a stationary point of the distance on the solution set, not necessarily the global nearest one (a local minimum, a saddle or a maximum all have a zero reduced gradient). The caller's start is in the right basin in practice, since the normal solve began there.
   - Adversarial check:
     - The first version used the full step and accepted by residual only. On `|x0 - A| = 5`, `R = 2` it overshot the tangent correction by `5/2` and diverged at rounding, ending `5e-13` off.
     - An ℓ1 merit `½|e|² + w‖c‖₁` with an Armijo test (Nocedal and Wright §18.3) cannot see the last digits: the objective is quadratic at the optimum, so a position error of `1e-13` changes it by `1e-25`, below `ε` times the value. A step test in gradient space can.
     - Newton on the KKT system would converge quadratically but needs `Σ λ_i ∇²c_i`, and `I + H` can be indefinite where the reduced Hessian is not.
   - Proposed ruling: accept. A second-order step is Open (39.6).
3. **A pivoted Cholesky of `JJᵀ` that drops dependent rows, not `JᵀJ` with a damping or a QR.**
   - For: a consistent redundant constraint (three `Horizontal`s on one pair, tested) gives a zero pivot and its row is dropped without error. Damping `JJᵀ + μI` would bias the solution toward `x0` by `μ λ` and the iteration's fixed point would no longer be the optimum.
   - Against: a dense `m × m` matrix (`m³/3` multiply-adds a step), hence the 1,000-row limit. A near-dependent row with a pivot just above the floor (`1e-12` of the largest diagonal) is kept and its multiplier is large.
   - Adversarial check: CG on `JJᵀ λ = b` would handle rank deficiency and sparsity, but its accuracy follows the square of `J`'s condition number, which a lattice makes large. Sparse refinement is Open.
   - Proposed ruling: accept.
4. **Unit weights; no per-variable weights.**
   - For: every variable is a length, so unit weights are the natural metric and `μI` in SK3a made the same choice. The pin's weights (`SLIDE_WEIGHT`, `MIRROR_AXIS_WEIGHT`) were replaced by exact elimination in SK3b, and least motion covers what they expressed: a free mirror axis moves only as far as the mirror needs, not by a stiffness constant.
   - Against: a drag wants the dragged point to stay and the rest to give way (a weight), and a mirror axis wants more stiffness than its image.
   - Adversarial check: weights are a diagonal `W` in `½(x - x0)ᵀW(x - x0)`, so the change is local to the Gram matrix `J W⁻¹ Jᵀ` and the step. It is not built because no caller has asked for one.
   - Proposed ruling: accept; weights Open.
5. **The returned point is the last accepted iterate within the zone, not the nearest to `x0` within the zone.**
   - For: the nearest within the zone favours points just off the constraints, which are nearer. The first version did this and ended `6e-13` off.
   - Against: an iterate that ends slightly farther than a worse one is kept.
   - Adversarial check: a guard rejects an iterate more than the zone farther from `x0` than the normal solve's point.
   - Proposed ruling: accept.
6. **Refinement is charged to the budget, one unit per linearisation, and not before the LM components.**
   - For: the unit is the dominant cost. The budget API is unchanged.
   - Against: `Budget` counts linearisations, which cost `m³/3` and so are not one unit of time.
   - Proposed ruling: accept.

### 39.3 Tests

`tests/motion.rs` (12). No pin comparison: the pin has no least-motion result to compare, and its outputs are not truths here.
- **The row's truth, one point and one line.** A point held on the line `y = 3x/4` from `(3, 1)` goes to the foot `(2.4, 1.8)` within `1e-13`, under both preparations, converged, certified, `moved = 1`.
- **A point and a circle.** `|P - A| = 5` to a distance of 2 goes to `A + 2(3, 4)/5` within `1e-13`, under both preparations.
- **A distance between two free points.** Each takes half of the correction: `(1.2, 1.6)` and `(1.8, 2.4)`; `|x - x0| = √8`, and it is no more than the plain solve's.
- **A midpoint of three free points.** `A, B += r/3` and `M -= 2r/3` for the residual `r`, within `1e-13`.
- **A class.** Two free points held `Horizontal` go to the mean y (the plain `Construct` solve keeps the root's start, tested), within `1e-14`.
- **Dependent rows.** Three identical `Horizontal`s give the class mean.
- **Optimality on a nonlinear case.** A chain `|AB| = 5`, `|BC| = 3`, `A` fixed: `x - x0` lies in the span of the two constraint gradients within `1e-10`, and is no farther than the plain solve's.
- **Rigid-motion invariance, the same bits twice, fixed points never moving.**
- **Parts.** Two parts refined alone and merged equal the whole solve bit for bit.
- **Budget and Stop.** The exact charge completes; one unit less is `Exhausted` with a best that meets its constraint; a set stop is `Cancelled`.
- **A conflict** (distances 1, 1, 3) is still `Inconsistent`; refinement is not reached.
- **A part of 1,001 rows** is `TooLarge`, with the normal solve's values.

The existing 57 `scx-sketch` tests are unchanged and pass.

### 39.4 Cost

Throwaway timers on a 24-core build box, optimised test build, best of 5, never committed. Lattices as in 33.4 (offsets up to 0.8 on a spacing of 10, one point fixed); "flex" has no diagonals. `Construct` preparation. Linearisations are LM's trials against refinement's.

| system | rows | LM trials | refinement linearisations | `Feasible` | `LeastMotion` | distance moved, plain → least |
|---|---|---|---|---|---|---|
| flex 3 × 3 | 12 | 6 | 14 | 0.016 ms | 0.064 ms | 2.6535 → 2.6446 |
| flex 5 × 5 | 40 | 7 | 16 | 0.084 ms | 0.49 ms | 4.3264 → 4.3188 |
| flex 8 × 8 | 112 | 7 | 19 | 0.38 ms | 7.5 ms | 6.7253 → 6.7221 |
| rigid 3 × 3 | 20 | 6 | 8 | 0.019 ms | 0.069 ms | equal |
| rigid 5 × 5 | 72 | 7 | 7 | 0.10 ms | 0.75 ms | equal |

- **Added work on existing paths: none.** `Feasible` runs the code it ran before (one branch on `objective`, an empty `Vec`). The existing tests' values are unchanged.
- **New work:** a flex part pays 7 to 19 extra linearisations, and the 112-row lattice about 20 times `Feasible` (the dense Gram factor, `m³/3` a step). A rigid system, whose solution set is isolated, is refined to the same point in 7 to 8 steps.
- Least motion is shorter than the plain solve on every flexible case, and equal on rigid ones, as it must be (a rigid part has one local solution).

### 39.5 Sources

- Nocedal and Wright, "Numerical Optimization" (2nd ed.): ch. 12 (first-order conditions and the Lagrange multipliers), ch. 18 (sequential quadratic programming: the linearised-constraint step with `B = I`, and why a merit function cannot see an optimum's last digits), and ch. 10 (the LM background of §33).
- Golub and Van Loan, "Matrix Computations": the pivoted Cholesky for semidefinite matrices.
- Hoffmann, "Constraint-based computer-aided design" (2005), on solution selection ("closest to the sketch") among a constraint system's solutions.
- The pin's `crates/sketch/src/solver.rs` module doc ("Small steps from the current positions are preferred") and its weights, as reference and lessons. Its mechanism (damping by per-variable weights inside LM) was not kept: it prefers short steps without minimising them.
- No other kernel's code was read.

### 39.6 Open

- **Sparse refinement** for parts of more than 1,000 rows (the dense Gram matrix). A sparse `JJᵀ` or a primal sparse KKT solve would lift the limit.
- **A second-order tangent step** (the Lagrangian's curvature by finite differences of `Grad` rows) for linear rather than geometric convergence on long moves.
- **Per-variable weights** (a dragged point stays, a mirror axis resists), as a diagonal `W` (39.2.4).
- **A global choice among local optima.** The refinement finds the nearest solution on the branch the normal solve chose; it does not compare branches.
- **Drag use.** SK5 may pass the previous solution as `start` and the dragged target as a fixed variable; least motion then keeps the rest near the previous sketch. Not built here.

## 40. SK3d as built (11-30)

`scx_planar::{find_profiles, Profile, Profiles, ProfilesError}` (module `profiles.rs`): the closed regions a drawing's lines, arcs and circles bound, on `scx_planar::Region`, built on DX9's `join` and on the Boolean's arrangement. Nothing in `scx-sketch` is touched (SK3c is working there); the sketch calls this with its non-construction curves converted to `Segment`.

### 40.1 What exists

- `find_profiles(pieces: &[Segment], res, budget, stop) -> Result<Profiles, ProfilesError>`. `Profiles { profiles, joins }`; `Profile { region, outer_pieces, hole_pieces }` (the input pieces on the outer loop and on each hole, least first, where any part of a piece counts, as the pin's `outer_curves` and `hole_curves`). `joins` is DX9's report of every join made, with its gap. Profiles are ordered by least outer piece, then area.
- `ProfilesError::{Join(JoinError), Arrangement(RegionBooleanError)}`: a non-finite piece, an undecided meet, the budget or stop, an ellipse arc or a cubic (`GeneralCurve`), or a clockwise loop that touches itself.
- Steps: `join` (DX9) -> atoms and certified cuts (`boolean::cut`) -> pieces on one curve between the same two vertices grouped into one edge (`boolean::pieces`) -> bridges dropped -> each edge walked both ways with the Boolean's `trace` -> `boolean::regions` places each clockwise loop as a hole of the innermost counter-clockwise loop containing it, or drops it as the outside.
- **Reuse, not a copy.** `boolean.rs`'s private `regions` (line 1110) is now `pub(crate)` and takes (a) the set of vertices where two pieces of one curve merge into one segment, which the Boolean computes as "one kept piece leaves" (`single_exits`) and profiles as "two leave", and (b) `Unplaced::{Refuse, Drop}`: the Boolean refuses a clockwise loop in no outer loop (`Undecided`), profiles drop it as the outside. `arrange`'s cut-and-group half became `pieces()`, called by `arrange` unchanged. `Built` also returns the faces on the outer loop and on each hole separately. Visibility of `Pair`, `Geo`, `Vtx`, `Sub`, `Kept`, `Ring`, `atoms`/`cut`/`trace`/`ring`/`merge_faces` raised to `pub(crate)`. No behaviour of `boolean` changed.
- **DX9 was built** (§17) and is reused as is: `join` first, so ends within the resolution become exact joints and the report names each gap; the arrangement's own vertex clustering (the same resolution) then makes any remaining near miss one vertex.

### 40.2 Decisions, for and against (proposed coordinator rulings)

1. **Faces from the Boolean's arrangement, not the pin's own graph walk.** For: one mechanism for cutting, vertices, tracing and hole placement, so a fix to one is a fix to both; crossings are certified (the pin's `profiles.rs` is 3,704 lines of tolerance merging, polyline crossings refined afterwards and an island cache); a hole may lie in a loop of another connected piece with no special case. Against: the arrangement is quadratic in pieces for the cut stage (pairs of boxes tested; the pin's grid and islands avoid that), and it takes only lines, arcs and circles: splines, ellipse arcs and cubics, which the pin's profiles take, are refused by name until the arrangement takes them (Open).
2. **Bridges are dropped, not only dangling ends.** A bridge (an edge with the same face on both sides: a spur, or a line joining two loops) bounds no area; dropping it is what the pin's "prune dangling" does for the commonest case and makes the other case right: two squares joined by a line are two profiles, and a square tied to the one around it is the outer with a hole and the inner. For: the answer is the point set's faces, exactly; no loop walks an edge twice, which `Region::new` could not take. Against: a drawing that means a slit (a bridge from a hole to its outer loop) gets a hole, not a slit; a slit is not a region of `Region`'s model.
3. **The resolution is the one length, no default and no clamp.** As §17: the caller passes the resolution it builds the regions at; the pin's `1e-4` application default stays in the application.
4. **Duplicate and reversed copies are one edge naming every copy.** For: a lens drawn twice, either way, is one region with `outer_pieces` holding both copies, which is what the pin's cubic-duplicate tests assert (#15408). Against: an outline overlapping another by part of its length shares those stretches, so a piece can appear on several regions; that is the truth of the drawing.
5. **Not ported: the pin's text counters (`without_text_counters`), `enclosed_gaps`, `merge_regions`, `profile_by_curves`, `profile_at_point` and the island cache.** Text counters and curve picks are sketch semantics (they belong to the caller, over `Profile`'s piece lists); `Region::classify` already answers a point; the island cache is a performance device of the pin's tolerance graph.

### 40.3 Tests (`scx-planar/tests/find_profiles.rs`, 18)

Truth tests: a closed set of segments (two rectangles, a triangle, a D of a line and a half circle) equals the four hand-built `Region`s (same loops, any start) and the closed-form areas; a circle in a rectangle is the rectangle with a hole (400 - 16 pi) and the disc, with the pieces named; concentric circles are an annulus (75 pi) and a disc, and a line through them cuts four regions tiling 100 pi; a chord through a circle gives the two segments of closed form `r^2 (t - sin t) / 2`; a lens drawn twice and reversed is one region naming all four pieces; two triangles meeting at a vertex are two regions; a line ending on a side cuts it 40/60; bridges (two squares joined, a nested square tied to its outer); the order and direction of the pieces change nothing (20 seeded shuffles); the same drawing twice gives the same bits; typed refusals (non-finite, cubic, tangent circles).

Ported from the pin's profiles tests that assert geometry: the circle in a plate, the annulus and the cut annulus (`whole_boundary_records_holes`), the 3,000-segment outline is one profile naming every piece (`an_imported_outline_of_short_segments_is_one_profile`), the 30 rectangles (`profile_limit_holds_per_island`, without the pin's edge limit: the Budget is the limit), the islands drawing (a triangle whose corners miss by 5e-5 joined at 1e-4; a rectangle cut by a line next to a stray end 5e-4 away; arc-and-line D), the plate with 40 circles and three lines (`profile_at_point_...`: 68 regions whose areas sum to 110 x 90 exactly), the spline crossing a circle and the shallow line (as a chord through a circle: the two regions are the disc). Not ported, with the reason: the cubic and spline, ellipse, text, island-cache and edge-limit tests (they test machinery or curves this module does not have).

### 40.4 Added work

Existing paths: `boolean` calls `pieces` (the same code, moved) and `regions` (one `BTreeSet` of vertices built from the degree map it already built, and two clones of face lists per region). No crossing, cut or trace work is added; the `scx-planar` suite (198 tests, the Boolean's included) passes unchanged, and `t_slice` of the difftest (which builds on it) is below.

New code: release build, throwaway timer in an uncommitted test, one call each. A ring of `n` short line pieces (radius 100, one profile): 500 pieces 3.6 ms, 1,000 9.4 ms, 2,000 28 ms, 4,000 95 ms (quadratic, from the cut stage's box pairs). The 110 x 90 plate with 40 circles and three lines (68 regions): 8.6 ms. The pin's 3,000-segment outline test passes in 72 ms in the test profile.

### 40.5 Open

1. **Tangent circles are refused (`Undecided`)**, as the Boolean refuses them: the certified crossings cannot settle a touch within the resolution. A drawing of a circle inside another, touching it, has no answer until the touch is decided (the pin's tangent-circle-and-ellipse test is the case).
2. **Splines, ellipse arcs and cubics** are refused by name. The arrangement takes lines, arcs and circles; the pin's sketch fits splines to chords and carries exact pieces. The way in is the arrangement taking `Segment::Cubic` and `Ellipse` atoms (or the caller fitting with `fit_path` first, within a stated distance).
3. **The cut stage is quadratic in pieces** (every pair of boxes). A drawing of 4,000 pieces takes the time in 40.4; a box tree (`scx-algo`) would make the common case linear. The hole in a loop that touches itself (a clockwise outline with a pinch) is refused (`Undecided`).
4. **A slit is a hole**: see decision 2.
5. **Sources consulted:** the pin's `AS/profiles.rs` (header, tests, `drawn_loops`), scx-planar's `boolean.rs` (the arrangement), de Berg et al. (the DCEL face walk, which the "first clockwise turn" rule is), and Hopcroft-Tarjan's bridge finding (the low-link search used for the bridges).

## 41. SK10 slice 1 as built (11-30)

Circles and arcs with a radius, and the Tangent, Radius and Equal constraints, in
`scx_sketch::Constraint`, with exact `Grad` residuals that decomposition (SK3b), least motion
(SK3c) and rank (SK4) take as they take the point kinds. Parallel, Perpendicular, Angle,
Concentric as a kind, the curve distances, ellipse, conic and spline are later slices.

### 41.1 What was built

- **Types.** `CircleVar { centre: PointVar, radius: Var }` (`System::circle()` gives a free
  centre and a free radius); `Side { Left, Right }` of a directed line; `Contact { Outside,
  BInsideA, AInsideB }` of two circles. `SystemError::BadRadius` refuses a radius that is not
  finite and positive when added; every variable a constraint reads is checked (`UnknownVar`).
- **Kinds** (each a typed row; degenerate operands are typed `ResidualError`s, never NaN):

  | Kind | Variables | Row |
  |---|---|---|
  | `OnCircle { p, circle }` | p, c, r | `|p - c| - r` |
  | `Radius { circle, radius }` | r | `r - radius` |
  | `EqualRadius { a, b }` | ra, rb | `rb - ra` |
  | `EqualLength { a0, b0, a1, b1 }` | 4 points | `|b1 - a1| - |b0 - a0|` |
  | `TangentLine { circle, a, b, side }` | c, a, b, r | signed distance of c from a-b, minus r, on `side` |
  | `TangentLineAt { circle, a, b, p }` | c, a, b, p | `(p - c) . unit(b - a)` |
  | `TangentCircles { a, b, contact }` | ca, cb, ra, rb | `|cb - ca| - gap(contact)` |
  | `TangentCirclesAt { a, b, p }` | p, ca, cb | `cross(p - ca, p - cb) / (|p - ca| + |p - cb|)` |

- **An arc** is a circle and its two ends held on it by `OnCircle`: one variable and one row
  more than the pin's arc (centre and ends, with an implicit equal-distance row), the same
  freedoms.
- **Decomposition (reduce.rs).** `EqualRadius` joins radii into a class (offset 0), so equal
  radii leave the solve exactly; a `Radius` on an unknown class makes it known (a second,
  conflicting one stays a row and is reported unmet). Construction gains three loci: a point on
  a circle of known radius about a known point; the centre of a circle of known radius tangent
  to a known line (the parallel at r on `side`); the centre of a circle of known radius tangent
  to a known circle (the circle at `ra + rb` or `|ra - rb|` by `contact`). The check that a
  placed point's constraints hold now reads every variable, radii included.
- **Replay adapter.** Circles (a centre point and a start radius; radii follow the points in
  the value vector) and arcs in the scene; `OnCirc`, `Rad`, `EqR`, `EqLen`, tangency of a
  line and a circle or two circles, and `Conc` (concentric, composed as coincident centres).
  A tangency uses the touch-point form when the pin's `touch_point` would find one (a point on
  the round curve tied by `Coincident`s, possibly none, to a point on the other curve: an end,
  a point held on it, a line's midpoint); otherwise the touch-free form with the side or
  contact the start has, kept through edits like the `DistanceX` sign. The truth check reads
  the pin's touch-free measures (`||dist| - r|`, the nearer of the two circle contacts).

### 41.2 Decisions

1. **The radius is a variable, and an arc is a circle plus two `OnCircle` rows.**
   For: `Radius` and `EqualRadius` become linear, so the decomposition's classes take them
   exactly (no LM iteration); one tangency row serves circles and arcs; construction gets
   circle loci with a known radius. Against: an arc costs one variable and one row more than
   the pin's, and an arc whose ends are given but radius is not starts its radius from the
   centre-to-start distance. Adversarial check: the extra row is linear in r and the rank is
   unchanged (the joint's 6 freedoms equal the pin's `4 + 5 - 2 - 1`, all 14 starts).
2. **The side of a tangency is chosen by the caller and signed.** The pin takes `|dist| - r`
   and chooses between external and internal contact by whichever residual is smaller at each
   evaluation. Both are nonsmooth (a kink at the line, a switch between branches mid-solve).
   For: smooth rows with exact gradients, the same branch at every evaluation, and branches the
   caller sees (as `HorizontalDistance` is signed). Against: the caller must pick. The adapter
   picks from the start, as the pin's first evaluation does. Adversarial check: a start with the
   centre on the line picks Left. The pin's `abs` is not differentiable there either, so
   nothing is lost.
3. **The touch-point forms stay separate kinds.** Without a touch point, tangency together with
   an `OnCircle` and a `PointOnLine` at the same point is a double root: the first-order rank
   counts two freedoms where there are none (`a_fillet_arc_tangent_at_its_ends_is_rigid`:
   dof 2, positions only to 1e-4). The pin's coincident-tangent header records the same.
   For: rank and precision at joints. Against: two kinds per tangency. Adversarial check:
   `TangentCirclesAt`'s row is divided by `|u| + |v|` so that it is a length that is never 0 on
   distinct centres; a touch point at a centre is typed `ZeroVector`.
4. **`EqualLength` is a row over four points**, not a class: lengths are not linear.

### 41.3 Work and results

- **Replay** (`sketch_replay_count.txt`). Before: match-truth 29, match-pin 9, refused 5,
  differs 12, unsupported 247, skipped-D 55 (357 rows). After: match-truth 61, match-pin 11,
  refused 6, differs 14, unsupported 234, skipped-D 55 (381 rows). 13 pin tests were
  transcribed (37 rows with their variants). All 12 starts of `coincident_tangent_holds` and
  the 10 free-point contacts meet at 1e-8 with the pin's freedoms. The two new `differs`:
  - `a_tangent_to_a_collapsed_round_curve_fails`: scx converges to a radius of 0 and the rank
    analysis refuses it as degenerate, where the pin reports failure. This is Open 1.
  - `an_arc_follows_its_constructed_centre`: the pin carries an arc's free ends rigidly with
    its constructed centre; scx's LM moves them to the nearest point on the circle. This is
    pin behaviour, not truth: the ends are free.
- **Added work on existing solves** (side-channel timers, release, the same host, the best of
  20 runs per row; never committed): iterations, Jacobians and solves are unchanged on all 54
  existing rows (152 / 176 / 80 before and after).
  A callgrind profile of the 54 rows put the added cost in two places. `vars()` had stopped
  inlining (an iterator over points then radii) and cost 28M of the 40M added instructions.
  The replay adapter also built its tangency bookkeeping for every scene. `vars()` now
  returns literal arrays and is `#[inline]`; the adapter builds the bookkeeping only for
  scenes with circles. Instructions, per 2 runs of all 54 rows: +0.19% (7.880G to 7.895G).
  On a 2.7 µs row: +0.46% (58,095 to 58,365). Time, best of 40 per row over 4 interleaved
  runs on a loaded host: median +1.5%, total +1.1%. What remains is the wider match over 18
  kinds in `vars()`/`gather` (about 110 instructions per small solve) and in
  `residual::<Ivl>`, plus `Grad<4>::hypot3` no longer inlined (1.1M over the 54 rows).
- **New rows**: 37 rows, 146 iterations and 178 Jacobians in all, 0.39 ms together (the largest row is 45 µs); the tangent cluster is placed by construction
  with 7 LM iterations left on the rest of the component.
- **Tests.** scx-sketch, 81 tests in all (12 new):
  - system.rs: central-difference gradients of every new kind at 50 random points;
    degenerate operands typed.
  - tests/circles.rs, against closed forms:
    - the fillet circle constructed at (3, 3) with no LM;
    - the fillet arc tangent at its ends, dof 0, against the touch-free form's double root;
    - the circle at (±√7, 2) tangent to a line and a circle;
    - outside and inside contacts at 7 and 3;
    - circles tangent at a touch point;
    - equal radii eliminated exactly;
    - an arc's ends staying on its circle (dof 2);
    - equal lengths at (15, 0);
    - conflicting radii refused;
    - bad radii and unknown radius variables refused.

### 41.4 Open

1. **A radius driven to 0 is not refused by the solve.** The collapsed-tangent case solves to
   r = 0 and only the rank analysis refuses it, as `Degenerate`. A positivity guard on radius
   variables, or a typed `CircleCollapsed` from the solve, is for slice 2.
2. **Diameter, Concentric as a kind, `PointLineDistance` (`an_infeasible_tangent_joint`), the
   curve distances, and arcs in profiles and fillets** stay unsupported. The fillet tests also
   need the arc's sweep direction, which the circle-plus-ends model does not carry.
3. **Sources consulted:**
   - the pin's `solver.rs` (Tangent, the TangentAt block, `touch_point`,
     `contact_through_coincident`) and its `coincident_tangent_tests.rs` header;
   - Fudos and Hoffmann, "A graph-constructive approach to solving systems of geometric
     constraints" (ACM TOG 1997), and Owen, "Algebraic solution for geometry from dimensional
     constraints" (1991): construction by loci, here the parallel line at r and the circle at
     r ± r'.

   The pin's touch-point rule is kept because it fixes a real rank defect. Its `abs` and
   min-switching are replaced by signed branches the caller chooses (decision 2).

## 42. SK8 and SK9 as built (11-30)

SK8 is orientation memory: a solve keeps the turn and side each construction had in a reference
pose. SK9 covers a distance inside the zone, which is now a coincidence, and the rank drop at
tangency. All of it is in `scx-sketch`.

### 42.1 What was built

- **`solve_from(system, start, reference, ...)`** is a new public entry. The reference is the
  previous solution, or any pose whose turns the caller wants kept. It must have the system's
  length and be finite, else `SolveError::Reference(StartError)`. `solve_for` and the other
  entries pass the start as its own reference, so they behave as before.
- **The branch rule reads the reference** (`reduce.rs`, `place`). Each locus now carries its
  frame: a circle's centre, or a line's direction taken from the reference. A point at the
  crossing of two loci takes the candidate whose turn about the two anchors matches the
  reference: the sign of `cross(b - a, p - a)` for two circles, and the side along the line for
  a line and a circle. If either sign is 0, the old rule decides: the candidate on the start's
  side of the bisector. A start on the bisector is still not guessed. It is left to LM, as the
  SK3b tests require.
- **A dragged free cluster moves rigidly** (`solve.rs`, `dragged`). Take a part whose points are
  each fixed or free in both coordinates, and whose fixed points all moved from the reference by
  one nonzero offset t. Its free points are seeded at reference + t before construction and LM.
  A translation keeps every distance and every turn, so a pinned cluster follows its pin. This
  runs only for `Objective::Feasible` with a separate reference. Least motion still measures
  from the start.
- **A distance inside the zone is a coincidence** (`system.rs`, `snapped`). A `Distance` with
  0 < d ≤ zone (1e-5 mm by default) is solved and ranked as d = 0, which the classes merge as a
  coincidence. The scan is one pass, and the system is cloned only when such a distance exists.
- **The rank drop at tangency** (`rank.rs`, `blocked`). A component can have one null direction
  more than its rank, with the extra row dependent and met. Two loci that touch give exactly
  this. The analysis then takes the second-order term `h = vᵀ H_i v` along the null vector `v`,
  as a central difference of the exact gradients. It projects `h` off range(J). If the remainder
  is above roundoff, and the motion it allows within the zone, `sqrt(2 zone / |h⊥|)`, is smaller
  than the sketch, the point is fixed. The rank then goes up by one, and the component is a
  `Block` with no dependent rows. Crossing loci never reach this check.

### 42.2 Decisions (proposed rulings)

1. **An explicit reference, not hidden state.** For: the pin keeps orientation through a
   reference pose passed to `solve_with`, and that is pure input. A caller can drag, edit or undo
   by passing whichever pose it wants kept. Against: callers that want memory must keep the last
   solution themselves. Adversarial check: is a stored previous solution in the system simpler?
   It would make `solve` depend on call history, which breaks determinism per input (04 §1).
   Rejected.
2. **The turn is read from the reference's anchors, not the start's.** For: Owen 1991 and Fudos
   and Hoffmann 1997 both pick a construction's root by the sign of an orientation determinant.
   That sign is the property a continuous drag keeps; the nearest candidate to the start is not.
   The pin's `construct.rs` `seed` does the same with its reference. Against: a reference far
   from the start can pick a branch the start was not near. Adversarial check: a caller who wants
   the start's side passes the start as reference, and `solve_for` does exactly that.
3. **The snap uses the zone, not the pin's 1e-9.** For: scx's resolution says two points closer
   than the zone are the same point. A distance below it cannot be a meaningful size, and treated
   as a size it gives a residual with no finite derivative at the coincidence. Against: a
   deliberate 5e-6 mm distance becomes a coincidence. That is below what the kernel resolves
   anyway. Rows at 1e-12 match the pin; nothing between 1e-9 and 1e-5 is tested by the pin.
4. **The second-order test, not a list of tangent shapes.** For: one test covers every pair of
   touching loci (circle-circle, line-circle, offset loci). It costs nothing unless a component
   has exactly one surplus null direction with a met dependent row. Against: it decides only when
   the null space is one-dimensional, and a zero second-order term is inconclusive (decision 5).
5. **Inconclusive cases keep the first-order count.** For: claiming a point is fixed without the
   certificate would be wrong for a real curve of solutions. Against: `touching_cluster_merges`
   with dx=32 still counts dof 1 (Open 2).

### 42.3 Work and results

- **Replay.** Before: match-truth 61, match-pin 11, refused 6, differs 14, unsupported 234,
  skipped-D 55 (381 rows). After: match-truth 62, match-pin 18, refused 6, differs 6,
  unsupported 234, skipped-D 55. Rows by verdict:
  - Now match the pin, with the pin's answer the true one:
    - `dragging_a_base_across_and_back_returns_to_the_start`: a continuous drag keeps chirality.
    - `short_reference_covers_its_points_and_long_one_is_ignored#extra=0`. A reference longer
      than the sketch is refused as `Reference(Length)`; the pin ignores it. A caller that
      means "no reference" passes the start. The extra=5 row is unchanged.
    - `triangle_turn_comes_from_the_constrained_point`
    - `hinge_side_comes_from_the_constrained_pivot`
    - `a_cluster_pinned_at_one_point_turns_about_it`: 200 of 200 jumps solved, turn kept and
      moved with the pin. Before: turn kept in 115, moved with the pin in 0.
    - `zero_distance_matches_coincident` at value 1e-12, fixed=false and fixed=true.
  - Now match truth: `touching_loci_are_left_to_lm`, dof 0, as the double root requires.
  - Still differ:
    - `touching_cluster_merges_are_left_to_lm#dx=32` (Open 2).
    - `an_aligned_point_distance_edited_through_zero_keeps_its_side`, both variants. A
      distance is unsigned, so both sides are true solutions. At the step where the start sits
      on the anchor, no branch rule has a side to keep. scx refuses to guess and names the
      singular constraint [2]. The pin keeps a signed continuation. A behaviour choice: the
      SK3b rule (no guess on the bisector) is kept. A caller who wants the side passes the pose
      before the zero crossing as reference (Open 3).
    - `the_far_corner_stays_when_the_side_a_point_is_held_on_turns` (least motion), not
      addressed: Open 1.
- **Added work on existing solves.** Measured with callgrind, release build, same host, two runs
  of the 54 rows that predate SK10, and never committed. Instructions went from 7.897G to
  7.903G, +0.07%.
  - A first cut cost +1.28%: the drag seed recomputed `System::parts` on every solve that had a
    separate reference. It now returns after one pass over the values when no held variable
    moved.
  - `solve_for` and the other entries pass the start as its own reference, and so skip the
    seed entirely.
  - What remains: the snap scan, one pass over the constraints per solve and per analysis; the
    frame carried by each locus; and the second-order rank check. That check runs only on a
    component with one surplus null direction and a met dependent row.
- **Tests.** `tests/memory.rs` adds 5 tests, so scx-sketch now has 86, all passing:
  - the reference turn beats the start's side at C = (3.6, 4.8), and the start's own side is
    kept when the start is its own reference;
  - a dragged free cluster lands exactly at reference + t;
  - a 1e-12 distance solves as a coincidence with dof 0, for free and fixed points;
  - circles touching at (5, 0) give rank 2 and dof 0, and crossing circles keep their count;
  - a short or non-finite reference is refused.

### 42.4 Open

1. **`the_far_corner_stays...` (least motion).** The refinement minimises motion from the start
   and finds a nearby minimum with c[3] at (0.31, 31.93). The pin's answer keeps the corner. This
   needs the reference in the least-motion refinement too (a metric or a seed), and is not done.
2. **Tangencies the second-order test cannot decide.** At `touching_cluster_merges#dx=32`,
   `h` lies in range(J) (|h⊥| ~ 5e-34). That takes a third-order or exact certificate. Null
   spaces of dimension above 1 are also not checked.
3. **A reference for `solve_part` and `solve_part_for`.** Only the whole-system `solve_from`
   takes one. An edit through zero with the previous pose as reference is not yet a replay row.
4. **Sources consulted:**
   - Owen, "Algebraic solution for geometry from dimensional constraints" (1991): root
     selection by orientation;
   - Fudos and Hoffmann, "A graph-constructive approach to solving systems of geometric
     constraints" (ACM TOG 1997): root selection by orientation;
   - the pin's `construct.rs` `seed` with its reference pose, and its `TOL` coincidence. These
     are reference and lessons only; no code was copied.

## SK10b as built (11-30)

First sub-step of SK10b: the sketch replay's `differs` rows (six rows from five pin tests).
Five are resolved, one stays Open. The Arc/Circle scene translations and SK10 slice 2's kinds
are not started (Open below).

### What each differs row was and how it was resolved

| Row | What scx did | Pin's rule | Resolution |
|---|---|---|---|
| `a_tangent_to_a_collapsed_round_curve_fails` | LM reached radius 0; rank analysis then refused a residual on the circle's axis (an unnamed degeneracy) | the solve fails a tangent whose round curve collapsed and names it | scx was wrong to return it: new `SolveError::Collapsed { best, radius, value, constraints }` when a free radius of the selected constraints ends at or below the zone; names every constraint reading that radius. Now refused-by-name. |
| `an_arc_follows_its_constructed_centre` | ends rotated about the moved centre (LM's nearest fix) | `carry_with_seeded`: a point held on a circle whose centre the seed moved starts carried by the centre's move | the test demands positions, so the pin's rule is matched: in `reduce`, after construction, the class of each unknown coordinate of a point `OnCircle` a moved, known centre is shifted by the centre's displacement (once per class, first circle in constraint order); unknowns now start from that carried value. Now match-pin. |
| `an_aligned_point_distance_edited_through_zero_keeps_its_side` (x2) | the point sat on the fixed one after the edit to 0; `Distance` 5 from coincident points has no direction, LM stalled and reported a conflict | `keep_sides_at_zero`: a distance between points held level/plumb is an axis distance whose side survives zero | adapter: a replay `Dist` whose points are held level or plumb (HPts/VPts or Hor/Ver of their line) becomes a signed `HorizontalDistance`/`VerticalDistance` when the start has them together, the side the last start had apart (SK10 decision 2: sides are the caller's). The solver is unchanged. Now match-pin. |
| `the_far_corner_stays_when_the_side_a_point_is_held_on_turns` | true Euclidean least motion: the far corner rose 0.2 per step (to y 31.93) | damping weights: a coordinate of a point held on a curve weighs `SLIDE_WEIGHT = 0.01`, so it slides | the test refuses other solutions, so the pin's metric is adopted: `Objective::LeastMotion` minimises `½Σ wᵢ(xᵢ - x0ᵢ)²` with `w = 0.01` for points held by `PointOnLine`, `PointOnCircle`, `OnCircle` and `Midpoint`'s midpoint, run in scaled coordinates `y = W^½ x` (Euclidean there; the Gram, steps and line search unchanged). `Refinement::moved` stays the unweighted distance. Now match-pin. |
| `touching_cluster_merges_are_left_to_lm#dx=32` | dof 1 where the pin wants 0 | rigid | Open (SK9 Open 2): the second-order term lies in the Jacobian's range, so the rank test needs a third-order or exact certificate. |

### Decisions (proposed rulings)

1. **Collapsed is a refusal, not a solution.** For: a circle of radius ≤ zone is a point, every
   tangent/on-circle row reading it is meaningless, and the pin fails it by name; the caller gets
   the radius variable and the constraints. Against: a caller who wants a degenerate circle loses
   it. Adversarial: a radius legitimately set to a tiny value by `Radius` is a fixed-by-elimination
   variable and would also trip; the check skips fixed radius variables, and `Radius` with value
   ≤ 0 is already `BadRadius`. Only free radii are judged.
2. **Carry before LM** (pin's rule). For: an arc translated by its centre keeps its shape and
   needs no LM; Against: changes LM's start for such systems (measured: no replay solve needed more
   work). Adversarial: two circles moving one point: the first in constraint
   order wins, the class moves once, deterministic.
3. **Aligned distance as a signed axis distance in the adapter**, not the solver. For: scx's
   rule is that sides are the caller's (SK10 decision 2), and the replay plays the caller.
   Against: a sketch app must make the same translation itself. Open: offer it as a helper.
4. **Weighted least motion** (pin's metric). For: points placed relative to a curve follow it,
   which is what a drag expects, and the pin's test rejects the Euclidean answer. Against: the
   objective is no longer the plain nearest point; SK3c's midpoint closed form changes
   (`a_midpoint_moves_all_three_points` now checks the weighted closed form
   `W⁻¹Jᵀ(JW⁻¹Jᵀ)⁻¹r`, A, B += r/201, M -= 200r/201). Adversarial: a lone point on a fixed line
   is unchanged (one scale), checked by `a_point_moves_to_the_foot_on_a_new_line`.

### Work counts (side-channel, uncommitted)

Over the replay's solves (318 before, 319 after): LM trials 558 to 544, least-motion trials 98
to 87. The far-corner row's motion drops 8 to 7 trials per step; the carried arc and the aligned
distance need no LM; no other row changes. The added code is two linear passes over the
selected constraints per solve (carry, collapsed) and one scale per Jacobian entry in motion.

### Tests

New: `circles.rs::a_tangent_circle_centred_on_its_line_collapses` (typed refusal naming the
tangent), `circles.rs::an_arc_is_carried_with_its_moved_centre` (closed-form translation).
Changed: `motion.rs::a_midpoint_moves_all_three_points` (weighted closed form; the unweighted
one no longer holds by design). None removed. Replay: differs 6 to 1, match-pin 18 to 22,
refused-by-name 6 to 7, no other row changed.

### Open

- `touching_cluster_merges_are_left_to_lm#dx=32` (third-order rank certificate).
- The 23 replay scenes marked `curve kind missing: Arc/Circle`.
- SK10 slice 2 kinds: Tangent forms 10, PointCircleDistance 7, LineCircleDistance 6,
  PointLineDistance 5, Pierce 4, Angle/Diameter/Parallel 3, CircleCircleDistance/Radius 2,
  Equal/PatternRadius/Perpendicular 1.
- Mirror-axis heavy weight (`MIRROR_AXIS_WEIGHT`) is not adopted; no replay row needs it yet.

## SK10c as built (11-30)

SK10c translates the replay scenes marked `curve kind missing: Arc/Circle` and adds the slice 2
kinds as scx idiom. Each kind is one `Constraint` variant: one length row, one generic body for
f64, `Grad` and `Ivl`, so its derivatives are exact. Sides and contacts are the caller's (SK10
decision 2).

### Built

`scx-sketch` gains these kinds:

| Kind | Row |
|---|---|
| `PointLineDistance` | signed distance on the chosen side minus the distance |
| `PointCircleDistance` | `|p - c| - r - gap`, sharing `OnCircle`'s arm |
| `LineCircleDistance` | signed distance on the side minus `r + gap`, sharing `TangentLine`'s arm |
| `CircleCircleDistance` | `d - (ra + rb + g)`, `d - (ra - rb - g)` or `d - (rb - ra - g)` by `Contact`, sharing `TangentCircles`'s arm |
| `Parallel` | `cross * mean / (|d0| |d1|)` |
| `Perpendicular` | `dot * mean / (|d0| |d1|)` |
| `Angle` | `(|d0| + |d1|) tan((theta - angle) / 2)` in a half-angle form with no trigonometric function of the unknowns |

`Angle`'s single pole is the opposite direction, which returns the typed
`Degenerate::OppositeAngle`. `SystemError::BadAngle` refuses an angle that is not finite. Gaps and
distances are checked when they are added: a distance must be finite and not negative, a gap only
finite. A negative gap means the operands overlap or sit inside.

Circles that share a centre point measure the wall between them from the radii alone: the
distance between the centres is 0 by construction, not by value, so the row has no zero-vector
pole. `reduce.rs` places points by these kinds the same way it places them by their zero-gap
forms: the point-line locus is the parallel on the chosen side.

Diameter is not a kind. The replay maps it to `Radius` at half the value. A second kind that
differs from Radius only by a factor of 2 would be a pin shape. Equal and PatternRadius already
exist as `EqualLength` and `EqualRadius`, so they need adapter mappings only (Open).

How the pin does it: one residual per kind, scaled by an angle times the mean length for angles.
The pin also has an unsigned distance and an `inside` flag. The replay translates them to scx
sides: inside becomes a negative gap; apart becomes `Outside` with +v; crossing becomes `Outside`
with -v; nested becomes `BInsideA` or `AInsideB`, chosen from the radii at the start and kept.
For point-line and line-circle distances, the side is taken from the start and kept through edits
and through 0, like the pin's `keep_sides_at_zero`.

### Decisions (proposed coordinator rulings)

1. **Gap kinds share their zero-gap arms.** For: one implementation per kind; at a gap of 0 the
   new kind is bit-identical to the tangent or incidence kind it extends (`- 0.0`), and the work
   counts show it. Against: an arm that serves two kinds must keep both kinds' documentation
   true. Adversarial: `edge_distances_meet_their_closed_forms` checks each gap kind against its
   zero-gap kind at 0 and against a closed form away from 0.
2. **Angle in the half-angle form, not `atan2`.** For: it has no wrap discontinuity and no
   trigonometric function of the unknowns. It has exactly one root and its pole is the opposite
   direction, which gets a typed cause. To first order it equals the pin's angle times the mean
   length. Against: far from the root it is not the arc length (it grows like tan). Adversarial:
   a start near the opposite direction reaches the pole. It is refused by name
   (`degenerate_operands_are_typed`) rather than handled by LM.
3. **Shared centre point gives a radii-only row** (found by
   `nested_circles_keep_their_radius_order_after_diameter_edits`). For: a tube wall is a common
   sketch, and the zero-vector refusal there was an artefact of the formula. Against: a special
   case keyed on variable identity. Adversarial: two different centre points that merely
   coincide still take the general row. That row's derivative there is undefined, so the
   `ZeroVector` refusal is still correct.
4. **Diameter is folded into Radius in the adapter.** See Built above.

### Replay

`sketch_replay` went from 381 rows (84 pass, 297 not, 0 / 7 / 290 / 0) to 412 rows (125 pass,
287 not, 0 / 11 / 276 / 0).

Rows by outcome, before and after:

| Outcome | Before | After |
|---|---|---|
| match-pin | 22 | 57 |
| match-truth | 62 | 68 |
| refused-by-name | 7 | 11 |
| skipped-D | 55 | 58 |
| unsupported | 234 | 210 |
| differs | 1 | 8 |

New rows that differ:
- `mirror_axis_does_not_drift_when_dimensioning_mirrored_geometry`: the axis moves 4.94. The pin
  keeps it still with a mirror-axis weight that scx has not adopted (SK10b Open). Both answers
  meet every constraint.
- 6 rows of `an_angle_keeps_a_short_infinite_reference_horizontal_or_vertical#length=6.36e-8`:
  scx stalls and names the angle as a conflict. The scene is solvable. The 1.0-length variants
  and the 1e-7 `an_existing_short_angular_reference_still_solves` (already met) pass. With an end
  6e-8 away, the angle row's column for that end is about 1e8 times the arm's, and LM damping
  freezes the arm.

The 23 Arc/Circle scenes:
- 13 are profile detection (SK3d, not built);
- 5 need Spline;
- 2 do not solve;
- 1 is a pin counter (`pattern_upkeep`, skipped-D);
- 2 became the edge-distance rows above.

Other Arc/Circle scenes:
- Scenes that only test a helper, an id, the saved form or refusals at add are recorded with that
  reason. scx's `CircleVar` makes the wrong curve kinds unrepresentable.
- The Diameter seed rows are skipped-D (the seed's radius table).
- `contradictory_levels_still_read_each_line_on_its_own` asserts only the seed. It is translated
  on truth: its scene is contradictory and refused by name.
- `a_held_solve_that_cannot_succeed_stops_once_it_stalls` is refused by name. The pin's
  iteration counts are its own.
- `dragging_an_angular_constrained_line_keeps_its_construction_reference` is translated for the
  target on the line only. For the other four targets the pin asserts only when a step solves.

No row that existed before changed outcome.

### Work counts (side-channel, uncommitted)

The prints sum component LM trials and least-motion trials per solve over the replay's three
runs.

| | LM trials | least-motion trials | solves |
|---|---|---|---|
| The 91 cases solved before, before | 1632 | 261 | 957 |
| The same cases, after | 1632 | 261 | 957 |

No count changed for any case.

The 52 new cases cost 1332 LM trials and 108 least-motion trials over 357 solves (three runs),
which is 444, 36 and 119 per run.

### Tests

New in `system.rs`:
- `direction_rows_meet_their_closed_forms`: Parallel, Perpendicular and Angle against sin, cos
  and tan-half closed forms;
- `edge_distances_meet_their_closed_forms`: each gap kind against its closed form and against
  its zero-gap kind at 0;
- `circles_about_one_centre_point_measure_the_radii`: the wall row and its exact derivatives.

Changed in `system.rs`:
- `kinds` gains the seven kinds;
- `degenerate_operands_are_typed` gains the gap kinds and the `OppositeAngle` pole.

The replay gains the `edge_cases` and `angle_cases` scenes, plus `dir` and `apart` checks in
`Want`. No test was removed.

### Checks

- fmt: `FMT-OK`.
- clippy `-p scx-sketch -p scx-difftest --all-targets -D warnings`: clean.
- nextest of scx-sketch and scx-planar, full: `323 tests run: 323 passed, 0 skipped`.
- Replay: `2 tests run: 2 passed, 566 skipped`.
- xtask lint: `lint: passed`.

### Follow-up (12-01): no false conflicts

**Short reference.** A solvable scene reported as a conflict is a wrong answer. The 6
`#length=6.36e-8` rows no longer report one: an unmet Parallel, Perpendicular or Angle whose line
is shorter than the zone where the solve stopped is refused as `SolveError::Degenerate` with the
new typed cause `Degenerate::ShortLine`. A line shorter than the zone has no resolved direction.
The rows stay `differs` (the pin solves them) but now say why.

The fix was not damping. A trace of the LM run showed the damping is not huge: the trace is about
0.27. The gain ratio keeps rejecting steps, because moving an end 1e-7 from its partner by any
step of useful size turns the reference line completely, so the linear model is wrong at every
scale LM tries. Two attempts were measured and reverted:
- lowering μ to the least diagonal's scale at the step floor still ends unmet;
- `Prepare::AsGiven` meets the angle only by collapsing the reference to 2e-9 (34,734 trials).
A direction-based reference row (the pin's #11001) is the real fix and stays Open.

**Mirror axis.** `motion.rs` gains `MIRROR_AXIS_WEIGHT = 1e8`, the pin's weight, on both ends of a
`Symmetric` constraint's axis line in the least-motion metric (as `SLIDE_WEIGHT` is for slides).
The replay case now runs least motion, as the pin's solver always does, and matches the pin
(`match-pin dof 5`). With the weight set to 1 it still differs (axis moved 4.27), so the weight
is what holds it.

**Replay.** Before: 412 rows, differs 8, match-pin 57, match-truth 68, refused-by-name 11,
skipped-D 58, unsupported 210. After: differs 7, match-pin 58, otherwise unchanged. The 6
short-reference rows changed text from conflict to the typed refusal. No other row changed. The
adapter's refusal text changed from "degenerate at the start" to "degenerate", because the cause
can now come where the solve stopped.
After merging SK11 (main's profile replay): 415 rows, differs 7, match-pin 58, match-truth 77,
refused-by-name 11, skipped-D 67, unsupported 195. Profile rows that SK10c had re-classed and
SK11 left unreplayed now say "not yet replayed through find_profiles (SK11)".

**Work counts** (side-channel prints, uncommitted, against the pushed SK10c tip):
- all 143 cases: 2964 LM trials, 369 least-motion trials, 1314 solves, unchanged by the
  `ShortLine` check (it runs only on the failure path);
- the mirror case: 18 LM trials over 3 solves, unchanged, plus 585 least-motion trials (195 per
  run), the cost of the least-motion objective the case now uses.

**Tests.** `an_angle_from_a_line_shorter_than_the_zone_is_refused_not_a_conflict` in
`tests/solve.rs`: lengths 6.36e-8 and 1e-7 give `ShortLine` on the angle; a length of 1 meets
30 degrees within 1e-9.

### Open

- The short-reference angle (6 rows): now refused by name. Solving it needs the reference line
  measured by its direction (the pin's #11001).
- Least motion with the mirror-axis weight costs 195 trials on the one mirror case; the weight
  conditions the metric badly.
- Tangent forms (8 rows: fillets and arc tangency, mostly with Radius).
- Pierce (4 rows; needs links to other sketches).
- Equal and PatternRadius adapter mappings (2 rows).
- `LineAngle` and `SlotOverallLength` in `hostile_lines_and_rounds`.
- `touching_cluster_merges_are_left_to_lm#dx=32` (from SK10b).

## SK11 as built (11-30)

Replay-side only: `crates/scx-difftest/tests/diff/t_sketch_replay.rs` gains `profile_cases`, `run_profile_case` and `profile_rows` (one call added to `rows()`), at the end of the file. Nothing in `scx-sketch` or `scx-planar` changed.

### What the replay does

A profile case is a `Scene` (points, lines, circles, constraints), the list of drawn pieces (`Line`, or `Arc` counter-clockwise on a scene circle) and the resolution `find_profiles` runs at. The adapter solves the scene with `scx-sketch` (`build` and `scx_solve` as the other cases), checks every constraint met to `MET`, converts the solved pieces to `Segment`s, calls `scx_planar::find_profiles`, and compares what the pin's test asserts: the number of profiles, each area (closed forms, or the test's own tolerance), the pieces on the outline and the holes. A case the pin's test builds from points with no constraints still goes through the solver (points fixed or left free).

### Count deltas (sketch_replay, 381 rows to 384)

| | before | after |
|---|---|---|
| match-truth | 62 | 71 |
| differs | 6 | 6 |
| unsupported | 234 | 219 |
| skipped-D | 55 | 64 |
| total | 381 | 384 |

The 51 profile-detection rows: 6 now replayed (plus 3 variants of two of them, so 9 new match-truth rows and 3 more total) and 45 re-classed with their true cause. Re-classing is not a worse outcome: 17 `profiles3d_tests.rs` rows say "3-D wire sketch" (the pin builds them from 3-D wires); 10 spline, cubic and conic rows say "Spline or cubic" and 2 "Ellipse" (`find_profiles` refuses general curves by name, SK3d 40.5 item 2); 4 text rows; 3 `merge_regions` / `enclosed_gaps` rows (sketch semantics over `Profile`, SK3d 40.2 item 5); 9 became `skipped-D` because they test the pin's island cache, edge limit, lobe removal, grid cells, sampled-outline box tests or whole-curve certificate, which `find_profiles` has no counterpart for. No `differs`, `match-*` or `refused-by-name` row got worse; no row was removed.

### Replayed rows

- `profiles_crossing_next_to_a_corner_keeps_the_corner`: one profile, area 1 (resolution 1e-4).
- `profiles_crossing_next_to_a_stray_end_still_splits`: two profiles of area 1 within 1e-5 (see gap 1).
- `profiles_crossing_next_to_an_overshooting_end_keeps_the_corner_beside_it`: one profile of area 2 - x.
- `profiles_keep_a_lone_short_piece_open`: open (no profile) at resolution 2e-5, below the 3e-5 to 5e-5 gaps; variant `#closes_at_1e-4`: at 1e-4 every gap is within the resolution and the square (area 100) is a profile, which is the truth for that resolution.
- `profiles_join_line_and_arc_ends_that_lie_on_each_other_at_a_tangent_joint`: the 10-piece end plate, arc ends placed by the `scx-sketch` solver (`OnLine` and `OnCirc` rows on each tangent joint): one profile, 10 outline pieces, no hole, area equal to the closed form (polygon plus the 50 mm arc's segment less the 25 mm arc's, `r^2 (t - sin t) / 2`) within 1e-6. Variants: raised 1e-5 with the ends left where they were stays open; the pin solver's ends (2.25e-4 along the tangent) close at 3e-4.
- `an_imported_outline_of_short_segments_is_one_profile`: 3,000 solved lines, one profile naming all 3,000 pieces, area equal to the regular polygon's `n R^2 sin(2 pi / n) / 2`.

### Gaps found in find_profiles (not fixed)

1. **No tangent-joint rule.** The pin joins two ends up to 2.5e-4 apart when each lies on the other's curve (`TANGENT_JOIN_TOL`), beyond its 1e-4 corner join, because a solver holds a point on a line and on a tangent arc only to about `sqrt(2 r residual)` along the tangent (#14256). `find_profiles` joins within its one resolution. With the `scx-sketch` solver the ends come out within 1e-4 here (the replay row matches at 1e-4), and the pin's own ends (2.25e-4) close at a resolution of 3e-4, but a resolution of 3e-4 would also close the real 1e-5 gap of the lifted variant's neighbours at that scale. Not small: a join rule that tests the ends against the other curve belongs in DX9's `join`, with its own certificate. Refused by name: "tangent-joint join (ends on each other's curve beyond the resolution)". Proposed owner: a DX9 follow-up row.
2. **A cut near a stray end is placed at the end.** A stray end within the resolution of a crossing line makes the arrangement's cluster vertex sit at the end, not on the line (9.9e-6 off in the stray-end row), so the two halves differ from 1 by 5e-6 where the pin's exact crossings give 1e-9. It is inside the resolution (the area moves by half the offset times the width); choosing the vertex position (the crossing, not the cluster's first member) is an arrangement change in `boolean.rs`, not a small one. The row is compared at 1e-5.
3. **A resolution is not the pin's caller policy.** `profiles_keep_a_lone_short_piece_open` is open only at a resolution below its gaps; the pin keeps it open at 1e-4 (a short lone piece is "a gap, not a point", and its unique-nearest-end rule). Both results are recorded.

Gaps already named in SK3d 40.5: splines, ellipses and cubics, text, the quadratic cut stage.

### Open

- The 10 rows blocked on splines, cubics and conics, the 2 on ellipses: the arrangement taking `Segment::Cubic` and `Ellipse`.
- The 17 3-D wire rows: planar wires in 3-D are a 3-D-sketch feature, not `scx-sketch`.
- Circle, arc and tangent rows of the profile tests (`profiles_rectangle_with_hole_and_split`, `profiles_split_at_crossings_and_touch_points` and the arc ones) belong to SK10b's scenes; once those exist they call `run_profile_case` with the same adapter.

Sources: the pin's `AS/profiles.rs` and `tests.rs` (the test bodies and its tolerance constants), 79 SK3d as built, research 66 not needed (no new algorithm).

## SK10d as built (12-01)

Built on SK10c. Commit `SK10d: an angle turns a held direction; two tangent scenes replayed`.

### What changed

- **An angle turns a held direction (`reduce` step 3, `Turns::Held`).** An `Angle` between two lines is eliminated when one line's direction is held. That means either both its ends are known, or it is a level or plumb pair (`Horizontal`/`Vertical` with one end known) whose free along-coordinate no other remaining constraint reads (`read_elsewhere`). The held direction is turned by the angle (`fmath::sin_cos`), and the other line's free end then slides on the ray from its known end: `x = a + t * along`, one affine binding (`slide_on`) with exact derivatives. The free end must start ahead on the ray (`dot(at(free) - a, along) > 0`). Otherwise the angle is left to the iteration as before. A tiny reference is never turned to meet the angle: its direction is held, so a 6e-8 line no longer spins and the solve no longer refuses `Degenerate(ShortLine)`.
- **The other sense is still found (`Turns::Free` retry).** A level or plumb line takes its sense from the start. If a solve that used such a turn (`Reduction::turned`) still leaves a constraint unmet, `solve_selected` solves again from the unsnapped system with `Turns::Free`, which is the SK10c behaviour, every angle left to LM. A start that has the wrong sense therefore never reports a false conflict.
- **Replay.** Two pin tests are now replayed as tangent scenes (`tangent_cases`): `tests.rs::line_tangent_to_circle_and_angles` and `continuation_tests.rs::a_large_edit_moves_hexagons_on_a_lines_ends_instead_of_squeezing_their_sides`. Both land match-truth.

Source: the pin's direction propagation for its sketch solver (solidcore #11001). `loci.rs` carries a direction as `Src::Fixed`/`Src::Turn`, and a point slides on it with `Tie::OnLine`. `solver.rs` normalizes level and plumb lines. Ported as one more step-3 slide in scx idiom: a typed `Turns`, no flags on the system, and the free end bound affinely, not by a residual row. The permissive kernels of research 60/66 were not re-read for this row (time box). The pin's approach was kept because it is exact, adds no unknowns, and fits step 3's existing slides.

### Decisions

1. **Eliminate the angle, not reweight its row.** For: the angle is met exactly by construction, LM loses a row and a column, and the short-reference rows need 0 LM trials instead of 67-95. Against: the reduction gains a case, and it must not commit to a sense the start got wrong. That is answered by decision 2. Adversarial check: a reference whose along-coordinate another constraint reads (say a `Distance` to its free end) is not "held", because its length can still change its direction once the end moves. `read_elsewhere` refuses the turn there, which leaves that scene to the iteration as before.
2. **Retry with every angle free, not search both senses up front.** For: no added work on the scenes that solve (the whole replay never retried), and the retry is exactly the old behaviour, so it cannot be worse than SK10c. Against: a scene that ends unmet with a turned angle pays a second full solve. Rejected alternative: branching on both senses in the reduction doubles every turned scene and needs a choice rule the pin does not have.
3. **The start must be ahead on the ray.** For: the sense of the other line comes from the start, as in the pin's `Tie::OnLine`. Against: an arm drawn behind the ray is not turned, so it stays on the iteration (and, with a short reference, on the ShortLine refusal, which is kept on purpose for that case).

### Work counts (side-channel prints, reverted)

Whole sketch replay, before → after: LM trials 1554 → 1040, least-motion trials 318 → 318, solves 256 → 256, retries 0. The 6 `#length=6.36e-8` rows went from 67-95 LM trials each to 0, their `length=1` twins from 5 to 0, `an_existing_short_angular_reference` from 1 to 0, and `dragging...#target=(11,11)` from 218 to 217 (36 → 36 least motion). Added work: one `held_direction`/`read_elsewhere` scan per angle in step 3 (linear in the remaining constraints), and the second solve described in decision 2.

Scoreboard `sketch_replay` (calls, built, not-built, pin-builds, pin-fails, pin-unknown, no-cause): before `415 135 280 0 11 269 0`, after `415 143 272 0 11 261 0`. Count totals: before `differs 7, match-pin 58, match-truth 77, unsupported 195`, after `differs 1, match-pin 64, match-truth 79, unsupported 193`. Rows moved: the 6 `an_angle_keeps_a_short_infinite_reference...#length=6.36e-8` rows went from differs to match-pin (dof 3), and the 2 tangent scenes from unsupported to match-truth. No other outcome changed.

### Tests

- Renamed and changed: `an_angle_from_a_line_shorter_than_the_zone_is_refused_not_a_conflict` became `an_angle_from_a_short_level_reference_turns_from_its_held_direction` (`crates/scx-sketch/tests/solve.rs`). It used to prove that the 6.36e-8 reference was refused `ShortLine` and never reported as a conflict. The scene now solves (lengths 6.36e-8, 1e-7, 1, -6.36e-8: sense kept, turn met to 1e-9). The refusal is still asserted for an arm behind the ray, which is the case where no turn is made.
- Added: `an_angle_from_a_level_line_finds_the_sense_the_start_did_not_have`. It covers a level reference started in one sense when the solution needs the other (through the `Turns::Free` retry), including a 6.36e-8 reference. Expected: `e.x < 0`, distance met, and the other end on the 210° ray.
- Replay: the 2 scenes above, and the count file re-blessed.

### Checks

fmt clean. `cargo clippy -p scx-sketch -p scx-difftest --all-targets -- -D warnings` clean. nextest scx-sketch 93 passed. scx-planar 232 passed. `t_sketch_replay` 2/2 passed (`sketch_replay`, `sketch_replay_is_deterministic`). xtask lint passed.

### Open

- **find_profiles and solved tangencies.** `solver_tangencies_split_profiles` was tried as a profile replay with a new whole-circle piece. The solves meet every constraint. `find_profiles` then refuses three of the five scenes (`Arrangement(Undecided)` at a line touching a circle) and misses the touch in the other two (1 profile where 3 or 2 are expected). This is the pin's #588 lesson (a solver tangency touches within rounding on either side), an arrangement gap for a DX9 follow-up. It was left out of this row, not landed as differs.
- **The fillet rows** (`a_fillet_the_solve_leaves_in_place...mirrored_reference`, `a_mirrored_fillet_over_three_quarters...`, `a_midpoint_on_a_fillet...`) need a step reference other than the start, and a model of which way an arc runs (sweep sense). The midpoint row also needs an arc midpoint.
- **LineAngle** (to the x axis) could reuse the turned direction: residual `|d| cross(t, d) / (|d| + dot(t, d))`, or the step-3 turn of a fixed axis. Not built. `the_touch_point_comes_from_the_point_on_curve_index` waits on it.
- SlotOverallLength, the PatternRadius ids test, and Pierce (3-D curves) were not built.
- The ShortLine refusal is now covered only by the behind-ray case. A free short reference with no held direction solved in a probe (end left 8e-10 from the origin, certified). Not investigated.

## SK12 as built (12-01)

Built on SK11 and SK10d. Commit `SK12: tangent touches in find_profiles`.

### What changed

- **A touch within the resolution is one point (`boolean.rs::touch`, `Touches::Decided`).** Before `cut` isolates the crossings of a line and a circle, or of two circles, `find_profiles` measures the sliver between their carriers in closed form, with outward-rounded intervals (`Ivl`). For a line and a circle the gap is |dist(centre, line) − r|. For two circles it is |d − (r1 + r2)| or |d − |r1 − r2||. If the gap is certified within the resolution zone, the pair touches at one point. That point is the foot of the centre on the line, or the midpoint of the two circle points on the line of centres. It replaces the crossings and cuts both curves there. Their tangent headings then tie exactly, and the existing curvature rule in `trace` orders them. A gap certified beyond the zone falls through to the certified crossings, as before. Concentric circles (centres within two zones) also go to the crossings, as an overlap.
- **Refused by name.**
  - `RegionBooleanError::TouchAtResolution`: the gap is the zone itself to within rounding, so whether the curves touch is not certified.
  - `RegionBooleanError::Pinched`: the outline is decided, but a loop touches itself at a point. Examples are a disc tangent inside a square's side, and the crescent between two circles tangent inside. A `Region` holds no such loop (`PlanarError::Touching`). Before SK12 these cases were `Undecided`.
- **Trace at a touch.** If the way back is the only exit at a touch vertex, the tie breaks on curvature against the way back. A piece bending right of it is the first clockwise turn, and one bending left is the last. Without this rule, a line tangent to a circle from the inside of the turn missed the circle.
- **Ring at a touch.** A whole circle broken only at its touch now becomes one circle segment, where it used to be an arc ending where it starts. A whole circle passed through once at a pinch becomes two arcs.
- **The region boolean is unchanged.** `boolean()` passes `Touches::Crossings` to `cut`, `trace` and `regions`/`ring`, so the trace and ring rules above apply to profiles only. It maps `Pinched` back to `Undecided`. scx-boolean, scx-bodyq and scx-offset therefore see the same answers and errors as before. A first build applied the ring rule to the boolean as well. That turned scx-boolean `planar::tests::tangent_discs_are_undecided` into an answer (two discs), so the rule is now gated to profiles; moving the boolean over is Open.

Source: the pin's #588 (`crates/sketch/src/shape.rs::intersections_within`). There, a line or circle within tolerance of tangency to a circle is a touch: the square root is clamped and the two equal points are merged. Its profiles likewise merge cuts closer than a few tolerances into one cut. SK12 rewrites the lesson in scx idiom:
- the decision is certified with intervals, not a clamp;
- the one uncertain band is refused by a named error;
- the touch point is computed from the closed form, not from merging two roots.

The permissive kernels in research 60 and 66 were not consulted within the time box.

### Decisions

1. **Decide the touch in closed form before the crossings, in profiles only.**
   - For: a line and a circle, or two circles, have an exact distance between carriers. One interval evaluation (about 20 operations) settles a case the Bernstein isolation cannot: an even-parity cluster of two crossings within rounding. The pin's #588 behaviour (a solver's tangency closes regions) is kept, and it is certified.
   - Against: profiles and the region boolean now treat a near-tangency differently. The boolean still refuses it as `Undecided`.
   - Adversarial check: a curve 3e-4 clear of, or across, a side at a resolution of 1e-4 must still stand apart or make its lens. Both are tested against closed-form areas.
   - Rejected alternative: widening `crossings` to report a near-double root as one root. That changes the certified crossing kernel every caller uses.
2. **Keep the boolean on crossings for now.**
   - For: no change to the scx-boolean, scx-bodyq, scx-offset or scx-frames suites, and no gate needed before landing.
   - Against: two answers to one geometric question. Moving the boolean over is Open below.
3. **Refuse a pinch by name rather than build a pinched region.**
   - For: `Region`'s invariant (no loop touching itself) is relied on by area, classify and offset. Splitting a pinched loop into two regions that share a point would be a new shape for every consumer.
   - Against: the pin returns the square less the disc as one profile, so the pin's fourth `solver_tangencies_split_profiles` scene is not replayed. It is refused by name, never guessed.
4. **The touch vertex may sit up to the touch's offset off one curve.**
   - For: the offset is within the resolution by construction, and area moves by at most the outline times the offset (the tests allow 1e-7 on a 10 mm square for a 1e-9 offset).
   - Against: a vertex is not exactly on both carriers. It is padded (`lies_on`) just like the crossings' vertices.

### Work counts

Added work: in `find_profiles` only, one closed-form interval test per line-circle or circle-circle atom pair that reaches the crossings. Each pair that touches then skips its Bernstein isolation. Line-line pairs and the region boolean are unchanged. Side-channel prints (reverted), over both replay tests (`sketch_replay` and `sketch_replay_is_deterministic`): touch tests 0 → 9387, touched pairs 93, crossings isolations 9387 → 9294. Over the scx-planar and scx-sketch suites: touch tests 0 → 4929, touched pairs 320, isolations 4929 → 4608. A touch test is one interval evaluation, far cheaper than the isolation it precedes.

Scoreboard `sketch_replay` (calls, built, not-built, pin-builds, pin-fails, pin-unknown, no-cause): before `415 143 272 0 11 261 0`, after `418 147 271 0 11 260 0`. Rows moved: `tests.rs::solver_tangencies_split_profiles` unsupported → match-truth (3 profiles, 201.06, 480.16, 706.86), and three new match-truth rows: `#r_20_10`, `#r_7.3_7.3` and `#square_outside`. Count totals after: differs 1, match-pin 64, match-truth 83, refused-by-name 11, unsupported 192.

### Tests

- Added, in `crates/scx-planar/tests/tangent_touch.rs`. Offsets are −1e-9 to 1e-9 off exact and the resolution is 1e-4.
  - `lines_tangent_to_two_circles_close_the_band_between_them`: three radius pairs, two discs and the band (hull − discs) by closed form.
  - `a_circle_on_a_square_side_is_its_own_profile_and_one_inside_is_a_pinch`: outside gives disc and square; inside gives `Pinched`.
  - `circles_tangent_within_the_resolution_touch_at_one_point_or_pinch`: external gives 25π and 9π; internal gives `Pinched`.
  - `curves_further_apart_than_the_resolution_do_not_touch`: 3e-4 clear, and 3e-4 across with the circular-segment lens.
  - `a_touch_at_the_resolution_itself_is_refused_by_name`: `TouchAtResolution`.
- Renamed and changed: `circles_that_touch_at_a_point_are_refused_as_undecided_not_guessed` became `circles_that_touch_inside_at_a_point_are_refused_as_a_pinch_not_guessed` (`crates/scx-planar/tests/find_profiles.rs`). It used to prove that internally tangent circles were refused `Undecided`. They are now decided as a touch and refused as `Pinched`.
- Replay: four `solver_tangencies_split_profiles` scenes (the pin's own, `#r_20_10`, `#r_7.3_7.3`, `#square_outside`) with a whole-circle piece and closed-form areas. The base row left the unsupported list. The count file was re-blessed.

### Checks

fmt clean. `cargo clippy -p scx-planar -p scx-sketch -p scx-difftest --all-targets -- -D warnings` clean. nextest scx-planar, scx-sketch and scx-bodyq passed. scx-offset failed 3 tests (`ec1_probe` x2, `ec3_matrix::overlap_by_the_tolerance_boolean`) on the branch before main was merged, and fails them the same way with that base's own scx-planar sources. After the merge, fresh checkouts of main 28d81148 and of the SK12 tip both pass scx-offset 213/213, so main had already fixed them. scx-boolean: the full suite on the first build ran 487 tests, 486 passed and 1 failed (`tangent_discs_are_undecided`, see above). After the gating fix, the planar tests pass (22/22, `tangent_discs_are_undecided` included), and scx-planar, scx-sketch, scx-offset and scx-bodyq pass 926/926. `t_sketch_replay` 2/2 passed.

### Open

- **Move the region boolean to `Touches::Decided`**, so that a touch closes regions there too. This needs the scx-boolean, scx-bodyq and scx-offset suites behind a gate.
- **Pinched profiles.** The pin's `#square_inside` scene and an internal tangency's crescent are refused `Pinched`. Holding them needs either a region that may touch itself at a vertex, or a split into regions sharing the point.
