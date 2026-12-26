# 107. App geometry onto scx maths: the plan (PF4995)

Status: plan, 12-16 (row `PF4995`, tier S). Pin: SolidCraft main 22d4cd3e4c (solidcore's
`cad-geom` at that commit). Builds on research 95 (the value-type map, `PF1590`) and its (b)
list (`PF1591`, built). Owner's direction (12-16, SolidCraft handover): "we should do that":
app geometry calls scx's maths, not copies, so that a fix lands once, in scx, and a repin needs
no hand porting in the SolidCraft port.

> **Reframed 12-16 (Brett).** PF4995's target is now kernel-abstract feature crates: feature
> logic that reaches any kernel through small capability traits, like SolidCraft's kernel-api
> but limited to the operations each feature uses (§9). Moving about 138k lines into scx is no
> longer the goal. §1-§7 still hold for the pure maths (main's `cad-geom` and the port's
> copies); the abstract crates build on that maths.

## 1. What there is

Three layers of app geometry, measured on 12-16.

1. **Main's `cad-geom`** (`solidcore/crates/cad-geom` at the pin): 57 modules, 23,553 lines
   with tests. It is SolidCraft's app maths moved into the solidcore tree (main's own
   `crates/math` is now only re-exports of it), plus a few pieces moved out of solidcore
   (`mass`, `ray_frame`, `cage_symmetry`, `eigen`, `forms`). It depends on `cad-values`,
   `cad-mesh`, `solidcore-numerics` (its one `next_up`/`next_down`) and `libm`.
2. **The port's copies.** The SolidCraft port dropped `cad-geom` and carries copies:
   - `crates/math` on fork branch `r988-integ` (e6887c4929): `aabb2`, `chain`, `det`,
     `interval`, `planar`, `plane`, `profile`, `rigid`, `sketch`, `tangent_chain`,
     `unit_vec3`, `vec`, `vector`;
   - the catch-up merge of main 22d4cd3e4c (local to the build machine, not pushed) adds 18
     more to `crates/math`: `affine`, `ellipse_distance`, `path`, `view_orientation`,
     `annotation`, `chord_step`, `circle_points`, `cylinder`, `dimension`, `exact`,
     `loop_corner`, `loop_flatten`, `mass`, `placed_copy`, `placement3`, `plane_geom`,
     `plate_samples`, `torus_view`, and extends `vec`, `vector`, `sketch`, `interval`;
   - private copies in feature crates: `feature-cam/src/rolling_circle.rs`,
     `feature-drawing` (`radial_through`, the sight maths of `view_orientation`),
     `feature-route/src/lean_wall.rs`, `feature-frames/src/plate_layout.rs` (882 lines),
     `feature-forms/src/{mirror_plane,cage_symmetry}.rs`, `feature-weld` run maths
     (`chain::gap_probe`, `chain::stretches`), `feature-plastic/src/emboss.rs` (`cylinder::
     {region_half_width, ring_pad, hull_round_axis}`), `crates/sketch/src/wire_dual.rs`
     (`constraint`'s 3D residuals), `crates/kernel/src/route/affine.rs` (`eased_pose`,
     `turn_between`);
   - `crates/geom/src/simplify.rs` is already scx's: a 32-line wrapper over
     `solidcraft_kernel_services::mesh_levels`, which calls `scx_mesh::levels`.

   The handover's table (`cad-geom-vs-port-copies.txt`) gives the size of each copy's
   difference from main: 29 modules copied, 35 not. The differences are almost all main's
   changes since the port's base (c596e69212, 12-10), which the catch-up hand-ports.
3. **The app-geometry ledger** (`xtask/app-geometry.txt`, SolidCraft's gate on maths in app
   crates): 2,786 sites on the port against 2,686 on main; 420 function keys are the port's own,
   261 of them in `crates/kernel` (the scx adapter), 44 in `crates/math`, 37 in `crates/doc`,
   18 in `crates/geom`, 16 in `crates/engine`. Port decision 61 freezes the count: a round may
   not add a site.

**What the move removes.** Every repin of SolidCraft main that touches `cad-geom` today costs
the port a hand port into its copies (the catch-up of 22d4cd3e4c hand-ported 25 `cad-geom`
fixes). Once a module's maths is scx's, the repin goes through scx's normal repin cycle (the
pin's change is ported into its scx home under the row the repin files), and the port only
bumps scx.

## 2. Rules every slice keeps

1. **scx types, scx idiom.** The homes take scx's value types (research 95 §2): `Point2`/`Vec2`,
   `Point3`/`Vec3` (points and vectors apart), `UnitVec3`, `Frame`, `Extent2d`/`Hull2d` (an
   empty box is `None`, not an inverted box), loose `scx_profile::{Seg2, Loop2, Region2,
   SketchPlane}` for data and checked `scx_planar::{Segment, Loop, Region}` for measures.
   Typed errors per crate in place of `cad_geom::Refused`, NaN results and failing defaults;
   no setters or out-params; no serde and no `Display` on value types (07 §11).
2. **`det` is `scx_num::fmath`** (port decision 19; open decision D42, going ahead with (a)).
   One maths library for the kernel and the app. Last-bit differences from the pin are
   accepted; a SolidCraft test that fails only on them is an exact-value test (decision
   "tests prove geometry", 12-16), unless pinned on purpose.
3. **No solidcore dependencies.** `solidcore-numerics` (`next_up`/`next_down`) is
   `scx_num::interval`'s own; `cad-mesh` is `scx_mesh` / `scx_tess_model`; `cad-values` is
   `scx_num` / `scx_profile`; `libm` is `fmath`. No scx crate gains a dependency outside the
   workspace (`layers.txt` `[external]` stays empty for libraries).
4. **No new crate** (§5 decision 1). Every module has a home in an existing crate:
   - generic maths in a base or low-layer crate, so a non-scx backend can link it (research 95,
     requirement 3);
   - feature maths in its family crate (07 §10 rule 5: "plain-value maths the family owns is
     allowed in its crate").
5. **Parity: the pin's behaviour at 22d4cd3e4c**, with scx's existing route where one is
   already built. research 95 / `PF1591` built exact or enclosed forms of several pin measures
   that the pin samples (B15 bounds, B18 closest point, B19 chord counts, B22 lengths); those
   stay scx's route (more correct first, route-choice rule 12-16). Where the pin samples and
   scx has nothing, the pin's method ports as the Sample arm of a named site with an `Owed`
   tag. The pin's own constants (`CONTAINS_TOL = 1e-3`, `MIN_SPLIT = 1e-9`, `APART_BUDGET`)
   port with a comment naming them.
6. **Ledger.** The `cad_geom::*` keys in `pin_fn_ledger.tsv` were marked `not-needed` ("APP:
   SolidCraft app maths moved into the pin; no solidcore crate imports this module",
   ledger-recent-1, 12-16). `PF4995` reverses that: each slice sets its module's keys to
   `ported`/`replaced` with the scx home as target, so a repin's ledger audit shows a changed
   key as work. Keys not yet sliced stay as they are until their slice.
7. **The SolidCraft side is the SolidCraft session's.** scx builds the home and ports main's
   tests. The port's `crates/math` then becomes what main's `crates/math` already is: a thin
   layer naming another crate's items (§4). Each slice lists its call sites for the session
   (§6, and `107-data/call-sites-main-22d4cd3e4c.tsv`).

## 3. The modules and their homes

Churn is the number of main commits touching the module between the port's base (c596e69212,
12-10) and the pin (22d4cd3e4c, 12-16), and the lines changed. "Sites" is the number of
SolidCraft files on main naming the module (or its re-exported items), from the data file. "95"
marks a module research 95 already mapped item by item, with the `PF1591` items built.

| module | lines | churn | sites | port copy | scx home | today |
|---|---:|---|---:|---|---|---|
| `plane_geom` | 887 | 28 / 792 | 37 | math/plane.rs (r988), plane_geom.rs (catch-up) | `scx_profile::SketchPlane` (data) + `scx_num::frame::Frame` (maps, B9) | 95: `PlaneGeom` mapped; catch-up's new fns (`matches_oriented_face`, `turned`, 12-10..16 sketch-plane work) not |
| `sketch` | 1436 | 16 / 666 | 13 | math/sketch.rs | segment ends/points/tangents/reversal/polyline/hull: `scx_profile`/`scx_planar` (as `profile`); plane maps: `Frame`; line, circle and gap maths (`line_meets_circle`, `loop_ends_onto_line`, `circle_edge_gap*`, `far_edge_from_point`, `closed_arc_circle`...): new `scx_planar::sketch_geom` | not ported (ledger: APP) |
| `affine` | 728 | 10 / 340 | 4 | math/affine.rs | `scx_num::math::Affine`, `transform::Transform`, `frame` | ledger: 10 ported, 16 replaced |
| `loop_corner` | 502 | 8 / 502 | 1 | math/loop_corner.rs | `scx_planar::loop_offset` (moved carriers' corner) | new at pin (#32786) |
| `profile` | 2373 | 8 / 252 | 49 | math/profile.rs | data ops on loose `scx_profile::Seg2`; measures on checked `scx_planar::Segment/Loop/Region`; `Similarity2`/`ArcMap` in `scx_num::motion2` | 95 + B12-B22 built; left: `inradius`, `regions_apart`, `triangulate`, `PreparedRegion2`, `cubic_cleanup_chord`, `boundary_area_and_probes`, `coordinates`/`bezier` checks, far-from-origin areas (#29898) |
| `cylinder` | 241 | 8 / 156 | 3 | math/cylinder.rs; emboss.rs privates | points on a wall: `scx_surface::cylinder`; `region_half_width`, `ring_pad`, `hull_round_axis`: `scx_plastic::emboss` | not ported |
| `drawing_break` | 683+331 | 7 / 449 | 1 | (none: app's crates/geom/drawing_break) | `scx_drawing::view_break` (`BreakMap`, `BrokenView`) | as built (PF5075) |
| `vec_geom` | 611 | 6 / 208 | 101 | math/vec.rs | `scx_num::vector2d`/`vector3d` methods; `polyline_outside_rect`, `reading_way`, `end_directions`, `off_unrolled_chord`: `scx_num::polygon` / `scx_algo::geom::polyline` | 95: mapped, B1-B6 built; catch-up's four new fns not |
| `det` (+`det/atan2`) | 724 | 6 / 235 | 774 | math/det.rs (fmath) | `scx_num::fmath`; add `asinh`, `acosh`, `atanh`, `exp_m1`, `ln_1p`, `log(x, base)` | ledger: 22 replaced, 63 APP; the six functions missing |
| `constraint` | 1048 | 5 / 561 | 4 | sketch/wire_dual.rs | `scx_sketch::{residual, grad, operand}` | row `PF4954` (open) |
| `placement3` | 382 | 4 / 382 | 1 | math/placement3.rs | `scx_dxf::place` (OCS, units, wireframe placement) | ledger: APP |
| `path` | 804 | 4 / 163 | 5 | math/path.rs | `scx_paths::space_path::PathSeg` (the pin's `PathSpan`); `DashPhase`: `scx_drawing::line_family` | `SpaceBezier`/`PathSeg` exist; `PathSpan` sketch-curve span, `carried`, `DashPhase` not |
| `lean_geom` | 150 | 4 / 150 | 1 | feature-route/lean_wall.rs | `scx_paths` (a cable path leaning on walls) | ledger: APP |
| `chain` (+`tangent_chain`) | 257 | 3 / 92 | 3 | math/chain.rs, tangent_chain.rs; weld run maths | `scx_algo::geom::chain` (tangent runs from ends, `stretches`, `gap_probe`) | as built (PF5072): `scx_algo::geom::chain` |
| `chord_step` | 343 | 3 / 343 | 1 | math/chord_step.rs | `scx_paths` (copies along a path by a chord) | ledger: APP |
| `loop_flatten` | 294 | 3 / 294 | 1 | math/loop_flatten.rs | `scx_algo::geom::fit` (plane fit) + new `scx_algo::geom::loop_flatten` | ledger: APP |
| `rolling_circle` | 292 | 3 / 292 | 1 | feature-cam/rolling_circle.rs | `scx_planar::offset` (a closed path's offset and where it crosses itself) | ledger: APP |
| `vector` | 589 | 3 / 288 | 9 | math/vector.rs | `scx_num::vector3d`; `Reach`, `reach_along`, `arc_reach_along`, `box_far_distance`: `scx_num::extent3d` | 95: mapped; catch-up's new fns not |
| `plate_samples` | 208 | 3 / 208 | 1 | math/plate_samples.rs | `scx_frames::end_plate` | as built (PF5076) |
| `emboss_patch` | 175 | 3 / 175 | 0 | (pin kernel only) | `scx_plastic::emboss` | row `PF4953` (open) |
| `ellipse_distance` | 1003 | 3 / 1003 | 2 | math/ellipse_distance.rs | `scx_curve::invert::Ellipse` | row `PF4952` (open) |
| `interval` (+`rounded`, `box3`) | 304+1112+64 | 3 / 354 | 8 | math/interval.rs | `scx_num::interval::Ivl`; ray `Interval`/`ray_bounds`: `scx_num::extent3d::{meets_ray, ray_entry}` | ledger: 43 replaced, 21 ported; main's 183babe244e (rounding near zero) to check |
| `annotation` | 522 | 2 / 522 | 1 | math/annotation.rs | `scx_drawing::{text_frame, dimension}` | as built (PF5075) |
| `forms` | 1032 | 2 / 272 | 3 | (kernel-services) | `scx_curve::nurbs_form`, `scx_surface` | ledger: 33 replaced |
| `circle_points` | 217 | 2 / 217 | 3 | math/circle_points.rs; feature-drawing private | three points: slice S8; radial lines: `scx_drawing::dimension::{radial_through, along, moved_along}` | radial lines as built (PF5075) |
| `placed_copy` | 211 | 2 / 211 | 2 | math/placed_copy.rs | `scx_mesh` (one mesh as another moved) | ledger: APP |
| `simplify` (+`nearest`) | 1041+233 | 2 / 248 | 1 | geom/simplify.rs = scx already | `scx_mesh::levels` | built; main's two fixes since 12-10 to check (S2) |
| `view_orientation` | 160 | 2 / 160 | 2 | math/view_orientation.rs; feature-drawing private | `scx_drawing::sight` | as built (PF5075) |
| `symmetry`, `cage_symmetry` (+`pairing`, `settling`) | 125+176+571+127 | 2 / 125, 1 / 571 | 3+2 | feature-forms private | `scx_forms_model` (the cage is its data) | row `PF4951` (open) |
| `dimension` | 105 | 2 / 105 | 1 | math/dimension.rs | `scx_drawing::dimension`; `screen_distance`, `screen_unit`, `behind` are one expression each | as built (PF5075) |
| `plate_layout` (+tests) | 882+491 | 1 / 882 | 1 | feature-frames/plate_layout.rs | `scx_frames::joint_plate`, `scx_frames::joint_lines` | as built (PF5076) |
| `numbered` | 450 | 1 / 4 | 6 | (kernel's own) | `scx_make::loft::section` | ledger: 2 ported |
| `mass` | 208 | 1 / 67 | 1 | math/mass.rs | `scx_mesh` (closed triangle mesh volume, centre, inertia) | ledger: replaced (`scx_interchange::mesh`, `scx_mass` via a faceted body): give the mesh form one home |
| `polyline` | 91 | 1 / 91 | 0 | (none) | `scx_algo::geom::polyline` | ledger: APP |
| `torus_view` | 124 | 1 / 124 | 2 | math/torus_view.rs | `scx_drawing::torus_view::TorusShape` | as built (PF5075) |
| `extrude`, `frame`, `eigen`, `hash`, `exact`, `endpoint_incidence`, `ray_frame`, `values`, `box2`, `aabb2`, `rigid`, `planar`, `ring`, `bezier` | small | 0-5 | | math/* | scx-num, scx-algo, scx-forms, scx-paths, scx-nurbs | ledger and 95: replaced or ported; check only |
| `blend_groups` | 188 | 1 | 1 (pin kernel) | (none) | `scx_blend` (groups apart, from face boxes) | ledger: replaced/APP |
| `surf` | 366 | 0 | 4 | (kernel-services) | `scx_surface` (a face's surface with its outward side) | ledger: APP |
| `run` | 295 | 0 | 1 | feature-weld | `scx_weld::JointRun`; `joined` in `scx_algo::geom::chain` | as built (PF5072) |
| `arc_fit` | 222 | 0 | 2 | (none) | `scx_paths` (tangent arcs and biarcs as path spans) | ledger: APP |
| `mesh_qualification`, `retained_triangle` | 437+176 | 0 | 3+4 | (gpu crate) | `scx_mesh` | render-pipeline maths (`crates/gpu`); last (S13) |

## 4. How the switch works on the SolidCraft side

- Main's `crates/math` is a list of re-exports of `cad-geom`. The port's `crates/math` becomes
  the same over scx: once a module's home exists, its copy is replaced by re-exports or thin
  forwarders, and the copy's maths is deleted.
- While `solidcraft-values` is still `cad_values` (DC-1), a forwarder converts at its boundary,
  as `crates/geom/src/scx_values.rs` already does: one conversion module, no maths. Once
  `solidcraft-values` takes scx's types (research 95, swap-time work), the forwarders become
  re-exports.
- An extension trait on a `cad_values` type (`Seg2Geom`, `Loop2Geom`, `PlaneGeom`,
  `Vec3Geom`) can't be implemented in scx. Until the value switch it stays a trait in the port,
  each method a forwarder to the scx function.
- **Which scx crates the port may name.** SolidCraft's layer rule ("one seam to the kernel",
  its `docs/layers.md`) lets a crate outside the adapter use only scx's `[base]` crates;
  `xtask/scx-base.txt` lists exceptions and only shrinks. Homes in base crates (`scx_num`,
  `scx_algo`, `scx_curve`, `scx_surface`) are named directly. `scx_profile` and `scx_planar`
  hold most of S1, S3, S7 and S8, so decision 4 (§5) asks for them to join `[base]`. The feature
  homes (`scx_paths`, `scx_mesh`, `scx_drawing`, `scx_frames`, `scx_weld`, `scx_dxf`) depend on
  `scx_brep` and above. They stay behind the seam: the port's forwarder calls
  `solidcraft_kernel`, and the adapter calls scx. This is the family-trait shape of the
  SolidCraft survey (§8).
- The app-geometry gate counts fewer sites as forwarders replace maths. The 261 adapter sites
  in `crates/kernel` are a separate phase (§6, P2).

## 5. Decisions

1. **No new crate.** Options: (a) existing crates, generic maths low and feature maths in its
   family; (b) one new generic crate holding all app maths, as `cad-geom` does.
   - For (b): one crate mirrors one pin crate, so a repin's `cad-geom` diff maps to one place.
   - Against (b): it is a second maths library beside scx-num/scx-planar/scx-algo, the very
     duplication the move removes. Its pieces repeat what those crates do (`Aabb2` vs
     `Extent2d`, `Ivl` twice, `Rigid2` twice), and 07 §10 rule 6 forbids generic crate names.
   - For (a): one implementation per job; the ledger carries the pin-key-to-home map, so a
     repin diff still finds its home.
   - Against (a): about 15 crates take app maths, and a reader has to look the home up.
   - (a) survives. The ledger and §3 give the lookup.
2. **Loose data, checked measures** (research 95's split, kept). Options: (a) data operations on
   loose `scx_profile` types, measures on checked `scx_planar` types after one loose-to-checked
   call; (b) the pin's infallible traits copied onto the loose types.
   - Against (a): an app call that measured bad data and got a number now gets a typed refusal.
   - Against (b): it measures what scx refuses to build, and it gives two measures of one
     segment (loose and checked).
   - (a) survives: 07 §11 rule 2, and it is already built (`PF1591`).
3. **Order by measured churn, not by the row's list.** The row names profile, simplify, sketch,
   path, interval, chain first. Measured since the port's base: `plane_geom` 28 commits,
   `sketch` 16, `affine` 10, `profile` 8, `loop_corner` 8. `simplify` is already scx's (2
   commits to check). So `plane_geom` joins `sketch` in S3; `profile` stays first, because
   `sketch` and `plane_geom` call it.

4. **`scx-profile` and `scx-planar` join scx's `[base]`.** Options:
   - (a) add both to `layers.txt` `[base]`;
   - (b) route every planar call through the adapter (`solidcraft_kernel::planar::...`);
   - (c) list them in the port's `xtask/scx-base.txt`, which may only shrink.
   - For (a): their dependencies are already base. `scx-profile` depends only on `scx-num`, and
     `scx-planar` on `scx-algo`, `scx-curve`, `scx-num`, `scx-nurbs`, `scx-surface` and
     `scx-profile`. They hold plain-value 2D maths, the kind `[base]` exists for, so a non-scx
     backend can link it.
   - Against (a): `[base]` grows by two crates, and every change to them now reaches the app
     directly.
   - For (b): one seam for everything.
   - Against (b): on main, the modules homed in these two crates are called from about 100
     SolidCraft files (`profile` 49, `plane_geom` 37, `sketch` 13, `bezier` 5; boxes are
     `scx_num`). Each call would gain a forwarding layer that holds no logic, the shape
     research 93 lists as pin-shaped.
   - Against (c): it breaks a rule that only shrinks.
   - (a) survives. The first slice that needs it (S1) makes the change to `layers.txt`, and it
     goes to the coordinator for review.

## 6. Slices

Each slice: port main's maths at 22d4cd3e4c into the home in scx idiom, with main's unit tests;
set the module's ledger keys; list the call sites for the SolidCraft session. Sizes are pin
lines to read. They are judgement, not measurement.

| # | slice | homes | pin lines | SolidCraft sites (files, main) |
|---|---|---|---:|---|
| S1 | `profile` leftovers (§3 row) | `scx_planar` (`Loop`/`Region`: `inradius`, `regions_apart`, `triangulate` via `scx_algo::cdt`, prepared containment, `boundary_area_and_probes`); `scx_profile` (`coordinates`/`bezier` checks, `cubic_cleanup_chord`) | ~900 | 49: engine 13, geom 7, doc 6, ui-egui 5, sketch 4, kernel 4, feature-contact 3, feature-plastic 2, feature-drawing 2, other 3 |
| S1 as built (PF5068, 12-19) | `inradius`, `regions_apart`, `triangulate` (the pin's slabs, not cdt) in `scx_planar`; `Seg2::{bezier, check}`, `check_coordinates`, `cubic_cleanup_chord` in `scx_profile`; prepared containment = `Region::classify`; `boundary_area_and_probes` not needed (solidcore adapter only) | research 88 "PF5068 as built" | | |
| S2 | `simplify`: main's 9b76fbdac93 (a triangle that went nowhere never overflows the fan lookup) and ee69ef8a306 (a level that leaves out part of a mesh reports how far) against `scx_mesh::levels`; port what applies | `scx_mesh::levels` | ~250 | 1: ui-egui `mesh_lod.rs` |
| S3 | `sketch` + `plane_geom` | `scx_profile` / `scx_planar` / `Frame`, new `scx_planar::sketch_geom` | ~2,300 | 13 + 37: sketch 6, engine, io `svg.rs`, ui-egui drawing and sketch tools |
| S3 as built (PF5069, 12-22) | `scx_planar::sketch_geom`; `scx_algo::geom::{flat_face, plane_gap, datum::sketch_plane}`; `Seg2::{point, with_start, with_end, hull}`, `Loop2::reach` in `scx_profile`; `Frame::turned` | research 88 "PF5069 as built" | | |
| S4 | `path` + `arc_fit` + `chord_step` + `lean_geom` | `scx_paths::space_path`, `DashPhase` in `scx_drawing` | ~1,500 | 5 + 2 + 1 + 1: engine `drawing_view_lines.rs`, feature-route, kernel-api `sweep.rs` |
| S4 first part as built (PF5070, 12-22): all but `arc_fit` | `scx_paths::{PathSeg::of_sketch, SpaceBezier::flat, runs_square_to, chord_copies, next_station, LeanWall, turn_share, slid_off}`; `scx_drawing::dash_phase` (a module of its own: `line_family` is the hatch) | research 88 "PF5070 as built (first part)" | | |
| S4 second part as built (PF5070, 12-22): `arc_fit` | `scx_paths::{arc_leaving, biarc, corner_setback, fit_arcs}` | research 88 "PF5070 as built (second part)" | | |
| S5 | `interval` (+`rounded`, `box3`): check main's 183babe244e (rounding near zero) against `scx_num::interval`; ray bounds onto `Extent3d` | `scx_num` | ~500 | 8: feature-shaft-spline 7, geom `mesh.rs` |
| S5 as built (PF5071, 12-22) | `scx_num::interval` (near-zero product, `Ivl::square`), `Vec3<Ivl>::norm_squared`, `Extent3d::can_meet_ray` | research 88 "PF5071 as built" | | |
| S6 | `chain` + `tangent_chain` + weld `run` maths | `scx_algo::geom::chain`, `scx_weld::run` | ~550 | 3 + 1: doc `construct.rs`, feature-weld |
| S6 as built (PF5072, 12-22) | `scx_algo::geom::chain` (`tangent_chain_order`, `Chain`, `joined`, `stretch_count`, `gap_probe`), `scx_weld::JointRun` (its own module, `joint_run`: `run` is the bead's) | research 88 "PF5072 as built" | | |
| S7 | the vocabulary: `affine`, `vec_geom`, `vector`, `rigid`, `planar`, `aabb2`/`box2`, `values`, `det` (six functions into fmath) | `scx_num` | ~1,200 | det 774, values 222, aabb2 104, vec_geom 101, rigid 23, box2 19, vector 9, affine 4 |
| S7 as built (PF5073, 12-22) | the six functions in `scx_num::fmath`; `Affine::{turned_about_line, eased_towards}` (`motion3`), `Similarity2::preimage`, `Rigid2::along`, `Extent2d::{centred_within, relative}`, `Extent3d::min_distance_to_point`, `Vec2::length_and_unit`, `Vec3::{any_perp, is_parallel_within, square_or_parallel_to_any}`; `scx_algo::geom::paper_line`. The rest was here under scx names (ledger). Left: `Aabb3::{may_penetrate, inflated_outward}` with PF5754 | `scx_num`, `scx_algo::geom` | ~600 | as S7 |
| S8 | `loop_corner`, `loop_flatten`, `rolling_circle`, `cylinder`, `circle_points` (three points) | `scx_planar`, `scx_algo::geom`, `scx_surface`, `scx_curve` | ~1,300 | 1 + 1 + 1 + 3 + 3 |
| S8 as built (PF5074, 12-22) | `scx_planar::{loop_corner, rolling_circle, circle_points}`; `scx_algo::geom::loop_flatten`; `scx_surface::{wall_point, axis_sense, wedge_about_axis}`; `region_half_width`, `ring_pad` in `scx_plastic::emboss` | research 88 "PF5074 as built" | | |
| S9 | drawing: `drawing_break`, `annotation`, `dimension`, `view_orientation`, `torus_view`, `circle_points` (radial) | `scx_drawing` | ~2,000 | 1-2 each: doc drawing, feature-drawing, engine |
| S9 as built (PF5075, 12-22) | `scx_drawing::{view_break, text_frame, dimension, dimension_snap, sight, torus_view}`: also the pin's newer `dimension_snap` | research 88 "PF5075 as built" | | |
| S10 | frames: `plate_layout`, `plate_samples` | `scx_frames` | ~1,600 | 1 + 1: feature-frames |
| S10 as built (PF5076, 12-22) | `scx_frames::joint_plate` (`plate_outline`, `Plate`, `Strip`), `scx_frames::joint_lines` (`MemberLine`, `joint_point`, `mean_of_meetings`), `scx_frames::end_plate` (`EndPlate::samples`) | research 88 "PF5076 plates as built" | | |
| S11 | `placement3` | `scx_dxf::place` | ~380 | 1: io `dxf3d.rs` |
| S11 as built (PF5077, 12-22) | `scx_dxf::{object_frame, arc_pieces, circle_pieces, bulge_middle, WirePlacement}`; `Arc3::extent` in `scx_planar::wire3d` | research 88 "PF5077 as built" | | |
| S12 | mesh: `mass`, `placed_copy`, `polyline` | `scx_mesh`, `scx_algo::geom::polyline` | ~500 | 1 + 2: geom `mesh.rs`, engine `file.rs`, io `design.rs` |
| S12 as built (PF5078, 12-22) | `scx_mesh::{mesh_mass, is_placed_copy}`; `point_at`, `nearest_part`, `stop_between` in `scx_algo::geom::polyline` | research 88 "PF5078 as built" | | |
| S13 | render: `mesh_qualification`, `retained_triangle` | `scx_mesh` | ~600 | 3 + 4: gpu wavefront |
| S13 as built (PF5079, 12-22) | `scx_mesh::{box_front, FlatCap, triangles_apart, rectangle_clears_box, view_stays_down, stable_winding}` | research 88 "PF5079 as built" | | |
| rows | `constraint` (`PF4954`), `ellipse_distance` (`PF4952`), `emboss_patch` + emboss `cylinder` fns (`PF4953`), `symmetry`/`cage_symmetry` (`PF4951`), `numbered`, `blend_groups`, `surf`, `forms` | as §3 | | already rows or replaced: check, then list sites |
| P2 | the port's own app-geometry sites: 420 keys not on main (adapter `crates/kernel` 261) | scx helpers, grouped by adapter file (`build.rs` 24, `body.rs` 14, `surface_kind.rs` 11, `meshbody.rs` 11, `sew.rs` 10...) | | inventory first, as its own row |
| P2 inventory (PF5080, 12-22) | of the adapter's 439 keys not on main, 238 are the pin's own adapter or kernel functions under the same file name, 61 the pin's newer `cad-geom` modules, 140 the port's own or matched by name only (§6.1) | `107-data/adapter-sites-f040bb59a7.tsv` | | |
| after the slices (issue 525) | none in SolidCraft: `scx_algo::geom::datum_system`, the frame and the free motions of an ordered list of planes, axes and points ("position to A, B, C"), beside `geom::datum` and by its decisions | the module's docs | 0 | none yet: the tolerance studies of issue 526 |
| P2 part 1 as built (PF5080, 12-22) | `buffer`, `junction`, `in_line`, `loop_lines`, `arc_plane` in `scx_planar`, `scx_profile`, `scx_sheetmetal`, `scx_drawing` | research 88 "PF5080 as built" | ~890 | 6: §6.1 |
| after the slices (issue 522) | `placement_chain` of SolidCraft's PR 40178, not on its main yet: `scx_algo::geom::placement_chain` (`Chain`, `Link`, `Measure`, `Range`, `Verdict`), rewritten on `Affine`, `Ivl`, `Trig`, `Budget` and `Stop`, with two measures more (an angle, an axis's offset). `process_spread`, `normal_tail`, `failure_limit` and `correlation` of its PR 40179 stay with the application: statistics without geometry | the module's docs | 1,135 | none yet: the tolerance studies of issue 526 |

Each slice is about one to three builder sessions; S1, S3 and S7 are the largest. S2, S5 and S11
are check-and-port slices.

### 6.1 P2, measured (PF5080, 12-22)

The port's `xtask/app-geometry.txt` at f040bb59a7 against main's at 54472e42f5: 1,915 keys are not on main, 439 of them in
`crates/kernel` (§1 counted 420 and 261 at r988-integ). `107-data/adapter-sites-f040bb59a7.tsv` lists the 439, each matched
to a pin function by name and file name. The match is by name: it was not checked that the bodies agree.

| kind | keys | what it is |
|---|---:|---|
| `pin-adapter` | 218 | the same file and function in SolidCraft's own kernel crates (nearly all `crates/kernel-solidcore`): main's adapter code under another path, not a copy the port added |
| `solidcore` | 20 | a solidcore function of that name and file: the ledger's row says where it went |
| `cad-geom` | 61 | a module `cad-geom` gained since 22d4cd3e4c, or grew: the port's copy waits for its scx home |
| `name-only` | 105 | the name occurs in the pin, in another file |
| `port-only` | 35 | no function of that name in the pin |

The `cad-geom` copies, by module: `strip` 22, `arc_fit` 9 (S4), `cage_profile` 10, `dimension_snap` 5 (S9), `junction` 5,
`affine` 4 (S7), `mesh_radius` 2, `arc_plane`, `buffer`, `in_line`, `raster` 1 each. Left for P2 after part 1: `strip` and
`mesh_radius`, `raster` (`scx_mesh`), `cage_profile` (`scx_forms`).

## 7. Repins after the move

- A repin's `cad-geom` diff is read through the ledger: each changed `cad_geom::module::fn` key
  names its scx home. The repin's PM builder files the port row as for any pin change.
- The port then needs only an scx bump. A module still unsliced is hand-ported as today, until
  its slice lands.
- `xtask/app-geometry.txt` on the port loses each forwarded site as it goes. Decision 61's
  baseline is lowered by the session per round.

## 8. Reconciled with the SolidCraft session's survey (12-16)

The SolidCraft session's sizing survey (SolidCraft port at 65a59fe9c9, scx at 1cde8c92a)
measures all of SolidCraft's app geometry. It finds 18 families, about 165-180k geometry lines,
about 138k that would move to scx (45k scx already has, 93k new) and about 149 interface entry
points. This document covers one of those families: main's `cad-geom` and the port's copies of
it (the survey's family 17, "foundation maths"), plus the `cad-geom` pieces the survey files
under sketch (13), drawing (14), frames (4), routes (11), cams (12) and weld (5).

**Where the counts agree, or where the survey's are used:**
- `cad-geom` churn: the survey's 138 commits on main since c596e69212 match this document's
  count (§5 decision 3 lists the per-file sums).
- The port's maths copies: 48 in its `xtask/maths-copies.txt` (math 12, geom 10, mesh-fit 7,
  doc 5, engine 4, frames 2, ten crates 1 each). §1 lists only the named copies; the slices
  retire all 48, mostly in S7.
- The port's `xtask/app-geometry.txt`: 2,902 lines at 65a59fe9c9, against the 2,786 sites in §1,
  which were counted at the earlier r988-integ. The survey's number is the current one.
- `simplify` is already scx's (`scx_mesh` levels): this is S2.
- Foundation maths needs no family trait, and the app calls scx's crates directly (§4). Where
  that crate is not `[base]`, see the next list.

**Where this document disagrees:**
- "scx-num covers the `det` maths": not quite. `fmath` lacks `asinh`, `acosh`, `atanh`,
  `exp_m1`, `ln_1p` and `log(x, base)`. S7 adds them first.
- "Depend on scx's base crates directly": that covers only `scx_num`, `scx_algo`, `scx_curve`
  and `scx_surface`. The loop, region and segment maths is in `scx_profile` and `scx_planar`,
  which are not `[base]`. Decision 4 (§5) proposes adding them; the feature homes stay behind
  the seam (§4).
- "Foundation maths is cheap: a mechanical swap": true for the vocabulary (S7), not for
  `sketch` and `plane_geom` (S3). The port hand-ported 25 `cad-geom` modules in the 22d4cd3e4c
  catch-up, so its copies differ from main, and each one is diffed against main before it is
  deleted.
- Order: the survey puts gears first and foundation maths "in parallel". This document agrees.
  Gears is not `cad-geom`, so it does not compete with S1-S13. Within foundation maths, the order
  stays by churn (§5 decision 3).

**Beyond this document:** the survey's families 1-16 (gears, threads groove, sheet metal, frames
doc geometry, weld kinds, fabrication, plastic, cell grid, forms, mesh fit, routes, cams,
sketch commands, drawing paper, measure, io) are feature work with their own rows, staffed in
the survey's order. Two items from it are for the coordinator:
- the gear root fillet changes the volume, so it needs a decision before step C;
- `feature-mesh-fit/src/untessellator` is third-party MIT code (copyright Derek Van Allen and
  the Untessellator contributors). MIT is fine for scx. Whoever ports it keeps its licence
  notice beside the code and records where it came from in the row.

## 9. Kernel-abstract feature crates (the reframed target)

Brett's question (12-16): could the features be extracted into kernel-abstract crates? Each
crate would reach any kernel through a defined interface, like SolidCraft's kernel-api, but
constrained to the operations it needs. This section answers that.

The capability sets below are drafts, made from scx's crate dependencies and the survey. They
will be replaced by the SolidCraft session's per-family call matrix (kind, sites, in and out
types, reads of kernel internals) when it lands (§9.7).

### 9.1 What there is to build on

- **SolidCraft main's kernel-api** has 44 traits over one `Backend`, with about 600 methods,
  each family in its own module. Bodies cross it as the record (`solidcore_record::brep::Brep`),
  and the router picks the adapter for each operation. It is one wide seam: a feature crate that
  depends on it sees every operation.
- **scx's feature crates already split two ways:**
  - Pure crates, which need no kernel: `scx-teeth` (6.3k lines, on `scx-algo`, `scx-num`,
    `scx-nurbs`, `scx-planar`), `scx-threads` (on `scx-num`), `scx-sketch` (on `scx-num`,
    `scx-planar`), `scx-drawing` (on `scx-num`, `scx-planar`), and `scx-forms` (on the
    surface crates, no B-rep).
  - Body crates, which compose B-rep operations: `scx-gears`, `scx-frames`, `scx-weld`,
    `scx-plastic`, `scx-fabrication`, `scx-sheetmetal`. They depend on `scx-brep`, `scx-make`,
    `scx-boolean`, `scx-offset`, `scx-check` and `scx-bodyq`.
- A kernel-abstract crate is a body crate whose B-rep dependencies are replaced by capability
  traits. Its pure part is unchanged.

### 9.2 Which families can be kernel-abstract (question 1)

A family can be abstract when its own logic is a plan, computed from plain values, plus a
composition of a few body operations. It cannot be when the logic is itself topology or
surface work: walking faces and edges, intersecting, rounding, offsetting. That work is what a
kernel is.

| # | Family (survey) | Abstract? | Why |
|---|---|---|---|
| 1 | Gears and splines | **yes** | Outlines are pure (`scx-teeth`). Bodies are extrude, revolve, boolean and one face offset (`scx-gears`). |
| 2 | Threads (modelled groove) | yes | The catalogue is pure (`scx-threads`). The groove is a helical sweep plus a boolean. |
| 3 | Sheet metal | **partly** | Develop, fold, bead, perforation and slit plans are pure. Convert to Sheet Metal and the midsurface recognise panels and rolls by walking topology and surface kinds, so they stay kernel-side as one coarse capability each. |
| 4 | Frames | yes | Member paths and trims are plans; bodies are prism or sweep, a boolean and a split. |
| 5 | Weld | yes | Bead sections are plans; bodies are sweeps and booleans. The foot proofs read distances, which is a query. |
| 6 | Fabrication, holes, contact | yes | Dogbone, finger joint and tab-and-slot are plans plus booleans. Hole and machinability readings are queries. |
| 7 | Plastic | **partly** | Lip, groove and dome are composition, but today it holds the scx B-rep directly (38 sites), which has to go first. The wrapped emboss needs a deform (wrap onto a cylinder) capability, which stays kernel-side. |
| 8 | Cell grid and living hinge | yes | Pure 2D lattices, then extrude and boolean. |
| 9 | Forms | **partly** | Cage, subdivision and creases are pure (`scx-forms-model`). Fill, matching and the pipe network build surfaces and sew them, so they are one capability ("body from patches"). |
| 10 | Mesh fit and scan | **partly** | ICP and reconstruction are mesh maths with no B-rep. The untessellator's brep stage needs a "body from fitted surfaces" capability. |
| 11 | Routes | yes | The path is pure; the body is a sweep. |
| 12 | Mechanisms | n/a | No kernel use beyond mass properties (a query). Stays app-side. |
| 13 | Sketch geometry | yes for the maths | The solver and 2D maths are pure. Projection into a sketch is a query (edges of a body seen on a plane). |
| 14 | Drawing | **partly** | Paper and annotation geometry are pure. Hidden-line projection is kernel work; it is one capability ("view lines"). |
| 15 | Measure and inspect | yes | Queries only. |
| 16 | io | no | Parsing is pure, but building bodies from files is a kernel capability (Exchange). |
| 17 | Foundation maths | **no trait** | It is not a kernel client: plain crates (§1-§7), used by every abstract crate. |
| 18 | Surface commands | no | Round, blend, offset and shell are kernel operations themselves. |

So 9 families can be abstract outright. 5 can be partly abstract (sheet metal, plastic,
forms, mesh fit, drawing), with a coarse capability for the deep part. 4 stay where they are
(mechanisms, io, foundation maths, surface commands). The call matrix (§9.7) moved plastic
and mesh fit to "partly".

### 9.3 The interface shape (question 2), from the call matrix

**Input.** The SolidCraft session extracted every non-test kernel call of the 17 families at
SolidCraft 65a59fe9c9: 2,690 (family, crate, operation) rows, with sites, in and out types,
and the path taken (direct, command, or scx). It also proposed a trait for each operation. In
their per-family sets there are 4,257 call sites, which fall into five groups:

| Group | Sites | What it is | In the abstract design |
|---|---:|---|---|
| Kernel capabilities | 2,213 | operations on bodies (390) and queries of bodies (1,823) | capability traits |
| Plain maths routed through the kernel | 1,186 | `affine::*`, `curves::spline_*`, `planar_regions_*`, datum, profile curves, sketch-constraint maths; plus direct `scx_*` base use | **no trait:** depend on scx's pure crates (§1-§7 slices) |
| Kernel-side services | 375 | HLR, projection, hatching, exchange, mesh fit, forms services, develop, thread catalogue, weld beads, display meshes | coarse capabilities, or pure crates where scx's are pure |
| Kernel internals and runtime | 429 | `Body.scx`, `Assembly`, record (BackendAccess); history and `FaceOrigin` (Naming); `is_mesh` (Validity); guards, watches, thread pools (Runtime) | removed: see below |
| Command calls | 54 | `sketch.*`, `solid.extrude/sweep/mirror/cylinder` run as UI commands (gears, pulleys, mesh fit, io) | real construct entries |

So more than a third of today's "kernel use" is maths and services the kernel only forwards.
They leave the interface, which leaves about 2,200 sites. Of those, **body-making operations
are the small part (390). Queries are most of it: topology 520, face geometry 401, measure
381, edge geometry 243, classify 80, distance 70, pick 51, rays 37, other 40.** Features walk
the bodies they make, so the design stands or falls on how queries cross without exposing the
kernel's topology.

**The traits.**

- A base trait names the kernel's types; no feature sees inside them:

  ```rust
  pub trait Kernel {
      type Body;                  // opaque
      type Face: Copy + Eq + Hash; // opaque handles, valid for one body
      type Edge: Copy + Eq + Hash;
      type Cx<'a>;                // budget, stop, settings: the run context
  }
  ```

- **Bodies** (390 sites), seven traits:
  - `Construct`: extrude regions, extrude a profile, revolve, sweep (with twist or helix), box,
    cylinder. The gears, pulleys, mesh fit and io command calls become `Construct` entries.
  - `Combine`: boolean, union all, join apart, stitch.
  - `Place`: transform, mirror, including mirror-and-combine for the double helix.
  - `Split`.
  - `Blend`: round, chamfer, dome.
  - `FaceEdit`: offset faces, offset surface, remove faces, thicken.
  - Each returns `Made<Self>`: the body, plus **roles**, a map from what the feature named
    (profile segment `i`, start cap, end cap, side `j`) to `Self::Face`. Roles replace the
    `Naming` reads (`Body.history`, `FaceOrigin::{Face, Profile, Cap}`, `same`, 56 sites).
- **Queries** (1,823 sites), seven traits, all answering with handles or scx value types:
  - `Topology`: counts (faces, edges, vertices, shells, lumps); `faces()`; `edges_of(face)`;
    `faces_of(edge)`; `ends(edge)`. Today's indexed `View` (`View.ends`, `View.uses`,
    `View.edge_faces`) is replaced by these handle-based reads. The `View` struct itself does
    not cross.
  - `FaceGeometry`: `surface(face) -> scx_surface::Surface` (a `[base]` value, so allowed),
    plane, normal at, area, sense, point-on-face, `same_surface`.
  - `EdgeGeometry`: `curve(edge) -> scx_curve::Curve`, circle, polylines, vertex point,
    common axis.
  - `Measure`: exact bounds, size, tolerance, mass, volume at a level.
  - `Classify`: point in/on/out, meets.
  - `Distance` and `Rays`: closest points; ray hits as (face, parameter).
  - `Pick`: nearest face or edge, faces within a distance, `cylinder_face_at`.
- **Coarse capabilities** (kernel work that a feature cannot be written over):
  - `ViewLines` (HLR, projection into a sketch, hatching);
  - `Exchange`;
  - `Tessellate` (display meshes);
  - `MeshFit`;
  - `SurfaceBuild` (forms fill and matching, untessellator surfaces);
  - `Deform` (wrap, bend);
  - `SheetRecognise` (convert to sheet metal, midsurface).
- **Removed, not abstracted:**
  - `BackendAccess`, 46 sites, 38 of them in plastic: `Body.scx`, `Body::of_brep`,
    `Assembly`, record. A feature that holds the scx B-rep is not abstract. Plastic's 38 sites
    go because scx-plastic already builds lip and emboss: plastic becomes `Construct` and
    `Combine` calls plus a `Deform` for the wrap.
  - `Validity`, 189 sites, 160 of them `Body.is_mesh` (15 families): a feature asks for a solid
    B-rep, and a mesh body is a typed refusal (`NotSolid`) from the capability. No feature
    branches on the kernel's body representation.
  - `Runtime`, 138 sites: cancellation and budgets travel in `K::Cx`. Thread pools
    (`map_on_threads`, local pools) are the app's business, not the kernel's.
- **Value types:** scx's `[base]` types, plus `scx-profile` and `scx-planar` (decision 4). The
  only kernel types that cross are the opaque `Body`, `Face` and `Edge`. Plain types the
  matrix found crossing today (`Spline`, `Plane`, `Aabb3`, `Matrix`, `CylinderFace`, `BoolOp`)
  map to scx values (`NurbsCurve`, `Frame`, `Extent3d`, `Affine`) or to small enums in the
  interface crate.
- **Errors:** one typed enum per capability trait (`ConstructError`, `CombineError`, ...), whose
  variants name the input at fault. A feature's own error wraps those it can meet.

**Where this differs from the matrix's proposed traits:**
1. Affine, Curves, Planar2D, Datum, Values/Maths, ProfileCurves and SketchConstraintMaths are
   not kernel traits. They are scx pure crates, called directly. Weld's 229 `affine::*` sites
   are the largest case.
2. ThreadCatalogue (`scx-threads`, on `scx-num` only) and WeldBeads are not traits either:
   they are pure crates the feature links.
   Developables and FormsServices become pure-crate calls where the scx function is pure, and a
   coarse capability where it builds bodies.
3. Naming is replaced by roles in `Made`. A feature never reads a body's history.
4. Validity's `is_mesh` becomes a refusal from the capability, not a query.
5. Topology is handles and adjacency reads, not the indexed `View`.
6. BackendAccess and Runtime have no trait (above).
7. Display is `Tessellate`, for io, mesh fit and display only. The feature crates don't see it.

### 9.4 Per family: capabilities, what scx has, maths (question 3)

The capability counts are the matrix's minimal sets after the regrouping above: traits/sites,
body traits and query traits together. "Maths" is the sites that move to scx's pure crates.
"Removed" is internals and runtime. The E/N entry points are the survey's.

| Family | Abstract? | Capabilities (traits used, sites) | Coarse | Maths sites | Removed sites | Entry points E / N | Notes |
|---|---|---|---|---:|---:|---|---|
| Gears and splines | yes | 9 traits, 38 sites: Construct, Combine, Place, FaceEdit; Measure, Pick, Face/EdgeGeometry, Topology | none | 26 (Curves 21) | 4 | 13 / 2 | the 20 command calls become Construct (`extrude_profile`, `sweep_twist`) and Place (`mirror` + combine) |
| Threads | yes | 12 traits, 71 sites | none | 4 (+30 catalogue: pure `scx-threads`) | 10 | 0 / 6 | groove = helical sweep plus Combine |
| Sheet metal | partly | 13 traits, 262 sites (Face/EdgeGeometry 101, Topology 57, Measure 57) | SheetRecognise; Develop (10) | 117 (Planar2D 74) | 12 | 8 / 8 | crate part abstract; convert and midsurface coarse |
| Frames | yes | 13 traits, 148 sites (Split 11) | none | 63 | 25 | 6 / 4 | |
| Weld | yes | 15 traits, 393 sites (Construct 61, Combine 47, Face/EdgeGeometry 131, Rays 26, Distance 23) | none (WeldBeads 14: pure) | 338 (Affine 229) | 8 | 5 / 11 | most maths-heavy |
| Fabrication, holes, contact | yes | 15 traits, 321 sites (FaceGeometry 82, Topology 69, Measure 54) | none | 54 | 61 (Runtime 36) | 3 / 9 | query-heavy |
| Plastic | partly | 9 traits, 43 sites | Deform (wrap) | 22 | 65 (BackendAccess 38) | 5 / 0 | remove the B-rep access first |
| Cell grid | yes | 4 traits, 6 sites | none | 3 | 1 | 2 / 3 | thin: more goes through shared doc eval helpers |
| Forms | partly | 10 traits, 197 sites (Topology 90, FaceGeometry 55) | SurfaceBuild (31) | 62 | 31 | 7 / 3 | |
| Mesh fit | partly | 6 traits, 59 sites (Topology 41) | MeshFit, Tessellate (25) | 40 | 26 | 3 / 2 | 6 command calls → Construct; MIT untessellator notice kept |
| Routes | yes | 4 traits, 5 sites | none | 0 | 0 | 1 / 3 | |
| Cams and mechanisms | yes for cams | 8 traits, 92 sites (Measure 28, FaceGeometry 22) | Tessellate (6) | 92 (Vec3 83) | 13 | 0 / 5 | dynamics stays app-side |
| Sketch | yes for maths | 10 traits, 166 sites (Pick 9, EdgeGeometry 41, Measure 40) | ViewLines (projection 23) | 220 (Curves 48, Datum 40, constraint 58) | 51 | 11 / 5 | the most maths |
| Drawing | partly | 11 traits, 194 sites (Topology 82) | ViewLines (HLR, hatching) | 46 | 32 | 6 / 8 | |
| Measure | yes | 8 traits, 89 sites | Tessellate (13) | 7 | 28 | 6 / 0 | queries only |
| io | no | 10 traits, 129 sites | Exchange 96, Tessellate 66 | 33 | 62 | 2 / 2 | 13 command calls → Construct |
| Foundation maths | no trait | none | (forms services 11) | 59 | 0 | | §1-§7 |

**What the abstract crate keeps and what it calls.** Plans and family-only maths (lattices,
bead sections, cam laws, plate layout, the gear rack) live in the family's abstract crate.
Generic maths (vectors, `affine`, loops, regions, splines, datums) comes from scx's pure
crates. Those are the §6 slices: S7 (vocabulary) absorbs most of the 1,186 maths sites,
S1/S3/S8 the planar ones, and S4 the curves.

### 9.5 solidcore beside scx during the swap (question 4)

Yes, for parity, not as a fallback.
- SolidCraft main already has a solidcore adapter for each kernel-api family
  (`crates/kernel/src/backend/<family>.rs`). Implementing a capability trait for solidcore is
  mostly a forwarder onto those, with solidcore's record body as `K::Body`.
- `scx-difftest` may already depend on the pinned solidcore (`layers.txt`). The solidcore
  implementation of the traits can live there, test-only, so no shipped build links solidcore.
- A parity test then runs one abstract feature on both kernels with the same inputs. It
  compares the geometry: volume, area, face counts by role, and a Hausdorff bound. Per "tests
  prove geometry", it does not compare exact numbers.
- Limit: a capability solidcore lacks (scx's exact face offset, for one) has no solidcore
  arm. Those features are compared only where both kernels can run them.

### 9.6 The pilot (question 5)

**Gears and splines.** The matrix confirms it; it is the smallest family that proves the whole
shape.
- The pure half already exists: `scx-teeth` depends on no B-rep crate. Of gears' 26 maths
  sites, 21 are `curves::spline_*` (the flank fit), and `scx-nurbs` covers them.
- The capability set is nine traits over 38 sites:
  - bodies: Construct (revolve, extrude regions, whole-sides variants), Combine (boolean,
    join apart), Place (transform), FaceEdit (offset faces);
  - queries: Measure (exact bounds, tolerance), Pick (`cylinder_face_at`, nearest face),
    Face and Edge geometry, Topology.
- `scx-gears` (1,971 lines) already composes the same kinds: `scx_make::{extrude, revolve}`,
  `scx_boolean`, `scx_offset::offset_faces`, `scx_bodyq::{far_end, grow_block, round_face}`,
  and `scx_check::contract` on exit.
- It has each hard part once, at small size:
  - internals to remove: `Body.history` with `FaceOrigin` (which becomes roles), and
    `round_face`'s walk of `View` with a match on `Surface::Cylinder` (which becomes Topology
    plus FaceGeometry);
  - command builds to replace: 20 sites of `sketch.*` and `solid.extrude/sweep/mirror` (which
    become `Construct::extrude_profile`, `sweep_twist` and `Place::mirror`).
- Value: Brett named it, and the survey counts 6.2k lines retired.

**Cell grid is not the pilot.** Its matrix row is the smallest (4 traits, 6 sites, no
internals), but it is thin because its calls go through shared doc helpers the matrix does not
follow. It also has no roles, no topology walk and no command builds, so it would prove
little.

Risk: the solidcore arm may lack `offset_faces` (exact) and the round-face reading. Those
gear cases are compared on scx only, and the arm covers the rest.

Steps:
1. Write the interface crate with only gears' nine traits and `Kernel`.
2. Implement them for scx in the adapter. Make `scx-gears` generic over them, and move its
   B-rep dependencies into the adapter.
3. Add the solidcore arm in `scx-difftest`, with parity tests comparing gear geometry.
4. The SolidCraft session switches `feature-shaft-spline`, `doc/eval_shaft_spline.rs` and
   `engine/cmd/{gears,pulleys}.rs`, and the command builds go.
5. Measure the pilot (§9.8), then take the next family.

### 9.7 What the matrix changed

- The draft's eleven "abstract" families stand. Plastic moves to "partly": its 38 B-rep
  accesses have to go before it can be abstract.
- Queries, not body operations, are most of the interface (1,823 of 2,213 sites). The
  handle-and-value design of the query traits matters more than the construct list.
- Three families build bodies through UI commands: gears and pulleys, mesh fit, and io board
  import. They need real `Construct` entries whatever else is decided. This fixes the #32782
  bug class.
- A matrix caveat: calls made through shared doc helpers (`eval.rs`, `face_anchor.rs`, ...)
  are not followed, so cell grid and routes look thinner than they are. Before a family is
  built, its shared-helper calls are counted the same way.

### 9.8 Trade-offs and recommendation

- **Generics or `dyn`.**
  - Generics (`K: Extrude + Booleans`): calls are direct and inlined, and the bound documents
    what a feature uses. The cost is one copy of each feature per kernel.
  - `dyn`: one copy, but traits with associated types (`Body`, `Cx`) are awkward as objects,
    and every call is indirect.
  - Recommend generics. A shipped build has one kernel (scx), so there is one copy. Only the
    parity tests build a second.
- **Compile time.** Abstract crates do not depend on `scx-brep` and the body crates, so they
  build in parallel with the kernel. Today a change in `scx-brep` rebuilds every body crate;
  after the split it rebuilds only the adapter. Monomorphisation then moves the feature code's
  compile into whichever crate names the kernel (the adapter, or SolidCraft's kernel crate).
- **Interface churn.** Every capability trait is a contract with two implementations (scx,
  and solidcore while the swap lasts). Changing a method touches both and every feature using
  it.
  - To limit churn, keep traits small and value-typed. Add a capability rather than widen
    one.
  - Once solidcore is retired, the churn cost falls back to one implementation.
- **Loss of scx's proofs.** scx's body crates return `Featured`/`Proved` (a checked body). The
  check becomes a capability (`check`) that the feature calls on exit, which keeps "ops don't
  self-check; the caller pays".
- **Recommendation:**
  - Do it, as a pilot first. Gears and splines: interface crate, generic `scx-gears`, scx
    adapter, solidcore parity arm.
  - Measure what the pilot costs: compile time, lines of glue, and parity findings.
  - Then build the capability list from the matrix, and take families in the survey's order,
    leaving out the four that stay.
  - The `cad-geom` slices S1-S13 keep going alongside, since they are the abstract crates'
    maths.
  - Decision 5, for review: one new interface crate in scx, above `[base]`. Its name follows
    07 §10 rule 6, so no generic name; the coordinator picks it.


### 9.9 As built: the gears pilot, slice 1 (PF5081, 12-17)

Ruling D49 (12-17) replaced decision 5: there is no shared interface crate. Each feature crate
defines its own trait, with only the operations it uses.

- `scx_gears::Kernel` (`crates/scx-gears/src/kernel.rs`) is that trait. Its types are opaque:
  `Body`, `Face`, `Done` (one operation's result), `Edit` (a feature's steps on one part),
  `Featured` (a proved result) and the run context `Cx<'a>`. Its operations are:
  - Construct: `extrude` and `revolve` of a planar region.
  - Combine: `boolean`, and `edit_boolean` inside an edit.
  - Face edits: `edit_offset`.
  - Edit history: `edit`, `rejoin`, `prove_edit`.
  - Prove: `prove_made` and `prove_edit`, the only makers of a `Featured`.
  - Readings of a round face: `box_in`, `tight_box`, `is_empty`, `plane_frames`, `band_faces`
    and `whole_band`.
- Kernel errors keep their own types (`MakeError`, `BooleanError`, `OffsetError`,
  `ContractError`). `classify` gives each one's `ErrorKind` and name. The feature's causes
  are generic over the kernel (`ToothedCause<K>`, `SplineCause<K>`, `FeatureError<K, C>`).
- `gear`, `toothed`, `spline_body` and `shaft_spline` are generic over `K: Kernel`. A caller
  names the kernel, as in `gear::<Scx>(&g, cx)`.
- `scx-gears-scx` implements the trait for scx (`Scx`). It forwards to scx-make, scx-boolean,
  scx-offset, scx-bodyq and scx-check with the arguments and order the feature used before.
  The bodies are bit-identical: 55 proved bodies over the 26 gear and spline tests have the
  same content hash, changes and report as on main.
- scx-gears no longer depends on scx-brep, scx-make, scx-boolean, scx-offset, scx-check or
  scx-surface. Two dependencies are left:
  - `scx-bodyq`: the round-face reading logic (`past_end`, `stands_over`, `beside_clear`,
    `far_end`, `grow_block`) is plain-value logic over probes, but it lives in a kernel
    crate together with its value types (`Extent`, `Near`, `Probe`, `Met`, `End`).
  - `scx-record`: the parameter records. Its framing sits in the same crate as the B-rep
    record.
  Both need a split into a base crate before scx-gears is on base crates alone.
