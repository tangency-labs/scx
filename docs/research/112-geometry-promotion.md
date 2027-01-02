# 112. Geometry promotion: the sites, their classes and the `disable_geometry_promotion` flag (PF6194)

Row PF6194 (tier L, Brett 12-21): put every mid-operation recognition of general geometry as
analytic ("geometry promotion") behind one context flag, `Settings::disable_geometry_promotion`
(`scx_brep::op`, read as `cx.promotes()`), off by default so today's behaviour and cost are
unchanged. The case lab sets it on for its NURBS twins (the final operation of a `nurbs=on`
point), so the twins exercise NURBS routes instead of proving their converted faces analytic
again. Removing the recognition outright waits until it is shown not to cost performance;
this audit is the measurement Brett asked for.

## The flag

- One field on the `Settings` every operation already receives through `Cx`; no global, env
  var or thread-local. `Settings::with_geometry_promotion_disabled(bool)`, `Settings::promotes`,
  `Cx::promotes`.
- Flag on: each gated site answers "not analytic". The general route runs, or the operation
  refuses with its existing typed error where it has none. No new fallback, retry or route.
- Flag off: byte-identical. Each gate is one `bool` test ahead of the existing test (not
  timed).
- The lab: `scx-lab` `run::build_all` runs the converted final node under
  `settings.with_geometry_promotion_disabled(true)`, the nodes before it (built analytic) as
  before. The run's `nurbs` JSON carries `"promotion": "disabled"` (scx) or `"on"` (the pin,
  which has no switch); the viewer's NURBS line and switch label say so.

## Classes

- **(a) promotion**: tests whether general (NURBS, procedural or fitted) geometry is really
  analytic (plane, line, circle, cylinder, extrusion, revolution) and takes an analytic route.
  Gated.
- **(b) stored kind**: matches the stored `Surface`/`Curve` kind only. Not gated.
- **(c) construction**: a plane or line computed from data the operation made (its own
  points, a sketch, its own blend); **c\*** a loop-planarity test that answers the same for
  any curve kind. Not gated.
- **(d)** STEP/IGES/DXF import, interchange, HLR, tessellation/display. Not gated.
- **(e)** a plane used only as a separation certificate; the geometry stays NURBS. Not gated.

## Gated so far (slice 1)

| family | site | flag on |
|---|---|---|
| blend flat (BL60, PF835, run-out/run-on flats, crease NotPlane, slab_is_prism) | scx-blend flat.rs `Flats::plane` | a NURBS face is not read as a plane: nothing is flattened; `corner_flats`, `run_out_flats`, `run_on_flats` add nothing, so the first route's refusal stands (setback `NotPlanar`, turn/cliff Unsupported, `GeomError::RunOut`/`RibTrace`, crease `RollWhy::NotPlane`); `run_on` runs on the body as given; `slab_is_prism` false |
| the flat corner of a filling and a cutting chamfer (PF7424) | scx-blend insert.rs `blend_metered` (`mixed::chamfer_pair::on_planes`) | the walls keep their nets and count as curved beside the sharp edge: the corner made unless `MixedChamfers::Flat` is asked, or its refusal, with the warning `FlatChamferCorner { SharpEdgeBends }` on the vertex. Planes take the flat face either way |
| round into wall | scx-blend round_into_wall.rs `wall_of` (`net_is_extrusion`) | a NURBS wall is not a column: carried cone where `carry`, else the `WallFoot::Stop` refusal stands. Note: scx stores the pin's SurfOfExtrusion wall as a NURBS net, so this also turns off the only route for a genuine NURBS extrusion wall (the elliptic boss) |
| boolean result pass (PF4669 `CopyAndAddAnalytics`), over the solids that take part (PF9998) | scx-boolean build.rs `build` -> analytics.rs `add` | result faces keep their nets |
| boolean flat-NURBS merge (PF687) | scx-boolean build.rs `merge` (`Plane::holds(net)`) | the edge between a flat net and the other operand's plane stays; faces stay apart |
| thicken input reading (PF5878) | scx-offset thicken.rs `metered_thicken` (`with_analytics`) | the sheet is thickened as given |
| faces merged across an edge, one on a plane or another analytic surface and one on a net or a procedural surface | scx-stitch merge.rs `merged_on` (`class`), from `merge_faces` | the two are not compared and nothing is reported of them: both stay, and the faces beside them that are of their own class still merge with them. A plane and another analytic surface are not compared either |
| interference's undecided path | scx-boolean interference.rs `interference` -> `decide` -> `shared` -> `intersection_has_material` -> `build` | the caller's `Cx::promotes` reaches the build, so the PF4669 pass is skipped there too (it can spend the budget, fail or replace geometry); the proof mode stays `Proofs::Prove` |
| on-edge strip end reading (PF4669 match) | scx-blend on_edge.rs `cut_strip` (`analytic_reading`, :1575 at 8a3e276fce; match :1700-1709) | no reading: the cuts' Booleans keep the end's net, so the strip's faces are found on the end's own surface (the end-incidence test on the original surface is kept) |
| a flat net, or a flat face between nets, moved past other faces (PF7149; issue #1252) | scx-local motion.rs `swept` and passes.rs `squeezed`, scx-offset join.rs `swept` and direct/pull.rs `on_planes` (`NetsRead`) | the body is made of the reading, and every face that came from a net goes back on that net; where one does not go back the move is refused as before, `MoveRefusal::PassesAsNet` |
| a net the rigid map carries, continued past its ends (PF9549) | scx-local replace.rs `widen` (`recognize`), by `Carry::promotes` from motion.rs `move_faces` | it goes on Ruled, along its rows' end tangents; a kept net beside the change is still read (not gated) |
| the ring route on a ball's rims (PF6508, PF6451) | scx-blend crease/nets.rs `Nets::new` <- crease/rings.rs `meeting`, crease.rs `take` (an arc the plan has no trace of); touching_faces.rs `plan` (`rims_touch`) | a net beside a rim is what it is written as: the ring route does not take the plan, and its ordinary answer or refusal stands (`blend_corner_solve`, `blend_unrolled`, `blend_too_large`, `blend_touching_faces`). Whole rims that touch are not left to it: scx-blend touching_rims.rs `first` takes them from the edges, stored circles beside a net too, and the nets' own normals, and makes their rounds on the nets, meeting in a sharp line proved on both (D97, issue 1086); circles of two radii are refused at the touch (`blend_unrolled`, `RollWhy::TouchUncut`) |
| two faces on one ball, one a net (PF6508) | scx-boolean reading.rs `Readings::one_ball` <- faceface.rs `pairs`; the flag comes in with contact.rs `Sampling::promoting` from `boolean` and `merge` | no shared region is read; the general intersection answers |

The rolled corner's selector (scx-blend corner/saddle.rs `rolled`, row PF6218) is not in this table: since
row PF6609 it recognizes nothing and answers alike with the flag on or off. Only a corner between three stored planes may
keep the one pass; a NURBS side is not read as a plane, and its corner takes the two passes (row PF6656).

The blend past a flat face beside its walls (scx-blend past_opening/past_face.rs, row PF7262) is not in this table either: it reads
heights over a net from its control points and asks no net whether it is a plane, a cylinder or a cone.

The default reaches every site as before. The audit below is not complete: sites in it still
marked (a) and not in this table may promote with the flag on.

## The full table

The tables below are the audit at main 8a3e276fce (12-21), file:line there. "nearest cx" is
the nearest function with a `Cx` (or `Settings`), with hops; "if not analytic" is what the
site does when the test fails, i.e. what flag-on gives once the site is gated.

### scx-blend

Not present: rail.rs affine_reach (none; turn/rail_x.rs only), PF907 (no source mention); plan.rs past_end_face = (b).
Cx reach: plan/geom/trace/turn/leave/closed/corner/runout/join_gap/chain have no Cx; insert.rs passes cx.settings.proofs into plan_* (insert.rs:7376,9957,11519), plan_body(proofs) plan.rs:2824, Run carries proofs. Pub entries w/o cx: carried::carried_faces/plane_face_survives, fill_past_rim::fill_past_rim, plan::plan_under.

| site | class | promotes to | nearest cx | if not analytic |
|---|---|---|---|---|
| flat.rs:76 proved_plane / :113 plane_over (recognize :120) | a | NURBS face -> Plane | none; callers | Ok(None) |
| flat.rs:305 Flats::plane | a | NURBS -> Plane | cx (0) | None |
| flat.rs:468 corner_flats (BL60; line_of :499, Flats::plane :505) <- insert.rs:7820 blend_metered | a | planes+lines -> flatten | cx 0 | corner keeps first refusal (setback NotPlanar / turn/cliff Unsupported); no general route |
| flat.rs:535 run_out_flats <- insert.rs:9850 passes | a | NURBS end walls -> planes | cx 0 | GeomError::RunOut / RibTrace stands |
| flat.rs:578 run_on_flats <- carry_on.rs:1131 | a | planes about edges | cx 0 | run_on on original body (general) |
| flat.rs:603 flatten, :635 kept_lines, :686 edge_stays | a | faces->Plane, edges->Line | cx | reached only after a promotion |
| flat.rs:156 flatness_reaching <- trace.rs:3733 | a, no effect | NURBS->Plane | none | caller treats Plane = Unclassified |
| crease.rs:1369 cut_rounds, :2437 section, :2056 tangent_ring (Flats::plane) | a | end face/support -> Plane | cx 0 | InsertError::Unrolled{NotPlane}; section tries cyl/cone then refuses |
| crease.rs:1778 take (kept_lines) | a | edge->Line | cx | re-traced |
| carry_on.rs:754 slab_is_prism | a/c | cap -> Plane (op's own slab) | cx 0 | false: pin's next slab |
| touching_faces.rs:168 outward (proved_plane) | a | ->Plane | ~3 hops to first :671 | touching construction not used |
| pinched_wall.rs:174 pinched_at | a | ->Plane | ~2 hops insert.rs:4547 | no pinch plan |
| join_gap.rs:999 flat_walls (proved_plane) | a | walls->planes | ~4 hops (plan proofs) | unseen crease, general |
| carried.rs:297 planar (:266,:387,:480) | a | ->Plane | none (pub) | empty / false |
| carried.rs:368 carried_faces (line_within) | a | edge->line | none (pub) | empty |
| stand_in.rs:202 recognised (+ :167 revolved) | a | NURBS->Cyl/Cone/Sphere/Torus | plan_body proofs 1 hop; ~3 to insert | general net round |
| runout.rs:1131 continued (recognize :1159) | a | continued end face->Plane | none | NURBS continuation |
| runout.rs:1096 past_vertex (as_line) | a exact | deg-1 NURBS->Line | none | marched continuation |
| geom.rs:7519 continued_holds (recognize :7543) | a | ->analytic | none | checks against NURBS |
| closed/still.rs:993 recognised | a | ->Cyl/Torus | none | by_curvature (sampled) |
| fill_past_rim.rs:130 analytic_of -> ruling_of :163 | a | ->Plane/Cyl | none (pub) | Unplanned::NotRuled |
| leave/fence.rs:200 flat (Implicit::planar) <- leave.rs:751; :178 plane_of in fence :87/swept :147 | a | support->plane | leave_read; Run has proofs | no fence: crossing undecided |
| leave/fence.rs:118/122, :326 ruling_fence, :398 straight (as_line/line_within) | a | edge->line | same | None |
| leave/fence.rs:355 ruling_normal (extrusion_within :366) | a | ->extrusion | no cx | None |
| round_into_wall.rs:353 net_is_extrusion <- :336 wall_of <- :900 plan | a | ->extrusion column | plan :830 cx (1) | carried cone if carry, else WallFoot::Stop refusal |
| turn.rs:2591 net_extrusion <- :2560 upright <- :2717 section_pair | a | ->extrusion | none | pin's intersector route |
| corner/swept.rs:708 extruded_along <- swept_round :641 <- corner.rs:828 | a | ->extrusion | ~4 hops blend_metered | other corner route/refusal |
| join_gap.rs:415 net_tilt <- :693 at_vertex | a | ruled along normal | none | no gap reading |
| trace.rs:9348 round_of (procedural) | a procedural | ->sphere/cyl/torus | none | curvature test |
| trace.rs:4899 run (as_line) | a exact | spine->Line | none | marched |
| corner.rs:5326 plane_round (as_line) | a exact | ->Line | none | net route |
| insert.rs:11336 off_curved | a inverse | NURBS line = not curved | cx 1 | counts as curved |
| still_line.rs:43 even_line <- insert.rs:3206 | a feeder | rewrites stalled NURBS line deg-1 | 1 hop | no rewrite |
| line_of family with cx 0-2 hops: carry_on:239; crease:817,957,2399; insert:6518,9171,8751,10793,15780,15813; on_edge:229,517,780; own_splits:198; outline:351; split_support:171,266; taken_whole:136,312,412; keep_features:581; flat_corner:139; insert/valley:993; free_cap:1063 | a | edge->line | 0-2 | mostly route not taken; crease RollWhy::NotLine |
| line_of family, no cx: corner:839,1601,1878,4014,4563,5528 (SetbackError::NotLine); plan:1892; trace/rest:83,177,282; overflow:1750 | a | edge->line | plan/corner layer | setback NotLine; others general |
| corner.rs:7481 plane_of | c | | | |
| geom/groups.rs:474 plane_of | b/c | | | |
| carried_down.rs:207, planar_bands.rs:159, turned_back.rs:533, rim_cone.rs:501, plan.rs:5840, runout.rs:1805, join_gap.rs:974, carry_on.rs:515 | b | | | |
| turn.rs:2671 circle_of, corner.rs:2291/7777 plane_through, geom.rs:11121/11165, geom::exact_net | c | | | |
Families: (1) proved_plane/plane_over; (2) flat::line_of ~45 calls; (3) Curve::as_line on deg-1 NURBS; (4) direct recognize (stand_in, runout::continued, geom::continued_holds, closed/still, fill_past_rim); (5) net extrusion/ruling tests (round_into_wall, turn, corner/swept, join_gap net_tilt, fence ruling_normal); (6) fence::flat; (7) procedural readings.

### Outside scx-blend

Classes: a promotion; b stored kind; c construction (c* judgement: loop-planarity tests that answer the same for any curve kind); d import/HLR/tess; e plane used only as a separation certificate (geometry stays NURBS).
Pure geometry crates (scx-surface, scx-curve, scx-ssi, scx-nurbs*) never see Cx.

| site | class | promotes to | nearest cx | if not analytic |
|---|---|---|---|---|
| boolean section.rs:210 plane_of | b | | | Unsupported(Section::Surface) |
| boolean analytics.rs:242 read (recognize_kinds :256, structure :265, circles cone/sphere) via add :62 <- build.rs:1863 (every Boolean result) | a | result NURBS faces -> Plane/Cone/Cyl/Sphere | build() build.rs:346 no cx; staged boolean.rs:417 (1), merge.rs:175/464, split.rs:346; interference.rs:277 (2) | face keeps its net |
| boolean analytics.rs:128 with_analytics (+ same_line :194 edges->Line) | a | as above + Line edges | offset thicken.rs:272 metered_thicken (0) | None, body unchanged |
| boolean reading.rs:991 read (recognized_kinds AllButCone :1006) via Readings::of :119 / intersect :203 | a | NURBS face read as plane/cyl/torus for closed forms | contact.rs:1051/1624, faceface.rs:6819; meet boolean.rs:548 -> staged (3-4) | general intersector / read_as |
| boolean build.rs:2389-2401 merge (Plane::holds(net)) | a | flat NURBS face merged with operand plane | build (2) | edge kept |
| boolean faceface.rs:2328 EdgeArcs::arc_of (as_arc_within) :2116/:2155 | a | NURBS edge as circle | runs_along :2045 (proofs) | paired path |
| boolean faceface.rs:1496/1505/1549/1654/1674 (as_line) | a | edge as line | stage 4 | sampling/paired |
| boolean guard.rs:130,695,856,1304,1794 (as_line) | a | line depth bounds | staged | inf bound -> lying_cap |
| boolean guard.rs:1641 plane_off | b | | | |
| boolean imprint.rs:3316 lens_apart (as_line); :3039 flat | a; b | | imprint | |
| boolean contact.rs:1451 line_within | a | straight edges -> line route | staged | circle/general |
| boolean curve_sweep.rs:548 flat_across :568 | a | planar NURBS profile -> fold_strips | op | extruded (general) |
| boolean tangent_along.rs:397 rim_plane | e | | | |
| boolean foot_along.rs:61 revolved | b | | | |
| ssi analytic/mod.rs:732 -> flat.rs:141 coplanar (Plane::holds :165) | a | bilinear net = plane | none; boolean closed_form -> staged | rest of lens_by |
| ssi analytic/mod.rs:788/795 -> swept.rs:365 cylinder, :383 revolution (net_revolution) | a | net = extrusion/revolution | same | coaxial (general) |
| ssi analytic/section.rs:120 extruded::ruled, :125 swept::plane | a | net = extrusion vs plane | same | general |
| ssi general/rims.rs:912 search (as_line) | a | rim side line | general SSI | NURBS search |
| ssi general/plane.rs | e | | | |
| ssi analytic/turned.rs:49, meridian_apart.rs:63 | b | | | |
| surface recognize.rs:302 recognize_kinds/:234 recognize/:364 candidates | a core | plane/cyl/cone/sphere/torus | F1 callers | Ok(None) |
| surface recognize.rs:544 recognize_revolution | a | procedural rev -> cyl/cone | blend only | |
| surface recognize.rs:175 recognize_written | d | | STEP | |
| surface recognize/shape.rs:144 surface_shape | a | | no non-test callers | |
| surface swept_quadric.rs, spline_circle.rs:42 | d | | STEP/import-sc | |
| surface extend.rs:639 continuation_for (recognize :653) | a | Natural continuation for NURBS proved quadric | offset meets.rs:611, local replace.rs:3195 | requested ContinueAs |
| surface extend/sides.rs:423 generator_is_circle | a | generator circle -> turned like torus | local extend/curved.rs:576 etc | AroundAxis |
| surface extend/sides.rs:370, mirror.rs:447 is_straight | c | | | |
| surface nurbs_hits.rs:258 is_line (SAMPLED) :651/:729 | a | curve = line -> skip coincidence | none | coincidence search |
| surface nurbs_hits/extruded.rs:61/186/471 extrusion_axis | a | net = extrusion | none | general |
| surface intersect/across_axis.rs:125 as_arc_within | a | arc | none | None |
| surface procedural/screwed.rs:382 as_screw | a | net = screw | offset surface.rs:759, round_end.rs:166 | None |
| surface procedural/revolved.rs:478 as_revolution | a | net = revolution | same_revolution.rs:59 | None |
| surface plane.rs:101 Plane::holds | a helper | | build.rs:2398, ssi flat.rs:165 | |
| surface read.rs:89, same.rs:33, datum.rs:84 | b | | | |
| curve curve.rs:198 as_line, :504 Curve2 | a exact | Line | F2 | None |
| curve curve.rs:224 line_within | a tol | line | F3 | None |
| curve as_arc.rs:46/57 | a | arc | F4 | None |
| curve plane_of.rs:104 plane_of | c* | | | |
| curve datum.rs:94 line_of | a | line | no op callers | NotStraight |
| curve datum.rs:135, proximity.rs:906 circle_of | b | | | |
| curve places.rs:496, runs.rs:60 (as_line) | a | line | none | |
| bodyq edge_contacts.rs:165 plane_of | b | | | |
| bodyq recognize/prism.rs:493 quadric | a | plane/cyl for prism reading | prism_section :150 (2), prism_equivalent :726 | Unsupported(Nurbs) refusal |
| bodyq measure.rs:562 flat_over <- face_plane_normal :515 | a | planar face (sketch plane) | none; query API face_sketch_plane :595 | None |
| bodyq face_surface.rs:150/165 | wrapper F1 | | | |
| bodyq seam.rs:145 analytic_of | b | | | |
| local crevice.rs:123 line_of; delete.rs:5971; seams/poles.rs:448 | b | | | |
| local replace/continued.rs:82 continue_planes | a | kept NURBS face at pole -> Plane | Work (replace.rs:2192) from replace_core (cx) | keeps net |
| local delete/mouths.rs:416 cylinder_walls | a | hole wall -> Cylinder | Work from planning delete.rs:738 | not a mouth wall |
| local replace.rs:3195 continuation_for | a | Natural | Work | Ruled |
| local replace.rs:4428,5411 (as_line, writes Line) ; 5359,5739; split.rs:433,891,1187 | a | line | Work | curve route |
| local delete.rs:2904 plane_of | c* | | | LoopNotPlanar |
| local extend.rs:1118-1123,1441 line_within; extend/curved.rs:281 | a | line (written) | op Work | curved |
| local loops.rs:133 pieces_with as_arc | a | circle | crossing/cap | None |
| local blend/nurbs.rs:293 section line_within | a | Linear section | local blend | other |
| local motion.rs:389 | b | | | |
| make sewn.rs:717, loft/leave.rs:349, loft/sheet.rs:268, patch/coons.rs:169 plane_of | c | | | |
| make loft/space.rs:567 met_planes line_within | a | straight section | loft cx | curved |
| make sheet_blend/fillet.rs:482/511/540 shared (as_line, writes Line) | a | | op | NoSharedEdge |
| make sweep_envelope.rs:419 | a | line | | false |
| offset thicken.rs:272 with_analytics | a | see boolean | cx | |
| offset holes.rs:91 wall_of | a | Cylinder | plain_holes (stop) | not hole wall |
| offset round_end.rs:82-84 net_revolution+as_arc; :166 as_screw | a | torus; screw | | None |
| offset round_end.rs:140, extinct.rs:126 plane_of | b | | | |
| offset surface.rs:545 defined -> :720 revolved, :759 screwed | a | revolution/screw offset | proofs passed | fitted (general) |
| offset meets.rs:478,737,611 | a | revolution/screw/Natural | | fit/implicit |
| offset regions.rs:1686 arc_revolution; join.rs:2080; smooth.rs:97/114/319/485/850; coincident.rs:60; stations.rs:1089 | a | line/arc/torus | | NURBS route |
| offset regions.rs:1723 | b | | | |
| paths point_path.rs:690 line_or_arc | a | Line/Arc | rig ops.rs:581 | Bezier |
| paths path_shape.rs:47/86 | c | | | |
| weld foot.rs:350 flat_within_fit (:372) | a | flat support | &Cx (0) at :2428 | not flat |
| weld beads/carry/room/stretch/bead/foot line_within | a F3 | | weld op | curved |
| surfacing law.rs:643 law_up_to_body | a | one-way rulings | op | sampled side test |
| surfacing bridge.rs:1577; planar curve_regions.rs:268 | c* | | | |
| planar segment/general/sketch_projection | c | | | |
| planar arc_conversion.rs:586 | d DXF | | | |
| check cross.rs:1032 read_as (flat_coincident :1210), :1083 on_partner | a | plane/cyl for the check | contract lib.rs:271 | asked as itself |
| check cross/corner.rs:1388 plane_of | c | | | |
| check cross/side.rs:308, band.rs:3323, corner/half_space.rs:135 | e | | | |
| brep draft/curve_join.rs:267/277 as_splines | a | joined NURBS written as Line/Circle | heal.rs:1016 (doc only) | stays NURBS |
| plastic emboss/wrap.rs:109 cylinder_of | b | | | |
| repair rebuild.rs:335 rebuild_analytic | a (op's purpose) | quadric | cx 0 | face kept |
| repair patch.rs:2624 plane_of | c* | | | |
| nurbs-surface extend_exact.rs ~1446 row_turn | c | | | |
| prismatic hole.rs:1182 | b | | | |
| hlr, step, import-sc, tess, dxf, interchange | d | | | |
Not checked: surface gap.rs:1725 NurbsCurve::is_line; rig ops.rs:592/666/676/1230; local delete/extended.rs, delete.rs:1502.
Families: F1 recognize_kinds; F2 Curve::as_line exact; F3 line_within; F4 as_arc; F5 net revolution/screw/extrusion; F6 Plane::holds(net); F7 boolean result pass analytics; F8 standalone near cx (prism quadric, measure flat_over, weld flat_within_fit, check read_as, repair rebuild); F9 sampled is_line.

## Findings

- **No general route under BL60 and the run-out flats.** With `Flats::plane` gated the corner
  and run-out cases that only build by flattening NURBS planes refuse with their first
  route's error (listed above). That is the expected flag-on answer, not a fault of the gate.
- **Exact structural reads (`Curve::as_line` on a degree-1 two-point net, `as_arc`).** These
  undo the lab's conversion of lines and arcs everywhere they are called (about 60 call sites
  across boolean, ssi, surface, local, make, offset, brep). They live in scx-curve, which
  never sees a `Cx`; gating them needs a parameter at each op-level caller. Later slices.
- **Pure geometry crates.** scx-surface `recognize_kinds` (F1), scx-ssi's closed-form pair
  tests (`coplanar`, `swept::cylinder`/`revolution`, `extruded::ruled`) and scx-surface's
  `nurbs_hits` extrusion/`is_line` (the one sampled promotion found) have no context; the
  flag must reach them through the boolean's `meet` (which already carries `Proofs`).
- **scx-repair `rebuild_analytic`** exists to promote; leave it ungated (it is a user's
  explicit request), recorded here.
- **Not found in the source:** `rail.rs affine_reach` (no such function) and the PF907 plan.
