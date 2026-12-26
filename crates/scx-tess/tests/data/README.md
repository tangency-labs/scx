# Bodies the mesher's boundary tests read

Bodies in `scx-record`'s text form, each made by scx from a case of solidcore's public fillet
corpus (`kernel_cases/fillets`, Apache-2.0). `tests/boundary.rs` and `tests/mend.rs` say what is in each.

| File | Case |
|---|---|
| `break_beside_end_vertex.txt` | 12060-chamfer-closed-shoulder-at-tangent-seam |
| `corner_cut_by_both_faces.txt` | chamfer-slot-back-wall-across-a-rounded-groove-0-4 |
| `full_round_rails_share_a_run.txt` | `a_full_round_whose_rails_meet_along_part_of_one_of_them`, p1_rev0_r0.5 (solidcore's own test, not the corpus) |
| `rail_touches_a_straight_edge.txt` | 23835-cylinder-boss-round-touches-floor-round, as built before rails were split where they touch |
| `rail_touches_two_holes.txt` | `a_round_whose_rail_touches_the_holes_is_sound_and_drawn` (`scx-blend`'s `touching_loops`), r 12 (scx's own test, not the corpus) |
| `rails_run_along_each_other.txt` | 1080-fillet-notched-block-top-outline-r7 |
| `rails_touch_at_a_seam.txt` | 23835-two-boss-rounds-touch-at-a-seam |
| `round_folds_across_its_edge.txt` | `the_upright_round_runs_on_until_it_leaves_the_material`, r0.55 (solidcore's own test, not the corpus) |
| `rounds_nearer_than_their_chords.txt` | `a_round_past_an_inside_round_is_refused_as_breaking_through`, r25 (solidcore's own test, not the corpus) |
| `strips_rounds_leave_between.txt` | 477-fillet-cube-corner-rounds-as-wide-as-faces-reduce-fit |
| `wrong_loop_crosses_itself.txt` | report-chamfer-slanted-side-into-upright-corner, a wrong body scx built |
| `wrong_rail_crosses_an_upright.txt` | 851-fillet-arc-and-upright, the wrong body scx built before PF821 |
| `wrong_loops_cross.txt` | cov-chamfer-outer-corner-edge-of-a-shelled-box-with-a-lip, a wrong body scx built |

`rounds_close_to_a_corner.txt` (`tests/poles.rs`) is the two rounds of scx's own
`rounds_that_all_run_to_zero_at_a_vertex_meet_there`, radius 0 to 2 from the
corner. `round_closed_at_its_last_row.txt` and `round_closed_at_both_ends.txt` (the same file)
are one round of the same 10 mm block's top front edge, radius 1 to 0 and the quadratic 0, 1, 0.

`strip_at_a_near_straight_corner.txt` is the concave round of scx's own
`blends_join_at_a_near_straight_corner_only_within_the_vertex_check`, its corner 0.005 degrees
off straight.

`chamfer_on_an_arc_top_edge.txt` and `chamfer_1_on_an_arc_top_edge.txt` (`tests/unmeshed.rs`)
are a plate whose end is an R 21 concave arc meeting the side at a knife edge, 10 mm tall, its
arc's top edge chamfered 0.5 and 1 (`Chamfer::Equal`, chord section): the chamfer's 45 degree
cone runs out to the knife edge's tip. Made with scx's own extrude and blend.

`sheet_turned_over_l.txt`, `sheet_turned_over_flat.txt` and `sheet_turned_over_arc.txt`
(`tests/unmeshed.rs`) are two-face sheets (two lines at a right angle, two in line, a line then
a quarter arc of radius 5) extruded 10 mm with scx's `extrude_sheet`, their first face turned
over with `Draft::turn_over`: the edge between the faces has its two fins running the same way.

`chamfer_0_01_on_an_arc_top_edge.txt` and `chamfer_0_1_on_an_arc_top_edge.txt`
(`tests/unmeshed.rs`) are the same plate's arc top edge chamfered 0.01 and 0.1.
`chamfer_0_01_on_an_arc_top_edge_joined.txt` is the same part built as a plate joined to its
arc corner (a union of extrusions, the arc cut by a disc), its edge chamfered 0.01.

`stepped_boss_turned_30.txt` and `stepped_boss_hole_turned_30.txt` (`tests/unmeshed.rs`) are
SolidCraft's `hole_tangent_inside_a_stepped_boss_cuts_exactly` turned 30 degrees, as scx
builds it: a disc r 20, z 0 to 5, united with a boss r 10 at (10, 0), z 5 to 15, touching the
rim from inside at one point, turned about `z`; and the same cut by a hole r 5 at (15, 0), z 6
to 20 (PF1786).

`lofted_tube_rounded_corners.txt` (`tests/nurbs.rs`) is SolidCraft's
`perf_loft_tube_union_cylinder` tube as scx builds it: a ruled loft through six
rounded-rectangle sections, its rounded corners NURBS faces bent one way (PF1782).

`slab_pinched_on_a_cylinder.txt` (`tests/mend.rs`) is a cylinder of radius 10 cut by the planes
`z = 0.3 x` and `z = 0.5 x + 2.003`, as scx's own `cylinder` and `block` subtract them: 0.003
thick at `x = -10`, so the band's two ellipse edges run closer than their chords sag.

`lofted_fuselage.txt` (`tests/nurbs.rs`, PF2823) is scx-make's loft through fourteen circles
of radius 12 to 150 mm at stations 0 to 2000 mm along z, their centres rising 0 to 84 mm in y:
a drone fuselage, one NURBS wall between two planar caps.

`lofted_fuselage_61.txt` (`tests/nurbs.rs`, PF2851) is scx-make's loft through sixty-one
circles in planes `z = 2000 t` (`t` from 0 to 1 in sixtieths), centred at `y = 84 t²`, of
radius `12 + 138 sin(π min(t, 0.6) / 1.2) (1 - 0.6 max(t - 0.6, 0))`: the same kind of
fuselage, one NURBS wall of sixty-one sections between two planar caps.

`thin_helical_ramp.txt` (`tests/display_plan.rs`) is the screw sweep of
23570-sector-groove-cut-by-screwed-disc-top-wall (`kernel_cases/booleans`, Apache-2.0): a
radius 1 disc square to the axis at radius 10, screwed 0.78 turns at a lead of 0.5. Its two
walls meet at rims about 0.016 mm apart, turning from the axis's direction to radial within a
hundredth of a millimetre: a knife edge far finer than the display chord. Built by scx.

`touching_bevel.txt` and `touching_bevel_narrow.txt` are a cylinder of radius 10 and height 17 cut by
a cone at 45 degrees, a bevel 0.75 and 0.2 wide, moved sideways until its inner rim touches the
cylinder's wall. The narrow one is moved 0.103 of a turn round, its contact off both seams.
