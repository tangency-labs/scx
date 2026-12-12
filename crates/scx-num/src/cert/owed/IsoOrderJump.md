The order-k seam jumps of a G2, G3 or G4 hole patch by the pin's general fill (rows PF1848,
PF3029, PF3322; `scx_repair::patch_loop` with `Continuity::G2`/`G3`/`G4`, `Fill::Iso`; at G2
only `jumps[2]`). `scx_make::iso_fill` holds
each neighbour's height jet to the order asked by its linkage rows and refines its space until
the tangent planes, the points and an unfolded patch meet their tolerances; the orders past
the tangent planes are held as tightly as the finest space allows and are not refused on a
miss, as the pin's `iso_fill` (SolidCraft geometry `crates/geom/src/fill_iso.rs`, `measure` and
`Achieved::jumps`). What they reached, `IsoAchieved::jumps[2..=order]` and `normal_excess`, is
read at the fill's stations along each seam, clear of the loop's corners, and carried on
`scx_repair::Hole::iso`, the pin's `PatchReport`. Nothing between stations is read. Owed: a
certified bound on each seam's order-k jump (k = 2 up to the order asked) of the patch's
height over the face across, over the whole seam (an enclosure of the two height jets along
the edge from the faces' certified partials), so the reported figures bound the seam rather
than sample it. The joins' tangency is proved separately (`Hole::joins`).
