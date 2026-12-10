# 14. What solidcore can do that scx can't yet

A short list by capability, for reading and for choosing what to build next. It covers solidcore
at the pinned commit 08ddd4cd09. The full record, function by function, is
[88-data/pin_fn_ledger.tsv](research/88-data/pin_fn_ledger.tsv), with the reasons in
[88-pin-port-inventory.md](research/88-pin-port-inventory.md).

How far to trust it: the list comes from reading the two sources, not from running each case in
both. The ledger's older rows may say something is missing that has since been built. Sizes are
the number of solidcore functions and lines concerned, where they were counted, and only show
scale. An entry is removed when its capability is merged.

Ledger on 12-03: 9,100 functions ported, 19,161 covered by scx's own code, 1,424 not needed,
642 duplicates, 2,356 partly there, 2,399 missing, 2 not judged.

## Large

| What is missing | Size | Row |
|---|---|---|
| **Forms**: sculpted bodies from a control cage with creases, pipes, junctions, guides and fills. scx has no subdivision body | 276 / 6,909, and 142 / 2,305 in the operations layer | PF858 |
| **Blends**: 3 of the 324 fillet cases solidcore builds in the test corpus are refused, and the general foot blend is not ported | | PF835 to PF837, PF840, PF895 to PF899 and others (research 88, "The fillet cases solidcore builds and scx refuses") |
| **Surface from a curve network**: smooth joins on all four sides, tangent strength, a side that closes to a point, curves with corners | 65 / 2,442 | PF859 |
| **2D Booleans**: which source segment each result segment came from, and regions with ellipse arcs or splines | 64 / 2,261 | PF860 |
| **Moving a face** until walls pass through each other, such as a hole that opens through a cone's side | 10 / 660, plus helpers | PF89 |
| **Shells** with curved corners where four faces meet, and other shell fixes | 36 / 1,236 | PF87 |

## Medium

| What is missing | Size | Row |
|---|---|---|
| Construction planes, axes and points, and a proved point at a fraction of a curve's length | 77 / 1,372 | PF861 |
| Mid-surface of drafted walls and curved joints | 34 / 805 | PF863 |
| Where two weld beads meet at a corner | 12 / 516 | PF530 |
| A flush peg in a bore proved apart | 11 / 446 | PF864 |
| Filling a narrow channel between two near walls of one outline | 16 / 418 | PF874 |
| A block with crossing bores read back from its mesh | 9 / 288 | PF865 |
| Offset of a face past the point where a flat neighbour closes, on a body with curved faces | 7 / 185 | PF875 |
| Bodies accepted uncertified and proved later (needs a design first) | 10 / 123 | PF877 |

## Small

| What is missing | Row |
|---|---|
| Repeated triangles removed before a mesh is reduced | PF867 |
| A screw-swept wall in a saved SolidCraft record | PF876 |
| 3D freehand strokes thinned and erased | PF868 |
| Sweep of a body's existing faces and edges | PF881 |
| Extrude to a face carried past its edges | PF869 |
| Blended toes whose sides lie at two levels | PF882 |
| Bores that are copies of one hole | PF880 |
| A refusal that names the face a moved face no longer meets | PF885 |
| Other small ones | PF871, PF887 |

## Helper crates and app features

These come after the rest: tab-and-slot joints (PF873), Voronoi infill (PF862), frame members
(PF870), scan alignment (PF878), picks near an edge or vertex (PF879), placing components and
sketch images (PF883), machinability (PF884), a weld bead on a flat spline face (PF886) and
weld beads over several joints (PF590).

## Solidcore fixes not yet carried over

Queued fixes to things scx already does are not listed one by one. They are in the ledger under
PF19, PF76, PF78, PF90, PF91, PF92, PF94, PF97, PF112, PF114 and PF121.
