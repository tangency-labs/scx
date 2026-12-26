# The pin's own STEP test files, read by both

For scx#418, step 4: what the rows of `solidcore-step` in `pin_fn_ledger.tsv` rest on where they
say that the files of the pin's own STEP tests read alike. Measured on 2026-12-24 and 25 by the author of
PR #479, on that branch; not measured again when it landed.

**How.** The pin's tests at c72e97cac7 write their STEP files as they run. Each text they gave to
the pin's parser was kept: 815 files. Both readers read every one at their default options, and
the faces, the edges, the volume and the area of each body were compared. Neither the files nor
the two small programs that did this are in the repository.

| Files | |
|---|---|
| 328 | neither reader builds a body, most of them files made to be refused |
| 436 | both build the same: equal numbers of faces, volumes and areas equal to 1e-6 |
| 15 | both build; the pin's body could not be measured (its healer changes the record first). 13 have equal numbers of faces |
| 8 | both build, and the volume or the area differs |
| 9 | only scx builds a body |
| 19 | only the pin builds one |

Edge counts differ in 110 files, by the seam edges each reader adds of its own.

**Both build, not alike.**

- A face between two poles whose neighbours disagree: scx keeps the wide side, 1812.86 mm³, which
  is right (`docs/12-solidcore-bugs.md`).
- A pocket 0.1 mm deep whose walls the file leaves out: scx builds the four walls, the pin covers
  the gap with the accuracy of its edges.
- Six bodies whose edges are written off their faces on purpose. The volumes agree to 9e-6, the
  areas to 1.3e-3.
- Of the 15: a ball with a lens 3e-6 mm wide cut in two on it. scx leaves the two halves out, being
  narrower than the document's zone, and keeps the ball (`tp_step
  the_rest_of_a_sphere_round_a_lens_is_not_left_out`). A strip narrower than the zone likewise.

A closed surface body is read as a solid by default and as the surface it was written as under
`ClosedModels::Surfaces` (`tests/closed_surfaces.rs`).

**Only the pin builds.**

| Files | What it is | In scx |
|---|---|---|
| 5 | a ball bounded by its seam and a point off its poles | built since PF8777, the point kept as a loop of its own |
| 5 | one corner written as two vertices at one point | stays refused: the file's sharing is the topology, no vertex is joined to another by distance (04, SP2) |
| 7 | the file names no units | refused unless the caller assumes them |
| 1 | a hole that touches its face's outer loop at two vertices | refused as not valid; the pin keeps the body with a note, and its own check fails it |
| 1 | an edge 0.02 mm off its face on a body 15 mm across | refused as past the accuracy such a body carries; the pin builds it with a note |

**What the comparison found.** Before the changes of this step scx refused 21 more of these files:
12 walls between two rims wound alike, 8 closed splines bounded by a point at their pole or by
nothing, and one offset of a trimmed surface with unequal senses. Each has a case in
`crates/scx-step/tests/rims_and_slits.rs`. Case 1 of scx#418, a `LINE` edge of no length between
two vertices at one point, is two more, with its cases in
`crates/scx-step/tests/no_length_edges.rs`.

Read again on 2026-12-25 with main at f61b022f merged in: every file stands in the same row of
both tables. The files are those of the pin at c72e97cac7. The five functions of
`assembly/seams.rs` new at d917cbe37f (balls between rings) stay `unmapped` in the ledger.

It says nothing about files the pin's tests do not have.
