# 01. Architecture

The design of solidcorex: what the crates are, how a body is held, where derived data lives, how
tolerances, errors, settings, determinism and validation work, and the order of work.

This replaces the earlier architecture, which restructured solidcore in place step by step. That plan
broke the 11-26 rule against mirroring solidcore's structure; git keeps it. This version has been
revised after an adversarial review (`research/reviews/review-architecture-v2.md`). Choices the
review changed say "revised after review-architecture-v2".

**Labels.**

- **READ**: read from solidcore at the pin or from solidcorex as it stands.
- **MEASURED**: measured by a research report, which is cited.
- **JUDGED**: a design judgement. Most of this document is JUDGED; the label is given where it
  matters.

**Shape of each choice.** Each significant choice gives:

- the options weighed;
- the one chosen, and why;
- what would make us change it ("Change if").

**Binding inputs.**

- The 11-26 rows of `04-decisions.md`, including the trim-gap rows of section 3.
- Research 51 (body structure), 54 (the tolerance middle path) and 55 (certified trim gaps).
- The rules of `07-conventions.md` and `08-glossary.md`.

Where this document differs from one of them, section 12 says so.

---

## 0. Principles

These come from the owner's rules and from the faults in section 11. Every later section applies them.

1. **A library of mechanisms.** solidcorex gives everything needed to write CAD software, split so a
   user takes only what they need. Conveniences go in helper crates on top, never in the core.
2. **One-way dependencies.** Crates form a strict order, which `cargo xtask layers` checks. Modules
   inside a crate follow an order too, written in the crate's `lib.rs` doc.
3. **Signatures tell the truth.**
   - A read takes `&Brep`.
   - An edit takes a `Draft` or returns a new `Brep`.
   - Nothing writes through a shared reference, except fill-once cells that cannot change an answer.
4. **No ambient state.** There are no statics and no thread-locals. Settings come only from the
   arguments.
5. **Tolerances are data.** There is one resolution per document. Accuracies are recorded on the
   entities that need them. No tolerance is raised silently.
6. **The same answer every time.** The answer does not depend on thread count, call order, cache
   state, a save and load or, in the end, platform. Nor does it depend on where a surface's seam
   lies: an operation handles a seam it meets and never turns it out of the way
   ([conventions §3](07-conventions.md#3-parameter-domains), rule 5).
7. **Typed errors.** Each crate has its own error type, and each failure has a cause an app can match
   on.
8. **Knowledge, not structure.** Algorithms come from solidcore. Layout, caching and interfaces are
   our own. Code is transliterated where solidcore is already idiomatic.

---

## 1. Crate split

### 1.1 The core crates

All crates are Apache-2.0 and named `scx-*`.

There are 31 core crates. The split is research 56 as changed by Re-review 2 of review-56, with the
four edges the measured code needs (04 §1, 11-27; research 56 Appendix C) and a fifth for
interference (research 60 §6). The geometry crates come
first and know nothing of bodies. `scx-brep` is the body data model, `scx-bodyq` the reads over it,
and the check, exchange and operation crates sit above. Couplings measured between solidcore's
operation areas set the order of the operation crates (C3).

The base layer holds shared non-numeric helpers (`scx-base`) and the elementary functions
(`scx-fmath`), neither with a workspace dependency, and layer 0 (`scx-num`) stands on it. The layer
is the longest path from `scx-num`. "Depends on" lists direct dependencies only; `cargo xtask layers` checks them as each crate is ported. "Kernel lines"
is the non-test lines of the pin's kernel crate that research 56's proof assigns to the crate (Appendix C.4, with the four
added edges; MEASURED). A crate that also takes a whole pin crate of 1.3 is larger by it, as the
column says; "—" means the crate takes no kernel code. The figures move as crates are ported.

| Layer | Crate | Holds | Depends on | Kernel lines |
|---:|---|---|---|---:|
| base | `scx-base` | shared non-numeric helpers used across unrelated crates: the five error kinds and source-chain formatter (`error`), the fixed hash and `Rng` (`hash`), disjoint sets of indices or keys (`union_find`). What goes in: (1) no geometry, tolerances or numerics; (2) depends on nothing else in the workspace; (3) needed by several unrelated crates; (4) settled behaviour, documented, with its own thorough tests. **Migration note:** new code imports `scx_base::error::{ErrorKind, chain}` directly; the re-exports in `scx-num` are only for crates not yet switched and will be removed once all crates have moved | std | — |
| base | `scx-fmath` | platform-independent transcendentals, correctly rounded (`fmath`), and the error-free transforms they stand on (`eft`). Moved from `scx-num` (issue 2335). **Migration note:** `scx-num` re-exports both modules until every crate names `scx_fmath` itself | std | — |
| 0 | `scx-num` | vectors, points, frames, rigid and affine transforms, extents (finite by construction) and parameter domains, intervals and Taylor models (with the certified section's intervals and series), pseudo-boxes, placements, units and tolerance newtypes, `Cert` and `Basis`, constants, binomial coefficients as doubles (`binomial`) | base, fmath | 16,992 |
| 1 | `scx-algo` | polynomials and root isolation (with `bernstein_roots`), 1-D and n-D local solvers, Krawczyk, the global solver, the ODE core of the mass integrator, deterministic sorting and grouping, a box tree over `Extent`, point sets, the `Executor` trait | num | 17,515 |
| 1 | `scx-nurbs` | knots, basis, Bézier (with the spans whose points carry error bounds, `bezier_net`), NURBS curves as plain data: evaluation, splitting, degree change, curve fitting and approximation, curve enclosures and deviations, IGES entity 126 | num | 28,669 |
| 1 | `scx-p21` | STEP Part 21 read and write, Part 42 entities as data, units, product structure | num | — (part of `solidcore-step`) |
| 2 | `scx-nurbs-surface` | NURBS surfaces as plain data: evaluation, surface fitting and approximation, match and seam, Gordon and n-sided patches at the NURBS level, surface enclosures and deviations, the `Nurbs` record, IGES entity 128 | nurbs, algo | 19,386 |
| 2 | `scx-curve` | every free curve kind, 2-D and 3-D (analytic, B-spline, the 2-D curves of pcurves), `Curve` and its dispatch, evaluation generic over the scalar, natural parameterisation, `restrict`, transforms, closed-form properties, curve-curve queries and joins, the certificates of a NURBS curve on a circle (`certificate`), length bounds, `Procedural` | nurbs, algo | 63,747 |
| 3 | `scx-surface` | every surface kind: analytic, NURBS, procedural (offset, blend with its section, station and certificate mathematics, sweep); the one blend section generator (chord, circle, Gⁿ orders 2-4 with fullness solved per station, conic) and the blend's exact classes, with the conic's rational quadratic extrusion and revolution beside the circle's (research 61 §7); `AnyCurve` with the curves defined on surfaces and in volumes and the intersection curve with its point refinement on two surfaces; the volume maps and their images; `SurfaceFn` approximation; the geometry queries: point inversion, projection with the tracer, curve-surface intersection, recognition (with exact blends), plane fitting, distance, certified gap bounds | curve, nurbs-surface | 201,369 |
| 3 | `scx-planar` | 2-D regions from loops, their Booleans and offsets, profiles, arc conversion and loop recognition, fill, cell grids, projection of curves into a plane, bounded 2-D intersections for drawings | curve, algo, num | 14,915 |
| 4 | `scx-sketch` | constraint residuals over dual numbers and their solver, sketch arc arithmetic | planar | 363 |
| 4 | `scx-teeth` | spline (and later gear) tooth outlines, their planning and seats. `InvoluteRack::standard` names the ISO 4156-1 30° fillet root basic rack once: pressure angle 30°, addendum 0.5 m, dedendum 0.9 m, tip round 0.4 m, no shift, no thinning (`round_face` is in `scx-bodyq`, not here; the two share `scx_num::seat`) | planar, algo, num, nurbs | 7,512 |
| 4 | `scx-dxf` | DXF read and write of 2-D paths | planar | — |
| 4 | `scx-sheetmetal` | flat pattern and fold of sheet metal parts, from a stated `Sheet` (building one from a body is a later row; research 78 Q8) | planar, algo | 7,358 |
| 4 | `scx-ssi` | surface-surface intersection: marching and the B-spline patch intersector; the plane section of a surface | surface | 18,118 (+ the `ssi` and `solidcore-ssi` crates) |
| 4 | `scx-brep` | the body: `Brep`, `Draft`, regions, shells, faces with two sides, edges, vertices, ids, pcurves, recorded accuracies, recorded gaps, `Document`, `Changes`, `carry`; the cells (face, uv and body boxes, point-in-face boundary trees labelled from the face's own loops) and the `FaceCell` trait; structure checks and the cheap geometric checks of `finish` (2.3); traversal and derived adjacency; `transform` by any regular affine map (2.4). No classification and no surface intersection | surface | 84,299 |
| 5 | `scx-tess` | faceting with chord, angle and edge-length bounds, watertight along edges, and the dense grid mesher for NURBS faces | brep | 1,158 (+ the `solidcore-tess` and `nurbs-grid-mesh` crates) |
| 5 | `scx-record` | the exact stored form of bodies and documents: versioned, keeping ids, with its own binary and text encodings and exact procedural records. Its reader decodes and does not heal | brep | 8,155 (+ `solidcore-record`) |
| 5 | `scx-mass` | mass properties: area, volume, centroid, moments, the signed volume, the volume of a faceted body, face and loop measures, the area of a section sheet | brep | 4,792 |
| 5 | `scx-bodyq` | reads on finished bodies: point, curve and ray classification, ray firing, the sides at a meeting (`sides_along`, `side_at_touch`; the pin's `ShellRayWorld` and `VertexSector` as reads), the tangent-contact witness, the tight face and body boxes (certified, not kept), distance by certified critical points with a stated tie-break and a `unique` flag, contact, ray hits naming the most specific entity, Betti numbers, the sliver and thin-place finder, pick, continuity, tangent chains, face measures, recognition of planar profiles | brep, planar, ssi | 73,693 |
| 6 | `scx-check` | the full validity check: integrity, the body validation, the geometric validity checks that intersect surfaces (with no two faces crossing away from their shared edges), the clearance reports (with two vertices within coincidence), and the outward test (the check, then a signed volume); the result contract (2.3) | bodyq, ssi, mass | 8,653 |
| 6 | `scx-stitch` | sewing sheets along coincident edges and vertices, gap closing, orientation, shell nesting, and `rebase` to a new resolution | bodyq, mass, check | 12,766 |
| 6 | `scx-hlr` | hidden lines, silhouettes, projected outlines and view projection | bodyq, ssi | 10,948 |
| 7 | `scx-boolean` | the cellular merge, union, subtract, intersect (n-ary union and cut over the merge's regions), sections and cuts, imprint in a stated dimension order (with its vertex-sector choice), split by surface or sheet (both sides, either may be empty), trims of sheets by sheets, body-body and face-face intersection, the planar Boolean of two sheets, caller-stated incidences verified, tangent contact settled by stated facts, then closed form, then tracing, the same-body shortcut, interference (apart, touching or overlapping, with the common's volume); face and edge merge are `scx-brep` Draft methods it calls | bodyq, ssi, mass | 47,303 |
| 7 | `scx-step` | the mapping between STEP and bodies: geometry, solids and sheets; product structure into placed instances; export writes the resolution as the context uncertainty, with per-entity accuracies | p21, bodyq, stitch, check | — (`solidcore-step`, `step-export`) |
| 7 | `scx-deform` | global deformation of bodies through the volume maps bend, twist and unbend (no B-spline volume; topology unchanged, the result contract runs outside) | brep, surface | — |
| 8 | `scx-make` | primitives, extrude, revolve, sweep (the solid sweep reads the tool's silhouette), loft with its certificate, skins, Coons and network patches, sheets between sheets, planar prisms, faces from surfaces, the radial sweep, ruled sheets | boolean, stitch, check, planar, hlr, ssi | 34,082 |
| 8 | `scx-repair` | certified repairs, none needing Booleans: the heal of short edges, sliver faces and tolerance defects found by the check; sewing within a gap; hole patches; analytic face rebuild | brep, surface, check, stitch, make | 1,240 |
| 9 | `scx-local` | move (without reblend), replace and delete faces with the gap healed (defeature), fillet removal and identification (one entry; research 78 LO6, widened by research 80 BL19), untrim, extend, dome, face draft | make, mass, boolean, bodyq, ssi, surface, curve, nurbs-surface, brep | 9,374 |
| 9 | `scx-mesh` | mesh to B-rep reconstruction accepted by a distance proof, mesh reduction with a certified deviation on request, faceted bodies, STL (3MF deferred to its own crate; research 78 Q7) | make, boolean, mass, planar, algo, brep | 5,565 |
| 9 | `scx-taper` | tapered extrusion (the face draft is in `scx-local`) | make, planar, ssi, surface | 773 |
| 10 | `scx-blend` | fillet and chamfer on the new fillet system only, the generic rolling-ball construction (constant and variable; chamfer by two distances or by distance and angle, as the chord section): the `Section` enum (chord, circle, G2-G4 with a typed fullness, conic) in the fillet spec; the corner events End, Join, Turn, Ball, Chamfer, Roll-over and Setback, the Setback ending in one N-sided hole fill that records `Unproven` when it cannot certify; the exact round classes with no flag; overflow trimmed at the crease; refusals that name the size; full rounds; law-curve intersection; the shared station, trace, intersector, corner helpers and face insertion. Not ported: the analytic try-chain, the old Linear and Circular section classes, the old 4x3, 3x2, Nx2 and NxN corner classes, the Eiffel tower and secant solvers (about 10,000 to 15,000 lines; research 61 §0.7, §7). (Corrected 11-27: this row said "G2 and conic fillets are deferred (research 60 §6)". G2 is solidcore's new-system Gⁿ section and is ported; the conic is adopted as new work; research 61 §7) | local, repair | 150,425 (about 135,000 to 140,000 ported) |
| 11 | `scx-offset` | offset faces, shell, thicken, thin features, sheet offsets, local operations; a rounded join (face slabs, edge tubes, vertex balls) as a second join mode, never a fallback; reblend carries each blend's recorded section, so a G2 or conic round stays one (research 61 §7; the pin forces a circle); the shell's Boolean route where the rim is not one face gaining one hole | blend, taper, boolean | 36,702 |

The four edges `scx-bodyq` → `scx-ssi`, `scx-check` → `scx-mass`, `scx-local` → `scx-mass` and
`scx-mesh` → `scx-mass` are the ones added to the ruled graph (04 §1, 11-27; research 56 C.2): a
tangent contact refines on two surfaces, the outward test is a signed volume, the material side is
found by integrating faces, and a reconstructed mesh reads the body's exact volume.

A fifth edge, `scx-boolean` → `scx-mass`, was added on 11-27 (research 60 §6, Q3): interference
reports the volume of the common. It makes no cycle and moves no layer, since `scx-mass` is layer 5
and `scx-boolean` layer 7.

A sixth, `scx-stitch` → `scx-check`, was added on 12-24 (row PF6547): a sheet stitched onto a solid
fills the space it closes only where the faces it brings together, those the fill removes among
them, are proved not to cross, by the crossing test the full check runs, so the two cannot
disagree. `scx-check` depends on nothing at or above
`scx-stitch`, so it makes no cycle; `layers.txt` lists it below already.

Step 8's edges were added on 11-29 (research 78 §6.2, coordinator ruling E; each is a capability
that needs it). `scx-local` adds boolean (the merge and select of the heal), bodyq (continuity and
face containment), ssi (the new meets), surface (extension, offset, pcurves), curve, nurbs-surface
(the dome cap) and brep (the Draft). `scx-mesh` adds boolean (the n-ary union of shoulder parts),
planar (prism regions), algo (the box tree) and brep. `scx-taper` adds planar (the exact offset),
ssi (the wall seams) and surface. `scx-sheetmetal` depends on planar and algo only, which puts it
at layer 4. There is no edge between the four, and no cycle. `scx-taper` takes no `scx-local`
edge, because the face draft lives in `scx-local`.

### 1.2 Helper crates

These are not core. The feature families among them (07 §10, research 89) depend on core crates only, never on each other; research 89 lists the planned ports FC1 to FC12.

| Crate | Purpose | Depends on |
|---|---|---|
| `scx-fates` | turns `Changes` (2.6) into the typed record of what became of each face, edge and vertex. It follows names across a chain of operations and stores that history in its own record | brep, record |
| `scx-prismatic` | prismatic features: hole, pocket, extrude-cut, extrude to next, pattern, built from operation calls. It computes no geometry itself | make, boolean, local, planar, check, record |
| `scx-gears` | toothed bodies and shaft splines from `scx-teeth` outlines, and the spline's record | teeth, make, boolean, check, record |
| `scx-plastic` | plastic-part features: emboss (flat and wrapped) and lips | make, boolean, offset, deform, bodyq, check |
| `scx-surfacing` | surfacing features: fair, fill and bridge | make, local, repair, stitch, nurbs-surface, check |
| `scx-paths` | path features: space and point paths, path sweeps, helix, projection onto a face | make, boolean, mesh, bodyq, check |
| `scx-drawing` | drawing features: hatch line families clipped to a region, paper strokes cut around crossings | planar |
| `scx-cellgrid` | **planned** (FC5): cell grids, Voronoi, snapped and lattice cells; today's rectangular grids are in `scx-planar` | planar |
| `scx-cams` | **planned** (FC2): radial lift cams and the exact roller-follower profile | num, planar |
| `scx-threads` | **planned** (FC9): modelled and cosmetic threads | make, boolean, check |
| `scx-frames` | structural frame members, gussets, end trims, tube copes, section corners | make |
| `scx-weld` | weld symbols, and bead bodies laid along joints | blend |
| `scx-fabrication` | fabrication features: dogbone corner relief and finger joints (planned FC1: tab and slot, plate contact, machinability) | boolean, make, bodyq, mass, check |
| `scx-cadir` | the CADIR neutral model read into bodies | brep, stitch |
| `scx-import-sc` | opens designs saved by solidcore: decodes their records and heals on load, as the pin's reader does. `scx-record` reads only its own exact form | stitch, record |
| `scx-qif` | QIF 3.0 (ISO 23952) documents: a part's model and its PMI as features, datums and characteristics, with the caller's persistent identifiers, written and read, and measured results read with the requirement each answers, on scx-step's geometry mapping and division into solids | brep, step; `quick-xml` (§1.6) |
| `scx-testkit` | fixtures built in code, property generators, oracles, determinism harnesses, `assert_kept`; a dev-dependency only | brep, bodyq, check, record |
| `scx-difftest` | differential tests against the pinned solidcore, and a converter between pin records and `Brep`. The only crate that links the pin; never published | everything ported |

**Why this shape (JUDGED).**

- **Geometry without topology.** The crates up to `scx-surface`, `scx-planar` and the crates on it,
  and `scx-ssi` have no idea a body exists. A user who wants curves, surfaces, intersections,
  sketches or planar regions stops there.
  - In solidcore, curves and surfaces carry owner links into topology. `Curve` and `Surface` hold
    `owner: Option<ObjectRef>`, notify identities and a cache slot (READ), so today the two cannot
    be separated.
- **A data model without classification.** `scx-brep` depends on `scx-surface` only. Its edits
  take explicit structure (2.3), so they need no ray firing; the operation that makes a shell
  decides its region with `scx-bodyq` (review-56 E4). A body user does not carry classification
  (`scx-bodyq` is about 74,000 kernel lines), and the body data model takes no surface
  intersection.
- **Reads separate from data.** `scx-bodyq` holds everything that reads a finished body and changes
  nothing. Mass and the full check are their own crates beside and above it.
- **Loading and viewing need no query stack.** `scx-record`, `scx-tess` and `scx-mass` depend only
  on `scx-brep`. Loading, faceting and the mass of saved bodies need the body and geometry, not
  classification. A file written by `scx-record` is exact, so its reader has nothing to heal.
- **Exchange without operations.** `scx-step` depends on `scx-p21`, `scx-bodyq`, `scx-stitch` and
  `scx-check`, not on Booleans, so reading STEP pulls in neither `scx-boolean` nor `scx-make`. This is revised
  after review-architecture-v2 (S3), where the earlier `scx-heal` pulled both. Corrected 12-26: it
  has depended on both since it uses `scx-repair` and `scx-mesh`, and it uses `scx-make` and
  `scx-planar` itself for the solids a file gives by their construction (issue 562), and
  `scx-boolean` for those it gives as a tree of operations (`BOOLEAN_RESULT`). No other body of a
  file is read by a Boolean. The constructors link that code too: a release program that only
  imports grew from 51.2 to 66.4 MB with them, 4.2 MB of it `scx-boolean`.

### 1.3 What maps where: the inventory

This answers review B4. It is revised after review-architecture-v2, and for the crate split of
11-27. The file-level assignment is `research/56-data/assignment.py`; this table is its summary.

The app talks to solidcore only through `solidcore-ops`: one seam, with 84 modules and 485 `pub fn`s
(READ, research 38 and the review). The tables below map every pin crate, every kernel area and
every `solidcore-ops` module to its home. The app switch is planned against them.

The "app features" column names what an app loses until the crate exists. The sizes are line counts
at the pin, tests included (READ).

**Pin crates.**

| Pin crate | Lines | Home | App features that need it |
|---|---:|---|---|
| `solidcore` (the kernel) | 1.16M | split by area, next table | everything |
| `solidcore-ops` | (84 modules) | split by module, table after next; the app then calls scx crates directly | everything |
| `solidcore-record` | 17,840 | `scx-record` (bodies, document); `step/` to `scx-p21`; history records to `scx-fates`; metadata to the app; opening saved solidcore designs, with healing on load, to `scx-import-sc` (1.2) | open, save |
| `solidcore-convert` | 8,603 | not needed: the stored form is the `Brep`'s own. The pin converter lives in `scx-difftest` | none |
| `solidcore-step`, `step-export` | 24,763 + 7,791 | `scx-step`, over `scx-p21` | STEP import and export |
| `solidcore-cadir` | 8,070 | `scx-cadir` (helper) | CADIR import |
| `solidcore-tess`, `nurbs-grid-mesh` | 16,731 + 2,398 | `scx-tess` | display, mesh export |
| `ssi`, `solidcore-ssi` | 11,784 + 2,187 | `scx-ssi` | every Boolean on B-spline faces |
| `goldens` | 445,047 | the cases feed `scx-difftest` and the corpus. The golden files are not carried | none (validation) |
| `diagnostics` | 1,018 | not ported; replaced by the progress and trace sink in `Cx` (6.3) | none |
| `xtask` | | solidcorex's own `xtask` | none |

**Kernel areas** (`solidcore/src`).

| Area | Lines | Home |
|---|---:|---|
| `math`, `limits` | | `scx-num` |
| `geom` | 50,540 | vectors, extents, transforms, intervals, `certified`, `tol`, `expansion`, `pseudo_box`, `axis2_placement` and the zero interval of `nurbs_enclosure` to `scx-num`; solvers, `polynomial`, `global_solver`, `krawczyk`, `hash_table`, `tree`, `point_set` to `scx-algo`; `nurbs_enclosure` to `scx-nurbs-surface`, its Bézier helpers to `scx-nurbs`; `grid`, `plane_height`, `facing_trough`, `axial_section` to `scx-surface`; `paper_gaps` to `scx-planar`; `tools` to `scx-brep`; `attribute` to `carry` and app tables (2.6); `context`, `object`, `a_object`, `check_memo`, `content` not ported (ambient state and object identity, section 11) |
| `nurbs` | 93,661 | NLib curves to `scx-nurbs`, NLib surfaces to `scx-nurbs-surface`; the kernel B-spline curve to `scx-curve` and B-spline surface to `scx-surface`; `gordon`, `n_sided` to `scx-make` (`scx_make::patch`, with `coons`; corrected 11-30, IN7); `certificate` to `scx-surface` (`scx_surface::certificate`, its curve half `scx_curve::certificate`, shared by the loft in `scx-make`, SU7's recognition and RP7; 75 §13.18); `iges` split by entity, 126 to `scx-nurbs` and 128 to `scx-nurbs-surface` |
| `eval` | 22,111 | no counterpart as one unit, because each plain-data kind evaluates itself (7.1): the curve half to `scx-curve`; the surface half (`spline`, `collapse`, `uv`, `surface`, `sphere`, `pole`, `ruling`, `query`) and the intersection curve to `scx-surface`; the `Nurbs` record of `spline` to `scx-nurbs-surface`; `constraint` to `scx-sketch`; `outline` to `scx-hlr`; `pcurve` to `scx-brep`; `hole_stacks` to `scx-bodyq`; `label` to `scx-record` |
| `curve` | 77,316 | `scx-curve`; the curves defined on surfaces or in volumes (`crv_on_surf`, `iso_curve`, `tangent_field`, `geodesic_offset`, `projected_curve`, `crv_in_volume`) and `contact` to `scx-surface`; `conic_projection`, `spline_projection`, `fit_projection` to `scx-planar` |
| `surface` | 177,539 | `scx-surface`, with the volume kinds (`b_spline_volume`, `bend_volume`, `twist_volume`, `unbend_volume`, `srf_in_volume`), `recognise`, `surface_point_solve` and `implicit` (its quadric helpers to `scx-curve`); `face_*`, `mid_sheet`, `mid_joint`, `cylinder_wall`, `side` to `scx-bodyq`; `surface_cache` and `trim_srf_cache` not ported (cells instead) |
| `intersect` | 83,659 | `surface_intersector`, `adv_surface_intersector` to `scx-ssi`; `surface_tracer`, the drop code and curve-surface intersection to `scx-surface`; `point_class`, `curve_class`, `ray_tracer` to `scx-bodyq`; `topology_solver` not ported as a unit (the pin's engine for the Boolean, offsets and shell rays; its work is `scx-ssi`, `scx-boolean` and `scx_bodyq::rays`; corrected 11-30, IN4); `api_intersectors` split (curve-curve to `scx-curve`, surface-surface to `scx-ssi`, the rest to `scx-bodyq`); `surface_silhouette` to `scx-hlr`; `views` (the curve from two views) to `scx_ssi::views` (built 12-02, IN4) |
| `topology` | 152,233 | data, constructor, traverser and `trimming_tools` to `scx-brep`; `integrity`, `brep/validation` to `scx-check`; `ShellRayWorld` and `VertexSector` as reads to `scx-bodyq` (`rays`, `sides_along`, `side_at_touch`); `vertex/corner` (the vertex-against-faces test of `AssertValid`) replaced by `scx-check` gaps and `Draft::finish`; projection of a curve onto a body to `scx_bodyq::project_curve_onto_body` (built 12-02, IN4; the face trim Sampled); the plane section of a surface to `scx-ssi`; `proto_topology`, cutting, body-body and face-face intersection to `scx-boolean`; the edits that classify to the operations that make the structure (2.3); `side_extend` to `scx-local`; `api_projection` to `scx-hlr`; `api_files`, `part_file`, `database_io` to `scx-record`; `brep_cache` not ported (cells); the use records replaced (2.1) |
| `query` | 55,518 | `scx-bodyq`, with the tight boxes; the plain boxes, `LazyBrep` and `poly` to `scx-brep`; `tess` to `scx-tess`; `curve_surface_gap`, `distance_bound`, `deviation`, `seam_bound` to `scx-surface` |
| `mass` | 9,583 | `scx-mass`; `mass/integrator.rs`, the ODE core, to `scx-algo` |
| `boolean` | 33,444 | `scx-boolean`; `operand_tolerances` not ported (no body tolerances) |
| `blend` | 232,788 | `scx-blend`; `fillet_section`'s intervals, series and Taylor models to `scx-num`, and its station, section and certificate to `scx-surface` (they define the blend surface); exact-blend recognition to `scx-surface`; `fillet_removal`, `identify_fillet`, `feature_executive` to `scx-local`; `hcr` to `scx-hlr`; `weld_bead` to `scx-weld` |
| `offset` | 53,744 | `scx-offset`; `draft` (the face draft) to `scx-local`; the Bernstein construction to `scx-algo` |
| `sweep`, `primitive` | 26,328 + 20,712 | `scx-make`; the planar Boolean of the primitive builder to `scx-boolean` |
| `heal` | 23,674 | `stitch` to `scx-stitch`; `gap` to `scx-brep`; `face_props` not ported (the healer's cache, 75 R3; corrected 11-30, IN5); `tolerance_defects` to `scx-repair` |
| `prism` | 19,647 | the planar core (profiles, regions, fill, fit, arc conversion, loop circles and ellipses) to `scx-planar`; extrusion, sheets and placement to `scx-make`; recognition and measure to `scx-bodyq`; members and gussets to `scx-frames` |
| `cell_grid` | 6,998 | `scx-planar` (not yet built, a lattice planner that `find_profiles` does not replace; row IN11) |
| `develop` | 10,457 | `scx-sheetmetal` |
| `hlr` | 13,775 | `scx-hlr` |
| `teeth` | 24,715 | `scx-teeth` |
| `weld_symbol` | 377 | `scx-weld` |
| `mesh_reconstruction`, `mesh_reduce` | 4,562 + 2,738 | `scx-mesh` |
| `kernel` (`fixes`) | 1,900 | not ported: no switches (6.3) |
| `error` | 35,560 | each crate's own error (5) |
| `profile.rs` (profiler) | | not ported; the trace sink (6.3) |

**`solidcore-ops` modules.** Modules that only convert between records and kernel bodies disappear,
because the app holds `Brep`s directly.

| Home | Modules |
|---|---|
| `scx-num` | `affine` |
| `scx-nurbs` | `bspline`, `curve`, `curve_fit`, `curve_knots` |
| `scx-nurbs-surface` | `surface_cvs` (`network`, the Gordon surface, is `scx_make::patch::gordon`) |
| `scx-surface` | `curve_plane`, `curve_gap`, `axial_section`, `facing_trough`, `vertex_meet` |
| `scx-planar` | `profile`, `cell_grid`, `paper_gaps`, `conic_projection`, `spline_projection`, `fit_projection`, the 2-D half of `prism` |
| `scx-sketch` | `constraint`, `sketch_arc` |
| `scx-brep` | `body` (copy, transform, counts), `provenance` and `history` as `Changes` and `carry`, `pcurve` (`point_identity` takes 2-D points: `scx-planar`, not built, row IN9) |
| `scx-mass` | the mass properties of `measure` |
| `scx-bodyq` | the rest of `measure`, `contact`, `continuity`, `pick`, `query`, `tangent`, `face_pair`, `face_surface`, `round_face`, `cap`, `mid_sheet`, `mid_joint`, `cylinder_wall`, `joint_turn`, `hole_stacks`, the recognition half of `prism` |
| `scx-check` | `check`; the result contract of `body` (`finish_proved`, 2.3) |
| `scx-record` | `file`, `blend_definition` (exact blend records), `order` (gone: ids are kept, so a record index is the id) |
| `scx-import-sc` | `label` (a label is the kind `build` makes, its natural ranges checked in `record::validate`) and `record_check` (`validate`, then `build` and `Draft::finish`) |
| `scx-stitch` | `stitch` |
| `scx-repair` | `heal` |
| `scx-boolean` | `boolean` (with the planar-sheet Booleans), `split`, `trim` |
| `scx-make` | `sweep`, `surface` (Coons, Gordon, N-sided and bounded patches: `patch`), `blend_surface`, the extrusion half of `prism` |
| `scx-blend` | `blend` |
| `scx-local` | `untrim`, `extend`, `dome` |
| `scx-offset` | `offset` |
| `scx-sheetmetal` | `develop` |
| `scx-tess` | the faceting calls of `measure` and `hlr` |
| `scx-hlr` | `hlr`, `outline` |
| `scx-mesh` | `mesh`, `faceted` |
| `scx-step` | `step_assembly` |
| `scx-dxf` | `dxf` |
| `scx-prismatic` | `stop` (extrude to next) |
| `scx-gears` | `shaft_spline` |
| `scx-frames` | `frame_member`, `frame_gusset`, `frame_trim`, `tube_cope`, `section_corners` |
| `scx-weld` | `bead` |
| `scx-testkit` | `test_corpus` |
| `Cx` and errors (6.3, 5) | `session` (gone: no session), `cancel` (the `Stop` in `Cx`), `fuel` (the budget in `Settings`), `error` (each crate's error) |

Every module and area is placed. A home split across crates names each part.

When a crate is started, its first task is to confirm its rows against the code and record any
module that moved.

### 1.4 Choosing a subset

A user picks crates, not features. Each row is the closure of its top crates in 1.1.

| A user who wants | Takes exactly |
|---|---|
| a NURBS curve library | num, nurbs |
| NURBS curves and surfaces | num, algo, nurbs, nurbs-surface |
| 2-D and 3-D curves with curve-curve queries (the curves) | num, algo, nurbs, curve |
| a sketcher | the curves, plus planar and sketch |
| DXF exchange of 2-D paths | the curves, plus planar and dxf |
| gear and spline profiles | the curves, plus planar and teeth |
| STEP file structure, product tree and metadata | num, p21 |
| curves and surfaces: evaluated, built, inverted and projected | the curves, plus nurbs-surface and surface |
| surface-surface intersection | the row above, plus ssi |
| a body data model, built in memory | curves and surfaces, plus brep. No SSI |
| loading saved bodies | the body data model, plus record |
| mass properties of saved bodies | loading, plus mass |
| a viewer (load and facet) | loading, plus tess |
| pick, measure and classification of a body | the body data model, plus planar, ssi and bodyq |
| a STEP translator (read, sew, check) | the row above, plus mass, check, stitch, p21 and step, and boolean for the solids a file gives as a tree of operations |
| drawings (hidden lines) | pick and classification, plus hlr. No Boolean |
| a modeller | the translator, plus record, boolean, hlr, make, and the layer-9 to layer-11 crates it needs |
| defeaturing imported parts for analysis | the modeller's base up to make, plus local. No blend |
| an app with history | add `scx-fates` and the feature families it uses (`scx-prismatic`, `scx-gears`, ...) |

No facade crate re-exporting everything is provided at first. A facade is easy to add and easy to get
wrong: it becomes the place where everything depends on everything.

### 1.5 Choices

**C1. Curves and surfaces in one crate or two.** Revised 11-27 (research 56 §3, review-56).

- Options:
  - (a) `scx-curve` below `scx-surface`;
  - (b) one `scx-geom` with `curve`, `pcurve`, `surface`, `procedural` and `volume` modules in a
    checked order;
  - (c) one crate per kind family.
- Evidence: at the pin, surface refers to curve 314 times and curve refers to surface 48 times
  (MEASURED, research 49). The back-references are curve kinds defined on surfaces. Research 56
  resolves every reference from curve code to surface code by a move or by a design change of its
  §9.3 (MEASURED, research 56 §3, §9).
- **Chosen: (a), extended.** `scx-curve` holds the free kinds and `Procedural`. `scx-surface` holds
  the surface kinds, the volume maps, the curves defined on surfaces and in volumes, `AnyCurve` and
  the geometry queries. The old ground for (b), that the curve enum would be split across two
  crates, is answered by making the split explicit as `AnyCurve`.
  - `scx-curve` depends on `scx-nurbs` and `scx-algo`, not on `scx-nurbs-surface`. The pin's
    second evaluator (`eval/`) has no counterpart as one unit: its curve half goes to the curve
    kinds and its surface half to the surface kinds (review-56 E3).
  - The geometry queries are merged into `scx-surface`, because every procedural kind needs point
    inversion for its own contract (review-56 E7). Projection is a module of `scx-surface`, entered
    through its own functions, not through `Surface` methods.
  - The volume maps are merged into `scx-surface` too.
  - The module order inside `scx-surface`, `scx-blend` and `scx-brep` is checked by
    `cargo xtask layers`.
- Change if:
  - `scx-surface`'s build time is the worst in the tier-1 loop. Look first at procedural kinds,
    behind the enum, in a lower crate. That needs a generic, so the trigger must be real; or
  - the port finds composites of on-surface segments, in which case `AnyCurve::Composite` is added.

**C2. `scx-brep` and `scx-bodyq` as two crates.** Revised 11-27 (review-56 E1, E2, E4).

- Options: (a) one crate; (b) the data model in `scx-brep`, and reads over many faces in
  `scx-bodyq`.
- **Chosen: (b).**
- `scx-brep` depends on `scx-surface` only, because its cells (boxes, boundary trees) need
  projection (3.1). It needs no surface intersection: the operations that sat on the pin's body
  classes (the plane section, body and face intersection, projection onto a body) move to
  `scx-ssi`, `scx-boolean` and `scx-bodyq`.
- Classification stays whole in `scx-bodyq`: ray firing, the topology solver, curve
  classification, `ShellRayWorld`, `VertexSector`. `scx-brep`'s edits take explicit structure
  (2.3), so they fire no rays; an operation that makes a shell decides its region with
  `scx-bodyq` (`scx-stitch`, `scx-boolean`, `scx-make`).
  - Face cells label their boundary-tree leaves from the face's own loops (3.2 rule 2). The tight
    face box classifies its extreme points, so it is a `scx-bodyq` read, not a cell.
  - The alternative, moving the point classifier into `scx-brep`, also gives no cycle, but brings
    the ray preparation that trims on read (11.1) into the data model (research 56 C.3).
- Mass leaves `scx-bodyq` as `scx-mass` on `scx-brep`, so the mass of saved bodies takes no
  classification. The full check leaves it as `scx-check`, of which `scx-stitch` takes the faces-crossing test alone.
- Change if:
  - more than a handful of `scx-bodyq` items need private access to `scx-brep`; or
  - the slice shows `scx-surface`'s projection must be finished before `scx-brep` can be tested.
    Then the cells' fill functions move behind the `FaceCell` trait (3.2), implemented in
    `scx-bodyq`.

**C3. Operation crates and their order.** This choice is revised after review-architecture-v2 (S3),
and for the crate split of 11-27.

- Options:
  - (a) one `scx-ops`;
  - (b) a crate per family, never depending on each other;
  - (c) a crate per family, in an order set by the measured couplings, with shared parts moved down.
- Each measured coupling is broken as follows (MEASURED, research 49 and research 56 §10; the
  pieces are READ):

| Coupling | References | Resolution |
|---|---:|---|
| `primitive` to `boolean`, `sweep` to `boolean` | 23, 18 | the uses are the merge and topology intersector (READ); `scx-make` sits above `scx-boolean`. The planar Boolean, a method of the primitive builder at the pin, moves down into `scx-boolean` |
| `primitive` to `sweep` | 36 (12 back) | both in `scx-make` |
| `sweep` to `hlr` | | the boundary of a swept solid is generated by the tool's silhouette, so `scx-make` depends on `scx-hlr` (review-56 E6) |
| `blend` to `boolean` | 29 | `scx-blend` sits above `scx-boolean` |
| `blend` to defeature | 2 | `fillet_executive` uses defeature, which is in `scx-local`, so `scx-blend` depends on `scx-local` |
| `offset` to `blend` | 56 between the areas | 41 are to the certified section of `fillet_section`. It defines the blend surface, so it moves to `scx-num` and `scx-surface`. 9 are to defeature, in `scx-local`. What remains is 25 references in fillet reapplication (`offset_faces.rs`) and offset geometry creation, so `scx-offset` depends on `scx-blend`, stated |
| `offset` to `heal` | 18 | stitching only (READ), so `scx-offset` uses `scx-stitch` |
| `offset` to `boolean` | 15 | `scx-offset` sits above `scx-boolean` |

- **Chosen: (c).** A family shares solvers and data. A crate per operation would duplicate those, and
  one crate would rebuild solidcore's 38 cross-references.
- Change if: a new coupling appears in a port. The shared piece then moves down a layer. Two
  families are never merged.
- The same holds for a helper that two crates need: it moves down as far as it makes sense, and no
  further ([AGENTS.md](../AGENTS.md#shared-helpers)).

### 1.6 Outside crates

Added 12-24 (PF8565, asked for by Brett with decision D140). What the libraries ship uses the
standard library alone, but for `scx-qif`, which writes XML with `quick-xml`. A crate from outside the workspace comes in only by review, for the
libraries that need it, and `cargo xtask layers` (part of `cargo xtask lint`) holds every use to
what was reviewed:

- **`[external]` in `layers.txt`** has one line for each reviewed use: the crate, its version
  requirement (`1.2` or `=1.2.3`), the dependency kind (normal, dev or build), its features, and the libraries that may
  use it. Another library, kind, version, feature or source than crates.io is refused, also when it
  is renamed, inherited from the workspace or for one platform only.
- **`[external-locked]`** names every outside crate, at its version in `Cargo.lock`, that the
  libraries' normal and build dependencies pull in, direct or indirect. An update of one is an edit
  of this list, so it is reviewed too. The check refuses a lock
  file whose dependency graph it cannot read unambiguously.
- **A library that names no outside crate reaches none.** It may not depend on a library that
  brings one. So `scx-step` stays free of what a format crate beside it uses.
- **Nothing is listed ahead of its first use.** A line that nothing uses is an error. `[base]` crates
  never use an outside crate, whatever the list says.

The review covers this workspace: the features its libraries ask for, and the versions its own lock
file resolves to. An application that links the libraries has its own lock file, and can turn on
more features of the same crates; nothing here binds it.

The benchmark, difftest, tool and lab crates keep their own lists by role. They ship with nothing,
so what those crates pull in is not listed. The fuzz targets (`scx-fuzz`) have no list: they use the
libraries alone.

The change that adds a line answers these in its description, for the crate and for each crate it
pulls in:

1. **Need.** Which library needs it, for what, and what writing it ourselves would take.
2. **Licence.** MIT, Apache-2.0 or compatible, nothing copyleft (06), and which notices we then owe.
3. **Unsafe code.** Whether it has any, where, and what checks it (Miri, fuzzing, wide use). Our own
   crates stay free of it.
4. **Build script and macros.** Whether it runs code at build time, and what that code does. A C
   compiler or a system library is a reason to refuse.
5. **Network and files.** That it opens no connection, and reads no file or environment variable we
   did not hand it.
6. **wasm.** That it builds and gives the same results for wasm32.
7. **Indirect crates.** What it pulls in with the features we choose, and the fewest features that do.
8. **Advisories.** Open entries in the RustSec database, and the first version without them.
9. **Maintenance.** Who maintains it, its last release, and what we do if that stops.
10. **Hostile input.** For a reader: which limits on size, depth and expansion it has, and which we set.

---

## 2. Body model

### 2.1 Entities

This section is revised after review-architecture-v2 (B1, S11, K5).

| Entity | Holds | Stored in |
|---|---|---|
| `Region` | a volume: `RegionId(0)` is the infinite region outside everything; others are solid or void, with a `solid: bool` | region table |
| `Shell` | a connected set of face sides bounding one region, plus its wire edges and lone vertices; the region it bounds | shell table |
| `Face` | surface, `sides: [ShellId; 2]` (front, back, front taken about the natural normal), loops of `EdgeUse`s, cells | `Arc<FaceRecord>` per face |
| `EdgeUse` | the edge, sense, pcurve (a 2-D curve and interval on the face's surface; a uv point for a lone vertex), the pcurve's recorded bound | inside its face's loop |
| `Edge` | **geometry part:** curve and interval (none for an edge collapsed to a point), end vertices, recorded accuracy. **Adjacency part:** the face sides around it in radial order | edge table, two parts |
| `Vertex` | point, recorded accuracy | vertex table |

Each face has two sides, and each side names the shell, and so the region, on it:

- A solid's boundary face has its outer side in `RegionId(0)` or a void, and its inner side in the
  solid.
- A face between two solid regions has a region on each side, which the cellular merge needs.
- A sheet or lamina face has both sides in the same region.

The pin's Boolean labels regions in one cellular body and then keeps or deletes them
(`boolean/merge/p4.rs:1-58`, READ). That works here unchanged. A face's two sides cost 8 bytes.

**Special cases** (from review K5):

- **A seam edge** appears twice in one face's loop. Its adjacency lists the face twice, told apart by
  sense, and the mate is in the same face.
- **An operation handles the seam where it lies.** A blend or a Boolean whose cut meets a seam deals
  with the crossing; it never turns the seam out of the way. The seam is no part of the shape, so the
  answer may not depend on it.
- **A wire edge** has no face sides. It belongs to its shell's wire list.
- **A lone vertex inside a face** (a cone apex, an imprinted point) is a loop of one `EdgeUse` on an
  edge collapsed to that vertex.
- **A collapsed edge** has no curve and is valid. A non-collapsed edge without a curve can exist
  only in a draft: at `finish` it is a `Defect`, since only our own operations build drafts that
  way, and a caller's input without one is refused before `finish` (research 63 D8, review-63 M1).

**Pcurves** (research 63 D10, review-63 H3): exact where a closed form exists. Otherwise the
writer fits them eagerly before `finish`, to the body's claimed accuracy (never raised in advance),
accepting within edge accuracy + face accuracy + the existing gap, and records an accuracy only
when worse than the resolution. Every pcurve keeps the pole and seam rules: no jump across a
period, no dog-leg at a pole, a pole is a vertex. The fitter comes in step 5 (10.2); until then a
writer that needs one returns `Unsupported`.

**C4. The layout of use records.** This choice is revised after review-architecture-v2 (B1, S11).

- It answers the 04 open question: "The layout of the use records ... and where gap data lives".
- Evidence: at the pin, use records are 71-80% of a body's bytes (MEASURED, research 51). The cause is
  four uses per manifold edge, gap caches stored inline, and trims (research 51 section 1).
- Options:
  - (a) radial edge, as at the pin;
  - (b) half-edges with twin, next and previous pointers;
  - (c) loop lists inside the face record, two face sides, and the radial order stored on the edge.
- **Chosen: (c).**
  - There is one use per face per pass of the edge, so a manifold edge has two uses.
  - No pointers span records.
  - The radial order is stored in the edge's adjacency part, so the merge can walk it while the body
    is a `Draft`, before any cell exists.
- Gap data:
  - pcurve to surface and curve: on the `EdgeUse`;
  - an edge's own accuracy: on the edge's geometry part;
  - a vertex's accuracy: on the vertex.
  - Each is an `Option` (B2, section 4). On a use, `None` means the pcurve's form is exact on the
    surface, up to rounding. Any other form carries a bound on its distance over the whole use, even
    when that is inside the resolution: the volume integral closes a face onto its edges only where
    a bound says there is a gap, so an unrecorded step is a wrong volume (PF800). The exact writer,
    the fitter and the taker of a pcurve made elsewhere (`Given`) all keep this, and refuse a gap
    they can't prove within the edge's reach (`PcurveWriteError::PastReach`).
    **An edge is closed on all its uses or on none:** once one use has a bound, the integral closes
    every use onto the edge, at the largest bound on it. An exact use's strip is zero to rounding.
    Closing one side only would leak more than closing neither.
    A face's area is closed onto its edges the same way (PF7143).
    **Not yet true of every writer** (PF818): callers of `EdgeUse::new` that pass no bound may leave
    a form up to the resolution off (`scx-make`'s screw does where a wall runs up the axis, at the same
    parameter: research 118). So a reader must not take
    `None` as proof that a form is exact: one that needs the gap reads `None` as "within the
    resolution", as the checkers do. Two readers do take it as exact: the volume and area integrals, for an
    edge with no bound on any use and no accuracy of its own (either has the faces closed onto the
    edge's curve), so bodies from those writers keep their leak there, and
    `scx-bodyq`'s distance between coaxial profiles (`face_reach`), which can be off by the
    resolution. Both hold once PF818 lands.
  - On an edge or a vertex, `None` means "within the resolution stamped on the body".
    A record inside the resolution on an edge says no more than that to a reader choosing a route
    (`Recorded::beyond`), but it is the length the volume integral closes the edge's faces by, so an
    edit that carries the edge keeps it at any size (PF8011).
  - A record inside the resolution never tightens a check: a reach is the larger of the two.
- Mate uses are found by scanning the other face's loops. These hold 4 to 20 uses on typical faces
  and about 130 on the largest measured (review K4).
- Change if: the mate scan shows in the top five costs of a Boolean or blend. A body-level use index
  then becomes a body cell rebuilt at `finish` (3.1). Stored pointers are never added.

### 2.2 Ids

- `RegionId`, `ShellId`, `FaceId`, `EdgeId` and `VertexId` are typed `u32` newtypes.
- They are dense within one body's line of descent and never reused: an edit that adds a face takes
  the next number. Deleted slots stay as `None`.
- **The stored form keeps ids as they are.** Runs of deleted slots are written as counts. This is
  revised after review-architecture-v2 (S6).
  - Face order alone moves mass in 173 of 474 bodies (MEASURED, research 39). Id-ordered sums,
    id-keyed draws and lowest-index errors would change across a save and load if saving renumbered.
  - Compaction is an explicit operation, `Brep::compact(&self) -> (Brep, IdMap)`, never a side
    effect.
- **There is no `BodyId`.** A body is a value, and the app names its bodies however it likes.
- Ids are not names. An id says which entity in this body; names across edits come from `Changes`
  and `scx-fates`.

### 2.3 Finished and editable bodies

```rust
pub struct Brep { /* Arc'd tables; resolution stamp; Send + Sync; Clone bumps refcounts */ }
pub struct Draft { /* the same tables, written copy-on-write; the change events */ }

impl Brep {
    pub fn edit(&self) -> Draft;              // shares everything
    pub fn into_draft(self) -> Draft;         // writes in place where uniquely owned
    pub fn face(&self, f: FaceId) -> Option<Face<'_>>;   // a borrowed view, never a copy
    pub fn resolution(&self) -> Resolution;   // the stamp (4.3)
    pub fn shed_cells(&mut self);             // 3.4
}
impl Draft {
    pub fn finish(self, doc: &Document) -> Result<(Brep, Changes), Box<Unfinished>>;
}
pub struct Unfinished { pub draft: Draft, pub cause: FinishCause }
pub enum FinishCause { Structure(StructureCause), Geometry(GeometryCause) }
```

- A `Brep` cannot change.
- `finish` does four things:
  - checks the structure of what the draft touched: loops closed, uses consistent, sides and
    regions consistent, radial orders complete, orientation;
  - checks the geometry that is cheap to check on what the draft touched (research 60 V1): each
    edge curve's ends, and each p-curve's ends evaluated on its surface, lie within their vertices'
    balls;
  - stamps the document's resolution;
  - rebuilds the body cells it must (3.1).
- **Every writer records the gaps it measured before `finish`** (stitch, STEP import, the Boolean's
  point merge). `finish` compares against the records; it does not heal. A writer that skips this
  fails good imports.
- On a failure, `finish` returns the draft with the cause, so tools can show what is broken (review
  K6). The error is a `Defect` when the caller is one of our operations (5).
- Geometric validity that needs surface intersection (self-intersection, faces crossing) belongs to
  `scx-check`, which only reads.

**The result contract.** Changed 11-27 (research 60 §6).

- The pin proves every ops result: `finish_proved` runs the manifold and closed tests, then proves
  outwardness (`solidcore-ops/src/body.rs`, READ).
- The proof intersects surfaces and integrates volume, so it is defined in `scx-check`
  (`scx_check::contract`), not in `scx-brep`.
- It is applied where a result leaves the kernel: each feature crate returns `Proved`, and an
  app that calls an operation crate directly calls the contract on what it keeps.
- Operations do not call it. Internal calls are then not proved twice, and `scx-boolean` and
  `scx-stitch` need no edge for it (`scx-stitch` has one for the crossing test, 1.1).
- Tests prove every operation result (9.2).

**C5. Whole-table copy-on-write.** This is kept as ruled on 11-26, from research 51.

- App bodies have a p99 of 94 faces (MEASURED, research 51).
- Chunks of 64 replace whole tables, behind the same `Table` trait, only when bodies pass about
  10,000 faces.
- Change if: models with more than 10,000 faces enter the benchmark set.

### 2.4 Moving a body

This section is revised after review-architecture-v2 (S1).

**C14. Placement.**

- It answers the 04 open question "Do bodies carry a placement".
- Options:
  - (a) no placement, and a transform rewrites geometry;
  - (b) a rigid placement on every `Brep`;
  - (c) (a), plus placed operands where a move without rewriting pays.
- **Chosen: (c).**
  - `scx-brep::transform(&Brep, Affine) -> Result<Brep, BrepError>` rewrites geometry and keeps
    every id, so names and `Changes` are trivial: every entity is `Touch::Geometry`. Cells refill
    lazily. Its rules follow below.
  - Operations that take a second body, and `scx-bodyq` reads, accept
    `Placed<'_> { body: &Brep, frame: Frame }`. Pattern tools and assembly instances then move in
    O(1) where it pays. They are mostly Boolean tools: 82% of pattern bodies are intermediate
    (MEASURED, research 38).
  - The Boolean's internal origin shift (`p4.rs:27`, READ) stays as a precision device inside
    `scx-boolean`.
- Under (b), every geometric parameter of every operation (split planes, pull directions, sweep
  paths, rays, pick points) would need mapping into body coordinates across more than 15 operation
  crates.
- Change if: the app's corpus shows rigid moves of bodies that are then read many times without a
  Boolean, for a measured share of regeneration over 5%.

**The transform.** Changed 11-27 (research 60 §6). It ports the pin's `transform_matrix`
(`topology/brep/mirror.rs`, READ), which already mirrors and maps by any regular affine matrix.

- A singular map is `Refused`.
- A kind closed under the map stays that kind.
- Other analytic and NURBS images become exact rational NURBS.
- A procedural kind the map does not keep gets an approximation, with its accuracy recorded.
- There is no `Mapped` surface kind.
- Recorded accuracies scale by the map's largest singular value.
- A mirror (negative determinant) follows the pin: edge uses are reversed and shells swapped. Plane
  and NURBS faces reverse their sense; quadrics keep their sense and reverse their loops
  (review-60, X1).
- `Rigid` and similarity maps are fast paths of the same function.

### 2.5 How edits share

- Unchanged face records are shared by `Arc` between the old and new body, cells included.
- A cell filled through a descendant is visible through the ancestor (research 51). That is harmless,
  because a cell is a pure function of its record.
- **Every write path empties the written record's cells** (3.2). This is revised after
  review-architecture-v2 (B5).
- The rule that operations do not rewrite what they do not change (04, 11-26) is what makes sharing
  pay:
  - a fillet replaces only the faces it trims or creates;
  - a shell keeps edge and vertex ids;
  - a transform keeps all ids.
  - `scx-testkit::assert_kept(before, after, expected)` lets operation tests state how many face
    records must survive by pointer.

### 2.6 Changes, provenance and attributes

This section is revised after review-architecture-v2 (B3).

A draft records events as the operation edits. They are not reconstructed afterwards. `finish`
returns them as `Changes`. This is the mechanism; the typed fates record is the helper's job (04,
11-26).

```rust
pub struct Changes {
    pub faces: EntityChanges<FaceId>,
    pub edges: EntityChanges<EdgeId>,
    pub vertices: VertexChanges,       // created (with Origins), removed, merged
}
pub struct EntityChanges<I> {
    pub replaced: Vec<(I, Touch)>,              // record replaced, id kept
    pub created: Vec<(I, Origins)>,             // Origins: sorted, non-empty
    pub merged: Vec<(I, Vec<I>)>,               // survivor, absorbed
    pub coincident: Vec<(Operand, I, I)>,       // an operand's entity landing on another's
    pub removed: Vec<I>,
}
pub enum Touch { Boundary, Geometry }
pub enum Origin { Face(FaceId), Edge(EdgeId), Vertex(VertexId), Operand(Operand, Entity), Free }
```

- Every list is sorted by id, so `Changes` is deterministic.
- **The pieces of a split are listed in a guaranteed order** (research 60 P1): ascending by a key
  built from the input entities that bound each piece, then by an interior (u, v) point. The key
  reads input ids only, so a rebuild that keeps the inputs keeps each piece's place, and `carry`
  is the same under every executor.
- `Origins` is a list because a face made by merging coincident faces of two operands has two
  origins.
- **`carry`**, in the core, propagates application data held outside the body:

  ```rust
  pub trait Carry<T> { fn split(&self, v: &T) -> T; fn merge(&self, vs: &[&T]) -> T; fn coincident(&self, a: &T, b: &T) -> T; }
  pub fn carry<I: Id, T: Clone>(table: &IdMap<I, T>, changes: &EntityChanges<I>, rule: &impl Carry<T>) -> IdMap<I, T>;
  ```

  - Attributes (colour, tags, application values) live in the app's id-keyed `IdMap`s and are carried
    by rule.
  - The body stores none. This replaces the pin's attribute store (`geom/attribute.rs`) and its
    provenance hook (`solidcore-ops/src/provenance.rs`, READ).
- Names and attributes are keyed by id plus `carry`. Only meshes and other pure derived data are keyed
  by record pointer (`Weak<FaceRecord>`), because a name must survive the trimming that replaces a
  record.
- **Tested early.** The tests of `provenance.rs` and `history.rs` are ported against `Changes` and
  `carry` as soon as `scx-brep` exists, before any operation crate (10.2).

---

## 3. Caches and derived data

This section is revised after review-architecture-v2 (B5, S9, S11, S12).

### 3.1 Where each kind lives

| Kind | Example | Lives in | Invalidation |
|---|---|---|---|
| Geometry cell | a B-spline surface's box tree, a curve's analysis, a procedural surface's approximant index | `OnceLock` fields inside the `Arc`'d payload of the geometry kind | none needed: the payload is immutable and shared by every face using it |
| Face cell | face box, uv box, boundary tree for point-in-face, sampled boundary, derived face accuracy | `FaceRecord::cells: FaceCells` | emptied by every write path; a new record starts empty |
| Edge or vertex cell | edge box, curve polyline | `cells` field of the geometry part of the row | emptied by every write to that part |
| Body cell | body box, face box tree, use index, vertex stars, mate positions | `Brep::cells` | rebuilt or emptied at `finish`; inside a draft, cross-entity data the operation needs is kept by the draft itself |
| Memo | a proof result reused across calls, a repeated projection | `Scratch`, owned by the caller | keyed by the bits of every input; evicted only to bound memory |
| Helper derived data | meshes, display lists | the helper's table, keyed by `Weak<FaceRecord>` | the key dies with the record |
| Application data | names, attributes | the app's `IdMap`s, propagated by `carry` | none: carried by rule (2.6) |

### 3.2 Rules that make invalidation trivial

1. **Cells are a separate field, reset on every write path.**
   - `Draft::face_mut` is the only mutable accessor. It replaces `cells` with
     `FaceCells::default()` on every call, whether the record was cloned by `Arc::make_mut` or is
     being written in place after `into_draft`.
   - Edge and vertex rows work the same way.
   - A test edits records with filled cells through both `edit()` and `into_draft()` and checks that
     every cell is empty.
2. **The read set is in the type.**

   ```rust
   pub trait FaceCell: Send + Sync + Sized {
       fn fill(rec: &FaceRecord, edges: &EdgeGeomTable, verts: &VertexTable) -> Self;
   }
   ```

   - No `Cx`, `Scratch`, `Settings` or `Document` is reachable, and neither is the edge adjacency
     part.
   - A cell is therefore a pure function of its record and the geometry of the edges and vertices
     it names, by construction.
   - Edge cells read their own geometry part and its two vertices.
3. **Marking follows the read set.**
   - A write to an edge's geometry part, or to a vertex, replaces the record of every face that uses
     it.
   - A write to a vertex also empties the cells of its edges.
   - A write to an edge's adjacency part (its radial list) marks nothing, because no cell may read
     it.
   - This answers the 04 open question "Which edge and vertex fields may a face's cached values
     read": the geometry part, never the adjacency.
   - It is revised after review-architecture-v2 (S11). Otherwise splitting a face would replace every
     neighbour across its edges.
4. **Cross-entity data is a body cell.** Anything reading several faces (the use index, vertex
   stars, mate positions) is a body cell, never a face or edge cell. The radial order is stored data
   (2.1), not a cell.
5. **Filling never changes an answer.** Two threads racing to fill a cell compute the same value, so
   `OnceLock::get_or_init` is correct. Each cell has a test that fills it on two threads and compares
   the bits.
6. **No validation by content.** It costs 13-34 times a plain read (MEASURED, research 51), and
   because records are immutable it is not needed.
7. **No incremental cell repair.** Body cells are rebuilt, not patched. The pin's staleness came from
   incremental tree updates (research 26, 30). If chunked bodies need incremental rebuilds, they get
   their own test that compares against a full rebuild.

**Cells and the resolution** (review K7). A cell cannot read the resolution. A sampled boundary or
boundary tree is built at a fixed relative density with certified distance bounds per piece, so a
query near a boundary adds the resolution itself and is correct at any resolution.

### 3.3 Memos

**C6. Where memos live.**

- Evidence: proofs are 38% of app regeneration, and 22.6% of that work repeats identical inputs
  (MEASURED, 04 section 5).
- Options:
  - (a) memos as face cells;
  - (b) memos in a caller-owned `Scratch`, keyed by input bits;
  - (c) memos in a global or per-thread cache.
- **Chosen:**
  - (b) for work keyed by inputs that span entities or bodies;
  - geometry or face cells for anything keyed by one payload or record;
  - (c) is ambient state and banned.
- `Scratch` is `&mut`, and each parallel worker gets its own.
- Every tier-1 test runs with a fresh scratch and with a warmed one, which shows that memo hits never
  change answers.
- Change if: the repeated work turns out to come mostly from one record, in which case cells cover it.

### 3.4 Memory

- Undo and per-feature caching keep old `Brep`s, and so their records' cells. Face caches are 5-160
  times the body's size (MEASURED, research 51).
- `Brep::shed_cells(&mut self)` replaces the cells of every uniquely owned record and table with
  empty ones, and leaves shared records alone. An app calls it on bodies it keeps only for undo.
- This is revised after review-architecture-v2 (S12).

---

## 4. Tolerances as data

This section implements the 11-26 owner rules and research 54. Doc 09 keeps the detailed rules; this
is the shape.

### 4.1 Types

All of these are in `scx-num`, so every geometry crate can produce certificates. This is revised after
review-architecture-v2 (S10).

```rust
pub struct Length(f64);            // millimetres; private field, arithmetic as needed
pub struct Resolution(Length);     // the document's; > 0, finite
pub struct Accuracy(Length);       // a recorded bound on an entity
pub struct SearchRadius(Length);   // how far a search looks; never a coincidence length (09 §3.1)

pub struct Cert { pub claim: Claim, pub bound: Length, pub method: Method, pub reads: Reads } // doc 09
pub enum Basis { Measured, Certified(Cert), Unproven(Cert), Stated }
pub struct Recorded { pub acc: Accuracy, pub basis: Basis }
```

Where each record lives:

- `EdgeGeom::accuracy`, `Vertex::accuracy` and `EdgeUse::bound` are `Option<Recorded>`. `None`
  means "within the body's resolution stamp" on an edge or a vertex, and "exact on the surface, up
  to rounding" on a use (2.1).
- **A surface's accuracy has one home: the procedural kind's payload in `scx-surface`.** That payload
  holds the definition, the approximant, and a certificate per span, each with its span's uv region
  (04, 11-26, second trim-gap row).
  - A span's bound may be used only for a trim whose uv box lies inside that span's region.
  - Pieces are cut at the surface's patch lines. Across a line where the surface is only C¹, the
    plain second-order form is used. Across a C⁰ line the piece is cut (04, 11-26, third trim-gap
    row).
  - Any edit to the net makes a new payload with its bounds certified again. Records are immutable,
    so the net cannot change without a new bound.
  - Exact kinds carry nothing. The face record carries no surface accuracy.
- **Face accuracy is derived:** the largest of its uses' pcurve bounds (the gap of each boundary
  curve to the surface), skipping a use's bound that its edge's own record already holds (research
  98 (a1e)). It is a face cell and never stored (research 54). An edge's or vertex's own record
  (where its faces fail to meet, where it ends off its vertex) stays on it: a face never takes it,
  as the pin's face tolerance never takes its edges' (12-08, PF2329, research 98). A test at the
  boundary reads that entity's record; `Face::rim_accuracy` (the face's and its rim's records) is
  read only where a box or a test spans the whole rim. The surface's span bounds over the uv box
  are not part of it (read by the net readers); adding that term is row PF2454 (research 98 §6).
- `Unproven` covers research 55's case. A fallback trim on an offset or procedural-blend surface
  records a conservative bound marked unproven until a certified bound exists (04, 11-26).
  - It also covers a blend span whose certificate runs out of budget, and a Setback's hole fill
    that does not certify. Both succeed with the measured bound and a warning (research 61 §7).
- `Stated` covers imported entities that cannot be measured. They keep the file's value.

### 4.2 Rules

- Coincidence of `a` and `b` is `max(res, acc_a, acc_b)`, as at the pin (09 §3). The gap allowed at
  an intersection is `acc_a + acc_b` (research 54). Comparisons go through `scx-num`'s `tol` helpers,
  which add the rounding of coordinate copies.
- **Merging points** (research 60 T1, ruled 11-27):
  - the merge candidates are the connected components of "within coincidence", fixed before any
    merge, and numbered in item-index order of the candidate list;
  - an operand vertex in a component is the merged point, its record kept; otherwise a member by a
    total key;
  - the spread is recorded as the vertex's accuracy (`Basis::Measured`), with a warning when it
    passes the resolution, never a `Defect`;
  - the vertex ball covers every edge and p-curve end the merge moves;
  - two operand vertices within coincidence of each other are input that is not valid: `Refused`
    naming both, a condition `scx-check` also reports;
  - two operand vertices joined only through a chain of candidates: each candidate is anchored to
    its nearest operand vertex (ties by id); where that cannot split the component, or the merge
    would collapse an operand edge or loop, `Unsupported` with the chain in the trace;
  - vertex accuracies never grow at grazing meetings, as springrep's do.
- Interior tests read only the surface's bounds. Boundary tests read the edge or vertex involved.
- **There is no angle tolerance.** This is revised after review-architecture-v2 (S13), reading 04 row
  42.
  - Coincidence angles come from accuracy divided by size.
  - Feature thresholds (is this edge smooth enough to chain into a blend?) are explicit parameters of
    the operations that use them, with documented defaults in each spec.
  - The pin's literals of 20°, 25° and 3° become named algorithm constants in `consts`.
  - The `AngleTol` newtype in `scx-num` is removed. Angles as values are plain `f64` radians; an `Angle` newtype is added only if a layer shows unit mix-ups (step 1 built none).
- Size checks use `LARGE_SMALL_SIZE_RATIO × res`. Body tolerances, `matched_tolerances` and "the
  result takes the larger tolerance" do not exist.
- Propagation:
  - a new entity takes `max(res, construction bound + input surface bounds)`;
  - a surviving entity keeps its record;
  - a raise comes only from a measurement, and is reported.
  - The rule is order-independent (research 54).
- **Valid input is never refused.** An operation that loses accuracy records it. An accuracy past
  the resolution gives `Warning::AccuracyPastResolution` in the report, never an error.
  - A new entity whose accuracy does not exceed the input accuracies it lies within lost nothing:
    it raises no warning, and its basis is `Measured`, the containment test being the measurement
    (research 60 T4).
  - An import whose healed accuracy passes `MAX_ACCURACY_RATIO` gets a warning, not a refusal
    (09 §6). For results of our own operations the ratio stays a validity limit.

### 4.3 The resolution

- The resolution is held in the `Document` (section 6). It is chosen at creation from units and a
  size class, can be overridden, and is changed only by `scx-stitch::rebase`, which re-evaluates the
  bodies.
- There is no `resolution_for(size)` called per operation. Doc 09 section 1.2's per-size zone becomes
  the rule that picks the size class at creation.

**C7. Where the resolution lives at call time.** This choice is revised after review-architecture-v2
(B2).

- Options:
  - (a) on each `Brep` only;
  - (b) only in `Document`;
  - (c) the `Document` is the authority, and each `Brep` carries a stamp of the resolution its
    records were made under, as a check copy.
- **Chosen: (c).**
  - `Draft::finish(doc)` stamps it.
  - Every operation and every `scx-bodyq` read compares `body.resolution()` with
    `cx.doc.resolution()`. On a mismatch it returns `Refused(ResolutionMismatch { body, document })`.
  - `rebase` is the only way to change a stamp. `scx-record` stores it per body.
- Every `None` accuracy is a claim relative to a resolution. Under (b), a body made under 1e-5 and
  read under 1e-7 would silently miss contacts. Research 54 calls that the one way this model gives
  a wrong answer.
- The stamp is a fact about the data, not a tolerance a user sets, so it does not break "no per-body
  tolerance".
- Change if: an app needs bodies of two resolutions in one operation without rebasing, for example an
  assembly check across documents. That would need a stated cross-resolution rule from research
  first.

---

## 5. Errors

This section follows research 62 (the error taxonomy) as ruled 2026-11-27, with review-62's
corrections. Research 62 §10 lists the rulings. It replaces the `Lower(LowerError)` shape of
review-architecture-v2 (S4).

### 5.1 Shape

Each crate has one error type, named after the crate, with typed `#[non_exhaustive]` causes. The
kind is computed from the cause's type and variant, never stored, and no cause type sits under two
kinds.

```rust
#[non_exhaustive]
pub enum BlendError {
    Cause(BlendCause),                 // one failure; BlendCause::kind() is Refused or Unsupported per variant
    Items(Vec<Skipped<BlendCause>>),   // collect-all mode only (5.2); non-empty, in item order
    Exhausted { item: usize, work: u64 }, // a limit ran out (typed limit cause, below)
    Cancelled,
    Defect(Defect),                    // our bug: an invariant broke; carries where
}
```

The five kinds are `ErrorKind` in `scx-num`, each one thing the caller does next:

- **`Refused`**: the input is invalid or cannot hold as asked (a bad id, a false stated fact, a
  size that does not fit). The caller changes the input. "Operations never refuse valid input"
  (11-26) means: if an answer exists and our method reaches it, give it with recorded accuracy.
- **`Unsupported`**: valid input this method does not build. Each cause is an entry on a list of
  methods to improve. The kind is the coarse route; a remedy may differ from it (below).
- **`Exhausted`**: a limit the caller or the machine sets ran out. Typed limit causes: work,
  allocation, depth, count, memory. Fixed caps on input size (p21's `TooDeep`, `TooMany`,
  `NeedsMemory`) are such causes. A certificate budget is not one: it gives `Unproven`.
- **`Cancelled`**: the caller's `Stop` fired.
- **`Defect`**: `Defect { at: &'static str, what: DefectKind }`. Apps report it and never handle it.
  Library code never panics; the workspace lints already deny it.

Rules fixed by earlier research still hold (60, 61):

- a stated incidence that does not hold is `Refused(FalseFact)` at the public API, and a `Defect`
  when one of our operations stated it; two operand vertices within coincidence, and a singular
  transform, are `Refused`; a merge chain that cannot be anchored is `Unsupported`;
- a corner the new blend system does not build is `Unsupported(CornerUnsupported { kind })`, never
  `Refused`; a blend whose size does not fit is `Refused` with the size that fits;
- a draft whose curve ends miss their vertex balls is `Unfinished` with a `Geometry` cause (2.3);
  `Unfinished` from our own operation is a `Defect`.

**Chaining.** A lower error sits whole in a typed field of the upper cause, `Box`ed where it would
grow the enum. There is no `LowerError`, and a wrapper names only its direct callees.

- By default a wrapper inherits the lower kind. It re-judges only when it built the data it passed
  down: `Defect` if it proved that data valid, otherwise `Unsupported`. A lower `Refused` from our
  own data is a bug by construction once public entry points validate the caller's input.
- A lower `Exhausted` or `Cancelled` becomes the upper one. A lower `Defect` stays a `Defect`.
- Two frame types. A transparent frame forwards `source()` and Display to the inner error and adds
  nothing (`SolveError::Num` and `Eval`, p21's `Unwritable::Geometry`). A context frame prints only
  its own text and `source()` returns the inner error (`CallFailed`, `P21Error::Within`). A
  wrapper never copies a lower cause's text into its own.
- Display is English for a developer and prints one frame. `scx_num::error::chain` joins the frames
  and reproduces p21's one-line form, or p21 keeps its own formatter over the chain. Display text
  is not an interface.

**Names and kinds.** `kind()` and `name()` are plain methods per type, with no shared trait
(no trait is needed at any Rust version). A signature is call, kind and cause `name()`, not a numeric code. The
solver's `EvalError` has a required `fn kind(&self) -> ErrorKind`, and its three predicates are
derived from it.

**Remedy.** In `scx-brep`, `fn remedy(&self) -> Option<Remedy>` is derived from the cause by an
exhaustive match, is data and never text, and is `None` where the kind says it all.
`Resize { at, measure, bound, fit: Option<Fit> }` keeps measure and bound when no size is proved;
`ChangeInput { at, what }` is the other variant. `Fit { size, measure, bound, inclusive }` names a
size that builds.

**Warnings.** A warning is a typed value in `Report`, beside a success. It never changes a value in
its call. It is part of the result: it replays on a cache hit, merges in item order, and is dropped
for items above a reported failure or the budget cut. `Unproven`'s recorded accuracy legitimately
affects later operations.

**Sizes.** Errors stay off the success path's size: lower errors in cause fields are `Box`ed, and
clippy's `result_large_err` is on at its default threshold.

Lower layers have the subset that applies to them. For example, `SurfaceError` has `Refused`,
`Unsupported`, `Exhausted`, `Defect` and `Num`. The solver pattern in `scx-algo` is kept:
`SolveError<E>` over an `EvalError` that has a kind.

### 5.2 Partial success

**C8.** This choice is revised after review-architecture-v2 (S5), and by research 62 (determinism).

- Options:
  - (a) all or nothing, always;
  - (b) apply what works, always;
  - (c) all or nothing by default, with an explicit option to skip failed items.
- **Chosen: (c), defined as follows.**

```rust
pub struct Done<C> { pub body: Brep, pub changes: Changes, pub report: Report<C> }
pub struct Report<C> { pub warnings: Vec<Warning>, pub skipped: Vec<Skipped<C>>, pub raised: Vec<Raise>, pub work: u64 }
pub struct Skipped<C> { pub item: usize, pub round: u32, pub cause: C }
```

- **Items** are what the operation treats as units. For blends that is chains of edges. Booleans,
  whole-body offsets and tapers have no items.
- **The default** returns only the lowest-index failure, and no body. Collect-all is an explicit
  mode that runs every item and returns `Items` in item order. Which extra failures a parallel run
  would find depends on scheduling, so the default never reports them.
- **Determinism of the merge** (62 §5, H4):
  - each item runs under the full budget and records the work at which each event (failure,
    defect, warning) happened;
  - the merge walks items in index order and counts an event only if the prefix work plus that
    event's work is within the budget; otherwise the outcome is `Exhausted` at that item;
  - no algorithm sizes anything from its remaining budget, and a certificate budget is a fixed
    per-operation amount;
  - collect-all and `Skip` meter the same way; `Scoped` may stop items above the lowest failing
    index early, as an optimisation that does not change results;
  - `Cancelled` is the one timing-dependent outcome and may race a failure.
- **`Skip`** is a fixpoint:
  1. Drop the failing items, in index order.
  2. Run again.
  3. Repeat until no item fails or a stated round cap is reached (default 3).
  - Each dropped item is reported with its cause and round. The cost is up to that many reruns, and
    it is documented as such. It is deterministic, because each round is.
- Lost accuracy is never a failure. It appears in `raised` and as warnings.
- `work` is the budget used, in its deterministic units (6.3, 9.4).
- Change if: app use shows `Skip` as the default nearly everywhere.

### 5.3 Layer 0's strings

- Layer 0's `NumError` was ruled to match solidcore's strings one for one (04, 11-26). Research 62
  (11-27) replaces that: scx's causes and Display are free to change, and the facade in
  `scx-difftest` maps each scx cause to the pin's kind and text. The facade already compares
  `InvalidInput` by class alone.

---

## 6. Settings and state

### 6.1 No ambient state

- Nothing in any crate is a `static` with interior mutability, a `thread_local!`, a lazily
  initialised global, or a `Cell` or `RefCell` reachable from a public type. The only exceptions
  are the fill-once cells of section 3.
- This is checked (8.3).
- For contrast, at the pin the `Kernel` carries:
  - settings;
  - 26 fix switches;
  - memos in `Cell` and `RefCell`;
  - a result-changing `blend_net_tolerance`;
  - size scalars that earlier calls overwrite.
- About 89% of the 1,232 functions that take `&mut Kernel` only pass it through (MEASURED, research
  03).

### 6.2 The document

```rust
pub struct Document {                // scx-brep
    resolution: Resolution,
    units: Units,                    // the user's display units; the kernel computes in mm
    size_class: SizeClass,
}
impl Document {
    pub fn new(units: Units, size_class: SizeClass) -> Self;   // picks the resolution
    pub fn with_resolution(self, r: Resolution) -> Self;       // override at creation
}
```

- A `Document` is a value describing the space bodies live in. It does not hold bodies.
- An app keeps its bodies however it likes and stores the `Document` beside them; `scx-record` has a
  slot for it.
- A blend face whose spine is joined (07 §3 item 6) is written as the record kind `blend_spined`
  (format version 14): the spine's pieces, then the ordinary blend face with the own curve as its
  spine. Older records wrote a joined spine as one NURBS curve and read back as that; they are not
  converted (no compatibility codec), and a body built again on open writes the new kind.
- A body's removed-feature records (`Brep::removed`, the sub-resolution ruling's clause (d)) are
  stored after its vertex table from format version 15 (PF2820), so a saved and reloaded body
  keeps the volume bound its mass report and certificate read. A record of version 14 or older
  has no list and reads with none.
- A blend face whose round is held on an edge (`HoldLine`) is written as `blend_hold_line`
  (format version 41, `HoldSection::GreatCircle`) or `blend_hold_envelope` (format version 43,
  `HoldSection::Envelope`): the blend, which support is kept, the edge's curve, its run and the
  least radius along it, then the net with its run and tolerance, the placing, and the part of the
  section the face is over. Reading asks of it all that building it does, and pays for that from
  the reader's budget: the ball at each of 65 stations has its centre in the plane square to the
  edge, the least radius is the least of theirs, and samples on each span of the net lie within its
  tolerance of the sections there. Under `HoldSection::Envelope` (newly built faces, written as
  `blend_hold_envelope`), each section is the shorter arc of the rolling-ball envelope's
  characteristic circle `(X - C) . C' + r r' = 0` on the ball (reducing to the great arc when
  `r' = 0`); under `HoldSection::GreatCircle` (faces saved under format versions 41–42 as
  `blend_hold_line`, preserved when read and rewritten), each section is the ball's great arc
  between its two contacts. `blend_hold_envelope` is also read on the spans of the edge and of the
  kept rail that end between two stations or within a span of the net, and its least radius is the
  least of all the stations. Nothing is proved between the samples, and nothing is said of the
  clearance from the faces that meet at the edge or whether neighbouring balls fold. An older
  header with a kind it did not write is refused. A held blend that is not a face's has no record.
- A proof that is owed (`scx_num::cert::Owed`) is stored by the fixed number of its kind, in two bytes
  from format version 42 and in one before it; the text form stores its word. The numbers run to 65535,
  are never reused, and those given before version 42 are unchanged. A new kind needs no new format
  version: a reader without it refuses the record, naming `owed` and, in bytes, the number. The set of
  proofs one entity owes (`Debts`) has room in memory for 384 kinds; a table with more doesn't build until
  that room is raised, which changes no file.

**C9. Session or no session.**

- Options:
  - (a) a `Session` object owning bodies, settings and caches;
  - (b) a `Document` value plus explicit arguments.
- **Chosen: (b).** A session becomes the place memos, switches and counters collect, and it forces
  the app's ownership model onto the library.
  - Undo is old `Brep` values.
  - History is `Changes`.
  - Caches are cells or `Scratch`.
- Change if: we need a CAD-level mechanism that cannot be written without shared mutable state
  across calls.

### 6.3 The calling convention

```rust
pub struct Cx<'a> {
    pub doc: &'a Document,
    pub settings: &'a Settings,     // algorithm choices, seed, budget, executor
    pub scratch: &'a mut Scratch,
    pub stop: &'a Stop,             // cancellation
    pub trace: &'a dyn Trace,       // progress and diagnostics; a no-op by default
}

pub fn fillet(body: &Brep, edges: &[EdgeId], spec: &FilletSpec, cx: &mut Cx<'_>)
    -> Result<Done<BlendCause>, BlendError>;
```

- Operation crates and `scx-bodyq` take `Cx`.
- The geometry crates take only what they read: a `Resolution` or `Length`, `&mut Scratch` where they memo,
  and a budget and `Stop` where they iterate. Geometry users never build a `Cx`.
- **`Settings`** is a `#[non_exhaustive]` struct with `Default`.
  - It holds the random **seed** (per 07; revised after review-architecture-v2, S13). Each draw is
    `Rng::new(mix(seed, op, entity))` with the fixed mixing hash of 8.1.
  - It holds the work **budget** and the **executor** (C11).
  - A setting that changes an answer is documented as doing so, and is part of every memo key that
    answer feeds.
- The pin's fix switches are not carried over: each fix is either right (always on) or wrong
  (absent).
- **Budget and `Stop`.**
  - The budget is counted in deterministic units (solver iterations, marching steps), never time.
  - Changed 11-27 (research 60 D1): **one total**, metered per item and summed in item-index order.
    Each item records its work; the operation stops at the first item, in index order, at which
    the running sum passes the budget. Which item runs out then never depends on scheduling, and
    "budget N" means the same under every executor, at the cost of some wasted parallel work.
  - **Work counts do not depend on cache warmth.** A memo or cell hit charges the work recorded
    when it was filled, the same as computing it. Otherwise the stop point would move with the
    scratch and the cells.
  - Running out is `Exhausted` for the operation, never a skipped item. An item cut by the budget is
    never memoized.
  - `Stop` is polled at the same points as the budget, inside marches and chains, not only at item
    boundaries (review K3).
- **`Trace`** receives progress and structured diagnostics (review K8). It cannot affect results,
  because it receives values and returns nothing.

---

## 7. Interface style

### 7.1 Ownership and borrowing

- Reads take `&Brep` (or `Placed<'_>`) and return borrowed views or owned plain data.
- Operations take `&Brep` and return a new `Brep`. Cloning is cheap; `into_draft` is there for
  writing in place.
- Geometry is plain data. `Curve` and `Surface` are enums of owned values, `Clone`, `Send` and
  `Sync`, with no links back to bodies.
- Large payloads (B-spline nets, procedural definitions) sit behind `Arc`, together with their
  geometry cells (3.1).
- Evaluators in solver callbacks keep `&mut self` (04, 11-26).

### 7.2 Builders and options

- An operation's options are a `#[non_exhaustive]` struct with `Default` and `with_*` methods. For
  example: `FilletSpec::constant(r).with_on_item_failure(Skip)`.
- Bodies are built with `Draft` methods (`add_region`, `add_shell`, `add_vertex`, `add_edge`,
  `add_face`, `add_loop`) and checked at `finish`. There is one way to make a body.
- `LocalSolve1d`'s setters become an options value passed to a pure solve call.

### 7.3 Curve and surface kinds

**C10. Closed enums or traits, and whether users can add a kind.** This choice is revised after
review-architecture-v2 (S10, K1).

- Options:
  - (a) closed `#[non_exhaustive]` enums, as at the pin (14 curve kinds and 13 surface kinds, READ);
  - (b) trait objects;
  - (c) enums plus a `Custom` variant.
- **Chosen: (a), with extension by certified approximation, and the procedural kinds built on one
  internal mechanism.**
  - An enum lets every query use each kind's closed form, keeps records exact, and keeps foreign
    code out of our solvers.
  - The procedural kinds (offset, blend, sweep, intersection curve, volume images) share one
    `Procedural` mechanism. That mechanism holds the definition, evaluated generically over the
    scalar, and the approximant with its per-span certificates (4.1).
- A user's own surface implements a scalar-generic trait:

  ```rust
  pub trait SurfaceFn { fn eval<T: JetScalar>(&self, u: T, v: T) -> Point3<T>; fn domain(&self) -> UvBox; }
  pub fn approximate(f: &impl SurfaceFn, tol: Length) -> (BSplineSurface, Vec<SpanCert>);
  ```

  - Evaluated over interval jets, it can be certified (research 55 section 3).
  - A user who provides only an `f64` evaluator (`SurfaceFnF64`) gets `Basis::Unproven`, never
    `Certified`.
  - (b) is rejected because certification needs evaluators generic over the scalar, which a `dyn`
    interface cannot give.
- Change if: a user needs a custom kind to stay exact through operations. Because the procedural
  mechanism exists, `Custom` is then one more user of it, not an arm in every match.

**The kind set** is settled when `scx-curve` and `scx-surface` start, from the pin's kinds and their uses. Starting
points (JUDGED):

- line, circle, ellipse, parabola and hyperbola stay separate;
- every kind keeps the pin's analytic, NURBS-compatible parameterisation, in closed form with no
  carried NURB, so oblique sections stay exact and converters need no uv mapping (research 63 D13,
  review-63 H2; this replaces "each with its natural parameterisation");
- a parameter's domain is a `ParamDomain` (periodic, bounded, half-open or unbounded); extents are
  finite and no ±inf or sentinel is stored; numeric work runs on an explicit working extent
  (research 63 D1);
- placed kinds hold a right-handed `Frame` (x and z stored) and a sense; a mirror reverses the
  sense, never the frame's handedness (research 63 D12, D14);
- a non-similarity on an analytic surface gives NURBS over an extent; its pcurves are refit in
  step 5, and until then the face is `Unsupported` under that map (research 63 D4);
- Hermite and composite curves become NURBS if they exist only for fitting; if they stay, they are
  in `scx-curve`;
- the pin's `CrvInVolume` and `SrfInVolume` become images under the volume maps, all in
  `scx-surface`;
- `Procedural` lives in `scx-curve`. The intersection curve is an `AnyCurve` arm in `scx-surface`,
  with its evaluator (point refinement on two surfaces) beside it;
- offset, blend, swept and intersection kinds are procedural and stored exactly. This answers the 04
  question on exact offset and blend records with "yes, by design".

### 7.4 Platforms, semver and features

- **Targets.** Every core crate builds for wasm32 and runs its tier-1 tests there. No core crate needs
  threads.
- **no_std is not a goal.** Once `fmath` replaces libm, `scx-num` and `scx-algo` could become `no_std
  + alloc` at small cost.
  - Change if: an embedded or GPU-host user appears.
- **Dependencies.** The core uses std only; an outside crate comes in only as 1.6 says. `scx-record` has its own format, and a `serde` feature
  may come later as an optional dependency.
- **Features** are few and additive, and none changes a result.
- **Semver.**
  - Every crate is `publish = false` until the app switch, but `scx-cadir-model`: its types are
    meant to be filled in by hand, so its structs keep public fields and a new field is a new
    minor version.
  - At publication: fields are private or the type is `#[non_exhaustive]`, enums are
    `#[non_exhaustive]`, and traits are sealed except those meant for users (`SurfaceFn`, `CurveFn`,
    `EvalFunction`, `Carry`, `Executor`, `Trace`).
  - `cargo semver-checks` runs in CI.
  - `scx-num`'s newtypes lose their public fields now.

---

## 8. Determinism and parallelism

### 8.1 The rule

The same inputs give the same bits for any thread count, cache state, call order, or save and load.
Across platforms they should too, verified late (owner, 11-26).

Doc 07's rules apply, with these additions (revised after review-architecture-v2, S7):

- **One fixed hash.** Every hash that reaches a result is SplitMix64 mixing (as the pin's `Rng`
  uses, doc 07), in `scx-base::hash`. `DefaultHasher` and `RandomState` are not used outside tests.
- **Total sort keys.** Every sort key breaks ties by id. Otherwise the stable sort is used. An
  unstable sort with equal keys could reorder items between toolchains, since std's unstable sort
  changed algorithm in Rust 1.81.
- Reductions run in id order. `total_cmp` sorts floats. The worker error reported is the lowest
  item index's. Scratch never changes a result. `mul_add` appears only in `num::eft`.

### 8.2 The parallel model

- **Fork-join over sorted item lists.** Each worker writes its item's slot, and the merge reads
  slots in index order.
- **Fixed reduction trees.** Blocks have a fixed size that does not depend on thread count, and are
  summed in order.
- **Errors.** The error reported is the lowest item index's. The pin's HLR reports the first in time
  (READ, doc 07).
- **Cells.** Fills race safely, because cells are pure (3.2).
- **Budgets** are one total, metered per item and summed in index order; a cache hit charges its fill's work (6.3).

**C11. The executor.** This choice is revised after review-architecture-v2 (S8).

- Options:
  - (a) `std::thread::scope` inside the library;
  - (b) rayon;
  - (c) an `Executor` trait in `Settings`, with defaults.
- **Chosen: (c).**

  ```rust
  pub trait Executor: Sync { fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)); }
  ```

  - `scx-algo` ships `Serial` (the default, and the only one on wasm without threads) and `Scoped`
    (`std::thread::scope` with a fixed worker count).
  - An app that already runs features on several threads plugs in its own pool (rayon, or the
    app's own), so the library and the app do not end up with N×M threads.
  - The pin's HLR already takes caller-provided `Workers` (READ, doc 07).
  - The external dependency list stays empty.
- Results are identical under every executor, because the model above does not depend on scheduling.
- Change if: the trait cannot express a parallel site we need, for example nested parallelism with
  work stealing.

### 8.3 Enforcement

This section is revised after review-architecture-v2 (S7).

- **Clippy `disallowed_methods` and `disallowed_types`.** Each method has an `fmath` or `eft`
  equivalent where one is needed.

  | Banned | Where it is allowed |
  |---|---|
  | `f64::mul_add` | `eft` only |
  | `f64::powi`, `powf`, `exp`, `exp2`, `ln`, `log2`, `log10`, `sin`, `cos`, `sin_cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `hypot`, `cbrt` | `fmath` only. `powi` is in the list because LLVM gives no precision guarantee for it; it is used today in `scx-num/src/math.rs` (READ, review) |
  | `HashMap` and `HashSet` iteration, `DefaultHasher`, `RandomState` | tests only |
  | `partial_cmp` on floats | nowhere; enforced by an xtask scan, since a clippy ban also fires inside `#[derive(PartialOrd)]` |
  | `sort_unstable_by`, `sort_unstable_by_key` | only with a key documented as total, checked by an xtask scan for the tie-break |
  | `Cell`, `RefCell`, `thread_local!` | nowhere |
  | `Instant`, `SystemTime` | tests only |

- **An xtask scan** catches what clippy cannot: `static` items with interior mutability, and
  `OnceLock` outside cell fields and geometry payloads.
- **Planned (research 60 T2):** an xtask scan that flags raw tolerance comparisons (`d <= res` and
  the like) outside the `tol` module of `scx-num`, so every check goes through the helpers that
  count the rounding of copies (4.2; 07 §6).
- **Tests:**
  - Every operation test runs cold (from a fresh decode of the stored form, with an empty scratch)
    and warm (cells and memos filled), and compares the stored bytes.
  - Tier 1 runs one case per parallel site at 1 and at 3 workers.
  - Tier 2 runs every case at both counts.
  - Each cell has a test that fills it on two threads (3.2).
  - Every case round-trips through the stored form and repeats, comparing bytes, which covers save
    and load.
- **Cross-platform, late:**
  - `fmath` gives the same bits on every target;
  - FMA is never contracted;
  - a golden table of record hashes is checked on x86_64, aarch64 and wasm32.
  - Until then, `libm_table` pins today's values on one target (READ).

---

## 9. Validation

Doc 02 holds the testing plan. This section is how it fits the architecture.

Changed 11-27 (04 §1): results are validated against known truths, not against solidcore's outputs.
A result may change whenever the new one is equally or more correct, and a change that makes code
faster, more accurate or more idiomatic is worth taking on those terms. The truth checks of 9.2 are
the oracle. The pin comparison of 9.1 is a smoke detector: it finds behaviour worth looking at, and
it never decides which side is right.

### 9.1 Against solidcore, as a smoke detector

- **The geometry crates are compared function by function.** `scx-difftest` does this today for `scx-num` and
  `scx-algo`: 323 tests over 767,061 inputs, 0 mismatches, with a default tolerance of 1e-12
  relative (MEASURED, 05 §6).
- **Bodies are compared by outcome**, through the pin-record converter in `scx-difftest`:
  - topology up to isomorphism;
  - area and volume within tolerance;
  - the two-way distance between results under resolution plus recorded accuracy;
  - validity.
- **This starts with the vertical slice** (10.2), not after every layer.
- Bit-for-bit agreement with solidcore is not a goal at any layer (owner, 11-26); bit-for-bit
  determinism of our own results is.
- **A difference is settled by the truth, not by the pin.** When scx and the pin disagree beyond
  tolerance, both are checked against an exact or higher-precision reference, or a known invariant.
  If scx is within tolerance of the truth and at least as close as the pin, the input is a pin
  defect: excused by a predicate over the input and checked against the truth on every run (04,
  11-27). Otherwise the fault is ours and is fixed.
- `fmath` has landed (11-27). Layer 0 agrees within tolerance, with 1,134 inputs excused as pin
  defects and 0 mismatches (05 §6).

### 9.2 Against the truth

These are the oracle (changed 11-27).

- references: exact arithmetic (expansions, big integers or rationals) or a higher-precision
  evaluation for numerical kernels, as `fmath` and the exact circle are checked now;
- closed forms and known roots, integrals and measures;
- validity of every result, with the result contract (2.3) on every operation result;
- analytic measures on fixtures;
- Boolean algebra;
- metamorphic tests: a rigid move, mirror or uniform scale of the inputs gives the moved, mirrored
  or scaled result within resolution plus accuracy;
- determinism (8.3);
- kept-face counts (2.5);
- `carry` against the ported provenance tests (2.6).

### 9.3 Kept fast

- Tier 1 is change-specific and runs in seconds. `cargo xtask fast` takes about 2.2 s warm today
  (READ).
- Property tests run a handful of cases in tier 1 and thousands nightly, from the same generators.
- Fixtures are built in code by `scx-testkit` and shared.
- The readers (`scx-p21`, `scx-step`, `scx-record`, `scx-dxf`) and the checked NURBS constructors are
  fuzzed nightly, from the same generators (research 60 D2). A reader returns an error, never a
  panic or a body that fails `finish`.
- A regression test is added per defect fixed.

### 9.4 Performance target and gate

This section is new after review-architecture-v2 (S14).

- **Target (JUDGED).** At the app switch, the app's design corpus regenerates in no more total time
  than on the pin, and no single case is more than 1.25 times slower.
  - It is measured locally on the corpus at each layer's completion, from the vertical slice on.
  - A case that misses is a finding, recorded in `05-status.md`.
- **Gate in CI.** Each difftest and property case records `Report::work` (the deterministic budget
  units the operation used) and the count of cells filled, as reported by the test harness's own
  `FaceCell` wrappers.
  - These are compared with a committed baseline, and a rise of more than 10% fails unless the change
    states why.
  - The figures are outputs the library already returns, or test-side wrappers. The library keeps no
    counters of its own, under the rule to measure with side-channel instrumentation.
  - Comparison of work against the pin uses temporary local instrumentation, as research does now.
- **Batched evaluation is out of the first design.**
  - Reasons: it changes every evaluator's signature; and how much of scx's time evaluation takes is
    unmeasured until the slice runs.
  - The plan keeps room for it: `eval_many(&self, params: &[f64], out: &mut [Point3])` can be added
    to `Curve` and `Surface` later without breaking anything, with a default that loops.
  - Change if: the slice's profile shows evaluation above 30% of Boolean or tessellation time.

---

## 10. Order of work

The app switches in one go at the end, with no adapter. This order is revised after
review-architecture-v2 (S2): a vertical slice comes first, and bodies are compared with the pin
early.

### 10.1 Changes to scx-num and scx-algo under the rules

1. **Retire the `Tolerances` struct** for `Resolution` plus named constants. Re-express the `tol.rs`
   free functions over `Resolution` and `Accuracy`. `Tolerances` survives only in the difftest
   facade.
2. **Private newtype fields**, with the arithmetic each newtype needs. Remove `AngleTol` (4.2).
3. **Remove sentinels** (`UNDEF_DOUBLE`, `Vector3::UNDEF`, `USE_DEFAULT`, `UNINIT_TOL`,
   `INFINITE_PARAMETER`, READ) in favour of `Option`, typed defaults or named bounds.
   `INFINITE_PARAMETER` goes in research 63's task P0: extent ends become finite by construction,
   unboundedness is a `ParamDomain` variant, and the pin's clamps become named rules.
4. **Add `fmath`**, covering every function in the 8.3 list.
5. **Move `Cert`, `Claim`, `Method`, `Basis` and `Recorded` into `scx-num`**, and add the fixed hash
   and `Rng`.
6. **Solver options:** `LocalSolve1d` becomes an options value and a pure call.
7. **`hash_table`:** review its iteration order and decide whether it stays public.
8. **Add the box tree and the `Executor`** to `scx-algo`. As built: a static tree over `Extent1d/2d/3d` with `overlapping`, `pairs` and `self_pairs` queries returning sorted results, NaN boxes kept outside the tree; `Serial` and `Scoped` executors with an index-ordered `map`. `mul_add` is allowed only in the `eft` module once it exists.
9. **Error strings** stay matched to the pin while the difftest compares them (5.3).
10. **The recorded defects** (interval overflow to NaN, Ferrari's quartic on clustered roots) stay
    were pinned and reported while layers were moved (04 §3, 11-26). Changed 11-27 (04 §3,
    superseding that row): a defect may be fixed as soon as it is found, as its own change, with a
    truth check of the fixed answer and a pin-defect predicate in the difftest (02 §3).

### 10.2 Layers in order

| Step | Work | Done when |
|---|---|---|
| 1 | 10.1 | `cargo xtask fast` clean; difftest 0 mismatches, or each explained |
| 2 | **Vertical slice, geometry:** `scx-nurbs` evaluation and knots; `scx-nurbs-surface` evaluation and the `Nurbs` record; `scx-curve` for line, circle, ellipse, B-spline curve; `scx-surface` for plane, cylinder, cone, sphere, torus, B-spline surface, with point inversion, closed-form analytic projection and curve-surface intersection; the analytic part of `scx-ssi` | function-by-function difftest on those |
| 3 | **Vertical slice, body:** `scx-brep` (regions, sides, cells, `Changes`, `carry`, stamp; exact pcurves only, research 63 D10); the provenance and history tests ported; `scx-record`; the pin-record converter | round trip keeps ids and bytes; cells empty after both edit paths; provenance tests pass |
| 4 | **Vertical slice, end to end:** `scx-mass`; `scx-bodyq` classification; `scx-make` primitives and extrude; `scx-boolean` on analytic bodies; `scx-tess`. The crates these depend on (`scx-planar`, `scx-check`, `scx-stitch`, `scx-hlr`) exist from here, holding what the slice calls | **the end-to-end difftest by outcome runs from here on**; first performance measurement (9.4) |
| 5 | Widen geometry (layers 1-4): all NURBS work, fitting with per-span certificates, the writer's pcurve fitter and the refit after a non-similarity (research 63 D4, D10), procedural kinds (the blend definition with the one section generator: chord, circle, Gⁿ G2-G4 with `Fullness`, and the conic, with their exact classes; research 61 §7), the volume maps, B-spline SSI, `scx-planar`, `scx-sketch`, `scx-teeth`, `scx-dxf`, `scx-p21` | difftest per function; certified bounds checked; the section truth checks of research 61 §4.4; DXF corpus |
| 6 | Widen bodies (layers 5-7 without Booleans): full `scx-bodyq` (contact, continuity, pick), `scx-check`, `scx-stitch`, `scx-hlr`, `scx-step` | the STEP corpus imports and passes the check; drawings |
| 7 | Layers 7-8: `scx-boolean` full, `scx-deform`, `scx-make` full, `scx-repair` | Boolean suite, algebra properties, difftest by outcome |
| 8 | Layers 9 and 4: `scx-local`, `scx-mesh`, `scx-taper`; `scx-sheetmetal` (research 78) | each family by outcome, kept-face counts; mesh round trips |
| 9 | Layer 10: `scx-blend`, the new fillet system only (1.1; research 61 §7). **Gate:** before the app switches, side-channel counts (not committed) of which corner path each of the pin's 326 fillet cases reaches decide the order of the corner work | as above; every corner the old classes took is built (or `Unsupported` by name), none refused; results that move from the pin are checked against the truth |
| 10 | Layer 11: `scx-offset`; reblend carries the recorded section | as above; a G2 round offset and reblended stays G2 |
| 11 | Helpers: `scx-fates`, the feature families (`scx-prismatic`, `scx-gears`, `scx-plastic`, `scx-surfacing`, `scx-paths`, `scx-drawing`), `scx-frames`, `scx-weld`, `scx-fabrication`, `scx-cadir`, `scx-import-sc` | every row of 1.3 has a home that passes its tests; the app's design corpus runs on solidcorex |
| 12 | Cross-platform | `fmath` hashes equal on x86_64, aarch64 and wasm32 |
| 13 | App switch | in one go, checked against the 1.3 inventory and the 9.4 target |

- A crate is ported after every crate it depends on (1.1). Crates of one layer within a step can run
  in parallel, as can the families of step 8.
- Steps 5 and 6 can overlap: a body crate widens as soon as the geometry it calls exists.
- The design corpus can run partly from step 7, on the features whose crates exist. It does not wait
  for step 11.

---

## 11. Faults avoided and designs kept

### 11.1 Faults in solidcore's design that this avoids

| Fault | Evidence | Here |
|---|---|---|
| Ambient mutable state on the kernel (memos in `Cell`/`RefCell`, a result-changing `blend_net_tolerance`, size scalars read by later calls) | research 03 | `Cx`; no session (6) |
| Process statics and thread-locals (idle pool, fix switches, hook) | READ, solidcore-ops | none; `Executor` in `Settings` (8.2) |
| 26 fix switches | research 03 | none (6.3) |
| `&mut Kernel` passed through 89% of the time | research 03 | the geometry crates take only what they read |
| One crate with 19 of 26 areas in one cycle; operation areas referring to each other 38 times | research 49 | layered crates, couplings resolved (C3) |
| One error type referenced from 559 files | research 49 | an error per crate with typed causes (5) |
| Geometry pointing at topology | READ, curve and surface `p2.rs`; research 01 | geometry is plain data (7.1) |
| Lazy writes through shared references; trims made on read raise tolerances, so results depend on order | research 02, 27, 47 | pure cells reset on write; operations make the trims of what they create (3.2) |
| The validity check writes the body it checks | research 12, 20 | `check` takes `&Brep` (2.3) |
| The tree build raises gaps and welds corners | research 30, 45 | trees are pure cells |
| Trees rebuilt on every query; incremental updates going stale | research 26, 30 | cells, rebuilt never patched (3.2 rule 7) |
| Every copy is deep and drops face caches 5-160 times the body's size | research 51 | shared records with cells; `shed_cells` (2.5, 3.4) |
| Reads that cannot take `&Brep` | research 04, 51 | by construction |
| Operations rewrite what they do not change | research 51 | the 11-26 rule, `assert_kept`, id-keeping `transform` (2.4, 2.5) |
| Four uses per manifold edge; use records 71-80% of bytes | research 51 | two uses inside face records, two sides per face (2.1) |
| Per-body tolerances, `matched_tolerances`, "the result takes the larger" | research 31, 54 | one resolution, recorded accuracies, a check stamp (4) |
| Stored form not a fixed point (86 of 474 after one trip) | research 41 | exact stored form that keeps ids (2.2, 10.2) |
| Attributes and provenance carried by notify callbacks inside the kernel | READ, `geom/attribute.rs`, `solidcore-ops/src/provenance.rs`; research 38 | `Changes` events and `carry` over app tables (2.6) |
| Sorts with `partial_cmp(..).unwrap_or(Equal)`; HLR's first-in-time error; sums in list order | doc 07 | total keys, lowest-index error, fixed trees (8) |
| Sentinel numbers | READ, scx-num as moved | `Option` and typed values (10.1) |
| Results that depend on platform libm | research 53 | `fmath` (8.3) |
| Proofs repeated on identical inputs | 04 section 5 | memos in `Scratch`; certificates kept on geometry payloads (3, 4) |
| A blend net extended without recertifying (`grow_face`) | 04, 11-26 trim-gap row | a net edit makes a new payload with new bounds (4.1) |

### 11.2 solidcore designs kept on purpose

| Kept | Why | Evidence |
|---|---|---|
| The algorithms: closed forms, fitting, marching intersection, blend solvers, healing | the knowledge is the value | owner, 11-26 |
| The region-labelled cellular merge for Booleans | it works, and the two-sided faces of 2.1 hold it | READ, `boolean/merge/p4.rs` |
| Dense ids never reused | cheap and stable within a line of descent | research 51 |
| Recorded gaps rather than recomputed ones | removing gap storage made later passes recompute | research 20 |
| Interval arithmetic and Taylor models for certified bounds | pure, already moved; certified trims depend on them | research 53, 55 |
| The ops layer computes no geometry, and errors are data | kept as the feature crates' rule (07 "Feature crates") | READ, solidcore-ops |
| One natural parameterisation per kind | parameters keep their meaning | doc 07 |
| The mesher and HLR working over plain data | already parallel and safe | research 03 |
| The evaluator error classes | they decide solver control flow correctly | 04, 11-26 |
| A deterministic work budget (fuel) and cooperative cancellation | sound; moved into `Settings` and `Cx` | READ, `solidcore-ops/src/fuel.rs`, `cancel.rs` |
| A caller-provided worker pool for HLR | generalised to `Executor` | doc 07 |
| The 1e-5 mm zone value, as the resolution for the default size class | apps' models were built under it | READ, `tol.rs` |

---

## 12. Differences from earlier documents

Each of these needs a 04 row when this design is accepted.

1. **04 §3, the 11-26 `Tolerances` row, "Tolerance functions take a `Tolerances` value".** Kept for the difftest era. The end
   state retires the struct (10.1 item 1).
2. **04 §3, the 11-26 `NumError` row, `NumError` strings matching solidcore.** Kept while the difftest compares them, then
   free (5.3).
3. **04 §3, the 11-26 defects row, "Defects found while moving are pinned by a test and reported, not fixed in the
   move".** Kept. Fixes come after a layer is complete, as their own changes (10.1 item 10). The
   earlier draft scheduled them in step 1. This is revised after review-architecture-v2 (S13).
4. **04 §1, the 11-26 tolerance row, "no per-body tolerance or angle tolerance".** Read as "no angle tolerance at all".
   `AngleTol` is removed, and feature thresholds become operation parameters (4.2).
   - Research 54 change 5 had kept an angle in settings for feature thresholds. This design does not.
   - Change if: the owner reads that row as "no per-body angle tolerance" only. A settings-level feature
     threshold would then be allowed, but parameters are still preferred: each operation's threshold
     means something different.
5. **04 §1 (11-26 tolerance row): "no per-body tolerance", against the resolution stamp on `Brep` (C7).** The
   stamp is a check copy of the document's resolution, not a tolerance, and cannot be set apart from
   the document except by `rebase`.
6. **Doc 07: the seed in `Settings`.** Kept (6.3). The earlier draft had moved it to `Document`.
   - Review K2 suggested a fixed constant instead. This design keeps 07.
   - Change if: two apps or documents with different seeds giving different results on the same
     geometry becomes a reported problem.
7. **Doc 07: `BodyId` assigned by the session.** There is no session and no `BodyId` (2.2, 6.2).
8. **Doc 08: settings as "the immutable per-session value".** Settings is a value passed in `Cx`.
   There is no session, though it is still immutable for a call.
9. **Doc 09's per-size `resolution_for(size)`.** Already overtaken by the 11-26 owner rule. The size
   rule now picks the size class at creation only (4.3).
10. **Research 51: "the stored form compacts ids".** Replaced: the stored form keeps ids, and
    compaction is explicit (2.2).
11. **The earlier 01's "brep and topo as one library first".** Replaced by `scx-brep` and `scx-bodyq`
    (C2).
12. **Doc 08 glossary.**
    - `FaceSide` is kept, as an index into a face's `sides`.
    - `LoopSide` and `VertexUse` are not needed.
    - `EdgeUse` is kept.
    - `Region`, `Placed`, `Changes`, `carry` and `Unsupported` are new terms.
13. **04 open questions given JUDGED answers here:**
    - placement: none, with placed operands (2.4);
    - the fields face cells read: an edge's geometry part and its vertices, never its adjacency
      (3.2);
    - use layout: loop lists, two sides per face, radial order stored (C4);
    - the outcome type: `Changes` and `carry` in the core, fates in a helper (2.6);
    - exact offset and blend records: yes, through procedural kinds (7.3).
