# 100. AP242 semantic PMI in scx-step: write and read (PF2596)

Status: 12-10, slices 1 and 2 built (area-step-pmi-1-1, finished on area-step-pmi-2-1). Source: SolidCraft main a3eca1c3c1. Row PF2596 (tier S, a SolidCraft swap blocker).

## What and where from

SolidCraft exports and imports semantic PMI: datum features, geometric tolerances with datum
frames, and dimensions (sizes, distances, angles, a counted diameter on a pattern of like holes),
each on the faces, edges and vertices an annotation names. solidcore (the kernel) has none, so no
ledger row moves. The code lives in SolidCraft's adapter, `kernel-solidcore` `step_out/pmi.rs`
(`write_pmi`) and `step_in/pmi.rs` (`step_read_pmi`), from SolidCraft commits 0e80eb9cab,
5f6d1a656e, 43f0edad13, 5726c3f6d1, faf0493a7b, 126b231b09, af69b261e4 and 6f169db211. Brett
ruled (12-09) that this code may come into scx. It is ported here.

## Crate placement

- **scx-step** (`scx_step::pmi` and the writer's `write/pmi.rs`): all generic AP242 semantic PMI
  entity writing and reading. This is the whole port.
- **No new helper crate.** Nothing in the port is special to SolidCraft. Finding the like holes of
  a counted diameter and measuring a dimension's current value both stay in SolidCraft. If they
  ever come into scx, they belong in a body-query crate (scx-bodyq), not in a STEP crate.
- **SolidCraft** (`crates/io` `step_pmi`): the mapping from an annotation to a `Pmi` record, and
  back.

## The port, in scx idiom

- **One typed value both ways.** `Pmi<I>` holds `Datum`, `Dimension` and `Tolerance` records.
  - The writer takes `Pmi<On>`, where `On` is a body index plus an `Item`: a face, edge, vertex,
    or the centre of a cylinder face. It is the field `Part::pmi` (ruling Q2); the empty default
    writes nothing and adds no work beyond one emptiness check per part.
  - `read(&Exchange)` gives each part's `Pmi<FileItem>`, keyed by the file's own entity ids. It
    lists what it skipped as typed `Skip`s.
  - `on_bodies(&pmi, &import.built)` carries the read PMI onto the imported bodies through
    `Built::faces/edges/vertices`. This replaces SolidCraft's geometric matching of edges and
    vertices, which was there only because solidcore's import gave no edge or vertex map.
- **Typed limits.** Deviations and an ISO 286 fit are one `Limits` enum, so a dimension cannot
  carry both.
- **Typed errors, all or nothing.** A record that does not write returns
  `WriteError::Pmi { part, record, cause: PmiCause }` (17 causes, each with a stable name), and
  nothing is written. The PMI is written inside the same `Writer` pass, so the export is not
  re-parsed and spliced as SolidCraft's was.
- **Assemblies.** PMI hangs on each part's own `PRODUCT_DEFINITION_SHAPE`, so assemblies work.
  SolidCraft refused anything but a single part.

## Schema fixes over the source (AP242 ed4 long form)

| Entity | SolidCraft wrote | Rule | scx writes |
|---|---|---|---|
| `DATUM` | the letters as its name | WR4: name `''` | `''` |
| several faces of one feature | one `GISU` per face | IIRU UR2: one usage per (representation, aspect) | one `ITEM_IDENTIFIED_REPRESENTATION_USAGE` of the set |
| `DATUM_SYSTEM` | every system named `''` | UR1: (shape, name) unique | named by its references (`A\|B(L)\|C(M)`); equal systems shared |
| `DATUM_REFERENCE_COMPARTMENT` | description `''` | WR2: no description | `$` |
| `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` | `applies_to` written `*` | not derived; WR1: `applies_to :=: SELF` | a reference to itself |
| `CENTRE_OF_SYMMETRY` | `.T.` | a derived aspect, not product-definitional | `.F.` |
| `CENTRE_OF_SYMMETRY` | the axis as supplemental geometry (`AXIS1_PLACEMENT` in a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION`, with a usage) | ruling Q3: the deriving relationship alone | the `SHAPE_ASPECT_DERIVING_RELATIONSHIP` only |
| `CIRCULAR_RUNOUT_TOLERANCE` | a trailing `$` (an angle attribute) | the long form gives it no attribute of its own; NIST writes none | the inherited attributes only |
| `TOLERANCE_VALUE` | refused only for upper < lower | WR1: upper > lower, strictly | equal limits refused (`step_pmi_deviations`) |
| tolerance magnitude | refused at 0 | `geometric_tolerance` WR1: magnitude >= 0 | 0 written (a zero tolerance at a material condition is a real callout) |

The reader still accepts SolidCraft's forms: several GISUs on one aspect, `DATUM` letters in the
identification, and a `COMPOSITE_SHAPE_ASPECT` described as `pattern of features`.

## Tests

`crates/scx-step/tests/write/pmi.rs` (a module of the `write` test program; no new binary) has
13 tests:

- 3 port SolidCraft's reader tests (`step_in/pmi_tests.rs`);
- 1 ports the adapter's refusal test, extended to every cause;
- 1 is new, for the schema fixes above (with checks in the round-trip, centre and refusal
  tests for the slice 2 fixes);
- 1 is new, the NIST corpus census below;
- 7 port the nine ignored `drawing_gdt_tests` as follows.

| gdt test | scx test |
|---|---|
| `..._writes_datums_and_frames_on_their_faces_and_lists_the_rest` | `datums_and_frames_are_written_on_their_faces_and_the_file_imports_the_same` |
| `step_insert_with_pmi_brings_the_datums_and_frames_..._back_in` | `the_pmi_of_a_write_comes_back_on_the_imported_bodies_and_writes_again` |
| `..._writes_datums_and_frames_on_edges_on_their_edge_curves` | `a_datum_and_a_frame_on_edges_are_written_on_their_edge_curves` |
| `..._writes_what_a_dimension_measures_now` | not portable: SolidCraft measures the value; scx-step writes the value it is given (covered by every value test) |
| `..._writes_a_datum_on_a_size_as_a_size_with_datum_feature` | `a_datum_on_a_size_is_one_size_with_datum_feature_that_applies_to_itself` |
| `..._writes_an_angle_between_two_model_edges` | `an_angle_between_two_edges_is_an_angular_location_in_radians` |
| `..._writes_plane_dimensions_on_their_faces_and_edges` | `plane_dimensions_are_written_on_their_faces_edges_and_vertices` |
| `..._writes_a_distance_from_a_hole_s_centre_on_its_axis` | `a_distance_from_a_holes_centre_ends_on_its_derived_centre` (no axis geometry, ruling Q3; SolidCraft's test asserts an `AXIS1_PLACEMENT`, so it changes at the swap) |
| `..._writes_a_counted_diameter_on_a_pattern_of_like_holes` | `a_counted_diameter_is_a_size_of_a_pattern_of_its_holes` (finding the holes is SolidCraft's; its "count does not match" half stays there) |

SolidCraft's test `two_edges_between_the_same_two_faces_each_come_back_on_their_own_edge` is not
ported on purpose. It checked the geometric edge matching, which `on_bodies` replaces with the
import's own edge map.

## NIST corpus census (slice 2)

`every_nist_pmi_entity_is_read_or_skipped_with_a_cause` reads the 16 AP242 files (`cargo xtask
corpus fetch nist-pmi`; skipped without `SCX_CORPUS_CACHE`). For each file, every datum feature,
dimension and geometric tolerance entity (a census by entity name) is either read or skipped
with a typed cause; none is lost and nothing panics. Read / census on 12-10:

| file | datum features | dimensions | tolerances | skips |
|---|---|---|---|---|
| ctc_01 e1 | 3/3 | 1/12 | 2/6 | NoItems 13, NoValue 2 |
| ctc_02 e2 | 5/6 | 0/7 | 14/22 | NoItems 16 |
| ctc_03 e2 | 4/6 | 1/10 | 4/13 | NoItems 19, SizeName 1 |
| ctc_04 e1 | 6/8 | 1/9 | 1/7 | NoItems 15, NotAnItem 1 |
| ctc_05 e1 | 2/2 | 2/6 | 6/10 | DatumReference 3, NotAnItem 5 |
| ftc_06 e2 | 2/6 | 8/24 | 7/28 | NoItems 37, NotAnItem 2, SizeName 2 |
| ftc_07 e2 | 0/5 | 0/17 | 6/27 | Broken 9, NoItems 34 |
| ftc_08 e2 | 0/11 | 10/10 | 23/33 | NoItems 21 |
| ftc_09 e1 | 8/8 | 8/22 | 4/31 | NoItems 40, NotAnItem 1 |
| ftc_10 e2 | 2/11 | 2/26 | 5/40 | Broken 17, NoItems 48, NotAnItem 3 |
| ftc_11 e2 | 0/2 | 5/6 | 4/4 | NoItems 2, SizeName 1 |
| stc_06 e3 | 4/6 | 10/17 | 7/25 | Broken 3, NoItems 18, SizeName 6 |
| stc_07 e3 | 0/3 | 41/41 | 5/22 | Broken 5, CentreNotOfOneFace 2, NoItems 13 |
| stc_08 e3 | 6/8 | 0/7 | 13/30 | NoItems 26 |
| stc_09 e3 | 8/8 | 4/22 | 8/27 | NoItems 28, SizeName 9 |
| stc_10 e2 | 0/9 | 16/27 | 12/37 | NoItems 34, NotAnItem 3, SizeName 8 |

Read plus skipped equals the census for every file and class. Most skips are `NoItems`: aspects whose items the files reach by other routes (composite
aspects, usages on other representations). Raising the read share is slice 3.

## Left for later

- Slice 3: reader robustness on the NIST corpus (the `NoItems` routes above, `Broken` references,
  common datums), ID_ATTRIBUTE, validation properties and the standard reference (ruling Q4).
- Sizes other than diameter and radius.
- Locations other than `linear distance`.
- Common datums and datum targets.
