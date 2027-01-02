# 100. AP242 semantic PMI in scx-step: write and read (PF2596)

Status: 12-10, slices 1 and 2 built (area-step-pmi-1-1, finished on area-step-pmi-2-1); slice 3
(area-step-pmi-3-1) reads the NIST structures the census skipped; slice 4 (area-step-pmi-3-2) adds
common datums; slice 5 (area-step-pmi-3-3) the dimensioning standard (ruling Q4); slice 6 (area-step-pmi-3-4) the
part-level validation properties; slice 12 (12-24) names what the reader does not keep;
slice 19 (12-24) completes the geometric tolerances; slice 20 (12-24) keeps what a dimension
says. Source: SolidCraft main a3eca1c3c1. Row PF2596 (tier S, a SolidCraft swap blocker).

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
- **The records in modules of their own** (12-25, PR #445, scx issue 423): `pmi/datum.rs`, `tolerance.rs`,
  `dimension.rs`, `target.rs`, `standard.rs` and `part.rs` (`Pmi`, `Record`) hold them as plain data on
  scx-num alone; `scx_step::pmi` re-exports them, so every path is as before. The modules are private, and
  the lookups from an AP242 word to a value stay inside the crate. The PR made them a base crate,
  `scx-pmi-model`. D141 (issue 436): modules until a format other than STEP reads or writes PMI. For that
  move: `Count` and `Pmi::counts` are in `pmi/counts.rs` beside the reader of a file's counts, and the word
  lookups (`of`, `word`) become public. `On`, `Item`, `FileItem` and what `read` gives stay with STEP.
- **SolidCraft** (`crates/io` `step_pmi`): the mapping from an annotation to a `Pmi` record, and
  back.

## The port, in scx idiom

- **One typed value both ways.** `Pmi<I>` holds `Datum`, `Dimension` and `Tolerance` records.
  - The writer takes `Pmi<On>`, where `On` is a body index plus an `Item`: a face, edge, vertex,
    or the centre of a cylinder face. It is the field `Part::pmi` (ruling Q2); the empty default
    writes nothing and adds no work beyond one emptiness check per part.
  - `read(&Exchange)` gives each part's `Pmi<FileItem>`, keyed by the file's own entity ids. It
    lists what it skipped as typed `Skip`s.
  - `on_bodies(&read, &import.built)` (one part's `Pmi` before slice 12) carries the read PMI onto the imported bodies through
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
| `DATUM` | the letters as its name (bug:step-pmi-datum-name) | WR4: name `''` | `''` |
| several faces of one feature | one `GISU` per face | IIRU UR2: one usage per (representation, aspect) | one `ITEM_IDENTIFIED_REPRESENTATION_USAGE` of the set |
| `DATUM_SYSTEM` | every system named `''` | UR1: (shape, name) unique | named by its references (`A\|B(L)\|C(M)`); equal systems shared |
| `DATUM_REFERENCE_COMPARTMENT` | description `''` | WR2: no description | `$` |
| `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` | `applies_to` written `*` (bug:step-pmi-applies-to-star) | not derived; WR1: `applies_to :=: SELF` | a reference to itself |
| `CENTRE_OF_SYMMETRY` | `.T.` | a derived aspect, not product-definitional | `.F.` |
| `CENTRE_OF_SYMMETRY` | the axis as supplemental geometry (`AXIS1_PLACEMENT` in a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION`, with a usage) | RP 4.1 §5.1.4 (ruling Q3, the relationship alone, retired 12-22) | the same, beside the `SHAPE_ASPECT_DERIVING_RELATIONSHIP` |
| `CIRCULAR_RUNOUT_TOLERANCE` | a trailing `$` (an angle attribute) | the long form gives it no attribute of its own; NIST writes none | the inherited attributes only |
| `TOLERANCE_VALUE` | refused only for upper < lower | WR1: upper > lower, strictly | equal limits refused (`step_pmi_deviations`) |
| tolerance magnitude | refused at 0 | `geometric_tolerance` WR1: magnitude >= 0 | 0 written (a zero tolerance at a material condition is a real callout) |
| `DATUM_REFERENCE_COMPARTMENT` of a common datum | none (one datum per compartment) | RP 4.1 §6.9.8: `base` a `COMMON_DATUM_LIST` of `DATUM_REFERENCE_ELEMENT`s | that list, each element on one datum with its own modifiers; the compartment's own modifiers `$` (slice 4) |
| `ITEM_IDENTIFIED_REPRESENTATION_USAGE` | the set of items as a bare list | `identified_item` is a select; a defined type in a select is typed (ISO 10303-21 §12.1.8; RP 4.1 §6.5.1 writes it so) | `SET_REPRESENTATION_ITEM((...))` (slice 3) |

The reader still accepts SolidCraft's forms: several GISUs on one aspect, `DATUM` letters in the
identification, a `COMPOSITE_SHAPE_ASPECT` described as `pattern of features`, and (slice 3) the
set of items as a bare list.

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
| `..._writes_a_distance_from_a_hole_s_centre_on_its_axis` | `a_distance_from_a_holes_centre_ends_on_the_axis_its_centre_is_identified_with` |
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

## Slice 3: reading what NIST writes (12-10, area-step-pmi-3-1)

Five readings, biggest skip cause first:

1. **Composite aspects.** An aspect with no usage of its own that is a `composite_shape_aspect`
   (or a subtype: group, unit, continuous, all around, between) or a `datum_feature` (a composite
   unit, RP 4.1 §6.5.2) has the items of its components: what its `SHAPE_ASPECT_RELATIONSHIP`s
   relate to, without the `DATUM` a datum feature establishes, recursively, each item once, in
   file order. This covers a feature of several faces (§6.5.1), multiple features (§6.4), a
   datum on a group, written as a complex instance or the older way (§6.5.2), all around and
   between. A pattern's features are the group's components the same way, so a pattern datum
   feature no longer counts its `DATUM` as a feature.
2. **Complex aspects.** The `of_shape` and description of a complex instance are read from its
   `SHAPE_ASPECT` record (before, its first record: a complex datum feature went to part 0 and a
   complex pattern was not seen).
3. **Typed item sets.** An `ITEM_IDENTIFIED_REPRESENTATION_USAGE` naming
   `SET_REPRESENTATION_ITEM((...))` is read (every NIST file with several faces on one aspect
   writes it so); the writer now writes it too (schema table above).
4. **Every size of RP 4.1 Table 4.** `Size` has all 14 names (curve length, spherical and toroidal
   sizes, thickness); the writer writes the name it is given. A name outside the table stays
   `SizeName`.
5. **A datum feature's items on its datum.** Where a datum feature has neither usages nor
   components, the usages of the `DATUM` it establishes are its items (NIST ctc_02, ftc_06 and
   stc_08 put the face there). This is a reading order fixed before reading, not a retry: a usage
   on the datum that names supplemental geometry is still `NotAnItem`.

Read / census after slice 3 (before: the table above):

| file | datum features | dimensions | tolerances | skips |
|---|---|---|---|---|
| ctc_01 e1 | 3/3 | 8/12 | 6/6 | NoValue 4 |
| ctc_02 e2 | 6/6 | 7/7 | 22/22 | none |
| ctc_03 e2 | 6/6 | 9/10 | 13/13 | NoValue 1 |
| ctc_04 e1 | 8/8 | 7/9 | 6/7 | NotAnItem 3 |
| ctc_05 e1 | 2/2 | 2/6 | 6/10 | DatumReference 3, NotAnItem 5 |
| ftc_06 e2 | 6/6 | 20/24 | 27/28 | NoItems 1, NotAnItem 4 |
| ftc_07 e2 | 5/5 | 17/17 | 26/27 | NoItems 1 |
| ftc_08 e2 | 11/11 | 10/10 | 31/33 | DatumReference 2 |
| ftc_09 e1 | 8/8 | 21/22 | 31/31 | NotAnItem 1 |
| ftc_10 e2 | 11/11 | 23/26 | 35/40 | DatumReference 1, NoItems 1, NotAnItem 6 |
| ftc_11 e2 | 2/2 | 6/6 | 4/4 | none |
| stc_06 e3 | 6/6 | 17/17 | 25/25 | none |
| stc_07 e3 | 3/3 | 41/41 | 12/22 | CentreNotOfOneFace 10 |
| stc_08 e3 | 8/8 | 7/7 | 28/30 | DatumReference 1, NoItems 1 |
| stc_09 e3 | 8/8 | 20/22 | 25/27 | NotAnItem 4 |
| stc_10 e2 | 9/9 | 21/27 | 31/37 | DatumReference 1, NotAnItem 11 |

In all: datum features 50 -> 102 of 102, dimensions 109 -> 236 of 263, tolerances 121 -> 328 of
362 (280 -> 666 of 727 records). The census test now also asserts each file's read counts, so a
lost reading shows. What is left is skipped for a cause the record cannot hold or the file does
not give:

- `NotAnItem` 34: usages naming supplemental geometry (trimmed curves, curve sets, planes), not a
  face, edge or vertex.
- `CentreNotOfOneFace` 10 (stc_07): a centre derived from a feature of two half-cylinder faces;
  `Item::Centre` names one face.
- `DatumReference` 8: common datums (`COMMON_DATUM_LIST`, `A-B`); `DatumRef` holds one datum.
- `NoValue` 5: no `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION` in the file.
- `NoItems` 4: aspects nothing names (no usage, no component).

The read records keep no mark of a group (each feature on its own) against a union (the features
as one), RP 4.1 §6.5.2: SolidCraft's annotation names faces, and a record's items are its faces.

Tests: `composite_aspects_read_the_items_of_their_components` (a file in the RP forms: a complex
composite datum feature, a group with a nested composite and a typed set, a datum feature named
on its datum; items checked against the file's own graph) and
`every_size_name_of_the_table_writes_and_reads_back` (14 names written and read back; an unknown
name skips with it). The round trip, refusal and census tests check the typed set.

## Slice 4: common datums (12-10, area-step-pmi-3-2)

Ruled 12-10 (coordinator, PF2596 Q-a): `Tolerance::datums` is a `Vec<Compartment>`, and
`Compartment(pub Vec<DatumRef>)` holds one datum or several of equal weight (`A-B`), in order.
A public type change: SolidCraft's frames are `vec![DatumRef.into()]` per compartment. The
writer writes one datum as the compartment's base, as before, and two or more as a typed
`COMMON_DATUM_LIST` of `DATUM_REFERENCE_ELEMENT`s, each on its `DATUM` with its own material
modifier; the system's name joins them with `-` (`A(M)-B|C`). An empty compartment or one datum
twice refuses (`step_pmi_compartment`). This slice skipped a nested common datum or a modifier
on the compartment itself as `DatumReference`. The latter is now supported (see “Modifiers of a
common datum” below).

The 8 `DatumReference` skips now read: ctc_05 tolerances 6 -> 9, ftc_08 31 -> 33, ftc_10 35 -> 36,
stc_08 28 -> 29, stc_10 31 -> 32; tolerances 328 -> 336 of 362, 666 -> 674 of 727 in all. Ruling
Q-b keeps `CentreNotOfOneFace` (stc_07, 10): a centre of a composite feature is not one centre
per face.

Tests: `a_common_datum_is_one_compartment_of_a_common_datum_list` (`A(M)-B|C` written: the list,
its elements, their datums and modifiers checked in the file's graph, and read back equal) and
two refusal cases (empty compartment, one datum twice).

## Slice 5: the dimensioning standard; no ID_ATTRIBUTE (12-10, area-step-pmi-3-3)

Ruling Q4's extras, read against the ed4 long form:

- **Standard reference (written).** `Pmi::standard: Option<Standard>`, one of RP 4.1 §4
  Figure 1's values: `Asme2009` (product `ASME Y14.5`, edition `ASME Y14.5-2009`), `Asme1994`
  (`ASME Y14.5M-1994`), `Iso1101` (product `ISO 1101`, no edition). A part with records and a
  writable standard gets its own `PRODUCT_DEFINITION_CONTEXT` in the application context
  `geometrical dimensioning and tolerancing representation`, an `additional context` of its product
  definition. Without a writable standard, the writer keeps the records, lists the part
  in `pmi_without_standard` in both the plan and the write report, and leaves out the context.
  WR11 requires a mandatory document on it (#2344). With a standard, a `DOCUMENT` is applied
  to that context (`APPLIED_DOCUMENT_REFERENCE`, `ROLE_ASSOCIATION` `mandatory`) and is a
  `DOCUMENT_PRODUCT_EQUIVALENCE` of the standard's edition (`PRODUCT_DEFINITION_FORMATION`,
  document type `configuration controlled document version`, WR3) or, for ISO, its product
  (type `configuration controlled document`, WR2; the RP: no formation for ISO), the product in
  category `document`; the document's id is the edition (or ISO's product), so two standards
  are two documents. The document chain is shared between parts; each part's context is its
  own, so two parts with two standards read back their own. A standard is written and read
  with the part's records; alone it writes nothing. The reader also takes an edition written
  with a colon (`ASME Y14.5:2009`, NIST stc_07); a document of ASME Y14.41 or
  ISO 16792 only, by its product and its edition, is a presentation standard and reads as none. SolidCraft offers ASME Y14.5-2018, which
  Figure 1 does not list. The writer reports it as `Omitted::Standard`.
  Leaving the context out avoids an empty one; it does not meet the RP's request that a file with
  GD&T states its standard.
  Of several documents of one part (#2344) the reader takes one on a dimensioning context first,
  also one Figure 1 does not list; without any, one Figure 1 lists on another context, never on
  one of presentation. Two standards that apply equally are a conflict: the part has no standard,
  keeps its records, and `Skip::StandardConflict` names both with their documents and contexts.
  No order settles it, neither Figure 1, the texts nor the entity numbers, and a weaker context
  doesn't either; an edited part is written without a standard. Two spellings of one edition
  (a colon, blanks around it) agree, and so does the standard without its edition. A document
  gives way on a dimensioning context only if it is known to be of another subject, by its product
  and its edition: fits, surface texture and symbols, lines, threads, welds, materials (stc_07 has
  ANSI B4.2 and Y14.36M beside its ASME Y14.5). Every other one competes, also one the reader
  doesn't know: ASME Y14.5 beside JIS B 0021, or beside `ISO  1101` with two blanks, is a conflict,
  as the reader can't tell that the unknown one has no authority. The list of subjects is not
  complete; a gap in it costs a stated standard, never a wrong one. A known document is known by
  all of its text: `ISO 1101 and ISO 16792` is not one of the presentation. Blanks around a text
  are cut first. A text that is then still longer than 200 bytes is not kept and names something
  unknown: beside another standard it is a conflict, with none for its own; alone it leaves the
  part without a standard, also where a weaker context has one (`Skip::StandardTooLong`). Companions alone are read as
  the file's words, two different ones as a conflict. Each document passed over is a
  `Skip::Standard` with its context; a document of a part without records is not said.
- **ID_ATTRIBUTE (not written).** The ed4 global rule `unique_gdt_element_id_constraint` asks,
  per `PRODUCT_DEFINITION_SHAPE`, that either every shape aspect on it has an id or none does,
  and the same of geometric tolerances; but `general_datum_reference` WR3 forbids an id on a
  `DATUM_REFERENCE_COMPARTMENT` or `DATUM_REFERENCE_ELEMENT`, which are shape aspects of the
  same shape. A part with a datum system so cannot carry ids without failing one rule or the
  other, and ids on only the parts without one would be a second form for no reader's gain.
  The RP's recommendation yields to the schema here; the reader ignores ids.
- **Validation properties.** Slice 6, below.

Tests: `each_part_reads_back_its_own_dimensioning_standard` (an assembly of four parts, three
standards and none: contexts, documents, document types and equivalences checked in the file's
graph, each part read back) and `nist_files_read_the_standard_they_apply` (stc_07 reads
`Asme2009`, ftc_10 none).

## Persistent identifiers (12-24, #429)

Read from the CAx-IF practice *Persistent IDs for Design Iteration and Downstream Exchange* 1.8 and
the published edition 4 long form (ISO/TS 10303-442 ed-7, `mim_lf.exp`), which differs from the
practice's listing: `uuid_relationship` has four attributes (no `tree_root`), and its WR4 forbids
relationships that lead back to where they start.

- **Reading (`scx_step::ids`).** `V4_UUID_ATTRIBUTE` and `V5_UUID_ATTRIBUTE` with the file entities
  they stand on, sets and ordered lists alike, and `UUID_RELATIONSHIP` as the file gives it. The
  kind is the entity's, not the version digit in the text: §4.3.5.1's examples from three systems
  disagree with the digit, and §4.3.2.2 says to pass over the schema's rule on it.
- **Where the practice puts them.** A product on the `PRODUCT_DEFINITION_SHAPE` and a version on the
  `PRODUCT_DEFINITION` (§4.3.1), supplemental geometry on the `SHAPE_ASPECT` that names it
  (Figure 10), a user-defined attribute on its `PROPERTY_DEFINITION` (Figure 11).
- **PMI.** The file's entities stand beside the records, in `PartPmi::ids` and `PartOnBodies::ids`
  (`RecordIds`), and not on them: a record is also what an application makes, and one that is made
  has no entity. `RecordIds::records` gives the record of each entity, which joins an identifier
  with it. A frame below another leads to the whole tolerance, and the `DATUM` of a size that is
  its own datum feature to the size. `on_bodies` takes the ids of the records it leaves out along
  with them, so the places of the others stay right.
- **Not read:** identifiers in the ANCHOR section (one note says how many), `ID_ATTRIBUTE`, and
  `HASH_BASED_V5_UUID_ATTRIBUTE`, all as the practice asks.
- **Said in a note:** text that is no UUID, a missing entity, something named that is no entity, a
  UUID held twice, an unknown role, an entity of a kind that no reading here has a place for (it is
  given as `FileTarget::Other`), an entity of UUIDs without a reading, and what an attribute holds
  beyond its UUID and items (an approximate location).
- **On the bodies.** `ids::on_bodies` holds the places of each face and edge once, and
  `OnBodies::of` gives those of one identifier. A list for each identifier would grow with the
  product of the identifiers on a face and the bodies that share it.
- **What an import names as unused** no longer has `V4_UUID_ATTRIBUTE` and `V5_UUID_ATTRIBUTE`, as
  this reader takes them. `ID_ATTRIBUTE` and the hash-based one stay there.
- **Not tested:** no public file we know of holds a UUID, so only files scx writes and hand-made ones
  are read.
- **Writing (`WriteOptions::ids`).** The caller hands in each UUID, its kind and what it stands on
  in the caller's terms (a part's product or version, a placed child, a body, a face or an edge of
  one, a PMI record),
  and the relationships. They are written last, so every other entity keeps its number, with the
  practice's line in `FILE_DESCRIPTION` (§3). One case moves the numbers: an identifier on the seam
  of a whole sphere, an edge that is only written where something names it, as for PMI. A datum's goes on its `DATUM_FEATURE` (or on the size
  that is one), a composite tolerance's on its top frame. No identifier is made or hashed here.
- **The edition.** Identifiers need edition 4. With none named the file is in that one as soon as
  one identifier or relationship is written; one that does not write asks for no edition. A lower
  edition named leaves all of them out, each listed with the edition it needs.
- **What does not write** is left out and listed (`Omitted::Id` in `Written::omitted`, by its
  place among those handed in), or refuses the file with `OnUnwritable::Refuse`: text that is no UUID, a vertex, a
  face's centre, nothing, something the file does not have, a PMI record that was left out itself.
  What stays keeps its meaning: an identifier on two halves of a hole one of which is not written goes
  whole, as it would read as if the other half were deleted; two of the same UUID (whatever its case)
  both go, as which one was meant is not known; so does every relationship of a circle, and no other.
  With none written the file is the same bytes as without.
- **Several files (`write_files`).** An identifier goes whole into each file that has all it stands
  on: into the part's own, a use's into the structure file, a product's and a version's into both.
  Relationships are in the structure file. An identifier on things of several files, and a UUID
  given twice wherever the two stand, are in no file and on the structure file's list. Every file
  names an identifier by its place among all handed in.
- **Round trip.** `an_assembly_with_an_identifier_on_everything_writes_the_same_records_again`
  (`tests/write/everything.rs`): every part, version, use, body, face, edge and PMI record of an
  assembly, read back and written again.
- **Not written yet:** ordered lists (`UUID_LIST_ITEM`), and identifiers on supplemental geometry,
  user-defined attributes and the lower frames of a composite tolerance. The practice also wants `-`
  as the revision of a part that has none (§4.3.1); the revision is written as given.

## Slice 6: semantic PMI validation properties (12-10, area-step-pmi-3-4)

When the write asks for validation properties (`WriteOptions::validation`, on by default), a part
with PMI also gets RP 4.1 §10.1.1's part-level counts, combined in one `PROPERTY_DEFINITION`
`pmi validation property` on its shape with one unnamed `REPRESENTATION` (§10.3): `number of
semantic pmi elements` (its records) and every Table 22 type, 0 included as the RP asks:
dimensional locations, dimensional sizes, geometric tolerances, composite tolerances (0: none
are written), datums (the `DATUM`s, a size's datum included), datum targets (0). Each is an
`INTEGER_REPRESENTATION_ITEM` with its value written as a real (§10.1). The element-level
properties (§10.1.2: affected geometry, datum references, Unicode string) are left for later
(slice 8); checking the counts on import is slice 7.

Test: `the_pmi_validation_counts_are_the_files_own` (each count against the file's own number of
entities of its type; none without validation properties).

## Slice 7: checking a file's PMI counts (12-10, area-step-pmi-4-1)

`scx_step::pmi::counts` reads the counts a file states and checks them against what `read`
found, as `scx_step::validation` does for volume and area. `stated(&Exchange)` gives each
Table 22 figure of each `pmi validation property` on a `PRODUCT_DEFINITION_SHAPE`;
`check(&Exchange, &Read)` gives a `Mismatch` in `mismatches` for each figure that is not the number
of records read for that part, with the number of entities of that kind the reader skipped (`accounted()`
says the figure is the records read plus the skips). It does not fail and is not on the import's
path. The writer and the reader count by one function, `Pmi::counts`, so a written file always
checks clean. `Count::DatumFeatures` is the name older files give the datums' figure.

What the check found on the 16 NIST files, and what was done:
- **Unread entity: `DIRECTED_DIMENSIONAL_LOCATION`** (a subtype of `DIMENSIONAL_LOCATION` with
  no attribute of its own; stc_07, 4). The reader looked for the supertype's name only, so these
  were neither read nor skipped and the census did not list them; stc_07 stated 4 locations and
  had 0 read. They read now: stc_07 dimensions 41 -> 45 of 45, read share 674 -> 678 of 731
  records.
- Figures that differ for another reason are the file's: `composite tolerances` and `datum
  targets` are not read (stc_06 4, ftc_06 4 and 6, ftc_07 6); NIST's `semantic pmi elements` sums
  differ per file (ctc_02's includes its 9 datum targets, stc_08's has no datums); stc_10 states
  19 locations of a file with 2; a skip accounts for the rest. Six files state no count.

The census test's file list now leaves out `ftc_08 ... ap242-e1-tg` (the tessellated variant of
the same part, which the corpus manifest holds as a 17th AP242 file).

## Slice 8: element-level validation properties (12-10, area-step-pmi-4-2)

RP 4.1 §10.1.2, in the form the NIST files carry (every file with validation properties states
`affected area`, `datum references` and, for edges, `affected curve length`). With validation
properties on, each datum (its `DATUM`), dimension and geometric tolerance gets a `pmi
validation property` on the element itself, one `REPRESENTATION` of:
- `affected area`: the sum of the areas of the faces its items name, each face once
  (`scx_mass::face_area`), an `AREA_MEASURE` in the square millimetre `DERIVED_UNIT` the part's
  own area uses; a centre counts its cylinder face; a vertex adds nothing;
- `affected curve length`: the length of its edges, each once (`scx_mass::edge_length`), a
  `LENGTH_MEASURE` in millimetres;
- `datum references` (tolerances only): the letters of its datum frame, `,` between
  compartments and `-` within a common datum (`A,B,C`; `A-B,C`); `none` for a tolerance with no
  datum, as NIST writes it. Modifiers are not part of it.
Each figure is written only where the integrator's own estimate is within the accuracy asked
(`WriteOptions::validation`), as the part's volume and area are; otherwise it is left out and
listed in `Written::omitted` as `Omitted::Affected { record, error }`, the record's other figures
still written. An area whose error counts gaps that are only sampled is written, and the file's `not
certified: sampled figure_gaps` line counts it (PF8739). A face integrated by scx's own retry (PF1222) is noted in `Written::pmi_owed`.
`pmi::elements::stated(&Exchange)` reads the three figures back, in millimetres, for a caller to
check against the bodies it built.

The readers of these properties (`counts`, `elements`, `callouts::figures`, `views::counts`) share one
walk, `pmi::property::checks`. It asks about each property once and reads a million listed items of a
file, or as many as the file has entities; a property past that is in `left_out` (`Checks`, `counts::Checked`), so an empty list of
mismatches with nothing left out is a file that agrees.

Not written: `equivalent unicode string` and `number of PMI presentation elements`. Both
describe the presentation of an element (the NIST files give them only with their annotation
presentation: a text such as `FCF` plus symbol glyphs and `\w` separators, and a count of the
element's presentation entities). scx-step writes no presentation, so there is no string to
state, and the RP's glyph and separator forms are not in the sources at hand (no
invented format). It lands with presentation PMI.

## Slice 9: supplemental geometry as an item (12-10, area-step-pmi-4-3)

A usage may name something that is none of a face, an edge or a vertex: supplemental geometry
(RP 4.1 §6.8: a trimmed curve, a composite curve, a curve set, a point, a plane) or, for a feature
of a whole body, its solid (NIST ctc_02 8 points, ctc_04, ctc_05, ftc_06 20 trimmed curves,
ftc_10, stc_09 111, stc_10 and four `MANIFOLD_SOLID_BREP`s: 34 records skipped as `NotAnItem`).
`FileItem::Geometry(entity)` is such an item: the record reads with it, by the file's entity id
(a new variant of a public enum). No imported body has it, so `on_bodies` leaves a record with
one out and lists it with that item, as with any item that came in as nothing. The kinds taken
are those of `SUPPLEMENTAL` (points, lines and conics, B-spline curves and surfaces, trimmed and
composite curves, polylines, geometric sets and curve sets, planes and cylindrical surfaces,
axis placements, solids); any other entity still skips as `NotAnItem`. Of supplemental geometry
the writer writes a centre's axis only (PF6652, below).

All 34 now read: datums 102 of 102, dimensions 262 of 267 (the 4 directed locations included),
tolerances 348 of 362; in all 712 of 731 records read (from 678). What is skipped is a centre
of two half-cylinder faces (stc_07, 10), no value (5) and no items (4).

## Slice 10: locations, composite tolerances, per-part counts (12-10, area-step-pmi-5-1)

- **Locations (RP 4.1 §5.1.1, Tables 1 and 2).** `Measured::Distance` gains `location:
  Location`, one of the 13 names of `dimensional_location.name`: `linear distance` (the
  default), `curved distance`, the eight `linear distance <end> <end>` of features with a
  circular cross section (centre, inner, outer) and the three single-end ones for a circular
  feature against a non-circular one. The writer writes the name given; the reader takes all
  13, and a name outside the tables still skips as `LocationName`. All 48 NIST locations are
  `linear distance`, so no census figure moves. API: the variant gains a field (a
  struct-literal change at the swap).
- **Composite tolerances (RP 4.1 §6.9.9).** `Tolerance::lower: Vec<Tolerance<I>>` holds the
  frames related below a frame by `GEOMETRIC_TOLERANCE_RELATIONSHIP('composite', '', upper,
  lower)`; each frame is a geometric tolerance of its own (value, zone, datums, items), a chain
  of three nests. The writer writes every frame, each with its own validation property, then
  the relationships; `Pmi::counts` counts a frame as a geometric tolerance and a link as a
  composite one (`number of composite tolerances`, no longer 0), and the datum references and
  elements follow per frame. The reader chains the file's relationships: a frame below another
  is read with it, not as a tolerance of its own. What cannot be chained is listed, never lost,
  as `Skip::ToleranceRelationship` on the relationship or frame: a relationship that is not
  `composite` (`precedence`, `simultaneity`: not recommended), a cycle, a frame below two
  frames (read below the first in file order), a chain deeper than 16, and the frames and links
  below a frame that is itself skipped (its cause). Counts: the 22 composite tolerances of
  NIST stated by ctc_04, ftc_06, ftc_07, stc_06, stc_08 now equal the relationships read;
  stc_07 states 6 and reads 4, the two others being links of frames it skips (a centre of two
  faces, ruling Q-b), accounted by the skips.
- **Centre of several faces.** Unchanged by ruling Q-b: it stays the typed skip
  `CentreNotOfOneFace` (stc_07, 10 records); a record has no way to hold one centre of
  several faces, and one centre per face would be a different meaning.
- **Per-part counts and element figures, tested.** Two coverage gaps of slices 7-8 are now
  tests: a two-part assembly stating its counts per part (a wrong figure is found on its part
  only; the older `number of datum features` is the datums' figure), and `Omitted::Affected`
  at an accuracy no estimate can meet (each record listed once per element, the other figures
  and the counts written). A refusal of the integrator on a face (the `error: Some` path) is
  not exercised: no face of the test bodies makes it refuse.

## Slice 11: datum targets (12-10, area-step-pmi-5-2)

RP 4.1 §6.6. `Pmi::targets: Vec<Target<I>>`; a `Target` is a datum's letters, its number in the
datum (`A1`'s `1`) and a `TargetKind`:
- **Placed** (`PLACED_DATUM_TARGET_FEATURE`, Table 10): a `TargetShape` (`Point`, `Line`,
  `Circle`, `CircularCurve`, `Rectangle`, with their sizes in mm), a placement `at: Frame` (an
  `AXIS2_PLACEMENT_3D` named `orientation`: z the surface normal pointing away from the
  material, x the length direction), the features it lies on (`on`, a
  `FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`; a file may name none, as NIST ctc_05) and an
  optional `movable` direction (§6.6.4).
- **Explicit** (`DATUM_TARGET`, §6.6.2): `Area` or `Curve` with the items its usages name.
  Their geometry is supplemental, so they are read only: the writer refuses them
  (`step_pmi_target_geometry`).

A datum may have no feature and be established by its targets alone (NIST ctc_02: A, B, C and K).
The reader names its letters in `Pmi::on_targets`, and the writer makes the `DATUM` with the first
of its targets that writes. It is no record of its own. Without a target left it is gone, and what
names it goes too. Letters that neither a datum, a size nor `on_targets` gives stay unknown.

The writer writes each placed target after the datums and sizes (it relates to its `DATUM` by a
`SHAPE_ASPECT_RELATIONSHIP` named `datum target`), its placement and sizes in the
`SHAPE_REPRESENTATION_WITH_PARAMETERS` of a property definition on the target, and its
feature relationship. With validation properties it states what the target is, as RP 4.1
§10.1.2 asks for "the length or area of the target geometry": a circle's or rectangle's area,
a line's or circular curve's length, nothing for a point. `Pmi::counts` counts `number of
datum targets` (no longer 0) and each target as an element. New write refusals: `step_pmi_target_id`
(no number, or the datum's number twice), `step_pmi_target_movable`, `step_pmi_target_geometry`;
an unknown datum is `step_pmi_unknown_datum`, a size not positive `step_pmi_not_a_length`.

The reader reads the placement through the part 42 reader with the units of the representation
context, so a file in inches gives millimetres. A target skips with `TargetKind` (a
description outside the tables), `NoLetters` (no datum), `NoValue` (a size missing, or no
length and plane-angle units in the context) or `Broken` (no geometry or an unreadable
placement). All 21 NIST targets read (ctc_02 9, ctc_05 2, ftc_06 6, ftc_10 4 explicit areas),
and the files' own `number of datum targets` (ctc_02 9, ftc_06 6) now equal the targets read.

Tests: `datum_targets_of_every_shape_are_written_with_their_placement_and_read_back`,
`explicit_and_unplaced_datum_targets_read_and_the_rest_skip_with_a_cause`, six refusal cases in
`pmi_that_cannot_be_written_refuses_the_whole_write`, and the NIST census and counts tests
check the targets.

## PF6652 as built (12-22): a hole centre's axis

A distance from a hole's centre ended on a `CENTRE_OF_SYMMETRY` that only said which face it
derives from (ruling Q3). Q3 is retired: RP 4.1 §5.1.4 recommends that a derived item is also
placed in constructive geometry, and a reader that does not work out a cylinder's axis has nothing
else to measure from. The pin's route (`write_pmi`'s `centre`) is ported beside the derivation,
which stays: the cylinder face's axis (its frame's origin and z, in the part's coordinates and
millimetres) is an `AXIS1_PLACEMENT`, the one item of a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` in
the part's context; that is related to the representation holding the face's solid or sheet, and a
`GEOMETRIC_ITEM_SPECIFIC_USAGE` identifies the centre with the axis. Each centre has its own, as in
the pin. The reader is unchanged: a centre is its face's, whatever its own usage names.

Not claimed: that every hole dimension needs an axis. A size has none.

Test: `a_distance_from_a_holes_centre_ends_on_the_axis_its_centre_is_identified_with`, on a plate at
the origin and on one turned and moved off it. Two of the pin's faults in the same writer are in the
catalogue: bug:step-pmi-applies-to-star and bug:step-pmi-datum-name.

## The editions of AP242 (12-24, #422)

Which edition a file is in (the maintainers' decision of 12-24): with none named, the lowest that
holds everything that is written; nothing is left out to stay on a lower one. A named edition is
taken, also where a lower one would do. What it does not hold is left out, with what would be wrong
without it, and each is in `Written::omitted` with its cause (`PmiCause::Edition`, `DatumLeftOut`,
`DatumTargetLeftOut`); never the shape, which is all in edition 1. What no edition has a form for is
a record that does not write, whatever the edition. `WriteOptions::edition` is that choice
(`EditionChoice::LowestThatFits`, the default, or `Named`), `Written::edition` the edition taken and
`Written::needing` what in the file edition 1 does not hold, with the first edition that does.

The edition is in the identifier in `FILE_SCHEMA` and the year of the
`APPLICATION_PROTOCOL_DEFINITION` (`write/edition.rs`): `442 1 1 4` and 2014, `442 3 1 4` and 2020,
`442 4 1 4` and 2022, `442 7 1 4` and 2025. That year is in the file's second instance, so the
edition is settled before the first: what needs a later one is reported to `Needs` with the first
edition that holds it. What rests on a PMI record is in `write/pmi/records.rs`: a tolerance and a
datum target on their datum, a tolerance on each target of its datum; a size may be the datum. A
composite tolerance is one record.

No PMI record needs a later edition for its entities, because the writer has none that edition 1
lacks; some tolerances do for a word they have (slice 19).
Checked against the four long forms (MBx-IF's `ap242_is_mim_lf_v1.36`, `ap242ed2_mim_lf_v1.101` and
`ap242ed3_mim_lf_v1.152`, and ISO/TS 10303-442 ed-7's `mim_lf.exp`): of the names in `write.rs`,
`write/`, the tolerance kinds and `scx-p21`'s `part42::write`, 169 are entities, and each is in all
four with the same attributes in the same order. Two attributes have a wider type from edition 2 on
(`styled_item.styles` may be empty, `representation_relationship.rep_1` and `rep_2` may be a
reference), which what is written fits as it did. The schemas' rules were not evaluated.

**The check on one record needs edition 2** (Brett, D153, 12-25; PF8712). `property_definition.definition`
is a `characterized_definition`, which takes in a `characterized_item`, and with it a tolerance or a
`dimensional_size`, from edition 2 on; RP 4.1 §10.1.2 leaves both out for edition 1. The validation
property of one record (what it affects) is written on just these, on a tolerance always, as it states
the datum references even where there are none, and on a size or a pattern with a figure to state. So:
- With no edition named, one such property takes the file to edition 2 (`Element::Check` in
  `Written::needing`). Every file with a tolerance and validation properties is in edition 2 or later.
- In edition 1, named, the record is written without it and the loss is listed (`Omitted::Check`,
  `step_pmi_check_edition`). The strict option refuses the file.
- The properties on a datum, a datum target, a location and a size that is a datum's feature are on
  shape aspects or relationships of two, which edition 1 takes. They stay, as do the part's counts and
  its volume and area.
- Whether a size has a figure is measured before the file is begun (`write/pmi.rs`, `checks`), once.

Persistent identifiers need edition 4 (above). To come with a need of their own: composite layers
(edition 4), placeholders for drawn PMI (edition 3) and the default view (edition 2).

Tests: in `tests/write/edition.rs` a bare block, and an assembly with every kind of PMI and no
validation properties, are in edition 1 with none named, and in the one that is; with these properties
the assembly is in edition 2 (`a_check_on_a_tolerance_or_an_ordinary_size_needs_edition_2`, written and
read back in both). Without them the four files of the assembly differ in those
two lines only and `Protocol` reads the edition back; every entity in them is on the list read off
edition 1; and with none named the file is byte for byte the one written at 3e3dc89396
(`tests/data/plate_pmi.step`). `the_assembly_reads_back_as_given` reads that assembly back whole:
places, bodies, colours, layer, materials, part number and PMI. As no record needs a later edition,
`src/write/edition/tests.rs` says itself which one does and runs the whole write: what is left out,
with which cause, and that the file is byte for byte the one of the PMI without it.

## Records left out (12-24, #422)

A record that does not write is left out and listed, by default (`WriteOptions::unwritable`,
`OnUnwritable::LeaveOut`; the maintainers' decision of 12-24). `Refuse` is the strict option: no
file, and the first such record with its cause, also where it is only the named edition that does
not hold it. A fault in a body refuses with either. `Written::omitted` has every record left out
(`Omitted::Pmi { record, cause }`, by part), every set of datum targets that got smaller
(`Omitted::TargetSet`) and, before them, that none of a part's PMI is in the file
(`Omitted::WholePmi`). A caller that can hand on nothing but the file has to ask for `Refuse`.

- **Decided before the file is begun**, in two steps. `write/pmi/check.rs` finds what does not write
  in any edition, with the causes in the order they were, so `Refuse` names the record it named.
  What is left settles the edition, so a record that does not write never raises it; then what a
  named edition does not hold goes (`write/pmi/records.rs`). A record left out leaves nothing
  behind, a whole sphere's seam that only it was on included.
- **Whether an item has an entity** is read off the body (`topology::writable`): every face, and the
  edges and vertices its faces' loops run on, by the rule the write itself uses. The test
  `a_record_on_any_edge_or_vertex_is_written_or_listed` holds the two together.
- **What stays means what it meant.** A tolerance or a target whose datum was left out goes
  (`step_pmi_datum_left_out`), a size taking the datum it establishes with it. A tolerance to a datum
  one of whose targets was left out goes (`step_pmi_datum_target_left_out`): the targets are what
  establishes the datum (ISO 5459, ASME Y14.5), so with fewer it is another datum. The datum stays
  with the targets it has left, and the smaller set is listed; with none left it goes
  (`step_pmi_no_target_left`), or the file would say that the whole feature is the datum. Letters
  given twice count as left out for what names them, since which of the two was meant is not known. A
  composite tolerance is one record.
- **A target too large for its validation property** (a circle past about 1.5e154 mm, whose area is
  no finite number) goes with `step_pmi_target_extent`. Without the properties it is written.
- **The counts** are of what is in the file. A part none of whose records write has no PMI at all.
- **`plan(parts, root, options, cx)`** gives the same list, the edition and what needs it before
  anything is written. It is the write up to the header and the text, which cannot fail, so the two
  cannot differ; it costs what the write does less those.

Tests (`tests/write/left_out.rs`): for each way a record can fail (the cases of
`pmi_that_cannot_be_written_refuses_the_whole_write`) the file is byte for byte the one of the PMI
with the listed records taken out by hand, and the plan gives the same list. The two reasons
together, and that a record which does not write asks for no edition, are in
`src/write/edition/tests.rs`.

## Slice 12: what the reader does not keep is named (12-24, scx issue 421)

A record that was read used to drop in silence what it has no field for: a projected zone, a
free state, a statistical size. Nothing more is kept now, but the kinds of thing listed here are
named where the reader leaves them out. What it still leaves out unsaid is at the end of this slice.
The code is `pmi/losses.rs`.

- **`Read::partial`.** One `Partial { entity, lost }` for each thing a record that was read does
  not hold: the record's entity and a `Loss`, with the numbers where the file has some. `Loss` has
  the tolerance's modifiers but Ⓜ/Ⓛ, projected and non-uniform zones, affected planes, the unit
  basis, the disposition (Ⓤ) and the maximum tolerance; a datum reference's modifiers, with their
  value; a dimension's notes; and `Entity`, for a record of a complex instance or a zone definition
  that has no reading here (`RUNOUT_ZONE_DEFINITION`). One entry may have no record: two `DATUM`s
  of a part with the same letters are a `DuplicateDatumLetters` also where neither has a datum
  feature, so a caller cannot take every entry for one of a record.
- **`Skipped::lost`.** The same of an entity that was skipped. In stc_07 the four tolerances with
  its 8 projected zones are all skipped (a centre of several faces): the zones would be lost
  with them. `Read::losses` gives both lists. An entry is a loss of a record and not an entity of
  the file: a projected zone of two tolerances is two entries, and past a bound (below)
  `Loss::More` stands for what is not listed. A count of entries is a count of the file's entities
  only where neither happens, as in the NIST files, whose zones have one tolerance each.
- **More skips.** `Skip::Kind` names a dimension or tolerance the reader has no record for:
  `ANGULAR_SIZE`, `DIMENSIONAL_SIZE_WITH_PATH`, `DIMENSIONAL_LOCATION_WITH_PATH`, a simple
  `DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT`, `DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE` or
  `EXTERNALLY_DEFINED_DIMENSION_DEFINITION`, a
  `GROUP_GEOMETRIC_TOLERANCE_WITH_DATUM_SYSTEM_REFERENCE`, a
  `GEOMETRIC_TOLERANCE` of no kind (a frame below another too, `Broken` before).
  `Skip::Callouts(n)` is the file's drawn callouts, one entry with the first one's id. Its notes
  were one entry likewise (`Skip::Notes`) until slice 13 read them.
- **Zone names (RP 4.1 Table 13).** `within a circle` and `within a cylinder` are Ø, `within a
  sphere` SØ, the names between lines or surfaces a width. Any other name was a width before, which
  is wrong for a cone: it is `Zone::Unknown` and one `Loss::ZoneForm`. The names of zones that
  are not of one width give a `Loss::NonUniformZone` instead: `non uniform` is `Zone::Unknown`,
  the two between non-equidistant lines or surfaces are a width. A form whose
  name is `unknown` or the empty string is `Zone::Unknown` with no entry, as the file says no more.
  One whose name is not given (`$`), or a zone that leads to no form, is `Zone::Unknown` and a
  `Loss::ZoneForm` with an empty name: the file should say which zone it is and does not. The
  writer writes
  `Zone::Unknown` as `unknown`.
- **A range of values.** The limits a dimension states as values (`lower limit`, `upper limit`) are a
  `Loss::ValueRange` unless its deviations give the same limits, to 1e-6 mm or radians. Deviations
  that give others, a fit, or a tolerance the reader does not know leave them named. A length is
  never the same as an angle. Of a limit stated more than once, each value that the deviations do not
  give is an entry of its own, in any order of the set.
- **Affected planes.** By the name or the description of the relationship, from the zone or the
  toleranced feature to the plane, or from the plane to the zone.
- **Tolerance principle.** Only the two names of RP 4.1 Table 5 are one (`Loss::TolerancePrinciple`).
  Any other name of a dimension's value is a label, as CAD systems give their records, and no entry.
- **Datums by entity.** `PartPmi::ids` has the file's `DATUM` of each datum, of each datum reference
  frame by frame, and of each size and target that names one, in the order of the records. Two
  datums of a part with the same letters are told apart by it, and the pair is one
  `Loss::DuplicateDatumLetters`. The records themselves have letters alone: a record that is made
  and not read has no entity, and an application holds the same records for both. A record that is
  skipped or left out takes its ids with it; a reference whose datum is not there keeps its id, and
  `DatumIds::datum` finds none for it, where the letters would find the other datum.
- **`on_bodies`** takes the `Read` and gives an `OnBodies`: each part on the bodies with what was
  left out of it, and both lists.
- **One reading for each way of writing.** A datum, a datum system and its references, a value and
  its notes, a location and the links between them have the same reading as a simple instance and
  as a complex one, whose attributes are each in the record of their entity; the lists of RP 4.1
  may be one member without a list. Of an id two `DATA` sections define, the first is meant.
- **Not the same in each way of writing.** Two known deviations:
  - A placed datum target. Its angle unit (the measure of a conversion) and its placement (the
    `AXIS2_PLACEMENT_3D` with its point and directions) are read as simple instances only, so a
    file that writes them complex has the target skipped. With every instance of the 17 NIST files
    rewritten as a complex one, 17 identifiers put on placed targets no longer find their record:
    15 for the angle unit, 2 for the placement. Every other identifier finds the same one.
  - `DIMENSIONAL_LOCATION_WITH_NORMAL_CONSTRAINT`, `DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE` and
    `EXTERNALLY_DEFINED_DIMENSION_DEFINITION`. A simple instance names no more than its own kind
    and is a `Skip::Kind`. A complex one also names the location, the datum feature or the size it
    is, and is read as that.
- **Bounds.** Records share zones and datum systems, so the lists could grow with the product of
  two counts of a file. A record lists 64 losses, a text 200 characters, a file as many losses as
  it has entities and 1024 more; what is past that is one `Loss::More` for each record. The work
  is bounded too: a read looks at 16 times as many members of the lists that records share, so
  4000 tolerances on one zone of 4000 definitions are not 16 million looks.

What the 17 AP242 files of NIST have of these kinds
(`the_nist_files_say_what_the_records_do_not_hold` checks each file):

| what | number | files |
|---|---|---|
| modifiers but Ⓜ/Ⓛ | 24: free state 14, tangent plane 6, separate requirement 2, statistical 2 | ftc_07, ftc_08, ftc_09, ftc_11, stc_07, stc_08 |
| projected zones | 27 | ctc_04, ftc_07, ftc_09, ftc_10, stc_07, stc_09, stc_10 |
| unit basis | 5 | ctc_03, ftc_07, ftc_10, stc_07, stc_10 |
| unequally disposed | 3 | ctc_02 |
| dimension modifiers | 7: statistical 3, continuous feature 2, controlled radius 2 | ctc_05, ftc_06, ftc_07, stc_06, stc_07 |
| value ranges | 35 | ctc_01 2, ftc_07 1, stc_07 32 |
| value qualifiers | 3: average 2, maximum 1 | ftc_11 |
| tolerance principle | 4: independency | stc_07 |
| size as an angle | 1 | ctc_04 |
| notes (read since slice 13) | 96 | 13 files |
| drawn callouts | 840 | 16 files |

The value ranges are the ones to look at first: these 35 dimensions state their limits as an
`upper limit` and a `lower limit` beside the nominal value (RP 4.1 §5.2.4) and not as a
`PLUS_MINUS_TOLERANCE`, so they read as dimensions without a tolerance.

The records read stay (102 datums, 262 dimensions, 348 tolerances, 21 targets), as do the 21
entities skipped before: 12 centres of several faces, 5 without a value, 4 without an item.

Not named: the description text of a tolerance (stc_07 has 7 such as `4 COPLANAR SURFACES`), the
angle selection of an `ANGULAR_LOCATION`,
the qualification of a limit (`MEASURE_QUALIFICATION`), annotations outside a callout (the
tessellated ones of the ftc_08 `-tg` file), an affected plane whose relationship leads from the
plane to a toleranced feature, and all but the last of several `PLUS_MINUS_TOLERANCE`s or
`nominal value`s of one dimension.

## Slice 13: text notes (12-24, issue 425)

RP 4.1 §7.4, Figure 77. `Pmi::notes: Vec<Note<I>>`; a `Note` is its lines, each with the name of
the variable that holds it and its text, and a `NoteOn`: the part, items, or another record.

- **Written** as a `PROPERTY_DEFINITION` named `semantic text` on the part's shape, on a shape
  aspect of the items or on the record's entity (a datum's `DATUM_FEATURE`), with one
  `REPRESENTATION` of one `DESCRIPTIVE_REPRESENTATION_ITEM` for each line. No `GENERAL_PROPERTY`:
  the figure has none, and with one the property is a user attribute to a reader that does not
  know the name. Refused: a note with no text (`step_pmi_note_text`), on a record the part does
  not have or on a note (`step_pmi_note_record`).
- **Read** from the name, in any case. A property of a datum feature, dimension, tolerance or
  datum target that is read is on that record (of a frame below another, on the uppermost);
  one of any other shape aspect is on its items. An aspect the file gives no items at
  all is a note of the whole part, which is how five of the NIST files write their general notes;
  one of which only a part has items is skipped (`NoItems`), and so is a datum that is no record,
  a tolerance zone or a datum system (`NotePlace`): shape aspects without items, and no feature. The lines are
  the file's: two files part them by lines of `/n`, others
  put a whole note in one item, whose line breaks (`\X\0A`) part it into lines. The writer gives
  each line an item. New skips:
  `NoText`, `NotePlace`, and `TooManyNotes` past the lines and characters read, which are at most
  four times what the file holds (or 65536), so that notes sharing one long text do not multiply
  it.
- **Identified**: `RecordIds::notes` has each note's property, so an identifier can stand on a note
  and is read back on it (`FileTarget::Pmi`).
- **Carried** by `Pmi::map`: a note on a record keeps to it when its index moves, and is left out
  with the record's own refusal when the record is.
- **Left out** with the record it is on (`step_pmi_record_left_out`). A note on a tolerance or an
  ordinary size is a `PROPERTY_DEFINITION` on that record, which AP242 takes from edition 2 on
  (D153): it takes the file there, and is left out of a file named to be edition 1.
- **Counted** (§7.4.3, Table 17) by `Pmi::note_counts`, stated beside the counts of Table 22 for
  a part that has a note, all four then. A part without one states what it did before. A note is
  no semantic PMI element (§10.1.1).

All 96 notes of the 17 NIST AP242 files read, every line of them: 14 on the part, 72 on items,
10 on a record. stc_08 states its 3 notes as
"on PMI": each is on a shape aspect described `NOTE`, made for it. `check` counts such a note so,
and its figures agree.
ctc_01 has two texts more, in properties without a name on an aspect described `NOTE`: they are
not the practice's form and are not read as notes.

Tests: `crates/scx-step/tests/write/notes.rs`, and the unit tests of `pmi/part.rs`.

## Slice 14: surface texture and welds as text (12-24, issue 425)

The recommended practices give no entity for a surface texture or a weld symbol; the CAx-IF PMI
Unicode String Specification 1.0 gives the text of one (`SRFMRR\w\w\wTURN\w0.8 / Ra 3.2`), and
such a text travels as a note.

- **Text and zones.** `pmi::symbol`: `Symbol::parse` gives the keyword's letters (the
  process and extent of a surface texture; field, all around and reversed of a weld) and up to
  four zones, each line by line in pieces: text, groups (`\u`) and fractions (`\v`).
  `SurfaceTexture::method`, `parameters` and `lay`, and `Weld::arrow_side`, `other_side` and
  `tail` name them. `Symbol::text` writes the text it was read from; only a line break becomes
  `\n`, and `SRFMMR` of the table of keywords the `SRFMRR` of section 7.4.2.
- **Values.** `SurfaceTexture::values` takes each line of the parameters apart: lay, cut-off, name,
  value and number of sampling lengths (`0.8 / Ra 1.6 / n=3`). A line of another form is `None`
  and stays in its zone. The specification gives no units, so none is claimed. Its examples of
  section 7.4 have the parameters last of three zones, where its layout has them fourth; the
  third of three is taken for them only if it has a value that reads.
- **Weld signs.** `Zone::welds` finds the signs of the table in section 8.8 (`WELD_SIGNS`). One
  of plain characters (`Y`, `=`) is a sign only where it is all of its line. `⩗` (U+2A57) is the
  table's bevel butt; the V-butt is `⌄` (U+2304).
- **Written and read** as a `Note` (`Note::of_symbol`, `Note::symbol`): nothing new in the file.
  A text that starts as a symbol and is none stays the note it is, with the cause.
- **Only drawn.** `pmi::symbols::drawn` gives the texts a file states only as the `equivalent
  unicode string` of a drawn annotation (RP 4.1 §10.2.3.3.1), to the character, with the `Kind`
  its geometry is named (Table 18: `surface roughness`, `weld symbol`, `general tolerance`) or
  else its keyword's, on the features the annotation is linked to. One on a
  feature that is not read whole is listed as skipped, not put on the part. They are apart from
  `Pmi::notes`, as they are no `semantic text` and the file's counts leave them out.
- **Edge conditions** (ISO 13715) have no text form in the specification: they are notes.

No NIST file has a surface texture or a weld, so only the specification's own examples and
files made in the tests check this.

Tests: the unit tests of `symbol.rs` (the examples that keep to the rules, every designator, lay
and weld sign, 50,000 random texts) and `crates/scx-step/tests/write/symbols.rs`.

## Slice 15: general tolerances (12-24, issue 425)

- **Of the dimensions** (RP 4.1 §4.1, Figure 3; ISO/TS 10303-1052). `Pmi::general: Vec<General>`:
  the document with the values (`ISO 2768-1`), the class that applies (`m`) and the values as
  `Cell`s, each for a range of sizes, a number of decimal places or of significant digits, with
  the deviations of a length or an angle. Written as an unnamed property of the part's shape, a
  `default tolerances` representation with the `tolerance class`, a `DEFAULT_TOLERANCE_TABLE`
  that a `general tolerance definition` relates to it (the table first, its rule WR2), and the
  standard as a document applied to the property. The figure's own case, every value to three
  decimal places, is a cell without deviations (`General::decimals`). The schema has no such cell:
  `default_tolerance_table_cell` asks for significant digits or a range of sizes (WR3), which a
  cell of decimal places never has, with deviations or without, and for deviations (WR4). The
  practice is followed, nothing is made up, and the record is listed as `Omitted::Rule` with
  `PmiCause::GeneralPlaces`; with `OnUnwritable::Refuse` the file is refused. The reader takes the table on the property itself and either order of the relationship. One that
  cannot be read whole is skipped whole: half a table would give a dimension the wrong tolerance.
- **Of the whole part** (RP 4.1 §6.3, "applies to all surfaces"). `Pmi::overall:
  Vec<Tolerance<I>>`, geometric tolerances without items, on the `PRODUCT_DEFINITION_SHAPE`.
  They were skipped as `NoItems`. They are in a list of their own because every record of
  `Pmi::tolerances` has an item. Counted with the geometric tolerances; no affected area is
  stated.
- **"Unless otherwise specified"** (RP 4.1 §6.3). `Pmi::unspecified: Vec<Tolerance<I>>`: the
  writer collects the faces that have no tolerance of the same type into a
  `COMPOSITE_GROUP_SHAPE_ASPECT`, an aspect for each; items given are written as they are, so a
  caller who means another set lists it. The type is the `ToleranceKind`: a box with a flatness on
  one face has a general profile for all 6, one with a surface profile there for the other 5, and
  a line profile is not a surface profile. The issue asks for the faces without any tolerance; the
  practice's rule is built, as others read the file by it, and by the narrower one a face loses
  the general tolerance without a word. `check_unspecified` holds the group against the part's
  imported bodies by the same rule and reports a face that is missing or named twice. The practice
  gives the group no mark, so the writer names it `unless otherwise specified`; another system's
  group reads as a tolerance of its faces. A frame below has the group too where it is of the
  type of the frames above it and none of them lists faces. Another type leaves out other faces,
  and a composite tolerance refines one characteristic (§6.9.9), so without a list such a
  tolerance is left out by name (`step_pmi_group_kind`).
- **Left out of a file** with their datum, as other tolerances (`Pmi::unspecified` and `overall`
  rest on one too). A face whose own tolerance was left out stays out of the group: a general
  tolerance would replace what was asked of it. Their validation properties need edition 2 of
  AP242, as a tolerance's do (D153); the table and its class do not.
- **Refused:** `step_pmi_general_empty`, `step_pmi_general_cell` (a range or deviations not finite
  and in order, or none where needed), `step_pmi_overall_items`. New skip: `TooManyTolerances`.

The two NIST tolerances of a whole part read: ftc_07 (a profile of 0.06 in) and ftc_10 (1.5 mm).
In all 714 of 731 records read. No NIST file has a table of general tolerances, so files made in
the tests check that part.

Tests: `crates/scx-step/tests/write/general.rs`; for slices 13 to 15 together,
`crates/scx-step/tests/write/assembly.rs` (two parts of one shape, one placed twice and turned,
each with its own notes, symbol and general tolerances); the NIST census counts the tolerances of a whole
part beside the others.

## Slice 16: the PMI a file draws (12-24, #426)

`scx_step::callouts` reads the graphic presentation RP 4.1 §7-9 describes, beside the semantic
records of `scx_step::pmi`: each callout (`DRAUGHTING_CALLOUT`, or in AP203 and AP214 files the
annotation occurrence that stands for one), what it is drawn with, the annotation planes it lies
on, its links and its placeholders. It is not on the import's path: a caller asks for it.

- **What is drawn.** Polylines, circles, trimmed circles and lines and composite curves of them
  (arcs stay arcs), the boundaries of filled areas, and tessellated line strips and triangles where
  their placement puts them. Characters, symbols and pictures are not read (§7.1 puts them on
  hold) and are listed.
- **Links** name the PMI record, shape aspect, property or part by the file's entity id
  (`Link::definition`). The items of a linked aspect come from the same walk `pmi::read` uses.
- **To the record.** `pmi::Read::records` has the record of each entity (`PartPmi::ids`), so a link
  finds the record it names. Of the NIST files' links to dimensions, tolerances, datums and targets 980 find
  theirs; 19 name one that is not read.
- **To a component** (§9.3.4). `Read::paths` has the occurrences a `COMPONENT_PATH_SHAPE_ASPECT`
  goes through, checked to lead from one to the next, and `Read::components` the instances of the
  product tree they end at. No NIST file has one; the test is an assembly this crate writes.
- **A callout's part** is the one its links lead to, else the one part whose shape its models map,
  else the one part of its context.
- **For a display** `Drawing::polylines` and `Drawing::areas` give lines and triangles within a
  distance the caller chooses. Boundaries that cross are refused, not guessed.
- **Figures** (§10.2.3.1-2). `callouts::figures` compares what a file states of each annotation
  (lengths, areas, numbers, centres) with what is read. The NIST files state 1026; all agree but
  the lengths and centres of ten callouts of ctc_05, which leave out what fills a leader's end.
- **Placeholders** keep edition 3's leader lines with their symbols and faces.
- **Not guessed.** A representation with no units draws nothing unless the caller assumes them.
- **Units of tessellated drawings.** Their coordinates are plain numbers (§8.2): the unit is that of
  the `TESSELLATED_SHAPE_REPRESENTATION` that lists the occurrence or its set, else the model's.
- **Bounds.** A file may name one curve, point list or aspect any number of times, so points,
  triangles and items each have a budget for the whole read, asked before memory is taken. So have
  the entries of the lists, a shared list counted before each walk, whatever comes of its entries.

- **As landed.** `callouts::read_until` takes a stop: a callout or aspect after it is listed as
  cancelled. What several callouts share and does not read is listed once for a cause, but for a budget that is used up. A list with
  something that is no entity is listed. Whose shape a representation is follows the product
  tree's own relationships, however many. A solid, shell, face or wire that an annotation names
  stays a mesh of the part: the callouts read none.
- **A long shared style** is walked once and its references kept, so that a file cannot make the
  import walk it for each item. No colour is lost for it: a search ends after 64 entities, not
  after a number of references.

Found on the way: the walk from an aspect to its items was recursive, so a chain of 200 000
composite aspects overflowed the stack of `pmi::read`; it is a loop now, with the same order.

**Census** (`tests/callouts/corpus.rs`, the 22 NIST files with PMI): every callout, plane,
placeholder, leader line and link is read, against the files' entity counts. The drawings are
checked against figures the files state: 223 numbers of segments (equal), 290 tessellated lengths
and 41 areas (within 2e-5, the rounding of the files' coordinates), 20 polyline lengths of ctc_05
(exact, but for the filling of ten leader ends that its writer leaves out). What the files get
wrong and is read all the same: a line spacing of 0 (ctc_02, 17), a leader line of one point
(stc_08, 14; the schema asks for two).

## Slice 17: saved views (12-24, #426)

`scx_step::views` reads the saved views of RP 4.1 §9.4 on the callouts of slice 16: a `View` is a
camera and the `DRAUGHTING_MODEL` that lists it; a `Model` is what is shown (callouts,
representations, components hidden or restyled here), with or without a camera, the global one
marked.

- **The name** is the `MODEL_GEOMETRIC_VIEW`'s, else the camera's; `Views::unique_names` follows
  the practice's import rule (the model's name, then letters).
- **Two setups of a camera.** AP242 files put the eye at the origin and look along +z. The AP203
  files give no view plane distance and have z point to the viewer (ISO 10303-46). `Camera::looks`,
  `up` and `right` answer for both; seen from the eye, x of the practice's system is to the left.
- **A section leaves the side a plane's normal points to** (§9.4.3); unions, intersections and
  nests of them are kept as they are. `View::keeps` answers for a point.
- **`Views::shown`** gives the bodies and meshes each model shows as places in the product tree and
  among the built bodies: those the mapped representations list; all of a part's where its own
  shape is mapped and lists none (most NIST files), and an assembly's components (§9.4.2.3);
  without what an override hides on its way through the assembly, or an `INVISIBILITY`. Of the NIST
  files' 140 views 130 say what they show.
- **`Views::unshown`** lists the callouts in no view: 61 in the NIST files.
- **`views::counts`** compares what a file states (§10.2.1-2) with what was read: numbers of
  views and annotations, the scale, and the camera's mapping.
- **Bounds.** Sections have 100 000 parts together and are 32 deep; the paths and styles of the
  overrides, the camera names and the stated figures have a budget too, as many models or
  properties may name one.

What the NIST files state, 141 counts, 39 scales and 33 mappings, is what is read, except:
ctc_05 states 10 views and has 2, stc_09 13 and has 5; ftc_07 and stc_06 state the scale with the
window's whole diagonal, twice the practice's figure (28 views). Two readings of the text were
settled by the files: all 33 mappings are stated out of the view reference system, not into it as
§10.2.2.3 says, and in three of the four files from the target instead of the eye; and an
annotation given as a drawn callout and, of the same name, as a placeholder is one annotation
(stc_06, stc_07).

## Slice 18: writing drawn PMI (12-24, #426)

`WriteOptions::drawn` takes the drawn PMI of a part (`scx_step::write::drawn`): annotation planes,
callouts with drawings and placeholders, their links to the part's records, items or whole shape,
and saved views with sections. It is an option as the face names are, not a field of `Part`, so
no caller's `Part` changes; with none given a file is the same to the byte.

- **Left out and listed, or refused**, as `WriteOptions::unwritable` says for the records too.
  Every piece is checked before the first instance; what does not write is in `Written::omitted`
  with its place and one of 18 causes. With a plane go its callouts. A placeholder and the mark of
  a default view go alone where the callout is drawn and the view stays. A placeholder whose record
  is left out goes too; a drawn callout stays and loses the link, which is listed
  (`Omitted::DrawnLink`).
- **Editions.** A placeholder asks for edition 3 (RP 4.1 §7.2.2), a default view for edition 2;
  a named edition without them leaves them out. `MODEL_GEOMETRIC_VIEW` alone asks for none: it is
  written from edition 2 on, and in edition 1 the view's name is on the camera, as before practice
  4.0.12.
- **The schema before the practice's examples**, as in slice 5: an annotation plane has a fill area
  style or, on a box, a curve style (WR3), not a null style; the mapped shape has no style (WR2 of
  `DRAUGHTING_MODEL`); a placeholder for a datum is linked to the `DATUM`
  (`md_pmi_name_and_type_correlation`), a drawing to the datum feature; model names are unique
  in the file (UR1); nested unions and intersections are flattened to two elements or more.
- **Polylines or triangles** are the caller's choice for each drawing: one with triangles is
  tessellated with its lines. The practice asks for one of the two in a file.
- **Stated:** the numbers of annotations and views, those of each view by kind, and the scale. Not
  the camera's mapping: the practice's text and the files that state it disagree (slice 17).

Tests: `tests/write/drawn.rs`; among them the drawn PMI of the 22 NIST files written again and
read back with the same lengths, areas and places.

## Slice 19: complete geometric tolerances, read and written (12-24, scx issue 423)

Everything slice 12 names of a tolerance has its place in the record now, so what that slice says
of modifiers, projected zones, unit bases, dispositions and zone names is what is past a record's
bounds or cannot be read. The types are in modules of their own in `pmi/` (`modifier.rs`,
`datum_modifier.rs`, `zone.rs`, `per_unit.rs`, `contradiction.rs`). `pmi/held.rs` reads what a
record holds; `losses.rs` asks it and names the rest, so the two cannot drift apart. The writing is
`write/pmi/tolerance.rs` and `write/pmi/centre.rs`; `write/pmi/check.rs` says before the file is
begun which tolerances write.

- **Modifiers.** `Tolerance::modifiers` and `DatumRef::modifiers` are sets that take the place of
  `material`: the 34 of RP 4.1 Table 14 and the ten of edition 4 (`ToleranceModifier`), the 22 of
  Table 15 (`DatumModifier`), one with a value (`DATUM_REFERENCE_MODIFIER_WITH_VALUE`, 4 kinds), and
  `Other(word)` for a word of neither, written back as it is. `material()` gives Ⓜ or Ⓛ. Two
  words of Table 14 are not the schema's (`..._WITHOUT_CONTRAINT`, `TOTAL_RANGE_DEVIATION`): the
  schema's are written, both are read.
- **Zones.** `Zone` has a value for each name of Table 13 and `Named` for any other, so a name
  reads and writes as itself; `is_diameter()` and `is_spherical_diameter()` say which are ⌀ and
  S⌀. This narrows slice 12's reading, which made the names between lines or surfaces a `Width`:
  `Width` is now only a tolerance with no zone.
- **On the zone.** `projected` is a list, as stc_07 has zones with 2 and 4 projections, one for
  each hole; the feature a zone projects from may have no item, as ctc_04's. `affected_planes` are
  a frame or a line of two points (Figures 53 and 54). `non_uniform` is the zone definition, which
  AP242's rule `non_uniform_zone_definition_constraint` has on the form `non uniform` alone; with
  another it stays a `Loss::NonUniformZone`. All three need a zone: on a `Width` they are refused,
  name the form, if only as `Unknown`.
- **On the value.** `per_unit` (a length, square, circle, rectangle, cylindrical or spherical area), `unequal_mm` (Ⓤ),
  `upper_limit_mm`.
- **All over** (RP 4.1 §6.3) is a tolerance of `Pmi::overall` (slice 15), and holds all of this but
  Ⓐ, as the whole part has no derived feature. So does one of `Pmi::unspecified`, whose group has a
  member for each element where a modifier takes them one by one.
- **Contradictions.** `Tolerance::contradiction` finds what excludes itself (Ⓜ with Ⓛ, a modifier
  twice, an upper limit without a material condition or not above the value, a size that is
  none). A tolerance with one does not write (`PmiCause::Contradiction`). One that is read has
  none: as slice 12 has it, the record keeps the first of Ⓜ and Ⓛ and the other is a loss, and so
  is an upper limit that has nothing to limit.
- **A centre of several faces** is an item of its own, `CentreOf(faces)`, which replaces the skip
  that ruling Q-b kept: it is one centre of the faces together, not one of each. It reads from one
  feature of several faces, a composite one, or a relationship to each (before, the last of
  several relationships was taken for the whole). Written, cylinders about one axis have that
  axis and faces on two parallel planes the plane half way (the x-y plane of a placement, as
  Figure 54 gives one), held to the body's resolution at the faces' corners; any others do not
  write (`step_pmi_no_centre`), nor does one of fewer than two faces or of one twice, which would
  read back as another item. Several centres and nothing else are one feature too (stc_07 tolerances a pattern of holes by their axes), written as a composite
  group of each one's aspect; a centre beside a face still does not write. `Item`, `On` and
  `FileItem` are not `Copy` any more, as the item has a list.
- **Bounds.** A record holds 64 modifiers, projections and planes at most and words of 200 bytes;
  what is past that is a `Loss`, as are the parts that cannot be read whole. A longer word or zone
  name does not write. An entity that is skipped has no record, so all of it is said, as before,
  its non-uniform zone also by the form's name.
- **Zones that tolerances share** are read once (`pmi/held_zone.rs`). The faces of their projections
  are charged to the read's visits (16 for each entity and for 1024 more), when they are read and
  for each tolerance they are handed to; a tolerance past that has none of its zone's projections
  and planes, and the loss list names them or ends in `Loss::More`.
- **A feature's items** (`pmi/items.rs`) are found with no recursion, each aspect once. A centre has
  a set of faces of its own, as centres of one group may share faces; with that a feature could ask
  for the product of two counts, so one that looks at more items than the file has entities and 1024
  more is skipped (`Skip::TooManyItems`). A zone projects from a feature that names nothing only
  where nothing at all is found; one found in part is a `Loss::ProjectedZone`.
- **All features of a read** look at 64 times as many aspects and items as one may: any number of
  records may be on one feature of thousands of faces, and each has them all. The lists of the datum
  systems come out of the same room (each reference with its modifiers), as any number of tolerances
  may name one system and a list may repeat a reference. A list is counted before it is gathered or
  gone through. A record past the room is skipped (`Skip::TooManyItems`), so no datum system is read in
  part.
- **Another part's.** A tolerance to a `DATUM` of another part, where its own part has one of the same
  letters, is skipped (`Skip::DatumReference`): the letters would name that one. A part has the
  `DATUM`s that say they are of it, and those that a feature, a size or a target of it establishes,
  whichever part they say, as the record is of the part of that feature. Two of a part with the same
  letters are a `Loss::DuplicateDatumLetters`, both read. Without one it is
  read, as NIST's ftc_09 #11143 is, and `FrameIds::datums` has the `DATUM`. A composite
  tolerance's lower frame on another part is skipped too (`Skip::ToleranceRelationship`).
- **A datum system's name** is its references, numbered (`A-B #2`) where another system has that name:
  the datum `A-B` and the common datum of `A` and `B` are two systems.
- **`boundaries`** of a zone definition, which §6.9.2 says is not used, is a `Loss::ZoneBoundaries`.

`unused.rs` knows the entities that are read now, so an import no longer lists them as content no
reader takes; of construction geometry that is only the line of an affected plane.

**The edition each needs** (`write/pmi/tolerance.rs`, `first`; read off the long forms named in "The
editions of AP242"):
- 15 of the 34 modifiers are in edition 1's `geometric_tolerance_modifier`, all from edition 2 on
  (the 19 of ISO 1101:2017: Ⓐ, UF, the associated and the reference features, T, P, V, Q). All 22
  of a datum reference and the kinds of value are in edition 1.
- Ten zone names are in edition 1's `tolerance_zone_form_name_constraint`, nine more from edition 2
  on. A name of no table is in no edition's; the practice allows it (§6.9.2), so it is written and
  asks for none. `symmetrical_to` is no such name: edition 4 has it as a kind of
  `directed_tolerance_zone`, with its own datum system.
- Edition 4 has ten more modifiers (`continuous_features`, `offset_zone`, ...), each with a type of
  its own, which asks for edition 4. In a file of a lower edition by its name the tolerance is left
  out and listed (`PmiCause::Edition`), never written without the word. RP 4.1 does not have the ten,
  so their symbols are not from its table: CF, SZ and OZ (the offset by an unspecified length too),
  `EACH ELEMENT` and `INDIVIDUALLY`; the other four give their word. An `Other` with one of the ten
  words is a contradiction now, as one with a word of Table 14 (`pmi_not_a_word`). Any other word, of
  a tolerance or a datum reference, is in no edition: it is read and held, and written it would make
  a file that is in none, whatever edition it states. The tolerance is written without it, the list
  says so (`Omitted::Modifier`), and the strict option refuses the file
  (`step_pmi_unknown_modifier`).
- Ⓐ: `geometric_tolerance_with_modifiers` WR1 asks for a product definitional feature in editions 2
  and 3 and for a lone `CENTRE_OF_SYMMETRY` in edition 4. So Ⓐ on faces asks for edition 2 and on a
  centre for edition 4. In a file of edition 4, named or taken there by another record, Ⓐ on
  faces is left out and listed (`step_pmi_modifier_rule`); written, it would break that rule.
  On several centres or on the whole part it fits no edition's rule and does not write
  (`step_pmi_modifier_rule`).
- `EACH_RADIAL_ELEMENT`, `EACH_ELEMENT` and `INDIVIDUALLY`: edition 4 has one of them at most (WR4),
  on a `COMPOSITE_GROUP_SHAPE_ASPECT` (WR3), which has two components or more. On several items such
  a group of one aspect each is written, in every edition; two of the three do not write, nor do the
  last two on one item. `EACH_RADIAL_ELEMENT` on one item stays on a `SHAPE_ASPECT`, right in the
  editions 1 to 3; in a file of edition 4 it is left out and listed, as Ⓐ on faces.
- The elements those three take one by one: `Tolerance::element_sizes` says how many items each has
  (two slots of two faces are `[2, 2]`), empty where each item is one. They are read off the
  components of the group and written as one component each; a feature that is no group is one
  element. An item that two elements share is in the items of each. One element of several centres
  does not write: its group would be the one whose centres are an element each.
- A tolerance that no edition holds by its rules (Ⓐ on faces with a word of edition 4) is left out
  before the edition is taken, so that it takes the file nowhere.
- Everything else (projected and non-uniform zones, affected planes, unit bases, Ⓤ, upper limits,
  all over, centres) has the same entities and attributes in all four. Only these rules were read;
  the rest of the schemas' rules were not evaluated.

NIST: tolerances 348 -> 360 of 362 (10 on a centre of two faces, 2 all over; what is left are
ftc_06 and stc_08, one without an item each), datums 102 of 102, targets 21 of 21. The rows of
slice 12's table for modifiers, projected zones, unit basis and disposition are empty: the
records hold the 24, 27, 5 and 3. `the_nist_files_tolerances_hold_what_they_say_and_write_again`
checks these, the issue's eleven named values, and that what every tolerance of the 17 files says,
put on a face of a block in place of its own items, is written and reads back equal. The files' own
centres are not written back there; `a_centre_of_several_faces_is_written_with_its_plane_or_axis`
does that on bodies of its own.

**A tolerance's filter** (12-26). A `GPS_FILTRATION_SPECIFICATION` (from edition 2 on; the words
of its filters from edition 4 on) has what it is
of as its first attribute, a tolerance, a shape aspect or a property, and a list of `GPS_FILTER`s as
its second; each of these has a word and a list of measures. One of a tolerance is a `Loss::Filter`
of that tolerance, read or skipped, for each filter: the specification, the filter, the word and the
values that are lengths, in mm. One that names no filter, or something else, is one entry without a word, and no
reference is followed past the values, so a ring ends there. The lists count as looked at, as all
that records share. The schema does not say which measures each word requires or what
each position means. The reader keeps the original records available to `nets`. A filter of the
feature or property is independent of one attached directly to the tolerance.

**Reading the filters of a frame (issue 937).** The
[AP242 edition 4 EXPRESS long form](https://standards.iso.org/iso/ts/10303/-442/ed-7/tech/express/mim_lf.exp)
(`gps_filter` and `gps_filtration_specification`) gives the two lists their order. The hand-written
`gps_filters` fixture uses a tolerance with modifiers as the specification's first attribute.
Its second is a list of filter references. Each filter has a type and a list of
`measure_with_unit` references. The inverse owner adds no field to the file. The examples use
`GPS_FILTRATION_ENUMERATION` with `GAUSSIAN` and `CUTOFF_LENGTH`. Each length takes its
unit from its own measure. A position in the list alone gives no basis for calling that
length a nesting index.

`FrameIds::filters` belongs to the source frame, including a lower frame. An empty list
means no specification was stated for it. A broken reference or an unrecognised type gives
`FilterKind::Unread` on that frame. An unread parameter keeps its place. `Loss::Filter` still
identifies the original records that need to be preserved or replaced.

The limit of 64 losses per record does not limit the frame's filters. The reader allows
`16 × (entity count + 1024)` entries across the file and as many measures separately.
Where a measure list does not fit, the entry keeps its references and kind with
`truncated` set. A shorter list later can still fit. Past the entry limit each
specification keeps one such marker, for its first omitted reference, so a long list never
hides the specification after it. `FrameIds::filters_truncated()`
reports either limit on the affected frame, independently of `Loss::More` on the report.
A filter or a measure that many name is read once for the file.

**Writing the filters of a frame (issue 937).** Set `Tolerance::filtration` on each frame.
For a new requirement the default is `Filtration::None`. After `on_bodies`, a frame with
filters has `Filtration::FromFile` with the file (`FileId`, that of its nets), its entity
number and the ids of all its specifications, also of those past the reader's limit.
Several filters in one specification count only once.
An unchanged specification can travel in a net mapped to that frame. If even one is
missing, for instance after `KeptNets::only`, the writer reports the loss on that frame.
The other nets still write unless strict export refuses the file.

A frame takes the specifications it asks for and no others. The same numbers in another file
are other records: a net of that file, one of another frame, or the same one handed in twice
is left out and listed (`NetCause::OtherFilter`), and strict export refuses it.

`FromFile` is of the frame and not of its value. A tolerance whose value alone is edited keeps
asking for its filter, and so does a copy of a tolerance: the file's record goes to the
frame it was on, and the copy is listed as having lost its filter. Set `Filtration::None` on the
copy for a requirement without a filter, or `Filtration::Filters` for one of its own.

For an edit, take the corresponding `FrameIds::filters`, change the ordered parameters and
supply the whole list as `Filtration::Filters`. For example, replace the length at the
chosen position with `FilterParameter::Length` made with `FilterLength::from_mm(1.0)`.
Use `GpsFilter::new` to author a filter without source references. An empty replacement
list removes the condition. The old specification no longer applies, even if its net is
handed back. A different net that needs that specification is reported separately.
A second frame can still keep the filter and measures it shared with the first.

AP242 edition 4 takes the two types above with nonempty lists of lengths. Editions 2 and 3
have both entities, but their `gps_filtration_type` selects a `geometric_tolerance_modifier`
alone: `gps_filtration_enumeration` is not in their schemas (v1.101, v1.152). So a typed filter
needs edition 4, and a net with one too (`Net::edition`). The
writer emits one measure per parameter in millimetres, one record per filter and
one specification per consecutive group with the same source specification on that
frame. This preserves order within the two lists. A source number never selects the
value to write. Each frame gets its own references, including a lower frame.
No claim is made about a filter's application to measurement data.

The filter has its own edition need. In editions 1 to 3 the tolerance can remain in the file
without its filter. A missing, unread or truncated list also leaves the entire condition
out, including any readable prefix. In each case `plan` and `write` give `Omitted::Filter`
with the part, record and frame. With `refusing_unwritable` the same cause refuses the
file before the first instance. The tests in `tests/write/filters.rs` reparse the text,
check the owners of the three 0.020 mm requirements and look for the old 0.8 mm
measure even among records no longer referenced.

`gps_filter` WR1, the same in editions 2 to 4: on a tolerance with modifiers, one of them has
to be a reference feature (eight words), total range, peak height, valley depth or standard
deviation. A filter beside other modifiers alone is written and listed as
`Omitted::Rule` (`PmiCause::FilterRule`), and strict export refuses it. The modifiers are those
that go out, so this holds for a filter given by its values and for one that goes back in its
net, also where only some of the frame's specifications do. The records of the net are not
looked at.

**Modifiers of a common datum (issue 423, after slice 4).** The modifiers on a
`DATUM_REFERENCE_COMPARTMENT` whose base is a `COMMON_DATUM_LIST` belong to the whole
list. They read and write as `Compartment::modifiers`. Each `DATUM_REFERENCE_ELEMENT` keeps
its own modifiers on its `DatumRef` in `Compartment::references`, in list order. In the system
name, `(A-B)(M)` puts Ⓜ on the common datum and `A-B(M)` puts it on B. A single datum still
takes its modifiers on its reference alone. For callers, `Compartment::new(references)` replaces
`Compartment(references)` and `DatumRef::into` still gives one compartment. A modifier of the
whole list that cannot be kept has empty datum letters in the loss or omission report. A list of
one element, which the schema does not allow, still reads as its one datum; with modifiers of the
list's own beside it, or with no element at all, the tolerance is skipped as `DatumReference`.

**Zone definitions and directions** (scx issue 423). ISO 10303-442 imports the geometric
tolerance MIM (ISO 10303-1051, WG12 N11243). The attribute order and types follow the
shape tolerance schema (ISO 10303-47, WG12 N10087 and N11259).

- Each projection keeps its own optional offset in mm. The offset can be zero or negative.
  Its unit need not be the projected length's. A bad offset is listed beside the projection.
- A directed or oriented zone (edition 2 onward) names a datum system independently of the
  tolerance's. The datum ids of the zone follow the frame's in `FrameIds::datums`. The directions
  `ANGULAR` and `SYMMETRICAL_TO` need edition 4. An angular *orientation* takes an angle in
  radians, and no other orientation takes one (WR1).
- A runout definition has an angle in radians and may name a relationship between two features.
  The two ends keep their roles through item mapping. An unreadable reference costs the whole
  definition and is listed. So does one whose relationship is of one more kind. The second end is
  no component of the first, though `composite_shape_aspect` takes every feature it relates to for
  one: the reader keeps the relationships that orientations name apart. Both ends are aspects of the
  tolerance's part, whichever part the zone says it is of; for another tolerance on the zone the
  definition is a loss. For the items they lead to, through a group, a centre or a
  representation, the reader rejects explicit conflicts under the dimension reader's ownership
  rule: a member or a usage of another part. A representation with no owner recorded, or one
  shared with this part, is accepted; that every face is this part's alone is not checked.
- The reader takes 64 definitions of a zone, all kinds together, and 64 planes it lies by. A
  tolerance with more is not written (`PmiCause::TooManyZoneDefinitions`). Boundaries still give `Loss::ZoneBoundaries`. Reading each end
  and copying its items for each frame count against the same budget as projections.
- Edition 1 has runout definitions and projected offsets. The existing edition check omits
  a frame needing a later edition with its whole tolerance, or refuses the write in strict mode.

**Unit areas** (scx issue 423). The [AP242 long form, WG12 N11521](https://github.com/usnistgov/UUID/blob/aedcd2202684429c3330e29e53d964cc54f1186e/ap242_schema/mim_lf.exp#L19116-L19152)
requires two sizes for a rectangle, a cylindrical area or a spherical area (WR1). The reader
checks the measure types, their values and their units. A rectangle has two lengths, a
cylindrical area a length and a plane angle, and a spherical area two plane angles (WR2–WR4).
A measure that names no kind of its own (a plain `MEASURE_WITH_UNIT`, a representation item) is
what its value and its unit say; one that names another kind than its value is refused. A circle
and a square have no second size: `$`, `*` or nothing at all.
Lengths are in mm and angles in radians. A spherical area needs an oriented zone that names
this tolerance and has its own datum system (WR5). A directed zone does not qualify.

An invalid area skips its tolerance (`Skip::UnitArea` or `Skip::SphericalZone`) with
`Loss::UnitBasis`. Keeping just the magnitude would apply it to the whole feature. The two
curved areas need edition 2 or later. An export to edition 1 lists the omitted tolerance or
refuses the write in strict mode. A tolerance's description text is still neither held nor named.

## Slice 20: what a dimension says beside its value (12-24, scx issue 424)

The records have fields for it, the reader fills them and the writer writes them, by RP 4.1. The
types are in `pmi/dimension.rs`, `dimension_modifier.rs` and `format.rs`, the code in
`pmi/dimensions.rs` and `write/pmi/dimensions.rs`.

| field | what | RP 4.1 | in the file |
|---|---|---|---|
| `modifiers` | the 24 of Table 8, other words as text, in their order | §5.3 | notes in one `COMPOUND_REPRESENTATION_ITEM` named `modifiers` |
| `Size::Angle(side)` | an angle of one feature, of a pattern of them, or of a datum feature | §5.1.6 | `ANGULAR_SIZE` |
| `path` | what a size or a distance is measured along | §5.1.7 | `DIMENSIONAL_SIZE_WITH_PATH`, `DIMENSIONAL_LOCATION_WITH_PATH` |
| `formats`, `Limit::format` | digits before and after the point, padding, sign, unit | §5.4 | `VALUE_FORMAT_TYPE_QUALIFIER` |
| `bound` | the value is the maximum, the minimum or an average | §5.2.2 | `TYPE_QUALIFIER` |
| `range` | the limits written as values | §5.2.4 | items `upper limit` and `lower limit` |
| `principle` | independency or envelope, none for the standard's | §5.2.1 | the representation's name |
| `value` | an `Option`: none where the file has none | §5.2.1 | |
| `Standard::Other` | a standard the practice does not name | §4 | read only |

`Dimension::extremes` gives the smallest and largest value whichever way a dimension states them.

Decisions:
- **An angle is a `Size`.** So a pattern of angles (`4X 30°`) and an angle that establishes a datum
  need no variants of their own. The side is the file's; the value is the angle meant, 350° too.
- **A format has its unit.** 0.425 in with three decimals is 10.795 mm, and three decimals of a
  millimetre would say another thing. The format says `Inch`, and the writer writes that value in
  inches: the number the file had, where one of 15 digits comes back as the value held. Without a
  format, or with one in millimetres, values are written in millimetres and radians as before. The
  digits do not round the value.
- **Deviations with a format** are plain measures with a `MEASURE_QUALIFICATION`
  (`measure_qualification` WR2 allows no representation item there; RP Figure 19). Without one
  they stay the items they were, so what was written before keeps its bytes.
- **No value.** A dimension without a nominal value is read with its limits. It does not write
  (`step_pmi_no_value`), as the practice always asks for one. A nominal value that is no number of
  the dimension's kind is still `Skip::NoValue`.
- **Another standard** (ASME Y14.5-2018) reads as its text, from a context of dimensioning only: a
  document of the part's other contexts, as a material's, is none. The writer has no agreed text for
  it: the part is written without a standard, as before, and `Omitted::Standard` says so, or the
  strict option refuses the file (`step_write_standard`). The two presentation standards of
  Figure 2 read as none.
- **What contradicts the dimension** stays out of the record and is a loss, so that the dimension
  still writes: limits as values that are not in order or beside a basic value (`Loss::ValueRange`),
  the upper deviation's format where the two are in two units (`Loss::NumberFormat`), the path of an
  angle (`Loss::Entity`). A deviation that is an angle for a length, or the other way round, was read
  as millimetres; the dimension is skipped (`Skip::NoValue`).
- **A class in one word** (`'G6','hole',''`, NIST ftc_10) reads as `G` and `6`; before, such a
  record could not be written again.
- More refusals: `step_pmi_range`, `step_pmi_path_of_an_angle`, `step_pmi_format`,
  `step_pmi_dimension_modifier`.
- **A number is checked as the file would have it**, in the unit of its format: one that is not zero
  and would be written as zero, one past the largest number, and two limits or deviations that would
  not read back in their order. The dimension is left out and listed, or the strict option refuses
  the file (`step_pmi_value_in_unit`). In millimetres all of these are written.
- **No later edition.** The entities, `angle_relator`, `compound_item_definition` and the items a
  `shape_dimension_representation` takes are in all four long forms with the same attributes, so a
  dimension asks for edition 1 alone. Its validation property asks for edition 2, as before.
- **What a dimension that is skipped says** is all in `Skipped::lost`, but its qualifier: its
  modifiers, limits, principle and path too, which the record of one that is read holds.
- **Bounds.** A record holds 64 notes, its qualifier among them, of each compound those among its first 64 items, and texts of
  200 bytes. A longer note or standard is not cut short: the note is a `Loss::DimensionNote`, the
  standard's document is named as not used, and the writer refuses such a modifier
  (`step_pmi_dimension_modifier`). A dimension with more than 64 is written with those the reader
  takes; the rest is listed (`Omitted::Modifier`), or the strict option refuses the file
  (`step_pmi_too_many_modifiers`). The two texts of a class count as a note for each 200 bytes;
  they are taken apart once for the file, and a format, a bound or a qualifier of more than 200 bytes
  is none, so that no text is gone through for each dimension that shares it. A value
  representation is read once, however many dimensions
  share it. The dimensions of a read hold 4 notes for each entity and for 1024 more, and a pattern's
  features are counted in the read's room before they are gathered; a dimension past either is
  skipped (`Skip::TooManyItems`).
- `unused.rs` takes a number format and a type qualifier for used where a dimension's value, limit
  or deviation has it. One of a tolerance's value is still named, as no record holds it.

What this takes off slice 12's lists for a dimension that is read: the dimension modifiers, value
ranges, `maximum`, `minimum` and `average`, the two principles, and the three entities `ANGULAR_SIZE` and `..._WITH_PATH`. New
on them: `Loss::NumberFormat` (a form not of Table 9, or in a unit scx has no name for) and the
qualifiers of a deviation (`designed`, ctc_05, 2 dimensions).

The 17 NIST files: 268 dimensions of 268 read (262 before; the five without a value and ctc_04's
angle), 7 modifiers, 35 ranges, 3 bounds, 4 principles, 6 basic, 9 reference, 6 classes. Issue 424
counts 334 number formats and 9 qualifiers. Those are the files' entities: 226 of the formats are of
dimensions (some shared, 414 values in all) and the rest of tolerances; 6 of the qualifiers are
`designed`, not of Table 6. `the_nist_dimensions_have_their_modifiers_formats_and_limits` checks each
figure.

Not read: the orientation of a distance (§5.1.3), the default decimal places of a part (§4.1) and
the angle selection of an `ANGULAR_LOCATION`, which the writer derives from the value.

### Dimensions between components of an assembly (issue 424)

A distance or an angle may be between two parts of an assembly, or two placements of one part (RP 4.1
§9.3.4). Each end is then a `COMPONENT_PATH_SHAPE_ASPECT` of the assembly: a shape aspect of the
component's own part, and the `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s down to it. Such a dimension was
skipped as `NoItems`.

- **Read** (`pmi/placements.rs`). The record is one of the assembly the ways start from. Its items
  are those of the components' own parts, and `Dimension::placements` has the way to each end, the
  outermost first, by the ids `Use::entity` has. The way is read by the function that reads a
  callout's; `callouts::instances_along` finds where it leads in the product tree. An end on the
  assembly itself has an empty way.
- **`Skip::PlacementChain`** where a chain does not hold together: an occurrence not of a part in the
  one before it, a part come to twice, more than `MAX_ASSEMBLY_DEPTH` occurrences, a first or last
  one not of the part the aspect is of, or ends that start from two assemblies. So is a dimension
  from a component to an aspect of a part placed in the assembly, and one between aspects of two
  parts without a chain (read before as one of the first part): which placement is not said.
- **Whose a face is.** Every item of an end without a way, of the last part of a way and of the path
  of such a dimension has to be of that very part. The walk that collects the items asks it of each
  aspect that supplies some, through components, centres and datums: the aspect does not say it is of
  another part or give a way of its own, and the representation of each of its usages is not one the
  file gives only to others (by any `SHAPE_DEFINITION_REPRESENTATION` of it, or of one that a
  relationship without a placement puts beside it). Else the face is of a part placed further down,
  and the cause is the same. The path has no way in the record, so it is on the assembly, and one that
  is itself a `COMPONENT_PATH_SHAPE_ASPECT` is skipped in any dimension. A dimension with no component
  in it is not asked the rest and reads as before: a file may give a single part's PMI to a product
  above it.
- **One level.** RP 4.1 §9.3.4 shows the way as a `MULTI_LEVEL_REFERENCE_DESIGNATOR`. The occurrence
  itself in its place, for one level, is what this reader takes beside that; the schema allows it.
- **Bounds.** The list of a chain, and what stands beside a representation, are counted in the read's
  room, for each dimension that names it, before they are gone through.
- **Not written.** Without its ways the dimension would be one of a part's own, so both writers leave
  it out by name, or refuse the file on the strict option: `PmiCause::Placements`
  (`step_pmi_placements`) and, in QIF, `Unsaid::Placements`. The STEP writer cannot say the ways
  today: a record has them as the entity ids of the file that was read, while a written assembly has
  `Part::children` by their place, and which child an id has become is only said for nets
  (`NewItem::Occurrence`), not for a record; and an `On` is an item of a body of the record's own
  part, which an assembly's end is not. It takes ways by
  child and items by part in the record the writer is given, a shape aspect written on each component's
  own part, and the chains (`COMPONENT_PATH_SHAPE_ASPECT`, `MULTI_LEVEL_REFERENCE_DESIGNATOR`) after
  the occurrences: a change of its own.
- `unused.rs` takes the ends of a dimension that is read, and what gives their ways, for used. Which
  are read it has from the read itself: one that fits the room alone may be skipped behind others.
- **Not read:** a size, a tolerance, a datum or a datum target on a component is skipped as before
  (`NoItems`). Each record would need a way of its own, and a tolerance a rule for the datums of
  other parts it names by their letters.

No NIST file has an assembly; the tests are small files of their own and an assembly this crate
writes (`tests/write/placements.rs`).

## Surface texture and hardness on faces

[Issue 938](https://github.com/tangency-labs/scx/issues/938) covers reading the
values beside a symbol. The [AP242 schemas](https://www.mbx-if.org/home/mbx/resources/express-schemas/)
name the two representation types and give their items by rules of their own
([the long form](https://github.com/usnistgov/UUID/blob/aedcd2202684429c3330e29e53d964cc54f1186e/ap242_schema/mim_lf.exp),
`hardness_representation` WR1 to WR5, `surface_texture_representation` WR1 to WR4). Both that form
and the small example below it are read. Neither establishes an exchange convention for writing.

**The schema's form.** A texture has one description, `measuring method`, and one or more measures
or `VALUE_RANGE`s. That a measure's name is the parameter's is not in the rules; the public
implementation of the module has it so
([`Surface_texture_parameter`](https://github.com/math85360/jsdai/blob/master/xim-library/xim/express/surface_conditions_xim.exp)).
Read are the parameters that are lengths (`Ra`, `Rz`, `Rsm` and the like), each once, a measure as
a value and a range as its two limits. A hardness has `hardness` (a measure or a range) and
`depth`, `measuring method` and `measuring position`. It has no item for the scale: that is the
name of the number's context dependent unit, with the load and the dwell time where they are
written there (`HV30/20`). Everything else is named in the findings: a ratio, a parameter without
a standard name, a machining allowance, a `measuring direction`.

**The example's form.** One texture parameter, with its name and limits in items of their own.

[`SURFACES` in the symbol tests](../../crates/scx-step/tests/write/symbols.rs)
adds these records to two faces of one part. Each `surface_condition` property
names a shape aspect. A `GEOMETRIC_ITEM_SPECIFIC_USAGE` of that aspect names the
face in the part's shape representation.

| Face | Aspect | Property | Link | Representation | Reading |
| --- | --- | --- | --- | --- | --- |
| A | #90001 | #90106 | #90107 | #90108 `SURFACE_TEXTURE_REPRESENTATION` | Ra, stylus, 0.4 to 0.8 µm, ISO 21920-1, 2021 |
| B | #90003 | #90120 | #90121 | #90122 `HARDNESS_REPRESENTATION` | Rockwell, 60 HRC, depth 0.30 mm |

The descriptive items name the `parameter`, `measuring method` or `method`,
`indication standard`, `edition` and `scale`. The length items say `lower limit`,
`upper limit`, `value` or `depth`. The reader keeps their numbers and unit ids.
The limits in #90100 (micrometres) give 0.0004 and 0.0008 mm. The depth in
#90101 (millimetres) gives 0.30 mm. The `hardness` number stays 60. An unfamiliar
scale stays with the number and is flagged.

**Texts and values.** The separate semantic text #90104 names A's aspect. Changing only #90109 to
1.0 µm in the input gives 0.001 mm and leaves B alone. The indication still
says Ra 0.8, so the reader keeps it and reports the disagreement. Text alone supplies no values.
- A text agrees only if every line of it is understood and is one of the values. Otherwise it is
  `NotCompared`, or `Disagreement` where a line contradicts.
- For a unitless SRF symbol heights are compared in micrometres, and only when the stated standard
  is ISO 21920-1 or ISO 1302. One value is the upper limit, two are both. What the symbol says
  besides (the lay, the cut-off, the count, the allowance, the process) is not compared.
- A hardness text is compared by number, scale, load and dwell time. One that says less than the
  scale does can contradict, but not agree. The scale is what its name and the number's unit say
  together (`HV` with the unit `HV30/20`). White space of any length may stand after the letters;
  with any other it is not compared.
- A note that agrees with one requirement of its feature is not held against another of it. A
  descriptive item is held against every representation that has it.
- A note on the same faces by another shape aspect is looked at too. It is added only where it
  contradicts, and not where it agrees with any requirement on these faces: faces may carry
  different tests at different depths. Against its own feature's requirements the rule above holds
  alone, so a note that contradicts those is named there even if it agrees with another feature's.
- Two requirements on the same faces, by the same method and of the same quantity (a parameter; a
  scale at a depth and position), that give different values name each other's link. Each one is
  compared with the 16 before it.
- The values are read first. Texts, comparisons and relationships take what room is left, each
  counted before it is gone through. A requirement for which that is not enough says once that it
  is `Unfinished`.

The tests also break B's face link. Its observation stays in `unbound_surfaces`
with the reason in `skipped`, keyed by #90121. So does a requirement of the whole part, which is on
no named face (`NotFaces`).

Until a public mapping is verified, STEP export lists each omitted
`Record::Surface` with `PmiCause::SurfaceMapping` or refuses it in strict mode.
An independent semantic note can still be written as a note.

## Records on construction geometry and free curves (12-30, scx issue 933)

`Item::Construction`, `Item::Curves` and `Item::Curve` name a place in `Part::construction` and
`Part::curves`. `On::of_part` makes an `On` of one, on no body. The writer names the entity the item
was written as, with the representation that lists it (RP 4.1 §6.8), so the file has it once. An
index past the end of its list is `PmiCause::NotWritten`, before the file is begun, and takes with it
what rests on the record. The validation properties state no area for such an item. With a free curve
in the feature they state no length either: that of the edges alone would be too little. A
persistent identifier on one is refused (`step_id_geometry`).

`on_items` puts a file's records on the bodies and on such items. The caller says which place each
entity has in the lists it makes of the import, since it is the caller who makes them. The corpus
names single members of a set, not the set: eight datum targets of ctc_02 are on one point each, two
dimensions and two tolerances of stc_09 on one trimmed curve each. The writer's sets hold curves
alone, so a point of a set is written as construction geometry. Both files come back that way.

## Left for later
- `equivalent unicode string` and `number of PMI presentation elements`, with presentation PMI.
- Group against union.
