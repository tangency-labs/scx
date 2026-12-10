# 100. AP242 semantic PMI in scx-step: write and read (PF2596)

Status: 12-10, slices 1 and 2 built (area-step-pmi-1-1, finished on area-step-pmi-2-1); slice 3
(area-step-pmi-3-1) reads the NIST structures the census skipped; slice 4 (area-step-pmi-3-2) adds
common datums; slice 5 (area-step-pmi-3-3) the dimensioning standard (ruling Q4); slice 6 (area-step-pmi-3-4) the
part-level validation properties. Source: SolidCraft main a3eca1c3c1. Row PF2596 (tier S, a SolidCraft swap blocker).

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
twice refuses (`step_pmi_compartment`). The reader reads the list back; a nested common datum or
a modifier on the compartment itself still skips as `DatumReference`.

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
  (`ASME Y14.5M-1994`), `Iso1101` (product `ISO 1101`, no edition). A part with records gets
  its own `PRODUCT_DEFINITION_CONTEXT` in the application context `geometrical dimensioning and
  tolerancing representation`, an `additional context` of its product definition (the RP says
  this context is required whenever GD&T is present); with a standard, a `DOCUMENT` is applied
  to that context (`APPLIED_DOCUMENT_REFERENCE`, `ROLE_ASSOCIATION` `mandatory`) and is a
  `DOCUMENT_PRODUCT_EQUIVALENCE` of the standard's edition (`PRODUCT_DEFINITION_FORMATION`,
  document type `configuration controlled document version`, WR3) or, for ISO, its product
  (type `configuration controlled document`, WR2; the RP: no formation for ISO), the product in
  category `document`; the document's id is the edition (or ISO's product), so two standards
  are two documents. The document chain is shared between parts; each part's context is its
  own, so two parts with two standards read back their own. A standard is written and read
  with the part's records; alone it writes nothing. The reader also takes an edition written
  with a colon (`ASME Y14.5:2009`, NIST stc_07); other documents (ASME Y14.41, ISO 16792:
  presentation standards) read as no standard. SolidCraft offers ASME Y14.5-2018, which
  Figure 1 does not list: it has no `Standard` value until the RP names it.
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
`check(&Exchange, &Read)` gives a `Mismatch` for each figure that is not the number of records
read for that part, with the number of entities of that kind the reader skipped (`accounted()`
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
still written. A face integrated by scx's own retry (PF1222) is noted in `Written::pmi_owed`.
`pmi::elements::stated(&Exchange)` reads the three figures back, in millimetres, for a caller to
check against the bodies it built.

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
axis placements, solids); any other entity still skips as `NotAnItem`. Writing supplemental
geometry is not ported: the ruling (Q3) keeps a centre's axis out of the file.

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
  (`step_pmi_target_geometry`), as it writes no supplemental geometry (ruling Q3).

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

## Left for later
- `equivalent unicode string` and `number of PMI presentation elements`, with presentation PMI.
- A centre of several faces (10 NIST skips, kept by ruling Q-b); group against union.
