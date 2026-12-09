# 100. AP242 semantic PMI in scx-step: write and read (PF2596)

Status: 12-09, research and design, for the coordinator's ruling; nothing built yet. Row PF2596
(tier S, a SolidCraft swap blocker). Pin: ba1011fe0d.

## 1. What is asked

SolidCraft exports and imports semantic PMI (product manufacturing information): datum features,
geometric tolerances with datum reference frames, and dimensions (size, distance, angle, and a
counted diameter on a pattern of like holes), each on the faces, edges or vertices an annotation
names. On scx, nine of SolidCraft's GD&T export/import tests are ignored because `scx-step` writes
and reads no PMI.

## 2. What the pin has

- **solidcore (the kernel) has none.** `solidcore-step` and `solidcore-step-export` write and read
  no PMI entity. The only nearby code is the validation-property reader, whose test
  `a_property_of_an_aspect_or_an_occurrence_is_not_read` makes sure a property on a `SHAPE_ASPECT`
  is ignored. scx already has that behaviour and test (`crates/scx-step/tests/validation.rs`).
  So there is no kernel logic to port, and no ledger row moves.
- **SolidCraft does it in its own adapter**, above the kernel. That code is SolidCraft's, it's
  not public, and this design doesn't use it. The design below is built from public sources only
  (§3).
- **The boundary** SolidCraft needs (coordinator, 12-09):
  - which annotation becomes which record stays in SolidCraft;
  - scx writes and reads the entities, keyed by the faces, edges and vertices the export wrote;
  - the writer returns each written entity's id (it already returns `ADVANCED_FACE`, `EDGE_CURVE`
    and `VERTEX_POINT` ids: `Written::faces`, `edges`, `vertices`);
  - an export with PMI that can't be fully written is refused whole, never half-annotated.

## 3. Sources (all public; licences checked)

- **CAx-IF Recommended Practices for the Representation and Presentation of PMI (AP242)**,
  version 4.1, 2024-06-20 (mbx-if.org). Freely downloadable. Used as a reference only: nothing is
  copied into code except the standard's own identifiers and its fixed strings
  (`'nominal value'`, `'pattern of features'` and so on). "RP §n" below cites it.
- **ISO/TS 10303-442 AP242 MIM long form** (edition 4, `mim_lf.exp`, published free by ISO at
  standards.iso.org). This gives the attribute orders, types and where-rules quoted below. Used as
  a reference only.
- **NIST MBE PMI test models**: the CTC, FTC and STC AP242 files, which are US Government works in
  the public domain. They are already rows of `corpus/manifest.tsv` (`nist-pmi/...`), fetched
  by `cargo xtask corpus fetch nist-pmi` and never committed. Sixteen of them are AP242 with
  semantic PMI. They were written by several commercial exporters, which is fine: the models are
  public standards parts, and no commercial software is used.
- No OCCT source and no other kernel's code was read.

What the NIST files hold (entity counts across the 16 AP242 files) is the realistic target for the
reader:

| entity | files with it | most in one file |
|---|---|---|
| `GEOMETRIC_ITEM_SPECIFIC_USAGE` | 16 | 323 |
| `DATUM_FEATURE`, `DATUM_SYSTEM`, `DATUM_REFERENCE_COMPARTMENT` | 16 | 11, 24, 34 |
| `DIMENSIONAL_SIZE`, `PLUS_MINUS_TOLERANCE` | 16 | 41, 23 |
| `DIMENSIONAL_LOCATION` | 13 | 10 |
| `TOLERANCE_ZONE` | 14 | 22 |
| `COMPOSITE_GROUP_SHAPE_ASPECT` | 10 | 45 |
| `ITEM_IDENTIFIED_REPRESENTATION_USAGE` (several items under one aspect) | 6 | 35 |
| `ALL_AROUND_SHAPE_ASPECT` | 8 | 6 |
| `CENTRE_OF_SYMMETRY` | 1 | 23 |
| `LIMITS_AND_FITS`, `ANGULAR_LOCATION`, `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` | 2, 1, 1 | 3, 1, 2 |

## 4. The entities

Attribute orders are the schema's. `pds` is the part's `PRODUCT_DEFINITION_SHAPE`; `rep` is the
`ADVANCED_BREP_SHAPE_REPRESENTATION` (or `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`) that holds the
item.

### 4.1 Features: the shape aspect and its items

- **One feature, one `SHAPE_ASPECT`** (`name, description OPTIONAL, of_shape, product_definitional`),
  written as `SHAPE_ASPECT('', $, pds, .T.)`. A feature is integral (it lies on the part), so
  `product_definitional` is `.T.` (RP §3.8).
- **Its items:**
  - one item: `GEOMETRIC_ITEM_SPECIFIC_USAGE(name, description, definition, used_representation,
    identified_item)`, naming the `ADVANCED_FACE`, `EDGE_CURVE` or `VERTEX_POINT` and the `rep` that
    holds it;
  - several items (a hole split into two half faces): one `ITEM_IDENTIFIED_REPRESENTATION_USAGE`
    whose `identified_item` is the set of items (RP §5.1 Figure 5, §6.1). Several usages on one
    aspect break the schema's `UR2` (one usage per definition and representation), so the writer
    never writes them. The reader still accepts them, because older files have them.
- **Items.** `EDGE_CURVE` and `VERTEX_POINT` are `geometric_representation_item`s, so a usage may
  name them as it names a face. The schema function `valid_identified_item_in_representation`
  needs only the item to be reachable from `rep`, and every edge and vertex of a written body is.
  So PMI on edges and vertices needs nothing beyond PMI on faces.
- **Shared.** A feature that several annotations use is one aspect with one usage (RP §5.1 note).
  The writer keeps one aspect per distinct item set.
- **Patterns** (RP §6.4, §6.4.1): a `COMPOSITE_GROUP_SHAPE_ASPECT('', 'pattern of features', pds,
  .T.)`, with a `SHAPE_ASPECT_RELATIONSHIP('', $, group, member)` to each member feature (each hole
  its own aspect). The count, the "4X", is the number of members. Nothing stores it separately.
- **Centres** (RP §5.1.4, Table 3): a hole's centre (its axis) is `CENTRE_OF_SYMMETRY('', $, pds,
  .F.)` (derived, so `.F.`), with `SHAPE_ASPECT_DERIVING_RELATIONSHIP('', $, centre, hole)`. Its
  axis geometry is optional supplemental geometry (§8 Q3).

### 4.2 Datums

- **Datum feature:** `DATUM_FEATURE('', $, pds, .T.)` with the feature's usage (where-rule WR2:
  `.T.`).
- **Datum:** `DATUM('', $, pds, .F., 'A')`. WR4 requires the name to be empty, and WR3 requires
  `.F.`. The letters go in `identification` only.
- **Link:** `SHAPE_ASPECT_RELATIONSHIP('', $, datum_feature, datum)`, with the feature relating
  (datum WR1/WR2, RP §6.5.1).
- **Datum on a size** (RP §6.5.3): one complex instance, `(DATUM_FEATURE() DIMENSIONAL_SIZE(self,
  'diameter') DIMENSIONAL_SIZE_WITH_DATUM_FEATURE() SHAPE_ASPECT('', $, pds, .T.))`, whose
  `applies_to` is itself (WR1), with its usage. Its datum and the link are as above. The location
  form, `DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE`, is written the same way.
- **Datum on a pattern as a whole** (RP §6.5.2): the datum feature relates to each member. For
  each member separately, it is a complex with `COMPOSITE_GROUP_SHAPE_ASPECT`. The reader also
  takes the pre-4.0.6 form, a separate group linked from the datum feature.

### 4.3 Geometric tolerances

- **The entity per characteristic** (RP Table 12), with its datum count:

  | kind | datums |
  |---|---|
  | straightness, flatness, roundness, cylindricity | none |
  | position, line profile, surface profile | 0 to 3 |
  | parallelism, perpendicularity, angularity, coaxiality, concentricity, symmetry, circular runout, total runout | 1 to 3 |

- **Attributes:** `GEOMETRIC_TOLERANCE(name, description OPTIONAL, magnitude OPTIONAL,
  toleranced_shape_aspect)`.
  - The magnitude is `LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(v), mm)` with v >= 0 (WR1).
  - The target is a feature, a pattern, a centre or a dimension (`geometric_tolerance_target`
    includes `dimensional_size` and `dimensional_location`, RP §6.2). A position tolerance on a
    hole's Ø size targets the `DIMENSIONAL_SIZE`.
- **Datum system** (RP §6.9.7):
  - `DATUM_SYSTEM('', $, pds, .F., (c1, c2, c3))`, primary first.
  - Each compartment is `DATUM_REFERENCE_COMPARTMENT('', $, pds, .F., datum, modifiers)`. A
    `general_datum_reference` has an empty name, an unset description and no id (WR1 to WR3).
  - Modifiers are `(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))` and so on,
    or `$`.
  - Equal systems (same datums, order and modifiers) are written once and shared.
  - A compartment is never shared between systems.
- **The instance:**
  - Simple when one supertype chain covers it, for example `FLATNESS_TOLERANCE(...)`, or
    `PARALLELISM_TOLERANCE(..., (system))`, where the datum reference is the kind's own
    supertype.
  - Otherwise complex, with records in alphabetical order:
    `(GEOMETRIC_TOLERANCE(...) GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((system))
    GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.MAXIMUM_MATERIAL_REQUIREMENT.)) POSITION_TOLERANCE())`.
  - `CIRCULAR_RUNOUT_TOLERANCE` carries its optional angle as `$`.
- **Modifiers** are the set of RP Table 14 (Ⓜ, Ⓛ, Ⓕ, CZ, ...). The type takes the whole list,
  and the writer checks the schema's two rules: at most one of individually, each element and
  each radial element, and those only on a composite group.
- **Zone** (RP §6.9.2): `TOLERANCE_ZONE('', $, pds, .F., (tol), TOLERANCE_ZONE_FORM(f))`, with f
  `'cylindrical or circular'` for Ø and `'spherical'` for SØ. A plain width writes no zone.
  Projected and non-uniform zones come later (§7, slice 3).

### 4.4 Dimensions

- **Size:** `DIMENSIONAL_SIZE(applies_to, name)`, with the name from RP Table 4: `'diameter'`,
  `'radius'`, `'spherical diameter'`, `'spherical radius'`, `'thickness'`, `'curve length'` and
  the toroidal ones. The schema's WR1 needs `applies_to` integral (`.T.`).
- **Location:** `DIMENSIONAL_LOCATION(name, $, relating, related)`, with the name from RP Tables
  1 and 2: `'linear distance'`, `'curved distance'`, and the `'linear distance centre outer'`
  family for circular features. The two aspects must differ (WR1), and neither may be `.U.`
  (WR3).
  - A distance from a hole's centre is a location whose end is the hole's `CENTRE_OF_SYMMETRY`.
- **Angle** (RP §5.1.2): `ANGULAR_LOCATION(name, $, relating, related, .SMALL.|.LARGE.|.EQUAL.)`.
  - Between two model edges, each edge is a one-item feature.
  - `ANGULAR_SIZE` on one feature comes later (slice 2).
- **Value** (RP §5.2.1):
  - `DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(dim, SHAPE_DIMENSION_REPRESENTATION('', (item),
    ctx))`.
  - The item is `(LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM()
    MEASURE_WITH_UNIT(LENGTH_MEASURE(v), mm) REPRESENTATION_ITEM('nominal value'))`.
  - For an angle it is the `PLANE_ANGLE_MEASURE_WITH_UNIT` form in the context's radian.
  - The representation's empty name means "the dimensioning standard's default principle" (RP
    Table 5).
- **Tolerance on the value** (RP §5.2.3, §5.2.5):
  - Plus and minus is `PLUS_MINUS_TOLERANCE(TOLERANCE_VALUE(lower, upper), dim)`, with the bounds
    as offsets from nominal and upper > lower (WR1, same unit WR2).
  - A fit is `PLUS_MINUS_TOLERANCE(LIMITS_AND_FITS('H', 'hole', '7', ''), dim)`, using ISO 286
    letters and grade. `source` is written empty, as the RP says.
  - The reader also takes the RP §5.2.4 range form (items `'upper limit'` and `'lower limit'`
    beside `'nominal value'`).
- **Counted diameter** (4X Ø6): `DIMENSIONAL_SIZE(group, 'diameter')` on the pattern group of
  §4.1. NIST stc_06, stc_07 and ctc_04 do exactly this.

### 4.5 Not in this row

Graphic or placeholder presentation, saved views and annotation planes (RP §7-9) are left out:
they are SolidCraft's drawing concern, and the row asks for semantic PMI only. Also left out:
datum targets (RP §6.6), composite frames (§6.9.9), unequally disposed and unit-basis tolerances
(§6.9.4-6), and all-around and between (§6.4.2-3). The reader reports each of these as skipped,
with its entity (§6).

## 5. The API: `scx_step::pmi`

It is one value type that the caller builds, with no SolidCraft types. It is generic over how an
item is named, so the write and the read share it.

```rust
/// One item of a written body: (body index in the part, kernel id).
pub enum Item { Face(FaceId), Edge(EdgeId), Vertex(VertexId) }
pub struct On { pub body: usize, pub item: Item }

pub struct Pmi<I> {                       // I = On to write; u64 (entity id) as read
    pub features: Vec<Feature<I>>,        // a FeatureIx is an index here
    pub patterns: Vec<Vec<FeatureIx>>,    // each >= 2 members
    pub datums: Vec<Datum>,
    pub dimensions: Vec<Dimension>,
    pub tolerances: Vec<Tolerance>,
}
pub struct Feature<I> { pub items: Vec<I> }               // non-empty
pub enum Aspect { Feature(FeatureIx), Pattern(PatternIx), CentreOf(FeatureIx) }
pub struct Datum { pub letters: String, pub on: DatumOn } // letters non-empty, unique
pub enum DatumOn { Aspect(Aspect), Size(DimensionIx) }    // Size: RP §6.5.3

pub enum Dimension {
    Size { of: Aspect, kind: SizeKind, nominal: Length, tol: Option<DimTol> },
    Location { from: Aspect, to: Aspect, kind: LocationKind, nominal: Length, tol: Option<DimTol> },
    Angle { from: Aspect, to: Aspect, pick: AnglePick, nominal_rad: f64, tol: Option<DimTol> },
}
pub enum DimTol { PlusMinus { lower: f64, upper: f64 }, Fit { deviation: String, grade: String, zone: FitZone } }

pub struct Tolerance {
    pub kind: ToleranceKind, pub name: String, pub value: Length,
    pub zone: Zone, pub modifiers: Vec<ToleranceModifier>,
    pub datums: Vec<DatumRef>,            // primary first, at most 3
    pub on: Toleranced,                   // Aspect(..) | Dimension(DimensionIx)
}
pub struct DatumRef { pub datum: DatumIx, pub modifiers: Vec<DatumModifier> }
```

The closed lists are enums: `SizeKind`, `LocationKind`, `AnglePick`, `ToleranceKind`, `Zone`,
`ToleranceModifier` (RP Table 14) and `DatumModifier` (Table 15). Each maps to the standard's
fixed word in one `match`. There is no free text where the standard has a fixed list.

- **Write.** `Part` gets `pub pmi: Pmi<On>` (default empty), so each part of an assembly carries
  its own PMI on its own `PRODUCT_DEFINITION_SHAPE`.
  - `write` checks the whole `Pmi` against the bodies before it writes any PMI entity.
  - It refuses with `WriteError::Pmi { part, cause: PmiCause }`. The causes are:
    - `NotItsItem(On)` (or not written: an unused face);
    - `EmptyFeature`;
    - `BadIndex`;
    - `RepeatedLetters`;
    - `DatumCount { kind, given }`;
    - `NotPositive`;
    - `BoundsNotIncreasing`;
    - `SameAspects` (location WR1);
    - `ModifierRule`;
    - `PatternTooSmall`.
  - It writes nothing on refusal. Every check is a schema where-rule or an RP rule, named in the
    cause's doc.
  - `Written` gets `pmi: Vec<PmiWritten>` per part: the entity id of each feature aspect, datum,
    dimension and tolerance, in input order. SolidCraft can then cross-reference its annotations
    and saved views.
  - The face, edge and vertex maps it already returns stay as they are.
- **Read.** `pub fn pmi(ex: &Exchange, units: ...) -> Vec<PartPmi>`, which is separate from
  `read` (import cost unchanged).
  - `PartPmi { shape: u64, pmi: Pmi<u64>, skipped: Vec<(u64, PmiSkip)> }`.
  - Item ids are the file's entity ids. The caller maps them to kernel ids through
    `Built::faces`, `edges` and `vertices`, the maps the import already returns, with
    `Pmi::map_items(|id| ...) -> Option<Pmi<On>>`.
  - Values convert from the file's units to mm and rad through `scx_step::units`.
- **Why the write keys by kernel ids, not by entity ids after the fact.** PMI is written inside the
  same `write`, so the writer knows each item's entity and `rep` with no reparse of its own text.
  The caller never handles entity ids on the way out, and the read gives entity ids because that
  is all a file has.

## 6. The read path

1. Index the usages (`GEOMETRIC_ITEM_SPECIFIC_USAGE`, `ITEM_IDENTIFIED_REPRESENTATION_USAGE`,
   including several usages on one aspect and set items) into aspect -> items. Keep only items
   that are faces, edges or vertices of a B-rep representation of that part; any other usage
   (supplemental geometry, a draughting callout) is ignored.
2. Resolve aspects:
   - plain and datum-feature aspects become features;
   - a `COMPOSITE_GROUP_SHAPE_ASPECT` described `'pattern of features'` becomes a pattern of its
     members;
   - a composite described `'multiple elements'`, or one with no description, becomes one feature
     holding every member's items. NIST's exporters write both.
   - a `CENTRE_OF_SYMMETRY` deriving from a feature becomes `CentreOf`.
3. Datums: `DATUM` -> its datum feature, through the relationship either way round (RP v3.8
   swapped it), and through the size and location `_WITH_DATUM_FEATURE` complexes.
4. Tolerances: the kind is the one record of RP Table 12 in the instance. Then read the magnitude,
   the target, the datum system's compartments in order with their modifiers, the
   `GEOMETRIC_TOLERANCE_WITH_MODIFIERS` set, and the `TOLERANCE_ZONE` that names the tolerance.
5. Dimensions: the entity and name give the kind. The characteristic representation's items, by
   name, give nominal, upper and lower. `PLUS_MINUS_TOLERANCE` gives the bounds or the fit.
6. Anything else in scope is a typed `PmiSkip`, with the entity id and why. Examples: a common
   datum list, a datum target, a projected zone, an unknown name string, a measure with no unit,
   an aspect with no B-rep items. A skip drops only its own annotation (a tolerance naming a
   skipped datum is skipped as `NamesSkipped`), never the import.

Cost: the read is one pass to index the usages plus a walk per annotation, which is linear in the
file. Nothing runs for a file without PMI beyond that one pass, and `read` and `import` are
unchanged. The write adds nothing when `Pmi` is empty (one emptiness check per part).

## 7. Slices and the test plan

Each slice writes and reads its own concepts, so every test is a round trip.

- **Slice 1:** features on faces, edges and vertices; datums; geometric tolerances with datum
  systems, modifiers and Ø/SØ zones; `WriteError::Pmi`; `PmiWritten`; the read of these. This
  covers 3 of SolidCraft's 9 tests: datums and frames on faces, datums and frames on edges, and the
  insert round trip.
- **Slice 2:** dimensions (size, location, angle, angular size), plus/minus and fits, datum on a
  size, patterns with a counted diameter, and hole centres. This covers the other 6: what a
  dimension measures, a datum on a size, the angle between edges, plane dimensions on faces and
  edges, the distance from a hole's centre, and the counted diameter.
- **Slice 3:** reader robustness on the NIST corpus (the variants of §6, the old-style group
  datum, common datums read as a typed skip or a value), and whatever §8 rules in (ids,
  validation properties, the dimensioning standard).

Tests (in `crates/scx-step/tests/pmi.rs`), against truth:

- **Round trip.** Build bodies with `scx_testkit` (a block; a plate with a 4-hole pattern; a
  shaft). Write with PMI, parse with `scx_p21`, then `pmi()` and `import`. After mapping, the read
  `Pmi` equals the written one: items by `Built` maps, values exactly (they're written with
  round-trip reals).
- **Schema rules.** A small checker in the test asserts the written file keeps the where-rules
  §4 relies on:
  - the datum name is empty and the datum is `.F.`;
  - the datum feature is `.T.`;
  - compartments have an empty name, no description, and are never shared;
  - one usage per aspect per representation (UR2);
  - `tolerance_value` upper > lower;
  - the datum count per kind;
  - the dimensional size's target is integral;
  - each `DATUM` has a relating datum feature.
  These come from the published schema, not from the writer's own code.
- **Refusals.** One test per `PmiCause` asserts the typed cause, and that `write` without that
  record still succeeds (nothing half-written).
- **The sample.** A checked-in `crates/scx-step/tests/data/pmi-block.step` that we generate, with
  a current-check test so the format is reviewable in diffs.
- **NIST corpus** (`corpus` tests, skipped without `SCX_CORPUS_CACHE`, as today):
  - `pmi()` on all 16 AP242 files: no panic, and every annotation is read or skipped with a cause.
  - The per-file counts of datums, tolerances by kind and dimensions by kind are checked against
    an independent census of the entity names in the file.
  - Where a file carries `'pmi validation property'` entries (the STC files do, RP §10.1), its
    stated counts are an independent truth that the read must match.
  - A few named items are checked against NIST's published test-case drawings, for example
    stc_07's counted hole diameter (the file holds 0.25 +0.003/0, to be confirmed on the drawing)
    and ctc_04's pattern-of-features position.
- **Cost.** No kernel op changes. The write of a body without PMI is measured before and after
  (instructions:u) to show zero added work. Read cost is reported per NIST file.
- **SolidCraft's 9 tests** run in SolidCraft after the swap; the adapter maps its annotations to
  `Pmi<On>`.

## 8. Questions for the ruling

1. **Home:** a module of `scx-step` (`scx_step::pmi`), not a new crate. PMI shares the writer's
   ids, units and representations.
2. **PMI on `Part`.** This covers assemblies for free, one PMI set per part shape. The other
   option is a write-time refusal for PMI on a part with children, if single parts are all an app
   needs now.
3. **Hole centres:** write `CENTRE_OF_SYMMETRY` with its deriving relationship only, or add the
   axis line as supplemental geometry (a `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` with its usage,
   per the RP's supplemental-geometry practice). The proposal is the relationship only in slice 2,
   and the geometry when an app asks for it.
4. **Recommended extras for later:** `ID_ATTRIBUTE` on aspects (RP §5.1), semantic PMI validation
   properties (RP §10.1), and the dimensioning-standard document reference (RP §4). These are
   proposed for slice 3, each an option on `WriteOptions`.
5. **Read leniency:** a malformed or out-of-scope annotation is skipped with a typed cause; the
   read is never refused. This mirrors `Skipped` bodies on import.
