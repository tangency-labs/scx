// Written for solidcorex. Apache-2.0.
//! The edition of AP242 a file is in, and what of a file it changes: the identifier in
//! `FILE_SCHEMA` and the year of the `APPLICATION_PROTOCOL_DEFINITION`, and in edition 1 no
//! validation properties on a tolerance or an ordinary size, whose schema takes none there.

use super::pmi::export_by;
use super::*;
use scx_p21::protocol::{Ap242Edition, Protocol, of_exchange};
use scx_step::write::{EditionChoice, Element, Material as Substance, Omitted, plan};

const EDITIONS: [Ap242Edition; 4] = [
    Ap242Edition::First,
    Ap242Edition::Second,
    Ap242Edition::Third,
    Ap242Edition::Fourth,
];

/// The plate every test here writes: 80 x 40 x 10 with a hole of diameter 12 through it at
/// (40, 15), and PMI on it of every kind a designer gives such a part: datums on a face and on
/// the hole's size, datum targets, a fit, deviations, a basic distance to the hole's centre, a
/// composite position, a common datum and a form tolerance.
pub(crate) fn plate() -> (Brep, Pmi<On>) {
    let b = block_less_cylinder([80.0, 40.0, 10.0], [40.0, 15.0, -1.0], 6.0, 12.0);
    let face = |axis, v| on(0, Item::Face(plane(&b, axis, v)));
    let hole = cylinders(&b)[0].1;
    let wall = on(0, Item::Face(hole));
    let datum = |letters: &str, item| Datum {
        letters: letters.into(),
        items: vec![item],
    };
    let distance = |from, to| Measured::Distance {
        location: Location::Linear,
        from: vec![from],
        to: vec![to],
    };
    let mut position = tol(
        ToleranceKind::Position,
        "F1",
        0.2,
        Zone::Diameter,
        Some(Material::Maximum),
        vec![to("A", None), to("B", None)],
        vec![wall.clone()],
    );
    position.lower = vec![tol(
        ToleranceKind::Position,
        "F1.1",
        0.05,
        Zone::Diameter,
        None,
        vec![to("A", None)],
        vec![wall.clone()],
    )];
    let mut pmi = Pmi {
        standard: Some(Standard::Asme2009),
        datums: vec![datum("A", face(2, 0.0)), datum("B", face(1, 0.0))],
        dimensions: vec![
            dim(
                Measured::Size {
                    size: Size::Diameter,
                    items: vec![wall.clone()],
                },
                12.0,
                Some(Limits::Fit {
                    deviation: "H".into(),
                    grade: "7".into(),
                }),
                None,
                Some("C"),
            ),
            dim(
                distance(on(0, Item::Centre(hole)), face(0, 0.0)),
                40.0,
                None,
                Some(Qualifier::Theoretical),
                None,
            ),
            dim(
                distance(face(2, 0.0), face(2, 10.0)),
                10.0,
                Some(Limits::Deviations {
                    upper: 0.1,
                    lower: -0.05,
                }),
                None,
                None,
            ),
        ],
        tolerances: vec![
            position,
            tol(
                ToleranceKind::Flatness,
                "F2",
                0.02,
                Zone::Width,
                None,
                vec![],
                vec![face(2, 0.0)],
            ),
            tol(
                ToleranceKind::SurfaceProfile,
                "F3",
                0.1,
                Zone::Width,
                None,
                vec![Compartment::new(vec![one("A", None), one("C", None)])],
                vec![face(1, 40.0)],
            ),
        ],
        ..Pmi::default()
    };
    pmi.targets = vec![
        target(&pmi, "A", "1", TargetShape::Point),
        target(&pmi, "A", "2", TargetShape::Circle { diameter: 4.0 }),
    ];
    (b, pmi)
}

/// The text of the plate's file with `opts` and no validation properties, whose figures are
/// the mass integrals' and not the writer's.
pub(super) fn plate_text(opts: WriteOptions) -> String {
    let (b, pmi) = plate();
    let part = Part {
        name: "Plate",
        part_number: "P-100",
        revision: "B",
        bodies: vec![Body::new("Plate", &b)],
        children: vec![],
        pmi,
        ..Part::default()
    };
    let opts = opts.without_validation();
    let w = run(|cx| write(&[part], 0, &opts, cx)).unwrap();
    w.into_parts().0.text
}

/// An assembly of the plate, placed twice, and of the block and pins of `every_kind`, with
/// colours, a layer, materials, a part number and a revision: every record the writer has for a
/// product, its structure, its looks, its PMI and its validation properties.
fn assembly(opts: &WriteOptions) -> Written {
    let (plate, plate_pmi) = plate();
    let (bodies, pmi) = every_kind();
    let red = Colour::new([1.0, 0.0, 0.0], 0.25, "Signal").unwrap();
    let green = [(
        cylinders(&plate)[0].1,
        Colour::opaque([0.0, 0.5, 0.0]).unwrap(),
    )];
    let steel = Substance {
        name: "Steel".into(),
        density: 7.85,
    };
    let part = |name, bodies, children, pmi| Part {
        name,
        part_number: "",
        revision: "",
        bodies,
        children,
        pmi,
        ..Part::default()
    };
    let child = |part, x| Child::new(part, at([x, 0.0, 0.0]));
    let mut coloured = Body::new("Plate", &plate);
    (coloured.colour, coloured.faces) = (Some(&red), &green);
    (coloured.layer, coloured.material) = ("Plates", Some(&steel));
    let mut pins: Vec<Body<'_>> = bodies.iter().map(|b| Body::new("Body", b)).collect();
    pins[1].material = Some(&steel);
    let mut parts = vec![
        part(
            "Assembly",
            vec![],
            vec![child(1, 0.0), child(1, 100.0), child(2, 200.0)],
            Pmi::default(),
        ),
        part("Plate", vec![coloured], vec![], plate_pmi),
        part("Pins", pins, vec![], pmi),
    ];
    (parts[1].part_number, parts[1].revision) = ("P-100", "B");
    run(|cx| write(&parts, 0, opts, cx)).unwrap()
}

/// The assembly read back is the one given: its three parts with their numbers and the three
/// places they are put in, the four bodies, the colours of a body and of one of its faces, the
/// layer, the materials of a whole part and of one body among others, and both parts' PMI.
#[test]
fn the_assembly_reads_back_as_given() {
    let w = assembly(&WriteOptions::default());
    let (ex, imp) = read_back(&w.clone().into_parts().0.text);
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);

    let tree = &imp.read.products;
    let part = |name: &str| tree.parts.iter().find(|p| p.name == name).unwrap();
    let mut parts: Vec<[&str; 3]> = tree
        .parts
        .iter()
        .map(|p| [&*p.name, &*p.part_number, &*p.revision])
        .collect();
    parts.sort_unstable();
    assert_eq!(
        parts,
        [
            ["Assembly", "", ""],
            ["Pins", "", ""],
            ["Plate", "P-100", "B"]
        ]
    );

    // Each body, found by a face the write gave an entity, against the one it was written from.
    let ((plate, plate_pmi), (pins, pins_pmi)) = (plate(), every_kind());
    let given = [vec![], vec![plate], pins];
    let built = |part: usize, body: usize| {
        let face = w.faces[part][body][0].1;
        let has = |b: &&scx_step::Built| b.faces.iter().any(|f| f.0 == face);
        imp.built.iter().find(has).unwrap()
    };
    assert_eq!(imp.built.len(), 4);
    for (p, bodies) in given.iter().enumerate() {
        for (k, was) in bodies.iter().enumerate() {
            let is = &built(p, k).body;
            assert_eq!(is.faces().count(), was.faces().count());
            assert_eq!(is.edges().count(), was.edges().count());
            assert_eq!(is.vertices().count(), was.vertices().count());
            let ((v, a, m), (volume, area, moments)) = (measure(is), measure(was));
            close(v, volume, 1e-9);
            close(a, area, 1e-9);
            (0..3).for_each(|i| close(m[i], moments[i], 1e-9));
        }
    }

    // Where each body is: the part it is of, and its origin and axes in the assembly.
    let (whole, pinned) = (built(1, 0).entity, [0, 1, 2].map(|k| built(2, k).entity));
    let mut placed: Vec<(u64, &str, [V; 3])> = tree
        .placed
        .iter()
        .map(|p| {
            let world = p.world.placed().unwrap();
            let of = &tree.parts[tree.instances[p.instance].part];
            let to = |x, y, z| {
                let p = world.apply(Point3::new(x, y, z));
                [p.x, p.y, p.z]
            };
            let ends = [to(0.0, 0.0, 0.0), to(1.0, 0.0, 0.0), to(0.0, 1.0, 0.0)];
            (p.body, &*of.name, ends)
        })
        .collect();
    placed.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let along = |x: f64| [[x, 0.0, 0.0], [x + 1.0, 0.0, 0.0], [x, 1.0, 0.0]];
    let mut expected = vec![(whole, "Plate", along(0.0)), (whole, "Plate", along(100.0))];
    expected.extend(pinned.map(|pin| (pin, "Pins", along(200.0))));
    expected.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(placed, expected);

    let look = presentation(&ex);
    let hole = cylinders(&given[1][0])[0].1;
    let hole = w.faces[1][0].iter().find(|f| f.0 == hole).unwrap().1;
    let styles: Vec<_> = look
        .styles
        .iter()
        .map(|(&id, s)| (id, s.colour, s.name.as_deref(), s.opacity))
        .collect();
    let mut expected = vec![
        (whole, [1.0, 0.0, 0.0], Some("Signal"), Some(0.25)),
        (hole, [0.0, 0.5, 0.0], None, None),
    ];
    expected.sort_by_key(|s| s.0);
    assert_eq!(styles, expected);
    let layers: Vec<_> = look.layers.iter().map(|l| (&*l.name, &*l.items)).collect();
    assert_eq!(layers, [("Plates", &[whole][..])]);

    let steel = |target| Stated {
        target,
        name: Some("Steel".into()),
        density: Some(7.85),
        name_too_long: false,
    };
    let materials = material::read(&ex);
    assert_eq!(materials.len(), 2);
    assert!(materials.contains(&steel(material::Target::Definition(
        part("Plate").definition
    ))));
    assert!(materials.contains(&steel(material::Target::Items {
        definition: Some(part("Pins").definition),
        items: vec![pinned[1]],
    })));

    let pmi = read_pmi(&ex);
    assert_eq!(pmi.skipped, []);
    assert_eq!(pmi.parts.len(), 2);
    for (name, k, given) in [("Plate", 1, &plate_pmi), ("Pins", 2, &pins_pmi)] {
        let of = |shape| rid(&get(&ex, shape).params()[2]) == part(name).definition;
        let read = pmi.parts.iter().find(|p| of(p.shape)).unwrap();
        assert_eq!(read.pmi, on_file_of(&w, k, given), "{name}");
    }
}

/// With no edition named the file is, byte for byte, the one the writer wrote before it knew of
/// editions: `plate_pmi.step`, written at 3e3dc89396. Naming the first gives it too.
#[test]
fn a_file_asked_for_no_edition_is_the_one_written_before_there_were_editions() {
    let before = include_str!("../data/plate_pmi.step");
    let default = WriteOptions::default();
    assert_eq!(default.edition, EditionChoice::LowestThatFits);
    assert_eq!(plate_text(default.clone()), before);
    let first = default.in_edition(Ap242Edition::First);
    assert_eq!(first.edition, EditionChoice::Named(Ap242Edition::First));
    assert_eq!(plate_text(first), before);
}

/// The lowest edition that holds a bare block, and an assembly with every record the writer has a
/// form for and no validation properties, is the first: nothing in either asks for more. A higher
/// one is taken where it is named, and leaves nothing out.
#[test]
fn the_first_edition_holds_whatever_the_writer_writes() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let bare = |opts: &WriteOptions| {
        run(|cx| write_bodies("Block", &[Body::new("Block", &b)], opts, cx)).unwrap()
    };
    let writes: [&dyn Fn(&WriteOptions) -> Written; 2] = [&bare, &assembly];
    let plain = WriteOptions::default().without_validation();
    for (write, opts) in writes.into_iter().zip([WriteOptions::default(), plain]) {
        let w = write(&opts);
        assert_eq!((w.edition, w.needing), (Ap242Edition::First, vec![]));
        assert_eq!(w.omitted, []);
        for edition in EDITIONS {
            let w = write(&opts.clone().in_edition(edition));
            assert_eq!((w.edition, w.needing), (edition, vec![]));
            assert_eq!(w.omitted, []);
        }
    }
}

/// Without validation properties the file is in each edition the first's but for two lines: the schema with the
/// edition's identifier and the protocol with its year. The reader takes the edition from the
/// first. The identifiers are those of ISO's long forms as MBx-IF lists them, the years those
/// ISO 10303-242 was published in.
#[test]
fn the_editions_differ_in_the_schema_line_and_the_protocol_record_only() {
    let plain = WriteOptions::default().without_validation();
    let first = assembly(&plain).into_parts().0.text;
    let schema = |id: &str| {
        format!(
            "FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 {id} \
             }}'));"
        )
    };
    let protocol = |year: &str| {
        format!(
            "#2=APPLICATION_PROTOCOL_DEFINITION('international standard',\
             'ap242_managed_model_based_3d_engineering',{year},#1);"
        )
    };
    let was = [schema("1 1 4"), protocol("2014")];
    for line in &was {
        assert_eq!(first.lines().filter(|l| l == line).count(), 1, "{line}");
    }
    let stated = [
        ("1 1 4", "2014"),
        ("3 1 4", "2020"),
        ("4 1 4", "2022"),
        ("7 1 4", "2025"),
    ];
    for (edition, (id, year)) in EDITIONS.into_iter().zip(stated) {
        let w = assembly(&plain.clone().in_edition(edition));
        let file = w.into_parts().0;
        let expected = first
            .replace(&was[0], &schema(id))
            .replace(&was[1], &protocol(year));
        assert!(file.text == expected, "edition {}", edition.number());
        let read = of_exchange(&parse(&file.text).unwrap().exchange);
        assert_eq!(read.protocol, Protocol::Ap242(Some(edition)));
        assert_eq!(read.doubt, None);
    }
}

/// The entities the writer has a form for, all in the long form of edition 1
/// (`ap242_is_mim_lf_v1.36.exp`) and in those of editions 2 to 4 with the same attributes in the
/// same order.
const IN_EVERY_EDITION: &str = "
    ADVANCED_BREP_SHAPE_REPRESENTATION ADVANCED_FACE ANGULARITY_TOLERANCE ANGULAR_LOCATION
    APPLICATION_CONTEXT APPLICATION_PROTOCOL_DEFINITION APPLIED_DOCUMENT_REFERENCE AREA_UNIT
    AXIS1_PLACEMENT AXIS2_PLACEMENT_2D AXIS2_PLACEMENT_3D BOUNDED_CURVE BOUNDED_SURFACE
    BOUNDED_SURFACE_CURVE BREP_WITH_VOIDS B_SPLINE_CURVE B_SPLINE_CURVE_WITH_KNOTS B_SPLINE_SURFACE
    B_SPLINE_SURFACE_WITH_KNOTS CARTESIAN_POINT CARTESIAN_TRANSFORMATION_OPERATOR_3D
    CENTRE_OF_SYMMETRY CIRCLE CIRCULAR_RUNOUT_TOLERANCE CLOSED_SHELL COAXIALITY_TOLERANCE COLOUR_RGB
    COMPOSITE_GROUP_SHAPE_ASPECT CONCENTRICITY_TOLERANCE CONICAL_SURFACE
    CONSTRUCTIVE_GEOMETRY_REPRESENTATION CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP
    CONTEXT_DEPENDENT_SHAPE_REPRESENTATION CURVE CURVE_REPLICA CYLINDRICAL_SURFACE
    CYLINDRICITY_TOLERANCE DATUM DATUM_FEATURE DATUM_REFERENCE_COMPARTMENT DATUM_REFERENCE_ELEMENT
    DATUM_SYSTEM DEFAULT_TOLERANCE_TABLE DEFAULT_TOLERANCE_TABLE_CELL DEFINITIONAL_REPRESENTATION DEGENERATE_TOROIDAL_SURFACE DERIVED_UNIT
    DERIVED_UNIT_ELEMENT DESCRIPTIVE_REPRESENTATION_ITEM DIMENSIONAL_CHARACTERISTIC_REPRESENTATION
    DIMENSIONAL_LOCATION DIMENSIONAL_SIZE DIMENSIONAL_SIZE_WITH_DATUM_FEATURE DIRECTION DOCUMENT
    DOCUMENT_PRODUCT_EQUIVALENCE DOCUMENT_TYPE EDGE_CURVE EDGE_LOOP ELLIPSE FACE_BOUND
    FACE_OUTER_BOUND FEATURE_FOR_DATUM_TARGET_RELATIONSHIP FILL_AREA_STYLE FILL_AREA_STYLE_COLOUR
    FLATNESS_TOLERANCE GEOMETRIC_ITEM_SPECIFIC_USAGE GEOMETRIC_REPRESENTATION_CONTEXT
    GEOMETRIC_REPRESENTATION_ITEM GEOMETRIC_TOLERANCE GEOMETRIC_TOLERANCE_RELATIONSHIP
    GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE GEOMETRIC_TOLERANCE_WITH_MODIFIERS
    GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT GLOBAL_UNIT_ASSIGNED_CONTEXT HYPERBOLA
    INTEGER_REPRESENTATION_ITEM INTERSECTION_CURVE ITEM_DEFINED_TRANSFORMATION
    ITEM_IDENTIFIED_REPRESENTATION_USAGE LENGTH_MEASURE_WITH_UNIT LENGTH_UNIT LIMITS_AND_FITS LINE
    LINE_PROFILE_TOLERANCE MANIFOLD_SOLID_BREP MANIFOLD_SURFACE_SHAPE_REPRESENTATION MASS_UNIT
    MEASURE_REPRESENTATION_ITEM MEASURE_WITH_UNIT
    MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION NAMED_UNIT
    NEXT_ASSEMBLY_USAGE_OCCURRENCE OBJECT_ROLE OFFSET_CURVE_3D OFFSET_SURFACE OPEN_SHELL
    ORIENTED_CLOSED_SHELL ORIENTED_EDGE PARABOLA PARALLELISM_TOLERANCE
    PARAMETRIC_REPRESENTATION_CONTEXT PCURVE PERPENDICULARITY_TOLERANCE PLACED_DATUM_TARGET_FEATURE
    PLANE PLANE_ANGLE_MEASURE_WITH_UNIT PLANE_ANGLE_UNIT PLUS_MINUS_TOLERANCE POLYLINE
    POSITION_TOLERANCE PRESENTATION_LAYER_ASSIGNMENT PRESENTATION_STYLE_ASSIGNMENT PRODUCT
    PRODUCT_CONTEXT PRODUCT_DEFINITION PRODUCT_DEFINITION_CONTEXT
    PRODUCT_DEFINITION_CONTEXT_ASSOCIATION PRODUCT_DEFINITION_CONTEXT_ROLE
    PRODUCT_DEFINITION_FORMATION PRODUCT_DEFINITION_SHAPE PRODUCT_RELATED_PRODUCT_CATEGORY
    PROPERTY_DEFINITION PROPERTY_DEFINITION_REPRESENTATION RATIONAL_B_SPLINE_CURVE
    RATIONAL_B_SPLINE_SURFACE RECTANGULAR_TRIMMED_SURFACE REPRESENTATION REPRESENTATION_CONTEXT
    REPRESENTATION_ITEM REPRESENTATION_RELATIONSHIP REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION
    ROLE_ASSOCIATION ROUNDNESS_TOLERANCE SEAM_CURVE SHAPE_ASPECT SHAPE_ASPECT_DERIVING_RELATIONSHIP
    SHAPE_ASPECT_RELATIONSHIP SHAPE_DEFINITION_REPRESENTATION SHAPE_DIMENSION_REPRESENTATION
    SHAPE_REPRESENTATION SHAPE_REPRESENTATION_RELATIONSHIP SHAPE_REPRESENTATION_WITH_PARAMETERS
    SHELL_BASED_SURFACE_MODEL SI_UNIT SOLID_ANGLE_UNIT SPHERICAL_SURFACE STRAIGHTNESS_TOLERANCE
    STYLED_ITEM SURFACE SURFACE_CURVE SURFACE_OF_LINEAR_EXTRUSION SURFACE_OF_REVOLUTION
    SURFACE_PROFILE_TOLERANCE SURFACE_REPLICA SURFACE_SIDE_STYLE SURFACE_STYLE_FILL_AREA
    SURFACE_STYLE_RENDERING_WITH_PROPERTIES SURFACE_STYLE_TRANSPARENT SURFACE_STYLE_USAGE
    SYMMETRY_TOLERANCE TOLERANCE_VALUE TOLERANCE_ZONE TOLERANCE_ZONE_FORM TOROIDAL_SURFACE
    TOTAL_RUNOUT_TOLERANCE TRIMMED_CURVE UNCERTAINTY_MEASURE_WITH_UNIT VECTOR VERTEX_LOOP
    VERTEX_POINT VOLUME_UNIT
";

/// Nothing the writer writes for the assembly, or for general tolerances, is an entity edition 1 lacks, whatever edition the
/// file states. A name missing here is to be looked up in the four schemas: one only a later
/// edition has must not be written into an earlier one.
#[test]
fn every_entity_written_is_one_of_the_first_edition() {
    let known: Vec<&str> = IN_EVERY_EDITION.split_ascii_whitespace().collect();
    let file = assembly(&WriteOptions::default()).into_parts().0;
    let general = Pmi {
        general: general::every_general(),
        ..Pmi::default()
    };
    let general = export_by(&[plate().0], general, WriteOptions::default());
    let general = general.unwrap().into_parts().0;
    let files = [&file, &general];
    let mut unknown: Vec<&str> = files
        .iter()
        .flat_map(|f| f.exchange.instances())
        .flat_map(|(_, e)| e.records())
        .map(|r| r.name.as_str())
        .filter(|n| !known.contains(n))
        .collect();
    unknown.sort_unstable();
    unknown.dedup();
    assert_eq!(unknown, [""; 0]);
}

/// The entity each `pmi validation property` of `w`'s file but the parts' own counts is on: its
/// names, in file order.
fn checked(w: &Written) -> Vec<Vec<String>> {
    let ex = w.clone().into_parts().0.exchange;
    let on = |id| -> Vec<String> {
        get(&ex, id)
            .records()
            .iter()
            .map(|r| r.name.clone())
            .collect()
    };
    let all = elements::stated(&ex).stated;
    all.iter().map(|s| on(s.entity)).collect()
}

/// Whether edition 1's `characterized_definition` takes the entity of these names: a shape
/// aspect or a relationship of two, not a tolerance or a size that is neither.
fn in_edition_1(names: &[String]) -> bool {
    !names
        .iter()
        .any(|n| n == "DIMENSIONAL_SIZE" || n.ends_with("_TOLERANCE"))
}

/// The records of `omitted` whose validation properties are left out for the edition; nothing
/// else is in it.
fn checks_left(omitted: &[(usize, Omitted)]) -> Vec<(usize, Record)> {
    let cause = PmiCause::CheckEdition {
        first: Ap242Edition::Second,
    };
    let one = |(part, o): &(usize, Omitted)| match o {
        Omitted::Check { record, cause: c } if *c == cause => (*part, *record),
        o => panic!("{o:?}"),
    };
    omitted.iter().map(one).collect()
}

/// The records of `w` whose validation properties took the file past edition 1; nothing else
/// did.
fn checks_needing(w: &Written) -> Vec<(usize, Record)> {
    let one = |n: &scx_step::write::Need| match n.element {
        Element::Check { part, record } if n.first == Ap242Edition::Second => (part, record),
        _ => panic!("{n:?}"),
    };
    w.needing.iter().map(one).collect()
}

/// The assembly with its validation properties, written and read back in both editions. With none
/// named it is in edition 2, for the properties of the tolerances and the ordinary sizes, a
/// pattern's among them. In edition 1 exactly these are left out and listed; the records, the
/// counts, the parts' own properties and those on datums, targets, locations and a size that is a
/// datum's feature stay.
#[test]
fn a_check_on_a_tolerance_or_an_ordinary_size_needs_edition_2() {
    let second = assembly(&WriteOptions::default());
    assert_eq!(
        (second.edition, &second.omitted),
        (Ap242Edition::Second, &vec![])
    );
    let first = assembly(&WriteOptions::default().in_edition(Ap242Edition::First));
    assert_eq!(
        (first.edition, &first.needing),
        (Ap242Edition::First, &vec![])
    );

    let pmis = [Pmi::default(), plate().1, every_kind().1];
    let mut expected = Vec::new();
    for (part, pmi) in pmis.iter().enumerate() {
        let ordinary = |d: &Dimension<On>| match d.measured {
            Measured::Size { .. } => d.datum.is_none(),
            Measured::Pattern { .. } => true,
            _ => false,
        };
        let sizes = pmi.dimensions.iter().enumerate();
        let sizes = sizes.filter(|(_, d)| ordinary(d));
        expected.extend(sizes.map(|(k, _)| (part, Record::Dimension(k))));
        expected.extend((0..pmi.tolerances.len()).map(|k| (part, Record::Tolerance(k))));
    }
    let pattern = |d: &Dimension<On>| matches!(d.measured, Measured::Pattern { .. });
    assert!(pmis[2].dimensions.iter().any(pattern));
    assert_eq!(checks_needing(&second), expected);
    assert_eq!(checks_left(&first.omitted), expected);

    let (all, kept) = (checked(&second), checked(&first));
    assert!(kept.iter().all(|names| in_edition_1(names)), "{kept:?}");
    assert!(all.iter().any(|names| !in_edition_1(names)));
    let legal: Vec<_> = all
        .into_iter()
        .filter(|names| in_edition_1(names))
        .collect();
    assert_eq!(kept, legal);
    let has = |name: &str| kept.iter().flatten().any(|n| n == name);
    for name in [
        "DATUM",
        "DIMENSIONAL_LOCATION",
        "PLACED_DATUM_TARGET_FEATURE",
        "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE",
    ] {
        assert!(has(name), "{name}");
    }

    let figures = |w: &Written| {
        let ex = w.clone().into_parts().0.exchange;
        let counts: Vec<_> = counts::stated(&ex)
            .stated
            .iter()
            .map(|s| (s.count, s.value))
            .collect();
        (counts, w.validation.len())
    };
    assert_eq!(figures(&first), figures(&second));
    for (w, edition) in [
        (&first, Ap242Edition::First),
        (&second, Ap242Edition::Second),
    ] {
        let ex = parse(&w.clone().into_parts().0.text).unwrap().exchange;
        assert_eq!(of_exchange(&ex).protocol, Protocol::Ap242(Some(edition)));
        let read = read_pmi(&ex);
        assert_eq!(read.skipped, []);
        let mut got: Vec<_> = read.parts.iter().map(|p| &p.pmi).collect();
        let mut given: Vec<_> = [1, 2].map(|k| on_file_of(w, k, &pmis[k])).into();
        for pmi in given.drain(..) {
            let at = got.iter().position(|g| **g == pmi);
            got.remove(at.expect("the part's PMI as given"));
        }
        assert!(got.is_empty());
    }
}

/// What asks for edition 2 is a property that is written on such a record, not the record: a size
/// nothing is stated of has none, a tolerance always has one, as it states its datum references
/// even where it has none; without validation properties nothing asks.
#[test]
fn only_a_check_that_is_written_asks_for_an_edition() {
    let b = block([0.0; 3], [40.0, 30.0, 10.0]);
    let face = on(0, Item::Face(plane(&b, 2, 10.0)));
    let far = on(0, Item::Face(plane(&b, 2, 0.0)));
    let corner = on(0, Item::Vertex(b.vertices().next().unwrap().id()));
    let sized = |items: Vec<On>, datum| {
        let size = Size::Thickness;
        dim(Measured::Size { size, items }, 10.0, None, None, datum)
    };
    let of = |dimensions, tolerances| Pmi {
        dimensions,
        tolerances,
        ..Pmi::default()
    };
    let flat = |item| {
        let flat = ToleranceKind::Flatness;
        tol(flat, "F1", 0.1, Zone::Width, None, vec![], vec![item])
    };
    let across = Measured::Distance {
        location: Location::Linear,
        from: vec![far],
        to: vec![face.clone()],
    };
    let size = Some(Record::Dimension(0));
    let cases = [
        (
            "a size of a face",
            of(vec![sized(vec![face.clone()], None)], vec![]),
            size,
        ),
        (
            "a size of a corner",
            of(vec![sized(vec![corner.clone()], None)], vec![]),
            None,
        ),
        (
            "a datum's size",
            of(vec![sized(vec![face], Some("A"))], vec![]),
            None,
        ),
        (
            "a distance",
            of(vec![dim(across, 10.0, None, None, None)], vec![]),
            None,
        ),
        (
            "a flatness of a corner",
            of(vec![], vec![flat(corner)]),
            Some(Record::Tolerance(0)),
        ),
    ];
    let export = |pmi: &Pmi<On>, opts: &WriteOptions| {
        let parts = [Part {
            name: "Block",
            bodies: vec![Body::new("Block", &b)],
            pmi: pmi.clone(),
            ..Part::default()
        }];
        let planned = run(|cx| plan(&parts, 0, opts, cx));
        let w = run(|cx| write(&parts, 0, opts, cx));
        match (&w, planned) {
            (Ok(w), Ok(p)) => assert_eq!(
                (w.edition, &w.needing, &w.omitted),
                (p.edition, &p.needing, &p.omitted)
            ),
            (Err(w), Err(p)) => assert_eq!(*w, p),
            other => panic!("{other:?}"),
        }
        w
    };
    let default = WriteOptions::default();
    let in_first = default.clone().in_edition(Ap242Edition::First);
    for (name, pmi, record) in cases {
        let records: Vec<_> = record.into_iter().map(|r| (0, r)).collect();
        let w = export(&pmi, &default).unwrap();
        let edition = [Ap242Edition::First, Ap242Edition::Second][records.len()];
        assert_eq!(w.edition, edition, "{name}");
        assert_eq!(checks_needing(&w), records, "{name}");
        let w = export(&pmi, &in_first).unwrap();
        assert_eq!(checks_left(&w.omitted), records, "{name}");
        assert!(
            checked(&w).iter().all(|names| in_edition_1(names)),
            "{name}"
        );

        // The strict option refuses that loss, and nothing else here.
        let strict = export(&pmi, &in_first.clone().refusing_unwritable());
        match record {
            Some(record) => assert_eq!(
                strict.unwrap_err(),
                WriteError::Pmi {
                    part: 0,
                    record,
                    cause: PmiCause::CheckEdition {
                        first: Ap242Edition::Second
                    },
                },
                "{name}"
            ),
            None => assert_eq!(strict.unwrap().omitted, [], "{name}"),
        }
        let strict = export(&pmi, &default.clone().refusing_unwritable()).unwrap();
        assert_eq!(
            (strict.edition, strict.omitted),
            (edition, vec![]),
            "{name}"
        );

        for opts in [&default, &in_first] {
            let w = export(&pmi, &opts.clone().without_validation()).unwrap();
            assert_eq!(w.edition, Ap242Edition::First, "{name}");
            assert_eq!((w.needing, w.omitted), (vec![], vec![]), "{name}");
        }
    }
    let cause = PmiCause::CheckEdition {
        first: Ap242Edition::Second,
    };
    assert_eq!(cause.name(), "step_pmi_check_edition");
    assert_eq!(
        cause.to_string(),
        "its validation properties need edition 2 of AP242"
    );
}

/// A size whose area is not within the accuracy asked has no property: that is what is listed, in
/// edition 1 too, and it asks for no edition.
#[test]
fn a_size_that_could_not_be_measured_asks_for_no_edition() {
    let (b, _) = plate();
    let wall = on(0, Item::Face(cylinders(&b)[0].1));
    let size = Size::Diameter;
    let items = vec![wall];
    let pmi = Pmi {
        dimensions: vec![dim(Measured::Size { size, items }, 12.0, None, None, None)],
        ..Pmi::default()
    };
    let parts = [Part {
        name: "Plate",
        bodies: vec![Body::new("Plate", &b)],
        pmi,
        ..Part::default()
    }];
    let mut opts = WriteOptions::default();
    opts.validation = Some(RelAccuracy::new(1e-30).unwrap());
    for opts in [opts.clone(), opts.in_edition(Ap242Edition::First)] {
        let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
        assert_eq!((w.edition, &w.needing), (Ap242Edition::First, &vec![]));
        let sizes = w.omitted.iter().filter(|(_, o)| {
            let record = Record::Dimension(0);
            matches!(o, Omitted::Affected { record: r, .. } if *r == record)
        });
        assert_eq!(sizes.count(), 1, "{:?}", w.omitted);
        let check = |o: &(usize, Omitted)| matches!(o.1, Omitted::Check { .. });
        assert!(!w.omitted.iter().any(check));
    }
}
