// Written for solidcorex. Apache-2.0.
//! What the writer states of a part beside its shape (issue 420): its description, the reference
//! designators of its occurrences, and the user attributes of a part, an occurrence and a face
//! with their numbers. The files are read back with this crate's own reader, and their entities
//! are compared with those of the CAx-IF recommended practices for user defined attributes 1.8.

use scx_boolean::{Faces, Membership, Rule, merge};
use scx_brep::FaceSide;
use scx_num::error::ErrorKind;
use scx_p21::protocol::Ap242Edition;
use scx_step::attributes::{self, Item, Limits, Measure, On, Quantity, Unit, Value};
use scx_step::write::{
    Attribute, AttributeCause, AttributeCounts, AttributePlace, Body, Child, Omitted, Part,
    WriteError, WriteOptions, Written, plan, write,
};

use super::*;

fn text(s: &str) -> Value {
    Value::Text(s.into())
}

fn quantity(quantity: Quantity, value: f64, unit: Unit) -> Value {
    Value::Measure(Measure {
        quantity,
        value,
        unit,
    })
}

fn length(value: f64) -> Value {
    quantity(Quantity::Length, value, Unit::Millimetre)
}

/// The file of `parts`, the root `parts[root]`, as [`write`] gives it and as it is parsed again.
fn file(parts: &[Part<'_>], root: usize) -> (Written, Exchange) {
    let w = run(|cx| write(parts, root, &WriteOptions::default(), cx)).unwrap();
    let ex = parse(&text_of(&w)).unwrap().exchange;
    (w, ex)
}

/// The text of a written file.
fn text_of(w: &Written) -> String {
    w.clone().into_parts().0.text
}

/// Every attribute of `ex`, which leaves none out: what it is on, its name, value and group.
fn attributes_of(ex: &Exchange) -> Vec<(On, String, Value, String)> {
    let found = attributes::read(ex, &Limits::default());
    assert_eq!(found.left_out, []);
    let of = found.attributes.into_iter();
    of.map(|a| {
        assert_eq!(a.component, None);
        let group = a.group.as_deref().unwrap_or("").to_owned();
        (a.on, a.name.to_string(), a.value, group)
    })
    .collect()
}

/// `list` as [`attributes_of`] gives it back from `on`.
fn as_read(on: &On, list: &[Attribute<'_>]) -> Vec<(On, String, Value, String)> {
    let of = list.iter();
    of.map(|a| (on.clone(), a.name.into(), a.value.clone(), a.group.into()))
        .collect()
}

/// The entity ids of `kind` in `ex`.
fn ids(ex: &Exchange, kind: &str) -> Vec<u64> {
    let all = ex.in_id_order();
    all.iter()
        .filter(|(_, e)| e.has(kind))
        .map(|(id, _)| id)
        .collect()
}

/// Counts with their names.
type Stated = Vec<(String, f64)>;

/// Each group of counts in `ex`, by the property they are of: `(the property's name, what it is
/// of, [(name, count)])`.
fn stated(ex: &Exchange) -> Vec<(String, u64, Stated)> {
    let mut out = Vec::new();
    for id in ids(ex, "PROPERTY_DEFINITION_REPRESENTATION") {
        let p = get(ex, id).params();
        let property = get(ex, rid(&p[0])).params();
        let items = get(ex, rid(&p[1])).params()[1].as_list().unwrap();
        let counts: Stated = items
            .iter()
            .map(|i| get(ex, rid(i)))
            .filter(|e| e.has("INTEGER_REPRESENTATION_ITEM"))
            .map(|e| (e.params()[0].as_str().unwrap(), &e.params()[1]))
            .filter(|(name, _)| !name.is_empty())
            .map(|(name, n)| (name.to_owned(), n.as_f64().unwrap()))
            .collect();
        if !counts.is_empty() {
            let name = property[0].as_str().unwrap().to_owned();
            out.push((name, rid(&property[2]), counts));
        }
    }
    out
}

/// The bracket of the issue: BR-7, revision C, described, with a coating of ZnNi and its
/// thickness of 0.02 mm, is read back as it was given.
#[test]
fn a_part_keeps_its_description_and_its_attributes() {
    let b = block([0.0; 3], [1.0, 2.0, 3.0]);
    let given = [
        Attribute::new("coating", text("ZnNi")),
        Attribute::new("coating thickness", length(0.02)),
    ];
    let part = Part {
        name: "Bracket",
        part_number: "BR-7",
        revision: "C",
        description: "bracket, left",
        bodies: vec![Body::new("Bracket", &b)],
        attributes: given.to_vec(),
        ..Part::default()
    };
    let (w, ex) = file(&[part], 0);
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    assert!(imp.unbuilt.is_empty(), "{:?}", imp.unbuilt);
    let [part] = &imp.read.products.parts[..] else {
        panic!("{:?}", imp.read.products.parts)
    };
    assert_eq!(
        (&*part.part_number, &*part.revision, &*part.name),
        ("BR-7", "C", "Bracket")
    );
    assert_eq!(
        (
            &*part.product_description,
            &*part.formation_description,
            &*part.description
        ),
        ("bracket, left", "", "")
    );
    let on = On::Part(ids(&ex, "PRODUCT_DEFINITION")[0]);
    assert_eq!(attributes_of(&ex), as_read(&on, &given));

    // The file in the form of the practice (sections 5.1, 7.1 and 7.3), and the length in the
    // unit of the geometry.
    let associations = ids(&ex, "GENERAL_PROPERTY_ASSOCIATION");
    assert_eq!(associations.len(), 2);
    for (id, a) in associations.iter().zip(&given) {
        let p = get(&ex, *id).params();
        assert_eq!(p[0].as_str(), Some(""));
        let (general, own) = (get(&ex, rid(&p[2])), get(&ex, rid(&p[3])));
        assert_eq!(general.name(), "GENERAL_PROPERTY");
        assert_eq!(general.params()[1].as_str(), Some(a.name));
        assert_eq!(own.name(), "PROPERTY_DEFINITION");
        assert_eq!(own.params()[0].as_str(), Some(a.name));
    }
    assert!(
        text_of(&w).contains("DESCRIPTIVE_REPRESENTATION_ITEM('','ZnNi')"),
        "{}",
        text_of(&w)
    );
    let measures = ids(&ex, "MEASURE_REPRESENTATION_ITEM");
    let thickness = measures
        .iter()
        .map(|id| get(&ex, *id).params())
        .find(|p| p[0].as_str() == Some(""))
        .unwrap();
    assert_eq!(
        thickness[1],
        Param::typed("LENGTH_MEASURE", Param::Real(0.02))
    );
    let context = &imp.read.bodies[0].context;
    assert_eq!(
        scx_p21::units::length_mm(&ex, rid(&thickness[2])),
        Some(1.0),
        "{context:?}"
    );
}

/// Every kind of value is read back as it was given: the largest and the smallest numbers, a text
/// with an apostrophe, a backslash and letters outside ASCII, a measure of each quantity in the
/// kernel's unit, in a unit of the caller's own and in SI units the kernel has no use for.
#[test]
fn every_kind_of_value_is_read_back_as_given() {
    let b = block([0.0; 3], [1.0; 3]);
    let named = |name: &str| Unit::Named(name.into());
    let other = |name: &str| Quantity::Other(name.into());
    let mut values = vec![
        text(""),
        text(" O'Brien \\ Prüfstück Ω 漢字 😀\n"),
        Value::Integer(0),
        Value::Integer(-12),
        Value::Integer(9_007_199_254_740_993),
        Value::Integer(i64::MIN),
        Value::Integer(i64::MAX),
        Value::Real(0.1),
        Value::Real(-3.0),
        Value::Real(f64::MAX),
        Value::Real(f64::MIN_POSITIVE),
        Value::Boolean(true),
        Value::Boolean(false),
        length(-0.02),
        quantity(Quantity::Angle, 0.5, Unit::Radian),
        quantity(Quantity::Area, 2.5, Unit::SquareMillimetre),
        quantity(Quantity::Volume, 3.5, Unit::CubicMillimetre),
        quantity(Quantity::Mass, 1200.0, Unit::Gram),
        quantity(Quantity::Time, 60.0, Unit::Second),
        quantity(Quantity::Ratio, 0.3, Unit::Missing),
        quantity(Quantity::Ratio, 7.85, named("gram centimetre^-3")),
        quantity(Quantity::Ratio, 0.2, named("watt metre^-1 kelvin^-1")),
        quantity(Quantity::Number, 4.0, named("teeth")),
        quantity(Quantity::Number, 4.0, named("newton")),
        // Exponents that no size is worked out from: written as a name.
        quantity(Quantity::Number, 4.0, named("metre second^-0.5")),
        quantity(Quantity::Ratio, 4.0, named("metre^12")),
        quantity(Quantity::Ratio, 7.85, named("kg/dm³")),
        quantity(Quantity::Length, 3.0, named("cubit")),
        quantity(Quantity::Angle, 3.0, named("turn")),
        quantity(Quantity::Area, 3.0, named("acre")),
        quantity(Quantity::Mass, 3.0, named("stone")),
        quantity(Quantity::Time, 3.0, named("shift")),
        quantity(Quantity::Time, 3.0, Unit::Missing),
    ];
    for (kind, unit) in [
        ("FORCE_MEASURE", "kilonewton"),
        ("PRESSURE_MEASURE", "pascal"),
        ("CELSIUS_TEMPERATURE_MEASURE", "degree celsius"),
        ("THERMODYNAMIC_TEMPERATURE_MEASURE", "kelvin"),
        ("ELECTRIC_CURRENT_MEASURE", "milliampere"),
        ("VELOCITY_MEASURE", "metre second^-1"),
        ("ABSORBED_DOSE_MEASURE", "gray"),
        ("ACCELERATION_MEASURE", "metre second^-2"),
        ("AMOUNT_OF_SUBSTANCE_MEASURE", "mole"),
        ("CAPACITANCE_MEASURE", "picofarad"),
        ("CONDUCTANCE_MEASURE", "siemens"),
        ("DOSE_EQUIVALENT_MEASURE", "sievert"),
        ("ELECTRIC_CHARGE_MEASURE", "coulomb"),
        ("ELECTRIC_POTENTIAL_MEASURE", "volt"),
        ("ENERGY_MEASURE", "joule"),
        ("ENERGY_MEASURE", "kilowatt second"),
        ("FREQUENCY_MEASURE", "hertz"),
        ("ILLUMINANCE_MEASURE", "lux"),
        ("INDUCTANCE_MEASURE", "henry"),
        ("LUMINOUS_FLUX_MEASURE", "lumen"),
        ("LUMINOUS_INTENSITY_MEASURE", "candela"),
        ("MAGNETIC_FLUX_DENSITY_MEASURE", "tesla"),
        ("MAGNETIC_FLUX_MEASURE", "weber"),
        ("POWER_MEASURE", "watt"),
        ("PRESSURE_MEASURE", "newton millimetre^-2"),
        ("RADIOACTIVITY_MEASURE", "becquerel"),
        ("RESISTANCE_MEASURE", "ohm"),
        ("SOLID_ANGLE_MEASURE", "steradian"),
        // Of no dimension in the schema.
        ("CONTEXT_DEPENDENT_MEASURE", "watt metre^-1 kelvin^-1"),
        // Not a name the reader gives, so not taken for the SI unit.
        ("FORCE_MEASURE", "Newton"),
        ("PRESSURE_MEASURE", "psi"),
    ] {
        values.push(quantity(other(kind), 2.0, named(unit)));
    }
    let mut names: Vec<String> = (0..values.len()).map(|i| format!("a{i}")).collect();
    // A name that only ends as a validation property's does is a user's.
    names[0] = "supplier validation property".into();
    let given: Vec<Attribute<'_>> = names
        .iter()
        .zip(&values)
        .map(|(name, value)| Attribute::new(name, value.clone()))
        .collect();
    let part = Part {
        bodies: vec![Body::new("Block", &b)],
        attributes: given.clone(),
        ..Part::default()
    };
    let (w, ex) = file(&[part], 0);
    let on = On::Part(ids(&ex, "PRODUCT_DEFINITION")[0]);
    assert_eq!(attributes_of(&ex), as_read(&on, &given));

    // An SI unit is written as one, with its dimension, and a whole number as a real.
    let elements = ids(&ex, "DERIVED_UNIT_ELEMENT");
    let gram_per_cc = elements.iter().any(|id| {
        let p = get(&ex, *id).params();
        p[1].as_f64() == Some(-3.0) && scx_p21::units::length_mm(&ex, rid(&p[0])) == Some(10.0)
    });
    assert!(gram_per_cc, "{}", text_of(&w));
    assert!(text_of(&w).contains("INTEGER_REPRESENTATION_ITEM('',-12.)"));
    assert!(
        text_of(&w).contains("INTEGER_REPRESENTATION_ITEM('',9007199254740993)"),
        "a number a real does not hold stays whole"
    );
}

/// The elements of a derived unit are a set. A factor that comes twice is an element of its own each
/// time, so a reader that takes each element once has the whole dimension, and the name is read
/// back as given.
#[test]
fn a_repeated_factor_of_a_unit_is_an_element_of_its_own() {
    let b = block([0.0; 3], [1.0; 3]);
    let named = |name: &str| Unit::Named(name.into());
    let energy = |unit| quantity(Quantity::Other("ENERGY_MEASURE".into()), 2.0, named(unit));
    let given = [
        // Shares its elements with the next, but for the metre that comes again.
        Attribute::new("plain", energy("kilogram metre^2 second^-2")),
        Attribute::new("twice", energy("kilogram metre metre second^-2")),
        Attribute::new("again", energy("metre kilogram second^-2 metre")),
        Attribute::new(
            "four",
            quantity(Quantity::Ratio, 2.0, named("metre metre metre metre")),
        ),
    ];
    let part = Part {
        bodies: vec![Body::new("Block", &b)],
        attributes: given.to_vec(),
        ..Part::default()
    };
    let (_, ex) = file(&[part], 0);
    let on = On::Part(ids(&ex, "PRODUCT_DEFINITION")[0]);
    assert_eq!(attributes_of(&ex), as_read(&on, &given));

    for (value, powers) in [
        (0, [1.0, 2.0, -2.0]),
        (1, [1.0, 2.0, -2.0]),
        (2, [1.0, 2.0, -2.0]),
        (3, [0.0, 4.0, 0.0]),
    ] {
        let item = ids(&ex, "MEASURE_REPRESENTATION_ITEM")
            .into_iter()
            .filter(|id| {
                let value = &get(&ex, *id).params()[1];
                ["ENERGY_MEASURE", "RATIO_MEASURE"]
                    .iter()
                    .any(|kind| *value == Param::typed(*kind, Param::Real(2.0)))
            })
            .nth(value)
            .unwrap();
        let unit = get(&ex, rid(&get(&ex, item).params()[2]));
        let listed = unit.params()[0].as_list().unwrap();
        let elements: std::collections::BTreeSet<u64> = listed.iter().map(rid).collect();
        assert_eq!(elements.len(), listed.len(), "each once: {listed:?}");
        let mut sums = [0.0; 3];
        for id in elements {
            let p = get(&ex, id).params();
            let si = get(&ex, rid(&p[0])).record("SI_UNIT").unwrap();
            let at = ["GRAM", "METRE", "SECOND"]
                .iter()
                .position(|n| si[1].as_enum() == Some(n));
            sums[at.unwrap()] += p[1].as_f64().unwrap();
        }
        assert_eq!(sums, powers, "{}", given[value].name);
    }
}

/// Attributes of one name, in one group or in groups of one name on two parts, come back each by
/// itself and in the order given. The writer cuts no text: one past the reader's limit is listed
/// there with its length, and a caller that allows it gets it whole.
#[test]
fn repeated_names_keep_their_order_and_a_long_text_is_whole() {
    let b = block([0.0; 3], [1.0; 3]);
    let long = "Oberfläche 'glatt' \\ ".repeat(5_000);
    let note = |s: &str| Attribute {
        group: "Notes",
        ..Attribute::new("note", text(s))
    };
    let parts = [
        Part {
            name: "Inner",
            bodies: vec![Body::new("Block", &b)],
            attributes: vec![note("z"), note("a"), note("a"), note(&long), note("m")],
            ..Part::default()
        },
        Part {
            name: "Outer",
            children: vec![Child::new(0, at([0.0; 3]))],
            attributes: vec![note("b")],
            ..Part::default()
        },
    ];
    let (w, ex) = file(&parts, 1);
    assert_eq!(w.omitted, []);
    let limits = Limits {
        text_bytes: long.len(),
        ..Limits::default()
    };
    let found = attributes::read(&ex, &limits);
    assert_eq!(found.left_out, []);
    let of = |given: &Part<'_>| {
        let texts = given.attributes.iter().map(|a| a.value.clone());
        texts.collect::<Vec<_>>()
    };
    let [first, second] = [0, 1].map(|at| {
        let mut all: Vec<&On> = found.attributes.iter().map(|a| &a.on).collect();
        all.dedup();
        assert_eq!(all.len(), 2);
        let on = all[at];
        let own = found.attributes.iter().filter(|a| a.on == *on);
        own.map(|a| {
            assert_eq!((&*a.name, a.group.as_deref()), ("note", Some("Notes")));
            a.value.clone()
        })
        .collect::<Vec<_>>()
    });
    // A part is written after those placed in it.
    assert_eq!([first, second], [of(&parts[0]), of(&parts[1])]);

    let short = attributes::read(&ex, &Limits::default());
    assert_eq!(short.attributes.len(), 5);
    let [left] = &short.left_out[..] else {
        panic!("{:?}", short.left_out)
    };
    let bytes = long.len();
    assert_eq!(left.reason, attributes::Reason::TooLong { bytes });
}

/// A plain number and a `CONTEXT_DEPENDENT_MEASURE` may be in any unit, one of the kernel's own
/// too. Such a value has no quantity to be converted by, so it is read back with the unit's name.
#[test]
fn a_number_may_be_in_a_unit_of_the_kernel() {
    let units = [
        (Unit::Millimetre, "millimetre"),
        (Unit::Radian, "radian"),
        (Unit::SquareMillimetre, "millimetre^2"),
        (Unit::CubicMillimetre, "millimetre^3"),
        (Unit::Gram, "gram"),
        (Unit::Second, "second"),
    ];
    let b = block([0.0; 3], [1.0; 3]);
    for of in [
        Quantity::Number,
        Quantity::Other("CONTEXT_DEPENDENT_MEASURE".into()),
    ] {
        let value = |unit: &Unit| quantity(of.clone(), 4.0, unit.clone());
        let part = |attributes| Part {
            bodies: vec![Body::new("Block", &b)],
            attributes,
            ..Part::default()
        };
        let given = units.iter().map(|(u, _)| Attribute::new("n", value(u)));
        let (w, ex) = file(&[part(given.collect())], 0);
        assert_eq!(w.omitted, []);
        let found: Vec<Value> = attributes_of(&ex).into_iter().map(|a| a.2).collect();
        let named = units.iter().map(|(_, name)| Unit::Named((*name).into()));
        let expected: Vec<Value> = named.map(|unit| value(&unit)).collect();
        assert_eq!(found, expected, "{of:?}");
        // Written once more, they are the same.
        let again = expected.iter().map(|v| Attribute::new("n", v.clone()));
        let (_, ex) = file(&[part(again.collect())], 0);
        let found: Vec<Value> = attributes_of(&ex).into_iter().map(|a| a.2).collect();
        assert_eq!(found, expected, "{of:?}");
    }
}

/// Two occurrences of one part keep their own designators and attributes, and the part's are
/// written once.
#[test]
fn each_occurrence_keeps_its_designator_and_its_attributes() {
    let b = block([0.0; 3], [1.0; 3]);
    let child = |designator, x, resistance| Child {
        name: "",
        reference_designator: designator,
        attributes: vec![Attribute::new("mounted", text(resistance))],
        ..Child::new(1, at([x, 0.0, 0.0]))
    };
    let of_part = [Attribute::new("kind", text("resistor"))];
    let parts = [
        Part {
            name: "Board",
            children: vec![
                child("R1", 0.0, "top"),
                child("R2", 5.0, "bottom"),
                Child::new(1, at([10.0, 0.0, 0.0])),
            ],
            ..Part::default()
        },
        Part {
            name: "Resistor",
            bodies: vec![Body::new("Resistor", &b)],
            attributes: of_part.to_vec(),
            ..Part::default()
        },
    ];
    let (w, ex) = file(&parts, 0);
    let imp = run(|cx| import(&ex, &ReadOptions::default(), cx)).unwrap();
    let links = ids(&ex, "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
    assert_eq!(links.len(), 3);
    let designators: Vec<Option<&str>> = links
        .iter()
        .map(|id| get(&ex, *id).params()[5].as_str())
        .collect();
    assert_eq!(designators, [Some("R1"), Some("R2"), None]);
    let uses = imp.read.products.instances.iter();
    let read: Vec<Option<&str>> = uses
        .filter_map(|i| i.by.as_ref())
        .map(|by| by.reference_designator.as_deref())
        .collect();
    assert_eq!(read, [Some("R1"), Some("R2"), None]);

    let resistor = ids(&ex, "PRODUCT_DEFINITION")
        .into_iter()
        .find(|id| {
            let formation = get(&ex, rid(&get(&ex, *id).params()[2])).params();
            get(&ex, rid(&formation[2])).params()[1].as_str() == Some("Resistor")
        })
        .unwrap();
    let mut expected = as_read(&On::Part(resistor), &of_part);
    for (link, c) in links.iter().zip(&parts[0].children) {
        expected.extend(as_read(&On::Occurrence(*link), &c.attributes));
    }
    assert_eq!(attributes_of(&ex), expected);

    // An occurrence's are counted at the part it is in (section 8).
    let count = |list: &[(&str, usize)]| {
        let mut n = AttributeCounts::default();
        for (what, x) in list {
            match *what {
                "part" => n.part = *x,
                "instance" => n.instance = *x,
                "text" => n.text = *x,
                other => panic!("{other}"),
            }
        }
        n
    };
    assert_eq!(
        w.attributes,
        [
            (0, count(&[("instance", 2), ("text", 2)])),
            (1, count(&[("part", 1), ("text", 1)])),
        ]
    );
}

/// The `ADVANCED_FACE`s of face `f` of the first body of part 0.
fn faces_of(w: &Written, f: FaceId) -> Vec<Item> {
    let mut ids: Vec<u64> = w.faces[0][0]
        .iter()
        .filter(|(face, _)| *face == f)
        .map(|(_, id)| *id)
        .collect();
    ids.sort_unstable();
    ids.dedup();
    ids.into_iter().map(Item::Face).collect()
}

/// A face's attributes are on one shape aspect that names the face; a face between two solids,
/// which the file has once in each, is named as both.
#[test]
fn a_face_keeps_its_attributes() {
    let b = block([0.0; 3], [1.0; 3]);
    let two = run(|cx| {
        let every = |_: Membership, _: Membership| true;
        let rule = Rule {
            solid: &|m: Membership| m == Membership::A || m == Membership::B,
            faces: Faces::Where(&every),
        };
        let right = block([1.0, 0.0, 0.0], [1.0; 3]);
        let cells = merge(&[&b, &right], cx).unwrap();
        cells.select(&rule, cx).unwrap().body
    });
    let wall = two
        .faces()
        .find(|f| FaceSide::BOTH.map(|s| f.shell(s).region().is_solid()) == [true, true])
        .unwrap()
        .id();
    let [first, second] = [0, 1].map(|i| b.faces().nth(i).unwrap().id());
    for (body, list, items) in [
        (
            &b,
            vec![
                (first, Attribute::new("finish", text("ground"))),
                (second, Attribute::new("finish", text("milled"))),
                (first, Attribute::new("roughness", length(0.0016))),
            ],
            1,
        ),
        (&two, vec![(wall, Attribute::new("bond", text("glue")))], 2),
    ] {
        let part = Part {
            bodies: vec![Body {
                face_attributes: &list,
                ..Body::new("Block", body)
            }],
            ..Part::default()
        };
        let (w, ex) = file(&[part], 0);
        let mut faces: Vec<_> = list.iter().map(|(face, _)| *face).collect();
        faces.sort_unstable();
        faces.dedup();
        let aspects = ids(&ex, "SHAPE_ASPECT");
        assert_eq!(aspects.len(), faces.len(), "one aspect for each face");
        let definition = Some(ids(&ex, "PRODUCT_DEFINITION")[0]);
        let mut expected = Vec::new();
        for (aspect, face) in aspects.into_iter().zip(faces) {
            let on = On::Shape {
                definition,
                aspect,
                items: faces_of(&w, face).into(),
            };
            let of = list.iter().filter(|(f, _)| *f == face);
            let of: Vec<Attribute<'_>> = of.map(|(_, a)| a.clone()).collect();
            let On::Shape { items: named, .. } = &on else {
                panic!("{on:?}")
            };
            assert_eq!(named.len(), items);
            expected.extend(as_read(&on, &of));
        }
        assert_eq!(attributes_of(&ex), expected);
        assert_eq!(w.attributes[0].1.face, list.len());
        // The aspects are the shape's own, no PMI and no material.
        assert!(material::read(&ex).is_empty());
        assert!(scx_step::pmi::read(&ex).parts.is_empty());
    }
}

/// The attributes of one group name on one element are one group; the same name on another
/// element is another one.
#[test]
fn a_group_holds_its_attributes() {
    let b = block([0.0; 3], [1.0; 3]);
    let of = |name, group| Attribute {
        group,
        ..Attribute::new(name, Value::Integer(1))
    };
    let given = [
        of("a", "First"),
        of("b", "Second"),
        of("c", ""),
        of("d", "First"),
    ];
    let face = [(b.faces().next().unwrap().id(), of("e", "First"))];
    let part = Part {
        bodies: vec![Body {
            face_attributes: &face,
            ..Body::new("Block", &b)
        }],
        attributes: given.to_vec(),
        ..Part::default()
    };
    let (w, ex) = file(&[part], 0);
    let read = attributes_of(&ex);
    let groups: Vec<(&str, &str)> = read.iter().map(|(_, n, _, g)| (&**n, &**g)).collect();
    assert_eq!(
        groups,
        [
            ("a", "First"),
            ("b", "Second"),
            ("c", ""),
            ("d", "First"),
            ("e", "First")
        ]
    );
    assert_eq!(w.attributes[0].1.groups, 3);
    let mut members: Stated = stated(&ex)
        .into_iter()
        .filter(|(name, ..)| name != "attribute validation property")
        .map(|(name, _, counts)| {
            assert_eq!(counts.len(), 1);
            assert_eq!(counts[0].0, "group user attributes");
            (name, counts[0].1)
        })
        .collect();
    members.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(
        members,
        [
            ("First".to_owned(), 1.0),
            ("First".to_owned(), 2.0),
            ("Second".to_owned(), 1.0)
        ]
    );
}

/// The file states how many attributes it has, as section 8 of the practice counts them: by what
/// they are on and by their type, a measure a second time, an occurrence's at the assembly. A
/// part without any states nothing, and a file without any is as it was.
#[test]
fn the_file_states_the_numbers_of_its_attributes() {
    let b = block([0.0; 3], [1.0; 3]);
    let face = [(
        b.faces().next().unwrap().id(),
        Attribute::new("flat", Value::Boolean(true)),
    )];
    let parts = [
        Part {
            name: "Assembly",
            children: vec![
                Child {
                    attributes: vec![Attribute::new("torque", Value::Real(2.0))],
                    ..Child::new(1, at([0.0; 3]))
                },
                Child::new(1, at([3.0, 0.0, 0.0])),
                Child::new(2, at([5.0, 0.0, 0.0])),
            ],
            ..Part::default()
        },
        Part {
            name: "Counted",
            bodies: vec![Body {
                face_attributes: &face,
                ..Body::new("Block", &b)
            }],
            attributes: vec![
                Attribute::new("a", text("x")),
                Attribute::new("b", text("y")),
                Attribute::new("c", Value::Integer(3)),
                Attribute::new("d", length(1.0)),
            ],
            ..Part::default()
        },
        Part {
            name: "Plain",
            bodies: vec![Body::new("Block", &b)],
            ..Part::default()
        },
        // The assembly twice, so the counted part four times: each states its own numbers once.
        Part {
            name: "Whole",
            children: [0.0, 9.0]
                .map(|y| Child::new(0, at([0.0, y, 0.0])))
                .to_vec(),
            ..Part::default()
        },
    ];
    let (w, ex) = file(&parts, 3);
    let expected = |counts: [usize; 9]| {
        [
            "part user attributes",
            "instance user attributes",
            "face user attributes",
            "integer user attributes",
            "real user attributes",
            "text user attributes",
            "boolean user attributes",
            "measure value user attributes",
            "user attribute groups",
        ]
        .into_iter()
        .zip(counts)
        .map(|(name, n)| (name.to_owned(), n as f64))
        .collect::<Stated>()
    };
    let product = |id: u64| {
        let formation = get(&ex, rid(&get(&ex, id).params()[2])).params();
        let product = get(&ex, rid(&formation[2])).params();
        product[1].as_str().unwrap().to_owned()
    };
    // the assembly states its number of children besides, in a property of its own (#482)
    let mut found: Vec<_> = stated(&ex)
        .into_iter()
        .filter(|(name, ..)| name != "assembly validation property")
        .map(|(name, of, counts)| (name, product(of), counts))
        .collect();
    found.sort_by(|a, b| a.1.cmp(&b.1));
    let property = "attribute validation property".to_owned();
    assert_eq!(
        found,
        [
            (
                property.clone(),
                "Assembly".to_owned(),
                expected([0, 1, 0, 0, 1, 0, 0, 0, 0])
            ),
            (
                property,
                "Counted".to_owned(),
                expected([4, 0, 1, 1, 1, 2, 1, 1, 0])
            ),
        ]
    );
    let stated: Vec<usize> = w.attributes.iter().map(|(part, _)| *part).collect();
    assert_eq!(stated, [0, 1]);

    let (w, ex) = file(&parts[2..3], 0);
    assert_eq!(w.attributes, []);
    for kind in ["GENERAL_PROPERTY", "GENERAL_PROPERTY_ASSOCIATION"] {
        assert_eq!(ids(&ex, kind), []);
    }
    assert!(!text_of(&w).contains("user attributes"));
}

/// An attribute the file cannot state is left out and listed with its place and its cause, the
/// file being the one without it, or, where the caller asks for it, refuses the whole file.
#[test]
fn an_attribute_that_cannot_be_written_is_listed_or_refused() {
    let b = block([0.0; 3], [1.0; 3]);
    // A face of another body, of an id this one does not have.
    let many = block_less_cylinder([4.0; 3], [2.0, 2.0, -1.0], 1.0, 6.0);
    let no_face = many
        .faces()
        .map(|f| f.id())
        .find(|f| b.face(*f).is_none())
        .unwrap();
    let good = Attribute::new("good", text("x"));
    let in_group = Attribute {
        group: "Material property",
        ..good.clone()
    };
    let named = |unit: &str| Unit::Named(unit.into());
    let measured = |kind: &str, unit| quantity(Quantity::Other(kind.into()), 1.0, named(unit));
    for (bad, cause) in [
        (
            Attribute::new("Semantic Text", text("x")),
            AttributeCause::Reserved,
        ),
        (
            Attribute::new("material property", text("x")),
            AttributeCause::Reserved,
        ),
        (
            Attribute::new("geometric validation property", text("x")),
            AttributeCause::Reserved,
        ),
        (
            Attribute::new(" Attribute Validation Property", text("x")),
            AttributeCause::Reserved,
        ),
        (
            Attribute::new("PMI validation property", text("x")),
            AttributeCause::Reserved,
        ),
        (
            Attribute::new("Tessellated Validation Property ", text("x")),
            AttributeCause::Reserved,
        ),
        (
            Attribute {
                group: " PMI Validation Property ",
                ..good.clone()
            },
            AttributeCause::Reserved,
        ),
        (in_group, AttributeCause::Reserved),
        (
            Attribute::new("r", Value::Real(f64::NAN)),
            AttributeCause::NotFinite,
        ),
        (
            Attribute::new("r", length(f64::INFINITY)),
            AttributeCause::NotFinite,
        ),
        (
            Attribute::new("m", quantity(Quantity::Length, 1.0, Unit::Gram)),
            AttributeCause::Unit,
        ),
        // SI units of another dimension.
        (
            Attribute::new("m", measured("FORCE_MEASURE", "metre")),
            AttributeCause::Unit,
        ),
        (
            Attribute::new("m", measured("PRESSURE_MEASURE", "newton metre^-1")),
            AttributeCause::Unit,
        ),
        (
            Attribute::new("m", quantity(Quantity::Length, 1.0, named("second"))),
            AttributeCause::Unit,
        ),
        (
            Attribute::new("m", quantity(Quantity::Ratio, 1.0, named("millimetre"))),
            AttributeCause::Unit,
        ),
        (
            Attribute::new("m", quantity(Quantity::Ratio, 1.0, Unit::Millimetre)),
            AttributeCause::Unit,
        ),
        (
            Attribute::new(
                "m",
                quantity(Quantity::Other("FORCE_MEASURE".into()), 1.0, Unit::Second),
            ),
            AttributeCause::Unit,
        ),
        (
            Attribute::new("m", measured("FORCE", "newton")),
            AttributeCause::Quantity,
        ),
    ] {
        let part = |attributes| Part {
            bodies: vec![Body::new("Block", &b)],
            attributes,
            ..Part::default()
        };
        listed_or_refused(
            &[part(vec![good.clone(), bad.clone()])],
            &[part(vec![good.clone()])],
            (AttributePlace::Part { index: 1 }, bad.name),
            cause,
        );
    }

    let face = b.faces().next().unwrap().id();
    let on_faces = [(face, good.clone()), (no_face, good.clone())];
    let body = |face_attributes| Part {
        bodies: vec![Body {
            face_attributes,
            ..Body::new("Block", &b)
        }],
        ..Part::default()
    };
    listed_or_refused(
        &[body(&on_faces)],
        &[body(&on_faces[..1])],
        (AttributePlace::Face { body: 0, index: 1 }, "good"),
        AttributeCause::NotItsFace { face: no_face },
    );

    let bad = Attribute::new("r", Value::Real(f64::NAN));
    let assembly = |attributes| {
        [
            Part {
                children: vec![
                    Child::new(1, at([5.0, 0.0, 0.0])),
                    Child {
                        attributes,
                        ..Child::new(1, at([0.0; 3]))
                    },
                ],
                ..Part::default()
            },
            Part {
                bodies: vec![Body::new("Block", &b)],
                ..Part::default()
            },
        ]
    };
    listed_or_refused(
        &assembly(vec![bad]),
        &assembly(vec![]),
        (AttributePlace::Child { child: 1, index: 0 }, "r"),
        AttributeCause::NotFinite,
    );
}

/// `parts` is written as `without` and the attribute `name` at `at` in part 0 listed, before the
/// write and after it, or refused for it.
fn listed_or_refused(
    parts: &[Part<'_>],
    without: &[Part<'_>],
    (at, name): (AttributePlace, &str),
    cause: AttributeCause,
) {
    let name = name.to_owned();
    let opts = WriteOptions::default();
    let w = run(|cx| write(parts, 0, &opts, cx)).unwrap();
    let listed = Omitted::Attribute {
        at,
        name: name.clone(),
        cause,
    };
    assert_eq!(w.omitted, [(0, listed)]);
    let planned = run(|cx| plan(parts, 0, &opts, cx)).unwrap();
    assert_eq!(planned.omitted, w.omitted);
    let plain = run(|cx| write(without, 0, &opts, cx)).unwrap();
    assert_eq!(text_of(&w), text_of(&plain));

    let strict = opts.refusing_unwritable();
    let expected = WriteError::Attribute {
        part: 0,
        at,
        name,
        cause,
    };
    for e in [
        run(|cx| write(parts, 0, &strict, cx)).unwrap_err(),
        run(|cx| plan(parts, 0, &strict, cx)).unwrap_err(),
    ] {
        assert_eq!(e, expected);
        assert_eq!((e.kind(), e.name()), (ErrorKind::Refused, cause.name()));
    }
}

/// The attributes of the parts of the 17 NIST AP242 files, written on a block, are read back the
/// same: every value, unit and group. Without `SCX_CORPUS_CACHE` (or the files) the test says so
/// and passes.
#[test]
fn the_attributes_of_the_nist_files_are_written_and_read_back() {
    let dir = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from);
    let list = dir.and_then(|d| std::fs::read_dir(d.join("nist-pmi/NIST-PMI-STEP-Files")).ok());
    let Some(list) = list else {
        eprintln!("SCX_CORPUS_CACHE not set or without the NIST PMI files: not read");
        return;
    };
    let b = block([0.0; 3], [1.0; 3]);
    let mut total = 0;
    let paths = list.filter_map(|e| e.ok().map(|e| e.path()));
    for path in paths.filter(|p| p.to_string_lossy().contains("ap242")) {
        let Ok(text) = std::fs::read_to_string(&path) else {
            continue;
        };
        let source = parse(&text).unwrap().exchange;
        let unlimited = Limits {
            attributes: usize::MAX,
            ..Limits::default()
        };
        let read = attributes::read(&source, &unlimited).attributes;
        let of_part = read.iter().filter(|a| matches!(a.on, On::Part(_)));
        let given: Vec<Attribute<'_>> = of_part
            .map(|a| Attribute {
                name: &a.name,
                value: a.value.clone(),
                group: a.group.as_deref().unwrap_or(""),
            })
            .collect();
        let part = Part {
            bodies: vec![Body::new("Block", &b)],
            attributes: given.clone(),
            ..Part::default()
        };
        let (_, ex) = file(&[part], 0);
        let again = attributes::read(&ex, &unlimited);
        assert_eq!(again.left_out, [], "{path:?}");
        let again: Vec<_> = again
            .attributes
            .iter()
            .map(|a| (&*a.name, &a.value, a.group.as_deref().unwrap_or("")))
            .collect();
        let given: Vec<_> = given.iter().map(|a| (a.name, &a.value, a.group)).collect();
        assert_eq!(again, given, "{path:?}");
        total += given.len();
    }
    assert!(total > 500, "{total}");
}

/// An assembly whose parts have a number, a revision, a description, attributes with units and a
/// material each, and whose occurrences have a designator and attributes, comes back from the file
/// with all of them, in every edition.
#[test]
fn what_an_assembly_says_comes_back_in_every_edition() {
    let b = block([0.0; 3], [1.0, 2.0, 3.0]);
    let of = |name: &str, density| Material {
        name: name.to_owned(),
        density,
    };
    let (steel, brass) = (of("1.4301", 7.9), of("CW614N", 8.47));
    let other = |name: &str| Quantity::Other(name.into());
    let named = |name: &str| Unit::Named(name.into());
    let measures = [
        ("thickness", length(0.02)),
        ("bend", quantity(Quantity::Angle, 1.5, Unit::Radian)),
        (
            "coated",
            quantity(Quantity::Area, 22.0, Unit::SquareMillimetre),
        ),
        (
            "filled",
            quantity(Quantity::Volume, 6.0, Unit::CubicMillimetre),
        ),
        ("weight", quantity(Quantity::Mass, 47.4, Unit::Gram)),
        ("cycle", quantity(Quantity::Time, 90.0, Unit::Second)),
        (
            "load",
            quantity(other("FORCE_MEASURE"), 2.5, named("newton")),
        ),
        ("hardness", quantity(Quantity::Number, 58.0, named("HRC"))),
    ];
    let in_group = |(name, value)| Attribute {
        group: "Fertigung",
        ..Attribute::new(name, value)
    };
    let part = |number, name, description, material| Part {
        name,
        part_number: number,
        revision: "C",
        description,
        bodies: vec![Body {
            material: Some(material),
            ..Body::new(name, &b)
        }],
        ..Part::default()
    };
    let child = |part, x, designator, side| Child {
        reference_designator: designator,
        attributes: vec![Attribute::new("mounted", text(side))],
        ..Child::new(part, at([x, 0.0, 0.0]))
    };
    let parts = [
        Part {
            name: "Board",
            part_number: "BD-1",
            revision: "A",
            description: "the whole",
            children: vec![
                child(1, 0.0, "R1", "top"),
                child(1, 5.0, "R2", "bottom"),
                child(2, 9.0, "X1", "top"),
            ],
            attributes: vec![Attribute::new("checked", Value::Boolean(true))],
            ..Part::default()
        },
        Part {
            attributes: measures.map(in_group).to_vec(),
            ..part("BR-7", "Bracket", "Halter, links \u{2300}5", &steel)
        },
        Part {
            attributes: vec![Attribute::new("pieces", Value::Integer(4))],
            ..part("PN-2", "Pin", "it's a pin", &brass)
        },
    ];
    let editions = [
        Ap242Edition::First,
        Ap242Edition::Second,
        Ap242Edition::Third,
        Ap242Edition::Fourth,
    ];
    for edition in editions {
        let options = WriteOptions::default().in_edition(edition);
        let w = run(|cx| write(&parts, 0, &options, cx)).unwrap();
        assert_eq!((w.edition, &w.omitted[..]), (edition, &[][..]));
        let ex = parse(&text_of(&w)).unwrap().exchange;
        let read = read(&ex, &ReadOptions::default()).unwrap();

        // Each part by its number, and the definition it has in the file.
        let definitions = ids(&ex, "PRODUCT_DEFINITION");
        let of_part = |p: &Part<'_>| {
            let has = |id: &u64| {
                let formation = get(&ex, rid(&get(&ex, *id).params()[2])).params();
                get(&ex, rid(&formation[2])).params()[0].as_str() == Some(p.part_number)
            };
            definitions.iter().copied().find(has).unwrap()
        };
        assert_eq!(read.products.parts.len(), parts.len());
        for given in &parts {
            let mut all = read.products.parts.iter();
            let found = all.find(|p| p.part_number == given.part_number).unwrap();
            assert_eq!(
                (&*found.name, &*found.revision, &*found.product_description),
                (given.name, given.revision, given.description)
            );
        }

        // The attributes, the units and the group of each part and of each occurrence.
        let mut expected = Vec::new();
        for given in &parts {
            expected.extend(as_read(&On::Part(of_part(given)), &given.attributes));
        }
        let links = ids(&ex, "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
        assert_eq!(links.len(), 3);
        for (link, given) in links.iter().zip(&parts[0].children) {
            expected.extend(as_read(&On::Occurrence(*link), &given.attributes));
        }
        let found = attributes_of(&ex);
        // Each is one of those expected, taken once.
        for a in &found {
            let at = expected.iter().position(|e| e == a);
            expected.swap_remove(at.unwrap_or_else(|| panic!("{a:?} in {edition:?}")));
        }
        assert_eq!(expected, [], "{edition:?}");

        let uses = read.products.instances.iter().filter_map(|i| i.by.as_ref());
        let designators: Vec<_> = uses.map(|by| by.reference_designator.as_deref()).collect();
        assert_eq!(designators, [Some("R1"), Some("R2"), Some("X1")]);

        let mut materials = material::read(&ex);
        materials.sort_by_key(|m| m.density.map(f64::to_bits));
        let stated = |p, m: &Material| material::Stated {
            target: Target::Definition(of_part(p)),
            name: Some(m.name.clone()),
            density: Some(m.density),
            name_too_long: false,
        };
        assert_eq!(
            materials,
            [stated(&parts[1], &steel), stated(&parts[2], &brass)]
        );
    }
}

/// An assembly that has the pin `body` twice, the part of `own` and the second pin of `other`.
fn two_pins<'a>(body: &'a Brep, own: &'a Material, other: &'a Material) -> [Part<'a>; 2] {
    [
        Part {
            children: vec![
                Child::new(1, at([0.0; 3])),
                Child {
                    material: Some(other),
                    ..Child::new(1, at([5.0, 0.0, 0.0]))
                },
            ],
            ..Part::default()
        },
        Part {
            name: "Pin",
            bodies: vec![Body {
                material: Some(own),
                ..Body::new("Pin", body)
            }],
            ..Part::default()
        },
    ]
}

/// A material on one occurrence is written on that occurrence and read back there; the part keeps
/// its own, and a density that is none refuses the file.
#[test]
fn an_occurrence_keeps_its_own_material() {
    let b = block([0.0; 3], [1.0; 3]);
    let of = |name: &str, density| Material {
        name: name.to_owned(),
        density,
    };
    let (steel, brass) = (of("Steel", 7.85), of("Brass", 8.5));
    let (_, ex) = file(&two_pins(&b, &steel, &brass), 0);
    let links = ids(&ex, "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
    let of_parts = material::read(&ex);
    let [own] = &of_parts[..] else {
        panic!("{of_parts:?}")
    };
    assert!(matches!(own.target, Target::Definition(_)));
    assert_eq!(
        (own.name.as_deref(), own.density),
        (Some("Steel"), Some(7.85))
    );
    let on_second = material::OnOccurrence {
        occurrence: links[1],
        name: Some("Brass".into()),
        density: Some(8.5),
        name_too_long: false,
    };
    assert_eq!(material::occurrences(&ex), [on_second]);
    assert_eq!(attributes_of(&ex), []);

    for density in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let bad = of("Brass", density);
        let parts = two_pins(&b, &steel, &bad);
        let e = run(|cx| write(&parts, 0, &WriteOptions::default(), cx)).unwrap_err();
        assert_eq!(e, WriteError::ChildDensity { part: 0, child: 1 });
        assert_eq!(
            (e.kind(), e.name()),
            (ErrorKind::Refused, "step_write_child_density")
        );
    }
}

/// A material on an occurrence inside an assembly that is itself placed twice is written once, on
/// the occurrence each of its placements goes back to, in every edition; what is read is written
/// and read again as the same.
#[test]
fn a_material_on_a_nested_occurrence_comes_back_at_each_placement() {
    let b = block([0.0; 3], [1.0; 3]);
    let of = |name: &str, density| Material {
        name: name.to_owned(),
        density,
    };
    let (steel, brass, zinc) = (of("Steel", 7.85), of("Brass", 8.5), of("Zinc", 7.14));
    let pins = two_pins(&b, &steel, &brass);
    // The top has the assembly of two pins twice, the second time of zinc, and a pin of its own.
    let [mut pair, pin] = pins;
    pair.name = "Pair";
    let top = Part {
        name: "Top",
        children: vec![
            Child::new(1, at([0.0; 3])),
            Child {
                material: Some(&zinc),
                ..Child::new(1, at([0.0, 9.0, 0.0]))
            },
            Child::new(2, at([0.0, 0.0, 9.0])),
        ],
        ..Part::default()
    };
    for c in &mut pair.children {
        c.part = 2;
    }
    let parts = [top, pair, pin];
    // The material of each placement of a part, from the top down, by the occurrence it has.
    let placed = |ex: &Exchange| {
        let of: Vec<_> = material::occurrences(ex);
        let read = read(ex, &ReadOptions::default()).unwrap();
        let tree = read.products;
        let name = |i: &scx_step::Instance| tree.parts[i.part].name.clone();
        let mut all: Vec<_> = tree.instances.iter().collect();
        all.sort_by_key(|i| i.parent);
        all.iter()
            .map(|i| {
                let by = i.by.as_ref().map(|by| by.entity);
                let mut own = of.iter().filter(|m| Some(m.occurrence) == by);
                let own = own.next().map(|m| (m.name.clone(), m.density));
                (name(i), own)
            })
            .collect::<Vec<_>>()
    };
    for edition in [
        Ap242Edition::First,
        Ap242Edition::Second,
        Ap242Edition::Third,
        Ap242Edition::Fourth,
    ] {
        let options = WriteOptions::default().in_edition(edition);
        let w = run(|cx| write(&parts, 0, &options, cx)).unwrap();
        assert_eq!((w.edition, &w.omitted[..]), (edition, &[][..]));
        let (ex, imported) = read_back(&text_of(&w));
        assert_eq!(imported.built.len(), 1);
        let found = placed(&ex);
        let count = |name: &str, own: Option<&Material>| {
            let own = own.map(|m| (Some(m.name.clone()), Some(m.density)));
            let same = found.iter().filter(|(n, o)| n == name && *o == own);
            same.count()
        };
        assert_eq!(found.len(), 8, "{found:?}");
        assert_eq!((count("Top", None), count("Pair", None)), (1, 1));
        assert_eq!(count("Pair", Some(&zinc)), 1);
        assert_eq!((count("Pin", None), count("Pin", Some(&brass))), (3, 2));
        // Two occurrences state one, not each of their placements; the part keeps its own.
        assert_eq!(material::occurrences(&ex).len(), 2);
        let own: Vec<_> = material::read(&ex).into_iter().map(|m| m.name).collect();
        assert_eq!(own, [Some("Steel".to_owned())]);
        assert_eq!(material::products(&ex), []);
        assert_eq!(attributes_of(&ex), []);

        // Written once more from what was read.
        let of_read = |occurrence: u64| {
            let all = material::occurrences(&ex);
            let m = all.into_iter().find(|m| m.occurrence == occurrence)?;
            Some(of(&m.name?, m.density?))
        };
        let links = ids(&ex, "NEXT_ASSEMBLY_USAGE_OCCURRENCE");
        let again: Vec<_> = links.iter().map(|&id| of_read(id)).collect();
        let mut next = 0;
        let mut second = parts.clone();
        // The writer has the occurrences of a part before those of the parts below it.
        for part in [0, 1] {
            for c in &mut second[part].children {
                c.material = again[next].as_ref();
                next += 1;
            }
        }
        assert_eq!(next, links.len());
        let w2 = run(|cx| write(&second, 0, &options, cx)).unwrap();
        assert!(text_of(&w2) == text_of(&w), "{edition:?}");
    }
}

/// A material's name of any length is in the file. The reader gives one of up to 4,096 bytes; of a
/// longer one, on a body, a part or an occurrence, it says that it is there, so none of them is
/// taken for the material of another.
#[test]
fn a_long_name_of_a_material_is_written_and_never_lost_in_silence() {
    let b = block([0.0; 3], [1.0; 3]);
    for (bytes, given) in [(4096, true), (4097, false)] {
        let of = |start: &str, density| Material {
            name: format!("{start:x<bytes$}"),
            density,
        };
        let (steel, brass) = (of("Steel", 7.85), of("Brass", 8.5));
        let mut parts = two_pins(&b, &steel, &brass);
        let (w, ex) = file(&parts, 0);
        assert!(
            [&steel, &brass]
                .iter()
                .all(|m| text_of(&w).contains(&m.name))
        );
        let name = |m: &Material| given.then(|| m.name.clone());
        let own = material::read(&ex);
        let [of_part] = &own[..] else {
            panic!("{own:?}")
        };
        assert_eq!(
            (&of_part.name, of_part.density, of_part.name_too_long),
            (&name(&steel), Some(7.85), !given)
        );
        let on = material::occurrences(&ex);
        let [of_place] = &on[..] else {
            panic!("{on:?}")
        };
        assert_eq!(
            (&of_place.name, of_place.density, of_place.name_too_long),
            (&name(&brass), Some(8.5), !given)
        );

        // Two bodies of their own materials.
        parts[1].bodies.push(Body {
            material: Some(&brass),
            ..Body::new("Cap", &b)
        });
        let (_, ex) = file(&parts, 0);
        let own = material::read(&ex);
        assert!(own.iter().all(|m| matches!(m.target, Target::Items { .. })));
        let own: Vec<_> = own
            .into_iter()
            .map(|m| (m.name, m.density, m.name_too_long))
            .collect();
        let said = |m: &Material| (name(m), Some(m.density), !given);
        assert_eq!(own, [said(&steel), said(&brass)]);
    }
}

/// The numbers of attributes are validation properties: without those the file states none, of a
/// part, an assembly or a group. The attributes and their groups are as they were, and the caller
/// has the numbers.
#[test]
fn without_validation_no_number_of_attributes_is_stated() {
    let b = block([0.0; 3], [1.0; 3]);
    let parts = [
        Part {
            name: "Assembly",
            children: vec![Child {
                attributes: vec![Attribute::new("torque", Value::Real(2.0))],
                ..Child::new(1, at([0.0; 3]))
            }],
            ..Part::default()
        },
        Part {
            name: "Grouped",
            bodies: vec![Body::new("Block", &b)],
            attributes: vec![
                Attribute {
                    group: "Coating",
                    ..Attribute::new("a", text("ZnNi"))
                },
                Attribute::new("b", length(1.0)),
            ],
            ..Part::default()
        },
    ];
    let (with, stating) = file(&parts, 0);
    assert_eq!(stated(&stating).len(), 4);
    let opts = WriteOptions::default().without_validation();
    let w = run(|cx| write(&parts, 0, &opts, cx)).unwrap();
    let ex = parse(&text_of(&w)).unwrap().exchange;
    assert_eq!(stated(&ex), []);
    assert!(!text_of(&w).contains("validation property"));
    let named = |ex| attributes_of(ex).into_iter().map(|(_, n, v, g)| (n, v, g));
    assert!(named(&ex).eq(named(&stating)));
    assert_eq!(named(&ex).filter(|a| a.2 == "Coating").count(), 1);
    assert_eq!(w.attributes, with.attributes);
    assert_eq!(w.attributes.len(), 2);
}
