// Written for solidcorex. Apache-2.0.
//! The user attributes of a STEP file (issue 420): both written forms, each kind of value with
//! its unit, what an attribute is on, groups, the limits, and what is left out with its reason.
//! The small files are written here; the 17 NIST AP242 files are read where they were fetched.
//! Expected values follow from the numbers in the files.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::Exchange;
use scx_p21::exchange::Param;
use scx_step::attributes::{
    Attribute, Item, LeftOut, Limits, Measure, On, Quantity, Read, Reason, Unit, Value, read,
};
use scx_step::material::Target;
use scx_step::write::{Body, Material, Part, WriteOptions, write, write_bodies};
use scx_step::{ImportWarning, ReadOptions, import};

const MM: &str = "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )";
const INCH: &str = "( CONVERSION_BASED_UNIT('INCH',#2) LENGTH_UNIT() NAMED_UNIT(*) );\n\
     #2=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#3);\n\
     #3=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )";

/// The part of [`file`]: its `PRODUCT_DEFINITION`.
const PART: u64 = 12;

/// A file of `entities`.
fn exchange(entities: &str) -> Exchange {
    scx_p21::parse(&format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{entities}ENDSEC;\nEND-ISO-10303-21;\n"
    ))
    .unwrap()
    .exchange
}

/// A file of one part ([`PART`], its shape #13) with a solid (#20), two faces (#30, #31), an edge
/// (#32) and a vertex (#33), lengths in unit #1 (`length_unit`) and angles in degrees (#4), and
/// `entities` after them.
fn file(length_unit: &str, entities: &str) -> Exchange {
    exchange(&format!(
        "#1={length_unit};\n\
         #4=( CONVERSION_BASED_UNIT('DEGREE',#6) NAMED_UNIT(*) PLANE_ANGLE_UNIT() );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#4)) REPRESENTATION_CONTEXT('','3D') );\n\
         #6=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925),#7);\n\
         #7=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
         #10=PRODUCT('BR-7','bracket','',());\n#11=PRODUCT_DEFINITION_FORMATION('C','',#10);\n\
         #12=PRODUCT_DEFINITION('design','',#11,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #20=MANIFOLD_SOLID_BREP('',#21);\n#21=CLOSED_SHELL('',(#30,#31));\n\
         #30=ADVANCED_FACE('',(),$,.T.);\n#31=ADVANCED_FACE('',(),$,.T.);\n\
         #32=EDGE_CURVE('',#33,#33,$,.T.);\n#33=VERTEX_POINT('',$);\n\
         {entities}"
    ))
}

/// The attribute `name` on `#target`, its entities numbered from `#at`: the general property, the
/// property, its representation of item `#at+3` (`item`) and the association, `#at+5`.
fn attribute(at: u64, name: &str, target: u64, item: &str) -> String {
    let (p, l, r, i, a) = (at + 1, at + 4, at + 2, at + 3, at + 5);
    format!(
        "#{at}=GENERAL_PROPERTY('','{name}',$);\n#{p}=PROPERTY_DEFINITION('{name}','',#{target});\n\
         #{r}=REPRESENTATION('',(#{i}),#5);\n#{i}={item};\n\
         #{l}=PROPERTY_DEFINITION_REPRESENTATION(#{p},#{r});\n\
         #{a}=GENERAL_PROPERTY_ASSOCIATION('','',#{at},#{p});\n"
    )
}

/// The property `name` on `#target` alone, with the text item `text`, numbered from `#at`.
fn alone(at: u64, name: &str, target: u64, text: &str) -> String {
    let (r, i, l) = (at + 1, at + 2, at + 3);
    format!(
        "#{at}=PROPERTY_DEFINITION('{name}','',#{target});\n#{r}=REPRESENTATION('',(#{i}),#5);\n\
         #{i}=DESCRIPTIVE_REPRESENTATION_ITEM('','{text}');\n\
         #{l}=PROPERTY_DEFINITION_REPRESENTATION(#{at},#{r});\n"
    )
}

fn text(s: &str) -> String {
    format!("DESCRIPTIVE_REPRESENTATION_ITEM('','{s}')")
}

fn all(ex: &Exchange) -> Read {
    read(ex, &Limits::default())
}

/// Every attribute of `ex`, which leaves none out.
fn whole(ex: &Exchange) -> Vec<Attribute> {
    let found = all(ex);
    assert_eq!(found.left_out, []);
    found.attributes
}

fn is(s: &str) -> Value {
    Value::Text(s.into())
}

fn measure(quantity: Quantity, value: f64, unit: Unit) -> Value {
    Value::Measure(Measure {
        quantity,
        value,
        unit,
    })
}

/// Each reason with the entity it is of.
fn reasons(left: &[LeftOut]) -> Vec<(u64, Reason)> {
    left.iter().map(|l| (l.entity, l.reason)).collect()
}

/// Every kind of value, on the part and on its shape: a text, an integer as writers give it
/// (`3.`) and as a plain one, a real, yes and no, and the values of a schema without those items.
#[test]
fn every_kind_of_value_is_read_with_its_type() {
    let values = [
        (text("ZnNi"), is("ZnNi")),
        (text(""), is("")),
        (
            "INTEGER_REPRESENTATION_ITEM('',3.)".into(),
            Value::Integer(3),
        ),
        (
            "INTEGER_REPRESENTATION_ITEM('',-4)".into(),
            Value::Integer(-4),
        ),
        // Not a whole number, whatever the item says: nothing of it is dropped.
        (
            "INTEGER_REPRESENTATION_ITEM('',2.5)".into(),
            Value::Real(2.5),
        ),
        ("REAL_REPRESENTATION_ITEM('',3.)".into(), Value::Real(3.0)),
        (
            "BOOLEAN_REPRESENTATION_ITEM('',.T.)".into(),
            Value::Boolean(true),
        ),
        (
            "BOOLEAN_REPRESENTATION_ITEM('',.F.)".into(),
            Value::Boolean(false),
        ),
        (
            "( BOOLEAN_REPRESENTATION_ITEM(.T.) REPRESENTATION_ITEM('ok') )".into(),
            Value::Boolean(true),
        ),
        (
            "VALUE_REPRESENTATION_ITEM('',COUNT_MEASURE(12.))".into(),
            Value::Integer(12),
        ),
        (
            "VALUE_REPRESENTATION_ITEM('',NUMERIC_MEASURE(12.))".into(),
            Value::Real(12.0),
        ),
    ];
    let mut entities = String::new();
    let mut at = 100;
    for (item, _) in &values {
        entities += &attribute(at, "a", if at % 20 == 0 { PART } else { 13 }, item);
        at += 10;
    }
    let read = whole(&file(MM, &entities));
    assert_eq!(read.len(), values.len());
    for (k, (a, (item, value))) in read.iter().zip(&values).enumerate() {
        assert_eq!(a.value, *value, "{item}");
        assert_eq!((&*a.name, &a.on), ("a", &On::Part(PART)), "{item}");
        assert_eq!((a.group.as_ref(), a.component.as_ref()), (None, None));
        assert_eq!(a.entity, 105 + 10 * k as u64);
    }
}

/// A measure is in millimetres, radians, square and cubic millimetres, grams or seconds where its
/// unit has a stated size, and otherwise as written, under the unit's name.
#[test]
fn a_measure_is_converted_or_kept_with_its_units_name() {
    let units = "#40=DERIVED_UNIT_ELEMENT(#1,2.);\n#41=DERIVED_UNIT((#40));\n\
         #42=DERIVED_UNIT_ELEMENT(#1,3.);\n#43=( DERIVED_UNIT((#42)) VOLUME_UNIT() );\n\
         #44=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) );\n\
         #45=( CONVERSION_BASED_UNIT('minute',#46) NAMED_UNIT(*) TIME_UNIT() );\n\
         #46=TIME_MEASURE_WITH_UNIT(TIME_MEASURE(60.),#47);\n\
         #47=( NAMED_UNIT(*) SI_UNIT($,.SECOND.) TIME_UNIT() );\n\
         #48=DERIVED_UNIT((#49,#50));\n#49=DERIVED_UNIT_ELEMENT(#44,1.);\n#50=DERIVED_UNIT_ELEMENT(#51,-3.);\n\
         #51=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );\n\
         #52=( CONTEXT_DEPENDENT_UNIT('HRC') NAMED_UNIT(#53) );\n\
         #53=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n\
         #54=( CONTEXT_DEPENDENT_UNIT('smoot') LENGTH_UNIT() NAMED_UNIT(#53) );\n\
         #55=( CONTEXT_DEPENDENT_UNIT('turn') NAMED_UNIT(#53) PLANE_ANGLE_UNIT() );\n\
         #56=DERIVED_UNIT((#57));\n#57=DERIVED_UNIT_ELEMENT(#54,2.);\n\
         #58=( NAMED_UNIT(*) SI_UNIT($,.DEGREE_CELSIUS.) THERMODYNAMIC_TEMPERATURE_UNIT() );\n\
         #60=SI_FORCE_UNIT((#61,#62,#63),*,.KILO.,.NEWTON.);\n#61=DERIVED_UNIT_ELEMENT(#51,1.);\n\
         #62=DERIVED_UNIT_ELEMENT(#44,1.);\n#63=DERIVED_UNIT_ELEMENT(#47,-2.);\n\
         #64=DERIVED_UNIT((#65,#61));\n#65=DERIVED_UNIT_ELEMENT(#60,1.);\n\
         #66=( NAMED_UNIT(#53) RATIO_UNIT() );\n#67=( NAMED_UNIT(#53) SOLID_ANGLE_UNIT() );\n\
         #68=DERIVED_UNIT((#69,#61));\n#69=DERIVED_UNIT_ELEMENT(#66,1.);\n\
         #70=( CONTEXT_DEPENDENT_UNIT('') LENGTH_UNIT() NAMED_UNIT(#53) );\n";
    let named = |s: &str| Unit::Named(s.into());
    let cases = [
        (
            "LENGTH_MEASURE(0.5),#1",
            Quantity::Length,
            12.7,
            Unit::Millimetre,
        ),
        (
            "POSITIVE_LENGTH_MEASURE(2.),#51",
            Quantity::Length,
            2000.0,
            Unit::Millimetre,
        ),
        (
            "PLANE_ANGLE_MEASURE(2.),#4",
            Quantity::Angle,
            2.0 * 0.017_453_292_5,
            Unit::Radian,
        ),
        (
            "AREA_MEASURE(2.),#41",
            Quantity::Area,
            2.0 * 25.4 * 25.4,
            Unit::SquareMillimetre,
        ),
        (
            "VOLUME_MEASURE(1.),#43",
            Quantity::Volume,
            25.4 * 25.4 * 25.4,
            Unit::CubicMillimetre,
        ),
        ("MASS_MEASURE(1.5),#44", Quantity::Mass, 1500.0, Unit::Gram),
        ("TIME_MEASURE(1.5),#45", Quantity::Time, 90.0, Unit::Second),
        ("RATIO_MEASURE(0.3),$", Quantity::Ratio, 0.3, Unit::Missing),
        (
            "POSITIVE_RATIO_MEASURE(7850.),#48",
            Quantity::Ratio,
            7850.0,
            named("kilogram metre^-3"),
        ),
        (
            "NUMERIC_MEASURE(60.),#52",
            Quantity::Number,
            60.0,
            named("HRC"),
        ),
        // A unit without a stated size is never taken for one with one.
        (
            "LENGTH_MEASURE(3.),#54",
            Quantity::Length,
            3.0,
            named("smoot"),
        ),
        (
            "PLANE_ANGLE_MEASURE(3.),#55",
            Quantity::Angle,
            3.0,
            named("turn"),
        ),
        (
            "AREA_MEASURE(3.),#56",
            Quantity::Area,
            3.0,
            named("smoot^2"),
        ),
        (
            "LENGTH_MEASURE(3.),#70",
            Quantity::Length,
            3.0,
            Unit::Missing,
        ),
        // Nor a value by a unit of another kind.
        (
            "LENGTH_MEASURE(3.),#4",
            Quantity::Length,
            3.0,
            named("DEGREE"),
        ),
        ("LENGTH_MEASURE(3.),$", Quantity::Length, 3.0, Unit::Missing),
        (
            "THERMODYNAMIC_TEMPERATURE_MEASURE(20.),#58",
            Quantity::Other("THERMODYNAMIC_TEMPERATURE_MEASURE".into()),
            20.0,
            named("degree celsius"),
        ),
        (
            "FORCE_MEASURE(2.),#60",
            Quantity::Other("FORCE_MEASURE".into()),
            2.0,
            named("kilonewton"),
        ),
        (
            "RATIO_MEASURE(2.),#64",
            Quantity::Ratio,
            2.0,
            named("kilonewton metre"),
        ),
        // A ratio's own unit is none; one without a name is of its kind or, in another, `?`.
        (
            "RATIO_MEASURE(0.3),#66",
            Quantity::Ratio,
            0.3,
            Unit::Missing,
        ),
        (
            "NUMERIC_MEASURE(2.),#67",
            Quantity::Number,
            2.0,
            named("solid angle unit"),
        ),
        (
            "NUMERIC_MEASURE(2.),#68",
            Quantity::Number,
            2.0,
            named("? metre"),
        ),
        // A number without a measure type is of its unit's kind.
        ("0.5,#1", Quantity::Length, 12.7, Unit::Millimetre),
    ];
    let mut entities = units.to_owned();
    for (k, (item, ..)) in cases.iter().enumerate() {
        entities += &attribute(
            100 + 10 * k as u64,
            "m",
            PART,
            &format!("MEASURE_REPRESENTATION_ITEM('m',{item})"),
        );
    }
    let read = whole(&file(INCH, &entities));
    assert_eq!(read.len(), cases.len());
    for (a, (item, quantity, value, unit)) in read.iter().zip(&cases) {
        let Value::Measure(m) = &a.value else {
            panic!("{item}: {a:?}")
        };
        assert_eq!((&m.quantity, &m.unit), (quantity, unit), "{item}");
        assert!(
            (m.value - value).abs() <= 1e-15 * value.abs(),
            "{item}: {}",
            m.value
        );
    }
}

/// A complex measure item keeps its value and unit in its own records. A value item without a
/// unit is in its context's: here inches and degrees.
#[test]
fn a_measures_unit_may_be_its_records_or_its_contexts() {
    let entities = attribute(
        100,
        "a",
        PART,
        "( LENGTH_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#3) REPRESENTATION_ITEM('a') )",
    ) + &attribute(
        110,
        "b",
        PART,
        "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))",
    ) + &attribute(
        120,
        "c",
        PART,
        "VALUE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(2.))",
    ) + &attribute(
        130,
        "d",
        PART,
        "VALUE_REPRESENTATION_ITEM('',MASS_MEASURE(2.))",
    );
    let values: Vec<Value> = whole(&file(INCH, &entities))
        .into_iter()
        .map(|a| a.value)
        .collect();
    assert_eq!(
        values,
        [
            measure(Quantity::Length, 2.0, Unit::Millimetre),
            measure(Quantity::Length, 50.8, Unit::Millimetre),
            measure(Quantity::Angle, 2.0 * 0.017_453_292_5, Unit::Radian),
            measure(Quantity::Mass, 2.0, Unit::Missing),
        ]
    );
}

/// 0.02 mm stays 0.02 mm; 0.02 in a file in inches is 0.508 mm.
#[test]
fn a_length_is_in_millimetres_whatever_the_file_is_in() {
    let entities = attribute(
        100,
        "gap",
        PART,
        "MEASURE_REPRESENTATION_ITEM('gap',LENGTH_MEASURE(0.02),#1)",
    );
    for (unit, mm) in [(MM, 0.02), (INCH, 0.508)] {
        let read = whole(&file(unit, &entities));
        assert_eq!(read.len(), 1);
        assert_eq!(
            read[0].value,
            measure(Quantity::Length, mm, Unit::Millimetre)
        );
    }
}

/// An attribute is on a `FACE` of polygons as on any face the build makes; a `FACE` without one
/// is no such face.
#[test]
fn an_attribute_on_a_face_of_polygons_is_on_a_face() {
    let entities = "#34=FACE('',(#36));\n#35=FACE('',());\n#36=FACE_OUTER_BOUND('',#37,.T.);\n\
         #37=POLY_LOOP('',());\n#40=SHAPE_ASPECT('','',#13,.T.);\n\
         #41=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#34);\n\
         #42=SHAPE_ASPECT('','',#13,.T.);\n\
         #43=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#42,#99,#35);\n"
        .to_owned()
        + &attribute(100, "a", 40, &text("x"))
        + &attribute(110, "b", 42, &text("x"));
    let on: Vec<Vec<Item>> = whole(&file(MM, &entities))
        .iter()
        .map(|a| match &a.on {
            On::Shape { items, .. } => items.to_vec(),
            on => panic!("{on:?}"),
        })
        .collect();
    assert_eq!(on, [[Item::Face(34)], [Item::Other(35)]]);
}

/// A property without an association, as older files write an attribute, is read under its own name
/// with each value it has, on whatever an attribute may be on. What another reader looks for by its
/// name is not, and neither is one with no name, no value or no reading of what it is on.
#[test]
fn a_property_alone_is_read_with_its_name_and_values() {
    let item = |at: u64, name: &str, target: u64, item: &str| {
        let text = "DESCRIPTIVE_REPRESENTATION_ITEM('','')";
        alone(at, name, target, "").replace(text, item)
    };
    let entities = alone(100, "coating", PART, "ZnNi")
        + &alone(110, "finish", 13, "Ra 1.6")
        // Its own number again: read as the part number.
        + &alone(120, "part_number", PART, "BR-7")
        + &alone(130, "material property", PART, "1.4301")
        + &alone(140, "attribute validation property", PART, "3")
        + &alone(150, "semantic text", PART, "Deburr")
        + &alone(160, " ", PART, "x")
        // On an occurrence, and on a face's aspect.
        + "#40=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#12,#12,$);\n#41=SHAPE_ASPECT('','',#13,.T.);\n\
           #42=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#41,#99,#30);\n"
        + &alone(170, "bin", 40, "A4")
        + &alone(180, "ink", 41, "red")
        // Numbers, a length in the file's inches, and yes or no.
        + &item(200, "cost", PART, "REAL_REPRESENTATION_ITEM('',1.5)")
        + &item(210, "teeth", PART, "INTEGER_REPRESENTATION_ITEM('',17)")
        + &item(220, "gap", 41, "MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.),#1)")
        + &item(230, "spare", 40, "(BOOLEAN_REPRESENTATION_ITEM() GENERIC_EXPRESSION() \
            REPRESENTATION_ITEM('') SIMPLE_BOOLEAN_EXPRESSION() BOOLEAN_LITERAL(.T.))")
        // Two texts of one property, no value at all, geometry, and a property of a product.
        + "#190=PROPERTY_DEFINITION('two','',#12);\n#191=REPRESENTATION('',(#102,#112),#5);\n\
           #192=PROPERTY_DEFINITION_REPRESENTATION(#190,#191);\n\
           #197=PROPERTY_DEFINITION('none','',#12);\n"
        + &item(240, "centre", PART, "CARTESIAN_POINT('',(0.,0.,0.))")
        + &alone(250, "owner", 10, "x");
    let read = all(&file(INCH, &entities));
    // That of a product says a value and has nowhere to be: it is listed.
    let left = read.left_out.iter().map(|l| (l.entity, &*l.name, l.reason));
    let product = Reason::NotOnAPart { entity: 10 };
    assert_eq!(left.collect::<Vec<_>>(), [(250, "owner", product)]);
    let read = read.attributes;
    let found: Vec<(u64, &str, &Value, &On)> = read
        .iter()
        .map(|a| (a.entity, &*a.name, &a.value, &a.on))
        .collect();
    let face = On::Shape {
        definition: Some(PART),
        aspect: 41,
        items: [Item::Face(30)].into(),
    };
    let gap = measure(Quantity::Length, 50.8, Unit::Millimetre);
    assert_eq!(
        found,
        [
            (100, "coating", &is("ZnNi"), &On::Part(PART)),
            (110, "finish", &is("Ra 1.6"), &On::Part(PART)),
            (170, "bin", &is("A4"), &On::Occurrence(40)),
            (180, "ink", &is("red"), &face),
            (190, "two", &is("ZnNi"), &On::Part(PART)),
            (190, "two", &is("Ra 1.6"), &On::Part(PART)),
            (200, "cost", &Value::Real(1.5), &On::Part(PART)),
            (210, "teeth", &Value::Integer(17), &On::Part(PART)),
            (220, "gap", &gap, &face),
            (230, "spare", &Value::Boolean(true), &On::Occurrence(40)),
        ]
    );
    // A `part_number` that is not the product's id says something the part does not.
    let other = whole(&file(MM, &alone(100, "part_number", PART, "4711")));
    assert_eq!(
        (&*other[0].name, &other[0].value),
        ("part_number", &is("4711"))
    );
}

/// What another reader gives of a property alone is not given again: a material's name and density,
/// beside which a hardness is, the values the practices name for a check, the class of a part's
/// general tolerances and what a document says of itself.
#[test]
fn a_value_another_reader_gives_is_no_attribute_of_a_property_alone() {
    let steel = "#40=( DERIVED_UNIT((#41,#42)) );\n#41=DERIVED_UNIT_ELEMENT(#43,1.);\n\
         #42=DERIVED_UNIT_ELEMENT(#44,-3.);\n\
         #43=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) );\n\
         #44=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );\n\
         #50=PROPERTY_DEFINITION('material property','',#12);\n\
         #51=REPRESENTATION('',(#52,#53,#54),#5);\n\
         #52=DESCRIPTIVE_REPRESENTATION_ITEM('1.4301','X5CrNi18-10');\n\
         #53=MEASURE_REPRESENTATION_ITEM('density',NUMERIC_MEASURE(7900.),#40);\n\
         #54=REAL_REPRESENTATION_ITEM('hardness',215.);\n\
         #55=PROPERTY_DEFINITION_REPRESENTATION(#50,#51);\n";
    let number = |at: u64, name: &str| {
        alone(at, name, PART, "4").replace(
            "DESCRIPTIVE_REPRESENTATION_ITEM('','4')",
            "MEASURE_REPRESENTATION_ITEM('number of children',COUNT_MEASURE(4.),$)",
        )
    };
    let class = |at: u64, target: u64| {
        alone(at, "general", target, "medium")
            .replace(
                "REPRESENTATION('',(#",
                "REPRESENTATION('default tolerances',(#",
            )
            .replace("ITEM('','medium')", "ITEM('Tolerance Class','medium')")
    };
    let entities = steel.to_owned()
        + &number(100, "geometric validation property")
        + &number(110, "Assembly Validation Property")
        + &number(120, "attribute validation property")
        + &number(130, "tessellated validation property")
        + &number(140, "composite validation property")
        + &number(150, "pmi validation property")
        + &class(160, 13)
        // On nothing an attribute is on: it is said there, and not here.
        + &class(200, 10)
        + &alone(170, "document property", PART, "STEP AP242")
        // Named as the writer likes, and said to be a check in the description.
        + &number(180, "volume of #20")
            .replace("'volume of #20',''", "'volume of #20','geometric validation property'")
        + &number(190, "number of views")
            .replace("'number of views',''", "'number of views','PMI validation property'");
    let ex = file(MM, &entities);
    let read = all(&ex);
    assert_eq!(read.left_out, []);
    let read = read.attributes;
    let found: Vec<_> = read.iter().map(|a| (a.entity, a.item, &a.value)).collect();
    assert_eq!(found, [(50, 54, &Value::Real(215.0))]);
    let material = &scx_step::material::read(&ex)[0];
    assert_eq!(material.name.as_deref(), Some("X5CrNi18-10"));
    assert!((material.density.unwrap() - 7.9).abs() < 1e-12);
}

/// Of general tolerances only the class is read elsewhere. What a writer puts beside it, there or
/// in a representation of its own, is an attribute.
#[test]
fn what_stands_beside_the_class_of_general_tolerances_is_an_attribute() {
    let entities = "#100=PROPERTY_DEFINITION('finish','',#13);\n\
         #101=REPRESENTATION('default tolerances',(#102,#103),#5);\n\
         #102=DESCRIPTIVE_REPRESENTATION_ITEM('tolerance class','medium');\n\
         #103=DESCRIPTIVE_REPRESENTATION_ITEM('','Ra 1.6');\n\
         #104=PROPERTY_DEFINITION_REPRESENTATION(#100,#101);\n\
         #105=REPRESENTATION('',(#106),#5);\n\
         #106=DESCRIPTIVE_REPRESENTATION_ITEM('','blasted');\n\
         #107=PROPERTY_DEFINITION_REPRESENTATION(#100,#105);\n";
    let read = all(&file(MM, entities));
    let found: Vec<_> = read.attributes.iter().map(|a| (a.item, &a.value)).collect();
    assert_eq!(found, [(103, &is("Ra 1.6")), (106, &is("blasted"))]);
    assert_eq!(read.left_out, []);
}

/// Two properties of one name on one part are two attributes, and a part used twice has its own
/// once: what is on one of its uses is on that one alone.
#[test]
fn a_property_alone_is_as_often_there_as_the_file_has_it() {
    let entities = alone(100, "coating", PART, "ZnNi")
        + &alone(110, "coating", PART, "black")
        + "#40=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#70,#12,$);\n\
           #41=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#70,#12,$);\n\
           #70=PRODUCT_DEFINITION('design','',#71,#8);\n\
           #71=PRODUCT_DEFINITION_FORMATION('','',#72);\n#72=PRODUCT('Rack','','',(#9));\n"
        + &alone(120, "bin", 41, "A4");
    let read = whole(&file(MM, &entities));
    let found: Vec<_> = read
        .iter()
        .map(|a| (a.entity, &*a.name, &a.value, &a.on))
        .collect();
    assert_eq!(
        found,
        [
            (100, "coating", &is("ZnNi"), &On::Part(PART)),
            (110, "coating", &is("black"), &On::Part(PART)),
            (120, "bin", &is("A4"), &On::Occurrence(41)),
        ]
    );
}

/// The STEP files of the repository's tests have properties without a general one (what a file
/// states of its geometry, a part number given a second time), and none of them is an attribute:
/// each is read already.
#[test]
fn no_property_of_the_test_files_is_read_a_second_time() {
    let crates = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap();
    let mut folders = vec![
        crates.join("scx-step/tests/data"),
        crates.join("scx-difftest/tests/data"),
    ];
    let (mut files, mut named) = (0, 0);
    while let Some(folder) = folders.pop() {
        for entry in std::fs::read_dir(&folder).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                folders.push(path);
                continue;
            }
            if path.extension().is_none_or(|x| x != "step") {
                continue;
            }
            let text = std::fs::read_to_string(&path).unwrap();
            // Some of the files are there because they do not parse.
            let Ok(parsed) = scx_p21::parse(&text) else {
                continue;
            };
            files += 1;
            let of = |e: &scx_p21::exchange::Instance| {
                let name = e.record("PROPERTY_DEFINITION")?.first()?.as_str()?;
                (!name.is_empty()).then_some(())
            };
            let ex = &parsed.exchange;
            named += ex.instances().filter_map(|(_, e)| of(e)).count();
            assert_eq!(all(ex), Read::default(), "{path:?}");
        }
    }
    // As many as there were when this was written, so that it does not pass on nothing.
    assert!(files >= 140 && named >= 79, "{files} files, {named} named");
}

/// Properties alone that share one long list, or one name, are looked through in time, and give no
/// more values than the file has entities.
#[test]
fn properties_alone_that_share_a_list_do_not_multiply() {
    const N: u64 = 20_000;
    let items: Vec<String> = (0..N).map(|k| format!("#{}", 200_000 + k)).collect();
    let mut entities = format!("#90=REPRESENTATION('',({}),#5);\n", items.join(","));
    entities.extend((0..N).map(|k| {
        format!(
            "#{}=REAL_REPRESENTATION_ITEM('',{k}.);\n#{}=PROPERTY_DEFINITION('n{k}','',#12);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#90);\n",
            200_000 + k,
            300_000 + k,
            400_000 + k,
            300_000 + k
        )
    }));
    let ex = file(MM, &entities);
    let limits = Limits {
        attributes: usize::MAX,
        ..Limits::default()
    };
    let read = read(&ex, &limits);
    assert!(read.attributes.len() <= ex.len());
    assert!(read.left_out.iter().any(|l| l.reason == Reason::Shared));
}

/// A long list that many properties on nothing an attribute is on share is not walked for each: what
/// names no item counts against the file's limit as an item does. They are listed all the same, and
/// a property after them finds the limit reached.
#[test]
fn a_shared_list_of_no_items_is_walked_within_the_files_limit() {
    let list = |junk: usize| {
        let mut entities = format!("#90=REPRESENTATION('',({}#91),#5);\n", "0.,".repeat(junk));
        entities += "#91=REAL_REPRESENTATION_ITEM('',1.);\n";
        entities.extend((0..50).map(|k| {
            format!(
                "#{}=PROPERTY_DEFINITION('n{k}','',#10);\n\
                 #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#90);\n",
                200 + k,
                300 + k,
                200 + k
            )
        }));
        let read = all(&file(
            MM,
            &(entities + &alone(400, "coating", PART, "ZnNi")),
        ));
        let on_product = |l: &&LeftOut| l.reason == Reason::NotOnAPart { entity: 10 };
        assert_eq!(read.left_out.iter().filter(on_product).count(), 50);
        let shared = read
            .left_out
            .iter()
            .find(|l| l.entity == 400)
            .map(|l| l.reason);
        (read.attributes.len(), shared)
    };
    assert_eq!(list(0), (1, None));
    assert_eq!(list(1_000), (0, Some(Reason::Shared)));
}

/// What an attribute can be on: a part, an occurrence (itself or by its shape), one further down
/// an assembly, faces, edges, vertices and bodies by either way an aspect names them, and a
/// dimension, a tolerance and a datum feature. The direction a runout is measured from adds
/// nothing to the group it starts from.
#[test]
fn an_attribute_is_on_what_its_property_is_of() {
    let entities = "#40=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#12,#12,'R1');\n\
         #41=PRODUCT_DEFINITION_SHAPE('','',#40);\n\
         #42=MULTI_LEVEL_REFERENCE_DESIGNATOR('','','',#12,#12,'R1/R2',(#40,#40));\n\
         #50=SHAPE_ASPECT('','',#13,.T.);\n\
         #51=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#50,#99,#30);\n\
         #52=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#50,#99,#32);\n\
         #53=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#50,#99,SET_REPRESENTATION_ITEM((#33,#30)));\n\
         #54=SHAPE_ASPECT('','',#13,.T.);\n#55=PROPERTY_DEFINITION('shape for property','',#54);\n\
         #56=SHAPE_DEFINITION_REPRESENTATION(#55,#57);\n#57=SHAPE_REPRESENTATION('',(#20,#58),#5);\n\
         #58=ORIENTED_FACE('',*,#31,.T.);\n\
         #59=SHAPE_ASPECT('','',#13,.T.);\n#60=SHAPE_DEFINITION_REPRESENTATION(#59,#61);\n\
         #61=SHAPE_REPRESENTATION('',(#31),#5);\n\
         #62=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #63=SHAPE_ASPECT_RELATIONSHIP('','',#62,#50);\n#64=SHAPE_ASPECT_RELATIONSHIP('','',#62,#59);\n\
         #65=SHAPE_ASPECT_RELATIONSHIP('','',#62,#62);\n\
         #66=SHAPE_ASPECT('','',#13,.T.);\n#67=SHAPE_ASPECT('','',#13,.T.);\n\
         #68=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#67,#99,#21);\n\
         #70=DIMENSIONAL_SIZE(#50,'diameter');\n\
         #71=FLATNESS_TOLERANCE('','',#72,#70);\n\
         #73=DATUM_FEATURE('','',#13,.T.);\n\
         #74=( GEOMETRIC_TOLERANCE('','',#72,#50) POSITION_TOLERANCE() );\n\
         #75=( ANGULAR_LOCATION(.SMALL.) DIMENSIONAL_LOCATION() SHAPE_ASPECT_RELATIONSHIP('','',#50,#59) );\n\
         #76=SHAPE_ASPECT_RELATIONSHIP('','',#62,#67);\n\
         #77=RUNOUT_ZONE_ORIENTATION_REFERENCE_DIRECTION(#78,#76);\n"
        .to_owned();
    let shape = |aspect, items: &[Item]| On::Shape {
        definition: Some(PART),
        aspect,
        items: items.into(),
    };
    let pmi = |entity| On::Pmi {
        definition: Some(PART),
        entity,
    };
    let (first, second) = (Item::Face(30), Item::Face(31));
    let cases = [
        (12, On::Part(PART)),
        (13, On::Part(PART)),
        (40, On::Occurrence(40)),
        (41, On::Occurrence(40)),
        (42, On::Occurrence(42)),
        (50, shape(50, &[first, Item::Edge(32), Item::Vertex(33)])),
        (54, shape(54, &[Item::Body(20), second])),
        (59, shape(59, &[second])),
        (
            62,
            shape(62, &[first, Item::Edge(32), Item::Vertex(33), second]),
        ),
        (66, shape(66, &[])),
        (67, shape(67, &[Item::Body(21)])),
        (70, pmi(70)),
        (71, pmi(71)),
        (73, pmi(73)),
        (74, pmi(74)),
        (75, pmi(75)),
    ];
    let entities = cases
        .iter()
        .enumerate()
        .fold(entities, |all, (k, (target, _))| {
            all + &attribute(100 + 10 * k as u64, "a", *target, &text("x"))
        });
    let read = whole(&file(MM, &entities));
    let found: Vec<&On> = read.iter().map(|a| &a.on).collect();
    let expected: Vec<&On> = cases.iter().map(|(_, on)| on).collect();
    assert_eq!(found, expected);
}

/// A group is named by the definitions' `decomposition` (section 5.2.1) or the properties' own
/// (5.2.2), and its entry is not an attribute without a value.
#[test]
fn an_attribute_names_its_group() {
    let entities = attribute(100, "a", PART, &text("1"))
        + &attribute(110, "b", PART, &text("2"))
        + &attribute(120, "c", PART, &text("3"))
        // Group `Procurement` of `a`, among the definitions, with an association of its own.
        + "#200=GENERAL_PROPERTY('','Procurement',$);\n\
           #201=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#200,#100);\n\
           #202=PROPERTY_DEFINITION('Procurement','',#12);\n\
           #203=GENERAL_PROPERTY_ASSOCIATION('','',#200,#202);\n"
        // Group `Quality` of `b`, among the properties; another relationship says nothing.
        + "#210=PROPERTY_DEFINITION('Quality','',#12);\n\
           #211=PROPERTY_DEFINITION_RELATIONSHIP('decomposition','',#210,#111);\n\
           #212=PROPERTY_DEFINITION_RELATIONSHIP('equivalence','',#210,#121);\n";
    let read = all(&file(MM, &entities));
    let groups: Vec<(&str, Option<&str>)> = read
        .attributes
        .iter()
        .map(|a| (&*a.name, a.group.as_deref()))
        .collect();
    assert_eq!(
        groups,
        [
            ("a", Some("Procurement")),
            ("b", Some("Quality")),
            ("c", None)
        ]
    );
    assert_eq!(reasons(&read.left_out), [(203, Reason::Group)]);
    assert!(!Reason::Group.is_loss());
}

/// The name is the general property's, then the property's, and a value among several has its
/// own; a value given to the general property is each element's.
#[test]
fn several_values_and_a_shared_one() {
    let entities = "#100=GENERAL_PROPERTY('','check',$);\n#101=PROPERTY_DEFINITION('old name','',#12);\n\
         #102=REPRESENTATION('',(#103,#104),#5);\n#103=BOOLEAN_REPRESENTATION_ITEM('passed',.T.);\n\
         #104=MEASURE_REPRESENTATION_ITEM('gap',LENGTH_MEASURE(0.1),#1);\n\
         #105=PROPERTY_DEFINITION_REPRESENTATION(#101,#102);\n\
         #106=GENERAL_PROPERTY_ASSOCIATION('','',#100,#101);\n\
         #110=GENERAL_PROPERTY('','','no name');\n#111=PROPERTY_DEFINITION('vendor','',#12);\n\
         #112=PROPERTY_DEFINITION_REPRESENTATION(#110,#113);\n#113=REPRESENTATION('',(#114),#5);\n\
         #114=DESCRIPTIVE_REPRESENTATION_ITEM('vendor','ACME');\n\
         #115=GENERAL_PROPERTY_ASSOCIATION('','',#110,#111);\n";
    let read = whole(&file(MM, entities));
    let found: Vec<(u64, &str, Option<&str>, &Value)> = read
        .iter()
        .map(|a| (a.entity, &*a.name, a.component.as_deref(), &a.value))
        .collect();
    assert_eq!(
        found,
        [
            (106, "check", Some("passed"), &Value::Boolean(true)),
            (
                106,
                "check",
                Some("gap"),
                &measure(Quantity::Length, 0.1, Unit::Millimetre)
            ),
            (115, "vendor", None, &is("ACME")),
        ]
    );
}

/// What has a place of its own is listed as read there, not returned a second time: a PMI note, a
/// validation property and the material of a part or of one occurrence.
#[test]
fn what_is_read_elsewhere_is_not_an_attribute() {
    let entities = attribute(100, "semantic text", 13, &text("Deburr"))
        + "#40=SHAPE_ASPECT('','NOTE',#13,.F.);\n#41=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#12,#12,$);\n"
        + &attribute(110, "", 40, &text("B"))
        + &attribute(120, "geometric validation property", PART, &text("1"))
        + &attribute(130, "material property", PART, &text("1.4301"))
        + &attribute(140, "material property", 41, &text("1.4301"));
    let read = all(&file(MM, &entities));
    assert_eq!(
        reasons(&read.left_out),
        [
            (105, Reason::Note),
            (115, Reason::Note),
            (125, Reason::Validation),
            (135, Reason::Material),
            (145, Reason::Material)
        ]
    );
    assert!(read.left_out.iter().all(|l| !l.reason.is_loss()));
    assert_eq!(read.attributes, []);
}

/// The other readers know a property by its own whole name. One that only ends like theirs is an
/// attribute, with an association or alone, and so is one whose general property has the name of
/// theirs, and one of another name that an association makes an attribute and its description a
/// validation property: they would not give its value (a text here). A property of their name is
/// theirs whatever its general property is called, but not where it has no value of its own, which they do not look for in the general one.
#[test]
fn only_a_name_another_reader_takes_is_left_to_it() {
    let own = |name: &str| format!("PROPERTY_DEFINITION('{name}'");
    let renamed = |at, general: &str, name: &str| {
        attribute(at, general, PART, &text("blue")).replace(&own(general), &own(name))
    };
    let described = |at, name: &str, description: &str| {
        let was = format!("{},''", own(name));
        attribute(at, name, PART, &text("blue"))
            .replace(&was, &format!("{},'{description}'", own(name)))
    };
    let entities = attribute(100, "supplier validation property", PART, &text("blue"))
        + &renamed(110, "geometric validation property", "colour")
        + &renamed(120, "semantic text", "colour")
        + &alone(130, "supplier validation property", PART, "blue")
        + &attribute(140, "attribute validation property", PART, &text("blue"))
        + &renamed(150, "colour", " PMI Validation Property ")
        + &renamed(160, "colour", "geometric validation property")
            .replace("REPRESENTATION(#161,", "REPRESENTATION(#160,")
        + &described(170, "volume of #20", "Geometric Validation Property")
        + &described(180, "views", "pmi validation property")
        + &described(190, "facets", "tessellated validation property")
        + &described(
            200,
            "attribute validation property",
            "geometric validation property",
        );
    let read = all(&file(MM, &entities));
    let found: Vec<(u64, &str)> = read
        .attributes
        .iter()
        .inspect(|a| assert_eq!(a.value, is("blue")))
        .map(|a| (a.entity, &*a.name))
        .collect();
    assert_eq!(
        found,
        [
            (105, "supplier validation property"),
            (115, "geometric validation property"),
            (125, "semantic text"),
            (130, "supplier validation property"),
            (145, "attribute validation property"),
            (165, "colour"),
            (175, "volume of #20"),
            (185, "views"),
            (195, "facets"),
            (205, "attribute validation property"),
        ]
    );
    assert_eq!(reasons(&read.left_out), [(155, Reason::Validation)]);
}

/// A value whose unit is an entity of another kind is listed with that entity, not returned under
/// its kind's name: named itself, by an element of a derived unit, or a measure for its unit. A unit
/// that says no more than its kind keeps that for a name, and one with an undefined prefix its own.
#[test]
fn an_entity_that_is_no_unit_is_none() {
    let shared = "#40=CARTESIAN_POINT('',(0.,0.,0.));\n#41=DERIVED_UNIT_ELEMENT(#40,1.);\n\
         #42=DERIVED_UNIT((#41));\n#43=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
         #44=DERIVED_UNIT_ELEMENT(#43,1.);\n#45=DERIVED_UNIT((#44,#41));\n\
         #46=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#43);\n\
         #47=(LENGTH_UNIT()NAMED_UNIT(#49));\n#48=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.KILOO.,.METRE.));\n\
         #49=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    for (unit, expected) in [
        (40, Err(40)),
        (42, Err(40)),
        (45, Err(40)),
        (46, Err(46)),
        (47, Ok("length unit")),
        (48, Ok("kiloometre")),
    ] {
        let item = format!("MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.),#{unit})");
        let read = all(&file(
            MM,
            &(shared.to_owned() + &attribute(100, "a", PART, &item)),
        ));
        match expected {
            Err(entity) => {
                assert_eq!(read.attributes, [], "#{unit}");
                assert_eq!(reasons(&read.left_out), [(105, Reason::Unread { entity })]);
            }
            Ok(name) => {
                assert_eq!(read.left_out, [], "#{unit}");
                let unit = Unit::Named(name.into());
                assert_eq!(
                    read.attributes[0].value,
                    measure(Quantity::Length, 2.0, unit)
                );
            }
        }
    }
}

/// Each thing that cannot be read is listed with its reason and keeps what is known of it: its
/// name and what it is on. The attribute after them is read.
#[test]
fn what_cannot_be_read_is_listed_with_its_reason() {
    let gpa = |at: u64, property: &str| {
        format!(
            "#{at}=GENERAL_PROPERTY('','a{at}',$);\n#{}=GENERAL_PROPERTY_ASSOCIATION('','',#{at},{property});\n",
            at + 1
        )
    };
    let entities = "#40=SHAPE_ASPECT('Hole.4','CATIA Geometric Set',#13,.T.);\n".to_owned()
        // No value: no representation, an empty one, an unset text.
        + &gpa(100, "#102") + "#102=PROPERTY_DEFINITION('','',#12);\n"
        + &gpa(110, "#112") + "#112=PROPERTY_DEFINITION('','',#12);\n\
             #113=PROPERTY_DEFINITION_REPRESENTATION(#112,#114);\n#114=REPRESENTATION('',(),#5);\n"
        + &attribute(120, "unset", PART, "DESCRIPTIVE_REPRESENTATION_ITEM('',$)")
        // Not a value: another item, an unknown truth, a number past every real.
        + &attribute(130, "point", PART, "CARTESIAN_POINT('',(0.,0.,0.))")
        + &attribute(140, "logical", PART, "LOGICAL_REPRESENTATION_ITEM('',.U.)")
        + &attribute(150, "huge", PART, "REAL_REPRESENTATION_ITEM('',1.E999)")
        // Not there: the property, its value's representation, its item.
        + &gpa(160, "#169")
        + &gpa(170, "#172") + "#172=PROPERTY_DEFINITION('','',#12);\n\
             #173=PROPERTY_DEFINITION_REPRESENTATION(#172,#179);\n"
        + &gpa(180, "#182") + "#182=PROPERTY_DEFINITION('','',#12);\n\
             #183=PROPERTY_DEFINITION_REPRESENTATION(#182,#184);\n#184=REPRESENTATION('',(#189),#5);\n"
        // On something else, on nothing, and on a set the writing program keeps for itself.
        + &attribute(190, "product", 10, &text("x"))
        + &gpa(200, "#202") + "#202=PROPERTY_DEFINITION('','',$);\n"
        + &attribute(210, "set", 40, &text("x"))
        + &attribute(220, "last", PART, &text("read"));
    let read = all(&file(MM, &entities));
    assert_eq!(
        reasons(&read.left_out),
        [
            (101, Reason::NoValue),
            (111, Reason::NoValue),
            (125, Reason::NoValue),
            (135, Reason::Unread { entity: 133 }),
            (145, Reason::Unread { entity: 143 }),
            (155, Reason::Unread { entity: 153 }),
            (161, Reason::Dangling { entity: 169 }),
            (171, Reason::Dangling { entity: 179 }),
            (181, Reason::Dangling { entity: 189 }),
            (195, Reason::NotOnAPart { entity: 10 }),
            (201, Reason::NotOnAPart { entity: 202 }),
            (215, Reason::GeometricSet),
        ]
    );
    assert!(
        read.left_out
            .iter()
            .all(|l| l.reason.is_loss() && l.values == 1)
    );
    let first = &read.left_out[0];
    assert_eq!((&*first.name, &first.on), ("a100", &Some(On::Part(PART))));
    assert_eq!(read.left_out[9].on, None);
    let [last] = &read.attributes[..] else {
        panic!("{:?}", read.attributes)
    };
    assert_eq!((&*last.name, &last.value), ("last", &is("read")));
}

/// 257 attributes on a part give 256 and one listed. An occurrence has its own 256, the
/// attributes of a part's faces count with the part's, and a caller may set another limit.
#[test]
fn past_the_limit_an_attribute_is_listed() {
    let mut entities = "#40=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#12,#12,$);\n\
         #41=SHAPE_ASPECT('','',#13,.T.);\n"
        .to_owned();
    for k in 0..257 {
        entities += &attribute(1000 + 10 * k, &format!("a{k}"), PART, &text("x"));
    }
    entities += &attribute(5000, "occurrence", 40, &text("x"));
    let ex = file(MM, &entities);
    let read_all = all(&ex);
    assert_eq!(read_all.attributes.len(), 257);
    assert_eq!(&*read_all.attributes[255].name, "a255");
    assert_eq!(read_all.attributes[256].on, On::Occurrence(40));
    let [left] = &read_all.left_out[..] else {
        panic!("{:?}", read_all.left_out)
    };
    assert_eq!(
        (&*left.name, left.entity, left.values, left.reason),
        ("a256", 1000 + 2560 + 5, 1, Reason::TooMany)
    );
    let more = Limits {
        attributes: 257,
        ..Limits::default()
    };
    assert_eq!(read(&ex, &more).left_out, []);

    let mut on_face = attribute(100, "a", PART, &text("x"));
    on_face += "#41=SHAPE_ASPECT('','',#13,.T.);\n";
    on_face += &attribute(110, "b", 41, &text("x"));
    let one = Limits {
        attributes: 1,
        ..Limits::default()
    };
    let read = read(&file(MM, &on_face), &one);
    assert_eq!(read.attributes.len(), 1);
    assert_eq!(reasons(&read.left_out), [(115, Reason::TooMany)]);
}

/// A text of 4096 bytes is read and one more is listed with its size, not cut; so are a name and
/// a unit's name. Bytes are counted, not characters.
#[test]
fn a_text_past_the_limit_is_listed_not_cut() {
    let (fits, long) = ("x".repeat(4096), "x".repeat(4097));
    let entities = attribute(100, "fits", PART, &text(&fits))
        + &attribute(110, "long", PART, &text(&long))
        + &attribute(120, &long, PART, &text("x"))
        + &attribute(130, "unit", PART, "MEASURE_REPRESENTATION_ITEM('',RATIO_MEASURE(1.),#40)")
        + &format!("#40=( CONTEXT_DEPENDENT_UNIT('{long}') NAMED_UNIT(*) );\n")
        // 2049 characters of two bytes each.
        + &attribute(140, "bytes", PART, &text(&"\u{e9}".repeat(2049)))
        + &alone(150, "alone", PART, &long);
    let read = all(&file(MM, &entities));
    assert_eq!(read.attributes.len(), 1);
    assert_eq!(read.attributes[0].value, is(&fits));
    let long = Reason::TooLong { bytes: 4097 };
    assert_eq!(
        reasons(&read.left_out),
        [
            (115, long),
            (125, long),
            (135, long),
            (145, Reason::TooLong { bytes: 4098 }),
            (150, long),
        ]
    );
}

/// Names and texts outside ASCII come as they are, in both of STEP's encodings and in UTF-8.
#[test]
fn text_outside_ascii_is_unchanged() {
    let entities = attribute(
        100,
        "Oberfl\\X\\E4che",
        PART,
        &text("ge\\X2\\00E4\\X0\\tzt \\X2\\78E8\\X0\\ \\X4\\0001F527\\X0\\"),
    ) + &attribute(110, "Pr\u{fc}fer", PART, &text("\u{416}\u{443}\u{43a}"))
        + &alone(120, "Gr\\X\\F6\\X\\DFe", PART, "\\X2\\03A603B1\\X0\\");
    let read = whole(&file(MM, &entities));
    let found: Vec<(&str, &Value)> = read.iter().map(|a| (&*a.name, &a.value)).collect();
    assert_eq!(
        found,
        [
            ("Oberfl\u{e4}che", &is("ge\u{e4}tzt \u{78e8} \u{1f527}")),
            ("Pr\u{fc}fer", &is("\u{416}\u{443}\u{43a}")),
            ("Gr\u{f6}\u{df}e", &is("\u{3a6}\u{3b1}")),
        ]
    );
}

/// The three descriptions of a part, each where the file gives it.
#[test]
fn a_description_is_found_on_each_of_a_parts_entities() {
    let part = |product: &str, formation: &str, definition: &str| {
        let ex = exchange(&format!(
            "#1={MM};\n#2=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
             #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('','3D') );\n\
             #10=PRODUCT('BR-7','bracket',{product},(#14));\n\
             #11=PRODUCT_DEFINITION_FORMATION('C',{formation},#10);\n\
             #12=PRODUCT_DEFINITION('design',{definition},#11,#15);\n\
             #13=PRODUCT_DEFINITION_SHAPE('','',#12);\n#14=PRODUCT_CONTEXT('',#16,'mechanical');\n\
             #15=PRODUCT_DEFINITION_CONTEXT('',#16,'design');\n#16=APPLICATION_CONTEXT('');\n\
             #30=SHAPE_REPRESENTATION('',(#31),#5);\n#31=AXIS2_PLACEMENT_3D('',#32,$,$);\n\
             #32=CARTESIAN_POINT('',(0.,0.,0.));\n#33=SHAPE_DEFINITION_REPRESENTATION(#13,#30);\n"
        ));
        let p = &scx_step::read(&ex, &ReadOptions::default())
            .unwrap()
            .products
            .parts[0];
        [
            p.product_description.clone(),
            p.formation_description.clone(),
            p.description.clone(),
        ]
    };
    assert_eq!(
        part("'of the product'", "$", "''"),
        ["of the product", "", ""]
    );
    assert_eq!(
        part("''", "'of this revision'", "$"),
        ["", "of this revision", ""]
    );
    assert_eq!(
        part("$", "''", "'of this design'"),
        ["", "", "of this design"]
    );
    assert_eq!(part("'a'", "'b'", "'c'"), ["a", "b", "c"]);
}

/// Two occurrences of one part keep their own reference designators and attributes.
#[test]
fn each_occurrence_has_its_own_designator_and_attributes() {
    let part = |at: u64, name: &str| {
        format!(
            "#{at}=PRODUCT_DEFINITION('design','',#{},$);\n\
             #{}=PRODUCT_DEFINITION_FORMATION('','',#{});\n#{}=PRODUCT('{name}','{name}','',());\n\
             #{}=PRODUCT_DEFINITION_SHAPE('','',#{at});\n#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{});\n\
             #{}=SHAPE_REPRESENTATION('',(#30),#5);\n",
            at + 1,
            at + 1,
            at + 2,
            at + 2,
            at + 3,
            at + 4,
            at + 3,
            at + 5,
            at + 5
        )
    };
    let using = |at: u64, designator: &str| {
        format!(
            "#{at}=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{at}','resistor','',#50,#60,'{designator}');\n\
             #{}=PRODUCT_DEFINITION_SHAPE('','',#{at});\n\
             #{}=ITEM_DEFINED_TRANSFORMATION('','',#30,#30);\n\
             #{}=( REPRESENTATION_RELATIONSHIP('','',#65,#55) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{}) SHAPE_REPRESENTATION_RELATIONSHIP() );\n\
             #{}=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{},#{});\n",
            at + 1,
            at + 2,
            at + 3,
            at + 2,
            at + 4,
            at + 3,
            at + 1
        )
    };
    let ex = exchange(
        &(format!(
            "#1={MM};\n#2=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('','3D') );\n\
         #30=AXIS2_PLACEMENT_3D('',#32,$,$);\n#32=CARTESIAN_POINT('',(0.,0.,0.));\n"
        ) + &part(50, "board")
            + &part(60, "resistor")
            + &using(70, "R1")
            + &using(80, "R2")
            + &attribute(100, "ohm", 70, &text("100"))
            + &attribute(110, "ohm", 81, &text("220"))),
    );
    let tree = scx_step::read(&ex, &ReadOptions::default())
        .unwrap()
        .products;
    let attributes = whole(&ex);
    let found: Vec<(&str, &Value)> = tree
        .instances
        .iter()
        .filter_map(|i| i.by.as_ref())
        .map(|by| {
            let on = On::Occurrence(by.entity);
            let a = attributes.iter().find(|a| a.on == on).unwrap();
            (by.reference_designator.as_deref().unwrap(), &a.value)
        })
        .collect();
    assert_eq!(found, [("R1", &is("100")), ("R2", &is("220"))]);
}

/// An attribute without a value in the file of a body: the body comes in as without it, and the
/// attribute is listed.
#[test]
fn an_attribute_without_a_value_does_not_stop_the_import() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let size = [20.0, 10.0, 5.0].map(Length::from_mm);
    let block = scx_make::block(&at, size, &mut cx).unwrap().body;
    let body = Body::new("block", &block);
    let written = write_bodies("block", &[body], &WriteOptions::default(), &mut cx).unwrap();
    let text = written.into_parts().0.text;
    let plain = scx_p21::parse(&text).unwrap().exchange;
    let (definition, _) = plain
        .instances()
        .find(|(_, e)| e.has("PRODUCT_DEFINITION"))
        .unwrap();
    let added = format!(
        "#900000=GENERAL_PROPERTY('','coating',$);\n\
         #900001=PROPERTY_DEFINITION('coating','',#{definition});\n\
         #900002=GENERAL_PROPERTY_ASSOCIATION('','',#900000,#900001);\n"
    );
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    let ex = scx_p21::parse(&format!("{data}{added}ENDSEC;{end}"))
        .unwrap()
        .exchange;
    let imported = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    assert_eq!((imported.built.len(), imported.unbuilt.len()), (1, 0));
    let read = all(&ex);
    assert_eq!(read.attributes, []);
    assert_eq!(reasons(&read.left_out), [(900_002, Reason::NoValue)]);
    assert_eq!(&*read.left_out[0].name, "coating");
    // The writer's own properties are not attributes.
    assert_eq!(all(&plain), Read::default());
}

/// A file this crate wrote, of a part with a number, a revision and two bodies of two materials:
/// nothing of it reads as a user attribute, and its materials stay the material reader's. An
/// attribute added to one of its faces, in inches, is read there. Written from what was read, it
/// comes in on that face of the imported body as the same length, and the import calls nothing
/// of it unused.
#[test]
fn a_written_part_reads_back_with_an_attribute_added_to_a_face() {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let size = [20.0, 10.0, 5.0].map(Length::from_mm);
    let blocks = [0.0, 50.0].map(|x| {
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size, &mut cx).unwrap().body
    });
    let materials = [("steel", 7.85), ("brass", 8.5)].map(|(name, density)| Material {
        name: name.into(),
        density,
    });
    let bodies = blocks.iter().zip(&materials).map(|(b, m)| Body {
        material: Some(m),
        ..Body::new(&m.name, b)
    });
    let mut part = Part {
        name: "bracket",
        part_number: "BR-7",
        revision: "C",
        bodies: bodies.collect(),
        ..Part::default()
    };
    let written = write(
        std::slice::from_ref(&part),
        0,
        &WriteOptions::default(),
        &mut cx,
    )
    .unwrap();
    let (id, face) = written.faces[0][1][2];
    let text = written.into_parts().0.text;
    let plain = scx_p21::parse(&text).unwrap().exchange;
    assert_eq!(all(&plain), Read::default());
    let mut names: Vec<_> = scx_step::material::read(&plain)
        .into_iter()
        .map(|s| s.name.unwrap())
        .collect();
    names.sort();
    assert_eq!(names, ["brass", "steel"]);

    let (shape, _) = plain
        .instances()
        .find(|(_, e)| e.has("PRODUCT_DEFINITION_SHAPE"))
        .unwrap();
    let added = format!(
        "#900000=SHAPE_ASPECT('','',#{shape},.T.);\n\
         #900001=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#900000,#900009,#{face});\n\
         #900002=GENERAL_PROPERTY('','plating',$);\n#900003=PROPERTY_DEFINITION('plating','',#900000);\n\
         #900004=GENERAL_PROPERTY_ASSOCIATION('','',#900002,#900003);\n\
         #900005=PROPERTY_DEFINITION_REPRESENTATION(#900003,#900009);\n\
         #900006=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #900007=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#900006);\n\
         #900008=( CONVERSION_BASED_UNIT('INCH',#900007) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #900009=REPRESENTATION('',(#900010),#900011);\n\
         #900010=MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(0.5),#900008);\n\
         #900011=REPRESENTATION_CONTEXT('','');\n"
    );
    let (data, end) = text.rsplit_once("ENDSEC;").unwrap();
    let ex = scx_p21::parse(&format!("{data}{added}ENDSEC;{end}"))
        .unwrap()
        .exchange;
    let [a] = &whole(&ex)[..] else {
        panic!("{:?}", all(&ex))
    };
    assert_eq!(&*a.name, "plating");
    assert_eq!(a.value, measure(Quantity::Length, 12.7, Unit::Millimetre));
    let On::Shape { items, .. } = &a.on else {
        panic!("{:?}", a.on)
    };
    assert_eq!(items[..], [Item::Face(face)]);

    let given = [(
        id,
        scx_step::write::Attribute::new(&a.name, a.value.clone()),
    )];
    part.bodies[1].face_attributes = &given;
    let written = write(&[part], 0, &WriteOptions::default(), &mut cx).unwrap();
    let face = written.faces[0][1][2].1;
    let ex = scx_p21::parse(&written.into_parts().0.text)
        .unwrap()
        .exchange;
    let [back] = &whole(&ex)[..] else {
        panic!("{:?}", all(&ex))
    };
    assert_eq!((&back.name, &back.value), (&a.name, &a.value));
    let On::Shape { items, .. } = &back.on else {
        panic!("{:?}", back.on)
    };
    assert_eq!(items[..], [Item::Face(face)]);
    let imported = import(&ex, &ReadOptions::default(), &mut cx).unwrap();
    let on: Vec<usize> = imported
        .built
        .iter()
        .map(|b| b.faces.iter().filter(|(id, _)| *id == face).count())
        .collect();
    assert_eq!(on, [0, 1]);
    let unused = |w: &ImportWarning| matches!(w, ImportWarning::Unused { .. });
    let warnings = &imported.read.report.warnings;
    assert!(!warnings.iter().any(unused), "{warnings:?}");
    assert_eq!(imported.read.products.parts[0].part_number, "BR-7");
}

/// A small file whose attributes share a long list of values, or an aspect whose list is long,
/// gives no more than it has entities, and lists the rest.
#[test]
fn shared_values_do_not_multiply() {
    let items: Vec<String> = (0..200).map(|k| format!("#{}", 1000 + k)).collect();
    let mut entities = format!("#999=REPRESENTATION('',({}),#5);\n", items.join(","));
    let value = |item| format!("{item}=INTEGER_REPRESENTATION_ITEM('',1.);\n");
    entities.extend(items.iter().map(value));
    // 100 parts, each with the one representation's 200 values.
    entities.extend((0..100).map(|k| {
        let at = 2000 + 10 * k;
        format!(
            "#{at}=PRODUCT_DEFINITION('','',#11,$);\n#{}=PROPERTY_DEFINITION('a','',#{at});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{},#999);\n\
             #{}=GENERAL_PROPERTY_ASSOCIATION('','',#998,#{});\n",
            at + 1,
            at + 2,
            at + 1,
            at + 3,
            at + 1
        )
    }));
    entities += "#998=GENERAL_PROPERTY('','a',$);\n";
    let ex = file(MM, &entities);
    let found = all(&ex);
    assert!(
        found.attributes.len() <= ex.len(),
        "{}",
        found.attributes.len()
    );
    assert!(found.attributes.len() >= 400, "{}", found.attributes.len());
    // Every association is there, whole or in part.
    let named: BTreeSet<u64> = found
        .attributes
        .iter()
        .map(|a| a.entity)
        .chain(found.left_out.iter().map(|l| l.entity))
        .collect();
    assert_eq!(named.len(), 100);
    assert!(found.left_out.iter().all(|l| l.reason == Reason::Shared));

    // 400 aspects of the one representation of 200 faces: 80 000 items asked of a file of 2600
    // entities.
    let mut entities = format!("#999=SHAPE_REPRESENTATION('',({}),#5);\n", items.join(","));
    let face = |item| format!("{item}=ADVANCED_FACE('',(),$,.T.);\n");
    entities.extend(items.iter().map(face));
    entities.extend((0..400).map(|k| {
        let at = 2000 + 10 * k;
        format!(
            "#{at}=SHAPE_ASPECT('','',#13,.T.);\n#{}=SHAPE_DEFINITION_REPRESENTATION(#{at},#999);\n{}",
            at + 1,
            attribute(at + 2, "a", at, &text("x"))
        )
    }));
    let ex = file(MM, &entities);
    let found = read(
        &ex,
        &Limits {
            attributes: 1000,
            ..Limits::default()
        },
    );
    let listed: usize = found
        .attributes
        .iter()
        .map(|a| match &a.on {
            On::Shape { items, .. } => items.len(),
            on => panic!("{on:?}"),
        })
        .sum();
    assert!(listed <= 4 * ex.len(), "{listed}");
    assert_eq!(found.attributes.len() + found.left_out.len(), 400);
    assert!(found.left_out.iter().all(|l| l.reason == Reason::Shared));
}

/// A group in itself, an aspect made of itself and a unit defined by itself end.
#[test]
fn cycles_end() {
    let entities = "#40=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #41=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #42=SHAPE_ASPECT_RELATIONSHIP('','',#40,#41);\n#43=SHAPE_ASPECT_RELATIONSHIP('','',#41,#40);\n\
         #44=GENERAL_PROPERTY_RELATIONSHIP('decomposition','',#100,#100);\n\
         #45=( CONVERSION_BASED_UNIT('u',#46) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #46=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#45);\n\
         #47=PRODUCT_DEFINITION_SHAPE('','',#47);\n\
         #48=FLATNESS_TOLERANCE('','',$,#48);\n"
        .to_owned()
        + &attribute(100, "a", 40, "MEASURE_REPRESENTATION_ITEM('',LENGTH_MEASURE(3.),#45)")
        + &attribute(110, "b", 47, &text("x"))
        + &attribute(120, "c", 48, &text("x"));
    let read = all(&file(MM, &entities));
    assert_eq!(
        reasons(&read.left_out),
        [(115, Reason::NotOnAPart { entity: 47 })]
    );
    let [a, c] = &read.attributes[..] else {
        panic!("{:?}", read.attributes)
    };
    assert_eq!(a.group.as_deref(), Some("a"));
    assert_eq!(
        a.value,
        measure(Quantity::Length, 3.0, Unit::Named("u".into()))
    );
    assert_eq!(
        c.on,
        On::Pmi {
            definition: None,
            entity: 48
        }
    );
}

/// Of each NIST AP242 file: its associations, the attributes read, the notes, those over the
/// part's limit and those on a geometric set the writing program keeps for itself.
const NIST: [(&str, [usize; 5]); 17] = [
    ("ctc_01", [5, 3, 2, 0, 0]),
    ("ctc_02", [5, 3, 2, 0, 0]),
    ("ctc_03", [3, 3, 0, 0, 0]),
    ("ctc_04", [42, 38, 4, 0, 0]),
    ("ctc_05", [12, 12, 0, 0, 0]),
    ("ftc_06", [11, 0, 7, 0, 4]),
    ("ftc_07", [31, 16, 15, 0, 0]),
    ("ftc_08_asme1_ap242-e1-tg", [3, 3, 0, 0, 0]),
    ("ftc_08", [0, 0, 0, 0, 0]),
    ("ftc_09", [0, 0, 0, 0, 0]),
    ("ftc_10", [34, 16, 18, 0, 0]),
    ("ftc_11", [0, 0, 0, 0, 0]),
    ("stc_06", [441, 256, 1, 184, 0]),
    ("stc_07", [4, 0, 4, 0, 0]),
    ("stc_08", [3, 0, 3, 0, 0]),
    ("stc_09", [17, 17, 0, 0, 0]),
    ("stc_10", [0, 0, 0, 0, 0]),
];

/// The 17 NIST AP242 files (US Government works, fetched by `cargo xtask corpus fetch nist-pmi`,
/// never committed): each of their 611 associations is an attribute, a PMI note or listed with
/// its reason, and the counts the files state of their own attributes agree. Without
/// `SCX_CORPUS_CACHE` (or the files) the test says so and passes.
#[test]
fn every_nist_association_is_read_or_listed_with_its_reason() {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(std::path::PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST PMI files are not read");
        return;
    };
    let Ok(list) = std::fs::read_dir(dir.join("nist-pmi/NIST-PMI-STEP-Files")) else {
        eprintln!("no NIST PMI files under SCX_CORPUS_CACHE: not read");
        return;
    };
    let mut files: Vec<std::path::PathBuf> = list
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "stp"))
        .filter(|p| p.to_string_lossy().contains("ap242"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 17, "{files:?}");
    let (mut total, mut counted) = (0, 0);
    for (path, (name, expected)) in files.iter().zip(NIST) {
        assert!(path.to_string_lossy().contains(name), "{path:?} {name}");
        let ex = scx_p21::parse(&std::fs::read_to_string(path).unwrap())
            .unwrap()
            .exchange;
        let found = all(&ex);
        let stated: BTreeSet<u64> = ex
            .instances()
            .filter(|(_, e)| e.has("GENERAL_PROPERTY_ASSOCIATION"))
            .map(|(id, _)| id)
            .collect();
        total += stated.len();
        let attributes: BTreeSet<u64> = found.attributes.iter().map(|a| a.entity).collect();
        let left: BTreeMap<u64, Reason> = found
            .left_out
            .iter()
            .map(|l| (l.entity, l.reason))
            .collect();
        let named: BTreeSet<u64> = attributes.iter().chain(left.keys()).copied().collect();
        assert_eq!(named, stated, "{name}");
        let of = |reason| left.values().filter(|r| **r == reason).count();
        assert_eq!(
            [
                stated.len(),
                attributes.len(),
                of(Reason::Note),
                of(Reason::TooMany),
                of(Reason::GeometricSet)
            ],
            expected,
            "{name}"
        );
        assert_eq!(
            left.len(),
            expected[2] + expected[3] + expected[4],
            "{name}"
        );
        if name == "ctc_01" {
            let found: Vec<(&str, &Value, &On)> = found
                .attributes
                .iter()
                .map(|a| (&*a.name, &a.value, &a.on))
                .collect();
            let on = &On::Part(4368);
            assert_eq!(
                found,
                [
                    ("Modeled By", &is("Engineer"), on),
                    ("CAGE Code", &is("64JW1"), on),
                    ("Company", &is("ACME"), on)
                ]
            );
        }
        // What the file counts of its own attributes (section 8), with every one of them read.
        let unlimited = Limits {
            attributes: usize::MAX,
            ..Limits::default()
        };
        let every = read(&ex, &unlimited).attributes;
        let count = |f: &dyn Fn(&Attribute) -> bool| every.iter().filter(|a| f(a)).count();
        for (_, e) in ex.instances() {
            let p = e.params();
            let (Some(what), Some(stated)) = (
                p.first().and_then(Param::as_str),
                p.get(1).and_then(Param::as_f64),
            ) else {
                continue;
            };
            let read = match what {
                "part user attributes" => count(&|a| matches!(a.on, On::Part(_))),
                "text user attributes" => count(&|a| matches!(a.value, Value::Text(_))),
                "boolean user attributes" => count(&|a| matches!(a.value, Value::Boolean(_))),
                "measure value user attributes" => count(&|a| matches!(a.value, Value::Measure(_))),
                _ => continue,
            };
            assert_eq!(read as f64, stated, "{name}: {what}");
            counted += 1;
        }
    }
    assert_eq!((total, counted), (611, 25));
}

/// none, as geometry has them.
#[test]
fn a_contexts_unit_without_a_size_is_not_a_millimetre() {
    const SMOOT: &str = "( CONTEXT_DEPENDENT_UNIT('smoot') LENGTH_UNIT() NAMED_UNIT(#9) );\n\
         #9=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)";
    let entities = attribute(
        100,
        "a",
        PART,
        "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))",
    ) + &attribute(
        110,
        "b",
        PART,
        "VALUE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(2.))",
    );
    let values = |ex: &Exchange| -> Vec<Value> { whole(ex).into_iter().map(|a| a.value).collect() };
    let smoot = measure(Quantity::Length, 2.0, Unit::Named("smoot".into()));
    let degrees = measure(Quantity::Angle, 2.0 * 0.017_453_292_5, Unit::Radian);
    assert_eq!(values(&file(SMOOT, &entities)), [smoot, degrees]);

    // Contexts of their own: #80 names a turn without a size, #81 two lengths that differ, #82 a
    // millimetre twice.
    let context = |at: u64, units: &str| {
        format!(
            "#{at}=( GLOBAL_UNIT_ASSIGNED_CONTEXT(({units})) REPRESENTATION_CONTEXT('','') );\n"
        )
    };
    let own = |at: u64, item: &str, context: u64| {
        attribute(at, "a", PART, item).replace("),#5);", &format!("),#{context});"))
    };
    let entities = context(80, "#83")
        + &context(81, "#1,#3")
        + &context(82, "#3,#84")
        + "#83=( CONTEXT_DEPENDENT_UNIT('turn') NAMED_UNIT(#85) PLANE_ANGLE_UNIT() );\n\
           #84=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
           #85=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n"
        + &own(
            100,
            "VALUE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(2.))",
            80,
        )
        + &own(110, "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))", 81)
        + &own(120, "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))", 82);
    assert_eq!(
        values(&file(INCH, &entities)),
        [
            measure(Quantity::Angle, 2.0, Unit::Named("turn".into())),
            measure(Quantity::Length, 2.0, Unit::Missing),
            measure(Quantity::Length, 2.0, Unit::Millimetre),
        ]
    );
}

/// with a value that is no name and no density it stays an attribute.
#[test]
fn a_material_no_reader_gives_is_an_attribute() {
    let entities = "#40=SHAPE_ASPECT('','',#13,.T.);\n\
         #41=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#30);\n\
         #42=SHAPE_ASPECT('','',#13,.T.);\n#43=PROPERTY_DEFINITION('shape for property','',#42);\n\
         #44=SHAPE_DEFINITION_REPRESENTATION(#43,#45);\n#45=SHAPE_REPRESENTATION('',(#20),#5);\n"
        .to_owned()
        + &attribute(100, "material property", 40, &text("1.4301"))
        + &attribute(110, "material property", 42, &text("1.4301"))
        + &attribute(
            120,
            "material property",
            PART,
            "MEASURE_REPRESENTATION_ITEM('hardness',NUMERIC_MEASURE(60.),#50)",
        )
        + "#50=( CONTEXT_DEPENDENT_UNIT('HRC') NAMED_UNIT(#51) );\n\
           #51=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n"
        + &attribute(130, "coating", PART, &text("ZnNi"))
            .replace("PROPERTY('','coating'", "PROPERTY('','material property'")
        + &attribute(140, "material property", PART, &text("1.4301"));
    let ex = file(MM, &entities);
    let read = all(&ex);
    let found: Vec<(u64, &str, &Value)> = read
        .attributes
        .iter()
        .map(|a| (a.entity, &*a.name, &a.value))
        .collect();
    let hardness = measure(Quantity::Number, 60.0, Unit::Named("HRC".into()));
    assert_eq!(
        found,
        [
            (105, "material property", &is("1.4301")),
            (125, "material property", &hardness),
            (135, "material property", &is("ZnNi")),
        ]
    );
    assert_eq!(
        reasons(&read.left_out),
        [(115, Reason::Material), (145, Reason::Material)]
    );
    // The two that are listed are what the material reader gives.
    let materials = scx_step::material::read(&ex);
    let names: Vec<Option<&str>> = materials.iter().map(|m| m.name.as_deref()).collect();
    assert_eq!(names, [Some("1.4301"), Some("1.4301")]);
}

/// names them.
#[test]
fn an_item_named_through_its_oriented_use_is_listed_once() {
    let entities = "#40=SHAPE_ASPECT('','',#13,.T.);\n\
         #41=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#30);\n\
         #42=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#50);\n\
         #43=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#40,#99,SET_REPRESENTATION_ITEM((#52,#32,#53)));\n\
         #44=SHAPE_ASPECT('','',#13,.T.);\n#45=SHAPE_DEFINITION_REPRESENTATION(#44,#46);\n\
         #46=SHAPE_REPRESENTATION('',(#51,#31,#30),#5);\n\
         #50=ORIENTED_FACE('',*,#30,.T.);\n#51=ORIENTED_FACE('',*,#31,.F.);\n\
         #52=ORIENTED_EDGE('',*,*,#32,.T.);\n#53=ORIENTED_EDGE('',*,*,#32,.F.);\n"
        .to_owned()
        + &attribute(100, "a", 40, &text("x"))
        + &attribute(110, "a", 44, &text("x"));
    let read = whole(&file(MM, &entities));
    let items: Vec<&[Item]> = read
        .iter()
        .map(|a| match &a.on {
            On::Shape { items, .. } => &**items,
            on => panic!("{on:?}"),
        })
        .collect();
    assert_eq!(
        items,
        [
            &[Item::Face(30), Item::Edge(32)][..],
            &[Item::Face(31), Item::Face(30)]
        ]
    );
}

/// only one that names none is made of those it relates to.
#[test]
fn an_aspect_with_items_of_its_own_is_not_made_of_others() {
    let entities = "#40=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #41=SHAPE_ASPECT('','',#13,.T.);\n#42=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #43=SHAPE_ASPECT('','',#13,.T.);\n\
         #44=SHAPE_ASPECT_RELATIONSHIP('','',#40,#41);\n#45=SHAPE_ASPECT_RELATIONSHIP('','',#40,#42);\n\
         #46=SHAPE_ASPECT_RELATIONSHIP('','',#42,#43);\n\
         #47=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#41,#99,#30);\n\
         #48=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#42,#99,#30);\n\
         #49=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#43,#99,#31);\n"
        .to_owned()
        + &attribute(100, "a", 40, &text("x"));
    let read = whole(&file(MM, &entities));
    let expected = On::Shape {
        definition: Some(PART),
        aspect: 40,
        items: [Item::Face(30)].as_slice().into(),
    };
    assert_eq!(read[0].on, expected);
}

/// itself.
#[test]
fn a_size_that_is_a_datum_feature_is_of_its_part() {
    let entities = "#40=( DATUM_FEATURE() DIMENSIONAL_SIZE(#40,'diameter') \
         DIMENSIONAL_SIZE_WITH_DATUM_FEATURE() SHAPE_ASPECT('','',#13,.T.) );\n\
         #41=DIMENSIONAL_SIZE_WITH_DATUM_FEATURE('','',#13,.T.,#41,'diameter');\n"
        .to_owned()
        + &attribute(100, "a", 40, &text("x"))
        + &attribute(110, "a", 41, &text("x"));
    let read = whole(&file(MM, &entities));
    let on: Vec<&On> = read.iter().map(|a| &a.on).collect();
    let pmi = |entity| On::Pmi {
        definition: Some(PART),
        entity,
    };
    assert_eq!(on, [&pmi(40), &pmi(41)]);
}

/// stopped in and all of those after it, or every one where its name is too long.
#[test]
fn values_left_out_are_counted_one_by_one() {
    let item = |id: u64| format!("#{id}=INTEGER_REPRESENTATION_ITEM('',{id}.);\n");
    let entities = "#100=GENERAL_PROPERTY('','name',$);\n#101=PROPERTY_DEFINITION('','',#12);\n\
         #102=GENERAL_PROPERTY_ASSOCIATION('','',#100,#101);\n\
         #103=PROPERTY_DEFINITION_REPRESENTATION(#101,#105);\n\
         #104=PROPERTY_DEFINITION_REPRESENTATION(#101,#106);\n\
         #105=REPRESENTATION('',(#110,#111,#112),#5);\n\
         #106=REPRESENTATION('',(#113,#114,#115),#5);\n"
        .to_owned()
        + &(110..116).map(item).collect::<String>();
    let ex = file(MM, &entities);
    let one = Limits {
        attributes: 1,
        ..Limits::default()
    };
    let short = Limits {
        text_bytes: 3,
        ..Limits::default()
    };
    for (limits, attributes, left) in [
        (one, 1, (5, Reason::TooMany)),
        (short, 0, (6, Reason::TooLong { bytes: 4 })),
    ] {
        let read = read(&ex, &limits);
        assert_eq!(read.attributes.len(), attributes);
        let found: Vec<(usize, Reason)> =
            read.left_out.iter().map(|l| (l.values, l.reason)).collect();
        assert_eq!(found, [left]);
    }
}

/// A unit that has no name but its kind is under the limit of a text as any other name is.
#[test]
fn a_units_kind_is_under_the_limit_of_a_text() {
    let ex = file(
        MM,
        &(attribute(
            100,
            "a",
            PART,
            "MEASURE_REPRESENTATION_ITEM('',NUMERIC_MEASURE(2.),#40)",
        ) + "#40=( NAMED_UNIT(*) SOLID_ANGLE_UNIT() );\n"),
    );
    let bytes = "solid angle unit".len();
    let read = |text_bytes| {
        read(
            &ex,
            &Limits {
                text_bytes,
                ..Limits::default()
            },
        )
    };
    let named = measure(
        Quantity::Number,
        2.0,
        Unit::Named("solid angle unit".into()),
    );
    assert_eq!(read(bytes).attributes[0].value, named);
    let short = read(bytes - 1);
    assert_eq!(short.attributes, []);
    assert_eq!(reasons(&short.left_out), [(105, Reason::TooLong { bytes })]);
}

/// has a reader of its own do not hide it.
#[test]
fn spaces_are_no_name() {
    let spaces = " ".repeat(129);
    let padded = format!("semantic text{spaces}");
    let entities = attribute(100, &spaces, PART, &text("x"))
        // The property's name where the general one has none.
        + &attribute(110, "coating", PART, &text("ZnNi"))
            .replace("PROPERTY('','coating'", &format!("PROPERTY('','{spaces}'"))
        + &alone(120, &spaces, PART, "x")
        + &attribute(130, &padded, 13, &text("Deburr"))
        + &attribute(140, "b", PART, &format!("DESCRIPTIVE_REPRESENTATION_ITEM('{spaces}','x')"));
    let read = all(&file(MM, &entities));
    let found: Vec<(u64, &str)> = read
        .attributes
        .iter()
        .map(|a| (a.entity, &*a.name))
        .collect();
    assert_eq!(found, [(105, ""), (115, "coating"), (145, "b")]);
    assert_eq!(reasons(&read.left_out), [(135, Reason::Note)]);
}

/// How many attributes share a text in the files of [`sharing`]: with a text of a mebibyte that is
/// looked through for each of them, a file takes half a minute and more.
const SHARING: usize = 20_000;

/// A file of `entities` and [`SHARING`] attributes on `#target`, all of the one general property
/// `name` with the one value `item`.
fn sharing(entities: &str, target: u64, name: &str, item: &str) -> Exchange {
    let mut all = format!(
        "{entities}#50=GENERAL_PROPERTY('','{name}',$);\n\
         #51=PROPERTY_DEFINITION_REPRESENTATION(#50,#52);\n\
         #52=REPRESENTATION('',(#53),#5);\n#53={item};\n"
    );
    all.extend((1000..).step_by(2).take(SHARING).map(|at: u64| {
        format!(
            "#{at}=PROPERTY_DEFINITION('','',#{target});\n\
             #{}=GENERAL_PROPERTY_ASSOCIATION('','',#50,#{at});\n",
            at + 1
        )
    }));
    file(MM, &all)
}

/// [`all`], which takes no longer than a file of this size may.
#[allow(clippy::disallowed_types)] // the bound reads the wall clock; no result depends on it
fn in_time(ex: &Exchange) -> Read {
    let start = std::time::Instant::now();
    let read = all(ex);
    let took = start.elapsed();
    assert!(took < std::time::Duration::from_secs(10), "{took:?}");
    read
}

/// A name of a mebibyte of spaces that many attributes share is looked through once.
#[test]
fn a_shared_name_of_spaces_is_looked_through_once() {
    let ex = sharing("", PART, &" ".repeat(1 << 20), &text("x"));
    let read = in_time(&ex);
    assert_eq!(read.attributes.len(), 256);
    assert!(read.attributes.iter().all(|a| a.name.is_empty()));
    assert!(read.left_out.iter().all(|l| l.reason == Reason::TooMany));
}

/// A shape aspect's description that many attributes share is looked through once, whether it is
/// one of a set that is not read, of a note or of neither.
#[test]
fn a_shared_description_is_looked_through_once() {
    let spaces = " ".repeat(1 << 20);
    for (description, name, reason) in [
        ("catia geometric set", "a", Some(Reason::GeometricSet)),
        ("note", "", Some(Reason::Note)),
        ("", "", None),
    ] {
        let aspect = format!("#40=SHAPE_ASPECT('','{spaces}{description}',#13,.T.);\n");
        let read = in_time(&sharing(&aspect, 40, name, &text("x")));
        let listed = if reason.is_some() {
            SHARING
        } else {
            SHARING - 256
        };
        assert_eq!(read.left_out.len(), listed);
        let reason = reason.unwrap_or(Reason::TooMany);
        assert!(read.left_out.iter().all(|l| l.reason == reason));
    }
}

/// A unit's label that many attributes share is looked through once, also where it is too long to
/// be a name.
#[test]
fn a_shared_label_that_is_too_long_is_looked_through_once() {
    let unit = format!(
        "#41=( CONTEXT_DEPENDENT_UNIT('{}{}') NAMED_UNIT(*) );\n",
        " ".repeat(1 << 20),
        "x".repeat(4097)
    );
    let item = "MEASURE_REPRESENTATION_ITEM('',NUMERIC_MEASURE(1.),#41)";
    let read = in_time(&sharing(&unit, PART, "a", item));
    assert_eq!(read.left_out.len(), SHARING);
    let reason = Reason::TooLong { bytes: 4097 };
    assert!(read.left_out.iter().all(|l| l.reason == reason));
}

/// A unit whose SI prefix STEP does not define has no stated size, nor has a conversion of it or
/// the context that names it: the value stays as written under the unit's name.
#[test]
fn a_unit_with_an_undefined_prefix_has_no_size() {
    const KILOO: &str = "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.KILOO.,.METRE.) )";
    let units = format!(
        "#40={KILOO};\n#41=( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT(.KILOO.,.RADIAN.) );\n\
         #42=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILOO.,.GRAM.) );\n\
         #43=( NAMED_UNIT(*) SI_UNIT(.KILOO.,.SECOND.) TIME_UNIT() );\n\
         #44=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#40);\n\
         #45=( CONVERSION_BASED_UNIT('INCH',#44) LENGTH_UNIT() NAMED_UNIT(*) );\n\
         #46=MASS_MEASURE_WITH_UNIT(MASS_MEASURE(0.45),#42);\n\
         #47=( CONVERSION_BASED_UNIT('POUND',#46) MASS_UNIT() NAMED_UNIT(*) );\n\
         #48=DERIVED_UNIT((#49));\n#49=DERIVED_UNIT_ELEMENT(#40,2.);\n\
         #50=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT('MILLI',.METRE.) );\n"
    );
    let cases = [
        ("LENGTH_MEASURE(2.),#40", Quantity::Length, "kiloometre"),
        (
            "PLANE_ANGLE_MEASURE(2.),#41",
            Quantity::Angle,
            "kilooradian",
        ),
        ("MASS_MEASURE(2.),#42", Quantity::Mass, "kiloogram"),
        ("TIME_MEASURE(2.),#43", Quantity::Time, "kiloosecond"),
        ("LENGTH_MEASURE(2.),#45", Quantity::Length, "INCH"),
        ("MASS_MEASURE(2.),#47", Quantity::Mass, "POUND"),
        ("AREA_MEASURE(2.),#48", Quantity::Area, "kiloometre^2"),
        ("LENGTH_MEASURE(2.),#50", Quantity::Length, "millimetre"),
    ];
    let mut entities = units;
    for (at, (value, ..)) in (100..).step_by(10).zip(&cases) {
        let item = format!("MEASURE_REPRESENTATION_ITEM('',{value})");
        entities += &attribute(at, "a", PART, &item);
    }
    entities += &attribute(
        200,
        "a",
        PART,
        "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))",
    );
    let named = |quantity, name: &str| measure(quantity, 2.0, Unit::Named(name.into()));
    let mut expected: Vec<Value> = cases
        .into_iter()
        .map(|(_, quantity, name)| named(quantity, name))
        .collect();
    // The context's own unit, which geometry reads as if it had no prefix.
    expected.push(named(Quantity::Length, "kiloometre"));
    let found: Vec<Value> = whole(&file(KILOO, &entities))
        .into_iter()
        .map(|a| a.value)
        .collect();
    assert_eq!(found, expected);
}

/// The material reader gives the first name and the first density of a part or of a set of solids.
/// A property with another one stays an attribute, whole; one that says the same again is given.
#[test]
fn a_material_value_the_material_reader_discards_is_an_attribute() {
    let density = |value: &str| {
        format!("MEASURE_REPRESENTATION_ITEM('density',POSITIVE_RATIO_MEASURE({value}),#60)")
    };
    let entities = "#60=DERIVED_UNIT((#61,#62));\n#61=DERIVED_UNIT_ELEMENT(#63,1.);\n\
         #62=DERIVED_UNIT_ELEMENT(#64,-3.);\n#63=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) );\n\
         #64=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );\n\
         #40=PRODUCT_DEFINITION('','',#11,$);\n"
        .to_owned()
        // The part: another name and another density are not given, the same ones are.
        + &attribute(100, "material property", PART, &text("steel"))
        + &attribute(110, "material property", PART, &density("7850."))
        + &attribute(120, "material property", 13, &text("1.4301"))
        + &attribute(130, "material property", PART, &density("7900."))
        + &attribute(140, "material property", 13, &text("steel"))
        + &attribute(150, "material property", PART, &density("7850."))
        // Another part, with two names in one representation.
        + &attribute(160, "material property", 40, &text("steel"))
            .replace("(#163)", "(#163,#168)")
        + &format!("#168={};\n", text("aluminium"))
        // Two aspects of the same solid are one target.
        + "#41=SHAPE_ASPECT('','',#13,.T.);\n#42=PROPERTY_DEFINITION('','',#41);\n\
           #43=SHAPE_DEFINITION_REPRESENTATION(#42,#44);\n#44=SHAPE_REPRESENTATION('',(#20),#5);\n\
           #45=SHAPE_ASPECT('','',#13,.T.);\n#46=PROPERTY_DEFINITION('','',#45);\n\
           #47=SHAPE_DEFINITION_REPRESENTATION(#46,#48);\n#48=SHAPE_REPRESENTATION('',(#20,#20),#5);\n"
        + &attribute(170, "material property", 41, &text("brass"))
        + &attribute(180, "material property", 45, &text("CW614N"));
    let ex = file(MM, &entities);
    let read = all(&ex);
    let found: Vec<(u64, &Value)> = read
        .attributes
        .iter()
        .map(|a| (a.entity, &a.value))
        .collect();
    let ratio = |value| {
        let unit = Unit::Named("kilogram metre^-3".into());
        measure(Quantity::Ratio, value, unit)
    };
    assert_eq!(
        found,
        [
            (125, &is("1.4301")),
            (135, &ratio(7900.0)),
            (165, &is("steel")),
            (165, &is("aluminium")),
            (185, &is("CW614N")),
        ]
    );
    let given = [105, 115, 145, 155, 175].map(|id| (id, Reason::Material));
    assert_eq!(reasons(&read.left_out), given);
    // What is listed as a material is what its reader gives.
    let materials: Vec<(Option<String>, Option<f64>)> = scx_step::material::read(&ex)
        .into_iter()
        .map(|m| (m.name, m.density))
        .collect();
    let name = |name: &str| Some(name.to_owned());
    assert_eq!(
        materials,
        [
            (name("steel"), Some(7.85)),
            (name("steel"), None),
            (name("brass"), None)
        ]
    );
}

/// A material on the shape of an aspect, which the file should not state and the material reader
/// does not follow, stays an attribute, though it is found on the aspect.
#[test]
fn a_material_on_a_target_its_reader_does_not_follow_is_an_attribute() {
    let entities = "#40=SHAPE_ASPECT('','',#13,.T.);\n#41=PROPERTY_DEFINITION('','',#40);\n\
         #42=SHAPE_DEFINITION_REPRESENTATION(#41,#43);\n#43=SHAPE_REPRESENTATION('',(#20),#5);\n\
         #44=PRODUCT_DEFINITION_SHAPE('','',#40);\n"
        .to_owned()
        + &attribute(100, "material property", 44, &text("steel"));
    let ex = file(MM, &entities);
    assert_eq!(scx_step::material::read(&ex), []);
    let read = whole(&ex);
    assert_eq!(read.len(), 1);
    assert_eq!(read[0].value, is("steel"));
    let On::Shape { aspect, items, .. } = &read[0].on else {
        panic!("{:?}", read[0].on)
    };
    assert_eq!((*aspect, &**items), (40, &[Item::Body(20)][..]));
}

/// Materials that share a long list of values, or aspects that share a long list of solids, do not
/// have it looked through for each of them.
#[test]
fn materials_that_share_a_long_list_are_looked_through_in_time() {
    let many = |from: u64| (from..).take(SHARING);
    let list: Vec<String> = many(100_000).map(|id| format!("#{id}")).collect();
    let list = list.join(",");
    let items = |entity: &str| -> String {
        let one = |id| format!("#{id}={entity};\n");
        many(100_000).map(one).collect()
    };
    let property = |at: u64, of: u64| {
        format!(
            "#{at}=PROPERTY_DEFINITION('material property','',#{of});\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{at},#51);\n\
             #{}=GENERAL_PROPERTY_ASSOCIATION('','',#50,#{at});\n",
            at + 1,
            at + 2
        )
    };
    let general = "#50=GENERAL_PROPERTY('','material property',$);\n";
    // Of the one part, each with the same values.
    let mut values = format!("{general}#51=REPRESENTATION('',({list}),#5);\n") + &items(&text("x"));
    values.extend(
        (200_000..)
            .step_by(10)
            .take(SHARING)
            .map(|at| property(at, PART)),
    );
    // Each of an aspect of its own, all of the same solids.
    let mut solids = format!(
        "{general}#51=REPRESENTATION('',(#52),#5);\n#52={};\n#53=SHAPE_REPRESENTATION('',({list}),#5);\n",
        text("x")
    ) + &items("MANIFOLD_SOLID_BREP('',#21)");
    solids.extend((200_000..).step_by(10).take(SHARING).map(|at| {
        format!(
            "#{}=SHAPE_ASPECT('','',#13,.T.);\n#{}=PROPERTY_DEFINITION('','',#{});\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#53);\n",
            at + 5,
            at + 6,
            at + 5,
            at + 7,
            at + 6
        ) + &property(at, at + 5)
    }));
    for (entities, given) in [(values, true), (solids, false)] {
        let read = in_time(&file(MM, &entities));
        let named: BTreeSet<u64> = (read.attributes.iter().map(|a| a.entity))
            .chain(read.left_out.iter().map(|l| l.entity))
            .collect();
        assert_eq!(named.len(), SHARING);
        let material = |l: &LeftOut| l.reason == Reason::Material;
        assert!(read.left_out.iter().any(material));
        // A list of values is looked through once, so that each of its properties is known.
        assert!(!given || read.left_out.iter().all(material) && read.attributes.is_empty());
    }
}

/// A usage or a shape's representation that is a complex instance has its aspect and its items in
/// the record of its supertype.
#[test]
fn a_complex_usage_names_its_items() {
    let entities = "#40=SHAPE_ASPECT('','',#13,.T.);\n\
         #41=( GEOMETRIC_ITEM_SPECIFIC_USAGE() ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#40,#99,#30) );\n\
         #42=( GEOMETRIC_ITEM_SPECIFIC_USAGE() \
         ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#40,#99,SET_REPRESENTATION_ITEM((#32,#33))) );\n\
         #43=SHAPE_ASPECT('','',#13,.T.);\n#44=PROPERTY_DEFINITION('','',#43);\n\
         #45=( PROPERTY_DEFINITION_REPRESENTATION(#44,#46) SHAPE_DEFINITION_REPRESENTATION() );\n\
         #46=SHAPE_REPRESENTATION('',(#31),#5);\n"
        .to_owned()
        + &attribute(100, "a", 40, &text("x"))
        + &attribute(110, "a", 43, &text("x"));
    let read = whole(&file(MM, &entities));
    let items: Vec<&[Item]> = read
        .iter()
        .map(|a| match &a.on {
            On::Shape { items, .. } => &**items,
            on => panic!("{on:?}"),
        })
        .collect();
    assert_eq!(
        items,
        [
            &[Item::Face(30), Item::Edge(32), Item::Vertex(33)][..],
            &[Item::Face(31)]
        ]
    );
}

/// A shape aspect or a PMI record of any subtype is one, as a simple instance too, whose own
/// attributes come after those it has as an aspect, or after another supertype's.
#[test]
fn a_simple_aspect_or_pmi_record_is_read_as_the_complex_one() {
    let shape = |aspect| On::Shape {
        definition: Some(PART),
        aspect,
        items: [Item::Face(30)].as_slice().into(),
    };
    let pmi = |entity| On::Pmi {
        definition: Some(PART),
        entity,
    };
    for name in [
        "GEOMETRIC_ALIGNMENT",
        "CENTRE_OF_SYMMETRY",
        "SYMMETRIC_SHAPE_ASPECT",
        "PLACED_FEATURE",
        "TANGENT",
        "TOLERANCE_ZONE",
        "COUNTERBORE_HOLE_OCCURRENCE",
        "DATUM_REFERENCE_COMPARTMENT",
    ] {
        for aspect in [
            format!("{name}('','',#13,.T.,$)"),
            format!("( {name}($) SHAPE_ASPECT('','',#13,.T.) )"),
        ] {
            let entities =
                format!("#40={aspect};\n#41=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#30);\n")
                    + &attribute(100, "a", 40, &text("x"));
            assert_eq!(whole(&file(MM, &entities))[0].on, shape(40), "{aspect}");
        }
    }
    let related = "'','',#50,#50,'','',#13,.T.";
    for (name, params) in [
        ("COMPONENT_FEATURE_JOINT", related),
        ("ASSEMBLY_JOINT", related),
        ("INSTANCED_FEATURE", "'','','','',#13,.T."),
    ] {
        let entities = format!(
            "#40={name}({params});\n#41=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#30);\n\
             #50=COMPONENT_FEATURE('','',#13,.T.);\n"
        ) + &attribute(100, "a", 40, &text("x"));
        assert_eq!(whole(&file(MM, &entities))[0].on, shape(40), "{name}");
    }
    for record in [
        "COMMON_DATUM('','',#13,.F.,'A-B')",
        "( COMMON_DATUM() COMPOSITE_SHAPE_ASPECT() DATUM('A-B') SHAPE_ASPECT('','',#13,.F.) )",
        "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE('','',#13,.T.,'','',#50,#50)",
        "DATUM_SYSTEM_FOR_COMPOSITE_GROUP_ELEMENT('','',#13,.F.,(),$)",
        "EXTERNALLY_DEFINED_DIMENSION_DEFINITION(#50,'thread',$,$)",
        "GEOMETRIC_TOLERANCE_WITH_MODIFIERS('','',$,#50,(.FREE_STATE.))",
    ] {
        let entities = format!("#40={record};\n#50=SHAPE_ASPECT('','',#13,.T.);\n")
            + &attribute(100, "a", 40, &text("x"));
        assert_eq!(whole(&file(MM, &entities))[0].on, pmi(40), "{record}");
    }
}

/// An attribute whose shape aspect names an entity that is not in the file, or comes to one, is
/// listed with it, and not given on what is left.
#[test]
fn an_aspect_that_names_what_is_not_there_is_listed() {
    let usage = |item: &str| {
        format!(
            "#40=SHAPE_ASPECT('','',#13,.T.);\n\
             #41=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,#30);\n\
             #42=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#40,#99,{item});\n"
        )
    };
    for entities in [
        // The item itself, one of a set, and the face an oriented one uses.
        usage("#999"),
        usage("SET_REPRESENTATION_ITEM((#31,#999,#32))"),
        usage("#43") + "#43=ORIENTED_FACE('',*,#999,.T.);\n",
        // The representation of its shape, and an item of it.
        "#40=SHAPE_ASPECT('','',#13,.T.);\n#41=SHAPE_DEFINITION_REPRESENTATION(#40,#999);\n".into(),
        "#40=SHAPE_ASPECT('','',#13,.T.);\n#41=SHAPE_DEFINITION_REPRESENTATION(#40,#42);\n\
         #42=SHAPE_REPRESENTATION('',(#30,#999),#5);\n"
            .into(),
        // An aspect it is made of, and the shape it is of.
        "#40=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #41=SHAPE_ASPECT_RELATIONSHIP('','',#40,#999);\n"
            .into(),
        "#40=SHAPE_ASPECT('','',#999,.T.);\n".into(),
        // What a tolerance is of.
        "#40=FLATNESS_TOLERANCE('','',$,#999);\n".into(),
    ] {
        let read = all(&file(
            MM,
            &(entities.clone()
                + &attribute(100, "a", 40, &text("x"))
                + &attribute(110, "b", 40, &text("y"))),
        ));
        let missing = Reason::Dangling { entity: 999 };
        assert_eq!(read.attributes, [], "{entities}");
        assert_eq!(
            reasons(&read.left_out),
            [(105, missing), (115, missing)],
            "{entities}"
        );
    }
}

/// A value whose unit its context gives is listed where that context, or a unit it might be, is
/// not in the file. A context without a unit for it gives the value without one.
#[test]
fn a_context_that_is_not_there_is_no_missing_unit() {
    let missing = |entity| Err(Reason::Dangling { entity });
    let length = |value, unit| Ok(measure(Quantity::Length, value, unit));
    for (context, expected) in [
        ("#999", missing(999)),
        ("#40", missing(998)),
        ("#41", length(50.8, Unit::Millimetre)),
        ("#42", length(2.0, Unit::Missing)),
        ("$", length(2.0, Unit::Missing)),
    ] {
        let item = "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))";
        let units = |units: &str| {
            format!("( GLOBAL_UNIT_ASSIGNED_CONTEXT(({units})) REPRESENTATION_CONTEXT('','') );\n")
        };
        let entities = attribute(100, "a", PART, item).replace(",#5);", &format!(",{context});"))
            + "#40="
            + &units("#4,#998")
            + "#41="
            + &units("#998,#1")
            + "#42="
            + &units("#4");
        let read = all(&file(INCH, &entities));
        let found: Vec<_> = read.attributes.into_iter().map(|a| Ok(a.value)).collect();
        let left = reasons(&read.left_out);
        let left = left.into_iter().map(|(_, reason)| Err(reason));
        let found: Vec<_> = found.into_iter().chain(left).collect();
        assert_eq!(found, [expected], "{context}");
    }
}

/// Of a context's units of a kind those with a stated size count, whichever record of a complex
/// conversion factor holds it: two that differ are none, one is the unit beside any without a
/// size. Without a size there is a unit only where the context names one.
#[test]
fn a_contexts_unit_is_the_one_with_a_stated_size() {
    let conversion = |at: u64, name: &str, mm: &str| {
        format!(
            "#{at}=( CONVERSION_BASED_UNIT('{name}',#{}) LENGTH_UNIT() NAMED_UNIT(*) );\n\
             #{}=( LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE({mm}),#1) );\n",
            at + 1,
            at + 1
        )
    };
    let sizeless = |at: u64, name: &str| {
        format!("#{at}=( CONTEXT_DEPENDENT_UNIT('{name}') LENGTH_UNIT() NAMED_UNIT(*) );\n")
    };
    let mut entities = conversion(40, "INCH", "25.4")
        + &conversion(42, "FOOT", "304.8")
        + &sizeless(44, "smoot")
        + &sizeless(45, "cubit");
    let cases = [
        ("#40,#42", 2.0, Unit::Missing),
        ("#40", 50.8, Unit::Millimetre),
        ("#44,#40", 50.8, Unit::Millimetre),
        ("#40,#44,#42", 2.0, Unit::Missing),
        ("#44,#44", 2.0, Unit::Named("smoot".into())),
        ("#44,#45", 2.0, Unit::Missing),
    ];
    for (k, (units, ..)) in (0..).zip(&cases) {
        let (at, context) = (100 + 10 * k, 80 + k);
        let item = "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))";
        entities.extend([
            format!("#{context}=( GLOBAL_UNIT_ASSIGNED_CONTEXT(({units})) REPRESENTATION_CONTEXT('','') );\n"),
            attribute(at, "a", PART, item).replace("),#5);", &format!("),#{context});")),
        ]);
    }
    let found: Vec<Value> = whole(&file(MM, &entities))
        .into_iter()
        .map(|a| a.value)
        .collect();
    let expected = cases.map(|(_, value, unit)| measure(Quantity::Length, value, unit));
    assert_eq!(found, expected);
}

/// Of a list that many aspects share, the entries that name nothing count as looked at too.
#[test]
fn a_shared_list_that_names_nothing_is_looked_through_in_time() {
    let list = vec!["$"; 1 << 20].join(",");
    let mut entities = format!("#53=SHAPE_REPRESENTATION('',({list}),#5);\n");
    entities.extend((1000..).step_by(10).take(SHARING).map(|at| {
        format!(
            "#{at}=SHAPE_ASPECT('','',#13,.T.);\n#{}=SHAPE_DEFINITION_REPRESENTATION(#{at},#53);\n{}",
            at + 1,
            attribute(at + 2, "a", at, &text("x"))
        )
    }));
    let read = in_time(&file(MM, &entities));
    let shared = |l: &&LeftOut| l.reason == Reason::Shared;
    assert_eq!(read.left_out.iter().filter(shared).count(), SHARING);
}

/// The shape of a part or an occurrence that is a complex instance has what it is of in the
/// record of its supertype, for an attribute on it and for one on an aspect of it. A part that is
/// one has its number, which is no attribute when it is given again.
#[test]
fn a_complex_shape_is_of_its_part() {
    let shape = |id: u64, of: u64| {
        format!("#{id}=( PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#{of}) );\n")
    };
    let entities = shape(40, PART)
        + "#41=SHAPE_ASPECT('','',#40,.T.);\n\
           #42=NEXT_ASSEMBLY_USAGE_OCCURRENCE('','','',#12,#44,$);\n\
           #44=PRODUCT_DEFINITION('','',#11,$);\n"
        + &shape(43, 42)
        + "#46=( CHARACTERIZED_OBJECT('','') PRODUCT_DEFINITION('','',#11,$) );\n"
        + &alone(130, "part_number", 46, "BR-7")
        + &attribute(100, "a", 40, &text("x"))
        + &attribute(110, "a", 41, &text("x"))
        + &attribute(120, "a", 43, &text("x"));
    let on: Vec<On> = whole(&file(MM, &entities))
        .into_iter()
        .map(|a| a.on)
        .collect();
    let aspect = On::Shape {
        definition: Some(PART),
        aspect: 41,
        items: [].into(),
    };
    assert_eq!(on, [On::Part(PART), aspect, On::Occurrence(42)]);
}

/// A value without a unit of its own is in its context's unit of what it measures, whatever that
/// is: converted where the size is stated, under the unit's name where it is not. A context that
/// gives no such unit, or two, gives none.
#[test]
fn a_context_gives_the_unit_of_every_quantity() {
    let units = "#40=( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) );\n\
         #41=( CONVERSION_BASED_UNIT('minute',#42) NAMED_UNIT(*) TIME_UNIT() );\n\
         #42=TIME_MEASURE_WITH_UNIT(TIME_MEASURE(60.),#43);\n\
         #43=( NAMED_UNIT(*) SI_UNIT($,.SECOND.) TIME_UNIT() );\n\
         #44=AREA_UNIT((#45));\n#45=DERIVED_UNIT_ELEMENT(#48,2.);\n\
         #46=DERIVED_UNIT((#47));\n#47=DERIVED_UNIT_ELEMENT(#48,3.);\n\
         #48=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) );\n\
         #49=SI_FORCE_UNIT((#40),*,$,.NEWTON.);\n\
         #50=( CONTEXT_DEPENDENT_UNIT('percent') NAMED_UNIT(#59) RATIO_UNIT() );\n\
         #51=( NAMED_UNIT(*) SI_UNIT($,.KELVIN.) THERMODYNAMIC_TEMPERATURE_UNIT() );\n\
         #52=( NAMED_UNIT(*) SI_UNIT($,.DEGREE_CELSIUS.) THERMODYNAMIC_TEMPERATURE_UNIT() );\n\
         #53=( CONTEXT_DEPENDENT_UNIT('HRC') NAMED_UNIT(#59) );\n\
         #54=PRESSURE_UNIT((#45));\n#55=PRESSURE_UNIT((#47));\n\
         #59=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n\
         #60=( GLOBAL_UNIT_ASSIGNED_CONTEXT((#40,#41,#44,#46,#49,#50,#51,#52,#53,#54,#55)) REPRESENTATION_CONTEXT('','') );\n\
         #61=GLOBAL_UNIT_ASSIGNED_CONTEXT('','',(#40,#51));\n";
    let other = |name: &str| Quantity::Other(name.into());
    let named = |name: &str| Unit::Named(name.into());
    let cases = [
        (60, "MASS_MEASURE(2.)", Quantity::Mass, 2000.0, Unit::Gram),
        (60, "TIME_MEASURE(2.)", Quantity::Time, 120.0, Unit::Second),
        (
            60,
            "AREA_MEASURE(2.)",
            Quantity::Area,
            200.0,
            Unit::SquareMillimetre,
        ),
        // A derived unit that is an area's or a volume's by its elements alone.
        (
            60,
            "VOLUME_MEASURE(2.)",
            Quantity::Volume,
            2000.0,
            Unit::CubicMillimetre,
        ),
        (
            60,
            "FORCE_MEASURE(2.)",
            other("FORCE_MEASURE"),
            2.0,
            named("newton"),
        ),
        (
            60,
            "POSITIVE_RATIO_MEASURE(2.)",
            Quantity::Ratio,
            2.0,
            named("percent"),
        ),
        // Degrees Celsius are no kelvins, and which of the two a temperature is in is not said.
        (
            60,
            "CELSIUS_TEMPERATURE_MEASURE(2.)",
            other("CELSIUS_TEMPERATURE_MEASURE"),
            2.0,
            named("degree celsius"),
        ),
        (
            60,
            "THERMODYNAMIC_TEMPERATURE_MEASURE(2.)",
            other("THERMODYNAMIC_TEMPERATURE_MEASURE"),
            2.0,
            Unit::Missing,
        ),
        (
            60,
            "CONTEXT_DEPENDENT_MEASURE(2.)",
            other("CONTEXT_DEPENDENT_MEASURE"),
            2.0,
            named("HRC"),
        ),
        (
            60,
            "PRESSURE_MEASURE(2.)",
            other("PRESSURE_MEASURE"),
            2.0,
            Unit::Missing,
        ),
        (
            60,
            "LENGTH_MEASURE(2.)",
            Quantity::Length,
            2.0,
            Unit::Missing,
        ),
        // A context that is a simple instance.
        (61, "MASS_MEASURE(2.)", Quantity::Mass, 2000.0, Unit::Gram),
        (
            61,
            "THERMODYNAMIC_TEMPERATURE_MEASURE(2.)",
            other("THERMODYNAMIC_TEMPERATURE_MEASURE"),
            2.0,
            named("kelvin"),
        ),
        (
            61,
            "CELSIUS_TEMPERATURE_MEASURE(2.)",
            other("CELSIUS_TEMPERATURE_MEASURE"),
            2.0,
            Unit::Missing,
        ),
    ];
    let mut entities = units.to_owned();
    entities.extend((0..).zip(&cases).map(|(k, (context, value, ..))| {
        let item = format!("VALUE_REPRESENTATION_ITEM('',{value})");
        attribute(100 + 10 * k, "a", PART, &item).replace("),#5);", &format!("),#{context});"))
    }));
    let found: Vec<Value> = whole(&file(MM, &entities))
        .into_iter()
        .map(|a| a.value)
        .collect();
    let expected = cases.map(|(_, _, quantity, value, unit)| measure(quantity, value, unit));
    assert_eq!(found, expected);
}

/// Aspects that share a long list of solids are followed as far as the file is long, by the
/// material reader and by this one alike: a material is given by one of them, not by both and not
/// by none.
#[test]
fn a_material_is_given_by_one_reader_however_many_share_its_solids() {
    let solids: Vec<String> = (10_000..12_000).map(|id: u64| format!("#{id}")).collect();
    let mut entities = format!("#53=SHAPE_REPRESENTATION('',({}),#5);\n", solids.join(","));
    entities.extend(
        solids
            .iter()
            .map(|id| format!("{id}=MANIFOLD_SOLID_BREP('',#21);\n")),
    );
    // Each with a solid of its own as well.
    entities.extend((20_000..).step_by(20).take(200).map(|at| {
        format!(
            "#{}=SHAPE_ASPECT('','',#13,.T.);\n#{}=PROPERTY_DEFINITION('','',#{});\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#53);\n\
             #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{});\n\
             #{}=SHAPE_REPRESENTATION('',(#{}),#5);\n#{}=MANIFOLD_SOLID_BREP('',#21);\n{}",
            at + 6,
            at + 7,
            at + 6,
            at + 8,
            at + 7,
            at + 9,
            at + 7,
            at + 10,
            at + 10,
            at + 11,
            at + 11,
            attribute(at, "material property", at + 6, &text("steel"))
        )
    }));
    let ex = file(MM, &entities);
    let materials = scx_step::material::read(&ex).len();
    let read = all(&ex);
    let listed = |reason| read.left_out.iter().filter(|l| l.reason == reason).count();
    assert!((1..200).contains(&materials), "{materials}");
    assert_eq!(listed(Reason::Material), materials);
    assert_eq!(
        read.attributes.len() + listed(Reason::Shared),
        200 - materials
    );
}

/// A complex instance has a number, a yes or no and the name of a derived SI unit in the record
/// of the type that declares it: they read as from the simple instances.
#[test]
fn a_complex_value_or_unit_reads_as_the_simple_one() {
    let number = "EXPRESSION() GENERIC_EXPRESSION() GENERIC_LITERAL()";
    let simple = "NUMERIC_EXPRESSION() REPRESENTATION_ITEM('') SIMPLE_NUMERIC_EXPRESSION()";
    let units = "#40=DERIVED_UNIT_ELEMENT(#1,1.);\n\
         #41=( DERIVED_UNIT((#40)) FORCE_UNIT() NAMED_UNIT(*) SI_FORCE_UNIT() SI_UNIT(.KILO.,.NEWTON.) );\n\
         #42=SI_FORCE_UNIT((#40),*,.KILO.,.NEWTON.);\n";
    let force = |unit: u64| format!("MEASURE_REPRESENTATION_ITEM('',FORCE_MEASURE(2.),#{unit})");
    let kilonewtons = measure(
        Quantity::Other("FORCE_MEASURE".into()),
        2.0,
        Unit::Named("kilonewton".into()),
    );
    let cases = [
        (
            format!(
                "( {number} INTEGER_REPRESENTATION_ITEM() INT_LITERAL() LITERAL_NUMBER(3.) {simple} )"
            ),
            Value::Integer(3),
        ),
        (
            format!(
                "( {number} LITERAL_NUMBER(2.5) {simple} REAL_LITERAL() REAL_REPRESENTATION_ITEM() )"
            ),
            Value::Real(2.5),
        ),
        (
            "( BOOLEAN_LITERAL(.T.) BOOLEAN_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') )".into(),
            Value::Boolean(true),
        ),
        (
            "( LOGICAL_LITERAL(.F.) LOGICAL_REPRESENTATION_ITEM() REPRESENTATION_ITEM('') )".into(),
            Value::Boolean(false),
        ),
        (force(41), kilonewtons.clone()),
        (force(42), kilonewtons),
    ];
    let mut entities = units.to_owned();
    let attributes = (0..).zip(&cases);
    entities.extend(attributes.map(|(k, (item, _))| attribute(100 + 10 * k, "a", PART, item)));
    let found: Vec<Value> = whole(&file(MM, &entities))
        .into_iter()
        .map(|a| a.value)
        .collect();
    assert_eq!(found, cases.map(|(_, value)| value));
}

/// An edge, a vertex, a solid and an oriented use are told by any record of a complex instance,
/// also where the first in the alphabet is not theirs.
#[test]
fn a_complex_item_is_of_its_kind() {
    let topology = "REPRESENTATION_ITEM('') TOPOLOGICAL_REPRESENTATION_ITEM()";
    let entities = format!(
        "#40=SHAPE_ASPECT('','',#13,.T.);\n\
         #41=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#40,#99,(#50,#51,#52,#53,#54,#55));\n\
         #50=( EDGE(#33,#33) EDGE_CURVE($,.T.) GEOMETRIC_REPRESENTATION_ITEM() {topology} );\n\
         #51=( GEOMETRIC_REPRESENTATION_ITEM() {topology} VERTEX() VERTEX_POINT($) );\n\
         #52=( BREP_WITH_VOIDS(()) GEOMETRIC_REPRESENTATION_ITEM() MANIFOLD_SOLID_BREP(#21) REPRESENTATION_ITEM('') SOLID_MODEL() );\n\
         #53=( EDGE(*,*) ORIENTED_EDGE(#32,.T.) {topology} );\n\
         #54=( FACE(*) ORIENTED_FACE(#30,.F.) {topology} );\n\
         #55=( CLOSED_SHELL() CONNECTED_FACE_SET(*) ORIENTED_CLOSED_SHELL(#21,.F.) {topology} );\n\
         #42=SHAPE_ASPECT('','',#13,.T.);\n\
         #43=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#42,#99,(#56));\n\
         #56=ORIENTED_CLOSED_SHELL('',*,#21,.F.);\n"
    ) + &attribute(100, "a", 40, &text("x"))
        + &attribute(110, "a", 42, &text("x"));
    let items: Vec<Vec<Item>> = whole(&file(MM, &entities))
        .iter()
        .map(|a| match &a.on {
            On::Shape { items, .. } => items.to_vec(),
            on => panic!("{on:?}"),
        })
        .collect();
    let expected = [
        vec![
            Item::Edge(50),
            Item::Vertex(51),
            Item::Body(52),
            Item::Edge(32),
            Item::Face(30),
            Item::Body(21),
        ],
        vec![Item::Body(21)],
    ];
    assert_eq!(items, expected);
}

/// A unit is named by its label also where it is a simple instance, which has it after the
/// dimensions, and by its elements where it is a derived one of a kind of its own.
#[test]
fn a_simple_unit_is_named_by_its_label_or_its_elements() {
    let item = |unit: u64| format!("MEASURE_REPRESENTATION_ITEM('',NUMERIC_MEASURE(1.),#{unit})");
    let entities = "#40=CONTEXT_DEPENDENT_UNIT(#43,'HRC');\n\
         #41=CONVERSION_BASED_UNIT(#43,'dozen',#42);\n\
         #42=RATIO_MEASURE_WITH_UNIT(RATIO_MEASURE(12.),#44);\n\
         #43=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n#44=RATIO_UNIT(#43);\n\
         #45=VELOCITY_UNIT((#46,#47));\n#46=DERIVED_UNIT_ELEMENT(#48,1.);\n\
         #47=DERIVED_UNIT_ELEMENT(#49,-1.);\n#48=SI_UNIT(*,.MILLI.,.METRE.);\n\
         #49=SI_UNIT(*,$,.SECOND.);\n"
        .to_owned()
        + &attribute(100, "a", PART, &item(40))
        + &attribute(110, "a", PART, &item(41))
        + &attribute(120, "a", PART, &item(45));
    let found: Vec<Value> = whole(&file(MM, &entities))
        .into_iter()
        .map(|a| a.value)
        .collect();
    let named = |name: &str| measure(Quantity::Number, 1.0, Unit::Named(name.into()));
    assert_eq!(
        found,
        [named("HRC"), named("dozen"), named("millimetre second^-1")]
    );
}

/// A named unit that many derived units share, with a label of a mebibyte of spaces or a list as
/// long after its name, is not looked through for each of them. Nor is a part's number that is
/// given again.
#[test]
fn a_unit_that_derived_units_share_is_looked_through_in_time() {
    let spaces = " ".repeat(1 << 20);
    let units = [
        format!("( CONTEXT_DEPENDENT_UNIT('{spaces}') NAMED_UNIT(*) )"),
        format!("SI_UNIT(*,$,$,{})", vec!["$"; 1 << 20].join(",")),
    ];
    let many = || (1000..).step_by(10).take(SHARING);
    for unit in units {
        let mut entities = format!("#40={unit};\n#41=DERIVED_UNIT_ELEMENT(#40,2.);\n");
        // Each on a part of its own, so that all are read.
        entities.extend(many().map(|at| {
            let item = format!(
                "MEASURE_REPRESENTATION_ITEM('',NUMERIC_MEASURE(1.),#{})",
                at + 6
            );
            attribute(at, "a", at + 7, &item)
                + &format!(
                    "#{}=DERIVED_UNIT((#41));\n#{}=PRODUCT_DEFINITION('','',#11,$);\n",
                    at + 6,
                    at + 7
                )
        }));
        let read = in_time(&file(MM, &entities));
        let unnamed = measure(Quantity::Number, 1.0, Unit::Named("?^2".into()));
        assert_eq!(read.attributes.len(), SHARING);
        assert!(read.attributes.iter().all(|a| a.value == unnamed));
    }

    let number = "x".repeat(1 << 22);
    let mut entities = format!(
        "#40=PRODUCT('{number}','','',());\n#41=PRODUCT_DEFINITION_FORMATION('','',#40);\n\
         #42=PRODUCT_DEFINITION('','',#41,$);\n#43=REPRESENTATION('',(#44),#5);\n#44={};\n",
        text(&number)
    );
    entities.extend(many().map(|at| {
        format!(
            "#{at}=PROPERTY_DEFINITION('part_number','',#42);\n\
             #{}=PROPERTY_DEFINITION_REPRESENTATION(#{at},#43);\n",
            at + 1
        )
    }));
    let read = in_time(&file(MM, &entities));
    let reason = Reason::TooLong { bytes: 1 << 22 };
    assert_eq!(read.left_out.len(), SHARING);
    assert!(read.left_out.iter().all(|l| l.reason == reason));
}

/// A material on a part's shape, or on an aspect whose shape is given, is read where those are
/// complex instances too, and is no attribute there.
#[test]
fn a_material_on_a_complex_shape_is_given_by_its_reader() {
    let entities = "#40=( PRODUCT_DEFINITION_SHAPE() PROPERTY_DEFINITION('','',#12) );\n\
         #41=SHAPE_ASPECT('','',#40,.T.);\n#42=PROPERTY_DEFINITION('','',#41);\n\
         #43=( PROPERTY_DEFINITION_REPRESENTATION(#42,#44) SHAPE_DEFINITION_REPRESENTATION() );\n\
         #44=SHAPE_REPRESENTATION('',(#20),#5);\n"
        .to_owned()
        + &attribute(100, "material property", 40, &text("steel"))
        + &attribute(110, "material property", 41, &text("brass"));
    let ex = file(MM, &entities);
    let found: Vec<(Target, Option<String>)> = scx_step::material::read(&ex)
        .into_iter()
        .map(|m| (m.target, m.name))
        .collect();
    let solid = Target::Items {
        definition: Some(PART),
        items: vec![20],
    };
    assert_eq!(
        found,
        [
            (Target::Definition(PART), Some("steel".to_owned())),
            (solid, Some("brass".to_owned())),
        ]
    );
    let read = all(&ex);
    assert_eq!(read.attributes, []);
    let given = [105, 115].map(|id| (id, Reason::Material));
    assert_eq!(reasons(&read.left_out), given);
}

/// What a drawing or a requirement links to an aspect is not geometry of it, though a complex
/// instance of such a link has the record of a usage that names items. An aspect made of others
/// still has theirs then.
#[test]
fn a_link_to_a_drawing_names_no_items() {
    let usage = |at: u64, own: &str, item: u64| {
        format!("#{at}=( {own} ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#40,#99,#{item}) );\n")
    };
    let entities = "#40=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #41=SHAPE_ASPECT('','',#13,.T.);\n#42=SHAPE_ASPECT_RELATIONSHIP('','',#40,#41);\n\
         #43=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#41,#99,#30);\n\
         #50=DRAUGHTING_CALLOUT('',());\n"
        .to_owned()
        + &usage(44, "DRAUGHTING_MODEL_ITEM_ASSOCIATION()", 50)
        + &usage(45, "PMI_REQUIREMENT_ITEM_ASSOCIATION(#46)", 50)
        + &attribute(100, "a", 40, &text("x"));
    let read = whole(&file(MM, &entities));
    let on = On::Shape {
        definition: Some(PART),
        aspect: 40,
        items: [Item::Face(30)].into(),
    };
    assert_eq!(read[0].on, on);
}

/// A unit that is a simple instance has the dimensions of every named unit before its own
/// attributes, and no type that says what it measures. It reads as the complex one all the same
/// ([`read_in_unit`]).
#[test]
fn a_simple_unit_reads_as_the_complex_one() {
    let shared = "#40=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n\
         #41=SI_UNIT(*,.MILLI.,.METRE.);\n\
         #42=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#41);\n\
         #43=SI_UNIT(*,$,.SECOND.);\n#44=TIME_MEASURE_WITH_UNIT(TIME_MEASURE(60.),#43);\n\
         #45=SI_UNIT(*,$,.NEWTON.);\n#46=FORCE_MEASURE_WITH_UNIT(FORCE_MEASURE(4.448),#45);\n\
         #47=DERIVED_UNIT_ELEMENT(#41,2.);\n";
    let other = |name: &str| Quantity::Other(name.into());
    let named = |name: &str| Unit::Named(name.into());
    // The simple form, the complex one, a measure in it and what it is of 2.
    let cases = [
        (
            "SI_UNIT(*,.CENTI.,.METRE.)",
            "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.CENTI.,.METRE.) )",
            "LENGTH_MEASURE",
            measure(Quantity::Length, 20.0, Unit::Millimetre),
        ),
        (
            "SI_UNIT(*,$,.RADIAN.)",
            "( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )",
            "PLANE_ANGLE_MEASURE",
            measure(Quantity::Angle, 2.0, Unit::Radian),
        ),
        (
            "SI_UNIT(*,.KILO.,.GRAM.)",
            "( MASS_UNIT() NAMED_UNIT(*) SI_UNIT(.KILO.,.GRAM.) )",
            "MASS_MEASURE",
            measure(Quantity::Mass, 2000.0, Unit::Gram),
        ),
        (
            "CONVERSION_BASED_UNIT(#40,'INCH',#42)",
            "( CONVERSION_BASED_UNIT('INCH',#42) LENGTH_UNIT() NAMED_UNIT(#40) )",
            "LENGTH_MEASURE",
            measure(Quantity::Length, 50.8, Unit::Millimetre),
        ),
        (
            "CONVERSION_BASED_UNIT(#40,'MINUTE',#44)",
            "( CONVERSION_BASED_UNIT('MINUTE',#44) NAMED_UNIT(#40) TIME_UNIT() )",
            "TIME_MEASURE",
            measure(Quantity::Time, 120.0, Unit::Second),
        ),
        (
            "DERIVED_UNIT((#47))",
            "AREA_UNIT((#47))",
            "AREA_MEASURE",
            measure(Quantity::Area, 2.0, Unit::SquareMillimetre),
        ),
        (
            "SI_UNIT(*,$,.DEGREE_CELSIUS.)",
            "( NAMED_UNIT(*) SI_UNIT($,.DEGREE_CELSIUS.) THERMODYNAMIC_TEMPERATURE_UNIT() )",
            "CELSIUS_TEMPERATURE_MEASURE",
            measure(
                other("CELSIUS_TEMPERATURE_MEASURE"),
                2.0,
                named("degree celsius"),
            ),
        ),
        (
            "SI_UNIT(*,$,.DEGREE_CELSIUS.)",
            "( NAMED_UNIT(*) SI_UNIT($,.DEGREE_CELSIUS.) THERMODYNAMIC_TEMPERATURE_UNIT() )",
            "THERMODYNAMIC_TEMPERATURE_MEASURE",
            measure(
                other("THERMODYNAMIC_TEMPERATURE_MEASURE"),
                2.0,
                named("degree celsius"),
            ),
        ),
        (
            "SI_UNIT(*,.MEGA.,.PASCAL.)",
            "( NAMED_UNIT(*) PRESSURE_UNIT() SI_UNIT(.MEGA.,.PASCAL.) )",
            "PRESSURE_MEASURE",
            measure(other("PRESSURE_MEASURE"), 2.0, named("megapascal")),
        ),
        // No size of its own that a quantity here is converted by.
        (
            "CONVERSION_BASED_UNIT(#40,'lbf',#46)",
            "( CONVERSION_BASED_UNIT('lbf',#46) FORCE_UNIT() NAMED_UNIT(#40) )",
            "FORCE_MEASURE",
            measure(other("FORCE_MEASURE"), 2.0, named("lbf")),
        ),
        // A prefix that STEP does not define: no size, but still a length.
        (
            "SI_UNIT(*,.KILOO.,.METRE.)",
            "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.KILOO.,.METRE.) )",
            "LENGTH_MEASURE",
            measure(Quantity::Length, 2.0, named("kiloometre")),
        ),
        (
            "CONTEXT_DEPENDENT_UNIT(#40,'HRC')",
            "( CONTEXT_DEPENDENT_UNIT('HRC') NAMED_UNIT(#40) )",
            "CONTEXT_DEPENDENT_MEASURE",
            measure(other("CONTEXT_DEPENDENT_MEASURE"), 2.0, named("HRC")),
        ),
    ];
    for (simple, complex, kind, expected) in cases {
        for unit in [simple, complex] {
            read_in_unit(shared, unit, kind, &expected);
        }
    }
}

/// Reads 2 of measure type `kind` in `unit`, after the entities `shared` (up to #49), as `expected`:
/// in the unit as its own and as its context's. As a number without a type it has the quantity of
/// the unit, where that is one here.
#[track_caller]
fn read_in_unit(shared: &str, unit: &str, kind: &str, expected: &Value) {
    let own = format!("MEASURE_REPRESENTATION_ITEM('',{kind}(2.),#50)");
    let inherited = format!("VALUE_REPRESENTATION_ITEM('',{kind}(2.))");
    let untyped = "MEASURE_REPRESENTATION_ITEM('',2.,#50)";
    let entities = format!(
        "{shared}#50={unit};\n\
         #51=( GLOBAL_UNIT_ASSIGNED_CONTEXT((#50)) REPRESENTATION_CONTEXT('','') );\n"
    ) + &attribute(100, "a", PART, &own)
        + &attribute(110, "a", PART, &inherited).replace("),#5);", "),#51);")
        + &attribute(120, "a", PART, untyped);
    let mut without = expected.clone();
    if let Value::Measure(m) = &mut without
        && matches!(m.quantity, Quantity::Other(_))
    {
        m.quantity = Quantity::Number;
    }
    let read = whole(&file(MM, &entities));
    let found: Vec<&Value> = read.iter().map(|a| &a.value).collect();
    assert_eq!(found, [expected, expected, &without], "{shared}{unit}");
}

/// A derived unit of lengths is of an area or a volume by its exponents, also where the size of the
/// lengths is not stated. The value stays as written, in the unit's name.
#[test]
fn a_derived_unit_without_a_size_keeps_its_kind() {
    // A prefix that STEP does not define, simple, complex and in a conversion, and a unit known by
    // its name alone.
    let lengths = [
        ("SI_UNIT(*,.KILOO.,.METRE.)", "kiloometre"),
        (
            "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.KILOO.,.METRE.) )",
            "kiloometre",
        ),
        ("CONVERSION_BASED_UNIT(#40,'LEAGUE',#42)", "LEAGUE"),
        (
            "( CONTEXT_DEPENDENT_UNIT('block') LENGTH_UNIT() NAMED_UNIT(#40) )",
            "block",
        ),
    ];
    for (length, name) in lengths {
        for (exponent, kind, quantity) in
            [(2, "AREA", Quantity::Area), (3, "VOLUME", Quantity::Volume)]
        {
            let shared = format!(
                "#40=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n#41=SI_UNIT(*,.KILOO.,.METRE.);\n\
                 #42=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(4.8),#41);\n#43={length};\n\
                 #44=DERIVED_UNIT_ELEMENT(#43,{exponent}.);\n"
            );
            let named = Unit::Named(format!("{name}^{exponent}").as_str().into());
            let expected = measure(quantity, 2.0, named);
            for unit in [
                "DERIVED_UNIT((#44))".to_owned(),
                format!("{kind}_UNIT((#44))"),
                format!("( {kind}_UNIT() DERIVED_UNIT((#44)) )"),
            ] {
                read_in_unit(&shared, &unit, &format!("{kind}_MEASURE"), &expected);
            }
        }
    }

    // A length to the power 1, one per second and an angle squared are neither.
    let shared = "#41=SI_UNIT(*,.KILOO.,.METRE.);\n#42=SI_UNIT(*,$,.SECOND.);\n#43=SI_UNIT(*,.KILOO.,.RADIAN.);\n\
         #44=DERIVED_UNIT_ELEMENT(#41,1.);\n#45=DERIVED_UNIT_ELEMENT(#41,3.);\n\
         #46=DERIVED_UNIT_ELEMENT(#42,-1.);\n#47=DERIVED_UNIT_ELEMENT(#43,2.);\n";
    for list in ["#44", "#45,#46", "#47"] {
        let entities = format!("{shared}#50=DERIVED_UNIT(({list}));\n")
            + &attribute(100, "a", PART, "MEASURE_REPRESENTATION_ITEM('',2.,#50)");
        let read = whole(&file(MM, &entities));
        let Value::Measure(m) = &read[0].value else {
            panic!("{read:?}")
        };
        assert_eq!((&m.quantity, m.value), (&Quantity::Number, 2.0), "{list}");
    }
}

/// A derived unit is named by all of its elements, also with exponents that are no whole numbers,
/// or more or larger ones than a size is worked out from. Its value stays as written.
#[test]
fn a_derived_unit_is_named_with_any_exponent() {
    let element = |unit: u64, exponent: &str| format!("DERIVED_UNIT_ELEMENT(#{unit},{exponent})");
    let (metre, second) = (40, 41);
    // The elements, and the name of the unit.
    let cases: [(Vec<String>, &str); 8] = [
        (vec![element(second, "0.5")], "second^0.5"),
        (vec![element(second, "-0.5")], "second^-0.5"),
        (
            vec![element(metre, "1."), element(second, "-1.5")],
            "metre second^-1.5",
        ),
        (vec![element(metre, "2.")], "metre^2"),
        (vec![element(metre, "2")], "metre^2"),
        // Lengths, but no square of one that has a size here.
        (
            vec![element(metre, "0.5"), element(metre, "1.5")],
            "metre^0.5 metre^1.5",
        ),
        (vec![element(metre, "12.")], "metre^12"),
        (
            vec![element(second, "1."); 9],
            "second second second second second second second second second",
        ),
    ];
    for (elements, name) in cases {
        let ids = (60..).take(elements.len());
        let list: Vec<String> = ids.clone().map(|id| format!("#{id}")).collect();
        let list = list.join(",");
        let elements: Vec<String> = ids
            .zip(&elements)
            .map(|(id, element)| format!("#{id}={element};\n"))
            .collect();
        let shared = "#40=SI_UNIT(*,$,.METRE.);\n#41=SI_UNIT(*,$,.SECOND.);\n".to_owned()
            + &elements.concat();
        for unit in [
            format!("DERIVED_UNIT(({list}))"),
            format!("( DERIVED_UNIT(({list})) VELOCITY_UNIT() )"),
        ] {
            let entities = format!("{shared}#50={unit};\n")
                + &attribute(
                    100,
                    "a",
                    PART,
                    "MEASURE_REPRESENTATION_ITEM('',NUMERIC_MEASURE(2.),#50)",
                );
            let read = whole(&file(MM, &entities));
            assert_eq!(
                read[0].value,
                measure(Quantity::Number, 2.0, Unit::Named(name.into())),
                "{unit}"
            );
        }
    }
}

/// A value whose unit cannot be read is left out with the entity that is the reason, not given
/// without its unit.
#[test]
fn a_unit_that_cannot_be_read_leaves_its_value_out() {
    let unread = |entity| Reason::Unread { entity };
    let missing = |entity| Reason::Dangling { entity };
    // The unit, after an element of a metre (#42) and one that is changed (#43).
    let cases = [
        (
            "DERIVED_UNIT((#42,#43))",
            "DERIVED_UNIT_ELEMENT(#41,$)",
            unread(43),
        ),
        (
            "DERIVED_UNIT((#42,#43))",
            "DERIVED_UNIT_ELEMENT(#41,'half')",
            unread(43),
        ),
        (
            "DERIVED_UNIT((#42,#43))",
            "DERIVED_UNIT_ELEMENT(#41)",
            unread(43),
        ),
        (
            "DERIVED_UNIT((#42,#43))",
            "DERIVED_UNIT_ELEMENT($,1.)",
            unread(43),
        ),
        (
            "DERIVED_UNIT((#42,#43))",
            "DERIVED_UNIT_ELEMENT(#999,1.)",
            missing(999),
        ),
        (
            "DERIVED_UNIT((#42,#43))",
            "SI_UNIT(*,$,.SECOND.)",
            unread(43),
        ),
        (
            "DERIVED_UNIT((#42,#998))",
            "SI_UNIT(*,$,.SECOND.)",
            missing(998),
        ),
        ("DERIVED_UNIT((#42,$))", "SI_UNIT(*,$,.SECOND.)", unread(50)),
        ("DERIVED_UNIT(())", "SI_UNIT(*,$,.SECOND.)", unread(50)),
        ("DERIVED_UNIT($)", "SI_UNIT(*,$,.SECOND.)", unread(50)),
        (
            "VELOCITY_UNIT((#42,#43))",
            "DERIVED_UNIT_ELEMENT(#41,$)",
            unread(43),
        ),
    ];
    let item = |unit: &str| format!("MEASURE_REPRESENTATION_ITEM('',NUMERIC_MEASURE(2.),{unit})");
    let units = "#40=SI_UNIT(*,$,.METRE.);\n#41=SI_UNIT(*,$,.SECOND.);\n\
                 #42=DERIVED_UNIT_ELEMENT(#40,1.);\n";
    for (unit, element, reason) in cases {
        let entities = format!("{units}#43={element};\n#50={unit};\n")
            + &attribute(100, "a", PART, &item("#50"));
        let read = all(&file(MM, &entities));
        assert_eq!(read.attributes, [], "{unit} {element}");
        assert_eq!(reasons(&read.left_out), [(105, reason)], "{unit} {element}");
    }

    // The unit itself is not in the file, or is no entity.
    for (unit, reason) in [("#999", missing(999)), ("'mm'", unread(103))] {
        let read = all(&file(MM, &attribute(100, "a", PART, &item(unit))));
        assert_eq!(read.attributes, [], "{unit}");
        assert_eq!(reasons(&read.left_out), [(105, reason)], "{unit}");
    }
}

/// The factor of a conversion may be a measure item too: a simple one has its name before the value
/// and the unit, a complex one has both in its `MEASURE_WITH_UNIT`.
#[test]
fn a_conversion_factor_may_be_a_measure_item() {
    let shared = "#40=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n#41=SI_UNIT(*,.MILLI.,.METRE.);\n\
         #42=SI_UNIT(*,$,.RADIAN.);\n#43=SI_UNIT(*,.KILO.,.GRAM.);\n#44=SI_UNIT(*,$,.SECOND.);\n\
         #45=SI_UNIT(*,$,.NEWTON.);\n";
    let force = Quantity::Other("FORCE_MEASURE".into());
    // What is measured, the unit's name, its factor, the unit of that, and what 2 of it are.
    let cases = [
        (
            "LENGTH",
            "INCH",
            "25.4",
            "#41",
            measure(Quantity::Length, 50.8, Unit::Millimetre),
        ),
        (
            "PLANE_ANGLE",
            "HALF",
            "0.5",
            "#42",
            measure(Quantity::Angle, 1.0, Unit::Radian),
        ),
        (
            "MASS",
            "STONE",
            "6.5",
            "#43",
            measure(Quantity::Mass, 13_000.0, Unit::Gram),
        ),
        (
            "TIME",
            "MINUTE",
            "60.",
            "#44",
            measure(Quantity::Time, 120.0, Unit::Second),
        ),
        (
            "FORCE",
            "lbf",
            "4.448",
            "#45",
            measure(force, 2.0, Unit::Named("lbf".into())),
        ),
    ];
    for (kind, name, factor, of, expected) in cases {
        let value = format!("{kind}_MEASURE({factor}),{of}");
        for factor in [
            format!("{kind}_MEASURE_WITH_UNIT({value})"),
            format!("MEASURE_REPRESENTATION_ITEM('',{value})"),
            format!(
                "( {kind}_MEASURE_WITH_UNIT() MEASURE_REPRESENTATION_ITEM() \
                 MEASURE_WITH_UNIT({value}) REPRESENTATION_ITEM('') )"
            ),
        ] {
            let shared = format!("{shared}#46={factor};\n");
            for unit in [
                format!("CONVERSION_BASED_UNIT(#40,'{name}',#46)"),
                format!("( CONVERSION_BASED_UNIT('{name}',#46) {kind}_UNIT() NAMED_UNIT(#40) )"),
            ] {
                read_in_unit(&shared, &unit, &format!("{kind}_MEASURE"), &expected);
            }
        }
    }
}

/// The dimensions a unit's test needs: of a length (#40), a force (#41), a temperature (#42) and
/// none (#43); a metre (#44), a second (#45), a kilogram (#46), a newton (#47) and a kelvin (#48).
const DIMENSIONS: &str = "#40=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
     #41=DIMENSIONAL_EXPONENTS(1.,1.,-2.,0.,0.,0.,0.);\n\
     #42=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,1.,0.,0.);\n\
     #43=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n\
     #44=SI_UNIT(*,$,.METRE.);\n#45=SI_UNIT(*,$,.SECOND.);\n#46=SI_UNIT(*,.KILO.,.GRAM.);\n\
     #47=SI_UNIT(*,$,.NEWTON.);\n#48=SI_UNIT(*,$,.KELVIN.);\n";

/// A named unit whose type does not say what it measures is known by its dimensional exponents, as
/// the value's own unit and as its context's.
#[test]
fn a_named_unit_is_known_by_its_dimensions() {
    let named = |name: &str| Unit::Named(name.into());
    let other = |name: &str| Quantity::Other(name.into());
    for (at, label, kind, quantity) in [
        (40, "smoot", "LENGTH_MEASURE", Quantity::Length),
        (40, "smoot", "POSITIVE_LENGTH_MEASURE", Quantity::Length),
        (41, "kip", "FORCE_MEASURE", other("FORCE_MEASURE")),
        (
            42,
            "degF",
            "THERMODYNAMIC_TEMPERATURE_MEASURE",
            other("THERMODYNAMIC_TEMPERATURE_MEASURE"),
        ),
    ] {
        for unit in [
            format!("CONTEXT_DEPENDENT_UNIT(#{at},'{label}')"),
            format!("( CONTEXT_DEPENDENT_UNIT('{label}') NAMED_UNIT(#{at}) )"),
            // A factor without a type says nothing.
            format!("CONVERSION_BASED_UNIT(#{at},'{label}',#50)"),
        ] {
            let expected = measure(quantity.clone(), 2.0, named(label));
            read_in_unit(DIMENSIONS, &unit, kind, &expected);
        }
    }
}

/// What a derived unit measures follows from all of its elements, also where its size is not
/// worked out: large, fractional and many exponents.
#[test]
fn a_derived_unit_is_known_by_its_dimensions() {
    let named = |name: &str| Unit::Named(name.into());
    let other = |name: &str| Quantity::Other(name.into());
    let many = ["#60"; 5].join(",") + "," + &["#61"; 4].join(",");
    let elements = "#49=SI_UNIT(*,.CENTI.,.METRE.);\n\
         #51=DERIVED_UNIT_ELEMENT(#44,12.);\n#52=DERIVED_UNIT_ELEMENT(#49,-10.);\n\
         #53=DERIVED_UNIT_ELEMENT(#44,0.1);\n#54=DERIVED_UNIT_ELEMENT(#44,2.9);\n\
         #55=DERIVED_UNIT_ELEMENT(#47,1.);\n#56=DERIVED_UNIT_ELEMENT(#44,-2.);\n\
         #57=DERIVED_UNIT_ELEMENT(#58,1.);\n#58=CONTEXT_DEPENDENT_UNIT(#40,'smoot');\n\
         #59=DERIVED_UNIT_ELEMENT(#45,-1.);\n#60=DERIVED_UNIT_ELEMENT(#44,2.);\n\
         #61=DERIVED_UNIT_ELEMENT(#44,-2.);\n";
    // The value of a unit of its own is #50 in `read_in_unit`, and #51 its context.
    let elements = elements.replace("#51", "#62");
    let long = ["metre^2"; 5].join(" ") + " " + &["metre^-2"; 4].join(" ");
    for (list, kind, quantity, name) in [
        (
            "#62,#52",
            "AREA_MEASURE",
            Quantity::Area,
            "metre^12 centimetre^-10",
        ),
        (
            "#53,#54",
            "VOLUME_MEASURE",
            Quantity::Volume,
            "metre^0.1 metre^2.9",
        ),
        (&many, "AREA_MEASURE", Quantity::Area, &long),
        (
            "#55,#56",
            "PRESSURE_MEASURE",
            other("PRESSURE_MEASURE"),
            "newton metre^-2",
        ),
        (
            "#57,#59",
            "VELOCITY_MEASURE",
            other("VELOCITY_MEASURE"),
            "smoot second^-1",
        ),
    ] {
        let shared = format!("{DIMENSIONS}{elements}");
        let expected = measure(quantity, 2.0, named(name));
        read_in_unit(&shared, &format!("DERIVED_UNIT(({list}))"), kind, &expected);
    }
}

/// A value without a unit of its own is without one only where its context has none for it. Where a
/// unit of the context cannot be read or assigned and might be the value's, it is listed.
#[test]
fn a_value_has_no_unit_only_where_its_context_has_none() {
    let units = format!(
        "{DIMENSIONS}#50=CONTEXT_DEPENDENT_UNIT(#43,'HRC');\n\
         #51=DERIVED_UNIT((#61,#62));\n#52=DERIVED_UNIT((#61,#63));\n\
         #53=DERIVED_UNIT((#61,#998));\n#54=DERIVED_UNIT((#64,#65));\n\
         #55=SI_UNIT(*,$,.CUBIT.);\n#56=CONTEXT_DEPENDENT_UNIT(#997,'x');\n\
         #57=CONTEXT_DEPENDENT_UNIT(*,'x');\n#58=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #59=CONTEXT_DEPENDENT_UNIT(#40,'smoot');\n#60=CONTEXT_DEPENDENT_UNIT(#40,'cubit');\n\
         #61=DERIVED_UNIT_ELEMENT(#46,1.);\n#62=DERIVED_UNIT_ELEMENT(#44,-3.);\n\
         #63=DERIVED_UNIT_ELEMENT(#44,'three');\n#64=DERIVED_UNIT_ELEMENT(#44,1.E300);\n\
         #65=DERIVED_UNIT_ELEMENT(#44,-1.E300);\n#66=DERIVED_UNIT_ELEMENT(#47,1.);\n\
         #67=DERIVED_UNIT_ELEMENT(#44,1.);\n#68=DERIVED_UNIT((#66,#67));\n\
         #69=DERIVED_UNIT((#67,#66));\n#70=SI_UNIT(*,$,.JOULE.);\n\
         #71=( CONTEXT_DEPENDENT_UNIT('degF') NAMED_UNIT(#42) THERMODYNAMIC_TEMPERATURE_UNIT() );\n\
         #72=DERIVED_UNIT((#73));\n#73=DERIVED_UNIT_ELEMENT(#44,2.);\n\
         #74=AREA_UNIT((#75));\n#75=DERIVED_UNIT_ELEMENT(#76,2.);\n#76=SI_UNIT(*,.CENTI.,.METRE.);\n"
    );
    let none = Ok(Unit::Missing);
    let unread = |entity| Err(Reason::Unread { entity });
    let missing = |entity| Err(Reason::Dangling { entity });
    let named = |name: &str| Ok(Unit::Named(name.into()));
    let cases = [
        // Of another quantity, each: a time, a hardness, a density, an area.
        ("#45,#50,#51,#72", "LENGTH", none.clone()),
        ("", "LENGTH", none.clone()),
        ("#44,#48", "RATIO", none.clone()),
        ("#44,#48", "CONTEXT_DEPENDENT", none.clone()),
        ("#44", "PLANE_ANGLE", none.clone()),
        ("#48", "CELSIUS_TEMPERATURE", none),
        // What cannot be read: an element, one that is not there, exponents past any sum, an SI
        // name, the dimensions, and what is no unit.
        ("#52", "LENGTH", unread(63)),
        ("#53", "LENGTH", missing(998)),
        ("#54", "LENGTH", unread(54)),
        ("#55", "LENGTH", unread(55)),
        ("#56", "LENGTH", missing(997)),
        ("#57", "LENGTH", unread(57)),
        ("#58", "LENGTH", unread(58)),
        ("#45,$", "LENGTH", unread(80)),
        // It matters to no value that has its unit.
        ("#52,#57,#44,$", "LENGTH", Ok(Unit::Millimetre)),
        // What can be read and not assigned: of no dimension, of one that no quantity has, a
        // temperature that may be in degrees Celsius.
        ("#50", "PLANE_ANGLE", unread(50)),
        ("#44,#50", "RATIO", unread(50)),
        ("#50", "CONTEXT_DEPENDENT", named("HRC")),
        ("#51", "RATIO", unread(51)),
        ("#51", "CONTEXT_DEPENDENT", unread(51)),
        ("#71", "CELSIUS_TEMPERATURE", unread(71)),
        // Two that differ, where one or both do not say what they are of.
        ("#59,#60", "LENGTH", unread(59)),
        ("#74,#72", "AREA", unread(72)),
        ("#59,#59", "LENGTH", named("smoot")),
        // A torque has the dimension of an energy and gives way to a unit of one.
        ("#68,#70", "ENERGY", named("joule")),
        ("#68", "ENERGY", named("newton metre")),
        ("#68,#69", "ENERGY", unread(68)),
    ];
    for (list, kind, expected) in cases {
        let item = format!("VALUE_REPRESENTATION_ITEM('',{kind}_MEASURE(2.))");
        let entities = format!(
            "{units}#80=( GLOBAL_UNIT_ASSIGNED_CONTEXT(({list})) REPRESENTATION_CONTEXT('','') );\n"
        ) + &attribute(100, "a", PART, &item).replace("),#5);", "),#80);");
        let read = all(&file(MM, &entities));
        let found: Vec<Result<Unit, Reason>> = read
            .attributes
            .iter()
            .map(|a| match &a.value {
                Value::Measure(m) => Ok(m.unit.clone()),
                value => panic!("{value:?}"),
            })
            .chain(read.left_out.iter().map(|l| Err(l.reason)))
            .collect();
        assert_eq!(found, [expected], "{kind} in ({list})");
    }
}

/// A derived unit of many elements that many contexts and values share is looked through once.
#[test]
fn a_unit_that_contexts_share_is_looked_through_in_time() {
    let list = vec!["#41"; 100_000].join(",");
    let mut entities = format!(
        "#40=DERIVED_UNIT(({list}));\n#41=DERIVED_UNIT_ELEMENT(#42,1.);\n#42=SI_UNIT(*,$,.METRE.);\n"
    );
    // Each on a part of its own, so that all are read.
    entities.extend((1000..).step_by(20).take(SHARING / 2).map(|at: u64| {
        let (part, context) = (at + 6, at + 7);
        let inherited = "VALUE_REPRESENTATION_ITEM('',LENGTH_MEASURE(2.))";
        format!(
            "#{part}=PRODUCT_DEFINITION('','',#11,$);\n\
             #{context}=( GLOBAL_UNIT_ASSIGNED_CONTEXT((#40)) REPRESENTATION_CONTEXT('','') );\n"
        ) + &attribute(at, "a", part, inherited).replace("),#5);", &format!("),#{context});"))
            + &attribute(at + 10, "b", part, "MEASURE_REPRESENTATION_ITEM('',2.,#40)")
    }));
    let read = in_time(&file(MM, &entities));
    assert_eq!(read.attributes, []);
    // More elements than a sum is taken of, and a name that is too long.
    let summed = |l: &&LeftOut| l.reason == Reason::Unread { entity: 40 };
    let named = |l: &&LeftOut| matches!(l.reason, Reason::TooLong { .. });
    assert_eq!(read.left_out.iter().filter(summed).count(), SHARING / 2);
    assert_eq!(read.left_out.iter().filter(named).count(), SHARING / 2);
}

/// An aspect that is related twice gives its items where it is named first.
#[test]
fn items_of_a_repeated_aspect_come_where_it_is_named_first() {
    let usage = |id: u64, aspect: u64, face: u64| {
        format!("#{id}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{aspect},#24,#{face});\n")
    };
    let face = |item: &Item| match item {
        Item::Face(id) => *id,
        item => panic!("{item:?}"),
    };
    // The aspects #42 (A) and #43 (B), and #41, which holds B and A.
    let shared = "#40=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #41=COMPOSITE_GROUP_SHAPE_ASPECT('','',#13,.T.);\n\
         #42=SHAPE_ASPECT('','',#13,.T.);\n#43=SHAPE_ASPECT('','',#13,.T.);\n\
         #44=ADVANCED_FACE('',(),$,.T.);\n#45=ADVANCED_FACE('',(),$,.T.);\n\
         #46=SHAPE_ASPECT_RELATIONSHIP('','',#41,#43);\n\
         #47=SHAPE_ASPECT_RELATIONSHIP('','',#41,#42);\n"
        .to_owned()
        + &usage(48, 42, 44)
        + &usage(49, 43, 45);
    for (related, faces) in [
        ([42, 43, 42], [44, 45]),
        ([43, 42, 43], [45, 44]),
        ([42, 41, 43], [44, 45]),
        ([41, 42, 43], [45, 44]),
        // Itself among them.
        ([40, 43, 42], [45, 44]),
    ] {
        let mut entities = shared.clone();
        entities.extend((50..).zip(related).map(|(id, aspect)| {
            format!("#{id}=SHAPE_ASPECT_RELATIONSHIP('','',#40,#{aspect});\n")
        }));
        entities += &attribute(100, "a", 40, "DESCRIPTIVE_REPRESENTATION_ITEM('','x')");
        let read = whole(&file(MM, &entities));
        let On::Shape { items, .. } = &read[0].on else {
            panic!("{:?}", read[0].on);
        };
        let found: Vec<u64> = items.iter().map(face).collect();
        assert_eq!(found, faces, "{related:?}");
    }
}

/// An entity that is no unit gives none: the value is listed, as its own unit and as one of the
/// elements of a derived unit. Units without a name, and those of a kind the file only names, stay.
#[test]
fn what_is_no_unit_is_not_read_as_one() {
    let read = |entity: &str, value: &str, unit: u64| {
        let item = format!("MEASURE_REPRESENTATION_ITEM('',{value},#{unit})");
        let entities = format!(
            "#40={entity};\n#41=DERIVED_UNIT((#42,#43));\n#42=DERIVED_UNIT_ELEMENT(#44,1.);\n\
             #43=DERIVED_UNIT_ELEMENT(#40,-1.);\n#44=SI_UNIT(*,$,.METRE.);\n\
             #45=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);\n"
        ) + &attribute(100, "a", PART, &item);
        all(&file(MM, &entities))
    };
    for entity in [
        "CARTESIAN_POINT('',(0.,0.,0.))",
        "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#44)",
        "( LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#44) )",
        "DERIVED_UNIT_ELEMENT(#44,1.)",
        "DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.)",
        "PRODUCT('SI_UNIT','mm','',())",
        "GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT('','',#44,#13,#44)",
    ] {
        for value in ["LENGTH_MEASURE(2.)", "FORCE_MEASURE(2.)", "2."] {
            for unit in [40, 41] {
                let read = read(entity, value, unit);
                assert_eq!(read.attributes, [], "{value} in #{unit}, {entity}");
                let expected = [(105, Reason::Unread { entity: 40 })];
                assert_eq!(
                    reasons(&read.left_out),
                    expected,
                    "{value} in #{unit}, {entity}"
                );
            }
        }
    }
    let named = |name: &str| Unit::Named(name.into());
    for (entity, own, element) in [
        ("RATIO_UNIT(#45)", Unit::Missing, "metre ?^-1"),
        (
            "( NAMED_UNIT(#45) RATIO_UNIT() )",
            Unit::Missing,
            "metre ?^-1",
        ),
        (
            "LUMINOUS_FLUX_UNIT(#45)",
            named("luminous flux unit"),
            "metre ?^-1",
        ),
        (
            "CONVERSION_BASED_UNIT_WITH_OFFSET(#45,'FAHRENHEIT',#44,1.)",
            named("conversion based unit with offset"),
            "metre ?^-1",
        ),
        ("CURRENCY(#45,'EUR')", named("currency"), "metre ?^-1"),
        (
            "( CONTEXT_DEPENDENT_UNIT('EUR') CURRENCY() NAMED_UNIT(#45) )",
            named("EUR"),
            "metre EUR^-1",
        ),
    ] {
        for (unit, expected) in [(40, own), (41, named(element))] {
            let read = read(entity, "NUMERIC_MEASURE(2.)", unit);
            assert_eq!(read.left_out, [], "#{unit}, {entity}");
            let expected = measure(Quantity::Number, 2.0, expected);
            assert_eq!(read.attributes[0].value, expected, "#{unit}, {entity}");
        }
    }
}

/// What a context's units say of a value does not go by the order they are listed in. A square
/// metre whose type does not say that it is an area's keeps two areas that differ from being
/// no unit at all, whether it comes before, between or after them and whether its size is known.
#[test]
fn the_order_of_a_contexts_units_does_not_matter() {
    // Square metres and square centimetres by their type, and by their elements alone a square
    // metre and the square of a length without a size.
    let units = format!(
        "{DIMENSIONS}#50=DERIVED_UNIT_ELEMENT(#44,2.);\n#51=AREA_UNIT((#50));\n\
         #52=SI_UNIT(*,.CENTI.,.METRE.);\n#53=DERIVED_UNIT_ELEMENT(#52,2.);\n\
         #54=AREA_UNIT((#53));\n#55=DERIVED_UNIT((#50));\n\
         #56=CONTEXT_DEPENDENT_UNIT(#40,'smoot');\n#57=DERIVED_UNIT_ELEMENT(#56,2.);\n\
         #58=DERIVED_UNIT((#57));\n"
    );
    let found = |list: &[u64]| {
        let list: Vec<String> = list.iter().map(|id| format!("#{id}")).collect();
        let entities = format!(
            "{units}#80=( GLOBAL_UNIT_ASSIGNED_CONTEXT(({})) REPRESENTATION_CONTEXT('','') );\n",
            list.join(",")
        ) + &attribute(
            100,
            "a",
            PART,
            "VALUE_REPRESENTATION_ITEM('',AREA_MEASURE(2.))",
        )
        .replace("),#5);", "),#80);");
        let read = all(&file(MM, &entities));
        match (&read.attributes[..], &read.left_out[..]) {
            ([a], []) => Ok(a.value.clone()),
            ([], [l]) => Err(l.reason),
            _ => panic!("{read:?}"),
        }
    };
    let area = |value, unit| Ok(measure(Quantity::Area, value, unit));
    let unread = |entity| Err(Reason::Unread { entity });
    for ([a, b, c], expected) in [
        ([51, 54, 55], unread(55)),
        ([51, 54, 58], unread(58)),
        ([51, 55, 58], area(2e6, Unit::SquareMillimetre)),
    ] {
        for list in [
            [a, b, c],
            [a, c, b],
            [b, a, c],
            [b, c, a],
            [c, a, b],
            [c, b, a],
        ] {
            assert_eq!(found(&list), expected, "{list:?}");
        }
    }
    assert_eq!(found(&[51, 54]), area(2.0, Unit::Missing));
}
