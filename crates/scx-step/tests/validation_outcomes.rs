// Written for solidcorex. Apache-2.0.
//! The outcomes of a comparison with a file's validation properties
//! ([`scx_step::validation::compare`]): every value a file states is said to match, to differ or
//! not to have been checked, with the cause, and what a file should state and does not is said
//! too. Expected values are closed forms, or follow from the numbers in the files written here.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_p21::Exchange;
use scx_step::pmi::counts::Count;
use scx_step::pmi::{self, counts, elements};
use scx_step::validation::{
    Answer, Finding, Found, Kind, Limits, Measured, On, Outcome, PartBodies, PartItem, Quantity,
    Report, Unchecked, Value, Why, check, compare, covered, needed, read, unit_name,
};
use scx_step::write::{Body, Child, Part, WriteOptions};

mod validation_files;

use validation_files::{at, block, block_at, file, frame, open, plate, run};

/// A file of one part (`PRODUCT_DEFINITION` #12, its shape #13) with a solid (#20) and a surface
/// model (#24), in millimetres (#1), and `entities` after them.
fn part(entities: &str) -> Exchange {
    let text = format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('t','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
         #1=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n\
         #5=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1)) REPRESENTATION_CONTEXT('','3D') );\n\
         #6=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT(()) REPRESENTATION_CONTEXT('','3D') );\n\
         #10=PRODUCT('bracket','bracket','',());\n#11=PRODUCT_DEFINITION_FORMATION('','',#10);\n\
         #12=PRODUCT_DEFINITION('design','',#11,$);\n#13=PRODUCT_DEFINITION_SHAPE('','',#12);\n\
         #20=MANIFOLD_SOLID_BREP('',#21);\n#21=CLOSED_SHELL('',());\n\
         #24=SHELL_BASED_SURFACE_MODEL('',(#25));\n#25=OPEN_SHELL('',());\n\
         #30=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#20,#24),#5);\n#31=SHAPE_DEFINITION_REPRESENTATION(#13,#30);\n\
         #40=DERIVED_UNIT((#41));\n#41=DERIVED_UNIT_ELEMENT(#1,3.);\n\
         #42=DERIVED_UNIT((#43));\n#43=DERIVED_UNIT_ELEMENT(#1,2.);\n\
         {entities}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

/// A property #100 of `#target` whose representation, in context `#context`, lists `items`,
/// which `defined` defines.
fn property(target: u64, context: u64, items: &str, defined: &str) -> String {
    format!(
        "#100=PROPERTY_DEFINITION('geometric validation property','',#{target});\n\
         #101=REPRESENTATION('',({items}),#{context});\n{defined}\
         #199=PROPERTY_DEFINITION_REPRESENTATION(#100,#101);\n"
    )
}

/// A cube of 10 mm on the solid #20 and a square sheet of 10 mm on the surface model #24.
fn bodies() -> ([PartBodies; 1], BTreeMap<usize, Measured>) {
    let item = |item, body| PartItem {
        item,
        body: Some(body),
    };
    let parts = [PartBodies {
        definition: 12,
        name: " bracket ".into(),
        assembly: false,
        items: vec![item(20, 0), item(24, 1)],
    }];
    let cube = Measured {
        volume: 1000.0,
        area: 600.0,
        shells: 1,
        centroid: [5.0; 3],
        closed: true,
    };
    let sheet = Measured {
        volume: 0.0,
        area: 100.0,
        shells: 1,
        centroid: [5.0, 5.0, 0.0],
        closed: false,
    };
    (parts, BTreeMap::from([(0, cube), (1, sheet)]))
}

/// The outcomes of `report` that are not [`Outcome::NotStated`].
fn stated(report: &Report) -> Vec<(On, Kind, Outcome)> {
    report
        .answers
        .iter()
        .filter(|a| a.outcome != Outcome::NotStated)
        .map(|a| (a.on, a.kind, a.outcome))
        .collect()
}

/// The one outcome of a file whose property on the part's shape states `defined` (#102).
fn outcome(context: u64, defined: &str) -> Outcome {
    outcome_within(Limits::default(), context, defined)
}

/// [`outcome`] with `limits`.
fn outcome_within(limits: Limits, context: u64, defined: &str) -> Outcome {
    let (parts, measured) = bodies();
    let ex = part(&property(13, context, "#102", defined));
    let report = compare(&ex, &Found::new(&parts, &measured).within(limits));
    let [(on, _, outcome)] = stated(&report)[..] else {
        panic!("{report:?}")
    };
    assert_eq!(on, On::Part(12));
    assert_eq!(report.outcome(), outcome, "the file's is its one value's");
    outcome
}

const fn not(why: Why) -> Outcome {
    Outcome::NotChecked { why }
}

/// Every kind of value in one representation, right: each matches, by its property and item, and
/// nothing is missing, so the file matches.
#[test]
fn every_value_that_is_right_matches() {
    let defined = "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1000.),#40);\n\
                   #103=MEASURE_REPRESENTATION_ITEM('surface area measure',AREA_MEASURE(600.),#42);\n\
                   #104=MEASURE_REPRESENTATION_ITEM('wetted area measure',AREA_MEASURE(600.),#42);\n\
                   #105=CARTESIAN_POINT('centre point',(5.,5.,5.));\n\
                   #106=MEASURE_REPRESENTATION_ITEM('independent surface area measure',AREA_MEASURE(100.),#42);\n\
                   #107=CARTESIAN_POINT('surface centre point',(5.,5.,0.));\n";
    let ex = part(&property(13, 5, "#102,#103,#104,#105,#106,#107", defined));
    let (parts, measured) = bodies();
    let report = compare(&ex, &Found::new(&parts, &measured));
    let kinds = [
        Kind::Volume,
        Kind::Area,
        Kind::WettedArea,
        Kind::Centre,
        Kind::SheetArea,
        Kind::SheetCentre,
    ];
    assert_eq!(report.answers.len(), kinds.len());
    for ((a, kind), item) in report.answers.iter().zip(kinds).zip(102..) {
        assert_eq!((a.on, &*a.name, a.kind), (On::Part(12), "bracket", kind));
        assert_eq!((a.property, a.item), (Some(100), Some(item)));
        assert_eq!(a.outcome, Outcome::Matches);
    }
    assert_eq!(report.outcome(), Outcome::Matches);
}

/// A value that is not what was built differs, with both values. A volume 0.2 % off is past a
/// limit of 0.1 %, which the caller asks for here: the default is 0.5 %.
#[test]
fn a_wrong_value_differs_with_what_was_built() {
    let mut limits = Limits::default();
    limits.volume = 1e-3;
    assert_eq!(
        outcome_within(
            limits,
            5,
            "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1002.),#40);\n"
        ),
        Outcome::Differs {
            stated: Value::Number(1002.0),
            found: Value::Number(1000.0)
        }
    );
    let moved = outcome(5, "#102=CARTESIAN_POINT('centre point',(5.,5.,8.));\n");
    let Outcome::Differs { stated, found } = moved else {
        panic!("{moved:?}")
    };
    assert_eq!(found, Value::Point([5.0; 3]));
    assert_eq!(stated.distance(found), Some(3.0));
}

/// A volume in a unit this reader cannot size is not checked, whichever way the unit fails, and
/// the unit is named: a derived unit of a length nobody states the size of, a unit that is no
/// product of lengths, one of another power, none at all. A centre in a context without a
/// length unit is not either. [`read`] gives none of them.
#[test]
fn a_value_in_a_unit_without_a_size_is_not_checked() {
    let volume = |unit: &str, defined: &str| {
        format!(
            "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1000.),{unit});\n{defined}"
        )
    };
    let by = |unit| not(Why::Unit { unit });
    let span = "#103=DERIVED_UNIT((#104));\n#104=DERIVED_UNIT_ELEMENT(#105,3.);\n\
                #105=( CONTEXT_DEPENDENT_UNIT('SPAN') LENGTH_UNIT() NAMED_UNIT(#106) );\n\
                #106=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    assert_eq!(outcome(5, &volume("#103", span)), by(Some(103)));
    let ex = part(&property(13, 5, "#102", &volume("#103", span)));
    assert_eq!(read(&ex), []);
    assert_eq!(unit_name(&ex, 103), Some("SPAN"));
    assert_eq!(unit_name(&ex, 40), None, "a millimetre has no name");
    let barrel = "#103=( CONTEXT_DEPENDENT_UNIT('BARREL') NAMED_UNIT(#106) VOLUME_UNIT() );\n\
                  #106=DIMENSIONAL_EXPONENTS(3.,0.,0.,0.,0.,0.,0.);\n";
    assert_eq!(outcome(5, &volume("#103", barrel)), by(Some(103)));
    assert_eq!(outcome(5, &volume("#42", "")), by(Some(42)));
    assert_eq!(outcome(5, &volume("$", "")), by(None));
    let centre = "#102=CARTESIAN_POINT('centre point',(5.,5.,5.));\n";
    assert_eq!(outcome(6, centre), by(Some(6)));
    assert_eq!(outcome(5, centre), Outcome::Matches);
}

/// A centre in a context whose length has no size the file states is not checked, though its
/// numbers are the bodies' in millimetres, and [`read`] gives none: nothing takes such a length
/// as one. One in a context of two lengths that differ is not checked either; one in inches is,
/// in inches.
#[test]
fn a_centre_in_a_context_without_a_sized_length_is_not_checked() {
    let units = "#105=( CONTEXT_DEPENDENT_UNIT('SPAN') LENGTH_UNIT() NAMED_UNIT(#106) );\n\
                 #106=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
                 #107=( CONVERSION_BASED_UNIT('INCH',#108) LENGTH_UNIT() NAMED_UNIT(#106) );\n\
                 #108=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n";
    let context = |lengths: &str| {
        format!(
            "{units}#7=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT(({lengths})) REPRESENTATION_CONTEXT('','3D') );\n"
        )
    };
    let centre = "#102=CARTESIAN_POINT('centre point',(5.,5.,5.));\n";
    let sheets = "#102=CARTESIAN_POINT('surface centre point',(5.,5.,0.));\n";
    for defined in [centre, sheets] {
        for lengths in ["#105", "#1,#105", "#1,#107"] {
            let defined = format!("{defined}{}", context(lengths));
            let why = not(Why::Unit { unit: Some(7) });
            assert_eq!(outcome(7, &defined), why, "{defined}");
            let ex = part(&property(13, 7, "#102", &defined));
            assert_eq!(read(&ex), [], "{defined}");
        }
        let millimetres = format!("{defined}{}", context("#1"));
        assert_eq!(outcome(7, &millimetres), Outcome::Matches);
    }
    let inches = format!(
        "#102=CARTESIAN_POINT('centre point',(1.,1.,1.));\n{}",
        context("#107")
    );
    let Outcome::Differs { stated, .. } = outcome(7, &inches) else {
        panic!("an inch is 25.4 mm")
    };
    assert_eq!(stated, Value::Point([25.4; 3]));
}

/// What a representation lists that is no reference is no value anybody could read: it is said
/// once, by the representation, beside the values that read.
#[test]
fn an_item_that_is_no_reference_is_not_passed_over() {
    let (parts, measured) = bodies();
    let centre = "#102=CARTESIAN_POINT('centre point',(5.,5.,5.));\n";
    let ex = part(&property(13, 5, "$,#102,3.,'centre point'", centre));
    let report = compare(&ex, &Found::new(&parts, &measured));
    let unreadable = not(Why::Unreadable { entity: 101 });
    assert_eq!(
        stated(&report),
        [
            (On::Part(12), Kind::Other, unreadable),
            (On::Part(12), Kind::Centre, Outcome::Matches),
        ]
    );
    assert_eq!(report.outcome(), unreadable);
}

/// What does not read as a value of its name is not checked, and the entity is named.
#[test]
fn a_value_that_does_not_read_is_not_checked() {
    let unreadable = |entity| not(Why::Unreadable { entity });
    for defined in [
        "#102=MEASURE_REPRESENTATION_ITEM('volume measure',AREA_MEASURE(1000.),#40);\n",
        "#102=MEASURE_REPRESENTATION_ITEM('volume measure',1000.,#40);\n",
        "#102=MEASURE_REPRESENTATION_ITEM('volume measure',$,#40);\n",
        "#102=DESCRIPTIVE_REPRESENTATION_ITEM('volume measure','1000');\n",
        "#102=CARTESIAN_POINT('centre point',(5.,5.));\n",
        "#102=DIRECTION('centre point',(5.,5.,5.));\n",
        "",
    ] {
        assert_eq!(outcome(5, defined), unreadable(102), "{defined}");
    }
    // A property whose representation does not read states something nobody knows.
    let (parts, measured) = bodies();
    let ex = part(
        "#100=PROPERTY_DEFINITION('geometric validation property','',#13);\n\
         #199=PROPERTY_DEFINITION_REPRESENTATION(#100,#101);\n",
    );
    let report = compare(&ex, &Found::new(&parts, &measured));
    assert_eq!(
        stated(&report),
        [(On::Part(12), Kind::Other, unreadable(101))]
    );
}

/// Values this crate does not compare are said not to have been checked: those of another name,
/// once for each name, a cloud of sampling points once, and those of a part's aspect.
#[test]
fn a_value_scx_does_not_compare_is_not_checked() {
    let (parts, measured) = bodies();
    let of = |entities: &str| {
        let report = compare(&part(entities), &Found::new(&parts, &measured));
        assert!(matches!(report.outcome(), Outcome::NotChecked { .. }));
        stated(&report)
    };
    let defined = "#102=CARTESIAN_POINT('curve centre point',(0.,0.,0.));\n\
                   #103=CARTESIAN_POINT('corner',(0.,0.,0.));\n#104=CARTESIAN_POINT('corner',(1.,1.,1.));\n\
                   #105=CARTESIAN_POINT('centre point',(5.,5.,5.));\n";
    let unsupported = (On::Part(12), Kind::Other, not(Why::Unsupported));
    let right = (On::Part(12), Kind::Centre, Outcome::Matches);
    assert_eq!(
        of(&property(13, 5, "#102,#103,#104,#105", defined)),
        [unsupported, unsupported, right]
    );
    let cloud = property(13, 5, "#102,#103,#104", defined).replace(
        "REPRESENTATION('',",
        "REPRESENTATION('smooth sampling points',",
    );
    assert_eq!(of(&cloud), [unsupported]);
    let aspect = format!("{defined}#150=SHAPE_ASPECT('','',#13,.F.);\n");
    assert_eq!(
        of(&property(150, 5, "#105", &aspect)),
        [(On::Aspect(150), Kind::Centre, not(Why::NoItem))]
    );
}

/// A change to what [`bodies`] gives.
type Change = fn(&mut PartBodies, &mut BTreeMap<usize, Measured>);

/// What was built can keep a value from being checked: a body that did not come in (the first is
/// named), that could not be measured or came in open, inner shells against an outer area, no
/// body of the kind, bodies of no size, an assembly, and a part nobody read.
#[test]
fn what_was_built_can_keep_a_value_from_being_checked() {
    let volume = "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1000.),#40);\n";
    let wetted =
        "#102=MEASURE_REPRESENTATION_ITEM('wetted area measure',AREA_MEASURE(600.),#42);\n";
    let sheets = "#102=CARTESIAN_POINT('surface centre point',(5.,5.,0.));\n";
    let because = |defined: &str, change: Change| {
        let ([mut part_bodies], mut measured) = bodies();
        change(&mut part_bodies, &mut measured);
        let ex = part(&property(13, 5, "#102", defined));
        let report = compare(&ex, &Found::new(&[part_bodies], &measured));
        let [(_, _, Outcome::NotChecked { why })] = stated(&report)[..] else {
            panic!("{report:?}")
        };
        why
    };
    let bodies = |why, item| Why::Bodies { why, item };
    assert_eq!(
        because(volume, |p, _| p.items[0].body = None),
        bodies(Unchecked::NotImported, 20)
    );
    assert_eq!(
        because(volume, |_, m| m.clear()),
        bodies(Unchecked::Unmeasured, 20)
    );
    assert_eq!(
        because(volume, |_, m| m.get_mut(&0).unwrap().closed = false),
        bodies(Unchecked::Opened, 20)
    );
    assert_eq!(
        because(wetted, |_, m| m.get_mut(&0).unwrap().shells = 2),
        Why::InnerShells
    );
    assert_eq!(
        because(volume, |p, _| p.items.retain(|i| i.item != 20)),
        Why::NoBodies
    );
    assert_eq!(
        because(sheets, |_, m| m.get_mut(&1).unwrap().area = 0.0),
        Why::NoSize
    );
    assert_eq!(because(volume, |p, _| p.assembly = true), Why::Assembly);
    assert_eq!(because(volume, |p, _| p.definition = 99), Why::NotRead);
}

/// Bodies whose measures are numbers can add up to more than a number holds. Nothing compares
/// with such a total or such a moment: neither a centre far from both bodies nor one far from
/// where they are matches, and [`check`] says that it was not checked.
#[test]
fn a_total_that_is_not_finite_is_not_compared() {
    let one = |volume, centroid| Measured {
        volume,
        area: 600.0,
        shells: 1,
        centroid,
        closed: true,
    };
    let item = |item, body| PartItem {
        item,
        body: Some(body),
    };
    let far = "#102=CARTESIAN_POINT('centre point',(1.E105,0.,0.));\n";
    // Two volumes whose sum is infinite, and two whose sum is not but whose moment is.
    for solid in [one(1e308, [0.0; 3]), one(1e300, [1e9, 0.0, 0.0])] {
        let ([mut two], _) = bodies();
        two.items = vec![item(20, 0), item(20, 1)];
        let measured = BTreeMap::from([(0, solid), (1, solid)]);
        let ex = part(&property(13, 5, "#102", far));
        let report = compare(&ex, &Found::new(std::slice::from_ref(&two), &measured));
        let why = Unchecked::Unmeasured;
        let not_checked = not(Why::Bodies { why, item: 20 });
        assert_eq!(stated(&report), [(On::Part(12), Kind::Centre, not_checked)]);
        let old = check(&ex, &read(&ex), &[two], &measured);
        assert_eq!(old.len(), 1);
        assert_eq!(old[0].finding, Finding::Unchecked(why));
    }
}

/// A body keeps only the values of its own kind from being checked: with the sheet not come in,
/// or not measured, the solid's volume is compared, and with the solid so, the sheet's area.
/// [`check`] adds up the same bodies, so it too says that the volume differs.
#[test]
fn a_body_keeps_only_its_own_kinds_values_from_being_checked() {
    let volume = |v: &str| {
        format!("#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({v}),#40);\n")
    };
    let area = "#102=MEASURE_REPRESENTATION_ITEM('independent surface area measure',AREA_MEASURE(100.),#42);\n";
    for (missing, defined) in [(1, volume("1000.")), (0, area.to_owned())] {
        let ex = part(&property(13, 5, "#102", &defined));
        let ([mut absent], mut unmeasured) = bodies();
        let (whole, measured) = bodies();
        absent.items[missing].body = None;
        unmeasured.remove(&missing);
        for (parts, measured) in [(&[absent], &measured), (&whole, &unmeasured)] {
            let report = compare(&ex, &Found::new(parts, measured));
            let [(_, _, outcome)] = stated(&report)[..] else {
                panic!("{report:?}")
            };
            assert_eq!(outcome, Outcome::Matches, "body {missing}");
            assert_eq!(check(&ex, &read(&ex), parts, measured), []);
        }
    }
    let ex = part(&property(13, 5, "#102", &volume("1100.")));
    let (parts, mut measured) = bodies();
    measured.remove(&1);
    let [wrong] = &check(&ex, &read(&ex), &parts, &measured)[..] else {
        panic!("the volume differs")
    };
    assert!(matches!(wrong.finding, Finding::Differs { .. }));
}

/// A derived unit may write its lengths out in as many elements as it likes: mm³ as mm³ mm mm⁻¹
/// mm mm⁻¹ mm mm⁻¹ is a cubic millimetre to [`read`] and to the comparison, and a unit with no
/// size has the name of its last element.
#[test]
fn a_unit_of_many_elements_is_sized() {
    let ones = "#105=DERIVED_UNIT_ELEMENT(#1,1.);\n#106=DERIVED_UNIT_ELEMENT(#1,-1.);\n";
    let volume = |last: &str| {
        format!(
            "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1000.),#103);\n\
             #103=DERIVED_UNIT((#104,#105,#106,#105,#106,#105,{last}));\n\
             #104=DERIVED_UNIT_ELEMENT(#1,3.);\n{ones}"
        )
    };
    let defined = volume("#106");
    let stated = read(&part(&property(13, 5, "#102", &defined)));
    assert_eq!(stated.len(), 1);
    assert_eq!(stated[0].quantity, Quantity::Volume(1000.0));
    assert_eq!(outcome(5, &defined), Outcome::Matches);
    let span = format!(
        "{}#107=DERIVED_UNIT_ELEMENT(#108,-1.);\n\
         #108=( CONTEXT_DEPENDENT_UNIT('SPAN') LENGTH_UNIT() NAMED_UNIT(#109) );\n\
         #109=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n",
        volume("#107")
    );
    let why = Why::Unit { unit: Some(103) };
    assert_eq!(outcome(5, &span), not(why));
    let ex = part(&property(13, 5, "#102", &span));
    assert_eq!(unit_name(&ex, 103), Some("SPAN"));
}

/// An SI prefix that STEP does not have is no size: a centre in such a metre, a volume in its cube
/// and one in the cube of a unit that is a conversion of it are not checked, though 0.005 and
/// 0.000001 (1000 / 1000³) would be right with the prefix left out, and [`read`] gives none.
#[test]
fn a_value_in_a_unit_of_an_unknown_prefix_is_not_checked() {
    let units = "#105=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.BOGUS.,.METRE.) );\n\
                 #106=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
                 #107=( CONVERSION_BASED_UNIT('STEP',#108) LENGTH_UNIT() NAMED_UNIT(#106) );\n\
                 #108=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#105);\n\
                 #109=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#105)) REPRESENTATION_CONTEXT('','3D') );\n";
    let centre = format!("#102=CARTESIAN_POINT('centre point',(0.005,0.005,0.005));\n{units}");
    let volume = |of: u64| {
        format!(
            "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(0.000001),#103);\n\
             #103=DERIVED_UNIT((#104));\n#104=DERIVED_UNIT_ELEMENT(#{of},3.);\n{units}"
        )
    };
    for (context, unit, defined) in [
        (109, 109, centre),
        (5, 103, volume(105)),
        (5, 103, volume(107)),
    ] {
        let why = not(Why::Unit { unit: Some(unit) });
        assert_eq!(outcome(context, &defined), why, "{defined}");
        let ex = part(&property(13, context, "#102", &defined));
        assert_eq!(read(&ex), [], "{defined}");
    }
}

/// The area and the length a PMI element states of its faces and edges go by the same rule: 2 cm²
/// and 3 cm are 200 mm² and 30 mm, and in a unit whose size the file does not state neither is a
/// figure.
#[test]
fn a_pmi_elements_figures_need_a_unit_with_a_size() {
    let stated = |unit: &str| {
        let ex = part(&format!(
            "#100=PROPERTY_DEFINITION('pmi validation property','',#110);\n\
             #101=REPRESENTATION('',(#102,#103,#104),#5);\n\
             #102=MEASURE_REPRESENTATION_ITEM('affected area',AREA_MEASURE(2.),#106);\n\
             #103=MEASURE_REPRESENTATION_ITEM('affected curve length',LENGTH_MEASURE(3.),#105);\n\
             #104=DESCRIPTIVE_REPRESENTATION_ITEM('datum references','A');\n\
             #105=( LENGTH_UNIT() NAMED_UNIT(*) {unit} );\n\
             #106=DERIVED_UNIT((#107));\n#107=DERIVED_UNIT_ELEMENT(#105,2.);\n\
             #110=DATUM('','',#13,.F.,'A');\n\
             #199=PROPERTY_DEFINITION_REPRESENTATION(#100,#101);\n"
        ));
        let [stated] = &elements::stated(&ex).stated[..] else {
            panic!("one element")
        };
        assert_eq!(stated.datum_references.as_deref(), Some("A"));
        (stated.area, stated.length)
    };
    let (Some(area), Some(length)) = stated("SI_UNIT(.CENTI.,.METRE.)") else {
        panic!("a centimetre has a size")
    };
    assert!((area - 200.0).abs() < 1e-9 && (length - 30.0).abs() < 1e-9);
    for unit in [
        "CONTEXT_DEPENDENT_UNIT('SPAN')",
        "SI_UNIT(.BOGUS.,.METRE.)",
        "SI_UNIT($,.RADIAN.)",
    ] {
        assert_eq!(stated(unit), (None, None), "{unit}");
    }
}

/// A centre that two properties of a part share is read by [`read`] from the first that gives it
/// a size, whichever comes first in the file, and once.
#[test]
fn a_centre_is_read_from_the_property_that_gives_it_a_size() {
    let span = "( CONTEXT_DEPENDENT_UNIT('SPAN') LENGTH_UNIT() NAMED_UNIT(*) )";
    let more = |name: &str| {
        // #200 and #210 after the first, in millimetres.
        let again = [200, 210].map(|id| {
            format!(
                "#{id}=PROPERTY_DEFINITION('geometric validation property','',#13);\n\
                 #{0}=REPRESENTATION('',(#102),#5);\n\
                 #{1}=PROPERTY_DEFINITION_REPRESENTATION(#{id},#{0});\n",
                id + 1,
                id + 2
            )
        });
        format!(
            "#102=CARTESIAN_POINT('{name}',(5.,5.,7.));\n#105={span};\n\
             #106=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#105)) REPRESENTATION_CONTEXT('','3D') );\n{}",
            again.concat()
        )
    };
    let c = [5.0, 5.0, 7.0];
    for (name, quantity) in [
        ("centre point", Quantity::Centre(c)),
        ("surface centre point", Quantity::SheetCentre(c)),
    ] {
        let ex = part(&property(13, 106, "#102", &more(name)));
        let stated: Vec<_> = read(&ex).iter().map(|s| (s.property, s.quantity)).collect();
        assert_eq!(stated, [(200, quantity)], "{name}");
    }
    // `check` sees that it is 2 mm off.
    let (parts, measured) = bodies();
    let ex = part(&property(13, 106, "#102", &more("centre point")));
    assert_eq!(check(&ex, &read(&ex), &parts, &measured).len(), 1);
}

/// Two properties of one part can share an item and mean it in units of their own: the point
/// (5,5,5) is the centre in millimetres, and in inches it is (127,127,127). Each has its answer,
/// also of an item nobody compares; an item that one representation lists twice, or that two
/// properties have through one representation, has one.
#[test]
fn an_item_two_properties_share_is_compared_for_each() {
    let entities = "#102=CARTESIAN_POINT('centre point',(5.,5.,5.));\n\
                    #103=CARTESIAN_POINT('curve centre point',(5.,5.,5.));\n\
                    #105=( CONVERSION_BASED_UNIT('INCH',#106) LENGTH_UNIT() NAMED_UNIT(#107) );\n\
                    #106=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
                    #107=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
                    #108=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#105)) REPRESENTATION_CONTEXT('','3D') );\n\
                    #110=PROPERTY_DEFINITION('geometric validation property','',#13);\n\
                    #111=REPRESENTATION('',(#102,#103),#108);\n\
                    #112=PROPERTY_DEFINITION_REPRESENTATION(#110,#111);\n\
                    #120=PROPERTY_DEFINITION('geometric validation property','',#13);\n\
                    #122=PROPERTY_DEFINITION_REPRESENTATION(#120,#111);\n";
    let ex = part(&property(13, 5, "#102,#103,#102", entities));
    let (parts, measured) = bodies();
    let report = compare(&ex, &Found::new(&parts, &measured));
    let mut of: Vec<_> = report
        .answers
        .iter()
        .filter(|a| a.outcome != Outcome::NotStated)
        .map(|a| {
            let by = (a.property.unwrap(), a.representation.unwrap());
            (by, a.item.unwrap(), a.outcome)
        })
        .collect();
    let inches = Outcome::Differs {
        stated: Value::Point([127.0; 3]),
        found: Value::Point([5.0; 3]),
    };
    let unsupported = not(Why::Unsupported);
    let want = [
        ((100, 101), 102, Outcome::Matches),
        ((100, 101), 103, unsupported),
        ((110, 111), 102, inches),
        ((110, 111), 103, unsupported),
    ];
    // The properties stand in the order of their representations' links.
    of.sort_by_key(|a| (a.0, a.1));
    assert_eq!(of, want);
}

/// The bodies to measure are those of every part the file has a property of, here in a unit
/// converted by a complex measure, which [`read`] sizes as the comparison does. Neither an
/// assembly's bodies nor those of a part nothing is stated of are among them.
#[test]
fn the_bodies_a_comparison_needs_are_those_of_the_parts_with_a_property() {
    let volume = "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1000.),#103);\n\
                  #103=DERIVED_UNIT((#104));\n#104=DERIVED_UNIT_ELEMENT(#105,3.);\n\
                  #105=( CONVERSION_BASED_UNIT('MILLIMETRE',#106) LENGTH_UNIT() NAMED_UNIT(#107) );\n\
                  #106=( LENGTH_MEASURE_WITH_UNIT() MEASURE_WITH_UNIT(LENGTH_MEASURE(1.),#1) );\n\
                  #107=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n";
    let ex = part(&property(13, 5, "#102", volume));
    let (mut parts, measured) = bodies();
    assert_eq!(covered(&read(&ex), &parts), [0, 1]);
    assert_eq!(needed(&ex, &parts, None), [0, 1]);
    assert_eq!(outcome(5, volume), Outcome::Matches);
    let twice = [parts[0].clone(), parts[0].clone()];
    assert_eq!(needed(&ex, &twice, None), [0, 1]);
    assert_eq!(needed(&part(""), &parts, None), [0_usize; 0]);
    parts[0].assembly = true;
    assert_eq!(needed(&ex, &parts, None), [0_usize; 0]);
    let nothing = compare(&ex, &Found::new(&parts, &measured));
    assert_eq!(nothing.outcome(), not(Why::Assembly));
}

/// A file that states none of the values is not stated, whole and value by value; one that states
/// some is judged by those, and still says which are missing (a wetted area stands for the
/// surface area).
#[test]
fn what_a_file_does_not_state_is_said() {
    let (parts, measured) = bodies();
    let of = |entities: &str| compare(&part(entities), &Found::new(&parts, &measured));
    let missing = |report: &Report| -> Vec<Kind> {
        let not_stated = |a: &&Answer| a.outcome == Outcome::NotStated;
        report
            .answers
            .iter()
            .filter(not_stated)
            .map(|a| a.kind)
            .collect()
    };
    let none = of("");
    assert_eq!(none.outcome(), Outcome::NotStated);
    assert_eq!(
        missing(&none),
        [
            Kind::Volume,
            Kind::Area,
            Kind::Centre,
            Kind::SheetArea,
            Kind::SheetCentre
        ]
    );
    let wetted =
        "#102=MEASURE_REPRESENTATION_ITEM('wetted area measure',AREA_MEASURE(600.),#42);\n";
    let some = of(&property(13, 5, "#102", wetted));
    assert_eq!(some.outcome(), Outcome::Matches);
    assert_eq!(
        missing(&some),
        [
            Kind::Volume,
            Kind::Centre,
            Kind::SheetArea,
            Kind::SheetCentre
        ]
    );
    let nothing_read = compare(&part(""), &Found::new(&[], &measured));
    assert_eq!(nothing_read, Report::default());
    assert_eq!(nothing_read.outcome(), Outcome::NotStated);
}

/// The file's outcome is the worst of its values': a difference before one that was not checked,
/// and that before a match, wherever they stand in the file.
#[test]
fn a_file_is_judged_by_its_worst_value() {
    let (parts, measured) = bodies();
    let defined = "#102=CARTESIAN_POINT('centre point',(5.,5.,5.));\n\
                   #103=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1000.),$);\n\
                   #104=MEASURE_REPRESENTATION_ITEM('surface area measure',AREA_MEASURE(900.),#42);\n";
    let of = |items: &str| {
        let ex = part(&property(13, 5, items, defined));
        compare(&ex, &Found::new(&parts, &measured)).outcome()
    };
    assert_eq!(of("#102"), Outcome::Matches);
    assert_eq!(of("#102,#103"), not(Why::Unit { unit: None }));
    assert!(matches!(of("#102,#103,#104"), Outcome::Differs { .. }));
}

/// Properties that each list every item of the file ask for a number of steps that grows with
/// the square of its size: the comparison stops and says so. What it did not come to, here the
/// volume after them all, is not said to be missing. [`read`] cannot say that it stopped, so it
/// goes on, and [`check`] finds that volume wrong, whether the properties share one
/// representation or have one each.
#[test]
fn a_file_that_lists_its_items_over_and_over_is_cut_off() {
    use std::fmt::Write as _;
    let points: Vec<String> = (1000..1060).map(|i| format!("#{i}")).collect();
    let list = points.join(",");
    for own in [false, true] {
        let mut entities = format!("#101=REPRESENTATION('',({list}),#5);\n");
        for i in &points {
            writeln!(entities, "{i}=CARTESIAN_POINT('centre point',(5.,5.,5.));").unwrap();
        }
        for i in (10_000..10_180).step_by(3) {
            let (link, representation) = (i + 1, if own { i + 2 } else { 101 });
            writeln!(
                entities,
                "#{i}=PROPERTY_DEFINITION('geometric validation property','',#13);\n\
                 #{link}=PROPERTY_DEFINITION_REPRESENTATION(#{i},#{representation});"
            )
            .unwrap();
            if own {
                writeln!(
                    entities,
                    "#{representation}=REPRESENTATION('',({list}),#5);"
                )
                .unwrap();
            }
        }
        entities.push_str(
            "#20000=PROPERTY_DEFINITION('geometric validation property','',#13);\n\
             #20001=REPRESENTATION('',(#20003),#5);\n\
             #20002=PROPERTY_DEFINITION_REPRESENTATION(#20000,#20001);\n\
             #20003=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1100.),#40);\n",
        );
        let ex = part(&entities);
        let (parts, measured) = bodies();
        let report = compare(&ex, &Found::new(&parts, &measured));
        assert_eq!(report.outcome(), not(Why::TooMany));
        let missing = |a: &&Answer| a.outcome == Outcome::NotStated;
        assert_eq!(report.answers.iter().find(missing), None);
        let figures = read(&ex);
        assert_eq!(figures.len(), 61);
        let findings: Vec<_> = check(&ex, &figures, &parts, &measured)
            .iter()
            .map(|m| m.finding)
            .collect();
        let differs = Finding::Differs {
            stated: 1100.0,
            measured: 1000.0,
        };
        assert_eq!(findings, [differs]);
    }
}

/// The answers in words, as an application shows them.
#[test]
fn the_answers_read_as_sentences() {
    let (parts, measured) = bodies();
    let defined = "#102=CARTESIAN_POINT('centre point',(5.,5.,5.));\n\
                   #103=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1250.),#40);\n\
                   #104=MEASURE_REPRESENTATION_ITEM('surface area measure',AREA_MEASURE(600.),#40);\n\
                   #105=CARTESIAN_POINT('surface centre point',(5.,5.,2.));\n\
                   #106=CARTESIAN_POINT('curve centre point',(5.,5.,2.));\n";
    let ex = part(&property(13, 5, "#102,#103,#104,#105,#106", defined));
    let words: Vec<String> = compare(&ex, &Found::new(&parts, &measured))
        .answers
        .iter()
        .map(ToString::to_string)
        .collect();
    assert_eq!(
        words,
        [
            "part 'bracket': its centre is as the file states, compared to within 0.037321 mm (0.000000 mm off)",
            "part 'bracket': the file states its volume as 1250.000000 mm³; it imported as 1000.000000 mm³ (20.000% off)",
            "part 'bracket': its surface area the file states was not checked: the size of its unit #40 is not known",
            "part 'bracket': the file states its sheet centre as (5.0000, 5.0000, 2.0000) mm; it imported as (5.0000, 5.0000, 0.0000) mm, 2.0000 mm away",
            "part 'bracket': its value #106 the file states was not checked: scx does not compare values of that name",
            "part 'bracket': the file does not state its sheet area",
        ]
    );
}

/// The block 10 x 20 x 30 and the plate 40 x 30 x 12 with two holes of diameter 6, written, read
/// back and measured: the file states the closed forms, and every value matches. Without the
/// properties the same file is not stated.
#[test]
fn a_part_written_and_read_back_matches_its_own_values() {
    let holes = 2.0 * PI * 9.0;
    for (body, volume, area, centre) in [
        (block([10.0, 20.0, 30.0]), 6000.0, 2200.0, [5.0, 10.0, 15.0]),
        (
            plate(),
            14400.0 - 12.0 * holes,
            4080.0 - 2.0 * holes + 2.0 * PI * 6.0 * 12.0,
            [20.0, 15.0, 6.0],
        ),
    ] {
        let part = [Part {
            name: "part",
            bodies: vec![Body::new("body", &body)],
            ..Part::default()
        }];
        let opened = open(&file(&part, &WriteOptions::default()));
        let near = |x: f64, y: f64| (x - y).abs() <= 1e-6 * y.abs();
        for s in read(&opened.ex) {
            use scx_step::validation::Quantity;
            assert!(
                match s.quantity {
                    Quantity::Volume(v) => near(v, volume),
                    Quantity::Area(a) => near(a, area),
                    Quantity::Centre(c) => c.iter().zip(centre).all(|(x, y)| near(*x, y)),
                    _ => false,
                },
                "{s:?}"
            );
        }
        let report = opened.compare();
        // The three, and the part's box.
        assert_eq!(report.answers.len(), 3 + 1, "{report:?}");
        assert!(
            report.answers.iter().all(|a| a.outcome == Outcome::Matches),
            "{report:?}"
        );
        assert_eq!(report.outcome(), Outcome::Matches);
        let bare = open(&file(&part, &WriteOptions::default().without_validation())).compare();
        assert_eq!(bare.outcome(), Outcome::NotStated);
        assert_eq!(bare.answers.len(), 3);
    }
}

/// What a PMI element is on, by its faces' area and its edges' length, and its datums.
type Figures = (f64, f64, Option<String>);

/// The box round `points`, by its sizes along X, Y and Z.
fn sizes(points: impl Iterator<Item = [f64; 3]>) -> [f64; 3] {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in points {
        lo = std::array::from_fn(|k| lo[k].min(p[k]));
        hi = std::array::from_fn(|k| hi[k].max(p[k]));
    }
    std::array::from_fn(|k| hi[k] - lo[k])
}

/// The corners of a face or an edge of `b`, a body of planes square to the axes.
fn corners(b: &Brep, item: &pmi::Item) -> Vec<[f64; 3]> {
    let ends = |e| b.edge(e).unwrap().ends().to_vec();
    let vertices = match *item {
        pmi::Item::Edge(e) => ends(e),
        pmi::Item::Face(f) => b
            .face(f)
            .unwrap()
            .uses()
            .flat_map(|u| ends(u.edge().id()))
            .collect(),
        _ => panic!("{item:?} is no face and no edge"),
    };
    vertices
        .into_iter()
        .map(|v| {
            let p = b.vertex(v).unwrap().point();
            [p.x, p.y, p.z]
        })
        .collect()
}

/// A block 40 x 30 x 12 with a void 10 x 10 x 4 in it, off its middle, and PMI on faces and edges
/// of both, placed twice, once turned: written and read back, every value the file states is what
/// came back. The part's volume, area and centre and what is measured of the body read are the
/// closed forms. The area and the length each PMI element states are those of the faces and edges
/// it is on in the body read, its datums and the counts are those written.
#[test]
fn a_part_with_a_void_and_pmi_placed_twice_matches_every_value_it_states() {
    let (outer, inner) = ([40.0, 30.0, 12.0], [10.0, 10.0, 4.0]);
    let void = block_at([10.0, 10.0, 4.0], inner);
    let body = run(|cx| boolean(&block(outer), &void, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    // The face, or the edge, whose corners are those of `body` in the box from `lo` to `hi`.
    let is = |item: &pmi::Item, lo: [f64; 3], hi: [f64; 3]| {
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let c = corners(&body, item);
        (0..3).all(|k| {
            c.iter().all(|p| near(p[k], lo[k]) || near(p[k], hi[k]))
                && c.iter().any(|p| near(p[k], lo[k]))
                && c.iter().any(|p| near(p[k], hi[k]))
        })
    };
    let face = |lo, hi| {
        let mut faces = body.faces().map(|f| pmi::Item::Face(f.id()));
        let item = faces.find(|i| is(i, lo, hi)).unwrap();
        pmi::On { body: 0, item }
    };
    let edge = |lo, hi| {
        let mut edges = body.edges().map(|e| pmi::Item::Edge(e.id()));
        let item = edges.find(|i| is(i, lo, hi)).unwrap();
        pmi::On { body: 0, item }
    };
    let bottom = face([0.0; 3], [40.0, 30.0, 0.0]);
    let top = face([0.0, 0.0, 12.0], outer);
    let floor = face([10.0, 10.0, 4.0], [20.0, 20.0, 4.0]);
    let ceiling = face([10.0, 10.0, 8.0], [20.0, 20.0, 8.0]);
    let long = edge([0.0; 3], [40.0, 0.0, 0.0]);
    let within = edge([10.0, 10.0, 4.0], [10.0, 10.0, 8.0]);
    let datum = |letters: &str, on| pmi::Datum {
        letters: letters.into(),
        items: vec![on],
    };
    let distance = |from, to, value| {
        let measured = pmi::Measured::Distance {
            location: pmi::Location::Linear,
            from: vec![from],
            to: vec![to],
        };
        pmi::Dimension {
            limits: Some(pmi::Limits::Deviations {
                upper: 0.1,
                lower: -0.1,
            }),
            ..pmi::Dimension::new(measured, value)
        }
    };
    let tolerance = |kind, name: &str, to: &[&str], items| pmi::Tolerance {
        name: name.into(),
        datums: to.iter().map(|l| pmi::DatumRef::new(*l).into()).collect(),
        ..pmi::Tolerance::new(kind, 0.05, items)
    };
    let given = pmi::Pmi {
        datums: vec![datum("A", bottom.clone()), datum("B", long)],
        dimensions: vec![
            distance(bottom, top.clone(), 12.0),
            distance(floor.clone(), ceiling.clone(), 4.0),
        ],
        tolerances: vec![
            tolerance(pmi::ToleranceKind::Flatness, "F1", &[], vec![floor]),
            tolerance(pmi::ToleranceKind::Straightness, "F2", &[], vec![within]),
            tolerance(
                pmi::ToleranceKind::Parallelism,
                "F3",
                &["A", "B"],
                vec![top, ceiling],
            ),
        ],
        ..pmi::Pmi::default()
    };
    let child = |placement| Child::new(0, placement);
    let parts = [
        Part {
            name: "hollow",
            bodies: vec![Body::new("body", &body)],
            pmi: given.clone(),
            ..Part::default()
        },
        Part {
            name: "pair",
            children: vec![
                child(at([100.0, 0.0, 0.0])),
                child(frame([0.0, 50.0, 7.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0])),
            ],
            ..Part::default()
        },
    ];
    let opened = open(&file(&parts, &WriteOptions::default()));
    assert_eq!(opened.import.built.len(), 1, "built once");
    assert_eq!(opened.import.read.products.placed.len(), 2, "placed twice");

    // The part: 14400 - 400 of volume, the void's faces with the block's, two shells.
    let near = |x: f64, y: f64| (x - y).abs() <= 1e-6 * y.abs();
    let m = opened.measured[&0];
    let centre: [f64; 3] = [
        (14400.0 * 20.0 - 400.0 * 15.0) / 14000.0,
        (14400.0 * 15.0 - 400.0 * 15.0) / 14000.0,
        6.0,
    ];
    assert!(
        near(m.volume, 14000.0) && near(m.area, 4080.0 + 360.0),
        "{m:?}"
    );
    assert!(
        m.centroid.iter().zip(centre).all(|(x, y)| near(*x, y)),
        "{m:?}"
    );
    assert_eq!((m.shells, m.closed), (2, true));
    let records = pmi::read(&opened.ex);
    let report = compare(&opened.ex, &opened.found().pmi(&records));
    let said: Vec<(Kind, Outcome)> = report.answers.iter().map(|a| (a.kind, a.outcome)).collect();
    let matches = Outcome::Matches;
    let (records, said): (Vec<_>, Vec<_>) =
        said.into_iter().partition(|a| matches!(a.0, Kind::Pmi(_)));
    let numbers = Count::WRITTEN.map(|count| (Kind::Pmi(count), matches));
    assert_eq!(records, numbers);
    assert_eq!(
        said,
        [
            (Kind::Volume, matches),
            (Kind::Area, matches),
            (Kind::Centre, matches),
            (Kind::BoundingBox, matches),
            // Where each of the two is placed, and what the pair states of its structure.
            (Kind::Centre, matches),
            (Kind::Centre, matches),
            (Kind::Children, matches),
            (Kind::NotionalCentre, matches)
        ]
    );
    assert_eq!(report.outcome(), matches);
    assert_eq!(
        check(
            &opened.ex,
            &read(&opened.ex),
            &opened.parts,
            &opened.measured
        ),
        []
    );

    // The PMI: every record comes back, on the body read.
    let got = pmi::read(&opened.ex);
    assert_eq!(got.skipped, []);
    assert_eq!(got.parts.len(), 1, "one part has PMI: {got:?}");
    assert_eq!(got.partial, []);
    let back = pmi::on_bodies(&got, &opened.import.built).parts.remove(0);
    assert_eq!(back.left, []);
    let back = back.pmi;
    // What each record is on there, by its faces' area and its edges' length, and its datums.
    let on = |items: Vec<pmi::On>, datums: Option<String>| -> Figures {
        let (mut area, mut length) = (0.0, 0.0);
        for i in items {
            let b = &opened.import.built[i.body].body;
            let s = sizes(corners(b, &i.item).into_iter());
            let sides: Vec<f64> = s.into_iter().filter(|x| *x > 1e-9).collect();
            match (i.item, &sides[..]) {
                (pmi::Item::Face(_), [u, v]) => area += u * v,
                (pmi::Item::Edge(_), [l]) => length += l,
                other => panic!("{other:?}"),
            }
        }
        (area, length, datums)
    };
    let mut expected: Vec<Figures> = Vec::new();
    for d in &back.datums {
        expected.push(on(d.items.clone(), None));
    }
    for d in &back.dimensions {
        let pmi::Measured::Distance { from, to, .. } = &d.measured else {
            panic!("{d:?}")
        };
        expected.push(on([&from[..], &to[..]].concat(), None));
    }
    for t in &back.tolerances {
        let letters: Vec<&str> = t
            .datums
            .iter()
            .map(|c| c.references[0].letters.as_str())
            .collect();
        let datums = if letters.is_empty() {
            "none".to_owned()
        } else {
            letters.join(",")
        };
        expected.push(on(t.items.clone(), Some(datums)));
    }
    let mut stated: Vec<Figures> = elements::stated(&opened.ex)
        .stated
        .into_iter()
        .map(|s| {
            (
                s.area.unwrap_or(0.0),
                s.length.unwrap_or(0.0),
                s.datum_references.map(|d| d.to_string()),
            )
        })
        .collect();
    let order = |a: &Figures, b: &Figures| {
        let key = |f: &Figures| (f.0.round(), f.1.round());
        let ((a0, a1), (b0, b1)) = (key(a), key(b));
        a0.total_cmp(&b0)
            .then(a1.total_cmp(&b1))
            .then(a.2.cmp(&b.2))
    };
    stated.sort_by(order);
    expected.sort_by(order);
    let none = || Some("none".to_owned());
    let closed: [Figures; 7] = [
        (0.0, 4.0, none()),
        (0.0, 40.0, None),
        (100.0, 0.0, none()),
        (200.0, 0.0, None),
        (1200.0, 0.0, None),
        (1300.0, 0.0, Some("A,B".to_owned())),
        (2400.0, 0.0, None),
    ];
    for of in [&stated, &expected] {
        assert_eq!(of.len(), closed.len(), "{of:?}");
        for (x, y) in of.iter().zip(&closed) {
            assert!(
                near(x.0, y.0) && near(x.1, y.1) && x.2 == y.2,
                "{x:?} {y:?}"
            );
        }
    }
    // The counts, those of the PMI given.
    let counted: Vec<(Count, u64)> = counts::stated(&opened.ex)
        .stated
        .iter()
        .map(|c| (c.count, c.value))
        .collect();
    assert_eq!(counted, given.counts());
    assert_eq!(counts::check(&opened.ex, &got).mismatches, []);
}

/// [`check`] says of a file what [`compare`] says, but for what it passes over.
#[test]
fn check_gives_the_same_differences() {
    let (parts, measured) = bodies();
    let defined = "#102=CARTESIAN_POINT('centre point',(5.,5.,5.));\n\
                   #103=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(1250.),#40);\n\
                   #104=MEASURE_REPRESENTATION_ITEM('surface area measure',AREA_MEASURE(600.),$);\n";
    let ex = part(&property(13, 5, "#102,#103,#104", defined));
    let differ = compare(&ex, &Found::new(&parts, &measured))
        .answers
        .iter()
        .filter(|a| matches!(a.outcome, Outcome::Differs { .. }))
        .map(|a| a.kind)
        .collect::<Vec<_>>();
    assert_eq!(differ, [Kind::Volume]);
    let old = check(&ex, &read(&ex), &parts, &measured);
    assert_eq!(old.len(), 1);
    assert_eq!(old[0].quantity.name(), Kind::Volume.name());
}

/// The part-level figures the 33 NIST PMI files state and `check` had nothing to say of before
/// [`compare`] (main at 3e3dc893): each still matches. The files (US Government works, fetched
/// by `cargo xtask corpus fetch nist-pmi`, never committed) are read from `SCX_CORPUS_CACHE`;
/// without them the test says so and passes.
#[test]
fn no_nist_value_that_matched_differs() {
    use Kind::{Area, Centre, SheetArea, Volume, WettedArea};
    const MATCHED: [(&str, &[Kind]); 12] = [
        ("nist_ctc_01_asme1_ap203", &[Volume, Area, Centre]),
        ("nist_ctc_01_asme1_ap242-e1", &[Volume, WettedArea, Centre]),
        (
            "nist_ctc_02_asme1_ap242-e2",
            &[Volume, WettedArea, Centre, SheetArea],
        ),
        ("nist_ctc_03_asme1_ap203", &[Volume, Area, Centre]),
        ("nist_ctc_03_asme1_ap242-e2", &[Volume, WettedArea, Centre]),
        ("nist_ctc_05_asme1_ap203", &[Volume, Area, Centre]),
        ("nist_ctc_05_asme1_rd", &[Volume, Centre]),
        ("nist_ftc_06_asme1_ap242-e2", &[Volume, WettedArea, Centre]),
        ("nist_ftc_07_asme1_ap242-e2", &[Volume, Area, Centre]),
        ("nist_ftc_09_asme1_rd", &[Volume, Area, Centre]),
        (
            "nist_stc_08_asme1_ap242-e3",
            &[Volume, WettedArea, Centre, SheetArea],
        ),
        ("nist_stc_10_asme1_ap242-e2", &[Volume, Area, Centre]),
    ];
    let Some(cache) = std::env::var_os("SCX_CORPUS_CACHE") else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST PMI files are not read");
        return;
    };
    let dir = std::path::Path::new(&cache).join("nist-pmi/NIST-PMI-STEP-Files");
    if !dir.is_dir() {
        eprintln!("no NIST PMI files under SCX_CORPUS_CACHE: not read");
        return;
    }
    let mut files = Vec::new();
    for d in ["", "AP203 geometry only", "AP203 with PMI"] {
        let list = std::fs::read_dir(dir.join(d)).unwrap();
        files.extend(
            list.map(|e| e.unwrap().path())
                .filter(|p| p.extension().is_some_and(|x| x == "stp")),
        );
    }
    assert_eq!(files.len(), 33, "{files:?}");
    files.sort();
    let (mut seen, mut items, mut boxes) = (0, 0, 0);
    for f in &files {
        let text = std::fs::read_to_string(f).unwrap();
        if read(&scx_p21::parse(&text).unwrap().exchange).is_empty() {
            continue; // nothing stated of a part: nothing matched, and the body need not be built
        }
        let name = f.file_stem().unwrap().to_string_lossy();
        let report = open(&text).compare();
        let of_parts = |a: &&Answer| matches!(a.on, On::Part(_));
        for a in &report.answers {
            eprintln!("{name}: {a}");
            assert!(!matches!(a.outcome, Outcome::Differs { .. }), "{name}: {a}");
        }
        items += report
            .answers
            .iter()
            .filter(|a| matches!(a.on, On::Aspect(_)) && a.outcome == Outcome::Matches)
            .count();
        let boxed = |a: &&Answer| a.kind == Kind::BoundingBox && a.outcome == Outcome::Matches;
        boxes += report.answers.iter().filter(boxed).count();
        for (_, kinds) in MATCHED.iter().filter(|m| m.0 == name) {
            for kind in *kinds {
                let a = report
                    .answers
                    .iter()
                    .filter(of_parts)
                    .find(|a| a.kind == *kind);
                assert_eq!(a.unwrap().outcome, Outcome::Matches, "{name} {kind:?}");
                seen += 1;
            }
        }
    }
    assert_eq!(seen, 37);
    eprintln!("{items} values of items match, {boxes} boxes");
}

/// A property is a geometric validation property by its name or, where that is of what is checked,
/// by its description, whatever the case and the spaces about it: a volume of 1000 mm³ matches and
/// one of 2000 mm³ differs either way, for each reader of one.
#[test]
fn a_property_described_as_a_check_is_judged_like_one_named_so() {
    let (parts, measured) = bodies();
    let is = "'geometric validation property'";
    for (name, description) in [
        (is, "''"),
        (is, "$"),
        (is, "'volume of #20'"),
        ("'volume of #20'", is),
        ("''", is),
        ("$", is),
        ("'volume of #20'", "'  Geometric Validation PROPERTY '"),
    ] {
        for (v, outcome) in [
            (1000.0, Outcome::Matches),
            (
                2000.0,
                Outcome::Differs {
                    stated: Value::Number(2000.0),
                    found: Value::Number(1000.0),
                },
            ),
        ] {
            let what = format!("{name}, {description}: {v}");
            let volume = format!(
                "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({v:?}),#40);\n"
            );
            let of = format!("({name},{description},");
            let ex = part(&property(13, 5, "#102", &volume).replace(&format!("({is},'',"), &of));
            let report = compare(&ex, &Found::new(&parts, &measured));
            let on = On::Part(12);
            assert_eq!(stated(&report), [(on, Kind::Volume, outcome)], "{what}");
            assert_eq!(report.answers[0].property, Some(100), "{what}");
            let read = read(&ex);
            let quantities: Vec<_> = read.iter().map(|s| s.quantity).collect();
            assert_eq!(quantities, [Quantity::Volume(v)], "{what}");
            let off = check(&ex, &read, &parts, &measured);
            assert_eq!(off.len(), usize::from(v > 1500.0), "{what}: {off:?}");
            assert_eq!(needed(&ex, &parts, None), [0, 1], "{what}");
        }
    }
}

/// Where the name and the description are each of a kind of validation property the name decides,
/// and a text that only has a kind's in it is of none.
#[test]
fn a_property_of_two_kinds_is_what_its_name_says() {
    let (parts, measured) = bodies();
    let volume = "#102=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE(2000.),#40);\n";
    let kinds = |name: &str, description: &str| {
        let of = format!("('{name}','{description}',");
        let text = property(13, 5, "#102", volume);
        let ex = part(&text.replace("('geometric validation property','',", &of));
        let report = compare(&ex, &Found::new(&parts, &measured));
        let kinds: Vec<Kind> = stated(&report).iter().map(|a| a.1).collect();
        (kinds, read(&ex).len(), needed(&ex, &parts, None).len())
    };
    let geometric = "geometric validation property";
    for other in ["assembly", "tessellated", "attribute", "pmi", "composite"] {
        let other = format!("{other} validation property");
        assert_eq!(kinds(geometric, &other), (vec![Kind::Volume], 1, 2));
        let (of_other, read, needed) = kinds(&other, geometric);
        assert!(!of_other.contains(&Kind::Volume), "{other}: {of_other:?}");
        assert_eq!((read, needed), (0, 0), "{other}");
    }
    for text in [
        "a geometric validation property",
        "geometric validation property of #20",
        "geometric validation",
        "",
    ] {
        assert_eq!(kinds("volume of #20", text), (vec![], 0, 0), "{text}");
    }
}

/// NIST `stc_09` in small: a solid in a file in inches, stated through a shape aspect by properties
/// that only their descriptions call checks. Its centre is in inches, as its context says, and
/// matches. Its volume is counted in cubic inches: in that unit it matches, and called cubic
/// millimetres, as `stc_09` has it, it differs. The file's unit is taken at its word.
#[test]
fn a_volume_in_cubic_inches_called_cubic_millimetres_differs() {
    let (parts, measured) = bodies();
    // The cube of 1000 mm³ about (5, 5, 5).
    let stated_volume = 1000.0 / (25.4 * 25.4 * 25.4);
    let c = 5.0 / 25.4;
    for (unit, differs) in [(40, true), (54, false)] {
        let ex = part(&format!(
            "#50=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#1);\n\
             #51=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
             #52=( CONVERSION_BASED_UNIT('INCH',#50) LENGTH_UNIT() NAMED_UNIT(#51) );\n\
             #53=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#52)) REPRESENTATION_CONTEXT('','3D') );\n\
             #54=DERIVED_UNIT((#55));\n#55=DERIVED_UNIT_ELEMENT(#52,3.);\n\
             #60=SHAPE_ASPECT('','solid #20',#13,.F.);\n\
             #61=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#60,#30,#20);\n\
             #70=MEASURE_REPRESENTATION_ITEM('volume measure',VOLUME_MEASURE({stated_volume:?}),#{unit});\n\
             #71=REPRESENTATION('volume',(#70),#53);\n\
             #72=PROPERTY_DEFINITION('volume of #20','geometric validation property',#60);\n\
             #73=PROPERTY_DEFINITION_REPRESENTATION(#72,#71);\n\
             #80=CARTESIAN_POINT('centre point',({c:?},{c:?},{c:?}));\n\
             #81=REPRESENTATION('centroid',(#80),#53);\n\
             #82=PROPERTY_DEFINITION('centroid of #20','geometric validation property',#60);\n\
             #83=PROPERTY_DEFINITION_REPRESENTATION(#82,#81);\n"
        ));
        assert_eq!(needed(&ex, &parts, None), [0]);
        let report = compare(&ex, &Found::new(&parts, &measured));
        let [(on, Kind::Volume, volume), (of, Kind::Centre, centre)] = stated(&report)[..] else {
            panic!("#{unit}: {report:?}")
        };
        assert_eq!((on, of), (On::Aspect(60), On::Aspect(60)));
        assert_eq!(centre, Outcome::Matches, "#{unit}");
        assert_eq!(
            matches!(volume, Outcome::Differs { .. }),
            differs,
            "#{unit}: {volume:?}"
        );
        assert_eq!(volume == Outcome::Matches, !differs, "#{unit}: {volume:?}");
        // What is stated of an aspect is none of the part's own figures.
        assert_eq!(read(&ex), []);
    }
}

/// The 331 values NIST `stc_09` states, each described as a check. The solid's centre and box match.
/// Its volume and area differ: they are consistent with inch values labelled as millimetres (the file
/// calls the units `CUBIC MILLIMETRE` and `SQUARE MILLIMETRE`). The other 327 are of the curves of its
/// drawing, which are no edges, and are said not to be checked. Read from `SCX_CORPUS_CACHE`, as
/// [`no_nist_value_that_matched_differs`] does.
#[test]
fn what_nist_stc_09_describes_as_checks_is_compared() {
    let file = std::env::var_os("SCX_CORPUS_CACHE").map(|cache| {
        std::path::Path::new(&cache)
            .join("nist-pmi/NIST-PMI-STEP-Files/nist_stc_09_asme1_ap242-e3.stp")
    });
    let Some(file) = file.filter(|f| f.is_file()) else {
        eprintln!("no NIST PMI files under SCX_CORPUS_CACHE: not read");
        return;
    };
    let report = open(&std::fs::read_to_string(file).unwrap()).compare();
    let of_items = report.answers.iter();
    let of_items: Vec<_> = of_items.filter(|a| matches!(a.on, On::Aspect(_))).collect();
    assert_eq!(of_items.len(), 1 + 1 + 110 + 110 + 109);
    let mut matched = Vec::new();
    for a in of_items {
        match (a.kind, a.outcome) {
            (kind, Outcome::Matches) => matched.push(kind),
            (Kind::Volume | Kind::Area, Outcome::Differs { stated, found }) => {
                let (Value::Number(stated), Value::Number(found)) = (stated, found) else {
                    panic!("{a}")
                };
                let inch = if a.kind == Kind::Volume {
                    25.4 * 25.4 * 25.4
                } else {
                    25.4 * 25.4
                };
                assert!((found / (stated * inch) - 1.0).abs() < 2e-4, "{a}");
            }
            (_, Outcome::NotChecked { why }) => assert!(matches!(why, Why::Item { .. }), "{a}"),
            _ => panic!("{a}"),
        }
    }
    matched.sort();
    let mut both = [Kind::Centre, Kind::BoundingBox];
    both.sort();
    assert_eq!(matched, both);
}
