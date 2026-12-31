// Written for solidcorex. Apache-2.0.
//! Measured results read with the requirements they answer. The documents are written here, by
//! hand, element by element.

use std::f64::consts::PI;

use scx_num::error::ErrorKind;
use scx_p21::units::Units;
use scx_qif::read::{
    Characteristic, Malformed, Measurement, PlanReference, Quantity, ReadError, ReadOptions,
    Reference, Results, Skipped, Status, Unreadable,
};

use crate::model::{kept, uuid};

mod choices;
mod devices;
mod items;
mod plan;
mod studies;

fn results(bytes: &[u8]) -> Result<Results, ReadError> {
    scx_qif::read::results(bytes, &ReadOptions::default())
}

const OWN: &str = "11111111-2222-4333-8444-555555555555";
const PLAN: &str = "aaaaaaaa-BBBB-4ccc-8ddd-eeeeeeeeeeee";

const MM: &str = "<PrimaryUnits>
  <AngularUnit><SIUnitName>radian</SIUnitName><UnitName>radian</UnitName></AngularUnit>
  <LinearUnit><SIUnitName>meter</SIUnitName><UnitName>mm</UnitName>
    <UnitConversion><Factor>0.001</Factor></UnitConversion></LinearUnit>
</PrimaryUnits>";

/// A document with these units, characteristics and measured characteristics.
fn text(units: &str, before: &str, characteristics: &str, measured: &str) -> String {
    format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="999">
<QPId>{OWN}</QPId>{before}
<FileUnits>{units}</FileUnits>
{characteristics}
<Results><MeasurementResultsSet n="1"><MeasurementResults id="900">
<ThisResultsInstanceQPId>
  12345678-1234-4234-8234-123456789abc
</ThisResultsInstanceQPId>
{measured}
<InspectionStatus><InspectionStatusEnum>PASS</InspectionStatusEnum></InspectionStatus>
</MeasurementResults></MeasurementResultsSet></Results>
</QIFDocument>
"#
    )
}

/// Two diameters, a flatness and an angle with their items 101 to 104.
fn characteristics() -> String {
    let of = |kind: &str, d: u32, allowed: &str, mark: &str, rest: &str, own: &str| {
        [
            format!(
                "<{kind}CharacteristicDefinition id=\"{d}\">{allowed}</{kind}CharacteristicDefinition>"
            ),
            format!(
                "<{kind}CharacteristicNominal id=\"{}\"><CharacteristicDefinitionId>{d}\
                 </CharacteristicDefinitionId>{mark}{rest}</{kind}CharacteristicNominal>",
                d + 50
            ),
            format!(
                "<{kind}CharacteristicItem id=\"{}\">{own}<CharacteristicNominalId>{}\
                 </CharacteristicNominalId></{kind}CharacteristicItem>",
                d + 100,
                d + 50
            ),
        ]
    };
    let mark = |d: &str, k: Option<usize>| {
        let u = k.map_or(String::new(), |k| format!("<UUID>{}</UUID>", uuid(k)));
        format!(
            "<CharacteristicDesignator><Designator>{d}</Designator>{u}</CharacteristicDesignator>"
        )
    };
    let free = "<NonTolerance>MEASURED</NonTolerance>";
    let all = [
        of("Diameter", 1, free, &mark("5", Some(1)), "", ""),
        of(
            "Diameter",
            2,
            free,
            &mark("6", Some(2)),
            "",
            &mark("6.1", None),
        ),
        of(
            "Flatness",
            3,
            "<ToleranceValue>0.1</ToleranceValue>",
            "",
            "",
            "",
        ),
        of(
            "AngleBetween",
            4,
            free,
            "",
            "<AnalysisMode>THREEDIMENSIONAL</AnalysisMode>",
            "",
        ),
    ];
    let list = |k: usize, name: &str| {
        let items: String = all.iter().map(|a| a[k].as_str()).collect();
        format!("<{name} n=\"4\">{items}</{name}>")
    };
    format!(
        "<Characteristics><FormalStandardId>800</FormalStandardId>{}{}{}</Characteristics>",
        list(0, "CharacteristicDefinitions"),
        list(1, "CharacteristicNominals"),
        list(2, "CharacteristicItems")
    )
}

const STANDARD: &str = "<StandardsDefinitions n=\"1\"><Standard id=\"800\"><Organization>\
    <StandardsOrganizationEnum>ISO</StandardsOrganizationEnum></Organization>\
    <Designator>ISO 1101</Designator></Standard></StandardsDefinitions>";

fn measured(kind: &str, id: u32, status: &str, item: &str, values: &str) -> String {
    format!(
        "<{kind}CharacteristicMeasurement id=\"{id}\"><Status><CharacteristicStatusEnum>{status}\
         </CharacteristicStatusEnum></Status>{item}{values}</{kind}CharacteristicMeasurement>"
    )
}

fn item(id: u32) -> String {
    format!("<CharacteristicItemId>{id}</CharacteristicItemId>")
}

fn all(measurements: &[String]) -> String {
    format!(
        "<MeasuredCharacteristics><CharacteristicMeasurements n=\"{}\">{}\
         </CharacteristicMeasurements></MeasuredCharacteristics>",
        measurements.len(),
        measurements.concat()
    )
}

fn read(name: &str, text: String) -> Results {
    results(kept(name, text).as_bytes()).unwrap()
}

fn one(r: &Results) -> &[Measurement] {
    assert_eq!(r.sets.len(), 1);
    &r.sets[0].measurements
}

const fn here(id: u32) -> Reference {
    Reference { document: None, id }
}

/// Each measured value comes with its verdict and with the designator and identifier its
/// requirement was given.
#[test]
fn a_measured_value_has_the_identifier_of_its_requirement() {
    let r = read(
        "results",
        text(
            MM,
            STANDARD,
            &characteristics(),
            &all(&[
                measured(
                    "Diameter",
                    201,
                    "PASS",
                    &item(101),
                    "<Value combinedUncertainty=\"0.002\">8.013</Value>",
                ),
                measured("Diameter", 202, "FAIL", &item(102), "<Value>+7.5</Value>"),
                measured(
                    "Flatness",
                    203,
                    "PASS",
                    &item(103),
                    "<MaxValue>0.09</MaxValue><MinValue>0.01</MinValue>",
                ),
                measured(
                    "AngleBetween",
                    204,
                    "NOT_ANALYZED",
                    &item(104),
                    "<Value>1.57</Value>",
                ),
            ]),
        ),
    );
    assert_eq!(r.document.as_str(), OWN);
    assert_eq!(r.skipped, []);
    assert_eq!(r.sets[0].id, 900);
    let own = r.sets[0].uuid.as_ref().unwrap().as_str();
    assert_eq!(own, "12345678-1234-4234-8234-123456789abc");
    let [a, b, c, d] = one(&r) else {
        panic!("{r:?}")
    };
    assert_eq!((a.id, a.kind.as_str()), (201, "Diameter"));
    assert_eq!((a.quantity, &a.status), (Quantity::Length, &Status::Pass));
    assert_eq!((a.value, a.uncertainty), (Some(8.013), Some(0.002)));
    assert_eq!(a.requirement.uuid, Some(uuid(1)));
    assert_eq!(a.requirement.designator.as_deref(), Some("5"));
    assert_eq!(a.requirement.item, here(101));
    assert_eq!(a.requirement.nominal, Some(here(51)));
    // The item's own designator is the closer one; the identifier is the requirement's.
    assert_eq!((b.value, &b.status), (Some(7.5), &Status::Fail));
    assert_eq!(b.requirement.designator.as_deref(), Some("6.1"));
    assert_eq!(b.requirement.uuid, Some(uuid(2)));
    assert_eq!((c.value, c.max, c.min), (None, Some(0.09), Some(0.01)));
    assert_eq!(
        (&c.requirement.uuid, &c.requirement.designator),
        (&None, &None)
    );
    assert_eq!((d.quantity, d.value), (Quantity::Angle, Some(1.57)));
    assert_eq!(d.status, Status::NotAnalyzed);
}

/// Results that refer to a plan in another document name that document and the number there.
#[test]
fn a_requirement_in_another_document_is_named_by_both() {
    let before = format!(
        "<ExternalQIFReferences n=\"1\"><ExternalQIFDocument id=\"7\"><QPId>{PLAN}</QPId>\
         <URI>plan.qif</URI></ExternalQIFDocument></ExternalQIFReferences>{STANDARD}"
    );
    // The first measurement names an item of the plan; the second an item here for a nominal of
    // the plan.
    let characteristics = format!(
        "<Characteristics><FormalStandardId>800</FormalStandardId>\
         <CharacteristicDefinitions n=\"1\"><DiameterCharacteristicDefinition id=\"1\">\
         <NonTolerance>MEASURED</NonTolerance></DiameterCharacteristicDefinition>\
         </CharacteristicDefinitions><CharacteristicNominals n=\"1\">\
         <DiameterCharacteristicNominal id=\"2\"><CharacteristicDefinitionId>1\
         </CharacteristicDefinitionId></DiameterCharacteristicNominal></CharacteristicNominals>\
         <CharacteristicItems n=\"1\"><DiameterCharacteristicItem id=\"3\">\
         <CharacteristicDesignator><Designator>9</Designator><UUID>{}</UUID>\
         </CharacteristicDesignator><CharacteristicNominalId xId=\"44\">7\
         </CharacteristicNominalId></DiameterCharacteristicItem></CharacteristicItems>\
         </Characteristics>",
        uuid(9)
    );
    let r = read(
        "results_external",
        text(
            MM,
            &before,
            &characteristics,
            &all(&[
                measured(
                    "Diameter",
                    201,
                    "PASS",
                    "<CharacteristicItemId xId=\"55\">7</CharacteristicItemId>",
                    "<Value>8</Value>",
                ),
                measured("Diameter", 202, "PASS", &item(3), "<Value>8</Value>"),
            ]),
        ),
    );
    let there = |id| Reference {
        document: Some(scx_qif::Uuid::new(PLAN).unwrap()),
        id,
    };
    let [a, b] = one(&r) else { panic!("{r:?}") };
    assert_eq!(a.requirement.item, there(55));
    assert_eq!(a.requirement.nominal, None);
    assert_eq!(a.requirement.nominal_path, None);
    assert_eq!(b.requirement.item, here(3));
    assert_eq!(b.requirement.nominal, Some(there(44)));
    assert_eq!(b.requirement.nominal_path, None);
    assert_eq!(b.requirement.uuid, Some(uuid(9)));
}

/// Two position items with their own references. Neither external document is supplied.
fn positions(first: &str, second: &str, measurements: &[String]) -> String {
    let before = format!(
        r#"<ExternalQIFReferences n="2">
          <ExternalQIFDocument id="7"><QPId>{}</QPId><URI>assembly.qif</URI></ExternalQIFDocument>
          <ExternalQIFDocument id="8"><QPId>{PLAN}</QPId></ExternalQIFDocument>
        </ExternalQIFReferences>{STANDARD}"#,
        uuid(7)
    );
    let characteristics = format!(
        r#"<Characteristics><FormalStandardId>800</FormalStandardId>
        <CharacteristicDefinitions n="1"><PositionCharacteristicDefinition id="25">
          <ToleranceValue>0.100</ToleranceValue><MaterialCondition>NONE</MaterialCondition>
          <ZoneShape><DiametricalZone/></ZoneShape>
        </PositionCharacteristicDefinition></CharacteristicDefinitions>
        <CharacteristicNominals n="1"><PositionCharacteristicNominal id="55">
          <CharacteristicDefinitionId>25</CharacteristicDefinitionId>
        </PositionCharacteristicNominal></CharacteristicNominals>
        <CharacteristicItems n="2">
          <PositionCharacteristicItem id="101">{first}</PositionCharacteristicItem>
          <PositionCharacteristicItem id="102">{second}</PositionCharacteristicItem>
        </CharacteristicItems></Characteristics>"#
    );
    text(MM, &before, &characteristics, &all(measurements))
}

/// Two occurrences of nominal 55. The item determines the path, in either measurement order.
#[test]
fn each_item_keeps_its_own_path_to_the_same_nominal() {
    let mut list = [
        measured("Position", 202, "FAIL", &item(102), "<Value>0.102</Value>"),
        measured("Position", 201, "PASS", &item(101), "<Value>0.060</Value>"),
    ];
    let mut expected = [(202, 102, 0.102, 72), (201, 101, 0.060, 71)];
    for name in ["nominal_paths", "nominal_paths_reversed"] {
        let r = read(
            name,
            positions(
                r#"<CharacteristicNominalId asmPathId="7" asmPathXId="71">55</CharacteristicNominalId>"#,
                r#"<CharacteristicNominalId asmPathId="7" asmPathXId="72">55</CharacteristicNominalId>"#,
                &list,
            ),
        );
        assert_eq!(r.skipped, []);
        assert!(r.components.is_empty());
        assert_eq!(one(&r).len(), expected.len());
        for (m, (id, item, value, path)) in one(&r).iter().zip(expected) {
            assert_eq!((m.id, m.value, m.component), (id, Some(value), None));
            assert_eq!(m.requirement.item, here(item));
            assert_eq!(m.requirement.nominal, Some(here(55)));
            assert_eq!(
                m.requirement.nominal_path,
                Some(Reference {
                    document: Some(uuid(7)),
                    id: path,
                })
            );
        }
        list.reverse();
        expected.reverse();
    }
}

/// The nominal is in document 8. Its path may be here or in a third document.
#[test]
fn the_nominal_and_its_path_name_their_documents_independently() {
    let list = [101, 102].map(|i| measured("Position", i + 100, "PASS", &item(i), ""));
    let t = positions(
        r#"<CharacteristicNominalId xId="44" asmPathId="71">8</CharacteristicNominalId>"#,
        r#"<CharacteristicNominalId xId="44" asmPathId="7" asmPathXId="72">8</CharacteristicNominalId>"#,
        &list,
    );
    let r = results(t.as_bytes()).unwrap();
    assert_eq!(r.skipped, []);
    let [a, b] = one(&r) else { panic!("{r:?}") };
    for m in [a, b] {
        assert_eq!(
            m.requirement.nominal,
            Some(Reference {
                document: Some(scx_qif::Uuid::new(PLAN).unwrap()),
                id: 44,
            })
        );
    }
    assert_eq!(a.requirement.nominal_path, Some(here(71)));
    assert_eq!(
        b.requirement.nominal_path,
        Some(Reference {
            document: Some(uuid(7)),
            id: 72,
        })
    );
}

/// A bad path is named for each affected measurement. Neither a bad nor an absent path
/// borrows the measured part's place in the assembly.
#[test]
fn a_bad_nominal_path_leaves_the_value_and_the_part_alone() {
    let list = [(201, 101), (202, 102), (203, 101)].map(|(id, i)| {
        let on = format!("{}<ActualComponentId>951</ActualComponentId>", item(i));
        measured("Position", id, "PASS", &on, "<Value>0.060</Value>")
    });
    for bad in [
        r#"asmPathXId="71""#,
        r#"asmPathId="99" asmPathXId="71""#,
        r#"asmPathId="""#,
        r#"asmPathId="0""#,
        r#"asmPathId="bad" asmPathXId="71""#,
        r#"asmPathId="7" asmPathXId="""#,
        r#"asmPathId="7" asmPathXId="01""#,
        r#"asmPathId="7" asmPathXId="4294967296""#,
    ] {
        let t = positions(
            &format!("<CharacteristicNominalId {bad}>55</CharacteristicNominalId>"),
            "<CharacteristicNominalId>55</CharacteristicNominalId>",
            &list,
        )
        .replacen(
            "</Results>",
            r#"<ActualComponentSets n="1"><ActualComponentSet n="1">
              <ActualComponent id="951"><AsmPathId>12</AsmPathId></ActualComponent>
            </ActualComponentSet></ActualComponentSets></Results>"#,
            1,
        );
        let r = results(t.as_bytes()).unwrap();
        assert_eq!(r.components[0].path, Some(here(12)));
        assert_eq!(one(&r).len(), 3);
        for m in one(&r) {
            assert_eq!((m.component, m.value), (Some(951), Some(0.060)));
            assert_eq!(m.requirement.nominal, Some(here(55)));
            assert_eq!(m.requirement.nominal_path, None, "{bad}");
        }
        assert_eq!(
            r.skipped,
            [201, 203].map(|measurement| Skipped::NominalPath {
                set: 900,
                measurement,
            }),
            "{bad}"
        );
    }
}

/// Two numbers of one document are that document. Two documents under one number are refused:
/// which of them a path is in, the file does not say.
#[test]
fn a_path_is_in_the_one_document_its_number_names() {
    let list = [101, 102].map(|i| measured("Position", i + 100, "PASS", &item(i), ""));
    let t = positions(
        r#"<CharacteristicNominalId asmPathId="7" asmPathXId="71">55</CharacteristicNominalId>"#,
        r#"<CharacteristicNominalId asmPathId="8" asmPathXId="71">55</CharacteristicNominalId>"#,
        &list,
    );
    let one_twice = t.replacen(PLAN, uuid(7).as_str(), 1);
    let r = results(one_twice.as_bytes()).unwrap();
    assert_eq!(r.skipped, []);
    let there = Some(Reference {
        document: Some(uuid(7)),
        id: 71,
    });
    let paths: Vec<_> = one(&r)
        .iter()
        .map(|m| &m.requirement.nominal_path)
        .collect();
    assert_eq!(paths, [&there, &there]);

    let two = t.replacen(
        "<ExternalQIFDocument id=\"8\">",
        "<ExternalQIFDocument id=\"7\">",
        1,
    );
    let e = results(two.as_bytes()).unwrap_err();
    assert_eq!(e.name(), "qif_repeated_id");
}

/// Looking at a long path attribute again counts against the shared item's work limit.
#[test]
fn repeated_looks_at_a_long_nominal_path_are_bounded() {
    let list =
        [201, 202].map(|i| measured("Position", i, "PASS", &item(101), "<Value>0.060</Value>"));
    let t = positions(
        &format!(
            r#"<CharacteristicNominalId asmPathId="7" asmPathXId="{}">55</CharacteristicNominalId>"#,
            "1".repeat(1024)
        ),
        "<CharacteristicNominalId>55</CharacteristicNominalId>",
        &list,
    );
    let mut options = ReadOptions::default();
    options.limits.work = 32;
    let r = scx_qif::read::results(t.as_bytes(), &options).unwrap();
    let [m] = one(&r) else { panic!("{r:?}") };
    assert_eq!((m.id, m.value), (201, Some(0.060)));
    assert_eq!(m.requirement.nominal_path, None);
    assert_eq!(
        r.skipped,
        [
            Skipped::NominalPath {
                set: 900,
                measurement: 201
            },
            Skipped::Measurement {
                set: 900,
                id: Some(202),
                why: Unreadable::Limit
            },
        ]
    );
}

/// Values are given in mm and radians whatever the document's units: a PMI unit goes before the
/// primary one, and a unit a value names before both.
#[test]
fn values_come_in_millimetres_and_radians() {
    let units = "<PrimaryUnits>
        <AngularUnit><SIUnitName>radian</SIUnitName><UnitName>radian</UnitName></AngularUnit>
        <PMIAngularUnit><SIUnitName>radian</SIUnitName><UnitName>degree</UnitName>
          <UnitConversion><Factor>0.017453292519943</Factor></UnitConversion></PMIAngularUnit>
        <LinearUnit><SIUnitName>meter</SIUnitName><UnitName>m</UnitName></LinearUnit>
        <PMILinearUnit><SIUnitName>meter</SIUnitName><UnitName>inch</UnitName>
          <UnitConversion><Factor>0.0254</Factor></UnitConversion></PMILinearUnit>
      </PrimaryUnits><OtherUnits n=\"1\">
        <LinearUnit><SIUnitName>meter</SIUnitName><UnitName>um</UnitName>
          <UnitConversion><Factor>0.000001</Factor></UnitConversion></LinearUnit>
      </OtherUnits>";
    let r = read(
        "results_units",
        text(
            units,
            STANDARD,
            &characteristics(),
            &all(&[
                measured("Diameter", 201, "PASS", &item(101), "<Value>2</Value>"),
                measured(
                    "Diameter",
                    202,
                    "PASS",
                    &item(102),
                    "<Value linearUnit=\"m\">0.5</Value>",
                ),
                measured(
                    "Flatness",
                    203,
                    "PASS",
                    &item(103),
                    "<Value linearUnit=\"um\" combinedUncertainty=\"1\">12</Value>",
                ),
                measured(
                    "AngleBetween",
                    204,
                    "PASS",
                    &item(104),
                    "<Value>180</Value>",
                ),
            ]),
        ),
    );
    let values: Vec<f64> = one(&r).iter().map(|m| m.value.unwrap()).collect();
    for (v, truth) in values.iter().zip([50.8, 500.0, 0.012, PI]) {
        assert!(
            (v - truth).abs() <= 1e-15 * truth.abs() * 4.0,
            "{v} {truth}"
        );
    }
    assert!((one(&r)[2].uncertainty.unwrap() - 0.001).abs() < 1e-18);
}

/// The schema scales the lengths of `Product` and `Features` alone: what was measured is what it
/// says, whatever the product's `ScaleCoefficient`.
#[test]
fn a_products_scale_is_not_the_results() {
    let of = |product: &str| {
        let values = "<Value>8.01</Value>";
        let m = all(&[measured("Diameter", 201, "PASS", &item(101), values)]);
        results(text(MM, &format!("{STANDARD}{product}"), &characteristics(), &m).as_bytes())
            .unwrap()
    };
    let scale = "<Product><Header><ScaleCoefficient>2</ScaleCoefficient></Header></Product>";
    let (one, two) = (of(""), of(scale));
    assert_eq!(one.sets, two.sets);
    assert_eq!(self::one(&two)[0].value, Some(8.01));
}

/// Every verdict of the schema and a document's own.
#[test]
fn every_verdict_is_read() {
    let verdicts = [
        ("PASS", Status::Pass),
        ("FAIL", Status::Fail),
        ("REWORK", Status::Rework),
        ("SYSERROR", Status::SystemError),
        ("INDETERMINATE", Status::Indeterminate),
        ("NOT_ANALYZED", Status::NotAnalyzed),
        ("BASIC_OR_TED", Status::Basic),
        ("UNDEFINED", Status::Undefined),
    ];
    let mut list: Vec<String> = verdicts
        .iter()
        .zip(201..)
        .map(|((word, _), id)| measured("Diameter", id, word, &item(101), ""))
        .collect();
    list.push(
        "<DiameterCharacteristicMeasurement id=\"300\"><Status><OtherCharacteristicStatus>on hold\
         </OtherCharacteristicStatus></Status><CharacteristicItemId>101</CharacteristicItemId>\
         </DiameterCharacteristicMeasurement>"
            .to_owned(),
    );
    let r = read(
        "results_verdicts",
        text(MM, STANDARD, &characteristics(), &all(&list)),
    );
    let read: Vec<&Status> = one(&r).iter().map(|m| &m.status).collect();
    let other = Status::Other("on hold".to_owned());
    let want: Vec<&Status> = verdicts.iter().map(|v| &v.1).chain([&other]).collect();
    assert_eq!(read, want);
    assert!(one(&r).iter().all(|m| m.value.is_none()));
}

/// What is not read is named, and the rest is read. A binary point set is passed over whole.
#[test]
fn what_is_not_read_is_named() {
    let odd = [
        measured("Diameter", 201, "PASS", &item(101), "<Value>8</Value>"),
        measured("Diameter", 202, "PASS", &item(777), "<Value>8</Value>"),
        measured("Diameter", 203, "PASS", &item(51), "<Value>8</Value>"),
        measured("Diameter", 204, "PASS", &item(101), "<Value>NaN</Value>"),
        measured("Diameter", 205, "PASS", &item(101), "<Value>1e999</Value>"),
        measured(
            "Diameter",
            206,
            "PASS",
            &item(101),
            "<Value linearUnit=\"furlong\">8</Value>",
        ),
        measured("Diameter", 207, "MAYBE", &item(101), ""),
        measured(
            "UserDefinedMass",
            208,
            "PASS",
            &item(101),
            "<Value>8</Value>",
        ),
        measured(
            "Diameter",
            209,
            "PASS",
            "<CharacteristicItemId xId=\"1\">6</CharacteristicItemId>",
            "",
        ),
        measured("Diameter", 210, "PASS", "", ""),
        measured("Diameter", 0, "PASS", &item(101), ""),
    ];
    // Without the last, whose number no id can be: that is refused below.
    let points = "<MeasuredFeatures n=\"1\"><PointFeatureMeasurement id=\"890\"/></MeasuredFeatures>\
        <MeasuredPointSets n=\"1\"><MeasuredPointSet id=\"891\"><PointsBinary count=\"2\">AAAA\
        </PointsBinary></MeasuredPointSet></MeasuredPointSets>";
    let body = format!("{points}{}", all(&odd[..10]));
    let r = results(text(MM, STANDARD, &characteristics(), &body).as_bytes()).unwrap();
    assert_eq!(one(&r).len(), 1);
    let part = |name: &str| Skipped::Part {
        set: Some(900),
        name: name.to_owned(),
        of: vec![],
    };
    let m = |id, why| Skipped::Measurement {
        set: 900,
        id: Some(id),
        why,
    };
    assert_eq!(
        r.skipped,
        [
            part("MeasuredFeatures"),
            part("MeasuredPointSets"),
            m(
                202,
                Unreadable::Dangling(Characteristic::Item, Some(here(777)))
            ),
            m(
                203,
                Unreadable::Dangling(Characteristic::Item, Some(here(51)))
            ),
            m(204, Unreadable::Number),
            m(205, Unreadable::Number),
            m(206, Unreadable::Unit),
            m(207, Unreadable::Status("MAYBE".to_owned())),
            m(208, Unreadable::Kind("UserDefinedMass".to_owned())),
            m(209, Unreadable::Dangling(Characteristic::Item, None)),
            m(210, Unreadable::Missing("CharacteristicItemId")),
        ]
    );
    let e = results(text(MM, STANDARD, &characteristics(), &all(&odd[10..])).as_bytes());
    assert!(matches!(
        e,
        Err(ReadError::Malformed {
            what: Malformed::Id,
            ..
        })
    ));
}

/// A length without a stated unit has no value in mm.
#[test]
fn a_value_without_a_unit_is_not_guessed() {
    let angles =
        "<PrimaryUnits><AngularUnit><UnitName>radian</UnitName></AngularUnit></PrimaryUnits>";
    let list = [
        measured("Diameter", 201, "PASS", &item(101), "<Value>8</Value>"),
        measured("AngleBetween", 202, "PASS", &item(104), "<Value>1</Value>"),
        // A verdict alone needs none.
        measured("Diameter", 203, "PASS", &item(101), ""),
    ];
    let r = read(
        "results_no_unit",
        text(angles, STANDARD, &characteristics(), &all(&list)),
    );
    assert_eq!(one(&r).len(), 2);
    assert_eq!(
        r.skipped,
        [Skipped::Measurement {
            set: 900,
            id: Some(201),
            why: Unreadable::Unit
        }]
    );
    // The caller may know. What the document states wins.
    let inches_and_turns = Units {
        len: 25.4,
        ang: 2.0 * PI,
    };
    let bytes = text(angles, STANDARD, &characteristics(), &all(&list));
    let mut options = ReadOptions::default();
    options.assume_units = Some(inches_and_turns);
    let r = scx_qif::read::results(bytes.as_bytes(), &options).unwrap();
    let values: Vec<_> = one(&r).iter().map(|m| m.value).collect();
    assert_eq!(values, [Some(8.0 * 25.4), Some(1.0), None]);
}

#[test]
fn a_document_that_is_wrong_is_refused_by_name() {
    let good = text(
        MM,
        STANDARD,
        &characteristics(),
        &all(&[measured("Diameter", 201, "PASS", &item(101), "")]),
    );
    assert!(results(good.as_bytes()).is_ok());
    let change = |from: &str, to: &str| {
        assert!(good.contains(from), "{from}");
        results(good.replacen(from, to, 1).as_bytes()).unwrap_err()
    };
    for (e, name, kind) in [
        (change("qif3", "qif2"), "qif_not_qif", ErrorKind::Refused),
        (change("QIFDocument", "Q"), "end_tag", ErrorKind::Refused),
        (
            change("versionQIF=\"3.0.0\"", "versionQIF=\"4.0\""),
            "qif_version",
            ErrorKind::Unsupported,
        ),
        (
            change("versionQIF=\"3.0.0\"", ""),
            "qif_version",
            ErrorKind::Unsupported,
        ),
        (
            change(&format!("<QPId>{OWN}</QPId>"), ""),
            "qif_missing",
            ErrorKind::Refused,
        ),
        (change(OWN, "none"), "qif_uuid", ErrorKind::Refused),
        (
            change("id=\"102\"", "id=\"101\""),
            "qif_repeated_id",
            ErrorKind::Refused,
        ),
        (
            change("id=\"102\"", "id=\"0102\""),
            "qif_id",
            ErrorKind::Refused,
        ),
        (
            change("id=\"102\"", "id=\"4294967296\""),
            "qif_id",
            ErrorKind::Refused,
        ),
        (change("0.001", "-0.001"), "qif_unit", ErrorKind::Refused),
        (change("0.001", "0"), "qif_unit", ErrorKind::Refused),
        (change("meter", "foot"), "qif_unit", ErrorKind::Refused),
        (
            change("</Results>", "</Results><Results/>"),
            "qif_repeated",
            ErrorKind::Refused,
        ),
        (
            change("<Factor>", "<Factor>1</Factor><Factor>"),
            "qif_repeated",
            ErrorKind::Refused,
        ),
        (
            change("<QPId>", "<QPId/><QPId>"),
            "qif_repeated",
            ErrorKind::Refused,
        ),
        (
            change("<FileUnits>", "<FileUnits/><FileUnits>"),
            "qif_repeated",
            ErrorKind::Refused,
        ),
        (
            change(
                "</LinearUnit>",
                "</LinearUnit><LinearUnit><UnitName>inch</UnitName></LinearUnit>",
            ),
            "qif_unit",
            ErrorKind::Refused,
        ),
        (
            change("0.001", "0.0<Digit/>01"),
            "qif_mixed",
            ErrorKind::Refused,
        ),
    ] {
        if name != "end_tag" {
            assert_eq!(e.name(), name, "{}", e.one_line());
        }
        assert_eq!(e.kind(), kind, "{}", e.one_line());
    }
    let doctype = good.replacen("<QIF", "<!DOCTYPE a [<!ENTITY b \"c\">]><QIF", 1);
    let e = results(doctype.as_bytes()).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert!(results(b"").is_err());
}

/// A document without results has none, and so has one this crate wrote.
#[test]
fn a_document_without_results_has_no_sets() {
    let good = text(MM, "", "", "");
    let from = good.find("<Results>").unwrap();
    let to = good.find("</QIFDocument>").unwrap();
    let r = results(format!("{}{}", &good[..from], &good[to..]).as_bytes()).unwrap();
    assert!(r.sets.is_empty() && r.skipped.is_empty());
}

/// No damage makes the reader panic, and what a cut-off document held is never passed off as
/// the whole: every proper prefix is refused.
#[test]
fn damaged_documents_are_refused_or_read_and_never_panic() {
    let good = text(
        MM,
        STANDARD,
        &characteristics(),
        &all(&[
            measured("Diameter", 201, "PASS", &item(101), "<Value>8</Value>"),
            measured("AngleBetween", 202, "PASS", &item(104), "<Value>1</Value>"),
        ]),
    );
    let bytes = good.as_bytes();
    let end = good.trim_end().len();
    for n in 0..end {
        assert!(results(&bytes[..n]).is_err(), "{n}");
    }
    let mut rng = scx_base::hash::Rng::new(0x5149_4600);
    let mut readable = 0;
    for _ in 0..4000 {
        let mut b = bytes.to_vec();
        for _ in 0..1 + rng.next_u64() % 3 {
            let at = (rng.next_u64() % b.len() as u64) as usize;
            match rng.next_u64() % 4 {
                0 => b[at] = (rng.next_u64() % 256) as u8,
                1 => {
                    // Another digit for the next one: a number or a reference that is wrong.
                    if let Some(k) = (at..b.len()).find(|k| b[*k].is_ascii_digit()) {
                        b[k] = b"0123456789"[(rng.next_u64() % 10) as usize];
                    }
                }
                2 => {
                    b.remove(at);
                }
                _ => {
                    let from = (rng.next_u64() % b.len() as u64) as usize;
                    let piece = b[from..(from + 40).min(b.len())].to_vec();
                    b.splice(at..at, piece);
                }
            }
        }
        readable += usize::from(results(&b).is_ok());
    }
    // Some damage only changes a number or a word.
    assert!(readable > 100, "{readable}");
}

/// Nesting and a flood of small elements end at a limit.
#[test]
fn a_document_beyond_a_limit_is_refused() {
    let deep = text(MM, "", "", "").replacen(
        "<Results>",
        &format!(
            "{}{}<Results>",
            "<Rules>".repeat(300),
            "</Rules>".repeat(300)
        ),
        1,
    );
    let e = results(deep.as_bytes()).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted);
}

/// Results on a plan this crate wrote: the document and number a measurement refers to are
/// those the writer gave for the requirement.
#[test]
fn results_lead_back_to_a_requirement_this_crate_wrote() {
    use scx_qif::{Body, Header, Mark, Part, Requirements, write};
    use scx_step::pmi::{Dimension, Item, Measured, On, Pmi, Record, Size};
    use scx_surface::Surface;

    use crate::bodies;

    let body = bodies::plate();
    let hole = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 4.0))
        .unwrap()
        .id();
    let requirements = Requirements {
        pmi: Pmi {
            dimensions: vec![Dimension::new(
                Measured::Size {
                    size: Size::Diameter,
                    items: vec![On {
                        body: 0,
                        item: Item::Face(hole),
                    }],
                },
                8.0,
            )],
            ..Pmi::default()
        },
        marks: vec![Mark {
            record: Record::Dimension(0),
            designator: "12".to_owned(),
            uuid: Some(uuid(1)),
        }],
    };
    let plan = scx_qif::Uuid::new(PLAN).unwrap();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(requirements);
    let w = bodies::run(|cx| write(&plan, &Header::default(), &part, cx)).unwrap();
    let (record, number) = w.requirements[0];
    assert_eq!(record, Record::Dimension(0));

    let before = format!(
        "<ExternalQIFReferences n=\"1\"><ExternalQIFDocument id=\"7\"><QPId>{PLAN}</QPId>\
         </ExternalQIFDocument></ExternalQIFReferences>{STANDARD}"
    );
    let nominal = "<CharacteristicNominalId>51</CharacteristicNominalId>";
    let there = format!("<CharacteristicNominalId xId=\"{number}\">7</CharacteristicNominalId>");
    let ours = characteristics();
    assert!(ours.contains(nominal));
    let r = read(
        "results_of_plan",
        text(
            MM,
            &before,
            &ours.replace(nominal, &there),
            &all(&[measured(
                "Diameter",
                201,
                "PASS",
                &item(101),
                "<Value>8.01</Value>",
            )]),
        ),
    );
    let answered = one(&r)[0].requirement.nominal.as_ref().unwrap();
    assert_eq!(answered.document.as_ref(), Some(&plan));
    let found = w.requirements.iter().find(|q| q.1 == answered.id).unwrap();
    assert_eq!(found.0, Record::Dimension(0));
    // The plan itself holds the requirement and no result.
    let (text, _, _) = w.into_parts();
    let own = results(text.as_bytes()).unwrap();
    assert_eq!(own.document, plan);
    assert!(own.sets.is_empty());
}

/// A small document that names one large element from everywhere, or has a great many small
/// sets, ends soon: the work is bounded by what is followed, not by the square of the size.
#[test]
fn many_references_to_one_large_element_end() {
    let filler = "<Description/>".repeat(20_000);
    let ours = characteristics().replacen(
        "<CharacteristicNominalId>51",
        &format!("{filler}<CharacteristicNominalId>51"),
        1,
    );
    let list: Vec<String> = (1000..11_000)
        .map(|id| measured("Diameter", id, "PASS", &item(101), ""))
        .collect();
    let r = results(text(MM, STANDARD, &ours, &all(&list)).as_bytes()).unwrap();
    let read = one(&r).len();
    assert!(read > 1000 && read < 10_000, "{read}");
    assert_eq!(read + r.skipped.len(), 10_000);
    let limit = |s: &Skipped| {
        matches!(
            s,
            Skipped::Measurement {
                why: Unreadable::Limit,
                ..
            }
        )
    };
    assert!(r.skipped.iter().all(limit));

    // Once the work is spent, the rest is named without more of it.
    let list: Vec<String> = (1000..101_000)
        .map(|id| measured("Diameter", id, "PASS", &item(101), ""))
        .collect();
    let r = results(text(MM, STANDARD, &ours, &all(&list)).as_bytes()).unwrap();
    assert_eq!((one(&r).len(), r.skipped.len()), (read, 100_000 - read));

    let one = |id: u32| {
        format!("<MeasurementResults id=\"{id}\"><MeasuredFeatures/></MeasurementResults>")
    };
    let sets: String = (1000..51_000).map(one).collect();
    let good = text(MM, "", "", "");
    let from = good.find("<MeasurementResults ").unwrap();
    let r = results(format!("{}{sets}{}", &good[..from], &good[from..]).as_bytes()).unwrap();
    assert_eq!((r.sets.len(), r.skipped.len()), (50_001, 50_000));
}

/// A long designator that every measurement answers to is copied for each only as far as the
/// work allows.
#[test]
fn many_measurements_of_one_long_designator_end() {
    let long = "d".repeat(1 << 20);
    let ours = characteristics().replacen(
        "<Designator>5</Designator>",
        &format!("<Designator>{long}</Designator>"),
        1,
    );
    let list: Vec<String> = (1000..3000)
        .map(|id| measured("Diameter", id, "PASS", &item(101), ""))
        .collect();
    let r = results(text(MM, STANDARD, &ours, &all(&list)).as_bytes()).unwrap();
    let copied: usize = one(&r)
        .iter()
        .map(|m| m.requirement.designator.as_ref().unwrap().len())
        .sum();
    assert!(copied > 0 && copied <= scx_qif::read::MAX_WORK, "{copied}");
    assert_eq!(one(&r).len() + r.skipped.len(), 2000);
}

/// A long text of an element that many measurements lead to is looked through only as often as the
/// work allows, whether it is a number, a description, or nothing at all.
#[test]
fn many_references_to_an_element_of_long_text_end() {
    let list: Vec<String> = (1000..6000)
        .map(|id| measured("Diameter", id, "PASS", &item(101), ""))
        .collect();
    let read = |of_item: &str| {
        let from = "<CharacteristicNominalId>51<";
        let ours = characteristics();
        assert!(ours.contains(from));
        let ours = ours.replacen(from, of_item, 1);
        let r = results(text(MM, STANDARD, &ours, &all(&list)).as_bytes()).unwrap();
        (one(&r).len(), r.skipped)
    };
    let long = 1 << 20;
    // White space round a text is nothing once the document is read.
    let blank = format!("<CharacteristicNominalId>{}51\n<", " ".repeat(long));
    assert_eq!(read(&blank), (5000, vec![]));
    let most = scx_qif::read::MAX_WORK / long;
    let described = format!(
        "<Description>{}</Description><CharacteristicNominalId>51<",
        "d".repeat(long)
    );
    let (found, skipped) = read(&described);
    assert!(found > 0 && found <= most, "{found}");
    assert_eq!(found + skipped.len(), 5000);
    // A number of a million digits is none, and each look at it counts.
    let number = format!("<CharacteristicNominalId>{}<", "1".repeat(long));
    let (found, skipped) = read(&number);
    let looked = skipped.iter().filter(|s| {
        !matches!(
            s,
            Skipped::Measurement {
                why: Unreadable::Limit,
                ..
            }
        )
    });
    assert_eq!(found, 0);
    assert!(looked.count() <= most);
}

/// Measurements without a number are named, each without another look through the document.
#[test]
fn many_measurements_without_a_number_are_named() {
    let list: Vec<String> = (0..20_000)
        .map(|_| measured("Diameter", 0, "PASS", &item(101), "").replacen(" id=\"0\"", "", 1))
        .collect();
    let r = results(text(MM, STANDARD, &characteristics(), &all(&list)).as_bytes()).unwrap();
    assert!(one(&r).is_empty());
    let none = Skipped::Measurement {
        set: 900,
        id: None,
        why: Unreadable::Missing("id"),
    };
    assert_eq!(r.skipped.len(), 20_000);
    assert!(r.skipped.iter().all(|s| *s == none));
}

/// The same bore on the same part, at the same time and with the same value. Only the
/// inspection's own identifiers can tell the runs apart.
#[test]
fn each_inspection_keeps_its_plan_instance_and_report_in_either_order() {
    let start = "2026-12-25T08:00:00Z";
    let run = |id: usize, trace: &str| {
        let diameter = measured(
            "Diameter",
            200 + id as u32,
            "PASS",
            &item(101),
            "<ActualComponentId>951</ActualComponentId><Value>8.012</Value>",
        );
        format!(
            "<MeasurementResults id=\"{id}\">{trace}\
             <ThisResultsInstanceQPId>{}</ThisResultsInstanceQPId>{}\
             <InspectionStatus><InspectionStatusEnum>PASS</InspectionStatusEnum></InspectionStatus>\
             <ActualComponentIds n=\"1\"><Id>951</Id></ActualComponentIds></MeasurementResults>",
            uuid(id),
            all(&[diameter])
        )
    };
    let trace = |n: usize| {
        format!(
            "<InspectionTraceability><ReportNumber>R-{n:02}</ReportNumber>\
             <InspectionStart>{start}</InspectionStart><ReferencedQIFPlanInstance>\
             <ItemQPId>{}</ItemQPId><DocumentQPId>{PLAN}</DocumentQPId>\
             </ReferencedQIFPlanInstance></InspectionTraceability>",
            uuid(10 + n)
        )
    };
    let first = run(701, &trace(1));
    let second = run(702, &trace(2));
    let third = run(703, "");
    for (name, sets) in [
        ("runs", format!("{first}{second}{third}")),
        ("reversed_runs", format!("{third}{second}{first}")),
    ] {
        let document = format!(
            "<QIFDocument xmlns=\"http://qifstandards.org/xsd/qif3\" versionQIF=\"3.0.0\" idMax=\"999\">\
             <QPId>{OWN}</QPId>{STANDARD}<FileUnits>{MM}</FileUnits>{}\
             <Results><MeasurementResultsSet n=\"3\">{sets}</MeasurementResultsSet>\
             <ActualComponentSets n=\"1\"><ActualComponentSet n=\"1\"><ActualComponent id=\"951\">\
             <SerialNumber>S17</SerialNumber><Status><InspectionStatusEnum>PASS</InspectionStatusEnum>\
             </Status></ActualComponent></ActualComponentSet></ActualComponentSets></Results></QIFDocument>",
            characteristics()
        );
        let r = read(name, document);
        assert_eq!(r.skipped, []);
        assert_eq!(r.document.as_str(), OWN);
        assert_eq!(r.components[0].serial.as_deref(), Some("S17"));
        assert_eq!(r.sets.len(), 3);
        for (id, report, instance) in [(701, "R-01", 11), (702, "R-02", 12)] {
            let set = r.sets.iter().find(|s| s.id == id).unwrap();
            assert_eq!(set.uuid, Some(uuid(id as usize)));
            assert_eq!(set.started.as_deref(), Some(start));
            assert_eq!(set.report_number.as_deref(), Some(report));
            assert_eq!(
                set.plan,
                Some(PlanReference::Instance {
                    item: uuid(instance),
                    documents: vec![scx_qif::Uuid::new(PLAN).unwrap()],
                })
            );
            assert_eq!(set.components, [951]);
            let m = &set.measurements[0];
            assert_eq!(m.component, Some(951));
            assert_eq!(m.value, Some(8.012));
            assert_eq!(m.requirement.item, here(101));
        }
        let absent = r.sets.iter().find(|s| s.id == 703).unwrap();
        assert_eq!(absent.plan, None);
        assert_eq!(absent.report_number, None);
        assert_eq!(absent.started, None);
    }
}

/// A set's traceability is independent of the file's plan and any traceability on Results.
fn with_trace(trace: &str) -> String {
    text(MM, STANDARD, &characteristics(), "")
        .replace(
            "<Results>",
            "<Plan><UnorderedPlanRoot><Steps n=\"1\"><MeasureEvaluateAll/>\
            </Steps></UnorderedPlanRoot></Plan><Results>",
        )
        .replace(
            "<ThisResultsInstanceQPId>",
            &format!(
                "<InspectionTraceability>{trace}</InspectionTraceability><ThisResultsInstanceQPId>"
            ),
        )
}

#[test]
fn a_local_plan_and_an_instance_without_document_ids_are_distinct() {
    for (name, local) in [
        (
            "local_plan",
            "<ReferencedQIFPlan>ThisFile</ReferencedQIFPlan>",
        ),
        ("fixed_plan", "<ReferencedQIFPlan/>"),
    ] {
        let r = read(
            name,
            with_trace(&format!(
                "<ReportNumber> 007 &amp; B </ReportNumber>{local}"
            )),
        );
        assert_eq!(r.skipped, []);
        assert_eq!(r.sets[0].report_number.as_deref(), Some(" 007 & B "));
        assert_eq!(r.sets[0].plan, Some(PlanReference::ThisFile));
    }
    for (name, ids) in [
        ("unscoped", vec![]),
        ("two_documents", vec![uuid(42), uuid(41)]),
    ] {
        let docs: String = ids
            .iter()
            .map(|d| format!("<DocumentQPId>{d}</DocumentQPId>"))
            .collect();
        let r = read(
            name,
            with_trace(&format!(
                "<ReferencedQIFPlanInstance><ItemQPId>{}</ItemQPId>{docs}</ReferencedQIFPlanInstance>",
                uuid(11)
            )),
        );
        assert_eq!(r.skipped, []);
        assert_eq!(r.sets[0].report_number, None);
        assert_eq!(
            r.sets[0].plan,
            Some(PlanReference::Instance {
                item: uuid(11),
                documents: ids
            })
        );
    }
}

#[test]
fn an_unreadable_plan_never_becomes_a_different_reference() {
    let local = "<ReferencedQIFPlan>ThisFile</ReferencedQIFPlan>";
    let item = format!("<ItemQPId>{PLAN}</ItemQPId>");
    let instance = |s: &str| format!("<ReferencedQIFPlanInstance>{s}</ReferencedQIFPlanInstance>");
    let skipped = |name: &str| Skipped::Part {
        set: Some(900),
        name: format!("InspectionTraceability/{name}"),
        of: vec![],
    };
    let check = |trace: &str, names: &[&str]| {
        let t = with_trace(&format!("<ReportNumber>R-01</ReportNumber>{trace}"));
        let r = results(t.as_bytes()).unwrap();
        assert_eq!(r.sets[0].id, 900);
        assert_eq!(r.sets[0].plan, None, "{trace}");
        assert_eq!(r.sets[0].report_number.as_deref(), Some("R-01"));
        let expected: Vec<_> = names.iter().map(|name| skipped(name)).collect();
        assert_eq!(r.skipped, expected, "{trace}");
    };
    for bad in ["101", "<Id>101</Id>", " ", "&#160;ThisFile"] {
        check(
            &format!("<ReferencedQIFPlan>{bad}</ReferencedQIFPlan>"),
            &["ReferencedQIFPlan"],
        );
    }
    check("<ReferencedQIFPlan xId=\"7\"/>", &["ReferencedQIFPlan"]);
    for bad in [
        String::new(),
        "<ItemQPId>101</ItemQPId>".into(),
        format!("<ItemQPId>101</ItemQPId>{item}"),
        item.repeat(2),
        format!("{item}<DocumentQPId>bad</DocumentQPId>"),
        format!("{item}<DocumentQPId>bad</DocumentQPId><DocumentQPId>{OWN}</DocumentQPId>"),
        format!("{item}<DocumentQPId>{OWN}</DocumentQPId><DocumentQPId>bad</DocumentQPId>"),
    ] {
        check(&instance(&bad), &["ReferencedQIFPlanInstance"]);
        let names = [
            "ReferencedQIFPlanInstance",
            "ReferencedQIFPlanInstance/Extra",
        ];
        check(&instance(&format!("{bad}<Extra/>")), &names);
        check(&instance(&format!("<Extra/>{bad}")), &names);
    }
    let both = ["ReferencedQIFPlan", "ReferencedQIFPlanInstance"];
    check(&format!("{local}{}", instance(&item)), &both);
    check(&format!("{}{local}", instance(&item)), &both);

    // Two alike are two references as well: which one is meant, the document does not say.
    check(&local.repeat(2), &["ReferencedQIFPlan"]);
    check(&instance(&item).repeat(2), &["ReferencedQIFPlanInstance"]);
    check(&format!("{}{}", local.repeat(2), instance(&item)), &both);
}

/// Two report numbers are none, and cost the document nothing else: the plan, the start and the
/// measurements are read.
#[test]
fn two_report_numbers_are_named_and_the_rest_is_read() {
    let start = "2026-12-25T08:00:00Z";
    let t = with_trace(&format!(
        "<ReportNumber>R-01</ReportNumber><ReportNumber>R-02</ReportNumber>\
         <InspectionStart>{start}</InspectionStart><ReferencedQIFPlan/>"
    ));
    let r = results(t.as_bytes()).unwrap();
    let plain = results(with_trace("").as_bytes()).unwrap();
    assert_eq!(r.sets[0].report_number, None);
    assert_eq!(r.sets[0].plan, Some(PlanReference::ThisFile));
    assert_eq!(r.sets[0].started.as_deref(), Some(start));
    assert_eq!(r.sets[0].measurements, plain.sets[0].measurements);
    assert_eq!(
        r.skipped,
        [Skipped::Part {
            set: Some(900),
            name: "InspectionTraceability/ReportNumber".into(),
            of: vec![],
        }]
    );
}

/// The list of a reference's documents is as long as the file has it, in its order, one written
/// twice twice; the caller's limit on elements holds for it too.
#[test]
fn a_long_list_of_documents_is_read_within_the_limits() {
    let ids: Vec<_> = (0..20_000).map(|i| uuid(1 + i % 15_000)).collect();
    let docs: String = ids
        .iter()
        .map(|d| format!("<DocumentQPId>{d}</DocumentQPId>"))
        .collect();
    let t = with_trace(&format!(
        "<ReferencedQIFPlanInstance><ItemQPId>{PLAN}</ItemQPId>{docs}</ReferencedQIFPlanInstance>"
    ));
    let r = results(t.as_bytes()).unwrap();
    assert_eq!(r.skipped, []);
    let Some(PlanReference::Instance { documents, .. }) = &r.sets[0].plan else {
        panic!("{:?}", r.sets[0].plan);
    };
    assert_eq!(*documents, ids);
    let mut few = ReadOptions::default();
    few.limits.elements = 20_000;
    assert_eq!(
        scx_qif::read::results(t.as_bytes(), &few),
        Err(ReadError::TooManyElements)
    );
}

/// `ThisFile` is what the set says, also in a file that has no plan. The reader does not look.
#[test]
fn a_plan_that_the_file_does_not_have_is_still_the_one_named() {
    let t = with_trace("<ReferencedQIFPlan>ThisFile</ReferencedQIFPlan>");
    let (head, rest) = t.split_once("<Plan>").unwrap();
    let without = format!("{head}{}", rest.split_once("</Plan>").unwrap().1);
    let r = results(without.as_bytes()).unwrap();
    assert_eq!(r.skipped, []);
    assert_eq!(r.sets[0].plan, Some(PlanReference::ThisFile));
}

#[test]
fn nested_children_are_named_without_taking_their_ids_or_text() {
    let t = with_trace(&format!(
        "<ReportNumber><Other>7</Other></ReportNumber>\
         <ReferencedQIFPlanInstance><ItemQPId>{}</ItemQPId>\
         <Extra><DocumentQPId>{PLAN}</DocumentQPId></Extra></ReferencedQIFPlanInstance>",
        uuid(11)
    ));
    let r = results(t.as_bytes()).unwrap();
    assert_eq!(r.sets[0].report_number, None);
    assert_eq!(
        r.sets[0].plan,
        Some(PlanReference::Instance {
            item: uuid(11),
            documents: vec![],
        })
    );
    let part = |name| Skipped::Part {
        set: Some(900),
        name: format!("InspectionTraceability/{name}"),
        of: vec![],
    };
    assert_eq!(
        r.skipped,
        [
            part("ReferencedQIFPlanInstance/Extra"),
            part("ReportNumber")
        ]
    );
}

#[test]
fn results_traceability_is_not_assigned_to_a_set() {
    let t = with_trace("").replace(
        "</Results>",
        "<InspectionTraceability>\
        <ReportNumber>shared</ReportNumber><ReferencedQIFPlan>ThisFile</ReferencedQIFPlan>\
        </InspectionTraceability></Results>",
    );
    let r = results(t.as_bytes()).unwrap();
    assert_eq!(r.sets[0].plan, None);
    assert_eq!(r.sets[0].report_number, None);
    assert_eq!(
        r.skipped,
        [Skipped::Part {
            set: None,
            name: "InspectionTraceability".into(),
            of: vec![],
        }]
    );
}

/// The document of two parts: `list` measured in one set that names `of_set`, and the
/// components 951 and 952 with the serial numbers 001 and 002.
fn two_parts(started: &str, list: &[String], of_set: &str) -> String {
    let part = |id: u32, serial: &str| {
        format!(
            "<ActualComponent id=\"{id}\"><SerialNumber>{serial}</SerialNumber><Status>\
             <InspectionStatusEnum>PASS</InspectionStatusEnum></Status></ActualComponent>"
        )
    };
    text(MM, STANDARD, &characteristics(), &all(list))
        .replacen(
            "<ThisResultsInstanceQPId>",
            &format!(
                "<InspectionTraceability><InspectionStart>{started}</InspectionStart>\
                 </InspectionTraceability><ThisResultsInstanceQPId>"
            ),
            1,
        )
        .replacen(
            "</InspectionStatus>\n",
            &format!("</InspectionStatus>{of_set}\n"),
            1,
        )
        .replacen(
            "</MeasurementResultsSet>",
            &format!(
                "</MeasurementResultsSet><ActualComponentSets n=\"1\"><ActualComponentSet \
                 n=\"2\">{}{}</ActualComponentSet></ActualComponentSets>",
                part(951, "001"),
                part(952, "002")
            ),
            1,
        )
}

/// A diameter answering item 101 and one answering 102 on each of two parts; `named` writes
/// the time and the part of a measurement.
fn four(named: impl Fn(u32, u32) -> String) -> Vec<String> {
    // Not in the parts' order.
    [
        (201, 101, 951, "10.01"),
        (202, 101, 952, "10.03"),
        (203, 102, 952, "20.05"),
        (204, 102, 951, "20.02"),
    ]
    .map(|(id, of, part, value)| {
        let on = format!("{}{}", item(of), named(id, part));
        let value = format!("<Value>{value}</Value>");
        measured("Diameter", id, "PASS", &on, &value)
    })
    .to_vec()
}

const BOTH: &str = "<ActualComponentIds n=\"2\"><Id>951</Id><Id>952</Id></ActualComponentIds>";

/// The values of one part are found by the part, not by their order.
#[test]
fn two_values_of_one_part_are_paired_by_the_part() {
    let named = |_, part| format!("<ActualComponentId>{part}</ActualComponentId>");
    let r = read(
        "two_parts",
        two_parts("2026-12-25T08:00:00Z", &four(named), BOTH),
    );
    assert_eq!(r.skipped, []);
    let serials: Vec<_> = r.components.iter().map(|c| c.serial.as_deref()).collect();
    assert_eq!(serials, [Some("001"), Some("002")]);
    assert!(r.components.iter().all(|c| c.path.is_none()));
    assert_eq!(r.sets[0].components, [951, 952]);
    assert_eq!(r.sets[0].started.as_deref(), Some("2026-12-25T08:00:00Z"));
    assert_eq!(one(&r).len(), 4);
    let value = |part: u32, item: u32| {
        let mut all = one(&r)
            .iter()
            .filter(|m| m.component == Some(part) && m.requirement.item.id == item);
        let found = all.next().unwrap().value.unwrap();
        assert!(all.next().is_none());
        found
    };
    let pairs: Vec<_> = r
        .components
        .iter()
        .map(|c| (value(c.id, 101), value(c.id, 102)))
        .collect();
    assert_eq!(pairs, [(10.01, 20.02), (10.03, 20.05)]);
}

/// A measurement that names no part has none, whatever its set names: one part there is the
/// caller's to see, and nothing is taken from the order.
#[test]
fn a_part_that_is_not_named_is_not_guessed() {
    let alone = "<ActualComponentIds n=\"1\"><Id>951</Id></ActualComponentIds>";
    for (set, components) in [(BOTH, vec![951, 952]), (alone, vec![951]), ("", vec![])] {
        let list = four(|_, _| String::new());
        let r = read("no_part", two_parts("2026-12-25T08:00:00Z", &list, set));
        assert_eq!(r.sets[0].components, components);
        assert_eq!(one(&r).len(), 4);
        assert!(one(&r).iter().all(|m| m.component.is_none()));
        assert!(one(&r).iter().all(|m| m.time.is_none()));
        assert_eq!(r.skipped, []);
    }
}

/// A reference to no component is named and the value stays.
#[test]
fn a_part_that_is_not_there_is_named_and_the_value_is_kept() {
    let named = |id, part| {
        let part = if id == 203 { 101 } else { part };
        format!("<ActualComponentId>{part}</ActualComponentId>")
    };
    let set = BOTH.replace("952", "77");
    let t = two_parts("2026-12-25T08:00:00Z", &four(named), &set);
    let r = results(t.as_bytes()).unwrap();
    let missing = |measurement, id| Skipped::Component {
        set: 900,
        measurement,
        named: Some(Reference { document: None, id }),
    };
    // 101 is there, but a characteristic item.
    assert_eq!(r.skipped, [missing(Some(203), 101), missing(None, 77)]);
    assert_eq!(r.sets[0].components, [951]);
    let m = &one(&r)[2];
    assert_eq!((m.id, m.component, m.value), (203, None, Some(20.05)));
    assert_eq!(one(&r).len(), 4);
}

/// A time says its zone or that it has none; a text that is no time is named.
#[test]
fn a_time_with_a_zone_and_one_without_stay_apart() {
    let stamp = |id: u32| match id {
        201 => "2026-12-25T08:01:02Z",
        202 => "2026-12-25T08:01:02",
        203 => "2026-12-25T08:01:02.5+01:00",
        _ => "",
    };
    let named = |id, part| {
        let time = match stamp(id) {
            "" => String::new(),
            t => format!("<TimeStamp>{t}</TimeStamp>"),
        };
        format!("{time}<ActualComponentId>{part}</ActualComponentId>")
    };
    let t = two_parts("2026-12-25T08:00:00", &four(named), BOTH);
    let r = read("times", t.clone());
    assert_eq!(r.sets[0].started.as_deref(), Some("2026-12-25T08:00:00"));
    let times: Vec<_> = one(&r).iter().map(|m| m.time.as_deref()).collect();
    let expected = [201, 202, 203, 204].map(|id| Some(stamp(id)).filter(|t| !t.is_empty()));
    assert_eq!(times, expected);
    assert_eq!(r.skipped, []);

    let bad = t
        .replacen(stamp(201), "yesterday", 1)
        .replacen("08:00:00", "8 o'clock", 1);
    let r = results(bad.as_bytes()).unwrap();
    let no = |measurement, text: &str| Skipped::Time {
        set: 900,
        measurement,
        text: text.to_owned(),
    };
    let start = no(None, "2026-12-25T8 o'clock");
    assert_eq!(r.skipped, [no(Some(201), "yesterday"), start]);
    assert_eq!(
        (one(&r)[0].time.as_ref(), one(&r)[0].value),
        (None, Some(10.01))
    );
    assert_eq!(r.sets[0].started, None);
}

/// A part's place in the assembly is a reference, here or in another document.
#[test]
fn a_parts_place_in_the_assembly_is_read() {
    let good = two_parts("2026-12-25T08:00:00Z", &[], BOTH);
    let with = |path: &str| {
        let end = "</Status></ActualComponent>";
        results(
            good.replacen(end, &format!("</Status>{path}</ActualComponent>"), 1)
                .as_bytes(),
        )
    };
    let r = with("<AsmPathId>12</AsmPathId>").unwrap();
    let path = Reference {
        document: None,
        id: 12,
    };
    assert_eq!(r.components[0].path, Some(path));
    assert_eq!(r.components[1].path, None);
    // One that is no reference, or in a document that is not listed, is named.
    for bad in ["0", "", "x"].map(|t| format!("<AsmPathId>{t}</AsmPathId>")) {
        let r = with(&bad).unwrap();
        assert_eq!(r.skipped, [Skipped::Path { component: 951 }], "{bad}");
        assert_eq!(r.components[0].path, None);
    }
    let r = with("<AsmPathId xId=\"12\">7</AsmPathId>").unwrap();
    assert_eq!(r.skipped, [Skipped::Path { component: 951 }]);
}

/// A document with the units `units` and a diameter of `value`, read with `options`.
fn diameter(units: &str, value: &str, options: &ReadOptions) -> Result<f64, Unreadable> {
    let list = [measured("Diameter", 201, "PASS", &item(101), value)];
    let t = text(units, STANDARD, &characteristics(), &all(&list));
    let mut r = scx_qif::read::results(t.as_bytes(), options).unwrap();
    match r.skipped.pop() {
        Some(Skipped::Measurement { why, .. }) => Err(why),
        None => Ok(one(&r)[0].value.unwrap()),
        s => panic!("{s:?}"),
    }
}

/// The schema lets a unit leave out its conversion, and published samples do (of QIF 3 for
/// `degree`, of QIF 2 also for `mm` and `inch`): 8 mm are not 8 m. A unit whose name and conversion disagree, or that has
/// neither a usual name nor a conversion, has no size, whatever the caller assumes for a
/// document without units.
#[test]
fn a_unit_without_a_conversion_is_what_its_name_says() {
    let linear = |inner: &str| format!("<LinearUnit>{inner}</LinearUnit>");
    let primary = |inner: &str| format!("<PrimaryUnits>{}</PrimaryUnits>", linear(inner));
    let mut options = ReadOptions::default();
    options.assume_units = Some(Units { len: 7.0, ang: 1.0 });
    let read = |units: &str, value: &str| diameter(units, value, &options);
    let eight = "<Value>8</Value>";
    let si = "<SIUnitName>meter</SIUnitName>";
    let factor = |f: &str| format!("<UnitConversion><Factor>{f}</Factor></UnitConversion>");
    for (name, truth) in [
        ("mm", 8.0),
        ("MM", 8.0),
        ("inch", 203.2),
        ("m", 8000.0),
        ("meter", 8000.0),
        ("mil", 0.2032),
    ] {
        let name = format!("<UnitName>{name}</UnitName>");
        assert_eq!(read(&primary(&name), eight), Ok(truth), "{name}");
        assert_eq!(read(&primary(&format!("{si}{name}")), eight), Ok(truth));
    }
    let cubit = "<UnitName>cubit</UnitName>";
    assert_eq!(read(&primary(cubit), eight), Err(Unreadable::Unit));
    let stated = primary(&format!("{cubit}{}", factor("0.5")));
    assert_eq!(read(&stated, eight), Ok(4000.0));
    // The name says millimetres, the factor metres.
    let torn = primary(&format!("<UnitName>mm</UnitName>{}", factor("1")));
    assert_eq!(read(&torn, eight), Err(Unreadable::Unit));
    // Nor is this rounded: the digits written say another unit.
    let near = primary(&format!("<UnitName>mm</UnitName>{}", factor("0.0010005")));
    assert_eq!(read(&near, eight), Err(Unreadable::Unit));
    let near = primary(&format!("{cubit}{}", factor("0.0010005")));
    assert_eq!(read(&near, eight), Ok(8.004));
    // A survey foot is no foot; under a name of its own it is what its factor says.
    let survey = |name: &str| {
        let name = format!("<UnitName>{name}</UnitName>");
        let units = primary(&format!("{name}{}", factor("0.304800609601")));
        read(&units, "<Value>1</Value>")
    };
    assert_eq!(survey("ft"), Err(Unreadable::Unit));
    assert_eq!(survey("ftUS"), Ok(304.800_609_601));
    // An offset is 0 only if it is written so.
    let offset = |o: &str| {
        let conversion = factor("0.0254").replace("</Unit", &format!("<Offset>{o}</Offset></Unit"));
        let units = primary(&format!("<UnitName>inch</UnitName>{conversion}"));
        let list = [measured("Diameter", 201, "PASS", &item(101), eight)];
        let t = text(&units, STANDARD, &characteristics(), &all(&list));
        results(t.as_bytes()).map(|r| one(&r)[0].value)
    };
    assert_eq!(offset("-0.00e5"), Ok(Some(203.2)));
    for o in ["1e-400", "0.1", ""] {
        assert_eq!(offset(o).unwrap_err().name(), "qif_unit", "{o}");
    }
    // Without a unit the caller's holds.
    assert_eq!(read("", eight), Ok(56.0));

    let others = |list: &str| format!("{MM}<OtherUnits n=\"2\">{list}</OtherUnits>");
    let two = |a: &str, b: &str| {
        let unit = |f| linear(&format!("{cubit}{}", factor(f)));
        others(&format!("{}{}", unit(a), unit(b)))
    };
    let named = "<Value linearUnit=\"cubit\">8</Value>";
    assert_eq!(read(&two("0.5", "0.50"), named), Ok(4000.0));
    assert_eq!(read(&two("0.5", "0.4"), named), Err(Unreadable::Unit));
    assert_eq!(read(&two("0.5", "0.4"), eight), Ok(8.0));
    // An angle's unit on a length.
    let crossed = "<Value angularUnit=\"radian\">8</Value>";
    assert_eq!(read(MM, crossed), Err(Unreadable::Unit));
}

/// The factor of the schema's own list, 0.017453293, and rounder ones of a unit named a degree.
#[test]
fn a_degree_with_a_rounded_factor_is_a_degree() {
    for conversion in ["", "0.017453293", "0.01745329", "0.017453292519943295"] {
        let conversion = match conversion {
            "" => String::new(),
            f => format!("<UnitConversion><Factor>{f}</Factor></UnitConversion>"),
        };
        let units = format!(
            "<PrimaryUnits><AngularUnit><UnitName>degree</UnitName>{conversion}</AngularUnit>\
             </PrimaryUnits>"
        );
        let list = [measured(
            "AngleBetween",
            204,
            "PASS",
            &item(104),
            "<Value>180</Value>",
        )];
        let t = text(&units, STANDARD, &characteristics(), &all(&list));
        let r = results(t.as_bytes()).unwrap();
        assert_eq!(one(&r)[0].value, Some(PI), "{conversion}");
    }
}

/// An unknown name says nothing: its factor holds as written, near a degree or near mm.
#[test]
fn a_unit_with_an_unknown_name_is_only_its_factor() {
    let units = |angle: &str, length: &str| {
        format!(
            "<PrimaryUnits><AngularUnit><UnitName>custom</UnitName><UnitConversion>\
             <Factor>{angle}</Factor></UnitConversion></AngularUnit><LinearUnit>\
             <UnitName>custom</UnitName><UnitConversion><Factor>{length}</Factor>\
             </UnitConversion></LinearUnit></PrimaryUnits>"
        )
    };
    let read = |angle: &str, length: &str, value: &str| {
        let list = [
            measured(
                "AngleBetween",
                204,
                "PASS",
                &item(104),
                "<Value>180</Value>",
            ),
            measured(
                "Diameter",
                201,
                "PASS",
                &item(101),
                &format!("<Value>{value}</Value>"),
            ),
        ];
        let t = text(
            &units(angle, length),
            STANDARD,
            &characteristics(),
            &all(&list),
        );
        results(t.as_bytes()).unwrap()
    };
    let r = read("0.01745329253", "0.0010000000000000001", "2.5");
    let exact = 3.141_592_655_4;
    let v = one(&r)[0].value.unwrap();
    assert!((v - exact).abs() <= exact * f64::EPSILON * 2.0, "{v}");
    assert_eq!(one(&r)[1].value, Some(2.5));
    // The factor is no mm, so the least numbers have no bound; in mm they are what is written.
    let r = read("1", "0.0010000000000000001", "2.5e-324");
    let number = Skipped::Measurement {
        set: 900,
        id: Some(201),
        why: Unreadable::Number,
    };
    assert_eq!(r.skipped, [number]);
    let r = read("1", "0.001", "2.5e-324");
    assert_eq!(one(&r)[1].value, Some(f64::from_bits(1)));
}

/// An angle's unit with a length's name, or a length's with an angle's, has no size, whatever its
/// factor and whatever units the caller would assume.
#[test]
fn a_unit_with_a_name_of_the_other_quantity_is_not_read() {
    let list = [
        measured(
            "AngleBetween",
            204,
            "PASS",
            &item(104),
            "<Value>180</Value>",
        ),
        measured("Diameter", 201, "PASS", &item(101), "<Value>8</Value>"),
    ];
    let read = |angle: &str, length: &str, factor: &str| {
        let units = format!(
            "<PrimaryUnits><AngularUnit><UnitName>{angle}</UnitName>{factor}</AngularUnit>\
             <LinearUnit><UnitName>{length}</UnitName>{factor}</LinearUnit></PrimaryUnits>"
        );
        let t = text(&units, STANDARD, &characteristics(), &all(&list));
        let mut assumed = ReadOptions::default();
        assumed.assume_units = Some(Units { len: 1.0, ang: 1.0 });
        [ReadOptions::default(), assumed].map(|o| scx_qif::read::results(t.as_bytes(), &o).unwrap())
    };
    let unread = |id| Skipped::Measurement {
        set: 900,
        id: Some(id),
        why: Unreadable::Unit,
    };
    let one_to_one = "<UnitConversion><Factor>1</Factor></UnitConversion>";
    for (angle, length) in [("mm", "degree"), ("Inches", "RAD"), ("m", "revolution")] {
        for factor in [one_to_one, ""] {
            for r in read(angle, length, factor) {
                assert_eq!(r.skipped, [unread(204), unread(201)], "{angle} {length}");
            }
        }
    }
    // One spelling of neither table is a unit of each.
    for r in read("custom", "custom", one_to_one) {
        assert_eq!(r.skipped, []);
        assert_eq!(one(&r)[0].value, Some(180.0));
        assert_eq!(one(&r)[1].value, Some(8000.0));
    }
}

/// In mm the number read is the double nearest to the one written; from inches it is within the
/// bound that is stated. A number that is not 0 is not read as 0.
#[test]
fn a_number_read_is_the_number_written() {
    let inch = "<PrimaryUnits><LinearUnit><UnitName>inch</UnitName><UnitConversion>\
        <Factor>0.0254</Factor></UnitConversion></LinearUnit></PrimaryUnits>";
    let list: Vec<String> = (1..3000)
        .map(|k| {
            let value = format!("<Value>{}.{:03}</Value>", k / 1000, k % 1000);
            measured("Diameter", 1000 + k, "PASS", &item(101), &value)
        })
        .collect();
    for (units, times, over) in [(MM, 1, 1000), (inch, 254, 10_000)] {
        let r = results(text(units, STANDARD, &characteristics(), &all(&list)).as_bytes()).unwrap();
        assert_eq!((one(&r).len(), &r.skipped[..]), (list.len(), &[][..]));
        for (m, k) in one(&r).iter().zip(1..) {
            // Both are integers a double holds: the quotient is the nearest double.
            let truth = f64::from(k * times) / f64::from(over);
            let most = if times == 1 {
                0.0
            } else {
                truth * (f64::EPSILON * 2.0)
            };
            assert!((m.value.unwrap() - truth).abs() <= most, "{m:?} {truth}");
        }
    }
    let read = |units, value: &str| {
        diameter(
            units,
            &format!("<Value>{value}</Value>"),
            &ReadOptions::default(),
        )
    };
    assert_eq!(read(MM, "0.1000000000000000055511151231257827"), Ok(0.1));
    assert_eq!(read(MM, "-0"), Ok(0.0));
    for (units, value) in [(MM, "1e-400"), (inch, "3e-310"), (inch, "1e308"), (MM, "")] {
        assert_eq!(read(units, value), Err(Unreadable::Number), "{value}");
    }
}

/// What a measurement says beside its value, and what the results hold beside their sets, is
/// named: once for each name, with the numbers of those that have it.
#[test]
fn what_is_said_beside_a_value_is_named() {
    let odd = "<Description>rough</Description>";
    let list = [
        measured(
            "Position",
            201,
            "PASS",
            &item(105),
            "<Value combinedUncertainty=\"0.01\" meanError=\"0.02\">0.1</Value>\
             <MaxValue combinedUncertainty=\"0.03\">0.2</MaxValue><Bonus>0.05</Bonus>",
        ),
        measured("Diameter", 202, "PASS", &item(101), "<Value>8</Value>").replacen(
            "<Status>",
            &format!("{odd}<Status>"),
            1,
        ),
        measured("Position", 203, "PASS", &item(105), "<Bonus>0.05</Bonus>"),
        // Not read, so what it says beside is not named one by one.
        measured("Position", 204, "PASS", &item(777), "<Bonus>0.05</Bonus>"),
    ];
    let ours = characteristics()
        .replacen(
            "</CharacteristicNominals>",
            "<PositionCharacteristicNominal id=\"55\"/></CharacteristicNominals>",
            1,
        )
        .replacen(
            "</CharacteristicItems>",
            "<PositionCharacteristicItem id=\"105\"><CharacteristicNominalId asmPathId=\"3\">55\
             </CharacteristicNominalId></PositionCharacteristicItem></CharacteristicItems>",
            1,
        );
    let t = text(MM, STANDARD, &ours, &all(&list))
        .replacen(
            "</CharacteristicMeasurements>",
            "</CharacteristicMeasurements><CharacteristicGroupStatuses n=\"1\"/>",
            1,
        )
        .replacen(
            "<ThisResultsInstanceQPId>",
            "<Attributes n=\"1\"><AttributeStr name=\"a\" value=\"b\"/></Attributes>\
             <InspectionTraceability><ReportNumber>7</ReportNumber>\
             <InspectionEnd>2026-12-25T09:00:00Z</InspectionEnd></InspectionTraceability>\
             <ThisResultsInstanceQPId>",
            1,
        )
        .replacen(
            "</Results>",
            "<InspectionTraceability/></Results><Statistics/>",
            1,
        );
    let r = results(t.as_bytes()).unwrap();
    let part = |set, name: &str, of: &[u32]| Skipped::Part {
        set,
        name: name.to_owned(),
        of: of.to_vec(),
    };
    let set = Some(900);
    assert_eq!(r.sets[0].report_number.as_deref(), Some("7"));
    assert_eq!(
        r.skipped,
        [
            part(set, "Attributes", &[]),
            part(set, "InspectionTraceability/InspectionEnd", &[]),
            part(
                set,
                "MeasuredCharacteristics/CharacteristicGroupStatuses",
                &[]
            ),
            part(set, "Bonus", &[201, 203]),
            part(set, "Description", &[202]),
            part(set, "MaxValue/combinedUncertainty", &[201]),
            part(set, "Value/meanError", &[201]),
            Skipped::Measurement {
                set: 900,
                id: Some(204),
                why: Unreadable::Dangling(Characteristic::Item, Some(here(777))),
            },
            part(None, "InspectionTraceability", &[]),
            part(None, "Statistics", &[]),
        ]
    );
    assert_eq!(one(&r).len(), 3);
    assert_eq!(one(&r)[0].uncertainty, Some(0.01));
    assert_eq!(one(&r)[0].requirement.nominal_path, Some(here(3)));
    assert_eq!(one(&r)[1].requirement.nominal_path, None);
    assert_eq!(one(&r)[2].requirement.nominal_path, Some(here(3)));
}

/// What is absent and what cannot be read are told apart, and nothing is chosen from two.
#[test]
fn each_fault_of_a_measurement_has_its_own_name() {
    use Characteristic::{Item, Nominal};
    let ours = characteristics()
        // An item that is its own nominal, one of a nominal that is not there, and one of a
        // nominal of another kind.
        .replacen(
            "</CharacteristicItems>",
            "<DiameterCharacteristicItem id=\"110\"><CharacteristicNominalId>110\
             </CharacteristicNominalId></DiameterCharacteristicItem>\
             <DiameterCharacteristicItem id=\"111\"><CharacteristicNominalId>777\
             </CharacteristicNominalId></DiameterCharacteristicItem>\
             <DiameterCharacteristicItem id=\"112\"><CharacteristicNominalId>53\
             </CharacteristicNominalId></DiameterCharacteristicItem>\
             <DiameterCharacteristicItem id=\"113\"/></CharacteristicItems>",
            1,
        );
    let of = |k: u32, item_of: u32, values: &str| {
        measured("Diameter", k, "PASS", &item(item_of), values)
    };
    let bare = of(208, 101, "");
    let status = "<Status><CharacteristicStatusEnum>PASS</CharacteristicStatusEnum></Status>";
    assert!(bare.contains(status), "{bare}");
    let list = [
        of(201, 110, ""),
        of(202, 111, ""),
        of(203, 112, ""),
        of(204, 113, ""),
        of(205, 103, ""),
        of(206, 101, "<Value>1</Value><Value>2</Value>"),
        of(207, 101, "<Value combinedUncertainty=\"-1\">1</Value>"),
        bare.replacen(status, "", 1),
        bare.replacen("208", "209", 1)
            .replacen(status, "<Status/>", 1),
        bare.replacen("208", "210", 1)
            .replacen(status, &format!("{status}{status}"), 1),
        bare.replacen("208", "211", 1).replacen(">101<", ">1x<", 1),
    ];
    let t = text(MM, STANDARD, &ours, &all(&list));
    let r = results(t.as_bytes()).unwrap();
    assert_eq!(one(&r), []);
    let found: Vec<_> = r
        .skipped
        .into_iter()
        .map(|s| match s {
            Skipped::Measurement { id, why, .. } => (id.unwrap(), why),
            s => panic!("{s:?}"),
        })
        .collect();
    let flatness = || "Flatness".to_owned();
    let expected = [
        (201, Unreadable::Dangling(Nominal, Some(here(110)))),
        (202, Unreadable::Dangling(Nominal, Some(here(777)))),
        (203, Unreadable::OtherKind(Nominal, flatness())),
        (204, Unreadable::Missing("CharacteristicNominalId")),
        (205, Unreadable::OtherKind(Item, flatness())),
        (206, Unreadable::Repeated("Value")),
        (207, Unreadable::Number),
        (208, Unreadable::Missing("Status")),
        (209, Unreadable::Missing("Status")),
        (210, Unreadable::Repeated("Status")),
        (211, Unreadable::Dangling(Item, None)),
    ];
    assert_eq!(found, expected);
}

/// An identifier that is no UUID is named and the measurement stays; where the item and the
/// nominal have one each, or a designator each, both are given.
#[test]
fn identifiers_that_differ_are_both_given_and_a_wrong_one_is_named() {
    let list = [measured("Diameter", 202, "PASS", &item(102), "")];
    let marked = |on_item: &str, on_nominal: &str| {
        let ours = characteristics()
            .replacen(
                "<Designator>6.1</Designator>",
                &format!("<Designator>6.1</Designator>{on_item}"),
                1,
            )
            .replacen(&format!("<UUID>{}</UUID>", uuid(2)), on_nominal, 1);
        results(text(MM, STANDARD, &ours, &all(&list)).as_bytes()).unwrap()
    };
    let own = format!("<UUID>{}</UUID>", uuid(7));
    let stated = format!("<UUID>{}</UUID>", uuid(2));
    let r = marked(&own, &stated);
    let q = &one(&r)[0].requirement;
    assert_eq!((&q.uuid, &q.item_uuid), (&Some(uuid(2)), &Some(uuid(7))));
    assert_eq!(q.designator.as_deref(), Some("6.1"));
    assert_eq!(q.nominal_designator.as_deref(), Some("6"));
    assert_eq!(r.skipped, []);
    let r = marked(&stated, &stated);
    assert_eq!(one(&r)[0].requirement.item_uuid, None);

    let wrong = "<UUID>none</UUID>";
    let named = |of| Skipped::Uuid {
        set: 900,
        measurement: 202,
        of,
        text: "none".to_owned(),
    };
    let r = marked(&own, wrong);
    let q = &one(&r)[0].requirement;
    assert_eq!((&q.uuid, &q.item_uuid), (&Some(uuid(7)), &None));
    assert_eq!(r.skipped, [named(Characteristic::Nominal)]);
    let r = marked(wrong, "");
    assert_eq!(one(&r)[0].requirement.uuid, None);
    assert_eq!(r.skipped, [named(Characteristic::Item)]);
}

/// The verdicts on a set and on a part, which the schema has another list for.
#[test]
fn the_verdict_on_a_set_and_on_a_part_is_read() {
    let t = two_parts("2026-12-25T08:00:00Z", &[], BOTH);
    let of_set = "</MeasuredCharacteristics>\n<InspectionStatus>\
        <InspectionStatusEnum>PASS</InspectionStatusEnum>";
    assert!(t.contains(of_set));
    let with = |inner: &str| {
        let new = format!("</MeasuredCharacteristics>\n<InspectionStatus>{inner}");
        results(t.replacen(of_set, &new, 1).as_bytes()).unwrap()
    };
    let word = |w: &str| format!("<InspectionStatusEnum>{w}</InspectionStatusEnum>");
    for (text, status) in [
        (word("UNKNOWN"), Status::Unknown),
        (word("NOT_MEASURED"), Status::NotMeasured),
        (word("NOT_CALCULATED"), Status::NotCalculated),
        (
            "<OtherInspectionStatus>held</OtherInspectionStatus>".to_owned(),
            Status::Other("held".to_owned()),
        ),
    ] {
        let r = with(&text);
        assert_eq!(r.sets[0].status, Some(status));
        assert_eq!(r.components[0].status, Some(Status::Pass));
        assert_eq!(r.skipped, []);
    }
    let r = with(&word("BASIC_OR_TED"));
    assert_eq!(r.sets[0].status, None);
    let text = "BASIC_OR_TED".to_owned();
    assert_eq!(r.skipped, [Skipped::Status { of: 900, text }]);
}

/// The caller may take less of a document than this crate would, or more.
#[test]
fn the_caller_says_how_much_a_document_may_ask_for() {
    let list = [201, 202].map(|k| measured("Diameter", k, "PASS", &item(101), ""));
    let t = text(MM, STANDARD, &characteristics(), &all(&list));
    let read = |change: fn(&mut scx_qif::read::Limits, usize), n: usize| {
        let mut options = ReadOptions::default();
        change(&mut options.limits, n);
        scx_qif::read::results(t.as_bytes(), &options)
    };
    assert!(read(|l, n| l.bytes = n, t.len()).is_ok());
    let e = read(|l, n| l.bytes = n, t.len() - 1).unwrap_err();
    assert_eq!(
        (e.name(), e.kind()),
        ("qif_xml_limit", ErrorKind::Exhausted)
    );
    let e = read(|l, n| l.nodes = n, 10).unwrap_err();
    assert_eq!(
        (e.name(), e.kind()),
        ("qif_xml_limit", ErrorKind::Exhausted)
    );
    let e = read(|l, n| l.elements = n, 10).unwrap_err();
    assert_eq!(
        (e.name(), e.kind()),
        ("qif_too_many_elements", ErrorKind::Exhausted)
    );
    let r = read(|l, n| l.work = n, 1).unwrap();
    assert!(one(&r).is_empty());
    let limit =
        |s: &Skipped| matches!(s, Skipped::Measurement { why, .. } if *why == Unreadable::Limit);
    assert!(r.skipped.len() == 2 && r.skipped.iter().all(limit));
}

/// 100,000 results with an item and a nominal each, and 50,000 of one item, are all read.
#[test]
fn a_large_document_is_read_whole() {
    let each = 100_000u32;
    let (mut nominals, mut items, mut list) = (String::new(), String::new(), String::new());
    for k in 0..each {
        let (nominal, own) = (1_000_000 + k, 2_000_000 + k);
        nominals += &format!(
            "<DiameterCharacteristicNominal id=\"{nominal}\"><CharacteristicDesignator>\
             <Designator>{k}</Designator></CharacteristicDesignator>\
             </DiameterCharacteristicNominal>"
        );
        items += &format!(
            "<DiameterCharacteristicItem id=\"{own}\"><CharacteristicNominalId>{nominal}\
             </CharacteristicNominalId></DiameterCharacteristicItem>"
        );
        list += &measured(
            "Diameter",
            3_000_000 + k,
            "PASS",
            &item(own),
            "<Value>8</Value>",
        );
    }
    for k in 0..50_000 {
        list += &measured("Diameter", 4_000_000 + k, "PASS", &item(101), "<Bonus/>");
    }
    let ours = characteristics()
        .replacen(
            "</CharacteristicNominals>",
            &format!("{nominals}</CharacteristicNominals>"),
            1,
        )
        .replacen(
            "</CharacteristicItems>",
            &format!("{items}</CharacteristicItems>"),
            1,
        );
    let r = results(text(MM, STANDARD, &ours, &all(&[list])).as_bytes()).unwrap();
    assert_eq!(one(&r).len(), 150_000);
    for (m, k) in one(&r).iter().zip(0..each) {
        assert_eq!(m.requirement.designator, Some(k.to_string()));
    }
    let [Skipped::Part { of, .. }] = &r.skipped[..] else {
        panic!("{}", r.skipped.len())
    };
    assert_eq!(of.len(), 50_000);
}

/// Results put into a document this crate wrote, in mm and in inches, answer its requirement by
/// number, designator and identifier, and come in mm.
#[test]
fn results_in_a_document_this_crate_wrote_are_read_in_its_units() {
    use scx_qif::{Body, Header, LengthUnit, Mark, Part, Requirements, write};
    use scx_step::pmi::{Dimension, Item, Measured, On, Pmi, Record, Size};
    use scx_surface::Surface;

    use crate::bodies;

    let body = bodies::plate();
    let hole = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() == 4.0))
        .unwrap()
        .id();
    let requirements = Requirements {
        pmi: Pmi {
            dimensions: vec![Dimension::new(
                Measured::Size {
                    size: Size::Diameter,
                    items: vec![On {
                        body: 0,
                        item: Item::Face(hole),
                    }],
                },
                8.0,
            )],
            ..Pmi::default()
        },
        marks: vec![Mark {
            record: Record::Dimension(0),
            designator: "12".to_owned(),
            uuid: Some(uuid(1)),
        }],
    };
    let plan = scx_qif::Uuid::new(PLAN).unwrap();
    let part = Part::new("Plate", vec![Body::new("Plate", &body)]).requiring(requirements);
    for (unit, value, truth) in [
        (LengthUnit::Millimetre, "8.128", 8.128),
        (LengthUnit::Inch, "0.32", 8.128),
    ] {
        let header = Header::default().in_unit(unit);
        let w = bodies::run(|cx| write(&plan, &header, &part, cx)).unwrap();
        let number = w.requirements[0].1;
        let (text, ..) = w.into_parts();
        let own = 4_000_000_000u32;
        let items = format!(
            "<CharacteristicItems n=\"1\"><DiameterCharacteristicItem id=\"{own}\">\
             <CharacteristicNominalId>{number}</CharacteristicNominalId>\
             </DiameterCharacteristicItem></CharacteristicItems></Characteristics>"
        );
        let value = format!("<Value>{value}</Value>");
        let results_of = format!(
            "<Results><MeasurementResultsSet n=\"1\"><MeasurementResults id=\"{}\">{}\
             </MeasurementResults></MeasurementResultsSet></Results></QIFDocument>",
            own + 1,
            all(&[measured("Diameter", own + 2, "FAIL", &item(own), &value)])
        );
        assert!(text.contains("</Characteristics>"));
        let text = text.replacen("</Characteristics>", &items, 1).replacen(
            "</QIFDocument>",
            &results_of,
            1,
        );
        let r = results(text.as_bytes()).unwrap();
        assert_eq!(r.skipped, []);
        let m = &one(&r)[0];
        assert!(
            (m.value.unwrap() - truth).abs() <= truth * (f64::EPSILON * 4.0),
            "{m:?}"
        );
        assert_eq!(m.requirement.nominal, Some(here(number)));
        assert_eq!(m.requirement.designator.as_deref(), Some("12"));
        assert_eq!(m.requirement.uuid, Some(uuid(1)));
    }
}
