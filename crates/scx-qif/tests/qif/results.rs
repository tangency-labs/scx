// Written for solidcorex. Apache-2.0.
//! Measured results read with the requirements they answer. The documents are written here, by
//! hand, element by element.

use std::f64::consts::PI;

use scx_num::error::ErrorKind;
use scx_p21::units::Units;
use scx_qif::read::{
    Malformed, Measurement, Quantity, ReadError, Reference, Results, Skipped, Status, Unreadable,
};

use crate::model::{kept, uuid};

fn results(bytes: &[u8]) -> Result<Results, ReadError> {
    scx_qif::read::results(bytes, None)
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
    assert_eq!(b.requirement.item, here(3));
    assert_eq!(b.requirement.nominal, Some(there(44)));
    assert_eq!(b.requirement.uuid, Some(uuid(9)));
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
        set: 900,
        name: name.to_owned(),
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
            m(202, Unreadable::Item),
            m(203, Unreadable::Item),
            m(204, Unreadable::Number),
            m(205, Unreadable::Number),
            m(206, Unreadable::Unit),
            m(207, Unreadable::Incomplete),
            m(208, Unreadable::Kind("UserDefinedMass".to_owned())),
            m(209, Unreadable::Item),
            m(210, Unreadable::Item),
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
    let r = scx_qif::read::results(bytes.as_bytes(), Some(inches_and_turns)).unwrap();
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
    let mut rng = scx_num::hash::Rng::new(0x5149_4600);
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
            dimensions: vec![Dimension {
                measured: Measured::Size {
                    size: Size::Diameter,
                    items: vec![On {
                        body: 0,
                        item: Item::Face(hole),
                    }],
                },
                value: 8.0,
                limits: None,
                qualifier: None,
                datum: None,
            }],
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
    let (text, _) = w.into_parts();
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
        why: Unreadable::Incomplete,
    };
    assert_eq!(r.skipped.len(), 20_000);
    assert!(r.skipped.iter().all(|s| *s == none));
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
    let e = with("<AsmPathId>0</AsmPathId>").unwrap_err();
    assert_eq!((e.name(), e.kind()), ("qif_id", ErrorKind::Refused));
}
