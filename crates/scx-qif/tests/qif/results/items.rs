// Written for solidcorex. Apache-2.0.
//! Three inspections refer to the same diameter and position in a separate plan.

use scx_qif::Uuid;
use scx_qif::read::{
    ItemDocument, ItemResolution, Malformed, ReadError, ReadOptions, Skipped, Status, Unreadable,
    item_document, plan_document,
};

use super::{MM, OWN, PLAN, STANDARD, all, characteristics, item, measured, results, text};
use crate::model::{kept, uuid};

const ITEMS: &str = r#"<Characteristics><FormalStandardId>800</FormalStandardId>
<CharacteristicDefinitions n="2">
  <DiameterCharacteristicDefinition id="1"><NonTolerance>MEASURED</NonTolerance></DiameterCharacteristicDefinition>
  <PositionCharacteristicDefinition id="2"><ToleranceValue>0.100</ToleranceValue>
    <MaterialCondition>NONE</MaterialCondition><ZoneShape><DiametricalZone/></ZoneShape>
  </PositionCharacteristicDefinition>
</CharacteristicDefinitions>
<CharacteristicNominals n="2">
  <DiameterCharacteristicNominal id="3"><CharacteristicDefinitionId>1</CharacteristicDefinitionId></DiameterCharacteristicNominal>
  <PositionCharacteristicNominal id="4"><CharacteristicDefinitionId>2</CharacteristicDefinitionId></PositionCharacteristicNominal>
</CharacteristicNominals>
<CharacteristicItems n="2">
  <DiameterCharacteristicItem id="21"><CharacteristicNominalId>3</CharacteristicNominalId></DiameterCharacteristicItem>
  <PositionCharacteristicItem id="22"><CharacteristicNominalId>4</CharacteristicNominalId></PositionCharacteristicItem>
</CharacteristicItems></Characteristics>"#;

fn plan() -> String {
    format!(
        r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="999">
        <QPId>{PLAN}</QPId>{STANDARD}<FileUnits>{MM}</FileUnits>{ITEMS}
        <Plan><UnorderedPlanRoot><Steps n="1"><MeasureEvaluateSpecified>
        <CharacteristicItemIds n="2"><Id>21</Id><Id>22</Id></CharacteristicItemIds>
        </MeasureEvaluateSpecified></Steps></UnorderedPlanRoot></Plan></QIFDocument>"#
    )
}

fn report(number: u32) -> String {
    let reference = |target: u32| {
        format!(r#"<CharacteristicItemId xId="{target}">{number}</CharacteristicItemId>"#)
    };
    let set = |id, first| {
        let readings = all(&[
            measured(
                "Diameter",
                first,
                "PASS",
                &reference(21),
                "<Value>10</Value>",
            ),
            measured(
                "Position",
                first + 1,
                "PASS",
                &reference(22),
                "<Value>0</Value>",
            ),
        ]);
        format!(
            r#"<MeasurementResults id="{id}"><ThisResultsInstanceQPId>{}</ThisResultsInstanceQPId>
            {readings}<InspectionStatus><InspectionStatusEnum>PASS</InspectionStatusEnum></InspectionStatus>
            </MeasurementResults>"#,
            uuid(id)
        )
    };
    format!(
        r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="999">
        <QPId>{OWN}</QPId><ExternalQIFReferences n="1">
        <ExternalQIFDocument id="{number}"><QPId>{PLAN}</QPId><URI>plan.qif</URI></ExternalQIFDocument>
        </ExternalQIFReferences>{STANDARD}<FileUnits>{MM}</FileUnits>
        <Results><MeasurementResultsSet n="3">{}{}{}</MeasurementResultsSet></Results></QIFDocument>"#,
        set(901, 11),
        set(902, 13),
        set(903, 15)
    )
}

fn index(xml: &str) -> ItemDocument {
    item_document(xml.as_bytes(), &ReadOptions::default()).unwrap()
}

#[test]
fn links_use_the_plan_identifier_and_item_in_either_order() {
    let xml = kept("items_plan", plan());
    let original = kept("items_report", report(101));
    let plan = plan_document(xml.as_bytes(), &ReadOptions::default()).unwrap();
    assert_eq!(plan.document(), &Uuid::new(PLAN).unwrap());
    for source in [original, report(107)] {
        let report = results(source.as_bytes()).unwrap();
        assert!(report.skipped.is_empty());
        let mut docs = [index(&source), index(&xml)];
        for _ in 0..2 {
            let links = report.resolve_external_items(&docs);
            assert_eq!(links.len(), 6);
            for (link, (set, measurement, item, kind)) in links.iter().zip([
                (901, 11, 21, "Diameter"),
                (901, 12, 22, "Position"),
                (902, 13, 21, "Diameter"),
                (902, 14, 22, "Position"),
                (903, 15, 21, "Diameter"),
                (903, 16, 22, "Position"),
            ]) {
                assert_eq!((link.set, link.measurement), (set, measurement));
                assert_eq!((link.document, link.item), (plan.document(), item));
                assert_eq!(link.resolution, ItemResolution::Resolved { kind });
            }
            docs.reverse();
        }
    }
}

#[test]
fn a_passing_diameter_cannot_link_to_a_position() {
    let source = report(101).replacen(r#"xId="21""#, r#"xId="22""#, 1);
    let report = results(source.as_bytes()).unwrap();
    let original = report.clone();
    let mut docs = [index(&source), index(&plan())];
    for _ in 0..2 {
        let links = report.resolve_external_items(&docs);
        assert_eq!(links.len(), 6);
        let first = &links[0];
        assert_eq!((first.measurement, first.item), (11, 22));
        assert_eq!(first.document, &Uuid::new(PLAN).unwrap());
        assert_eq!(
            first.resolution,
            ItemResolution::OtherKind {
                expected: "Diameter",
                actual: "Position"
            }
        );
        assert!(
            links[1..]
                .iter()
                .all(|l| matches!(l.resolution, ItemResolution::Resolved { .. }))
        );
        docs.reverse();
    }
    let reading = &report.sets[0].measurements[0];
    assert_eq!(reading.status, Status::Pass);
    assert_eq!(reading.value, Some(10.0));
    assert_eq!(reading.requirement.item.id, 22);
    assert_eq!(
        reading.requirement.item.document,
        Some(Uuid::new(PLAN).unwrap())
    );
    assert_eq!(report, original);
}

#[test]
fn the_same_numbers_here_or_in_another_plan_cannot_supply_a_link() {
    let source = report(101).replace("<Results>", &format!("{ITEMS}<Results>"));
    let report = results(source.as_bytes()).unwrap();
    let docs = [
        index(&source),
        index(&plan().replace(PLAN, uuid(71).as_str())),
    ];
    for supplied in [&docs[..0], &docs[..1], &docs[..]] {
        let links = report.resolve_external_items(supplied);
        assert_eq!(links.len(), 6);
        assert!(
            links
                .iter()
                .all(|link| link.resolution == ItemResolution::MissingDocument)
        );
    }
    let local = text(
        MM,
        STANDARD,
        &characteristics(),
        &all(&[measured(
            "Diameter",
            201,
            "PASS",
            &item(101),
            "<Value>10</Value>",
        )]),
    );
    let local = results(local.as_bytes()).unwrap();
    assert_eq!(local.sets[0].measurements.len(), 1);
    assert!(local.resolve_external_items(&docs).is_empty());
}

#[test]
fn a_repeated_document_is_ambiguous_even_if_only_one_has_the_item() {
    let report = results(report(101).as_bytes()).unwrap();
    let empty = text(MM, "", "", "").replace(OWN, &PLAN.to_ascii_uppercase());
    let mut docs = [index(&empty), index(&plan())];
    assert_eq!(docs[0].document(), docs[1].document());
    let missing = report.resolve_external_items(&docs[..1]);
    assert_eq!(missing.len(), 6);
    assert!(
        missing
            .iter()
            .all(|l| l.resolution == ItemResolution::MissingItem)
    );
    for _ in 0..2 {
        let links = report.resolve_external_items(&docs);
        assert_eq!(links.len(), 6);
        assert!(
            links
                .iter()
                .all(|l| l.resolution == ItemResolution::RepeatedDocument)
        );
        docs.reverse();
    }
}

#[test]
fn duplicate_items_are_refused_only_when_the_item_index_is_requested() {
    let xml = plan().replace(r#"id="22""#, r#"id="21""#);
    let opts = ReadOptions::default();
    assert!(plan_document(xml.as_bytes(), &opts).is_ok());
    assert!(matches!(
        item_document(xml.as_bytes(), &opts),
        Err(ReadError::Malformed {
            what: Malformed::RepeatedId,
            ..
        })
    ));
}

/// A reading that can't be read has no link to check. It is not missing without a word.
#[test]
fn a_reading_that_is_not_read_is_named_beside_the_links() {
    let source = report(101).replacen("<Value>10</Value>", "<Value>ten</Value>", 1);
    let report = results(source.as_bytes()).unwrap();
    let docs = [index(&plan())];
    let links = report.resolve_external_items(&docs);
    assert_eq!(links.len(), 5);
    assert!(links.iter().all(|l| l.measurement != 11));
    assert_eq!(
        report.skipped,
        [Skipped::Measurement {
            set: 901,
            id: Some(11),
            why: Unreadable::Number
        }]
    );
}

/// Item 21 of the plan taken for a nominal's number, 3: the document is there, the item is not.
#[test]
fn a_number_of_something_else_is_no_item() {
    let source = report(101).replacen(r#"xId="21""#, r#"xId="3""#, 1);
    let report = results(source.as_bytes()).unwrap();
    let docs = [index(&plan())];
    let links = report.resolve_external_items(&docs);
    assert_eq!(links[0].item, 3);
    assert_eq!(links[0].resolution, ItemResolution::MissingItem);
}

/// Only XML's white space goes from round a number or an identifier. Any other is part of it.
fn spaced(from: &str, to: impl Fn(&str) -> String, bad: Malformed) {
    let report = results(report(101).as_bytes()).unwrap();
    let plan = plan();
    assert_eq!(plan.matches(from).count(), 1);
    let read = |space: &str| {
        let xml = plan.replace(from, &to(space));
        item_document(xml.as_bytes(), &ReadOptions::default())
    };
    for space in [" ", "\t", "\n"] {
        let docs = [read(space).unwrap()];
        let links = report.resolve_external_items(&docs);
        assert_eq!(links.len(), 6);
        assert!(
            links
                .iter()
                .all(|l| matches!(l.resolution, ItemResolution::Resolved { .. }))
        );
    }
    for space in ["&#xA0;", "\u{a0}", "&#x2003;", "\u{2003}"] {
        assert!(
            matches!(read(space), Err(ReadError::Malformed { what, .. }) if what == bad),
            "{space:?}"
        );
    }
}

#[test]
fn a_no_break_space_is_part_of_an_item_number() {
    spaced(
        r#"<DiameterCharacteristicItem id="21">"#,
        |space| format!(r#"<DiameterCharacteristicItem id="{space}21">"#),
        Malformed::Id,
    );
}

#[test]
fn a_no_break_space_is_part_of_a_document_identifier() {
    spaced(
        &format!("<QPId>{PLAN}</QPId>"),
        |space| format!("<QPId>{space}{PLAN}</QPId>"),
        Malformed::Uuid,
    );
}
