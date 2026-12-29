// Written for solidcorex. Apache-2.0.
//! One 8 mm bore, two methods and four fixtures (#1987).

use scx_qif::read::{
    Malformed, PlanFile, PlanReference, PlanResolution, PlanScope, PlanWriteError, ReadError,
    ReadOptions, Reference, RuleFinding, RuleReference, UnreadPlanForm, plan_document, plan_file,
};

use super::{MM, STANDARD};
use crate::model::{kept, uuid};

const BORE: &str = r#"<Characteristics><FormalStandardId>800</FormalStandardId>
<CharacteristicDefinitions n="1"><DiameterCharacteristicDefinition id="1">
<NonTolerance>MEASURED</NonTolerance></DiameterCharacteristicDefinition></CharacteristicDefinitions>
<CharacteristicNominals n="1"><DiameterCharacteristicNominal id="51">
<CharacteristicDefinitionId>1</CharacteristicDefinitionId><TargetValue>8</TargetValue>
</DiameterCharacteristicNominal></CharacteristicNominals>
<CharacteristicItems n="1"><DiameterCharacteristicItem id="101">
<CharacteristicNominalId>51</CharacteristicNominalId></DiameterCharacteristicItem>
</CharacteristicItems></Characteristics>"#;

const PREFERENCES: &str = r#"<PreferredActionMethodId>11</PreferredActionMethodId>
<AlternativeActionMethodIds n="1"><Id>12</Id></AlternativeActionMethodIds>
<PreferredResourceIds n="1"><Id>21</Id></PreferredResourceIds>"#;

fn document(doc: usize, body: &str) -> String {
    format!(
        r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="800">
<QPId>{}</QPId>{body}</QIFDocument>"#,
        uuid(doc)
    )
}

fn version(k: usize) -> String {
    format!(
        "<Version><TimeCreated>2026-01-01T12:00:00Z</TimeCreated><ThisInstanceQPId>{}</ThisInstanceQPId></Version>",
        uuid(k)
    )
}

fn rules(k: usize, points: usize) -> String {
    format!(
        r#"<Rules>{}<FeatureRules><IfThenElseFeatureRules n="1">
<IfThenCircleRule><SamplingCategoryIs val="3"/><ThenPoints><NumberOfPoints>{points}</NumberOfPoints>
</ThenPoints></IfThenCircleRule></IfThenElseFeatureRules></FeatureRules></Rules>"#,
        version(k)
    )
}

fn roles() -> String {
    format!(
        "<RulesUsedQPId><ItemQPId>{}</ItemQPId><DocumentQPId>{}</DocumentQPId></RulesUsedQPId>\
        <RulesToUseQPId><ItemQPId>{}</ItemQPId><DocumentQPId>{}</DocumentQPId></RulesToUseQPId>",
        uuid(1),
        uuid(42),
        uuid(2),
        uuid(43)
    )
}

fn input(reverse: bool) -> String {
    let mut fixtures =
        [1, 2, 3, 4].map(|i| format!(r#"<Fixture id="2{i}"><Name>F{i}</Name></Fixture>"#));
    let mut methods = [("Manual", 1, 2), ("Gage", 2, 3)].map(|(name, m, f)| format!(
        r#"<{name}MeasureFeatureMethod id="1{m}"><ChosenResourceIds n="1"><Id>2{f}</Id></ChosenResourceIds></{name}MeasureFeatureMethod>"#
    ));
    if reverse {
        fixtures.reverse();
        methods.reverse();
    }
    document(
        41,
        &format!(
            r#"{STANDARD}<FileUnits>{MM}</FileUnits>
<MeasurementResources><Fixtures n="4">{}</Fixtures></MeasurementResources>
{BORE}<Plan>{}{}<ActionMethods n="2">{}</ActionMethods>
<UnorderedPlanRoot><Steps n="1"><MeasureEvaluateSpecified>{PREFERENCES}
<CharacteristicItemIds n="1"><Id>101</Id></CharacteristicItemIds>
</MeasureEvaluateSpecified></Steps></UnorderedPlanRoot></Plan>{}"#,
            fixtures.concat(),
            version(7),
            roles(),
            methods.concat(),
            rules(1, 7)
        ),
    )
}

fn read(xml: &str) -> PlanFile<'_> {
    plan_file(xml, &ReadOptions::default()).unwrap()
}

fn local(id: u32) -> Reference {
    Reference { document: None, id }
}

fn check(file: &PlanFile<'_>, second: u32, fixtures: &[u32]) {
    let c = file.choices();
    assert_eq!(
        c.rules_used,
        Some(RuleReference {
            item: uuid(1),
            documents: vec![uuid(42)]
        })
    );
    assert_eq!(
        c.rules_to_use,
        Some(RuleReference {
            item: uuid(2),
            documents: vec![uuid(43)]
        })
    );
    assert_eq!(c.actions.len(), 1);
    let action = &c.actions[0];
    assert_eq!(action.characteristics, [local(101)]);
    assert_eq!(action.preferred_method, Some(local(11)));
    assert_eq!(action.alternatives, [local(12)]);
    assert_eq!(action.preferred_resources, [local(21)]);
    assert_eq!(c.methods[&11].chosen_resources, [local(22)]);
    assert_eq!(c.methods[&12].chosen_resources, [local(second)]);
    assert_eq!(c.resources.keys().copied().collect::<Vec<_>>(), fixtures);
}

#[test]
fn the_action_and_each_method_keep_their_own_resources() {
    for (reverse, suffix) in [(false, "forward"), (true, "reverse")] {
        let xml = kept(&format!("choices_{suffix}"), input(reverse));
        let mut file = read(&xml);
        check(&file, 23, &[21, 22, 23, 24]);
        assert_eq!(file.choices(), read(&input(!reverse)).choices());
        assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), xml);
        let reference = PlanReference::Instance {
            item: uuid(7),
            documents: vec![uuid(41)],
        };
        assert!(matches!(
            reference.resolve(&uuid(1), std::slice::from_ref(file.original())),
            PlanResolution::Resolved { .. }
        ));
        file.set_fixture(12, 0, 24).unwrap();
        check(&file, 24, &[21, 22, 23, 24]);
        let whole = kept(
            &format!("choices_whole_{suffix}"),
            file.write(PlanScope::WholeDocument).unwrap(),
        );
        assert_eq!(whole, xml.replace("<Id>23</Id>", "<Id>24</Id>"));
        check(&read(&whole), 24, &[21, 22, 23, 24]);
        let part = kept(
            &format!("choices_part_{suffix}"),
            file.write(PlanScope::Dependencies).unwrap(),
        );
        check(&read(&part), 24, &[21, 22, 24]);
        assert!(part.contains(r#"<Fixtures n="3">"#));
        assert!(!part.contains("F3"));
        assert!(part.contains(BORE));
        assert!(part.contains(&rules(1, 7)));
    }
}

#[test]
fn a_second_reference_keeps_a_fixture() {
    let xml = input(false)
        .replace(
            r#"<ChosenResourceIds n="1"><Id>22</Id>"#,
            r#"<ChosenResourceIds n="2"><Id>22</Id><Id>23</Id>"#,
        )
        .replace(
            r#"<ActionMethods n="2">"#,
            r#"<ActionMethods n="3"><ManualMeasureFeatureMethod id="901"/>"#,
        )
        .replace("idMax=\"800\"", "idMax=\"901\"");
    let mut file = read(&xml);
    file.set_fixture(12, 0, 24).unwrap();
    let part = kept(
        "choices_shared",
        file.write(PlanScope::Dependencies).unwrap(),
    );
    assert_eq!(
        read(&part).choices().methods[&11].chosen_resources,
        [local(22), local(23)]
    );
    assert!(part.contains("F3"));
    assert!(!part.contains("901"));
    assert!(part.contains("idMax=\"800\""));
    assert!(part.contains(r#"<ActionMethods n="2">"#));
}

#[test]
fn conflicting_copies_and_missing_rules_are_separate_for_each_role() {
    let xml = input(false);
    let file = read(&xml);
    let used = file.choices().rules_used.as_ref().unwrap();
    let next = file.choices().rules_to_use.as_ref().unwrap();
    let same = kept("choices_r1", document(42, &rules(1, 7)));
    let different = kept("choices_conflict", document(42, &rules(1, 8)));
    let wrong = document(43, &rules(1, 7));
    let right = kept("choices_r2", document(43, &rules(2, 9)));
    for docs in [
        [read(&different), read(&wrong)],
        [read(&wrong), read(&different)],
    ] {
        assert_eq!(used.check(&file, &docs).findings, [RuleFinding::Conflict]);
        assert_eq!(
            next.check(&file, &docs).findings,
            [RuleFinding::NoSuchRules(uuid(43))]
        );
    }
    assert_eq!(
        next.check(&file, &[read(&different)]).findings,
        [RuleFinding::MissingDocument(uuid(43))]
    );
    assert_eq!(
        used.check(&file, &[read(&same), read(&same)]).findings,
        [RuleFinding::RepeatedDocument(uuid(42))]
    );
    let docs = [read(&same), read(&right)];
    assert!(used.check(&file, &docs).findings.is_empty());
    assert!(next.check(&file, &docs).findings.is_empty());
    let open = RuleReference {
        item: uuid(2),
        documents: vec![],
    };
    assert_eq!(
        open.check(&file, &[]).findings,
        [RuleFinding::UnknownInstance]
    );
    assert!(open.check(&file, &docs).findings.is_empty());
}

#[test]
fn absence_does_not_choose_a_method_or_copy_a_role() {
    let xml = input(false)
        .replace(&roles(), "")
        .replace(PREFERENCES, "")
        .replace(
            r#"<ChosenResourceIds n="1"><Id>22</Id></ChosenResourceIds>"#,
            "",
        );
    let file = read(&xml);
    let c = file.choices();
    assert_eq!(c.rules_used, None);
    assert_eq!(c.rules_to_use, None);
    assert_eq!(c.actions[0].preferred_method, None);
    assert!(c.actions[0].preferred_resources.is_empty());
    assert!(c.actions[0].alternatives.is_empty());
    assert!(c.methods[&11].chosen_resources.is_empty());
    assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), xml);
    let part = kept(
        "choices_absent",
        file.write(PlanScope::Dependencies).unwrap(),
    );
    assert!(!part.contains("<Rules"));
    assert!(!part.contains("<ActionMethods"));
    assert!(!part.contains("<Fixtures"));
}

#[test]
fn unrecognized_forms_keep_their_own_numbers_and_references() {
    let xml = input(false)
        .replace("GageMeasureFeatureMethod", "LaserRadarMeasureFeatureMethod")
        .replace(r#"<Fixtures n="4">"#, r#"<Fixtures n="3">"#)
        .replace(r#"<Fixture id="23"><Name>F3</Name></Fixture>"#, "")
        .replace(
            "</Fixtures>",
            r#"</Fixtures><MeasurementDevices n="1">
            <MeasurementDevice id="23"><Name>CMM</Name></MeasurementDevice></MeasurementDevices>"#,
        )
        .replace("IfThenCircleRule", "IfThenPlaneRule");
    let xml = kept("choices_unread", xml);
    let file = read(&xml);
    check(&file, 23, &[21, 22, 23, 24]);
    assert_eq!(
        file.unread(),
        [
            UnreadPlanForm::Method(12, "LaserRadarMeasureFeatureMethod".into()),
            UnreadPlanForm::Resource(23, "MeasurementDevice".into()),
            UnreadPlanForm::Rule(Some(uuid(1)), "IfThenPlaneRule".into()),
        ]
    );
    assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), xml);
    assert_eq!(
        file.write(PlanScope::Dependencies),
        Err(PlanWriteError::Unsupported(
            "LaserRadarMeasureFeatureMethod".into()
        ))
    );
}

#[test]
fn an_external_number_cannot_be_edited_as_a_local_one() {
    let xml = input(false).replace(STANDARD, &format!(
        r#"<ExternalQIFReferences n="1"><ExternalQIFDocument id="5"><QPId>{}</QPId><URI>never-open.qif</URI></ExternalQIFDocument></ExternalQIFReferences>{STANDARD}"#,uuid(44)))
        .replace("<Id>23</Id>", r#"<Id xId="23">5</Id>"#);
    let xml = kept("choices_external", xml);
    let mut file = read(&xml);
    assert_eq!(
        file.choices().methods[&12].chosen_resources,
        [Reference {
            document: Some(uuid(44)),
            id: 23
        }]
    );
    assert_eq!(file.set_fixture(12, 0, 24), Err(PlanWriteError::Choice(0)));
    assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), xml);
    assert_eq!(
        file.write(PlanScope::Dependencies),
        Err(PlanWriteError::Unsupported("xId".into()))
    );
}

#[test]
fn bad_links_edits_and_limits_fail_without_guessing() {
    let xml = input(false);
    let mut file = read(&xml);
    assert_eq!(file.set_fixture(10, 0, 24), Err(PlanWriteError::Method(10)));
    assert_eq!(file.set_fixture(12, 1, 24), Err(PlanWriteError::Choice(1)));
    assert_eq!(
        file.set_fixture(12, 0, 11),
        Err(PlanWriteError::Fixture(11))
    );
    assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), xml);
    let dangling = xml.replace("<Id>23</Id>", "<Id>25</Id>");
    assert_eq!(
        read(&dangling).write(PlanScope::Dependencies),
        Err(PlanWriteError::Missing(25))
    );
    for (bad, expected) in [
        (xml.replace("id=\"12\"", "id=\"11\""), Malformed::RepeatedId),
        (xml.replace("23</Id>", "0</Id>"), Malformed::Id),
        (
            xml.replace(&roles(), &roles().repeat(2)),
            Malformed::Repeated("RulesUsedQPId"),
        ),
        (xml.replace(uuid(2).as_str(), "bad"), Malformed::Uuid),
    ] {
        assert!(
            matches!(plan_file(&bad, &ReadOptions::default()), Err(ReadError::Malformed { what, .. }) if what == expected)
        );
    }
    let mut options = ReadOptions::default();
    options.limits.elements = 2;
    assert!(matches!(
        plan_file(&xml, &options),
        Err(ReadError::TooManyElements)
    ));
    options.limits.bytes = xml.len() - 1;
    assert!(matches!(
        plan_file(&xml, &options),
        Err(ReadError::Xml { .. })
    ));
}

#[test]
fn unused_definitions_do_not_pull_in_resources_or_set_the_highest_id() {
    let xml = input(false)
        .replace("idMax=\"800\"", "idMax=\"920\"")
        .replace(r#"<ActionMethods n="2">"#, r#"<ActionMethods n="3">
            <ManualMeasureFeatureMethod id="910"><ChosenResourceIds n="1"><Id>23</Id>
            </ChosenResourceIds></ManualMeasureFeatureMethod>"#)
        .replace(r#"<StandardsDefinitions n="1">"#,r#"<StandardsDefinitions n="2">
            <Standard id="920"><Organization><StandardsOrganizationEnum>ISO</StandardsOrganizationEnum>
            </Organization><Designator>ISO 8015</Designator></Standard>"#)
        .replace("<Id>23</Id></ChosenResourceIds>",r#"<q:Id xmlns:q="http://qifstandards.org/xsd/qif3">23</q:Id></ChosenResourceIds>"#);
    let mut file = read(&xml);
    file.set_fixture(12, 0, 24).unwrap();
    let whole = file.write(PlanScope::WholeDocument).unwrap();
    assert!(whole.contains("<Id>23</Id>"));
    assert!(whole.contains(">24</q:Id>"));
    let part = kept(
        "choices_subset",
        file.write(PlanScope::Dependencies).unwrap(),
    );
    check(&read(&part), 24, &[21, 22, 24]);
    assert!(part.contains("idMax=\"800\""));
    assert!(part.contains(r#"<StandardsDefinitions n="1">"#));
    assert!(part.contains(r#"<Standard id="800">"#));
    assert!(part.contains("<Designator>ISO 1101</Designator>"));
    assert!(!part.contains("910"));
    assert!(!part.contains("920"));
}

#[test]
fn a_retained_group_cannot_lose_an_item_even_when_the_nominal_survives() {
    let grouped = |members: &str| {
        input(false)
            .replace(
                r#"<CharacteristicItems n="1">"#,
                r#"<CharacteristicItems n="2">"#,
            )
            .replace(
                "</CharacteristicItems>",
                &format!(
                    r#"<DiameterCharacteristicItem id="102">
<CharacteristicNominalId>51</CharacteristicNominalId></DiameterCharacteristicItem>
</CharacteristicItems><CharacteristicGroups n="1">
<CharacteristicGroup id="201">{members}</CharacteristicGroup></CharacteristicGroups>"#
                ),
            )
    };
    for members in [
        r#"<CharacteristicItemIds n="1"><Id>102</Id></CharacteristicItemIds>"#,
        r#"<CharacteristicItemIds n="2"><Id>101</Id><Id>102</Id></CharacteristicItemIds>"#,
    ] {
        let xml = grouped(members);
        let file = read(&xml);
        assert_eq!(file.choices().actions[0].characteristics, [local(101)]);
        assert_eq!(
            file.write(PlanScope::Dependencies),
            Err(PlanWriteError::Unsupported("CharacteristicGroup".into()))
        );
        assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), xml);
    }

    let members = r#"<CharacteristicItemIds n="1"><Id>101</Id></CharacteristicItemIds>"#;
    let xml = grouped(members);
    let part = kept(
        "choices_group",
        read(&xml).write(PlanScope::Dependencies).unwrap(),
    );
    let group = format!(r#"<CharacteristicGroup id="201">{members}</CharacteristicGroup>"#);
    assert!(part.contains(&group));
    assert!(part.contains(r#"<CharacteristicItems n="1"><DiameterCharacteristicItem id="101">"#));
    assert!(!part.contains(r#"id="102""#));
}

#[test]
fn selection_refuses_unchecked_dependencies_and_an_edit_cannot_reuse_a_signature() {
    let unknown = input(false)
        .replace("<FeatureRules>", "<FutureRules>")
        .replace("</FeatureRules>", "</FutureRules>");
    let file = read(&unknown);
    assert_eq!(
        file.write(PlanScope::Dependencies),
        Err(PlanWriteError::Unsupported("FutureRules".into()))
    );
    assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), unknown);
    let signed = input(false).replace("</QIFDocument>", "<Signature/></QIFDocument>");
    let mut file = read(&signed);
    assert_eq!(file.write(PlanScope::WholeDocument).unwrap(), signed);
    file.set_fixture(12, 0, 24).unwrap();
    assert_eq!(
        file.write(PlanScope::WholeDocument),
        Err(PlanWriteError::Unsupported("Signature".into()))
    );
}

/// The error of a document that is read, but not taken.
fn malformed(xml: &str) -> Malformed {
    match plan_file(xml, &ReadOptions::default()).map(|f| f.choices().clone()) {
        Err(ReadError::Malformed { what, .. }) => what,
        other => panic!("{other:?}"),
    }
}

/// QIF gives the links of a plan no assembly path. One that has it is no plain number.
#[test]
fn a_link_with_an_assembly_path_is_not_taken_for_a_local_one() {
    let xml = input(false);
    for link in ["<Id>23</Id>", "<Id>21</Id>", "<Id>12</Id>", "<Id>101</Id>"] {
        for attribute in ["asmPathId", "asmPathXId"] {
            let with = link.replace("<Id>", &format!("<Id {attribute}=\"5\">"));
            assert_eq!(
                malformed(&xml.replace(link, &with)),
                Malformed::Attribute(attribute),
                "{with}"
            );
        }
    }
}

/// A plan or rule read for an edit is compared as one read by `plan_document`: only XML's own
/// white space goes from the ends of a token.
#[test]
fn a_no_break_space_is_part_of_a_token_here_too() {
    let r1 = rules(1, 7);
    let spaced = |space: &str| r1.replace("val=\"3\"", &format!("val=\"{space}3\""));
    let xml = input(false);
    let file = read(&xml);
    let used = file.choices().rules_used.as_ref().unwrap();
    for (space, expected) in [
        (" ", vec![]),
        ("&#xA0;", vec![RuleFinding::Conflict]),
        ("\u{2003}", vec![RuleFinding::Conflict]),
    ] {
        let copy = document(42, &spaced(space));
        assert_eq!(used.check(&file, &[read(&copy)]).findings, expected);
    }
    let step = "<UnorderedPlanRoot>";
    for space in ["", " ", "&#xA0;"] {
        let xml = xml.replace(
            step,
            &format!("<Measurands><Parameter>{space}A</Parameter></Measurands>{step}"),
        );
        let plain = plan_document(xml.as_bytes(), &ReadOptions::default()).unwrap();
        assert_eq!(read(&xml).original(), &plain);
    }
}

/// Copies can agree on a number and mean two devices by it. The answer says which numbers.
#[test]
fn copies_of_rules_that_agree_name_the_local_numbers_they_share() {
    let device = |link: &str| {
        rules(1, 7).replace(
            "</Rules>",
            &format!(
                "<DMESelectionRules n=\"1\"><DMEDecisionRule><DMEId>{link}</DMEId></DMEDecisionRule></DMESelectionRules></Rules>"
            ),
        )
    };
    let xml = input(false).replace(&rules(1, 7), &device("23"));
    let file = read(&xml);
    let used = file.choices().rules_used.as_ref().unwrap();
    let same = document(42, &device("23"));
    let other = document(42, &device("24"));
    let check = used.check(&file, &[read(&same)]);
    assert!(check.findings.is_empty());
    assert_eq!(check.documents, [uuid(41), uuid(42)]);
    assert_eq!(check.unchecked, [23]);
    let check = used.check(&file, &[read(&other)]);
    assert_eq!(check.findings, [RuleFinding::Conflict]);
    assert!(check.unchecked.is_empty());
    // One copy means what its own document says.
    let plain = input(false).replace(&rules(1, 7), "");
    let check = used.check(&read(&plain), &[read(&same)]);
    assert!(check.findings.is_empty());
    assert_eq!(check.documents, [uuid(42)]);
    assert!(check.unchecked.is_empty());
}

/// F3 leaves the selection. Nothing that stays may still name it, wherever it stands.
#[test]
fn a_selection_names_nothing_that_is_gone() {
    let root = "<UnorderedPlanRoot>";
    let instruction = |file: String| {
        file.replace(
            "<ActionMethods",
            "<WorkInstructions n=\"1\"><TextInstruction id=\"301\"><TextInstruction> Hold F4</TextInstruction></TextInstruction></WorkInstructions><ActionMethods",
        )
    };
    let measurand = |item: u32| {
        instruction(input(false)).replace(
            root,
            &format!(
                "<Measurands n=\"1\"><EvaluateCharacteristicMeasurand id=\"302\"><CharacteristicItemId>{item}</CharacteristicItemId></EvaluateCharacteristicMeasurand></Measurands>{root}"
            ),
        ).replace(
            "<CharacteristicItems n=\"1\">",
            "<CharacteristicItems n=\"2\"><DiameterCharacteristicItem id=\"102\"><CharacteristicNominalId>51</CharacteristicNominalId></DiameterCharacteristicItem>",
        )
    };
    let rule = |object: u32| {
        input(false).replace(
            "</NumberOfPoints>",
            &format!("</NumberOfPoints><ArithmeticParameterValue><ObjectId>{object}</ObjectId></ArithmeticParameterValue>"),
        )
    };
    let write = |xml: &str| {
        let mut file = read(xml);
        file.set_fixture(12, 0, 24).unwrap();
        file.write(PlanScope::WholeDocument).unwrap();
        file.write(PlanScope::Dependencies)
    };
    let gone = |name: &str| Err(PlanWriteError::Unsupported(name.into()));
    assert_eq!(write(&measurand(102)), gone("CharacteristicItemId"));
    assert_eq!(write(&rule(23)), gone("ObjectId"));
    assert_eq!(write(&rule(777)), Err(PlanWriteError::Missing(777)));
    let listed = |target: u32| {
        instruction(input(false)).replace(
            "</ChosenResourceIds></Gage",
            &format!("</ChosenResourceIds><WorkInstructionIds n=\"1\"><Id>{target}</Id></WorkInstructionIds></Gage"),
        )
    };
    assert_eq!(write(&listed(23)), gone("WorkInstructionIds"));
    for (xml, stays) in [
        (measurand(101), "<CharacteristicItemId>101<"),
        (rule(24), "<ObjectId>24<"),
        (listed(301), "<TextInstruction> Hold F4<"),
    ] {
        let part = write(&xml).unwrap();
        assert!(part.contains(stays), "{part}");
        assert!(!part.contains("F3"));
        read(&part);
    }
    let twice = input(false).replace("</Characteristics>", "</Characteristics><Characteristics/>");
    assert_eq!(write(&twice), Err(PlanWriteError::Structure));
}

/// What a method, a step or the plan has beside its choices is not left out without a word.
#[test]
fn work_instructions_are_named_as_not_read() {
    let list = "<WorkInstructionIds n=\"1\"><Id>301</Id></WorkInstructionIds>";
    let xml = input(false)
        .replace(
            "<ActionMethods",
            "<WorkInstructions n=\"1\"><TextInstruction id=\"301\"><TextInstruction>Clean</TextInstruction></TextInstruction></WorkInstructions><ActionMethods",
        )
        .replace("</ChosenResourceIds></Gage", &format!("</ChosenResourceIds>{list}</Gage"))
        .replace("<MeasureEvaluateSpecified>", &format!("<MeasureEvaluateSpecified>{list}"))
        .replace("<Name>F4</Name>", "<Name>F4</Name><LocationId>21</LocationId>");
    let file = read(&xml);
    let part = |of, name: &str| UnreadPlanForm::Part(of, name.into());
    for named in [
        part(None, "WorkInstructions"),
        part(Some(12), "WorkInstructionIds"),
        part(None, "WorkInstructionIds"),
        part(Some(24), "LocationId"),
    ] {
        assert!(file.unread().contains(&named), "{:?}", file.unread());
    }
    // Rules are named too: five in all.
    assert_eq!(file.unread().len(), 5);
    check(&file, 23, &[21, 22, 23, 24]);
}
