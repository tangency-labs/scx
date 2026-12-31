// Written for solidcorex. Apache-2.0.
//! The reports and plan of a simple statistical study (issues 2534, 2549 and 2561).

use super::{MM, OWN, STANDARD, all, characteristics, item, measured, read, results};
use scx_qif::Uuid;
use scx_qif::read::{
    Malformed, ReadError, Results, Skipped, Status, StudyInput, StudyInputs, StudyPlanReference,
};

const BOTH: &str = r#"<ResultsIds n="2"><Id>91</Id><Id>90</Id></ResultsIds>"#;

fn report(id: u32, number: &str, value: &str) -> String {
    let reading = measured(
        "Diameter",
        id + 200,
        "PASS",
        &item(101),
        &format!("<Value>{value}</Value>"),
    );
    format!(
        r#"<MeasurementResults id="{id}">
        <InspectionTraceability><ReportNumber>{number}</ReportNumber></InspectionTraceability>
        {}
        <InspectionStatus><InspectionStatusEnum>PASS</InspectionStatusEnum></InspectionStatus>
        </MeasurementResults>"#,
        all(&[reading])
    )
}

fn study(id: u32, inputs: &str, samples: &str) -> String {
    format!(
        r#"<SimpleStudyResults id="{id}">
        <Status><StatsEvalStatusEnum>PASS</StatsEvalStatusEnum></Status>{inputs}
        <NumberOfSamples>{samples}</NumberOfSamples></SimpleStudyResults>"#
    )
}

fn document(sets: &[String], studies: &[String]) -> String {
    let reports = if sets.is_empty() {
        String::new()
    } else {
        format!(
            r#"<Results><MeasurementResultsSet n="{}">{}</MeasurementResultsSet></Results>"#,
            sets.len(),
            sets.concat()
        )
    };
    format!(
        r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="999">
        <QPId>{OWN}</QPId>{STANDARD}<FileUnits>{MM}</FileUnits>{}{reports}
        <Statistics><StatisticalStudiesResults n="{}">{}</StatisticalStudiesResults></Statistics>
        </QIFDocument>"#,
        characteristics(),
        studies.len(),
        studies.concat()
    )
}

fn entries(inputs: &StudyInputs) -> &[StudyInput] {
    let StudyInputs::ResultsIds { entries, .. } = inputs else {
        panic!("{inputs:?}")
    };
    entries
}

#[test]
fn the_study_names_reports_in_its_own_order_whatever_the_sample_count() {
    let mut reports = [report(90, "0007", "0.060"), report(91, "0008", "0.102")];
    for (name, count) in [("study", 2), ("study-reversed", 7)] {
        let r = read(
            name,
            document(&reports, &[study(120, BOTH, &count.to_string())]),
        );
        assert_eq!(r.skipped, []);
        let [s] = &r.studies[..] else { panic!("{r:?}") };
        assert_eq!(s.id, 120);
        assert_eq!(s.status, Some(Status::Pass));
        assert_eq!(s.number_of_samples, Some(count));
        assert!(s.inputs.is_complete());
        let inputs = entries(&s.inputs);
        assert_eq!(
            inputs,
            [StudyInput::ResultSet(91), StudyInput::ResultSet(90)]
        );
        for (link, number, value) in [(inputs[0], "0008", 0.102), (inputs[1], "0007", 0.060)] {
            let StudyInput::ResultSet(id) = link else {
                panic!("{link:?}")
            };
            let set = r.sets.iter().find(|set| set.id == id).unwrap();
            assert_eq!(set.report_number.as_deref(), Some(number));
            assert_eq!(set.measurements[0].value, Some(value));
        }
        reports.reverse();
    }
}

fn one_report(inputs: &str) -> Results {
    // The remaining report's number cannot stand in for the missing report's ID.
    let xml = document(&[report(90, "91", "0.060")], &[study(120, inputs, "2")]);
    results(xml.as_bytes()).unwrap()
}

#[test]
fn missing_wrong_and_repeated_inputs_leave_the_verdict_and_the_other_report_alone() {
    for (first, answer) in [
        ("91", StudyInput::Missing(91)),
        ("120", StudyInput::WrongKind(120)),
        ("290", StudyInput::WrongKind(290)),
        ("90", StudyInput::ResultSet(90)),
        ("&#160;90", StudyInput::Invalid),
        ("090", StudyInput::Invalid),
    ] {
        let r = one_report(&BOTH.replace("91", first));
        let s = &r.studies[0];
        assert_eq!(s.status, Some(Status::Pass));
        assert_eq!(s.number_of_samples, Some(2));
        assert_eq!(entries(&s.inputs), [answer, StudyInput::ResultSet(90)]);
        assert!(!s.inputs.is_complete());
        assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
    }
}

#[test]
fn a_study_can_outlive_all_its_reports() {
    let xml = document(&[], &[study(120, BOTH, "2")]);
    let r = results(xml.as_bytes()).unwrap();
    assert!(r.sets.is_empty());
    assert_eq!(
        entries(&r.studies[0].inputs),
        [StudyInput::Missing(91), StudyInput::Missing(90)]
    );
}

#[test]
fn no_list_empty_list_and_wrong_length_are_distinct() {
    let absent = one_report("");
    assert_eq!(absent.studies[0].inputs, StudyInputs::Omitted);
    assert!(!absent.studies[0].inputs.is_complete());
    for (source, len) in [
        (r#"<ResultsIds n="1"/>"#, 0),
        (r#"<ResultsIds n="2"><Id>90</Id></ResultsIds>"#, 1),
    ] {
        let r = one_report(source);
        let inputs = &r.studies[0].inputs;
        assert_eq!(entries(inputs).len(), len);
        assert!(!inputs.is_complete());
    }
}

fn listed(xml: &str, documents: &[(&str, &str)]) -> String {
    use std::fmt::Write;
    let mut list = format!(r#"</QPId><ExternalQIFReferences n="{}">"#, documents.len());
    for (number, qpid) in documents {
        write!(
            list,
            r#"<ExternalQIFDocument id="{number}"><QPId>{qpid}</QPId></ExternalQIFDocument>"#
        )
        .unwrap();
    }
    list.push_str("</ExternalQIFReferences>");
    xml.replacen("</QPId>", &list, 1)
}

const A: &str = "aaaaaaaa-bbbb-4ccc-8ddd-eeeeeeeeeeee";
const B: &str = "bbbbbbbb-cccc-4ddd-8eee-ffffffffffff";

#[test]
fn external_sources_never_select_a_local_report() {
    use StudyInput::{External, ResultSet, UnlistedDocument};
    let list =
        r#"<ResultsIds n="3"><Id xId="90">82</Id><Id>90</Id><Id xId="90">81</Id></ResultsIds>"#;
    let xml = document(&[report(90, "91", "0.060")], &[study(120, list, "2")]);
    let check = |documents: &[(&str, &str)], first: &str, last: Option<&str>| {
        let r = results(listed(&xml, documents).as_bytes()).unwrap();
        let [s] = &r.studies[..] else { panic!("{r:?}") };
        assert_eq!(s.id, 120);
        assert_eq!(s.status, Some(Status::Pass));
        assert_eq!(s.number_of_samples, Some(2));
        assert!(!s.inputs.is_complete());
        let end = if last.is_some() {
            External {
                document: 81,
                id: 90,
            }
        } else {
            UnlistedDocument(81)
        };
        assert_eq!(
            entries(&s.inputs),
            [
                External {
                    document: 82,
                    id: 90
                },
                ResultSet(90),
                end
            ]
        );
        assert_eq!(r.external_documents[&82].as_str(), first);
        assert_eq!(r.external_documents.get(&81).map(Uuid::as_str), last);
        assert_eq!(r.sets[0].id, 90);
        assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
    };
    check(&[("81", A), ("82", B)], B, Some(A));
    check(&[("82", B), ("81", A)], B, Some(A));
    check(&[("81", B), ("82", A)], A, Some(B));
    check(&[("82", B)], B, None);
    check(&[("&#9;81 ", A), ("82", B)], B, Some(A));
    check(&[("&#160;81", A), ("82", B)], B, None);
}

#[test]
fn an_external_report_needs_no_local_results_section() {
    let list = r#"<ResultsIds n="1"><Id xId="90">81</Id></ResultsIds>"#;
    let xml = document(&[], &[study(120, list, "2")]);
    let unlisted = results(xml.as_bytes()).unwrap();
    assert!(unlisted.external_documents.is_empty());
    assert_eq!(
        entries(&unlisted.studies[0].inputs),
        [StudyInput::UnlistedDocument(81)]
    );
    let r = results(listed(&xml, &[("81", A)]).as_bytes()).unwrap();
    assert!(r.sets.is_empty());
    let [StudyInput::External { document, id }] = entries(&r.studies[0].inputs) else {
        panic!("{r:?}")
    };
    assert_eq!((*document, *id), (81, 90));
    assert_eq!(r.external_documents[document].as_str(), A);
    assert!(!r.studies[0].inputs.is_complete());
}

#[test]
fn two_external_documents_cannot_claim_the_same_local_number() {
    let list = r#"<ResultsIds n="1"><Id xId="90">81</Id></ResultsIds>"#;
    let xml = document(&[report(90, "91", "0.060")], &[study(120, list, "2")]);
    for (first, second) in [(A, B), (B, A), (A, A)] {
        let repeated = listed(&xml, &[("81", first), ("81", second)]);
        assert!(matches!(
            results(repeated.as_bytes()),
            Err(ReadError::Malformed {
                what: Malformed::RepeatedId,
                ..
            })
        ));
    }
}

#[test]
fn other_source_choices_do_not_select_local_reports() {
    for (source, expected) in [
        ("<ResultsQPIds/><ResultsQPIds/>", StudyInputs::ResultsQPIds),
        ("<ResultsFiles/>", StudyInputs::ResultsFiles),
        (
            "<ResultsFiles/><ResultsIds n=\"1\"><Id>90</Id></ResultsIds>",
            StudyInputs::Conflicting,
        ),
    ] {
        let r = one_report(source);
        assert_eq!(r.studies[0].inputs, expected);
        assert!(!expected.is_complete());
        assert!(matches!(&r.skipped[0], Skipped::Part { of, .. } if of == &[120]));
    }
}

#[test]
fn even_numbers_in_sections_passed_over_count_but_only_in_qif_and_with_xml_spaces() {
    let xml = document(&[report(90, "0007", "0.060")], &[study(120, BOTH, "2")]);
    let collision = xml.replace(
        "</QPId>",
        r#"</QPId><Product><Part id="&#9;90 "/><Part id="91"/></Product>"#,
    );
    let r = results(collision.as_bytes()).unwrap();
    assert_eq!(
        entries(&r.studies[0].inputs),
        [StudyInput::WrongKind(91), StudyInput::Ambiguous(90)]
    );
    assert!(!r.studies[0].inputs.is_complete());
    assert_eq!(r.studies[0].status, Some(Status::Pass));
    assert_eq!(r.sets[0].measurements[0].value, Some(0.060));

    let clean = xml
        .replace(
            "</QPId>",
            r#"</QPId><Product><Part id="&#160;90"/><Part xmlns="urn:other" id="90"/></Product>"#,
        )
        .replace("<Id>90</Id>", "<Id>&#9; 90&#13;</Id>");
    let r = results(clean.as_bytes()).unwrap();
    assert_eq!(
        entries(&r.studies[0].inputs),
        [StudyInput::Missing(91), StudyInput::ResultSet(90)]
    );
}

#[test]
fn only_simple_studies_are_read_and_their_reported_status_is_independent() {
    let xml = document(
        &[],
        &[
            study(120, "", "+003").replace("PASS", "INFORMATIONAL"),
            study(121, "", "2").replace("SimpleStudyResults", "BiasStudyResults"),
            study(122, "", "0")
                .replace("StatsEvalStatusEnum", "OtherStatsEvalStatus")
                .replace("PASS", " pending "),
        ],
    );
    let r = results(xml.as_bytes()).unwrap();
    let [a, b] = &r.studies[..] else {
        panic!("{r:?}")
    };
    assert_eq!(
        (a.id, a.number_of_samples, &a.status),
        (120, Some(3), &Some(Status::Informational))
    );
    assert_eq!((b.id, b.number_of_samples), (122, None));
    assert_eq!(b.status, Some(Status::Other(" pending ".to_owned())));
    assert!(r.skipped.iter().any(|s| matches!(s, Skipped::Part {name, of, ..} if name.ends_with("/BiasStudyResults") && of == &[121])));
    assert!(r.skipped.iter().any(|s| matches!(s, Skipped::Part {name, of, ..} if name.ends_with("/NumberOfSamples") && of == &[122])));
}

/// The one list of studies in `xml`.
fn study_list(xml: &str) -> String {
    let end = "</StatisticalStudiesResults>";
    let from = xml.find("<StatisticalStudiesResults").unwrap();
    xml[from..xml.find(end).unwrap() + end.len()].to_owned()
}

#[test]
fn a_fault_in_the_statistics_takes_no_reading() {
    let list = r#"<ResultsIds n="1"><Id>90</Id></ResultsIds>"#;
    let xml = document(&[report(90, "0007", "0.060")], &[study(120, list, "2")]);
    let whole = |s: &str| {
        let (from, to) = (s.find("<Statistics>").unwrap(), s.find("</QIFDoc").unwrap());
        s[from..to].to_owned()
    };
    let twice = |part: &str| {
        assert!(xml.contains(part), "{part}");
        xml.replace(part, &part.repeat(2))
    };
    let (one, samples) = (
        study(120, list, "2"),
        "<NumberOfSamples>2</NumberOfSamples>",
    );
    let verdict = "<Status><StatsEvalStatusEnum>PASS</StatsEvalStatusEnum></Status>";
    let list_of = &study_list(&xml);
    let id = r#"<SimpleStudyResults id="120">"#;
    let numbered = |new: &str| xml.replace(id, &format!("<SimpleStudyResults{new}>"));
    // The document, how many studies are read and what the first names.
    let found = StudyInput::ResultSet(90);
    for (what, xml, studies, link) in [
        ("two studies of one number", twice(&one), 2, found),
        ("two statistics", twice(&whole(&xml)), 2, found),
        ("two lists of studies", twice(list_of), 2, found),
        ("two counts", twice(samples), 1, found),
        ("two verdicts", twice(verdict), 1, found),
        ("an item's number", numbered(r#" id="101""#), 1, found),
        (
            "the report's number",
            numbered(r#" id="90""#),
            1,
            StudyInput::Ambiguous(90),
        ),
        ("no number", numbered(""), 0, found),
        ("a wrong number", numbered(r#" id="0120""#), 0, found),
    ] {
        let r = results(xml.as_bytes()).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_eq!(r.sets[0].measurements[0].value, Some(0.060), "{what}");
        assert_eq!(r.studies.len(), studies, "{what}");
        for s in &r.studies {
            assert_eq!(entries(&s.inputs), [link], "{what}");
            assert_eq!(s.number_of_samples.is_none(), what == "two counts");
            assert_eq!(s.status.is_none(), what == "two verdicts");
        }
        let named = match what {
            "two counts" => Some(("SimpleStudyResults/NumberOfSamples", vec![120])),
            "no number" | "a wrong number" => {
                Some(("StatisticalStudiesResults/SimpleStudyResults", vec![]))
            }
            _ => None,
        };
        if let Some((part, whose)) = named {
            assert!(
                matches!(&r.skipped[..], [Skipped::Part { set: None, name, of }]
                if name == part && *of == whose),
                "{what}: {:?}",
                r.skipped
            );
        } else if what == "two verdicts" {
            assert!(matches!(&r.skipped[..], [Skipped::Status { of: 120, .. }]));
        } else {
            assert_eq!(r.skipped, [], "{what}");
        }
    }
}

#[test]
fn a_number_inside_an_element_of_another_namespace_counts_as_for_devices() {
    let list = r#"<ResultsIds n="1"><Id>90</Id></ResultsIds>"#;
    let xml = document(&[report(90, "0007", "0.060")], &[study(120, list, "2")]).replace(
        "</QPId>",
        r#"</QPId><o:x xmlns:o="urn:other"><Part id="90"/></o:x>"#,
    );
    let r = results(xml.as_bytes()).unwrap();
    assert_eq!(entries(&r.studies[0].inputs), [StudyInput::Ambiguous(90)]);
}

const THREE: &str =
    r#"<SimpleStudyPlan id="130"><NumberOfSamples>3</NumberOfSamples></SimpleStudyPlan>"#;
const FIVE: &str =
    r#"<SimpleStudyPlan id="131"><NumberOfSamples>5</NumberOfSamples></SimpleStudyPlan>"#;
const PLAN_131: &str = "<StudyId>131</StudyId>";

fn planned(plans: &[&str], link: &str) -> String {
    let source = format!(r#"{link}<ResultsIds n="1"><Id>90</Id></ResultsIds>"#);
    document(&[report(90, "0007", "0.060")], &[study(120, &source, "3")]).replace(
        "<Statistics>",
        &format!(
            r#"<Statistics><StatisticalStudyPlans n="{}">{}</StatisticalStudyPlans>"#,
            plans.len(),
            plans.concat()
        ),
    )
}

fn check_report(r: &Results, plan: StudyPlanReference) {
    let [s] = &r.studies[..] else { panic!("{r:?}") };
    assert_eq!(s.id, 120);
    assert_eq!(s.plan, plan);
    assert_eq!(s.number_of_samples, Some(3));
    assert_eq!(s.status, Some(Status::Pass));
    assert_eq!(entries(&s.inputs), [StudyInput::ResultSet(90)]);
    assert!(s.inputs.is_complete());
    assert_eq!(r.sets[0].id, 90);
    assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
}

#[test]
fn the_study_names_a_plan_by_id_even_when_the_other_count_matches() {
    for (name, plans, link, expected, count) in [
        ("study-plan", [THREE, FIVE], PLAN_131, 131, 5),
        ("study-plan-reversed", [FIVE, THREE], PLAN_131, 131, 5),
        (
            "study-plan-changed",
            [THREE, FIVE],
            "<StudyId>130</StudyId>",
            130,
            3,
        ),
    ] {
        let r = read(name, planned(&plans, link));
        check_report(&r, StudyPlanReference::Simple(expected));
        assert!(r.skipped.is_empty());
        assert_eq!(r.study_plans.len(), 2);
        let plan = r.study_plans.iter().find(|p| p.id == expected).unwrap();
        assert_eq!(plan.number_of_samples, Some(count));
    }
}

#[test]
fn an_unavailable_plan_leaves_the_reported_data_intact() {
    use StudyPlanReference::{Invalid, Missing, Omitted, WrongKind};
    for (link, answer) in [
        ("", Omitted),
        (PLAN_131, Missing(131)),
        ("<StudyId>90</StudyId>", WrongKind(90)),
        ("<StudyId>120</StudyId>", WrongKind(120)),
        ("<StudyId>0130</StudyId>", Invalid),
        ("<StudyId>130</StudyId><StudyId>131</StudyId>", Invalid),
        (r#"<StudyId xId="bad">130</StudyId>"#, Invalid),
    ] {
        let xml = planned(&[THREE], link);
        check_report(&results(xml.as_bytes()).unwrap(), answer);
    }
}

#[test]
fn an_external_plan_does_not_select_the_local_one_with_the_same_number() {
    let unlisted = planned(&[THREE, FIVE], r#"<StudyId xId="131">81</StudyId>"#);
    check_report(
        &results(unlisted.as_bytes()).unwrap(),
        StudyPlanReference::UnlistedDocument(81),
    );
    let xml = listed(&unlisted, &[("81", super::PLAN)]);
    let r = read("study-plan-external", xml);
    assert_eq!(r.external_documents[&81].as_str(), super::PLAN);
    check_report(
        &r,
        StudyPlanReference::External {
            document: 81,
            id: 131,
        },
    );
}

#[test]
fn a_plan_can_be_shared_without_reports_and_cannot_stand_in_for_one() {
    let both = format!(r#"{PLAN_131}<ResultsIds n="1"><Id>131</Id></ResultsIds>"#);
    let xml = document(&[], &[study(120, PLAN_131, "3"), study(121, &both, "4")]).replace(
        "<Statistics>",
        &format!(r#"<Statistics><StatisticalStudyPlans n="1">{FIVE}</StatisticalStudyPlans>"#),
    );
    let r = results(xml.as_bytes()).unwrap();
    assert!(r.sets.is_empty());
    let [a, b] = &r.studies[..] else {
        panic!("{r:?}")
    };
    assert_eq!(a.plan, StudyPlanReference::Simple(131));
    assert_eq!(b.plan, a.plan);
    assert_eq!(a.inputs, StudyInputs::Omitted);
    assert_eq!(entries(&b.inputs), [StudyInput::WrongKind(131)]);
    assert!(!b.inputs.is_complete());
}

#[test]
fn a_plan_number_also_used_in_the_model_is_ambiguous() {
    let xml = planned(&[FIVE], PLAN_131).replace(
        "</QPId>",
        r#"</QPId><Product><Part id="&#9;131 "/></Product>"#,
    );
    check_report(
        &results(xml.as_bytes()).unwrap(),
        StudyPlanReference::Ambiguous(131),
    );
    let clean = xml.replace("&#9;", "&#160;");
    check_report(
        &results(clean.as_bytes()).unwrap(),
        StudyPlanReference::Simple(131),
    );
    // The part's number does not make good the plan's own, which has the no-break space here.
    let other = xml.replace(r#"Plan id="131""#, r#"Plan id="&#160;131""#);
    let r = results(other.as_bytes()).unwrap();
    check_report(&r, StudyPlanReference::WrongKind(131));
    assert!(r.study_plans.is_empty());
}

#[test]
fn an_unreadable_plan_count_is_never_filled_from_the_report() {
    for field in [
        "",
        "<NumberOfSamples>0</NumberOfSamples>",
        "<NumberOfSamples>3</NumberOfSamples><NumberOfSamples>5</NumberOfSamples>",
    ] {
        let plan = FIVE.replace("<NumberOfSamples>5</NumberOfSamples>", field);
        let xml = planned(&[&plan], PLAN_131);
        let r = results(xml.as_bytes()).unwrap();
        check_report(&r, StudyPlanReference::Simple(131));
        assert_eq!(r.study_plans[0].number_of_samples, None);
        assert!(
            matches!(&r.skipped[..], [Skipped::Part { set: None, name, of }]
            if name == "SimpleStudyPlan/NumberOfSamples" && of == &[131])
        );
    }
}

#[test]
fn a_fault_in_the_plans_takes_no_reading_and_no_study() {
    use StudyPlanReference::{Ambiguous, Missing, Simple, WrongKind};
    let other = FIVE.replace("SimpleStudyPlan", "CapabilityStudyPlan");
    let other = other.replace("</Cap", "<SubgroupSize>5</SubgroupSize></Cap");
    let numbered = |new: &str| FIVE.replace(r#" id="131""#, new);
    // The plans, how many are read, what the study's link to 131 finds and what is named.
    for (plans, count, link, named) in [
        (
            [THREE, &other],
            1,
            WrongKind(131),
            Some(("Capability", 131)),
        ),
        ([FIVE, &other], 1, Ambiguous(131), Some(("Capability", 131))),
        ([FIVE, FIVE], 2, Ambiguous(131), None),
        ([&numbered(r#" id="90""#), FIVE], 2, Simple(131), None),
        ([THREE, &numbered("")], 1, Missing(131), Some(("Simple", 0))),
        (
            [THREE, &numbered(r#" id="x""#)],
            1,
            Missing(131),
            Some(("Simple", 0)),
        ),
        (
            [THREE, &numbered(r#" id="&#160;131""#)],
            1,
            Missing(131),
            Some(("Simple", 0)),
        ),
    ] {
        let xml = planned(&plans, PLAN_131);
        let r = results(xml.as_bytes()).unwrap_or_else(|e| panic!("{plans:?}: {e}"));
        assert_eq!(r.study_plans.len(), count, "{plans:?}");
        assert_eq!(r.studies[0].plan, link, "{plans:?}");
        assert_eq!(r.studies[0].number_of_samples, Some(3));
        assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
        let of = |n: u32| if n == 0 { vec![] } else { vec![n] };
        let named = named.map(|(kind, n)| Skipped::Part {
            set: None,
            name: format!("StatisticalStudyPlans/{kind}StudyPlan"),
            of: of(n),
        });
        assert_eq!(r.skipped, Vec::from_iter(named), "{plans:?}");
    }
}

#[test]
fn two_statistics_give_the_plans_and_studies_of_both() {
    let xml = planned(&[FIVE], PLAN_131);
    let from = xml.find("<StatisticalStudiesResults").unwrap();
    let apart = format!("{}</Statistics><Statistics>{}", &xml[..from], &xml[from..]);
    let r = results(apart.as_bytes()).unwrap();
    check_report(&r, StudyPlanReference::Simple(131));
    assert_eq!(r.study_plans.len(), 1);
}

const BY_TWO: &str = "<SubgroupSize>2</SubgroupSize>";
const BY_THREE: &str = "<SubgroupSize>3</SubgroupSize>";
const BY_FOUR: &str = "<SubgroupSize>4</SubgroupSize>";

fn grouped(planned: &str, reported: &str, link: u32, reverse: bool) -> String {
    let plan = |id: u32, size: &str| {
        format!(
            r#"<SimpleStudyPlan id="{id}">
            <NumberOfSamples>12</NumberOfSamples>{size}</SimpleStudyPlan>"#
        )
    };
    let mut plans = [plan(130, BY_TWO), plan(131, planned)];
    if reverse {
        plans.reverse();
    }
    let inputs = format!("<StudyId>{link}</StudyId>{BOTH}");
    let result = study(120, &inputs, "12").replace(
        "</SimpleStudyResults>",
        &format!("{reported}</SimpleStudyResults>"),
    );
    let reports = [report(90, "0007", "0.060"), report(91, "0008", "0.102")];
    document(&reports, &[result]).replace(
        "<Statistics>",
        &format!(
            r#"<Statistics><StatisticalStudyPlans n="2">{}</StatisticalStudyPlans>"#,
            plans.concat()
        ),
    )
}

fn check_groups(r: &Results, link: u32, planned: Option<u64>, reported: Option<u64>) {
    let [s] = &r.studies[..] else { panic!("{r:?}") };
    assert_eq!(s.id, 120);
    assert_eq!(s.plan, StudyPlanReference::Simple(link));
    assert_eq!(r.study_plans.len(), 2);
    let plan = r.study_plans.iter().find(|p| p.id == link).unwrap();
    assert_eq!(plan.number_of_samples, Some(12));
    assert_eq!(plan.subgroup_size, planned);
    assert_eq!(s.number_of_samples, Some(12));
    assert_eq!(s.subgroup_size, reported);
    assert_eq!(s.status, Some(Status::Pass));
    assert_eq!(
        entries(&s.inputs),
        [StudyInput::ResultSet(91), StudyInput::ResultSet(90)]
    );
    assert!(s.inputs.is_complete());
    assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
    assert_eq!(r.sets[1].measurements[0].value, Some(0.102));
}

#[test]
fn the_plan_and_result_keep_their_own_subgroup_sizes() {
    for (name, link, reverse, size) in [
        ("subgroups", 131, false, 3),
        ("subgroups-reversed", 131, true, 3),
        ("subgroups-changed", 130, false, 2),
    ] {
        let r = read(name, grouped(BY_THREE, BY_FOUR, link, reverse));
        check_groups(&r, link, Some(size), Some(4));
        assert!(r.skipped.is_empty());
    }
}

#[test]
fn an_omitted_subgroup_size_is_neither_supplied_nor_skipped() {
    let padded = "<SubgroupSize>\t +003\r\n</SubgroupSize>";
    for (plan, report, expected_plan, expected_report) in [
        ("", BY_FOUR, None, Some(4)),
        (BY_THREE, "", Some(3), None),
        ("", "", None, None),
        (padded, BY_FOUR, Some(3), Some(4)),
        (BY_THREE, padded, Some(3), Some(3)),
    ] {
        let xml = grouped(plan, report, 131, false);
        let r = results(xml.as_bytes()).unwrap();
        check_groups(&r, 131, expected_plan, expected_report);
        assert!(r.skipped.is_empty());
    }
}

#[test]
fn a_bad_subgroup_size_is_named_only_on_its_own_record() {
    for bad in [
        "<SubgroupSize>0</SubgroupSize>",
        "<SubgroupSize>-1</SubgroupSize>",
        "<SubgroupSize>many</SubgroupSize>",
        "<SubgroupSize>&#160;3</SubgroupSize>",
        "<SubgroupSize/>",
        "<SubgroupSize>18446744073709551616</SubgroupSize>",
        "<SubgroupSize>3</SubgroupSize><SubgroupSize>5</SubgroupSize>",
    ] {
        let xml = grouped(bad, BY_FOUR, 131, false);
        let r = results(xml.as_bytes()).unwrap();
        check_groups(&r, 131, None, Some(4));
        assert!(
            matches!(&r.skipped[..], [Skipped::Part { set: None, name, of }]
            if name == "SimpleStudyPlan/SubgroupSize" && of == &[131])
        );

        let xml = grouped(BY_THREE, bad, 131, false);
        let r = results(xml.as_bytes()).unwrap();
        check_groups(&r, 131, Some(3), None);
        assert!(
            matches!(&r.skipped[..], [Skipped::Part { set: None, name, of }]
            if name == "SimpleStudyResults/SubgroupSize" && of == &[120])
        );
    }
}

#[test]
fn subgroup_sizes_cannot_make_a_missing_report_complete() {
    let bad = "<SubgroupSize>0</SubgroupSize>";
    for (plan, report) in [
        (BY_THREE, BY_FOUR),
        ("", ""),
        (bad, BY_FOUR),
        (BY_THREE, bad),
    ] {
        let doc = grouped(plan, report, 131, false);
        let xml = doc.replace("<Id>91</Id>", "<Id>92</Id>");
        let r = results(xml.as_bytes()).unwrap();
        let s = &r.studies[0];
        assert_eq!(
            entries(&s.inputs),
            [StudyInput::Missing(92), StudyInput::ResultSet(90)]
        );
        assert!(!s.inputs.is_complete());
        assert_eq!(s.status, Some(Status::Pass));
    }
}

/// The report's own number has to be the one a link asks for. With a no-break space beside it
/// the report is read as before, but no other element makes its number good.
#[test]
fn a_report_is_named_only_by_its_own_number() {
    use StudyInput::{Ambiguous, Missing, ResultSet, WrongKind};
    let list = r#"<ResultsIds n="1"><Id>90</Id></ResultsIds>"#;
    let good = document(&[report(90, "0007", "0.060")], &[study(120, list, "1")]);
    let part = r#"<Part id="90"/>"#;
    let other = r#"<o:x xmlns:o="urn:other" id="90"/>"#;
    let own = r#"<MeasurementResults id="90">"#;
    assert_eq!(good.matches(own).count(), 1);
    for (space, model, answer) in [
        ("", "", ResultSet(90)),
        ("&#9; ", "", ResultSet(90)),
        ("", other, ResultSet(90)),
        ("", part, Ambiguous(90)),
        ("&#160;", "", Missing(90)),
        ("&#160;", other, Missing(90)),
        ("&#160;", part, WrongKind(90)),
        ("&#160;", &part.repeat(2), WrongKind(90)),
        ("\u{A0}", part, WrongKind(90)),
        ("&#x2003; ", part, WrongKind(90)),
    ] {
        for id in [format!("{space}90"), format!("90{space}")] {
            let xml = good
                .replace(own, &own.replace("90", &id))
                .replace("</QPId>", &format!("</QPId><Product>{model}</Product>"));
            let r = results(xml.as_bytes()).unwrap();
            let s = &r.studies[0];
            assert_eq!(entries(&s.inputs), [answer], "{id:?} {model}");
            assert_eq!(s.inputs.is_complete(), answer == ResultSet(90));
            assert_eq!(s.status, Some(Status::Pass));
            assert_eq!(r.sets[0].id, 90);
            assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
            assert_eq!(r.skipped, []);
        }
    }
}

#[test]
fn only_the_white_space_of_xml_stands_round_a_reported_status() {
    let list = r#"<ResultsIds n="1"><Id>90</Id></ResultsIds>"#;
    let good = document(
        &[report(90, "0007", "0.060")],
        &[study(120, list, "1"), study(121, list, "1")],
    );
    let word = "<StatsEvalStatusEnum>PASS</StatsEvalStatusEnum>";
    let other = |text: &str| format!("<OtherStatsEvalStatus>{text}</OtherStatsEvalStatus>");
    let unread = |text: &str| (None, Some(text.to_owned()));
    // The first study's word, its status and the text named as unreadable. The second passes.
    for (first, (status, named)) in [
        (
            word.replace("PASS", "&#9; PASS\n"),
            (Some(Status::Pass), None),
        ),
        (word.replace("PASS", "&#160;PASS"), unread("\u{A0}PASS")),
        (word.replace("PASS", "PASS\u{A0}"), unread("PASS\u{A0}")),
        (word.replace("PASS", "&#x2003;FAIL"), unread("\u{2003}FAIL")),
        (
            other("\u{A0} PASS "),
            (Some(Status::Other("\u{A0} PASS ".to_owned())), None),
        ),
    ] {
        let r = results(good.replacen(word, &first, 1).as_bytes()).unwrap();
        let [a, b] = &r.studies[..] else {
            panic!("{r:?}")
        };
        assert_eq!((&a.status, &b.status), (&status, &Some(Status::Pass)));
        for s in [a, b] {
            assert_eq!(s.number_of_samples, Some(1));
            assert!(s.inputs.is_complete());
        }
        let named = named.map(|text| Skipped::Status { of: 120, text });
        assert_eq!(r.skipped, Vec::from_iter(named), "{first}");
        assert_eq!(r.sets[0].measurements[0].value, Some(0.060));
    }
}
