// Written for solidcorex. Apache-2.0.
//! The 8 mm diameter from issue 2426. The device actually used is a fact of one reading.

mod history;

use super::{MM, OWN, STANDARD, all, item, measured, one, read, results};
use scx_qif::read::{
    DeviceId, Measurement, ProcessId, Quantity, ReadOptions, ResourceError, ResourceRole, Results,
    Skipped, Status,
};

const BOTH: &str = r#"<MeasurementDeviceIds n="2"><Id>41</Id><Id>42</Id></MeasurementDeviceIds>"#;
const FIRST: &str = r#"<MeasurementDeviceIds n="1"><Id>41</Id></MeasurementDeviceIds>"#;
const SECOND: &str = r#"<MeasurementDeviceIds n="1"><Id>42</Id></MeasurementDeviceIds>"#;
const PROCESS: &str = "<ManufacturingProcessId>71</ManufacturingProcessId>";

fn reading(id: u32, used: &str, process: &str) -> String {
    measured(
        "Diameter",
        id,
        "INDETERMINATE",
        &item(51),
        &format!("{used}{process}<Value>8.01</Value>"),
    )
}

fn document(permitted: &str, readings: &[String]) -> String {
    let measurements = all(readings);
    format!(
        r#"<QIFDocument xmlns="http://qifstandards.org/xsd/qif3" versionQIF="3.0.0" idMax="999">
<QPId>{OWN}</QPId>{STANDARD}<FileUnits>{MM}</FileUnits>
<MeasurementResources><MeasurementDevices n="2">
  <MeasurementDevice id="41"><Name>D1</Name></MeasurementDevice>
  <MeasurementDevice id="42"><Name>D2</Name></MeasurementDevice>
</MeasurementDevices></MeasurementResources>
<Characteristics><FormalStandardId>800</FormalStandardId>
  <CharacteristicDefinitions n="1"><DiameterCharacteristicDefinition id="21">
    <NonTolerance>MEASURED</NonTolerance>
  </DiameterCharacteristicDefinition></CharacteristicDefinitions>
  <CharacteristicNominals n="1"><DiameterCharacteristicNominal id="31">
    <CharacteristicDefinitionId>21</CharacteristicDefinitionId><TargetValue>8</TargetValue>
  </DiameterCharacteristicNominal></CharacteristicNominals>
  <CharacteristicItems n="1"><DiameterCharacteristicItem id="51">
    {permitted}<CharacteristicNominalId>31</CharacteristicNominalId>
  </DiameterCharacteristicItem></CharacteristicItems>
</Characteristics>
<Results><MeasurementResultsSet n="1"><MeasurementResults id="90">
  {measurements}
  <InspectionStatus><InspectionStatusEnum>UNKNOWN</InspectionStatusEnum></InspectionStatus>
</MeasurementResults></MeasurementResultsSet></Results>
<ManufacturingProcessTraceabilities n="1">
  <ManufacturingProcessTraceability id="71"><Description>Hone</Description></ManufacturingProcessTraceability>
</ManufacturingProcessTraceabilities></QIFDocument>"#
    )
}

fn check(m: &Measurement, id: u32) {
    assert_eq!(m.id, id);
    assert_eq!(m.requirement.item.id, 51);
    assert_eq!(m.requirement.nominal.as_ref().unwrap().id, 31);
    assert_eq!(m.quantity, Quantity::Length);
    assert_eq!(m.value, Some(8.01));
    assert_eq!(m.status, Status::Indeterminate);
}

fn diameter(r: &Results) -> &Measurement {
    let [m] = one(r) else { panic!("{r:?}") };
    assert_eq!(r.sets[0].id, 90);
    check(m, 61);
    m
}

fn problem(role: ResourceRole, why: ResourceError) -> Skipped {
    Skipped::Resource {
        set: 90,
        measurement: 61,
        role,
        why,
    }
}

#[test]
fn each_reading_names_its_own_devices_and_process() {
    let reversed = r#"<MeasurementDeviceIds n="2"><Id>42</Id><Id>41</Id></MeasurementDeviceIds>"#;
    for (name, permitted, expected, used, actual) in [
        ("devices", BOTH, [41, 42], SECOND, 42),
        ("devices-reversed", reversed, [42, 41], SECOND, 42),
        ("devices-changed", BOTH, [41, 42], FIRST, 41),
    ] {
        let r = read(name, document(permitted, &[reading(61, used, PROCESS)]));
        let m = diameter(&r);
        assert_eq!(
            m.requirement.permitted_devices,
            Some(expected.map(DeviceId).to_vec())
        );
        assert_eq!(m.used_devices, Some(vec![DeviceId(actual)]));
        assert_eq!(m.manufacturing_process, Some(ProcessId(71)));
        assert!(r.skipped.is_empty(), "{:?}", r.skipped);
    }
}

#[test]
fn no_evidence_of_use_even_with_one_permitted_device() {
    let r = read(
        "devices-absent",
        document(FIRST, &[reading(61, "", PROCESS)]),
    );
    let m = diameter(&r);
    assert_eq!(m.requirement.permitted_devices, Some(vec![DeviceId(41)]));
    assert_eq!(m.used_devices, None);
    assert_eq!(m.manufacturing_process, Some(ProcessId(71)));
    assert!(r.skipped.is_empty());

    // The list is optional but ArrayReferenceType requires at least one Id.
    let empty = r#"<MeasurementDeviceIds n="0"/>"#;
    let xml = document(empty, &[reading(61, empty, PROCESS)]);
    let r = results(xml.as_bytes()).unwrap();
    let m = diameter(&r);
    assert_eq!(m.used_devices, Some(vec![]));
    assert_eq!(m.requirement.permitted_devices, Some(vec![]));
    assert_eq!(m.manufacturing_process, Some(ProcessId(71)));
    assert_eq!(
        r.skipped,
        [
            problem(ResourceRole::PermittedDevice, ResourceError::EmptyList),
            problem(ResourceRole::UsedDevice, ResourceError::EmptyList),
        ]
    );
}

#[test]
fn a_missing_target_and_a_target_of_another_kind_are_distinct() {
    use ResourceError::{Missing, WrongKind};
    use ResourceRole::{ManufacturingProcess, PermittedDevice, UsedDevice};
    for (role, number, why) in [
        (UsedDevice, 71, WrongKind(71)),
        // A definition is outside the results tree, but its number still exists.
        (UsedDevice, 21, WrongKind(21)),
        (UsedDevice, 72, Missing(72)),
        (ManufacturingProcess, 42, WrongKind(42)),
        (ManufacturingProcess, 73, Missing(73)),
        (PermittedDevice, 71, WrongKind(71)),
        (PermittedDevice, 74, Missing(74)),
    ] {
        let mut permitted = BOTH.to_owned();
        let mut used = SECOND.to_owned();
        let mut process = PROCESS.to_owned();
        match role {
            PermittedDevice => permitted = permitted.replace("41", &number.to_string()),
            UsedDevice => used = used.replace("42", &number.to_string()),
            ManufacturingProcess => process = process.replace("71", &number.to_string()),
        }
        let xml = document(&permitted, &[reading(61, &used, &process)]);
        let r = results(xml.as_bytes()).unwrap();
        let m = diameter(&r);
        assert_eq!(r.skipped, [problem(role, why)]);
        let allowed = if role == PermittedDevice {
            vec![DeviceId(42)]
        } else {
            vec![DeviceId(41), DeviceId(42)]
        };
        assert_eq!(m.requirement.permitted_devices, Some(allowed));
        let actual = if role == UsedDevice {
            vec![]
        } else {
            vec![DeviceId(42)]
        };
        assert_eq!(m.used_devices, Some(actual));
        assert_eq!(
            m.manufacturing_process,
            (role != ManufacturingProcess).then_some(ProcessId(71))
        );
    }
}

#[test]
fn sharing_an_item_does_not_share_the_resources_of_a_reading() {
    let xml = document("", &[reading(61, BOTH, PROCESS), reading(62, FIRST, "")])
        .replacen("MeasurementDevice ", "CaliperDigital ", 1)
        .replacen("</MeasurementDevice>", "</CaliperDigital>", 1)
        .replace("MeasurementDevice ", "CartesianCMM ")
        .replace("</MeasurementDevice>", "</CartesianCMM>");
    let r = results(xml.as_bytes()).unwrap();
    let [a, b] = one(&r) else { panic!("{r:?}") };
    check(a, 61);
    check(b, 62);
    assert_eq!(a.requirement.permitted_devices, None);
    assert_eq!(b.requirement.permitted_devices, None);
    assert_eq!(a.used_devices, Some(vec![DeviceId(41), DeviceId(42)]));
    assert_eq!(b.used_devices, Some(vec![DeviceId(41)]));
    assert_eq!(a.manufacturing_process, Some(ProcessId(71)));
    assert_eq!(b.manufacturing_process, None);
    assert!(r.skipped.is_empty());
}

#[test]
fn each_bad_link_is_named_without_losing_its_neighbours() {
    let used = r#"<MeasurementDeviceIds n="5">
        <Id>42</Id><Id>71</Id><Id>75</Id><Id>bad</Id><Id>41</Id>
    </MeasurementDeviceIds>"#;
    let xml = document(FIRST, &[reading(61, used, PROCESS)]);
    let r = results(xml.as_bytes()).unwrap();
    let m = diameter(&r);
    assert_eq!(m.requirement.permitted_devices, Some(vec![DeviceId(41)]));
    assert_eq!(m.used_devices, Some(vec![DeviceId(42), DeviceId(41)]));
    assert_eq!(m.manufacturing_process, Some(ProcessId(71)));
    assert_eq!(
        r.skipped,
        [
            ResourceError::WrongKind(71),
            ResourceError::Missing(75),
            ResourceError::Invalid,
        ]
        .map(|why| problem(ResourceRole::UsedDevice, why))
    );
}

#[test]
fn external_numbers_do_not_pick_local_targets() {
    let used = r#"<MeasurementDeviceIds n="1"><Id xId="42">81</Id></MeasurementDeviceIds>"#;
    let process = r#"<ManufacturingProcessId xId="71">81</ManufacturingProcessId>"#;
    let xml = document(BOTH, &[reading(61, used, process)]).replace(
        "</QPId>",
        &format!(
            r#"</QPId><ExternalQIFReferences n="1"><ExternalQIFDocument id="81">
            <QPId>{}</QPId></ExternalQIFDocument></ExternalQIFReferences>"#,
            super::PLAN
        ),
    );
    let r = results(xml.as_bytes()).unwrap();
    let m = diameter(&r);
    assert_eq!(m.used_devices, Some(vec![]));
    assert_eq!(m.manufacturing_process, None);
    assert_eq!(
        r.skipped,
        [
            problem(
                ResourceRole::UsedDevice,
                ResourceError::External {
                    document: 81,
                    id: 42
                }
            ),
            problem(
                ResourceRole::ManufacturingProcess,
                ResourceError::External {
                    document: 81,
                    id: 71
                }
            ),
        ]
    );
}

#[test]
fn repeated_lists_and_processes_leave_the_choice_open() {
    let xml = document(
        BOTH,
        &[reading(61, &format!("{FIRST}{SECOND}"), &PROCESS.repeat(2))],
    );
    let r = results(xml.as_bytes()).unwrap();
    let m = diameter(&r);
    assert_eq!(m.used_devices, None);
    assert_eq!(m.manufacturing_process, None);
    assert_eq!(
        r.skipped,
        [
            problem(ResourceRole::UsedDevice, ResourceError::Repeated),
            problem(ResourceRole::ManufacturingProcess, ResourceError::Repeated),
        ]
    );
}

#[test]
fn a_matching_name_outside_the_table_is_not_a_device() {
    let xml = document(
        FIRST,
        &[reading(61, FIRST, PROCESS), reading(62, SECOND, "")],
    )
    .replace(
        r#"<MeasurementDevice id="42"><Name>D2</Name></MeasurementDevice>"#,
        "",
    )
    .replace(
        "</MeasurementResources>",
        r#"<Fixtures n="1"><MeasurementDevice id="42"/></Fixtures></MeasurementResources>"#,
    );
    let r = results(xml.as_bytes()).unwrap();
    let [a, b] = one(&r) else { panic!("{r:?}") };
    check(a, 61);
    check(b, 62);
    assert_eq!(a.used_devices, Some(vec![DeviceId(41)]));
    assert_eq!(b.used_devices, Some(vec![]));
    assert_eq!(
        r.skipped,
        [Skipped::Resource {
            set: 90,
            measurement: 62,
            role: ResourceRole::UsedDevice,
            why: ResourceError::WrongKind(42),
        }]
    );
}

/// A fault in the numbers of the two tables is told of a link that needs them. The reading is the
/// one a document without them gives.
#[test]
fn a_wrong_device_table_takes_no_reading() {
    use ResourceError::{Ambiguous, Missing};
    use ResourceRole::{ManufacturingProcess, UsedDevice};
    let good = document("", &[reading(61, SECOND, PROCESS)]);
    let second = r#"<MeasurementDevice id="42">"#;
    let process = r#"<ManufacturingProcessTraceability id="71">"#;
    let end = "</MeasurementResources>";
    let again = r#"</MeasurementResources><MeasurementResources><MeasurementDevices n="1">
        <CMM id="42"/></MeasurementDevices></MeasurementResources>"#;
    let device = |id: u32| format!(r#"<MeasurementDevice id="{id}">"#);
    let traced = |id: u32| format!(r#"<ManufacturingProcessTraceability id="{id}">"#);
    let used = |why| problem(UsedDevice, why);
    let made = |why| problem(ManufacturingProcess, why);
    for (from, to, lost) in [
        // Two devices with the number, in one table or in two.
        (
            r#"id="41""#,
            r#"id="42""#.to_owned(),
            vec![used(Ambiguous(42))],
        ),
        (end, again.to_owned(), vec![used(Ambiguous(42))]),
        // One without the number, or with none.
        (second, device(43), vec![used(Missing(42))]),
        (second, device(0), vec![used(Missing(42))]),
        // A process with a device's number, and one with the item's, which the reading keeps.
        (
            process,
            traced(42),
            vec![used(Ambiguous(42)), made(Missing(71))],
        ),
        (process, traced(51), vec![made(Missing(71))]),
    ] {
        assert_eq!(good.matches(from).count(), 1, "{from}");
        let r = results(good.replace(from, &to).as_bytes()).unwrap();
        let m = diameter(&r);
        assert_eq!(r.skipped, lost, "{to}");
        let told = |of| {
            let of_role = |s: &Skipped| matches!(s, Skipped::Resource { role, .. } if *role == of);
            lost.iter().any(of_role)
        };
        let device = if told(UsedDevice) {
            vec![]
        } else {
            vec![DeviceId(42)]
        };
        assert_eq!(m.used_devices, Some(device));
        let found = !told(ManufacturingProcess);
        assert_eq!(m.manufacturing_process, found.then_some(ProcessId(71)));
    }

    // The item and a device share a number: the item is still the item.
    let xml =
        document("", &[reading(61, &SECOND.replace("42", "51"), "")]).replace(second, &device(51));
    let r = results(xml.as_bytes()).unwrap();
    diameter(&r);
    assert_eq!(r.skipped, [used(Ambiguous(51))]);
}

#[test]
fn a_document_that_is_not_listed_is_told_from_one_that_is() {
    let used = r#"<MeasurementDeviceIds n="1"><Id xId="42">81</Id></MeasurementDeviceIds>"#;
    let process = r#"<ManufacturingProcessId xId="none">81</ManufacturingProcessId>"#;
    let r = results(document("", &[reading(61, used, process)]).as_bytes()).unwrap();
    let m = diameter(&r);
    assert_eq!(
        (&m.used_devices, m.manufacturing_process),
        (&Some(vec![]), None)
    );
    assert_eq!(
        r.skipped,
        [
            problem(
                ResourceRole::UsedDevice,
                ResourceError::UnlistedDocument(81)
            ),
            problem(ResourceRole::ManufacturingProcess, ResourceError::Invalid),
        ]
    );
}

/// A document listed with a no-break space beside its number has not the number a link gives.
#[test]
fn a_document_is_listed_only_by_its_own_number() {
    let used = r#"<MeasurementDeviceIds n="1"><Id xId="42">81</Id></MeasurementDeviceIds>"#;
    let xml = document("", &[reading(61, used, "")]);
    for (id, why) in [
        (
            "&#9;81 ",
            ResourceError::External {
                document: 81,
                id: 42,
            },
        ),
        ("&#160;81", ResourceError::UnlistedDocument(81)),
        ("81\u{A0}", ResourceError::UnlistedDocument(81)),
    ] {
        let list = format!(
            r#"</QPId><ExternalQIFReferences n="1"><ExternalQIFDocument id="{id}">
            <QPId>{}</QPId></ExternalQIFDocument></ExternalQIFReferences>"#,
            super::PLAN
        );
        let r = results(xml.replacen("</QPId>", &list, 1).as_bytes()).unwrap();
        assert_eq!(diameter(&r).used_devices, Some(vec![]));
        assert_eq!(
            r.skipped,
            [problem(ResourceRole::UsedDevice, why)],
            "{id:?}"
        );
    }
}

/// Each reading of one item repeats the item's list, so a short document could ask for any
/// amount of them. The copies end at the limit. The readings and their own links do not.
#[test]
fn the_permitted_devices_of_many_readings_end_and_the_readings_do_not() {
    const READINGS: u32 = 200;
    let list = |id: u32| {
        let ids = format!("<Id>{id}</Id>").repeat(100);
        format!(r#"<MeasurementDeviceIds n="100">{ids}</MeasurementDeviceIds>"#)
    };
    let readings: Vec<_> = (1000..1000 + READINGS)
        .map(|id| reading(id, SECOND, PROCESS))
        .collect();
    let read = |permitted: u32, work: Option<usize>| {
        let mut options = ReadOptions::default();
        if let Some(work) = work {
            options.limits.work = work;
        }
        let xml = document(&list(permitted), &readings);
        let r = scx_qif::read::results(xml.as_bytes(), &options).unwrap();
        for (m, id) in one(&r).iter().zip(1000..) {
            check(m, id);
            assert_eq!(m.used_devices, Some(vec![DeviceId(42)]));
            assert_eq!(m.manufacturing_process, Some(ProcessId(71)));
        }
        assert_eq!(one(&r).len(), READINGS as usize);
        r
    };
    let limits = |r: &Results| {
        let over = |s: &&Skipped| {
            matches!(
                s,
                Skipped::Resource {
                    role: ResourceRole::PermittedDevice,
                    why: ResourceError::Limit,
                    ..
                }
            )
        };
        r.skipped.iter().filter(over).count()
    };
    let work = 50_000;
    // 200 lists of 100 numbers of four bytes are 80,000 bytes.
    let r = read(41, Some(work));
    let given = one(&r)
        .iter()
        .filter_map(|m| m.requirement.permitted_devices.as_ref());
    let given: Vec<_> = given.map(Vec::len).collect();
    assert_eq!(given, [100; 125]);
    assert_eq!((limits(&r), r.skipped.len()), (75, 75));
    // What is wrong with them is longer than they are.
    let r = read(75, Some(work));
    let over = limits(&r);
    assert!(over > 125 && over < READINGS as usize, "{over}");
    let told = r.skipped.len() - over;
    assert_eq!(told, 100 * (READINGS as usize - over));
    assert!(told * size_of::<Skipped>() <= work);
    // At the ordinary limit all are there.
    let r = read(75, None);
    assert_eq!((limits(&r), r.skipped.len()), (0, 20_000));
}

/// The device or process has its number to itself in the two tables. That another element has it
/// too shows only in a section the results are not read from, before the tables or after them.
#[test]
fn a_number_used_again_anywhere_leaves_the_link_out() {
    use ResourceError::{Ambiguous, WrongKind};
    use ResourceRole::{ManufacturingProcess, PermittedDevice, UsedDevice};
    let good = document(FIRST, &[reading(61, SECOND, PROCESS)]);
    let before = r#"<Standard id="800">"#;
    let after = r#"<DiameterCharacteristicDefinition id="21">"#;
    for (role, number) in [
        (PermittedDevice, 41),
        (UsedDevice, 42),
        (ManufacturingProcess, 71),
    ] {
        for (tag, own) in [(before, "800"), (after, "21")] {
            assert_eq!(good.matches(tag).count(), 1);
            let xml = good.replace(tag, &tag.replace(own, &number.to_string()));
            let r = results(xml.as_bytes()).unwrap();
            let m = diameter(&r);
            assert_eq!(r.skipped, [problem(role, Ambiguous(number))], "{tag}");
            let devices = |of, id| {
                Some(if role == of {
                    vec![]
                } else {
                    vec![DeviceId(id)]
                })
            };
            assert_eq!(
                m.requirement.permitted_devices,
                devices(PermittedDevice, 41)
            );
            assert_eq!(m.used_devices, devices(UsedDevice, 42));
            let process = (role != ManufacturingProcess).then_some(ProcessId(71));
            assert_eq!(m.manufacturing_process, process);
        }
    }
    // A number of one element alone, of a wrong kind, in either place.
    for number in [800, 21] {
        let used = SECOND.replace("42", &number.to_string());
        let r = results(document("", &[reading(61, &used, "")]).as_bytes()).unwrap();
        diameter(&r);
        assert_eq!(r.skipped, [problem(UsedDevice, WrongKind(number))]);
    }
}

/// A QIF element inside one of another namespace still has its number. The other element's own
/// `id` is no number of the document.
#[test]
fn a_number_is_used_again_inside_an_element_of_another_namespace() {
    use ResourceRole::{ManufacturingProcess, PermittedDevice, UsedDevice};
    let end = "</QIFDocument>";
    let good = document(FIRST, &[reading(61, SECOND, PROCESS)]);
    assert_eq!(good.matches(end).count(), 1);
    let with = |more: &str| {
        let xml = good.replace(end, &format!("{more}{end}"));
        let r = results(xml.as_bytes()).unwrap();
        diameter(&r);
        r.skipped
    };
    for (role, number) in [
        (PermittedDevice, 41),
        (UsedDevice, 42),
        (ManufacturingProcess, 71),
    ] {
        let again = [problem(role, ResourceError::Ambiguous(number))];
        let inner = format!(r#"<MeasurementDevice id="{number}"/>"#);
        assert_eq!(with(&inner), again);
        let wrapped = format!(r#"<x:box xmlns:x="urn:ext"><x:in>{inner}</x:in></x:box>"#);
        assert_eq!(with(&wrapped), again);
        let other = format!(r#"<x:box xmlns:x="urn:ext" id="{number}"><x:in/></x:box>"#);
        assert_eq!(with(&other), []);
    }
}

/// A no-break space is data to XML, so a number with one is none, in a link, in its target and
/// where numbers are counted. The rest of the reading is read as before.
#[test]
fn only_the_white_space_of_xml_stands_round_a_number() {
    use ResourceError::{Invalid, Missing};
    use ResourceRole::{ManufacturingProcess, UsedDevice};
    let good = document("", &[reading(61, SECOND, PROCESS)]);
    let read = |from: &str, to: &str| {
        assert_eq!(good.matches(from).count(), 1, "{from}");
        let r = results(good.replace(from, to).as_bytes()).unwrap();
        let m = diameter(&r);
        (
            m.used_devices.clone().unwrap(),
            m.manufacturing_process,
            r.skipped,
        )
    };
    let both = (vec![DeviceId(42)], Some(ProcessId(71)), vec![]);
    for (link, own) in [("<Id>42</Id>", "42"), (PROCESS, "71")] {
        for space in [" \t\r\n", "&#x20;&#x9;"] {
            assert_eq!(
                read(link, &link.replace(own, &format!("{space}{own}{space}"))),
                both
            );
        }
        for space in ["\u{A0}", "&#xA0;", "\u{2003}"] {
            for wrong in [format!("{space}{own}"), format!("{own}{space}")] {
                let (used, process, skipped) = read(link, &link.replace(own, &wrong));
                let device = own == "42";
                let role = if device {
                    UsedDevice
                } else {
                    ManufacturingProcess
                };
                assert_eq!(skipped, [problem(role, Invalid)], "{wrong:?}");
                assert_eq!(used.is_empty(), device);
                assert_eq!(process.is_none(), !device);
            }
        }
    }
    for space in ["\u{A0}", "&#xA0;"] {
        // The target's own number.
        let (used, _, skipped) = read(r#"id="42""#, &format!(r#"id="{space}42""#));
        assert_eq!(
            (used, skipped),
            (vec![], vec![problem(UsedDevice, Missing(42))])
        );
        let (_, process, skipped) = read(r#"id="71""#, &format!(r#"id="{space}71""#));
        assert_eq!(process, None);
        assert_eq!(skipped, [problem(ManufacturingProcess, Missing(71))]);
        // The number in another document.
        let to = format!(r#"<Id xId="{space}7">42</Id>"#);
        assert_eq!(read("<Id>42</Id>", &to).2, [problem(UsedDevice, Invalid)]);
        // Another element whose number is none.
        assert_eq!(read(r#"id="21""#, &format!(r#"id="{space}42""#)), both);
        // Between the entries of a list, and round a value.
        assert_eq!(
            read("<Id>42</Id>", &format!("{space}<Id>42</Id>{space}")),
            both
        );
        assert_eq!(read("8.01", &format!("{space}8.01")), both);
    }
    assert_eq!(read(r#"id="42""#, "id=\" 42&#x9;\""), both);
    // Counted with its padding.
    let (used, _, skipped) = read(r#"id="21""#, "id=\" 42\"");
    assert_eq!(
        (used, skipped),
        (
            vec![],
            vec![problem(UsedDevice, ResourceError::Ambiguous(42))]
        )
    );
}
