// Written for solidcorex. Apache-2.0.
//! The gauge behind an 8.01 mm reading and its declared history (issue 3476).

use super::{BOTH, FIRST, OWN, SECOND, check, diameter, document, one, problem, reading, results};
use scx_qif::read::{
    DeviceId, DeviceIssue, ReadError, ReadOptions, ResourceError, ResourceRole, Results,
};

const DATE: &str = "2026-01-02T09:00:00Z";
const EXPIRY: &str = "2027-01-02T09:00:00Z";

fn record(master: &str) -> String {
    format!(
        "<Calibration><CalibrationMaster><SerialNumber>{master}</SerialNumber>
         <Description>Ring</Description></CalibrationMaster>
         <CalibrationDate>{DATE}</CalibrationDate>
         <ExpirationDate>{EXPIRY}</ExpirationDate></Calibration>"
    )
}

fn gauge(number: u32, serial: &str, history: &str) -> String {
    format!(
        r#"<MeasurementDevice id="{number}"><Name>Bore gauge</Name>
        <Manufacturer>Works</Manufacturer><ModelNumber>G</ModelNumber>
        <SerialNumber>{serial}</SerialNumber>{history}</MeasurementDevice>"#
    )
}

fn gauges(xml: &str, first: &str, second: &str) -> String {
    let (before, devices) = xml.split_once(r#"<MeasurementDevices n="2">"#).unwrap();
    let (_, after) = devices.split_once("</MeasurementDevices>").unwrap();
    format!(r#"{before}<MeasurementDevices n="2">{first}{second}</MeasurementDevices>{after}"#)
}

fn report(qpid: &str, serial: &str, master: &str, reverse: bool) -> Results {
    let used = format!("<ActualComponentId>951</ActualComponentId>{FIRST}");
    let xml = document(BOTH, &[reading(61, &used, "")])
        .replace(OWN, qpid)
        .replace(
            "</Results>",
            r#"<ActualComponentSets n="1"><ActualComponentSet n="1"><ActualComponent id="951">
            <SerialNumber>Part-7</SerialNumber><Status><InspectionStatusEnum>PASS</InspectionStatusEnum>
            </Status></ActualComponent></ActualComponentSet></ActualComponentSets></Results>"#,
        );
    let history = format!(r#"<Calibrations n="1">{}</Calibrations>"#, record(master));
    let a = gauge(41, serial, &history);
    let b = gauge(42, "G-042", "");
    let xml = if reverse {
        gauges(&xml, &b, &a)
    } else {
        gauges(&xml, &a, &b)
    };
    results(xml.as_bytes()).unwrap()
}

fn check_gauge(r: &Results, serial: &str, master: &str) {
    let m = diameter(r);
    assert_eq!(m.component, Some(951));
    assert_eq!(r.components[0].serial.as_deref(), Some("Part-7"));
    assert_eq!(
        m.requirement.permitted_devices,
        Some(vec![DeviceId(41), DeviceId(42)])
    );
    let [id] = m.used_devices.as_deref().unwrap() else {
        panic!("{m:?}")
    };
    assert_eq!(*id, DeviceId(41));
    assert_eq!(r.devices.len(), 2);
    assert!(r.devices[&DeviceId(42)].calibrations.is_none());
    let gauge = &r.devices[id];
    assert_eq!(gauge.kind, "MeasurementDevice");
    assert_eq!(gauge.name.as_deref(), Some("Bore gauge"));
    assert_eq!(gauge.manufacturer.as_deref(), Some("Works"));
    assert_eq!(gauge.model_number.as_deref(), Some("G"));
    assert_eq!(gauge.serial.as_deref(), Some(serial));
    let [record] = gauge.calibrations.as_deref().unwrap() else {
        panic!("{gauge:?}")
    };
    let reference = record.master.as_ref().unwrap();
    assert_eq!(reference.serial.as_deref(), Some(master));
    assert_eq!(reference.description.as_deref(), Some("Ring"));
    assert_eq!(record.date.as_deref(), Some(DATE));
    assert_eq!(record.expiration.as_deref(), Some(EXPIRY));
    assert!(record.issues.is_empty() && gauge.issues.is_empty() && r.skipped.is_empty());
}

#[test]
fn each_document_has_its_own_gauge_and_history_for_number_41() {
    const OTHER: &str = "bbbbbbbb-cccc-4ddd-8eee-ffffffffffff";
    for (reverse_documents, reverse_devices) in [(false, false), (true, false), (false, true)] {
        let a = (OWN, "G-001", "M-A");
        let b = (OTHER, "G-002", "M-B");
        let order = if reverse_documents { [b, a] } else { [a, b] };
        let reports =
            order.map(|(qpid, serial, master)| report(qpid, serial, master, reverse_devices));
        for (qpid, serial, master) in [a, b] {
            let r = reports
                .iter()
                .find(|r| r.document.as_str() == qpid)
                .unwrap();
            check_gauge(r, serial, master);
        }
    }
    check_gauge(&report(OWN, "G-001", "M-B", false), "G-001", "M-B");
    check_gauge(&report(OTHER, "G-002", "M-A", false), "G-002", "M-A");
}

fn with_history(list: &str) -> Results {
    let xml =
        document("", &[reading(61, FIRST, "")]).replacen("</Name>", &format!("</Name>{list}"), 1);
    let r = results(xml.as_bytes()).unwrap();
    assert_eq!(diameter(&r).used_devices, Some(vec![DeviceId(41)]));
    r
}

#[test]
fn an_omission_a_bad_date_and_a_missing_expiry_keep_their_places() {
    let bad = "2026-02-29T09:00:00Z";
    let list = format!(
        r#"<Calibrations n="4">{}
        <Calibration><ExpirationDate>2024-01-01T00:00:00</ExpirationDate></Calibration>
        <Calibration><CalibrationDate>{bad}</CalibrationDate></Calibration>
        <Calibration><CalibrationDate>2021-01-01T00:00:00+02:00</CalibrationDate>
        <ExpirationDate>wrong</ExpirationDate></Calibration></Calibrations>"#,
        record("M-A")
    );
    let r = with_history(&list);
    let gauge = &r.devices[&DeviceId(41)];
    assert!(gauge.issues.is_empty());
    let [a, b, c, d] = gauge.calibrations.as_deref().unwrap() else {
        panic!("{gauge:?}")
    };
    assert_eq!(a.date.as_deref(), Some(DATE));
    assert!(b.master.is_none() && b.date.is_none() && b.issues.is_empty());
    assert_eq!(b.expiration.as_deref(), Some("2024-01-01T00:00:00"));
    assert!(c.date.is_none() && c.expiration.is_none());
    assert_eq!(
        c.issues,
        [
            DeviceIssue::InvalidDate {
                field: "CalibrationDate",
                text: bad.into()
            },
            DeviceIssue::Missing("ExpirationDate")
        ]
    );
    assert_eq!(d.date.as_deref(), Some("2021-01-01T00:00:00+02:00"));
    assert!(d.expiration.is_none());
    assert_eq!(
        d.issues,
        [DeviceIssue::InvalidDate {
            field: "ExpirationDate",
            text: "wrong".into()
        }]
    );
}

#[test]
fn identity_and_date_faults_stay_with_their_owner() {
    let list = r#"<Calibrations n="1"><Calibration>
        <CalibrationMaster><Description>Master only</Description></CalibrationMaster>
        <CalibrationDate>2026-01-02T09:00:00Z</CalibrationDate><CalibrationDate/>
        <ExpirationDate>&#160;2027-01-02T09:00:00Z</ExpirationDate>
        </Calibration></Calibrations>"#;
    let xml = document("", &[reading(61, FIRST, "")])
        .replace("MeasurementDevice id=", "CMM id=")
        .replace("</MeasurementDevice>", "</CMM>")
        .replace(
            "<Name>D1</Name>",
            &format!("<SerialNumber> 001 </SerialNumber>{list}"),
        )
        .replace(
            "<Name>D2</Name>",
            "<Name>D2</Name><SerialNumber>A</SerialNumber><SerialNumber>B</SerialNumber>",
        );
    let r = results(xml.as_bytes()).unwrap();
    assert_eq!(diameter(&r).used_devices, Some(vec![DeviceId(41)]));
    let a = &r.devices[&DeviceId(41)];
    assert_eq!(a.kind, "CMM");
    assert_eq!(a.serial.as_deref(), Some(" 001 "));
    assert!(a.name.is_none() && a.manufacturer.is_none() && a.model_number.is_none());
    assert_eq!(a.issues, [DeviceIssue::Missing("Name")]);
    let c = &a.calibrations.as_ref().unwrap()[0];
    assert!(c.master.as_ref().unwrap().serial.is_none());
    assert!(c.date.is_none() && c.expiration.is_none());
    assert_eq!(
        c.issues,
        [
            DeviceIssue::Missing("SerialNumber"),
            DeviceIssue::Repeated("CalibrationDate"),
            DeviceIssue::InvalidDate {
                field: "ExpirationDate",
                text: "\u{a0}2027-01-02T09:00:00Z".into()
            }
        ]
    );
    let b = &r.devices[&DeviceId(42)];
    assert!(b.serial.is_none());
    assert_eq!(b.issues, [DeviceIssue::Repeated("SerialNumber")]);
}

/// QIF 3.0 has `Name` as an xs:token and the other three as xs:string. A no-break space is no
/// white space to either.
#[test]
fn a_name_is_a_token_and_the_numbers_stay_as_written() {
    for (written, name) in [
        ("  Bore gauge ", "Bore gauge"),
        ("Bore\n\t gauge", "Bore gauge"),
        ("&#9;Bore&#13;&#10;gauge", "Bore gauge"),
        ("&#160;Bore&#160; gauge", "\u{a0}Bore\u{a0} gauge"),
        ("Bore<!-- --> <![CDATA[ gauge ]]>", "Bore gauge"),
        ("  ", ""),
        ("", ""),
    ] {
        let fields = format!(
            "<Name>{written}</Name><Manufacturer> A  B </Manufacturer>\
             <ModelNumber>\tG</ModelNumber><SerialNumber>  </SerialNumber>"
        );
        let xml = document("", &[reading(61, FIRST, "")]).replace("<Name>D1</Name>", &fields);
        let r = results(xml.as_bytes()).unwrap();
        let gauge = &r.devices[&DeviceId(41)];
        assert_eq!(gauge.name.as_deref(), Some(name), "{written:?}");
        assert_eq!(gauge.manufacturer.as_deref(), Some(" A  B "));
        assert_eq!(gauge.model_number.as_deref(), Some("\tG"));
        assert_eq!(gauge.serial.as_deref(), Some("  "));
        assert!(gauge.issues.is_empty(), "{written:?}: {:?}", gauge.issues);
    }
}

#[test]
fn the_list_count_never_allocates_or_selects_records() {
    for declared in [None, Some("bad"), Some("0"), Some("4294967295")] {
        let attr = declared.map(|n| format!(r#" n="{n}""#)).unwrap_or_default();
        let list = format!("<Calibrations{attr}>{}</Calibrations>", record("M"));
        let r = with_history(&list);
        let device = &r.devices[&DeviceId(41)];
        assert_eq!(
            device.issues,
            [DeviceIssue::Count {
                declared: declared.map(str::to_owned),
                actual: 1
            }]
        );
        assert_eq!(device.calibrations.as_ref().unwrap().len(), 1);
    }
    let r = with_history(r#"<Calibrations n="0"/>"#);
    let device = &r.devices[&DeviceId(41)];
    assert_eq!(device.calibrations, Some(vec![]));
    assert_eq!(
        device.issues,
        [DeviceIssue::Count {
            declared: Some("0".into()),
            actual: 0
        }]
    );
}

#[test]
fn an_ambiguous_gauge_leaves_the_other_reading_and_history_alone() {
    let history = |master| format!(r#"<Calibrations n="1">{}</Calibrations>"#, record(master));
    let base = document("", &[reading(61, FIRST, ""), reading(62, SECOND, "")]);
    let xml = gauges(
        &base,
        &gauge(41, "G-001", &history("M-A")),
        &gauge(42, "G-002", &history("M-B")),
    );
    for xml in [
        xml.replace(
            r#"<MeasurementDevices n="2">"#,
            r#"<MeasurementDevices n="3"><CMM id="41"><Name>Other</Name></CMM>"#,
        ),
        xml.replace("</QPId>", r#"</QPId><Product><Part id="41"/></Product>"#),
    ] {
        let r = results(xml.as_bytes()).unwrap();
        let [a, b] = one(&r) else { panic!("{r:?}") };
        check(a, 61);
        check(b, 62);
        assert_eq!(a.used_devices, Some(vec![]));
        assert_eq!(b.used_devices, Some(vec![DeviceId(42)]));
        assert_eq!(
            r.skipped,
            [problem(
                ResourceRole::UsedDevice,
                ResourceError::Ambiguous(41)
            )]
        );
        assert!(!r.devices.contains_key(&DeviceId(41)));
        let other = &r.devices[&DeviceId(42)];
        assert_eq!(other.serial.as_deref(), Some("G-002"));
        let record = &other.calibrations.as_ref().unwrap()[0];
        assert_eq!(
            record.master.as_ref().unwrap().serial.as_deref(),
            Some("M-B")
        );
    }
}

#[test]
fn repeated_readings_share_one_history_within_the_reader_limits() {
    let list = format!(
        r#"<Calibrations n="100">{}</Calibrations>"#,
        record("M").repeat(100)
    );
    let readings: Vec<_> = (100..200).map(|id| reading(id, FIRST, "")).collect();
    let base = document("", &readings);
    let xml = base.replacen("</Name>", &format!("</Name>{list}"), 1);
    let mut options = ReadOptions::default();
    options.limits.work = 10_000;
    let r = scx_qif::read::results(xml.as_bytes(), &options).unwrap();
    assert_eq!(r.devices.len(), 2);
    assert_eq!(one(&r).len(), 100);
    for m in one(&r) {
        assert_eq!(m.used_devices, Some(vec![DeviceId(41)]));
    }
    assert_eq!(
        r.devices[&DeviceId(41)]
            .calibrations
            .as_ref()
            .unwrap()
            .len(),
        100
    );
    assert!(r.devices[&DeviceId(42)].calibrations.is_none());
    options.limits.elements = 1_000;
    assert!(scx_qif::read::results(base.as_bytes(), &options).is_ok());
    assert!(matches!(
        scx_qif::read::results(xml.as_bytes(), &options),
        Err(ReadError::TooManyElements)
    ));
}
