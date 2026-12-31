// Written for solidcorex. Apache-2.0.
//! Device identity and calibration records (QIF 3.0 `QIFMeasurementResources`, issue 3476).

use super::{At, is_date_time};
use crate::read::tree::xml_space;

/// The direct children of any kind of device that the results reader keeps.
pub(super) fn device_field(name: &str) -> bool {
    matches!(
        name,
        "Name" | "Manufacturer" | "ModelNumber" | "SerialNumber" | "Calibrations"
    )
}

/// One instrument in [`Results::devices`](super::Results::devices). Its number is local
/// to that document. Neither a model nor a serial number is used to join records.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct MeasurementDevice {
    /// QIF element name, for example `CMM`.
    pub kind: String,
    /// The required `Name`, an `xs:token`: single spaces between its words and none round
    /// them. A missing name is reported in [`Self::issues`].
    pub name: Option<String>,
    /// The declared manufacturer. This and the numbers below are as written, spaces too.
    pub manufacturer: Option<String>,
    /// The manufacturer's model number.
    pub model_number: Option<String>,
    /// The instrument's own serial number.
    pub serial: Option<String>,
    /// Records in file order. No list means unknown history. Competing lists are
    /// also `None` and reported in [`Self::issues`]. No record is selected for a reading.
    pub calibrations: Option<Vec<Calibration>>,
    /// Problems with the device's fields or list. Each record has its own diagnostics.
    pub issues: Vec<DeviceIssue>,
}

/// A calibration as reported, even if a date cannot be read. Dates use the same
/// `xs:dateTime` subset as measurement times (four-digit years and hours below 24).
/// No time zone is supplied and the dates are not compared.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Calibration {
    /// The master, if given.
    pub master: Option<CalibrationMaster>,
    /// Optional `CalibrationDate`. An omission gives `None` without a fault.
    pub date: Option<String>,
    /// Required `ExpirationDate`. A missing date gives `None` with a fault.
    pub expiration: Option<String>,
    /// Problems with this record, including its master. An unreadable field is
    /// `None` with the reason here. Other fields and the record's position survive.
    pub issues: Vec<DeviceIssue>,
}

/// The master named in one calibration, distinct from the instrument and the workpiece.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct CalibrationMaster {
    /// Its required serial number, if readable.
    pub serial: Option<String>,
    /// Its description, if given.
    pub description: Option<String>,
}

/// What could not be read on a device or one of its calibrations.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DeviceIssue {
    /// A required field is absent.
    Missing(&'static str),
    /// A field stands twice. Neither value was chosen.
    Repeated(&'static str),
    /// A field holds elements where text was expected.
    NotText(&'static str),
    /// A date outside the reader's supported form.
    InvalidDate {
        /// `CalibrationDate` or `ExpirationDate`.
        field: &'static str,
        /// The date as read, without surrounding XML white space.
        text: String,
    },
    /// The list has no records or its required count is missing, invalid or wrong.
    Count {
        /// The list's `n`, if given. Never used to allocate storage.
        declared: Option<String>,
        /// Number of `Calibration` records in the list, including damaged ones.
        actual: usize,
    },
}

fn field<'t, 'a>(
    owner: At<'t, 'a>,
    name: &'static str,
    required: bool,
    issues: &mut Vec<DeviceIssue>,
) -> Option<At<'t, 'a>> {
    match owner.only(name) {
        Ok(None) if required => issues.push(DeviceIssue::Missing(name)),
        Ok(value) => return value,
        Err(_) => issues.push(DeviceIssue::Repeated(name)),
    }
    None
}

fn text(
    owner: At<'_, '_>,
    name: &'static str,
    required: bool,
    issues: &mut Vec<DeviceIssue>,
) -> Option<String> {
    let value = field(owner, name, required, issues)?;
    if value.has_children() {
        issues.push(DeviceIssue::NotText(name));
        return None;
    }
    Some(value.text().to_owned())
}

/// `value` as an `xs:token`, in which any run of XML's white space is one space.
fn token(value: &str) -> String {
    let words: Vec<_> = value.split(xml_space).filter(|w| !w.is_empty()).collect();
    words.join(" ")
}

fn date(
    record: At<'_, '_>,
    name: &'static str,
    required: bool,
    issues: &mut Vec<DeviceIssue>,
) -> Option<String> {
    let value = text(record, name, required, issues)?;
    if is_date_time(&value) {
        return Some(value);
    }
    issues.push(DeviceIssue::InvalidDate {
        field: name,
        text: value,
    });
    None
}

fn calibration(record: At<'_, '_>) -> Calibration {
    let mut issues = Vec::new();
    let master =
        field(record, "CalibrationMaster", false, &mut issues).map(|m| CalibrationMaster {
            serial: text(m, "SerialNumber", true, &mut issues),
            description: text(m, "Description", false, &mut issues),
        });
    Calibration {
        master,
        date: date(record, "CalibrationDate", false, &mut issues),
        expiration: date(record, "ExpirationDate", true, &mut issues),
        issues,
    }
}

fn history(list: At<'_, '_>, issues: &mut Vec<DeviceIssue>) -> Vec<Calibration> {
    // The results tree keeps only Calibration children of this list.
    let records: Vec<_> = list.children().map(calibration).collect();
    let declared = list.given("n");
    if records.is_empty() || declared.and_then(|n| n.parse::<usize>().ok()) != Some(records.len()) {
        issues.push(DeviceIssue::Count {
            declared: declared.map(str::to_owned),
            actual: records.len(),
        });
    }
    records
}

impl MeasurementDevice {
    pub(super) fn read(device: At<'_, '_>) -> Self {
        let mut issues = Vec::new();
        Self {
            kind: device.name().to_owned(),
            name: text(device, "Name", true, &mut issues).map(|name| token(&name)),
            manufacturer: text(device, "Manufacturer", false, &mut issues),
            model_number: text(device, "ModelNumber", false, &mut issues),
            serial: text(device, "SerialNumber", false, &mut issues),
            calibrations: field(device, "Calibrations", false, &mut issues)
                .map(|list| history(list, &mut issues)),
            issues,
        }
    }
}
