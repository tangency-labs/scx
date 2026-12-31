// Written for solidcorex. Apache-2.0.
//! Measured results, each with the requirement it answers.
//!
//! A measurement names a characteristic item, the item its characteristic nominal, and the
//! nominal holds the requirement's designator and persistent identifier. Item and nominal may be
//! in another document: a reference then has that document's `QPId` and the element's number in
//! it, which is what [`Written::requirements`](crate::Written::requirements) gives for a
//! document this crate wrote.
//!
//! Read are the characteristics whose value is a length or an angle. Everything else the results
//! hold is named in [`Results::skipped`]: measured features, measured point sets (their numbers
//! may be binary), characteristics of other quantities, and what a measurement says beside its
//! value, such as a bonus or the further segments of a composite tolerance. What is absent and
//! what cannot be read never look alike.
//!
//! Device and process references are checked against this document's tables. The reader keeps
//! each device's identity and calibration history. It leaves out other resource details,
//! the model, measurement plans, addresses of other documents, the number
//! of digits a value claims and elements of other namespaces. For a simple study it reads
//! the plan and its sample count, the reported status and count, and links to result sets.

mod history;
mod resources;
mod studies;

use std::collections::{BTreeMap, BTreeSet};

use super::ReadOptions;
use super::error::{Malformed, ReadError};
use super::tree::{At, Tree, Work, Wrong, id};
use super::units::{Factor, Units, scaled};
use crate::time::is_date_time;
use crate::uuid::Uuid;

pub use super::units::Quantity;
pub use history::{Calibration, CalibrationMaster, DeviceIssue, MeasurementDevice};
pub use resources::{DeviceId, ProcessId, ResourceError, ResourceRole};
pub use studies::{SimpleStudy, SimpleStudyPlan, StudyInput, StudyInputs, StudyPlanReference};

/// A part that was measured (`ActualComponent`).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Component {
    /// Its number, which result sets and measurements refer to it by.
    pub id: u32,
    /// Its serial number.
    pub serial: Option<String>,
    /// The verdict on it.
    pub status: Option<Status>,
    /// Where in the assembly it belongs (`AsmPathId`). Whether the document has that place is
    /// not looked at.
    pub path: Option<Reference>,
}

/// The results of a document.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Results {
    /// The document's identifier (`QPId`).
    pub document: Uuid,
    /// The `QPId` of each document listed in `ExternalQIFReferences`, keyed by the local
    /// document number used by [`StudyInput::External`] and [`StudyPlanReference::External`].
    /// A repeated document number is a read error. No other document is opened.
    pub external_documents: BTreeMap<u32, Uuid>,
    /// Its result sets (`MeasurementResults`), such as one for each part measured.
    pub sets: Vec<ResultSet>,
    /// Simple study plans in document order, including ones no result names.
    pub study_plans: Vec<SimpleStudyPlan>,
    /// Simple statistical studies, in document order, even if a report is missing.
    pub studies: Vec<SimpleStudy>,
    /// The parts measured, those the document names.
    pub components: Vec<Component>,
    /// Devices with unique numbers in this document, including those no reading used.
    /// Look up each [`DeviceId`] in [`Measurement::used_devices`] here. The same number
    /// in a different [document](Self::document) may name a different instrument.
    pub devices: BTreeMap<DeviceId, MeasurementDevice>,
    /// What of them is not read.
    pub skipped: Vec<Skipped>,
}

/// One set of results.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ResultSet {
    /// Its number.
    pub id: u32,
    /// Its own identifier (`ThisResultsInstanceQPId`).
    pub uuid: Option<Uuid>,
    /// The verdict on the inspection as a whole.
    pub status: Option<Status>,
    /// The numbers of the parts it is about ([`Results::components`]).
    pub components: Vec<u32>,
    /// When the inspection started (`InspectionStart`), the document's own `xs:dateTime`. One
    /// without a zone at its end says no zone.
    pub started: Option<String>,
    /// The plan this set names in its own `InspectionTraceability`. No plan is opened, and
    /// whether the document named has it is not looked at. One that can't be read, or two of
    /// them, is `None` and named in [`Results::skipped`].
    pub plan: Option<PlanReference>,
    /// The set's `ReportNumber`, kept as text, including any leading zeroes. Two of them are
    /// `None` and named, as the plan is.
    pub report_number: Option<String>,
    /// The measured characteristics, in the document's order.
    pub measurements: Vec<Measurement>,
}

/// The plan an inspection names (QIF 3.0 `InspectionTraceabilityType`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum PlanReference {
    /// `ReferencedQIFPlan` names the plan in [this document](Results::document), which may
    /// have none.
    ThisFile,
    /// `ReferencedQIFPlanInstance` names a plan instance by persistent identifiers.
    Instance {
        /// The plan instance's `ItemQPId`.
        item: Uuid,
        /// Every `DocumentQPId` in order, one written twice twice. An empty list leaves the
        /// document unspecified.
        documents: Vec<Uuid>,
    },
}

/// A measured characteristic.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Measurement {
    /// Its number.
    pub id: u32,
    /// Its kind as the schema names it: `Diameter`, `Position`, `Flatness`.
    pub kind: String,
    /// What it measures; every number of it is in mm or radians. In a document in mm or radians
    /// it is the double nearest to the number written; from another unit it is within 4 / 2^53
    /// of the converted number, as a part of it.
    ///
    /// A unit with a usual name, such as `mm`, `inch` or `degree`, is the unit of that name, and
    /// its factor only has to agree: to half of one in the last digit written, or as the double
    /// beside the right one. So a `degree` is one also with the schemas' own 0.017453293, which
    /// no decimal is exactly. A factor that says another unit than the name, as 0.0010005 does
    /// for `mm` or a survey foot's for `ft`, is [`Unreadable::Unit`], and so is a unit of
    /// angles called `mm` or one of lengths called `degree`, whatever its factor. Under any other
    /// name the factor holds as it is written.
    pub quantity: Quantity,
    /// The verdict.
    pub status: Status,
    /// The measured value. A verdict may come without one.
    pub value: Option<f64>,
    /// The greatest value, where the characteristic was measured in several places.
    pub max: Option<f64>,
    /// The least.
    pub min: Option<f64>,
    /// The combined uncertainty of the value.
    pub uncertainty: Option<f64>,
    /// The number of the part measured ([`Results::components`]), where the measurement itself
    /// names it. The set may name one ([`ResultSet::components`]) where this does not.
    pub component: Option<u32>,
    /// When it was measured (`TimeStamp`), the document's own `xs:dateTime`. One without a zone
    /// at its end says no zone.
    pub time: Option<String>,
    /// The local [devices](Results::devices) this measurement says it used, in order.
    /// No list or competing lists give `None`. A list with no usable entries gives `Some([])`. Neither
    /// identifies an instrument. See [`Skipped::Resource`] for unread references.
    pub used_devices: Option<Vec<DeviceId>>,
    /// The local manufacturing process the measurement names, if known.
    pub manufacturing_process: Option<ProcessId>,
    /// What it answers.
    pub requirement: Requirement,
}

/// The verdict on a characteristic, an inspection or part, or a statistical study.
/// Each has its own vocabulary. A study can report `Pass`, `Fail`, `Informational`,
/// `Undefined` or its own text.
#[derive(Clone, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
#[non_exhaustive]
pub enum Status {
    Pass,
    Fail,
    Rework,
    SystemError,
    Indeterminate,
    NotAnalyzed,
    /// A basic or theoretically exact dimension, which has no verdict.
    Basic,
    Undefined,
    /// A statistical evaluation given for information only.
    Informational,
    Unknown,
    NotCalculated,
    NotMeasured,
    /// The document's own word, including `OtherStatsEvalStatus` on a study.
    Other(String),
}

/// The requirement a measurement answers, as far as the document says.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Requirement {
    /// The characteristic item measured.
    pub item: Reference,
    /// Devices the item permits, in order, independent of [`Measurement::used_devices`].
    /// The same list conventions apply. An external item gives no local list, and none is
    /// given past [`ResourceError::Limit`].
    pub permitted_devices: Option<Vec<DeviceId>>,
    /// The characteristic nominal it stands for; `None` where the item is in another document.
    pub nominal: Option<Reference>,
    /// The assembly path on the item's `CharacteristicNominalId`, independent of the nominal's
    /// document and of [the measured part's path](Component::path). The path is not followed.
    /// An unreadable path is [reported](Skipped::NominalPath) and left out.
    pub nominal_path: Option<Reference>,
    /// Its designator: the item's, or else the nominal's.
    pub designator: Option<String>,
    /// The nominal's designator, where that is another than `designator`.
    pub nominal_designator: Option<String>,
    /// Its persistent identifier: the nominal's, or else the item's.
    pub uuid: Option<Uuid>,
    /// The item's identifier, where that is another than `uuid`.
    pub item_uuid: Option<Uuid>,
}

/// An element by its number and the document it is in.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Reference {
    /// The other document's identifier, `None` for the document read.
    pub document: Option<Uuid>,
    /// The element's number in its document.
    pub id: u32,
}

/// The two elements that lead from a measurement to its requirement.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Characteristic {
    /// What was to be measured (`CharacteristicItem`).
    Item,
    /// What was required of it (`CharacteristicNominal`).
    Nominal,
}

/// Something of the results that is not read.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Skipped {
    /// An element or attribute that this crate does not read, in what it reads otherwise.
    ///
    /// A set's `InspectionTraceability/ReportNumber`, `/ReferencedQIFPlan` and
    /// `/ReferencedQIFPlanInstance` are here only where they can't be read or stand twice;
    /// one that is read is in [`ResultSet::report_number`] or [`ResultSet::plan`].
    Part {
        /// The result set's number; `None` for what is in none.
        set: Option<u32>,
        /// Its name (`MeasuredFeatures`), after the element it is in where that is read as a
        /// part of the same thing (`InspectionTraceability/InspectionEnd`, `Value/meanError`).
        name: String,
        /// The measurements or, outside of a set, the parts, plans or studies that have it, by their
        /// numbers; none for what the set or the results have themselves.
        of: Vec<u32>,
    },
    /// A verdict that is none of the schema's, on a result set, part or study, by the
    /// number of either.
    Status {
        /// The number.
        of: u32,
        /// The document's text.
        text: String,
    },
    /// The place of a part measured in the assembly, where that is no reference.
    Path {
        /// The part's number.
        component: u32,
    },
    /// The item's nominal assembly path has an invalid number, an `asmPathXId` without
    /// `asmPathId`, or names an unlisted document. The measurement is read without the path.
    NominalPath {
        /// The result set's number.
        set: u32,
        /// The measurement's number.
        measurement: u32,
    },
    /// A device or process link that could not be read locally. The reading is kept.
    Resource {
        /// The result set's number.
        set: u32,
        /// The measurement's number, even for a link on its item.
        measurement: u32,
        /// Which reference and what kind of target it expects.
        role: ResourceRole,
        /// Why the link was left out.
        why: ResourceError,
    },
    /// An identifier of a requirement that is no UUID. The measurement is read without it.
    Uuid {
        /// The result set's number.
        set: u32,
        /// The measurement's number.
        measurement: u32,
        /// Which of the two has it.
        of: Characteristic,
        /// The document's text.
        text: String,
    },
    /// A reference to a part measured that is no component of the document. What refers to it
    /// is read without it.
    Component {
        /// The result set's number.
        set: u32,
        /// The measurement's number; `None` for the set's own list.
        measurement: Option<u32>,
        /// What it refers to; `None` where that is no reference.
        named: Option<Reference>,
    },
    /// A time that is no `xs:dateTime` this crate takes: it has years of four digits and hours
    /// below 24. What it is the time of is read without it.
    Time {
        /// The result set's number.
        set: u32,
        /// The measurement's number; `None` for the set's own start.
        measurement: Option<u32>,
        /// The document's text.
        text: String,
    },
    /// A measured characteristic.
    Measurement {
        /// The result set's number.
        set: u32,
        /// The measurement's number, if it has one.
        id: Option<u32>,
        /// Why.
        why: Unreadable,
    },
}

/// Why a measured characteristic is not read.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unreadable {
    /// Its value is no length or angle; the kind.
    Kind(String),
    /// Its unit, or the primary one where it names none, is not stated, or the document does
    /// not say what it is: a name that is no usual one without a conversion, a conversion to
    /// another unit than the name says, a length's name on an angle's unit or the reverse, or
    /// two of one name.
    Unit,
    /// A value that is no finite number, one that is not 0 and too small or too large for a
    /// double, or an uncertainty below 0.
    Number,
    /// It does not have this, which the schema requires.
    Missing(&'static str),
    /// It, its item or its nominal has two of these, and the document does not say which holds.
    Repeated(&'static str),
    /// A verdict that is none of the schema's; the document's text.
    Status(String),
    /// Its characteristic item, or the nominal of that, is no element of the document of that
    /// name; what is referred to, `None` where that is no number or in a document that is not
    /// listed.
    Dangling(Characteristic, Option<Reference>),
    /// Its characteristic item, or the nominal of that, is of another kind; that one.
    OtherKind(Characteristic, String),
    /// The document's references ask for more than [`MAX_WORK`](super::MAX_WORK) steps.
    Limit,
}

/// The characteristics whose measured value is an angle.
const ANGLES: [&str; 5] = [
    "Angle",
    "AngleBetween",
    "AngleFrom",
    "AngularCoordinate",
    "UserDefinedAngular",
];

/// The characteristics whose measured value is a length. The schema types the values of
/// `ConicalTaper` and `FlatTaper` so too, but a taper is a ratio: they are not read.
const LENGTHS: [&str; 38] = [
    "Angularity",
    "Chord",
    "CircularRunout",
    "Circularity",
    "Coaxiality",
    "Concentricity",
    "Conicity",
    "CurveLength",
    "Cylindricity",
    "Depth",
    "Diameter",
    "DistanceBetween",
    "DistanceFrom",
    "Ellipticity",
    "Flatness",
    "Height",
    "Length",
    "LineProfile",
    "LinearCoordinate",
    "OtherForm",
    "Parallelism",
    "Perpendicularity",
    "PointProfile",
    "Position",
    "Radius",
    "SphericalDiameter",
    "SphericalRadius",
    "Sphericity",
    "Square",
    "Straightness",
    "SurfaceProfile",
    "SurfaceProfileNonUniform",
    "Symmetry",
    "Thickness",
    "Toroidicity",
    "TotalRunout",
    "UserDefinedLinear",
    "Width",
];

/// Elements that are not read and may be large: their names are, and what is in them is passed over.
const PASSED_OVER: &[&str] = &[
    "ActualTransforms",
    "Attributes",
    "CharacteristicGroupStatuses",
    "CoordinateSystemActualTransformAssociations",
    "ExternalFileReferences",
    "MeasuredFeatures",
    "MeasuredPointSets",
    "PointDeviations",
    "CorrectiveActionPlans",
    "ResultsQPIds",
    "ResultsFiles",
    "AverageFeatures",
    "CharacteristicsStats",
    "StudyIssues",
];

/// What is read of a measured characteristic.
const MEASUREMENT: [&str; 9] = [
    "Status",
    "CharacteristicItemId",
    "TimeStamp",
    "ActualComponentId",
    "MeasurementDeviceIds",
    "ManufacturingProcessId",
    "Value",
    "MaxValue",
    "MinValue",
];

/// The results in a QIF document.
///
/// A document without results has no sets. A measurement that cannot be read is named in
/// [`Results::skipped`] and the rest is read.
///
/// # Errors
///
/// [`ReadError`] for bytes that are no QIF 3 document, one beyond a limit, or one whose
/// numbers, identifiers, units or structure are wrong, so that no reference in it could be
/// trusted. A wrong or repeated number in the tables of devices and processes is no such
/// error: it is told of the links that ask for it, in [`Skipped::Resource`]. Nor is a wrong
/// number or a repeated element of the statistics: such a study is named, or its link says so.
/// What is wrong with the XML in either, text beside elements there and a limit are.
pub fn results(bytes: &[u8], options: &ReadOptions) -> Result<Results, ReadError> {
    let text = super::xml::decode(bytes, options.limits.bytes)?;
    let blank = char::is_whitespace;
    let tree = Tree::read_exact(&text, &options.limits, blank, resources::is_exact, keep)?;
    let numbers = resources::Numbers::count(&tree, options.limits.nodes)?;
    read(&tree, numbers, options).map_err(|w| tree.place(w))
}

fn keep(parent: &str, name: &str) -> bool {
    match parent {
        "QIFDocument" => matches!(
            name,
            "QPId"
                | "ExternalQIFReferences"
                | "FileUnits"
                | "Characteristics"
                | "MeasurementResources"
                | "ManufacturingProcessTraceabilities"
                | "Results"
                | "Statistics"
        ),
        "ExternalQIFDocument" => name == "QPId",
        "MeasurementResources" => name == "MeasurementDevices",
        "ManufacturingProcessTraceability" => false,
        device if resources::is_device(device) => history::device_field(name),
        "Calibrations" => name == "Calibration",
        "Calibration" => matches!(
            name,
            "CalibrationMaster" | "CalibrationDate" | "ExpirationDate"
        ),
        "CalibrationMaster" => matches!(name, "SerialNumber" | "Description"),
        "Characteristics" => matches!(name, "CharacteristicNominals" | "CharacteristicItems"),
        "SimpleStudyResults" | "SimpleStudyPlan" => true,
        _ if parent.ends_with("StudyPlan") => false,
        _ if parent.ends_with("StudyResults") || parent.ends_with("StatsSummaries") => false,
        _ => !PASSED_OVER.contains(&parent),
    }
}

fn read(
    tree: &Tree<'_>,
    numbers: resources::Numbers,
    options: &ReadOptions,
) -> Result<Results, Wrong> {
    let root = tree.root();
    let mut out = Results {
        document: root
            .only("QPId")?
            .ok_or_else(|| root.wrong(Malformed::Missing("QPId")))?
            .uuid()?,
        external_documents: BTreeMap::new(),
        sets: Vec::new(),
        study_plans: Vec::new(),
        studies: Vec::new(),
        components: Vec::new(),
        devices: BTreeMap::new(),
        skipped: Vec::new(),
    };
    let mut reader = Reader {
        units: Units::read(root, options.assume_units)?,
        by_id: tree.by_id_but(&resources::SECTIONS)?,
        resources: resources::Tables::read(root, numbers, options.limits.work, &mut out.devices),
        others: others(root)?,
        components: BTreeSet::new(),
        work: Work::new(options.limits.work),
    };
    let mut unread = Unread::default();
    reader.studies(root, &mut unread, &mut out);
    if let Some(results) = root.only("Results")? {
        for c in results.children() {
            if !matches!(c.name(), "MeasurementResultsSet" | "ActualComponentSets") {
                unread.add(None, c.name(), None);
            }
        }
        out.components = reader.components(results, &mut unread, &mut out.skipped)?;
        for s in results
            .only("MeasurementResultsSet")?
            .into_iter()
            .flat_map(At::children)
        {
            if s.name() == "MeasurementResults" {
                out.sets.push(reader.set(s, &mut out.skipped)?);
            } else {
                unread.add(Some("MeasurementResultsSet"), s.name(), None);
            }
        }
    }
    unread.name(None, &mut out.skipped);
    // A study accepts only XML white space round a document number. A measurement
    // may have used a looser spelling, so narrow the table only after reading the sets.
    out.external_documents = reader.others;
    if out.external_documents.len() != reader.resources.listed.len() {
        out.external_documents
            .retain(|number, _| reader.resources.listed.contains(number));
    }
    Ok(out)
}

/// What is not read, by its name and whether single things have it, with their numbers.
#[derive(Default)]
struct Unread(BTreeMap<(bool, String), Vec<u32>>);

impl Unread {
    /// Notes `name`, in the element `within`, which the measurement or part `of` has.
    fn add(&mut self, within: Option<&str>, name: &str, of: Option<u32>) {
        let name = within.map_or_else(|| name.to_owned(), |w| format!("{w}/{name}"));
        let all = self.0.entry((of.is_some(), name)).or_default();
        // One that has it twice is named once.
        all.extend(of.filter(|id| all.last() != Some(id)));
    }

    fn name(self, set: Option<u32>, skipped: &mut Vec<Skipped>) {
        let part = |((_, name), of)| Skipped::Part { set, name, of };
        skipped.extend(self.0.into_iter().map(part));
    }
}

/// The time `at` holds, as the document writes it; one that is none is named.
fn time(
    at: Option<At<'_, '_>>,
    set: u32,
    measurement: Option<u32>,
    skipped: &mut Vec<Skipped>,
) -> Option<String> {
    let text = at?.text().to_owned();
    if is_date_time(&text) {
        return Some(text);
    }
    skipped.push(Skipped::Time {
        set,
        measurement,
        text,
    });
    None
}

/// A `QPIdFullReferenceType` carries one item and zero or more documents. Losing the
/// only document would turn a scoped reference into an unscoped one.
fn plan_instance(at: At<'_, '_>, unread: &mut Unread) -> Option<PlanReference> {
    let mut item = None;
    let mut documents = Vec::new();
    let mut invalid = false;
    for c in at.children() {
        match c.name() {
            // No later ID can repair the reference, but keep naming unsupported children.
            "ItemQPId" | "DocumentQPId" if invalid => {}
            "ItemQPId" => match c.uuid() {
                Ok(id) if item.is_none() => item = Some(id),
                _ => invalid = true,
            },
            "DocumentQPId" => match c.uuid() {
                Ok(id) => documents.push(id),
                Err(_) => invalid = true,
            },
            name => unread.add(
                Some("InspectionTraceability/ReferencedQIFPlanInstance"),
                name,
                None,
            ),
        }
    }
    if invalid {
        return None;
    }
    Some(PlanReference::Instance {
        item: item?,
        documents,
    })
}

/// The one plan `trace` names. The two plan elements are alternatives, each at most once: more
/// than one, or one that can't be read, is named, without choosing by order.
fn plan(trace: At<'_, '_>, unread: &mut Unread) -> Option<PlanReference> {
    let mut named = trace
        .children()
        .filter(|c| matches!(c.name(), "ReferencedQIFPlan" | "ReferencedQIFPlanInstance"));
    let first = named.next()?;
    let reference = if named.next().is_some() {
        None
    } else if first.name() == "ReferencedQIFPlanInstance" {
        plan_instance(first, unread)
    } else {
        // The schema fixes the value to ThisFile even for an empty element.
        let token = first.text().trim_matches([' ', '\t', '\r', '\n']);
        let local = first.text().is_empty() || token == "ThisFile";
        (local && !first.has_children() && first.given("xId").is_none())
            .then_some(PlanReference::ThisFile)
    };
    if reference.is_none() {
        for name in ["ReferencedQIFPlan", "ReferencedQIFPlanInstance"] {
            if trace.child(name).is_some() {
                unread.add(Some(trace.name()), name, None);
            }
        }
    }
    reference
}

/// The report number `trace` has; two, or one that is no text, are named.
fn report_number(trace: At<'_, '_>, unread: &mut Unread) -> Option<String> {
    let first = trace.child("ReportNumber")?;
    let one = trace.only("ReportNumber").is_ok() && !first.has_children();
    if !one {
        unread.add(Some(trace.name()), first.name(), None);
    }
    one.then(|| first.text().to_owned())
}

/// The verdict on the set or part `of`; one that is none is named.
fn inspection(
    at: Option<At<'_, '_>>,
    of: u32,
    skipped: &mut Vec<Skipped>,
) -> Result<Option<Status>, Wrong> {
    let Some(at) = at else {
        return Ok(None);
    };
    let word = at.only("InspectionStatusEnum")?;
    let other = at.only("OtherInspectionStatus")?;
    let status = match (word, other) {
        (None, Some(o)) => Ok(Status::Other(o.text().to_owned())),
        (Some(w), None) => match w.text() {
            "PASS" => Ok(Status::Pass),
            "FAIL" => Ok(Status::Fail),
            "REWORK" => Ok(Status::Rework),
            "SYSERROR" => Ok(Status::SystemError),
            "UNKNOWN" => Ok(Status::Unknown),
            "NOT_CALCULATED" => Ok(Status::NotCalculated),
            "NOT_MEASURED" => Ok(Status::NotMeasured),
            "UNDEFINED" => Ok(Status::Undefined),
            text => Err(text),
        },
        _ => Err(""),
    };
    Ok(match status {
        Ok(status) => Some(status),
        Err(text) => {
            let text = text.to_owned();
            skipped.push(Skipped::Status { of, text });
            None
        }
    })
}

/// The verdict on a characteristic.
fn verdict(m: At<'_, '_>) -> Result<Status, Unreadable> {
    let at = required(m, "Status")?;
    let word = once(at, "CharacteristicStatusEnum")?;
    let other = once(at, "OtherCharacteristicStatus")?;
    Ok(match (word, other) {
        (None, Some(o)) => Status::Other(o.text().to_owned()),
        (Some(w), None) => match w.text() {
            "PASS" => Status::Pass,
            "FAIL" => Status::Fail,
            "REWORK" => Status::Rework,
            "SYSERROR" => Status::SystemError,
            "INDETERMINATE" => Status::Indeterminate,
            "NOT_ANALYZED" => Status::NotAnalyzed,
            "BASIC_OR_TED" => Status::Basic,
            "UNDEFINED" => Status::Undefined,
            text => return Err(Unreadable::Status(text.to_owned())),
        },
        (None, None) => return Err(Unreadable::Missing("Status")),
        (Some(_), Some(_)) => return Err(Unreadable::Repeated("Status")),
    })
}

/// The child `name` of `e`, of which it may have one.
fn once<'t, 'a>(e: At<'t, 'a>, name: &'static str) -> Result<Option<At<'t, 'a>>, Unreadable> {
    e.only(name).map_err(|_| Unreadable::Repeated(name))
}

/// The child `name` of `e`, of which it must have one.
fn required<'t, 'a>(e: At<'t, 'a>, name: &'static str) -> Result<At<'t, 'a>, Unreadable> {
    once(e, name)?.ok_or(Unreadable::Missing(name))
}

/// The identifiers of the documents this one refers to, by the numbers it gives them.
pub(super) fn others(root: At<'_, '_>) -> Result<BTreeMap<u32, Uuid>, Wrong> {
    let mut out = BTreeMap::new();
    for d in root
        .only("ExternalQIFReferences")?
        .into_iter()
        .flat_map(At::children)
    {
        let uuid = d
            .only("QPId")?
            .ok_or_else(|| d.wrong(Malformed::Missing("QPId")))?
            .uuid()?;
        if out.insert(d.id()?, uuid).is_some() {
            return Err(d.wrong(Malformed::RepeatedId));
        }
    }
    Ok(out)
}

struct Reader<'t, 'a> {
    units: Units,
    by_id: BTreeMap<u32, At<'t, 'a>>,
    resources: resources::Tables,
    others: BTreeMap<u32, Uuid>,
    /// The numbers of the parts measured.
    components: BTreeSet<u32>,
    work: Work,
}

/// What an item or a nominal calls itself.
#[derive(Default)]
struct Mark<'t> {
    designator: Option<&'t str>,
    uuid: Option<Uuid>,
}

impl<'t, 'a> Reader<'t, 'a> {
    /// The result set `s`.
    fn set(&mut self, s: At<'t, 'a>, skipped: &mut Vec<Skipped>) -> Result<ResultSet, Wrong> {
        let set = s.id()?;
        let mut unread = Unread::default();
        let mut started = None;
        let mut reference = None;
        let mut report = None;
        // What the measurements lack, named after what the set does.
        let mut lost = Vec::new();
        let mut measurements = Vec::new();
        for part in s.children() {
            match part.name() {
                "InspectionTraceability" => {
                    s.only("InspectionTraceability")?;
                    started = part.only("InspectionStart")?;
                    reference = plan(part, &mut unread);
                    report = report_number(part, &mut unread);
                    for c in part.children() {
                        if !matches!(
                            c.name(),
                            "InspectionStart"
                                | "ReportNumber"
                                | "ReferencedQIFPlan"
                                | "ReferencedQIFPlanInstance"
                        ) {
                            unread.add(Some(part.name()), c.name(), None);
                        }
                    }
                }
                "MeasuredCharacteristics" => {
                    s.only("MeasuredCharacteristics")?;
                    part.only("CharacteristicMeasurements")?;
                    for c in part.children() {
                        if c.name() != "CharacteristicMeasurements" {
                            unread.add(Some(part.name()), c.name(), None);
                            continue;
                        }
                        for m in c.children() {
                            match self.measurement(m, set, &mut unread, &mut lost) {
                                Ok(read) => measurements.push(read),
                                Err(why) => lost.push(Skipped::Measurement {
                                    set,
                                    id: m.number(),
                                    why,
                                }),
                            }
                        }
                    }
                }
                "ThisResultsInstanceQPId" | "InspectionStatus" | "ActualComponentIds" => {}
                name => unread.add(None, name, None),
            }
        }
        unread.name(Some(set), skipped);
        skipped.append(&mut lost);
        let mut components = Vec::new();
        for c in s
            .only("ActualComponentIds")?
            .into_iter()
            .flat_map(At::children)
        {
            match self.component(c) {
                Ok(c) => components.push(c),
                Err(named) => skipped.push(Skipped::Component {
                    set,
                    measurement: None,
                    named,
                }),
            }
        }
        Ok(ResultSet {
            id: set,
            uuid: s
                .only("ThisResultsInstanceQPId")?
                .map(At::uuid)
                .transpose()?,
            status: inspection(s.only("InspectionStatus")?, set, skipped)?,
            components,
            started: time(started, set, None, skipped),
            plan: reference,
            report_number: report,
            measurements,
        })
    }

    /// The measured characteristic `m` of the set `set`. What it is read without goes to
    /// `unread` and `lost`, only if it is read.
    fn measurement(
        &mut self,
        m: At<'t, 'a>,
        set: u32,
        unread: &mut Unread,
        lost: &mut Vec<Skipped>,
    ) -> Result<Measurement, Unreadable> {
        // perf: once the work is spent, no other measurement asks for any.
        self.work.spend(0).ok_or(Unreadable::Limit)?;
        let id = m.number().ok_or(Unreadable::Missing("id"))?;
        let name = m.name();
        let kind = name.strip_suffix("CharacteristicMeasurement");
        let (kind, quantity) = match kind {
            Some(k) if ANGLES.contains(&k) => (k, Quantity::Angle),
            Some(k) if LENGTHS.contains(&k) => (k, Quantity::Length),
            k => return Err(Unreadable::Kind(k.unwrap_or(name).to_owned())),
        };
        let status = verdict(m)?;
        let value = |name| self.value(m, name, quantity);
        let (own, max, min) = (value("Value")?, value("MaxValue")?, value("MinValue")?);
        let uncertainty = own
            .and_then(|(_, factor, v)| Some((v.given("combinedUncertainty")?, factor)))
            .map(|(u, factor)| {
                scaled(u, factor)
                    .filter(|u| *u >= 0.0)
                    .ok_or(Unreadable::Number)
            })
            .transpose()?;
        let at = required(m, "CharacteristicItemId")?;
        let part = once(m, "ActualComponentId")?;
        let taken = once(m, "TimeStamp")?;
        let requirement = self.requirement(at, kind, set, id, lost)?;
        let used_devices = self.devices(m, ResourceRole::UsedDevice, set, id, lost);
        let manufacturing_process = self.process(m, set, id, lost);
        let component = part.and_then(|c| {
            self.component(c)
                .map_err(|named| {
                    lost.push(Skipped::Component {
                        set,
                        measurement: Some(id),
                        named,
                    });
                })
                .ok()
        });
        for c in m.children() {
            if !MEASUREMENT.contains(&c.name()) {
                unread.add(None, c.name(), Some(id));
            }
        }
        for (v, of_value) in [(own, true), (max, false), (min, false)] {
            let Some((.., v)) = v else { continue };
            for a in ["combinedUncertainty", "meanError"] {
                if v.given(a).is_some() && !(of_value && a == "combinedUncertainty") {
                    unread.add(Some(v.name()), a, Some(id));
                }
            }
        }
        Ok(Measurement {
            id,
            kind: kind.to_owned(),
            quantity,
            status,
            value: own.map(|v| v.0),
            max: max.map(|v| v.0),
            min: min.map(|v| v.0),
            uncertainty,
            component,
            time: time(taken, set, Some(id), lost),
            used_devices,
            manufacturing_process,
            requirement,
        })
    }

    /// The value `name` of `m`, the factor of its unit and its element.
    fn value(
        &self,
        m: At<'t, 'a>,
        name: &'static str,
        quantity: Quantity,
    ) -> Result<Option<(f64, Factor, At<'t, 'a>)>, Unreadable> {
        let Some(v) = once(m, name)? else {
            return Ok(None);
        };
        let (own, other) = match quantity {
            Quantity::Length => ("linearUnit", "angularUnit"),
            Quantity::Angle => ("angularUnit", "linearUnit"),
        };
        if v.given(other).is_some() {
            return Err(Unreadable::Unit);
        }
        let factor = self
            .units
            .pmi(quantity, v.given(own))
            .ok_or(Unreadable::Unit)?;
        let x = scaled(v.text(), factor).ok_or(Unreadable::Number)?;
        Ok(Some((x, factor, v)))
    }

    /// The requirement that the measurement `measurement` of the set `set`, one of `kind`,
    /// answers with the reference `r`. What it is read without goes to `lost`, only if it is read.
    fn requirement(
        &mut self,
        r: At<'t, 'a>,
        kind: &str,
        set: u32,
        measurement: u32,
        lost: &mut Vec<Skipped>,
    ) -> Result<Requirement, Unreadable> {
        use Characteristic::{Item, Nominal};
        let named = self.reference(r).ok_or(Unreadable::Dangling(Item, None))?;
        let mut out = Requirement {
            item: named.clone(),
            permitted_devices: None,
            nominal: None,
            nominal_path: None,
            designator: None,
            nominal_designator: None,
            uuid: None,
            item_uuid: None,
        };
        if named.document.is_some() {
            return Ok(out);
        }
        let mut wrong = Vec::new();
        let item = self.element(named, Item, kind)?;
        let of_item = self.mark(item, Item, &mut wrong)?;
        let r = required(item, "CharacteristicNominalId")?;
        let named = self
            .reference(r)
            .ok_or(Unreadable::Dangling(Nominal, None))?;
        let mut of_nominal = Mark::default();
        if named.document.is_none() {
            let nominal = self.element(named.clone(), Nominal, kind)?;
            of_nominal = self.mark(nominal, Nominal, &mut wrong)?;
        }
        out.permitted_devices =
            self.devices(item, ResourceRole::PermittedDevice, set, measurement, lost);
        for (of, text) in wrong {
            lost.push(Skipped::Uuid {
                set,
                measurement,
                of,
                text,
            });
        }
        // QIFReferenceFullType gives the path its own pair of numbers, even for an
        // external nominal. A lone asmPathXId cannot identify its document.
        let path = r.given("asmPathId");
        let external = r.given("asmPathXId");
        if path.is_some() || external.is_some() {
            out.nominal_path = path.and_then(|p| self.resolve(p, external));
            if out.nominal_path.is_none() {
                lost.push(Skipped::NominalPath { set, measurement });
            }
        }
        out.nominal = Some(named);
        out.designator = of_item
            .designator
            .or(of_nominal.designator)
            .map(str::to_owned);
        out.nominal_designator = of_nominal
            .designator
            .filter(|d| Some(*d) != out.designator.as_deref())
            .map(str::to_owned);
        out.uuid = of_nominal.uuid.or_else(|| of_item.uuid.clone());
        out.item_uuid = of_item.uuid.filter(|u| Some(u) != out.uuid.as_ref());
        Ok(out)
    }

    /// What `e` calls itself. An identifier that is none goes to `wrong`.
    fn mark(
        &mut self,
        e: At<'t, 'a>,
        of: Characteristic,
        wrong: &mut Vec<(Characteristic, String)>,
    ) -> Result<Mark<'t>, Unreadable> {
        let Some(at) = once(e, "CharacteristicDesignator")? else {
            return Ok(Mark::default());
        };
        let designator = once(at, "Designator")?.map(At::text);
        let uuid = once(at, "UUID")?.map(At::text);
        // Many measurements may answer one requirement: each copy of its text counts.
        let copied = [designator, uuid].into_iter().flatten().map(str::len).sum();
        self.work.spend(copied).ok_or(Unreadable::Limit)?;
        let uuid = uuid.and_then(|u| {
            Uuid::new(u)
                .map_err(|_| wrong.push((of, u.to_owned())))
                .ok()
        });
        Ok(Mark { designator, uuid })
    }

    /// The parts measured, by the document.
    fn components(
        &mut self,
        results: At<'t, 'a>,
        unread: &mut Unread,
        skipped: &mut Vec<Skipped>,
    ) -> Result<Vec<Component>, Wrong> {
        let mut out = Vec::new();
        for c in results
            .only("ActualComponentSets")?
            .into_iter()
            .flat_map(At::children)
            .flat_map(At::children)
        {
            if c.name() != "ActualComponent" {
                unread.add(Some("ActualComponentSet"), c.name(), None);
                continue;
            }
            let id = c.id()?;
            let mut path = None;
            if let Some(p) = c.only("AsmPathId")? {
                path = self.reference(p);
                if path.is_none() {
                    skipped.push(Skipped::Path { component: id });
                }
            }
            for part in c.children() {
                if !matches!(part.name(), "SerialNumber" | "Status" | "AsmPathId") {
                    unread.add(None, part.name(), Some(id));
                }
            }
            self.components.insert(id);
            out.push(Component {
                id,
                serial: c.only("SerialNumber")?.map(|s| s.text().to_owned()),
                status: inspection(c.only("Status")?, id, skipped)?,
                path,
            });
        }
        Ok(out)
    }

    /// The number of the part measured that `r` refers to, or else what it refers to.
    fn component(&self, r: At<'t, 'a>) -> Result<u32, Option<Reference>> {
        let named = self.reference(r);
        match &named {
            Some(n) if n.document.is_none() && self.components.contains(&n.id) => Ok(n.id),
            _ => Err(named),
        }
    }

    /// The item or nominal `named` of this document, which is one of `kind`.
    fn element(
        &mut self,
        named: Reference,
        of: Characteristic,
        kind: &str,
    ) -> Result<At<'t, 'a>, Unreadable> {
        let suffix = match of {
            Characteristic::Item => "CharacteristicItem",
            Characteristic::Nominal => "CharacteristicNominal",
        };
        let e = self.by_id.get(&named.id).copied();
        let Some((e, own)) = e.and_then(|e| Some((e, e.name().strip_suffix(suffix)?))) else {
            return Err(Unreadable::Dangling(of, Some(named)));
        };
        self.work.visit(e).ok_or(Unreadable::Limit)?;
        if own == kind {
            Ok(e)
        } else {
            Err(Unreadable::OtherKind(of, own.to_owned()))
        }
    }

    /// What `r` refers to: the number it holds, or with an `xId` that number in the external
    /// document it holds the number of (`QIFReferenceType`).
    fn reference(&self, r: At<'t, 'a>) -> Option<Reference> {
        self.resolve(r.text(), r.given("xId"))
    }

    /// A local number alone names the element. With a second number it names its document.
    fn resolve(&self, local: &str, external: Option<&str>) -> Option<Reference> {
        let own = id(local)?;
        match external {
            None => Some(Reference {
                document: None,
                id: own,
            }),
            Some(x) => {
                let id = id(x)?;
                Some(Reference {
                    document: Some(self.others.get(&own)?.clone()),
                    id,
                })
            }
        }
    }
}
