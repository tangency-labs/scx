// Written for solidcorex. Apache-2.0.
//! Measured results, each with the requirement it answers.
//!
//! A measurement names a characteristic item, the item its characteristic nominal, and the
//! nominal holds the requirement's designator and persistent identifier. Item and nominal may be
//! in another document: a reference then has that document's `QPId` and the element's number in
//! it, which is what [`Written::requirements`](crate::Written::requirements) gives for a
//! document this crate wrote.
//!
//! Read are the characteristics whose value is a length or an angle. Everything else a result set
//! holds is named in [`Results::skipped`]: measured features, measured point sets (their numbers
//! may be binary), and characteristics of other quantities.

use std::collections::{BTreeMap, BTreeSet};

use super::error::{Malformed, ReadError};
use super::tree::{At, Tree, Work, Wrong, id, number};
use super::units::Units;
use crate::time::is_date_time;
use crate::uuid::Uuid;

pub use super::units::Quantity;

/// A part that was measured (`ActualComponent`).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Component {
    /// Its number, which result sets and measurements refer to it by.
    pub id: u32,
    /// Its serial number.
    pub serial: Option<String>,
    /// Where in the assembly it belongs (`AsmPathId`).
    pub path: Option<Reference>,
}

/// The results of a document.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Results {
    /// The document's identifier (`QPId`).
    pub document: Uuid,
    /// Its result sets (`MeasurementResults`), such as one for each part measured.
    pub sets: Vec<ResultSet>,
    /// The parts measured, those the document names.
    pub components: Vec<Component>,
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
    /// The numbers of the parts it is about ([`Results::components`]).
    pub components: Vec<u32>,
    /// When the inspection started (`InspectionStart`), the document's own `xs:dateTime`. One
    /// without a zone at its end says no zone.
    pub started: Option<String>,
    /// The measured characteristics, in the document's order.
    pub measurements: Vec<Measurement>,
}

/// A measured characteristic.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Measurement {
    /// Its number.
    pub id: u32,
    /// Its kind as the schema names it: `Diameter`, `Position`, `Flatness`.
    pub kind: String,
    /// What it measures; every number of it is in mm or radians.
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
    /// What it answers.
    pub requirement: Requirement,
}

/// The verdict on a characteristic (`CharacteristicStatusEnumType`).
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
    /// The document's own word.
    Other(String),
}

/// The requirement a measurement answers, as far as the document says.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Requirement {
    /// The characteristic item measured.
    pub item: Reference,
    /// The characteristic nominal it stands for; `None` where the item is in another document.
    pub nominal: Option<Reference>,
    /// Its designator: the item's, or else the nominal's.
    pub designator: Option<String>,
    /// Its persistent identifier: the nominal's, or else the item's.
    pub uuid: Option<Uuid>,
}

/// An element by its number and the document it is in.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Reference {
    /// The other document's identifier, `None` for the document read.
    pub document: Option<Uuid>,
    /// The element's number in its document.
    pub id: u32,
}

/// Something of the results that is not read.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Skipped {
    /// A part of a result set, by its element's name (`MeasuredFeatures`).
    Part {
        /// The result set's number.
        set: u32,
        /// The element.
        name: String,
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
    /// Its unit, or the primary one where it names none, is not stated.
    Unit,
    /// A value that is no finite number.
    Number,
    /// It has no number of its own, or no verdict.
    Incomplete,
    /// It names no characteristic item, or one that is not there.
    Item,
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

/// The parts of a result set that are not read.
const PASSED_OVER: [&str; 2] = ["MeasuredFeatures", "MeasuredPointSets"];

/// The results in a QIF document.
///
/// `assume_units` are for the values of a document that states no primary unit, which the
/// schemas allow without saying what then holds: with `None` such a value is
/// [`Unreadable::Unit`]. The document's own units always win.
///
/// A document without results has no sets. A measurement that cannot be read is named in
/// [`Results::skipped`] and the rest is read.
///
/// # Errors
///
/// [`ReadError`] for bytes that are no QIF 3 document, one beyond a limit, or one whose
/// numbers, identifiers or units are wrong, so that no reference in it could be trusted.
pub fn results(
    bytes: &[u8],
    assume_units: Option<scx_p21::units::Units>,
) -> Result<Results, ReadError> {
    let text = super::xml::decode(bytes)?;
    // By the result set's place among them.
    let mut parts: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    let mut set = 0;
    let tree = Tree::read(&text, |parent, name| match parent {
        "QIFDocument" => matches!(
            name,
            "QPId" | "ExternalQIFReferences" | "FileUnits" | "Characteristics" | "Results"
        ),
        "Characteristics" => matches!(name, "CharacteristicNominals" | "CharacteristicItems"),
        "MeasurementResultsSet" => {
            set += 1;
            true
        }
        "MeasurementResults" if PASSED_OVER.contains(&name) => {
            parts.entry(set).or_default().push(name.to_owned());
            false
        }
        "InspectionTraceability" => name == "InspectionStart",
        "ActualComponent" => matches!(name, "SerialNumber" | "AsmPathId"),
        _ => true,
    })?;
    read(&tree, parts, assume_units).map_err(|w| tree.place(w))
}

/// The results in `tree`; `parts` are what it does not have of the result sets, by their places.
fn read(
    tree: &Tree<'_>,
    mut parts: BTreeMap<usize, Vec<String>>,
    assume_units: Option<scx_p21::units::Units>,
) -> Result<Results, Wrong> {
    let root = tree.root();
    let mut out = Results {
        document: root
            .child("QPId")
            .ok_or_else(|| root.wrong(Malformed::Missing("QPId")))?
            .uuid()?,
        sets: Vec::new(),
        components: Vec::new(),
        skipped: Vec::new(),
    };
    let mut reader = Reader {
        units: Units::read(root, assume_units)?,
        by_id: tree.by_id()?,
        others: others(root)?,
        components: BTreeSet::new(),
        work: Work::default(),
    };
    out.components = reader.components(root)?;
    let sets = root
        .find(&["Results", "MeasurementResultsSet"])
        .into_iter()
        .flat_map(At::children)
        .enumerate();
    for (k, s) in sets {
        let set = s.id()?;
        let names = parts.remove(&(k + 1)).unwrap_or_default();
        out.skipped
            .extend(names.into_iter().map(|name| Skipped::Part { set, name }));
        let mut measurements = Vec::new();
        for m in s
            .find(&["MeasuredCharacteristics", "CharacteristicMeasurements"])
            .into_iter()
            .flat_map(At::children)
        {
            match reader.measurement(m) {
                Ok(mut read) => {
                    let id = Some(read.id);
                    if let Some(c) = m.child("ActualComponentId") {
                        match reader.component(c) {
                            Ok(c) => read.component = Some(c),
                            Err(named) => out.skipped.push(Skipped::Component {
                                set,
                                measurement: id,
                                named,
                            }),
                        }
                    }
                    read.time = time(m.child("TimeStamp"), set, id, &mut out.skipped);
                    measurements.push(read);
                }
                Err(why) => out.skipped.push(Skipped::Measurement {
                    set,
                    id: m.number(),
                    why,
                }),
            }
        }
        let mut components = Vec::new();
        for c in s
            .child("ActualComponentIds")
            .into_iter()
            .flat_map(At::children)
        {
            match reader.component(c) {
                Ok(c) => components.push(c),
                Err(named) => out.skipped.push(Skipped::Component {
                    set,
                    measurement: None,
                    named,
                }),
            }
        }
        let started = s.find(&["InspectionTraceability", "InspectionStart"]);
        let started = time(started, set, None, &mut out.skipped);
        out.sets.push(ResultSet {
            id: set,
            uuid: s
                .child("ThisResultsInstanceQPId")
                .map(At::uuid)
                .transpose()?,
            components,
            started,
            measurements,
        });
    }
    Ok(out)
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

/// The identifiers of the documents this one refers to, by the numbers it gives them.
fn others(root: At<'_, '_>) -> Result<BTreeMap<u32, Uuid>, Wrong> {
    let mut out = BTreeMap::new();
    for d in root
        .child("ExternalQIFReferences")
        .into_iter()
        .flat_map(At::children)
    {
        let uuid = d
            .child("QPId")
            .ok_or_else(|| d.wrong(Malformed::Missing("QPId")))?
            .uuid()?;
        out.insert(d.id()?, uuid);
    }
    Ok(out)
}

struct Reader<'t, 'a> {
    units: Units,
    by_id: BTreeMap<u32, At<'t, 'a>>,
    others: BTreeMap<u32, Uuid>,
    /// The numbers of the parts measured.
    components: BTreeSet<u32>,
    work: Work,
}

impl<'t, 'a> Reader<'t, 'a> {
    fn measurement(&mut self, m: At<'t, 'a>) -> Result<Measurement, Unreadable> {
        // perf: once the work is spent, no other measurement asks for any.
        self.work.spend(0).ok_or(Unreadable::Limit)?;
        let id = m.number().ok_or(Unreadable::Incomplete)?;
        let name = m.name();
        let kind = name.strip_suffix("CharacteristicMeasurement");
        let (kind, quantity) = match kind {
            Some(k) if ANGLES.contains(&k) => (k, Quantity::Angle),
            Some(k) if LENGTHS.contains(&k) => (k, Quantity::Length),
            k => return Err(Unreadable::Kind(k.unwrap_or(name).to_owned())),
        };
        let status = m
            .child("Status")
            .and_then(status)
            .ok_or(Unreadable::Incomplete)?;
        let value = |name: &str| -> Result<Option<(f64, f64, At<'t, 'a>)>, Unreadable> {
            let Some(v) = m.child(name) else {
                return Ok(None);
            };
            let unit = match quantity {
                Quantity::Length => v.given("linearUnit"),
                Quantity::Angle => v.given("angularUnit"),
            };
            let factor = self.units.pmi(quantity, unit).ok_or(Unreadable::Unit)?;
            let x = scaled(v.text(), factor)?;
            Ok(Some((x, factor, v)))
        };
        let own = value("Value")?;
        let uncertainty = match own {
            Some((_, factor, v)) => v
                .given("combinedUncertainty")
                .map(|u| scaled(u, factor))
                .transpose()?,
            None => None,
        };
        let [value_of, max, min] = [
            own.map(|v| v.0),
            value("MaxValue")?.map(|v| v.0),
            value("MinValue")?.map(|v| v.0),
        ];
        let requirement = match self.requirement(m) {
            Some(r) => r,
            None if self.work.spend(0).is_none() => return Err(Unreadable::Limit),
            None => return Err(Unreadable::Item),
        };
        Ok(Measurement {
            id,
            kind: kind.to_owned(),
            quantity,
            status,
            value: value_of,
            max,
            min,
            uncertainty,
            component: None,
            time: None,
            requirement,
        })
    }

    fn requirement(&mut self, m: At<'t, 'a>) -> Option<Requirement> {
        let item = self.reference(m.child("CharacteristicItemId")?)?;
        let mut out = Requirement {
            item: item.clone(),
            nominal: None,
            designator: None,
            uuid: None,
        };
        if item.document.is_some() {
            return Some(out);
        }
        let item = self.element(item.id, "CharacteristicItem")?;
        let nominal = self.reference(item.child("CharacteristicNominalId")?)?;
        let stated = nominal
            .document
            .is_none()
            .then(|| self.element(nominal.id, "CharacteristicNominal"));
        // A nominal that should be here and is not leaves nothing to answer.
        let stated = match stated {
            Some(n) => Some(n?),
            None => None,
        };
        out.nominal = Some(nominal);
        let of = |e: Option<At<'t, 'a>>, name: &str| {
            e.and_then(|e| e.find(&["CharacteristicDesignator", name]))
        };
        let designator = of(Some(item), "Designator").or_else(|| of(stated, "Designator"));
        if let Some(d) = designator {
            // Many measurements may answer one requirement: each copy of its text counts.
            self.work.spend(d.text().len())?;
            out.designator = Some(d.text().to_owned());
        }
        out.uuid = of(stated, "UUID")
            .or_else(|| of(Some(item), "UUID"))
            .and_then(|u| Uuid::new(u.text()).ok());
        Some(out)
    }

    /// The parts measured, by the document.
    fn components(&mut self, root: At<'t, 'a>) -> Result<Vec<Component>, Wrong> {
        let mut out = Vec::new();
        for c in root
            .find(&["Results", "ActualComponentSets"])
            .into_iter()
            .flat_map(At::children)
            .flat_map(At::children)
            .filter(|c| c.name() == "ActualComponent")
        {
            let id = c.id()?;
            let path = c
                .child("AsmPathId")
                .map(|p| self.reference(p).ok_or_else(|| p.wrong(Malformed::Id)));
            self.components.insert(id);
            out.push(Component {
                id,
                serial: c.child("SerialNumber").map(|s| s.text().to_owned()),
                path: path.transpose()?,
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

    /// The element `id` of a kind whose name ends in `kind`.
    fn element(&mut self, id: u32, kind: &str) -> Option<At<'t, 'a>> {
        let e = self.by_id.get(&id).copied()?;
        self.work.visit(e)?;
        Some(e).filter(|e| e.name().ends_with(kind))
    }

    /// What `r` refers to: the number it holds, or with an `xId` that number in the external
    /// document it holds the number of (`QIFReferenceType`).
    fn reference(&self, r: At<'t, 'a>) -> Option<Reference> {
        let own = id(r.text())?;
        match r.given("xId") {
            None => Some(Reference {
                document: None,
                id: own,
            }),
            Some(x) => Some(Reference {
                document: Some(self.others.get(&own)?.clone()),
                id: id(x)?,
            }),
        }
    }
}

fn scaled(text: &str, factor: f64) -> Result<f64, Unreadable> {
    number(text)
        .map(|x| x * factor)
        .filter(|x| x.is_finite())
        .ok_or(Unreadable::Number)
}

fn status(s: At<'_, '_>) -> Option<Status> {
    if let Some(other) = s.child("OtherCharacteristicStatus") {
        return Some(Status::Other(other.text().to_owned()));
    }
    Some(match s.child("CharacteristicStatusEnum")?.text() {
        "PASS" => Status::Pass,
        "FAIL" => Status::Fail,
        "REWORK" => Status::Rework,
        "SYSERROR" => Status::SystemError,
        "INDETERMINATE" => Status::Indeterminate,
        "NOT_ANALYZED" => Status::NotAnalyzed,
        "BASIC_OR_TED" => Status::Basic,
        "UNDEFINED" => Status::Undefined,
        _ => return None,
    })
}
