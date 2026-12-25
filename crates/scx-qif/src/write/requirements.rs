// Written for solidcorex. Apache-2.0.
//! A part's PMI as QIF's datums, datum reference frames and characteristics.
//!
//! Each dimension and each geometric tolerance is one characteristic: a definition (what is
//! allowed) and a nominal (on which features, with the target value, the name and the
//! designator). The number of a requirement is its nominal's.
//!
//! - **A dimension without a tolerance** is written `NonTolerance` `MEASURED`: the schema asks
//!   for a tolerance or this. A basic one has `DimensionType` `BASIC_OR_TED`, a reference one
//!   `REFERENCE_OR_AUXILIARY`.
//! - **Deviations** are the upper and lower tolerance (`DefinedAsLimit` false), not limits.
//! - **A distance** is one-dimensional, along the normal of a plane at one of its ends or square
//!   to two parallel axes, and three-dimensional otherwise.
//! - **A line profile** needs the normal of its plane, which only a circle or arc says.
//! - **A composite tolerance** of up to four frames of one kind on the same items is one
//!   characteristic with composite segments (position, profiles; symmetry up to three).
//! - **Datums** in a frame have no material modifier `NONE`, or `MAXIMUM` or `LEAST`; several of
//!   equal weight are one `CompoundDatum`. Frames that say the same are one.
//! - **A datum target** has a feature zone of its shape and place.
//! - **The standard** is required (`FormalStandardId`); where the part names none, the document
//!   says `not stated`.
//!
//! What QIF has no element for is not written and named ([`Omission`]); what is wrong in itself
//! is an error ([`RequirementCause`]).

use std::collections::BTreeMap;

use scx_num::frame::Frame;
use scx_step::pmi::{
    Compartment, DatumRef, Dimension, Item, Limits, Location, Material, Measured, On, Pmi,
    Qualifier, Record, Size, Standard, Target, TargetKind, TargetShape, Tolerance, ToleranceKind,
    Zone,
};

use super::document::{PERSISTENT_ID, decimal, vector};
use super::element::El;
use super::feature::{Fault, Features, Form, direction, plane_of};
use super::geometry::{V3, along, point};
use super::model::{Ids, Model};
use super::{Mark, Omission, Requirements};
use crate::error::{QifError, RequirementCause};
use crate::uuid::Uuid;

type Made<T> = Result<T, Fault>;

/// The parts of the document the requirements are, `None` where there is nothing to say.
#[derive(Default)]
pub(super) struct Sections {
    pub standards: Option<El>,
    pub datums: Option<El>,
    pub targets: Option<El>,
    pub frames: Option<El>,
    pub features: Option<El>,
    pub zones: Option<El>,
    pub characteristics: Option<El>,
    /// The lists of the part that name them, in the schema's order.
    pub of_part: Vec<El>,
    pub numbers: Vec<(Record, u32)>,
    pub omitted: Vec<(Record, Omission)>,
}

/// A characteristic: its schema name, what its definition says, and what its nominal says
/// after the designator.
struct Characteristic {
    kind: &'static str,
    definition: Vec<El>,
    features: Option<El>,
    name: String,
    nominal: Vec<El>,
}

struct Work<'a, 'm> {
    ids: &'a mut Ids,
    features: Features<'m>,
    /// Each datum's letters, its definition's number and its features.
    datums: BTreeMap<String, DatumOut>,
    letters: Vec<String>,
    frames: Vec<(Vec<Compartment>, u32)>,
    zones: Vec<(u32, El)>,
    targets: Vec<(u32, El)>,
    definitions: Vec<El>,
    nominals: Vec<(u32, El)>,
}

struct DatumOut {
    id: u32,
    features: Vec<u32>,
    targets: Vec<u32>,
    uuid: Option<Uuid>,
}

/// `all` as the document's sections; its items are entities of `model`.
pub(super) fn sections(
    model: &Model,
    ids: &mut Ids,
    all: &Requirements,
) -> Result<Sections, QifError> {
    let mut out = Sections::default();
    let pmi = &all.pmi;
    let marks = marks(pmi, &all.marks)?;
    if pmi.is_empty() {
        return Ok(out);
    }
    let mut w = Work {
        ids,
        features: Features::new(model),
        datums: BTreeMap::new(),
        letters: Vec::new(),
        frames: Vec::new(),
        zones: Vec::new(),
        targets: Vec::new(),
        definitions: Vec::new(),
        nominals: Vec::new(),
    };
    let at = |record: Record| {
        move |f: Fault| match f {
            Fault::Record(cause) => QifError::Requirement { record, cause },
            Fault::Document(e) => e,
        }
    };
    let mark = |record: Record| marks.get(&place(record)).copied();
    // Datums first: the frames name them.
    for (k, d) in pmi.datums.iter().enumerate() {
        let r = Record::Datum(k);
        let uuid = mark(r).and_then(|m| m.uuid.clone());
        let id = w.datum(&d.letters, &d.items, uuid).map_err(at(r))?;
        out.numbers.push((r, id));
    }
    for (k, d) in pmi.dimensions.iter().enumerate() {
        if let (Some(letters), Measured::Size { items, .. }) = (&d.datum, &d.measured) {
            let r = Record::Dimension(k);
            w.datum(letters, items, None).map_err(at(r))?;
        }
    }
    for (k, t) in pmi.targets.iter().enumerate() {
        let r = Record::Target(k);
        match w.target(t, mark(r)).map_err(at(r))? {
            Ok(id) => out.numbers.push((r, id)),
            Err(why) => out.omitted.push((r, why)),
        }
    }
    for (k, d) in pmi.dimensions.iter().enumerate() {
        let r = Record::Dimension(k);
        match w.dimension(d).map_err(at(r))? {
            Ok(c) => {
                let id = w.characteristic(c, mark(r))?;
                out.numbers.push((r, id));
            }
            Err(why) => out.omitted.push((r, why)),
        }
    }
    for (k, t) in pmi.tolerances.iter().enumerate() {
        let r = Record::Tolerance(k);
        match w.tolerance(t).map_err(at(r))? {
            Ok(c) => {
                let id = w.characteristic(c, mark(r))?;
                out.numbers.push((r, id));
            }
            Err(why) => out.omitted.push((r, why)),
        }
    }
    w.finish(pmi.standard, &mut out)?;
    Ok(out)
}

/// A record's list and place in it.
const fn place(r: Record) -> (u8, usize) {
    match r {
        Record::Datum(k) => (0, k),
        Record::Dimension(k) => (1, k),
        Record::Tolerance(k) => (2, k),
        Record::Target(k) => (3, k),
    }
}

fn marks<'a>(
    pmi: &Pmi<On>,
    marks: &'a [Mark],
) -> Result<BTreeMap<(u8, usize), &'a Mark>, QifError> {
    let mut out = BTreeMap::new();
    for m in marks {
        let (list, k) = place(m.record);
        let count = match list {
            0 => pmi.datums.len(),
            1 => pmi.dimensions.len(),
            2 => pmi.tolerances.len(),
            _ => pmi.targets.len(),
        };
        let fail = |cause| QifError::Requirement {
            record: m.record,
            cause,
        };
        if k >= count {
            return Err(fail(RequirementCause::NoSuchRecord));
        }
        if out.insert((list, k), m).is_some() {
            return Err(fail(RequirementCause::MarkedTwice));
        }
    }
    Ok(out)
}

/// A length above 0.
fn size(x: f64) -> Made<f64> {
    if x > 0.0 && x.is_finite() {
        Ok(x)
    } else {
        Err(RequirementCause::Value { value: x }.into())
    }
}

/// The direction `v` as a unit vector.
fn unit(v: V3) -> Made<V3> {
    let most = v.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
    // The greatest over itself first, so that no square overflows or vanishes. `max` passes
    // over a NaN, which the length then has.
    let v = v.map(|x| x / most);
    let l = super::geometry::distance(v, [0.0; 3]);
    if most > 0.0 && l.is_finite() {
        Ok(v.map(|x| x / l))
    } else {
        Err(RequirementCause::Direction.into())
    }
}

/// `x`, a tolerance value: finite and not below 0. A zero one at a material condition gives the
/// whole of the bonus.
fn limit(x: f64) -> Made<f64> {
    if x >= 0.0 && x.is_finite() {
        Ok(x)
    } else {
        Err(RequirementCause::Value { value: x }.into())
    }
}

fn finite(x: f64) -> Made<f64> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(RequirementCause::Value { value: x }.into())
    }
}

/// Whether `letters` can be a `DatumLabel` (`xs:NMTOKEN`) that a reader gives back unchanged.
fn is_label(letters: &str) -> bool {
    !letters.is_empty()
        && letters
            .chars()
            .all(|c| c.is_alphanumeric() || matches!(c, '.' | '-' | '_' | ':'))
}

const fn material(m: Option<Material>) -> &'static str {
    match m {
        None => "NONE",
        Some(Material::Maximum) => "MAXIMUM",
        Some(Material::Least) => "LEAST",
    }
}

fn persistent(uuid: &Uuid) -> El {
    El::new("Attributes").with("n", "1").child(
        El::new("AttributeQPId")
            .with("name", PERSISTENT_ID)
            .child(El::leaf("Value", uuid.as_str())),
    )
}

/// `text` without white space a token does not keep.
fn token(text: &str) -> String {
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

impl Work<'_, '_> {
    /// The number of the datum `letters` on `items`. A dimension may state one that a record
    /// states too: then on the same feature.
    fn datum(&mut self, letters: &str, items: &[On], uuid: Option<Uuid>) -> Made<u32> {
        if !is_label(letters) {
            return Err(RequirementCause::Letters.into());
        }
        let features = self.features.each(self.ids, items)?;
        if let Some(d) = self.datums.get(letters) {
            return if d.features == features {
                Ok(d.id)
            } else {
                Err(RequirementCause::DatumTwice.into())
            };
        }
        let id = self.ids.next()?;
        self.letters.push(letters.to_owned());
        self.datums.insert(
            letters.to_owned(),
            DatumOut {
                id,
                features,
                targets: Vec::new(),
                uuid,
            },
        );
        Ok(id)
    }

    /// The number of the datum reference frame of `datums`, `None` for none.
    fn frame(&mut self, datums: &[Compartment]) -> Made<Option<El>> {
        if datums.is_empty() {
            return Ok(None);
        }
        if datums.len() > 3 {
            return Err(RequirementCause::TooManyDatums.into());
        }
        for d in datums.iter().flat_map(|c| &c.0) {
            if !self.datums.contains_key(&d.letters) {
                return Err(RequirementCause::UnknownDatum.into());
            }
        }
        if datums.iter().any(|c| c.0.is_empty()) {
            return Err(RequirementCause::UnknownDatum.into());
        }
        let known = self.frames.iter().find(|(f, _)| f == datums).map(|f| f.1);
        let id = if let Some(id) = known {
            id
        } else {
            let id = self.ids.next()?;
            self.frames.push((datums.to_vec(), id));
            id
        };
        Ok(Some(El::number("DatumReferenceFrameId", id)))
    }

    fn dimension(&mut self, d: &Dimension<On>) -> Made<Result<Characteristic, Omission>> {
        // Nothing is stated for a record before it is known to be written.
        let on_diameter = matches!(
            d.measured,
            Measured::Size {
                size: Size::Diameter,
                ..
            } | Measured::Pattern {
                size: Size::Diameter,
                ..
            }
        );
        if matches!(d.limits, Some(Limits::Fit { .. })) && !on_diameter {
            return Ok(Err(Omission::Fit));
        }
        let features = |ids: Vec<u32>| El::ids("FeatureNominalIds", &ids);
        let value = |name: &str, x: f64| match &d.measured {
            Measured::Angle { .. } => El::leaf(name, decimal(x)),
            _ => El::length(name, x),
        };
        let (kind, on, mut nominal) = match &d.measured {
            Measured::Size { size: s, items } => {
                size(d.value)?;
                let Some(kind) = size_kind(*s) else {
                    return Ok(Err(Omission::Size(*s)));
                };
                let one = self.features.one(self.ids, items)?;
                (kind, features(vec![one]), Vec::new())
            }
            Measured::Pattern {
                size: s,
                features: all,
            } => {
                size(d.value)?;
                let Some(kind) = size_kind(*s) else {
                    return Ok(Err(Omission::Size(*s)));
                };
                let mut ids = Vec::new();
                for items in all {
                    ids.push(self.features.one(self.ids, items)?);
                }
                if ids.is_empty() {
                    return Err(RequirementCause::NoItems.into());
                }
                (kind, features(ids), Vec::new())
            }
            Measured::Distance { location, from, to } => {
                finite(d.value)?;
                if *location != Location::Linear {
                    return Ok(Err(Omission::Location(*location)));
                }
                let pair = self.pair(from, to)?;
                let along = self.along(from, to)?;
                let mode = if along.is_some() {
                    "ONEDIMENSIONAL"
                } else {
                    "THREEDIMENSIONAL"
                };
                let rest = [
                    Some(pair),
                    along.map(|v| El::leaf("AnalysisVector", vector(v))),
                    Some(El::leaf("AnalysisMode", mode)),
                ];
                (
                    "DistanceBetween",
                    None,
                    rest.into_iter().flatten().collect(),
                )
            }
            Measured::Angle { from, to } => {
                finite(d.value)?;
                let pair = self.pair(from, to)?;
                let mode = El::leaf("AnalysisMode", "THREEDIMENSIONAL");
                ("AngleBetween", None, vec![pair, mode])
            }
        };
        let kinds = d.qualifier.map(|q| {
            El::leaf(
                "DimensionType",
                match q {
                    Qualifier::Theoretical => "BASIC_OR_TED",
                    Qualifier::Auxiliary => "REFERENCE_OR_AUXILIARY",
                },
            )
        });
        let allowed = match &d.limits {
            None => El::leaf("NonTolerance", "MEASURED"),
            Some(Limits::Deviations { upper, lower }) => {
                let (upper, lower) = (finite(*upper)?, finite(*lower)?);
                if lower > upper {
                    return Err(RequirementCause::Limits { upper, lower }.into());
                }
                El::new("Tolerance")
                    .child(value("MaxValue", upper))
                    .child(value("MinValue", lower))
                    .child(El::leaf("DefinedAsLimit", "false"))
            }
            Some(Limits::Fit { deviation, grade }) => {
                let hole = deviation.chars().all(char::is_uppercase);
                let shaft = deviation.chars().all(char::is_lowercase);
                let graded = !grade.is_empty() && grade.chars().all(|c| c.is_ascii_digit());
                if deviation.is_empty() || !(hole || shaft) || !graded {
                    return Err(RequirementCause::Fit.into());
                }
                El::new("LimitsAndFitsSpecification")
                    .with("zoneVariance", if hole { "HOLE" } else { "SHAFT" })
                    .child(El::leaf("FormVariance", deviation.as_str()))
                    .child(El::leaf("Grade", grade.as_str()))
            }
        };
        nominal.insert(0, value("TargetValue", d.value));
        Ok(Ok(Characteristic {
            kind,
            definition: kinds.into_iter().chain([allowed]).collect(),
            features: on,
            name: String::new(),
            nominal,
        }))
    }

    fn pair(&mut self, from: &[On], to: &[On]) -> Made<El> {
        let a = self.features.one(self.ids, from)?;
        let b = self.features.one(self.ids, to)?;
        Ok(El::new("FeatureNominalPairs").with("n", "1").child(
            El::new("FeaturePair")
                .child(El::number("FirstFeature", a))
                .child(El::number("SecondFeature", b)),
        ))
    }

    fn along(&self, from: &[On], to: &[On]) -> Made<Option<V3>> {
        let ([a, ..], [b, ..]) = (from, to) else {
            return Ok(None);
        };
        let (a, b) = (self.features.form(*a)?, self.features.form(*b)?);
        Ok(direction(&a, &b))
    }

    #[allow(clippy::too_many_lines)]
    fn tolerance(&mut self, t: &Tolerance<On>) -> Made<Result<Characteristic, Omission>> {
        use ToleranceKind as K;
        let value = |t: &Tolerance<On>| -> Made<El> {
            Ok(El::length("ToleranceValue", limit(t.value_mm)?))
        };
        let segments = match chain(t) {
            Ok(s) => s,
            Err(why) => return Ok(Err(why)),
        };
        for s in std::iter::once(t).chain(segments.iter().copied()) {
            if let Some(why) = no_form(s) {
                return Ok(Err(why));
            }
        }
        let mut nominal = Vec::new();
        if t.kind == K::LineProfile {
            let forms = t
                .items
                .iter()
                .map(|on| self.features.form(*on))
                .collect::<Made<Vec<Form>>>()?;
            // The schema asks for the normal of the plane the profile is taken in.
            let Some(n) = plane_of(&forms) else {
                return Ok(Err(Omission::SectionPlane));
            };
            nominal.push(El::leaf("Vector", vector(n)));
        }
        // Nothing is stated for a record before it is known to be written.
        let features = self.features.each(self.ids, &t.items)?;
        let condition = El::leaf("MaterialCondition", material(t.material));
        let v = value(t)?;
        let frame = self.frame(&t.datums)?;
        let mut composite = Vec::new();
        for (s, nth) in segments.iter().zip(["Second", "Third", "Fourth"]) {
            let part = match t.kind {
                K::Position => "Position",
                K::Symmetry => "Symmetry",
                _ => "Profile",
            };
            let e = El::new(format!("{nth}CompositeSegment{part}Definition"))
                .maybe(self.frame(&s.datums)?)
                .child(value(s)?);
            composite.push(if t.kind == K::Position {
                e.child(El::leaf("MaterialCondition", material(s.material)))
                    .child(zone(s))
            } else {
                e
            });
        }
        let head = |rest: Vec<El>| -> Vec<El> {
            [Some(v), frame].into_iter().flatten().chain(rest).collect()
        };
        let (kind, definition) = match t.kind {
            K::Straightness => ("Straightness", head(vec![condition, zone(t)])),
            K::Flatness => ("Flatness", head(vec![condition])),
            K::Roundness => ("Circularity", head(Vec::new())),
            K::Cylindricity => ("Cylindricity", head(Vec::new())),
            // The segments come before the frame here.
            K::LineProfile | K::SurfaceProfile => (
                if t.kind == K::LineProfile {
                    "LineProfile"
                } else {
                    "SurfaceProfile"
                },
                std::iter::once(value(t)?)
                    .chain(composite)
                    .chain(self.frame(&t.datums)?)
                    .collect(),
            ),
            K::Parallelism => ("Parallelism", head(vec![condition, zone(t)])),
            K::Perpendicularity => ("Perpendicularity", head(vec![condition, zone(t)])),
            K::Angularity => ("Angularity", head(vec![condition, zone(t)])),
            K::Position => (
                "Position",
                head([condition, zone(t)].into_iter().chain(composite).collect()),
            ),
            K::Coaxiality => ("Coaxiality", head(vec![zone(t)])),
            K::Concentricity => ("Concentricity", head(vec![zone(t)])),
            K::Symmetry => ("Symmetry", head(composite)),
            K::CircularRunout => ("CircularRunout", head(Vec::new())),
            K::TotalRunout => ("TotalRunout", head(Vec::new())),
        };
        Ok(Ok(Characteristic {
            kind,
            definition,
            features: El::ids("FeatureNominalIds", &features),
            name: token(&t.name),
            nominal,
        }))
    }

    /// Writes `c` and gives its nominal's number. A mark without a designator, which the schema
    /// asks for beside an identifier, gets the characteristic's place in the document.
    fn characteristic(&mut self, c: Characteristic, mark: Option<&Mark>) -> Result<u32, QifError> {
        let (d, n) = (self.ids.next()?, self.ids.next()?);
        self.definitions.push(
            El::new(format!("{}CharacteristicDefinition", c.kind))
                .id(d)
                .all(c.definition),
        );
        let designator = mark.map(|m| {
            let own = token(&m.designator);
            let text = if own.is_empty() {
                self.definitions.len().to_string()
            } else {
                own
            };
            El::new("CharacteristicDesignator")
                .child(El::leaf("Designator", text))
                .maybe(m.uuid.as_ref().map(|u| El::leaf("UUID", u.as_str())))
        });
        let name = (!c.name.is_empty()).then(|| El::leaf("Name", c.name));
        self.nominals.push((
            n,
            El::new(format!("{}CharacteristicNominal", c.kind))
                .id(n)
                .child(El::number("CharacteristicDefinitionId", d))
                .maybe(c.features)
                .maybe(name)
                .maybe(designator)
                .all(c.nominal),
        ));
        Ok(n)
    }

    /// Writes the datum target `t` and gives its number.
    fn target(&mut self, t: &Target<On>, mark: Option<&Mark>) -> Made<Result<u32, Omission>> {
        if !is_label(&t.datum) || !is_label(&t.id) {
            return Err(RequirementCause::Letters.into());
        }
        let (kind, on, shape, movable) = match &t.kind {
            TargetKind::Placed {
                shape,
                at,
                on,
                movable,
            } => {
                let (kind, e) = placed(*shape, at)?;
                (kind, on.clone(), vec![e], *movable)
            }
            TargetKind::Area(items) => {
                let mut ids = Vec::new();
                for on in items {
                    if !matches!(on.item, Item::Face(_)) {
                        return Ok(Err(Omission::Target));
                    }
                    ids.extend_from_slice(self.features.written(*on)?);
                }
                let faces = El::ids("FaceIds", &ids).ok_or(RequirementCause::NoItems)?;
                ("AreaIrregular", items.clone(), vec![faces], None)
            }
            TargetKind::Curve(items) => {
                let [on] = items.as_slice() else {
                    return Ok(Err(Omission::Target));
                };
                if !matches!(on.item, Item::Edge(_)) {
                    return Ok(Err(Omission::Target));
                }
                let (kind, e) = match self.features.form(*on)? {
                    Form::Line { ends } => ("CurveLine", line(ends)),
                    Form::Circle {
                        centre,
                        normal,
                        diameter,
                    } => ("CurveCircular", circle(centre, diameter, normal)),
                    _ => return Ok(Err(Omission::Target)),
                };
                let edges = El::ids("EdgeIds", self.features.written(*on)?);
                (
                    kind,
                    Vec::new(),
                    edges.into_iter().chain([e]).collect(),
                    None,
                )
            }
        };
        let movable = movable.map(unit).transpose()?;
        let lies = if on.is_empty() {
            None
        } else {
            Some(self.features.one(self.ids, &on)?)
        };
        let (z, id) = (self.ids.next()?, self.ids.next()?);
        let zone = El::new(format!("FeatureZone{kind}"))
            .id(z)
            .maybe(lies.map(|f| El::number("SurfaceFeatureNominalId", f)))
            .all(shape);
        self.zones.push((z, zone));
        let e = El::new("DatumTarget")
            .id(id)
            .maybe(mark.and_then(|m| m.uuid.as_ref()).map(persistent))
            .child(El::leaf("DatumTargetLabel", format!("{}{}", t.datum, t.id)))
            .maybe(lies.map(|f| El::number("FeatureNominalId", f)))
            .child(El::number("TargetZoneId", z))
            .maybe(movable.map(|v| {
                El::new("MovableDatumTarget")
                    .child(El::leaf("DatumTargetTranslationDirection", vector(v)))
            }));
        self.targets.push((id, e));
        self.datums
            .get_mut(&t.datum)
            .ok_or(RequirementCause::UnknownDatum)?
            .targets
            .push(id);
        Ok(Ok(id))
    }

    fn finish(self, standard: Option<Standard>, out: &mut Sections) -> Result<(), QifError> {
        let datum_ids: Vec<u32> = self
            .letters
            .iter()
            .filter_map(|l| self.datums.get(l).map(|d| d.id))
            .collect();
        let frame_ids: Vec<u32> = self.frames.iter().map(|f| f.1).collect();
        let numbers = |of: &[(u32, El)]| -> Vec<u32> { of.iter().map(|x| x.0).collect() };
        out.of_part = [
            El::ids("FeatureNominalIds", &self.features.ids),
            El::ids("FeatureZoneIds", &numbers(&self.zones)),
            El::ids("CharacteristicNominalIds", &numbers(&self.nominals)),
            El::ids("DatumDefinitionIds", &datum_ids),
            El::ids("DatumTargetDefinitionIds", &numbers(&self.targets)),
            El::ids("DatumReferenceFrameIds", &frame_ids),
        ]
        .into_iter()
        .flatten()
        .collect();
        if !self.nominals.is_empty() {
            let id = self.ids.next()?;
            out.standards = El::list("StandardsDefinitions", vec![standard_el(standard, id)]);
            out.characteristics = Some(
                El::new("Characteristics")
                    .child(El::number("FormalStandardId", id))
                    .maybe(El::list("CharacteristicDefinitions", self.definitions))
                    .maybe(El::list(
                        "CharacteristicNominals",
                        self.nominals.into_iter().map(|n| n.1).collect(),
                    )),
            );
        }
        let datums = &self.datums;
        out.datums = El::list(
            "DatumDefinitions",
            self.letters
                .iter()
                .filter_map(|l| {
                    let d = datums.get(l)?;
                    Some(
                        El::new("DatumDefinition")
                            .id(d.id)
                            .maybe(d.uuid.as_ref().map(persistent))
                            .child(El::leaf("DatumLabel", l.as_str()))
                            .maybe(El::ids("DatumTargetIds", &d.targets))
                            .maybe(El::ids("FeatureNominalIds", &d.features)),
                    )
                })
                .collect(),
        );
        out.frames = El::list(
            "DatumReferenceFrames",
            self.frames
                .iter()
                .map(|(datums, id)| frame_el(&self.datums, datums).id(*id))
                .collect(),
        );
        out.targets = El::list(
            "DatumTargetDefinitions",
            self.targets.into_iter().map(|t| t.1).collect(),
        );
        out.zones = El::list(
            "FeatureZones",
            self.zones.into_iter().map(|z| z.1).collect(),
        );
        if !self.features.nominals.is_empty() {
            out.features = Some(
                El::new("Features")
                    .maybe(El::list("FeatureDefinitions", self.features.definitions))
                    .maybe(El::list("FeatureNominals", self.features.nominals)),
            );
        }
        Ok(())
    }
}

/// QIF's characteristic for a size, `None` where it has none.
const fn size_kind(s: Size) -> Option<&'static str> {
    match s {
        Size::CurveLength => Some("CurveLength"),
        Size::Diameter => Some("Diameter"),
        Size::SphericalDiameter => Some("SphericalDiameter"),
        Size::Radius => Some("Radius"),
        Size::SphericalRadius => Some("SphericalRadius"),
        Size::Thickness => Some("Thickness"),
        _ => None,
    }
}

/// The frames below `t`, each the one below the last, where they are the composite segments
/// QIF has for its kind.
fn chain(t: &Tolerance<On>) -> Result<Vec<&Tolerance<On>>, Omission> {
    let most = match t.kind {
        ToleranceKind::Position | ToleranceKind::LineProfile | ToleranceKind::SurfaceProfile => 3,
        ToleranceKind::Symmetry => 2,
        _ => 0,
    };
    let same = |a: &[On], b: &[On]| {
        let sorted = |x: &[On]| {
            let mut x = x.to_vec();
            x.sort_unstable();
            x
        };
        sorted(a) == sorted(b)
    };
    let mut out: Vec<&Tolerance<On>> = Vec::new();
    let mut at = t;
    while let Some(next) = at.lower.first() {
        let fits = at.lower.len() == 1
            && out.len() < most
            && next.kind == t.kind
            && same(&next.items, &t.items);
        if !fits {
            return Err(Omission::Composite);
        }
        out.push(next);
        at = next;
    }
    Ok(out)
}

/// What of one frame QIF's characteristic of its kind cannot say.
fn no_form(t: &Tolerance<On>) -> Option<Omission> {
    use ToleranceKind as K;
    let material = matches!(
        t.kind,
        K::Straightness
            | K::Flatness
            | K::Parallelism
            | K::Perpendicularity
            | K::Angularity
            | K::Position
    );
    let round = matches!(
        t.kind,
        K::Straightness
            | K::Parallelism
            | K::Perpendicularity
            | K::Angularity
            | K::Position
            | K::Coaxiality
            | K::Concentricity
    );
    let ball = matches!(t.kind, K::Position | K::Concentricity);
    let zoneless = match t.zone {
        Zone::Width => false,
        Zone::Diameter => !round,
        Zone::SphericalDiameter => !ball,
        Zone::Unknown => true,
    };
    if t.material.is_some() && !material {
        Some(Omission::Material)
    } else if zoneless {
        Some(Omission::Zone)
    } else if t.kind.takes_no_datums() && !t.datums.is_empty() {
        Some(Omission::Datums)
    } else {
        None
    }
}

/// The `ZoneShape` of a frame of a kind that has one.
fn zone(t: &Tolerance<On>) -> El {
    use ToleranceKind as K;
    let flat = matches!(t.kind, K::Parallelism | K::Perpendicularity | K::Angularity);
    El::new("ZoneShape").child(El::new(match t.zone {
        Zone::Diameter => "DiametricalZone",
        Zone::SphericalDiameter => "SphericalZone",
        Zone::Width if flat => "PlanarZone",
        // An unknown one is left out before ([`no_form`]).
        Zone::Width | Zone::Unknown => "NonDiametricalZone",
    }))
}

fn frame_el(of: &BTreeMap<String, DatumOut>, datums: &[Compartment]) -> El {
    let simple = |d: &DatumRef| {
        El::new("SimpleDatum")
            .maybe(
                of.get(&d.letters)
                    .map(|o| El::number("DatumDefinitionId", o.id)),
            )
            .child(El::leaf("MaterialModifier", material(d.material)))
            .child(El::leaf("ReferencedComponent", "NOMINAL"))
    };
    let each = datums
        .iter()
        .zip(["PRIMARY", "SECONDARY", "TERTIARY"])
        .map(|(c, rank)| {
            let datum = match c.0.as_slice() {
                [one] => simple(one),
                all => El::new("CompoundDatum")
                    .with("n", all.len().to_string())
                    .all(all.iter().map(|d| {
                        // Equal weight: one place in the sequence.
                        El::new("Datum")
                            .child(simple(d))
                            .child(El::leaf("SequenceNumber", "1"))
                    })),
            };
            El::new("Datum")
                .child(datum)
                .child(El::new("Precedence").child(El::leaf("PrecedenceEnum", rank)))
        })
        .collect();
    El::new("DatumReferenceFrame").maybe(El::list("Datums", each))
}

fn standard_el(s: Option<Standard>, id: u32) -> El {
    let e = El::new("Standard").id(id);
    let Some(s) = s else {
        return e
            .child(
                El::new("Organization").child(El::leaf("OtherStandardsOrganization", "not stated")),
            )
            .child(El::leaf("Designator", "not stated"));
    };
    let organization = if s.product().starts_with("ASME") {
        "ASME"
    } else {
        "ISO"
    };
    e.child(El::new("Organization").child(El::leaf("StandardsOrganizationEnum", organization)))
        .child(El::leaf(
            "Designator",
            s.edition().unwrap_or_else(|| s.product()),
        ))
}

fn line(ends: [V3; 2]) -> El {
    let [a, b] = ends;
    El::new("Line")
        .child(El::point("StartPoint", a))
        .child(El::point("EndPoint", b))
}

fn circle(centre: V3, diameter: f64, normal: V3) -> El {
    El::new("Circle")
        .child(El::point("CenterPoint", centre))
        .child(El::length("Diameter", diameter))
        .child(El::leaf("Normal", vector(normal)))
}

/// The kind of the feature zone of a placed target, and its shape.
fn placed(shape: TargetShape, at: &Frame) -> Made<(&'static str, El)> {
    let o = point(at.origin());
    let arr = |v: scx_num::vector3d::UnitVec3| [v.x, v.y, v.z];
    let (x, z) = (arr(at.x()), arr(at.z()));
    let y = super::geometry::cross(z, x);
    Ok(match shape {
        TargetShape::Point => ("Point", El::point("Point", o)),
        TargetShape::Line { length } => {
            let h = 0.5 * size(length)?;
            ("CurveLine", line([along(o, x, -h), along(o, x, h)]))
        }
        TargetShape::Circle { diameter } => ("AreaCircular", circle(o, size(diameter)?, z)),
        TargetShape::CircularCurve { diameter } => ("CurveCircular", circle(o, size(diameter)?, z)),
        TargetShape::Rectangle { length, width } => {
            let (l, w) = (size(length)?, size(width)?);
            let corner = along(along(o, x, -0.5 * l), y, -0.5 * w);
            (
                "AreaRectangular",
                El::new("Rectangle")
                    .child(El::length("Length", l))
                    .child(El::point("CornerPoint", corner))
                    .child(El::length("Width", w))
                    .child(El::leaf("WidthDirection", vector(y)))
                    .child(El::leaf("LengthDirection", vector(x))),
            )
        }
    })
}
