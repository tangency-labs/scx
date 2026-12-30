// Written for solidcorex. Apache-2.0.
//! QIF's datums, datum reference frames and characteristics as PMI records on the bodies read:
//! what `write::requirements` states, the other way.
//!
//! A record that cannot be read is named in [`Model::skipped`] with its number. An element of a
//! definition that a record has no place for, such as a projected zone, is named too, and the
//! record is read without it. One that would make the record another requirement
//! ([`ANOTHER`]) is not read past: then the record is named.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::SQRT_2;

use scx_brep::{Entity, FaceId};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::pmi::{
    Compartment, Datum, DatumRef, Dimension, Item, Limits, Location, Material, Measured, On,
    Qualifier, Record, Size, Standard, Target, TargetKind, TargetShape, Tolerance, ToleranceKind,
    Zone,
};
use scx_surface::Surface;

use super::agree::{
    self, Band, Fit, I3, Off, between, judge, known, one_cylinder, square, unit_known,
};
use super::covers::{self, circle, line};
use super::document::{
    Document, R, Unread, V3, boolean, cross, direction, direction_digits, identifier, may, moved,
    need, reference, unit,
};
use super::model::{ACCURACY, Listed, Model, ModelBody, persistent};
use super::placed;
use super::tree::{At, Wrong};
use super::units::Quantity;
use crate::uuid::Uuid;
use crate::write::{Mark, PERSISTENT_ID, is_fit};

/// The kinds of tolerance and their characteristics' names.
const KINDS: [(&str, ToleranceKind); 15] = [
    ("Straightness", ToleranceKind::Straightness),
    ("Flatness", ToleranceKind::Flatness),
    ("Circularity", ToleranceKind::Roundness),
    ("Cylindricity", ToleranceKind::Cylindricity),
    ("LineProfile", ToleranceKind::LineProfile),
    ("SurfaceProfile", ToleranceKind::SurfaceProfile),
    ("Parallelism", ToleranceKind::Parallelism),
    ("Perpendicularity", ToleranceKind::Perpendicularity),
    ("Angularity", ToleranceKind::Angularity),
    ("Position", ToleranceKind::Position),
    ("Coaxiality", ToleranceKind::Coaxiality),
    ("Concentricity", ToleranceKind::Concentricity),
    ("Symmetry", ToleranceKind::Symmetry),
    ("CircularRunout", ToleranceKind::CircularRunout),
    ("TotalRunout", ToleranceKind::TotalRunout),
];

/// The sizes and their characteristics' names.
const SIZES: [(&str, Size); 6] = [
    ("CurveLength", Size::CurveLength),
    ("Diameter", Size::Diameter),
    ("SphericalDiameter", Size::SphericalDiameter),
    ("Radius", Size::Radius),
    ("SphericalRadius", Size::SphericalRadius),
    ("Thickness", Size::Thickness),
];

/// The elements of a definition that say how it is named or counted, not what is required.
const ASIDE: [&str; 3] = ["Attributes", "Description", "Name"];

/// The elements that put a tolerance's zone elsewhere, make it another shape, or let it hold less,
/// than the record of its value says.
const ANOTHER: [&str; 6] = [
    "BoundaryZone",
    "ElongatedZone",
    "OuterDisposition",
    "UnequallyDisposedZone",
    "OffsetZone",
    "OrientationOnly",
];

/// The elements of a definition, its zone's shape and its frame that the schemas have as
/// `xs:boolean`: of these alone `0` is the same as leaving the element out. Of an
/// `OuterDisposition` or a `MaximumToleranceValue` it is a length.
const BOOLEANS: [&str; 21] = [
    "BoundaryZone",
    "CommonTolerance",
    "CommonZone",
    "ConstrainOrientation",
    "ConstrainSubsequent",
    "ContactingFeature",
    "DatumFixed",
    "DistanceVariable",
    "EachElement",
    "EachRadialElement",
    "ElongatedZone",
    "EnvelopeRequirement",
    "FreeState",
    "Independency",
    "MedianFeature",
    "OffsetZone",
    "OrientationOnly",
    "SeparateZone",
    "StatisticalCharacteristic",
    "TangentPlane",
    "UnitedOrContinuousFeature",
];

/// Whether `e` says something that leaving it out does not.
fn says(e: At<'_, '_>) -> bool {
    match e.text() {
        "false" => false,
        "0" => !BOOLEANS.contains(&e.name()),
        _ => true,
    }
}

/// The kinds whose definition must say what the zone's shape is.
const SHAPED: [ToleranceKind; 4] = [
    ToleranceKind::Straightness,
    ToleranceKind::Position,
    ToleranceKind::Coaxiality,
    ToleranceKind::Concentricity,
];

struct Work<'d, 't, 'a> {
    d: &'d mut Document<'t, 'a>,
    bodies: &'d [ModelBody],
    /// The items each number of a body's entity stands for.
    items: BTreeMap<u32, Vec<On>>,
    /// The letters of each datum read, by its definition's number.
    letters: BTreeMap<u32, String>,
    /// Those letters.
    taken: BTreeSet<String>,
    /// How often the datums of the parts read state each letters, whether they can be read themselves
    /// or not. Digits alone are not among them: a target's label that is a number names no datum.
    stated: BTreeMap<&'t str, usize>,
    /// The letters that several definitions have.
    doubled: BTreeSet<&'t str>,
    /// The datum that lists each target, by the target's number: its place among the definitions and
    /// its letters, empty where they cannot be read. `None` where two list it.
    listed: BTreeMap<u32, Option<(usize, &'t str)>>,
}

/// Reads the requirements of the document `root` into `out`, whose bodies are read. Of the `parts`
/// of a document of several, those only another part lists are not, and one that is read and that
/// none lists is named.
pub(super) fn read<'t, 'a>(
    d: &mut Document<'t, 'a>,
    root: At<'t, 'a>,
    parts: Option<&Listed>,
    out: &mut Model,
) -> Result<(), Wrong> {
    let mut items: BTreeMap<u32, Vec<On>> = BTreeMap::new();
    for e in out.bodies.iter().flat_map(|b| &b.entities) {
        let item = match e.entity {
            Entity::Face(f) => Item::Face(f),
            Entity::Edge(x) => Item::Edge(x),
            Entity::Vertex(v) => Item::Vertex(v),
            Entity::Region(_) | Entity::Shell(_) => continue,
        };
        let on = On { body: e.body, item };
        items.entry(e.id).or_default().push(on);
    }
    let mut w = Work {
        d,
        bodies: &out.bodies,
        items,
        letters: BTreeMap::new(),
        taken: BTreeSet::new(),
        stated: BTreeMap::new(),
        doubled: BTreeSet::new(),
        listed: BTreeMap::new(),
    };
    let list = |path: &[&'static str]| -> Result<Vec<At<'t, 'a>>, Wrong> {
        let mut at = Some(root);
        for name in path {
            at = match at {
                Some(e) => e.only(name)?,
                None => None,
            };
        }
        let all = at.into_iter().flat_map(At::children);
        Ok(all
            .filter(|e| match (e.number(), parts) {
                (Some(id), Some(p)) => !p.foreign.contains(&id),
                _ => true,
            })
            .collect())
    };
    let r = &mut out.requirements;
    let datums = list(&["DatumDefinitions"])?;
    let mut letters = BTreeSet::new();
    for l in datums.iter().filter_map(|e| e.child("DatumLabel")) {
        if !letters.insert(l.text()) {
            w.doubled.insert(l.text());
        }
    }
    let labels = datums.iter().flat_map(|e| e.children());
    for l in labels.filter(|c| c.name() == "DatumLabel").map(At::text) {
        if !l.bytes().all(|c| c.is_ascii_digit()) {
            *w.stated.entry(l).or_default() += 1;
        }
    }
    for e in datums.iter().copied() {
        let read = w.datum(e);
        if let Some((datum, uuid)) = w.keep(e, read) {
            w.unlisted(e, parts);
            let record = Record::Datum(r.pmi.datums.len());
            note(&mut out.numbers, &mut r.marks, record, e, None, uuid);
            r.pmi.datums.push(datum);
        }
    }
    let targets = list(&["DatumTargetDefinitions"])?;
    for (k, e) in datums.into_iter().enumerate() {
        w.targets_of(k, e);
    }
    for (e, read) in w.targets(&targets) {
        if let Some((target, uuid)) = w.keep(e, read) {
            w.unlisted(e, parts);
            let record = Record::Target(r.pmi.targets.len());
            note(&mut out.numbers, &mut r.marks, record, e, None, uuid);
            r.pmi.targets.push(target);
        }
    }
    for e in list(&["Characteristics", "CharacteristicNominals"])? {
        if e.number().is_none() {
            w.name(e, e.name(), Unread::Id);
        }
        let read = w.characteristic(e);
        let Some(c) = w.keep(e, read) else { continue };
        w.unlisted(e, parts);
        let record = match c {
            Characteristic::Dimension(x) => {
                r.pmi.dimensions.push(x);
                Record::Dimension(r.pmi.dimensions.len() - 1)
            }
            Characteristic::Tolerance(x) => {
                r.pmi.tolerances.push(x);
                Record::Tolerance(r.pmi.tolerances.len() - 1)
            }
        };
        let mark = w.may(e, e, "CharacteristicDesignator");
        if let Some(m) = mark {
            w.rest(e, m, &["Designator", "UUID"]);
        }
        let designator = mark.and_then(|m| w.may(e, m, "Designator")).map(At::text);
        let uuid = mark.and_then(|m| {
            let read = may(m, "UUID").and_then(|u| u.map(identifier).transpose());
            w.d.uuid(e, "UUID", read)
        });
        note(&mut out.numbers, &mut r.marks, record, e, designator, uuid);
    }
    r.pmi.standard = w.standard(root);
    out.skipped.append(&mut w.d.skipped);
    Ok(())
}

/// Notes the number of the record read from `e`, and its mark if it has one.
fn note(
    numbers: &mut Vec<(Record, u32)>,
    marks: &mut Vec<Mark>,
    record: Record,
    e: At<'_, '_>,
    designator: Option<&str>,
    uuid: Option<Uuid>,
) {
    if let Some(id) = e.number() {
        numbers.push((record, id));
    }
    if designator.is_some() || uuid.is_some() {
        marks.push(Mark {
            record,
            designator: designator.unwrap_or_default().to_owned(),
            uuid,
        });
    }
}

enum Characteristic {
    Dimension(Dimension<On>),
    Tolerance(Tolerance<On>),
}

fn material(e: Option<At<'_, '_>>) -> R<Option<Material>> {
    match e.map(At::text) {
        // Without a modifier a tolerance or datum applies regardless of size.
        None | Some("NONE" | "REGARDLESS") => Ok(None),
        Some("MAXIMUM") => Ok(Some(Material::Maximum)),
        Some("LEAST") => Ok(Some(Material::Least)),
        Some(other) => Err(Unread::word(other)),
    }
}

/// The unit that the value `e` names, if it does.
fn unit_of<'t>(e: At<'t, '_>, quantity: Quantity) -> Option<&'t str> {
    e.given(match quantity {
        Quantity::Length => "linearUnit",
        Quantity::Angle => "angularUnit",
    })
}

/// The items of a feature, whatever their order.
fn set(on: &[On]) -> BTreeSet<On> {
    on.iter().cloned().collect()
}

impl<'t, 'a> Work<'_, 't, 'a> {
    /// What is read of `e`; otherwise `e` is named as not read.
    fn keep<T>(&mut self, e: At<'t, 'a>, read: R<T>) -> Option<T> {
        match read {
            Ok(x) => Some(x),
            Err(why) => {
                self.name(e, e.name(), why);
                None
            }
        }
    }

    fn name(&mut self, of: At<'t, 'a>, element: &str, why: Unread) {
        self.d.note(of, element, why);
    }

    /// Names the requirement `e`, which is read, where the document has several `parts` and none
    /// lists it.
    fn unlisted(&mut self, e: At<'t, 'a>, parts: Option<&Listed>) {
        if let (Some(id), Some(p)) = (e.number(), parts)
            && !p.own.contains(&id)
        {
            self.name(e, e.name(), Unread::Unowned);
        }
    }

    /// The child `name` of `e`, a part of `of`; two are named and none is taken.
    fn may(&mut self, of: At<'t, 'a>, e: At<'t, 'a>, name: &'static str) -> Option<At<'t, 'a>> {
        may(e, name).unwrap_or_else(|why| {
            self.name(of, name, why);
            None
        })
    }

    /// Notes the targets that the datum `e`, the `k`-th, lists, and names one that is no target of the
    /// document. What can be read of its list counts also where the rest or the datum itself cannot.
    fn targets_of(&mut self, k: usize, e: At<'t, 'a>) {
        let label = may(e, "DatumLabel").ok().flatten();
        let letters = label.map_or("", At::text);
        let lists = e.children().filter(|c| c.name() == "DatumTargetIds");
        for r in lists.flat_map(At::children).filter(|r| r.name() == "Id") {
            // Beyond the limit no target is read either.
            if self.d.spend(1).is_err() {
                return;
            }
            let Ok(id) = reference(r) else { continue };
            self.listed
                .entry(id)
                .and_modify(|l| {
                    l.take_if(|l| l.0 != k);
                })
                .or_insert(Some((k, letters)));
            let there = self.d.by_id.get(&id);
            if there.is_none_or(|t| t.name() != "DatumTarget") {
                self.name(e, "DatumTargetIds", Unread::Reference(id));
            }
        }
    }

    /// Names the entities that `n` lists itself where they are not those of its features, `items`:
    /// others, or fewer.
    fn again(&mut self, n: At<'t, 'a>, items: &[On]) -> R<()> {
        let ids = self.d.list(n, "EntityInternalIds")?;
        if ids.is_empty() {
            return Ok(());
        }
        self.d.spend(items.len())?;
        let entities = |on: &On| -> Vec<(usize, Item)> {
            match &on.item {
                Item::Centre(f) => vec![(on.body, Item::Face(*f))],
                Item::CentreOf(all) => all.iter().map(|f| (on.body, Item::Face(*f))).collect(),
                item => vec![(on.body, item.clone())],
            }
        };
        let own: BTreeSet<_> = items.iter().flat_map(entities).collect();
        let mut stated = BTreeSet::new();
        let mut same = true;
        for id in ids {
            let on = self.items.get(&id).map_or(&[][..], Vec::as_slice);
            self.d.spend(on.len())?;
            same &= !on.is_empty();
            stated.extend(on.iter().flat_map(entities));
        }
        if !same || stated != own {
            let name = "EntityInternalIds";
            self.name(n, name, Unread::Undecided(name));
        }
        Ok(())
    }

    /// Names the elements of `e` that are not `known`.
    fn rest(&mut self, of: At<'t, 'a>, e: At<'t, 'a>, known: &[&str]) {
        for c in e.children() {
            let name = c.name();
            if says(c) && !ASIDE.contains(&name) && !known.contains(&name) {
                self.name(of, name, Unread::kind_of(c));
            }
        }
    }

    /// The items of the feature nominal `f`, a group's those of its members.
    fn feature(&mut self, f: At<'t, 'a>) -> R<Vec<On>> {
        let mut out = Vec::new();
        let mut seen = BTreeSet::new();
        let mut open = vec![f];
        while let Some(f) = open.pop() {
            let id = f.number().ok_or(Unread::Id)?;
            if !f.name().ends_with("FeatureNominal") {
                return Err(Unread::Reference(id));
            }
            // Entities of another document: the feature is not whole.
            if let Some(x) = may(f, "EntityExternalIds")? {
                return Err(Unread::kind_of(x));
            }
            self.d.spend(1)?;
            if !seen.insert(id) {
                continue;
            }
            for e in self.d.list(f, "EntityInternalIds")? {
                // An entity of a body that is not read, or a note's: the feature is not whole.
                let on = self.items.get(&e).ok_or(Unread::Reference(e))?;
                out.extend_from_slice(on);
            }
            let members = self.d.list(f, "FeatureNominalIds")?;
            for m in members.iter().rev() {
                open.push(self.d.at(*m)?);
            }
        }
        self.d.spend(out.len())?;
        let mut seen = BTreeSet::new();
        out.retain(|on| seen.insert(on.clone()));
        if out.is_empty() {
            return Err(Unread::NoItems);
        }
        Ok(out)
    }

    /// The items of each feature `of` lists.
    fn features(&mut self, of: At<'t, 'a>) -> R<Vec<Vec<On>>> {
        let ids = self.d.list(of, "FeatureNominalIds")?;
        let mut out = Vec::with_capacity(ids.len());
        for id in ids {
            let f = self.d.at(id)?;
            out.push(self.feature(f)?);
        }
        if out.is_empty() {
            return Err(Unread::NoItems);
        }
        Ok(out)
    }

    fn datum(&mut self, e: At<'t, 'a>) -> R<(Datum<On>, Option<Uuid>)> {
        let id = e.number().ok_or(Unread::Id)?;
        if e.name() != "DatumDefinition" {
            return Err(Unread::kind_of(e));
        }
        let letters = need(e, "DatumLabel")?.text().to_owned();
        // Which of two a drawing's letter means the document does not say.
        if self.doubled.contains(letters.as_str()) {
            return Err(Unread::Undecided("DatumLabel"));
        }
        if letters.is_empty() || self.taken.contains(&letters) {
            return Err(Unread::word(&letters));
        }
        let mut seen = BTreeSet::new();
        let all = self.features(e)?.into_iter().flatten();
        let items = all.filter(|on| seen.insert(on.clone())).collect();
        // Whether it can be read: what it lists is noted for all datums together (`targets_of`).
        self.d.list(e, "DatumTargetIds")?;
        let uuid = self.d.uuid(e, PERSISTENT_ID, persistent(e));
        // Only now: a frame or target may only name a datum that is read.
        self.taken.insert(letters.clone());
        self.letters.insert(id, letters.clone());
        Ok((Datum { letters, items }, uuid))
    }

    /// The datums of the frame `d/DatumReferenceFrameId` names, in order, for the characteristic
    /// `of`.
    fn frame(&mut self, of: At<'t, 'a>, d: At<'t, 'a>) -> R<Vec<Compartment>> {
        let Some(r) = may(d, "DatumReferenceFrameId")? else {
            return Ok(Vec::new());
        };
        let f = self.d.follow(r)?;
        if f.name() != "DatumReferenceFrame" {
            return Err(Unread::Reference(f.number().ok_or(Unread::Id)?));
        }
        self.rest(of, f, &["Datums"]);
        let mut out: Vec<(usize, Compartment)> = Vec::new();
        for x in may(f, "Datums")?.into_iter().flat_map(At::children) {
            self.d.spend(1)?;
            let rank = need(need(x, "Precedence")?, "PrecedenceEnum")?.text();
            let rank = ["PRIMARY", "SECONDARY", "TERTIARY"]
                .iter()
                .position(|p| *p == rank)
                .ok_or_else(|| Unread::word(rank))?;
            self.rest(of, x, &["Precedence", "SimpleDatum", "CompoundDatum"]);
            let all = if let Some(s) = may(x, "SimpleDatum")? {
                if x.child("CompoundDatum").is_some() {
                    return Err(Unread::Undecided("CompoundDatum"));
                }
                vec![self.simple(of, s)?]
            } else {
                let mut all = Vec::new();
                let mut places = BTreeSet::new();
                let compound = need(x, "CompoundDatum")?;
                self.rest(of, compound, &["Datum"]);
                for c in compound.children() {
                    if c.name() == "Datum" {
                        self.d.spend(1)?;
                        all.push(self.simple(of, need(c, "SimpleDatum")?)?);
                        places.extend(may(c, "SequenceNumber")?.map(At::text));
                    }
                }
                // The datums of a record's compartment have one place together.
                if places.len() > 1 {
                    self.name(of, "SequenceNumber", Unread::word("SequenceNumber"));
                }
                all
            };
            if all.is_empty() || out.iter().any(|o| o.0 == rank) {
                return Err(Unread::kind_of(x));
            }
            out.push((rank, Compartment::new(all)));
        }
        out.sort_by_key(|o| o.0);
        if out.is_empty() {
            return Err(Unread::Missing("Datums"));
        }
        // A second datum without a first is not the first.
        if out.iter().enumerate().any(|(k, o)| o.0 != k) {
            return Err(Unread::Undecided("Precedence"));
        }
        Ok(out.into_iter().map(|o| o.1).collect())
    }

    fn simple(&mut self, of: At<'t, 'a>, s: At<'t, 'a>) -> R<DatumRef> {
        let d = self.d.follow(need(s, "DatumDefinitionId")?)?;
        let id = d.number().ok_or(Unread::Id)?;
        let letters = self.letters.get(&id).ok_or(Unread::Reference(id))?;
        let letters = self.d.copy(letters)?;
        // The feature as it is made says something else than its nominal.
        if may(s, "ReferencedComponent")?.is_some_and(|c| c.text() != "NOMINAL") {
            self.name(of, "ReferencedComponent", Unread::word("ACTUAL"));
        }
        self.rest(
            of,
            s,
            &[
                "DatumDefinitionId",
                "MaterialModifier",
                "ReferencedComponent",
            ],
        );
        let material = material(may(s, "MaterialModifier")?)?;
        Ok(DatumRef {
            modifiers: material.into_iter().map(Into::into).collect(),
            ..DatumRef::new(letters)
        })
    }

    fn characteristic(&mut self, n: At<'t, 'a>) -> R<Characteristic> {
        let kind = n
            .name()
            .strip_suffix("CharacteristicNominal")
            .ok_or_else(|| Unread::kind_of(n))?;
        let d = self.d.follow(need(n, "CharacteristicDefinitionId")?)?;
        if d.name().strip_suffix("CharacteristicDefinition") != Some(kind) {
            return Err(Unread::kind_of(d));
        }
        if let Some((_, k)) = KINDS.iter().find(|(name, _)| *name == kind) {
            return self.tolerance(n, d, *k).map(Characteristic::Tolerance);
        }
        self.beside(n)?;
        self.designated(n, d);
        let size = SIZES.iter().find(|(name, _)| *name == kind).map(|s| s.1);
        let (measured, quantity) = match (size, kind) {
            (Some(size), _) => {
                let mut features = self.features(n)?;
                self.again(n, &features.concat())?;
                let measured = if features.len() == 1 {
                    let items = features.swap_remove(0);
                    Measured::Size { size, items }
                } else {
                    // One feature twice is not two of its size.
                    let mut seen = BTreeSet::new();
                    if !features.iter().all(|f| seen.insert(set(f))) {
                        return Err(Unread::Undecided("FeatureNominalIds"));
                    }
                    Measured::Pattern { size, features }
                };
                (measured, Quantity::Length)
            }
            (None, "DistanceBetween") => {
                let [from, to] = self.pair(n)?;
                self.straight(n, &from, &to)?;
                let measured = Measured::Distance {
                    location: Location::Linear,
                    from,
                    to,
                };
                (measured, Quantity::Length)
            }
            (None, "AngleBetween") => {
                let [from, to] = self.pair(n)?;
                // In a plane it is the angle of what the two look like there.
                match need(n, "AnalysisMode")?.text() {
                    "THREEDIMENSIONAL" => {}
                    other => return Err(Unread::word(other)),
                }
                (Measured::Angle { from, to }, Quantity::Angle)
            }
            _ => return Err(Unread::kind_of(n)),
        };
        self.dimension(n, d, measured, quantity)
            .map(Characteristic::Dimension)
    }

    /// Names what the nominal `n` says beside what is read of it.
    ///
    /// # Errors
    ///
    /// For a characteristic that holds in a zone of its features only, which no record says.
    fn beside(&mut self, n: At<'t, 'a>) -> R<()> {
        if let Some(z) = may(n, "FeatureZoneIds")? {
            return Err(Unread::kind_of(z));
        }
        self.rest(
            n,
            n,
            &[
                "CharacteristicDefinitionId",
                "FeatureNominalIds",
                "FeatureNominalPairs",
                "TargetValue",
                // The same in another unit.
                "TargetDualValue",
                "AnalysisMode",
                "AnalysisVector",
                // The entities of the features again ([`Self::again`]).
                "EntityInternalIds",
                // The record's mark, and a tolerance's name.
                "CharacteristicDesignator",
                // The normal of the plane of a line profile's own curve.
                "Vector",
            ],
        );
        Ok(())
    }

    /// Whether the distance `n` between `from` and `to` is the straight one, as a record's is.
    /// One along a direction is too, where that is the one the two are apart in: a plane's
    /// normal, or square to two parallel axes.
    fn straight(&mut self, n: At<'t, 'a>, from: &[On], to: &[On]) -> R<()> {
        let mode = need(n, "AnalysisMode")?.text();
        if mode == "THREEDIMENSIONAL" {
            if n.child("AnalysisVector").is_some() {
                return Err(Unread::Undecided("AnalysisVector"));
            }
            return Ok(());
        }
        if mode == "ONEDIMENSIONAL" {
            let stated = direction(need(n, "AnalysisVector")?)?;
            let stated = unit_known(stated);
            let faces = |on: &[On]| match on {
                [
                    On {
                        item: Item::CentreOf(all),
                        ..
                    },
                ] => all.len(),
                _ => on.len(),
            };
            // Every two are compared.
            let all = faces(from).saturating_add(faces(to));
            self.d.spend(all.saturating_mul(all))?;
            if self.apart(from, to, stated).is_some() {
                return Ok(());
            }
        }
        Err(Unread::word(mode))
    }

    /// Whether `from` and `to` are apart along `way`, a unit vector, as their shapes have it: it is
    /// the normal of every plane of either end, those are one direction among each other, and an
    /// axis at the other end is square to it and to each of them; or every axis of one end is
    /// apart from every one of the other that way, over the heights of both walls
    /// ([`agree::heads`]). A record does not have the direction, so the shapes alone have to say
    /// it: that each is near what the document states is not enough.
    fn apart(&self, from: &[On], to: &[On], way: I3) -> Option<()> {
        enum End {
            Plane(Vec<I3>),
            Axis(Vec<Band>),
            Other,
        }
        // Its normal, if it is a plane.
        let plane = |on: &On| -> Option<I3> {
            let (Item::Face(f) | Item::Centre(f)) = on.item else {
                return None;
            };
            let face = self.bodies.get(on.body)?.built.body.face(f)?;
            let Surface::Plane(p) = face.surface() else {
                return None;
            };
            let z = p.frame().z();
            Some(unit_known([z.x, z.y, z.z]))
        };
        let end = |on: &[On]| {
            // Several may be apart in several directions.
            let [one] = on else {
                let all: Vec<I3> = on.iter().map(plane).collect::<Option<_>>()?;
                return (!all.is_empty()).then_some(End::Plane(all));
            };
            if let Some(normal) = plane(one) {
                return Some(End::Plane(vec![normal]));
            }
            let faces = match &one.item {
                Item::Face(f) | Item::Centre(f) => std::slice::from_ref(f),
                Item::CentreOf(all) => all.as_slice(),
                _ => return Some(End::Other),
            };
            let body = &self.bodies.get(one.body)?.built.body;
            let round = |f: &FaceId| Some(matches!(body.face(*f)?.surface(), Surface::Cylinder(_)));
            if let [f] = faces
                && !round(f)?
            {
                return Some(End::Other);
            }
            let each = faces.iter().map(|f| self.band(one.body, *f));
            each.collect::<Option<_>>().map(End::Axis)
        };
        let ok = match (end(from)?, end(to)?) {
            (End::Axis(from), End::Axis(to)) => agree::heads(&from, &to, way),
            (End::Plane(mut all), End::Plane(more)) => {
                all.extend(more);
                agree::one_way(&all, way)
            }
            (End::Plane(all), End::Axis(axes)) | (End::Axis(axes), End::Plane(all)) => {
                let square = |b: &Band| b.square_to(way) && all.iter().all(|n| b.square_to(*n));
                agree::one_way(&all, way) && axes.iter().all(square)
            }
            (End::Plane(all), End::Other) | (End::Other, End::Plane(all)) => {
                agree::one_way(&all, way)
            }
            _ => false,
        };
        ok.then_some(())
    }

    /// Names the balloon number of the definition `d` where the nominal `n` has another: the
    /// record has the nominal's.
    fn designated(&mut self, n: At<'t, 'a>, d: At<'t, 'a>) {
        let name = "CharacteristicDesignator";
        let of = |e: At<'t, 'a>| Some(e.child(name)?.child("Designator")?.text());
        if d.child(name).is_some() && of(n) != of(d) {
            self.name(n, name, Unread::Undecided(name));
        }
    }

    /// The axis of the cylinder whose faces `on` are, one for each body it is on: a face alone is
    /// it by what the document calls it, several where every two are of one cylinder over all of
    /// both ([`one_cylinder`]), as the bands and halves are that a build or a document makes of
    /// one. `None` for others, which stay the faces they are. The faces are in the body's order,
    /// not the list's, so that one axis is one item.
    fn centres(&mut self, on: &[On]) -> R<Option<Vec<On>>> {
        // Every two are compared.
        self.d.spend(on.len().saturating_mul(on.len()))?;
        let mut each: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
        for on in on {
            let Item::Face(f) = on.item else {
                return Ok(None);
            };
            each.entry(on.body).or_default().push(f);
        }
        if on.len() > 1 {
            let faces = each
                .iter()
                .flat_map(|(b, all)| all.iter().map(|f| (*b, *f)));
            let bands: Option<Vec<Band>> = faces.map(|(b, f)| self.band(b, f)).collect();
            if !bands.is_some_and(|all| one_cylinder(&all, ACCURACY)) {
                return Ok(None);
            }
        }
        let axis = |(body, mut all): (usize, Vec<FaceId>)| {
            all.sort_unstable();
            let item = match all.as_slice() {
                [f] => Item::Centre(*f),
                _ => Item::CentreOf(all),
            };
            On { body, item }
        };
        Ok(Some(each.into_iter().map(axis).collect()))
    }

    /// The face `f` as a band of a cylinder, if it is of one and it is known how far it goes.
    fn band(&self, body: usize, f: FaceId) -> Option<Band> {
        let face = self.bodies.get(body)?.built.body.face(f)?;
        let Surface::Cylinder(c) = face.surface() else {
            return None;
        };
        let (o, z) = (c.frame().origin(), c.frame().z());
        let height = face.uv_enclosure()?.y_interval();
        Some(Band {
            at: [o.x, o.y, o.z],
            axis: [z.x, z.y, z.z],
            reach: [height.min(), height.max()],
            radius: c.radius().mm(),
        })
    }

    /// The items at the two ends of a distance or angle. A cylinder is there by its axis, as QIF
    /// measures from it.
    fn pair(&mut self, n: At<'t, 'a>) -> R<[Vec<On>; 2]> {
        let ends = if let Some(p) = may(n, "FeatureNominalPairs")? {
            if n.child("FeatureNominalIds").is_some() {
                let name = "FeatureNominalIds";
                self.name(n, name, Unread::word(name));
            }
            let mut pairs = p.children();
            let (Some(one), None) = (pairs.next(), pairs.next()) else {
                return Err(Unread::kind_of(p));
            };
            [
                self.d.follow(need(one, "FirstFeature")?)?,
                self.d.follow(need(one, "SecondFeature")?)?,
            ]
        } else {
            // Some systems list the two where the schema's text wants a pair.
            let ids = self.d.list(n, "FeatureNominalIds")?;
            let [a, b] = ids.as_slice() else {
                return Err(Unread::Missing("FeatureNominalPairs"));
            };
            [self.d.at(*a)?, self.d.at(*b)?]
        };
        let distance = n.name().starts_with("Distance");
        let mut out = [Vec::new(), Vec::new()];
        for (slot, f) in out.iter_mut().zip(ends) {
            *slot = self.feature(f)?;
            if distance
                && f.name() == "CylinderFeatureNominal"
                && let Some(axis) = self.centres(slot)?
            {
                *slot = axis;
            }
        }
        // Nothing is at a distance or an angle from itself, nor an axis from that of its own band.
        let axis_of = |on: &[On]| -> Option<BTreeSet<(usize, FaceId)>> {
            let mut faces = BTreeSet::new();
            for on in on {
                match &on.item {
                    Item::Centre(f) => _ = faces.insert((on.body, *f)),
                    Item::CentreOf(all) => faces.extend(all.iter().map(|f| (on.body, *f))),
                    _ => return None,
                }
            }
            Some(faces)
        };
        let [a, b] = &out;
        let shared = matches!((axis_of(a), axis_of(b)), (Some(a), Some(b)) if !a.is_disjoint(&b));
        if shared || set(a) == set(b) {
            return Err(Unread::Undecided("FeatureNominalPairs"));
        }
        self.again(n, &out.concat())?;
        Ok(out)
    }

    /// The value `e` states of a requirement, in mm or radians.
    fn value(&self, e: At<'t, 'a>, quantity: Quantity) -> R<f64> {
        let factor = self.d.units.pmi(quantity, unit_of(e, quantity));
        super::units::scaled(e.text(), factor.ok_or(Unread::Unit)?).ok_or(Unread::Number)
    }

    /// How the limits `max` and `min` of a size compare: as they are written in one unit, and in
    /// two as far as their conversion settles it.
    ///
    /// # Errors
    ///
    /// Where it does not: which of the two is the larger the reader cannot say.
    fn order(&self, max: At<'t, 'a>, min: At<'t, 'a>, quantity: Quantity) -> R<Ordering> {
        let units = [max, min].map(|e| unit_of(e, quantity));
        let own = units.map(|u| self.d.units.pmi(quantity, u));
        let one = units[0] == units[1] || matches!(own, [Some(a), Some(b)] if a.is(b));
        if one && let Some(order) = super::units::order(max.text(), min.text()) {
            return Ok(order);
        }
        let (max, min) = (self.value(max, quantity)?, self.value(min, quantity)?);
        let less = known(max) - known(min);
        if less.lo > 0.0 {
            Ok(Ordering::Greater)
        } else if less.hi < 0.0 {
            Ok(Ordering::Less)
        } else if (max, min) == (0.0, 0.0) {
            Ok(Ordering::Equal)
        } else {
            Err(Unread::Undecided("Tolerance"))
        }
    }

    fn dimension(
        &mut self,
        n: At<'t, 'a>,
        d: At<'t, 'a>,
        measured: Measured<On>,
        quantity: Quantity,
    ) -> R<Dimension<On>> {
        let value = self.value(need(n, "TargetValue")?, quantity)?;
        // No size, distance or angle between two is below 0.
        if value < 0.0 {
            return Err(Unread::Number);
        }
        let qualifier = match may(d, "DimensionType")?.map(At::text) {
            None => None,
            Some("BASIC_OR_TED") => Some(Qualifier::Theoretical),
            Some("REFERENCE_OR_AUXILIARY") => Some(Qualifier::Auxiliary),
            Some(other) => return Err(Unread::word(other)),
        };
        let toleranced = may(d, "Tolerance")?;
        let fit = may(d, "LimitsAndFitsSpecification")?;
        let free = may(d, "NonTolerance")?;
        if [toleranced, fit, free].iter().flatten().count() > 1 {
            return Err(Unread::Undecided("Tolerance"));
        }
        let limits = if let Some(t) = toleranced {
            self.rest(
                n,
                t,
                &[
                    "MaxValue",
                    "MinValue",
                    "DefinedAsLimit",
                    // The same in another unit.
                    "MaxDualValue",
                    "MinDualValue",
                ],
            );
            // One side alone, or a tolerance stated elsewhere, is no pair of deviations.
            let (max, min) = (need(t, "MaxValue")?, need(t, "MinValue")?);
            let (upper, lower) = (self.value(max, quantity)?, self.value(min, quantity)?);
            let of_size = boolean(need(t, "DefinedAsLimit")?.text())?;
            // As they are stated: less the size, two that differ may round to the same.
            if self.order(max, min, quantity)?.is_lt() {
                return Err(Unread::Number);
            }
            let from = if of_size { value } else { 0.0 };
            let off = [upper, lower].map(|x| known(x) - known(from));
            let (upper, lower) = (upper - from, lower - from);
            if !(upper.is_finite() && lower.is_finite()) {
                return Err(Unread::Number);
            }
            // Two large numbers may have no digit left of what they are apart.
            if of_size && off.iter().any(|x| x.hi - x.lo > 2.0 * ACCURACY) {
                return Err(Unread::Undecided("Tolerance"));
            }
            Some(Limits::Deviations { upper, lower })
        } else if let Some(f) = fit {
            self.rest(n, f, &["FormVariance", "Grade"]);
            Some(self.fit(f)?)
        } else {
            need(d, "NonTolerance")?;
            None
        };
        self.rest(
            n,
            d,
            &[
                "DimensionType",
                "Tolerance",
                "LimitsAndFitsSpecification",
                "NonTolerance",
                "CharacteristicDesignator",
            ],
        );
        Ok(Dimension {
            limits,
            qualifier,
            ..Dimension::new(measured, value)
        })
    }

    /// The fit `f` states: a class of ISO 286-1, of a hole in capitals and of a shaft in small
    /// letters, which has to be what the element says beside it.
    fn fit(&mut self, f: At<'t, 'a>) -> R<Limits> {
        let name = "zoneVariance";
        let (deviation, grade) = (need(f, "FormVariance")?.text(), need(f, "Grade")?.text());
        if !is_fit(deviation, grade) {
            return Err(Unread::word(&format!("{deviation:.32}{grade:.32}")));
        }
        let hole = match f.given(name) {
            Some("HOLE") => true,
            Some("SHAFT") => false,
            Some(other) => return Err(Unread::word(other)),
            None => return Err(Unread::Missing(name)),
        };
        if hole != deviation.chars().all(char::is_uppercase) {
            return Err(Unread::Undecided(name));
        }
        Ok(Limits::Fit {
            deviation: self.d.copy(deviation)?,
            grade: self.d.copy(grade)?,
        })
    }

    fn tolerance(&mut self, n: At<'t, 'a>, d: At<'t, 'a>, kind: ToleranceKind) -> R<Tolerance<On>> {
        let items: Vec<On> = {
            let mut seen = BTreeSet::new();
            let all = self.features(n)?.into_iter().flatten();
            all.filter(|on| seen.insert(on.clone())).collect()
        };
        self.beside(n)?;
        self.designated(n, d);
        self.again(n, &items)?;
        let mut segments = Vec::new();
        for nth in [
            "SecondCompositeSegment",
            "ThirdCompositeSegment",
            "FourthCompositeSegment",
        ] {
            let whole =
                |c: &At<'_, '_>| c.name().starts_with(nth) && c.name().ends_with("Definition");
            let mut all = d.children().filter(whole);
            segments.push(all.next());
            if all.next().is_some() {
                return Err(Unread::Repeated(nth));
            }
        }
        // A third without a second is not the second.
        if !segments.is_sorted_by_key(Option::is_none) {
            return Err(Unread::Undecided("CompositeSegment"));
        }
        // From the last frame up: each holds the one below it.
        let mut below: Vec<Tolerance<On>> = Vec::new();
        for s in segments.into_iter().rev().flatten() {
            self.d.spend(items.len())?;
            let t = self.one_frame(n, s, kind, items.clone(), below)?;
            below = vec![t];
        }
        let mut t = self.one_frame(n, d, kind, items, below)?;
        let name = self.may(n, n, "Name").map_or("", At::text);
        t.name = self.d.copy(name)?;
        Ok(t)
    }

    /// The frame that `d`, a definition or a segment of one, states.
    fn one_frame(
        &mut self,
        n: At<'t, 'a>,
        d: At<'t, 'a>,
        kind: ToleranceKind,
        items: Vec<On>,
        lower: Vec<Tolerance<On>>,
    ) -> R<Tolerance<On>> {
        if let Some(c) = d
            .children()
            .find(|c| ANOTHER.contains(&c.name()) && says(*c))
        {
            return Err(Unread::kind_of(c));
        }
        let value_mm = self.value(need(d, "ToleranceValue")?, Quantity::Length)?;
        // Zero is one, at a material condition: the bonus alone.
        if value_mm < 0.0 {
            return Err(Unread::Number);
        }
        let shape = match may(d, "ZoneShape")? {
            None => None,
            Some(z) => {
                let mut all = z.children();
                match (all.next(), all.next()) {
                    (Some(one), None) => Some(one),
                    _ => return Err(Unread::Undecided("ZoneShape")),
                }
            }
        };
        let zone = match shape {
            None if SHAPED.contains(&kind) => return Err(Unread::Missing("ZoneShape")),
            None => Zone::Width,
            Some(z) if z.children().any(|c| ANOTHER.contains(&c.name()) && says(c)) => {
                return Err(Unread::kind_of(z));
            }
            Some(z) => match z.name() {
                "DiametricalZone" => Zone::Diameter,
                "SphericalZone" => Zone::SphericalDiameter,
                "NonDiametricalZone" | "PlanarZone" => Zone::Width,
                _ => return Err(Unread::kind_of(z)),
            },
        };
        // Which way the zone lies, or in how many directions.
        if let Some(z) = shape {
            self.rest(n, z, &[]);
        }
        let known = [
            "ToleranceValue",
            "ZoneShape",
            "MaterialCondition",
            "DatumReferenceFrameId",
            "CharacteristicDesignator",
            // The same in another unit.
            "ToleranceDualValue",
        ];
        for c in d
            .children()
            .filter(|c| c.name().contains("CompositeSegment"))
        {
            // Read as a frame below, unless it is one of a kind with none.
            if !c.name().ends_with("Definition") {
                self.name(n, c.name(), Unread::kind_of(c));
            }
        }
        let segments: Vec<&str> = d
            .children()
            .map(At::name)
            .filter(|c| c.contains("CompositeSegment"))
            .collect();
        let known: Vec<&str> = known.into_iter().chain(segments).collect();
        self.rest(n, d, &known);
        let material = material(may(d, "MaterialCondition")?)?;
        Ok(Tolerance {
            zone,
            modifiers: material.into_iter().map(Into::into).collect(),
            datums: self.frame(n, d)?,
            lower,
            ..Tolerance::new(kind, value_mm, items)
        })
    }

    /// The targets `all` define. Which of two of one datum and one id is meant the document does
    /// not say, whether both can be read or not: each is named.
    #[allow(clippy::type_complexity)]
    fn targets(&mut self, all: &[At<'t, 'a>]) -> Vec<(At<'t, 'a>, R<(Target<On>, Option<Uuid>)>)> {
        let called: Vec<_> = all.iter().map(|e| self.called(*e)).collect();
        let mut seen = BTreeSet::new();
        let doubled: BTreeSet<_> = called
            .iter()
            .flatten()
            .filter(|c| !seen.insert(*c))
            .cloned()
            .collect();
        let each = all.iter().zip(called);
        each.map(|(e, called)| {
            let read = called.and_then(|c| {
                if doubled.contains(&c) {
                    Err(Unread::Undecided("DatumTargetLabel"))
                } else {
                    self.target(*e, c)
                }
            });
            (*e, read)
        })
        .collect()
    }

    /// The letters of the datum the target `e` is of, and its own id there.
    fn called(&mut self, e: At<'t, 'a>) -> R<(String, String)> {
        let id = e.number().ok_or(Unread::Id)?;
        if e.name() != "DatumTarget" {
            return Err(Unread::kind_of(e));
        }
        let label = need(e, "DatumTargetLabel")?.text();
        // The datums it can be named after: their letters and then a number, or their letters alone
        // where it is no such name.
        self.d.spend(label.len())?;
        let letters = label.trim_end_matches(|c: char| c.is_ascii_digit()).len();
        let mut named = Vec::new();
        for n in letters.max(1)..=label.len() {
            self.d.spend(n)?;
            if (n < label.len() || named.is_empty())
                && let Some((s, _)) = label.get(..n).and_then(|s| self.stated.get_key_value(s))
            {
                named.push(*s);
            }
        }
        // The one that lists it, or else the one it is named after.
        let datum = match (self.listed.get(&id), named.as_slice()) {
            (Some(None), _) => return Err(Unread::Undecided("DatumTargetIds")),
            (Some(&Some((_, d))), all) if all.is_empty() || all.contains(&d) => d,
            (None, &[one]) if self.stated.get(one) == Some(&1) => one,
            (None, []) => return Err(Unread::NoItems),
            _ => return Err(Unread::Undecided("DatumTargetLabel")),
        };
        let datum = self.d.copy(datum)?;
        if self.doubled.contains(datum.as_str()) {
            return Err(Unread::Undecided("DatumTargetLabel"));
        }
        if !self.taken.contains(&datum) {
            return Err(Unread::NoItems);
        }
        let own = label.strip_prefix(datum.as_str()).unwrap_or(label);
        if own.is_empty() {
            return Err(Unread::word(label));
        }
        let own = self.d.copy(own)?;
        Ok((datum, own))
    }

    /// The target `e` of the datum and with the id `called`.
    fn target(&mut self, e: At<'t, 'a>, called: (String, String)) -> R<(Target<On>, Option<Uuid>)> {
        let zone = self.d.follow(need(e, "TargetZoneId")?)?;
        let own_feature = may(e, "FeatureNominalId")?;
        let of_zone = may(zone, "SurfaceFeatureNominalId")?;
        if let (Some(a), Some(b)) = (own_feature, of_zone)
            && reference(a)? != reference(b)?
        {
            return Err(Unread::Undecided("FeatureNominalId"));
        }
        let feature = own_feature
            .or(of_zone)
            .map(|f| self.d.follow(f))
            .transpose()?;
        let movable = may(e, "MovableDatumTarget")?
            .map(|m| direction(need(m, "DatumTargetTranslationDirection")?))
            .transpose()?;
        let kind = self.zone(zone, feature, movable)?;
        if let TargetKind::Placed { on, .. } = &kind
            && on.is_empty()
        {
            self.name(e, "FeatureNominalId", Unread::NoItems);
        }
        // One on an edge has no place for the surface it is on.
        if let (Some(_), TargetKind::Curve(_)) = (feature, &kind) {
            let name = "FeatureNominalId";
            self.name(e, name, Unread::word(name));
        }
        // Nor has one on faces or an edge for the direction it moves in.
        if movable.is_some() && !matches!(kind, TargetKind::Placed { .. }) {
            let name = "MovableDatumTarget";
            self.name(e, name, Unread::word(name));
        }
        Ok((
            Target {
                datum: called.0,
                id: called.1,
                kind,
            },
            self.d.uuid(e, PERSISTENT_ID, persistent(e)),
        ))
    }

    /// What the feature zone `z` is of a datum target.
    fn zone(
        &mut self,
        z: At<'t, 'a>,
        feature: Option<At<'t, 'a>>,
        movable: Option<V3>,
    ) -> R<TargetKind<On>> {
        let mut entities = |name: &'static str, is: fn(&Item) -> bool| -> R<Vec<On>> {
            // One that is listed twice is there once.
            let mut seen = BTreeSet::new();
            let mut out = Vec::new();
            for id in self.d.list(z, name)? {
                // A face's number among the edges is as wrong as one of nothing.
                let on = self
                    .items
                    .get(&id)
                    .filter(|on| on.iter().all(|on| is(&on.item)));
                let on = on.ok_or(Unread::Reference(id))?;
                self.d.spend(on.len())?;
                out.extend(on.iter().filter(|on| seen.insert((*on).clone())).cloned());
            }
            Ok(out)
        };
        let faces = entities("FaceIds", |i| matches!(i, Item::Face(_)))?;
        let edges = entities("EdgeIds", |i| matches!(i, Item::Edge(_)))?;
        // The faces of the feature it lies on. It may say its own beside them, which are some of
        // those then.
        let within = match feature {
            Some(f) if edges.is_empty() || !faces.is_empty() => self.feature(f)?,
            _ => Vec::new(),
        };
        if feature.is_some() && !faces.is_empty() {
            let all: BTreeSet<&On> = within.iter().collect();
            if !faces.iter().all(|on| all.contains(on)) {
                return Err(Unread::Undecided("FaceIds"));
            }
        }
        if z.name() == "FeatureZoneAreaIrregular" {
            return if !edges.is_empty() {
                // The outline of less than the faces.
                Err(Unread::word("EdgeIds"))
            } else if faces.is_empty() {
                Err(Unread::NoItems)
            } else {
                Ok(TargetKind::Area(faces))
            };
        }
        if let Some(c) = may(z, "CurveIds")? {
            return Err(Unread::kind_of(c));
        }
        if !edges.is_empty() {
            // Round an area they are its outline.
            return if z.name().starts_with("FeatureZoneCurve") && faces.is_empty() {
                self.whole_edges(z, &edges)?;
                Ok(TargetKind::Curve(edges))
            } else {
                Err(Unread::word("EdgeIds"))
            };
        }
        self.zone_scale()?;
        // A point and a line lie on a plane whose normal is theirs.
        let normal = || -> R<V3> {
            let f = feature.ok_or(Unread::Missing("FeatureNominalId"))?;
            direction(need(f, "Normal")?)
        };
        // Another normal than the plane's it lies on is another target: as a direction, and by what
        // that moves the farthest point of the shape, at the distance `reach` from its middle.
        let on_plane = |n: V3, digits: f64, reach: f64| -> R<Fit> {
            let Some(e) = feature.map(|f| may(f, "Normal")).transpose()?.flatten() else {
                return Ok(Fit::Same);
            };
            let own = direction(e)?;
            let off = Off::turn(n, own, digits + direction_digits(e)?) * reach;
            let fit = judge(off, ACCURACY);
            if fit == Fit::Not || !agree::along(unit_known(own), unit_known(n)) {
                return Err(Unread::Undecided("Normal"));
            }
            Ok(fit)
        };
        let round = |d: &Document<'t, 'a>| -> R<(V3, f64, V3, Fit)> {
            let (c, diameter, n) = circle(d, z)?;
            let digits = direction_digits(need(need(z, "Circle")?, "Normal")?)?;
            Ok((c, diameter, n, on_plane(n, digits, 0.5 * diameter)?))
        };
        let frame = |origin: V3, n: V3, x: Option<V3>| -> R<Frame> {
            let vec = |v: V3| Vec3::new(v[0], v[1], v[2]);
            // Where nothing says the length direction, any one across the normal.
            let x = x.unwrap_or_else(|| {
                if n[0].abs() < 0.9 {
                    [1.0, 0.0, 0.0]
                } else {
                    [0.0, 1.0, 0.0]
                }
            });
            Frame::new(Point3::new(origin[0], origin[1], origin[2]), vec(n), vec(x))
                .ok_or(Unread::Degenerate)
        };
        // The shape, its frame, how that is what is written, and how its normal is the plane's.
        let (shape, at, name, fit, normal) = match z.name() {
            "FeatureZonePoint" => {
                let p = self.d.point(need(z, "Point")?)?;
                let n = normal()?;
                let at = frame(p, n, None)?;
                let fit = placed::round(&at, p, n, 0.0);
                (TargetShape::Point, at, "Point", fit, Fit::Same)
            }
            "FeatureZoneCurveLine" => {
                let [a, b] = line(self.d, z)?;
                let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                let x = unit(ab).ok_or(Unread::Degenerate)?;
                let length = ab[0] * x[0] + ab[1] * x[1] + ab[2] * x[2];
                let middle = moved(a, x, 0.5 * length);
                // The place of a target is a frame, whose length direction is across its normal:
                // a line that is not would be turned into it at its old length.
                let n = normal()?;
                let across = agree::dot(unit_known(n), between(b, a));
                let at = frame(middle, n, Some(x))?;
                let fit =
                    judge(Off::sure(across), 1e-9 * length).max(placed::line(&at, [a, b], length));
                (TargetShape::Line { length }, at, "Line", fit, Fit::Same)
            }
            "FeatureZoneAreaCircular" => {
                let (c, diameter, n, own) = round(self.d)?;
                let at = frame(c, n, None)?;
                let fit = placed::round(&at, c, n, 0.5 * diameter);
                (TargetShape::Circle { diameter }, at, "Circle", fit, own)
            }
            "FeatureZoneCurveCircular" => {
                let (c, diameter, n, own) = round(self.d)?;
                let at = frame(c, n, None)?;
                let fit = placed::round(&at, c, n, 0.5 * diameter);
                (
                    TargetShape::CircularCurve { diameter },
                    at,
                    "Circle",
                    fit,
                    own,
                )
            }
            "FeatureZoneAreaRectangular" => {
                let r = need(z, "Rectangle")?;
                let (length, width) = (self.d.size(r, "Length")?, self.d.size(r, "Width")?);
                let (along, across) = (need(r, "LengthDirection")?, need(r, "WidthDirection")?);
                let (x, y) = (direction(along)?, direction(across)?);
                if !square(x, y) {
                    return Err(Unread::Undecided("WidthDirection"));
                }
                let corner = self.d.point(need(r, "CornerPoint")?)?;
                let middle = moved(moved(corner, x, 0.5 * length), y, 0.5 * width);
                let n = unit(cross(x, y)).ok_or(Unread::Degenerate)?;
                // Each number of the product has two of the other direction's in it.
                let digits = SQRT_2 * (direction_digits(along)? + direction_digits(across)?);
                let own = on_plane(n, digits, 0.5 * scx_num::fmath::hypot(length, width))?;
                let at = frame(middle, n, Some(x))?;
                let fit = placed::rectangle(&at, corner, [x, y], [length, width]);
                (
                    TargetShape::Rectangle { length, width },
                    at,
                    "Rectangle",
                    fit,
                    own,
                )
            }
            _ => return Err(Unread::kind_of(z)),
        };
        for (name, fit) in [(name, fit), ("Normal", normal)] {
            match fit {
                Fit::Same => {}
                Fit::Open => self.d.note(z, name, Unread::Undecided(name)),
                Fit::Not => return Err(Unread::Undecided(name)),
            }
        }
        Ok(TargetKind::Placed {
            shape,
            at,
            on: match feature {
                // Its own, where it says which of the feature's.
                Some(_) if faces.is_empty() => within,
                _ => faces,
            },
            movable,
        })
    }

    /// Nothing, where the lengths of `FeatureZones` are the part's own for certain. The schema names
    /// `Product` and `Features` as scaled and says nothing of the zones, which lie on the product.
    fn zone_scale(&self) -> R<()> {
        if self.d.units.is_scaled() {
            Err(Unread::Undecided("ScaleCoefficient"))
        } else {
            Ok(())
        }
    }

    /// Whether the line or circle that the zone `z` states beside its `edges` is what they are.
    /// One that is so only to the digits written is named, and points that are not compared are.
    fn whole_edges(&mut self, z: At<'t, 'a>, edges: &[On]) -> R<()> {
        if z.name() == "FeatureZoneCurveIrregular" {
            if let Some(p) = may(z, "CurvePoints")? {
                self.name(z, p.name(), Unread::kind_of(p));
            }
            return Ok(());
        }
        self.zone_scale()?;
        self.d.spend(edges.len())?;
        let mut on = Vec::with_capacity(edges.len());
        for e in edges {
            let body = self.bodies.get(e.body).map(|b| &b.built.body);
            let (Some(body), Item::Edge(id)) = (body, &e.item) else {
                return Err(Unread::NoItems);
            };
            let zone = body.resolution().zone().mm();
            on.push((body.edge(*id).ok_or(Unread::NoItems)?, zone));
        }
        if covers::fit(self.d, z, &on)? == Fit::Open {
            let name = if z.name() == "FeatureZoneCurveLine" {
                "Line"
            } else {
                "Circle"
            };
            self.name(z, name, Unread::Undecided(name));
        }
        Ok(())
    }

    /// The standard the characteristics follow, if it is one a part can state. Any other is named.
    fn standard(&mut self, root: At<'t, 'a>) -> Option<Standard> {
        let c = root.child("Characteristics")?;
        match self.stated(c) {
            Ok(s) => s,
            Err(why) => {
                self.name(c, "FormalStandardId", why);
                None
            }
        }
    }

    fn stated(&mut self, characteristics: At<'t, 'a>) -> R<Option<Standard>> {
        let Some(id) = may(characteristics, "FormalStandardId")? else {
            return Ok(None);
        };
        let s = self.d.follow(id)?;
        if s.name() != "Standard" {
            return Err(Unread::Reference(s.number().ok_or(Unread::Id)?));
        }
        let designator = need(s, "Designator")?.text();
        let organization = need(s, "Organization")?;
        let Some(organization) = may(organization, "StandardsOrganizationEnum")? else {
            // As a part without a standard is written: the element is required.
            return if designator == "not stated" {
                Ok(None)
            } else {
                Err(Unread::word(designator))
            };
        };
        // Written `ASME Y14.5-2009`, `Y14.5 2009`, or `Y14.5` and a year of its own.
        let year = may(s, "Year")?.map_or("", At::text);
        self.d.spend(designator.len() + year.len())?;
        let words = || {
            let split = |c: char| !c.is_ascii_alphanumeric() && c != '.';
            designator.split(split).chain(year.split(split))
        };
        let has = |names: &[&str]| words().any(|w| names.contains(&w));
        // An edition by its year; two years are no edition.
        let is_year = |w: &&str| w.len() == 4 && (w.starts_with("19") || w.starts_with("20"));
        let mut years = words()
            .filter(is_year)
            .filter(|w| w.bytes().all(|c| c.is_ascii_digit()));
        let edition = years.next();
        if years.any(|y| Some(y) != edition) {
            return Err(Unread::Undecided("Year"));
        }
        let y14 = has(&["Y14.5", "Y14.5M"]);
        match (organization.text(), edition) {
            ("ASME", Some("2009")) if y14 => Ok(Some(Standard::Asme2009)),
            ("ASME", Some("1994")) if y14 => Ok(Some(Standard::Asme1994)),
            ("ISO", _) if has(&["1101"]) => Ok(Some(Standard::Iso1101)),
            _ => Err(Unread::word(designator)),
        }
    }
}
