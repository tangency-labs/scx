// Written for solidcorex. Apache-2.0.
//! Surface texture and hardness stated as data, beside the file's own text.
//!
//! The AP242 representations identify the kind of observation. The subset of explicit item
//! names read here is illustrated in the STEP PMI research notes (issue 938). This is a reader
//! for self-described values, not a writing convention. No symbol supplies a missing field.
//!
//! Two shapes are read. In the schema's own (ISO/TS 10303-1110, the rules of the two entities) a
//! texture has one measure or `VALUE_RANGE` for each parameter, by the parameter's name, and a
//! `measuring method`; a hardness has `hardness` and `depth`, `measuring method` and `measuring
//! position`. The other names one parameter and its limits in items of their own.
//!
//! A text is compared by its values alone. What else it says (the lay, the cut-off, the machining
//! allowance, a dwell time the scale does not have) is in the text and in no field.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Instance, Param};
use scx_p21::product::representation_params;

use super::losses::{Room, attributes};
use super::notes::{Budget, Notes, described, is_aspect};
use super::{FileItem, NoteOn, Pmi, Reader, RecordIds, Skip, Skipped, Symbol, Why};

/// One requirement, on all the faces of the named feature.
#[derive(Clone, Debug, PartialEq)]
pub struct Surface<I> {
    /// File faces, or their images after import.
    pub faces: Vec<I>,
    /// What the file says, independent of how its faces are numbered on import.
    pub requirement: Requirement,
}

/// One property-to-representation link. All entity numbers refer to the source file.
#[derive(Clone, Debug, PartialEq)]
pub struct Requirement {
    /// The `PROPERTY_DEFINITION_REPRESENTATION`.
    pub link: u64,
    /// Its `PROPERTY_DEFINITION`.
    pub property: u64,
    /// The feature the property names, if present.
    pub aspect: Option<u64>,
    /// Its texture or hardness representation.
    pub representation: u64,
    /// The values, read from typed items only.
    pub kind: Kind,
    /// The measuring method as stated.
    pub method: Option<String>,
    /// The indication standard.
    pub standard: Option<String>,
    /// Its edition as stated.
    pub edition: Option<String>,
    /// The texts beside the values, as given: the notes on the feature, the descriptive items of
    /// the representation that fill no field, and any other note on the same faces that
    /// contradicts the values.
    pub text: Vec<Indication>,
    /// What could not be established or disagrees.
    pub findings: Vec<Finding>,
}

/// A text beside the values.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Indication {
    /// The note's property, or the descriptive item.
    pub source: u64,
    /// The descriptive item's name, which may be empty; `None` for a note.
    pub name: Option<String>,
    /// The text, a line break between two items of a note.
    pub text: String,
}

/// Dimensional texture parameters or a hardness observation.
#[derive(Clone, Debug, PartialEq)]
pub enum Kind {
    /// Named profile parameters such as Ra, each once.
    Texture(Vec<Texture>),
    /// A number on a hardness scale.
    Hardness(Hardness),
}

/// A texture limit or pair of limits.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Texture {
    /// The parameter's own name.
    pub parameter: Option<String>,
    /// The lower limit, if given.
    pub lower: Option<Length>,
    /// The upper limit, if given.
    pub upper: Option<Length>,
    /// A single value with no assertion about which limit it is.
    pub value: Option<Length>,
}

/// A hardness value is never scaled with the model.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Hardness {
    /// The number as stated, even for an unfamiliar scale.
    pub value: Option<f64>,
    /// The lower limit, where the file states a range.
    pub lower: Option<f64>,
    /// The upper limit, where the file states a range.
    pub upper: Option<f64>,
    /// The name of its scale, with the load and the dwell time where the file writes them there
    /// (`HV30/20`).
    pub scale: Option<String>,
    /// The unit entity and its name, if the number came with a unit. Of the units of a value and
    /// of a range, the one that says more.
    pub unit: Option<(u64, String)>,
    /// The depth of the observation.
    pub depth: Option<Length>,
    /// Where it is measured, as stated.
    pub position: Option<String>,
}

/// A length with both the source and converted readings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Length {
    /// The measure representation item.
    pub item: u64,
    /// The file's number.
    pub value: f64,
    /// The file's length unit.
    pub unit: u64,
    /// The length in millimetres.
    pub mm: f64,
}

/// An observation about a requirement. An item the reader cannot use stays identifiable.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Finding {
    /// An item of unknown role, unreadable value or wrong units, or a relationship of the
    /// representation, such as to a measuring direction.
    Unread(u64),
    /// A second item states the same field. The first is retained.
    Duplicate(u64),
    /// No usable value, or no parameter for a texture value, or a parameter without a value.
    Incomplete,
    /// A lower limit greater than the upper limit.
    ReversedLimits,
    /// A single value outside the limits stated beside it.
    OutsideLimits,
    /// No scale or a scale this reader does not know.
    UnknownScale,
    /// The entity contradicts the typed value: an indication, a unit of another scale, or the
    /// property link of another requirement on the same faces.
    Disagreement(u64),
    /// The indication cannot be compared to the typed value.
    NotCompared(u64),
    /// The room for a file's surface data was used up: not every note on its faces was compared,
    /// or not every relationship of the representation is named.
    Unfinished,
}

const TEXTURE: &str = "SURFACE_TEXTURE_REPRESENTATION";
const HARDNESS: &str = "HARDNESS_REPRESENTATION";
const RANGE: &str = "VALUE_RANGE";

/// The longest name read of an item or unit, in bytes: many records may share one.
const LABEL: usize = 128;

/// Surface observations belong to PMI, even if a property also carries user attributes.
pub(crate) fn is_surface(e: &Instance) -> bool {
    e.has(TEXTURE) || e.has(HARDNESS)
}

/// A hardness scale taken apart.
#[derive(Clone, Debug, PartialEq)]
struct Scale {
    letters: String,
    /// The sign of a Rockwell scale's ball: `W` tungsten carbide, `S` steel.
    ball: Option<char>,
    /// The ball, the load and the dwell time of a Vickers, Knoop or Brinell scale, as far as they
    /// are written.
    conditions: Vec<f64>,
}

impl Scale {
    /// The scales of ISO 6506 (Brinell), 6507 (Vickers), 6508 (Rockwell) and 4545 (Knoop).
    fn parse(name: &str) -> Option<Self> {
        Self::of_words(&name.split_whitespace().collect::<Vec<_>>())
    }

    /// `HV30/20`, or `HV 30/20` with white space of any length after the letters. Any other leaves
    /// open which digits are one number.
    fn of_words(words: &[&str]) -> Option<Self> {
        let (name, conditions) = match *words {
            [name] => (name.to_ascii_uppercase(), None),
            [name, conditions] => (name.to_ascii_uppercase(), Some(conditions)),
            _ => return None,
        };
        for letters in ["HBW", "HV", "HK"] {
            let Some(rest) = name.strip_prefix(letters) else {
                continue;
            };
            let conditions = match conditions {
                None => rest,
                Some(apart) if rest.is_empty() => apart,
                Some(_) => return None,
            };
            let each = conditions.split('/').filter(|_| !conditions.is_empty());
            return Some(Self {
                letters: letters.to_owned(),
                ball: None,
                conditions: each.map(plain).collect::<Option<_>>()?,
            });
        }
        let own = name.strip_prefix("HR").filter(|_| conditions.is_none())?;
        let superficial = ["15", "30", "45"]
            .iter()
            .find_map(|load| own.strip_prefix(load));
        let mut letter = superficial.unwrap_or(own).chars();
        let (scale, ball) = (letter.next()?, letter.next());
        let known = if superficial.is_some() {
            "NTWXY"
        } else {
            "ABCDEFGHK"
        };
        let good = known.contains(scale) && matches!(ball, None | Some('W' | 'S'));
        let signs = ball.map_or(0, char::len_utf8);
        let letters = name.get(..name.len().checked_sub(signs)?)?.to_owned();
        (good && letter.next().is_none()).then_some(Self {
            letters,
            ball,
            conditions: Vec::new(),
        })
    }

    /// Whether the two are one scale; `None` where one says more than the other.
    fn is(&self, other: &Self) -> Option<bool> {
        let balls = self.ball.zip(other.ball).is_none_or(|(a, b)| a == b);
        let mut common = self.conditions.iter().zip(&other.conditions);
        if self.letters != other.letters || !balls || common.any(|(a, b)| !same(*a, *b)) {
            return Some(false);
        }
        let whole = self.ball == other.ball && self.conditions.len() == other.conditions.len();
        whole.then_some(true)
    }

    /// All that the two say of one scale; `None` where they contradict each other.
    fn with(self, other: Self) -> Option<Self> {
        if self.is(&other) == Some(false) {
            return None;
        }
        let longer = self.conditions.len() >= other.conditions.len();
        Some(Self {
            letters: self.letters,
            ball: self.ball.or(other.ball),
            conditions: if longer {
                self.conditions
            } else {
                other.conditions
            },
        })
    }
}

/// A number of digits and at most a point.
fn plain(text: &str) -> Option<f64> {
    let digits = text.bytes().all(|b| b.is_ascii_digit() || b == b'.');
    decimal(text).filter(|_| digits)
}

/// The words of `text` in capitals, one space between two.
fn words(text: &str) -> String {
    let words: Vec<&str> = text.split_whitespace().collect();
    words.join(" ").to_ascii_uppercase()
}

/// Whether two names may be of one hardness scale.
fn compatible(a: &str, b: &str) -> bool {
    let scales = Scale::parse(a).zip(Scale::parse(b));
    words(a) == words(b) || scales.is_some_and(|(a, b)| a.is(&b) != Some(false))
}

/// What follows the profile's letter (R, W or P) in the names of the parameters that are heights
/// (ISO 21920-2, ISO 13565). ISO 1302 and ISO 21920-1 indicate those in micrometres.
const HEIGHTS: [&str; 12] = [
    "a", "q", "z", "t", "p", "v", "c", "x", "k", "pk", "vk", "max",
];

fn is_height(name: &str) -> bool {
    let name = name.trim().to_ascii_lowercase();
    name.strip_prefix(['r', 'w', 'p'])
        .is_some_and(|rest| HEIGHTS.contains(&rest))
}

/// Whether an item's name is a texture parameter that is a length: a height, a spacing or one of
/// the motif parameters.
fn is_parameter(name: &str) -> bool {
    let name = name.trim();
    is_height(name)
        || ["Rsm", "Wsm", "Psm", "AR", "AW", "Wte"]
            .iter()
            .any(|n| name.eq_ignore_ascii_case(n))
}

/// Whether `name` is a standard whose symbols give heights in micrometres, with or without its
/// year and the bodies that took it over (`DIN EN ISO 1302:2002`).
fn is_iso(name: &str) -> bool {
    let name = name.split(':').next().unwrap_or("").to_ascii_uppercase();
    let mut words: Vec<&str> = name.split_whitespace().collect();
    words.reverse();
    match words[..] {
        ["1302" | "21920-1", "ISO", ref by @ ..] => by.len() <= 2,
        _ => false,
    }
}

/// What the comparisons need of a requirement's names, taken from them once: a file's name may be
/// long, and any number of short texts may be held against it. No comparison reads the names.
struct Keys {
    /// Whether the standard is one whose symbols give heights in micrometres.
    iso: bool,
    /// The places in [`Kind::Texture`] of each parameter, by its name in small letters. One stated
    /// in both forms has two.
    parameters: BTreeMap<String, Vec<usize>>,
    /// [`Hardness::whole_scale`].
    scale: Option<Scale>,
    /// The words of the method.
    method: Option<String>,
}

impl Keys {
    fn of(requirement: &Requirement) -> Self {
        let mut parameters = BTreeMap::<_, Vec<usize>>::new();
        let mut scale = None;
        match &requirement.kind {
            Kind::Texture(all) => {
                for (k, t) in all.iter().enumerate() {
                    if let Some(name) = t.parameter.as_deref() {
                        parameters.entry(key(name)).or_default().push(k);
                    }
                }
            }
            Kind::Hardness(h) => scale = h.whole_scale(),
        }
        Self {
            iso: requirement.standard.as_deref().is_some_and(is_iso),
            parameters,
            scale,
            method: requirement.method.as_deref().map(words),
        }
    }

    /// Those of each requirement.
    fn of_all(placed: &[Placed]) -> Vec<Self> {
        placed.iter().map(|(r, _)| Self::of(r)).collect()
    }
}

/// A parameter's name without the space around it, in small letters.
fn key(name: &str) -> String {
    name.trim().to_ascii_lowercase()
}

/// A dimensionless reading and, if its unit names the scale, the unit and its name.
type Reading<'a> = (f64, Option<(u64, &'a str)>);

type Parts = BTreeMap<u64, (Pmi<FileItem>, RecordIds)>;

/// A requirement on its way to its part, or why it is on none.
type Placed = (Requirement, Why<(u64, Vec<FileItem>)>);

/// What a [`Budget`] of this reader ran out of.
fn no_room(why: Skip) -> Skip {
    match why {
        Skip::TooManyNotes => Skip::TooManySurfaces,
        why => why,
    }
}

impl Reader<'_> {
    /// Take each link separately: a representation can be shared by different features.
    pub(super) fn surfaces(
        &self,
        parts: &mut Parts,
        skipped: &mut Vec<Skipped>,
        room: &mut Room,
    ) -> Vec<Requirement> {
        if !self.all.iter().any(|(_, e)| is_surface(e)) {
            return Vec::new();
        }
        let mut related = BTreeMap::<u64, Vec<u64>>::new();
        for (id, e) in self.all.iter() {
            let from = e
                .record("REPRESENTATION_RELATIONSHIP")
                .and_then(|p| p.get(2)?.as_ref_id());
            if let Some(rep) = from.filter(|&r| self.find(r).is_some_and(is_surface)) {
                related.entry(rep).or_default().push(id);
            }
        }
        let mut notes = BTreeMap::<u64, Vec<u64>>::new();
        for (id, aspect) in self.note_properties() {
            if let Some(aspect) = aspect {
                notes.entry(aspect).or_default().push(id);
            }
        }
        let mut links = self.gather_notes(BTreeMap::new());
        let mut placed: Vec<Placed> = Vec::new();
        for (link, e) in self.all.iter() {
            let Some(p) = e.record("PROPERTY_DEFINITION_REPRESENTATION") else {
                continue;
            };
            let Some(representation) = p.get(1).and_then(Param::as_ref_id) else {
                continue;
            };
            let Some(rep) = self.find(representation) else {
                continue;
            };
            let mut leave = |why| {
                skipped.push(Skipped {
                    entity: link,
                    why,
                    lost: Vec::new(),
                });
            };
            let kind = match (rep.has(TEXTURE), rep.has(HARDNESS)) {
                (true, false) => Kind::Texture(vec![Texture::default()]),
                (false, true) => Kind::Hardness(Hardness::default()),
                (false, false) => continue,
                (true, true) => {
                    leave(Skip::Broken);
                    continue;
                }
            };
            let Some(property) = p.first().and_then(Param::as_ref_id) else {
                leave(Skip::Broken);
                continue;
            };
            let definition = self
                .find(property)
                .and_then(|d| d.record("PROPERTY_DEFINITION"));
            let aspect = definition.and_then(|d| d.get(2)?.as_ref_id());
            let mut requirement = Requirement {
                link,
                property,
                aspect,
                representation,
                kind,
                method: None,
                standard: None,
                edition: None,
                text: Vec::new(),
                findings: Vec::new(),
            };
            let read = self.surface_items(rep, &mut requirement, &mut links.budget);
            if let Err(why) = read {
                leave(no_room(why));
                continue;
            }
            requirement.check();
            let faces = self.surface_faces(aspect, room);
            if let Err(why) = &faces {
                leave(why.clone());
            }
            placed.push((requirement, faces));
        }
        // Every value is read before the texts and relationships take of the same room.
        for (requirement, _) in &mut placed {
            self.indications(&notes, &mut links, requirement);
        }
        let keys = Keys::of_all(&placed);
        compare_texts(&mut placed, &keys);
        compare_notes(&mut placed, &keys, parts, &mut links.budget);
        compare_requirements(&mut placed, &keys);
        for (requirement, _) in &mut placed {
            let Some(ids) = related.get(&requirement.representation) else {
                continue;
            };
            if links.budget.take(ids.len(), 0).is_ok() {
                let findings = ids.iter().map(|&id| Finding::Unread(id));
                requirement.findings.extend(findings);
            } else {
                requirement.unfinished();
            }
        }
        let mut unbound = Vec::new();
        for (requirement, faces) in placed {
            let Ok((shape, faces)) = faces else {
                unbound.push(requirement);
                continue;
            };
            let (pmi, ids) = parts.entry(shape).or_default();
            ids.surfaces.push(requirement.link);
            pmi.surfaces.push(Surface { faces, requirement });
        }
        unbound
    }

    /// Adds the notes on the requirement's own feature, `notes` being those of each. In particular
    /// a general note or a symbol on a neighbouring face says nothing of the value.
    fn indications(
        &self,
        notes: &BTreeMap<u64, Vec<u64>>,
        links: &mut Notes,
        requirement: &mut Requirement,
    ) {
        let ids = requirement.aspect.and_then(|a| notes.get(&a));
        for &id in ids.into_iter().flatten() {
            let reps = links.representations.get(&id);
            let reps = reps.map_or(&[][..], Vec::as_slice);
            match self.indication(id, reps, &mut links.budget, requirement) {
                Ok(()) => (),
                Err(Skip::TooManyNotes) => {
                    requirement.unfinished();
                    return;
                }
                Err(_) => requirement.findings.push(Finding::Unread(id)),
            }
        }
    }

    /// Adds the text of the note `id`, whose representations are `reps`.
    fn indication(
        &self,
        id: u64,
        reps: &[u64],
        budget: &mut Budget,
        data: &mut Requirement,
    ) -> Why<()> {
        budget.take(1 + reps.len(), 0)?;
        let mut lines = Vec::new();
        for &rep in reps {
            let items = members(self.get(rep)?)?;
            budget.take(items.len(), 0)?;
            for item in items {
                if let Some((_, text)) = item
                    .as_ref_id()
                    .and_then(|i| self.find(i))
                    .and_then(described)
                {
                    budget.take(0, text.len())?;
                    lines.push(text);
                }
            }
        }
        if !lines.is_empty() {
            data.text.push(Indication {
                source: id,
                name: None,
                text: lines.join("\n"),
            });
        }
        Ok(())
    }

    fn surface_faces(&self, aspect: Option<u64>, room: &mut Room) -> Why<(u64, Vec<FileItem>)> {
        let aspect = aspect.ok_or(Skip::Broken)?;
        // The part itself, a dimension or a tolerance is there, but it is no feature with faces.
        if !is_aspect(self.get(aspect)?) {
            return Err(Skip::NotFaces);
        }
        let shape = self
            .shape(aspect)
            .filter(|&s| self.is_part_shape(s))
            .ok_or(Skip::Broken)?;
        let faces = self.items_on_part(self.part_of(aspect), aspect, room)?;
        if !faces.iter().all(|i| matches!(i, FileItem::Face(_))) {
            return Err(Skip::NotFaces);
        }
        Ok((shape, faces))
    }

    fn surface_items(
        &self,
        rep: &Instance,
        data: &mut Requirement,
        budget: &mut Budget,
    ) -> Why<()> {
        let items = members(rep)?;
        budget.take(items.len(), 0)?;
        for p in items {
            let Some(id) = p.as_ref_id() else {
                data.findings.push(Finding::Unread(data.representation));
                continue;
            };
            let Some(e) = self.find(id) else {
                data.findings.push(Finding::Unread(id));
                continue;
            };
            if let Some((label, text)) = described(e) {
                budget.take(0, label.len().saturating_add(text.len()))?;
                data.description(id, label, text);
                continue;
            }
            let name = attributes(e, "REPRESENTATION_ITEM", 0)
                .first()
                .and_then(Param::as_str)
                .unwrap_or("");
            // Bound even the work on a label shared by many records.
            if name.len() > LABEL {
                data.findings.push(Finding::Unread(id));
                continue;
            }
            let role = name.trim().to_ascii_lowercase();
            let findings = &mut data.findings;
            match &mut data.kind {
                Kind::Texture(all) if is_parameter(name) => {
                    let read = self.named_parameter(id, e, name);
                    let known = |t: &Texture| t.names(name);
                    if let Some(parameter) = read {
                        if all.iter().skip(1).any(known) {
                            findings.push(Finding::Duplicate(id));
                        } else {
                            all.push(parameter);
                        }
                    } else {
                        findings.push(Finding::Unread(id));
                    }
                }
                Kind::Texture(all) => {
                    // The first is the one without a name of its own.
                    let slot = all.first_mut().and_then(|t| match role.as_str() {
                        "lower limit" => Some(&mut t.lower),
                        "upper limit" => Some(&mut t.upper),
                        "value" | "texture value" => Some(&mut t.value),
                        _ => None,
                    });
                    if let Some((slot, length)) = slot.zip(self.surface_length(id)) {
                        set(slot, length, id, findings);
                    } else {
                        findings.push(Finding::Unread(id));
                    }
                }
                Kind::Hardness(h) if role == "depth" => {
                    if let Some(depth) = self.surface_length(id) {
                        set(&mut h.depth, depth, id, findings);
                    } else {
                        findings.push(Finding::Unread(id));
                    }
                }
                Kind::Hardness(h)
                    if matches!(role.as_str(), "hardness" | "hardness value" | "value") =>
                {
                    if e.has(RANGE) {
                        let limits = self.value_range(e).and_then(|[lower, upper]| {
                            let lower = self.hardness_number(lower, self.find(lower)?)?;
                            let upper = self.hardness_number(upper, self.find(upper)?)?;
                            (lower.1 == upper.1).then_some((lower, upper.0))
                        });
                        let Some(((lower, scale), upper)) = limits else {
                            findings.push(Finding::Unread(id));
                            continue;
                        };
                        if h.lower.is_some() || h.upper.is_some() {
                            findings.push(Finding::Duplicate(id));
                            continue;
                        }
                        (h.lower, h.upper) = (Some(lower), Some(upper));
                        h.of_unit(scale, findings);
                        continue;
                    }
                    let Some((number, scale)) = self.hardness_number(id, e) else {
                        findings.push(Finding::Unread(id));
                        continue;
                    };
                    if h.value.is_none() {
                        h.of_unit(scale, findings);
                    }
                    set(&mut h.value, number, id, findings);
                }
                Kind::Hardness(_) => findings.push(Finding::Unread(id)),
            }
        }
        Ok(())
    }

    /// The texture parameter the item `id` is by its own `name`: a value, or both its limits.
    fn named_parameter(&self, id: u64, e: &Instance, name: &str) -> Option<Texture> {
        let mut out = Texture {
            parameter: Some(name.trim().to_owned()),
            ..Texture::default()
        };
        if e.has(RANGE) {
            let [lower, upper] = self.value_range(e)?;
            out.lower = Some(self.surface_length(lower)?);
            out.upper = Some(self.surface_length(upper)?);
        } else {
            out.value = Some(self.surface_length(id)?);
        }
        Some(out)
    }

    /// The two items of a `VALUE_RANGE`, the lower limit first: exactly one of each name, as the
    /// schema has it.
    fn value_range(&self, e: &Instance) -> Option<[u64; 2]> {
        let element = if e.is_complex() {
            e.record("COMPOUND_REPRESENTATION_ITEM")?.first()?
        } else {
            e.params().get(1)?
        };
        let Param::Typed { value, .. } = element else {
            return None;
        };
        let [a, b] = value.as_list()? else {
            return None;
        };
        let (a, b) = (a.as_ref_id()?, b.as_ref_id()?);
        let is = |id: u64, role: &str| {
            let name = attributes(self.find(id)?, "REPRESENTATION_ITEM", 0).first()?;
            // Many ranges may share one limit, as many representations may share an item.
            let name = name.as_str().filter(|name| name.len() <= LABEL)?;
            Some(name.trim().eq_ignore_ascii_case(role))
        };
        let pair = |lower, upper| Some(is(lower, "lower limit")? && is(upper, "upper limit")?);
        if pair(a, b)? {
            Some([a, b])
        } else {
            pair(b, a)?.then_some([b, a])
        }
    }

    fn surface_length(&self, item: u64) -> Option<Length> {
        if !self.find(item)?.has("MEASURE_REPRESENTATION_ITEM") {
            return None;
        }
        let (Param::Typed { value, .. }, unit) = self.measured(item)? else {
            return None;
        };
        if !matches!(value.as_ref(), Param::Real(_) | Param::Int(_)) {
            return None;
        }
        let (mm, _, angle) = self.measure(item).ok()?;
        if angle || mm < 0.0 {
            return None;
        }
        Some(Length {
            item,
            value: value.as_f64()?,
            unit,
            mm,
        })
    }

    fn hardness_number(&self, id: u64, e: &Instance) -> Option<Reading<'_>> {
        if e.has("MEASURE_REPRESENTATION_ITEM") {
            let (raw, unit) = self.measured(id)?;
            let unit_entity = self.find(unit)?;
            // One that is a length or a pressure too is no hardness scale.
            let plain = |r: &str| matches!(r, "CONTEXT_DEPENDENT_UNIT" | "NAMED_UNIT");
            if !unit_entity.records().iter().all(|r| plain(&r.name)) {
                return None;
            }
            let name = unit_entity
                .record("CONTEXT_DEPENDENT_UNIT")?
                .last()?
                .as_str()?;
            return (name.len() <= LABEL && !name.trim().is_empty())
                .then_some((number(raw)?, Some((unit, name))));
        }
        for kind in [
            "VALUE_REPRESENTATION_ITEM",
            "REAL_REPRESENTATION_ITEM",
            "INTEGER_REPRESENTATION_ITEM",
        ] {
            if e.has(kind) {
                let raw = attributes(e, kind, 1)
                    .first()
                    .or_else(|| e.record("LITERAL_NUMBER")?.first())?;
                return Some((number(raw)?, None));
            }
        }
        None
    }
}

fn members(rep: &Instance) -> Why<&[Param]> {
    representation_params(rep)
        .and_then(|p| p.get(1)?.as_list())
        .ok_or(Skip::Broken)
}

fn number(raw: &Param) -> Option<f64> {
    match raw {
        Param::Real(_) | Param::Int(_) => raw.as_f64(),
        Param::Typed { name, value }
            if matches!(
                name.as_str(),
                "NUMERIC_MEASURE" | "COUNT_MEASURE" | "RATIO_MEASURE"
            ) =>
        {
            match value.as_ref() {
                Param::Real(_) | Param::Int(_) => value.as_f64(),
                _ => None,
            }
        }
        _ => None,
    }
}

fn set<T>(slot: &mut Option<T>, value: T, id: u64, findings: &mut Vec<Finding>) {
    if slot.is_some() {
        findings.push(Finding::Duplicate(id));
    } else {
        *slot = Some(value);
    }
}

impl Requirement {
    fn description(&mut self, id: u64, name: &str, text: &str) {
        let role = name.trim().to_ascii_lowercase();
        let slot = match (role.as_str(), &mut self.kind) {
            ("method" | "measuring method" | "measurement method", _) => Some(&mut self.method),
            ("standard" | "indication standard", _) => Some(&mut self.standard),
            ("edition", _) => Some(&mut self.edition),
            ("parameter" | "texture parameter", Kind::Texture(all)) => {
                all.first_mut().map(|t| &mut t.parameter)
            }
            ("scale" | "hardness scale", Kind::Hardness(h)) => Some(&mut h.scale),
            ("measuring position", Kind::Hardness(h)) => Some(&mut h.position),
            _ => None,
        };
        let Some(slot) = slot else {
            self.text.push(Indication {
                source: id,
                name: Some(name.to_owned()),
                text: text.to_owned(),
            });
            return;
        };
        if text.trim().is_empty() {
            self.findings.push(Finding::Unread(id));
        } else {
            set(slot, text.to_owned(), id, &mut self.findings);
        }
    }

    /// What the values say of one another.
    fn check(&mut self) {
        let findings = &mut self.findings;
        match &mut self.kind {
            Kind::Texture(all) => {
                if all.len() > 1 && all.first() == Some(&Texture::default()) {
                    all.remove(0);
                }
                // One parameter in both shapes of the data: neither is taken over the other.
                if let [first, rest @ ..] = &all[..]
                    && let Some(name) = first.parameter.as_deref().map(str::trim)
                    && let Some(again) = rest.iter().find(|t| t.names(name))
                    && let Some(length) = again.value.or(again.upper)
                {
                    findings.push(Finding::Duplicate(length.item));
                }
                for t in &*all {
                    let mm = |l: Option<Length>| l.map(|l| l.mm);
                    let (value, lower, upper) = (mm(t.value), mm(t.lower), mm(t.upper));
                    if t.parameter.is_none() || value.or(lower).or(upper).is_none() {
                        findings.push(Finding::Incomplete);
                    }
                    check_limits(value, lower, upper, findings);
                }
            }
            Kind::Hardness(h) => {
                if h.value.or(h.lower).is_none() {
                    findings.push(Finding::Incomplete);
                }
                check_limits(h.value, h.lower, h.upper, findings);
                if let Some((unit, name)) = &h.unit {
                    let scale = h.scale.get_or_insert_with(|| name.clone());
                    if !compatible(scale, name) {
                        findings.push(Finding::Disagreement(*unit));
                    }
                }
                if h.scale.as_deref().and_then(Scale::parse).is_none() {
                    findings.push(Finding::UnknownScale);
                }
            }
        }
    }

    /// Notes once that not everything about it was gone through.
    fn unfinished(&mut self) {
        if !self.findings.contains(&Finding::Unfinished) {
            self.findings.push(Finding::Unfinished);
        }
    }

    /// Whether `text` says the same; `None` where that is not certain. `keys` are its own.
    fn agrees(&self, keys: &Keys, text: &str) -> Option<bool> {
        match &self.kind {
            Kind::Texture(all) => texture_agrees(all, keys, text),
            Kind::Hardness(h) => every(
                text.lines()
                    .filter(|l| !l.trim().is_empty())
                    .map(|l| h.agrees(keys.scale.as_ref(), l)),
            ),
        }
    }

    /// Whether `other` gives another value for the same quantity, taken the same way. `keys` are
    /// those of the two.
    fn contradicts(&self, other: &Self, keys: [&Keys; 2]) -> bool {
        let differ = |a: Option<f64>, b: Option<f64>| a.zip(b).is_some_and(|(a, b)| !same(a, b));
        let mm = |l: Option<Length>| l.map(|l| l.mm);
        match (&self.kind, &other.kind) {
            (Kind::Texture(a), Kind::Texture(b)) => {
                let [of_a, of_b] = keys.map(|k| &k.parameters);
                of_a.iter().any(|(name, at)| {
                    let again = of_b.get(name).into_iter().flatten();
                    let again: Vec<_> = again.filter_map(|&k| b.get(k)).collect();
                    at.iter().filter_map(|&k| a.get(k)).any(|a| {
                        again.iter().any(|b| {
                            differ(mm(a.value), mm(b.value))
                                || differ(mm(a.lower), mm(b.lower))
                                || differ(mm(a.upper), mm(b.upper))
                        })
                    })
                })
            }
            (Kind::Hardness(a), Kind::Hardness(b)) => {
                let [of_a, of_b] = keys.map(|k| k.scale.as_ref());
                let one = of_a.zip(of_b).and_then(|(a, b)| a.is(b)) == Some(true);
                let depth = match (a.depth, b.depth) {
                    (None, None) => true,
                    (Some(a), Some(b)) => same(a.mm, b.mm),
                    _ => false,
                };
                one && depth
                    && a.position == b.position
                    && (differ(a.value, b.value)
                        || differ(a.lower, b.lower)
                        || differ(a.upper, b.upper))
            }
            _ => false,
        }
    }
}

fn check_limits(
    value: Option<f64>,
    lower: Option<f64>,
    upper: Option<f64>,
    findings: &mut Vec<Finding>,
) {
    if lower.zip(upper).is_some_and(|(lo, hi)| lo > hi) {
        findings.push(Finding::ReversedLimits);
    } else if let Some(v) = value
        && (lower.is_some_and(|lo| v < lo && !same(v, lo))
            || upper.is_some_and(|hi| v > hi && !same(v, hi)))
    {
        findings.push(Finding::OutsideLimits);
    }
}

/// Compares each requirement with its own texts. One feature may have two requirements and a note
/// for each: a note that agrees with one of them is not held against another of that feature. A
/// descriptive item is part of its representation, so it is held against that one, whatever other
/// representation has it too.
fn compare_texts(placed: &mut [Placed], keys: &[Keys]) {
    let mut agreed = BTreeSet::new();
    let mut said = Vec::with_capacity(placed.len());
    for ((requirement, _), keys) in placed.iter().zip(keys) {
        let mut answers = Vec::with_capacity(requirement.text.len());
        for text in &requirement.text {
            let answer = requirement.agrees(keys, &text.text);
            let note = text.name.is_none();
            if note && answer == Some(true) {
                agreed.insert((requirement.aspect, text.source));
            }
            answers.push((text.source, note, answer));
        }
        said.push(answers);
    }
    for ((requirement, _), answers) in placed.iter_mut().zip(said) {
        for (source, note, answer) in answers {
            let elsewhere = note && agreed.contains(&(requirement.aspect, source));
            if answer == Some(true) || elsewhere {
                continue;
            }
            requirement.findings.push(match answer {
                Some(false) => Finding::Disagreement(source),
                _ => Finding::NotCompared(source),
            });
        }
    }
}

/// The faces in one order, to find the requirements and notes on the same ones.
fn on_faces(shape: u64, faces: &[FileItem]) -> (u64, Vec<FileItem>) {
    let mut faces = faces.to_vec();
    faces.sort_unstable();
    faces.dedup();
    (shape, faces)
}

/// The requirements on each set of faces.
fn by_faces(placed: &[Placed]) -> BTreeMap<(u64, Vec<FileItem>), Vec<usize>> {
    let mut out = BTreeMap::<_, Vec<usize>>::new();
    for (k, (_, on)) in placed.iter().enumerate() {
        if let Ok((shape, faces)) = on {
            out.entry(on_faces(*shape, faces)).or_default().push(k);
        }
    }
    out
}

/// Compares the requirements with the notes that are on the same faces by another feature, as
/// systems write that give each annotation one. Only one that contradicts is added: any other may
/// be about something else, as may one that agrees with any requirement on these faces.
///
/// Each requirement a note comes to is counted in `budget` first. Where that has no room nothing
/// more is compared, and the requirements on the faces of the notes left are marked, each once.
fn compare_notes(placed: &mut [Placed], keys: &[Keys], parts: &Parts, budget: &mut Budget) {
    // The notes on a requirement's own feature are compared already.
    let mut own = BTreeSet::new();
    for (k, (requirement, _)) in placed.iter().enumerate() {
        let notes = requirement.text.iter().filter(|i| i.name.is_none());
        own.extend(notes.map(|i| (k, i.source)));
    }
    let mut by_faces = by_faces(placed);
    let mut full = false;
    for (&shape, (pmi, ids)) in parts {
        for (note, &source) in pmi.notes.iter().zip(&ids.notes) {
            let NoteOn::Items(items) = &note.on else {
                continue;
            };
            let on = on_faces(shape, items);
            let Some(at) = by_faces.get(&on) else {
                continue;
            };
            let text = note.text();
            full = full
                || budget
                    .take(at.len(), text.len().saturating_mul(at.len()))
                    .is_err();
            if full {
                for k in by_faces.remove(&on).into_iter().flatten() {
                    if let Some((r, _)) = placed.get_mut(k) {
                        r.unfinished();
                    }
                }
                continue;
            }
            let says = |&k: &usize| placed.get(k)?.0.agrees(keys.get(k)?, &text);
            let answers: Vec<_> = at.iter().map(says).collect();
            if answers.contains(&Some(true)) {
                continue;
            }
            for (&k, agrees) in at.iter().zip(answers) {
                if agrees == Some(false)
                    && !own.contains(&(k, source))
                    && let Some((r, _)) = placed.get_mut(k)
                {
                    r.findings.push(Finding::Disagreement(source));
                    r.text.push(Indication {
                        source,
                        name: None,
                        text: text.clone(),
                    });
                }
            }
        }
    }
}

/// How many requirements on the same faces each one is compared with, the nearest before it.
const NEAR: usize = 16;

/// Finds two requirements on the same faces that contradict each other. Two methods may well give
/// two values, so only those by one method are compared.
fn compare_requirements(placed: &mut [Placed], keys: &[Keys]) {
    let mut found = Vec::new();
    for at in by_faces(placed).into_values() {
        for (n, &b) in at.iter().enumerate() {
            for &a in at.iter().take(n).rev().take(NEAR) {
                let (Some((x, _)), Some((y, _))) = (placed.get(a), placed.get(b)) else {
                    continue;
                };
                let (Some(of_x), Some(of_y)) = (keys.get(a), keys.get(b)) else {
                    continue;
                };
                if x.representation != y.representation
                    && of_x.method == of_y.method
                    && x.contradicts(y, [of_x, of_y])
                {
                    found.extend([(a, y.link), (b, x.link)]);
                }
            }
        }
    }
    for (k, link) in found {
        if let Some((r, _)) = placed.get_mut(k) {
            r.findings.push(Finding::Disagreement(link));
        }
    }
}

/// Only the rounding of the two unit conversions is allowed here.
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 4.0 * f64::EPSILON * a.abs().max(b.abs())
}

fn decimal(text: &str) -> Option<f64> {
    text.parse::<f64>().ok().filter(|v| v.is_finite())
}

/// Whether all agree; one that does not is enough for `Some(false)`, and one that cannot be told,
/// or none at all, leaves the rest uncertain.
fn every(answers: impl IntoIterator<Item = Option<bool>>) -> Option<bool> {
    let (mut any, mut unsure) = (false, false);
    for answer in answers {
        match answer {
            Some(false) => return Some(false),
            Some(true) => any = true,
            None => unsure = true,
        }
    }
    (any && !unsure).then_some(true)
}

/// Compares what a text gives for each parameter with the typed values. Text never supplies a
/// typed value, and a line of it that is not understood leaves the answer open.
fn texture_agrees(all: &[Texture], keys: &Keys, text: &str) -> Option<bool> {
    let mut lines: Vec<Option<(String, f64)>> = Vec::new();
    if let Ok(Symbol::Surface(symbol)) = Symbol::parse(text) {
        // The symbol carries no unit. Only use the ISO convention when stated, and for heights.
        if !keys.iso {
            return None;
        }
        for line in symbol.values() {
            lines.push(match line {
                // A lay alone says nothing of a value.
                Some(p) if p.name.is_empty() => continue,
                Some(p) if is_height(&p.name) => p.value.map(|v| (p.name, v * 0.001)),
                _ => None,
            });
        }
    } else {
        let written = text.lines().filter(|l| !l.trim().is_empty());
        lines.extend(written.map(parameter_line));
    }
    let mut said = BTreeMap::<String, Vec<f64>>::new();
    let mut unsure = false;
    for line in lines {
        match line {
            Some((name, mm)) => said.entry(name.to_ascii_lowercase()).or_default().push(mm),
            None => unsure = true,
        }
    }
    let answers = said.iter().map(|(name, mm)| {
        let first = keys.parameters.get(name.trim())?.first()?;
        all.get(*first)?.is_said(mm)
    });
    every(answers.chain(unsure.then_some(None)))
}

/// `Ra 0.8 µm` and nothing else.
fn parameter_line(line: &str) -> Option<(String, f64)> {
    let mut words = line.split_whitespace();
    let name = words.next()?;
    let value = decimal(words.next()?)?;
    let mm = match words.next()? {
        "mm" => value,
        "\u{b5}m" | "\u{3bc}m" | "um" => value * 0.001,
        _ => return None,
    };
    words.next().is_none().then(|| (name.to_owned(), mm))
}

impl Texture {
    /// Whether it is the parameter `name`.
    fn names(&self, name: &str) -> bool {
        let own = self.parameter.as_deref();
        own.is_some_and(|p| p.trim().eq_ignore_ascii_case(name.trim()))
    }

    /// Compares with the values a text gives this parameter, in mm. One is the upper limit where
    /// no other is said, and says nothing about a separate lower one; two are both limits.
    fn is_said(&self, mm: &[f64]) -> Option<bool> {
        let of = |l: Option<Length>| l.map(|l| l.mm);
        match (mm, of(self.value), of(self.lower), of(self.upper)) {
            (&[said], Some(value), _, None) => Some(same(said, value)),
            (&[said], None, _, Some(upper)) => Some(same(said, upper)),
            (&[said], Some(value), _, Some(upper)) => {
                let (a, b) = (same(said, value), same(said, upper));
                (a == b).then_some(a)
            }
            (&[a, b], None, Some(lower), Some(upper)) => {
                Some(same(a.min(b), lower) && same(a.max(b), upper))
            }
            _ => None,
        }
    }
}

impl Hardness {
    /// Keeps the unit that names the scale. A value and a range may each have one.
    fn of_unit(&mut self, scale: Option<(u64, &str)>, findings: &mut Vec<Finding>) {
        let Some((unit, name)) = scale else {
            return;
        };
        if let Some((_, known)) = &self.unit {
            if !compatible(known, name) {
                findings.push(Finding::Disagreement(unit));
                return;
            }
            let known = Scale::parse(known);
            let both = known.clone().zip(Scale::parse(name));
            if both.and_then(|(a, b)| a.with(b)) == known {
                return;
            }
        }
        self.unit = Some((unit, name.to_owned()));
    }

    /// The scale with what its name and the unit's say together; `None` where either is unknown or
    /// they contradict each other.
    fn whole_scale(&self) -> Option<Scale> {
        let named = Scale::parse(self.scale.as_deref()?)?;
        match &self.unit {
            Some((_, unit)) => named.with(Scale::parse(unit)?),
            None => Some(named),
        }
    }

    /// Compares one line: `60 HRC`, `HRC 60`, or `640 HV 30/20` with the load and the dwell time.
    /// `whole` is [`Self::whole_scale`].
    fn agrees(&self, whole: Option<&Scale>, line: &str) -> Option<bool> {
        let parts: Vec<&str> = line.split_whitespace().collect();
        let (value, said) = match parts[..] {
            [value, ref scale @ ..] if let Some(v) = decimal(value) => (v, Scale::of_words(scale)?),
            // In `HV 30` the number may be the load.
            [scale, value] if words(scale).starts_with("HR") => {
                (decimal(value)?, Scale::parse(scale)?)
            }
            _ => return None,
        };
        let one = said.is(whole?);
        if one == Some(false) {
            return one;
        }
        let equal = match (self.value, self.lower, self.upper) {
            (Some(typed), _, _) => same(value, typed),
            (None, Some(lo), Some(hi)) if value < lo || value > hi => false,
            _ => return None,
        };
        if equal { one } else { Some(false) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pmi::Note;

    /// The hardness 640 HV30/20 on the first face, by the feature 1.
    fn requirement(link: u64) -> Placed {
        let requirement = Requirement {
            link,
            property: link,
            aspect: Some(1),
            representation: link,
            kind: Kind::Hardness(Hardness {
                value: Some(640.0),
                scale: Some("HV30/20".to_owned()),
                ..Hardness::default()
            }),
            method: None,
            standard: None,
            edition: None,
            text: Vec::new(),
            findings: Vec::new(),
        };
        (requirement, Ok((9, vec![FileItem::Face(5)])))
    }

    /// 50 requirements and 1,000 notes on one face, with room for two notes: those are compared
    /// (100 visits, counted), and then each requirement is marked once (50 more).
    #[test]
    fn notes_past_the_room_mark_each_requirement_once() {
        let mut placed: Vec<Placed> = (0..50).map(requirement).collect();
        let mut parts = Parts::new();
        let (pmi, ids) = parts.entry(9).or_default();
        for k in 0..1000 {
            let on = NoteOn::Items(vec![FileItem::Face(5)]);
            pmi.notes.push(Note::new("600 HV30/20", on));
            ids.notes.push(1000 + k);
        }
        let mut budget = Budget::of(120, 1 << 20);
        let keys = Keys::of_all(&placed);
        compare_notes(&mut placed, &keys, &parts, &mut budget);
        assert_eq!(budget.left().0, 20);
        for (r, _) in &placed {
            let expected = [
                Finding::Disagreement(1000),
                Finding::Disagreement(1001),
                Finding::Unfinished,
            ];
            assert_eq!(r.findings, expected);
            assert_eq!(r.text.len(), 2);
        }
    }

    /// Each kind with names of 100,000 bytes, held against 10,000 short items, one item of 10,000
    /// lines, 100 notes by another feature and 20 requirements like it. Once the keys are there the
    /// names are exchanged for others that contradict all of it: the same findings show that each
    /// name was taken apart for its key and never again.
    #[test]
    fn a_long_name_is_taken_apart_once_for_all_texts() {
        const LONG: usize = 100_000;
        const LINES: usize = 10_000;
        let far = " ".repeat(LONG);
        let hardness = Kind::Hardness(Hardness {
            value: Some(640.0),
            scale: Some(format!("HV{far}30/20")),
            ..Hardness::default()
        });
        let length = Length {
            item: 7,
            value: 0.8,
            unit: 8,
            mm: 0.8,
        };
        let texture = Kind::Texture(vec![Texture {
            parameter: Some(format!("Ra{far}")),
            value: Some(length),
            ..Texture::default()
        }]);
        // The symbol has no unit: it is right by the standard.
        let symbol = r"SRFMRR\w\w\wTURN\wRa 800";
        for (kind, right, too, wrong) in [
            (hardness, "640 HV30/20", "640 HV 30/20", "600 HV30/20"),
            (texture, "Ra 0.8 mm", symbol, "Ra 0.6 mm"),
        ] {
            let mut placed: Vec<Placed> = (0..20).map(requirement).collect();
            for (r, _) in &mut placed {
                r.kind = kind.clone();
                r.standard = Some(format!("ISO{far}1302"));
                r.method = Some(format!("one{far}method"));
            }
            let item = |source, text: String| Indication {
                source,
                name: Some("indication".to_owned()),
                text,
            };
            let own = &mut placed[0].0.text;
            own.extend((0..10_000).map(|k| item(k, right.to_owned())));
            own.push(item(10_000, vec![right; LINES].join("\n")));
            own.push(item(10_001, wrong.to_owned()));
            own.push(item(10_002, too.to_owned()));
            let mut parts = Parts::new();
            let (pmi, ids) = parts.entry(9).or_default();
            for k in 0..100 {
                let on = NoteOn::Items(vec![FileItem::Face(5)]);
                pmi.notes.push(Note::new(wrong, on));
                ids.notes.push(20_000 + k);
            }

            let keys = Keys::of_all(&placed);
            for (r, _) in &mut placed {
                match &mut r.kind {
                    Kind::Hardness(h) => h.scale = Some("HRC".to_owned()),
                    Kind::Texture(all) => all[0].parameter = Some("Rz".to_owned()),
                }
                r.standard = None;
                r.method = Some(format!("method {}", r.link));
            }
            // One that differs, to be found by the keys of the scale, the parameter and the method.
            match &mut placed[19].0.kind {
                Kind::Hardness(h) => h.value = Some(500.0),
                Kind::Texture(all) => all[0].value = Some(Length { mm: 0.5, ..length }),
            }
            compare_texts(&mut placed, &keys);
            compare_notes(
                &mut placed,
                &keys,
                &parts,
                &mut Budget::of(1 << 20, 1 << 20),
            );
            compare_requirements(&mut placed, &keys);

            let notes = (0..100).map(|k| Finding::Disagreement(20_000 + k));
            // A parameter has two limits at most, so 10,000 values of one are not compared.
            let many = matches!(kind, Kind::Texture(_)).then_some(Finding::NotCompared(10_000));
            let mut expected = Vec::from_iter(many);
            expected.push(Finding::Disagreement(10_001));
            expected.extend(notes.clone());
            assert_eq!(placed[0].0.findings, expected, "{right}");
            assert!(
                placed[1].0.findings.iter().copied().eq(notes.clone()),
                "{right}"
            );
            let other = notes.chain([Finding::Disagreement(19)]);
            assert!(placed[18].0.findings.iter().copied().eq(other), "{right}");
        }
    }

    #[test]
    fn a_scale_is_read_by_its_words() {
        let scale = |text: &str| Scale::parse(text);
        for (a, b, expected) in [
            ("HV30/20", "hv 30.0/20", Some(true)),
            ("HV30/20", "HV30", None),
            ("HV30/20", "HV3", Some(false)),
            ("HBW 5/750", "HBW5/750", Some(true)),
            ("HRB", "HRBW", None),
            ("HRBS", "HRBW", Some(false)),
            ("HR30W", "HR30WS", None),
            ("HR30N", "HR15N", Some(false)),
        ] {
            let (a, b) = (scale(a).unwrap(), scale(b).unwrap());
            assert_eq!(a.is(&b), expected, "{a:?} {b:?}");
            assert_eq!(b.is(&a), expected, "{a:?} {b:?}");
        }
        for text in [
            "HV 3 0/20",
            "HV3 0/20",
            "HV30/",
            "HV-30",
            "HV30/20s",
            "HR",
            "HRZ",
            "HRCC",
            "HRBWW",
            "HRC 60",
            "",
        ] {
            assert_eq!(scale(text), None, "{text}");
        }
    }
}
