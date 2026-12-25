// Written for solidcorex. Apache-2.0.
//! The writer.

mod document;
mod element;
mod feature;
mod geometry;
mod model;
mod requirements;
mod xml;

use scx_brep::op::Cx;
use scx_brep::{Brep, Entity};
use scx_step::pmi::{Location, On, Pmi, Record, Size};
use scx_step::write::Provenance;

use crate::error::QifError;
use crate::time::is_date_time;
use crate::uuid::Uuid;
pub(crate) use document::PERSISTENT_ID;
use model::{Ids, Model};
pub(crate) use xml::is_character;

/// The unit a document states its lengths in. Angles are in radians with either.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum LengthUnit {
    /// Millimetres, the kernel's own: every length is written as it is.
    #[default]
    Millimetre,
    /// Inches of 25.4 mm. A length divided by that and multiplied again is the same but for the
    /// rounding of its last digits.
    Inch,
}

impl LengthUnit {
    /// The length `mm` in this unit.
    const fn of_mm(self, mm: f64) -> f64 {
        match self {
            Self::Millimetre => mm,
            Self::Inch => mm / 25.4,
        }
    }

    /// Its name and what it is of a metre.
    const fn stated(self) -> (&'static str, &'static str) {
        match self {
            Self::Millimetre => ("mm", "0.001"),
            Self::Inch => ("inch", "0.0254"),
        }
    }
}

/// Who and what made the document, and when (`Header` and `Version`), and the unit of its
/// lengths. An empty text is left out, except the application's name, which is then `solidcorex`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct Header {
    /// The application that writes.
    pub application: String,
    /// Its author.
    pub author: String,
    /// The author's organization.
    pub organization: String,
    /// What the document is.
    pub description: String,
    /// When it was made, an `xs:dateTime` such as `2026-12-24T20:54:44Z`. The writer reads no
    /// clock.
    pub created: String,
    /// What its lengths are in: all of them, the geometry's and the requirements'.
    pub unit: LengthUnit,
}

impl Header {
    /// A header that names the application `name`.
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            application: name.into(),
            ..Self::default()
        }
    }

    /// This header with its author and their organization.
    #[must_use]
    pub fn by(mut self, author: impl Into<String>, organization: impl Into<String>) -> Self {
        self.author = author.into();
        self.organization = organization.into();
        self
    }

    /// This header with what the document is.
    #[must_use]
    pub fn describing(mut self, description: impl Into<String>) -> Self {
        self.description = description.into();
        self
    }

    /// This header with when the document was made ([`Header::created`]).
    #[must_use]
    pub fn at(mut self, created: impl Into<String>) -> Self {
        self.created = created.into();
        self
    }

    /// This header with the unit of the document's lengths.
    #[must_use]
    pub const fn in_unit(mut self, unit: LengthUnit) -> Self {
        self.unit = unit;
        self
    }
}

/// A part: its name, its identifier and its bodies.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct Part<'a> {
    /// Its name.
    pub name: &'a str,
    /// Its persistent identifier (`UUID`).
    pub uuid: Option<Uuid>,
    /// Its number (`ModelNumber`) and version; an empty one is left out.
    pub number: &'a str,
    /// Its version.
    pub version: &'a str,
    /// Its bodies.
    pub bodies: Vec<Body<'a>>,
    /// What is required of it.
    pub requirements: Requirements,
}

impl<'a> Part<'a> {
    /// The part `name` made of `bodies`.
    #[must_use]
    pub const fn new(name: &'a str, bodies: Vec<Body<'a>>) -> Self {
        Self {
            name,
            uuid: None,
            number: "",
            version: "",
            bodies,
            requirements: Requirements::new(),
        }
    }

    /// This part with what is required of it.
    #[must_use]
    pub fn requiring(mut self, requirements: Requirements) -> Self {
        self.requirements = requirements;
        self
    }

    /// This part with its persistent identifier.
    #[must_use]
    pub fn identified(mut self, uuid: Uuid) -> Self {
        self.uuid = Some(uuid);
        self
    }

    /// This part with its number and version.
    #[must_use]
    pub const fn numbered(mut self, number: &'a str, version: &'a str) -> Self {
        self.number = number;
        self.version = version;
        self
    }
}

/// What is required of a part: its PMI, on items of its bodies as `scx-step` names them, so the
/// same records go into a STEP and a QIF file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Requirements {
    /// The datums, dimensions, tolerances and datum targets.
    pub pmi: Pmi<On>,
    /// The designators and identifiers of the records that have one, each record once.
    pub marks: Vec<Mark>,
}

impl Requirements {
    /// None.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            pmi: Pmi {
                standard: None,
                datums: Vec::new(),
                dimensions: Vec::new(),
                tolerances: Vec::new(),
                targets: Vec::new(),
            },
            marks: Vec::new(),
        }
    }
}

/// How others name a requirement: the number in its balloon and its persistent identifier,
/// which measured results refer to it by.
#[derive(Clone, Debug, PartialEq)]
pub struct Mark {
    /// The record of [`Requirements::pmi`].
    pub record: Record,
    /// Its designator (`12`), for a dimension or tolerance. An empty one is written as the
    /// characteristic's place in the document, since QIF has no identifier without one.
    pub designator: String,
    /// Its persistent identifier.
    pub uuid: Option<Uuid>,
}

/// Why a requirement is not in the document: QIF has no element for it, or for a part of it
/// without which it would say something else.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Omission {
    /// A size QIF has no characteristic for: those of a torus.
    Size(Size),
    /// A distance that is not measured straight, or to a side of a circular feature.
    Location(Location),
    /// An ISO 286 class on anything but a diameter.
    Fit,
    /// A material modifier on a kind of tolerance that has none in QIF.
    Material,
    /// A zone shape the kind of tolerance does not have in QIF, or one that is not known.
    Zone,
    /// Datums on a form tolerance.
    Datums,
    /// A line profile that is not on circles or arcs in one plane: QIF asks for the plane the
    /// profile is taken in, and the record does not say it.
    SectionPlane,
    /// Frames under a frame that are not QIF's composite segments: of another kind, on other
    /// items, more than one below a frame, or too many.
    Composite,
    /// A datum target that is not a placed shape, an area of faces, or one straight or
    /// circular edge.
    Target,
}

/// A body of a part.
#[derive(Clone, Copy, Debug)]
pub struct Body<'a> {
    /// Its name.
    pub name: &'a str,
    /// The body, written as it is.
    pub body: &'a Brep,
    /// The identifiers of its entities, those that have one.
    pub identifiers: &'a [Identified],
}

impl<'a> Body<'a> {
    /// `body` named `name`, without identifiers.
    #[must_use]
    pub const fn new(name: &'a str, body: &'a Brep) -> Self {
        Self {
            name,
            body,
            identifiers: &[],
        }
    }

    /// This body with the identifiers of its entities.
    #[must_use]
    pub const fn identified(mut self, identifiers: &'a [Identified]) -> Self {
        self.identifiers = identifiers;
        self
    }
}

/// An entity's persistent identifier. One identifier may stand on several entities, such as the
/// halves of a hole's cylinder.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Identified {
    /// The face, edge, vertex or shell; a solid region stands for its `Body`.
    pub entity: Entity,
    /// Its identifier.
    pub uuid: Uuid,
}

/// The number (`id`) an entity has in the document, which other documents refer to it by
/// together with the document's [`Uuid`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EntityId {
    /// The index of its body in [`Part::bodies`].
    pub body: usize,
    /// The entity.
    pub entity: Entity,
    /// Its number.
    pub id: u32,
}

/// A written document. The text comes out only with what in it is not certified
/// ([`Written::into_parts`]), as from the other writers.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
#[must_use = "a written document says whether its bodies are certified: take it with into_parts"]
pub struct Written {
    text: String,
    provenance: Provenance,
    /// Every entity written and its number, in the order of the numbers. An entity on the
    /// boundary of two solids is written for each and comes twice.
    pub entities: Vec<EntityId>,
    /// The entities with an identifier that is not in the document, because QIF has no element
    /// for them: a collapsed edge, a region without material, and what only those use.
    pub unwritten: Vec<(usize, Entity)>,
    /// Every requirement written and its number: a datum's definition, a datum target, and for
    /// a dimension or tolerance its characteristic's nominal.
    pub requirements: Vec<(Record, u32)>,
    /// The requirements that are not in the document, and why.
    pub omitted: Vec<(Record, Omission)>,
}

impl Written {
    /// The text and what in it is not certified.
    pub fn into_parts(self) -> (String, Provenance) {
        (self.text, self.provenance)
    }

    /// What in the text is not certified.
    #[must_use]
    pub const fn provenance(&self) -> &Provenance {
        &self.provenance
    }
}

/// `part` as a QIF 3.0 document with the identifier `document` (its `QPId`), in the header's unit
/// of length and radians.
///
/// - Numbers are decimal text, the shortest that reads back as the same value.
/// - A persistent identifier of an entity is an attribute named `PersistentId`
///   (`AttributeQPId`): the topology types have no element for one. The part's is its `UUID`.
/// - A body that is not certified is written and says so: in the header's `Description`, after
///   the caller's, in the lines [`Provenance::read`] reads back.
/// - The text depends on the arguments alone.
///
/// `cx` serves the volume sign that tells a solid's outer shell from its voids'.
///
/// # Errors
///
/// [`QifError::Nothing`] when no body has a face; [`QifError::Body`] for a body that does not
/// write: a shell of wires or lone vertices, a surface or curve with no form here (a procedural
/// surface, a torus that meets itself, a parabola or hyperbola), or a value that is not finite;
/// [`QifError::NoSuchEntity`] and [`QifError::TwoIdentifiers`] for a wrong list of identifiers;
/// [`QifError::Requirement`] for a requirement that is wrong in itself or on an item that is not
/// written; [`QifError::Time`] and [`QifError::Text`] for text the document cannot hold.
pub fn write(
    document: &Uuid,
    header: &Header,
    part: &Part<'_>,
    cx: &mut Cx<'_>,
) -> Result<Written, QifError> {
    if !header.created.is_empty() && !is_date_time(&header.created) {
        return Err(QifError::Time(header.created.clone()));
    }
    let mut ids = Ids::default();
    let mut model = Model::default();
    let mut provenance = Provenance::default();
    let part_id = ids.next()?;
    for (k, body) in part.bodies.iter().enumerate() {
        let before = model.values();
        model::add(&mut model, &mut ids, k, body, cx)?;
        provenance.mark_body(body.body);
        if !model.is_finite_after(&before) {
            return Err(QifError::Body {
                body: k,
                cause: scx_step::write::BodyCause::NotFinite,
            });
        }
    }
    if model.faces.is_empty() {
        return Err(QifError::Nothing);
    }
    let sections = requirements::sections(&model, &mut ids, &part.requirements)?;
    let text = document::document(&document::Document {
        uuid: document,
        header,
        notes: &provenance.lines(),
        part,
        part_id,
        id_max: ids.max(),
        model: &model,
        requirements: &sections,
    })?;
    let unwritten = unwritten(part, &model.entities);
    Ok(Written {
        text,
        provenance,
        entities: model.entities,
        unwritten,
        requirements: sections.numbers,
        omitted: sections.omitted,
    })
}

/// The identified entities that `written` does not have.
fn unwritten(part: &Part<'_>, written: &[EntityId]) -> Vec<(usize, Entity)> {
    let written: std::collections::BTreeSet<(usize, Entity)> =
        written.iter().map(|e| (e.body, e.entity)).collect();
    part.bodies
        .iter()
        .enumerate()
        .flat_map(|(k, b)| b.identifiers.iter().map(move |i| (k, i.entity)))
        .filter(|at| !written.contains(at))
        .collect()
}
