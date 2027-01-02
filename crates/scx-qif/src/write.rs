// Written for solidcorex. Apache-2.0.
//! The writer.

mod document;
mod element;
mod feature;
mod geometry;
mod limits;
mod model;
mod requirements;
mod xml;

use scx_brep::op::Cx;
use scx_brep::{Brep, Entity};
use scx_step::pmi::{On, Pmi, Record};
use scx_step::write::Provenance;

use crate::error::{LeftOut, LostIdentifier, LostRequirement, NoElement, Omission, QifError};
use crate::time::is_date_time;
use crate::uuid::Uuid;
pub(crate) use document::PERSISTENT_ID;
use model::{Ids, Model};
pub(crate) use requirements::is_fit;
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

    /// The bound `mm` in this unit, never below it: a rounded quotient could be.
    fn bound_of_mm(self, mm: f64) -> f64 {
        match self {
            Self::Millimetre => mm,
            Self::Inch if mm > 0.0 => (mm / 25.4).next_up(),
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
    /// The datums, dimensions, tolerances and datum targets; its other records are left out by
    /// name ([`Omission::Kind`]).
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
                on_targets: Vec::new(),
                notes: Vec::new(),
                general: Vec::new(),
                overall: Vec::new(),
                unspecified: Vec::new(),
                surfaces: Vec::new(),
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

/// A written document. The text comes out only with what in it is not certified and what was
/// left out of it ([`Written::into_parts`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
#[must_use = "a written document says whether its bodies are certified: take it with into_parts"]
pub struct Written {
    text: String,
    provenance: Provenance,
    left_out: LeftOut,
    /// Every entity written and its number, in the order of the numbers. An entity on the
    /// boundary of two solids is written for each and comes twice.
    pub entities: Vec<EntityId>,
    /// Every requirement written and its number: a datum's definition, a datum target, and for
    /// a dimension or tolerance its characteristic's nominal.
    pub requirements: Vec<(Record, u32)>,
}

impl Written {
    /// The text, what in it is not certified, and what was left out of it.
    pub fn into_parts(self) -> (String, Provenance, LeftOut) {
        (self.text, self.provenance, self.left_out)
    }

    /// What was left out of the text, to be read before it is saved.
    #[must_use]
    pub const fn left_out(&self) -> &LeftOut {
        &self.left_out
    }

    /// This document, if nothing was left out of it.
    ///
    /// # Errors
    ///
    /// [`QifError::LeftOut`] with the list otherwise.
    pub fn refusing_left_out(self) -> Result<Self, QifError> {
        if self.left_out.is_empty() {
            Ok(self)
        } else {
            Err(QifError::LeftOut(self.left_out))
        }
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
/// - Numbers are decimal text, the shortest that reads back as the same value; a spline's
///   knots and weights and a curve's domain have every digit, so that a trim is where it is
///   among the knots for a reader of any precision.
/// - A persistent identifier of an entity is an attribute named `PersistentId`
///   (`AttributeQPId`): the topology types have no element for one. The part's is its `UUID`.
/// - A body that is not certified is written and says so: in the header's `Description`, after
///   the caller's, in the lines [`Provenance::read`] reads back.
/// - An identifier whose entity QIF has no element for is left out and listed
///   ([`Written::left_out`]), and so is a requirement that QIF cannot say, that is wrong in
///   itself, or that would say something else without another left out ([`Omission`]).
///   [`Written::refusing_left_out`] refuses instead. The shape is written whole or not at all.
/// - A tolerance in inches allows no less than the one given: where its rounded numbers would, a
///   limit is moved outward by a few units of their last digit.
/// - The text depends on the arguments alone.
///
/// `cx` serves the volume sign that tells a solid's outer shell from its voids', and its stop
/// ends the work.
///
/// # Errors
///
/// [`QifError::Nothing`] when no body has a face; [`QifError::Body`] for a body that does not
/// write: a shell of wires or lone vertices, a surface or curve with no form here (a procedural
/// surface, a torus that meets itself, a parabola or hyperbola), or a value that is not finite;
/// [`QifError::NoSuchEntity`] and [`QifError::TwoIdentifiers`] for a wrong list of identifiers;
/// [`QifError::NoSuchRecord`] and [`QifError::MarkedTwice`] for a wrong list of marks;
/// [`QifError::Time`] and [`QifError::Text`] for text the document cannot hold;
/// [`QifError::Cancelled`] once the stop is set.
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
        model::add(&mut model, &mut ids, k, body, header.unit, cx)?;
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
    let sections =
        requirements::sections(&model, &mut ids, &part.requirements, header.unit, cx.stop)?;
    let text = document::document(&document::Document {
        stop: cx.stop,
        uuid: document,
        header,
        notes: &provenance.lines(),
        part,
        part_id,
        id_max: ids.max(),
        model: &model,
        requirements: &sections,
    })?;
    let left_out = left_out(part, &model.entities, sections.left_out);
    Ok(Written {
        text,
        provenance,
        left_out,
        entities: model.entities,
        requirements: sections.numbers,
    })
}

/// The identifiers of entities that `written` does not have, and `requirements`.
fn left_out(part: &Part<'_>, written: &[EntityId], requirements: Vec<LostRequirement>) -> LeftOut {
    let written: std::collections::BTreeSet<(usize, Entity)> =
        written.iter().map(|e| (e.body, e.entity)).collect();
    let lost = part.bodies.iter().enumerate().flat_map(|(body, b)| {
        let given = b.identifiers.iter().map(|i| i.entity);
        given.map(move |entity| (body, entity))
    });
    LeftOut {
        requirements,
        identifiers: lost
            .filter(|at| !written.contains(at))
            .map(|(body, entity)| LostIdentifier {
                body,
                entity,
                why: match entity {
                    Entity::Region(_) => NoElement::NoMaterial,
                    Entity::Vertex(_) => NoElement::OnlyCollapsed,
                    Entity::Edge(_) => NoElement::Collapsed,
                    // Every face is written or its body refused.
                    Entity::Shell(_) | Entity::Face(_) => NoElement::OtherShell,
                },
            })
            .collect(),
    }
}
