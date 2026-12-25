// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6.3, §64).
//! The writer: bodies and assemblies as an ISO 10303-21 file, AP242.
//!
//! - **One context per document.** Every shape representation is in one geometric
//!   representation context, in millimetres, radians and steradians. Its distance uncertainty is
//!   the document's resolution ([`ContextUncertainty::Resolution`]), the accuracy the kernel
//!   promises everywhere; a reader that sews with it sews the file as the kernel does.
//! - **Per-entity accuracies.** ISO 10303-42 has no tolerance on an edge or a vertex. An entity
//!   whose recorded accuracy is worse than the resolution is written as it is and listed in
//!   [`Written::accuracies`] with its entity id; the read of this crate certifies the gap again
//!   and records it, so a round trip keeps the accuracy. For a reader that sews with the
//!   context's number alone, [`ContextUncertainty::Loosest`] writes the coarsest accuracy in the
//!   document instead, which states less than the kernel knows.
//! - **Validation properties** (volume, area, centroid of each part) are written when
//!   [`scx_mass`] gives them within the accuracy asked ([`WriteOptions::validation`]).
//! - **Parts and assemblies.** A [`Part`] has bodies and placed children; the root part's
//!   tree is written as products, next-assembly-usage occurrences and placements.
//! - **Colours and layers.** A [`Body`]'s colour styles its solids and surface model, its
//!   faces' own colours style their faces (`STYLED_ITEM`s gathered in one
//!   `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`), and bodies on one layer name,
//!   in any part, share one `PRESENTATION_LAYER_ASSIGNMENT` (the pin's
//!   `solidcore_step::write::product`; [`crate::presentation`] reads them back).
//!
//! - **Provenance** (research 105 §5.3, PF3480). A body carrying sampled, deferred or decided
//!   records, or nets with no proved bound, is written as any other, and the write says so:
//!   [`Written::into_parts`] hands back the file with its [`Provenance`], and the file's
//!   `FILE_DESCRIPTION` ends with `not certified: ..` lines, one per group and at most 256
//!   characters each ([`Provenance::lines`]), that a reader gives back ([`Provenance::read`]).
//!   A certified body's file is unchanged.
//!
//! Faces are written as [`topology`] says; nothing is approximated. What the file has no form
//! for is a typed [`WriteError`].

mod error;
pub mod geometry;
mod pmi;
mod provenance;
mod style;
mod topology;
mod validation;

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, Entity, FaceId, VertexId};
use scx_mass::{MassError, RelAccuracy};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_p21::exchange::{Exchange, FileDescription, FileName, Header, Instance, Param, Record};
use scx_p21::part42::geom::Placement;
use scx_p21::part42::write as p42;
use scx_p21::{P21Error, Writer};

use crate::pmi::{On, Pmi};

pub use error::{BodyCause, PmiCause, Unwritable, WriteError};
pub use provenance::{Provenance, STEP_LINE, Unreadable};
pub use style::{BadColour, Colour, style};
pub use topology::{Layout, Piece, layout, sheet};
pub use validation::Validation;

use topology::Fault;

/// The deepest assembly written: a tree with more levels is refused as recursive.
pub const MAX_LEVELS: usize = 65;

/// What the context's distance uncertainty states.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum ContextUncertainty {
    /// The document's resolution: the accuracy the kernel keeps everywhere.
    #[default]
    Resolution,
    /// The coarsest of the resolution, every body's own and every recorded edge and vertex
    /// accuracy: for a reader that sews with this number and nothing else.
    Loosest,
}

/// What the caller decides about a write. Every field starts at the default of the file the
/// kernel stands behind.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct WriteOptions {
    /// The `FILE_NAME` record's fields.
    pub file_name: FileName,
    /// The `FILE_DESCRIPTION` lines.
    pub description: Vec<String>,
    /// What the context's uncertainty states.
    pub uncertainty: ContextUncertainty,
    /// The accuracy the validation properties are measured at; `None` writes none.
    pub validation: Option<RelAccuracy>,
    /// The names the `ADVANCED_FACE`s are written with; a face given none, or an empty one,
    /// is unnamed. Where a face is named twice the last name stands.
    pub face_names: Vec<FaceName>,
}

/// The name of one face of one body of one part, for its `ADVANCED_FACE`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FaceName {
    /// The index of the part in the list of parts.
    pub part: usize,
    /// The index of the body in the part's bodies.
    pub body: usize,
    /// The face.
    pub face: FaceId,
    /// Its name.
    pub name: String,
}

impl Default for WriteOptions {
    fn default() -> Self {
        Self {
            file_name: FileName::default(),
            description: Vec::new(),
            uncertainty: ContextUncertainty::default(),
            validation: RelAccuracy::new(1e-6).ok(),
            face_names: Vec::new(),
        }
    }
}

impl WriteOptions {
    /// These options with no validation properties.
    #[must_use]
    pub fn without_validation(mut self) -> Self {
        self.validation = None;
        self
    }

    /// These options with the context stating `uncertainty`.
    #[must_use]
    pub fn stating(mut self, uncertainty: ContextUncertainty) -> Self {
        self.uncertainty = uncertainty;
        self
    }

    /// These options with `names` for the faces they name.
    #[must_use]
    pub fn naming_faces(mut self, names: impl IntoIterator<Item = FaceName>) -> Self {
        self.face_names.extend(names);
        self
    }

    /// These options with the file's name, the part-21 `FILE_NAME` name.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.file_name.name = name.into();
        self
    }
}

/// A named body of a part, in the part's frame, with how it looks.
///
/// The look serves SolidCraft's STEP export (`crates/kernel/src/step_out.rs`, `export_body`:
/// the body's colour, its faces' own colours and its layer; the pin's
/// `solidcore_step::write::product::ExportBody`).
#[derive(Clone, Copy, Debug)]
pub struct Body<'a> {
    /// The name of its solids and surface model.
    pub name: &'a str,
    /// The body, written as it is.
    pub body: &'a Brep,
    /// The colour of the whole body (its solids and surface model), if it has one.
    pub colour: Option<&'a Colour>,
    /// Faces with colours of their own. A face the body does not have is refused
    /// ([`BodyCause::NotItsFace`]).
    pub faces: &'a [(FaceId, Colour)],
    /// The presentation layer the body is on, blank for none: the bodies on one layer name, in
    /// any part, are assigned to one `PRESENTATION_LAYER_ASSIGNMENT` of that name.
    pub layer: &'a str,
    /// The body's physical material, if the file is to state one ([`Material`]).
    pub material: Option<&'a Material>,
}

/// A physical material as a STEP file states it: its name and its density (the pin's
/// `solidcore_step::write::product::Material`, #25702).
///
/// It is written as the CAx-IF's recommended practices for material identification and density
/// give it ("material as property", their section 4): a `PROPERTY_DEFINITION` named
/// `material property` for its name, whose representation holds a
/// `DESCRIPTIVE_REPRESENTATION_ITEM` (the material's id and name), and one for its density, whose
/// representation holds a `MEASURE_REPRESENTATION_ITEM` named `density measure`, a
/// `POSITIVE_RATIO_MEASURE` in grams per cubic centimetre (a `DERIVED_UNIT` of the gram and the
/// centimetre). Both are properties of the part's `PRODUCT_DEFINITION` when every body of the
/// part that is written has the same material; otherwise each body with a material has them on a
/// `SHAPE_ASPECT` of the part's shape that its solids and surface model represent. A body with no
/// material writes none of this. [`crate::material::read`] reads them back.
#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    /// The material's name, written as both the id and the name of its
    /// `DESCRIPTIVE_REPRESENTATION_ITEM`.
    pub name: String,
    /// Its density in grams per cubic centimetre: a finite number above 0, anything else is
    /// refused ([`BodyCause::Density`]).
    pub density: f64,
}

impl<'a> Body<'a> {
    /// `body` named `name`, with no colour, on no layer and with no material.
    #[must_use]
    pub const fn new(name: &'a str, body: &'a Brep) -> Self {
        Self {
            name,
            body,
            colour: None,
            faces: &[],
            layer: "",
            material: None,
        }
    }
}

/// A child of a part: another part, placed.
#[derive(Clone, Debug)]
pub struct Child<'a> {
    /// The index of the child in the list of parts.
    pub part: usize,
    /// Where the child's frame stands in the parent's. A frame is orthonormal and right-handed,
    /// so a placement is always rigid.
    pub placement: Frame,
    /// The occurrence's name; `<part name>:<n>` when blank.
    pub name: &'a str,
}

/// A part or assembly: its own bodies and its placed children.
#[derive(Clone, Debug, Default)]
pub struct Part<'a> {
    /// The product's name (`PRODUCT.name`); `Part` when blank.
    pub name: &'a str,
    /// The part number (`PRODUCT.id`), written as given; empty: none. A part number is also
    /// written as a `part_number` property of the definition, which tells a reader it was
    /// given, not made from the name (the pin's `solidcore_step::write::product`).
    pub part_number: &'a str,
    /// The revision (`PRODUCT_DEFINITION_FORMATION.id`), written as given; empty: none.
    pub revision: &'a str,
    /// Its own bodies.
    pub bodies: Vec<Body<'a>>,
    /// Its placed children.
    pub children: Vec<Child<'a>>,
    /// Its semantic PMI ([`crate::pmi`]) on its bodies' items, written after its
    /// representations. A record that does not write refuses the whole file
    /// ([`WriteError::Pmi`]); the empty default writes nothing.
    pub pmi: Pmi<On>,
}

/// An entity whose accuracy is worse than the document's resolution.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EntityAccuracy {
    /// The written `EDGE_CURVE`, `VERTEX_POINT` or `ADVANCED_FACE`.
    pub entity: u64,
    /// Its recorded accuracy, mm.
    pub accuracy: f64,
}

/// The file a write gives.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct File {
    /// The file as an exchange structure.
    pub exchange: Exchange,
    /// The file as text.
    pub text: String,
}

/// What a write gives. The file comes out only with what in it is not certified
/// ([`Written::into_parts`], research 105 §5.3): a sampled, deferred or decided body is written,
/// and says so.
#[derive(Clone, Debug)]
#[non_exhaustive]
#[must_use = "a written body says whether it is certified: take its provenance with into_parts"]
pub struct Written {
    /// The file.
    file: File,
    /// What in the file is not certified; empty for a certified body, whose file has no
    /// `not certified` line.
    provenance: Provenance,
    /// The distance uncertainty the context states, mm.
    pub uncertainty: f64,
    /// Each face written and its `ADVANCED_FACE`, by part and body in the input's order.
    pub faces: Vec<Vec<Vec<(FaceId, u64)>>>,
    /// Each edge written and its `EDGE_CURVE`, by part and body.
    /// A whole sphere's seam is not among them unless the part's PMI is on it or on an end of
    /// it: the face is bounded by a pole instead.
    pub edges: Vec<Vec<Vec<(EdgeId, u64)>>>,
    /// Each vertex written and its `VERTEX_POINT`, by part and body.
    pub vertices: Vec<Vec<Vec<(VertexId, u64)>>>,
    /// The edges, vertices and procedural faces (their nets' gaps, PF1477) written whose
    /// accuracy is worse than the resolution.
    pub accuracies: Vec<EntityAccuracy>,
    /// The validation properties written, one per part with a body.
    pub validation: Vec<Validation>,
    /// The parts whose validation properties are not written, and why.
    pub omitted: Vec<(usize, Omitted)>,
    /// [`Owed::ScxRetry`] where scx's own integration retry (PF1222) made a face's or edge's
    /// figure in a PMI element's validation property, as [`Validation::owed`] does for the
    /// part's.
    pub pmi_owed: Option<Owed>,
}

impl Written {
    /// The file and what in it is not certified: the only way to the file.
    pub fn into_parts(self) -> (File, Provenance) {
        (self.file, self.provenance)
    }

    /// What in the file is not certified.
    #[must_use]
    pub const fn provenance(&self) -> &Provenance {
        &self.provenance
    }
}

/// Why a part's validation properties are not written.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Omitted {
    /// The mass integrals failed.
    Mass(MassError),
    /// They ran, and their error estimates are past the accuracy asked, or are no bounds
    /// ([`Validation::area_owed`], [`Validation::gaps_proved`]): the values (with their
    /// estimates) are here, and none is written.
    Inexact(Validation),
    /// A PMI record's affected area or curve length (RP 4.1 §10.1.2) is not written: the
    /// integrator refused a face or edge it names, or its estimate is past the accuracy asked or
    /// no bound (`None`). The record's other figures are written.
    Affected {
        /// The record.
        record: crate::pmi::Record,
        /// The integrator's refusal, if it refused.
        error: Option<MassError>,
    },
}

fn s(text: &str) -> Param {
    Param::Str(text.to_owned())
}

fn r(id: u64) -> Param {
    Param::Ref(id)
}

fn refs(ids: &[u64]) -> Param {
    Param::List(ids.iter().map(|i| r(*i)).collect())
}

/// The `part_number` property of definition `d`: a part number the writer was given, so a
/// reader can tell one that reads like a name (`Body-1`) from a name older writers wrote as the
/// id too (the pin's `solidcore_step::write::product`).
fn part_number_property(
    w: &mut Writer,
    d: u64,
    part_number: &str,
    ctx: u64,
) -> Result<(), P21Error> {
    let property = w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION",
        vec![s("part_number"), s(""), r(d)],
    ))?;
    let item = w.add_distinct(Instance::simple(
        "DESCRIPTIVE_REPRESENTATION_ITEM",
        vec![s(""), s(part_number)],
    ))?;
    let rep = w.add_distinct(Instance::simple(
        "REPRESENTATION",
        vec![s(""), refs(&[item]), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION_REPRESENTATION",
        vec![r(property), r(rep)],
    ))?;
    Ok(())
}

fn product_name(p: &Part<'_>) -> String {
    if p.name.trim().is_empty() {
        "Part".to_owned()
    } else {
        p.name.to_owned()
    }
}

/// The parts the root reaches, in index order; `Err` for a bad child or a cycle.
fn reached(parts: &[Part<'_>], root: usize) -> Result<Vec<bool>, WriteError> {
    #[derive(Clone, Copy, PartialEq)]
    enum Mark {
        New,
        OnPath,
        Done,
    }
    fn walk(
        parts: &[Part<'_>],
        marks: &mut [Mark],
        p: usize,
        level: usize,
    ) -> Result<(), WriteError> {
        if level >= MAX_LEVELS {
            return Err(WriteError::Recursive);
        }
        match marks.get(p).copied() {
            Some(Mark::OnPath) => return Err(WriteError::Recursive),
            Some(Mark::Done) => return Ok(()),
            _ => {}
        }
        if let Some(m) = marks.get_mut(p) {
            *m = Mark::OnPath;
        }
        for c in parts.get(p).map_or(&[][..], |x| x.children.as_slice()) {
            if c.part >= parts.len() {
                return Err(WriteError::BadReference { part: p });
            }
            walk(parts, marks, c.part, level + 1)?;
        }
        if let Some(m) = marks.get_mut(p) {
            *m = Mark::Done;
        }
        Ok(())
    }
    let mut marks = vec![Mark::New; parts.len()];
    walk(parts, &mut marks, root, 0)?;
    Ok(marks.iter().map(|m| *m == Mark::Done).collect())
}

/// A geometric representation context in millimetres, radians and steradians that states
/// `uncertainty` mm as its distance accuracy.
fn context(w: &mut Writer, units: [u64; 3], uncertainty: f64) -> Result<u64, P21Error> {
    let unc = w.add_distinct(Instance::simple(
        "UNCERTAINTY_MEASURE_WITH_UNIT",
        vec![
            Param::typed("LENGTH_MEASURE", Param::Real(uncertainty)),
            r(units[0]),
            s("distance_accuracy_value"),
            s("confusion accuracy"),
        ],
    ))?;
    w.add_distinct(Instance::complex(vec![
        Record::new("GEOMETRIC_REPRESENTATION_CONTEXT", vec![Param::Int(3)]),
        Record::new("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT", vec![refs(&[unc])]),
        Record::new("GLOBAL_UNIT_ASSIGNED_CONTEXT", vec![refs(&units)]),
        Record::new(
            "REPRESENTATION_CONTEXT",
            vec![s("Context #1"), s("3D Context with UNIT and UNCERTAINTY")],
        ),
    ]))
}

/// The millimetre, shared: the one every context and derived unit names.
pub(crate) fn millimetre(w: &mut Writer) -> Result<u64, P21Error> {
    w.add(Instance::complex(vec![
        Record::new("LENGTH_UNIT", vec![]),
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new(
            "SI_UNIT",
            vec![Param::Enum("MILLI".into()), Param::Enum("METRE".into())],
        ),
    ]))
}

fn units(w: &mut Writer) -> Result<[u64; 3], P21Error> {
    let mm = millimetre(w)?;
    let rad = w.add(Instance::complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("PLANE_ANGLE_UNIT", vec![]),
        Record::new("SI_UNIT", vec![Param::Unset, Param::Enum("RADIAN".into())]),
    ]))?;
    let sr = w.add(Instance::complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new(
            "SI_UNIT",
            vec![Param::Unset, Param::Enum("STERADIAN".into())],
        ),
        Record::new("SOLID_ANGLE_UNIT", vec![]),
    ]))?;
    Ok([mm, rad, sr])
}

/// The material `m` as the properties of `of` (a part's `PRODUCT_DEFINITION` or a
/// `SHAPE_ASPECT`): its name and its density in grams per cubic centimetre, the unit written once
/// into `unit` (the pin's `material_property`). Their representations are in the context `ctx`.
fn material_property(
    w: &mut Writer,
    unit: &mut Option<u64>,
    of: u64,
    m: &Material,
    ctx: u64,
) -> Result<(), P21Error> {
    let unit = if let Some(u) = *unit {
        u
    } else {
        let gram = w.add(Instance::complex(vec![
            Record::new("MASS_UNIT", vec![]),
            Record::new("NAMED_UNIT", vec![Param::Derived]),
            Record::new("SI_UNIT", vec![Param::Unset, Param::Enum("GRAM".into())]),
        ]))?;
        let cm = w.add(Instance::complex(vec![
            Record::new("LENGTH_UNIT", vec![]),
            Record::new("NAMED_UNIT", vec![Param::Derived]),
            Record::new(
                "SI_UNIT",
                vec![Param::Enum("CENTI".into()), Param::Enum("METRE".into())],
            ),
        ]))?;
        let per_gram = w.add_distinct(Instance::simple(
            "DERIVED_UNIT_ELEMENT",
            vec![r(gram), Param::Real(1.0)],
        ))?;
        let per_cm = w.add_distinct(Instance::simple(
            "DERIVED_UNIT_ELEMENT",
            vec![r(cm), Param::Real(-3.0)],
        ))?;
        let u = w.add_distinct(Instance::simple(
            "DERIVED_UNIT",
            vec![refs(&[per_gram, per_cm])],
        ))?;
        *unit = Some(u);
        u
    };
    let named = w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION",
        vec![s("material property"), s("material name"), r(of)],
    ))?;
    let item = w.add_distinct(Instance::simple(
        "DESCRIPTIVE_REPRESENTATION_ITEM",
        vec![s(&m.name), s(&m.name)],
    ))?;
    let rep = w.add_distinct(Instance::simple(
        "REPRESENTATION",
        vec![s("material name"), refs(&[item]), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION_REPRESENTATION",
        vec![r(named), r(rep)],
    ))?;
    let density = w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION",
        vec![s("material property"), s("density"), r(of)],
    ))?;
    let measure = Param::typed("POSITIVE_RATIO_MEASURE", Param::Real(m.density));
    let item = w.add_distinct(Instance::simple(
        "MEASURE_REPRESENTATION_ITEM",
        vec![s("density measure"), measure, r(unit)],
    ))?;
    let rep = w.add_distinct(Instance::simple(
        "REPRESENTATION",
        vec![s("density"), refs(&[item]), r(ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION_REPRESENTATION",
        vec![r(density), r(rep)],
    ))?;
    Ok(())
}

/// A placement as its own `AXIS2_PLACEMENT_3D` named `name` (an item of its representation, so never
/// shared with an equal one).
fn axis_item(w: &mut Writer, name: &str, f: &Frame) -> Result<u64, P21Error> {
    let o = p42::point(w, geometry::pt(f.origin()))?;
    let z = p42::direction(w, geometry::arr(*f.z()))?;
    let x = p42::direction(w, geometry::arr(*f.x()))?;
    w.add_distinct(Instance::simple(
        "AXIS2_PLACEMENT_3D",
        vec![s(name), r(o), r(z), r(x)],
    ))
}

/// The coarsest accuracy of `b`'s edges and vertices and its own resolution, mm.
fn loosest(b: &Brep) -> f64 {
    let acc = |a: Option<&scx_num::cert::Recorded>| a.map_or(0.0, |r| r.acc.length().mm());
    b.edges()
        .map(|e| acc(e.accuracy()))
        .chain(b.vertices().map(|v| acc(v.accuracy())))
        .fold(b.resolution().zone().mm(), f64::max)
}

/// Writes the part tree under `root` as one AP242 file.
///
/// `cx` gives the document (its resolution is the context's uncertainty), the budget, the stop
/// flag and the memo the validation properties' mass integrals use.
///
/// # Errors
///
/// [`WriteError`]: nothing to write, a bad child or a cycle, a body the file has no form for
/// (a procedural surface, a shell of wires), or an instance the exchange structure refuses.
#[allow(clippy::too_many_lines)]
pub fn write(
    parts: &[Part<'_>],
    root: usize,
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Written, WriteError> {
    if root >= parts.len() {
        return Err(WriteError::Nothing);
    }
    let reach = reached(parts, root)?;
    let order: Vec<usize> = (0..parts.len())
        .filter(|&i| reach.get(i).copied().unwrap_or(false))
        .collect();
    if !order
        .iter()
        .filter_map(|&i| parts.get(i))
        .flat_map(|p| &p.bodies)
        .any(|b| b.body.faces().len() > 0)
    {
        return Err(WriteError::Nothing);
    }
    // A material's density is refused before anything is written (the pin's
    // `ExportError::Material`).
    for &pi in &order {
        for (bi, b) in parts
            .get(pi)
            .map_or(&[][..], |p| p.bodies.as_slice())
            .iter()
            .enumerate()
        {
            if b.material
                .is_some_and(|m| !(m.density.is_finite() && m.density > 0.0))
            {
                return Err(WriteError::Body {
                    part: pi,
                    body: bi,
                    cause: BodyCause::Density,
                });
            }
        }
    }
    let zone = cx.doc.resolution().zone().mm();
    let uncertainty = match opts.uncertainty {
        ContextUncertainty::Resolution => zone,
        ContextUncertainty::Loosest => order
            .iter()
            .filter_map(|&i| parts.get(i))
            .flat_map(|p| &p.bodies)
            .map(|b| loosest(b.body))
            .fold(zone, f64::max),
    };
    let face_names: BTreeMap<(usize, usize, FaceId), &str> = opts
        .face_names
        .iter()
        .map(|n| ((n.part, n.body, n.face), n.name.as_str()))
        .collect();
    let mut w = Writer::new();
    let app = w.add_distinct(Instance::simple(
        "APPLICATION_CONTEXT",
        vec![s("managed model based 3d engineering")],
    ))?;
    w.add_distinct(Instance::simple(
        "APPLICATION_PROTOCOL_DEFINITION",
        vec![
            s("international standard"),
            s("ap242_managed_model_based_3d_engineering"),
            Param::Int(2014),
            r(app),
        ],
    ))?;
    let pctx = w.add_distinct(Instance::simple(
        "PRODUCT_CONTEXT",
        vec![s(""), r(app), s("mechanical")],
    ))?;
    let pdctx = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION_CONTEXT",
        vec![s("part definition"), r(app), s("design")],
    ))?;
    let unit_ids = units(&mut w)?;
    let ctx = context(&mut w, unit_ids, uncertainty)?;
    let origin = p42::placement(
        &mut w,
        &Placement {
            origin: [0.0; 3],
            axis: Some([0.0, 0.0, 1.0]),
            ref_direction: Some([1.0, 0.0, 0.0]),
        },
    )?;
    // Placements of children inside each parent, made before the parent's representation.
    let mut placements: BTreeMap<usize, Vec<u64>> = BTreeMap::new();
    for &pi in &order {
        for c in parts.get(pi).map_or(&[][..], |p| p.children.as_slice()) {
            let a = axis_item(&mut w, "", &c.placement)?;
            placements.entry(pi).or_default().push(a);
        }
    }
    let n = parts.len();
    let mut out = Written {
        file: File {
            exchange: Exchange::default(),
            text: String::new(),
        },
        provenance: Provenance::default(),
        uncertainty,
        faces: vec![Vec::new(); n],
        edges: vec![Vec::new(); n],
        vertices: vec![Vec::new(); n],
        accuracies: Vec::new(),
        validation: Vec::new(),
        omitted: Vec::new(),
        pmi_owed: None,
    };
    let (mut pd, mut shape_rep, mut pds_of) = (vec![0u64; n], vec![0u64; n], vec![0u64; n]);
    let mut products = Vec::new();
    let mut styled: Vec<u64> = Vec::new();
    let mut layers: Vec<(&str, Vec<u64>)> = Vec::new();
    // The density unit, written with the first material.
    let mut density_unit: Option<u64> = None;
    for &pi in &order {
        let Some(p) = parts.get(pi) else { continue };
        let name = product_name(p);
        let prod = w.add_distinct(Instance::simple(
            "PRODUCT",
            vec![s(p.part_number), s(&name), s(""), refs(&[pctx])],
        ))?;
        products.push(prod);
        let pdf = w.add_distinct(Instance::simple(
            "PRODUCT_DEFINITION_FORMATION",
            vec![s(p.revision), s(""), r(prod)],
        ))?;
        let d = w.add_distinct(Instance::simple(
            "PRODUCT_DEFINITION",
            vec![s("design"), s(""), r(pdf), r(pdctx)],
        ))?;
        let pds = w.add_distinct(Instance::simple(
            "PRODUCT_DEFINITION_SHAPE",
            vec![s(""), s(""), r(d)],
        ))?;
        if !p.part_number.is_empty() {
            part_number_property(&mut w, d, p.part_number, ctx)?;
        }
        let mut items = vec![origin];
        items.extend(placements.get(&pi).into_iter().flatten().copied());
        let srep = w.add_distinct(Instance::simple(
            "SHAPE_REPRESENTATION",
            vec![s(&name), refs(&items), r(ctx)],
        ))?;
        w.add_distinct(Instance::simple(
            "SHAPE_DEFINITION_REPRESENTATION",
            vec![r(pds), r(srep)],
        ))?;
        for slot in [(&mut pd, d), (&mut shape_rep, srep), (&mut pds_of, pds)] {
            if let Some(x) = slot.0.get_mut(pi) {
                *x = slot.1;
            }
        }
        let (mut solids, mut sheets) = (Vec::new(), Vec::new());
        let mut sheets_from: Vec<Option<u64>> = Vec::with_capacity(p.bodies.len());
        // Each written body's material and items, for its material property.
        let mut materials: Vec<(Option<&Material>, &str, Vec<u64>)> = Vec::new();
        for (bi, b) in p.bodies.iter().enumerate() {
            let mut budget = cx.budget();
            let face_name = |f: FaceId| {
                face_names
                    .get(&(pi, bi, f))
                    .map_or_else(String::new, |n| (*n).to_owned())
            };
            let named = pmi::named(&p.pmi, bi);
            let written = topology::body(
                &mut w,
                b.body,
                b.name,
                &face_name,
                &named,
                &mut budget,
                cx.stop,
            )
            .map_err(|f| match f {
                Fault::Body(cause) => WriteError::Body {
                    part: pi,
                    body: bi,
                    cause,
                },
                Fault::Exchange(e) => e.into(),
            })?;
            let items: Vec<u64> = written
                .solids
                .iter()
                .copied()
                .chain(written.sheets)
                .chain(written.closed)
                .collect();
            if let Some(c) = b.colour {
                for &item in &items {
                    styled.push(style(&mut w, item, c)?);
                }
            }
            for (f, c) in b.faces {
                let not_its = || WriteError::Body {
                    part: pi,
                    body: bi,
                    cause: BodyCause::NotItsFace {
                        at: Entity::Face(*f),
                    },
                };
                b.body.face(*f).ok_or_else(not_its)?;
                // A face no shell uses is not written, so it has nothing to style (as the pin).
                if let Some(&(_, id)) = written.faces.iter().find(|x| x.0 == *f) {
                    styled.push(style(&mut w, id, c)?);
                }
            }
            if !items.is_empty() {
                materials.push((b.material, b.name, items.clone()));
            }
            let layer = b.layer.trim();
            if !layer.is_empty() && !items.is_empty() {
                match layers.iter_mut().find(|(name, _)| *name == layer) {
                    Some((_, assigned)) => assigned.extend(&items),
                    None => layers.push((layer, items.clone())),
                }
            }
            sheets_from.push(written.sheets_from);
            solids.extend(written.solids.iter().copied());
            sheets.extend(written.sheets.into_iter().chain(written.closed));
            let bad = |a: Option<f64>| a.filter(|a| *a > zone);
            for (_, id, a) in &written.edges {
                if let Some(accuracy) = bad(*a) {
                    out.accuracies.push(EntityAccuracy {
                        entity: *id,
                        accuracy,
                    });
                }
            }
            for (_, id, a) in &written.vertices {
                if let Some(accuracy) = bad(*a) {
                    out.accuracies.push(EntityAccuracy {
                        entity: *id,
                        accuracy,
                    });
                }
            }
            // A procedural face written as its net past the resolution (PF1477, the pin's
            // `as_form`): listed with the net's gap, and the write owes its certificate, in
            // the provenance it hands back (PF3474).
            for &(f, gap) in &written.loose {
                let entity = written.faces.iter().find(|w| w.0 == f).map(|w| w.1);
                if let (Some(entity), Some(accuracy)) = (entity, gap) {
                    out.accuracies.push(EntityAccuracy { entity, accuracy });
                }
                out.provenance.export(Owed::ExportNetGap);
            }
            // What the body owes: every edge and vertex, written or not (a collapsed pole edge
            // has no form in the file, but its records are the body's: export-review-1 FIX 1),
            // and each net once (a face is written once per solid): research 105 §5.3.
            out.provenance.mark_body(b.body);
            let mut seen = BTreeSet::new();
            for &(f, proof) in &written.nets {
                if seen.insert(f) {
                    out.provenance.net(proof);
                }
            }
            if let Some(v) = out.faces.get_mut(pi) {
                v.push(written.faces);
            }
            if let Some(v) = out.edges.get_mut(pi) {
                v.push(written.edges.iter().map(|&(e, id, _)| (e, id)).collect());
            }
            if let Some(v) = out.vertices.get_mut(pi) {
                v.push(written.vertices.iter().map(|&(e, id, _)| (e, id)).collect());
            }
        }
        let mut reps = [None; 2];
        for (slot, (kind, list)) in reps.iter_mut().zip([
            ("ADVANCED_BREP_SHAPE_REPRESENTATION", solids),
            ("MANIFOLD_SURFACE_SHAPE_REPRESENTATION", sheets),
        ]) {
            if list.is_empty() {
                continue;
            }
            let items: Vec<u64> = list.into_iter().chain([origin]).collect();
            let rep =
                w.add_distinct(Instance::simple(kind, vec![s(&name), refs(&items), r(ctx)]))?;
            w.add_distinct(Instance::simple(
                "SHAPE_REPRESENTATION_RELATIONSHIP",
                vec![s(""), s(""), r(srep), r(rep)],
            ))?;
            *slot = Some(rep);
        }
        // The part's material when all its written bodies share one, else each body's own on
        // a shape aspect of the part's shape that represents its items.
        let first = materials.first().and_then(|m| m.0);
        if let Some(m) = first.filter(|m| materials.iter().all(|b| b.0 == Some(*m))) {
            material_property(&mut w, &mut density_unit, d, m, ctx)?;
        } else {
            for (m, body_name, items) in &materials {
                let Some(m) = m else { continue };
                let aspect = w.add_distinct(Instance::simple(
                    "SHAPE_ASPECT",
                    vec![s(body_name), s(""), r(pds), Param::Enum("F".into())],
                ))?;
                let shape = w.add_distinct(Instance::simple(
                    "PROPERTY_DEFINITION",
                    vec![s(""), s(""), r(aspect)],
                ))?;
                let rep = w.add_distinct(Instance::simple(
                    "SHAPE_REPRESENTATION",
                    vec![s(body_name), refs(items), r(ctx)],
                ))?;
                w.add_distinct(Instance::simple(
                    "SHAPE_DEFINITION_REPRESENTATION",
                    vec![r(shape), r(rep)],
                ))?;
                material_property(&mut w, &mut density_unit, aspect, m, ctx)?;
            }
        }
        if !p.pmi.is_empty() {
            let part_pmi = &p.pmi;
            let (faces, edges, vertices) = (
                out.faces.get(pi).map_or(&[][..], Vec::as_slice),
                out.edges.get(pi).map_or(&[][..], Vec::as_slice),
                out.vertices.get(pi).map_or(&[][..], Vec::as_slice),
            );
            let bodies: Vec<pmi::BodyOut<'_>> = p
                .bodies
                .iter()
                .enumerate()
                .map(|(bi, b)| pmi::BodyOut {
                    brep: b.body,
                    faces: faces.get(bi).map_or(&[][..], Vec::as_slice),
                    edges: edges.get(bi).map_or(&[][..], Vec::as_slice),
                    vertices: vertices.get(bi).map_or(&[][..], Vec::as_slice),
                    sheets_from: sheets_from.get(bi).copied().flatten(),
                })
                .collect();
            let anchors = pmi::Anchors {
                part: pi,
                pd: d,
                pctx,
                pds,
                mm: unit_ids[0],
                rad: unit_ids[1],
                ctx,
                solid_rep: reps[0],
                sheet_rep: reps[1],
                bodies: &bodies,
            };
            let mut budget = cx.budget();
            let measure = opts.validation.map(|accuracy| pmi::Measure {
                accuracy,
                scratch: cx.scratch,
                budget: &mut budget,
                stop: cx.stop,
            });
            let done = pmi::write(&mut w, &anchors, part_pmi, measure)?;
            out.pmi_owed = out.pmi_owed.or(done.owed);
            out.omitted.extend(done.unstated.into_iter().map(|u| {
                (
                    pi,
                    Omitted::Affected {
                        record: u.record,
                        error: u.error,
                    },
                )
            }));
        }
        if let Some(accuracy) = opts.validation.filter(|_| !p.bodies.is_empty()) {
            let bodies: Vec<&Brep> = p.bodies.iter().map(|b| b.body).collect();
            let mut budget = cx.budget();
            match validation::totals(pi, &bodies, accuracy, cx.scratch, &mut budget, cx.stop) {
                Ok(v) if validation::within(&v, accuracy) => {
                    validation::write(&mut w, &v, &name, pds, ctx)?;
                    out.validation.push(v);
                }
                Ok(v) => out.omitted.push((pi, Omitted::Inexact(v))),
                Err(e) => out.omitted.push((pi, Omitted::Mass(e))),
            }
        }
    }
    if !products.is_empty() {
        w.add_distinct(Instance::simple(
            "PRODUCT_RELATED_PRODUCT_CATEGORY",
            vec![s("part"), s(""), refs(&products)],
        ))?;
    }
    for &pi in &order {
        let Some(p) = parts.get(pi) else { continue };
        for (k, c) in p.children.iter().enumerate() {
            let (
                Some(&parent_pd),
                Some(&child_pd),
                Some(&parent_sr),
                Some(&child_sr),
                Some(&target),
            ) = (
                pd.get(pi),
                pd.get(c.part),
                shape_rep.get(pi),
                shape_rep.get(c.part),
                placements.get(&pi).and_then(|v| v.get(k)),
            )
            else {
                continue;
            };
            let nm = if c.name.trim().is_empty() {
                format!(
                    "{}:{}",
                    parts.get(c.part).map_or_else(String::new, product_name),
                    k + 1
                )
            } else {
                c.name.to_owned()
            };
            let nauo = w.add_distinct(Instance::simple(
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
                vec![
                    s(&nm),
                    s(&nm),
                    s(""),
                    r(parent_pd),
                    r(child_pd),
                    Param::Unset,
                ],
            ))?;
            let pds = w.add_distinct(Instance::simple(
                "PRODUCT_DEFINITION_SHAPE",
                vec![s(""), s(""), r(nauo)],
            ))?;
            let idt = w.add_distinct(Instance::simple(
                "ITEM_DEFINED_TRANSFORMATION",
                vec![s(""), s(""), r(origin), r(target)],
            ))?;
            let rr = w.add_distinct(Instance::complex(vec![
                Record::new(
                    "REPRESENTATION_RELATIONSHIP",
                    vec![s(""), s(""), r(child_sr), r(parent_sr)],
                ),
                Record::new(
                    "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
                    vec![r(idt)],
                ),
                Record::new("SHAPE_REPRESENTATION_RELATIONSHIP", vec![]),
            ]))?;
            w.add_distinct(Instance::simple(
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
                vec![r(rr), r(pds)],
            ))?;
        }
    }
    if !styled.is_empty() {
        w.add_distinct(Instance::simple(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
            vec![s(""), refs(&styled), r(ctx)],
        ))?;
    }
    for (name, assigned) in &layers {
        w.add_distinct(Instance::simple(
            "PRESENTATION_LAYER_ASSIGNMENT",
            vec![s(name), s(""), refs(assigned)],
        ))?;
    }
    // A body not certified says so in the file, after the caller's own lines (research 105
    // §5.3: a reader takes the writer's from the end); a certified body's file is unchanged.
    let mut lines = opts.description.clone();
    lines.extend(out.provenance.lines());
    let description = FileDescription {
        description: lines,
        implementation_level: "2;1".to_owned(),
    };
    let schema = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }";
    let header = Header::new(&description, &opts.file_name, &[schema.to_owned()]);
    out.file.exchange = Exchange::new(header, w.finish(None));
    out.file.text = scx_p21::write(&out.file.exchange)?;
    Ok(out)
}

/// Writes one part of `bodies`, named `name`, with no part number and no revision ([`write`]
/// with one [`Part`] for those).
///
/// # Errors
///
/// As [`write`].
pub fn write_bodies(
    name: &str,
    bodies: &[Body<'_>],
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Written, WriteError> {
    let part = Part {
        name,
        part_number: "",
        revision: "",
        bodies: bodies.to_vec(),
        children: Vec::new(),
        pmi: Pmi::default(),
    };
    write(&[part], 0, opts, cx)
}
