// Written for solidcorex (docs/research/74-step6-idiom-prep.md §6.3, §64).
//! The writer: bodies and assemblies as an ISO 10303-21 file, AP242.
//!
//! - **One context per document.** Every shape representation is in one geometric
//!   representation context, in the length unit asked for
//!   ([`WriteOptions::length_unit`]: the millimetre by default), radians and steradians. Its distance uncertainty is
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
//! - **Solids by construction.** [`WriteOptions::with_primitive`] or [`WriteOptions::with_sweep`]
//!   asks for a checked construction in place of the ordinary solid. A body is never written both ways.
//! - **One file per part** ([`write_files`]): the same tree as a structure file, which holds the
//!   products and placements and names a file for each part with bodies, and those files.
//! - **Colours and layers.** A [`Body`]'s colour styles its solids and surface model, its
//!   faces' own colours style their faces (`STYLED_ITEM`s gathered in one
//!   `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION`), and bodies on one layer name,
//!   in any part, share one `PRESENTATION_LAYER_ASSIGNMENT` (the pin's
//!   `solidcore_step::write::product`; [`crate::presentation`] reads them back).
//!
//! - **User attributes** ([`Attribute`]) of a part, an occurrence or a face are written typed and
//!   with their units, and each part states how many it has ([`Written::attributes`]).
//!
//! - **Provenance** (research 105 §5.3, PF3480). A body carrying sampled, deferred or decided
//!   records, or nets with no proved bound, is written as any other, and the write says so:
//!   [`Written::into_parts`] hands back the file with its [`Provenance`], and the file's
//!   `FILE_DESCRIPTION` ends with `not certified: ..` lines, one per group and at most 256
//!   characters each ([`Provenance::lines`]), that a reader gives back ([`Provenance::read`]).
//!   A certified body's file is unchanged.
//!
//! - **Meshes.** [`WriteOptions::meshes`] adds tessellated solids, shells, wires and sets,
//!   alone or beside the exact bodies they are of and tied to them. None is written unless
//!   asked for. With validation properties the file states how many triangles a part's have,
//!   their area with its centroid and their box ([`MeshValidation`]).
//! - **Cubic triangles.** [`write_cubic_face`] writes a standalone curved face in editions
//!   2 to 4. Each patch keeps all ten control points in the caller's slot order.
//! - **Scans.** [Point clouds](WriteOptions::with_scans) follow their part's
//!   placements. Coordinates and normal directions stay local. Normals, colours and
//!   intensities can travel together or separately in AP242 edition 2 or later.
//!   An optional [scanner](Scanner) records the acquisition frame separately. A scan may have
//!   several of them, and several [clouds](Cloud).
//! - **Composite parts.** [`write_composite`] takes the layers of the parts beside them: laminate
//!   tables, plies, cores, materials and fibre directions ([`composite`]).
//!
//! - **The edition.** A file is in the lowest edition of AP242 that holds everything that is
//!   written, or in the one [`WriteOptions::edition`] names, without what that one does not hold
//!   ([`Written::omitted`]). [`Written::edition`] says which it is and [`Written::needing`] what
//!   needed it. It changes the schema's identifier and the protocol's year alone.
//!
//! - **What cannot be written.** A PMI record, a user attribute or a piece of drawn PMI that does
//!   not write is left out and listed in [`Written::omitted`] with its cause, with everything
//!   that goes because of it, or, where the caller asks for [`OnUnwritable::Refuse`], refuses
//!   the file. [`plan`] gives that list and the edition before anything is written. A fault in
//!   the shape always refuses. A record that follows the practice and not a rule of the schema is
//!   written and in the list too ([`Omitted::Rule`]).
//!
//! - **Persistent identifiers.** The UUIDs a caller hands in ([`WriteOptions::ids`]) stand on the
//!   parts, faces, edges and PMI records they are for, in edition 4 only. One that does not write
//!   is left out and listed in [`Written::omitted`], or refuses the file, as a PMI record
//!   does; with none handed in the file is unchanged. [`crate::ids`] reads them back.
//!
//! - **Drawn PMI** ([`WriteOptions::drawn`], [`drawn`]): annotation planes, callouts,
//!   placeholders and saved views.
//!
//! Faces are written as [`topology`] says; nothing is approximated. What the file has no form
//! for is a typed [`WriteError`].
mod attributes;
pub mod composite;
mod construction;
mod cubic;
mod curves;
pub mod drawn;
mod edition;
mod error;
mod files;
pub mod geometry;
mod ids;
mod mesh;
mod nets;
mod pmi;
mod primitive;
mod provenance;
mod scan;
mod style;
mod sweep;
mod topology;
mod tree;
mod validation;

use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, StepBudget};
use scx_brep::{Brep, EdgeId, Entity, FaceId, VertexId};
use scx_mass::{MassError, RelAccuracy};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_p21::exchange::{Exchange, FileDescription, FileName, Header, Instance, Param, Record};
use scx_p21::part42::geom::{Placement, Solid};
use scx_p21::part42::write as p42;
use scx_p21::protocol::Ap242Edition;
use scx_p21::{P21Error, Writer};

use crate::pmi::{Item, On, Pmi};
use attributes::{Attributes, Bearer};

pub use attributes::{Attribute, AttributeCounts, AttributePlace};

pub use composite::Composite;
pub use construction::Construction;
pub use cubic::{CubicCause, write_cubic_face};
pub use curves::{CurveCause, CurveSet, CurveUse};
pub use drawn::Drawn;
pub use edition::{EditionChoice, Element, Need};
pub use error::{
    AttributeCause, BodyCause, CompositeCause, FilterLoss, IdCause, IdPlace, NetCause, PmiCause,
    Unwritable, WriteError,
};
pub use files::{FileNames, Files, FilesPlan, PartFile, PartPlan, plan_files, write_files};
pub use scx_p21::units::LengthUnit;

pub use ids::{Identifier, Ids, PRACTICE, Target};
pub use mesh::{
    Mesh, MeshCause, MeshEdge, MeshFace, MeshLinkIssue, MeshLinkProblem, MeshLinks,
    UnresolvedMeshLink,
};
pub use nets::{KeptNets, NetPlace, NewItem, Unnamed, WrittenNet, WrittenNets};
pub use primitive::PrimitiveCause;
pub use provenance::{Provenance, STEP_LINE, Unreadable};
pub use scan::{Cloud, Scan, ScanCause, ScanChannel, Scanner};
pub use style::{BadColour, Colour, OccurrenceStyle, StyleFault, style};
pub use sweep::{Sweep, SweepCause};
pub use topology::{Layout, Piece, Uncut, layout, sheet};
pub use tree::{Tree, TreeCause};
pub use validation::Validation;
pub use validation::items::ItemValidation;
pub use validation::meshes::MeshValidation;

use edition::Needs;
use nets::Given;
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

/// What a write does about a PMI record that does not write ([`PmiCause`]): one that states no
/// requirement (a dimension of 0), one the writer has no form for, or one the edition named
/// for the file does not hold; about a persistent identifier the file does not take
/// ([`IdCause`]); about a net of unused records that does not write or
/// loses what named it ([`NetCause`]); about a user attribute that does not write ([`AttributeCause`]); about a mesh
/// of a body that meets a limit of the file ([`Omitted::Mesh`]); and about a piece of drawn PMI
/// ([`drawn::DrawnCause`]). A scan left out of edition 1 is reported in [`Omitted::Scan`].
/// A fault in a body, mesh or scan refuses the file in either case.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum OnUnwritable {
    /// Write the file without it, and list every such record and attribute in
    /// [`Written::omitted`]. What rests on a record left out goes with it, listed with a cause of
    /// its own ([`PmiCause::DatumLeftOut`], [`PmiCause::DatumTargetLeftOut`]), and the counts the
    /// file states are of what is in it. The file is the one the part gives without these.
    ///
    /// The list has to reach whoever asked for the file: a caller that can hand on nothing but
    /// the file asks for [`Refuse`](Self::Refuse).
    #[default]
    LeaveOut,
    /// Refuse the whole file with the first such record, mesh, scan, piece of drawn PMI, identifier, net or
    /// attribute, also a record that writes but does not keep a rule of the schema
    /// ([`Omitted::Rule`]), a mesh whose link cannot be kept ([`Omitted::MeshLink`],
    /// [`Omitted::UnresolvedMeshLink`]), and
    /// a record's check that the edition named does not hold though the
    /// record itself does ([`WriteError::Pmi`], [`WriteError::Mesh`], [`WriteError::Scan`], [`WriteError::Drawn`],
    /// [`WriteError::Id`], [`WriteError::Net`], [`WriteError::Attribute`]); and also with a dimensioning standard that
    /// has no text of its own ([`WriteError::Standard`]).
    Refuse,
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
    /// The edition of AP242 the file is written in: by default the lowest that holds everything
    /// that is written.
    pub edition: EditionChoice,
    /// The unit the file states its lengths in: points, radii, placements, its uncertainty, the
    /// lengths, areas and volumes of PMI, validation properties and attributes. The parts stay in
    /// millimetres here, and so does all that is said of the write ([`Written`]).
    ///
    /// The millimetre by default, whose numbers are written to the bit. In another unit each is
    /// divided, and rounded by that. Three kinds of number keep the unit they have: a dimension with
    /// a number format ([`Format`](crate::pmi::Format)), whose digits count in the unit it is shown
    /// in; an attribute that is a plain number of some unit; and the records of [`Self::nets`],
    /// which are written as they were read.
    pub length_unit: LengthUnit,
    /// What the context's uncertainty states.
    pub uncertainty: ContextUncertainty,
    /// The accuracy the validation properties are measured at; `None` writes none, the numbers of
    /// PMI records and of user attributes among them.
    pub validation: Option<RelAccuracy>,
    /// What a PMI record or a user attribute that does not write does: is left out of the file
    /// and listed, by default, or refuses it.
    pub unwritable: OnUnwritable,
    /// Which bodies, faces and edges have validation properties of their own, beside their
    /// part's, at the same accuracy; none by default, and none without [`Self::validation`].
    pub item_validation: ItemValidation,
    /// The names the `ADVANCED_FACE`s are written with; a face given none, or an empty one,
    /// is unnamed. Where a face is named twice the last name stands.
    pub face_names: Vec<FaceName>,
    /// Primitives to try in place of a body's faces, by part and body index. Empty by
    /// default. One for a part the root does not reach is passed over, as that part is. See
    /// [`Self::with_primitive`].
    pub primitives: BTreeMap<(usize, usize), Solid>,
    /// Sweeps requested by part and body index ([`Self::with_sweep`]). Empty by default.
    /// If both maps name the same body the primitive takes precedence.
    pub sweeps: BTreeMap<(usize, usize), Sweep>,
    /// Trees of operations and copies requested by part and body index ([`Self::with_tree`]).
    /// Empty by default. One of the maps above that names the same body takes precedence.
    pub trees: BTreeMap<(usize, usize), Tree>,
    /// Surface looks on individual paths from the root, in addition to the parts' own
    /// colours. An invalid or conflicting assignment follows [`Self::unwritable`].
    pub occurrence_styles: Vec<OccurrenceStyle>,
    /// The meshes the parts are written with as tessellated geometry; none by default. One of a
    /// part the root does not reach is left out with the part, whatever is in it. The points,
    /// triangles, items and strip corners have file-wide limits. A mesh of a
    /// body that is past it is left out and listed ([`Omitted::Mesh`]).
    pub meshes: Vec<Mesh>,
    /// Scans with optional per-point channels attached to parts, empty by default.
    pub scans: Vec<Scan>,
    /// Total points plus channel entries across all reachable scans, initially zero.
    /// The reader's [limit](crate::tessellated::MAX_CLOUD_POINTS) on points also applies.
    pub max_scan_points: usize,
    /// The persistent identifiers the file carries, none by default. They need edition 4 of
    /// AP242, so with one handed in that writes and no [`edition`](Self::edition) named the file
    /// is in that one. One that does not write, or that the edition named does not hold, is left out and
    /// listed ([`Written::omitted`]), or refuses the file ([`unwritable`](Self::unwritable)).
    ///
    /// Everything else in the file keeps its entity number, with one exception: the seam of a
    /// sphere, whole or with holes across it, may be written only where something names it, so an identifier on it moves the
    /// numbers after it, as PMI on it does.
    pub ids: Ids,
    /// The drawn PMI of the parts, at most one of each. What of it does not write is left out
    /// and listed, or refuses the whole file ([`WriteOptions::unwritable`]).
    pub drawn: Vec<Drawn>,
    /// The unused records of files that were read ([`crate::nets`]) which the file carries, none by
    /// default, with what their anchors are now. A frame's original filter specification
    /// goes back only for [`Filtration::FromFile`](crate::pmi::Filtration::FromFile).
    /// Edited filters replace it even if the old net is supplied. The remaining records
    /// are written as they were read, after everything else in the file. With no
    /// [`edition`](Self::edition) named the file is in the lowest one that has the entity types of
    /// all of them too. A net that does not write whole is left out and listed
    /// ([`Written::omitted`]), or refuses the file ([`unwritable`](Self::unwritable)).
    pub nets: Vec<KeptNets>,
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
            edition: EditionChoice::default(),
            length_unit: LengthUnit::default(),
            uncertainty: ContextUncertainty::default(),
            validation: RelAccuracy::new(1e-6).ok(),
            unwritable: OnUnwritable::default(),
            item_validation: ItemValidation::default(),
            face_names: Vec::new(),
            primitives: BTreeMap::new(),
            sweeps: BTreeMap::new(),
            trees: BTreeMap::new(),
            occurrence_styles: Vec::new(),
            meshes: Vec::new(),
            scans: Vec::new(),
            max_scan_points: 0,
            ids: Ids::default(),
            drawn: Vec::new(),
            nets: Vec::new(),
        }
    }
}

impl WriteOptions {
    /// Write one `CSG_SOLID` in place of this body's boundary if rebuilding the primitive
    /// gives exactly this body. Give it in the part's frame, in mm and radians, as in
    /// [`crate::SourceSolid::solid`]. The last request for this pair of indices stands.
    ///
    /// Ask only where the reader is known to take a `CSG_SOLID`. Another program can leave the
    /// body out without a word, as Open CASCADE 7.8.1 and 8.0.1 do, and still show the others.
    ///
    /// On any doubt, or where the boundary is needed for other records, the ordinary body
    /// is written and [`Omitted::Primitive`] says why, even under [`OnUnwritable::Refuse`].
    #[must_use]
    pub fn with_primitive(mut self, part: usize, body: usize, solid: Solid) -> Self {
        self.sweeps.remove(&(part, body));
        self.trees.remove(&(part, body));
        self.primitives.insert((part, body), solid);
        self
    }

    /// Ask for one `EXTRUDED_FACE_SOLID` or `REVOLVED_FACE_SOLID` in the part's frame,
    /// replacing any previous request of the kind for this body. The writer resolves
    /// the profile in the source file and rebuilds the proposed records in mm and radians.
    /// Unless the entire boundary agrees and no other records need it, the ordinary body
    /// is written and [`Omitted::Sweep`] says why, even under [`OnUnwritable::Refuse`].
    ///
    /// The profile is written with its points in space, so where its plane is turned against the
    /// part's axes they are rounded. Then the boundary agrees where all of it has the same topology and
    /// each of the points that fix its curves and surfaces (the ends of a line, the corners of the square
    /// about a circle, the poles of a spline) is no farther off than the last digits of the written
    /// numbers can move that point. Between them it is off by no more than the greatest of these, which
    /// can be more than the digits of a point there are worth. Nowhere is it off by more than the
    /// document's resolution.
    ///
    /// Use only with readers known to take swept faces.
    #[must_use]
    pub fn with_sweep(mut self, part: usize, body: usize, sweep: Sweep) -> Self {
        self.primitives.remove(&(part, body));
        self.trees.remove(&(part, body));
        self.sweeps.insert((part, body), sweep);
        self
    }

    /// Ask for the operations a body is made by as one `CSG_SOLID`, or for the copy it is as one
    /// `SOLID_REPLICA`, in the part's frame, replacing any previous request of the kind for this
    /// body. The writer writes each node of the tree in mm and radians and rebuilds the whole.
    /// Unless the entire boundary agrees and no other records need it, the ordinary body is written
    /// and [`Omitted::Tree`] says why, even under [`OnUnwritable::Refuse`]. The rebuild does all
    /// operations again, on the budget of the body. Use only with readers known to take them.
    #[must_use]
    pub fn with_tree(mut self, part: usize, body: usize, tree: Tree) -> Self {
        self.primitives.remove(&(part, body));
        self.sweeps.remove(&(part, body));
        self.trees.insert((part, body), tree);
        self
    }

    /// These options with no validation properties.
    #[must_use]
    pub fn without_validation(mut self) -> Self {
        self.validation = None;
        self
    }

    /// These options with the file's lengths in `unit` ([`Self::length_unit`]).
    #[must_use]
    pub const fn in_unit(mut self, unit: LengthUnit) -> Self {
        self.length_unit = unit;
        self
    }

    /// These options with the file in `edition` of AP242, without what that one does not hold
    /// ([`EditionChoice::Named`]).
    #[must_use]
    pub fn in_edition(mut self, edition: Ap242Edition) -> Self {
        self.edition = EditionChoice::Named(edition);
        self
    }

    /// These options with the context stating `uncertainty`.
    #[must_use]
    pub fn stating(mut self, uncertainty: ContextUncertainty) -> Self {
        self.uncertainty = uncertainty;
        self
    }

    /// These options with the file refused where a PMI record, a mesh, a scan, an identifier, a net or a
    /// user attribute does not write, or the edition named does not hold a record's check
    /// ([`OnUnwritable::Refuse`]). A
    /// figure that could not be measured is still only reported ([`Written::omitted`]).
    #[must_use]
    pub fn refusing_unwritable(mut self) -> Self {
        self.unwritable = OnUnwritable::Refuse;
        self
    }

    /// These options with `names` for the faces they name.
    #[must_use]
    pub fn naming_faces(mut self, names: impl IntoIterator<Item = FaceName>) -> Self {
        self.face_names.extend(names);
        self
    }

    /// Add looks for individual occurrences of bodies and faces.
    #[must_use]
    pub fn with_occurrence_styles(
        mut self,
        styles: impl IntoIterator<Item = OccurrenceStyle>,
    ) -> Self {
        self.occurrence_styles.extend(styles);
        self
    }

    /// These options with `meshes` for the parts they are of.
    #[must_use]
    pub fn with_meshes(mut self, meshes: impl IntoIterator<Item = Mesh>) -> Self {
        self.meshes.extend(meshes);
        self
    }

    /// Add `scans` and set the budget for all scans together to `max_points`.
    /// Count one for each point and one for each normal, RGB triple and intensity, in every
    /// cloud of a scan. For example, three points with normals and colours cost nine. A shared scan
    /// counts once, however many times its part is placed, also across split files.
    /// Edition 1 leaves each out with a report. It refuses the write in strict mode
    /// or if no other geometry would remain.
    #[must_use]
    pub fn with_scans(mut self, scans: impl IntoIterator<Item = Scan>, max_points: usize) -> Self {
        self.scans.extend(scans);
        self.max_scan_points = max_points;
        self
    }

    /// These options with the file carrying `ids`.
    #[must_use]
    pub fn identifying(mut self, ids: Ids) -> Self {
        self.ids = ids;
        self
    }

    /// These options with the drawn PMI `drawn` of one part.
    #[must_use]
    pub fn drawing(mut self, drawn: Drawn) -> Self {
        self.drawn.push(drawn);
        self
    }

    /// These options with the file carrying `nets` too.
    #[must_use]
    pub fn keeping(mut self, nets: KeptNets) -> Self {
        self.nets.push(nets);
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
    /// User attributes of its faces. One on a face the body does not have does not write
    /// ([`AttributeCause::NotItsFace`]).
    pub face_attributes: &'a [(FaceId, Attribute<'a>)],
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
/// material writes none of this. An occurrence's own ([`Child::material`]) is a property of its
/// `NEXT_ASSEMBLY_USAGE_OCCURRENCE`. [`crate::material::read`] and
/// [`crate::material::occurrences`] read them back.
#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    /// The material's name, written as both the id and the name of its
    /// `DESCRIPTIVE_REPRESENTATION_ITEM`. It is written whole, however long: without it, or
    /// cut, the file would say something else of the body. The readers of [`crate::material`] give
    /// one of 4,096 bytes at most, and say of a longer one that it is there
    /// ([`Stated::name_too_long`](crate::material::Stated::name_too_long)).
    pub name: String,
    /// Its density in grams per cubic centimetre: a finite number above 0, anything else is
    /// refused ([`BodyCause::Density`]).
    pub density: f64,
}

impl<'a> Body<'a> {
    /// `body` named `name`, with no colour, on no layer, with no material and no attributes.
    #[must_use]
    pub const fn new(name: &'a str, body: &'a Brep) -> Self {
        Self {
            name,
            body,
            colour: None,
            faces: &[],
            layer: "",
            material: None,
            face_attributes: &[],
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
    /// Its reference designator, which tells it from the part's other occurrences (`R1`); empty:
    /// none.
    pub reference_designator: &'a str,
    /// The user attributes of this occurrence alone.
    pub attributes: Vec<Attribute<'a>>,
    /// The material of this occurrence, where it is not that of the part's bodies. A density that
    /// is not a finite number above 0 is refused ([`WriteError::ChildDensity`]).
    pub material: Option<&'a Material>,
}

impl Child<'_> {
    /// The part `part` placed at `placement`, with the default name, no reference designator, no
    /// attributes and no material of its own.
    #[must_use]
    pub const fn new(part: usize, placement: Frame) -> Self {
        Self {
            part,
            placement,
            name: "",
            reference_designator: "",
            attributes: Vec::new(),
            material: None,
        }
    }
}

/// A part or assembly: its own bodies and its placed children.
#[derive(Clone, Debug, Default)]
pub struct Part<'a> {
    /// The product's name (`PRODUCT.name`); `Part` when blank.
    pub name: &'a str,
    /// The part number (`PRODUCT.id`), written as given; empty: none. A part number is also
    /// written as a `part_number` property of the definition, which tells a reader it was
    /// given, not made from the name (the pin's `solidcore_step::write::product`).
    /// Each part is a `PRODUCT` of its own, also where two have one number; two with one number
    /// and one revision are written and listed ([`Omitted::SameRevision`]). A part placed several
    /// times is one part with several [`Child`] entries.
    pub part_number: &'a str,
    /// The revision (`PRODUCT_DEFINITION_FORMATION.id`), written as given; empty: none.
    pub revision: &'a str,
    /// `PRODUCT_DEFINITION.id`. Only `None` supplies `design`. `Some("")` writes an empty id.
    pub definition_id: Option<&'a str>,
    /// What describes the part (`PRODUCT.description`; the reader gives it as
    /// [`crate::Part::product_description`]); empty: nothing.
    pub description: &'a str,
    /// `PRODUCT_DEFINITION_FORMATION.description`. Defaults to the empty string.
    pub formation_description: Option<&'a str>,
    /// `PRODUCT_DEFINITION.description`. Defaults to the empty string.
    pub definition_description: Option<&'a str>,
    /// Its own bodies.
    pub bodies: Vec<Body<'a>>,
    /// Its construction geometry, also when the part has no bodies. Written in one list
    /// beside the part's shape, read back in [`crate::ProductTree::construction`].
    /// An invalid item or more than [`crate::MAX_CONSTRUCTION`] items in a file,
    /// including those written for PMI, refuses the export.
    pub construction: Vec<Construction<'a>>,
    /// Named sets of bounded curves in the part's own frame. Written as wireframe geometry,
    /// with or without bodies. An empty set or a curve with no exact form refuses the file
    /// in both [`plan`] and [`write()`]. See [`crate::ProductTree::curves_of`] on read.
    pub curves: Vec<CurveSet<'a>>,
    /// Its placed children.
    pub children: Vec<Child<'a>>,
    /// Its user attributes, which [`crate::attributes`] reads back.
    pub attributes: Vec<Attribute<'a>>,
    /// Its semantic PMI ([`crate::pmi`]) on its bodies' items, written after its
    /// representations. A record that does not write is left out and listed, or refuses the
    /// whole file ([`WriteOptions::unwritable`]); the empty default writes nothing.
    pub pmi: Pmi<On>,
}

impl<'a> From<&'a crate::Part> for Part<'a> {
    /// Borrow the product fields of a read part. The writer uses `Part` for an empty or
    /// whitespace-only name and writes the other product fields as given, including empty
    /// strings. The caller supplies everything else: the bodies, construction geometry, curves,
    /// children, attributes and PMI.
    fn from(part: &'a crate::Part) -> Self {
        Self {
            name: &part.name,
            part_number: &part.part_number,
            revision: &part.revision,
            definition_id: Some(&part.id),
            description: &part.product_description,
            formation_description: Some(&part.formation_description),
            definition_description: Some(&part.description),
            ..Self::default()
        }
    }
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

impl File {
    // All export paths that can contain scans must poll while emitting the
    // final text, even when the instances have already been validated.
    fn from_exchange(
        exchange: Exchange,
        has_scans: bool,
        stopped: &dyn Fn() -> bool,
    ) -> Result<Self, WriteError> {
        let text = if has_scans {
            scx_p21::write::write_with(&exchange, stopped)?
        } else {
            scx_p21::write(&exchange)?
        };
        Ok(Self { exchange, text })
    }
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
    /// The edition of AP242 the file is in.
    pub edition: Ap242Edition,
    /// What the file holds that edition 1 does not, each with the first edition that does: what
    /// [`edition`](Self::edition) was taken for where the options named none.
    pub needing: Vec<Need>,
    /// The distance uncertainty the context states, mm.
    pub uncertainty: f64,
    /// Each face written and its `ADVANCED_FACE`, by part and body in the input's order: several
    /// for a face between two solids, and for one that winds round its surface
    /// ([`uncut`](Self::uncut)). A body written as a primitive or sweep has none.
    pub faces: Vec<Vec<Vec<(FaceId, u64)>>>,
    /// Each edge written and its `EDGE_CURVE`, by part and body.
    /// An edge that the cuts of a face cross is written in parts, and the seam of a face written in
    /// pieces ([`uncut`](Self::uncut)) is left out.
    /// A sphere's seam from pole to pole may be left out, whole or in pieces between the holes that
    /// lie across it: the face is then bounded by a pole, and each hole's rim, instead. One that
    /// the part's PMI, an identifier or a net is on, or whose pole PMI or a net is on, is always here.
    pub edges: Vec<Vec<Vec<(EdgeId, u64)>>>,
    /// Each vertex written and its `VERTEX_POINT`, by part and body.
    /// The point is the vertex's own, but for a pole that bounds a sphere's face alone: where the
    /// vertex is off it by more than 0.999 of the [`uncertainty`](Self::uncertainty), the pole is
    /// written.
    pub vertices: Vec<Vec<Vec<(VertexId, u64)>>>,
    /// Each mesh written, by its index in [`WriteOptions::meshes`], and its
    /// `TESSELLATED_SOLID`, `TESSELLATED_SHELL`, `TESSELLATED_WIRE` or `TESSELLATED_GEOMETRIC_SET`.
    pub meshes: Vec<(usize, u64)>,
    /// Each scan by its index in [`WriteOptions::scans`] and its representation item
    /// (`SCAN_3D_MODEL` with a scanner, otherwise the point cloud dataset).
    pub scans: Vec<(usize, u64)>,
    /// The edges, vertices and procedural faces (their nets' gaps, PF1477) written whose
    /// accuracy is worse than the resolution.
    pub accuracies: Vec<EntityAccuracy>,
    /// Each face that winds round its surface for more than a whole turn and is written as one
    /// `ADVANCED_FACE` all the same, and why: a record that is kept may name it or an edge of it
    /// ([`Uncut::Retained`]). Other such faces, a thread's, are written in pieces of at most half a
    /// turn each: [`faces`](Self::faces) has every piece under the one face, and
    /// [`edges`](Self::edges) every part of an edge the cuts cross. The file is as true of a face
    /// not cut, but a reader may misread its turns, so this is no reason for
    /// [`OnUnwritable::Refuse`] to refuse it.
    pub uncut: Vec<(u64, Uncut)>,
    /// The validation properties written, one per part with a body.
    pub validation: Vec<Validation>,
    /// Those of its meshes, one per part with triangles.
    pub mesh_validation: Vec<MeshValidation>,
    /// What was left out and which written records depart from schema rules, each with the
    /// index of its part and why. The user attributes of all parts come first, then the
    /// primitive, sweep and tree requests for no body there is. Then, for a part, its other requests
    /// ([`Omitted::Primitive`], [`Omitted::Sweep`], [`Omitted::Tree`]), its scans and meshes ([`Omitted::Scan`], [`Omitted::Mesh`]),
    /// then that none of its PMI is ([`Omitted::WholePmi`]), then each
    /// record in the order the writer comes to them (datums, dimensions, datum targets,
    /// tolerances), the sets of datum targets that got smaller, the records in the file that do
    /// not keep a rule of the schema ([`Omitted::Rule`]), the modifiers their records are written
    /// without ([`Omitted::Modifier`]), filters left out of a frame ([`Omitted::Filter`]),
    /// a dimensioning standard without a text of its own
    /// ([`Omitted::Standard`]), the drawn PMI, and its validation properties:
    /// those of single records that the edition does not take ([`Omitted::Check`]), then what
    /// could not be measured, then the values of its meshes that are not known well enough. After
    /// all parts come the occurrence styles, the layers of composite parts ([`Omitted::Composite`]),
    /// then the persistent identifiers in input order ([`Omitted::Id`]), then the nets in theirs
    /// ([`Omitted::Net`]), and the records of those written that lost what named them
    /// ([`Omitted::Unnamed`]). The links that meshes lost ([`Omitted::MeshLink`]) follow the
    /// part's meshes left out.
    pub omitted: Vec<(usize, Omitted)>,
    /// The indices of parts whose semantic PMI is written without a stated dimensioning
    /// standard. For a standard supplied but not writable, [`Omitted::Standard`] also names it.
    pub pmi_without_standard: Vec<usize>,
    /// The nets of [`WriteOptions::nets`] that are in the file.
    pub nets: WrittenNets,
    /// The numbers of attributes written, for each part that has some (its index), itself or on
    /// its faces or the occurrences in it. The file states them too, unless
    /// [`WriteOptions::validation`] is `None`.
    pub attributes: Vec<(usize, AttributeCounts)>,
    /// [`Owed::ScxRetry`] where scx's own integration retry (PF1222) made a face's or edge's
    /// figure in a PMI element's validation property, as [`Validation::owed`] does for the
    /// part's.
    pub pmi_owed: Option<Owed>,
}

impl Written {
    /// The file and what in it is not certified: for a split delivery see [`Self::into_point_files`].
    pub fn into_parts(self) -> (File, Provenance) {
        (self.file, self.provenance)
    }

    /// What in the file is not certified.
    #[must_use]
    pub const fn provenance(&self) -> &Provenance {
        &self.provenance
    }
}

/// What [`write`] takes and leaves out ([`plan`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Plan {
    /// The edition of AP242 the file will be in ([`Written::edition`]).
    pub edition: Ap242Edition,
    /// What it will hold that edition 1 does not ([`Written::needing`]).
    pub needing: Vec<Need>,
    /// What was left out and which written records depart from schema rules ([`Written::omitted`]).
    pub omitted: Vec<(usize, Omitted)>,
    /// The parts whose PMI will state no standard ([`Written::pmi_without_standard`]).
    pub pmi_without_standard: Vec<usize>,
}

/// What was left out and which written records depart from schema rules, with the cause. A
/// caller that counts what is missing leaves [`Omitted::Rule`] and [`Omitted::SameRevision`] out:
/// what they name is in the file.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
#[allow(clippy::large_enum_variant)] // one a part or item left out, which is rare
pub enum Omitted {
    /// A sweep left out of the file ([`WriteOptions::with_sweep`]).
    Sweep {
        /// Its index in the part.
        body: usize,
        /// Why the sweep could not replace the faces.
        cause: SweepCause,
    },
    /// A tree of operations or a copy left out of the file ([`WriteOptions::with_tree`]).
    Tree {
        /// Its index in the part.
        body: usize,
        /// Why it could not replace the faces.
        cause: TreeCause,
    },
    /// A primitive that is not in the file ([`WriteOptions::with_primitive`]): the body is
    /// written by its faces.
    Primitive {
        /// Index in the part's bodies.
        body: usize,
        /// Why the primitive could not replace the faces.
        cause: PrimitiveCause,
    },
    /// An occurrence style left out of the assembly, reported against the root part.
    OccurrenceStyle {
        /// Its index in [`WriteOptions::occurrence_styles`].
        at: usize,
        /// Child indices from the root, as handed in.
        path: Vec<usize>,
        /// Why the assignment could not be written.
        cause: StyleFault,
    },
    /// A user attribute that does not write ([`OnUnwritable::LeaveOut`]). Nothing rests on one:
    /// the others of its group keep the group.
    Attribute {
        /// Where the part has it.
        at: AttributePlace,
        /// Its name.
        name: String,
        /// Why.
        cause: AttributeCause,
    },
    /// A PMI record that does not write, one the edition named for the file does not hold
    /// ([`EditionChoice::Named`]), or one that would mean something else without another left
    /// out ([`OnUnwritable::LeaveOut`]).
    Pmi {
        /// The record, by its index in the part's own list.
        record: crate::pmi::Record,
        /// Why.
        cause: PmiCause,
    },
    /// Datum targets of one datum, each an [`Omitted::Pmi`] of its own: the file has fewer than
    /// were given. With none written the datum is left out too.
    TargetSet {
        /// The datum's letters.
        datum: String,
        /// How many targets it was given.
        given: usize,
        /// How many of them are in the file.
        written: usize,
    },
    /// A modifier of a record that is in the file without it: of a tolerance or of one of its datum
    /// references, by a word that no edition of AP242 has ([`PmiCause::UnknownModifier`]), or of a
    /// dimension with more of them than the reader takes ([`PmiCause::TooManyModifiers`]).
    Modifier {
        /// The dimension, or the tolerance, also where the modifier is of a frame below it.
        record: crate::pmi::Record,
        /// The letters of the datum reference, empty for a common datum's own modifier.
        /// `None` for the record's own modifier.
        datum: Option<String>,
        /// The modifier's word.
        word: String,
    },
    /// A persistent identifier or a relationship between two ([`WriteOptions::ids`]). Its part is
    /// that of the first item it was to stand on, or the root where that names no part given.
    Id {
        /// Which of those handed in.
        at: IdPlace,
        /// Why.
        cause: IdCause,
    },
    /// A net of unused records ([`WriteOptions::nets`]), of which the file has nothing. Its part is
    /// that of the first of its anchors with a new item in one, or the root.
    Net {
        /// Which of those handed in.
        at: NetPlace,
        /// Why.
        cause: NetCause,
    },
    /// A record of a net that is written, and that something in the file named where it was read
    /// and does not here. Its part is the root.
    Unnamed(Unnamed),
    /// Layers of a composite part ([`write_composite`]) that do not write, or that the edition
    /// named for the file does not hold. A table left out takes with it the plies, materials and
    /// rosettes that no table in the file has. An instruction is listed separately for
    /// each missing link. A record of no one part has the root's index.
    Composite {
        /// The record.
        record: composite::Record,
        /// Why.
        cause: CompositeCause,
    },
    /// All of the part's PMI: each of its records is an [`Omitted::Pmi`] of its own.
    WholePmi {
        /// How many records it was given.
        records: usize,
    },
    /// A scan the named edition cannot hold.
    Scan {
        /// Its index in [the scans](WriteOptions::scans).
        scan: usize,
        /// Why.
        cause: ScanCause,
    },
    /// A mesh of a body ([`Mesh::body`]) that meets a limit of the file
    /// ([`MeshCause::TooFar`], [`MeshCause::TooMany`]). The body is in the file.
    Mesh {
        /// The mesh, by its index in [`WriteOptions::meshes`].
        mesh: usize,
        /// Why.
        cause: MeshCause,
    },
    /// The mesh is in the file, but the link of its solid that
    /// [`Mesh::of_import_with_links`] carried is not ([`MeshCause::OuterLink`]). The links of its
    /// faces are.
    MeshLink {
        /// The mesh, by its index in [`WriteOptions::meshes`].
        mesh: usize,
    },
    /// An exact link left out by [`Mesh::of_import_for_edition`]. The mesh is written.
    UnresolvedMeshLink {
        /// The index in [`WriteOptions::meshes`].
        mesh: usize,
        /// The original relationship and why it was left out.
        issue: MeshLinkIssue,
    },
    /// The mass integrals failed: the part's volume, areas and centroids are not written.
    Mass(MassError),
    /// They ran, and their error estimates are past the accuracy asked, or the area's is no bound
    /// ([`Validation::area_owed`]): the values (with their estimates) are here, and none is written
    /// but the box, which rests on none of them.
    Inexact(Validation),
    /// The notional solids centroid of an assembly: its children stand so far out that the
    /// rounding of their places, of the sum and of the division may take it past the 0.0001 mm
    /// the practice lets it be off. The number of children is written all the same.
    Notional {
        /// How far it may be off, mm; infinite where nothing is known of it.
        error: f64,
    },
    /// The centroid of what a child places, its solids' or its sheets': it is so far from the
    /// origin of the part, or of one below it, that rounding alone may take it past the accuracy
    /// asked, or the volumes it is a mean by are not known well enough for how far apart they
    /// stand. The child is in the file, and counts in the part's own values.
    Placed {
        /// The child, by its index in the part's own list.
        child: usize,
    },
    /// The validation properties of a PMI record that is in the file (RP 4.1 §10.1.2): the
    /// edition named for the file takes none on a tolerance or an ordinary size.
    Check {
        /// The record.
        record: crate::pmi::Record,
        /// Why ([`PmiCause::CheckEdition`]).
        cause: PmiCause,
    },
    /// A tolerance frame was written without its filters.
    Filter {
        /// The tolerance in the part.
        record: crate::pmi::Record,
        /// Which frame and why ([`PmiCause::Filter`]).
        cause: PmiCause,
    },
    /// The part's bounding box was not found. Its other properties are written.
    Box(BodyqError),
    /// The part's bounding box was found, but its corners are not known to 0.001 mm (or the
    /// accuracy asked, where that is more), or not as well as a reader compares them: the bodies
    /// record coarse accuracies, or are very small. Its other properties are written.
    InexactBox {
        /// How far a corner may be off, mm.
        error: f64,
    },
    /// The properties of one item ([`WriteOptions::item_validation`]) are not written: the
    /// integrator refused it, or its estimate is past the accuracy asked or no bound (`None`).
    Item {
        /// The body (its index in the part's).
        body: usize,
        /// Its face or edge; `None` for the body itself.
        at: Option<Entity>,
        /// The integrator's refusal, if it refused.
        error: Option<MassError>,
    },
    /// A rule of AP242's schema that a PMI record in the file does not keep: the CAx-IF practice
    /// has the record so, or the caller asked for it, and what the rule asks for besides is not made up. A receiver that holds
    /// a file against the schema may turn it down; [`OnUnwritable::Refuse`] does not write it.
    Rule {
        /// The record.
        record: crate::pmi::Record,
        /// What it lacks ([`PmiCause::GeneralPlaces`], [`PmiCause::FilterRule`]).
        cause: PmiCause,
    },
    /// The part has the part number and the revision (`PRODUCT_DEFINITION_FORMATION.id`) of
    /// another. Both are in the file as given, each under a `PRODUCT` of its own, also with
    /// [`OnUnwritable::Refuse`]; a receiver that goes by the two may take one for the other.
    SameRevision {
        /// The first part with that number and revision.
        first: usize,
    },
    /// A value of a part's meshes ([`Written::mesh_validation`]): rounding may take it further off
    /// than the accuracy asked, or than a reader compares it by. That is the area of triangles so
    /// thin that their sides say nothing of it, and a centre by such areas. The rest is written.
    MeshValue {
        /// The mesh whose own value it is, by its index in [`WriteOptions::meshes`]; `None`: that
        /// of all the part's.
        mesh: Option<usize>,
        /// Which value.
        kind: crate::validation::Kind,
        /// How far it may be off, mm² or mm; infinite where nothing is known of it.
        error: f64,
    },
    /// A PMI record's affected area or curve length (RP 4.1 §10.1.2) is not written: the
    /// integrator refused a face or edge it names, or its estimate is past the accuracy asked or
    /// no bound (`None`). The record's other figures are written.
    Affected {
        /// The record.
        record: crate::pmi::Record,
        /// The integrator's refusal, if it refused.
        error: Option<MassError>,
    },
    /// The dimensioning standard of its PMI is one RP 4.1 §4 has no text for: the records are
    /// written, and the file names no standard for them.
    Standard(crate::pmi::Standard),
    /// A piece of the part's drawn PMI that does not write, that the edition named for the file
    /// does not hold, or that would mean something else without what is left out.
    Drawn {
        /// The piece, by its index in its list.
        piece: drawn::Piece,
        /// Why.
        cause: drawn::DrawnCause,
    },
    /// The link of a callout that is in the file to a PMI record that is not: the callout is
    /// drawn as given, and does not say which record it shows.
    DrawnLink {
        /// The callout, by its index.
        callout: usize,
        /// The record, an [`Omitted::Pmi`] of its own.
        record: crate::pmi::Record,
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

/// The product and definition contexts of the file.
fn application(w: &mut Writer, edition: Ap242Edition) -> Result<(u64, u64), P21Error> {
    let app = w.add_distinct(Instance::simple(
        "APPLICATION_CONTEXT",
        vec![s("managed model based 3d engineering")],
    ))?;
    w.add_distinct(Instance::simple(
        "APPLICATION_PROTOCOL_DEFINITION",
        vec![
            s("international standard"),
            s("ap242_managed_model_based_3d_engineering"),
            Param::Int(edition::year(edition)),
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
    Ok((pctx, pdctx))
}

/// The product, formation, definition and definition shape of one part.
fn product(
    w: &mut Writer,
    p: &Part<'_>,
    name: &str,
    pctx: u64,
    pdctx: u64,
) -> Result<[u64; 4], P21Error> {
    let prod = w.add_distinct(Instance::simple(
        "PRODUCT",
        vec![s(p.part_number), s(name), s(p.description), refs(&[pctx])],
    ))?;
    let pdf = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION_FORMATION",
        vec![
            s(p.revision),
            s(p.formation_description.unwrap_or("")),
            r(prod),
        ],
    ))?;
    let d = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION",
        vec![
            s(p.definition_id.unwrap_or("design")),
            s(p.definition_description.unwrap_or("")),
            r(pdf),
            r(pdctx),
        ],
    ))?;
    let pds = w.add_distinct(Instance::simple(
        "PRODUCT_DEFINITION_SHAPE",
        vec![s(""), s(""), r(d)],
    ))?;
    Ok([prod, pdf, d, pds])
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

/// The parts with the number and the revision of one before them. The file keeps the schema's
/// rule (`PRODUCT_DEFINITION_FORMATION.UR1`, one id under one product), as each part has a product
/// of its own. Files give this too, such as one formation with two definitions, each a part when
/// read, so it refuses nothing.
fn same_revisions(parts: &[Part<'_>], order: &[usize]) -> Vec<(usize, Omitted)> {
    let mut seen = BTreeMap::new();
    let mut out = Vec::new();
    for &part in order {
        let Some(p) = parts.get(part).filter(|p| !p.part_number.is_empty()) else {
            continue;
        };
        let first = *seen.entry((p.part_number, p.revision)).or_insert(part);
        if first != part {
            out.push((part, Omitted::SameRevision { first }));
        }
    }
    out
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

/// A geometric representation context in the writer's length unit, radians and steradians that
/// states `uncertainty` mm, in that unit, as its distance accuracy.
fn context(w: &mut Writer, units: [u64; 3], uncertainty: f64) -> Result<u64, P21Error> {
    let unc = w.add_distinct(Instance::simple(
        "UNCERTAINTY_MEASURE_WITH_UNIT",
        vec![
            Param::typed("LENGTH_MEASURE", Param::Real(w.length(uncertainty))),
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

/// The millimetre, shared.
pub(crate) fn millimetre(w: &mut Writer) -> Result<u64, P21Error> {
    metre(w, Param::Enum("MILLI".into()))
}

/// The metre with the SI `prefix`, shared.
pub(crate) fn metre(w: &mut Writer, prefix: Param) -> Result<u64, P21Error> {
    w.add(Instance::complex(vec![
        Record::new("LENGTH_UNIT", vec![]),
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("SI_UNIT", vec![prefix, Param::Enum("METRE".into())]),
    ]))
}

/// The unit the writer states lengths in, shared: the one every context and derived unit names.
/// An inch and a foot are converted from the millimetre (the pin's `length_unit`).
pub(crate) fn length_unit(w: &mut Writer) -> Result<u64, P21Error> {
    let unit = w.length_unit();
    let name = match unit {
        LengthUnit::Millimetre => return millimetre(w),
        LengthUnit::Centimetre => return metre(w, Param::Enum("CENTI".into())),
        LengthUnit::Metre => return metre(w, Param::Unset),
        LengthUnit::Inch => "INCH",
        LengthUnit::Foot => "FOOT",
    };
    converted(w, (name, unit.mm()), "LENGTH_UNIT")
}

/// The unit `name` of `size` millimetres or radians, as `kind` says, shared.
pub(crate) fn converted(
    w: &mut Writer,
    (name, size): (&str, f64),
    kind: &str,
) -> Result<u64, P21Error> {
    let (own, length, entity, measure) = if kind == "LENGTH_UNIT" {
        let entity = "LENGTH_MEASURE_WITH_UNIT";
        (millimetre(w)?, 1.0, entity, "LENGTH_MEASURE")
    } else {
        let entity = "PLANE_ANGLE_MEASURE_WITH_UNIT";
        (radian(w)?, 0.0, entity, "PLANE_ANGLE_MEASURE")
    };
    let powers = [length, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0].map(Param::Real);
    let powers = w.add(Instance::simple("DIMENSIONAL_EXPONENTS", powers.to_vec()))?;
    let factor = w.add(Instance::simple(
        entity,
        vec![Param::typed(measure, Param::Real(size)), r(own)],
    ))?;
    w.add(Instance::complex(vec![
        Record::new("CONVERSION_BASED_UNIT", vec![s(name), r(factor)]),
        Record::new(kind, vec![]),
        Record::new("NAMED_UNIT", vec![r(powers)]),
    ]))
}

/// The radian, shared.
fn radian(w: &mut Writer) -> Result<u64, P21Error> {
    w.add(Instance::complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new("PLANE_ANGLE_UNIT", vec![]),
        Record::new("SI_UNIT", vec![Param::Unset, Param::Enum("RADIAN".into())]),
    ]))
}

/// The writer's length unit, the radian and the steradian.
fn units(w: &mut Writer) -> Result<[u64; 3], P21Error> {
    let length = length_unit(w)?;
    let rad = radian(w)?;
    let sr = w.add(Instance::complex(vec![
        Record::new("NAMED_UNIT", vec![Param::Derived]),
        Record::new(
            "SI_UNIT",
            vec![Param::Unset, Param::Enum("STERADIAN".into())],
        ),
        Record::new("SOLID_ANGLE_UNIT", vec![]),
    ]))?;
    Ok([length, rad, sr])
}

/// The material `m` as the properties of `of` (a part's `PRODUCT_DEFINITION`, an occurrence or a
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

/// Puts `items` on the layer `name`, if it is not blank.
fn on_layer<'a>(layers: &mut Vec<(&'a str, Vec<u64>)>, name: &'a str, items: &[u64]) {
    let name = name.trim();
    if name.is_empty() || items.is_empty() {
        return;
    }
    match layers.iter_mut().find(|(layer, _)| *layer == name) {
        Some((_, assigned)) => assigned.extend(items),
        None => layers.push((name, items.to_vec())),
    }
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

/// The entity written first for each face of `written`, where any is `asked` for.
fn first_of_each(written: &[(FaceId, u64)], asked: bool) -> BTreeMap<FaceId, u64> {
    let of = if asked { written } else { &[] };
    let mut first = BTreeMap::new();
    for &(face, entity) in of {
        first.entry(face).or_insert(entity);
    }
    first
}

/// What of the cut faces of `written` is not at the resolution, and which faces were not cut.
fn cuts_of(written: &topology::Out, out: &mut Written) {
    for &(entity, accuracy) in &written.cuts {
        out.accuracies.push(EntityAccuracy { entity, accuracy });
    }
    out.uncut.extend(&written.uncut);
}

/// Writes the part tree under `root` as one AP242 file.
///
/// `cx` gives the document (its resolution is the context's uncertainty), the budget, the stop
/// flag and the memo the validation properties' mass integrals use.
///
/// # Errors
///
/// [`WriteError`]: nothing to write, a bad child or a cycle, a body the file has no form for
/// (a procedural surface, a shell of wires), a faulty or over-budget scan, an instance the
/// exchange structure refuses, only
/// with [`OnUnwritable::Refuse`] a scan, PMI record or piece of drawn PMI that does not write, or
/// `cx.stop` set while writing a part, its validation properties or the scan lists.
pub fn write(
    parts: &[Part<'_>],
    root: usize,
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Written, WriteError> {
    write_composite(parts, root, &Composite::default(), opts, cx)
}

/// [`write`], with the layers `laminates` some of the parts are made of ([`composite`]). They
/// need edition 4: by default the file is in that one, and one named before it is written
/// without them, each table and instruction listed ([`Omitted::Composite`]). An instruction
/// missing its ply or its place can be left out without losing the table. A table that
/// would not read back as given is left out whole. Either omission refuses the file with
/// [`OnUnwritable::Refuse`]. A part used as a layer is written, though nothing places it.
/// How many layers one read follows
/// ([`MAX_LINKS`](crate::composite::MAX_LINKS)) is the reader's own limit, for which no table is
/// left out. With no layers this is [`write`].
///
/// # Errors
///
/// As [`write`], a body of a ply that does not write, and, only with [`OnUnwritable::Refuse`],
/// layers that do not.
pub fn write_composite(
    parts: &[Part<'_>],
    root: usize,
    laminates: &Composite<'_>,
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Written, WriteError> {
    write_with(
        parts,
        root,
        &BTreeMap::new(),
        laminates,
        opts,
        &Given::all(&opts.nets),
        &pmi::first,
        cx,
    )
}

/// [`write`], with the parts of `external` defined by the files it names ([`files`]), the nets
/// `kept` for this file, and `first` saying which edition a PMI record needs.
#[allow(clippy::too_many_arguments)]
fn write_with(
    parts: &[Part<'_>],
    root: usize,
    external: &BTreeMap<usize, &str>,
    laminates: &Composite<'_>,
    opts: &WriteOptions,
    kept: &Given<'_>,
    first: pmi::First<'_>,
    cx: &mut Cx<'_>,
) -> Result<Written, WriteError> {
    let (mut out, w) = instances(parts, root, external, laminates, opts, kept, first, cx)?;
    // A body not certified says so in the file, after the caller's own lines (research 105
    // §5.3: a reader takes the writer's from the end); a certified body's file is unchanged.
    let mut lines = opts.description.clone();
    if !external.is_empty() {
        lines.push(files::PRACTICE.to_owned());
    }
    if out
        .needing
        .iter()
        .any(|n| matches!(n.element, Element::Table { .. }))
    {
        lines.push(composite::PRACTICE.to_owned());
    }
    let is_id = |o: &&(usize, Omitted)| matches!(o.1, Omitted::Id { .. });
    let identified = opts.ids.len() > out.omitted.iter().filter(is_id).count();
    if identified && !lines.iter().any(|l| l == PRACTICE) {
        lines.push(PRACTICE.to_owned());
    }
    lines.extend(out.provenance.lines());
    out.file = finish(
        w,
        out.edition,
        &opts.file_name,
        lines,
        !out.scans.is_empty(),
        &|| cx.stop.is_set(),
    )?;
    Ok(out)
}

/// Give the instances their AP242 header and write the exchange as Part 21 text.
fn finish(
    w: Writer,
    edition: Ap242Edition,
    name: &FileName,
    lines: Vec<String>,
    has_scans: bool,
    stopped: &dyn Fn() -> bool,
) -> Result<File, WriteError> {
    let description = FileDescription {
        description: lines,
        implementation_level: "2;1".to_owned(),
    };
    let header = Header::new(&description, name, &[edition::schema(edition)]);
    File::from_exchange(Exchange::new(header, w.finish(None)), has_scans, stopped)
}

/// What [`write`] with the same input and options takes and leaves out, and no file: for a
/// caller to show before anything is saved.
///
/// It is the write but for the header and the text, which cannot fail, so the answers are the
/// same, and the validation properties are measured for them too.
///
/// # Errors
///
/// As [`write`].
pub fn plan(
    parts: &[Part<'_>],
    root: usize,
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Plan, WriteError> {
    plan_with(
        parts,
        root,
        &BTreeMap::new(),
        &Composite::default(),
        opts,
        &Given::all(&opts.nets),
        cx,
    )
}

/// [`plan`] for [`write_composite`].
///
/// # Errors
///
/// As [`write_composite`].
pub fn plan_composite(
    parts: &[Part<'_>],
    root: usize,
    laminates: &Composite<'_>,
    opts: &WriteOptions,
    cx: &mut Cx<'_>,
) -> Result<Plan, WriteError> {
    let kept = Given::all(&opts.nets);
    plan_with(parts, root, &BTreeMap::new(), laminates, opts, &kept, cx)
}

/// [`plan`], with the parts of `external` defined by the files it names ([`files`]), and the nets
/// `kept` for this file.
fn plan_with(
    parts: &[Part<'_>],
    root: usize,
    external: &BTreeMap<usize, &str>,
    laminates: &Composite<'_>,
    opts: &WriteOptions,
    kept: &Given<'_>,
    cx: &mut Cx<'_>,
) -> Result<Plan, WriteError> {
    let first = &pmi::first;
    let out = instances(parts, root, external, laminates, opts, kept, first, cx)?.0;
    Ok(Plan {
        edition: out.edition,
        needing: out.needing,
        omitted: out.omitted,
        pmi_without_standard: out.pmi_without_standard,
    })
}

/// Every instance of the file [`write`] gives, and what it says of them: all but the file.
/// `external` names the parts' files ([`files`]), `kept` has the nets that go into this one, and
/// `first` says which edition a PMI record needs.
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one file written in its order: every refusal first, then the instances"
)]
fn instances(
    parts: &[Part<'_>],
    root: usize,
    external: &BTreeMap<usize, &str>,
    laminates: &Composite<'_>,
    opts: &WriteOptions,
    kept: &Given<'_>,
    first: pmi::First<'_>,
    cx: &mut Cx<'_>,
) -> Result<(Written, Writer), WriteError> {
    if root >= parts.len() {
        return Err(WriteError::Nothing);
    }
    let placed = reached(parts, root)?;
    let refuse = opts.unwritable == OnUnwritable::Refuse;
    // The tables that write, and the parts they use as layers. In an edition named before the
    // fourth there are none, and a part used as a layer alone is in no place: `reach` is final
    // before anything is asked of the parts.
    let mut laid = composite::Held::check(laminates, parts.len());
    let mut reach = laid.reached(laminates, parts, &placed)?;
    laid.check_instructions(laminates);
    if laid.within(opts.edition) {
        reach = placed;
    }
    laid.refused(refuse)?;
    let order: Vec<usize> = (0..parts.len())
        .filter(|&i| reach.get(i).copied().unwrap_or(false))
        .collect();
    let drawn = mesh::check(&opts.meshes, parts, &reach, opts.unwritable, &|| {
        cx.stop.is_set()
    })?;
    let scans = scan::check(opts, &reach, &|| cx.stop.is_set())?;
    let has_construction = order
        .iter()
        .filter_map(|&i| parts.get(i))
        .any(|p| !p.construction.is_empty());
    let no_other_geometry = !has_construction
        && external.is_empty()
        && drawn.kept.is_empty()
        && !order
            .iter()
            .filter_map(|&i| parts.get(i))
            .any(|p| !p.curves.is_empty() || p.bodies.iter().any(|b| b.body.faces().len() > 0));
    if no_other_geometry && scans.is_empty() {
        return Err(WriteError::Nothing);
    }
    let scan_edition = ScanCause::Edition { first: scan::FIRST };
    if (refuse || no_other_geometry)
        && opts.edition == EditionChoice::Named(Ap242Edition::First)
        && let Some(&scan) = scans.values().flatten().min()
    {
        return Err(WriteError::Scan {
            scan,
            cause: scan_edition,
        });
    }
    // A material's density is refused before anything is written (the pin's
    // `ExportError::Material`).
    let no_density = |m: &Material| !(m.density.is_finite() && m.density > 0.0);
    for &pi in &order {
        let children = parts.get(pi).map_or(&[][..], |p| p.children.as_slice());
        if let Some(child) = children
            .iter()
            .position(|c| c.material.is_some_and(no_density))
        {
            return Err(WriteError::ChildDensity { part: pi, child });
        }
        for (bi, b) in parts
            .get(pi)
            .map_or(&[][..], |p| p.bodies.as_slice())
            .iter()
            .enumerate()
        {
            if b.material.is_some_and(no_density) {
                return Err(WriteError::Body {
                    part: pi,
                    body: bi,
                    cause: BodyCause::Density,
                });
            }
        }
    }
    let mut omitted = same_revisions(parts, &order);
    for (part, fault) in attributes::faults(parts, &order) {
        if opts.unwritable == OnUnwritable::Refuse {
            return Err(fault.error(part));
        }
        omitted.push((part, fault.omitted()));
    }
    let missing = |&(part, body): &(usize, usize)| {
        let used = part >= parts.len() || reach.get(part) == Some(&true);
        let bodies = parts.get(part).map_or(0, |p| p.bodies.len());
        used && body >= bodies
    };
    let stopped = || cx.stop.is_set();
    let none: Vec<_> =
        primitive::gather(opts.primitives.keys(), &stopped, |key @ &(part, body)| {
            missing(key).then_some((
                part,
                Omitted::Primitive {
                    body,
                    cause: PrimitiveCause::NotABody,
                },
            ))
        })?;
    omitted.extend(none);
    let none: Vec<_> = primitive::gather(opts.sweeps.keys(), &stopped, |key @ &(part, body)| {
        missing(key).then_some((
            part,
            Omitted::Sweep {
                body,
                cause: SweepCause::NotABody,
            },
        ))
    })?;
    omitted.extend(none);
    let none: Vec<_> = primitive::gather(opts.trees.keys(), &stopped, |key @ &(part, body)| {
        let cause = TreeCause::NotABody;
        missing(key).then_some((part, Omitted::Tree { body, cause }))
    })?;
    omitted.extend(none);
    // The records and the edition before the first instance: the second states the protocol's
    // year. A record that does not write is out first, so that it asks for no edition.
    let refused = |part: usize, held: &pmi::Held<'_>| {
        if opts.unwritable != OnUnwritable::Refuse {
            return Ok(());
        }
        let mut unwritten = held.modifiers_left_out().map(|(record, _, word)| {
            let word = word.to_owned();
            let cause = if matches!(record, crate::pmi::Record::Dimension(_)) {
                PmiCause::TooManyModifiers { word }
            } else {
                PmiCause::UnknownModifier { word }
            };
            (record, cause)
        });
        if let Some((record, cause)) = held.left.first().cloned().or_else(|| unwritten.next()) {
            return Err(WriteError::Pmi {
                part,
                record,
                cause,
            });
        }
        match held.standard_left_out() {
            Some(standard) => Err(WriteError::Standard {
                part,
                standard: standard.clone(),
            }),
            None => Ok(()),
        }
    };
    let mut needs = Needs::default();
    for &scan in scans.values().flatten() {
        needs.add(Element::Scan { scan }, scan::FIRST);
    }
    let mut held: BTreeMap<usize, pmi::Held<'_>> = BTreeMap::new();
    for &pi in &order {
        if let Some(p) = parts.get(pi) {
            let mut checked = pmi::check(
                &p.bodies,
                &p.pmi,
                opts.length_unit,
                opts.validation.is_some(),
            );
            checked.within_own(&p.pmi, first);
            refused(pi, &checked)?;
            pmi::needs(pi, &p.pmi, &checked.records, first, &mut needs);
            held.insert(pi, checked);
        }
    }
    laid.needs(&mut needs);
    let refused_id = |ids: &ids::Held<'_>| match ids.left.first() {
        Some((at, cause)) if opts.unwritable == OnUnwritable::Refuse => Err(WriteError::Id {
            at: *at,
            cause: cause.clone(),
        }),
        _ => Ok(()),
    };
    // The drawn PMI after the records it shows: what of it writes, and the edition that needs.
    let mut held_drawn: BTreeMap<usize, drawn::Held<'_>> = BTreeMap::new();
    for d in &opts.drawn {
        if !order.contains(&d.part) || held_drawn.contains_key(&d.part) {
            return Err(WriteError::DrawnPart { part: d.part });
        }
        held_drawn.insert(d.part, drawn::Held::all(d));
    }
    let refused_drawn = |part: usize, held: &drawn::Held<'_>| match held.left.first() {
        Some((piece, cause)) if opts.unwritable == OnUnwritable::Refuse => Err(WriteError::Drawn {
            part,
            piece: *piece,
            cause: cause.clone(),
        }),
        _ => Ok(()),
    };
    let ids = ids::Held::check(&opts.ids, parts, &held);
    refused_id(&ids)?;
    ids.needs(&mut needs);
    let zone = cx.doc.resolution().zone().mm();
    let mut view_names: BTreeSet<&str> = BTreeSet::new();
    for (&pi, drawn) in &mut held_drawn {
        if let (Some(p), Some(held)) = (parts.get(pi), held.get(&pi)) {
            drawn.check(&p.bodies, &p.pmi, &held.records, zone, &mut view_names);
            refused_drawn(pi, drawn)?;
            drawn.needs(pi, &mut needs);
        }
    }
    let refused_net = |nets: &nets::Held<'_>| match nets.left.first() {
        Some((at, cause)) if refuse => Err(WriteError::Net {
            at: *at,
            cause: *cause,
        }),
        _ => Ok(()),
    };
    let mut nets = nets::Held::check(kept, parts, &held, &drawn.kept);
    refused_net(&nets)?;
    nets.needs(&mut needs);
    let mut taken = needs.take(opts.edition);
    let given = laminates;
    let (laminates, ply_of) = laid.kept(given);
    for (&pi, held) in &mut held {
        if let Some(p) = parts.get(pi) {
            held.within(&p.pmi, first, &taken);
            refused(pi, held)?;
            let unruly = held.unruly().next();
            if let (OnUnwritable::Refuse, Some((record, cause))) = (opts.unwritable, unruly) {
                return Err(WriteError::Pmi {
                    part: pi,
                    record,
                    cause,
                });
            }
        }
    }
    // Then the validation properties on the records that are in the file, each a need of its own.
    let mut checks: BTreeMap<usize, (pmi::Checks, StepBudget)> = BTreeMap::new();
    if let Some(accuracy) = opts.validation {
        for (&pi, held) in &held {
            let Some(p) = parts.get(pi).filter(|_| !held.records.is_empty()) else {
                continue;
            };
            let mut budget = cx.budget();
            let measure = pmi::Measure {
                accuracy,
                scratch: cx.scratch,
                budget: &mut budget,
                stop: cx.stop,
            };
            let mut found = pmi::checks(&p.bodies, &held.records, measure);
            found.settle(|record, first| taken.need(Element::Check { part: pi, record }, first));
            let left = found.left().next();
            if let (OnUnwritable::Refuse, Some((record, cause))) = (opts.unwritable, left) {
                return Err(WriteError::Pmi {
                    part: pi,
                    record,
                    cause,
                });
            }
            checks.insert(pi, (found, budget));
        }
    }
    let ids = ids.within(&taken);
    refused_id(&ids)?;
    // An edition named may have taken a PMI record that is an anchor.
    if held.values().any(|h| !h.left.is_empty()) {
        nets = nets::Held::check(kept, parts, &held, &drawn.kept);
    }
    let nets = nets.within(&taken);
    let preserved = nets.filters();
    for (&part, held) in &mut held {
        held.check_filters(part, &preserved, &nets.offered_filters, &taken);
        if refuse && let Some((record, cause)) = held.filter_fault() {
            return Err(WriteError::Pmi {
                part,
                record: *record,
                cause: cause.clone(),
            });
        }
    }
    refused_net(&nets)?;
    if let (true, Some(unnamed)) = (refuse, nets.unnamed().next()) {
        return Err(WriteError::Unnamed(unnamed));
    }
    let mut identified = ids::Entities::default();
    for (&pi, drawn) in &mut held_drawn {
        if let Some(held) = held.get(&pi) {
            drawn.within(&held.records, &taken);
            refused_drawn(pi, drawn)?;
        }
    }
    let mut anchored = nets::Entities::default();
    // What is written of each item, for what stands on it or names it.
    let by_item = !ids.is_empty() || !nets.is_empty() || !opts.occurrence_styles.is_empty();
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
    // The bodies whose faces a name or a mesh stands on, gathered once for all the requests.
    let mut by_faces: BTreeSet<(usize, usize)> = BTreeSet::new();
    if !(opts.primitives.is_empty() && opts.sweeps.is_empty() && opts.trees.is_empty()) {
        let names = opts.face_names.iter().map(|n| (n.part, Some(n.body)));
        let meshes = opts.meshes.iter().map(|m| (m.part, m.body));
        by_faces = primitive::gather(names.chain(meshes), &|| cx.stop.is_set(), |(p, b)| {
            Some((p, b?))
        })?;
    }
    let mut w = Writer::in_unit(opts.length_unit);
    let (pctx, pdctx) = application(&mut w, taken.edition)?;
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
        edition: taken.edition,
        needing: Vec::new(),
        uncertainty,
        faces: vec![Vec::new(); n],
        edges: vec![Vec::new(); n],
        vertices: vec![Vec::new(); n],
        meshes: Vec::new(),
        scans: Vec::new(),
        accuracies: Vec::new(),
        uncut: Vec::new(),
        validation: Vec::new(),
        mesh_validation: Vec::new(),
        omitted,
        nets: WrittenNets::default(),
        attributes: Vec::new(),
        pmi_owed: None,
        pmi_without_standard: Vec::new(),
    };
    let (mut pd, mut shape_rep, mut pds_of) = (vec![0u64; n], vec![0u64; n], vec![0u64; n]);
    let (mut product_of, mut formation_of) = (vec![0u64; n], vec![0u64; n]);
    let mut products = Vec::new();
    let mut curves = curves::Counts::default();
    let mut styled: Vec<u64> = Vec::new();
    let mut layers: Vec<(&str, Vec<u64>)> = Vec::new();
    // The names of the parts' global draughting models: a model's name is no other's (UR1).
    let mut models: BTreeSet<String> = BTreeSet::new();
    // The density unit, written with the first material.
    let mut density_unit: Option<u64> = None;
    // The reader lists the part's own items and those written for PMI together.
    let mut construction_left = crate::MAX_CONSTRUCTION;
    let mut attributes = Attributes::new(opts.validation.is_some(), ctx, unit_ids[0], unit_ids[1]);
    for &pi in &order {
        let (Some(p), Some(held)) = (parts.get(pi), held.get(&pi)) else {
            continue;
        };
        let records = &held.records;
        let pmi_drawn = held_drawn.get(&pi);
        let name = product_name(p);
        let [prod, pdf, d, pds] = product(&mut w, p, &name, pctx, pdctx)?;
        products.push(prod);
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
        if let Some(file) = external.get(&pi) {
            files::reference(&mut w, file, d, srep, ctx)?;
        }
        construction_left = construction_left.checked_sub(p.construction.len()).ok_or(
            WriteError::ConstructionLimit {
                part: pi,
                item: construction_left,
            },
        )?;
        construction::write(&mut w, pi, &p.construction, srep, ctx, cx.stop)?;
        identified.part(pi, d, pds);
        for slot in [
            (&mut pd, d),
            (&mut shape_rep, srep),
            (&mut pds_of, pds),
            (&mut product_of, prod),
            (&mut formation_of, pdf),
        ] {
            if let Some(x) = slot.0.get_mut(pi) {
                *x = slot.1;
            }
        }
        let (mut solids, mut sheets, mut csg) = (Vec::new(), Vec::new(), Vec::new());
        let mut sheets_from: Vec<Option<u64>> = Vec::with_capacity(p.bodies.len());
        let mut stated: Vec<validation::items::Written> = Vec::with_capacity(p.bodies.len());
        // Each written body's material and items, for its material property.
        let mut materials: Vec<(Option<&Material>, &str, Vec<u64>)> = Vec::new();
        // Each body's items, for the meshes tied to them.
        let mut written_items: Vec<Vec<u64>> = Vec::new();
        // Each body's faces once each time they are in the file, those written in pieces by
        // their first, and the surfaces of those.
        let mut whole_faces: Vec<Vec<(FaceId, u64)>> = Vec::with_capacity(p.bodies.len());
        let mut cut_surfaces: BTreeMap<u64, u64> = BTreeMap::new();
        for (bi, b) in p.bodies.iter().enumerate() {
            let mut budget = cx.budget();
            let face_name = |f: FaceId| {
                face_names
                    .get(&(pi, bi, f))
                    .map_or_else(String::new, |n| (*n).to_owned())
            };
            let mut named = pmi::named(records, bi);
            ids.name_edges(pi, bi, &mut named);
            drawn.name_edges(pi, bi, &mut named, &|| cx.stop.is_set())?;
            if let Some(drawn) = pmi_drawn {
                drawn.name(&mut named, bi);
            }
            nets.name_items(pi, bi, &mut named);
            let needs_boundary = || {
                by_item
                    || !given.is_empty()
                    || !p.pmi.is_empty()
                    || pmi_drawn.is_some()
                    || !b.faces.is_empty()
                    || !b.face_attributes.is_empty()
                    || by_faces.contains(&(pi, bi))
                    || (opts.validation.is_some()
                        && (opts.item_validation.bodies
                            || opts.item_validation.faces
                            || opts.item_validation.edges))
            };
            let sweep = opts.sweeps.get(&(pi, bi));
            let tree = opts.trees.get(&(pi, bi));
            if tree.is_some() && (sweep.is_some() || opts.primitives.contains_key(&(pi, bi))) {
                let cause = TreeCause::AnotherRequested;
                out.omitted.push((pi, Omitted::Tree { body: bi, cause }));
            }
            let constructed = if let Some(solid) = opts.primitives.get(&(pi, bi)) {
                if sweep.is_some() {
                    out.omitted.push((
                        pi,
                        Omitted::Sweep {
                            body: bi,
                            cause: SweepCause::PrimitiveRequested,
                        },
                    ));
                }
                match primitive::checked(&mut w, b, solid, needs_boundary(), cx)? {
                    Ok(id) => Some(id),
                    Err(cause) => {
                        out.omitted
                            .push((pi, Omitted::Primitive { body: bi, cause }));
                        None
                    }
                }
            } else if let Some(request) = sweep {
                match sweep::checked(&mut w, b, request, uncertainty, needs_boundary(), cx)? {
                    Ok(id) => Some(id),
                    Err(cause) => {
                        out.omitted.push((pi, Omitted::Sweep { body: bi, cause }));
                        None
                    }
                }
            } else if let Some(request) = tree {
                match tree::checked(&mut w, b, request, uncertainty, needs_boundary(), cx)? {
                    Ok(id) => Some(id),
                    Err(cause) => {
                        out.omitted.push((pi, Omitted::Tree { body: bi, cause }));
                        None
                    }
                }
            } else {
                None
            };
            let written = if let Some(id) = constructed {
                csg.push(id);
                topology::Out {
                    solids: vec![id],
                    ..topology::Out::default()
                }
            } else {
                topology::body(
                    &mut w,
                    b.body,
                    b.name,
                    &face_name,
                    &named,
                    uncertainty,
                    &mut budget,
                    cx.stop,
                )
                .map_err(|f| match f {
                    // The sign of a shell's volume was not measured to its end.
                    Fault::Body(BodyCause::Sign(_)) if cx.stop.is_set() => WriteError::Cancelled,
                    Fault::Body(cause) => WriteError::Body {
                        part: pi,
                        body: bi,
                        cause,
                    },
                    Fault::Exchange(e) => e.into(),
                    // Only the trial of a sweep's face ends so, and it writes no body.
                    Fault::Ended => WriteError::Cancelled,
                })?
            };
            let items: Vec<u64> = written
                .solids
                .iter()
                .copied()
                .chain(written.sheets)
                .chain(written.closed)
                .collect();
            if by_item {
                identified.body(pi, bi, &items);
            }
            if let Some(c) = b.colour {
                for &item in &items {
                    styled.push(style(&mut w, item, c)?);
                }
            }
            let asked = !b.faces.is_empty() || !written.loose.is_empty();
            let by_face = first_of_each(&written.faces, asked);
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
                if let Some(&id) = by_face.get(f) {
                    for id in written.all_of(id) {
                        styled.push(style(&mut w, id, c)?);
                    }
                }
            }
            whole_faces.push(written.whole_faces());
            cut_surfaces.extend(&written.surfaces);
            if !items.is_empty() {
                materials.push((b.material, b.name, items.clone()));
            }
            on_layer(&mut layers, b.layer, &items);
            written_items.push(items);
            sheets_from.push(written.sheets_from);
            stated.push(validation::items::Written {
                solids: written.solids.clone(),
                sheets: written.sheets.into_iter().chain(written.closed).collect(),
                sheets_from: written.sheets_from,
                rest: written.rest.clone(),
            });
            if constructed.is_none() {
                solids.extend(written.solids.iter().copied());
            }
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
            cuts_of(&written, &mut out);
            // A procedural face written as its net past the resolution (PF1477, the pin's
            // `as_form`): listed with the net's gap, and the write owes its certificate, in
            // the provenance it hands back (PF3474).
            for &(f, gap) in &written.loose {
                let entity = by_face.get(&f).copied();
                if let (Some(entity), Some(accuracy)) = (entity, gap) {
                    for entity in written.all_of(entity) {
                        out.accuracies.push(EntityAccuracy { entity, accuracy });
                    }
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
            if by_item {
                let faces = written.faces.iter().map(|&(f, id)| (Item::Face(f), id));
                let edges = written.edges.iter().map(|&(e, id, _)| (Item::Edge(e), id));
                let vertices = written.vertices.iter();
                let vertices = vertices.map(|&(v, id, _)| (Item::Vertex(v), id));
                identified.items(pi, bi, faces.chain(edges).chain(vertices));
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
        let sets = curves.write(&mut w, pi, &p.curves, cx.stop)?;
        let mut reps = [None; 4];
        for (slot, (kind, list)) in reps.iter_mut().zip([
            ("ADVANCED_BREP_SHAPE_REPRESENTATION", solids),
            ("MANIFOLD_SURFACE_SHAPE_REPRESENTATION", sheets),
            ("GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION", sets),
            ("CSG_SHAPE_REPRESENTATION", csg),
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
        // Only body representations can be named by the body's items and their PMI.
        let [solid_rep, sheet_rep, wire_rep, _] = reps;
        let reps = [solid_rep, sheet_rep];
        if let Some(indices) = scans.get(&pi) {
            if taken.holds(scan::FIRST) {
                out.scans.extend(scan::write(
                    &mut w,
                    &opts.scans,
                    indices,
                    &name,
                    srep,
                    ctx,
                    &|| cx.stop.is_set(),
                )?);
            } else {
                out.omitted.extend(indices.iter().map(|&scan| {
                    (
                        pi,
                        Omitted::Scan {
                            scan,
                            cause: scan_edition,
                        },
                    )
                }));
            }
        }
        let meshes = mesh::write(
            &mut w,
            &opts.meshes,
            &drawn.kept,
            &mesh::Anchors {
                part: pi,
                name: &name,
                shape: srep,
                ctx,
                bodies: &p.bodies,
                items: &written_items,
                faces: &whole_faces,
                surfaces: &cut_surfaces,
                edges: out.edges.get(pi).map_or(&[][..], Vec::as_slice),
                stopped: &|| cx.stop.is_set(),
            },
            cx,
        )?;
        if !nets.is_empty() {
            anchored.meshes(pi, &meshes.items);
            let entities = nets::PartEntities {
                product: prod,
                version: pdf,
                definition: d,
                shape: pds,
                representation: srep,
                reps,
                meshes: meshes.rep,
                sheets_from: sheets_from.clone(),
                assembly: !p.children.is_empty(),
            };
            anchored.part(pi, entities);
        }
        out.meshes.extend(&meshes.items);
        for &(mesh, _) in &meshes.items {
            if let Some(m) = opts.meshes.get(mesh) {
                out.omitted.extend(
                    m.unresolved_links()
                        .iter()
                        .map(|&issue| (pi, Omitted::UnresolvedMeshLink { mesh, issue })),
                );
            }
        }
        let left = drawn.left.iter();
        let left = left.filter(|(k, _)| opts.meshes.get(*k).is_some_and(|m| m.part == pi));
        out.omitted.extend(left.map(|(mesh, cause)| {
            let (mesh, cause) = (*mesh, cause.clone());
            (pi, Omitted::Mesh { mesh, cause })
        }));
        if let (OnUnwritable::Refuse, Some(&mesh)) = (opts.unwritable, meshes.unlinked.first()) {
            let cause = MeshCause::OuterLink;
            return Err(WriteError::Mesh { mesh, cause });
        }
        let unlinked = meshes.unlinked.iter();
        out.omitted
            .extend(unlinked.map(|&mesh| (pi, Omitted::MeshLink { mesh })));
        styled.extend(meshes.styled);
        for (layer, item) in meshes.layers {
            on_layer(&mut layers, layer, &[item]);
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
        attributes.on(&mut w, pi, Bearer::Part(d), &p.attributes)?;
        for (bi, b) in p.bodies.iter().enumerate() {
            let faces = out.faces.get(pi).and_then(|v| v.get(bi));
            let from = sheets_from.get(bi).copied().flatten();
            // A face is written once for each solid it bounds.
            let written = faces.into_iter().flatten().filter_map(|&(face, id)| {
                let sheet = from.is_some_and(|from| id >= from);
                let rep = if sheet { sheet_rep } else { solid_rep };
                Some((face, rep?, id))
            });
            attributes.faces(&mut w, pi, pds, b.face_attributes, written)?;
        }
        out.omitted
            .extend(held.omitted(&p.pmi).into_iter().map(|o| (pi, o)));
        out.omitted
            .extend(pmi_drawn.iter().flat_map(|d| d.omitted()).map(|o| (pi, o)));
        let drawn = pmi_drawn.filter(|d| !d.is_empty());
        if !records.is_empty() || drawn.is_some() {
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
                length: unit_ids[0],
                rad: unit_ids[1],
                ctx,
                solid_rep,
                sheet_rep,
                bodies: &bodies,
            };
            let mut checks = checks.remove(&pi);
            if let Some((checks, _)) = &checks {
                let left = checks.left();
                out.omitted
                    .extend(left.map(|(record, cause)| (pi, Omitted::Check { record, cause })));
            }
            let validation = checks.as_mut().zip(opts.validation);
            let validation = validation.map(|((checks, budget), accuracy)| {
                let measure = pmi::Measure {
                    accuracy,
                    scratch: cx.scratch,
                    budget,
                    stop: cx.stop,
                };
                (measure, &*checks)
            });
            let done = if records.is_empty() {
                pmi::Written::default()
            } else {
                pmi::write(&mut w, &anchors, records, validation)?
            };
            if done.without_standard {
                out.pmi_without_standard.push(pi);
            }
            construction_left = match construction_left.checked_sub(done.supplemental) {
                Some(left) => left,
                // The PMI names its items itself, so a file without a list of its own loses
                // nothing where the reader's list ends.
                None if !has_construction => 0,
                None => {
                    return Err(WriteError::ConstructionLimit {
                        part: pi,
                        item: p.construction.len() + construction_left,
                    });
                }
            };
            identified.records(pi, done.entities);
            anchored.records(pi, done.others);
            out.pmi_owed = out.pmi_owed.or(done.owed);
            for _ in 0..done.sampled {
                out.provenance.figures();
            }
            if let Some(drawn) = drawn {
                // An assembly is shown whole, through its own representation. A leaf
                // with only free curves needs its wireframe in both draughting models.
                let assembly = (!p.children.is_empty()).then_some(srep);
                let mut shown: Vec<_> = reps
                    .into_iter()
                    .flatten()
                    .chain(meshes.rep)
                    .chain(assembly)
                    .collect();
                if shown.is_empty() && drawn.views().next().is_some() {
                    shown.extend(wire_rep);
                }
                let context = drawn::Context {
                    at: &anchors,
                    records: &done.records,
                    shown,
                    origin,
                    edition: taken.edition,
                    zone,
                    global: drawn::global_name(&name, &opts.drawn, &mut models),
                    counts: opts.validation.is_some(),
                };
                drawn::write(&mut w, &context, drawn)?;
            }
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
            let faces = whole_faces.iter().map(Vec::as_slice);
            let bodies: Vec<&Brep> = p.bodies.iter().map(|b| b.body).collect();
            let each = bodies.iter().copied().zip(faces);
            let mut budget = cx.budget();
            let totals = validation::totals(pi, each, accuracy, cx.scratch, &mut budget, cx.stop);
            // The box rests on no integral: it stands or fails by itself.
            let (around, no_box) = match validation::bounds(&bodies, cx) {
                Ok(Some(b)) if b.stands(accuracy) => (Some(b), None),
                Ok(Some(b)) => (None, Some(Omitted::InexactBox { error: b.error })),
                Ok(None) => (None, None),
                Err(e) => (None, Some(Omitted::Box(e))),
            };
            let totals = totals.map(|v| match &around {
                Some(b) => Validation {
                    bounding_box: Some(b.corners),
                    bounding_box_error: b.error,
                    ..v
                },
                None => v,
            });
            match totals {
                Ok(v) if validation::within(&v, accuracy) => {
                    validation::state(&mut w, &v, &name, pds, ctx)?;
                    if !v.gaps_proved {
                        out.provenance.figures();
                    }
                    out.validation.push(v);
                }
                Ok(v) => out.omitted.push((pi, Omitted::Inexact(v))),
                Err(e) => out.omitted.push((pi, Omitted::Mass(e))),
            }
            if let Some(b) = around {
                validation::state_box(&mut w, b.corners, &name, pds, ctx)?;
            }
            out.omitted.extend(no_box.map(|o| (pi, o)));
            let items = validation::items::Items {
                part: pi,
                which: opts.item_validation,
                accuracy,
                bodies: &p.bodies,
                written: &stated,
                faces: &whole_faces,
                edges: out.edges.get(pi).map_or(&[][..], Vec::as_slice),
                reps,
                pds,
                ctx,
                length: unit_ids[0],
            };
            let (left, sampled) = items.write(&mut w, cx)?;
            for _ in 0..sampled {
                out.provenance.figures();
            }
            out.omitted.extend(left.into_iter().map(|o| (pi, o)));
        }
        if let Some(accuracy) = opts.validation {
            let meshes = validation::meshes::Meshes {
                part: pi,
                name: &name,
                all: &opts.meshes,
                items: &meshes.items,
                rep: meshes.rep,
                each: opts.item_validation.meshes,
                accuracy,
                pds,
                ctx,
            };
            let (stated, left) = meshes.write(&mut w)?;
            out.mesh_validation.extend(stated);
            out.omitted.extend(left.into_iter().map(|o| (pi, o)));
        }
        // It stays set: whatever above was not measured for it is not merely left out.
        if cx.stop.is_set() {
            return Err(WriteError::Cancelled);
        }
    }
    if !products.is_empty() {
        w.add_distinct(Instance::simple(
            "PRODUCT_RELATED_PRODUCT_CATEGORY",
            vec![s("part"), s(""), refs(&products)],
        ))?;
    }
    let mut relationships = BTreeMap::new();
    let mut placed = Vec::new();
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
                    if c.reference_designator.is_empty() {
                        Param::Unset
                    } else {
                        s(c.reference_designator)
                    },
                ],
            ))?;
            identified.occurrence(pi, k, nauo);
            attributes.on(&mut w, pi, Bearer::Occurrence(nauo), &c.attributes)?;
            if let Some(m) = c.material {
                material_property(&mut w, &mut density_unit, nauo, m, ctx)?;
            }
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
            if !opts.occurrence_styles.is_empty() {
                relationships.insert((pi, k), rr);
            }
            anchored.occurrence(pi, k, pds, rr);
            placed.push(validation::assembly::Placed {
                parent: pi,
                child: c.part,
                index: k,
                placement: c.placement,
                name: nm,
                shape: pds,
            });
        }
    }
    if let Some(accuracy) = opts.validation {
        let ids = validation::assembly::Ids {
            definitions: &pd,
            shapes: &pds_of,
            ctx,
        };
        let left_out =
            validation::assembly::write(&mut w, &placed, parts, &out.validation, &ids, accuracy)?;
        out.omitted.extend(left_out);
    }
    if !laminates.is_empty() {
        let at = composite::Anchors {
            products: &product_of,
            formations: &formation_of,
            definitions: &pd,
            pctx,
            pdctx,
            ctx,
            length: unit_ids[0],
            rad: unit_ids[1],
            validation: opts.validation,
            zone,
            ply_of: &ply_of,
        };
        composite::write(&mut w, &laminates, &at, &mut out, cx)?;
        // As after each part: a ply's area not measured for the stop is not merely left out.
        if cx.stop.is_set() {
            return Err(WriteError::Cancelled);
        }
    }
    out.attributes = attributes.counts(&mut w, &pd)?;
    if !opts.occurrence_styles.is_empty() {
        style::occurrences(
            &mut w,
            parts,
            root,
            opts,
            &relationships,
            &identified,
            &mut styled,
            &mut out.omitted,
        )?;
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
    out.omitted.extend(laid.omitted(given, root));
    ids.write(&mut w, &identified)?;
    let left = ids.left.into_iter();
    out.omitted.extend(left.map(|(at, cause)| {
        let part = opts.ids.part(at).filter(|p| *p < parts.len());
        let part = part.unwrap_or(root);
        (part, Omitted::Id { at, cause })
    }));
    out.nets = nets.write(&mut w, &identified, &anchored)?;
    let left = nets.left.iter();
    out.omitted.extend(left.map(|&(at, cause)| {
        let part = nets.part(at).filter(|p| *p < parts.len());
        (part.unwrap_or(root), Omitted::Net { at, cause })
    }));
    let unnamed = nets
        .unnamed()
        .map(|unnamed| (root, Omitted::Unnamed(unnamed)));
    out.omitted.extend(unnamed);
    let left = edition::Left::of(&out.omitted, cx.stop)?;
    out.needing = taken.needing(|element| match element {
        Element::Table { table } => !laid.holds(table),
        Element::Pmi { part, record } | Element::Filter { part, record } => {
            left.record(part, record)
        }
        Element::Drawn { part, piece } => left.piece(part, piece),
        Element::Net { at } => !nets.holds(at),
        // A check is asked for only where the record is in the file. An identifier that is left
        // out asked for no edition, or for one the file is not in.
        Element::Check { .. }
        | Element::Id { .. }
        | Element::Scan { .. }
        | Element::Instruction { .. } => false,
    });
    Ok((out, w))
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
        bodies: bodies.to_vec(),
        ..Part::default()
    };
    write(&[part], 0, opts, cx)
}
