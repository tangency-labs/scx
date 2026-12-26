// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The PMI a file draws (graphic presentation): its callouts, what each is drawn with, the
//! annotation plane it lies on, the geometry and PMI records it is about, and the presentation
//! placeholders a receiving system draws a callout from.
//!
//! [`read`] gives them; [`crate::pmi`] reads what the PMI means. The two meet in
//! [`Link::definition`], the entity id of the dimension, tolerance or datum a callout shows.
//!
//! The entities follow the CAx-IF recommended practice for PMI (RP 4.1) and, for AP203 and
//! AP214, the one for polyline presentation (RP 2.3):
//! - a callout is a `DRAUGHTING_CALLOUT` (or a subtype) and its contents (§8.1.1, §8.3). In a file with none, as
//!   AP203 and AP214 files are, it is an annotation occurrence that a `DRAUGHTING_MODEL` or an
//!   `ANNOTATION_PLANE` holds; those of one name related by
//!   `ANNOTATION_OCCURRENCE_RELATIONSHIP`s are one callout (§8.3);
//! - its lines are the polylines, circles, arcs and composite curves of a
//!   `GEOMETRIC_CURVE_SET`, or the boundaries of an `ANNOTATION_FILL_AREA` (§8.1.1-2). Arcs are
//!   kept as arcs. In AP242 it may be tessellated instead (§8.2): the line strips and triangles
//!   of a `TESSELLATED_GEOMETRIC_SET`, moved to where a `REPOSITIONED_TESSELLATED_ITEM` puts
//!   them;
//! - its plane is a `PLANE` or a `PLANAR_BOX` (§9.1), whose x axis is the reading direction and
//!   whose z axis points to the reader;
//! - a `DRAUGHTING_MODEL_ITEM_ASSOCIATION` links it to a PMI record, a shape aspect or the whole
//!   part (§7.3, §9.3.1-2) and a `DRAUGHTING_CALLOUT_RELATIONSHIP` to another callout (§9.3.3);
//! - a placeholder is an `ANNOTATION_PLACEHOLDER_OCCURRENCE`, with its leader lines from AP242
//!   edition 3 on (§7.2).
//!
//! Text the file gives as characters, symbols and pictures is not read ([`Skip::Content`]): the
//! practice puts it on hold (§7.1). Every length is in millimetres, in the coordinates of the
//! representation that holds the callout, which are its part's. What is not read is listed with
//! why in [`Read::skipped`], and the rest is read.
//!
//! A file's lists are untrusted: what one curve set or aspect names can be named again by any
//! number of others, so all the callouts of a read share one budget of points
//! ([`MAX_POINTS`]), one of triangles ([`MAX_TRIANGLES`]), one of linked items ([`MAX_ITEMS`]) and
//! one of the entries of every list walked on the way ([`MAX_ENTRIES`]), asked before a list is
//! walked or memory is taken.

use std::collections::BTreeMap;

use scx_num::frame::Frame;
use scx_num::vector3d::Point3;
use scx_p21::units::UnitsFault;

use crate::pmi::FileItem;

mod component;
pub mod figures;
mod flat;
mod placeholder;
mod reader;
mod shapes;
mod strokes;
mod tessellated;
#[cfg(test)]
mod tests;

pub(crate) use component::{COMPONENT_PATH, aspect_of, definition_of, ends, location_of, path};
pub use component::{instances_along, instances_of};
pub use flat::NotFlat;
pub use placeholder::{Extent, Leader, LeaderEnd, LeaderPoint, Placeholder, Role, Symbol};
pub(crate) use placeholder::{boxed, frame, measure};
pub(crate) use reader::{Readers, association, name_of, refs, styled};
pub use reader::{read, read_until};
pub(crate) use shapes::{Shapes, mapped};
pub(crate) use strokes::turn;
pub use strokes::{Arc, Stroke, length};

/// Most points the drawings, placeholders and leader lines of one file have together, a point
/// shared by several drawings once for each.
pub const MAX_POINTS: usize = 1_000_000;
/// Most triangles the drawings of one file have together.
pub const MAX_TRIANGLES: usize = 2_000_000;
/// Most callouts of one file that are read, by entity id; the rest are listed.
pub const MAX_CALLOUTS: usize = 10_000;
/// Deepest a composite curve, or a set of tessellated sets, is followed into its parts.
pub const MAX_DEPTH: usize = 32;
/// Most faces, edges and vertices the shape aspects of one file's callouts name together, each
/// aspect followed on the way to them counted as one.
pub const MAX_ITEMS: usize = 1_000_000;
/// Most entries of the lists the callouts of one file are read from, a list shared by several
/// counted once for each: curves and points of sets, strips, leader lines, and the planes and
/// models that show each. A name counts as one for every 16 bytes.
pub const MAX_ENTRIES: usize = 4_000_000;

/// The drawn PMI of a file.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Read {
    /// The callouts, by entity id.
    pub callouts: Vec<Callout>,
    /// The annotation planes, by entity id.
    pub planes: Vec<Plane>,
    /// The faces, edges, vertices and supplemental geometry of each shape aspect a callout is
    /// linked to ([`Link::definition`]), a datum feature's too; an aspect that names none is
    /// not here.
    pub aspects: BTreeMap<u64, Vec<FileItem>>,
    /// The way to each component a callout is linked to ([`LinkTo::Component`]), by the link's
    /// [`Link::definition`]: the `NEXT_ASSEMBLY_USAGE_OCCURRENCE`s from the assembly the callout
    /// is of down to the component. [`Read::components`] finds it in the product tree.
    pub paths: BTreeMap<u64, Vec<u64>>,
    /// What was not read, in the order it was met; what several callouts share is listed once
    /// for a cause, but for [`Skip::TooMuch`], listed each time.
    pub skipped: Vec<Skipped>,
}

impl Read {
    /// The callout `entity`.
    #[must_use]
    pub fn callout(&self, entity: u64) -> Option<&Callout> {
        self.callouts
            .binary_search_by_key(&entity, |c| c.entity)
            .ok()
            .and_then(|k| self.callouts.get(k))
    }
}

/// One annotation as its author knows it.
#[derive(Clone, Debug, PartialEq)]
pub struct Callout {
    /// Its `DRAUGHTING_CALLOUT`, or the annotation occurrence that stands for one (the lowest
    /// id of several related).
    pub entity: u64,
    /// The name its author sees (`Linear Size.1`).
    pub name: String,
    /// The part it belongs to: the `PRODUCT_DEFINITION_SHAPE` its links lead to, else the one
    /// part whose shape its models map, else the one part that shares its representation's
    /// context; none where nothing says.
    pub shape: Option<u64>,
    /// The `DRAUGHTING_MODEL`s that show it, itself or with its plane, by entity id.
    pub models: Vec<u64>,
    /// The annotation planes that hold it ([`Read::planes`]), by entity id.
    pub planes: Vec<u64>,
    /// What it is drawn with, in the order of the file; the first is its main content (§8.3.1).
    /// Empty for a callout that is a placeholder alone.
    pub drawings: Vec<Drawing>,
    /// Its placeholders; the schema allows one.
    pub placeholders: Vec<Placeholder>,
    /// What it is about, in the order of the links' ids.
    pub links: Vec<Link>,
    /// The callouts related to it, either way, by entity id. The relation has no direction of
    /// meaning (§9.3.3.1).
    pub related: Vec<u64>,
    /// Whether an `INVISIBILITY` of the file hides it or all of its contents.
    pub hidden: bool,
}

/// What a callout shows, by the four groups of RP 4.1 Table 18.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Shows {
    /// A geometric tolerance, or the general tolerance.
    Tolerance,
    /// A dimension.
    Dimension,
    /// A datum or a datum target.
    Datum,
    /// A note, a label, a surface or weld symbol, or a name the table does not have.
    Other,
}

impl Shows {
    /// The group of the name `presents` ([`Drawing::presents`], [`Placeholder::presents`]).
    #[must_use]
    pub fn of(presents: &str) -> Self {
        match presents {
            "angularity" | "circular runout" | "circularity" | "coaxiality" | "concentricity"
            | "cylindricity" | "flatness" | "parallelism" | "perpendicularity" | "position"
            | "profile of line" | "profile of surface" | "roundness" | "straightness"
            | "symmetry" | "total runout" | "general tolerance" => Self::Tolerance,
            "linear dimension" | "radial dimension" | "diameter dimension"
            | "angular dimension" | "ordinate dimension" | "curve dimension"
            | "general dimension" => Self::Dimension,
            "datum" | "datum target" => Self::Datum,
            _ => Self::Other,
        }
    }
}

impl Callout {
    /// What it shows: by the first name one of its drawings or placeholders gives.
    #[must_use]
    pub fn shows(&self) -> Shows {
        let drawn = self.drawings.iter().map(|d| &d.presents);
        let placed = self.placeholders.iter().map(|p| &p.presents);
        drawn
            .chain(placed)
            .find(|p| !p.is_empty())
            .map_or(Shows::Other, |p| Shows::of(p))
    }
}

/// One annotation occurrence of a callout: lines or areas of one look.
#[derive(Clone, Debug, PartialEq)]
pub struct Drawing {
    /// The annotation occurrence.
    pub entity: u64,
    /// The kind of PMI it shows, one of RP 4.1 Table 18's names (`flatness`,
    /// `linear dimension`) where the writer follows it; as the file has it, maybe empty.
    pub presents: String,
    /// Its lines, or the boundaries of its areas: each a chain of strokes.
    pub paths: Vec<Vec<Stroke>>,
    /// Whether the paths bound filled areas (an `ANNOTATION_FILL_AREA`): a point is filled
    /// where an odd number of boundaries go round it.
    pub filled: bool,
    /// Its filled areas as triangles, of a tessellated drawing; empty where it has none.
    pub triangles: Triangles,
    /// How its lines look, and its triangles.
    pub look: Look,
}

impl Drawing {
    /// The total length of its paths, mm: the `polyline curve length` of §10.2.3.1.1, or the
    /// `tessellated curve length` of §10.2.3.2.2.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.paths.iter().map(|p| length(p)).sum()
    }
}

/// Filled areas as triangles.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Triangles {
    /// The corners.
    pub points: Vec<Point3>,
    /// Each triangle's corners, as places in `points`. One that a strip has with a corner twice
    /// is left out.
    pub triangles: Vec<[u32; 3]>,
}

impl Triangles {
    /// The corners of each triangle.
    pub fn corners(&self) -> impl Iterator<Item = [Point3; 3]> + '_ {
        self.triangles.iter().filter_map(|t| {
            let [a, b, c] = t.map(|i| self.points.get(i as usize).copied());
            Some([a?, b?, c?])
        })
    }

    /// The area of the triangles, mm²: the `tessellated surface area` of §10.2.3.2.5.
    #[must_use]
    pub fn area(&self) -> f64 {
        self.corners()
            .map(|[a, b, c]| 0.5 * (b - a).cross(c - a).length())
            .sum()
    }
}

/// How the lines of a drawing look, each where the file says.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Look {
    /// Their colour, sRGB, each in `[0, 1]`.
    pub colour: Option<[f64; 3]>,
    /// Their width, mm.
    pub width: Option<f64>,
    /// The name of their font (`continuous`, `dashed`).
    pub font: Option<String>,
}

/// An annotation plane.
#[derive(Clone, Debug, PartialEq)]
pub struct Plane {
    /// The `ANNOTATION_PLANE`.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// Where it is: x the reading direction, y up, z to the reader. The callouts on it lie
    /// parallel to it, not always in it (§9.1).
    pub at: Frame,
    /// Its size from the frame's origin along x and y, mm, where the file gives a
    /// `PLANAR_BOX` instead of a `PLANE`.
    pub size: Option<[f64; 2]>,
    /// The callouts on it, by entity id.
    pub callouts: Vec<u64>,
}

/// A `DRAUGHTING_MODEL_ITEM_ASSOCIATION` of a callout.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Link {
    /// The association.
    pub entity: u64,
    /// What it links the callout to: a PMI record or a shape aspect, by its own entity id.
    pub definition: u64,
    /// The kind of thing the definition is.
    pub to: LinkTo,
    /// The placeholder it names (`DRAUGHTING_MODEL_ITEM_ASSOCIATION_WITH_PLACEHOLDER`).
    pub placeholder: Option<u64>,
}

/// What a callout is linked to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum LinkTo {
    /// A dimensional size, or a linear or angular location.
    Dimension,
    /// A geometric tolerance.
    Tolerance,
    /// A datum feature or its datum.
    Datum,
    /// A datum target.
    DatumTarget,
    /// A `PROPERTY_DEFINITION`: a note's text (§7.4) or another property.
    Property,
    /// Geometry: a shape aspect that is no datum; [`Read::aspects`] has its items.
    Geometry,
    /// Geometry of a component of an assembly (§9.3.4): the `COMPONENT_PATH_SHAPE_ASPECT`'s own
    /// aspect on the component; [`Read::aspects`] has that one's items, and [`Read::paths`] the
    /// way to the component.
    Component {
        /// The shape aspect of the component's part.
        aspect: u64,
    },
    /// The whole part (§9.3.2).
    Part,
    /// Something else.
    Other,
}

/// An entity that was not read, or not whole.
#[derive(Clone, Debug, PartialEq)]
pub struct Skipped {
    /// The entity.
    pub entity: u64,
    /// Why.
    pub why: Skip,
}

/// Why something of a file's drawn PMI was not read.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Skip {
    /// No `DRAUGHTING_MODEL` or `ANNOTATION_PLANE` holds this occurrence, and no callout has it
    /// among its contents: an annotation of a drawing sheet, say.
    NotShown,
    /// The representation that holds it has no units that read.
    Units(UnitsFault),
    /// Its content is of a kind that is not read (characters, a symbol, a picture): its entity
    /// type.
    Content(String),
    /// A curve of a kind an annotation is not drawn with, or one that does not read: its entity
    /// type. The other curves of its set are read.
    Curve(String),
    /// It restyles a part of another occurrence (§8.5); the drawing keeps the look of the whole.
    Restyled,
    /// It has no placement that reads.
    Placement,
    /// A placeholder's point or leader line is of a kind the practice does not have: its
    /// entity type.
    Point(String),
    /// A link to something that is no callout, or a relation of something that is none.
    NoCallout,
    /// The aspect names no geometry: a callout may be about none, as a note is.
    NoItems,
    /// The aspect names something that is not a face, an edge, a vertex or supplemental
    /// geometry, such as a tessellated face: its entity.
    NotAnItem(u64),
    /// The way to a component of an assembly is missing, or does not lead from one occurrence to
    /// the next.
    Path,
    /// It has more points, triangles, items or entries than the budget of the read has left.
    TooMuch,
    /// The caller's stop was set before it was read ([`read_until`]).
    Cancelled,
    /// An entity is missing, or is not what its place needs.
    Broken,
}

impl Skip {
    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotShown => "callout_not_shown",
            Self::Units(_) => "callout_units",
            Self::Content(_) => "callout_content",
            Self::Curve(_) => "callout_curve",
            Self::Restyled => "callout_restyled",
            Self::Placement => "callout_placement",
            Self::Point(_) => "callout_point",
            Self::NoCallout => "callout_no_callout",
            Self::NoItems => "callout_no_items",
            Self::NotAnItem(_) => "callout_not_an_item",
            Self::Path => "callout_path",
            Self::TooMuch => "callout_too_much",
            Self::Cancelled => "callout_cancelled",
            Self::Broken => "callout_broken",
        }
    }
}

/// What the drawings of a read may still take.
struct Budget {
    points: usize,
    triangles: usize,
    entries: usize,
}

/// An entity type to name in a [`Skip`]; none of a schema's is as long as what is cut off.
pub(crate) fn word(name: &str) -> String {
    name.chars().take(128).collect()
}

/// The points of a leader line or a placeholder, as points of the kernel.
fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}
