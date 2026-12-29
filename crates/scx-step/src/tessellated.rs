// Written for solidcorex. Apache-2.0.
//! AP242 tessellated geometry (PT29, the pin's `step_in/tessellated.rs`): the meshes a file's
//! representations list, in millimetres (each in its representation's units). The read is
//! from the public EXPRESS definitions of the entities and the CAx-IF Recommended Practices
//! for 3D Tessellated Geometry 1.1.
//!
//! - **What is read**: `TRIANGULATED_SURFACE_SET` and `TRIANGULATED_FACE`, and their `COMPLEX_`
//!   forms (strips and fans); `TESSELLATED_SHELL` and `TESSELLATED_SOLID` of such faces;
//!   `TESSELLATED_CURVE_SET`, `TESSELLATED_POINT_SET` and `TESSELLATED_WIRE`; and
//!   `TESSELLATED_GEOMETRIC_SET` of any of these, each placed where a
//!   `REPOSITIONED_TESSELLATED_ITEM` puts it. Cubic Bézier faces and edges, an edge or
//!   vertex that a representation lists by itself and any other item are
//!   [`TessellatedError::Unsupported`]. A shell's or solid's tessellated edges and vertices
//!   repeat points of its faces and are not read. What a callout is drawn with is no mesh:
//!   [`crate::callouts`] reads it.
//! - **[`cubic_mesh`]** reads a cubic Bézier face on its own with an explicit control order
//!   and distance limit. The regular import never substitutes flat triangles for a curved face.
//! - **Point clouds** are read beside them: `POINT_CLOUD_DATASET` and its kinds with normals,
//!   colours and intensities, `POINT_CLOUD_SUPERDATASET` and `SCAN_3D_MODEL`. They are no
//!   tessellated items to the schema, but are listed, styled and placed as a point set is, and are
//!   one here ([`TessellatedPoints`] has what they give each point). [`Scanner`] gives the device
//!   and its frame at acquisition separately from the placements of the scan.
//!   A `TRIANGULATED_POINT_CLOUD_DATASET` is [`TessellatedError::Unsupported`].
//! - **[`TessellatedMesh`]** is the result: the file's points and triangles, the face of each
//!   triangle, whether they weld into a closed mesh, and the polylines and lone points.
//!   [`Reader`] reads one by its entity id. [`import`](crate::import) gives them
//!   beside the bodies ([`Import::meshes`](crate::Import::meshes), [`ImportedMesh`]) with
//!   names, colours, layers and the exact geometry they stand for; the product tree places
//!   them ([`ProductTree::meshes`](crate::ProductTree::meshes), [`PlacedMesh`]).
//! - **[`tessellated`]** gives each `TRIANGULATED_SURFACE_SET` as a manifold [`TriMesh`], where
//!   it is one, and no other item.
//!
//! A file's counts and indices are untrusted: each is checked against the file's own counts,
//! and all the items of a read share one budget of points and triangles, asked before memory
//! is taken. Point clouds have one of their own, so that a cloud takes no mesh its points.

use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::Document;
use scx_mesh::{MeshError, TriMesh, Weld, weld};
use scx_num::error::ErrorKind;
use scx_p21::product::{self, representation_params};
use scx_p21::units::{Context, MissingUnits, Unit, Units, UnitsFault, context};
use scx_p21::{Exchange, Instance, Param};

use crate::ReadOptions;
use crate::composite::layer_representations;

mod cloud;
mod cubic;
pub(crate) mod facets;
mod held;
mod item;
mod lines;
mod pieces;
mod placed;
mod reads;
mod scanner;
mod soup;

pub use cubic::{CubicMesh, CubicOrder, cubic_mesh};
pub use facets::Reader;
pub(crate) use held::Holders;
pub use item::{ImportedMesh, ListedMesh, MeshKind};
pub(crate) use item::{items_of, listed, parts};
pub use placed::{MAX_PLACED_MESHES, PlacedMesh};
pub(crate) use reads::Reads;
pub use reads::read;
pub use scanner::Scanner;
pub use soup::{
    GivenNormals, TessellatedCurve, TessellatedFace, TessellatedMesh, TessellatedPoints,
};
pub(crate) use soup::{read_error, welded};

/// Most times the solids, shells, wires and sets listed beside an item are looked through for
/// one that has it, over the whole file. A file that lists a face beside its one solid takes one
/// each time.
pub const MAX_LOOK_UPS: usize = 2_000_000;
/// Most points the coordinates lists of one file have, all that are read together (the pin's
/// bound).
pub const MAX_VERTICES: usize = 1_000_000;
/// Most triangles the items of one file have, all together (the pin's bound).
pub const MAX_TRIANGLES: usize = 2_000_000;
/// Most corners the polylines of the items of one file have, with the points of its point sets,
/// all together: as many as it may have points.
pub const MAX_CORNERS: usize = MAX_VERTICES;
/// Most items the solids, shells, wires and sets of one file list, all together: as many as it
/// may have points. An item counts for each time it is reached.
pub const MAX_ITEMS: usize = MAX_VERTICES;
/// Most points the point clouds of one file have, all together: as many as it may have points of
/// coordinates lists. A cloud counts for each item that has it.
pub const MAX_CLOUD_POINTS: usize = MAX_VERTICES;
/// Coordinates at or past this magnitude (mm) are refused (the pin's bound).
pub(crate) const MAX_COORDINATE: f64 = 1e9;

/// Why a tessellated item gave no mesh.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum TessellatedError {
    /// A tessellated item of a type that is not read, or not where it is: its entity type.
    Unsupported {
        /// The item.
        entity: u64,
        /// Its entity type.
        kind: String,
    },
    /// The item's data is not what its entity needs: which part is wrong.
    Malformed {
        /// The item, or the face or `COORDINATES_LIST` of it that is wrong.
        entity: u64,
        /// What is wrong.
        what: Malformed,
    },
    /// The item has more of something than the budget of the read still has
    /// ([`MAX_VERTICES`], [`MAX_TRIANGLES`], [`MAX_CORNERS`], [`MAX_ITEMS`],
    /// [`MAX_CLOUD_POINTS`]). None were read.
    TooMany {
        /// The item, or the `COORDINATES_LIST` or set of it.
        entity: u64,
        /// Of what.
        what: Counted,
        /// How many it has.
        count: usize,
        /// How many the budget had left.
        left: usize,
    },
    /// The representation's units do not read.
    Units {
        /// The representation.
        representation: u64,
        /// Why.
        fault: UnitsFault,
    },
    /// The triangles do not weld into a manifold mesh.
    Mesh {
        /// The item.
        entity: u64,
        /// The weld's refusal.
        cause: MeshError,
    },
    /// Rounding or a weld that removes triangles prevents a distance guarantee.
    Approximation {
        /// The cubic face.
        entity: u64,
    },
    /// The caller's stop was set before the item was read.
    Cancelled {
        /// The item.
        entity: u64,
    },
}

/// What a read's budget counts ([`TessellatedError::TooMany`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Counted {
    /// The points of coordinates lists, or those of point clouds.
    Points,
    /// Triangles.
    Triangles,
    /// The corners of polylines and the points of point sets.
    Corners,
    /// The items of solids, shells, wires and sets.
    Items,
}

/// What is wrong with a tessellated item's data.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Malformed {
    /// The coordinates are not a `COORDINATES_LIST`.
    Coordinates,
    /// A count is not an integer in `1..=` its cap.
    Count,
    /// A list is missing.
    List,
    /// The coordinates are not as many as `npoints`, or those of a cloud of a
    /// `POINT_CLOUD_SUPERDATASET` as `pts_per_sublist`.
    PointCount,
    /// A coordinate is not three finite numbers below the cap, or a repositioned item is put where
    /// a corner of the box around its coordinates list is past that.
    Coordinate,
    /// The normals, colours or intensities of a point cloud are not as many as its points.
    PointDataCount,
    /// A normal of a point cloud is not three finite numbers, a colour not three integers from 0 to
    /// 255, or an intensity no finite number.
    PointData,
    /// The normals are neither none, one nor `pnmax`.
    NormalCount,
    /// `pnindex` is neither empty (with `pnmax = npoints`) nor `pnmax` long.
    IndexCount,
    /// An index names no point.
    Index,
    /// No triangles.
    TriangleCount,
    /// A triangle is not three indices.
    Triangle,
    /// The cubic face gives normals or its control rows are not ten indices each.
    CubicFace,
    /// A triangle strip or fan is not a list of three indices or more.
    Strip,
    /// A polyline is not a list of two indices or more, or a curve or point set or a
    /// point cloud is empty.
    Run,
    /// An item of a shell, solid, wire or set is not an entity of the file.
    Item,
    /// The placement of a repositioned item is not an `AXIS2_PLACEMENT_3D` that reads.
    Placement,
    /// Sets are in each other too deep, or one holds itself.
    Nesting,
}

impl fmt::Display for Malformed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Coordinates => "the coordinates are not a coordinates list",
            Self::Count => "a count is not an integer in range",
            Self::List => "a list is missing",
            Self::PointCount => "the coordinates are not as many as the point count",
            Self::Coordinate => "a coordinate is not three finite numbers below the cap",
            Self::PointDataCount => {
                "the normals, colours or intensities are not as many as the points"
            }
            Self::PointData => "a normal, colour or intensity of a point does not read",
            Self::NormalCount => "the normals are neither none, one nor the stated count",
            Self::IndexCount => "the normal indices are not as many as stated",
            Self::Index => "an index names no point",
            Self::TriangleCount => "there are no triangles",
            Self::Triangle => "a triangle is not three indices",
            Self::CubicFace => "a cubic face needs empty normals and ten indices per triangle",
            Self::Strip => "a triangle strip or fan is not three indices or more",
            Self::Run => "a polyline is not two indices or more, or there are none",
            Self::Item => "it or an item of it is not in the file",
            Self::Placement => "its placement does not read",
            Self::Nesting => "its sets are nested too deep, or one holds itself",
        })
    }
}

impl TessellatedError {
    /// What the caller can do about it.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Unsupported { .. } => ErrorKind::Unsupported,
            Self::Malformed { .. } | Self::Units { .. } | Self::Approximation { .. } => {
                ErrorKind::Refused
            }
            Self::TooMany { .. } => ErrorKind::Exhausted,
            Self::Mesh { cause, .. } => cause.kind(),
            Self::Cancelled { .. } => ErrorKind::Cancelled,
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Unsupported { .. } => "tessellated_unsupported",
            Self::Malformed { .. } => "tessellated_malformed",
            Self::TooMany { .. } => "tessellated_too_many",
            Self::Units { .. } => "tessellated_units",
            Self::Mesh { .. } => "tessellated_mesh",
            Self::Approximation { .. } => "tessellated_approximation",
            Self::Cancelled { .. } => "tessellated_cancelled",
        }
    }
}

impl fmt::Display for TessellatedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported { entity, kind } => {
                write!(f, "#{entity}: tessellated geometry {kind} is not read")
            }
            Self::Malformed { entity, what } => write!(f, "#{entity}: malformed ({what})"),
            Self::TooMany {
                entity,
                what,
                count,
                left,
            } => write!(
                f,
                "#{entity}: {count} {}, more than the {left} the read's limit leaves",
                match what {
                    Counted::Points => "points",
                    Counted::Triangles => "triangles",
                    Counted::Corners => "corners of polylines and points",
                    Counted::Items => "items",
                }
            ),
            Self::Units {
                representation,
                fault,
            } => write!(
                f,
                "#{representation}: units do not read ({})",
                match fault {
                    UnitsFault::Missing(_) => "the context names no such unit",
                    UnitsFault::Conflicting(_) => "the context names two different such units",
                }
            ),
            Self::Mesh { entity, cause } => write!(f, "#{entity}: {cause}"),
            Self::Approximation { entity } => write!(
                f,
                "#{entity}: cannot bound the mesh within the requested distance"
            ),
            Self::Cancelled { entity } => write!(f, "#{entity}: cancelled"),
        }
    }
}

impl std::error::Error for TessellatedError {}

/// What a tessellated item is of that is no part of the file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum NotPart {
    /// A layer of a composite part (a ply, a core), or a laminate table or sequence:
    /// [`composite::read`](crate::composite::read) has the layers, and the import leaves them
    /// out of the parts ([`ImportWarning::PliesNotParts`](crate::ImportWarning::PliesNotParts)).
    Layer,
    /// Construction geometry
    /// ([`ProductTree::construction`](crate::ProductTree::construction)).
    Construction,
}

/// One tessellated item a representation lists.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Tessellated {
    /// The item.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// The first representation (by id) that lists it.
    pub representation: u64,
    /// What it is of, where that is no part: a caller that makes bodies of the meshes makes none
    /// of this one. `None` for any other, also one no product shows. It is a layer's where every
    /// representation that lists it is, by the rule that parts the exact bodies of
    /// [`Imported::layers`](crate::Imported::layers) from the others: one a part's shape lists
    /// too is the part's. Else it is construction geometry where every other representation that
    /// lists it holds that.
    pub of: Option<NotPart>,
    /// Its mesh in millimetres, or why not.
    pub mesh: Result<TriMesh, TessellatedError>,
}

/// Whether an entity type is a tessellated item or a point cloud or scan, which are read with them
/// (not a representation of them).
#[must_use]
pub fn is_name(name: &str) -> bool {
    // No schema's name is as long: one a file makes up is not searched for each reference to it.
    name.len() <= 256
        && (name.contains("TESSELLATED") || name.contains("TRIANGULATED") || is_scan_name(name))
        && !name.contains("REPRESENTATION")
}

/// Whether an entity type is a point cloud or a scan, and no tessellated item.
fn is_scan_name(name: &str) -> bool {
    name.starts_with("POINT_CLOUD_") || name == "SCAN_3D_MODEL"
}

/// Whether `e` is a point cloud or a scan. It stands for no body and has no triangles, so it is
/// not what a file gives its shape by, nor what a stated size of tessellated geometry is of.
pub(crate) fn is_scan(e: &Instance) -> bool {
    e.records().iter().any(|r| is_scan_name(&r.name))
}

pub(crate) fn is_item(e: &Instance) -> bool {
    e.records().iter().any(|r| is_name(&r.name))
}

/// Every tessellated item the file's simple `…REPRESENTATION` instances list, by entity id:
/// each `TRIANGULATED_SURFACE_SET` read as a manifold mesh in millimetres within `doc`
/// ([`mesh`]), or why not. A representation's units are its context's, `opts`'s assumed units
/// where it names none.
///
/// Its callers make bodies of what it reads. Solids, shells and faces are therefore
/// [`TessellatedError::Unsupported`] here, and are read by [`import`](crate::import) alone, as
/// data beside the bodies. Point clouds and scans, of which no body is made, are not listed here at
/// all: `import` reads them too.
#[must_use]
pub fn tessellated(ex: &Exchange, opts: &ReadOptions, doc: &Document) -> Vec<Tessellated> {
    // Item -> (representation, context): the first representation listing it.
    let mut items: BTreeMap<u64, (u64, Option<u64>)> = BTreeMap::new();
    for (id, e) in ex.instances() {
        if !e.name().ends_with("REPRESENTATION") || e.is_complex() {
            continue;
        }
        let p = e.params();
        let Some(list) = p.get(1).and_then(Param::as_list) else {
            continue;
        };
        let ctx = p.get(2).and_then(Param::as_ref_id);
        for item in list.iter().filter_map(Param::as_ref_id) {
            if ex.get(item).is_some_and(|e| is_item(e) && !is_scan(e)) {
                items.entry(item).or_insert((id, ctx));
            }
        }
    }
    let mut contexts = Contexts::new(ex, opts);
    let of = not_parts(ex, opts.assume_units);
    items
        .into_iter()
        .map(|(entity, (representation, ctx))| Tessellated {
            entity,
            name: ex
                .get(entity)
                .and_then(|e| e.params().first())
                .and_then(Param::as_str)
                .unwrap_or("")
                .to_owned(),
            representation,
            mesh: contexts
                .length(ctx)
                .map_err(|fault| TessellatedError::Units {
                    representation,
                    fault,
                })
                .and_then(|mm| mesh(ex, entity, mm, doc)),
            of: of.get(&entity).copied(),
        })
        .collect()
}

/// The tessellated items that no shape of a part lists, with whose they are: a layer's before
/// construction geometry's, where both list one.
pub(crate) fn not_parts(ex: &Exchange, assume: Option<Units>) -> BTreeMap<u64, NotPart> {
    let layers = layer_representations(ex, assume);
    // perf: a file with construction geometry has its products read once more here.
    let sketches: BTreeSet<u64> = if ex.instances().any(|(_, e)| product::is_construction(e)) {
        let ps = product::read_assuming(ex, assume).ok();
        let sketches = ps.iter().flat_map(|ps| {
            let of = ps.construction.iter();
            of.filter_map(|&r| ps.representations.get(r))
        });
        sketches.map(|r| r.entity).collect()
    } else {
        BTreeSet::new()
    };
    let mut of = BTreeMap::new();
    if layers.is_empty() && sketches.is_empty() {
        return of;
    }
    let mut of_others = BTreeSet::new();
    for (id, e) in ex.instances() {
        let list = representation_params(e).and_then(|p| p.get(1)?.as_list());
        let items = list.unwrap_or_default().iter().filter_map(Param::as_ref_id);
        let items = items.filter(|i| ex.get(*i).is_some_and(is_item));
        if layers.contains(&id) {
            of.extend(items.map(|i| (i, NotPart::Layer)));
        } else if sketches.contains(&id) || product::is_construction(e) {
            for i in items {
                of.entry(i).or_insert(NotPart::Construction);
            }
        } else {
            of_others.extend(items);
        }
    }
    of.retain(|i, _| !of_others.contains(i));
    of
}

/// The mesh of the `TRIANGULATED_SURFACE_SET` `id`, its coordinates scaled by `len`
/// (millimetres per file unit) and welded exactly. The limits of a read
/// ([`MAX_VERTICES`], [`MAX_TRIANGLES`]) are for it alone. Unlike [`TessellatedMesh::weld`] it
/// refuses a triangle with two corners at one point.
///
/// # Errors
///
/// [`TessellatedError`] as its variants say.
pub fn mesh(ex: &Exchange, id: u64, len: f64, doc: &Document) -> Result<TriMesh, TessellatedError> {
    let e = ex.get(id).ok_or(TessellatedError::Malformed {
        entity: id,
        what: Malformed::List,
    })?;
    if e.is_complex() || e.name() != "TRIANGULATED_SURFACE_SET" {
        return Err(unsupported(id, e));
    }
    let read = Reader::new(ex).soup(id, len)?;
    let soup: Vec<_> = read.corners().collect();
    weld(&soup, Weld::Exact, doc).map_err(|cause| TessellatedError::Mesh { entity: id, cause })
}

/// The entity type of `e`, for a refusal: cut at 64 characters, longer than any name of the
/// schemas, as the file could write one of any length and list it often.
fn kind_name(e: &Instance) -> String {
    e.name().chars().take(64).collect()
}

/// Item `id`, `e`, is of a type that is not read.
fn unsupported(id: u64, e: &Instance) -> TessellatedError {
    TessellatedError::Unsupported {
        entity: id,
        kind: kind_name(e),
    }
}

/// The contexts of a file, each read once: a file can list any number of meshes in one context
/// of any number of units.
pub(crate) struct Contexts<'a> {
    ex: &'a Exchange,
    assume: Option<Units>,
    known: BTreeMap<Option<u64>, Context>,
}

impl<'a> Contexts<'a> {
    /// The units taken where a context names none.
    pub const fn assume(&self) -> Option<Units> {
        self.assume
    }

    pub fn new(ex: &'a Exchange, opts: &ReadOptions) -> Self {
        Self {
            ex,
            assume: opts.assume_units,
            known: BTreeMap::new(),
        }
    }

    /// What context `id` says; nothing where there is none.
    pub fn get(&mut self, id: Option<u64>) -> &Context {
        let ex = self.ex;
        self.known
            .entry(id)
            .or_insert_with(|| id.map_or_else(Context::default, |id| context(ex, id)))
    }

    /// Millimetres per length unit of context `id`: its own, else the one assumed. Only the
    /// length unit is needed (a mesh has no angles).
    pub fn length(&mut self, id: Option<u64>) -> Result<f64, UnitsFault> {
        let fault = MissingUnits {
            length: true,
            angle: false,
        };
        let assumed = self.assume.map(|u| u.len);
        match self.get(id).length {
            Unit::Conflicting => Err(UnitsFault::Conflicting(fault)),
            Unit::Named(f) => Ok(f),
            Unit::Missing => assumed.ok_or(UnitsFault::Missing(fault)),
        }
    }

    /// The units context `id` is read in, where its length unit is the one assumed; the angle
    /// unit is its own where it names one.
    pub fn assumed(&mut self, id: Option<u64>) -> Option<Units> {
        let assume = self.assume?;
        let context = self.get(id);
        (context.length == Unit::Missing).then(|| Units {
            ang: context.angle.named().unwrap_or(assume.ang),
            ..assume
        })
    }
}

/// A count in `1..=limit`.
fn count(p: Option<&Param>, limit: usize) -> Option<usize> {
    let n = usize::try_from(p?.as_i64()?).ok()?;
    (1..=limit).contains(&n).then_some(n)
}

/// A 1-based index below `len`, 0-based.
fn index(p: &Param, len: usize) -> Option<usize> {
    let i = usize::try_from(p.as_i64()?).ok()?.checked_sub(1)?;
    (i < len).then_some(i)
}

impl scx_brep::Located for TessellatedError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Mesh { cause, .. } => cause.loci(),
            Self::Unsupported { .. }
            | Self::Malformed { .. }
            | Self::TooMany { .. }
            | Self::Units { .. }
            | Self::Approximation { .. }
            | Self::Cancelled { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn a_context_is_read_once_however_many_meshes_are_in_it() {
        let file = |prefix: &str| {
            let text = format!(
                "ISO-10303-21;\nHEADER;FILE_SCHEMA(('AP242'));ENDSEC;\nDATA;\n\
                 #1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT({prefix},.METRE.));\n\
                 #2=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1))\
                 REPRESENTATION_CONTEXT('',''));\nENDSEC;\nEND-ISO-10303-21;\n"
            );
            scx_p21::parse(&text).unwrap().exchange
        };
        let (milli, centi) = (file(".MILLI."), file(".CENTI."));
        let mut contexts = Contexts::new(&milli, &ReadOptions::default());
        assert_eq!(contexts.length(Some(2)), Ok(1.0));
        // A second look would find the other unit.
        contexts.ex = &centi;
        assert_eq!(contexts.length(Some(2)), Ok(1.0));
    }
}
