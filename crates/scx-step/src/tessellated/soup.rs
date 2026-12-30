// Written for solidcorex. Apache-2.0.
//! [`TessellatedMesh`]: the triangles of a tessellated item as the file gives them, each with
//! its face, and its polylines and points.

use core::ops::Range;
use std::sync::Arc;

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal, TriMesh, Weld, weld};
use scx_num::vector3d::{Point3, Vec3};

use crate::presentation::Style;
use crate::turned::Digits;

/// The triangles of a tessellated item in millimetres, each with its face, and its polylines
/// and points. An item can have only some of these: a curve set has no triangles.
///
/// It is not a body and need not be watertight: the points and triangles are the file's, a
/// triangle with two corners at one point (as an exporter writes between two strips it runs
/// together) included. [`TessellatedMesh::closed`] says whether they bound a volume, and
/// [`TessellatedMesh::weld`] gives the manifold mesh where they make one.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TessellatedMesh {
    /// The points the triangles, polylines and point sets use. Items that share a coordinates
    /// list, at one placement, share its points.
    pub positions: Vec<Point3>,
    /// The triangles, face by face, each its corners' places in
    /// [`TessellatedMesh::positions`], counter-clockwise about its normal.
    pub triangles: Vec<[u32; 3]>,
    /// Each triangle's unit corner normals: the file's, or the triangle's own where the file
    /// gives none ([`TessellatedFace::given`]) or one with no direction (zero for a triangle
    /// with no area).
    pub normals: Vec<[Vec3; 3]>,
    /// Each triangle's face, its place in [`TessellatedMesh::faces`].
    pub face_of: Vec<u32>,
    /// The faces, in the order the item lists them. A surface set is one face, itself; one that
    /// a set of the file places twice is two.
    pub faces: Vec<TessellatedFace>,
    /// Whether the triangles weld into a closed manifold ([`TessellatedMesh::weld`], then
    /// [`TriMesh::check_closed`]): `Err` says why not, its vertices and triangles those of
    /// the weld. Points are one only where they are exactly equal, so faces that miss each
    /// other by any distance leave the mesh open. With no triangles it is
    /// [`MeshRefusal::Empty`].
    pub closed: Result<(), MeshError>,
    /// The polylines of curve sets, wires and the edges selected on import.
    pub curves: Vec<TessellatedCurve>,
    /// Links of ordinary edges passed over on a shell or solid, in traversal order.
    pub(crate) skipped_edges: Vec<(u64, u64)>,
    /// The points of point sets, of a wire's vertices and of point clouds.
    pub points: Vec<TessellatedPoints>,
    /// How far a position may be from what the file states, mm ([`read_error`]), and how much of
    /// that is not the same for all of one item.
    pub(crate) off: [f64; 2],
    /// How far the placements of its items may turn a side, as a part of its length, and whether
    /// they may by more. That is no part of its size here, and is where a map stretches it.
    pub(crate) turned: (f64, bool),
    /// How far the digits these placements are written with leave open where the item is.
    pub(crate) digits: Digits,
}

/// How far a number may be from the file's where it is `size` mm: by its digits, by the size of its
/// unit and their product, and as a coordinate by one placement. Each takes a few roundings; the
/// one below the smallest number with all its digits goes by no size.
pub(crate) fn read_error(size: f64) -> f64 {
    if size > 0.0 {
        32.0 * f64::EPSILON * size + f64::from_bits(8)
    } else {
        0.0
    }
}

/// A face of a [`TessellatedMesh`].
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TessellatedFace {
    /// The tessellated face (or surface set).
    pub entity: u64,
    /// Its name.
    pub name: Arc<str>,
    /// The solid, shell or set that lists it (entity id); itself where the face is the item.
    pub within: u64,
    /// The exact face or surface it stands for (its `geometric_link`: an `ADVANCED_FACE`, a
    /// `PLANE`, ...), where the file gives one.
    pub link: Option<u64>,
    /// Its look, or that of the exact face it stands for, or of the solid, shell or set within
    /// the item that lists it. The item's own is
    /// [`ImportedMesh::style`](crate::ImportedMesh::style).
    pub style: Option<Arc<Style>>,
    /// What normals the file gives it.
    pub given: GivenNormals,
    /// Its triangles, in [`TessellatedMesh::triangles`].
    pub triangles: Range<usize>,
}

/// What normals a file gives a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GivenNormals {
    /// None.
    None,
    /// One for the whole face, which is planar.
    One,
    /// One for each of its points.
    Each,
}

/// A polyline of a [`TessellatedMesh`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct TessellatedCurve {
    /// The `TESSELLATED_CURVE_SET` that has it, among others, or the tessellated edge it is.
    pub entity: u64,
    /// The wire or set that lists that (entity id); itself where it is the item.
    pub within: u64,
    /// The exact edge or curve it stands for, where the file gives one.
    pub link: Option<u64>,
    /// Its corners in order, two or more, their places in [`TessellatedMesh::positions`]. It
    /// is closed where the last is the first.
    pub points: Vec<u32>,
}

/// Points of a [`TessellatedMesh`] that stand alone, and what a point cloud gives each: a normal,
/// a colour, an intensity, several of these or none.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct TessellatedPoints {
    /// The `TESSELLATED_POINT_SET`, `TESSELLATED_VERTEX` or `POINT_CLOUD_DATASET`.
    pub entity: u64,
    /// The wire, set, `POINT_CLOUD_SUPERDATASET` or `SCAN_3D_MODEL` that lists it (entity id);
    /// itself where it is the item.
    pub within: u64,
    /// The exact vertex a tessellated one stands for, where the file gives one.
    pub link: Option<u64>,
    /// Their places in [`TessellatedMesh::positions`].
    pub points: Vec<u32>,
    /// The unit normal of each point, in the order of [`TessellatedPoints::points`]; empty where
    /// the file gives none. It is zero where the file's has no direction.
    pub normals: Vec<Vec3>,
    /// The red, green and blue of each point, 0 to 255, in the same order; empty where the file
    /// gives none. One colour of all its points is in
    /// [`ImportedMesh::style`](crate::ImportedMesh::style).
    pub colours: Vec<[u8; 3]>,
    /// The intensity of each point, as the file has it, in the same order; empty where the file
    /// gives none. The schema says no scale.
    pub intensities: Vec<f64>,
}

impl TessellatedMesh {
    /// Nothing yet, with room for `triangles`.
    pub(super) fn with_capacity(triangles: usize) -> Self {
        Self {
            positions: Vec::new(),
            triangles: Vec::with_capacity(triangles),
            normals: Vec::with_capacity(triangles),
            face_of: Vec::with_capacity(triangles),
            faces: Vec::new(),
            closed: Err(MeshError::Refused(MeshRefusal::Empty)),
            curves: Vec::new(),
            skipped_edges: Vec::new(),
            points: Vec::new(),
            off: [0.0; 2],
            turned: (0.0, false),
            digits: Digits::NONE,
        }
    }

    /// The corners of each triangle, in order.
    pub(super) fn corners(&self) -> impl Iterator<Item = [Point3; 3]> {
        self.triangles.iter().filter_map(|t| {
            let [a, b, c] = t.map(|i| self.positions.get(i as usize).copied());
            Some([a?, b?, c?])
        })
    }

    /// The manifold mesh of the triangles, corners at exactly one point joined, and triangles
    /// with two such corners and those [`weld`] takes out left out.
    ///
    /// # Errors
    ///
    /// [`MeshRefusal::Empty`] where that leaves no triangle; else as [`weld`].
    pub fn weld(&self, doc: &Document) -> Result<TriMesh, MeshError> {
        welded(&self.positions, &self.triangles, *doc)
    }

    /// This mesh with [`TessellatedMesh::closed`] found.
    pub(super) fn found_closed(mut self, doc: Document) -> Self {
        self.closed = found_closed(&self.positions, &self.triangles, doc);
        self
    }
}

/// `triangles` on `positions` as [`TessellatedMesh::weld`] joins them.
pub(crate) fn welded<'a>(
    positions: &[Point3],
    triangles: impl IntoIterator<Item = &'a [u32; 3]>,
    doc: Document,
) -> Result<TriMesh, MeshError> {
    let soup: Vec<[Point3; 3]> = triangles
        .into_iter()
        .filter_map(|t| {
            let [a, b, c] = t.map(|i| positions.get(i as usize).copied());
            Some([a?, b?, c?])
        })
        .filter(|[a, b, c]| a != b && b != c && c != a)
        .collect();
    let mesh = weld(&soup, Weld::Exact, &doc)?;
    // The weld takes out two triangles back to back, which may be all there are.
    if mesh.triangles().is_empty() {
        return Err(MeshError::Refused(MeshRefusal::Empty));
    }
    Ok(mesh)
}

/// Whether `triangles` on `positions` weld into a closed mesh ([`TessellatedMesh::closed`]).
fn found_closed<'a>(
    positions: &[Point3],
    triangles: impl IntoIterator<Item = &'a [u32; 3]>,
    doc: Document,
) -> Result<(), MeshError> {
    welded(positions, triangles, doc).and_then(|m| m.check_closed())
}
