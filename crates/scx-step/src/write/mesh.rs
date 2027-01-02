// Written for solidcorex. Apache-2.0.
//! A part's meshes as tessellated geometry (ISO 10303-42; CAx-IF Recommended Practices for 3D
//! Tessellated Geometry 1.1).
//!
//! Linear edges use the same coordinates list. Edges alone make a `TESSELLATED_WIRE`.
//! A mixed geometric set stays a set, so that its edges read without a boundary option.
//! Otherwise a mesh is one `TESSELLATED_SOLID`, where its triangles bound a solid ([`bounds_solid`]), else a
//! `TESSELLATED_SHELL`, of one `TRIANGULATED_FACE` for each of its faces, all on one `COORDINATES_LIST` (section 6 of
//! the practice: a solid's faces then share their points). It is in a
//! `TESSELLATED_SHAPE_REPRESENTATION` related to the part's shape as the exact bodies'
//! representations are. That lists tessellated items and nothing else, which AP242 edition 1
//! demands (section 4.1).
//!
//! A mesh of a [`Body`](super::Body) names what the body is written as (section 5.4.5): its solid
//! the body's, its shell the body's, and each face the `ADVANCED_FACE` it was given for. A
//! reader finds the exact surfaces and colours there. A mesh that is not tied to what has the
//! body's colour is written with it.

use core::fmt;
use std::collections::{BTreeMap, HashMap};

use scx_base::hash::FixedState;
use scx_brep::op::Cx;
use scx_brep::{EdgeId, Entity, FaceId};
use scx_mesh::mesh_mass;
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::scan::{BLOCK, go_on};
use super::style::{Colour, style};
use super::{Body, OnUnwritable, Part, WriteError, r, refs, s};
use crate::presentation::Style;
use crate::tessellated::{
    Counted, GivenNormals, ImportedMesh, MAX_COORDINATE, MAX_CORNERS, MAX_ITEMS, MAX_TRIANGLES,
    MAX_VERTICES, welded,
};

mod links;
pub use links::{MeshLinkIssue, MeshLinkProblem, MeshLinks, UnresolvedMeshLink};

/// A mesh for a part, written as tessellated geometry ([`WriteOptions::meshes`]).
///
/// It stands alone, or beside the exact body it is a mesh of ([`Mesh::body`]).
///
/// [`WriteOptions::meshes`]: super::WriteOptions::meshes
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Mesh {
    /// The name of its solid or shell.
    pub name: String,
    /// The index of the part it is a shape of in the list of parts.
    pub part: usize,
    /// The index of the body it is a mesh of in the part's bodies, if it is of one.
    /// For [imported meshes](Self::of_import_with_links) this can name just the
    /// owner of the faces or edges, without a link on the solid or shell itself.
    pub body: Option<usize>,
    outer: OuterLink,
    /// The points, in millimetres in the part's frame.
    pub positions: Vec<Point3>,
    /// The faces, each with a triangle or more.
    pub faces: Vec<MeshFace>,
    /// Linear tessellated edges, in file order. A wire has edges alone.
    pub edges: Vec<MeshEdge>,
    unresolved: Vec<MeshLinkIssue>,
    /// Its colour, if it has one. One beside its body has the body's without it.
    pub colour: Option<Colour>,
    /// The presentation layer it is on, blank for none ([`Body::layer`](super::Body::layer)).
    pub layer: String,
}

/// The link of a mesh's solid or shell to the body, beside those of its faces.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum OuterLink {
    /// Written where the body has one item it can name.
    #[default]
    WhereItFits,
    /// As that, and it carries one a file had: listed where it is not written.
    Carried,
    /// Not written: only the faces are tied to the body.
    FacesOnly,
    /// Faces and linear edges in a geometric set, without a solid or shell link.
    Set,
}

/// A face of a [`Mesh`].
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct MeshFace {
    /// Its name.
    pub name: String,
    /// Its triangles, their corners' places in [`Mesh::positions`], each counter-clockwise from
    /// outside.
    pub triangles: Vec<[u32; 3]>,
    /// The normal at each corner of each triangle, or empty for none in the file. One that has
    /// no direction is written as that of its triangle.
    pub normals: Vec<[Vec3; 3]>,
    /// The face of the body it is a mesh of, if the mesh is of a body.
    pub face: Option<FaceId>,
    /// The owner of a PLANE link, distinct from a link to the face itself.
    pub plane: Option<FaceId>,
    /// Its colour, if it has one of its own.
    pub colour: Option<Colour>,
}

/// One linear tessellated edge. Its points address [`Mesh::positions`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct MeshEdge {
    /// The indices of at least two points in order, from zero.
    pub points: Vec<u32>,
    /// The exact edge of the body for a topological link.
    pub edge: Option<EdgeId>,
    /// The owner of a LINE link, distinct from a link to the edge itself.
    pub line: Option<EdgeId>,
}

impl MeshEdge {
    /// An unlinked polyline on the mesh's points, indexed from zero.
    #[must_use]
    pub fn new(points: Vec<u32>) -> Self {
        Self {
            points,
            edge: None,
            line: None,
        }
    }
}

impl MeshFace {
    /// The face of `triangles`, with nothing else said of it.
    #[must_use]
    pub fn new(triangles: Vec<[u32; 3]>) -> Self {
        Self {
            triangles,
            ..Self::default()
        }
    }
}

impl Mesh {
    /// The mesh of `faces` on `positions`, named `name`, for the first part.
    #[must_use]
    pub fn new(name: impl Into<String>, positions: Vec<Point3>, faces: Vec<MeshFace>) -> Self {
        Self {
            name: name.into(),
            positions,
            faces,
            ..Self::default()
        }
    }

    /// The mesh of body `body` of part `part`, as a tessellation of the body gives it: each
    /// triangle with its face and the normals at its corners. The triangles of one face are
    /// together in the file, the faces in the order first met.
    #[must_use]
    pub fn of_body(
        name: impl Into<String>,
        part: usize,
        body: usize,
        positions: Vec<Point3>,
        triangles: impl IntoIterator<Item = (FaceId, [u32; 3], [Vec3; 3])>,
    ) -> Self {
        let mut faces: Vec<MeshFace> = Vec::new();
        let mut at: BTreeMap<FaceId, usize> = BTreeMap::new();
        for (face, corners, normals) in triangles {
            let k = *at.entry(face).or_insert_with(|| {
                faces.push(MeshFace {
                    face: Some(face),
                    ..MeshFace::default()
                });
                faces.len() - 1
            });
            if let Some(f) = faces.get_mut(k) {
                f.triangles.push(corners);
                f.normals.push(normals);
            }
        }
        let mut mesh = Self::new(name, positions, faces);
        (mesh.part, mesh.body) = (part, Some(body));
        mesh
    }

    /// A mesh a file gave, for part `part`, with its names, colours, normals and first layer;
    /// `None` where it did not read or has no triangles. Its polylines and points are not
    /// written, nor the exact entities it stood for in that file, nor that it was invisible
    /// there ([`ImportedMesh::invisible`]) or on more layers.
    #[must_use]
    pub fn of_import(imported: &ImportedMesh, part: usize) -> Option<Self> {
        Self::from_items(imported, part, false)
    }

    fn from_items(imported: &ImportedMesh, part: usize, edges: bool) -> Option<Self> {
        let from = imported.mesh.as_ref().ok()?;
        if from.triangles.is_empty() && !edges {
            return None;
        }
        let colour = |style: &Style| {
            let name = style.name.clone().unwrap_or_default();
            Colour::new(style.colour, style.opacity.unwrap_or(1.0), name).ok()
        };
        let faces = from.faces.iter().map(|f| {
            let given = f.given != GivenNormals::None;
            let normals = from.normals.get(f.triangles.clone()).filter(|_| given);
            MeshFace {
                name: f.name.to_string(),
                triangles: from
                    .triangles
                    .get(f.triangles.clone())
                    .unwrap_or_default()
                    .to_vec(),
                normals: normals.unwrap_or_default().to_vec(),
                face: None,
                plane: None,
                colour: f.style.as_deref().and_then(colour),
            }
        });
        Some(Self {
            name: imported.name.clone(),
            part,
            body: None,
            outer: OuterLink::default(),
            positions: from.positions.clone(),
            faces: faces.collect(),
            edges: Vec::new(),
            unresolved: Vec::new(),
            colour: imported.style.as_deref().and_then(colour),
            layer: imported.layers.first().map_or("", |l| l).to_owned(),
        })
    }
}

/// Why a [`Mesh`] is not written.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshCause {
    /// Its part is not one of the parts.
    NotAPart,
    /// Its body is not one of the part's.
    NotItsBody,
    /// A face of it is given for a face its body does not have or does not write, or for one
    /// where it is of no body.
    NotItsFace {
        /// The face named.
        at: Entity,
    },
    /// An edge does not belong to the named body or was not emitted.
    NotItsEdge {
        /// The edge named.
        at: Entity,
    },
    /// One edge has been written separately for several sectors of material.
    AmbiguousEdge {
        /// The edge with several output entities.
        at: Entity,
    },
    /// An item was given both a topological and a geometric target.
    TwoTargets,
    /// A plane or line was promised, but the written geometry has another kind.
    WrongGeometry {
        /// The owner of that geometry.
        at: Entity,
    },
    /// A relationship was left unresolved in the checked conversion.
    Unresolved(MeshLinkIssue),
    /// It has neither faces nor edges, a face has no triangle or an edge too few points.
    Empty,
    /// A triangle or edge names a point it does not have.
    Index,
    /// A point's coordinate is not a finite number.
    Coordinate,
    /// A point's coordinate is 1e9 mm or more in size: no reader of this crate takes it.
    TooFar,
    /// A face has normals, but not three for each triangle.
    NormalCount,
    /// The meshes of the file have more points, triangles, items or corners together than a file may
    /// have to be read back ([`MAX_VERTICES`], [`MAX_TRIANGLES`], [`MAX_ITEMS`], [`MAX_CORNERS`]), or a face more
    /// points with a normal each than that: a point counts for each normal the face has there.
    TooMany(Counted),
    /// The link of an imported solid, carried by [`Mesh::of_import_with_links`], names nothing in
    /// this file: the triangles bound no solid, or the body is not written as the one item its
    /// [`Layout`](super::Layout) said.
    OuterLink,
}

impl MeshCause {
    /// The class of the cause (01 §5).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::TooMany(_) => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// Whether it is a limit of the file that a sound mesh met, not a fault in the mesh.
    const fn is_limit(&self) -> bool {
        matches!(self, Self::TooFar | Self::TooMany(_))
    }

    /// The stable name of the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotAPart => "step_write_mesh_not_a_part",
            Self::NotItsBody => "step_write_mesh_not_its_body",
            Self::NotItsFace { .. } => "step_write_mesh_not_its_face",
            Self::NotItsEdge { .. } => "step_write_mesh_not_its_edge",
            Self::AmbiguousEdge { .. } => "step_write_mesh_ambiguous_edge",
            Self::TwoTargets => "step_write_mesh_two_targets",
            Self::WrongGeometry { .. } => "step_write_mesh_wrong_geometry",
            Self::Unresolved(_) => "step_write_mesh_unresolved",
            Self::Empty => "step_write_mesh_empty",
            Self::Index => "step_write_mesh_index",
            Self::Coordinate => "step_write_mesh_coordinate",
            Self::TooFar => "step_write_mesh_too_far",
            Self::NormalCount => "step_write_mesh_normal_count",
            Self::TooMany(_) => "step_write_mesh_too_many",
            Self::OuterLink => "step_write_mesh_outer_link",
        }
    }
}

impl fmt::Display for MeshCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotAPart => "its part is not one of the parts",
            Self::NotItsBody => "its body is not one of the part's",
            Self::NotItsFace { .. } => "it names a face its body does not have",
            Self::NotItsEdge { .. } => "it names an edge its body does not write",
            Self::AmbiguousEdge { .. } => "the body writes the named edge more than once",
            Self::TwoTargets => "one item names both topology and geometry",
            Self::WrongGeometry { .. } => "the output geometry is not the promised plane or line",
            Self::Unresolved(_) => "an exact mesh link could not be carried over",
            Self::Empty => "it has no items, a face has no triangle or an edge has too few points",
            Self::Index => "a triangle or edge names a point it does not have",
            Self::Coordinate => "a coordinate is not a finite number",
            Self::TooFar => "a coordinate is 1e9 mm or more in size",
            Self::NormalCount => "a face has normals for other than its triangles",
            Self::TooMany(_) => "the meshes of the file are too large together",
            Self::OuterLink => "the link of its solid or shell cannot be kept",
        })
    }
}

impl std::error::Error for MeshCause {}

impl scx_brep::Located for MeshCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotItsFace { at }
            | Self::NotItsEdge { at }
            | Self::AmbiguousEdge { at }
            | Self::WrongGeometry { at } => {
                vec![scx_brep::Locus::Entity(*at)]
            }
            _ => Vec::new(),
        }
    }
}

/// Which meshes are written ([`check`]).
#[derive(Default)]
pub(super) struct Checked {
    /// Those written, by index, in order.
    pub kept: Vec<usize>,
    /// Those left out, with their causes, in order.
    pub left: Vec<(usize, MeshCause)>,
    /// Exact edges needed by the kept meshes, by part and body.
    edges: BTreeMap<(usize, usize), Vec<EdgeId>>,
}

impl Checked {
    /// A mesh may be the only reference keeping a sphere's seam in the file. A link takes one
    /// entity, or the line of it, so the cuts of a face leave the edge whole.
    pub(super) fn name_edges(
        &self,
        part: usize,
        body: usize,
        named: &mut super::topology::Named,
        stopped: &dyn Fn() -> bool,
    ) -> Result<(), WriteError> {
        let targets = self.edges.get(&(part, body)).into_iter().flatten();
        each(targets, stopped, |&edge| {
            named.edges.insert(edge);
            named.single_edges.insert(edge);
            Ok(())
        })
    }
}

/// Which of `meshes` are written: those for a part of `reach` that are sound and within the
/// limits, looked at in order and before anything is written. One left out takes nothing of the
/// limits.
///
/// A mesh of a body that meets a limit ([`MeshCause::is_limit`]) is left out, or refuses the file
/// as `unwritable` says: the body still has the shape. One of no body can be all the shape its
/// part has, so it refuses the file, and so does a fault in any mesh, one for no part included.
///
/// One [`Walk`] goes through all the meshes, so that a stop is heard however their points,
/// strips and corners are shared out.
pub(super) fn check(
    meshes: &[Mesh],
    parts: &[Part<'_>],
    reach: &[bool],
    unwritable: OnUnwritable,
    stopped: &dyn Fn() -> bool,
) -> Result<Checked, WriteError> {
    let mut out = Checked::default();
    let mut walk = Walk::new(stopped);
    let mut taken = [0_usize; 4];
    for (k, m) in meshes.iter().enumerate() {
        walk.step()?;
        let looked = match parts.get(m.part) {
            None => Err(Halt::Cause(MeshCause::NotAPart)),
            Some(_) if reach.get(m.part) != Some(&true) => continue,
            Some(part) => sound(m, part, &mut walk).and_then(|()| within(m, taken, &mut walk)),
        };
        match looked {
            Ok(with) => {
                if unwritable == OnUnwritable::Refuse
                    && let Some(&issue) = m.unresolved.first()
                {
                    return Err(WriteError::Mesh {
                        mesh: k,
                        cause: MeshCause::Unresolved(issue),
                    });
                }
                taken = with;
                out.kept.push(k);
                if let Some(body) = m.body {
                    for e in &m.edges {
                        walk.step()?;
                        if let Some(target) = e.edge.or(e.line) {
                            out.edges.entry((m.part, body)).or_default().push(target);
                        }
                    }
                }
            }
            Err(Halt::Stopped(e)) => return Err(e),
            Err(Halt::Cause(cause))
                if cause.is_limit() && m.body.is_some() && unwritable == OnUnwritable::LeaveOut =>
            {
                out.left.push((k, cause));
            }
            Err(Halt::Cause(cause)) => return Err(WriteError::Mesh { mesh: k, cause }),
        }
    }
    Ok(out)
}

/// Why the look at a mesh ended early.
enum Halt {
    /// What is wrong with the mesh.
    Cause(MeshCause),
    /// The caller asked to stop.
    Stopped(WriteError),
}

impl From<MeshCause> for Halt {
    fn from(cause: MeshCause) -> Self {
        Self::Cause(cause)
    }
}

impl From<WriteError> for Halt {
    fn from(e: WriteError) -> Self {
        Self::Stopped(e)
    }
}

/// A walk over lists in lists that looks at the caller's stop before each [`BLOCK`] of steps,
/// whether they are the corners of one strip or many strips of two.
struct Walk<'a> {
    stopped: &'a dyn Fn() -> bool,
    steps: usize,
}

impl<'a> Walk<'a> {
    fn new(stopped: &'a dyn Fn() -> bool) -> Self {
        Self { stopped, steps: 0 }
    }

    fn step(&mut self) -> Result<(), WriteError> {
        if self.steps.is_multiple_of(BLOCK) {
            go_on(self.stopped)?;
        }
        self.steps = self.steps.wrapping_add(1);
        Ok(())
    }

    /// Whether all of `list` are `good`: up to the first that is not, a step for each.
    fn all<T>(
        &mut self,
        list: impl IntoIterator<Item = T>,
        good: impl Fn(T) -> bool,
    ) -> Result<bool, WriteError> {
        for x in list {
            self.step()?;
            if !good(x) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Refuses `m`, a mesh for `part`, where something in it is wrong.
fn sound(m: &Mesh, part: &Part<'_>, walk: &mut Walk<'_>) -> Result<(), Halt> {
    if m.body.is_some_and(|b| b >= part.bodies.len()) {
        return Err(MeshCause::NotItsBody.into());
    }
    if (m.faces.is_empty() && m.edges.is_empty())
        || !walk.all(&m.faces, |f| !f.triangles.is_empty())?
        || !walk.all(&m.edges, |e| e.points.len() >= 2)?
    {
        return Err(MeshCause::Empty.into());
    }
    if !walk.all(&m.positions, |p| p.is_finite())? {
        return Err(MeshCause::Coordinate.into());
    }
    let body = m.body.and_then(|b| part.bodies.get(b));
    let has = |&i: &u32| (i as usize) < m.positions.len();
    for e in &m.edges {
        walk.step()?;
        if e.edge.is_some() && e.line.is_some() {
            return Err(MeshCause::TwoTargets.into());
        }
        if let Some(id) = e.edge.or(e.line)
            && body.is_none_or(|b| b.body.edge(id).is_none())
        {
            let at = Entity::Edge(id);
            return Err(MeshCause::NotItsEdge { at }.into());
        }
        if !walk.all(&e.points, has)? {
            return Err(MeshCause::Index.into());
        }
    }
    for f in &m.faces {
        walk.step()?;
        if f.face.is_some() && f.plane.is_some() {
            return Err(MeshCause::TwoTargets.into());
        }
        // Looked at here, so that no limit hides it. Whether the face is written shows in [`one`].
        if let Some(id) = f.face.or(f.plane)
            && body.is_none_or(|b| b.body.face(id).is_none())
        {
            let at = Entity::Face(id);
            return Err(MeshCause::NotItsFace { at }.into());
        }
        if !walk.all(f.triangles.iter().flatten(), has)? {
            return Err(MeshCause::Index.into());
        }
        if !f.normals.is_empty() && f.normals.len() != f.triangles.len() {
            return Err(MeshCause::NormalCount.into());
        }
    }
    Ok(())
}

/// The points, triangles and faces of the file with `m`, sound, beside the `taken` ones.
fn within(m: &Mesh, taken: [usize; 4], walk: &mut Walk<'_>) -> Result<[usize; 4], Halt> {
    let near = |p: &Point3| p.to_array().iter().all(|c| c.abs() < MAX_COORDINATE);
    if !walk.all(&m.positions, near)? {
        return Err(MeshCause::TooFar.into());
    }
    let (mut triangles, mut corners) = (0, 0);
    for f in &m.faces {
        walk.step()?;
        triangles += f.triangles.len();
    }
    for e in &m.edges {
        walk.step()?;
        corners += e.points.len();
    }
    let mut with = taken;
    for ((count, more), (what, limit)) in with
        .iter_mut()
        .zip([
            m.positions.len(),
            triangles,
            m.faces.len() + m.edges.len(),
            corners,
        ])
        .zip([
            (Counted::Points, MAX_VERTICES),
            (Counted::Triangles, MAX_TRIANGLES),
            (Counted::Items, MAX_ITEMS),
            (Counted::Corners, MAX_CORNERS),
        ])
    {
        *count = count.saturating_add(more);
        if *count > limit {
            return Err(MeshCause::TooMany(what).into());
        }
    }
    // perf: only a face with that many corners is numbered here too, and again as it is written.
    let many = |f: &&MeshFace| f.triangles.len() > MAX_VERTICES / 3;
    if m.faces
        .iter()
        .filter(many)
        .any(|f| Couples::of(m, f).points.len() > MAX_VERTICES)
    {
        return Err(MeshCause::TooMany(Counted::Points).into());
    }
    Ok(with)
}

/// The part whose meshes are written, and what of it is in the file.
pub(super) struct Anchors<'a> {
    pub part: usize,
    pub name: &'a str,
    /// Its `SHAPE_REPRESENTATION`.
    pub shape: u64,
    pub ctx: u64,
    pub bodies: &'a [Body<'a>],
    /// The solids and surface models of each of its bodies.
    pub items: &'a [Vec<u64>],
    /// The `ADVANCED_FACE`s of each.
    pub faces: &'a [Vec<(FaceId, u64)>],
    /// The `EDGE_CURVE`s of each.
    pub edges: &'a [Vec<(EdgeId, u64)>],
    /// [`Stop::is_set`](scx_num::budget::Stop::is_set), asked before each block of a long list.
    pub stopped: &'a dyn Fn() -> bool,
    /// The surface of each face written in pieces, by its first piece: a mesh of the face has one
    /// link, and the pieces have that in common.
    pub surfaces: &'a BTreeMap<u64, u64>,
}

/// What the meshes of a part wrote.
#[derive(Default)]
pub(super) struct Out<'a> {
    /// The tessellated item of each, by its index among the meshes.
    pub items: Vec<(usize, u64)>,
    /// The representation that lists them, if there is one.
    pub rep: Option<u64>,
    /// The `STYLED_ITEM`s.
    pub styled: Vec<u64>,
    /// The layer of each that is on one.
    pub layers: Vec<(&'a str, u64)>,
    /// Those that carried an outer link the file does not have, by index.
    pub unlinked: Vec<usize>,
}

/// Writes those of `meshes` that are of the part of `anchors`; `kept` names those that are
/// written at all ([`Checked::kept`]).
pub(super) fn write<'a>(
    w: &mut Writer,
    meshes: &'a [Mesh],
    kept: &[usize],
    anchors: &Anchors<'_>,
    cx: &Cx<'_>,
) -> Result<Out<'a>, WriteError> {
    let mut out = Out::default();
    let mut bodies = BTreeMap::<usize, OfBody>::new();
    for (k, m) in kept.iter().filter_map(|&k| Some((k, meshes.get(k)?))) {
        if m.part != anchors.part {
            continue;
        }
        // A mesh of no body has no links and no items: nothing of `none` is asked for.
        let mut none = OfBody::default();
        let of = match m.body {
            Some(b) => bodies.entry(b).or_insert_with(|| OfBody::new(b)),
            None => &mut none,
        };
        let item = one(w, k, m, anchors, of, &mut out, cx)?;
        out.items.push((k, item));
        let layer = m.layer.trim();
        if !layer.is_empty() {
            out.layers.push((layer, item));
        }
    }
    if out.items.is_empty() {
        return Ok(out);
    }
    let items: Vec<u64> = out.items.iter().map(|i| i.1).collect();
    let rep = w.add_distinct(Instance::simple(
        "TESSELLATED_SHAPE_REPRESENTATION",
        vec![s(anchors.name), refs(&items), r(anchors.ctx)],
    ))?;
    w.add_distinct(Instance::simple(
        "SHAPE_REPRESENTATION_RELATIONSHIP",
        vec![s(""), s(""), r(anchors.shape), r(rep)],
    ))?;
    out.rep = Some(rep);
    Ok(out)
}

/// What one body of the part has in the file, for all meshes of it: each list is gone through once,
/// when something is first asked of it.
#[derive(Default)]
struct OfBody {
    /// Its index in the part.
    body: usize,
    faces: Option<BTreeMap<FaceId, u64>>,
    edges: Option<BTreeMap<EdgeId, EdgeTargets>>,
    items: Option<Items>,
}

/// The solids of a body, and the shells of its surface models.
#[derive(Default)]
struct Items {
    solids: Vec<u64>,
    shells: Vec<u64>,
}

impl OfBody {
    fn new(body: usize) -> Self {
        Self {
            body,
            ..Self::default()
        }
    }

    /// The `ADVANCED_FACE` of the face `id`. One of two regions is written for each; the first has
    /// the face's colour.
    fn face(&mut self, id: FaceId, anchors: &Anchors<'_>) -> Result<Option<u64>, WriteError> {
        if self.faces.is_none() {
            let mut faces = BTreeMap::new();
            let written = anchors.faces.get(self.body).into_iter().flatten();
            each(written, anchors.stopped, |&(face, id)| {
                faces.entry(face).or_insert(id);
                Ok(())
            })?;
            self.faces = Some(faces);
        }
        Ok(self.faces.as_ref().and_then(|all| all.get(&id).copied()))
    }

    fn edge(
        &mut self,
        id: EdgeId,
        w: &Writer,
        anchors: &Anchors<'_>,
    ) -> Result<Option<&EdgeTargets>, WriteError> {
        if self.edges.is_none() {
            let curve = |id| w.get(id)?.params().get(3)?.as_ref_id();
            let mut edges = BTreeMap::<EdgeId, EdgeTargets>::new();
            let written = anchors.edges.get(self.body).into_iter().flatten();
            each(written, anchors.stopped, |&(edge, id)| {
                edges
                    .entry(edge)
                    .and_modify(|targets| {
                        targets.unique = None;
                        targets.common_curve_owner = targets
                            .common_curve_owner
                            .filter(|&owner| curve(owner) == curve(id));
                    })
                    .or_insert(EdgeTargets {
                        unique: Some(id),
                        common_curve_owner: Some(id),
                    });
                Ok(())
            })?;
            self.edges = Some(edges);
        }
        Ok(self.edges.as_ref().and_then(|all| all.get(&id)))
    }

    fn items(&mut self, w: &Writer, anchors: &Anchors<'_>) -> Result<&Items, WriteError> {
        if self.items.is_none() {
            let mut found = Items::default();
            let written = anchors.items.get(self.body).into_iter().flatten();
            each(written, anchors.stopped, |&item| {
                match w.get(item) {
                    // One model can list any number of shells.
                    Some(e) if e.name() == "SHELL_BASED_SURFACE_MODEL" => {
                        let of = e.params().get(1).and_then(Param::as_list);
                        each(of.into_iter().flatten(), anchors.stopped, |shell| {
                            found.shells.extend(shell.as_ref_id());
                            Ok(())
                        })?;
                    }
                    Some(_) => found.solids.push(item),
                    None => {}
                }
                Ok(())
            })?;
            self.items = Some(found);
        }
        Ok(self.items.get_or_insert_default())
    }
}

/// `f` of each of `all`, with a look at the caller's stop before each block of them.
fn each<T>(
    all: impl IntoIterator<Item = T>,
    stopped: &dyn Fn() -> bool,
    mut f: impl FnMut(T) -> Result<(), WriteError>,
) -> Result<(), WriteError> {
    let mut walk = Walk::new(stopped);
    for x in all {
        walk.step()?;
        f(x)?;
    }
    Ok(())
}

/// Several sectors can write distinct `EDGE_CURVE` entities on the same curve.
struct EdgeTargets {
    /// The `EDGE_CURVE`, only if there is just one.
    unique: Option<u64>,
    /// An owner of the curve, only while every sector names the same geometry.
    common_curve_owner: Option<u64>,
}

/// Writes the tessellated item of mesh `k`, `m`, of the body that `written` is of.
fn one(
    w: &mut Writer,
    k: usize,
    m: &Mesh,
    anchors: &Anchors<'_>,
    written: &mut OfBody,
    out: &mut Out<'_>,
    cx: &Cx<'_>,
) -> Result<u64, WriteError> {
    let list = coordinates(w, &m.positions)?;
    let mut faces = Vec::with_capacity(m.faces.len());
    each(&m.faces, anchors.stopped, |f| {
        let link = match f.face.or(f.plane) {
            None => Param::Unset,
            Some(id) => {
                let at = Entity::Face(id);
                let entity = written.face(id, anchors)?.ok_or(WriteError::Mesh {
                    mesh: k,
                    cause: MeshCause::NotItsFace { at },
                })?;
                r(if f.plane.is_some() {
                    geometry(w, k, entity, at, 2, "PLANE")?
                } else {
                    anchors.surfaces.get(&entity).copied().unwrap_or(entity)
                })
            }
        };
        let id = face(w, list, m, f, link)?;
        if let Some(c) = &f.colour {
            out.styled.push(style(w, id, c)?);
        }
        faces.push(id);
        Ok(())
    })?;
    let mut walk = Walk::new(anchors.stopped);
    for edge in &m.edges {
        walk.step()?;
        let link = match edge.edge.or(edge.line) {
            None => Param::Unset,
            Some(id) => {
                let at = Entity::Edge(id);
                let targets = written.edge(id, w, anchors)?.ok_or(WriteError::Mesh {
                    mesh: k,
                    cause: MeshCause::NotItsEdge { at },
                })?;
                let entity = if edge.line.is_some() {
                    targets.common_curve_owner
                } else {
                    targets.unique
                }
                .ok_or(WriteError::Mesh {
                    mesh: k,
                    cause: MeshCause::AmbiguousEdge { at },
                })?;
                r(if edge.line.is_some() {
                    geometry(w, k, entity, at, 3, "LINE")?
                } else {
                    entity
                })
            }
        };
        let mut strip = Vec::with_capacity(edge.points.len());
        for &i in &edge.points {
            walk.step()?;
            strip.push(Param::Int(i64::from(i) + 1));
        }
        faces.push(w.add_distinct(Instance::simple(
            "TESSELLATED_EDGE",
            vec![s(""), r(list), link, Param::List(strip)],
        ))?);
    }
    let bounds = !m.faces.is_empty() && m.outer != OuterLink::Set && bounds_solid(m, cx);
    // Only an outer link and the triangles of a solid ask what the body is written as.
    let linked = !matches!(m.outer, OuterLink::FacesOnly | OuterLink::Set) && !m.faces.is_empty();
    let none = Items::default();
    let Items { solids, shells } = if m.body.is_some() && (linked || bounds) {
        written.items(w, anchors)?
    } else {
        &none
    };
    // The mesh of a surface is a shell though it closes: the body has no material.
    let solid = bounds && (m.body.is_none() || !solids.is_empty());
    // A body's colour is on its solids and surface models. So a mesh tied to its solid has it
    // from there, and one tied to the shell of a surface model, or to nothing, does not.
    let body = m.body.and_then(|b| anchors.bodies.get(b));
    let colour = body.and_then(|b| b.colour);
    let (link, colour) = match (solid, solids.as_slice(), shells.as_slice()) {
        _ if !linked => (Param::Unset, colour),
        (true, &[one], []) => (r(one), None),
        (false, [], &[one]) => (r(one), colour),
        _ => (Param::Unset, colour),
    };
    if link == Param::Unset && m.body.is_some() && m.outer == OuterLink::Carried {
        out.unlinked.push(k);
    }
    let kind = if m.faces.is_empty() {
        "TESSELLATED_WIRE"
    } else if solid {
        "TESSELLATED_SOLID"
    } else {
        "TESSELLATED_SHELL"
    };
    let item = if m.outer == OuterLink::Set {
        w.add_distinct(Instance::simple(
            "TESSELLATED_GEOMETRIC_SET",
            vec![s(&m.name), refs(&faces)],
        ))?
    } else {
        w.add_distinct(Instance::simple(kind, vec![s(&m.name), refs(&faces), link]))?
    };
    if let Some(c) = m.colour.as_ref().or(colour) {
        out.styled.push(style(w, item, c)?);
    }
    Ok(item)
}

/// Use only the geometry the exact topology actually wrote, by its new number.
fn geometry(
    w: &Writer,
    mesh: usize,
    owner: u64,
    at: Entity,
    slot: usize,
    kind: &str,
) -> Result<u64, WriteError> {
    w.get(owner)
        .and_then(|e| e.params().get(slot))
        .and_then(Param::as_ref_id)
        .filter(|&id| w.get(id).is_some_and(|e| e.has(kind)))
        .ok_or(WriteError::Mesh {
            mesh,
            cause: MeshCause::WrongGeometry { at },
        })
}

/// One `COORDINATES_LIST` in the order the caller gave its points.
pub(super) fn coordinates(w: &mut Writer, positions: &[Point3]) -> Result<u64, P21Error> {
    let real = |c: f64| Param::Real(w.length(c));
    let points = positions
        .iter()
        .map(|p| Param::List(vec![real(p.x), real(p.y), real(p.z)]));
    w.add_distinct(Instance::simple(
        "COORDINATES_LIST",
        vec![
            s(""),
            Param::Int(positions.len() as i64),
            Param::List(points.collect()),
        ],
    ))
}

/// Whether the triangles of `m` bound a solid: they close, no two pieces of them cross, and each
/// piece faces outwards or, as a cavity does, inwards as it is nested in the others
/// ([`TriMesh::check_bounds_solid`](scx_mesh::TriMesh::check_bounds_solid)). It is a shell where
/// that is not so or cannot be told, where the budget of the check runs out, and where it has no
/// more volume than its rounding.
fn bounds_solid(m: &Mesh, cx: &Cx<'_>) -> bool {
    let triangles: Vec<[u32; 3]> = m.faces.iter().flat_map(|f| &f.triangles).copied().collect();
    let mesh = welded(&m.positions, &triangles, *cx.doc);
    mesh.and_then(|mesh| mesh.check_bounds_solid(cx.doc, &mut cx.budget(), cx.stop))
        .is_ok()
        && mesh_mass(&m.positions, &triangles).is_ok_and(|v| v.mass.volume > v.mass.error.volume)
}

/// The points of a face, each with a normal where it has one of its own.
///
/// A face with no normals or one for all of it has a couple for each point it uses, any other
/// one for each point and normal.
struct Couples {
    /// The place of the point of each, from 1.
    points: Vec<i64>,
    /// The normal of each; one for all of them, or none.
    normals: Vec<Vec3>,
    /// The couples of each triangle, from 1.
    triangles: Vec<[i64; 3]>,
}

impl Couples {
    /// Those of `f`, a face of `m`, in the order its triangles meet them.
    fn of(m: &Mesh, f: &MeshFace) -> Self {
        let normals = unit_normals(m, f);
        let bits = |n: &Vec3| n.to_array().map(f64::to_bits);
        let first = normals.first().map(|[n, ..]| *n);
        let one = first.filter(|a| normals.iter().flatten().all(|n| bits(a) == bits(n)));
        let mut places: HashMap<(u32, [u64; 3]), i64, FixedState> = HashMap::default();
        let (mut points, mut given) = (Vec::new(), Vec::new());
        let mut triangles = Vec::with_capacity(f.triangles.len());
        for (t, corners) in f.triangles.iter().enumerate() {
            let of = normals.get(t).filter(|_| one.is_none());
            let mut at = |i: u32, n: Option<Vec3>| {
                *places
                    .entry((i, n.as_ref().map_or([0; 3], bits)))
                    .or_insert_with(|| {
                        points.push(i64::from(i) + 1);
                        given.extend(n);
                        points.len() as i64
                    })
            };
            let [a, b, c] = *corners;
            let [na, nb, nc] = of.map_or([None; 3], |n| n.map(Some));
            triangles.push([at(a, na), at(b, nb), at(c, nc)]);
        }
        given.extend(one);
        Self {
            points,
            normals: given,
            triangles,
        }
    }
}

/// Writes `f`, a face of `m` whose points are in the `COORDINATES_LIST` `list`, tied to `link`.
fn face(w: &mut Writer, list: u64, m: &Mesh, f: &MeshFace, link: Param) -> Result<u64, P21Error> {
    let of = Couples::of(m, f);
    let normals = of.normals.iter();
    let normals = normals.map(|n| Param::List(n.to_array().map(Param::Real).to_vec()));
    let triangles = of.triangles.iter();
    let triangles = triangles.map(|t| Param::List(t.map(Param::Int).to_vec()));
    w.add_distinct(Instance::simple(
        "TRIANGULATED_FACE",
        vec![
            s(&f.name),
            r(list),
            Param::Int(of.points.len() as i64),
            Param::List(normals.collect()),
            link,
            Param::List(of.points.iter().copied().map(Param::Int).collect()),
            Param::List(triangles.collect()),
        ],
    ))
}

/// The normals of `f`, a face of `m`, made unit. One with no direction is that of its triangle,
/// as a reader takes it where a file gives none, or where that has none either the first of the
/// face; there are none where none has one.
fn unit_normals(m: &Mesh, f: &MeshFace) -> Vec<[Vec3; 3]> {
    // One that is unit already is kept to the bit: made unit again it can lose the last one.
    let unit = |n: &Vec3| {
        if (n.length() - 1.0).abs() < 1e-15 {
            return Some(*n);
        }
        n.normalized().map(|n| *n)
    };
    let Some(first) = f.normals.iter().flatten().find_map(unit) else {
        return Vec::new();
    };
    let own = |t: &[u32; 3]| {
        let [a, b, c] = t.map(|i| m.positions.get(i as usize).copied());
        let (a, b, c) = (a?, b?, c?);
        (b - a).cross(c - a).normalized().map(|n| *n)
    };
    let each = f.normals.iter().zip(&f.triangles);
    each.map(|(n, t)| n.map(|n| unit(&n).or_else(|| own(t)).unwrap_or(first)))
        .collect()
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};

    use super::*;

    /// A sheet body of `n` separate rectangles, each with one face and four edges on lines of
    /// their own, as the numbers a file would have for them.
    struct Sheets {
        w: Writer,
        items: Vec<Vec<u64>>,
        faces: Vec<Vec<(FaceId, u64)>>,
        edges: Vec<Vec<(EdgeId, u64)>>,
    }

    /// Its surface model has the one shell.
    fn sheets(n: u32) -> Sheets {
        with_shells(n, 1)
    }

    fn with_shells(n: u32, shells: usize) -> Sheets {
        let mut w = Writer::new();
        let mut add = |kind: &str, params| w.add_distinct(Instance::simple(kind, params)).unwrap();
        let mut out = (Vec::new(), Vec::new());
        for k in 0..n {
            let plane = add("PLANE", vec![s(""), Param::Unset]);
            let bounds = Param::List(Vec::new());
            let face = vec![s(""), bounds, r(plane), Param::Enum("T".into())];
            out.0
                .push((FaceId::from_raw(k), add("ADVANCED_FACE", face)));
            for side in 0..4 {
                let line = add("LINE", vec![s(""), Param::Unset, Param::Unset]);
                let sense = Param::Enum("T".into());
                let edge = vec![s(""), Param::Unset, Param::Unset, r(line), sense];
                let id = EdgeId::from_raw(4 * k + side);
                out.1.push((id, add("EDGE_CURVE", edge)));
            }
        }
        let shell = |_| add("OPEN_SHELL", vec![s(""), Param::Unset]);
        let shells: Vec<u64> = (0..shells).map(shell).collect();
        let model = vec![s(""), refs(&shells)];
        let model = add("SHELL_BASED_SURFACE_MODEL", model);
        Sheets {
            w,
            items: vec![vec![model]],
            faces: vec![out.0],
            edges: vec![out.1],
        }
    }

    impl Sheets {
        /// Writes `meshes` with a stop that is set after `free` looks at it: the answer, and how
        /// many looks it took.
        fn write(self, meshes: &[Mesh], free: usize) -> (Result<Writer, WriteError>, usize) {
            let (out, w, looks) = self.write_some(meshes, free);
            (out.map(|()| w), looks)
        }

        /// [`Self::write`], with what was made of the file before a refusal too.
        fn write_some(
            self,
            meshes: &[Mesh],
            free: usize,
        ) -> (Result<(), WriteError>, Writer, usize) {
            let (doc, mut plain) = (Document::default(), PlainCx::new());
            let cx = plain.cx(&doc);
            let looks = AtomicUsize::new(0);
            let stopped = || looks.fetch_add(1, Ordering::Relaxed) >= free;
            let anchors = Anchors {
                part: 0,
                name: "part",
                shape: 1,
                ctx: 1,
                bodies: &[],
                items: &self.items,
                faces: &self.faces,
                surfaces: &BTreeMap::new(),
                edges: &self.edges,
                stopped: &stopped,
            };
            let kept: Vec<usize> = (0..meshes.len()).collect();
            let mut w = self.w;
            let out = write(&mut w, meshes, &kept, &anchors, &cx).map(|_| ());
            (out, w, looks.into_inner())
        }
    }

    fn wire(edge: u32) -> Mesh {
        let mut m = Mesh::new(
            "wire",
            vec![Point3::ORIGIN, Point3::new(8., 0., 0.)],
            vec![],
        );
        m.body = Some(0);
        let mut strip = MeshEdge::new(vec![0, 1]);
        strip.edge = Some(EdgeId::from_raw(edge));
        m.edges = vec![strip];
        m
    }

    fn triangle(face: u32) -> Mesh {
        let corners = [[0., 0.], [8., 0.], [8., 6.]].map(|[x, y]| Point3::new(x, y, 0.));
        let mut f = MeshFace::new(vec![[0, 1, 2]]);
        f.face = Some(FaceId::from_raw(face));
        let mut m = Mesh::new("sheet", corners.to_vec(), vec![f]);
        m.body = Some(0);
        m
    }

    const ALL: usize = usize::MAX;

    /// The body's lists are gone through once, however many meshes name something of it: there is
    /// one look at the stop for each mesh, and one for each block of a list.
    #[test]
    fn the_lists_of_a_body_are_gone_through_once_for_all_its_meshes() {
        let block = BLOCK as u32;
        for (sheets_n, meshes_n) in [(block, 8), (2 * block, 16)] {
            let blocks = (sheets_n / block) as usize;
            let wires: Vec<_> = (0..meshes_n).map(|_| wire(0)).collect();
            let (out, looks) = sheets(sheets_n).write(&wires, ALL);
            // Of four edges a sheet. A wire asks for no face, solid or shell.
            assert_eq!(looks, 4 * blocks + wires.len());
            let w = out.unwrap();
            let link = |id: u64| {
                let e = w.get(id).filter(|e| e.name() == "TESSELLATED_EDGE")?;
                e.params().get(2)?.as_ref_id()
            };
            let links: Vec<u64> = (1..=w.len() as u64).filter_map(link).collect();
            assert_eq!(links.len(), wires.len());
            assert!(links.iter().all(|&id| id == links[0]));

            let faces: Vec<_> = (0..meshes_n).map(triangle).collect();
            let (out, looks) = sheets(sheets_n).write(&faces, ALL);
            // The surface model and its shell, once too.
            assert_eq!(looks, blocks + 2 + faces.len());
            assert!(out.is_ok());

            // What the body does not have is found out by the last mesh, at the same price.
            let mut late = wires;
            late.push(wire(4 * sheets_n));
            let (out, looks) = sheets(sheets_n).write(&late, ALL);
            assert_eq!(looks, 4 * blocks + late.len());
            let cause = MeshCause::NotItsEdge {
                at: Entity::Edge(EdgeId::from_raw(4 * sheets_n)),
            };
            let mesh = late.len() - 1;
            assert_eq!(out.unwrap_err(), WriteError::Mesh { mesh, cause });
        }
    }

    /// A stop is heard inside each list, and before each mesh.
    #[test]
    fn a_stop_is_heard_while_the_lists_are_gone_through() {
        let block = BLOCK as u32;
        let both = [wire(0), triangle(0)];
        // The wire, four blocks of edges, the triangle, the block of faces, the model, its shell.
        for free in 0..=9 {
            let (out, looks) = sheets(block).write(&both, free);
            assert_eq!(looks, 9.min(free + 1));
            match out {
                Err(e) => assert_eq!((e, free < 9), (WriteError::Cancelled, true)),
                Ok(_) => assert_eq!(free, 9),
            }
        }
    }

    fn count(w: &Writer, kind: &str) -> usize {
        let ids = 1..=w.len() as u64;
        ids.filter(|&id| w.get(id).is_some_and(|e| e.name() == kind))
            .count()
    }

    /// The strips of a mesh are gone through once, as they are written: those before the first that
    /// names an edge are not searched ahead of the stop, nor are all of them where none does.
    #[test]
    fn strips_without_a_link_are_not_searched_ahead_of_the_stop() {
        const PREFIX: usize = 2 * BLOCK;
        let mut m = wire(0);
        let last = m.edges.pop().unwrap();
        m.edges = vec![MeshEdge::new(vec![0, 1]); PREFIX];
        for link in [false, true] {
            m.edges.push(if link {
                last.clone()
            } else {
                MeshEdge::new(vec![0, 1])
            });
            // Each strip and each of its two corners is a step: 24,579, so seven blocks. The
            // body's edges take one look more, at the link.
            let strips = m.edges.len();
            let looks_due = 7 + usize::from(link);
            for free in 0..=looks_due {
                let (out, w, looks) = sheets(1).write_some(std::slice::from_ref(&m), free);
                assert_eq!(looks, looks_due.min(free + 1));
                let made = if free == looks_due {
                    assert!(out.is_ok());
                    strips
                } else {
                    assert_eq!(out.unwrap_err(), WriteError::Cancelled);
                    // The last look is asked at the linked strip, which is not made yet.
                    (free * BLOCK / 3).min(strips - 1)
                };
                assert_eq!(count(&w, "TESSELLATED_EDGE"), made, "{link} {free}");
            }
            m.edges.pop();
        }
    }

    /// The corners of one long strip are gone through as so many short strips are.
    #[test]
    fn a_stop_is_heard_among_the_corners_of_one_strip() {
        let mut m = wire(0);
        m.edges = vec![MeshEdge::new(alternating(2 * BLOCK + 1))];
        for free in 0..=3 {
            let (out, w, looks) = sheets(1).write_some(std::slice::from_ref(&m), free);
            assert_eq!(looks, 3.min(free + 1));
            assert_eq!(out.err(), (free < 3).then_some(WriteError::Cancelled));
            assert_eq!(count(&w, "TESSELLATED_EDGE"), usize::from(free == 3));
        }
    }

    /// The indices of a strip that goes to and fro between two points.
    fn alternating(corners: usize) -> Vec<u32> {
        (0..corners).map(|k| u32::from(k % 2 == 1)).collect()
    }

    /// [`check`] of `m` for a part with `body`, with a stop that is set after `free` looks at it:
    /// the answer, and how many looks it took.
    fn checked(m: &Mesh, body: &Brep, free: usize) -> (Result<Checked, WriteError>, usize) {
        let part = Part {
            bodies: vec![Body::new("block", body)],
            ..Part::default()
        };
        let looks = AtomicUsize::new(0);
        let stopped = || looks.fetch_add(1, Ordering::Relaxed) >= free;
        let meshes = std::slice::from_ref(m);
        let out = check(meshes, &[part], &[true], OnUnwritable::Refuse, &stopped);
        (out, looks.into_inner())
    }

    fn block() -> Brep {
        let size = [8., 6., 5.].map(scx_num::units::Length::from_mm);
        let doc = Document::default();
        scx_make::block(
            &scx_num::frame::Frame::WORLD,
            size,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// The strips are looked at before anything is written, with the same looks at the stop: in
    /// one long strip as among many, also where none is linked, and up to a fault at the very end.
    /// The fault is still the answer where nobody stops.
    #[test]
    fn a_stop_is_heard_while_the_strips_are_checked() {
        let body = block();
        let n = 2 * BLOCK + 1;
        let mut long = wire(0);
        long.edges = vec![MeshEdge::new(alternating(n))];
        let mut many = wire(0);
        many.edges = vec![MeshEdge::new(vec![0, 1]); n];
        // The steps to the last corner: the mesh, its strips' lengths, two points, then each
        // strip and its corners. A sound mesh has its two points, its strips' corners and their
        // links looked at after that.
        for (good, to_fault, to_end) in [
            (long, 1 + 1 + 2 + 1 + n, 2 + 1 + 1),
            (many, 1 + n + 2 + 3 * n, 2 + n + n),
        ] {
            let mut bad = good.clone();
            *bad.edges.last_mut().unwrap().points.last_mut().unwrap() = 2;
            for (m, steps, fault) in [(&bad, to_fault, true), (&good, to_fault + to_end, false)] {
                let due = steps.div_ceil(BLOCK);
                for free in 0..=due {
                    let (out, looks) = checked(m, &body, free);
                    assert_eq!(looks, due.min(free + 1));
                    let cause = MeshCause::Index;
                    let expected = if free < due {
                        Some(WriteError::Cancelled)
                    } else {
                        fault.then_some(WriteError::Mesh { mesh: 0, cause })
                    };
                    assert_eq!(out.err(), expected, "{steps} {free}");
                }
            }
        }
    }

    /// Naming the edges that the kept meshes need hears the stop too.
    #[test]
    fn a_stop_is_heard_while_the_linked_edges_are_named() {
        let body = block();
        let edge = body.edges().next().unwrap().id();
        let mut m = wire(0);
        m.edges[0].edge = Some(edge);
        m.edges = vec![m.edges[0].clone(); 2 * BLOCK + 1];
        let all = checked(&m, &body, ALL).0.unwrap();
        for free in 0..=3 {
            let looks = AtomicUsize::new(0);
            let stopped = || looks.fetch_add(1, Ordering::Relaxed) >= free;
            let mut named = super::super::topology::Named::default();
            let out = all.name_edges(0, 0, &mut named, &stopped);
            assert_eq!(looks.into_inner(), 3.min(free + 1));
            assert_eq!(out.err(), (free < 3).then_some(WriteError::Cancelled));
            assert_eq!(named.edges.contains(&edge), free > 0);
        }
    }

    /// The shells of one surface model are gone through with looks at the stop, and only for a
    /// mesh that asks for them: not for a wire or a set.
    #[test]
    fn a_stop_is_heard_among_the_shells_of_one_surface_model() {
        let shells = 2 * BLOCK + 1;
        let mesh = triangle(0);
        // The triangle, the faces, the model, three blocks of its shells.
        for free in 0..=6 {
            let sheets = with_shells(1, shells);
            let (out, looks) = sheets.write(std::slice::from_ref(&mesh), free);
            assert_eq!(looks, 6.min(free + 1));
            match out {
                Err(e) => assert_eq!((e, free < 6), (WriteError::Cancelled, true)),
                Ok(w) => assert_eq!((count(&w, "TESSELLATED_SHELL"), free), (1, 6)),
            }
        }
        let mut set = mesh;
        set.outer = OuterLink::Set;
        set.edges = wire(0).edges;
        for (m, kind, due) in [
            (wire(0), "TESSELLATED_WIRE", 2),
            (set, "TESSELLATED_GEOMETRIC_SET", 4),
        ] {
            let (out, looks) = with_shells(1, shells).write(&[m], ALL);
            assert_eq!((count(&out.unwrap(), kind), looks), (1, due));
        }
    }

    /// Triangles that bound a solid are one only for a body that has a solid, also where the mesh
    /// has no outer link to write.
    #[test]
    fn a_closed_mesh_without_an_outer_link_is_what_its_body_is() {
        let corners = [[0., 0., 0.], [8., 0., 0.], [0., 6., 0.], [0., 0., 5.]];
        let positions = corners.map(|[x, y, z]| Point3::new(x, y, z)).to_vec();
        let face = MeshFace::new(vec![[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]);
        let mut m = Mesh::new("corner", positions, vec![face]);
        m.body = Some(0);
        m.outer = OuterLink::FacesOnly;
        for (solid, kind) in [(true, "TESSELLATED_SOLID"), (false, "TESSELLATED_SHELL")] {
            let mut body = sheets(1);
            if solid {
                let brep = vec![s(""), Param::Unset];
                let brep = Instance::simple("MANIFOLD_SOLID_BREP", brep);
                body.items = vec![vec![body.w.add_distinct(brep).unwrap()]];
            }
            let w = body.write(std::slice::from_ref(&m), ALL).0.unwrap();
            let mut all = (1..=w.len() as u64).filter_map(|id| w.get(id));
            let item = all.find(|e| e.name() == kind).unwrap();
            assert_eq!(item.params().last(), Some(&Param::Unset));
        }
    }

    /// An edge written for two solids keeps its answer of its own: no one of its entities can be
    /// named, and its line only while both have the same.
    #[test]
    fn an_edge_of_two_owners_has_no_entity_and_one_line_at_most() {
        for (same, line, good) in [
            (true, false, false),
            (true, true, true),
            (false, true, false),
        ] {
            let mut body = sheets(2);
            let first = body.edges[0][0];
            let other = body.edges[0][5].1;
            let twin = if same {
                let twin = body.w.get(first.1).unwrap().clone();
                body.w.add_distinct(twin).unwrap()
            } else {
                other
            };
            body.edges[0].push((first.0, twin));
            let mut m = wire(0);
            if line {
                m.edges[0].line = m.edges[0].edge.take();
            }
            let at = Entity::Edge(first.0);
            let (out, _) = body.write(&[wire(1), m], ALL);
            let cause = MeshCause::AmbiguousEdge { at };
            match out {
                Ok(_) => assert!(good),
                Err(e) => assert_eq!((e, good), (WriteError::Mesh { mesh: 1, cause }, false)),
            }
        }
    }
}
