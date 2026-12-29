// Written for solidcorex. Apache-2.0.
//! A part's meshes as tessellated geometry (ISO 10303-42; CAx-IF Recommended Practices for 3D
//! Tessellated Geometry 1.1).
//!
//! A mesh is one `TESSELLATED_SOLID`, where its triangles bound a solid ([`bounds_solid`]), else a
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
use scx_brep::{Entity, FaceId};
use scx_mesh::mesh_mass;
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param};
use scx_p21::{P21Error, Writer};

use super::style::{Colour, style};
use super::{Body, OnUnwritable, Part, WriteError, r, refs, s};
use crate::presentation::Style;
use crate::tessellated::{
    Counted, GivenNormals, ImportedMesh, MAX_COORDINATE, MAX_ITEMS, MAX_TRIANGLES, MAX_VERTICES,
    MeshKind, welded,
};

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
    /// owner of the faces, without a link on the solid or shell itself.
    pub body: Option<usize>,
    outer: OuterLink,
    /// The points, in millimetres in the part's frame.
    pub positions: Vec<Point3>,
    /// The faces, each with a triangle or more.
    pub faces: Vec<MeshFace>,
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
    /// Its colour, if it has one of its own.
    pub colour: Option<Colour>,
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
        let from = imported.mesh.as_ref().ok()?;
        if from.triangles.is_empty() {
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
            colour: imported.style.as_deref().and_then(colour),
            layer: imported.layers.first().map_or("", |l| l).to_owned(),
        })
    }
}

/// The caller's correspondence between exact STEP entities and the bodies and faces of
/// one output part. Build it once for all the part's meshes. Give only the chosen successor
/// of a split face. Two different successors leave the link unresolved, in either order.
#[derive(Clone, Debug, Default)]
pub struct MeshLinks {
    targets: BTreeMap<u64, Target>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Target {
    Body {
        index: usize,
        solids: usize,
        shells: usize,
    },
    Face(usize, FaceId),
    Ambiguous,
}

impl MeshLinks {
    /// Map an exact solid or shell named by [`ImportedMesh::link`] to its body index in the part.
    /// Give the [layout](super::layout) of that output body. Its index identifies an
    /// owner for its faces even when several solids or shells share the index.
    pub fn add_body(&mut self, entity: u64, body: usize, layout: &super::Layout<'_>) {
        self.add(
            entity,
            Target::Body {
                index: body,
                solids: layout.solids.len(),
                shells: layout.sheets.len() + layout.pieces.len(),
            },
        );
    }

    /// Map an exact face to its body index and face in that body. For an unchanged body the
    /// entity and face pairs are [`Built::faces`](crate::Built::faces).
    pub fn add_face(&mut self, entity: u64, body: usize, face: FaceId) {
        self.add(entity, Target::Face(body, face));
    }

    fn add(&mut self, entity: u64, target: Target) {
        let current = self.targets.entry(entity).or_insert(target);
        if *current != target {
            *current = Target::Ambiguous;
        }
    }
}

/// One relationship the converted mesh could not carry. Both numbers are from the input file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct UnresolvedMeshLink {
    /// The tessellated solid, shell or face.
    pub item: u64,
    /// The exact entity it named.
    pub target: u64,
}

impl Mesh {
    /// Like [`Self::of_import`], with the links the caller can carry to the same edition.
    /// Returns the mesh even with unresolved links, listed outer item first, then in face
    /// order. An absent link stays absent and has no entry in the list.
    ///
    /// A face must belong to the mapped body. An outer link needs a single item of
    /// the right kind in that body's layout, and a solid's needs triangles that close. A
    /// closed solid may still bound no volume (inside out, or crossing itself): only the
    /// writer finds that out, and lists it ([`Omitted::MeshLink`](super::Omitted::MeshLink)).
    /// Without an outer link, as for a face or a set, the caller's face mappings must agree
    /// on one body. The writer checks that the selected body and faces exist in the part.
    ///
    /// Not listed are links that [`ImportedMesh`] does not have (of a solid or shell within a
    /// set) and those of the polylines and points, which are not written themselves.
    #[must_use]
    pub fn of_import_with_links(
        imported: &ImportedMesh,
        part: usize,
        links: &MeshLinks,
    ) -> Option<(Self, Vec<UnresolvedMeshLink>)> {
        let mut mesh = Self::of_import(imported, part)?;
        let mut unresolved = Vec::new();
        let from = imported.mesh.as_ref().ok()?;
        let outer = matches!(imported.kind, MeshKind::Solid | MeshKind::Shell);
        if outer && let Some(target) = imported.link {
            if let Some(&Target::Body {
                index,
                solids,
                shells,
            }) = links.targets.get(&target)
            {
                mesh.body = Some(index);
                // A solid whose triangles are open is written as a shell, which a solid
                // does not have.
                let fits = match imported.kind {
                    MeshKind::Solid => (solids, shells) == (1, 0) && from.closed.is_ok(),
                    _ => (solids, shells) == (0, 1),
                };
                mesh.outer = if fits {
                    OuterLink::Carried
                } else {
                    OuterLink::FacesOnly
                };
            }
            if mesh.outer != OuterLink::Carried {
                unresolved.push(UnresolvedMeshLink {
                    item: imported.entity,
                    target,
                });
            }
        } else {
            // A standalone face or a set comes back in a shell on the next save. None of
            // them supplies an outer link. Never choose an owner by face order.
            let mut owners =
                from.faces
                    .iter()
                    .filter_map(|f| match links.targets.get(&f.link?)? {
                        Target::Face(body, _) => Some(*body),
                        _ => None,
                    });
            if let Some(body) = owners.next()
                && owners.all(|other| other == body)
            {
                mesh.body = Some(body);
                mesh.outer = OuterLink::FacesOnly;
            }
        }
        for (src, face) in from.faces.iter().zip(&mut mesh.faces) {
            let Some(target) = src.link else { continue };
            if let Some(&Target::Face(body, id)) = links.targets.get(&target)
                && mesh.body == Some(body)
            {
                face.face = Some(id);
            } else {
                unresolved.push(UnresolvedMeshLink {
                    item: src.entity,
                    target,
                });
            }
        }
        Some((mesh, unresolved))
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
    /// It has no face, or a face has no triangle.
    Empty,
    /// A triangle names a point it does not have.
    Index,
    /// A point's coordinate is not a finite number.
    Coordinate,
    /// A point's coordinate is 1e9 mm or more in size: no reader of this crate takes it.
    TooFar,
    /// A face has normals, but not three for each triangle.
    NormalCount,
    /// The meshes of the file have more points, triangles or faces together than a file may
    /// have to be read back ([`MAX_VERTICES`], [`MAX_TRIANGLES`], [`MAX_ITEMS`]), or a face more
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
            Self::Empty => "it has no triangle, or a face of it has none",
            Self::Index => "a triangle names a point it does not have",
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
            Self::NotItsFace { at } => vec![scx_brep::Locus::Entity(*at)],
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
}

/// Which of `meshes` are written: those for a part of `reach` that are sound and within the
/// limits, looked at in order and before anything is written. One left out takes nothing of the
/// limits.
///
/// A mesh of a body that meets a limit ([`MeshCause::is_limit`]) is left out, or refuses the file
/// as `unwritable` says: the body still has the shape. One of no body can be all the shape its
/// part has, so it refuses the file, and so does a fault in any mesh, one for no part included.
pub(super) fn check(
    meshes: &[Mesh],
    parts: &[Part<'_>],
    reach: &[bool],
    unwritable: OnUnwritable,
) -> Result<Checked, WriteError> {
    let mut out = Checked::default();
    let mut taken = [0_usize; 3];
    for (k, m) in meshes.iter().enumerate() {
        let looked = match parts.get(m.part) {
            None => Err(MeshCause::NotAPart),
            Some(_) if reach.get(m.part) != Some(&true) => continue,
            Some(part) => sound(m, part).and_then(|()| within(m, taken)),
        };
        match looked {
            Ok(with) => {
                taken = with;
                out.kept.push(k);
            }
            Err(cause)
                if cause.is_limit() && m.body.is_some() && unwritable == OnUnwritable::LeaveOut =>
            {
                out.left.push((k, cause));
            }
            Err(cause) => return Err(WriteError::Mesh { mesh: k, cause }),
        }
    }
    Ok(out)
}

/// Refuses `m`, a mesh for `part`, where something in it is wrong.
fn sound(m: &Mesh, part: &Part<'_>) -> Result<(), MeshCause> {
    if m.body.is_some_and(|b| b >= part.bodies.len()) {
        return Err(MeshCause::NotItsBody);
    }
    if m.faces.is_empty() || m.faces.iter().any(|f| f.triangles.is_empty()) {
        return Err(MeshCause::Empty);
    }
    if !m.positions.iter().all(|p| p.is_finite()) {
        return Err(MeshCause::Coordinate);
    }
    let body = m.body.and_then(|b| part.bodies.get(b));
    for f in &m.faces {
        // Looked at here, so that no limit hides it. Whether the face is written shows in [`one`].
        if let Some(id) = f.face
            && body.is_none_or(|b| b.body.face(id).is_none())
        {
            let at = Entity::Face(id);
            return Err(MeshCause::NotItsFace { at });
        }
        let mut corners = f.triangles.iter().flatten();
        if corners.any(|&i| i as usize >= m.positions.len()) {
            return Err(MeshCause::Index);
        }
        if !f.normals.is_empty() && f.normals.len() != f.triangles.len() {
            return Err(MeshCause::NormalCount);
        }
    }
    Ok(())
}

/// The points, triangles and faces of the file with `m`, sound, beside the `taken` ones.
fn within(m: &Mesh, taken: [usize; 3]) -> Result<[usize; 3], MeshCause> {
    let near = |p: &Point3| p.to_array().iter().all(|c| c.abs() < MAX_COORDINATE);
    if !m.positions.iter().all(near) {
        return Err(MeshCause::TooFar);
    }
    let triangles = m.faces.iter().map(|f| f.triangles.len()).sum();
    let mut with = taken;
    for ((count, more), (what, limit)) in with
        .iter_mut()
        .zip([m.positions.len(), triangles, m.faces.len()])
        .zip([
            (Counted::Points, MAX_VERTICES),
            (Counted::Triangles, MAX_TRIANGLES),
            (Counted::Items, MAX_ITEMS),
        ])
    {
        *count = count.saturating_add(more);
        if *count > limit {
            return Err(MeshCause::TooMany(what));
        }
    }
    // perf: only a face with that many corners is numbered here too, and again as it is written.
    let many = |f: &&MeshFace| f.triangles.len() > MAX_VERTICES / 3;
    if m.faces
        .iter()
        .filter(many)
        .any(|f| Couples::of(m, f).points.len() > MAX_VERTICES)
    {
        return Err(MeshCause::TooMany(Counted::Points));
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
}

/// What the meshes of a part wrote.
#[derive(Default)]
pub(super) struct Out<'a> {
    /// The solid or shell of each, by its index among the meshes.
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
    for (k, m) in kept.iter().filter_map(|&k| Some((k, meshes.get(k)?))) {
        if m.part != anchors.part {
            continue;
        }
        let item = one(w, k, m, anchors, &mut out, cx)?;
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

/// Writes mesh `k`, `m`: its solid or shell.
fn one(
    w: &mut Writer,
    k: usize,
    m: &Mesh,
    anchors: &Anchors<'_>,
    out: &mut Out<'_>,
    cx: &Cx<'_>,
) -> Result<u64, WriteError> {
    // A face of two regions is written for each; the first has the face's colour.
    let mut exact: BTreeMap<FaceId, u64> = BTreeMap::new();
    for &(f, id) in m
        .body
        .and_then(|b| anchors.faces.get(b))
        .into_iter()
        .flatten()
    {
        exact.entry(f).or_insert(id);
    }
    let list = coordinates(w, &m.positions)?;
    let mut faces = Vec::with_capacity(m.faces.len());
    for f in &m.faces {
        let link = match f.face {
            None => Param::Unset,
            Some(id) => r(*exact.get(&id).ok_or(WriteError::Mesh {
                mesh: k,
                cause: MeshCause::NotItsFace {
                    at: Entity::Face(id),
                },
            })?),
        };
        let id = face(w, list, m, f, link)?;
        if let Some(c) = &f.colour {
            out.styled.push(style(w, id, c)?);
        }
        faces.push(id);
    }
    let bounds = bounds_solid(m, cx);
    let items = m.body.and_then(|b| anchors.items.get(b));
    let (solids, shells) = items.map_or_else(Default::default, |items| written_as(w, items));
    // The mesh of a surface is a shell though it closes: the body has no material.
    let solid = bounds && (m.body.is_none() || !solids.is_empty());
    // A body's colour is on its solids and surface models. So a mesh tied to its solid has it
    // from there, and one tied to the shell of a surface model, or to nothing, does not.
    let body = m.body.and_then(|b| anchors.bodies.get(b));
    let colour = body.and_then(|b| b.colour);
    let (link, colour) = match (solid, solids.as_slice(), shells.as_slice()) {
        _ if m.outer == OuterLink::FacesOnly => (Param::Unset, colour),
        (true, &[one], []) => (r(one), None),
        (false, [], &[one]) => (r(one), colour),
        _ => (Param::Unset, colour),
    };
    if link == Param::Unset && m.body.is_some() && m.outer == OuterLink::Carried {
        out.unlinked.push(k);
    }
    let kind = if solid {
        "TESSELLATED_SOLID"
    } else {
        "TESSELLATED_SHELL"
    };
    let item = w.add_distinct(Instance::simple(kind, vec![s(&m.name), refs(&faces), link]))?;
    if let Some(c) = m.colour.as_ref().or(colour) {
        out.styled.push(style(w, item, c)?);
    }
    Ok(item)
}

/// The solids among `items`, a body's, and the shells of its surface models.
fn written_as(w: &Writer, items: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let (mut solids, mut shells) = (Vec::new(), Vec::new());
    for &item in items {
        let Some(e) = w.get(item) else { continue };
        if e.name() == "SHELL_BASED_SURFACE_MODEL" {
            let of = e.params().get(1).and_then(Param::as_list);
            shells.extend(of.into_iter().flatten().filter_map(Param::as_ref_id));
        } else {
            solids.push(item);
        }
    }
    (solids, shells)
}

/// One `COORDINATES_LIST` in the order the caller gave its points.
pub(super) fn coordinates(w: &mut Writer, positions: &[Point3]) -> Result<u64, P21Error> {
    let real = |c: f64| Param::Real(c);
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
