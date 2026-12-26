// Written for solidcorex. Apache-2.0.
//! Triangle meshes (research 78 §3, task ME1).
//!
//! - [`TriMesh`]: indexed triangles, manifold by construction (each edge used once or
//!   twice, opposite ways; each vertex one fan). [`TriMesh::check_closed`] tells a closed
//!   mesh.
//! - [`TriMesh::sample_shell`] gives a signed distance interval and an optional
//!   normal on an embedded, oriented shell. Each triangle visited costs one unit.
//! - [`weld`]: a triangle soup to a [`TriMesh`], exactly by default or within a stated
//!   distance ([`Weld`]), deterministic and independent of the soup's order, each refusal
//!   typed and naming its corner, triangle, edge or vertex.
//! - The two-sided distance proof (task ME11, R13): [`vertex_distances`] (each vertex to a
//!   body in closed form), [`face_to_mesh`] (a body's faces to a mesh), [`mesh_to_body`]
//!   (every triangle's points to a body) and [`mesh_to_mesh`]
//!   / [`mesh_hausdorff`] (mesh to mesh) by certified branch and bound over the box tree,
//!   and [`prove_fit`] against a stated [`Fit`]. A search the budget or [`MAX_PIECES`] ends
//!   first is [`Proof::Unproven`], stating no deviation.
//! - Extrusion recognition (task ME4): [`extrusion`], a closed mesh as the prism of a
//!   profile fitted by lines and arcs, accepted by [`prove_fit`]; [`Recognised`] the form
//!   or why not ([`NotExtrusion`]).
//! - Shoulder parts (task ME5): [`parts`], a closed mesh cut at its planar shoulders into
//!   extrusions, joined by the n-ary union and accepted by the distance proof.
//! - The faceted body (task ME2): [`faceted`], planar faces through the mesh's own
//!   vertices, one fixed plane per face from its seed triangle, cavities by exact winding,
//!   accepted by [`prove_fit`]; [`FacetedFaces`] the triangles behind each face.
//! - Reconstruction (task ME6): [`reconstruct`], the first of extrusion, shoulder parts,
//!   a solid of revolution, a mixed body and the faceted body recognised within a [`Fit`] (R14's order), with its [`Form`]
//!   and the reasons the earlier forms were not, its proof, and each face's triangles.
//! - Revolution recognition (task ME6q): [`revolution`], a closed mesh as the revolve of its
//!   profile of lines and arcs (planes, cylinders, cones, spheres, tori), accepted by
//!   [`prove_fit`]; [`reconstruct`] tries it after the shoulder parts.
//! - Mixed bodies (task ME-mix): [`mixed`], a closed mesh cut along the rims of its planar
//!   faces' holes into prisms and solids of revolution (a cone boss off its plate, a
//!   spherical dimple out of its block), joined by Booleans and accepted by [`prove_fit`];
//!   [`reconstruct`] tries it after the revolution, before the faceted body.
//! - [`reduce`] (task ME7): endpoint collapses under boundary, crease, seam, fold and exact
//!   crossing guards, towards a [`Target`]; with [`Report::Deviation`] a certified upper
//!   bound on the Hausdorff distance to the input, else none (ruling J).
//! - [`levels`] (row PT42a): display levels of detail, one run of [`reduce`]'s collapses
//!   through the descending targets, each merged vertex at its quadric's least point (the
//!   pin's placement, row PF4657), each level's deviation certified by [`mesh_hausdorff`].
//!   [`Level::smoothed`] lights a level for display: one normal per smoothing fan, creases kept.
//! - What a renderer asks of its triangles before it relies on them (row PF5079): [`box_front`],
//!   [`FlatCap`], [`triangles_apart`], [`rectangle_clears_box`], [`view_stays_down`],
//!   [`stable_winding`].
//! - [`stl`] (task ME8): STL read and write, binary and ASCII, each bad facet and a wrong
//!   count a typed [`stl::StlError`], widening exact.
//! - Display meshes as they are, no body made: [`mesh_mass`], the volume, centre and inertia of
//!   a closed one, and [`is_placed_copy`], whether one is another moved.
//! - Errors are [`MeshError`] in 01 §5.1's shape.
//!
//! Exact orientation in space, which the later mesh tasks decide by, is
//! `scx_num::predicates::orient3d`; a faceted body's volume is `scx_mass::faceted_volume`.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod bounds;
mod closed;
mod crossed;
mod distance;
mod error;
mod extrusion;
mod faceted;
mod fins;
mod joined;
mod levels;
mod mass;
mod mesh;
mod mesh_boolean;
mod mixed;
mod needles;
mod nesting;
mod parts;
mod placed_copy;
mod qualify;
mod query;
pub use query::{ShellIndex, ShellSample};
mod reconstruct;
mod reduce;
mod repeats;
mod revolution;
mod revolved;
mod sources;
pub mod stl;
mod weld;

pub use crossed::{Crossed, NotCrossed, crossed};
pub use distance::{
    Aim, CLIP_TRIANGLES, Distance, Fit, MAX_PIECES, Proof, Short, face_to_mesh, mesh_hausdorff,
    mesh_to_body, mesh_to_mesh, prove_fit, vertex_distances,
};
pub use error::{Corner, MeshCause, MeshDefect, MeshError, MeshRefusal};
pub use extrusion::{AXIS_KEY, Extruded, NotExtrusion, Recognised, extrusion};
pub use faceted::{FaceSource, Faceted, FacetedFaces, faceted};
pub use levels::{Level, LitMesh, MAX_LEVEL_TRIANGLES, levels, levels_from_indexed_facets};
pub use mass::{MeshMass, mesh_mass};
pub use mesh::{TriMesh, TriangleId, VertexId};
pub use mesh_boolean::{MeshBoolean, mesh_boolean};
pub use mixed::{Assembly, Join, Mixed, MixedPiece, NotMixed, PieceForm, mixed};
pub use parts::{Cut, MAX_ATTEMPTS, MAX_DEPTH, MAX_TRIANGLES, NotParts, Parted, Piece, parts};
pub use placed_copy::{
    DrawnMesh, PLACED_COPY_NORMAL_TOLERANCE, PLACED_COPY_TOLERANCE, is_placed_copy,
};
pub use qualify::{
    CapTolerance, FlatCap, NoCap, NotABox, box_front, rectangle_clears_box, stable_winding,
    triangles_apart, view_stays_down,
};
pub use reconstruct::{Form, Part, Reconstructed, reconstruct, reconstruct_with_budget};
pub use reduce::{Reduced, Report, Target, reduce};
pub use repeats::{Unrepeated, weld_without_repeats};
pub use revolution::{MAX_RINGS, NotRevolution, Revolved, revolution};
pub use weld::{Weld, weld};
