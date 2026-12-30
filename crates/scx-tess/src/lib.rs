// Written for solidcorex. Apache-2.0.
//! Tessellation of a body (research 72 §6): a mesh whose shared edges are sampled once, as a
//! pure function of the edge, so a closed body gives a closed mesh, with a proved chord
//! bound rather than a target.
//!
//! Step 4 builds it in parts: the spec, the mesh, the errors and the edge sampling
//! ([`sample_edge`], [`wireframe`]) (TS1); planar faces by a constrained Delaunay
//! triangulation ([`tessellate`], [`tessellate_faces`]) (TS2); cylinder, cone, sphere and
//! torus faces triangulated in their own `uv` and refined to the chord (TS3).
//!
//! The pin's display options (PT5): [`MeshTolerance`] makes the [`TessSpec`] of a display,
//! export or preview mesh for a body's [`extent`]; [`plan`] meshes every face it can and
//! names the rest in [`PlanStats`]; [`PreviewBudget`] bounds a preview's triangles; a mesh
//! is moved rigidly by [`Mesh::transformed`].
//!
//! Display guides ([`mesh_with_guides`], the pin's guided charts): a display mesh of a body
//! of spline rectangles whose triangle sides run along given paths, for a profile drawn on
//! a Forms skin.
//!
//! A sampled display mesh ([`display_mesh`], [`DisplayMesh`]): opt-in, for drawing on screen
//! only, its NURBS faces' chord error measured at sample points as the pin's display mesher's
//! is, not proved; its own type, never a [`Mesh`], so export, mass and checks keep the proved
//! mesh.
//!
//! Display isoparm lines ([`isoparms`], the pin's `iso`): lines of constant `u` and `v` inside
//! each face's parameter box, cut by the display mesh's triangles in `(u, v)` and drawn on them.
//!
//! The plan and mesh types are scx-tess-model's (PF1667), re-exported here, so a program that
//! only draws a plan need not link this crate; faces and edges in them are indices
//! ([`face_index`], [`face_id`]).
//!
//! The planar constrained Delaunay triangulation under them is scx-algo's, public here as
//! [`cdt::triangulate`]: points and segments in, the triangles of the region the segments
//! bound out, with no point added (research 78 ME5, for the mesh caps of a cut).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub use scx_algo::cdt;
pub use scx_tess_model::{
    AveragedPole, ChartFault, CurveSampleError, CurvedFaces, DISPLAY_ANGLE, DISPLAY_ANGLE_FLOOR,
    DisplayGuide, DisplayGuidePoint, EdgeIndex, EdgePolyline, FaceIndex, FaceModes, FacePlan, Form,
    GuideFault, GuidedMesh, IsoLine, MAX_ANGLE_BOUNDARY, MAX_ISOPARMS, MAX_MESH_MIN_ANGLE,
    MAX_PLAN_DEGREE, MAX_PLAN_KNOTS, MAX_PLAN_POINTS, MAX_RELAX, MESH_MIN_ANGLE, MIN_DISPLAY_ANGLE,
    Mesh, MeshTolerance, NoForm, NodeMesh, OverChord, PinchedSide, PlanStats, PlanSurface,
    PlanarFaces, PoleNode, PoleRule, PreviewBudget, RefineCap, RefinementCell, RefinementCheck,
    RefusedEdge, RefusedFace, SHADER_AGREEMENT, ShapeLimit, SizeField, TessDefect, TessError,
    TessPlan, TessRefusal, TessSpec, TessUnsupported, Unshaped,
};

mod boundary;
mod cap;
mod chart;
mod curved;
mod edge;
mod face;
mod fast_jet;
pub mod form;
mod grid;
mod guided;
mod ids;
mod iso;
mod memo;
mod parts;
mod plan;
mod sampled;
mod shape;
mod spec;
mod stats;
mod tolerance;
mod wire;

pub(crate) use scx_tess_model::{error, mesh};

pub use edge::{EdgeSampler, EdgeSamples, sample_curve, sample_edge, sample_edge_curve};
pub use face::{plan, tessellate, tessellate_faces};
pub use form::form_of;
pub use guided::mesh_with_guides;
pub use ids::{edge_id, edge_index, face_id, face_index};
pub use iso::isoparms;
pub use parts::DisplayCache;
pub use plan::display_plan;
pub use sampled::{DisplayMesh, display_mesh, display_mesh_cached, display_mesh_parallel};
pub use tolerance::{extent, spec_for};
pub use wire::wireframe;
