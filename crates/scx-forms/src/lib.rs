// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
//! solidcorex core: the Forms geometry of solidcore (pin 08ddd4cd09), ported for parity
//! (research 92). It is plain geometry over numbers, NURBS and surfaces, with no Brep:
//!
//! - [`cage`] (scx-forms-model's, with the cubic tensor fit added here): primitive control cages (box, plane, quadball, cylinder, sphere, torus, tube,
//!   pipe), control offsets, ruled trim strips, quad extrusion and line or plane projection.
//! - [`fill`]: Coons fills of four directed rows (the blend shared with `scx_make::patch`,
//!   [`scx_nurbs_surface::coons`]), and the guided fit's tensor basis.
//! - [`pipe`]: sampled pipe networks, their rotation-minimising quad sweeps and the spherical
//!   junctions that join three to six branches.
//! - [`curves`]: the small geometry tests of curve controls, rims, selection frames and
//!   walls, and certified chord sampling of a rational spline.
//! - [`subdivision`] (scx-forms-model's): the Catmull–Clark step of an editable cage, its limit stencils, and
//!   the derived trim-wall preview.
//! - [`guide_curves`]: exact rational Bézier pieces of native guide curves on their intervals.
//! - [`fill::linkage`]: G^n continuity between surfaces as linkage-curve height jets.
//! - [`fill::regularity`]: the outward-rounded proof that a rational tensor cap is regular.
//! - [`fill::quad_cap`]: four exact rim sides made compatible and blended into a certified
//!   tensor cap, or a planar rim.
//! - [`fill::rechart`]: Duffy triangles of a Bezier patch, and source charts for a guided
//!   fit (trims, atlas cells, sampled two-way distance, guide points).
//! - [`matching`]: one damped Form Match step, a boundary pulled onto its target in position,
//!   tangent plane and curvature.
//! - [`surface_replace`]: control-hull qualification of supports for replacing a planar face
//!   by a skin.
//! - [`transform`]: weighted point moves and soft-selection weights along a cage's edges.
//! - [`view_queries`]: picking in a projected viewport (screen distances, ray hits, a bounds
//!   index, projected curve points, visibility).
//!
//! An application builds a Forms body from ordinary kernel operations; that body and its
//! editor are application code, deferred (research 92 §2).

pub mod cage;
pub mod curves;
mod error;
pub mod fill;
pub mod guide_curves;
pub mod matching;
pub mod pipe;
pub mod surface_replace;
pub mod transform;
pub mod view_queries;

pub use error::{FormsError, Result};
/// The Catmull–Clark step, its limit stencils and the trim-wall preview: scx-forms-model's.
pub use scx_forms_model::subdivision;
