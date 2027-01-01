// Written for solidcorex (docs/research/92-forms.md). Apache-2.0.
//! A Forms control cage as plain data (PF2556), on scx-num and scx-algo only, so an application can build,
//! edit and refine a cage without linking scx's NURBS, surface or topology crates:
//!
//! - [`cage`]: primitive control cages (box, plane, quadball, cylinder, sphere, torus, tube,
//!   pipe), control offsets, ruled trim strips, quad extrusion and line or plane projection;
//! - [`subdivision`]: the pin's Catmull–Clark step over caller-supplied incidence, its limit
//!   stencils, display normals and the trim-wall preview;
//! - [`model`]: the editable cage, [`Cage`] (controls, faces, [`Crease`]s with sharpness,
//!   [`Corner`]s, pins, seams, a [`Symmetry`]), and its refinement by level;
//! - [`limit`]: every control's [`LimitPoint`] (position, tangents, normal) by the standard
//!   Catmull–Clark limit stencils, with creases, corners and boundaries;
//! - [`cells`]: the limit surface as [`cells::Cell`]s whose control points' hulls enclose it,
//!   split one at a time, and the weights of places on it (what a clearance proof is made on).
//!
//! Every type is plain data with public fields: no serde and no `Display` (docs/07 §11).
//! scx-forms re-exports these modules, so `scx_forms::cage` and `scx_forms::subdivision` paths
//! are unchanged.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod cage;
pub mod cells;
mod error;
pub mod limit;
pub mod model;
pub mod subdivision;

pub use error::{CageError, Result};
pub use limit::{LimitPoint, LimitRule};
pub use model::{Cage, Corner, Crease, Incidence, PERMANENT, Symmetry};

use scx_num::vector3d::Vec3;

/// A direction at most this long has none (the pin's `eval::vec` `EPS`).
const DIRECTION_EPS: f64 = 1e-9;

/// Unit direction of an authored segment longer than the evaluator's tolerance.
#[must_use]
pub fn segment_direction(vector: Vec3) -> Option<Vec3> {
    let length = vector.length();
    (length > DIRECTION_EPS && length.is_finite()).then(|| vector / length)
}
