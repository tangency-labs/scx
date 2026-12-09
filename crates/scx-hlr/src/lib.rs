// Written for solidcorex. Apache-2.0.
//! Hidden-line removal on scx's own evaluators (research 74 §5, task HL1): views, scenes of
//! placed bodies, and every face's silhouette in closed form.
//!
//! - [`View`]: a direction of sight and the screen's axes.
//! - [`prepare`]: a [`Scene`] of bodies placed by rigid frames, its box from
//!   `scx_bodyq`'s tight boxes.
//! - [`silhouettes`] and [`Scene::silhouettes`]: each face's silhouette curves (exact for
//!   the plane, cylinder, cone, sphere and torus, and for a NURBS face recognised as one by
//!   `scx_surface::recognize`) with the part of each curve on the face, proved by its
//!   boundary crossings; a freeform face's silhouette is traced to a certified tolerance by
//!   [`trace_silhouettes`] (research 74 HL4).
//!
//! Tolerances are named in one module ([`PARALLEL`], [`ROUNDING`] and a face's crossing
//! tolerance); none of them decides what is kept, only where a curve may be split. Work is metered by the
//! context's budget, stopped by its flag and traced by its sink.
//!
//! - [`Scene::hidden_lines`] (research 74 HL2): every drawn edge and silhouette cut at all
//!   its image crossings ([`scx_planar::crossings`]) and its piercings of other bodies'
//!   faces, each span classified once as [`Visibility::Visible`] or
//!   [`Visibility::Hidden`] by its occluding face, [`Visibility::Uncertain`] only when the
//!   budget ran out, and [`Visibility::Pending`] where step 5 is waited on.
//!
//! - [`outline`] and [`Scene::outlines`] (research 74 HL3): the stretches of each edge between
//!   a face that faces the viewer and one that does not, found exactly (an edge's facing
//!   changes only where it meets a silhouette plane), with their exact screen images.
//!
//! - [`plane_projection`], [`crossings_along`] and [`sweep_rim`] (research 74 HL5): a curve's
//!   exact image projected along a direction onto a plane, where two curves cross as seen
//!   along a direction, and a sweep tool's silhouettes, outline and face leans along its
//!   motion (what make's solid sweep calls). [`View::along`] is a view fixed by its
//!   direction alone.

mod along;
mod clip;
mod contour;
mod error;
mod freeform;
mod outline;
mod project;
mod scene;
mod silhouette;
mod tolerance;
mod view;
mod visibility;

pub use along::{
    AlongCrossings, AlongMeet, AlongOverlap, FaceLean, Lean, LeanUnknown, Projected, SweepRim,
    crossings_along, plane_projection, sweep_rim,
};
pub use clip::{BadClip, BadRanges, MAX_RANGES, Omissions, SilhouetteClip};
pub use contour::{Branch, TorusContour};
pub use error::{BadView, HlrError};
pub use freeform::{Refusal, Refused, TracedSilhouette, trace_silhouettes};
pub use outline::{
    EDGE_ON, EdgeUndecided, FACING, Images, Outline, OutlineUndecided, STEP, Stretch, StretchImage,
    drop_coincident, outline,
};
pub use scene::{Scene, prepare};
pub use silhouette::{
    EdgeMeet, Exactness, OnFace, Silhouette, SilhouetteCurve, Silhouettes, Undecided, Unsupported,
    Why, silhouettes,
};
pub use tolerance::{PARALLEL, ROUNDING};
pub use view::View;
pub use visibility::{Cover, Drawing, DrawnLine, Pending, Source, Span, Visibility};
