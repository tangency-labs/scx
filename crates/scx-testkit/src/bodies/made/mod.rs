// Written for solidcorex. Apache-2.0.
//! The constructors' bodies for tests, a port of `scx-make`'s primitives and extrusion kept here
//! so a layer below `scx-make` (layers.txt: tess, bodyq, check, boolean) can build its test
//! bodies without depending on it (research 74 §16). Same API and same bodies, except [`bored_cone`]
//! (a body of one cone, for its mass) and three
//! test bodies of its own, seats for `flush_contact`'s closed-form truths: [`bowl`] (a
//! hemispherical seat, research 74 §48b), [`countersink`] (a conical one) and [`torus_seat`]
//! (a half-toroidal one, both §48c).
//!
//! Constructors of bodies (research 72 §4, tasks MK1 and MK3): each takes a [`Frame`] and
//! sizes, or a planar region ([`extrude`]), and returns a [`Made`], the finished body with a
//! typed record of its faces by role.
//!
//! - **Built with the topology known.** A constructor writes every vertex, edge and face of
//!   its body into one [`Draft`](scx_brep::Draft), the shared edges made once and each
//!   face's loops given in the orientation its side needs, with both regions decided at
//!   construction. There is no stitching, no orientation pass and no ray fire (72 §1.1,
//!   S7).
//! - **Placed by the frame.** A body is built at its frame, so its vertices round once;
//!   there is no build-then-transform.
//! - **Exact pcurves.** Every use's pcurve is the closed form, written by
//!   [`Draft::exact_loops`](scx_brep::Draft::exact_loops) (BR5), with no recorded accuracy.
//! - **Checked by `finish`.** The structure and geometry checks of
//!   [`Draft::finish`](scx_brep::Draft::finish) run on the result; a refusal there is a
//!   [`Defect`] of the constructor (72 S8: the result contract is the caller's).
//! - **Sizes are validated by type.** Each is a [`Length`](scx_num::units::Length) that must
//!   be finite and above the document's resolution; otherwise [`Refusal::Size`].
//!
//! - **Seams and poles.** A periodic surface (the cylinder's, cone's, sphere's and torus's)
//!   is one face whose loop runs round a seam edge used twice in opposite senses; a sphere's
//!   poles and a cone's apex are collapsed edges.
//!
//! The pattern the next constructors reuse is the one in `block`: a table of roles over
//! vertex corners, the [`Assembly`](super::assembly) that writes them, and a record struct
//! of [`FaceId`](scx_brep::FaceId)s by role.

mod assembly;
mod block;
mod bored_cone;
mod bowl;
mod cone;
mod countersink;
mod cut_sphere;
mod cut_torus;
mod cylinder;
mod edge_over;
mod error;
mod extrude;
mod part;
mod plate;
mod sphere;
mod sphere_cap;
mod torus;
mod torus_seat;
mod wire;

pub use block::{BlockFaces, block};
pub use bored_cone::bored_cone;
pub use bowl::{BowlFaces, bowl};
pub use cone::{ConeFaces, cone};
pub use countersink::{CountersinkFaces, countersink};
pub use cut_sphere::{CutSphereFaces, cut_sphere};
pub use cut_torus::{CutTorusFaces, cut_torus};
pub use cylinder::{CylinderFaces, cylinder};
pub use edge_over::edge_over;
pub use error::{Defect, Dimension, MakeError, Refusal, Unsupported};
pub use extrude::{ExtrudeFaces, Span, extrude};
pub use part::{frame_of, grid, part};
pub use plate::{Hole, plate};
pub use scx_planar::{Region, Segment};
pub use sphere::{SphereFaces, sphere};
pub use sphere_cap::{SphereCapFaces, sphere_cap, sphere_cap_across_seam};
pub use torus::{TorusFaces, torus};
pub use torus_seat::{TorusSeatFaces, torus_seat};
pub use wire::wire;

use scx_brep::Brep;

/// A body just made, with its faces by role.
///
/// `R` is the constructor's record ([`BlockFaces`] for [`block`]). A new body has no inputs,
/// so every entity in it is new and there is no `Changes` to give (72 S6).
#[derive(Debug, Clone)]
pub struct Made<R> {
    /// The finished body.
    pub body: Brep,
    /// Its faces, by role.
    pub faces: R,
}
