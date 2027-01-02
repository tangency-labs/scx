// Written for solidcorex. Apache-2.0.
//! Mass properties of a body by boundary integrals over its faces (research 72 §2): the
//! volume, the boundary's area, the first and second moments, one face's area and one
//! edge's length.
//!
//! - **Method.** The pin's: Green's theorem in each face's uv reduces the divergence
//!   theorem's surface integrals to integrals along the trims, taken by adaptive
//!   Gauss-Kronrod quadrature (the 7-point rule outside, the 15-point rule inside, the
//!   pin's nodes and weights). See the `face` module.
//! - **Reads only.** Each function takes the body (or a face, an edge), the accuracy,
//!   `&mut Scratch` for the face memo, the budget and the stop flag: the pieces of a `Cx`
//!   it reads, no more.
//! - **The face's own reference.** Each face is integrated about its box's middle rounded
//!   to a power-of-two grid, so its result depends on the face alone; it is moved to the
//!   body's reference by an exact binomial shift and summed in face id order. A result is
//!   deterministic: the same body gives the same bits.
//! - **The face memo.** A face's integral (values and stated error) is kept in the
//!   caller's `Scratch`, keyed by the bits it reads: the set, the accuracy, the face's box,
//!   its surface (sense included) and its uses' images and bounds, not its ids or sides. A
//!   face a Boolean keeps is read back, the same bits as a recompute, and charges the work
//!   its fill recorded (the `memo` module).
//! - **Accuracy.** A [`RelAccuracy`] is requested, not proved: each piece's Kronrod-Gauss
//!   difference is held to a tenth of it, and every result returns the summed estimate
//!   ([`Estimate`], [`MassErrors`]) with a first-order bound of its rounding added (the
//!   `rounding` module; sums are compensated). Where the integration cannot get there it is
//!   [`MassDefect::StepControl`] by name; where it is the body that cannot be read any better
//!   (walls between a net's neighbouring knots, recorded gaps, coordinates far out) the value
//!   is given, [`Estimate::error`] is over the accuracy asked and [`Estimate::reached`] false.
//! - **What a stated error leaves out.** Two faces are each stored to the rounding of their
//!   coordinates and don't meet closer than that. What passes there grows with the distance
//!   from the point asked. The body's own size is left out of it, about its middle, another
//!   point in its box or one outside: that no body misses by it is measured, not proved (88
//!   `PF10174`). What a point outside the box ([`MassSpec::with_about`]) adds is in the error,
//!   as an estimate. [`Mass::rounding_estimated`] says so on the result; a decision that needs
//!   the volume contained goes by the certified volumes below.
//! - **Which faces.** The volume counts each face between a solid and a void region,
//!   signed so the solid is inside; the area every face not between two solids. A finished
//!   body's fins agree about their sides (`scx_brep`'s `SidesDisagree` check), so a solid
//!   region's boundary is always closed and no open-shell case arises.
//! - **Certified volumes.** [`enclose_volume`] and [`enclose_shell`] enclose a volume in
//!   proved bounds (interval Taylor series over each face's uv, strips over the gaps
//!   between trims and edges); [`volume_sign`] is a shell's certified sign and [`outward`]
//!   checks every shell against its region. [`outer_shell`] tells a region's outer shell from
//!   the linings of its voids by those signs. Where the closed forms do not decide, the cells
//!   alone run too; two enclosures with no common part are [`MassDefect::RangesApart`], never a
//!   range. One that decides by itself is not compared. See the `enclose` module.
//! - **The guard.** [`volume`] and [`mass`] keep the region sign, and read their estimate
//!   per shell: a shell whose sum contradicts its region by more than its error calls
//!   [`outward`], which refuses the body ([`MassRefusal::NotOutward`]) or, when it is
//!   outward after all, reports [`MassDefect::EstimateMissed`]. A valid body never pays
//!   for an enclosure.
//! - **Moved copies.** [`Mass::moved`] is a rigidly moved copy's mass from its source's, with
//!   the move's own error added: a body placed many times is integrated once. [`Placement`]
//!   bounds how far the copy's stored records stand from that ideal image, and
//!   [`Mass::placed`] adds it.
//! - **Gap closure.** A use whose pcurve carries a recorded accuracy is closed onto its
//!   edge's curve by a strip and a corner fan (the `closure` module), so the faces bound one
//!   closed surface, and each face's area is that of its surface up to its edges; a use with
//!   none costs nothing extra. The closure's integration error and what it cannot count (a
//!   volume's tube along the gap, an area's share of the normal's turn across it) are in the
//!   stated error. How far a face's surface itself stands from its edges is not: no measure
//!   of the body can tell.
//! - **Faceted bodies.** [`faceted_volume`] measures a body whose faces are all planes
//!   bounded by lines as the polygons' closed-form sum, formed exactly and rounded once,
//!   and refuses any other body by its first curved face ([`MassRefusal::NotFaceted`]).
//! - **Not yet.** A loop winding round a `v` period or `u` windings that do not cancel
//!   ([`MassUnsupported`]).
//!
//! Every per-piece evaluation is charged to the budget, the stop flag checked first.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod axial;
mod bands;
mod body;
mod breaks;
mod closed;
mod closure;
mod edge;
mod enclose;
mod error;
mod face;
mod faceted;
mod flux;
mod guard;
mod hidden;
mod integrand;
mod kronrod;
mod memo;
mod moved;
mod narrow;
mod patch;
mod placed;
mod rechart;
mod rounding;
mod screwed;
mod sign_memo;
mod spec;
mod tseries;
mod turn;

pub use body::{area, face_area, face_area_moment, mass, shell_estimate, volume};
pub use edge::edge_length;
pub use enclose::{
    CELL_BUDGET, ORDER, Settle, Sign, SignedVolume, VolumeEnclosure, enclose_net_volume,
    enclose_shell, enclose_volume, net_volume_certified, net_volume_sign, net_volume_signed,
    net_volume_since, outer_shell, outward, resolved_sign, shell_closed, solid_sign, volume_sign,
    volume_signed,
};
pub use error::{MassDefect, MassError, MassRefusal, MassUnsupported};
pub use faceted::faceted_volume;
pub use moved::Motion;
pub use placed::Placement;
pub use spec::{AreaMoment, Estimate, Mass, MassErrors, MassSpec, RelAccuracy, Sym3};
