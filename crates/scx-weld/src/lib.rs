// Written for solidcorex. Apache-2.0.
//! solidcorex layer 9: weld beads and weld symbol marks (research 86 §5, tasks WE1 to WE3).
//!
//! [`bead`] fills the inside corner along a straight edge between two planes with a bead body
//! of its own: the section of the edge's point, the two toes at the legs along each face, and
//! the crown between the toes (a line, or a circular arc of the asked sagitta), extruded along
//! the whole edge by `scx_make::extrude`. The crown face is a plane or an exact cylinder
//! through both toe lines; the section's numbers are closed forms ([`Section`]). The input
//! body is only read, and the result is a [`Done`](scx_brep::op::Done) whose contract the
//! caller runs (86 R19).
//!
//! Before building, each toe's strip on its face is checked against the face's trims in
//! closed form (lines, circles and ellipses; no samples): a toe past the trim is refused with
//! the room, the leg at which it reaches the trim. A crown that would cut a face is refused
//! with the largest sagitta that fits.
//!
//! Any other joint (a curved edge, or a face that is not a plane) is built by toes along it
//! (row `LP1a`, the pin's foot blend, `foot.rs`): a crown net through the toes' sections and
//! side faces on the joint's own surfaces, laid out by `scx_make::spline_body`, the net
//! certified where its feet's series are enclosed, else recorded sampled, owed
//! `Owed::FootNet`. A planar joint whose planar crown would have an obtuse
//! toe goes there too, as the pin's `planar_and_foot` sends it.
//!
//! [`beads`] takes typed [`BeadJoint`]s on several parts (row `LP3-A`): an edge of one part,
//! or two faces of two parts along the line where they meet, built by the same foot blend
//! and owed `Owed::FacesJoint`. Where joints meet at a corner (the pin's `corner_beads`,
//! `corner.rs`) the beads are joined as they are (run on, or an inside corner of 90 degrees
//! or more), each first cut at the other's wall (an inside corner below 90 degrees), or
//! joined by the end section turned about the floor's normal (an outside corner); each group
//! of joints linked through corners is one [`Weld`], every other joint its own.
//!
//! Weld symbol marks ([`contour_mark`], [`v_groove_height`], WE3) are plane constructions on
//! `scx_planar::Seg2`, with their own pin-to-here table in the source of `symbol.rs`.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `beads_apart(k, target: &mut Brep, edges, sizes, sagitta: f64, along)`, one bead per edge | [`bead`]`(&Brep, `[`Joint`]`, `[`Crown`]`, &Cx)`, one joint; [`beads`] lists them |
//! | a signed `sagitta: f64`, 0 the flat bead | [`Crown`]`::{Flat, Convex, Concave}` with a length |
//! | the toe checked at 33 stations, the boundary at 32 points as a fallback, the fit by 64 halvings | the room on each face in closed form ([`BeadRefusal::LegPastFace`] names it) |
//! | the bead face defined as a blend over a ball | a cylinder made by `extrude` from an arc segment |
//! | `ObtuseToe` refused because the ball folds; `planar_and_foot` then lays the foot blend | the same: the planar crown refuses it and two distances go to the foot (row `LP3-A`); other legs stay refused |
//! | `beads_among(k, parts: &mut [&mut Brep], joints, sizes, sagitta, spans, ends) -> Brep`, joints of faces or edges, corners joined by `corner_beads`, the beads one body | [`beads`]`(&[&Brep], &[`[`BeadJoint`]`], Crown, &`[`BeadRun`]`, &Cx) -> Vec<`[`Weld`]`>`, a weld per corner group (`PF530`), corners it cannot make refused as [`BeadsError::Corner`] with a [`CornerWhy`] |
//! | `FootBlend` (#15129): toes by Newton in the station plane, a cubic net through rational section rows, the stations doubled to the fit, proved by Krawczyk | the same toes, proved, and the pin's certified Hermite net where the feet's series are enclosed (else the net sampled to the fit, owed `FootNet`); one body built by `spline_body` (PF110 #25235's strip faces are its fitted loops) |
//! | `holes_under(parts, joints, sagitta, spans) -> Vec<HoleUnder>` (#29090): a toe over a hole of its face (an inner loop whose rim is proved convex) is built over and told; parts with no face of more than one loop answer at once | [`holes_under`]`(&[&Brep], &[`[`BeadJoint`]`], &`[`BeadRun`]`, &Cx) -> Vec<`[`HoleUnder`]`>`, the same holes (a rim proved convex on any faces, not only beside a plane), the same quick answer; the beads built over them (the room, the toes and the strip leave the holes out) |
//! | `BeadSpan::along(&[(f64, f64)])`, fractions of the edge's length; `BeadEnd {Square, Taper, Round}` (#23931) | [`BeadRun::new`]`(&[(f64, f64)], [`[`BeadEnd`]`; 2])`, refused typed ([`BeadRefusal::Span`], [`BeadRefusal::NoSpan`], [`BeadRefusal::SpansOverlap`]); [`bead`] takes it (row `FB-c`), and [`beads`] on every joint (`PF590`) |
//! | `span_segments`: a shaped end's zone the bead's height (taper) or reach (round) at the span's end, `FootRamp`'s leg law over it, the span too short refused | the same zones by arc length, the height and reach exact on the end's section (the pin's 65 samples), refused as [`BeadRefusal::SpanShort`]; the zones' feet proved under the leg law to a quarter of the legs (`PF591`, the pin's `prove_law`), nearer the tip searched, the nets sampled, owed `FootRamp` |
//! | `ends_at_sagitta_fit`: a sagitta's fit named only where the spans hold their shaped ends at it | the same: at the fit, a span too short for its ends is refused in its place |
//! | `ramp_sagitta`: a zone's scaled arc past its station's bound refused, no size | [`BeadRefusal::EndCutsFace`] at the station's root; nothing read straight between planes |
//! | `sagitta_fit`: the least station bound, `arc_unproved` on planes and quadrics | the same at the same 32 check stations, refused as [`BeadRefusal::BeadCutsFace`] or [`BeadUnsupported::ArcOnSupport`] |
//! | nothing: a flat face through a rod beside a short leg is built | [`BeadRefusal::ChordCutsFace`] with a leg found and proved to clear, else the flat face proved clear of both faces over the joint, a shaped end's zone read at the check stations (`PF9344`) |

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod angle_range;
mod bead;
mod beads;
mod carry;
mod corner;
mod error;
mod foot;
mod joint_run;
mod joints;
mod onward;
mod room;
mod run;
mod section;
mod stretch;
mod symbol;
mod tee;

pub use angle_range::{AngleAt, AngleProof, AngleRange, angle_range, pair_angle_range};
pub use bead::{Bead, BeadFaces, Joint, NoItems, bead};
pub use beads::{
    BeadJoint, BeadsError, CornerBuild, HoleUnder, Leaning, Weld, beads, beads_with, holes_under,
};
pub use corner::{CornerWhy, OutsideCorner};
pub use error::{BeadDefect, BeadError, BeadRefusal, BeadUnsupported, JointFailure};
pub use joint_run::{Beside, JointRun, RunPart};
pub use joints::{
    CutShort, FaceJoint, FoundJoint, JointError, JointRead, JointStretches, MeetRead,
    between_angle, inside_corners, joints_between, joints_found_between, meet_angle, meet_read,
    pair_angle, stretches,
};
pub use run::{BeadEnd, BeadRun, BeadSpan};
pub use section::{Crown, Legs, Section};
pub use symbol::{Facing, Input, Side, SymbolError, WeldContour, contour_mark, v_groove_height};
pub use tee::{TEE_PROBE, is_tee};
