// Written for solidcorex. Apache-2.0.
//! Constructors of bodies (research 72 §4, tasks MK1 and MK3; 75 MK4): each takes a
//! [`Frame`] and sizes, or a planar region ([`extrude`], [`revolve`]), and returns a [`Made`], the finished body with a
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
//! vertex corners, the [`Assembly`](crate::assembly) that writes them, and a record struct
//! of [`FaceId`](scx_brep::FaceId)s by role.

mod arc_runs;
mod assembly;
mod blend;
mod blended_revolve;
mod block;
mod cavity;
mod cone;
mod cylinder;
mod editable;
mod error;
mod extrude;
mod face;
mod face_nurbs;
// MK7a's frames live in scx-surface (research 77 PK3b) and are re-exported here.
use scx_brep::op::Outcome;
use scx_brep::{Brep, Changes};
use scx_surface::frames;
use std::borrow::Cow;
pub mod loft;
mod nurbs_form;
mod nurbs_solid;
mod patch;
mod polyhedron;
mod prism;
mod radial;
mod rechart;
mod revolve;
mod ruled;
mod screw;
mod sewn;
mod sheet;
mod sheet_blend;
mod sheet_side;
mod sphere;
mod spline_body;
mod sweep;
mod sweep_drum;
mod sweep_envelope;
mod sweep_general;
mod sweep_revolved;
mod sweep_screw;
mod sweep_screw_faces;
mod sweep_selected;
mod sweep_solid;
mod sweep_turn;
mod sweep_turn_faces;
mod sweep_turn_planes;
mod torus;
mod wedge;

pub use arc_runs::{ArcRun, join_circle_arcs, join_circle_runs};
pub use blend::{
    BlendError, BlendRefusal, Blended, EndOrder, SectionFrame, section_blend, section_blend_closed,
};
pub use blended_revolve::{BlendedFault, BlendedRevolveFaces, blended_revolve};
pub use block::{BlockFaces, block};
pub use cavity::{CavityFaces, CavityFault, block_with_cavity};
pub use cone::{ConeFaces, cone};
pub use cylinder::{CylinderFaces, cylinder};
pub use editable::{Editable, EditableError, EditableUnsupported, editable_sheet};
pub use error::{Defect, Dimension, JoinedRoute, MakeError, Refusal, Unsupported};
pub use extrude::{
    DrawnFaces, ExtrudeFaces, SheetWalls, Span, extrude, extrude_drawn, extrude_joined,
    extrude_sheet, extrude_sheet_joined, ruled_net,
};
pub use face::{Bound, face};
pub use face_nurbs::{nurbs_sheet, nurbs_sheet_on_plane};
pub use frames::{
    Corner, FrameError, G1_TANGENTS, MAX_PIECES, MAX_TURNS, Path, Piece, PieceFault, Rotation,
    Station, Stop, corner_turn, frames, is_smooth_joint, smooth_within,
};
pub use nurbs_solid::{NurbsSolidFaces, NurbsSolidFault, nurbs_solid};
pub use patch::{
    AcrossFace, CORNER_TOLERANCE, CoonsCurve, CoonsData, CoonsFaces, Corners, CurvatureJump,
    CurvedFaces, FADE_SHARE, G1_ANGLE, GordonFaces, GordonFit, HeldGordonFaces, HeldLoftFaces,
    InnerJoin, IsoAchieved, IsoFaces, IsoLayout, IsoSpec, LoftCurvesFaces, MAX_CROWN, MAX_CURVES,
    MAX_FILL_POINTS, MAX_ISO_SPANS, MAX_MATCHED_SPANS, MAX_SIDES, MAX_STRENGTH, MIN_CROWN,
    MIN_CURVES, MIN_SIDES, MIN_STRENGTH, MatchedAcross, MatchedFill, MatchedSpec, MatchedStation,
    MatchedStationsFn, NSidedFaces, Neighbour, OuterJoin, PatchError, PatchRefusal, PatchSide,
    PatchUnsupported, TWIST_TOLERANCE, Tangency, TangentFaces, chain_side, coons, coons_bicubic,
    coons_chamfer, cross_derivative, fill_matched, fit_cross_ends, gordon, gordon_across, iso_fill,
    loft_curves, loft_curves_across, n_sided, n_sided_curvature, n_sided_tangent,
    stands_as_height_field,
};
pub use polyhedron::{PolyhedronFaces, PolyhedronFault, polyhedron};
pub use prism::{PrismFaces, prism};
pub use radial::{RadialCone, RadialFaces, radial};
pub use rechart::{Chart, RechartError, nurbs_sheet_recharted, rechart};
pub use revolve::{
    RevolveFaces, RevolveOptions, RevolveSheetFaces, Turn, Wall, revolve, revolve_joined,
    revolve_open, revolve_sheet, revolve_with,
};
pub use ruled::{Join, RuledError, RuledRefusal, RuledSide, Which, ruled};
pub use screw::{
    LawPoint, MeetingFault, Screw, ScrewAxis, ScrewFaces, ScrewFault, screw, screw_holds_axis,
};
pub use sewn::{
    FACES as SEW_FACES, MAX_CHAIN_DEGREE, MAX_CHAIN_POINTS, MAX_EDGE_USES, SewEdge, SewFace,
    SewFault, SewSurface, SewUnsupported, SewnFaces, sew, sew_touching,
};
pub use sheet::{SheetFaces, sheet};
pub use sheet_blend::{
    BlendSide, Contact, EdgeBlend, Fillet, FilletCrossing, FilletSheets, Round, Seam, SeamGap,
    SectionBlendDefinition, SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, SheetSide,
    blend_edges, fillet_crossing, fillet_sheets, open_section_turns, point_frames, section_frames,
    section_frames_across, section_frames_outward,
};
pub use sheet_side::{SideError, face_by_profile, turned_about_y};
pub use sphere::{SphereFaces, sphere};
pub use spline_body::{
    BodyKind, CavityCause, SplineBody, SplineBodyFaces, SplineBodyFault, SplineEdge, SplineFace,
    SplinePcurve, spline_body,
};
pub use sweep::skin::{
    MapFault, chain_skin_runs, halves, halves_chain, mapped, run_form, section_frame, skin_runs,
};
pub use sweep::{
    CornerFaces, LawFault, MAX_SKIN_STATIONS, MIN_SKIN_STATIONS, Needed, Orientation, PathFrame,
    Placement, Rail, RailFault, RailFit, RailGuide, Rails, RailsAt, Sections, Shape, Straightened,
    Stretches, SweepFaces, carry_back, chain_reach, collapsed_wall, fractions, has_region_walls,
    has_walls, merged_straight, placement_at, placement_at_corner, placements, profile_reach,
    re_origin, re_origin_chain, square_chain, stored_joins, sweep, sweep_joined, sweep_open,
    sweep_open_joined, sweep_path, sweep_path_reaching,
};
pub use sweep_general::{Steady, sweep_solid_pieces};
pub use sweep_selected::{Selection, sweep_selected};
pub use sweep_solid::{
    Motion, Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, sweep_solid,
};
pub use torus::{TorusFaces, torus};
pub use wedge::{WedgeFaces, wedge};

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

impl<R> Outcome for Made<R> {
    fn body(&self) -> &Brep {
        &self.body
    }

    /// Made from nothing: every entity new ([`Changes::made`]).
    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Owned(Changes::made(&self.body))
    }

    fn into_body(self) -> Brep {
        self.body
    }
}
