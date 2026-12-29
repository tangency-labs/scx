// Written for solidcorex. Apache-2.0.
//! solidcorex layer 4: flat pattern and fold of sheet metal parts, from a stated [`Sheet`]
//! (research 78 §4, tasks SH1-SH7).
//!
//! SH1 is the sheet itself and its checks:
//!
//! - [`Sheet::new`] is the one gate. A [`Sheet`] that exists has a thickness above 0, a
//!   K-factor ([`BendRule`]) and a roll K ([`RollNeutral`]) from 0 to 1, no more than
//!   [`MAX_PANELS`] panels and [`MAX_JOINTS`] joints, and every id, anchor, bend, rip and
//!   surface checked. Each failure is one typed [`Refusal`] naming the panel or joint; the first
//!   in the documented order is the one returned.
//! - [`PanelId`] and [`JointId`] replace bare indices; [`Material`] and [`BendSide`] replace
//!   the pin's `material_inward` and `toward_material` flags.
//! - [`RollNeutral`] states what the pin hid in the constant `ROLL_K = 0.5`: rolls and cones
//!   flatten at their own K, not the sheet's (research 78 Q9).
//!
//! SH2 adds the 2-D segments and charts (research 78 Q10):
//!
//! - [`Seg`] is a line, an arc, a conic, a cubic or a Bézier, its ends data; [`Seg::area_term`]
//!   and [`Seg::length`] give [`Measure`]s with proved bounds. An [`Outline`] is checked loops of
//!   them: a panel's material ([`Panel::region`]), a cut, and a flat pattern's piece.
//! - [`Chart`] flattens a panel's parameters: a plane's and a roll's keep every segment's kind,
//!   a cone's follows every curve but its rulings and its circles by cubic pieces proved within
//!   an [`Aim`] ([`hermite`]). No chords.
//!
//! SH3 lays a sheet out flat ([`develop`]):
//!
//! - every panel on its neutral surface by its [`Chart`], the joints' anchors with it;
//! - each piece the bends and seams hold together laid out by a breadth-first walk from its
//!   anchored panel, or its panel with the most material (each area worked out once), each panel
//!   placed by a [`Rigid2`] so that a bend's zone ([`BendRule::allowance`], [`Bend::setback`])
//!   fits between its panels; the free pieces laid beside the anchored ones;
//! - each bend's zone, and what it takes from its panels ([`Trim`]); a joint that closes a loop
//!   reported as a [`Mismatch`]; all of it a [`Development`] returned by value.
//!
//! [`JointFrame`] and [`BendMap`] are a joint's frame in the flat and where a bend at its sharp
//! carries its panels' material into the zone.
//!
//! SH4 lays out rips, reliefs, torn ends and corners: each rip cuts its panels back and joins
//! its new edge to theirs by what the two do where they meet ([`EdgeFrom::Rip`]); a torn end
//! breaks at its closed-form corner, proved by Krawczyk's test, and is followed by cubic pieces
//! proved by the Hermite remainder; an end that follows the outlines, and a rip's edge that is
//! not a closed form, records its bound ([`Fit`]); slots, obrounds and corner reliefs are cut,
//! and one that cannot be is refused. Curves are crossed by pairs from a box tree, under a work
//! limit ([`CROSSING_WORK`]).
//!
//! SH6 adds a contour flange's surfaces, beads, tear slits and holes:
//!
//! - [`offset_contour`] moves a profile of lines and arcs a depth through the sheet, every joint
//!   a closed form, the material's side a [`ContourSide`]; a free-form piece is refused.
//! - [`BeadShape`] checks a [`Bead`] and gives its footprint, its crown and its 26 faces in its
//!   panel's frame; each crease is followed by cubic pieces from its closed form, proved within
//!   [`CREASE_TOL`] by the Hermite remainder, or the bead is refused.
//! - [`tear_slit`] is the cut a tear relief makes along a zone's end; [`same_circle`] whether two
//!   circles are one hole.
//! - [`drill_path`] is what a drill along a panel meets, and how far it has to go to come out of a
//!   slanted or a round rim with its whole width.
//! - [`hole_masses`] and [`flat_hole_masses`] are what a perforation field's holes take out of
//!   the part, bent with its bends; [`cut_holes`] which holes go through the solid.
//! - [`overlap_across`], [`shared_edge_ways`], [`zones_cross`] and [`zone_middle`] are how a
//!   flange laid out in a hole meets the pieces round it.
//! - [`JunctionLine`] is where two bends of a split edge meet: its slit and its relief notch.
//! - [`flat_beside`] and [`BendTangent::overruns`] tell that a bend or a hem would run into the bend
//!   beside it; [`slab_depths`], [`band_beside`] and [`cell_middles`] measure panels that lie on
//!   each other and what a cut takes of them.
//! - [`panel_cut`] and [`square_cut`] part a sheet by a plane into two sheets.
//!
//! [`certify_flat`] is the certified class of a development (the pin's `develop/flat.rs`): a
//! B-spline surface proved to lie flat on its knot cells, its Gaussian curvature's numerator
//! enclosing zero within the representation's rounding and no crease across a knot line.
//! [`develop_edge`] lays an edge's pcurve on such a surface into the flat (the pin's
//! `develop/edge.rs`): cubic Hermite spans from Taylor series of its speed and turning rate, each
//! proved within its bound, turned at knot corners and across knot lines. [`walk_face`] develops
//! a face's loops from one anchor, each edge from the pose the one before ends at and each loop's
//! closure proved (the pin's `develop/walk.rs`, with its bounds over parameter boxes from
//! `develop/patch.rs`); [`preimage`] folds a flat point back to the surface point it develops
//! from, within a proved bound and reach (the pin's `develop/inverse.rs`).
//!
//! [`fold`] places a development's panels and bends in space from one root per piece: each
//! panel's frame and the map between its flat and its surface ([`FoldedPanel`]), each bend's
//! wrap round its axis and its inverse ([`Bent`]), and how far each loop's closing bend misses
//! in space. Building the folded solid from them is a composition for a later layer.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod bead;
mod bend;
mod body_flat;
mod body_fold;
mod cells;
mod chart;
mod contour;
mod corner_tail;
mod cross;
mod develop;
mod face_chart;
mod flat_face;
mod fold;
mod folded;
pub mod hermite;
mod holes;
mod joint;
mod junction;
mod laid;
mod meet;
mod outline;
mod panel_drill;
mod perforation;
mod plane_cut;
mod refusal;
mod relief;
mod rigid;
mod rip;
mod room;
mod rule;
mod seg;
mod segment;
mod sheet;
mod slit;
mod spline_edge;
mod spline_flat;
mod spline_inverse;
mod spline_patch;
mod spline_walk;
mod surface;
#[cfg(test)]
mod test_surfaces;
mod uncertainty;

pub use bead::{
    ANGLE_MARGIN, Bead, BeadEnd, BeadFrom, BeadPart, BeadPiece, BeadRefusal, BeadSection,
    BeadShape, CREASE_TOL, CentreSide, CreaseWork, Crown, FormEdge, FormFace, FormSurface,
    HEIGHT_TOL, MAX_CREASE_PIECES, MIN_BEAD_RADIUS, MIN_BEND_RISE, MIN_CROWN, MIN_LENGTH,
    MIN_SLOPE, Skin, bead_flank_angle, bead_footprint,
};
pub use bend::{BendMap, JointFrame, Side};
pub use body_flat::{BodyFlat, FlattenError, FlattenRefusal, flatten, flatten_faces};
pub use body_fold::{FoldError, fold_region, fold_sew};
pub use chart::{Aim, Chart, Flat, Followed};
pub use contour::{CONTOUR_TOL, ContourRefusal, ContourSide, PARALLEL_TOL, offset_contour};
pub use corner_tail::{
    CornerTailEdit, CornerTailParent, CornerTailRefusal, MAX_PARENTS, ParentPart, Parents,
    SetBackRefusal, TAIL_PARALLEL, TAIL_TOL, retarget_corner_tail,
    retarget_corner_tail_with_history, set_back_past, set_back_past_with_history,
};
pub use develop::{
    CROSSING_WORK, Development, EDGE_TOL, EdgeFrom, Fit, FitBound, Fitted, FlatPanel, Mismatch,
    PIECE_GAP, REACH_TOL, Trim, Zone, develop,
};
pub use face_chart::{ChartRefusal, FaceChart};
pub use flat_face::{
    FaceRefusal, FlatEdge, FlatFace, UvPiece, along, develop_certified_face, develop_face,
    same_image,
};
pub use fold::{ACROSS_TOL, Bent, Fold, FoldedPanel, Unwrapped, fold};
pub use folded::{FoldRefusal, FoldedEdge, FoldedFace, flat_frame, fold_face, fold_point};
pub use holes::{Circle, same_circle};
pub use joint::{
    Anchor, Bend, BendSide, Corner, CornerRelief, Cut, Datum, Joint, JointKind, LAP_ALONG_TOL, Lap,
    Relief, Rip, Tail, ZoneEnds,
};
pub use junction::{JunctionLine, NotchEnd, NotchRefusal, flange_reach, slit_strip};
pub use laid::{AxisSide, Laid, TangentRefusal, tangent_cylinder, tangent_plane};
pub use meet::{
    MeetRefusal, Overrun, SharedEdges, overlap_across, shared_edge_ways, zone_middle, zones_cross,
};
pub use outline::{Outline, OutlineError, OutlineFault};
pub use panel_drill::{
    DrillEnd, DrillMeets, DrillPath, DrillStretch, NoDrillPath, PanelDrill, drill_path,
};
pub use perforation::{
    CutHole, FieldCut, FieldHole, HOLE_WORK, HoleBend, HoleMass, HoleRefusal, TOUCH, Tensor3,
    cut_holes, flat_hole_masses, hole_masses,
};
pub use plane_cut::{PanelCut, SquareCut, panel_cut, square_cut};
pub use refusal::{
    JointRefusal, PanelRefusal, Refusal, RuleRefusal, SheetCause, SheetDefect, SheetError,
};
pub use rigid::{FRAME_TOL, Rigid2, Rigid3};
pub use room::{BendTangent, band_beside, cell_middles, flat_beside, slab_depths};
pub use rule::{BendRule, RollNeutral};
pub use seg::{
    ARC_RADIUS_TOL, MAX_BEZIER_DEGREE, Measure, Seg, SegFault, SegMeasure, check_segment,
};
pub use sheet::{JointId, MAX_JOINTS, MAX_PANELS, PanelId, Sheet, SheetParts};
pub use slit::{MIN_REACH, ON_END, tear_slit};
pub use spline_edge::{
    DevelopedEdge, EdgeOn, EdgeRefusal, EndFrame, FlatSpan, Pose, develop_edge, read_edge, turn,
};
pub use spline_flat::{FlatRefusal, LINE_LEVELS, STORED_ROUNDINGS, SplineFlat, certify_flat};
pub use spline_inverse::{INVERSE_STEPS, InverseRefusal, Preimage, preimage};
pub use spline_patch::Unproved;
pub use spline_walk::{Stand, WalkRefusal, WalkedFace, WalkedLoop, walk_face};
pub use surface::{Material, Panel, Surface};
pub use uncertainty::{LaidRefusal, Uncertainty, moved_pcurve};
