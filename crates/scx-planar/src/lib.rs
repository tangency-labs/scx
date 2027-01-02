// Written for solidcorex. Apache-2.0.
//! solidcorex layer 2: planar profiles of lines, circular arcs, ellipse arcs and cubics
//! (research 72 §4, 78 `TA3b`).
//!
//! - [`Segment`]: a line or an arc between two given points, or a whole circle (a loop
//!   on its own); an ellipse arc or a cubic Bézier, which a region takes (closure,
//!   contacts and winding by subdivision) and the offset, the Boolean and the join refuse
//!   by name;
//! - [`Region::new`]: an outer loop and holes, validated once: closed within the
//!   resolution, no two segments crossing or touching away from a shared joint, holes
//!   inside the outer loop and apart; the outer loop is made counter-clockwise and the
//!   holes clockwise;
//! - [`Loop`]: a closed loop of a region, with its signed area;
//! - [`eroded`]: regions with their parts narrower than a width worn away, as the common part
//!   of nine moved copies ([`eroding_copies`]);
//! - [`Region::classify`]: a point inside, outside or on the boundary, by winding number;
//! - [`PlanarError`]: the one cause a profile is refused for;
//! - [`polyline_crossings`], [`polyline_closest`], [`tangent_segment_circle`] and
//!   [`tangent_circles`]: the pin's 2-D helpers (research 74 §1.3, BW9);
//! - [`crossings`]: every meet of two bounded lines or conic arcs, with multiplicity, and
//!   their shared stretches, certified (research 74 §31);
//! - [`offset`]: a region's loops moved by a draft ([`Draft`], [`Corner`]) up to their
//!   first event ([`Event`]), with the apex and ridge closings named (research 78 §5);
//! - [`Seg2`] and [`Loop2`]: loose profile pieces, and [`loop_circle`], [`loop_ellipse`] and
//!   [`conic_ellipse`], which recognise a circle or ellipse in them (research 79 DX8);
//! - [`join`] and [`simplify`]: loose pieces chained where their ends lie within the
//!   resolution, each join reported with its gap, and runs of lines thinned within a stated
//!   distance (research 79 DX9);
//! - [`find_profiles`]: the closed regions a drawing's lines and arcs bound, built on the
//!   Boolean's arrangement and [`join`] (research 79 `SK3d`);
//! - [`walls_apart`] and [`smooth_joint`]: the certificate a taper of general segments
//!   needs that no two moved segments meet (research 78 `TA3b`);
//! - [`fill`]: a channel between two walls filled and closed by a flat, convex, blended or
//!   concave face, as a validated region (research 88 PT34);
//! - [`bridge`]: the line touching two walls (a line or an arc each) from one side, and the walls
//!   cut back to it, ready for [`fill`] (#18500);
//! - [`wire3d`]: the planar loops 3-D sketch wires close in planes of their own, and the round
//!   of a corner between two 3-D lines (research 88 PT40);
//! - [`spline`]: sketch splines through fit points or over control points, open or closed,
//!   as exact Bézier pieces (research 88 PT26);
//! - [`control_spline`]: sketch control splines as clamped NURBS curves: their checks, a fit
//!   as compact certified controls split to a limit, and the certified extent of a linear
//!   one (research 88 R10K3);
//! - [`plane_relation`], [`project_points`], [`project_ellipse`], [`coalesce_linear`],
//!   [`circle_plane`], [`project_control`], [`project_fit`], [`project_arcs`] and
//!   [`classify_pieces`]: projecting sketch geometry onto another sketch plane, with the
//!   pin's fixed sketch tolerances (research 86 IN3, research 88 R10K2).
//! - [`sketch_geom`]: what a sketch's dimensions and tools read off lines and circles: the
//!   side of a click, the gap to a circle's near or far edge, and a loop's ends put onto an axis
//!   (PF5069);
//! - [`loop_corner`]: where a loop's moved arcs and lines meet again at a corner, and what closes
//!   one that opens; [`rolling_circle`]: where a circle rolled along a closed path cuts into the
//!   curve it traces; [`circle_points`]: which points place a circle or a line best (PF5074);
//! - [`meeting_sine`]: how steeply a line through a point meets a straight segment;
//! - [`stretches_left`]: what is left of a straight side when segments on its line are taken out.
//!
//! Every decision is exact or certified: lines by the exact orientation sign, arcs by
//! intervals rounded outward over the band of radii an arc's two ends allow. There is no
//! fixed epsilon: the one length is the caller's resolution.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod arc_conversion;
mod boolean;
mod bounds;
pub mod bridge;
mod buffer;
pub mod cell_grid;
mod cert;
pub mod circle_points;
mod clearance;
mod collapse;
mod contact;
pub mod control_spline;
mod cross;
mod curve_regions;
mod drawn;
mod drawn_lines;
mod drawn_touches;
mod ellipse_arc;
mod erode;
pub mod error;
pub mod fill;
mod fit;
mod general;
mod join;
pub mod line_split;
pub mod loop_corner;
mod loop_crossing;
pub mod loop_lines;
mod loop_offset;
mod loose;
mod meeting_sine;
mod nurbs_segments;
mod offset;
mod own_crossing;
mod pinch;
mod placement;
pub mod point_identity;
mod polyline;
mod profiles;
mod reach;
mod recognition;
mod region;
pub mod rolling_circle;
mod run;
mod segment;
mod segment_closest;
mod segment_curve;
mod segment_measure;
mod segment_piece;
mod segment_point;
pub mod sketch_geom;
mod sketch_projection;
mod slab_fill;
mod sources;
pub mod spline;
mod stack;
mod stretches;
pub mod tidy;
mod touch_gap;
mod touch_split;
mod transform;
mod winding;
pub mod wire3d;

pub use arc_conversion::{
    BulgeError, EllipseSupport, MAX_PATH_ITEMS, PathCause, PathRefusal, PathShape, PathStyle,
    PieceRef, PlanarPath, Quantity, ScalarEncoding, Vertex, admit_path, admit_piece,
    arc_fields_finite, axis_nonzero, bulge_arc, bulged_edge_points, distinct_degrees,
    ellipse_support, exact_piece, finite_degrees, finite_span, path_shapes, recognized_path,
};
pub use boolean::{
    Atom, Bbox, CHORDED, RegionBooleanError, RegionOp, RegionPiece, SegmentSource, Sources,
    boolean, boolean_chorded, boolean_with_sources, boolean_with_sources_points, line_continues,
    point_on, regions_overlap,
};
pub use bounds::{
    Bounds, BoundsCause, BoundsRefusal, bulged_bounds, ellipse_bounds, point_bounds,
    segment_control_box_dist2, supporting_circle,
};
pub use buffer::{BufferError, buffer};
pub use clearance::{APART_BUDGET, Inradius, MAX_APART_REGIONS, regions_apart};
pub use collapse::{is_short, without_short};
pub use cross::{
    CrossError, Crossings, Curve2, Meet, Overlap, Pending, Which, crossings, crossings_under,
};
pub use curve_regions::{
    CurveRegion, CurveRegions, CurveRegionsError, region_of_curves, regions_in_frame,
    regions_in_frame_paid,
};
pub use drawn::{Drawn, LobeJoint, LobeRay};
pub use drawn_lines::{LineEnd, LinedStep, LinedWalks, LinesFault, MAX_LINE_PAIRS, outline_region};
pub use ellipse_arc::{EllipseArc2, EllipseArcError};
pub use erode::{ErodeError, Eroded, eroded, eroding_copies};
pub use error::{Degenerate, LoopId, PlanarError, SegmentRef};
pub use fit::{FitError, FitOptions, Fitted, FittedPath, fit_path, fit_piece};
pub use general::conic_share_lift;
pub use general::{
    Clearance, CornerCut, EllipseRun, MovedCrossing, MovedLine, moved_crossing, one_wall_across,
    one_wall_over_cut, smooth_joint, smooth_joint_moved, surely_one_curve, walls_apart,
    walls_apart_cut,
};
pub use join::{
    Chain, EndRef, Join, JoinError, Joined, Member, PieceEnd, Simplified, join, simplify,
};
pub use loop_crossing::{LoopCrossing, loop_crossing, loop_crossing_wider};
pub use loop_offset::{LoopOffsetError, offset_loop};
pub use loose::LooseFault;
pub use meeting_sine::meeting_sine;
pub use nurbs_segments::{NurbsSegmentsError, nurbs_segments};
pub use offset::{
    Above, Corner, Draft, Event, EventKind, Joint, JointPlan, Offset, OffsetError, PastError,
    PieceCarrier, PlanPiece, PlanRef, PlanRing, Section, offset, offset_charged, offset_within,
};
pub use placement::{
    LoopPlacement, MAX_PIECES as MAX_PLACEMENT_PIECES, PlacementError, carrier_crossings,
    loop_nearest, placement,
};
pub use polyline::{
    PolylineClosest, PolylineCrossings, PolylineError, PolylineMeet, PolylineOverlap,
    polyline_closest, polyline_crossings, tangent_circles, tangent_segment_circle,
};
pub use profiles::{Profile, Profiles, ProfilesError, find_profiles};
pub use reach::{ReachError, reach_lower, reach_lower_along};
pub use recognition::{
    DirectedEllipseArc, LoopCircle, LoopEllipse, conic_ellipse, loop_circle, loop_ellipse,
};
pub use region::{
    InnerLine, Loop, Place, Polycurve, Region, loops_hold, separation_error, touching_pairs,
};
pub use scx_num::frame::Sense;
pub use scx_profile::{
    Bezier, H2, Loop2, MAX_BEZIER_CTRL, MAX_BEZIER_DEGREE, MAX_EXTENT_PIECES, ProfileError,
    Region2, Seg2, SketchPlane, simple_loops,
};
pub use segment::{
    ConicPieces, MAX_DERIVATIVE_ORDER, MIN_CONIC_WEIGHT, Moved, STRAIGHT_ULPS, Segment,
    SegmentKind, circle_point, seam_axes, seam_axis,
};
pub use segment_measure::MAX_POLYLINE_PIECES;
pub use segment_point::SegmentPoints;
pub use sketch_projection::{
    COLLAPSE, ControlSpline, EDGE_WORK, MIN_LENGTH, PARALLEL, PlaneRelation, SketchImage,
    SketchPiece, SketchProjectionError, circle_edge, circle_plane, classify_control,
    classify_control_at_plane, classify_pieces, coalesce_linear, cylinder_projection, edge_segment,
    edge_segments, end_tangent_circle, has_parallel_projection, line_or_point, one_arc_chain,
    plane_relation, project_arcs, project_beziers, project_control, project_edge_curve,
    project_ellipse, project_fit, project_full_ellipse, project_points, projection_scale,
    read_in_plane, sketch_cubic, split_spline_at,
};
pub use slab_fill::{MAX_SLAB_EDGES, SlabFillError};
pub use sources::{GivenPiece, SourceMap};
pub use stack::{Directed, Stack, StackCorner, StackSource};
pub use stretches::stretches_left;
pub use transform::{
    chord_coordinates, scale_point, scale_value, scaled_axis, scaled_positive, transform_anchor,
    transformed_point,
};
pub use winding::{
    orientation as loop_orientation, signed_area as loop_signed_area, winding as loop_winding,
    winding_paid as loop_winding_paid,
};
