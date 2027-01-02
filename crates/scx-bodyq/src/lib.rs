// Written for solidcorex. Apache-2.0.
//! Queries of a finished body: which region a point lies in, or which face, edge or vertex
//! it lies on (research 72 §3, as ruled in §12.4 row 2).
//!
//! [`classify_point`] answers [`PointClass::In`] a region or [`PointClass::On`] a boundary
//! entity. There is no `Unknown`: a point that cannot be decided is a [`BodyqError`] with a
//! cause. Callers that want material ask `body.region(r).is_solid()`.
//!
//! **The method** (72 §12.4 row 2), in three steps, each a closed form on analytic
//! geometry:
//!
//! 1. **On.** The point is `On` an entity within coincidence of it (`scx_num::units::
//!    coincident` of the body's resolution and the entity's accuracy): a vertex, else an
//!    edge, else a face whose foot's uv is `Inside` it. The lowest dimension wins, then the
//!    lowest id. A foot whose uv is only `Near` the face's boundary, with no edge within
//!    coincidence, is not `On` (72 §12.4 row 2).
//! 2. **Nearest clean hit.** Rays from the point along the fixed table [`RAYS`], each to
//!    the body box's far side. The first ray whose nearest hit is *clean* decides: the
//!    point lies in the region on the side of the hit face that faces the ray's start, and a
//!    ray with no hit leaves the body, so the point is in the outside region. A hit is clean
//!    when it is a [`Contact::Crossing`](scx_surface::Contact) whose uv is `Inside` the face
//!    (not `Near`), farther than coincidence from the point, with no other hit, no overlap
//!    and no edge or vertex of the body within coincidence of the ray up to coincidence past
//!    it. The last rule catches a ray through an edge that both faces' uv tests place just
//!    outside.
//! 3. **Nearest boundary point.** When no ray is clean, the nearest point of the boundary
//!    decides, found by closed-form projection onto the faces, edges and vertices the box
//!    tree names near the point: at a face's foot the face's side, at an edge or a vertex
//!    the side of the angle-weighted pseudonormal of the faces round it.
//!
//! **Reads only.** The body is `&Brep`. The cells it reads (the box tree, each face's
//! boundary tree) are filled on first read by `scx-brep`; the work charged to the budget
//! does not depend on whether they were warm.
//!
//! **Deterministic.** Faces are visited in id order (along a ray, by where the ray enters
//! their boxes, then id) and rays in table order, so the same
//! body and point give the same answer and the same work. The answer does not depend on
//! which clean ray decides: any clean ray gives the same region (a test checks every one).
//!
//! **Sides at a meeting** (72 §3.5 BQ2, §14.27). [`sides_along`] says which of the other
//! body's regions a face lies in on each side of a curve where a face of the other body
//! meets it, and [`side_at_touch`] round a point where the two touch: the Boolean's seeds
//! (BO4). Both read the two surfaces' normals and curvatures at the meeting (see
//! the note on [`sides_along`]).
//!
//! **Across an edge** (research 74 §25). [`tangent_all_along`] proves or refutes that the
//! faces across an edge meet within an angle at every point; [`continuity`] proves the
//! order of contact (G0 to G4) and, apart from it, measures the drops; [`seam_stations`] gives
//! those drops station by station along the edge; [`join`] answers what a display needs of
//! an edge (tangent, smooth, crease), refuting G1 at the stations before any proof. The proofs enclose each
//! face's normal field along the edge curve with Taylor models, splitting the curve as the
//! proof needs under one budget.
//!
//! **Combs, curvature, seams and chains** (research 74 §52). [`edge_comb`] and [`iso_comb`] give
//! the curvature vectors a comb is drawn from, [`principal_curvatures`] a face's at a point,
//! [`sheet_seams`] where separate sheets meet and the order of contact proved along each seam,
//! [`tangent_face_chain_ordered`] the faces joined across smooth edges, and
//! [`tangent_edge_chain`] and [`curve_chain`] the edges a pick runs on into, and
//! [`edges_across_openings`] the piece it goes on in past a hole that splits it.
//!
//! **Picking and stored references** (research 74 §44). [`pick_at`] returns every face, edge
//! or vertex within an aperture of each point, sorted by (distance, id); [`still_names`] says
//! which entities of a body descend, by the edits' [`Changes`](scx_brep::Changes), from stored
//! references, and which of them carry the stored point. [`pick_by_points`] chooses among
//! [`pick_at`]'s candidates by the pin's rule: the nearest within the tolerance, a typed miss
//! when none is or two are as near, each entity once in the order its first point picked it.
//!
//! **Picking along a ray** (research 74 §51). [`pick`] returns every face, edge or vertex within an
//! aperture of a ray, sorted by (depth, id), as [`pick_at`] does for points.
//!
//! **One surface** (research 74 §46). [`faces_on_one_surface`] grows a set of faces across the
//! edges where the faces are proved to lie on one surface (equal; planes within the
//! resolution by `scx_surface::plane_bound`, ST5's proof; other pairs by the drop grid,
//! [`face_covers`], Sampled), with the reason each other edge
//! stopped it; every face grown is also proved on its seed's surface (research 74 §49), so a
//! chain of planes that drifts is not grown through.
//!
//! **Vertex joints and wall geometry** (research 74 §34, BW11). [`leaving`], [`turn_at`],
//! [`convex_at`] and [`joint_turn`] read a joint of edges at a vertex; [`convex_along`] proves
//! an edge's side over all of it (research 74 §87), and [`descent_along`] that a face goes down
//! from an edge over the part of it in a box; [`opens_under_half_turn`] reads that side for two of the
//! faces at an edge of more. [`facing_planes`],
//! [`facing_cylinders`], [`wall_holds`], [`planes_meeting`], [`move_edge_onto_line`],
//! [`wall_frame`] and the cap tests are the closed forms of a thin wall's mid-sheet, each
//! comparing against the [`Near`] it is given (a coincidence held over a reach) instead of a
//! fixed angle or length. [`face_surface`] views a face's surface, and the round-face family
//! ([`past_end`], [`stands_over`], [`beside_clear`], [`whole_band`], [`extent_in`],
//! [`grow_block`]) reads a body about a seat through probes the caller answers.
//!
//! **Contact** (research 74 §2.3, as built in §48). [`contact`] brackets the gap between
//! two bodies' boundaries with a witness, and says whether their interiors overlap;
//! [`faces_contact`] brackets it over chosen faces, and [`curve_contact`] the gap from a
//! curve to chosen faces and edges (the pin's curve probe of `closest_to_members`). One
//! best-first search over pairs of face tree nodes, uv cells and edge or curve pieces,
//! under a budget. [`nearest_places`] lists every place where chosen faces of two bodies are nearest,
//! proved complete within a reach, and [`NearestPlaces::rate`] how fast the gap changes when one of the
//! bodies moves a little.
//!
//! **First contact.** [`first_contact`] finds where a body that is shifted, turned or driven as a
//! screw first comes within a clearance of another one, or proves the whole way clear: over spans of
//! the way and not at positions, so no thin obstacle is jumped.
//!
//! **First contact.** [`first_contact`] finds where a body that is shifted, turned or driven as a
//! screw first comes within a clearance of another one, or proves the whole way clear: over spans of
//! the way and not at positions, so no thin obstacle is jumped.
//!
//! **Thin places** (research 74 Q4, as built in §56). [`thin_places`] lists the pairs of a
//! body's faces, sharing no edge or vertex, that come closer than a length, each with
//! [`faces_contact`]'s bracket and whether material or air lies between.
//!
//! **Hole spacing** (#23124). [`spacing`] reads round items' centres across their shared axis
//! as a row or a bolt circle and gives the order, the gaps, the span, the pitch and the odd
//! gaps; the app picks the items.
//!
//! **Rise in a column** (row `LP3-B`). [`face_rise`] reads how far a face rises along an axis
//! inside a cylinder about it, and [`material_reentry`] where material comes back above a
//! point after air: the pin's `face_rise`, Sampled.
//!
//! **Wall scan** (#26292, Weldments end-plate mating). [`wall_scan`] reads whether a plate
//! can sit flat on a face and what a bolt hole square to it passes through, by rays along the
//! face's inward normal: the pin's `wall_scan`, ported whole on [`pick`] and the face reads.
//!
//! **Range along a direction.** [`face_range_along`] is a certified interval of `d . p` over a
//! face (its surface's interval range met with its box), for proofs that a face, a lump or a
//! body lies on one side of a plane.
//!
//! **Greatest angle about an axis** (PF12526). [`greatest_angle`] says how far round an axis a body
//! reaches, counted from a half plane by the right-hand rule: a proved bound on the exact edges and
//! faces, for a feature that is turned until it meets the body.
//!
//! **Either side of a plane.** [`meet_at_rims_on_a_plane`] proves that two curved faces lie on
//! either side of a plane both have a rim on, or of a surface near a plane through the rim they share,
//! so that they meet nowhere but beside those rims, and
//! [`rims_show`] that the rims show every place where they do.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod across_opening;
mod along;
mod betti;
mod boundary_ends;
mod cap;
mod chamfer_shape;
mod classify;
mod clear_point;
mod comb;
mod contact;
mod continuity;
mod convex_along;
mod crease;
mod curvature;
mod cylinder_extent;
mod cylinder_wall;
mod edge_beside;
mod edge_chain;
mod edge_contacts;
mod edge_end;
mod edge_projection;
mod edge_samples;
mod either_side;
mod error;
mod face_chain;
mod face_chart;
mod face_gap;
mod face_pair;
mod face_surface;
mod flush;
mod form;
mod geom;
mod greatest_angle;
mod hidden_join;
mod iso_line;
mod joint;
mod measure;
mod mid_joint;
mod mid_sheet;
pub mod native_face;
mod near;
mod net_use;
mod offset_wall;
mod on;
mod one_surface;
mod outline_cuts;
mod pencil;
mod pick;
mod pick_at;
mod pick_points;
mod planes_flush;
mod project;
mod pull_side;
mod range_along;
mod rays;
mod reach;
mod reads;
mod recognize;
mod rise;
mod round_face;
mod round_joint;
mod runs_on;
mod seam;
mod section_nearest;
mod section_rates;
mod sheet_seam;
mod shell_side;
mod side;
mod spacing;
mod stationary;
mod still;
mod straight;
mod tangent;
mod tangent_sampled;
mod thin;
mod tight;
mod trimmed_face;
mod tube;
mod twin;
mod wall_read;

// The shared test helpers (`tests/common`, also read by this crate's unit tests) name the crate.
#[cfg(test)]
extern crate self as scx_bodyq;
mod wall_scan;
mod walls;

pub use across_opening::{
    EdgeOpenings, EndOpening, NoOpenEnds, NotAcross, OpeningWall, PastEnd, edges_across_openings,
    edges_across_openings_as_stored,
};
pub use betti::{Betti, betti};
pub use boundary_ends::{cylinder_generator_meets_faces, face_boundary_ends};
pub use cap::{
    Lies, PlaneAt, PrismCut, PrismPart, Reach, curve_lies_on_face, is_face_on_plane,
    is_point_on_plane, is_square_plane_at_height, prism_part,
};
pub use chamfer_shape::{
    ChamferSection, ChamferShape, ChamferShapes, ChamferSide, NARROW, StripShape, Unclear, WIDE,
    chamfer_shape,
};
pub use classify::{
    PointClass, classify_point, classify_point_sampled, classify_point_under,
    classify_witness_sampled, classify_witness_under, edge_or_vertex_at, ray_region_sampled,
};
pub use clear_point::face_point_clear_of_edges;
pub use comb::{Running, Tooth, comb_edge_near, edge_comb, edge_middle, iso_comb};
/// The rounds alone, for tests that compare the whole sampled search with them (row PF6542).
#[doc(hidden)]
pub use contact::faces_nearest_by_rounds;
pub use contact::{
    BoundaryGap, Contact, ContactError, CurveGap, CurveWitness, Foot, GapRate, Interiors, NearSeed,
    NearestPlaces, Place, RateBracket, Reached, Run, RunSide, Seeds, SmallMotion, SomePlaces,
    Spread, Witness, contact, curve_contact, faces_contact, faces_nearest, nearest_places,
};
// (a search of its own, over a whole motion)
pub use contact::{FirstContact, Passing, Travel, first_contact};
pub use continuity::{
    Continuity, ContinuityTolerances, Join, JoinTolerances, Limit, Measured, Order, Station,
    continuity, join, seam_stations,
};
pub use convex_along::{ConvexAlong, Descent, convex_along, descent_along, opens_under_half_turn};
pub use crease::{CreaseTurns, crease_closings, crease_turns, cylinders_touch};
pub use curvature::{Principal, principal_curvatures};
pub use cylinder_extent::{CylinderExtent, cylinder_extent};
pub use cylinder_wall::{
    WallFrame, Wave, Wrap, angle_about, circle_round_axis, ellipse_on_wall, height_along,
    line_along_axis, wall_frame,
};
pub use edge_beside::{EdgeBeside, edge_beside};
pub use edge_chain::{ChainAngles, ChainWalk, EdgeChain, curve_chain, tangent_edge_chain};
pub use edge_contacts::{
    ContactKind, EdgeContact, EdgeOnFace, FacePlane, FlushArcs, FlushEdges, OpenStretch, RunArc,
    SideArc, SideEdge, contacts, edges_on_faces, flush_arcs, flush_edges, open_stretches,
    open_stretches_among, side_arcs, side_edges,
};
pub use edge_end::{EdgeEnd, MAX_PICK_TOLERANCE, edge_end};
pub use edge_projection::{
    circle_edge_projection, cylinder_edge_projection, edge_has_parallel_projection,
    end_tangent_circle_projection, project_edges, projected_edge,
};
pub use edge_samples::{EDGE_SAMPLES_MAX, edge_samples};
pub use either_side::{
    EdgeLies, RimsKnown, RimsShow, SpanOf, meet_at_rims_on_a_plane, reads_rims_on, rims_as_drawn,
    rims_show, rims_show_with_span,
};
pub use error::{
    BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported, SplineDistanceUnsupported,
};
pub use face_chain::{Doubt, FaceChain, Undecided, tangent_face_chain_ordered};
pub use face_chart::{chart_parameters, rectangular_trim, supports_opposed};
pub use face_gap::{FaceGap, face_surface_gap};
pub use face_pair::{
    Apart, CylinderFace, Directions, DraftedPlanes, Facing, FacingCylinders, FacingPlanes,
    OutwardPlane, axial_range_in, cylinder_face, drafted_planes, facing_cylinders, facing_planes,
    material_toward_axis, outward_plane, round_directions, wall_steps,
};
pub use face_surface::{Closest, FaceSurface, face_surface};
pub use flush::{Chart, Flush, FlushContact, FlushDoubt, Unsettled, flush_contact};
pub use greatest_angle::{AngleReached, TurnFrom, greatest_angle};
pub use hidden_join::{Shown, hidden_join};
pub use iso_line::{IsoGridLine, IsoPiece, MAX_ISO_COUNT, iso_grid, iso_pieces, iso_through};
pub use joint::{
    Convexity, FrameMoved, Leaving, Missing, OddEdge, PastCorner, RadialSector, Turn, convex_at,
    convex_at_metered, convex_at_param, convex_mid, frame_moved, joint_turn, leaving, odd_edge,
    past_corner, pose_moved, radial_sector, turn_at,
};
pub use measure::{
    AxisSpan, ClassifiedPoint, EDGE_POINTS_MAX, MaterialSides, NormalFace, SQUARE_TILT,
    SquareFaceLevel, classify_with_normals, coaxial_overlap, distance_across_surface, edge_points,
    face_normal_at, face_normal_at_corner, face_plane_normal, face_plane_within, face_sketch_plane,
    face_square_level, levels_along, material_sides_at,
};
pub use mid_joint::{
    JointLine, Line3, Meeting, MoveLimits, MoveWithin, Moved, PlanesAngle, SheetOnPlane,
    SheetsMeeting, SideLine, WallsMeet, joint_lines, move_edge_onto_line,
    move_edge_onto_line_within, planes_angle, planes_meeting, polygon_sides_along,
    polygon_sides_on_line,
};
pub use mid_sheet::{Holds, Wall, from_frame, in_frame, onto_plane, polygon_area, wall_holds};
pub use offset_wall::{Revolution, mid_revolution, wall_mid_revolution};
pub use one_surface::{
    NotCrossed, NotOneSurface, OneSurface, Stopped, face_covers, face_covers_grown,
    faces_on_one_surface,
};
pub use outline_cuts::outline_cuts;
pub use pencil::{Clearance, PENCIL_PARALLEL, faces_clear_of_cylinder};
pub use pick::{RayPicked, pick, pick_first};
pub use pick_at::{Picked, pick_at};
pub use pick_points::{PickRule, PointPicks, Tie, apart as pick_apart, pick_by_points};
pub use planes_flush::{faces_flush_with, planes_flush};
pub use project::{OnFace, STEPS, project_curve_onto_body};
pub use pull_side::{
    Catch, Lie, NormalsPast, OnPullPlane, Pull, PullFacts, TangentFace, Unresolved, UnresolvedFace,
    faces_on_pull_plane, normals_past, pull_side_facts,
};
pub use range_along::{box_along, face_heights, face_range_along, round_range_along};
pub use rays::RAYS;
pub use reach::Near;
pub use reads::{
    EdgeClosest, EdgePoint, FaceUv, LineHit, LineMeets, Nearest, ParallelTurnError, class_material,
    classified_material, closest_to_point, closest_to_points, edge_at, edge_closest_point,
    edge_curve_closest_point, edge_distance, face_contains, face_contains_except,
    face_contains_paid, face_interior, face_line_hits, face_line_meets, face_line_nearest,
    face_normal_angle, face_uv, faces_against, faces_at, outward_normal, outward_normal_near,
    point_on_face, point_within_face_outline, rim_edges, trim_segments, turn_to_parallel,
};
pub use recognize::{
    Bore, Equivalence, Layer, Lone, NotPrism, Options as StackOptions, Piece, PrismSection,
    Recognition, RoundFeature, Slot, Stack, Stacks, Why, bores, hole_stacks, like_features,
    prism_equivalent, prism_section, prism_section_charged, stack_bores,
};
pub use rise::{Rise, face_rise, material_reentry};
pub use round_face::{
    BESIDE, Band, End, Extent, GrowBlock, Inward, Met, Probe, RIDGE, SAME_SIZE, SLOPE_TIE,
    SeatFrame, band_faces, beside_clear, extent, extent_in, far_end, grow_block, into_seat,
    past_end, stands_over, whole_band,
};
pub use round_joint::{
    CircleJoints, Conic2, Coverage, Ellipse3, JointBands, JointCircle, PlaneCylinder,
    along_axis_to_plane, area_left, band_coverage, circle_joint_bands, circle_off_plane,
    circle_on_plane, ellipse_in_frame, join_on_circles, onto_cylinder, plane_meets_cylinder,
};
pub use runs_on::{AtEdge, Partner, partners};
pub use section_nearest::{
    SectionNearest, SurfacePair, faces_nearest_in_section, nearest_in_plane,
};
pub use sheet_seam::{SheetMeet, SheetSeam, SheetSeams, sheet_seams};
pub use shell_side::{Outside, ShellSide, beyond_shell, outside_of_shell, shell_box, shell_side};
pub use side::{Along, Sides, side_at_touch, sides_along};
pub use spacing::{MAX_ITEMS, Pattern, PitchCircle, Spacing, spacing};
pub use stationary::{
    SplineDistanceTermination, TrimmedSplineDistance, excludes_interior_minimum,
    trimmed_spline_distance,
};
pub use still::{Standing, Step, Stored, descendants, still_names};
pub use straight::{
    FaceRun, Straight, StraightBy, StraightCandidates, edge_inward, face_run, face_straying,
    inside, straight_candidates, straight_direction,
};
pub use tangent::{
    Image, Tangency, rounding_turn, tangent_all_along, tangent_as_stored, tangent_between,
};
pub use tangent_sampled::{
    STATIONS as TANGENT_STATIONS, SampledJoin, join_sampled, proof_reads, tangent_sampled,
};
pub use thin::{Across, Cut, ThinError, ThinPlace, Under, thin_places};
pub use tight::{
    TightBox, tight_body_box, tight_body_boxes, tight_box, tight_box_charged, tight_boxes,
    tight_boxes_charged,
};
pub use trimmed_face::{BOUNDARY_SAMPLES, FaceSample, TrimmedFace, trimmed_face};
pub use tube::{MAX_TUBE_HALVINGS, MAX_TUBE_PIECES, TubeRegularity, tube_regularity};
pub use twin::{Kept, Twin, TwinError, nurbs_image, nurbs_twin, nurbs_twin_of};
pub use wall_read::{
    Ball, CLEAR_BALLS, COARSE, EDGE_POINTS, GRID, MAX_BALL_STEPS, MAX_EDGE_POINTS, MAX_FIELD,
    OffsetWall, Relation, SQUARE_SINE, Side, SideReading, WallLimits, WallReading,
    analytic_thickness, ball_clear_of, boundary_edges, face_edge_points, kept_bound_proved,
    medial_ball, offset_relation, offset_sheet_bound, offset_wall_holds, offset_walls,
    on_face_within, read_wall, sheet_offset_bound, wall_candidates, wall_side,
};
pub use wall_scan::{
    TAPER_COS, WALL_LINE_TOLERANCE, WALL_MAX_FACES, WALL_MAX_LINES, WALL_MAX_POINTS,
    WALL_MAX_REACH, WallQuery, WallRun, WallScan, WallVerdict, wall_scan,
};
pub use walls::{Draft, MOST_DRAFT, walls_draft};

#[cfg(test)]
mod tests;
