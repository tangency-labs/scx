// Written for solidcorex. Apache-2.0.
//! solidcorex layer 3: the analytic surface kinds, in closed form (research 63 §4).
//!
//! - [`Plane`], [`Cylinder`], [`Cone`], [`Sphere`] and [`Torus`]: small value types holding a
//!   [`Frame`](scx_num::frame::Frame), their sizes and (except the plane) a
//!   [`Sense`](scx_num::frame::Sense), with private fields; validated once when built, with a
//!   [`SurfaceError`] that has a kind. They carry no NURB (63 §4.2).
//! - Each has `point`, `eval` (any [`Ring`](scx_num::ring::Ring): `f64`, intervals, Taylor
//!   models), `eval_many`, `jet::<D>` (true partials, an [`Approach`](scx_nurbs::Approach) per
//!   direction at a break), `normal`, `domain`, and `to_step` / `from_step`. The cone and
//!   sphere have poles ([`Pole`]). The sphere is smooth at its poles, so every kind but the
//!   cone has a normal everywhere and returns it directly; the cone's is `None` at its apex.
//! - [`Surface`]: every kind as one value (the five, and a NURBS surface and a
//!   [`Procedural`] behind an `Arc`), dispatched by `match` with the kind's bits (63 §4.7).
//! - [`Procedural`]: a generator revolved ([`Revolution`]), extruded ([`Extrusion`]) or
//!   swept by a screw ([`Sweep`], [`Motion::Screw`], [`Screw`], [`RadialLaw`]) or along a
//!   path in its rotation-minimising frame ([`Motion::Path`], [`PathMotion`]), its
//!   [`Definition`] evaluated in closed form and its net built once, within a stated bound:
//!   the rounding, and for a sweep the certified gap of its net (research 75 §13.27, §13.29;
//!   77 `PK3b`), a path sweep's possibly past its aim ([`NetProof`]).
//! - [`frames`]: `MK7a`'s stations of a path of lines, arcs and helices, the rotation-minimising
//!   frame in closed form (research 75 `MK7a`), read by the path sweep and by `scx-make`;
//!   along a NURBS trajectory the carried frame, its rate and the cross tangent (R10K6).
//! - [`spine_skin`]: profiles placed on a spine's frames and skinned, with the spine's
//!   derivatives at the ends or every profile (R10K5).
//! - [`skinned`]: the pin's skinned surface through sections, free, on rails or along a
//!   spine, with derivative strips at its ends and the sections' knot maps.
//! - Inversion: each analytic kind's `closest` (a [`Closest`]: one foot or a set) and
//!   `invert` against a uv domain ([`Inversion`] of a [`Foot`]) are closed forms and the
//!   global nearest; [`Surface::invert`] adds a NURBS surface's, a certified search over its
//!   Bezier patches that takes a work budget and a stop flag (63 §4.2, research 66).
//! - Edits by value: `reversed` and `transformed` on each kind and on [`Surface`], with the
//!   [`UvMap`] from the original's parameters to the edit's, and [`Surface::restrict`]
//!   (63 SU7).
//! - [`extend`]: a surface over a wider face domain, exactly (78 LO1): an analytic kind is
//!   itself, a NURBS surface continued by its end pieces, a procedural one by its
//!   definition; each continued end a [`Joint`] with its reported [`Continuity`].
//! - [`Closed`]: a closed-form answer or [`Closed::General`] (research 63 D6), shared with
//!   `scx-ssi`.
//! - [`intersect_curve`]: where a line, circle or ellipse meets a kind, every point in
//!   the curve's `t` and the kind's uv, crossing or tangent at the tolerance, or the curve
//!   lying on it ([`CurveSurfaceHit`]); closed forms, a NURBS pair `Unsupported` (63 SU6).
//!   [`curve_on_surface`] is its answer for a curve stated to lie on the kind, read as
//!   whether it does ([`OnSurface`]), the roots skipped where a closed-form bound proves it.
//! - Offset: [`Surface::offset`] and each analytic kind's `offset`, the surface of the points
//!   `p + d n(p)` as the same kind with the same uv, in closed form, or a typed
//!   [`OffsetError`] where it collapses (research 80 `OF2a`); a NURBS or procedural surface
//!   offsets to [`Definition::Offset`] over a box, an offset of an offset folded into one
//!   (research 80 `OF2`).
//! - [`plane_bound`]: how far a piece of one plane, over its box, lies from another plane, in
//!   closed form; planes that cross at an angle or face each other are typed ([`NotNear`])
//!   (research 74 §42.5, §46).
//! - [`project_curve`] and [`drop_curve`]: a curve projected onto a kind along a direction,
//!   or dropped onto it square to it, in closed form, or a typed refusal naming the fitter
//!   ([`ProjectError::NeedsFitter`]) (research 75 SF1); [`fit_drop`]: the drop with no closed
//!   form onto a cylinder, a sphere or a ring torus, fitted and its distance proved (PF2963).
//! - [`pcurve_of`]: the exact pcurve of a curve lying on a surface, checked by lifting, or a
//!   typed [`PcurveError`] (63 D10, §4.11); [`pcurve_of_projection`]: the pcurve of a curve's
//!   closest-point projection onto a surface it stands near, for a writer that certifies
//!   the gap it leaves (research 74 §40).
//! - [`fit_pcurve`] and [`spline_pcurve`]: a B-spline pcurve fitted in uv where there is no
//!   exact one, each span accepted by its certified 3-D gap from the edge ([`pcurve_edge_gap`])
//!   at the edge's parameter, or a typed [`PcurveFitError`] (research 75 FT5).
//! - [`certificate`]: proofs that a NURBS curve or surface is within a bound of a circle or
//!   an analytic kind, a curve's turn about an axis, and the loft's span bound, each a typed
//!   [`certificate::Proof`] or bound (research 75 §4, MK10).
//! - [`blend`]: the blend definition (two supports, a spine, a size and a section) and its
//!   station, certified by Krawczyk's test, with the station memo owned by the caller
//!   (research 80 row BL1).
//! - [`patch`]: a piece's own formula and certified enclosures of its point and partials to
//!   order 2 over any uv box (research 73 §4.4), read by the blend's station and by `scx-ssi`.
//! - [`AnyCurve`]: a free [`Curve`](scx_curve::Curve), or a [`CurveOnSurface`] (a uv curve on
//!   a shared [`Surface`]) with its point and its jet by the chain rule (63 §4.10).
//!
//! # The uv (research 63 D13)
//!
//! The uv is the pin's NURB parameter, not STEP's angle, computed in closed form with no
//! NURB. The pin's canonical constructors (no `swap_uv`, no `inside_out`, a full turn) build
//! every angle direction from standard rational quarter arcs, one knot span each (research
//! 64 §2):
//!
//! | kind | `u` | `v` |
//! |---|---|---|
//! | plane | STEP's `u` | STEP's `v` |
//! | cylinder | four arcs over `[0, 2 pi r]` (arc length) | the height |
//! | cone | four arcs over `[0, 1]` | the height |
//! | sphere | four arcs over `[0, 1]` | latitude, two arcs over `[0, 1]` from the south pole |
//! | torus | four arcs over `[0, 1]` | four arcs over `[0, 1]` from the outer equator |
//!
//! On a quarter arc of parameter length `L` centred at `m`, with `tau = 2 tan(pi/8) (t - m) /
//! L`, the angle from the arc's middle is `2 atan(tau)`, and its cosine and sine are the
//! rational `(1 - tau^2, 2 tau) / (1 + tau^2)`. `to_step` and `from_step` map to STEP's
//! parameters (angles in radians) and back.
//!
//! The pin's other layouts (swapped or reversed directions, part turns, reparameterised
//! knots) are not kinds here; reading them is the reader's map, as STEP's is.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod about_axis;
mod any_curve;
mod approximate;
mod axial;
mod balance;
pub mod blend;
pub mod certificate;
mod chart_check;
mod closed;
mod common;
mod cone;
pub mod corner_touch;
mod cover;
mod cylinder;
pub mod datum;
mod distance_floor;
mod drop_fit;
mod drop_trace;
mod edit;
mod enclose;
mod error;
mod extend;
pub mod extended_levels;
mod fit_pcurve;
pub mod frames;
mod gap;
mod geodesic_offset;
mod health;
mod hull;
mod intersect;
mod invert;
mod iso;
pub mod itself;
mod joint;
mod kept_side;
mod match_side;
mod meet;
mod meet_curvature;
mod net_crossing;
pub mod no_width;
mod normal_angle;
mod normal_past;
mod normal_range;
mod nurbs_hits;
mod nurbs_invert;
mod nurbs_ray;
mod offset;
mod on_plane;
mod one_plane;
pub mod one_to_one;
mod part_foot;
pub mod parting;
pub mod patch;
mod pcurve;
mod pieces;
mod plane;
mod pole;
mod procedural;
mod project;
mod read;
mod recognize;
mod revolution;
pub mod rim_plane;
pub mod ruled_strip;
mod same;
mod sector;
mod sheet_reach;
pub mod skinned;
mod sphere;
mod spindle;
pub mod spine_skin;
mod spline_circle;
mod spline_seam;
mod stall;
mod stand_in;
mod surface;
pub mod sweep_along;
mod swept_quadric;
mod tangent_field;
mod to_nurbs;
mod torus;
pub mod trace_refit;
mod trim_cut;
mod trim_image;
mod trough;
mod turns;
mod volume_map;

pub use about_axis::{
    AxisSpread, AxisWedge, Turn, axis_sense, points_round_axis, spread_about_axis, turn_of,
    turns_about, wall_point, wedge_about_axis,
};
pub use any_curve::{AnyCurve, CurveOnSurface};
pub use approximate::{
    ApproximateError, Approximation, Bound, CellBound, Ended, GiveUp, KNOTS_PER_FIRST_SPAN,
    LEAST_KNOT_BUDGET, MAX_CAPPED_POINTS, MAX_CONTROL_POINTS, MAX_PIECES, SAMPLE_STEPS, SPLIT,
    STATED_FACTOR, STATED_SAMPLES, SurfaceAim, SurfaceFn, SurfaceFnF64, approximate,
    approximate_budgeted, approximate_deferred, approximate_sampled,
};
pub use axial::{
    AxialError, AxialPiece, CommonAxis, Holds, axial_section, common_axis, holds_axis,
};
pub use closed::Closed;
pub use cone::Cone;
pub use cover::{COVER_SAMPLES, ContinuedAlong, Cover, GrownCover, Growth};
pub use cylinder::Cylinder;
pub use drop_fit::{DropFitError, fit_drop};
pub use drop_trace::trace_drop;
pub use edit::UvMap;
pub use enclose::{Along, AlongForm, AlongKept, AlongPart, KindPart, PastSteps};
pub use error::{Size, SurfaceError};
pub use extend::{
    ACROSS_STOP, AcrossOffset, ByDistance, Carried, CarryError, ContinueAs, Continuity, Extended,
    ExtendedSides, Held, HoldError, Joint, MARGIN_ANGLE, MARGIN_BASIS, MARGIN_STATIONS, NotCarried,
    Ray, SideGrown, SideMargins, carry_across, continuation_for, distance_is_uniform, extend,
    extend_as_itself, extend_by_distance, extend_by_distance_at, extend_by_distance_at_paid,
    extend_by_margin, extend_by_side_margins, extend_offset_across, extend_offset_by_distance,
    extend_paid, extend_ruled_by_margin, extend_ruled_past, extend_ruling,
    extend_ruling_within_over, extend_short_of_itself, extend_sides, extend_sides_over,
    extend_sides_over_by, extend_to_hold, extend_turned_arc, extended_within, grown_by,
    grown_by_sides, grown_to_hold, offset_short_of_crossing, ruled_short_of_crossing,
    short_of_poles, swept_along_net, turned_arc_along_meridian,
};
pub use fit_pcurve::{
    FittedPcurve, PCURVE_DEGREE, PcurveAim, PcurveFit, PcurveFitError, PcurveStart, fit_pcurve,
    spline_pcurve,
};
pub use gap::{
    Aim, Bracket, CellPlace, CurveGapSamples, EDGE_FACE_SAMPLES, GapError, GapRoute, GapThen, NEAR,
    Region, SheetGap, Short, TOL_GAP_GAIN, WholeCell, circle_beyond, circles_clear, conic_off_wall,
    curve_curve_gap, curve_point_past, curve_surface_end_gaps, curve_surface_gap,
    curve_surface_gap_then, edge_face_sample_params, image_of_feet_gap, knot_span_sample_params,
    pcurve_edge_gap, pcurve_edge_gap_then, pcurve_gap_route, pcurve_gap_under, pcurve_net_proof,
    pcurve_pair_bound, pcurve_seen_gap, pcurve_trim_seen_gap, point_curve_gap, point_patch_reach,
    sampled_curve_curve_gap, sampled_curve_surface_gap, seam_angle, seam_proved_within,
    sheet_surface_gap, vertex_curve_gap, wave_gap,
};
pub use geodesic_offset::{
    EXIT_HALVINGS, GeodesicOffset, GeodesicOffsetError, MAX_STATIONS, MAX_STEPS, PastSide, Side,
    geodesic_end, geodesic_from, geodesic_leaves, geodesic_offset, geodesic_offset_between,
    spans_period,
};
pub use health::{
    CreasePlace, Flaw, Health, NET_TOL, SECTION_TOL, crease, creased_at, crossings_beside,
    flat_corner_params, flat_corners, internal_pole_of, net_turns_back, nurbs_health,
    partials_flat, procedural_health, sharpest_crease, step_has_direction, step_rounding,
    step_turns_back,
};
pub use hull::{BezierPatch, CutGaps, Hull, Hulls, Parts};
pub use intersect::{
    ClosedCrossing, Contact, CurveSurfaceHit, MeetBy, OnSurface, PathPlaneError, PathPlaneMeet,
    PathPoint, closed_crossing, curve_on_surface, curve_within_nurbs, intersect_curve,
    intersect_curve_apart, intersect_curve_ranged, intersect_curve_ranged_sampled,
    intersect_curve_ranged_seeded, intersect_curve_ranged_seeded_under,
    intersect_curve_ranged_under, intersect_curve_seeded, intersect_line_sampled, path_plane_meets,
    reads_exactly, reads_exactly_along, screw_outruns_lean,
};
pub use invert::{Closest, Foot, Inversion};
pub use iso::IsoCurve;
pub use kept_side::{KeptSide, Leaving, NoSide};
pub use match_side::{MatchSideError, match_side};
pub use meet::{Meet, MeetError, points_meet};
pub use meet_curvature::{meet_curvature, meet_curvature_on};
pub use net_crossing::{NetCrossing, NetRoot, net_crossing, net_root};
pub use normal_angle::{ANGLE_SPLITS, FINE_ANGLE};
pub use normal_past::{NormalPast, PaidTrim, Trim};
pub use nurbs_hits::{end_reach, net_normal};
pub use offset::{Collapse, OffsetError};
pub use on_plane::{net_on_plane, net_on_plane_by};
pub use one_plane::{CREASE, NotNear, plane_bound};
pub use pcurve::{
    Check, CurveKind, PcurveError, PhasedRow, Standing, SurfaceKind, circle_on_row, circle_row_gap,
    flat_projection, is_chart_image, is_projection, lifts_in_kind, near_form, pcurve_of,
    pcurve_of_projection, pcurve_standing, pcurve_standing_from, pcurve_through, phased_helix,
    phased_row, rounding_covers_radius, row_on_wall, row_path, ruling_past_apex,
    samples_bound_a_turn, spline_off_plane, standing_of, standing_rounding, twin_pcurve,
};
pub use pieces::FormPiece;
pub use plane::Plane;
pub use procedural::{
    BlendSurface, Carry, Climb, Coarser, Definition, DraftWall, Extrusion, FINE_FIT_LARGEST,
    FaceRegion, FlankLine, Fold, FoldProof, Generator, InVolume, Lines, MAX_DRAFT_PIECES,
    MAX_FOLD_PIECES, MAX_REVOLVED_PIECES, MAX_SUPPORT_SPANS, MAX_WALL_ORDER, MeridianError, Motion,
    NetProof, NetRevolution, NetScrew, OFFSET_FIT_MOST_BODY_TOLERANCES, OFFSET_FIT_RELATIVE,
    Offset, OffsetProof, OffsetWritten, OverRadii, PathMotion, Place, Procedural, ProceduralError,
    REVOLVED_PLANE, REVOLVED_RECOGNISED, RadialLaw, Rail, RailPiece, Revolution, RevolutionTwin,
    RevolvedError, RevolvedOffset, SCREW_RECOGNISED, Screw, ScrewLine, ScrewedError, ScrewedOffset,
    SectionFault, Separator, Smoothness, Sweep, ThreadGroove, TurnSeries, Turning, WholeBox,
    as_screw, as_screw_within, climb, collapses_everywhere, continued_along_meridian,
    continued_along_profile, controls_in_meridian, fit_floor, meridian_rail, net_revolution,
    net_revolution_proved, net_screw, net_screw_within, offset_revolved, offset_revolved_rimmed,
    offset_screwed, revolution_axis, revolution_twin, same_revolution, screw_line, turning,
};
pub use project::{ProjectError, Projected, drop_curve, project_curve};
pub use read::{one_period, read_as, read_stated, up_to_cut};
pub use recognize::{
    Candidate, NormalSide, RecognizeKinds, Recognized, RepairedPole, RepairedSide, RevolvedShape,
    RuledShape, Rulings, SurfaceShape, Written, candidates, leans_from_quadric, normals_oppose,
    on_own_copy, recognize, recognize_kinds, recognize_revolution, recognize_written,
    repaired_side, surface_shape,
};
pub use revolution::{Profile, Turned};
pub use same::{one_sweep, same_surface, uv_twin_gap};
pub use sector::Sector;
pub use sheet_reach::{CoverError, SheetCover, sheet_reach};
pub use sphere::Sphere;
pub use spindle::{SpindlePart, SpindleTorus, SpindleView, TorusPart};
pub use spline_circle::{SplineCircle, spline_circle};
pub use stall::Stall;
pub use stand_in::{StandIn, StandInError};
pub use surface::{IsoU, NormalBend, Surface, SurfaceJets, principal_mean_and_gap};
pub use swept_quadric::{
    Crossing, RevolvedHalf, Swept, SweptCurve, SweptError, axis_offset, conic_centre, extruded,
    parameter_of, revolved, revolved_apart, revolved_halves,
};
pub use tangent_field::{CurveEnd, TangentField, TangentFieldError};
pub use to_nurbs::restricted_from;
pub use torus::Torus;
pub use trim_cut::{
    MarginCut, MarginKept, OtherSides, cut_margin, cut_margin_at_part, run_on_past_sliver,
};
pub use trim_image::{
    HEADING_PIECES, ImageBound, ImageRefusal, KNOT_RANGE_SLACK, certify_heading, certify_image,
    certify_stretch, heads_within,
};
pub use trough::{Half, MARGIN, Trough, TroughError, facing_trough};
pub use turns::{TurnedHit, Turns};
pub use volume_map::{
    BSplineVolume, Bend, CurveImage, CurveNot, CurveParam, Fit, HelixImage, Image, MapChain,
    MapError, NotExact, Polar, Twist, Uv, VolumeMap,
};
pub use volume_map::{CurveInVolume, InVolumeError, KnotJoin, VolumeAxis, VolumeError};

use scx_num::vector3d::Point3;

/// `Result` with [`SurfaceError`].
pub type Result<T> = core::result::Result<T, SurfaceError>;

/// A pole: the iso line at `v` collapses to `point`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pole {
    /// The `v` of the collapsed iso line.
    pub v: f64,
    /// Where it collapses.
    pub point: Point3,
}

// Every public type is shareable across threads (57 §5.2).
const _: () = {
    const fn ok<T: Send + Sync>() {}
    ok::<Plane>();
    ok::<PcurveError>();
    ok::<PcurveFit>();
    ok::<PcurveFitError>();
    ok::<Cylinder>();
    ok::<Cone>();
    ok::<Sphere>();
    ok::<Torus>();
    ok::<Procedural>();
    ok::<ProceduralError>();
    ok::<Sweep>();
    ok::<Surface>();
    ok::<Recognized>();
    ok::<Written>();
    ok::<Pole>();
    ok::<CurveSurfaceHit>();
    ok::<UvMap>();
    ok::<SurfaceError>();
    ok::<Size>();
    ok::<Projected>();
    ok::<ProjectError>();
    ok::<scx_num::jet::SurfaceJet<scx_num::vector3d::Vec3, 2>>();
};

// The kinds stay small, so the `Surface` enum stays within 128 bytes (63 §4.3).
const _: () = {
    use core::mem::size_of;
    assert!(size_of::<Plane>() <= 120);
    assert!(size_of::<Cylinder>() <= 120);
    assert!(size_of::<Cone>() <= 120);
    assert!(size_of::<Sphere>() <= 120);
    assert!(size_of::<Torus>() <= 120);
};
