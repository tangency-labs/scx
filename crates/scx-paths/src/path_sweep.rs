// Written for solidcorex. Apache-2.0.
//! [`sweep_point_path`]: a planar region swept along a [`PointPath`], free-form spans included
//! (research 88 `PT41c`; the pin's `point_path::sweep_point_path_with`).
//!
//! A path of lines and arcs only is `scx_make::sweep` along [`PointPath::path`], exact, where
//! that sweep builds the walls (`scx_make::has_walls`: the plain sweep, or shape laws along a
//! smooth open path). Shape laws through corners or round a closed path of lines and arcs
//! take the skin below, as SolidCraft composes them (`smlib_sweeps::cornered_controlled`,
//! skinned runs mitred at the corners; PF1275). A path
//! with a free-form span (a drawn spline's Catmull-Rom spans, an edge's ellipse or NURBS spans)
//! has no closed form of its frame (`scx_surface::frames`), and goes the pin's way: the pin
//! joins the path into one B-spline and hands it to SMLib's curve sweep
//! (`nurbs::srf_adv::create_sweep_scale`), which samples the path, carries a frame from sample
//! to sample, places the profile at stations and skins the sections. Here:
//!
//! - **The frame** is the path's rotation-minimising frame integrated by double reflection
//!   (Wang, Juettler, Zheng and Liu, ACM TOG 27, 2008; the rule `scx_surface::frames` uses in
//!   closed form) over [`SUBSTEPS`] steps between stations, starting from the profile plane's
//!   own axes.
//! - **The stations** are `scx_make::fractions`' convention: one per degree of the tangent's
//!   turn plus the twist, between `MIN_SKIN_STATIONS` and `MAX_SKIN_STATIONS`, evenly in arc
//!   length, every joint of the path included. Each is placed by the sweep's own shape laws
//!   (`scx_make::placement_at`: orientation, twist, end scale).
//! - **The walls** of an open path with no corner are the loft through the placed sections
//!   (`scx_make::loft::loft`), whose certificate bounds the skin's distance from each
//!   section; the holes of the region are lofted the same way and subtracted in one Boolean
//!   each.
//! - **A bend** tighter than the profile reaches is refused up front, before any station:
//!   a profile square to the path must stay more than the zone short of every piece's centre
//!   of curvature, a free-form span's read from its certified greatest curvature
//!   (module `bend`, PF1091; `Refusal::TightArc`, as `scx_make::sweep` reads its arcs). The
//!   pin skins such a bend and folds the walls (a departure, 04 12-06).
//! - **An oblique plain profile** (PF2693): with the plain frame along a smooth open path, a
//!   profile whose plane is not square to the path where it starts is carried rigidly from
//!   where it lies, as the pin's curve sweep carries it (and `scx_make::sweep` along lines
//!   and arcs, PF1046): the frame starts from its axes taken square to the start's tangent,
//!   so every section is the profile moved by the same rotation-minimising motion. Its walls
//!   fold unless they cross its carried plane one way; a point `w` off the path crosses at
//!   `n . t0 + kappa w . (n x B)` per unit of path, so the bend rule above, read for the reach
//!   over `|n . t0|`, proves they do (`Walk::lean`), refused as the exact sweep refuses
//!   (`LawFault::Crossing`). A plane holding the start's tangent is `Refusal::Placement`
//!   (but a chain of lines on the line where it meets the plane square to the path is drawn
//!   square, below, PF3058), and so is a plane a hair off holding it where a line of the
//!   profile lies within the zone of the tangent's direction, whose wall would be an edge
//!   (`scx_make::collapsed_wall`, PF3158; the exact sweep refuses it `LawFault::Crossing`). A
//!   profile drawn square to a helix whose edge is held as spans a hair off it (a coil's seam,
//!   2.9e-5 rad) so builds as drawn, not moved square. Its walls crease along the section at
//!   a joint where the path's curvature jumps (the carrying turn `kappa B` jumps there), so
//!   its skin is cut at each such joint the zone can see (PF2847, `Walk::creased`), as the
//!   exact sweep's walls meet there on an edge; the pin skins across and rounds the crease
//!   (`bug:oblique-skin-rounds-joint-crease`). An open chain's sheet is cut the same way
//!   (PF2862, `scx_make::loft::loft_sheet_with_corners`).
//! - **A closed path** (its end within the zone of its start; the pin's `ends_meet` and
//!   `sweep_ends_coincide`) closes smoothly or on a corner (below). Its last section must
//!   come back onto its first: the frame carried round a path that does not lie in a plane
//!   comes back turned about the tangent, and that turn is spread evenly over the path
//!   before the laws place the profile
//!   (`scx_surface::frames::spread_closing`, the pin's `create_b_vectors_closing`, #18117).
//!   A twist or end scale law that leaves the profile off itself by more than the zone is
//!   `Refusal::ClosedTurned`, unless (round one smooth run, a region) each loop lands on itself
//!   with its segments shifted (the pin's `closing_offset`, PF2591: a square twisted a quarter
//!   turn): each loop is then skinned through the stations with joined ends
//!   (`scx_make::loft::sweep_stations`, the pin's `sweep_stations` with `Ends::Joined`), the
//!   holes' tubes taken from the outer one's. Otherwise the last section is then the first one, each loop's tube the
//!   sheet lofted round through them (`scx_make::loft::loft_sheet`, which closes a sheet whose
//!   last section is its first) and stitched into a solid as below, with no caps.
//! - **A corner** is a joint the exact sweep's rule reads as one
//!   (`scx_make::is_smooth_joint` for the profile's reach at its largest scale): the walls
//!   meet on the corner's mitre, as along lines and arcs (`scx_make::placement_at_corner`,
//!   the section half turned and stretched by `Corner::stretch` onto the bisecting plane, a
//!   circle becoming an ellipse). The path is cut into runs at its corners, each lofted as a
//!   sheet from mitre to mitre (`loft_sheet`). The mitre moves each profile point along the
//!   path from the square section at the corner, by an amount affine in the point (at most
//!   the scaled reach times `tan(angle / 2)`); the square stations within [`RAMP`] times
//!   that of the corner are slid the same way, less the farther they are, so each row of the
//!   skin reaches the mitre at an even pace (on a straight run the slid sections stay on the
//!   walls). A run shorter than its two ends' slides would fold and is
//!   `Refusal::MitresMeet`; a run shorter than their ramps ramps over less. The runs share their mitre
//!   sections, so their sheets' edges are one, and every loop's sheets, with the open path's
//!   two end caps (`scx_make::sheet`), are stitched into one solid (`scx_stitch::stitch`, the
//!   pin's `stitch_faces`). The pin does not mitre here: its curve sweep skins the one
//!   B-spline through the corner, rounding it (a departure, 04 12-05). A closed path that
//!   closes on a corner has its frame turned at the end onto the start's tangent and that
//!   closed as a smooth one's is; its first run starts on the closing mitre, its last ends
//!   there, and the profile placed by the laws must come back onto itself across it
//!   (`Refusal::ClosedTurned`).
//! - **A profile kept upright** to a direction turns with each corner, as a mitre's section
//!   must, so it leaves the corner off its law by the angle about the leaving tangent between
//!   the law's section and the arriving one turned through the corner; that angle is turned
//!   back evenly in arc length along the run after it, as a twist, so each run ends on the
//!   law (SolidCraft's `cornered_controlled` with `direction_offset`). Its mitre is the
//!   arriving section half turned and stretched, and across a closing corner it is the
//!   arriving section turned through the corner that must land on the first.
//!
//! - **Guide rails** (`scx_make::PathFrame::Railed`) place the profile at the stations as the
//!   exact sweep's law does (`scx_make::RailGuide`, the pin's `controlled_stations`): the
//!   station's plane square to the path meets each rail once, and the profile follows and is
//!   sized by the line across to the rail, or between the two. Along a smooth open path of lines
//!   and arcs they take `scx_make::sweep`'s own skin of the same stations (PF1044, its
//!   sections built by the same `scx_make::mapped`); along a free-form, cornered or closed
//!   path this route, with at least a rail's control points less one stations. A rail that only stretches the profile across
//!   (`RailFit::Stretch`) makes its sections affine images of it, not similar ones: each
//!   section is the profile carried into a frame on it by that map, its arcs ellipse arcs, and
//!   a whole circle is cut in halves at its seam and the opposite point in every section, so
//!   the loft pairs the halves. Along a path with corners the rails are cut at each one (the
//!   pin's `run_rails`): a degree 1 rail's control point on the corner's mitre plane, where
//!   the rail turns as the path does about the same axis, ends one run's rail and starts the
//!   next's. Each run's section starts as the run before's arriving one turned through the
//!   corner about its point, and its own rails carry it on (the pin's `cornered_controlled`);
//!   the mitre is the arriving section half turned and stretched onto the mitre plane, as for
//!   shape laws. A rail that does not turn there is `RailFault::NoCorner`, and rails along a
//!   closed path closing on a corner `RailFault::ClosingCorner`, as the pin refuses them.
//!
//! - **An open chain** ([`sweep_point_path_open`], SolidCraft's `sweep_sheet_point_path_with`)
//!   is swept the same way with no caps: along lines and arcs by the plain frame it takes
//!   `scx_make::sweep_open` (exact); otherwise each run's walls are one `loft_sheet` through the
//!   run's sections, and the runs' sheets are stitched at their mitres into one sheet. Along a
//!   closed path the band closes on its seam; along an open one its two end rims are free edges.
//!   A chain of lines in a plane holding the path's start tangent, on the line where that
//!   plane meets the plane square to the path, is the same points drawn square, by the plain
//!   frame (`scx_make::square_chain`, as the exact sweep takes it, kc-make8; PF3058): so it
//!   is carried as a square profile is, round a closed path too (SolidCraft's radial line
//!   round a closed wavy spline), where its plane would otherwise refuse it
//!   (`Refusal::Placement`).
//!
//! - **Joined runs** ([`sweep_point_path_joined`], [`sweep_point_path_open_joined`], PF2618,
//!   the pin's `sweep_whole_sides` and `sweep_sheet_point_path_whole_curves`): along lines and
//!   arcs `scx_make::sweep_joined` / `sweep_open_joined`. On the skin, a frame that does not
//!   place the profile by laws or rails reads the joins as the pin's uncontrolled sweep does:
//!   a region's asked straight runs of lines are merged into one line first
//!   (`scx_make::merged_straight`, PF2632), then each run the pin's rule keeps
//!   (`scx_make::skin_runs`: free-form segments of one degree) is one curve of every section,
//!   its pieces joined once in the profile's plane into the one B-spline they are
//!   (`scx_make::run_form`, exact) and carried by each section's affine map, so each run lofts
//!   into one wall per run of the path (the open loft reads the runs as
//!   `scx_make::loft::Section::with_joins`). Free-form profile segments are carried the same
//!   way through the stitched and joined routes, which took lines and circles only before.
//!
//! The answer is [`Basis::Sampled`] with [`Owed::PathSkin`]: nothing bounds the integrated
//! frame's drift or the skin between stations (the pin's sweep returns no bound either).
//!
//! | pin | here |
//! |---|---|
//! | `point_path::sweep_point_path_with`, `sweep_path::smlib_sweep_points` | [`sweep_point_path`] (1 to 1000 segments) |
//! | `build::sweep_with` -> `smlib_sweep` -> `smlib_sweeps::sweep` along lines and arcs | `scx_make::sweep` (exact) |
//! | `smlib_sweeps::cornered_controlled`, `direction_offset` (shape laws through corners, closed paths of lines and arcs) | the cornered and closed routes above, Sampled [`Owed::PathSkin`] |
//! | `smlib_sweeps::sweep` along a free-form path: `Brep::sweep_placed` -> `sweep::joined`, `create_curve_sweep_with_placements`, `prepare_curve_sweep`, `create_sweep_scale` | the free-form route above, Sampled [`Owed::PathSkin`] |
//! | the curve sweep's closed-path stitch (`curve_swept`'s `stitch_faces`, `sweep_ends_coincide`, `path_leaves_its_start`) | the closed route above |
//! | a corner between free-form runs (`smooth_runs`, `cornered`; `create_sweep_scale` skins through it) | the mitred runs above (a departure), a closed path's closing corner too |
//! | `prepare_curve_sweep` with `profile_at_path_start` (the profile kept where it lies, #1450) | the plane moved onto the path's start in itself, the region with it (`re_origin`); along lines and arcs with the plain frame, a start off the profile's plane or a plane not square to it is carried rigidly from where it lies (`scx_make::sweep`, PF1046), as the pin does; along a smooth open free-form path the plain frame carries a profile not square to it rigidly too (PF2693), its walls held to cross its plane one way (`Walk::lean`); by laws or rails, or along a closed or cornered free-form path, `Refusal::Placement` (a departure) |
//! | `profile_motions` (the fork's `pOptPlacements`) | [`PathSwept::placed`] |
//! | `sweep_end_curves` (cap curves as the side faces' iso curves at the ends) | the open path's caps are the end sections themselves: `loft`'s, or `scx_make::sheet` of the end section stitched on |
//! | `surfaces.rs sweep_sheet_point_path_with` (an open chain; `imp::cornered` sewing the free-form runs) | [`sweep_point_path_open`]: `scx_make::sweep_open` along lines and arcs by the plain frame, else one `loft_sheet` per run stitched at the mitres (the app leaves its runs unsewn, docs/12 `sheet-arc-corner-sewn-over`) |
//! | `sweep_whole_sides`, `sweep_sheet_point_path_whole_curves` (`smlib_sweeps::sweep`'s `curves`, `join_profile_pieces`: one B-spline per run) | [`sweep_point_path_joined`], [`sweep_point_path_open_joined`]: the joined runs above |
//! | guide rails (`smlib_sweeps::sweep_controlled`, `sweep_path::controlled_stations`) | the rails route above, Sampled [`Owed::PathSkin`]; at a corner, the rails cut there (`run_rails`, `cornered_controlled`) |

use core::f64::consts::TAU;
use std::sync::Arc;

use crate::fold::{Fold, SweepFold};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_curve::{Circle, Curve, CurveError, Line, PropertyError};
use scx_make::loft::{
    Leave, Loft, Section, StationEnds, loft, loft_sheet, loft_sheet_with_corners, sweep_stations,
};
use scx_make::{
    G1_TANGENTS, MAX_SKIN_STATIONS, MIN_SKIN_STATIONS, Made, MakeError, MapFault, PatchSide,
    PathFrame, Placement, Rail, RailFit, RailGuide, Rails, Refusal, Shape, Station, Stop,
    Unsupported, chain_reach, corner_turn, halves_chain, is_smooth_joint, placement_at,
    placement_at_corner, profile_reach, sheet,
};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Owed};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::{PlanarError, Polycurve, Region, Segment};
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::frames::{CurveStation, frame_rotation, reflect, spread_closing};

use crate::error::Caused;
use crate::point_path::{PathCause, PointPath};
use crate::space_path::PathSeg;

/// The most segments a swept path has (the pin's).
pub const MAX_PATH_SEGMENTS: usize = 1000;
/// Double-reflection steps between neighbouring stations.
pub const SUBSTEPS: usize = 8;
/// How far past its own slide a mitre's ramp reaches (module docs): over twice the slide,
/// every row of the skin runs at between half and one and a half times the path's speed, so
/// none turns back.
const RAMP: f64 = 2.0;
/// Samples of a free-form span's tangent for its turn (the station count).
const TURN_SAMPLES: usize = 64;
/// The degree of a closed path's tube across its sections (the solid loft's, `loft`'s
/// `MAX_DEGREE`).
const ROUND_DEGREE: usize = 3;

/// Why [`sweep_point_path`] made nothing.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PathSweepCause {
    /// The path did not convert ([`PointPath::segs`], [`PointPath::path`]).
    Path(PathCause),
    /// The path has this many segments: none, or more than [`MAX_PATH_SEGMENTS`].
    Segments(usize),
    /// A profile segment other than a line, arc or circle with an end scale.
    Segment,
    /// A station's placement gives no frame (axes not finite or degenerate).
    Station,
    /// The constructor's own refusal (the placement, the laws, the loft).
    Make(MakeError),
    /// Subtracting a hole's sweep failed.
    Boolean(BooleanError),
    /// Stitching a closed or cornered path's sheets into a solid failed.
    Stitch(StitchError),
    /// An open cornered path's end cap, the region carried by the end section's map, the
    /// region with its circles cut in halves for rails that stretch it, or the region moved
    /// onto the path's start in its plane, is not a region at the resolution.
    Cap(PlanarError),
    /// The search for a free-form span's greatest curvature, which decides whether the
    /// profile reaches its centre of curvature (PF1091), gave no answer.
    Bend(PropertyError),
    /// The swept walls fold through themselves round this bend, and the operation keeps the
    /// fold: a plain sweep of it, a marked sweep ([`crate::SweepFold::Allow`]) combined other
    /// than by a subtract, or a subtract whose result keeps folding faces
    /// ([`crate::combine_folded`]).
    Folds(Fold),
    /// A folding face of a marked sweep's cut could not be shrunk to its trim curves: its uv
    /// extent is not found, or its surface does not restrict to it.
    Shrink(FaceId),
}

impl Caused for PathSweepCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Path(c) => c.kind(),
            Self::Segments(_) | Self::Folds(_) => ErrorKind::Refused,
            Self::Segment | Self::Shrink(_) => ErrorKind::Unsupported,
            Self::Station => ErrorKind::Defect,
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
            Self::Cap(e) => e.kind(),
            Self::Bend(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Path(c) => c.name(),
            Self::Segments(_) => "segments",
            Self::Segment => "segment",
            Self::Station => "station",
            Self::Make(e) => e.name(),
            Self::Boolean(e) => e.name(),
            Self::Stitch(e) => e.name(),
            Self::Cap(e) => e.name(),
            Self::Bend(e) => e.name(),
            Self::Folds(_) => "folds",
            Self::Shrink(_) => "shrink",
        }
    }
}

impl From<PathCause> for PathSweepCause {
    fn from(e: PathCause) -> Self {
        Self::Path(e)
    }
}

impl From<MakeError> for PathSweepCause {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

/// What [`sweep_point_path`] made, besides the body.
#[derive(Debug, Clone, PartialEq)]
pub struct PathSwept {
    /// `Some(Basis::Sampled { owed: Owed::PathSkin })` for a free-form path; `None` for one of
    /// lines and arcs (exact).
    pub basis: Option<Basis>,
    /// The stations the sections were placed at (0 for the exact sweep).
    pub stations: usize,
    /// Where the profile, as given, was placed at the path's start, at [`PathSwept::middle`]
    /// and at its end ([`Placement::place`], `from` the path's start): the laws' placements,
    /// exact along lines and arcs, on the integrated frame along a free-form path (the pin's
    /// `profile_motions`, the SolidCraft fork's placements of the curve sweep, #1450). At a
    /// corner the square section's, before the mitre.
    pub placed: [Placement; 3],
    /// The fraction of the path's arc length of the middle placement: one half along lines
    /// and arcs, the station nearest it along a free-form path.
    pub middle: f64,
    /// The pieces of path the walls fold round, each a [`Fold`]: empty but under
    /// [`crate::SweepFold::Allow`], which builds them, marking the body for
    /// [`crate::combine_folded`].
    pub folds: Vec<Fold>,
}

/// The planar `region` of `plane` swept along `path` by `frame` (module docs). `plane`'s
/// origin is the path's start, or the path's start lies on it (the region is then moved in
/// its plane so that it is, every point of the profile where it was: the pin's
/// `profile_at_path_start`); for a perpendicular or direction orientation its z axis is the
/// start's tangent, but the plain frame carries a profile at any angle to a smooth open path
/// rigidly (PF2693, module docs). [`PathSwept::placed`] reports where the profile went.
///
/// # Errors
///
/// [`PathSweepCause::Path`] for a path that does not convert, [`PathSweepCause::Segments`]
/// for none or more than [`MAX_PATH_SEGMENTS`]; along lines and arcs by shape laws,
/// `scx_make::sweep`'s refusals as [`PathSweepCause::Make`]; along a free-form path or by
/// rails, `Refusal::MitresMeet`, `Refusal::Placement`, `LawFault::Crossing` for an oblique
/// plain profile whose walls would fold, and the laws' or the rails' refusals
/// (`scx_make::placement_at`, `scx_make::RailGuide`, `scx_make::Rails::cut_at`),
/// [`PathSweepCause::Segment`], the loft's refusals, and
/// [`PathSweepCause::Boolean`] for a hole; along a closed or cornered one or by rails,
/// `Refusal::ClosedTurned`, [`PathSweepCause::Stitch`] and [`PathSweepCause::Cap`] too.
pub fn sweep_point_path(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    swept(
        Carried::Region(region),
        &[],
        plane,
        path,
        frame,
        SweepFold::Refuse,
        cx,
        budget,
    )
}

/// [`sweep_point_path`] with runs of the profile's segments joined into one wall each
/// (PF2618, the pin's `sweep_whole_sides` along a path of 3D sketch curves, as
/// `scx_make::sweep_joined` joins them along lines and arcs): `joins[l][i]` true where segment
/// `i` of loop `l` (the outer loop first, then the holes, each segment as given to
/// `Region::new`) goes on the curve of the segment before it. Along lines and arcs it is
/// `scx_make::sweep_joined`; on the skin (module docs) each run the pin's rule keeps
/// (`scx_make::skin_runs`: free-form segments of one degree) is one curve of every section,
/// lofted into one wall, and lines the joins join that carry on in one straight line are
/// swept as the one line they are (`scx_make::merged_straight`, PF2632). A frame that places
/// the profile by laws or rails ([`PathFrame::controlled`]) sweeps a wall per segment, as the
/// pin's controlled sweep does. Empty `joins` is [`sweep_point_path`].
///
/// # Errors
///
/// As [`sweep_point_path`], with `scx_make::sweep_joined`'s along lines and arcs, and the
/// joining's refusal ([`PathSweepCause::Make`], `MakeError::Loft`) for a run whose pieces are
/// not one B-spline.
pub fn sweep_point_path_joined(
    region: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    swept(
        Carried::Region(region),
        joins,
        plane,
        path,
        frame,
        SweepFold::Refuse,
        cx,
        budget,
    )
}

/// [`sweep_point_path`] with a choice of what a bend tighter than the profile does: under
/// [`SweepFold::Allow`] the walls are skinned through it, folding through themselves on its
/// side, each such piece listed on [`PathSwept::folds`] (the pin's curve sweep, which skins
/// the stations whatever the bend; module [`crate::combine_folded`] for the one use of the
/// result). [`SweepFold::Refuse`] is [`sweep_point_path`].
///
/// # Errors
///
/// As [`sweep_point_path`]; under [`SweepFold::Allow`], no `Refusal::TightArc` from a bend.
pub fn sweep_point_path_with(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    fold: SweepFold,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    swept(
        Carried::Region(region),
        &[],
        plane,
        path,
        frame,
        fold,
        cx,
        budget,
    )
}

/// The chain `chain` of `plane` swept along `path` by `frame`: its walls alone, as one sheet
/// with no caps (SolidCraft's `sweep_sheet_point_path_with` and `sweep_sheet_with`; KC-18
/// item 3), as [`sweep_point_path`] sweeps a region. Along lines and arcs by the plain
/// frame it is `scx_make::sweep_open` (exact); any other path or frame takes the skin
/// (module docs): the chain placed at the stations and each run lofted as a sheet
/// (`scx_make::loft::loft_sheet`), with no holes to cut and no caps, the runs of a path with
/// corners stitched on their shared mitre sections into one sheet. A closed chain sweeps a
/// tube open at both ends (round a closed path, a ring).
///
/// # Errors
///
/// As [`sweep_point_path`], with `scx_make::sweep_open`'s along lines and arcs, and no
/// [`PathSweepCause::Boolean`] or [`PathSweepCause::Cap`]; a stitch that leaves a mitre
/// edge open is `Unsupported::CornerSeamOpen` ([`PathSweepCause::Make`]).
pub fn sweep_point_path_open(
    chain: &Polycurve,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    swept(
        Carried::Chain(chain),
        &[],
        plane,
        path,
        frame,
        SweepFold::Refuse,
        cx,
        budget,
    )
}

/// [`sweep_point_path_open`] with runs of the chain's segments joined into one wall each
/// (PF2618, SolidCraft's `sweep_sheet_point_path_whole_curves`): `joins[i]` true where
/// segment `i` goes on the curve of the one before it (a closed chain's first on its last),
/// kept as [`sweep_point_path_joined`] keeps them. Lines are not merged, as the pin's sheet
/// sweep (`joining`) joins free-form pieces only. Empty `joins` is [`sweep_point_path_open`].
///
/// # Errors
///
/// As [`sweep_point_path_open`], with `scx_make::sweep_open_joined`'s along lines and arcs,
/// and the joining's refusal ([`PathSweepCause::Make`]).
pub fn sweep_point_path_open_joined(
    chain: &Polycurve,
    joins: &[bool],
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    swept(
        Carried::Chain(chain),
        &[joins.to_vec()],
        plane,
        path,
        frame,
        SweepFold::Refuse,
        cx,
        budget,
    )
}

/// What a path sweep carries: a region, swept to a solid, or a chain, swept to its walls
/// alone as a sheet.
#[derive(Clone, Copy)]
enum Carried<'a> {
    Region(&'a Region),
    Chain(&'a Polycurve),
}

impl<'a> Carried<'a> {
    /// Its loops' segments: a region's outer loop then its holes; a chain's one run.
    fn loops(self) -> Vec<&'a [Segment]> {
        match self {
            Carried::Region(r) => core::iter::once(r.outer().segments())
                .chain(r.holes().iter().map(scx_planar::Loop::segments))
                .collect(),
            Carried::Chain(c) => vec![c.segments()],
        }
    }

    /// The farthest it reaches from its plane's origin.
    fn reach(self) -> f64 {
        match self {
            Carried::Region(r) => profile_reach(r),
            Carried::Chain(c) => chain_reach(c),
        }
    }
}

/// [`sweep_point_path`] and [`sweep_point_path_open`]: `profile`'s body, `joins` its runs as
/// given ([`sweep_point_path_joined`]; a chain's as its one loop).
#[allow(clippy::too_many_arguments)]
fn swept(
    profile: Carried<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    fold: SweepFold,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    let doc = *cx.doc;
    let mut joins = joins.to_vec();
    let segs = path.segs()?;
    if segs.is_empty() || segs.len() > MAX_PATH_SEGMENTS {
        return Err(PathSweepCause::Segments(segs.len()));
    }
    let res = doc.resolution();
    let zone = res.zone().mm();
    let (region_start, chain_start);
    let (profile, plane) = match (segs.first().map(PathSeg::start), profile) {
        // the pin's `profile_at_path_start` (scx_make::re_origin)
        (Some(s), Carried::Region(region)) => match scx_make::re_origin(region, plane, s, zone)? {
            Some(moved) => {
                // the moved region is built from the loops as stored: the joins go with them
                joins = scx_make::stored_joins(region, &joins);
                region_start = moved;
                (Carried::Region(&region_start.0), &region_start.1)
            }
            None => (profile, plane),
        },
        (Some(s), Carried::Chain(chain)) => {
            match scx_make::re_origin_chain(chain, plane, s, zone)? {
                Some(moved) => {
                    chain_start = moved;
                    (Carried::Chain(&chain_start.0), &chain_start.1)
                }
                None => (profile, plane),
            }
        }
        (None, _) => (profile, plane),
    };
    // A chain of lines on the line where its plane, holding the path's direction at the
    // start, meets the plane square to it is the same points drawn square, as the exact
    // sweep takes it (`scx_make::square_chain`, kc-make8; PF3058): by the plain frame, decided
    // up front, so it is carried as a square profile is (round a closed path too).
    let squared;
    let (profile, plane) = match (profile, frame) {
        (Carried::Chain(chain), PathFrame::Shaped(shape)) if *shape == Shape::PLAIN => {
            let start = segs
                .first()
                .and_then(|s| Some((s.start(), s.tangents()?.0.normalized()?.as_vec())));
            match start {
                Some(start) => match scx_make::square_chain(chain, plane, start, zone)? {
                    Some(moved) => {
                        squared = moved;
                        (Carried::Chain(&squared.0), &squared.1)
                    }
                    None => (profile, plane),
                },
                None => (profile, plane),
            }
        }
        _ => (profile, plane),
    };
    let free = segs.iter().any(|s| matches!(s, PathSeg::Bezier(_)));
    // A region by shape laws square to the path, drawn part way along a path of lines and
    // arcs, is carried back to the start as the plain sweep's is (KC-2, PF1804): one route
    // (`scx_make::carry_back`) for the exact walls and the skin through corners alike.
    let carried;
    let (profile, plane) = match (free, profile, frame) {
        (
            false,
            Carried::Region(region),
            PathFrame::Shaped(Shape {
                orientation: scx_make::Orientation::Perpendicular,
                ..
            }),
        ) => {
            let p = scx_make::sweep_path(&path.pieces()?, region, res).map_err(PathCause::from)?;
            match scx_make::carry_back(region, plane, &p, zone)? {
                Some(moved) => {
                    joins = scx_make::stored_joins(region, &joins);
                    carried = moved;
                    (Carried::Region(&carried.0), &carried.1)
                }
                None => (profile, plane),
            }
        }
        _ => (profile, plane),
    };
    // Along lines and arcs, the exact sweep where it builds the walls (the plain sweep
    // anywhere, shape laws along a smooth open path); shape laws through corners or round a
    // closed path take the skin below (PF1275), decided up front; but a region translated
    // round corners, run by run on the exact walls (PF1961 pinched, PF1973 any region).
    // A chain likewise takes `sweep_open`'s walls (KC-18 items 1, 2 and 4).
    let exact = match (free, profile) {
        (false, Carried::Region(region)) => {
            let p = scx_make::sweep_path(&path.pieces()?, region, res).map_err(PathCause::from)?;
            scx_make::has_region_walls(&p, frame, res).then_some(p)
        }
        (false, Carried::Chain(_)) => {
            let p = scx_make::sweep_path_reaching(&path.pieces()?, profile.reach(), res)
                .map_err(PathCause::from)?;
            scx_make::has_walls(&p, frame, res).then_some(p)
        }
        _ => None,
    };
    if let Some(p) = exact {
        let made = match profile {
            Carried::Region(region) => {
                scx_make::sweep_joined(region, &joins, plane, &p, frame, cx)?
            }
            Carried::Chain(chain) => {
                let joins = joins.first().map_or(&[][..], Vec::as_slice);
                scx_make::sweep_open_joined(chain, joins, plane, &p, frame, cx)?
            }
        };
        let stops = [Stop::At(0.0), Stop::At(0.5), Stop::At(1.0)];
        let [a, b, c] = *scx_make::placements(&p, plane.z(), frame, &stops, &doc)?.as_slice()
        else {
            return Err(PathSweepCause::Station);
        };
        return Ok(Made {
            body: made.body,
            faces: PathSwept {
                basis: made.faces.basis,
                stations: 0,
                placed: [a, b, c],
                middle: 0.5,
                folds: Vec::new(),
            },
        });
    }
    // The runs the skin joins (PF2618), decided up front: none by laws or rails (the pin's
    // controlled sweep reads no joins); a region's asked straight runs merged into one line
    // first (PF2632), a chain's not (the pin's sheet sweep joins free-form pieces only).
    let merged;
    let (profile, kept) = match profile {
        _ if frame.controlled() || !joins.iter().flatten().any(|&j| j) => (profile, Vec::new()),
        Carried::Region(region) => match scx_make::merged_straight(region, &joins)? {
            Some(m) => {
                merged = m;
                (
                    Carried::Region(&merged.region),
                    scx_make::skin_runs(&merged.region, &merged.joins),
                )
            }
            None => (profile, scx_make::skin_runs(region, &joins)),
        },
        Carried::Chain(chain) => {
            let joins = joins.first().map_or(&[][..], Vec::as_slice);
            (profile, vec![scx_make::chain_skin_runs(chain, joins)])
        }
    };
    let reach = profile.reach();
    let start = segs
        .first()
        .and_then(|s| Some((s.start(), s.tangents()?.0.normalized()?)))
        .ok_or(PathCause::Interval)?;
    let most = match frame {
        PathFrame::Shaped(shape) => shape.end_scale.max(1.0),
        PathFrame::Railed { .. } => 1.0,
    };
    let walk = Walk::new(&segs, res, reach * most)?;
    let lean = walk.lean(plane, start, frame, (&profile.loops(), zone))?;
    // a profile square to the path must not reach a bend's centre of curvature (PF1091),
    // as `scx_make::sweep` reads its arcs: decided up front, certified (module `bend`); an
    // oblique one's walls must cross its plane one way, the same rule for its reach read
    // through its lean ([`Walk::lean`]), refused as the exact sweep refuses an oblique
    // profile that folds (`LawFault::Crossing`, at the piece's start), under
    // `SweepFold::Allow` too (the fold route cuts square sections)
    let (folds, curvature) = match frame {
        PathFrame::Shaped(_) if lean > 1.0 => {
            let crossing = |piece: usize| -> PathSweepCause {
                let before = walk.lengths.iter().take(piece).fold(0.0, |a, l| a + l);
                let stop = Stop::At(before / walk.total);
                MakeError::Refused(Refusal::Law(scx_make::LawFault::Crossing { stop })).into()
            };
            if let Some(piece) = crate::bend::tight_at_a_start(&segs, reach * lean, zone) {
                return Err(crossing(piece));
            }
            let bends = crate::bend::clear_of_bends(
                &segs,
                reach * lean,
                zone,
                SweepFold::Refuse,
                budget,
                cx.stop,
            )
            .map_err(|e| match e {
                PathSweepCause::Make(MakeError::Refused(Refusal::TightArc { piece, .. })) => {
                    crossing(piece)
                }
                e => e,
            })?;
            (bends.folds, bends.most)
        }
        PathFrame::Shaped(shape)
            if !matches!(shape.orientation, scx_make::Orientation::Parallel { .. }) =>
        {
            let bends =
                crate::bend::clear_of_bends(&segs, reach * most, zone, fold, budget, cx.stop)?;
            (bends.folds, Vec::new())
        }
        _ => (Vec::new(), Vec::new()),
    };
    // a chain by a controlled frame runs along one smooth run only, as SolidCraft's
    // `sweep_sheet_with` refuses it (KC-18 item 4); a region's skins through corners (PF1275)
    // (a closed path's closing join is no corner to SolidCraft's `smooth_runs`)
    let inner = |j: &usize| j + 1 < segs.len();
    if matches!(profile, Carried::Chain(_)) && frame.controlled() && walk.corners.iter().any(inner)
    {
        return Err(PathSweepCause::Make(MakeError::Unsupported(
            Unsupported::OpenFrameAtCorner,
        )));
    }
    // rails along a path with corners: each run's own, cut at the corners (the pin's
    // `run_rails`), the rails up to a corner and the rails on from it
    let cut = match frame {
        PathFrame::Railed { rails, .. } => walk.run_rails(rails)?,
        PathFrame::Shaped(_) => Vec::new(),
    };
    let laws = match frame {
        PathFrame::Shaped(shape) => Laws::Shaped(shape),
        PathFrame::Railed { rails, fit } => {
            let mut guides = Vec::with_capacity(cut.len());
            for (k, run) in cut.iter().enumerate() {
                let from = match k.checked_sub(1) {
                    None => start,
                    Some(j) => {
                        walk.leaving(*walk.corners.get(j).ok_or(PathSweepCause::Station)?)?
                    }
                };
                guides.push(RailGuide::new(run, *fit, from, zone)?);
            }
            let points = rails_points(rails);
            Laws::Railed { guides, points }
        }
    };
    // a circle stretched across is an ellipse, which a section holds as two halves: every
    // section's circle is cut there, so the loft pairs them
    let (halved_region, halved_chain);
    let stretch = matches!(&laws, Laws::Railed { guides, .. }
        if guides.first().is_some_and(|g| g.fit() == RailFit::Stretch));
    let profile = match profile {
        Carried::Region(region) if stretch => {
            halved_region = halves(region, res)?;
            Carried::Region(&halved_region)
        }
        Carried::Chain(chain) if stretch => {
            halved_chain = halves_chain(chain, res).map_err(PathSweepCause::Cap)?;
            Carried::Chain(&halved_chain)
        }
        _ => profile,
    };
    let loops = profile.loops();
    let (mut runs, placed, middle, creases) = walk.stations(plane, &laws, zone, reach, &loops)?;
    // an oblique profile keeps clear of itself where the path comes back near itself
    // (PF2805, `scx_make::Stretches`), read through the stations' own frames
    if lean > 1.0 {
        walk.clear_of_itself(&runs, plane, start, (reach, &curvature), zone)?;
    }
    let shifted = if walk.closed && !walk.closes_on_corner() {
        let shift = runs.len() == 1 && matches!(profile, Carried::Region(_));
        close(&mut runs, &loops, zone, shift)?
    } else {
        false
    };
    let stations = runs.iter().map(Vec::len).sum::<usize>() - (runs.len() - 1);
    let body = match profile {
        Carried::Region(region) => {
            if let ([run], true) = (runs.as_slice(), shifted) {
                joined(region, run, &kept, cx, budget)?
            } else if let ([run], false) = (runs.as_slice(), walk.closed) {
                lofted(region, run, &kept, &creases, cx, budget)?
            } else {
                stitched(region, &runs, &loops, &kept, walk.closed, cx, budget)?
            }
        }
        Carried::Chain(chain) => sheets(
            chain.segments(),
            &runs,
            kept_at(&kept, 0),
            &creases,
            cx,
            budget,
        )?,
    };
    Ok(Made {
        body,
        faces: PathSwept {
            basis: Some(Basis::Sampled {
                owed: Owed::PathSkin,
            }),
            stations,
            placed,
            middle,
            folds,
        },
    })
}

/// An open path with no corner: each loop's tube the loft through the sections, cut at the
/// sections `creases` ([`creases`]), the holes' subtracted from the outer one's.
fn lofted(
    region: &Region,
    run: &[Placed],
    kept: &[Option<Vec<bool>>],
    creases: &[usize],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, PathSweepCause> {
    let mut tube = |segments: &[Segment],
                    joins: Option<&[bool]>,
                    cx: &mut Cx<'_>|
     -> Result<Brep, PathSweepCause> {
        let sections = run
            .iter()
            .map(|p| {
                let (f, map) = p.local()?;
                let section = Section::new(f, mapped(segments, &map)?);
                // a joined run is one curve of each section, lofted into one wall (PF2618)
                Ok(match joins {
                    Some(j) => section.with_joins(j.to_vec()),
                    None => section,
                })
            })
            .collect::<Result<Vec<_>, PathSweepCause>>()?;
        Ok(cx
            .metered(budget, |cx| {
                loft(&sections, &Loft::new().with_corners(creases.to_vec()), cx)
            })?
            .body)
    };
    let mut body = tube(region.outer().segments(), kept_at(kept, 0), cx)?;
    for (h, hole) in region.holes().iter().enumerate() {
        let tool = tube(hole.segments(), kept_at(kept, h + 1), cx)?;
        body = boolean(&body, &tool, BooleanOp::Subtract, cx)
            .map_err(PathSweepCause::Boolean)?
            .body;
    }
    Ok(body)
}

/// A closed smooth path whose last section lands on the first shifted round its loops
/// ([`close`]): each loop skinned through the stations with joined ends
/// (`scx_make::loft::sweep_stations`, the pin's `sweep_stations` with `Ends::Joined`), the
/// holes' tubes taken from the outer one's.
fn joined(
    region: &Region,
    run: &[Placed],
    kept: &[Option<Vec<bool>>],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, PathSweepCause> {
    let zone = cx.doc.resolution().zone().mm();
    let maps = run.iter().map(Placed::map).collect::<Result<Vec<_>, _>>()?;
    // the profile in its own plane: the world's x, y plane, which each station's map places
    let flat = Placed {
        origin: Point3::ORIGIN,
        x: Vec3::X,
        y: Vec3::Y,
        u: 0.0,
        along: Vec3::Z,
    };
    let mut tube = |segments: &[Segment],
                    joins: Option<&[bool]>,
                    cx: &mut Cx<'_>|
     -> Result<Brep, PathSweepCause> {
        let profile = sides(&flat, &loop_sides(segments, joins, zone)?)?;
        Ok(cx
            .metered(budget, |cx| {
                sweep_stations(&profile, &maps, StationEnds::Joined, cx)
            })?
            .body)
    };
    let mut body = tube(region.outer().segments(), kept_at(kept, 0), cx)?;
    for (h, hole) in region.holes().iter().enumerate() {
        let tool = tube(hole.segments(), kept_at(kept, h + 1), cx)?;
        body = boolean(&body, &tool, BooleanOp::Subtract, cx)
            .map_err(PathSweepCause::Boolean)?
            .body;
    }
    Ok(body)
}

/// A closed path, or one with corners (module docs): each loop's sheet lofted along each run,
/// the runs meeting on their shared mitre sections, an open path's ends capped, all stitched
/// into one solid (a hole's tube round a closed path is a cavity of it).
fn stitched(
    region: &Region,
    runs: &[Vec<Placed>],
    loops: &[&[Segment]],
    kept: &[Option<Vec<bool>>],
    closed: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, PathSweepCause> {
    let zone = cx.doc.resolution().zone().mm();
    let mut sheets = Vec::with_capacity(loops.len() * runs.len() + 2);
    for (l, segments) in loops.iter().enumerate() {
        let flat = loop_sides(segments, kept_at(kept, l), zone)?;
        for run in runs {
            let sections = run
                .iter()
                .map(|p| sides(p, &flat))
                .collect::<Result<Vec<_>, _>>()?;
            let sheet = cx.metered(budget, |cx| {
                loft_sheet(&sections, ROUND_DEGREE, [Leave::default(); 2], cx)
            })?;
            sheets.push(sheet.body);
        }
    }
    if !closed {
        let ends = [
            runs.first().and_then(|r| r.first()),
            runs.last().and_then(|r| r.last()),
        ];
        for end in ends {
            let end = end.ok_or(PathSweepCause::Station)?;
            sheets.push(cap(region, end, cx)?);
        }
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let stitched = cx
        .metered(budget, |cx| stitch(&refs, Want::Solid, cx))
        .map_err(PathSweepCause::Stitch)?;
    Ok(stitched.done.body)
}

/// A chain's sheet (module docs): its sheet lofted along each run, the runs of a path with
/// corners stitched on their shared mitre sections into one sheet; one run (a smooth path,
/// open or closed) is its one sheet, cut at the sections `creases` ([`creases`]; an oblique
/// chain's along a smooth open path, PF2862). A mitre edge the stitch leaves open is
/// `Unsupported::CornerSeamOpen`, never a slit left in the sheet.
fn sheets(
    segments: &[Segment],
    runs: &[Vec<Placed>],
    kept: Option<&[bool]>,
    creases: &[usize],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Brep, PathSweepCause> {
    let flat = loop_sides(segments, kept, cx.doc.resolution().zone().mm())?;
    let mut sheets = Vec::with_capacity(runs.len());
    for run in runs {
        let sections = run
            .iter()
            .map(|p| sides(p, &flat))
            .collect::<Result<Vec<_>, _>>()?;
        let sheet = cx.metered(budget, |cx| match (runs.len(), creases) {
            (1, [_, ..]) => loft_sheet_with_corners(&sections, creases, cx),
            _ => loft_sheet(&sections, ROUND_DEGREE, [Leave::default(); 2], cx),
        })?;
        sheets.push(sheet.body);
    }
    if sheets.len() == 1
        && let Some(one) = sheets.pop()
    {
        return Ok(one);
    }
    // perf: the free-form corner case (research 88, kc-make5 slice 2) costs 318.4M per op
    // against the app's 139.9M (2.3x): the skin through the stations and this stitch, which the
    // app skips (it leaves its runs unsewn, docs/12 `sheet-arc-corner-sewn-over`). SD56.
    let refs: Vec<&Brep> = sheets.iter().collect();
    let stitched = cx
        .metered(budget, |cx| stitch(&refs, Want::Sheets, cx))
        .map_err(PathSweepCause::Stitch)?;
    if !stitched.report.left.is_empty() {
        return Err(MakeError::Unsupported(Unsupported::CornerSeamOpen {
            open: stitched.report.left.len(),
        })
        .into());
    }
    Ok(stitched.done.body)
}

/// The planar face closing an open cornered path's end: the region carried onto its (square)
/// section ([`Placed::local`]).
fn cap(region: &Region, end: &Placed, cx: &mut Cx<'_>) -> Result<Brep, PathSweepCause> {
    let (f, map) = end.local()?;
    let holes = region
        .holes()
        .iter()
        .map(|h| mapped(h.segments(), &map))
        .collect::<Result<Vec<_>, _>>()?;
    let placed = Region::new(
        mapped(region.outer().segments(), &map)?,
        holes,
        cx.doc.resolution(),
    )
    .map_err(PathSweepCause::Cap)?;
    Ok(sheet(&[placed], &f, cx)?.body)
}

/// `segments` carried by `map` (`scx_make::mapped`, the one rule the exact sweep's skin
/// takes), its faults as this sweep's causes.
fn mapped(segments: &[Segment], map: &Affine) -> Result<Vec<Segment>, PathSweepCause> {
    scx_make::mapped(segments, map).map_err(|e| match e {
        MapFault::Segment(_) => PathSweepCause::Segment,
        MapFault::Frame => PathSweepCause::Station,
        MapFault::Curve(c) => PathSweepCause::Make(c.into()),
    })
}

/// `region` with each whole circle as its two halves from its seam (`scx_make::halves`).
fn halves(region: &Region, res: Resolution) -> Result<Region, PathSweepCause> {
    scx_make::halves(region, res).map_err(PathSweepCause::Cap)
}

/// What places the profile at a free-form path's stations: the shape laws, or guide rails
/// read from the path's start.
enum Laws<'a> {
    Shaped(&'a Shape),
    /// Each run's guide, from the path's start and then from each corner, and the most control
    /// points of a whole rail (the stations' least count).
    Railed {
        guides: Vec<RailGuide<'a>>,
        points: usize,
    },
}

/// `g` after `t` (the profile placed by `t`, then carried by `g` from where `g` reads it
/// drawn): `t`'s alone where there is none.
fn after(g: &Placement, t: Option<&Placement>) -> Placement {
    match t {
        None => *g,
        Some(t) => Placement {
            from: t.from,
            at: g.at + g.apply(t.at - g.from),
            m: t.m.map(|v| g.apply(v)),
        },
    }
}

/// `p` then the linear map `f` about the point `x`.
fn about(p: &Placement, x: Point3, f: impl Fn(Vec3) -> Vec3) -> Placement {
    Placement {
        from: p.from,
        at: x + f(p.at - x),
        m: p.m.map(&f),
    }
}

/// The most control points of any of the rails.
fn rails_points(rails: &Rails) -> usize {
    let n = |r: &Rail| r.control_points();
    match rails {
        Rails::One(a) => n(a),
        Rails::Two(a, b) => n(a).max(n(b)),
    }
}

/// A free-form path's segments with their lengths, its corners, and whether it ends where it
/// starts.
struct Walk<'a> {
    segs: &'a [PathSeg],
    lengths: Vec<f64>,
    total: f64,
    /// The joins (segment `j` to `j + 1`) that are corners, in order; a closed path's
    /// closing join (the last segment to the first) last, as `segs.len() - 1`.
    corners: Vec<usize>,
    closed: bool,
}

impl<'a> Walk<'a> {
    /// The walk of `segs`, its joints read for a section reaching at most `reach`
    /// (`scx_make::is_smooth_joint`, the exact sweep's rule).
    fn new(segs: &'a [PathSeg], res: Resolution, reach: f64) -> Result<Self, PathSweepCause> {
        let zone = res.zone().mm();
        let lengths: Vec<f64> = segs
            .iter()
            .map(|s| s.length().ok_or(PathCause::Interval))
            .collect::<Result<_, _>>()?;
        let total: f64 = lengths.iter().sum();
        if !(total > 0.0 && total.is_finite()) {
            return Err(PathCause::Interval.into());
        }
        let unit = |t: Vec3| t.normalized().ok_or(PathCause::Interval);
        let mut corners = Vec::new();
        for (join, w) in segs.windows(2).enumerate() {
            let [a, b] = w else { continue };
            let (Some((_, ta)), Some((tb, _))) = (a.tangents(), b.tangents()) else {
                return Err(PathCause::Interval.into());
            };
            if !is_smooth_joint(unit(ta)?, unit(tb)?, reach, res) {
                corners.push(join);
            }
        }
        let (Some(first), Some(last)) = (segs.first(), segs.last()) else {
            return Err(PathCause::Interval.into());
        };
        let closed = first.start().distance(last.end()) <= zone;
        if closed {
            let (Some((t0, _)), Some((_, t1))) = (first.tangents(), last.tangents()) else {
                return Err(PathCause::Interval.into());
            };
            if !is_smooth_joint(unit(t1)?, unit(t0)?, reach, res) {
                corners.push(segs.len() - 1);
            }
        }
        Ok(Self {
            segs,
            lengths,
            total,
            corners,
            closed,
        })
    }

    /// How far a plain profile drawn oblique to the path at its start leans (PF2693): `1 /
    /// |n . t0|`, `n` its plane's normal and `t0` the start's unit tangent; `1` for a profile
    /// square to the path (within [`G1_TANGENTS`]), for laws or rails, and along a closed path
    /// or one with a corner (which take only a square profile, [`Walk::stations`]).
    ///
    /// The profile is carried rigidly by the rotation-minimising frame, which turns at `kappa
    /// B` per unit of path (`B` the binormal): its point `w` off the path crosses its carried
    /// plane at `n . t + kappa w . (n x B)`, where `n . t` stays `n . t0` and the second term
    /// is at most `kappa |w|`. So the walls cross the plane one way, and do not fold, wherever
    /// `kappa` times the reach stays under `|n . t0|`: the bend rule (module `bend`) for the
    /// reach divided by `|n . t0|`. For a square profile that is the bend rule itself.
    ///
    /// # Errors
    ///
    /// [`Refusal::Placement`] for a plane that holds the start's tangent (`|n . t0|` not
    /// past its rounding, `gamma(8)`): the profile lies along the path and sweeps nothing;
    /// and, as for such a plane, for one a hair off holding it where a line segment of the
    /// profile `loops` lies within the zone of a line along the tangent, whose wall would
    /// be an edge, not a face (`scx_make::collapsed_wall`, PF3158).
    fn lean(
        &self,
        plane: &Frame,
        (p0, t0): (Point3, UnitVec3),
        frame: &PathFrame,
        (loops, zone): (&[&[Segment]], f64),
    ) -> Result<f64, PathSweepCause> {
        let tilt = (plane.z().as_vec() - t0.as_vec()).length();
        let plain = matches!(frame, PathFrame::Shaped(shape) if *shape == Shape::PLAIN);
        if !plain || tilt <= G1_TANGENTS || self.closed || !self.corners.is_empty() {
            return Ok(1.0);
        }
        let across = plane.z().dot(*t0).abs();
        if across.is_nan()
            || across <= gamma(8)
            || scx_make::collapsed_wall(
                loops.iter().copied().flatten(),
                (plane.x().as_vec(), plane.y().as_vec()),
                t0.as_vec(),
                zone,
            )
        {
            let offset = plane.origin().distance(p0);
            return Err(MakeError::Refused(Refusal::Placement { offset, tilt }).into());
        }
        Ok(1.0 / across)
    }

    /// An oblique plain profile's sections, placed at the stations `runs` (one run: a smooth
    /// open path), keep clear of each other where the path comes back near itself (PF2805,
    /// `scx_make::Stretches`): the path cut at the stations, each stretch the segment's own
    /// piece between them (a span's by [`SpaceBezier::between`] at its arc-length parameters,
    /// the stations' own), its normal its start station's frame, turning over it at most its
    /// segment's proved curvature (`curvature`, module `bend`) times its control polygon's
    /// length, or as far as the next station's frame where that is farther (the skin's own
    /// frames, Sampled with it, [`Owed::PathSkin`]); on a path in one plane, its pieces turned
    /// with the tangent in closed form. The reach is the profile's from its plane's origin
    /// (`reach`) and the origin's offset from the path's start, which the stations keep within
    /// the zone.
    ///
    /// # Errors
    ///
    /// `Refusal::MeetsItself` for two parts of the path not proved apart;
    /// [`PathSweepCause::Station`] where a station does not lie on the path.
    fn clear_of_itself(
        &self,
        runs: &[Vec<Placed>],
        plane: &Frame,
        (p0, t0): (Point3, UnitVec3),
        (reach, curvature): (f64, &[f64]),
        zone: f64,
    ) -> Result<(), PathSweepCause> {
        let n0 = plane.z().as_vec();
        let offset = plane.origin().distance(p0);
        let sections = scx_make::Sections {
            reach: reach + offset,
            off: n0.dot(p0 - plane.origin()).abs(),
            lean: n0.dot(t0.as_vec()).abs(),
        };
        let normal = |p: &Placed| {
            p.x.cross(p.y)
                .normalized()
                .map(UnitVec3::as_vec)
                .ok_or(PathSweepCause::Station)
        };
        let angle = |a: Vec3, b: Vec3| fmath::atan2(a.cross(b).length(), a.dot(b));
        let mut stretches = scx_make::Stretches::new();
        for run in runs {
            for pair in run.windows(2) {
                let [from, to] = pair else { continue };
                if to.u <= from.u {
                    continue;
                }
                let (n_from, n_to) = (normal(from)?, normal(to)?);
                let (i, x0, x1) = self.span_of(from.u, to.u)?;
                let seg = self.segs.get(i).ok_or(PathSweepCause::Station)?;
                let kappa = curvature.get(i).copied().ok_or(PathSweepCause::Station)?;
                let at = [from.u, to.u];
                match *seg {
                    PathSeg::Line { a, b } => {
                        let slack = angle(n_from, n_to);
                        stretches.line((a.lerp(b, x0), a.lerp(b, x1)), n_from, slack, at, i);
                    }
                    PathSeg::Arc {
                        centre,
                        axis,
                        angle: whole,
                        ..
                    } => {
                        let k = axis.normalized().ok_or(PathCause::Interval)?;
                        let (start, _) = seg.along(x0).ok_or(PathCause::Interval)?;
                        let part = whole * (x1 - x0);
                        let turned = scx_make::Rotation::about(k, part).apply(n_from);
                        let slack = angle(turned, n_to);
                        stretches.arc((centre, k, start, part), n_from, slack, at, i);
                    }
                    PathSeg::Bezier(b) => {
                        let t0 = b.param_along(x0).ok_or(PathCause::Interval)?;
                        let t1 = b.param_along(x1).ok_or(PathCause::Interval)?;
                        let piece = b.between(t0, t1).ok_or(PathCause::Interval)?;
                        stretches
                            .span(piece.ctrl(), (n_from, n_to), kappa, at)
                            .ok_or(PathCause::Interval)?;
                    }
                }
            }
        }
        stretches
            .clear_of_itself(&sections, zone)
            .map_err(|r| MakeError::Refused(r).into())
    }

    /// The segment holding the path between the fractions `a < b`, and their fractions of
    /// its own length (as [`Walk::at`] reads them).
    fn span_of(&self, a: f64, b: f64) -> Result<(usize, f64, f64), PathSweepCause> {
        let mid = 0.5 * (a + b) * self.total;
        let mut before = 0.0;
        let last = self.segs.len().saturating_sub(1);
        for (i, &l) in self.lengths.iter().enumerate() {
            if mid <= before + l || i == last {
                let x = |f: f64| {
                    if l > 0.0 {
                        ((f * self.total - before) / l).clamp(0.0, 1.0)
                    } else {
                        0.0
                    }
                };
                return Ok((i, x(a), x(b)));
            }
            before += l;
        }
        Err(PathSweepCause::Station)
    }

    /// The corner at join `join` (segment `join` to `join + 1`; a closed path's closing join
    /// is the last segment to the first), as `corner_turn` reads it.
    fn corner(&self, join: usize) -> Result<scx_make::Corner, PathSweepCause> {
        let (at, t0) = self.arriving(join)?;
        let (_, t1) = self.leaving(join)?;
        Ok(corner_turn(t0, t1, at, join + 1)
            .map_err(MakeError::from)?
            .0)
    }

    /// The point of join `join` and the unit tangent arriving there.
    fn arriving(&self, join: usize) -> Result<(Point3, UnitVec3), PathSweepCause> {
        let seg = self.segs.get(join).ok_or(PathCause::Interval)?;
        let (_, t) = seg.tangents().ok_or(PathCause::Interval)?;
        Ok((seg.end(), t.normalized().ok_or(PathCause::Interval)?))
    }

    /// The point of join `join` and the unit tangent leaving there.
    fn leaving(&self, join: usize) -> Result<(Point3, UnitVec3), PathSweepCause> {
        let at = self.segs.get(join).ok_or(PathCause::Interval)?.end();
        let next = self.segs.get(join + 1).or_else(|| self.segs.first());
        let (t, _) = next
            .and_then(PathSeg::tangents)
            .ok_or(PathCause::Interval)?;
        Ok((at, t.normalized().ok_or(PathCause::Interval)?))
    }

    /// Each run's rails (the pin's `run_rails`): the rails cut at each corner in turn, the
    /// rails up to it one run's and the rest going on; along a path with no corner, the rails.
    ///
    /// # Errors
    ///
    /// The rails' [`RailFault::NoCorner`](scx_make::RailFault::NoCorner) where a rail does not
    /// turn with the path, and [`RailFault::ClosingCorner`](scx_make::RailFault::ClosingCorner)
    /// for a closed path that closes on a corner (a rail runs from start to end).
    fn run_rails(&self, rails: &Rails) -> Result<Vec<Rails>, PathSweepCause> {
        if self.closes_on_corner() {
            let fault = scx_make::LawFault::Rail {
                rail: 0,
                stop: Stop::Corner(self.corners.len() - 1),
                fault: scx_make::RailFault::ClosingCorner,
            };
            return Err(MakeError::Refused(Refusal::Law(fault)).into());
        }
        let mut out = Vec::with_capacity(self.corners.len() + 1);
        let mut rest = rails.clone();
        for (j, &join) in self.corners.iter().enumerate() {
            let (head, tail) = rest.cut_at(&self.corner(join)?, j)?;
            out.push(head);
            rest = tail;
        }
        out.push(rest);
        Ok(out)
    }

    /// Whether a closed path closes on a corner.
    fn closes_on_corner(&self) -> bool {
        self.closed && self.corners.last() == Some(&(self.segs.len() - 1))
    }

    /// The point and unit tangent a fraction `f` of the way along by arc length.
    fn at(&self, f: f64) -> Result<(Point3, Vec3), PathSweepCause> {
        let mut left = f.clamp(0.0, 1.0) * self.total;
        let last = self.segs.len().saturating_sub(1);
        for (i, (seg, &l)) in self.segs.iter().zip(&self.lengths).enumerate() {
            if left <= l || i == last {
                let x = if l > 0.0 { (left / l).min(1.0) } else { 0.0 };
                return seg.along(x).ok_or_else(|| PathCause::Interval.into());
            }
            left -= l;
        }
        Err(PathCause::Interval.into())
    }

    /// The joints' fractions, after the start: joint `j` ends segment `j`.
    fn joints(&self) -> Vec<f64> {
        self.lengths
            .iter()
            .scan(0.0, |run, l| {
                *run += l;
                Some(*run / self.total)
            })
            .take(self.lengths.len().saturating_sub(1))
            .collect()
    }

    /// The tangent's turn (radians): arcs in closed form, spans by sampled tangents.
    fn turn(&self) -> f64 {
        self.segs
            .iter()
            .map(|s| match *s {
                PathSeg::Line { .. } => 0.0,
                PathSeg::Arc { angle, .. } => angle.abs(),
                PathSeg::Bezier(b) => {
                    let ts: Vec<Vec3> = (0..=TURN_SAMPLES)
                        .filter_map(|i| b.derivative(i as f64 / TURN_SAMPLES as f64))
                        .filter_map(|d| d.normalized().map(UnitVec3::as_vec))
                        .collect();
                    ts.windows(2)
                        .map(|w| match w {
                            [a, c] => fmath::atan2(a.cross(*c).length(), a.dot(*c)),
                            _ => 0.0,
                        })
                        .sum()
                }
            })
            .sum()
    }

    /// The joints (fractions, of [`Walk::joints`]) where an oblique profile's walls crease
    /// past the zone (PF2847, [`creases`]): the carrying turn `kappa B` jumps there by `|t x
    /// dk|`, `dk` the jump in the path's curvature vector, so a point `w` of the profile
    /// changes its speed by at most `|dk| |w|` across the section there; one skin through the
    /// stations either side of it, at most `h` apart along the path, then rounds the crease
    /// off by less than `|dk| reach h`. A joint is cut where that may pass the zone: a jump of
    /// curvature, not the rounding between two spans of one circle's cubic approximation (of
    /// one curvature at both ends).
    fn creased(
        &self,
        joints: &[f64],
        at: &[f64],
        reach: f64,
        zone: f64,
    ) -> Result<Vec<f64>, PathSweepCause> {
        let mut out = Vec::new();
        for (j, &u) in joints.iter().enumerate() {
            let (Some(a), Some(b)) = (self.segs.get(j), self.segs.get(j + 1)) else {
                return Err(PathCause::Interval.into());
            };
            let (Some((_, ka)), Some((kb, _))) = (a.curvatures(), b.curvatures()) else {
                return Err(PathCause::Interval.into());
            };
            // the stations beside the joint, which is one of them
            let k = at.partition_point(|&x| x < u);
            let before = k
                .checked_sub(1)
                .and_then(|i| at.get(i))
                .map_or(0.0, |&x| u - x);
            let after = at.get(k + 1).map_or(0.0, |&x| x - u);
            let h = before.max(after) * self.total;
            if (kb - ka).length() * reach * h > zone {
                out.push(u);
            }
        }
        Ok(out)
    }

    /// The sections at the stations, in runs between the corners (module docs): each run's
    /// last section the mitre its next run starts on, the square stations near a mitre slid
    /// towards it ([`Walk::ramp`]). `reach` is the profile's, unscaled.
    fn stations(
        &self,
        plane: &Frame,
        laws: &Laws<'_>,
        zone: f64,
        reach: f64,
        loops: &[&[Segment]],
    ) -> Result<Stations, PathSweepCause> {
        let (p0, t0v) = self.at(0.0)?;
        let t0 = t0v.normalized().ok_or(PathCause::Interval)?;
        let offset = plane.origin().distance(p0);
        let tilt = (plane.z().as_vec() - t0v).length();
        let square = !matches!(
            laws,
            Laws::Shaped(Shape {
                orientation: scx_make::Orientation::Parallel { .. },
                ..
            })
        );
        // A plain profile not square to the path is carried rigidly from where it lies along
        // a smooth open path (PF2693), as the pin's curve sweep carries it and as
        // `scx_make::sweep` does along lines and arcs (PF1046); [`Walk::lean`] proved the walls
        // cross its plane one way. Laws, rails, corners and closed paths still need it
        // square.
        let oblique = tilt > G1_TANGENTS
            && matches!(laws, Laws::Shaped(shape) if **shape == Shape::PLAIN)
            && !self.closed
            && self.corners.is_empty();
        if !(offset <= zone && (!square || oblique || tilt <= G1_TANGENTS)) {
            return Err(MakeError::Refused(Refusal::Placement { offset, tilt }).into());
        }
        let (twist, rail_points) = match laws {
            Laws::Shaped(shape) => (shape.twist.abs(), 0),
            Laws::Railed { points, .. } => (0.0, *points),
        };
        let by_turn = ((twist + self.turn()).to_degrees()).ceil();
        let n = if by_turn.is_finite() && by_turn >= 0.0 {
            by_turn as usize
        } else {
            MAX_SKIN_STATIONS
        }
        .max(rail_points.saturating_sub(1))
        .clamp(MIN_SKIN_STATIONS, MAX_SKIN_STATIONS);
        let joints = self.joints();
        // the even fractions, but one within `zone` of a joint along the path, which the joint
        // stands for (two stations there would be one section twice)
        let near_joint = |u: f64| joints.iter().any(|&j| (u - j).abs() * self.total <= zone);
        let mut at: Vec<f64> = (0..=n)
            .map(|j| j as f64 / n as f64)
            .filter(|&u| !near_joint(u))
            .collect();
        at.extend(joints.iter().copied());
        at.sort_by(f64::total_cmp);
        at.dedup();
        // An oblique profile's walls crease at a joint where the path's curvature jumps
        // (PF2847, [`creases`]), where its skin is cut: each piece between the cuts then needs
        // sections enough for the skin's degree across them on its own, `ROUND_DEGREE + 1`,
        // but one too short to hold them clear of its joints
        let creased = if oblique {
            self.creased(&joints, &at, reach, zone)?
        } else {
            Vec::new()
        };
        if !creased.is_empty() {
            let ends: Vec<f64> = core::iter::once(0.0)
                .chain(creased.iter().copied())
                .chain(core::iter::once(1.0))
                .collect();
            for w in ends.windows(2) {
                let [a, b] = *w else { continue };
                let inside = at.iter().filter(|&&u| u > a && u < b).count();
                if inside + 1 < ROUND_DEGREE {
                    at.retain(|&u| !(u > a && u < b));
                    at.extend(
                        (1..ROUND_DEGREE)
                            .map(|k| a + (b - a) * (k as f64 / ROUND_DEGREE as f64))
                            .filter(|&u| !near_joint(u)),
                    );
                }
            }
        }
        at.sort_by(f64::total_cmp);
        at.dedup();

        // The frame chain: the reference axis r carried by double reflection, turned at a
        // corner by the corner's rotation (the arriving and the leaving station both kept),
        // and round a closed path its closing turn spread over the path (module docs).
        // the reference axis at the start, square to the tangent: the plane's own x axis, or
        // for an oblique profile its x (else y) axis taken square to the tangent
        let r0 = if oblique {
            let square_to = |v: Vec3| (v - t0v * v.dot(t0v)).normalized();
            square_to(plane.x().as_vec())
                .or_else(|| square_to(plane.y().as_vec()))
                .ok_or(PathSweepCause::Station)?
                .as_vec()
        } else {
            plane.x().as_vec()
        };
        let mut r = r0;
        let (mut x, mut t) = (p0, t0v);
        let mut prev = 0.0;
        let mut chain = Vec::with_capacity(at.len() + self.corners.len());
        let mut mitres = Vec::with_capacity(self.corners.len());
        let unit = |v: Vec3| v.normalized().ok_or(PathSweepCause::Station);
        for &u in &at {
            let corner = self
                .corners
                .iter()
                .find(|&&j| joints.get(j) == Some(&u))
                .copied();
            // a corner's tangents are its segments' own: the arc-length walk may round onto
            // the leaving segment there
            let tangent = |i: usize, end: bool| {
                self.segs
                    .get(i)
                    .and_then(PathSeg::tangents)
                    .map(|(a, b)| if end { b } else { a })
                    .ok_or(PathCause::Interval)
            };
            let turn = corner
                .map(|join| -> Result<_, PathCause> {
                    let at = self.segs.get(join).ok_or(PathCause::Interval)?.end();
                    Ok((join, (at, tangent(join, true)?), tangent(join + 1, false)?))
                })
                .transpose()?;
            for j in 1..=SUBSTEPS {
                let f = prev + (u - prev) * (j as f64 / SUBSTEPS as f64);
                let (x1, t1) = match turn {
                    Some((_, end, _)) if j == SUBSTEPS => end,
                    _ => self.at(f)?,
                };
                (r, x, t) = (reflect(r, x, t, x1, t1).unwrap_or(r), x1, t1);
            }
            prev = u;
            chain.push(CurveStation {
                param: u,
                at: x,
                tangent: unit(t)?,
                normal: unit(r)?,
            });
            if let Some((join, _, leaving)) = turn {
                let (corner, whole, half) =
                    corner_turn(unit(t)?, unit(leaving)?, x, join + 1).map_err(MakeError::from)?;
                mitres.push((chain.len() - 1, corner, half, whole));
                (r, t) = (whole.apply(r), leaving);
                chain.push(CurveStation {
                    param: u,
                    at: x,
                    tangent: unit(t)?,
                    normal: unit(r)?,
                });
            }
        }
        if self.closes_on_corner() {
            // the closing corner: the start's tangent leaves the end, and the frame turned
            // onto it closes (spread like a smooth closed path's)
            let last = chain.last().ok_or(PathSweepCause::Station)?;
            let leaving = self
                .segs
                .first()
                .and_then(PathSeg::tangents)
                .ok_or(PathCause::Interval)?
                .0;
            let (corner, whole, half) =
                corner_turn(last.tangent, unit(leaving)?, last.at, 0).map_err(MakeError::from)?;
            let station = CurveStation {
                param: last.param,
                at: last.at,
                tangent: unit(leaving)?,
                normal: unit(whole.apply(last.normal.as_vec()))?,
            };
            mitres.push((chain.len() - 1, corner, half, whole));
            chain.push(station);
        }
        if self.closed {
            spread_closing(&mut chain);
        }
        let place = |c: &CurveStation, tangent: UnitVec3, normal: Vec3| {
            Ok::<_, PathSweepCause>(Station {
                at: c.at,
                tangent,
                turn: frame_rotation((t0, r0), (tangent, normal)).ok_or(PathSweepCause::Station)?,
            })
        };
        // Rails: the section each run starts from, the run before's arriving section turned
        // through the corner about its point, then carried by the run's own rails (the pin's
        // `cornered_controlled`, `at_start`); the first run starts from the profile as drawn.
        // station `i`'s run: the mitres before it (a mitre's leaving station is the next run's)
        let run_of = |i: usize| mitres.iter().filter(|(m, ..)| *m < i).count();
        // each station carried by its run's rails, walked in order along the run from its start
        // (the pin's `rail_crossing` walk: each crossing at or after the station before's)
        let mut carried: Vec<Placement> = Vec::new();
        if let Laws::Railed { guides, .. } = laws {
            carried.reserve(chain.len());
            let mut walk = None;
            for (i, c) in chain.iter().enumerate() {
                let k = run_of(i);
                let guide = guides.get(k).ok_or(PathSweepCause::Station)?;
                let from = match walk {
                    Some((run, at)) if run == k => at,
                    _ => guide.start(),
                };
                let (placed, at) = guide.place((c.at, c.tangent), Stop::At(c.param), from)?;
                walk = Some((k, at));
                carried.push(placed);
            }
        }
        let mut starts: Vec<Option<Placement>> = vec![None];
        if let Laws::Railed { .. } = laws {
            for (k, &(m, corner, _, whole)) in mitres.iter().enumerate() {
                let carried = carried.get(m).ok_or(PathSweepCause::Station)?;
                let arriving = after(carried, starts.get(k).copied().flatten().as_ref());
                starts.push(Some(about(&arriving, corner.at, |v| whole.apply(v))));
            }
        }
        let bare = |i: usize| -> Result<Placement, PathSweepCause> {
            let c = chain.get(i).ok_or(PathSweepCause::Station)?;
            Ok(match laws {
                Laws::Shaped(shape) => {
                    let station = place(c, c.tangent, c.normal.as_vec())?;
                    placement_at(&station, plane.z(), shape, (p0, t0), c.param)?
                }
                Laws::Railed { .. } => {
                    let carried = carried.get(i).ok_or(PathSweepCause::Station)?;
                    after(carried, starts.get(run_of(i)).copied().flatten().as_ref())
                }
            })
        };
        // A profile kept upright to a direction turns with each corner, as the section through
        // a mitre must, and turns back about the path to the direction's frame evenly along the
        // run after it, as a twist (SolidCraft's `cornered_controlled`, `direction_offset`):
        // run `k + 1`'s turn at its start is the angle about its leaving tangent from the
        // law's section to the arriving one turned through corner `k`, with the run's span.
        let upright = matches!(
            laws,
            Laws::Shaped(Shape {
                orientation: scx_make::Orientation::Direction { .. },
                ..
            })
        );
        let mut offsets: Vec<(f64, f64, f64)> = Vec::new();
        if upright {
            let x = plane.x().as_vec();
            for (k, &(m, _, _, whole)) in mitres.iter().enumerate().take(self.corners.len()) {
                let c = chain.get(m + 1).ok_or(PathSweepCause::Station)?;
                let t = c.tangent.as_vec();
                let flat = |v: Vec3| v - t * v.dot(t);
                let want = flat(bare(m + 1)?.apply(x));
                let have = flat(whole.apply(bare(m)?.apply(x)));
                let end = mitres
                    .get(k + 1)
                    .and_then(|&(n, ..)| chain.get(n))
                    .map_or(1.0, |e| e.param);
                offsets.push((
                    fmath::atan2(want.cross(have).dot(t), want.dot(have)),
                    c.param,
                    end,
                ));
            }
        }
        let law = |i: usize| -> Result<Placement, PathSweepCause> {
            let placed = bare(i)?;
            let back = run_of(i).checked_sub(1).and_then(|k| offsets.get(k));
            let (Some(&(turn, u0, u1)), Some(c)) = (back, chain.get(i)) else {
                return Ok(placed);
            };
            let share = if u1 > u0 {
                ((c.param - u0) / (u1 - u0)).clamp(0.0, 1.0)
            } else {
                1.0
            };
            let (sin, cos) = fmath::sin_cos(turn * (1.0 - share));
            let t = c.tangent.as_vec();
            Ok(about(&placed, c.at, |v| {
                v * cos + t.cross(v) * sin + t * (t.dot(v) * (1.0 - cos))
            }))
        };
        let square = |i: usize| -> Result<Placed, PathSweepCause> {
            let c = chain.get(i).ok_or(PathSweepCause::Station)?;
            Ok(Placed::of(&law(i)?, plane, c.param, c.tangent.as_vec()))
        };
        // the profile's placements at the start, the station nearest half way and the end
        // (three more of the laws' closed forms, not one a station)
        let half = chain
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| (a.param - 0.5).abs().total_cmp(&(b.param - 0.5).abs()));
        let (Some((h, half)), false) = (half, chain.is_empty()) else {
            return Err(PathSweepCause::Station);
        };
        let placed = [law(0)?, law(h)?, law(chain.len() - 1)?];
        let middle = half.param;
        let mut runs = vec![Vec::new()];
        let mut slides: Vec<[Option<Slide>; 2]> = vec![[None, None]];
        let mut skip = false;
        for (i, c) in chain.iter().enumerate() {
            if core::mem::take(&mut skip) {
                continue;
            }
            let Some((_, corner, half, _)) = mitres.iter().find(|(m, ..)| *m == i) else {
                runs.last_mut()
                    .ok_or(PathSweepCause::Station)?
                    .push(square(i)?);
                continue;
            };
            // the leaving station is the mitre's too
            skip = true;
            let bisector = unit(half.apply(c.tangent.as_vec()))?;
            let placed = match laws {
                Laws::Shaped(shape) if !upright => {
                    let station = place(c, bisector, half.apply(c.normal.as_vec()))?;
                    placement_at_corner(&station, corner, plane.z(), shape, (p0, t0), c.param)?
                }
                // the arriving section half turned and stretched onto the mitre plane, as
                // `placement_at_corner` places a shaped one (the pin carries the run's section
                // on as a prism and cuts it there: the same section); an upright one's too,
                // since it turns with the corner
                _ => {
                    let b = (corner.to.as_vec() - corner.from.as_vec())
                        .normalized()
                        .ok_or(PathSweepCause::Station)?
                        .as_vec();
                    let stretch = |v: Vec3| v + b * ((corner.stretch - 1.0) * v.dot(b));
                    about(&law(i)?, corner.at, |v| stretch(half.apply(v)))
                }
            };
            let mitre = Placed::of(&placed, plane, c.param, bisector.as_vec());
            let arriving = Slide::onto(&square(i)?, &mitre, reach);
            let left = Slide::onto(&square(i + 1)?, &mitre, reach);
            runs.last_mut().ok_or(PathSweepCause::Station)?.push(mitre);
            if let Some(ends) = slides.last_mut() {
                ends[1] = Some(arriving);
            }
            runs.push(vec![mitre]);
            slides.push([Some(left), None]);
        }
        if self.closes_on_corner() {
            // the run the closing mitre started is the first one's start: the profile placed
            // by the laws at the start must come back onto itself at the end
            let wrap = runs.pop();
            let (Some(&[mitre]), Some([left, _]), Some(last)) =
                (wrap.as_deref(), slides.pop(), chain.len().checked_sub(1))
            else {
                return Err(PathSweepCause::Station);
            };
            // an upright profile arrives turned through the closing corner, not by the law
            // for the leaving tangent
            let back = match mitres.last() {
                Some(&(m, corner, _, whole)) if upright => {
                    let c = chain.get(m).ok_or(PathSweepCause::Station)?;
                    let turned = about(&law(m)?, corner.at, |v| whole.apply(v));
                    Placed::of(&turned, plane, c.param, c.tangent.as_vec())
                }
                _ => square(last)?,
            };
            let off = gap(&square(0)?, &back, loops)?;
            if off > zone {
                return Err(MakeError::Refused(Refusal::ClosedTurned { off }).into());
            }
            if let (Some(first), Some(ends)) = (
                runs.first_mut().and_then(|r| r.first_mut()),
                slides.first_mut(),
            ) {
                *first = Placed { u: 0.0, ..mitre };
                ends[0] = left;
            }
        }
        for (run, ends) in runs.iter_mut().zip(slides) {
            self.ramp(run, ends)?;
        }
        let creases = match runs.as_slice() {
            [run] if !creased.is_empty() => creases(run, &creased),
            _ => Vec::new(),
        };
        Ok((runs, placed, middle, creases))
    }

    /// Slides the square stations of `run` near its mitres onto them (module docs): a station
    /// `d` from a mitre whose slide reaches at most `most`, within `z = RAMP most` of it, is
    /// slid `1 - d / z` of the way. Refused (`Refusal::MitresMeet`, the run's first segment
    /// as the piece) where the slides of its two ends reach across the run, whose walls
    /// would fold; the ramps are shortened to fit a shorter run.
    fn ramp(&self, run: &mut [Placed], [a, b]: [Option<Slide>; 2]) -> Result<(), PathSweepCause> {
        let (Some(first), Some(last)) = (run.first().copied(), run.last().copied()) else {
            return Err(PathSweepCause::Station);
        };
        let length = (last.u - first.u) * self.total;
        let most = |s: Option<Slide>| s.map_or(0.0, |s| s.most);
        let need = most(a) + most(b);
        if need >= length {
            let piece = self.joints().iter().take_while(|&&j| j <= first.u).count();
            return Err(MakeError::Refused(Refusal::MitresMeet { piece }).into());
        }
        let ramp = if need > 0.0 {
            RAMP.min(length / need)
        } else {
            RAMP
        };
        let n = run.len();
        for p in run.iter_mut().take(n.saturating_sub(1)).skip(1) {
            let from_ends = [(p.u - first.u) * self.total, (last.u - p.u) * self.total];
            for (slide, d) in [a, b].into_iter().zip(from_ends) {
                let Some(slide) = slide else { continue };
                let z = ramp * slide.most;
                if d < z {
                    *p = p.slid(&slide, 1.0 - d / z);
                }
            }
        }
        Ok(())
    }
}

/// The sections in runs between the corners, and the profile's placements at the start, the
/// station nearest half way (its fraction) and the end ([`PathSwept::placed`]).
/// The runs of sections, the profile's placements at the start, half way and the end, the
/// fraction of the half way one, and the sections of the one run the skin is cut at
/// ([`creases`]).
type Stations = (Vec<Vec<Placed>>, [Placement; 3], f64, Vec<usize>);

/// How far a mitre moves the profile along the path from the square section at its corner:
/// the profile's point `q` by `off + sx q.x + sy q.y` (affine in `q`), at most `most`.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Slide {
    off: f64,
    sx: f64,
    sy: f64,
    most: f64,
}

impl Slide {
    /// The slide from the `square` section onto the `mitre`, along the square one's tangent,
    /// for a profile reaching `reach` from its origin.
    fn onto(square: &Placed, mitre: &Placed, reach: f64) -> Self {
        let t = square.along;
        let (off, sx, sy) = (
            (mitre.origin - square.origin).dot(t),
            (mitre.x - square.x).dot(t),
            (mitre.y - square.y).dot(t),
        );
        Self {
            off,
            sx,
            sy,
            most: off.abs() + reach * fmath::hypot(sx, sy),
        }
    }
}

/// A section placed at a station: the profile's point `q` goes to `origin + x q.x + y q.y`
/// (`x`, `y` square and of one length `k` but at a mitre, which stretches them).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Placed {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    /// The fraction of the path's arc length.
    u: f64,
    /// The path's unit tangent there (at a mitre, the bisector).
    along: Vec3,
}

impl Placed {
    fn of(placement: &Placement, plane: &Frame, u: f64, along: Vec3) -> Self {
        Self {
            origin: placement.place(plane.origin()),
            x: placement.apply(plane.x().as_vec()),
            y: placement.apply(plane.y().as_vec()),
            u,
            along,
        }
    }

    /// The section slid `by` of `slide` along its tangent: still an affine image of the
    /// profile, and on a straight run still on the walls.
    fn slid(self, slide: &Slide, by: f64) -> Self {
        let t = self.along;
        Self {
            origin: self.origin + t * (slide.off * by),
            x: self.x + t * (slide.sx * by),
            y: self.y + t * (slide.sy * by),
            ..self
        }
    }

    /// Where the profile's point `q` goes.
    fn at(&self, q: Point2) -> Point3 {
        self.origin + self.x * q.x + self.y * q.y
    }

    /// A frame on the section, its x the image of the profile's, and the map of the profile's
    /// plane into that frame's own (`z` kept): a scaling for a square section.
    fn local(&self) -> Result<(Frame, Affine), PathSweepCause> {
        scx_make::section_frame(self.origin, self.x, self.y).ok_or(PathSweepCause::Station)
    }

    /// The map of the profile's plane (`x`, `y` of the world) onto the section.
    fn map(&self) -> Result<Affine, PathSweepCause> {
        let z = self
            .x
            .cross(self.y)
            .normalized()
            .ok_or(PathSweepCause::Station)?;
        Ok(Affine::from_axes(self.x, self.y, z.as_vec(), self.origin))
    }
}

/// Brings a closed path's last section onto its first (module docs): the profile, placed on
/// the closed frame by the laws, must come back within `zone` of itself, or it is
/// `Refusal::ClosedTurned`. The last station is then the first, and `false` is returned.
///
/// The pin's `closing_offset` (`sweep_path.rs`) takes the last section onto the first up to a
/// cyclic shift of each loop's segments: a square twisted a quarter turn round a closed path
/// lands each side on the next (the pin's regression `closed_sweep_torus_cut`, #2005). Where
/// `shift` allows it (one smooth run, a region) and a loop lands only so, the last station is
/// kept and `true` returned: each loop is then skinned through the stations by
/// `scx_make::loft::sweep_stations` with joined ends, which takes the last section as the
/// first started at the joint it lands on, exactly (the pin's `sweep_stations` with
/// `Ends::Joined`). A loop that lands on itself under no shift is refused, `off` the
/// unshifted gap.
/// The sections of `run` (an oblique profile's, along a smooth open path) its skin is cut at,
/// each at one of the joints `creased` ([`Walk::creased`]; `scx_make::loft::Loft::with_corners`).
/// The profile is carried by a motion turning at `kappa B`, which jumps where the path's
/// curvature does: a point `w` of it moves on at `t + kappa B x w`, whose part along the
/// profile's normal jumps with `kappa` unless the profile is square to the path, so the true
/// walls crease along the joint's section (the exact sweep's walls meet there on an edge, a
/// wall per path segment). One skin across the joint, cubic across its sections, rounded that
/// crease off over the stations beside it: a disc leaning `theta` from square along an S-curve
/// came out short by about `tan(theta)` times 1.6e-5 of its volume, as the pin's curve sweep
/// does (`bug:oblique-skin-rounds-joint-crease`). A joint with a piece beside it of fewer
/// than `ROUND_DEGREE + 1` sections, which the loft cannot cut, is left whole (a segment
/// shorter than three zones; the stations give every longer one that many).
fn creases(run: &[Placed], joints: &[f64]) -> Vec<usize> {
    let piece = ROUND_DEGREE + 1;
    let at: Vec<usize> = run
        .iter()
        .enumerate()
        .filter(|(_, p)| joints.contains(&p.u))
        .map(|(i, _)| i)
        .collect();
    let last = run.len().saturating_sub(1);
    let mut out = Vec::with_capacity(at.len());
    let mut from = 0;
    for (n, &k) in at.iter().enumerate() {
        let next = at.get(n + 1).copied().unwrap_or(last);
        if k + 1 >= from + piece && next + 1 >= k + piece && k + piece <= run.len() {
            out.push(k);
            from = k;
        }
    }
    out
}

fn close(
    runs: &mut [Vec<Placed>],
    loops: &[&[Segment]],
    zone: f64,
    shift: bool,
) -> Result<bool, PathSweepCause> {
    let (Some(&first), Some(&last)) = (
        runs.first().and_then(|r| r.first()),
        runs.last().and_then(|r| r.last()),
    ) else {
        return Err(PathSweepCause::Station);
    };
    let off = gap(&first, &last, loops)?;
    if off <= zone {
        if let Some(end) = runs.last_mut().and_then(|r| r.last_mut()) {
            *end = first;
        }
        return Ok(false);
    }
    let lands = |segments: &[Segment]| {
        (1..segments.len())
            .any(|k| shifted_gap(&first, &last, segments, k).is_some_and(|g| g <= zone))
    };
    if shift && loops.iter().all(|l| lands(l)) {
        Ok(true)
    } else {
        Err(MakeError::Refused(Refusal::ClosedTurned { off }).into())
    }
}

/// The points that fix a loop segment: its ends, an arc's centre, a circle's centre and seam;
/// `None` for a kind [`close`] does not read.
fn fixing(s: &Segment) -> Option<Vec<Point2>> {
    match *s {
        Segment::Line { start, end } => Some(vec![start, end]),
        Segment::Arc {
            centre, start, end, ..
        } => Some(vec![centre, start, end]),
        Segment::Circle { centre, radius, .. } => {
            Some(vec![centre, Point2::new(centre.x + radius, centre.y)])
        }
        // a free-form segment's image is fixed by its controls' (PF2618), an ellipse arc's
        // by its centre, its axes' ends and its ends
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            ..
        } => {
            let minor = Vec2::new(-major.y, major.x) * ratio;
            Some(vec![centre, centre + major, centre + minor, start, end])
        }
        Segment::Cubic { start, c1, c2, end } => Some(vec![start, c1, c2, end]),
        Segment::Conic {
            start, apex, end, ..
        } => Some(vec![start, apex, end]),
        Segment::Bezier(b) => Some(b.controls().to_vec()),
        _ => None,
    }
}

/// The farthest a point that fixes a loop segment (its ends, its centre, a circle's start) lies
/// at section `b` from where it lies at section `a`.
fn gap(a: &Placed, b: &Placed, loops: &[&[Segment]]) -> Result<f64, PathSweepCause> {
    let mut off: f64 = 0.0;
    for segments in loops {
        for s in *segments {
            for q in fixing(s).ok_or(PathSweepCause::Segment)? {
                off = off.max(a.at(q).distance(b.at(q)));
            }
        }
    }
    Ok(off)
}

/// The farthest a point fixing segment `j` of `segments` lies at section `last` from the same
/// point of segment `j + k` (cyclically) at section `first`; `None` where a segment and the
/// one it would land on differ in kind or sense.
fn shifted_gap(first: &Placed, last: &Placed, segments: &[Segment], k: usize) -> Option<f64> {
    let n = segments.len();
    let mut off: f64 = 0.0;
    for (j, s) in segments.iter().enumerate() {
        let onto = segments.get((j + k) % n)?;
        let alike = match (*s, *onto) {
            (Segment::Line { .. }, Segment::Line { .. }) => true,
            (Segment::Arc { sense: a, .. }, Segment::Arc { sense: b, .. }) => a == b,
            _ => false,
        };
        if !alike {
            return None;
        }
        for (q, r) in fixing(s)?.into_iter().zip(fixing(onto)?) {
            off = off.max(last.at(q).distance(first.at(r)));
        }
    }
    Some(off)
}

/// Loop `l`'s joined runs of `kept` ([`scx_make::skin_runs`]), if any.
fn kept_at(kept: &[Option<Vec<bool>>], l: usize) -> Option<&[bool]> {
    kept.get(l).and_then(Option::as_deref)
}

/// A curve of a loop before a section places it ([`loop_sides`]).
enum Side {
    /// A line, arc or circle of the profile, as it is.
    Plain(Segment),
    /// A free-form segment, or a joined run (PF2618), as the one B-spline it is in the
    /// profile's plane (`scx_make::run_form`).
    Form(NurbsCurve<3>),
}

/// The curves of a loop of `segments` in the profile's plane: each line, arc or circle as it
/// is, each free-form segment and each run `kept` joins ([`scx_make::skin_runs`]; segment `i`
/// goes on the curve of `i - 1`, a closed loop's first on its last) as its one B-spline,
/// joined within `zone`. A loop whose first segment carries on its last starts at the first
/// run's start, so every section's curves pair alike.
fn loop_sides(
    segments: &[Segment],
    kept: Option<&[bool]>,
    zone: f64,
) -> Result<Vec<Side>, PathSweepCause> {
    let n = segments.len();
    let joined = |i: usize| kept.and_then(|k| k.get(i)).copied().unwrap_or(false);
    let start = (0..n).find(|&i| !joined(i)).unwrap_or(0);
    let mut groups: Vec<Vec<Segment>> = Vec::with_capacity(n);
    for j in 0..n {
        let i = (start + j) % n;
        let s = *segments.get(i).ok_or(PathSweepCause::Segment)?;
        match groups.last_mut() {
            Some(run) if j > 0 && joined(i) => run.push(s),
            _ => groups.push(vec![s]),
        }
    }
    groups
        .into_iter()
        .map(|run| match run.as_slice() {
            [s @ (Segment::Line { .. } | Segment::Arc { .. } | Segment::Circle { .. })] => {
                Ok(Side::Plain(*s))
            }
            _ => Ok(Side::Form(scx_make::run_form(&run, zone)?)),
        })
        .collect()
}

/// A loop placed at a section in space, as the curves of a lofted sheet's section, each
/// running the way the segment does: the profile's lines, circles and free-form curves
/// ([`loop_sides`]) in its plane carried by the section's map, so a mitre's stretch makes a
/// circle an ellipse (in rational form).
fn sides(p: &Placed, loop_sides: &[Side]) -> Result<Vec<PatchSide>, PathSweepCause> {
    let map = p.map()?;
    let make = |e: CurveError| PathSweepCause::Make(e.into());
    let flat = |q: Point2| Point3::new(q.x, q.y, 0.0);
    // A form in the profile's plane, its control points carried by the map (exact for an
    // affine map, the knots and weights kept).
    let carried = |form: &NurbsCurve<3>| -> Result<PatchSide, PathSweepCause> {
        let points = form
            .points()
            .iter()
            .map(|&[x, y, z]| {
                let q = map.apply(Point3::new(x, y, z));
                [q.x, q.y, q.z]
            })
            .collect();
        let weights = form.weights().map(<[f64]>::to_vec);
        let placed = NurbsCurve::new(form.knot_vector().clone(), points, weights)
            .map_err(|e| make(CurveError::Nurbs(e)))?;
        Ok(PatchSide::new(
            Curve::Nurbs(Arc::new(placed)),
            form.domain(),
        ))
    };
    // A circle's rational form in the profile's plane, its control points carried by the
    // map (exact for an affine map, the weights kept): every section's form of a loop shares
    // its knots and weights, so the loft pairs the images of one profile point (a circle's
    // own image under a stretch is an ellipse whose angle starts elsewhere).
    let circle = |centre: Point2, from: Point2, radius: f64, sense: Sense, span: f64| {
        let frame = Frame::new(
            flat(centre),
            Vec3::new(0.0, 0.0, 1.0),
            flat(from) - flat(centre),
        )
        .ok_or(PathSweepCause::Station)?;
        let local = Circle::new(frame, Length::from_mm(radius), sense).map_err(make)?;
        let interval = Extent1d::new(0.0, span).ok_or(PathSweepCause::Station)?;
        carried(&Curve::Circle(local).nurbs_over(interval).map_err(make)?)
    };
    let plain = |s: &Segment| match *s {
        Segment::Line { start, end } => {
            let line = Line::new(flat(start), flat(end) - flat(start))
                .and_then(|l| l.transformed(&map))
                .map_err(make)?;
            let interval = Extent1d::new(0.0, 1.0).ok_or(PathSweepCause::Station)?;
            Ok(PatchSide::new(Curve::Line(line), interval))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (u, w) = (start - centre, end - centre);
            let ccw = fmath::atan2(u.x * w.y - u.y * w.x, u.x * w.x + u.y * w.y);
            let along = if sense == Sense::Forward { ccw } else { -ccw };
            let span = if along <= 0.0 { along + TAU } else { along };
            circle(centre, start, u.length(), sense, span)
        }
        Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } => circle(centre, s.start(), radius, sense, TAU),
        _ => Err(PathSweepCause::Segment),
    };
    loop_sides
        .iter()
        .map(|side| match side {
            Side::Form(form) => carried(form),
            Side::Plain(s) => plain(s),
        })
        .collect()
}
