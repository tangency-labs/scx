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
//!   (`scx_make::placement_at`: orientation, twist, end scale). Under Sample
//!   (PF3626) a path with a free-form span by shape laws with no twist and no end scale takes
//!   the pin's own stations instead (module `pin_stations`, `create_sweep_scale`'s: a station
//!   at every joint, each span halved to the pin's chord tolerance, half the zone, ten times
//!   coarser past its `MAXPTS`, [`Owed::PinRetry`] on [`PathSwept::retried`]); the skin is
//!   sampled in every mode ([`Owed::PathSkin`]), so the station rule is fidelity, not
//!   proof. Sample only: the stations decide the tube's shape (a sampled decision,
//!   `Proofs::samples`), so Defer keeps Prove's.
//! - **The walls** of an open path with no corner are the loft through the placed sections
//!   (`scx_make::loft::loft`), whose certificate bounds the skin's distance from each
//!   section; the holes of the region are lofted the same way and subtracted in one Boolean
//!   each.
//! - **A bend** tighter than the profile reaches is refused up front, before any station:
//!   a profile square to the path must stay more than the zone short of every piece's centre
//!   of curvature, a free-form span's read from its certified greatest curvature
//!   (module `bend`, PF1091; `Refusal::TightArc`, as `scx_make::sweep` reads its arcs). The
//!   pin skins such a bend and folds the walls (a departure, 04 12-06). On a smooth path in one
//!   plane only what a plain profile reaches towards the bend counts (PF11780): one that reaches
//!   past the radius out from it, or along the plane's normal, builds where its walls are proved
//!   to meet nowhere (module `turned_back`), and is refused `Refusal::MeetsItself` where two far
//!   places of the path are not told apart.
//! - **An oblique plain profile** (PF2693): with the plain frame along a smooth open path, a
//!   profile whose plane is not square to the path where it starts is carried rigidly from
//!   where it lies, as the pin's curve sweep carries it (and `scx_make::sweep` along lines
//!   and arcs, PF1046): the frame starts from its axes taken square to the start's tangent,
//!   so every section is the profile moved by the same rotation-minimising motion. Its walls
//!   fold unless they cross its carried plane one way; a point `w` off the path crosses at
//!   `n . t0 + kappa w . (n x B)` per unit of path, so the bend rule above, read for the reach
//!   over `|n . t0|`, proves they do (`Walk::lean`). Where they do not, on an open smooth path
//!   in one plane, the sections turn back but the walls may still keep clear of each other,
//!   proved by enclosures (module `turned_back`, PF6369): then it builds, bounded by its
//!   walls, as the pin builds it. Otherwise it is refused, naming the bend
//!   (`LawFault::Folds`; a law's fold `LawFault::Crossing`). A plane holding the start's tangent is `Refusal::Placement`
//!   (but a chain of lines on the line where it meets the plane square to the path is drawn
//!   square, below, PF3058), and so is a plane a hair off holding it where a line of the
//!   profile lies within the zone of the tangent's direction, whose wall would be an edge
//!   (`scx_make::collapsed_wall`, PF3158; the exact sweep refuses it `LawFault::Crossing`). A
//!   profile drawn square to a helix whose edge is held as spans a hair off it (a coil's seam,
//!   2.9e-5 rad) so builds as drawn, not moved square. Its walls crease along the section at
//!   a joint where the path's curvature jumps (the carrying turn `kappa B` jumps there), so
//!   its skin is cut at each such joint where they turn enough to be an edge (PF2847, PF6371,
//!   `Walk::creased`), as the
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
//!   sheet lofted round through them (`scx_make::loft::loft_sheet_round`, which closes a sheet
//!   whose last section is its first as smoothly across it as along it, as the pin's sweep
//!   meets itself there, #18117, PF3568) and stitched into a solid as below, with no caps.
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
//!   a whole circle is held as two halves from its seam in every section, joined into the one
//!   curve they are: one closed wall, as the pin's (PF7366). So is a leaning
//!   profile's that a rail sizes both ways, only its part square to the path growing (PF7131). Along a path with corners the rails are cut at each one (the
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

mod named;
mod sampled;
#[cfg(test)]
mod tests;

use core::f64::consts::{PI, TAU};
use core::ops::Range;
use std::collections::BTreeSet;
use std::sync::Arc;

use self::named::{Given, Parts};
use crate::bend::Reach;
use crate::fold::{Fold, SweepFold};
use crate::turned_back::Standing;
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Warning};
use scx_brep::{Brep, Document, EdgeShape, FaceId, Voids};
use scx_curve::{
    Circle, Curve, CurveError, EndSupport, Line, PropertyError, ShapeCheck, ShapeVerdict,
};
use scx_make::loft::{
    Leave, Loft, LoftEnd, LoftError, LoftFaces, LoftRules, Motion, Section, StationEnds,
    StationFaces, loft, loft_sheet, loft_sheet_round, loft_sheet_with_corners, sweep_stations,
};
use scx_make::{
    G1_TANGENTS, MAX_SKIN_STATIONS, MIN_SKIN_STATIONS, Made, MakeError, MapFault, PatchSide,
    PathFrame, Placement, Rail, RailFit, RailGuide, RailKnot, Rails, Refusal, SectionMotion, Shape,
    Station, Stop, SweepFaces, Unsupported, chain_extent_along, chain_reach, corner_turn,
    halves_chain, is_smooth_joint, placement_at, placement_at_corner, profile_extent_along,
    profile_reach, sheet_joined,
};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, DecisionSite, Owed};
use scx_num::certified::gamma;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{
    CurvedFold, NurbsSurface, NurbsSurfaceError, ParamAxis, PlanarFold, TrimSide,
};
use scx_planar::{PlanarError, Polycurve, Region, Segment, SourceMap};
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::Surface;
use scx_surface::frames::{
    CurveStation, frame_rotation, radial_from_axis, reflect, spread_closing,
};

use crate::crease::{JointTurn, Outline, Rate, wall_turn};
use crate::error::Caused;
use crate::kink::{self, Held, Kink, Meter};
use crate::path_ends::{Ends, SweepEnd, SweepEndFault};
use crate::point_path::{PathCause, PathPiece, PointPath};
use crate::space_path::{ArcTable, Bend, PathSeg};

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
/// The share of the zone a wall may be off beside a joint its skin runs across ([`crate::kink`]):
/// an edge between two walls square to each other is off by `sqrt 2` of that, and the step is read
/// at stations by the path's length, not by the skin's own parameter.
const KINK_SHARE: f64 = 0.5;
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
    /// Stitching a closed or cornered path's sheets into a solid failed, or a shrinking end's
    /// walls onto the rest.
    Stitch(StitchError),
    /// The sweep has no such shrinking end ([`sweep_point_path_ended`]).
    End(SweepEndFault),
    /// An open cornered path's end cap, the region carried by the end section's map, the
    /// region with its circles cut in halves for rails that stretch it, or the region moved
    /// onto the path's start in its plane, is not a region at the resolution.
    Cap(PlanarError),
    /// The search for a free-form span's greatest curvature, which decides whether the
    /// profile reaches its centre of curvature (PF1091), gave no answer; or the budget ran out
    /// or the caller stopped while the walls of a leaning profile were being proved clear of
    /// each other there (PF6369).
    Bend(PropertyError),
    /// The swept walls fold through themselves round this bend, and the operation keeps the
    /// fold: a plain sweep of it, a marked sweep ([`crate::SweepFold::Allow`]) combined other
    /// than by a subtract, or a subtract whose result keeps folding faces
    /// ([`crate::combine_folded`]).
    Folds(Fold),
    /// A folding face of a marked sweep's cut could not be shrunk to its trim curves: its uv
    /// extent is not found, or its surface does not restrict to it.
    Shrink(FaceId),
    /// A profile oblique to the path carried along a helix (path segment `piece`) on the skin:
    /// the guard that keeps its sections clear where the path comes back near itself
    /// (`scx_make::Stretches`, PF2805) has no helix stretch, as the exact sweep's has none
    /// (PF5848: named, where the helix was once dropped from the path).
    HelixOblique {
        /// The helix's index among the path's segments.
        piece: usize,
    },
}

impl Caused for PathSweepCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Path(c) => c.kind(),
            Self::Segments(_) | Self::Folds(_) => ErrorKind::Refused,
            Self::End(e) if e.by_length() => ErrorKind::Refused,
            Self::Segment | Self::Shrink(_) | Self::HelixOblique { .. } | Self::End(_) => {
                ErrorKind::Unsupported
            }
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
            Self::End(e) => e.name(),
            Self::Cap(e) => e.name(),
            Self::Bend(e) => e.name(),
            Self::Folds(_) => "folds",
            Self::Shrink(_) => "shrink",
            Self::HelixOblique { .. } => "helix_oblique",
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
#[non_exhaustive]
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
    /// [`Owed::PinRetry`] where the pin's station rule (Sample, PF3626,
    /// `crate::pin_stations`) made a run's polyline again at ten times the tolerance, past
    /// the pin's `MAXPTS` (its own loop in `srf_adv::p6::sweep_scale`); `None` otherwise.
    pub retried: Option<Owed>,
    /// How many of the cuts across the walls were made where their turn at a joint could not be
    /// told from the angle under which walls run on (module `crease`): cut as a crease is, with
    /// none shown there. And the creases left whole for want of sections beside them ([`creases`]).
    pub untold: usize,
    /// What the exact sweep said of its result ([`scx_make::SweepFaces::warnings`]: each
    /// feature it left out as thinner than the resolution, each corner built as its runs'
    /// union), carried on so it reaches the caller ([`scx_make::Record`], row PF3350); empty
    /// along the skinned routes.
    pub warnings: Vec<Warning>,
    /// The body's faces by the profile's segments and the path's pieces, every one named:
    /// [`SweepFaces::walls`] is `[piece][loop][segment]`, a segment's number the one it was given
    /// to [`Region::new`] or [`Polycurve::new`] with, an open chain's as its one loop.
    ///
    /// The pieces are those of the path in order: each line of a [`PathPiece::Polyline`] (two
    /// points at one place make none), each piece of a [`PathPiece::Exact`], each segment of a
    /// [`PathPiece::Segs`], and a drawn [`PathPiece::Spline`] as one.
    ///
    /// Every piece has its entry on every route, and a wall that runs over several pieces is named
    /// by each of them, so whoever counts faces takes each one once:
    ///
    /// - Where the exact sweep built the body this is its own record. Where that has one entry for
    ///   the whole path (a twist, an end scale, rails or a helix), the entry is repeated here for
    ///   each piece.
    /// - Where the walls are skinned each piece names the walls over it, with a law or without. One
    ///   cut across inside a piece names its faces along the path, round a closed one that over the
    ///   start first. Where a hole or another part of the path cuts one stretch of a wall into
    ///   several faces, those follow each other in no order of the path. A segment nothing is left
    ///   of is [`Wall::Buried`](scx_make::Wall).
    pub faces: SweepFaces,
}

impl scx_make::Record for PathSwept {
    fn warnings(&self) -> &[Warning] {
        &self.warnings
    }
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
        [SweepEnd::Square; 2],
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
        [SweepEnd::Square; 2],
        cx,
        budget,
    )
}

/// [`sweep_point_path`] with `ends`, the path's start's and its end's, each square or shrinking to
/// a point on the path (module `path_ends`): a weld bead's run-out. Two square ends are
/// [`sweep_point_path`]. With one that shrinks the walls are skinned along lines and arcs too, and
/// cut where an end begins. [`PathSwept::placed`] is the profile as it would lie with square ends.
///
/// # Errors
///
/// As [`sweep_point_path`], and [`PathSweepCause::End`] for an end's length under 1000 times the
/// resolution, two ends together longer than the path, an end whose wall would lie on itself, a closed path or one with a corner, a region
/// with a hole, guide rails, a twist or an end scale.
pub fn sweep_point_path_ended(
    region: &Region,
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    ends: [SweepEnd; 2],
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
        ends,
        cx,
        budget,
    )
}

/// [`sweep_point_path`] with a choice of what a bend tighter than the profile does: under
/// [`SweepFold::Allow`] the walls are skinned through it, folding through themselves on its
/// side, each such piece listed on [`PathSwept::folds`] (the pin's curve sweep, which skins
/// the stations whatever the bend; module [`crate::combine_folded`] for the one use of the
/// result). `joins` joins runs of the profile's segments into one wall each, as
/// [`sweep_point_path_joined`] joins them (empty: none). [`SweepFold::Refuse`] is
/// [`sweep_point_path_joined`].
///
/// # Errors
///
/// As [`sweep_point_path_joined`]; under [`SweepFold::Allow`], no `Refusal::TightArc` from a
/// bend.
pub fn sweep_point_path_with(
    region: &Region,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    fold: SweepFold,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    swept(
        Carried::Region(region),
        joins,
        plane,
        path,
        frame,
        fold,
        [SweepEnd::Square; 2],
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
/// tube open at both ends (round a closed path, a ring, its faces looking out of it).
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
        [SweepEnd::Square; 2],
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
        [SweepEnd::Square; 2],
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

    /// Whether each of its loops' last segment joins its first.
    const fn closed(self) -> bool {
        match self {
            Carried::Region(_) => true,
            Carried::Chain(c) => c.closed(),
        }
    }

    /// The farthest it reaches from its plane's origin.
    fn reach(self) -> f64 {
        match self {
            Carried::Region(r) => profile_reach(r),
            Carried::Chain(c) => chain_reach(c),
        }
    }

    /// Its least and most `d . q` (rounded outward), `d` a direction in its plane's own
    /// coordinates.
    fn extent_along(self, d: Vec2) -> (f64, f64) {
        match self {
            Carried::Region(r) => profile_extent_along(r, d),
            Carried::Chain(c) => chain_extent_along(c, d),
        }
    }

    /// Its loops' maps to the segments given, the outer one first.
    fn sources(self) -> Vec<&'a SourceMap> {
        match self {
            Carried::Region(r) => core::iter::once(r.outer())
                .chain(r.holes())
                .map(scx_planar::Loop::sources)
                .collect(),
            Carried::Chain(c) => vec![c.sources()],
        }
    }
}

/// [`sweep_point_path`] and [`sweep_point_path_open`]: `profile`'s body, `joins` its runs as
/// given ([`sweep_point_path_joined`]; a chain's as its one loop).
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one decision of the route, from the exact walls to the skin"
)]
fn swept(
    profile: Carried<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    path: &PointPath,
    frame: &PathFrame,
    fold: SweepFold,
    kinds: [SweepEnd; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<PathSwept>, PathSweepCause> {
    let doc = *cx.doc;
    let shrinks = kinds != [SweepEnd::Square; 2];
    if shrinks {
        // what is read of the path and the profile before the first station is placed, which a
        // sweep with square ends does not count
        let sides = match profile {
            Carried::Region(r) => r.outer().segments().len(),
            Carried::Chain(c) => c.segments().len(),
        };
        let stop = cx.stop;
        entered(path, sides, &mut |n| paid(n, budget, stop))?;
    }
    let (segs, numbers) = path.numbered_segs()?;
    if segs.is_empty() || segs.len() > MAX_PATH_SEGMENTS {
        return Err(PathSweepCause::Segments(segs.len()));
    }
    let res = doc.resolution();
    let zone = res.zone().mm();
    if shrinks {
        let holes = matches!(profile, Carried::Region(r) if !r.holes().is_empty());
        let none = match frame {
            _ if holes => Some(SweepEndFault::Hole),
            PathFrame::Railed { .. } => Some(SweepEndFault::Rails),
            PathFrame::Shaped(shape) if shape.twist != 0.0 => Some(SweepEndFault::Twist),
            PathFrame::Shaped(shape) if shape.end_scale != 1.0 => Some(SweepEndFault::Scale),
            PathFrame::Shaped(_) => None,
        };
        if let Some(fault) = none {
            return Err(PathSweepCause::End(fault));
        }
    }
    if let Carried::Region(region) = profile {
        // as `scx_make::sweep` asks (PF10945)
        region
            .stands_unrounded()
            .map_err(|e| PathSweepCause::Make(e.into()))?;
    }
    let (region_start, chain_start);
    let (profile, plane) = match (segs.first().map(PathSeg::start), profile) {
        // the pin's `profile_at_path_start` (scx_make::re_origin)
        (Some(s), Carried::Region(region)) => match scx_make::re_origin(region, plane, s, zone)? {
            Some(moved) => {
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
    // up front, so it is carried as a square profile is (round a closed path too); by shape
    // laws that turn the profile with the path too (PF3091), as `scx_make::sweep_open` takes
    // it: but kept parallel, a profile keeps its own plane.
    let squared;
    let (profile, plane) = match (profile, frame) {
        (Carried::Chain(chain), PathFrame::Shaped(shape))
            if !matches!(shape.orientation, scx_make::Orientation::Parallel { .. }) =>
        {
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
            // a region beside the path stays where it lies here, as before PF3443
            match scx_make::carry_back(region, plane, &p, zone, scx_make::Beside::Stays)? {
                Some(moved) => {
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
    // Round a closed path the plain frame carried along it comes back turned where the path
    // does not lie in a plane: the exact walls would end on a section turned from the first
    // (`Refusal::ClosedTurned`), so such a path takes the skin below, which spreads the
    // closing turn along the path (`spread_closing`), decided up front
    // (`scx_make::comes_back_turned`; PF4922, the pin's `frame_comes_back`, after which the
    // pin's `sweep_placed` takes its curve sweep).
    let turned =
        |p: &scx_make::Path| scx_make::comes_back_turned(p, frame, plane, profile.reach(), res);
    let exact = match (free, profile) {
        // a shrinking end is skinned
        _ if shrinks => None,
        (false, Carried::Region(region)) => {
            let p = scx_make::sweep_path(&path.pieces()?, region, res).map_err(PathCause::from)?;
            (scx_make::has_region_walls(&p, frame, res) && !turned(&p)).then_some(p)
        }
        (false, Carried::Chain(_)) => {
            let p = scx_make::sweep_path_reaching(&path.pieces()?, profile.reach(), res)
                .map_err(PathCause::from)?;
            (scx_make::has_walls(&p, frame, res) && !turned(&p)).then_some(p)
        }
        _ => None,
    };
    if let Some(p) = exact {
        let made = match profile {
            Carried::Region(region) => scx_make::sweep_joined(region, joins, plane, &p, frame, cx)?,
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
        let mut faces = made.faces;
        let pieces = numbers.last().map_or(0, |n| n + 1);
        if let [whole] = faces.walls.as_slice()
            && pieces > 1
        {
            faces.walls = named::repeated(whole, pieces, &mut |n| paid(n, budget, cx.stop))?;
        }
        return Ok(Made {
            body: made.body,
            faces: PathSwept {
                basis: faces.basis,
                stations: 0,
                placed: [a, b, c],
                middle: 0.5,
                folds: Vec::new(),
                retried: None,
                untold: 0,
                warnings: faces.warnings.clone(),
                faces,
            },
        });
    }
    // A profile square to the path's start but facing back along it (PF3091) is the same
    // points mirrored in its plane turned over (`scx_make::facing_on`), so the skin's
    // stations take it square, as the pin's curve sweep carries it from where it lies.
    let t0 = segs
        .first()
        .and_then(|s| s.tangents()?.0.normalized())
        .map(UnitVec3::as_vec);
    let (faced_region, faced_chain);
    let (profile, plane) = match (t0, profile) {
        (Some(t), Carried::Region(region)) => match scx_make::facing_on(region, plane, t)? {
            Some(f) => {
                faced_region = f;
                (Carried::Region(&faced_region.0), &faced_region.1)
            }
            None => (profile, plane),
        },
        (Some(t), Carried::Chain(chain)) => match scx_make::facing_on_chain(chain, plane, t)? {
            Some(f) => {
                faced_chain = f;
                (Carried::Chain(&faced_chain.0), &faced_chain.1)
            }
            None => (profile, plane),
        },
        (None, _) => (profile, plane),
    };
    // The runs asked of the skin (PF2618). A region's straight runs asked for are made one line
    // first (PF2632), as are the pieces of one line or circle (PF7381); a chain's are not (the
    // pin's sheet sweep joins free-form pieces only).
    let merged;
    // its segments' numbers are read here, and once more where runs of them are merged
    let held: usize = profile.loops().iter().map(|l| 1 + l.len()).sum();
    paid(2 * held, budget, cx.stop)?;
    let mut given = Given::new(&profile.sources());
    let (profile, mut kept) = match profile {
        Carried::Region(region) => {
            match scx_make::merged_straight(region, joins, true, || enlarged(&segs, frame, res))? {
                Some(m) => {
                    merged = m;
                    let region = Carried::Region(&merged.region);
                    given.merged(&merged.given, &region.sources());
                    (region, scx_make::skin_runs(&merged.region, &merged.joins))
                }
                None => (profile, scx_make::skin_runs(region, joins)),
            }
        }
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
    let mut walk = Walk::new(&segs, res, reach * most)?;
    if shrinks {
        walk.ends = Some(walk.shrinking(kinds, zone).map_err(PathSweepCause::End)?);
    }
    let walk = walk;
    let lean = walk.lean(plane, start, frame, (&profile.loops(), zone, reach))?;
    // a profile square to the path must not reach a bend's centre of curvature (PF1091),
    // as `scx_make::sweep` reads its arcs: decided up front, certified (module `bend`); an
    // oblique one's walls must cross its plane one way, the same rule for its reach read
    // through its lean ([`Walk::lean`]), refused naming the bend and the reach
    // where its walls cross or are not proved clear (`LawFault::Folds`, module `turned_back`,
    // PF6369; a law's `LawFault::Crossing`, at the piece's start), under
    // `SweepFold::Allow` too (the fold route cuts square sections)
    // on a path in one plane a plain profile's sections are read across that plane (PF4865,
    // [`across_one_plane`]): its walls fold only where the curvature times its reach across
    // `B x n0`, on the side the path bends towards, reaches the lean
    let across = match frame {
        PathFrame::Shaped(shape) if *shape == Shape::PLAIN => {
            // the path's points are gone over for its plane, the profile's sides for how far they
            // reach each way: a unit each, before they are
            let sides: usize = profile.loops().iter().map(|l| l.len()).sum();
            paid(1 + segs.len() + sides, budget, cx.stop)?;
            across_one_plane(&segs, profile, plane, start)
        }
        _ => None,
    };
    // whether the walls are already proved clear of each other all along the path
    let mut walls_clear = false;
    // a profile kept upright reads the curvature itself ([`Walk::held_upright`]); any other only
    // where a bound this rough does not prove an oblique one clear of itself (below)
    let bound = match frame {
        PathFrame::Shaped(shape)
            if !matches!(shape.orientation, scx_make::Orientation::Direction { .. }) =>
        {
            crate::bend::Bound::Limit
        }
        _ => crate::bend::Bound::Value,
    };
    let mut rough = None;
    // the walls' own proof, on a smooth path in one plane (module `turned_back`)
    let ring = walk.closed;
    let standing = |at: Option<(usize, f64)>, budget: &mut Budget, stop: &scx_num::budget::Stop| {
        match across {
            Some(a) if walk.corners.is_empty() => crate::turned_back::clear(
                &segs,
                (&profile.loops(), profile.closed(), plane),
                a.normal,
                (start.0, start.1.as_vec()),
                at,
                (zone, ring),
                budget,
                stop,
            )
            .map_err(PathSweepCause::Bend),
            _ => Ok(Standing::Undecided(None)),
        }
    };
    let (folds, curvature) = match frame {
        PathFrame::Shaped(_) if lean > 1.0 => {
            let limit = lean * (1.0 + gamma(4));
            let fold_reach = match across {
                Some(Across { normal, sides, .. }) => Reach::Sided {
                    normal,
                    sides: sides.map(|side| (side * limit).min(reach * lean)),
                },
                None => Reach::Round(reach * lean),
            };
            let plain = matches!(frame, PathFrame::Shaped(shape) if *shape == Shape::PLAIN);
            let folds = |fold: Fold, x: f64, crosses: bool| -> PathSweepCause {
                if !plain {
                    // a law's own turn and scale are in its lean: not the bend's alone
                    let stop = Stop::At(walk.fraction(fold.piece, 0.0));
                    return MakeError::Refused(Refusal::Law(scx_make::LawFault::Crossing { stop }))
                        .into();
                }
                MakeError::Refused(Refusal::Law(scx_make::LawFault::Folds {
                    stop: Stop::At(walk.fraction(fold.piece, x)),
                    radius: fold.radius,
                    reach: fold.reach / lean,
                    needs: fold.reach,
                    crosses,
                }))
                .into()
            };
            // the tightest place of the first piece whose sections turn back, and otherwise
            // each piece's greatest curvature
            let mut back = crate::bend::tight_at_a_start(&segs, fold_reach, zone).map(|f| (f, 0.0));
            let mut most = Vec::new();
            if back.is_none() {
                most = crate::bend::search(
                    &segs,
                    fold_reach,
                    zone,
                    bound,
                    budget,
                    cx.stop,
                    &mut |f, x| {
                        back = back.or(Some((f, x)));
                        Ok(())
                    },
                )?;
            }
            if let Some((fold, x)) = back {
                // turned-back sections of a leaning profile need not make its walls cross: read
                // where one bend decides
                match standing(Some((fold.piece, x)), budget, cx.stop)? {
                    Standing::Clear => walls_clear = true,
                    other => return Err(folds(fold, x, other == Standing::Crosses)),
                }
            } else if matches!(fold_reach, Reach::Sided { .. })
                && most.iter().any(|k| k * (reach * lean + zone) >= 1.0)
            {
                // the profile reaches past the bend's radius out from it, or along the plane's
                // normal (PF11780): no section turns back, but the guard below reads the reach
                // whichever way the path bends and refuses every such sweep, so the walls' own
                // proof takes its place; what that does not clear the guard refuses, naming the
                // places
                walls_clear = standing(None, budget, cx.stop)? == Standing::Clear;
            }
            rough = (bound == crate::bend::Bound::Limit).then_some(fold_reach);
            (Vec::new(), most)
        }
        PathFrame::Shaped(shape)
            if !matches!(shape.orientation, scx_make::Orientation::Parallel { .. }) =>
        {
            let round = Reach::Round(reach * most);
            let held = |reach: Reach, fold: SweepFold, budget: &mut Budget| {
                crate::bend::clear_of_bends(&segs, reach, zone, fold, bound, budget, cx.stop)
            };
            // a plain profile on a path in one plane is folded only by what it reaches towards
            // the bend (PF11780), by which it is refused; past the bend's radius out from it or
            // along the plane's normal its sections turn back nowhere, but the walls may come
            // round to each other, so there they are proved clear, or it is held to its whole
            // reach
            let sided = across.map(|a| Reach::Sided {
                normal: a.normal,
                sides: a.sides.map(|side| side.min(reach)),
            });
            let bends = match sided {
                None => held(round, fold, budget)?,
                Some(sided) => {
                    let bends = held(sided, fold, budget)?;
                    let past = |k: &f64| k * (round.most() + zone) >= 1.0;
                    // perf: a profile this rough bound does not clear for its whole reach proves
                    // its walls, and one whose walls are not proved is read again for that reach,
                    // as any other is
                    let stands = if !bends.folds.is_empty() {
                        Standing::Undecided(None)
                    } else if bends.most.iter().any(past) {
                        standing(None, budget, cx.stop)?
                    } else {
                        Standing::Clear
                    };
                    if stands == Standing::Clear {
                        bends
                    } else {
                        let whole = held(round, SweepFold::Allow, budget)?;
                        let first = whole.folds.first().copied();
                        if let Some(f) = first.filter(|_| fold != SweepFold::Allow) {
                            // two places nearer along the path than its bend's radius are the
                            // bend's own
                            let places = match stands {
                                Standing::Undecided(near) => near,
                                _ => None,
                            }
                            .map(|near| near.map(|(i, x)| walk.fraction(i, x)));
                            let refusal = match places {
                                Some([first, second])
                                    if (second - first) * walk.total > f.radius =>
                                {
                                    Refusal::MeetsItself { first, second }
                                }
                                _ => Refusal::TightArc {
                                    piece: f.piece,
                                    radius: f.radius,
                                    reach: f.reach,
                                },
                            };
                            return Err(MakeError::Refused(refusal).into());
                        }
                        whole
                    }
                }
            };
            (bends.folds, bends.most)
        }
        _ => (Vec::new(), Vec::new()),
    };
    // a profile kept upright along a span, leaning within the cutoffs, is held to the fold
    // bound with the spans' proved curvature (PF5873 round 3b, [`Walk::held_upright`])
    if let PathFrame::Shaped(shape) = frame {
        let offset = plane.origin().distance(start.0);
        walk.held_upright(
            plane,
            start.1,
            shape,
            (reach + offset, offset, zone),
            &curvature,
        )?;
    }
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
    // a circle stretched across is an ellipse, which a section holds as two halves, one curve
    // by their joins. A profile tilted under an end
    // scale is stretched too: the scale sizes only the part square to the start tangent
    // (`scx_make::sweep::law`, PF5849), so its sections are the profile's affine images, in
    // any orientation and however little it leans past square (PF5873,
    // `scx_make::tilted_by_laws`).
    let (halved_region, halved_chain);
    let stretch = match &laws {
        Laws::Railed { guides, .. } => guides.first().is_some_and(|g| g.fit() == RailFit::Stretch),
        Laws::Shaped(shape) => {
            let far = reach + plane.origin().distance(start.0);
            shape.end_scale != 1.0
                && scx_make::tilted_by_laws(
                    plane.z().as_vec(),
                    start.1.as_vec(),
                    shape,
                    (far, zone),
                )
        }
    };
    let profile = match profile {
        Carried::Region(region) if stretch => {
            given.halved(&profile.loops(), &mut |n| paid(n, budget, cx.stop))?;
            // the halves are one curve of every section: one closed wall, its seam at the
            // circle's, as the pin skins the full arc (PF7366)
            (halved_region, _) = scx_make::halves(region, res).map_err(PathSweepCause::Cap)?;
            Carried::Region(&halved_region)
        }
        Carried::Chain(chain) if stretch => {
            given.halved(&profile.loops(), &mut |n| paid(n, budget, cx.stop))?;
            (halved_chain, _) = halves_chain(chain, res).map_err(PathSweepCause::Cap)?;
            Carried::Chain(&halved_chain)
        }
        _ => profile,
    };
    let loops = profile.loops();
    // the pin's stations are its sampled decision of the tube's shape (PF3626): the site
    // `PathStations`, whose Sample arm takes the pin's station rule and whose Prove arm the
    // turn rule's; the mark is the whole body's, every face being lofted through them
    // a profile kept upright that is not exactly square with no law to hold it to the bound, or
    // any by guide rails, whose rates no bound above reads: its walls are held to its plane at
    // the stations (PF6917), and what lies between them is owed but where a bound proves them
    // clear all along. A lean is one past its rounding, however small: a wide profile, or a
    // rail that shrinks it to little, folds at any (PF5873).
    let extent = |d: Vec2| profile.extent_along(d);
    let normal = plane.z().as_vec();
    let leaning = match frame {
        PathFrame::Shaped(shape) => {
            normal.cross(start.1.as_vec()).length() > gamma(16)
                && matches!(shape.orientation, scx_make::Orientation::Direction { .. })
                && !scx_make::leans_under_laws(normal, start.1.as_vec(), shape)
                && !walk.upright_clear(plane, start, shape, reach, &curvature)?
        }
        PathFrame::Railed { .. } => {
            let line = walk.corners.is_empty().then(|| walk.near_line()).flatten();
            let far = reach + plane.origin().distance(start.0);
            !line.is_some_and(|line| {
                matches!(&laws, Laws::Railed { guides, .. }
                    if guides.iter().all(|g| g.crosses_one_way(normal, far, line)))
            })
        }
    };
    let held = leaning.then_some(Leaning {
        extent: &extent,
        open: !profile.closed(),
    });
    let open = matches!(profile, Carried::Chain(_));
    let stations = |pin_rule, meter: &mut Meter<'_>| {
        let folds = (held, open);
        walk.stations(plane, &laws, (zone, pin_rule), reach, &loops, folds, meter)
    };
    let stop = cx.stop;
    let decided = cx.fork_decision_when(
        DecisionSite::PathStations,
        Meter { budget, stop },
        // the decision is the body's only where the pin's rule really places the stations
        |_, _| Ok(walk.pins_stations(&laws)),
        |_, mut meter| stations(false, &mut meter),
        |_, lic, mut meter| sampled::pin_stations(lic, |rule| stations(rule, &mut meter)),
    )?;
    let Stations {
        mut runs,
        placed,
        middle,
        mut creases,
        retried,
        untold,
    } = cx.settle(decided, None);
    // a leaning profile a rail sizes both ways is stretched too, as only its part square to the
    // path grows (PF7131): told by the sections that carry the segments themselves
    // (`scx_make::mapped`), every one of a single run, the end caps' of a path with corners. The
    // halves are the outline the stations were placed by
    let (oval_region, oval_chain);
    let ovals = matches!(
        frame,
        PathFrame::Railed {
            fit: RailFit::Scale,
            ..
        }
    ) && match runs.as_slice() {
        [run] => run.iter().any(Placed::stretched),
        [first, .., last] => first
            .first()
            .into_iter()
            .chain(last.last())
            .any(Placed::stretched),
        [] => false,
    };
    let profile = match profile {
        Carried::Region(region) if ovals => {
            given.halved(&profile.loops(), &mut |n| paid(n, budget, cx.stop))?;
            (oval_region, _) = scx_make::halves(region, res).map_err(PathSweepCause::Cap)?;
            Carried::Region(&oval_region)
        }
        Carried::Chain(chain) if ovals => {
            given.halved(&profile.loops(), &mut |n| paid(n, budget, cx.stop))?;
            (oval_chain, _) = halves_chain(chain, res).map_err(PathSweepCause::Cap)?;
            Carried::Chain(&oval_chain)
        }
        _ => profile,
    };
    let loops = profile.loops();
    if retried.is_some() {
        // RD90: the pin's MAXPTS loop ran (its own retry), recorded on the result as the
        // operation settles its notes
        cx.scratch.owe(Owed::PinRetry, None);
    }
    if leaning {
        cx.scratch.owe(Owed::LeanFold, None);
    }
    // with them, each joint that is smooth in every section, a circle's halves too (PF7381)
    if shrinks {
        // each section's image of each side, below
        let sides: usize = loops.iter().map(|l| l.len()).sum();
        let laid: usize = runs.iter().map(Vec::len).sum();
        paid(laid.saturating_mul(1 + sides), budget, cx.stop)?;
    }
    let carried: Vec<[Vec3; 2]> = runs.iter().flatten().map(|p| [p.x, p.y]).collect();
    for (l, segments) in loops.iter().enumerate() {
        let asked = kept_at(&kept, l).unwrap_or(&[]);
        let joined =
            scx_make::joined_in_sections(segments, profile.closed(), asked, true, &carried, res);
        if let Some(slot) = kept.get_mut(l) {
            *slot = joined;
        }
    }
    // an oblique profile keeps clear of itself where the path comes back near itself
    // (PF2805, `scx_make::Stretches`), read through the stations' own frames
    if lean > 1.0
        && !walls_clear
        && matches!(frame, PathFrame::Shaped(shape) if *shape == Shape::PLAIN)
    {
        let spread = across.map(|a| a.spread);
        // where its sections lie, not only how far they reach (PF14078)
        let outline = match loops.first() {
            Some(outer) => {
                scx_make::Outline::of(outer, plane, start, &mut |n| paid(n, budget, cx.stop))?
            }
            None => None,
        };
        let outline = outline.as_ref();
        let clear = |curvature: &[f64], budget: &mut Budget| {
            let profile = (reach, curvature, spread, outline);
            walk.clear_of_itself(&runs, plane, start, profile, zone, &mut |n| {
                paid(n, budget, cx.stop)
            })
        };
        // the rough bounds prove it clear, or the sharp ones decide (PF7602): no refusal is
        // theirs
        // perf: a path not proved clear by the rough bounds is read twice
        if let Err(met) = clear(&curvature, budget)? {
            let Some(reach) = rough else {
                return Err(MakeError::Refused(met).into());
            };
            let value = crate::bend::Bound::Value;
            let sharp =
                crate::bend::search(&segs, reach, zone, value, budget, cx.stop, &mut |_, _| {
                    Ok(())
                })?;
            clear(&sharp, budget)?.map_err(MakeError::Refused)?;
        }
    }
    // round a closed path that closes smoothly the skin closes smoothly too (PF3568)
    let mut smooth = walk.closed && !walk.closes_on_corner();
    let shifted = if smooth {
        let shift = runs.len() == 1 && matches!(profile, Carried::Region(_));
        close(&mut runs, &loops, zone, shift)?
    } else {
        false
    };
    // and is one skin all the way round only where nothing cuts it: at its cuts it is split
    // into runs that meet on them, stitched as at a corner (PF6916)
    if smooth
        && let ([run], [cut]) = (runs.as_slice(), creases.as_slice())
        && !cut.is_empty()
    {
        runs = split_round(run, cut, shifted).ok_or(PathSweepCause::Station)?;
        creases = vec![Vec::new(); runs.len()];
        smooth = false;
    }
    let stations = runs.iter().map(Vec::len).sum::<usize>() - (runs.len() - 1);
    let (body, parts) = match profile {
        Carried::Region(region) => {
            if let ([run], true) = (runs.as_slice(), shifted) {
                joined(region, run, &kept, cx, budget)?
            } else if let ([run], false) = (runs.as_slice(), walk.closed) {
                let cut = creases.first().map_or(&[][..], Vec::as_slice);
                let folding = walk.folding(run, &folds, budget, cx.stop)?;
                // a plain profile's motion along a smooth path in one plane is known at every
                // station, on both sides of a joint (PF11780)
                let motions = match across {
                    Some(a) if walk.corners.is_empty() => walk.motions(run, &a, budget, cx.stop)?,
                    _ => Vec::new(),
                };
                let how = (cut, folding.as_slice(), motions.as_slice());
                match &walk.ends {
                    Some(ends) => ended(region, run, &kept, ends, how, cx, budget)?,
                    None => lofted(region, run, &kept, how, cx, budget)?,
                }
            } else {
                stitched(
                    region,
                    (&runs, &creases),
                    &loops,
                    &kept,
                    walk.closed,
                    smooth,
                    cx,
                    budget,
                )?
            }
        }
        Carried::Chain(chain) => {
            let (made, parts) = sheets(
                chain.segments(),
                &runs,
                kept_at(&kept, 0),
                &creases,
                smooth,
                cx,
                budget,
            )?;
            // `chain`, `plane` and `start` are those the stations were laid from, and round a
            // closed path the plane is square to the start's tangent, so every point of the
            // chain sets out along it
            let made = cx.metered(budget, |cx| {
                scx_make::closed_walls_face_out(made, chain, plane, (start.1.as_vec(), 0.0), cx)
            })?;
            (made, parts)
        }
    };
    // the walls' proof above is the motion's; the fit is read too, by the same rule at every
    // height, where the profile comes near a bend's radius (PF11780)
    if let Some(a) = across
        && walk.corners.is_empty()
        && folds.is_empty()
    {
        let side = a.sides[0].max(a.sides[1]) * lean.max(1.0);
        let tight = curvature
            .iter()
            .enumerate()
            .max_by(|x, y| x.1.total_cmp(y.1))
            .filter(|&(_, &k)| k * side >= FIT_READ);
        // perf: one more read of the walls and their edges, only that near a radius
        if let Some((piece, &k)) = tight
            && !fit_holds(&body, res, budget, cx.stop)?
        {
            return Err(MakeError::Refused(Refusal::TightArc {
                piece,
                radius: k.recip(),
                reach: side,
            })
            .into());
        }
    }
    let basis = Some(Basis::Sampled {
        owed: Owed::PathSkin,
    });
    paid(numbers.len(), budget, cx.stop)?;
    let pieces = walk.taken(&numbers);
    // a shrinking end that does not begin at a joint begins more than the resolution from it
    let least = 0.5 * zone / walk.total;
    let faces = parts.record(&given, (&pieces, least), basis, &mut |n| {
        paid(n, budget, cx.stop)
    })?;
    // a step's work is added up once it is done, so what the last took past the grant is asked here
    budget
        .charge(0)
        .map_err(|e| MakeError::Loft(LoftError::Exhausted(e)))?;
    Ok(Made {
        body,
        faces: PathSwept {
            basis,
            stations,
            placed,
            middle,
            folds,
            retried,
            untold,
            warnings: Vec::new(),
            faces,
        },
    })
}

/// The part of a wall's least rate a jump of its rates may be for one smooth fit to run over it
/// ([`Walk::motions`]): the fit strays by no more than the jump, so it cannot turn back there.
const RATE_STEP: f64 = 1.0e-3;

/// The share of a bend's radius from which the fitted walls are read ([`fit_holds`]): under it the
/// walls keep a quarter of the path's own rate, which the fit does not come near to losing.
const FIT_READ: f64 = 0.75;

/// Whether the fitted walls of `body` run on as the sections do: no edge between them fails the
/// shape check, and no wall turns back along the path, read across it at each knot span's ends
/// and quarters and along it at each span's ends and middle (a cubic's rate between them is a
/// parabola). A wall that turns back is a witness: nothing sound is refused.
///
/// Each edge and face is a unit, read or not; an edge's points and knots are paid for before the
/// part it uses is cut out of its curve, and each knot span of a wall each time it is gone over.
fn fit_holds(
    body: &Brep,
    res: Resolution,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, PathSweepCause> {
    for e in body.edges() {
        paid(1, budget, stop)?;
        let EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            interval,
        } = e.shape()
        else {
            continue;
        };
        // an end section's edges are parts of its one outline, whose corners are not theirs
        let Some(used) = used_part(c, *interval, budget, stop)? else {
            continue;
        };
        let check = ShapeCheck {
            curve: Arc::new(used),
            ends: [EndSupport::Free; 2],
            res,
        };
        let failed = check.run(budget, stop).map_err(PathSweepCause::Bend)?;
        if matches!(failed, ShapeVerdict::Fails { .. }) {
            return Ok(false);
        }
    }
    for f in body.faces() {
        paid(1, budget, stop)?;
        let Surface::Nurbs(s) = f.surface() else {
            continue;
        };
        // read where they are, a knot that repeats passed over: nothing is copied
        let (us, vs) = (s.knots(ParamAxis::U), s.knots(ParamAxis::V));
        for w in us.windows(2) {
            paid(1, budget, stop)?;
            let &[a, b] = w else { continue };
            if a == b {
                continue;
            }
            for (u, from) in [
                (a, Approach::Above),
                (0.75 * a + 0.25 * b, Approach::Above),
                (0.5 * (a + b), Approach::Above),
                (0.25 * a + 0.75 * b, Approach::Above),
                (b, Approach::Below),
            ] {
                if !runs_on(s, (u, from), vs, budget, stop)? {
                    return Ok(false);
                }
            }
        }
    }
    Ok(true)
}

/// The part of `c` over `interval`, `None` where it has none: its points and knots are gone over and
/// copied, and paid for before.
fn used_part(
    c: &NurbsCurve<3>,
    interval: Extent1d,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Option<NurbsCurve<3>>, PathSweepCause> {
    paid(c.points().len() + c.knots().len(), budget, stop)?;
    Ok(c.trimmed(interval).ok())
}

/// Whether the wall `s` turns back nowhere along the path at `u`, read from the side `from`: its
/// rate at the ends and middle of each span of the knots `vs`, from place to place.
fn runs_on(
    s: &NurbsSurface<3>,
    (u, from): (f64, Approach),
    vs: &[f64],
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<bool, PathSweepCause> {
    // the rate the wall came in at
    let mut last: Option<Vec3> = None;
    for w in vs.windows(2) {
        paid(1, budget, stop)?;
        let &[a, b] = w else { continue };
        if a == b {
            continue;
        }
        for (v, side) in [
            (a, Approach::Above),
            (a + 0.5 * (b - a), Approach::Above),
            (b, Approach::Below),
        ] {
            let jet = s
                .jet::<1>([u, v], [from, side])
                .map_err(|_| PathSweepCause::Station)?;
            let rate = Vec3::from_array(jet.get(0, 1).ok_or(PathSweepCause::Station)?);
            if last.is_some_and(|l| l.dot(rate) < 0.0) {
                return Ok(false);
            }
            last = Some(rate);
        }
    }
    Ok(true)
}

/// The most units [`paid`] charges between two looks at the stop.
const PAID_AT_ONCE: usize = 256;

/// Charges `units` for work that is begun after it, in blocks, the stop looked at before each.
fn paid(
    units: usize,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<(), PathSweepCause> {
    let mut left = units;
    while left > 0 {
        let block = left.min(PAID_AT_ONCE);
        stop.check().map_err(MakeError::from)?;
        budget
            .charge(block as u64)
            .map_err(|e| MakeError::Loft(LoftError::Exhausted(e)))?;
        left -= block;
    }
    Ok(())
}

/// An open path with no corner: each loop's tube the loft through the sections, cut at the
/// sections `creases` ([`creases`]), carried by `motions` where they are known, the holes'
/// subtracted from the outer one's. The walls may meet themselves and the ends only between the
/// sections of `folds` ([`Walk::folding`]).
fn lofted(
    region: &Region,
    run: &[Placed],
    kept: &[Option<Vec<bool>>],
    (creases, folds, motions): (&[usize], &[Range<usize>], &[Motion]),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Brep, Parts), PathSweepCause> {
    let at = bands(run, creases)?;
    let tube = |l: usize,
                segments: &[Segment],
                joins: Option<&[bool]>,
                cx: &mut Cx<'_>,
                budget: &mut Budget|
     -> Result<(Brep, Parts), PathSweepCause> {
        let sections = sections(segments, run, joins, &mut |_| Ok(()))?;
        // each loop's loft has the motions for its own
        paid(motions.len(), budget, cx.stop)?;
        let made = cx.metered(budget, |cx| {
            let how = Loft::new(LoftRules::as_saved())
                .with_corners(creases.to_vec())
                .with_folds(folds.to_vec())
                .with_motions(motions.to_vec());
            loft(&sections, &how, cx)
        })?;
        let mut parts = Parts::lofted(l, &made.faces, &at, &mut |n| paid(n, budget, cx.stop))?;
        parts.start.extend(made.faces.start);
        parts.end.extend(made.faces.end);
        Ok((made.body, parts))
    };
    let mut made = tube(0, region.outer().segments(), kept_at(kept, 0), cx, budget)?;
    for (h, hole) in region.holes().iter().enumerate() {
        let tool = tube(h + 1, hole.segments(), kept_at(kept, h + 1), cx, budget)?;
        made = bored(made, tool, cx, budget)?;
    }
    Ok(made)
}

/// The tube `body` with a hole's, `tool`, taken from it.
fn bored(
    (body, parts): (Brep, Parts),
    (tool, mut hole): (Brep, Parts),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Brep, Parts), PathSweepCause> {
    // the tool's own caps make none of the body's
    hole.start.clear();
    hole.end.clear();
    let done = boolean(&body, &tool, BooleanOp::Subtract, cx).map_err(PathSweepCause::Boolean)?;
    let parts = Parts::combined(vec![parts, hole], &done.changes, &mut |n| {
        paid(n, budget, cx.stop)
    })?;
    Ok((done.body, parts))
}

/// The fractions of the path `run` starts at, is cut at (its sections `cut`) and ends at. A run round
/// to the start of a closed path ends on the first section itself ([`close`]), a whole path on.
fn bands(run: &[Placed], cut: &[usize]) -> Result<Vec<f64>, PathSweepCause> {
    let (Some(first), Some(last)) = (run.first(), run.last()) else {
        return Err(PathSweepCause::Station);
    };
    let mut at = vec![first.u];
    for &k in cut {
        at.push(run.get(k).ok_or(PathSweepCause::Station)?.u);
    }
    let before = at.last().copied().unwrap_or(first.u);
    at.push(if last.u > before {
        last.u
    } else {
        last.u + 1.0
    });
    Ok(at)
}

/// Pays for reading `path` and a profile of `sides` sides: a unit, the sides and the pieces, which are
/// told without going over them, then what the pieces hold, a block of them at a time. A piece may hold
/// nothing, so each block is a unit at least.
fn entered(path: &PointPath, sides: usize, pay: Pay<'_>) -> Result<(), PathSweepCause> {
    pay(1 + sides + path.pieces.len())?;
    for block in path.pieces.chunks(PAID_AT_ONCE) {
        pay(1 + block.iter().map(PathPiece::stored).sum::<usize>())?;
    }
    Ok(())
}

/// Asked for so many units before the work they are for is begun ([`paid`]).
type Pay<'a> = &'a mut dyn FnMut(usize) -> Result<(), PathSweepCause>;

/// What `segments` store: a unit each, and one for each control of a Bézier.
fn stored(segments: &[Segment]) -> usize {
    let of = |s: &Segment| match s {
        Segment::Bezier(b) => 1 + b.controls().len(),
        _ => 1,
    };
    segments.iter().map(of).sum()
}

/// The loft's sections of `segments` placed by `run`, `joins` its runs as one curve each (PF2618).
/// `pay` is asked for each section and its joins, and for each block of its segments, before they are
/// made.
fn sections<'a>(
    segments: &[Segment],
    run: impl IntoIterator<Item = &'a Placed>,
    joins: Option<&[bool]>,
    pay: Pay<'_>,
) -> Result<Vec<Section>, PathSweepCause> {
    run.into_iter()
        .map(|p| {
            pay(1 + joins.map_or(0, <[bool]>::len))?;
            let (f, map) = p.local()?;
            let mut placed = Vec::new();
            for block in segments.chunks(PAID_AT_ONCE) {
                pay(stored(block))?;
                placed.extend(mapped(block, &map)?);
            }
            let section = Section::new(f, placed);
            Ok(match joins {
                Some(j) => section.with_joins(j.to_vec()),
                None => section,
            })
        })
        .collect()
}

/// An open path with no corner whose `ends` shrink (module `path_ends`), in pieces stitched on the
/// sections they share: each such end lofted to its point on the path from the crease nearest to
/// it, or from where it begins; what is left lofted as [`lofted`] does it, cut where an end begins and
/// at its `creases`.
fn ended(
    region: &Region,
    run: &[Placed],
    kept: &[Option<Vec<bool>>],
    ends: &Ends,
    (creases, folds, motions): (&[usize], &[Range<usize>], &[Motion]),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Brep, Parts), PathSweepCause> {
    let (segments, joins) = (region.outer().segments(), kept_at(kept, 0));
    let zone = cx.doc.resolution().zone().mm();
    let stop = cx.stop;
    // the stations gone over for where the ends begin, sized and handed to the two points
    paid(4 * run.len(), budget, stop)?;
    let place = |u: f64| run.iter().position(|p| p.u == u);
    let [from, to] = ends.cuts;
    let (Some(from), Some(to), Some(last)) = (place(from), place(to), run.len().checked_sub(1))
    else {
        return Err(PathSweepCause::Station);
    };
    let run: Vec<Placed> = run.iter().map(|p| p.sized(ends.scale(p.u))).collect();
    // the sections the two points are lofted from
    let crease = |k: Option<&usize>| k.copied();
    let head = ends
        .shrinks(0)
        .then(|| crease(creases.first()).unwrap_or(from).min(from));
    let tail = ends
        .shrinks(1)
        .then(|| crease(creases.last()).unwrap_or(to).max(to));
    let mut walls = Vec::new();
    let mut parts: Vec<Parts> = Vec::new();
    // the faces of the loft `made` over the sections `at`, its caps where they end the path
    let named = |made: &LoftFaces, at: &[f64], ends: [usize; 2], budget: &mut Budget| {
        let mut parts = Parts::lofted(0, made, at, &mut |n| paid(n, budget, stop))?;
        for (k, cap) in ends.into_iter().zip([made.start, made.end]) {
            match k {
                0 => parts.start.extend(cap),
                k if k == last => parts.end.extend(cap),
                _ => {}
            }
        }
        Ok::<_, PathSweepCause>(parts)
    };
    // a cap stays where the whole section ends the path
    let capped = |k: usize| k == 0 || k == last;
    for (base, end) in [(head, 0), (tail, last)] {
        let Some(base) = base else { continue };
        // from its base on to its point
        let mut along: Vec<&Placed> = (run.get(base.min(end)..=base.max(end)))
            .into_iter()
            .flatten()
            .collect();
        if end == 0 {
            along.reverse();
        }
        let Some((tip, along)) = along.split_last() else {
            return Err(PathSweepCause::Station);
        };
        let along = along.iter().copied();
        let sections = sections(segments, along, joins, &mut |n| paid(n, budget, stop))?;
        let made = cx.metered(budget, |cx| {
            scx_make::loft::loft_to_point(&sections, tip.origin, LoftEnd::Free, cx)
        })?;
        match folded(&made.body, zone, budget, cx.stop)? {
            Some(false) => {}
            Some(true) => {
                let end = usize::from(end != 0);
                return Err(PathSweepCause::End(SweepEndFault::Folded { end }));
            }
            // Sampled: Owed::WallsFold, where the search does not settle it.
            None => cx.scratch.owe(Owed::WallsFold, None),
        }
        let ends = [base.min(end), base.max(end)].map(|k| run.get(k).map(|p| p.u));
        let [Some(from), Some(to)] = ends else {
            return Err(PathSweepCause::Station);
        };
        parts.push(named(&made.faces, &[from, to], [base, end], budget)?);
        walls.push((made, [!capped(base), false]));
    }
    let mut breaks = vec![head.unwrap_or(0), from, to, tail.unwrap_or(last)];
    breaks.dedup();
    for w in breaks.windows(2) {
        let [a, b] = *w else { continue };
        let part = run.get(a..=b).ok_or(PathSweepCause::Station)?;
        let sections = sections(segments, part, joins, &mut |n| paid(n, budget, stop))?;
        paid(1 + creases.len() + folds.len(), budget, stop)?;
        let cuts = creases.iter().filter(|&&k| k > a && k < b);
        let folds = folds.iter().filter(|f| f.start >= a && f.end <= b);
        // the motion that is known is the whole section's
        let motions = if a >= from && b <= to {
            motions.get(a..=b).unwrap_or_default()
        } else {
            &[]
        };
        paid(motions.len(), budget, cx.stop)?;
        let cuts: Vec<usize> = cuts.map(|k| k - a).collect();
        let at = bands(part, &cuts)?;
        let how = Loft::new(LoftRules::as_saved())
            .with_corners(cuts)
            .with_folds(folds.map(|f| f.start - a..f.end - a).collect())
            .with_motions(motions.to_vec());
        let made = cx.metered(budget, |cx| loft(&sections, &how, cx))?;
        parts.push(named(&made.faces, &at, [a, b], budget)?);
        walls.push((made, [a, b].map(|k| !capped(k))));
    }
    if let [(made, [false, false])] = walls.as_slice() {
        let one = parts.pop().ok_or(PathSweepCause::Station)?;
        return Ok((made.body.clone(), one));
    }
    let walls = opened(&walls, *cx.doc, &mut |n| paid(n, budget, stop))?;
    let refs: Vec<&Brep> = walls.iter().collect();
    let stitched = cx
        .metered(budget, |cx| stitch(&refs, Want::Solid, cx))
        .map_err(PathSweepCause::Stitch)?;
    let parts = Parts::combined(parts, &stitched.done.changes, &mut |n| {
        paid(n, budget, cx.stop)
    })?;
    Ok((stitched.done.body, parts))
}

/// Whether a spline wall of `body` is proved to lie on itself within `zone`, asked as the full check
/// asks it and paid for by its net before; `None` where that search leaves a wall open and proves none.
/// `Some(false)` is that no fold was found, no proof that there is none.
fn folded(
    body: &Brep,
    zone: f64,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Option<bool>, PathSweepCause> {
    let mut settled = true;
    for face in body.faces() {
        paid(1, budget, stop)?;
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        paid(net.points().points().len(), budget, stop)?;
        let mut whole = |_| TrimSide::Inside;
        let found = match net.planar_fold(zone, &mut whole, stop, budget) {
            Ok(PlanarFold::NotPlanar) => net.curved_fold(zone, &mut whole, stop, budget),
            Ok(PlanarFold::Folds(at)) => Ok(CurvedFold::Folds(at)),
            Ok(PlanarFold::Unfolded) => Ok(CurvedFold::NotFound),
            Ok(PlanarFold::Undecided) => Ok(CurvedFold::Undecided),
            Err(e) => Err(e),
        };
        match found {
            Ok(CurvedFold::Folds(_)) => return Ok(Some(true)),
            Ok(CurvedFold::NotFound | CurvedFold::NotAsked) => {}
            Err(NurbsSurfaceError::Exhausted(e)) => {
                return Err(MakeError::Loft(LoftError::Exhausted(e)).into());
            }
            Err(NurbsSurfaceError::Stopped(e)) => return Err(MakeError::from(e).into()),
            Ok(CurvedFold::Undecided) | Err(_) => settled = false,
        }
    }
    Ok(settled.then_some(false))
}

/// Each loft without the caps its two flags drop ([`open`]).
fn opened(
    walls: &[(Made<LoftFaces>, [bool; 2])],
    doc: Document,
    pay: Pay<'_>,
) -> Result<Vec<Brep>, PathSweepCause> {
    (walls.iter())
        .map(|(made, drop)| open(made, *drop, doc, pay))
        .collect()
}

/// The loft `made` without its cap on the first section, on the last, or both, as `drop` says. `pay` is
/// asked for the whole body before each of the three steps that go over it.
fn open(
    made: &Made<LoftFaces>,
    drop: [bool; 2],
    doc: Document,
    pay: Pay<'_>,
) -> Result<Brep, PathSweepCause> {
    let body = &made.body;
    let whole = 1 + body.face_slots() + body.edge_slots() + body.vertex_slots();
    pay(whole)?;
    let caps = [made.faces.start, made.faces.end];
    let gone: BTreeSet<FaceId> = (caps.into_iter().zip(drop))
        .filter_map(|(cap, drop)| cap.filter(|_| drop))
        .collect();
    let mut draft = body.edit();
    pay(whole)?;
    draft
        .remove_faces(&gone, &BTreeSet::new(), &BTreeSet::new(), Voids::Joined)
        .map_err(|_| PathSweepCause::Station)?;
    pay(whole)?;
    let (walls, _) = draft.finish(&doc).map_err(|_| PathSweepCause::Station)?;
    Ok(walls)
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
) -> Result<(Brep, Parts), PathSweepCause> {
    let at = bands(run, &[])?;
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
    let tube = |l: usize,
                segments: &[Segment],
                joins: Option<&[bool]>,
                cx: &mut Cx<'_>,
                budget: &mut Budget|
     -> Result<(Brep, Parts), PathSweepCause> {
        let profile = sides(&flat, &loop_sides(segments, joins, zone)?)?;
        let made = cx.metered(budget, |cx| {
            sweep_stations(&profile, &maps, StationEnds::Joined, cx)
        })?;
        let StationFaces::Joined(sheet) = &made.faces else {
            return Err(PathSweepCause::Station);
        };
        let runs = side_runs(segments.len(), joins);
        let parts = Parts::sheet(l, sheet, &runs, &at, &mut |n| paid(n, budget, cx.stop))?;
        Ok((made.body, parts))
    };
    let mut made = tube(0, region.outer().segments(), kept_at(kept, 0), cx, budget)?;
    for (h, hole) in region.holes().iter().enumerate() {
        let tool = tube(h + 1, hole.segments(), kept_at(kept, h + 1), cx, budget)?;
        made = bored(made, tool, cx, budget)?;
    }
    Ok(made)
}

/// A closed path, or one with corners (module docs): each loop's sheet lofted along each run,
/// the runs meeting on their shared mitre sections, an open path's ends capped, all stitched
/// into one solid (a hole's tube round a closed path is a cavity of it). Round a path that
/// closes `smooth`ly, a run that comes back to its first section is skinned closed smoothly
/// across it (`scx_make::loft::loft_sheet_round`, PF3568); otherwise each run's sheet is
/// creased at its `creases` (the pin's run joints under Sample, PF3665).
#[allow(clippy::too_many_arguments)]
fn stitched(
    region: &Region,
    (runs, creases): (&[Vec<Placed>], &[Vec<usize>]),
    loops: &[&[Segment]],
    kept: &[Option<Vec<bool>>],
    closed: bool,
    smooth: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Brep, Parts), PathSweepCause> {
    let zone = cx.doc.resolution().zone().mm();
    let mut sheets = Vec::with_capacity(loops.len() * runs.len() + 2);
    let mut parts = Vec::with_capacity(sheets.capacity());
    for (l, segments) in loops.iter().enumerate() {
        let flat = loop_sides(segments, kept_at(kept, l), zone)?;
        let sides_of = side_runs(segments.len(), kept_at(kept, l));
        for (i, run) in runs.iter().enumerate() {
            let sections = run
                .iter()
                .map(|p| sides(p, &flat))
                .collect::<Result<Vec<_>, _>>()?;
            let cut = creases.get(i).map_or(&[][..], Vec::as_slice);
            let sheet = cx.metered(budget, |cx| {
                if smooth {
                    loft_sheet_round(&sections, ROUND_DEGREE, cx)
                } else if cut.is_empty() {
                    loft_sheet(&sections, ROUND_DEGREE, [Leave::default(); 2], cx)
                } else {
                    loft_sheet_with_corners(&sections, cut, cx)
                }
            })?;
            let at = bands(run, if smooth { &[] } else { cut })?;
            parts.push(Parts::sheet(l, &sheet.faces, &sides_of, &at, &mut |n| {
                paid(n, budget, cx.stop)
            })?);
            sheets.push(sheet.body);
        }
    }
    if !closed {
        let ends = [
            runs.first().and_then(|r| r.first()),
            runs.last().and_then(|r| r.last()),
        ];
        for (end, at_end) in ends.into_iter().zip([false, true]) {
            let end = end.ok_or(PathSweepCause::Station)?;
            let cap = cap(region, kept, end, cx)?;
            parts.push(Parts::cap(
                cap.faces().map(scx_brep::Face::id).collect(),
                at_end,
            ));
            sheets.push(cap);
        }
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let stitched = cx
        .metered(budget, |cx| stitch(&refs, Want::Solid, cx))
        .map_err(PathSweepCause::Stitch)?;
    let parts = Parts::combined(parts, &stitched.done.changes, &mut |n| {
        paid(n, budget, cx.stop)
    })?;
    Ok((stitched.done.body, parts))
}

/// A chain's sheet (module docs): its sheet lofted along each run, the runs of a path with
/// corners stitched on their shared mitre sections into one sheet; one run (a smooth path,
/// open or closed) is its one sheet, cut at the sections `creases` ([`creases`]; an oblique
/// chain's along a smooth open path, PF2862). A mitre edge the stitch leaves open is
/// `Unsupported::CornerSeamOpen`, never a slit left in the sheet. Round a path that closes
/// `smooth`ly, the sheet closes smoothly across its first section (`loft_sheet_round`, PF3568).
fn sheets(
    segments: &[Segment],
    runs: &[Vec<Placed>],
    kept: Option<&[bool]>,
    creases: &[Vec<usize>],
    smooth: bool,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<(Brep, Parts), PathSweepCause> {
    let flat = loop_sides(segments, kept, cx.doc.resolution().zone().mm())?;
    let sides_of = side_runs(segments.len(), kept);
    let mut sheets = Vec::with_capacity(runs.len());
    let mut parts = Vec::with_capacity(runs.len());
    for (i, run) in runs.iter().enumerate() {
        let sections = run
            .iter()
            .map(|p| sides(p, &flat))
            .collect::<Result<Vec<_>, _>>()?;
        let cut = creases.get(i).map_or(&[][..], Vec::as_slice);
        let sheet = cx.metered(budget, |cx| {
            if smooth {
                loft_sheet_round(&sections, ROUND_DEGREE, cx)
            } else if cut.is_empty() {
                loft_sheet(&sections, ROUND_DEGREE, [Leave::default(); 2], cx)
            } else {
                loft_sheet_with_corners(&sections, cut, cx)
            }
        })?;
        let at = bands(run, if smooth { &[] } else { cut })?;
        parts.push(Parts::sheet(0, &sheet.faces, &sides_of, &at, &mut |n| {
            paid(n, budget, cx.stop)
        })?);
        sheets.push(sheet.body);
    }
    if sheets.len() == 1
        && let (Some(one), Some(parts)) = (sheets.pop(), parts.pop())
    {
        return Ok((one, parts));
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
    let parts = Parts::combined(parts, &stitched.done.changes, &mut |n| {
        paid(n, budget, cx.stop)
    })?;
    Ok((stitched.done.body, parts))
}

/// The planar face closing an open cornered path's end: the region carried onto its (square)
/// section ([`Placed::local`]), a run of `kept` one edge as it is one of the wall's.
fn cap(
    region: &Region,
    kept: &[Option<Vec<bool>>],
    end: &Placed,
    cx: &mut Cx<'_>,
) -> Result<Brep, PathSweepCause> {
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
    Ok(sheet_joined(&[placed], &[kept.to_vec()], &f, cx)?.body)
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

/// A lower bound on `t . d` over a rational Bezier span of homogeneous control points `h =
/// (w X, w)` (positive weights), `t` its unit tangent and `d` a unit vector (PF5873): the
/// least of [`pairs_along`] over the span, or over its halves where that does not resolve
/// it, halved again as needed up to [`HALVINGS`] deep (de Casteljau at `1/2`, each half's
/// points held within a radius of their exact values: a span whose tangent stays ahead of
/// `d` but whose control points' differences do not, as an S-bend's, is resolved by its
/// halves, whose differences close on the tangent). `-1` where some piece at that depth
/// still does not resolve. The points are first taken by a common power of two to a
/// largest magnitude in `[1, 2)`, exactly or not at all (declined), so no product or square
/// leaves the normal range unaccounted (t2 zzIM).
fn span_least_along(ctrl: &[[f64; 4]], d: Vec3) -> f64 {
    pieces_read(ctrl, &|pts, rad| pairs_along(pts, rad, d))
        .map_or(-1.0, |reads| reads.into_iter().fold(1.0, f64::min))
}

/// A lower bound on the sine `|t x a| / |a|` over a rational Bezier span (as
/// [`span_least_along`]), `t` its unit tangent and `a` a direction, read directly rather
/// than through a cosine near one (t2 zzIX: a tangent 5.7e-11 off `a` read through `w`, the
/// chord's part square to `a`, lost its residual along `a`): for each piece (halved as
/// there) `e = chord x a`, so that `|t x a| |e| >= (t x a) . e = t . (a x e)`; `m`, the
/// rounded `a x e`, lies within `gamma(6) |a| |e|` of it, and [`pairs_along`] bounds `t .
/// m` from below, `m` and the scale first taken by a common power of two to `|m| < 1`
/// (`pairs_along` reads a cosine, at most one). `0` (no bound) where a piece does not
/// resolve.
fn span_least_sine(ctrl: &[[f64; 4]], a: Vec3) -> f64 {
    let read = |pts: &[[f64; 4]], rad: f64| -> Option<f64> {
        let (first, last) = (pts.first()?, pts.last()?);
        let at = |h: &[f64; 4]| Vec3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
        let e = (at(last) - at(first)).cross(a);
        let m = a.cross(e);
        let scale = a.length() * e.length() * (1.0 + gamma(4));
        if scale.is_nan() || scale <= 0.0 || !scale.is_finite() {
            return None;
        }
        // `m` and `scale` by a common power of two putting `m`'s largest part in `[1/4,
        // 1/2)`, exactly or not at all: `pairs_along` reads at most one, `|m|` now under it
        let big = m.x.abs().max(m.y.abs()).max(m.z.abs());
        if !big.is_normal() {
            return None;
        }
        let biased = i64::try_from((big.to_bits() >> 52) & 0x7ff).ok()?;
        let shift = 1023 - 2 - biased;
        let by = |x: f64| {
            let y = scx_num::rational::scale_by_pow2(x, shift);
            (scx_num::rational::scale_by_pow2(y, -shift) == x).then_some(y)
        };
        let (m, scale) = (Vec3::new(by(m.x)?, by(m.y)?, by(m.z)?), by(scale)?);
        let sine = (pairs_along(pts, rad, m)? - gamma(6) * scale) / scale * (1.0 - gamma(4));
        (sine > 0.0).then_some(sine)
    };
    pieces_read(ctrl, &read).map_or(0.0, |reads| reads.into_iter().fold(1.0, f64::min))
}

/// A span's homogeneous control points.
type Hull = Vec<[f64; 4]>;

/// A read of a span's piece: its points, and the radius within which each coordinate lies
/// of its exact value.
type PieceRead<'a> = &'a dyn Fn(&[[f64; 4]], f64) -> Option<f64>;

/// The most halvings [`pieces_read`] takes a span to: 256 pieces.
const HALVINGS: u32 = 8;

/// `read` of each piece of the span `ctrl` (taken to `[1, 2)` by [`to_unit_binade`]), the
/// span itself where `read` resolves it, else its halves in turn, at most [`HALVINGS`]
/// deep; `None` where a piece at that depth is not resolved. `read` takes a piece's points
/// and the radius within which each coordinate lies of its exact value.
fn pieces_read(ctrl: &[[f64; 4]], read: PieceRead<'_>) -> Option<Vec<f64>> {
    let ctrl = to_unit_binade(ctrl)?;
    let mut reads = Vec::new();
    let mut todo = vec![(ctrl, 0.0_f64, 0_u32)];
    while let Some((pts, rad, depth)) = todo.pop() {
        if let Some(r) = read(&pts, rad) {
            reads.push(r);
            continue;
        }
        if depth >= HALVINGS {
            return None;
        }
        let (left, right, rad) = span_halves(&pts, rad)?;
        todo.push((right, rad, depth + 1));
        todo.push((left, rad, depth + 1));
    }
    Some(reads)
}

/// The halves of the span `pts` at `1/2` (de Casteljau), and the radius within which their
/// coordinates lie of their exact values: each step a half sum, its sum rounded within
/// `u` of its value (at most twice the largest), its half exact but below the normal range,
/// so each of the `n` steps adds at most `gamma(2)` of the largest and a least normal.
fn span_halves(pts: &[[f64; 4]], rad: f64) -> Option<(Hull, Hull, f64)> {
    let top = pts.iter().flatten().fold(0.0_f64, |m, &x| m.max(x.abs()));
    let mut row = pts.to_vec();
    let mut left = vec![*row.first()?];
    let mut right = vec![*row.last()?];
    let mut grown = rad;
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| {
                let mut mid = [f64::NAN; 4];
                if let [p, q] = w {
                    for ((m, a), b) in mid.iter_mut().zip(p).zip(q) {
                        *m = (a + b) * 0.5;
                    }
                }
                mid
            })
            .collect();
        left.push(*row.first()?);
        right.push(*row.last()?);
        grown += gamma(2) * top + f64::MIN_POSITIVE;
    }
    right.reverse();
    Some((left, right, grown))
}

/// A lower bound on `t . d` over the span of homogeneous points `ctrl` (taken to `[1, 2)`,
/// each coordinate within `rad` of its exact value), or `None` where it is not shown
/// positive. With `B_i` the Bernstein basis the derivative's numerator is a positive
/// combination of `v_ij = w_i (w X)_j - w_j (w X)_i`, `i < j` (`sum B_i B_j (j - i) w_i w_j
/// (b_j - b_i) / (u (1 - u))`), so where every `v_ij . d / |v_ij|` is at least `m > 0`, so
/// is `t . d` (the triangle inequality). Each `v_ij` is enclosed before it is normalised
/// (t2 zzIC: two points 1e12 out whose quotients round together lose a difference of
/// 2.5e-5): each component within `gamma(4)` of its two products, a least normal and the
/// radius's reach, its dot with `d` taken at its least and its length at its most, read
/// over its largest part so no square leaves the range (t2 zzIM). A `v_ij` proved zero
/// (exact points, each component's products equal with equal exact residuals) is skipped;
/// one whose least dot is not positive is not resolved.
fn pairs_along(ctrl: &[[f64; 4]], rad: f64, d: Vec3) -> Option<f64> {
    // a product's or a sum's least step below the normal range, and the least product whose
    // `two_prod` residual is exact (its exponents' sum past the normal range by 53)
    let (tiny, exact) = (f64::MIN_POSITIVE, f64::from_bits(0x03f0_0000_0000_0000));
    let d = [d.x, d.y, d.z];
    let mut low = 1.0_f64;
    for (i, hi) in ctrl.iter().enumerate() {
        for hj in ctrl.iter().skip(i + 1) {
            let (wi, wj) = (hi[3], hj[3]);
            let (mut dot, mut slack, mut size) = (0.0, 0.0, 0.0);
            let mut parts = [0.0_f64; 3];
            let mut zero = rad == 0.0;
            for (((&xj, &xi), &dk), part) in hj.iter().zip(hi.iter()).zip(d.iter()).zip(&mut parts)
            {
                let ((a, ra), (b, rb)) = (
                    scx_num::eft::two_prod(wi, xj),
                    scx_num::eft::two_prod(wj, xi),
                );
                // equal products with equal exact residuals, or both exactly zero
                zero &= a == b && ra == rb && (a.abs() >= exact || (xi == 0.0 && xj == 0.0));
                let v = a - b;
                // the products' rounding, and the points' radius: `|w x' - w' x| <= rad
                // (|w| + |x|) + rad^2` for each
                let near = rad * (wi.abs() + xj.abs() + wj.abs() + xi.abs()) + 2.0 * rad * rad;
                let e = gamma(4) * (a.abs() + b.abs()) + near * (1.0 + gamma(4)) + tiny;
                dot += v * dk;
                slack += e * dk.abs();
                size += v.abs() * dk.abs();
                *part = v.abs() + e;
            }
            if zero {
                continue;
            }
            // the least dot: less the enclosures' reach along `d` and the sum's own rounding
            let least = dot - slack * (1.0 + gamma(4)) - gamma(4) * size - 4.0 * tiny;
            // the most length, its parts over the largest so no square falls out of range
            let top = parts.iter().fold(0.0_f64, |m, &p| m.max(p));
            let sum: f64 = parts.iter().map(|&p| (p / top) * (p / top)).sum();
            let most = top * sum.sqrt() * (1.0 + gamma(10));
            if least.is_nan() || least <= 0.0 || most.is_nan() || most <= 0.0 {
                return None;
            }
            low = low.min(least / most * (1.0 - gamma(2)));
        }
    }
    Some(low)
}

/// `ctrl` times the common power of two putting its largest magnitude in `[1, 2)`: the same
/// span (homogeneous points sharing a factor), its products then clear of overflow and its
/// largest well inside the normal range. `None` where a coordinate is not finite, every one
/// is zero, or one would lose a bit (falling below the normal range).
fn to_unit_binade(ctrl: &[[f64; 4]]) -> Option<Vec<[f64; 4]>> {
    use scx_num::rational::scale_by_pow2;
    let most = ctrl
        .iter()
        .flatten()
        .try_fold(0.0_f64, |m, &x| x.is_finite().then(|| m.max(x.abs())))?;
    if most <= 0.0 {
        return None;
    }
    // the largest's exponent by its bits, a subnormal lifted into the normal range first
    let lift = if most < f64::MIN_POSITIVE { 600 } else { 0 };
    let biased = i64::try_from((scale_by_pow2(most, lift).to_bits() >> 52) & 0x7ff).ok()?;
    let shift = lift + 1023 - biased;
    ctrl.iter()
        .map(|h| {
            let s = h.map(|x| scale_by_pow2(x, shift));
            s.iter()
                .zip(h)
                .all(|(&y, &x)| scale_by_pow2(y, -shift) == x)
                .then_some(s)
        })
        .collect()
}

/// An arc's or a helix's turn read as its evaluator reads it (`space_path`'s `Winding`
/// and `helix_tangent`, PF5873 t2 zzJQ): `k` the unit axis, `r0` the start's radial from the axis
/// ([`radial_from_axis`]), `kr = k x r0` and `kkr = k x kr`, so the turn's
/// derivative at `phi` is `cos phi kr + sin phi kkr + rise k`, of length about `h = hypot(|kr|,
/// rise)`. `reach` bounds how far `kr` and `kkr` lie from the exact `k^ x w*` and `-r0*`, `w` the
/// start from the centre (and from the evaluator's own reads): each rounding of the normalisation,
/// the radial and the two crosses is within `gamma(n) |w|` for a small `n`, taken generously as
/// `gamma(64) |w|`; the rise's along `k` within `gamma(16) |rise|`.
#[derive(Clone, Copy)]
struct Turn {
    k: Vec3,
    kr: Vec3,
    kkr: Vec3,
    rho: f64,
    h: f64,
    rise: f64,
    reach: f64,
}

impl Turn {
    /// The turn about `axis` through `centre` from `a`, rising `rise` a radian; `None` where
    /// the axis or the radius is none or a value is not finite.
    fn of(a: Point3, centre: Point3, axis: Vec3, rise: f64) -> Option<Self> {
        let k = axis.normalized()?.as_vec();
        let w = a - centre;
        let r0 = radial_from_axis(centre, axis, a);
        let kr = k.cross(r0);
        let kkr = k.cross(kr);
        let rho = kr.length();
        let h = fmath::hypot(rho, rise);
        let reach = gamma(64) * w.length();
        let finite = rho.is_finite() && h.is_finite() && reach.is_finite();
        (finite && rho > 0.0).then_some(Self {
            k,
            kr,
            kkr,
            rho,
            h,
            rise,
            reach,
        })
    }

    /// The rise's reach, `gamma(16) |rise|`.
    fn rise_reach(&self) -> f64 {
        gamma(16) * self.rise.abs()
    }

    /// How far `h` lies from the exact `hypot(rho*, rise)`: `|kr|`'s reach and the length's
    /// and `hypot`'s own rounding.
    fn h_reach(&self) -> f64 {
        self.reach + gamma(4) * self.h
    }

    /// How far a read `N . d / h`, `N = c kr + s kkr + rise k` (`c^2 + s^2 = 1`), lies from
    /// the exact unit tangent's `t* . d = N* . d / h*`: with the numerator's reach `E =
    /// (sqrt 2 reach + rise_reach) |d|` and `e = h_reach` (`|h - h*| <= e < h`), the
    /// difference `|N . d / h - N* . d / h*| <= (E + (|N . d| / h) e) / (h - e)`, a
    /// quotient of lengths, the same at every scale (t2 zzKF). `reach` holds both the coefficients' rounding here and the
    /// evaluator's own (its `r0` the same, its crosses and normalisation within the same
    /// `gamma(n) |w|`), so the bound holds for the exact turn and for the turn as evaluated;
    /// the read's own `sin_cos` and sums are within the `gamma(8)` [`least_along`] takes off.
    /// Infinite where `h_reach` is not under `h`.
    fn slack(&self, d: Vec3) -> f64 {
        let (h, eh) = (self.h, self.h_reach());
        let under = h - eh;
        if under.is_nan() || under <= 0.0 {
            return f64::INFINITY;
        }
        let dl = d.length() * (1.0 + gamma(3));
        let size = self.kr.dot(d).abs() + self.kkr.dot(d).abs() + (self.rise * self.k.dot(d)).abs();
        let num = (core::f64::consts::SQRT_2 * self.reach + self.rise_reach()) * dl + size / h * eh;
        num / under * (1.0 + gamma(8))
    }

    /// Bounds on the exact radius `rho*`: `|kr|` less and more its reach and rounding.
    fn rho_range(&self) -> (f64, f64) {
        let e = self.reach + gamma(3) * self.rho;
        (self.rho - e, self.rho + e)
    }

    /// A bound on the curvature `rho / (rho^2 + rise^2)` over `rho_range` (its greatest at
    /// `rho = |rise|`, falling either side): infinite where the range reaches zero.
    fn most_curvature(&self) -> f64 {
        let (lo, hi) = self.rho_range();
        if lo.is_nan() || lo <= 0.0 {
            return f64::INFINITY;
        }
        let c = self.rise.abs();
        let at = |r: f64| r / (r * r + c * c);
        let most = if lo <= c && c <= hi {
            0.5 / c
        } else {
            at(lo).max(at(hi))
        };
        most * (1.0 + gamma(8))
    }
}

/// A lower bound on `t . d` over the path `segs`, `t` its unit tangent and `d` a unit
/// vector (PF5873: the least `t . t0` [`scx_make::law_lean`] holds a tilted parallel
/// profile's walls to). A line's is its own; an arc's is the sinusoid `(A cos phi - B sin
/// phi) / rho` in its angle `phi` (a helix's the same over `hypot(rho, rise)`, plus its
/// rise's constant part), read at its ends and its turning points inside (at
/// most three under a whole turn; a whole turn or more reaches its least); a span's
/// tangent is a positive combination of its control points' differences, read as
/// [`span_least_along`] reads them. An arc's or a helix's coefficients are read off the
/// evaluator's own crosses, less the reach of their rounding ([`Turn::slack`], t2 zzJQ: a
/// centre far along a tilted axis); each line's and arc's read less its own rounding,
/// `gamma(8)`.
///
/// # Errors
///
/// [`PathSweepCause::Station`] for an arc with no axis or radius, or an angle not a number.
fn least_along(segs: &[PathSeg], d: Vec3) -> Result<f64, PathSweepCause> {
    let mut least = 1.0_f64;
    for seg in segs {
        let here = match *seg {
            PathSeg::Line { a, b } => {
                let t = (b - a).normalized().ok_or(PathSweepCause::Station)?;
                t.as_vec().dot(d)
            }
            PathSeg::Arc {
                a,
                centre,
                axis,
                angle,
            }
            | PathSeg::Helix {
                a,
                centre,
                axis,
                angle,
                ..
            } => {
                let rise = match *seg {
                    PathSeg::Helix { rise, .. } => rise,
                    _ => 0.0,
                };
                let turn = Turn::of(a, centre, axis, rise).ok_or(PathSweepCause::Station)?;
                if !angle.is_finite() {
                    return Err(PathSweepCause::Station);
                }
                // `t(phi) = sign(angle) (cos phi (k x r0) + sin phi (k x (k x r0)) + rise k) /
                // h` (an arc's rise none): a sinusoid and a constant, read off the evaluator's
                // own crosses, less the reach of every rounding (`Turn::slack`)
                let Turn { k, kr, kkr, h, .. } = turn;
                let s = if angle < 0.0 { -1.0 } else { 1.0 };
                let (ca, cb) = (s * kr.dot(d) / h, -s * kkr.dot(d) / h);
                let lift = s * rise * k.dot(d) / h;
                let slack = turn.slack(d);
                let f = |phi: f64| {
                    let (sp, cp) = fmath::sin_cos(phi);
                    ca * cp - cb * sp + lift
                };
                let (lo, hi) = (angle.min(0.0), angle.max(0.0));
                if hi - lo >= TAU {
                    // a whole turn reaches the sinusoid's least (t2 zzIM: no walk of a
                    // huge angle by half turns)
                    lift - fmath::hypot(ca, cb) * (1.0 + gamma(2)) - slack
                } else {
                    let mut most_down = f(lo).min(f(hi));
                    // the turning points: `tan phi = -cb / ca`, every half turn, from the
                    // first at or below `lo`: under a whole turn, at most three inside
                    let first = fmath::atan2(-cb, ca);
                    let mut phi = first - PI * ((first - lo) / PI).floor();
                    for _ in 0..4 {
                        if phi > hi {
                            break;
                        }
                        if phi >= lo {
                            most_down = most_down.min(f(phi));
                        }
                        phi += PI;
                    }
                    most_down - slack
                }
            }
            PathSeg::Bezier(ref b) => span_least_along(b.ctrl(), d),
        };
        if here.is_nan() {
            return Err(PathSweepCause::Station);
        }
        least = least.min(here - gamma(8));
    }
    Ok(least.max(-1.0))
}

/// The most `frame` enlarges a profile in a section along `segs` ([`scx_make::enlarged`]). Each
/// section, a mitre's too, is the profile's image by one linear map. No point of the path is farther
/// from its start than its segments are long, a span no longer than its control polygon.
fn enlarged(segs: &[PathSeg], frame: &PathFrame, res: Resolution) -> Option<f64> {
    let far = segs.iter().try_fold(0.0, |sum, s| {
        let long = match s {
            PathSeg::Bezier(b) => {
                let at = |h: &[f64; 4]| Point3::new(h[0] / h[3], h[1] / h[3], h[2] / h[3]);
                let ctrl = b.ctrl().iter().map(at);
                ctrl.clone()
                    .zip(ctrl.skip(1))
                    .map(|(p, q)| p.distance(q))
                    .sum()
            }
            _ => s.length()?,
        };
        Some(sum + long)
    })?;
    let (first, last) = (segs.first()?, segs.last()?);
    let closes = first.start().distance(last.end()) <= res.zone().mm();
    let next = segs.iter().skip(1).chain(closes.then_some(first));
    let corners = segs
        .iter()
        .zip(next)
        .map(|(a, b)| Some((a.tangents()?.1.normalized()?, b.tangents()?.0.normalized()?)))
        .collect::<Option<Vec<_>>>()?;
    let start = (first.start(), first.tangents()?.0.normalized()?);
    scx_make::enlarged(frame, &corners, start, far, res)
}

/// A free-form path's segments with their lengths, its corners, and whether it ends where it
/// starts.
struct Walk<'a> {
    segs: &'a [PathSeg],
    /// Each span's arc-length table, made once ([`PathSeg::arc_table`]; `None` for lines and
    /// arcs): every station and frame step reads points by length (PF4917).
    tables: Vec<Option<ArcTable>>,
    lengths: Vec<f64>,
    total: f64,
    /// The joins (segment `j` to `j + 1`) that are corners, in order; a closed path's
    /// closing join (the last segment to the first) last, as `segs.len() - 1`.
    corners: Vec<usize>,
    closed: bool,
    /// Its ends, where one shrinks to a point.
    ends: Option<Ends>,
}

/// A place that only goes on along a path's segments.
#[derive(Debug, Clone, Copy, Default)]
struct Along {
    /// The segment.
    piece: usize,
    /// The length of the path before it.
    before: f64,
}

impl Along {
    /// Goes on to the first segment whose end, by the path's length up to it, `holds`, or to the last:
    /// a unit for each gone past.
    fn on(
        &mut self,
        lengths: &[f64],
        holds: impl Fn(f64) -> bool,
        budget: &mut Budget,
        stop: &scx_num::budget::Stop,
    ) -> Result<(), PathSweepCause> {
        while let (Some(&l), true) = (lengths.get(self.piece), self.piece + 1 < lengths.len()) {
            if holds(self.before + l) {
                break;
            }
            paid(1, budget, stop)?;
            self.before += l;
            self.piece += 1;
        }
        Ok(())
    }

    /// Whether the path goes on after this segment and its end, by the path's length up to it, `is` the
    /// one asked for.
    fn ends_at(&self, lengths: &[f64], is: impl Fn(f64) -> bool) -> bool {
        let end = lengths.get(self.piece).map(|l| self.before + l);
        self.piece + 1 < lengths.len() && end.is_some_and(is)
    }
}

impl<'a> Walk<'a> {
    /// The walk of `segs`, its joints read for a section reaching at most `reach`
    /// (`scx_make::is_smooth_joint`, the exact sweep's rule).
    fn new(segs: &'a [PathSeg], res: Resolution, reach: f64) -> Result<Self, PathSweepCause> {
        let zone = res.zone().mm();
        let tables: Vec<Option<ArcTable>> = segs.iter().map(PathSeg::arc_table).collect();
        let lengths: Vec<f64> = segs
            .iter()
            .zip(&tables)
            .map(|(s, t)| match t {
                Some(t) => Ok(t.whole()),
                None => s.length().ok_or(PathCause::Interval),
            })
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
            tables,
            lengths,
            total,
            corners,
            closed,
            ends: None,
        })
    }

    /// The ends `kinds` of this path.
    fn shrinking(&self, kinds: [SweepEnd; 2], zone: f64) -> Result<Ends, SweepEndFault> {
        if self.closed {
            return Err(SweepEndFault::Closed);
        }
        if let Some(&piece) = self.corners.first() {
            return Err(SweepEndFault::Corner { piece });
        }
        Ends::new(kinds, self.total, &self.joints(), zone)
    }

    /// How far a plain profile drawn oblique to the path at its start leans (PF2693): `1 /
    /// |n . t0|`, `n` its plane's normal and `t0` the start's unit tangent; `1` for a profile
    /// square to the path (within [`G1_TANGENTS`]), for rails, and along a closed path or one
    /// with a corner (which take only a square profile, [`Walk::stations`]). A profile tilted
    /// under a twist or an end scale leans by [`Walk::law_lean`] (PF3565), `reach` the
    /// profile's from its plane's origin.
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
        (loops, zone, reach): (&[&[Segment]], f64, f64),
    ) -> Result<f64, PathSweepCause> {
        let tilt = (plane.z().as_vec() - t0.as_vec()).length();
        let shape = match frame {
            PathFrame::Shaped(shape) => shape,
            PathFrame::Railed { .. } => return Ok(1.0),
        };
        if *shape != Shape::PLAIN {
            let offset = plane.origin().distance(p0);
            return self.law_lean(plane, t0, shape, (reach + offset, offset, zone));
        }
        if tilt <= G1_TANGENTS || self.closed || !self.corners.is_empty() {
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

    /// How far a profile tilted from the path's start leans under a twist or an end scale
    /// (PF3565), decided from the laws before any station; `1` where the laws do not carry
    /// it tilted (square to the start within [`G1_TANGENTS`], facing either way, as
    /// `scx_make::placement_at` reads it; no twist or scale; a plane holding the start's
    /// tangent, off the start or, but for a parallel profile, twisted through corners,
    /// refused `Placement` by [`Walk::stations`]).
    ///
    /// A profile within those cutoffs that leans at all under the laws
    /// ([`scx_make::leans_under_laws`]) is held to the same fold bound and leans by `1` (t2
    /// zzIM: a small height does not bound its height times the scale's rate over its
    /// least).
    ///
    /// The lean itself, and the fold bound it holds, are [`scx_make::law_lean`]'s (PF5849:
    /// one bound for the skin and the exact walls). For a plain profile the factor is `1 /
    /// c`, [`Walk::lean`]'s. A tilted parallel profile, twisted and sized about the start
    /// tangent too (PF5873), is held to the bound with the least `t . t0` over the path
    /// ([`least_along`]) and leans by `1`: its sections turn about no arc's axis.
    ///
    /// # Errors
    ///
    /// [`Refusal::Law`] [`scx_make::LawFault::Crossing`] where `m` at the least scale is not
    /// positive, at the first fraction of the path where `m(k)` is not.
    fn law_lean(
        &self,
        plane: &Frame,
        t0: UnitVec3,
        shape: &Shape,
        (r, offset, zone): (f64, f64, f64),
    ) -> Result<f64, PathSweepCause> {
        let (n, t) = (plane.z().as_vec(), t0.as_vec());
        let parallel = matches!(shape.orientation, scx_make::Orientation::Parallel { .. });
        let tilted = scx_make::tilted_by_laws(n, t, shape, (r, zone));
        // every lean the laws act on is held to the fold bound, within the cutoffs too (t2
        // zzIM); only a tilted one leans by it
        if !(offset <= zone
            && scx_make::leans_under_laws(n, t, shape)
            && (parallel || !tilted || !self.twists_through_corners(shape)))
        {
            return Ok(1.0);
        }
        if parallel {
            let facing = if n.dot(t) < 0.0 { -n } else { n };
            let (along, across) = (least_along(self.segs, t)?, least_along(self.segs, facing)?);
            scx_make::law_lean(n, t, shape, r, self.total, (0.0, along, across))?;
            return Ok(1.0);
        }
        if !tilted && self.kept_upright_along_spans(shape) {
            // held once the spans' curvature is proved ([`Walk::held_upright`])
            return Ok(1.0);
        }
        let spin = self.spin(shape, None)?;
        let lean = scx_make::law_lean(n, t, shape, r, self.total, (spin, 1.0, 1.0))?;
        Ok(if tilted { lean } else { 1.0 })
    }

    /// Whether `shape` keeps a direction upright along a path with a free-form span: its
    /// spin there is bounded only from the spans' proved curvature ([`Walk::held_upright`]).
    fn kept_upright_along_spans(&self, shape: &Shape) -> bool {
        matches!(shape.orientation, scx_make::Orientation::Direction { .. })
            && self.segs.iter().any(|s| matches!(s, PathSeg::Bezier(_)))
    }

    /// The fold bound ([`scx_make::law_lean`]) for a profile kept upright along a path with
    /// a free-form span that leans under the laws within [`scx_make::tilted_by_laws`]'
    /// cutoffs (PF5873 round 3b: such a profile built before the bound took every lean, and
    /// must not be refused for want of a bound): its spin read with each piece's proved
    /// greatest curvature `kappas` (module `bend`) and each span's least sine to the direction ([`span_least_sine`]). A
    /// tilted one stays refused at the start, as before (PF5849, t2 zzHE).
    ///
    /// # Errors
    ///
    /// [`Refusal::Law`] [`scx_make::LawFault::Crossing`] as [`scx_make::law_lean`].
    fn held_upright(
        &self,
        plane: &Frame,
        t0: UnitVec3,
        shape: &Shape,
        (r, offset, zone): (f64, f64, f64),
        kappas: &[f64],
    ) -> Result<(), PathSweepCause> {
        let (n, t) = (plane.z().as_vec(), t0.as_vec());
        if !(offset <= zone
            && self.kept_upright_along_spans(shape)
            && scx_make::leans_under_laws(n, t, shape)
            && !scx_make::tilted_by_laws(n, t, shape, (r, zone)))
        {
            return Ok(());
        }
        let spin = self.spin(shape, Some(kappas))?;
        scx_make::law_lean(n, t, shape, r, self.total, (spin, 1.0, 1.0))?;
        Ok(())
    }

    /// Whether a leaning profile kept upright to a direction, under no twist and no end scale,
    /// is proved to cross its plane one way all along the path (PF6917): [`scx_make::law_lean`]'s
    /// bound with the frame's spin ([`Walk::spin`]) and the spans' proved greatest curvatures
    /// `kappas`. A bound that does not hold says nothing.
    fn upright_clear(
        &self,
        plane: &Frame,
        (p0, t0): (Point3, UnitVec3),
        shape: &Shape,
        reach: f64,
        kappas: &[f64],
    ) -> Result<bool, PathSweepCause> {
        if kappas.len() != self.segs.len() || !self.corners.is_empty() {
            return Ok(false);
        }
        let r = reach + plane.origin().distance(p0);
        let spin = self.spin(shape, Some(kappas))?;
        let (n, t) = (plane.z().as_vec(), t0.as_vec());
        let kappa = kappas.iter().copied().fold(0.0, f64::max);
        Ok(
            scx_make::law_lean(n, t, shape, r, self.total, (spin, 1.0, 1.0))
                .is_ok_and(|lean| kappa * r * lean * (1.0 + gamma(64)) < 1.0),
        )
    }

    /// How near the path lies to the line through its start along its tangent there, where it is
    /// one straight line but for its points' rounding; `None` where it is not, or is not read (a
    /// rational span).
    ///
    /// Its points lie within `s` of the line and each leg between control points runs on by `l` to
    /// `m`. A span of degree `n` then moves by at most `2 n s` across the line and at least `n l`
    /// along it, and its second derivative is at most `4 n (n - 1) s` across and `n (n - 1) m`
    /// along: it leans by at most `2 s / l`, and bends by `s (4 + 2 m / l) / l^2`.
    fn near_line(&self) -> Option<scx_make::NearLine> {
        let first = self.segs.first()?;
        let (from, t) = (first.start(), first.tangents()?.0.normalized()?);
        let (mut off, mut least, mut most) = (0.0_f64, f64::INFINITY, 0.0_f64);
        let mut on = |a: Point3, b: Point3| {
            let leg = (b - a).dot(*t);
            let size = a.to_vec().length() + b.to_vec().length() + from.to_vec().length();
            let side = |p: Point3| (p - from).cross(*t).length();
            let here = side(a).max(side(b));
            (off, least, most) = (
                off.max(here + gamma(16) * size),
                least.min(leg - gamma(16) * size),
                most.max(leg + gamma(16) * size),
            );
            here <= gamma(64) * size
        };
        let straight = self.segs.iter().all(|s| match s {
            PathSeg::Line { a, b } => on(*a, *b),
            PathSeg::Bezier(b) => b.ctrl().windows(2).all(|w| match *w {
                [[ax, ay, az, aw], [bx, by, bz, bw]] => {
                    aw.to_bits() == bw.to_bits()
                        && on(
                            Point3::new(ax / aw, ay / aw, az / aw),
                            Point3::new(bx / bw, by / bw, bz / bw),
                        )
                }
                _ => false,
            }),
            PathSeg::Arc { .. } | PathSeg::Helix { .. } => false,
        });
        let last = self.segs.last()?.end();
        (straight && least > 0.0).then(|| scx_make::NearLine {
            end: (last - from).dot(*t),
            off,
            lean: 2.0 * off / least,
            bend: off * (4.0 + 2.0 * most / least) / (least * least),
        })
    }

    /// How fast `shape`'s frame spins about the tangent past the rotation-minimising one
    /// ([`scx_make::frame_spin`], charged in [`scx_make::law_lean`]): none but for a
    /// direction `a` kept upright, bounded by the largest `|a . T|` (a line's own, an arc's
    /// the part of `a` in its plane, which its tangent may reach, a helix's its rising
    /// tangent's reach) and the largest curvature (an arc's `1 / rho`, a helix's `r / (r^2 +
    /// c^2)`). A free-form span's is bounded only given each piece's proved greatest
    /// curvature `kappas` (module `bend`) over its least sine to `a` ([`span_least_sine`]);
    /// without them a profile kept upright along one is refused `LawFault::Crossing` at the
    /// start (PF5849, t2 zzHE).
    fn spin(&self, shape: &Shape, kappas: Option<&[f64]>) -> Result<f64, PathSweepCause> {
        let scx_make::Orientation::Direction { along, .. } = shape.orientation else {
            return Ok(0.0);
        };
        let a = along.as_vec();
        let (mut most, mut kappa, mut spans) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (i, seg) in self.segs.iter().enumerate() {
            match *seg {
                PathSeg::Line { a: from, b: to } => {
                    let t = (to - from).normalized().ok_or(PathSweepCause::Station)?;
                    most = most.max(a.dot(*t).abs());
                }
                // an arc's or a helix's tangent (rho u + c k) / hypot(rho, c), u any unit
                // square to k (an arc's c none): its largest `|a . T|` and its curvature rho /
                // (rho^2 + c^2), each over the radius's and the axis's reach (`Turn`, t2 zzJQ)
                PathSeg::Arc {
                    a: start,
                    centre,
                    axis,
                    ..
                }
                | PathSeg::Helix {
                    a: start,
                    centre,
                    axis,
                    ..
                } => {
                    let rise = match *seg {
                        PathSeg::Helix { rise, .. } => rise,
                        _ => 0.0,
                    };
                    let turn =
                        Turn::of(start, centre, axis, rise).ok_or(PathSweepCause::Station)?;
                    let k = turn.k;
                    // `a`'s part square to `k`, its rounding and `k`'s within `gamma(16)`
                    let across = (a - k * k.dot(a)).length() * (1.0 + gamma(4)) + gamma(16);
                    let (_, rho_hi) = turn.rho_range();
                    let under = turn.h - turn.h_reach();
                    let reach = if rise == 0.0 {
                        across
                    } else if under > 0.0 {
                        (rho_hi * across + (rise * k.dot(a)).abs() + turn.rise_reach()) / under
                            * (1.0 + gamma(8))
                    } else {
                        1.0
                    };
                    most = most.max(reach.min(1.0));
                    kappa = kappa.max(turn.most_curvature());
                }
                PathSeg::Bezier(ref b) => {
                    let Some(&k) = kappas.and_then(|k| k.get(i)) else {
                        return Err(MakeError::Refused(Refusal::Law(
                            scx_make::LawFault::Crossing {
                                stop: Stop::At(0.0),
                            },
                        ))
                        .into());
                    };
                    // the span's own spin, `|a . T| kappa / beta <= kappa / beta`, `beta`
                    // the sine read directly (t2 zzIX): none where its curvature is none
                    let sine = span_least_sine(b.ctrl(), a);
                    let spin = if k == 0.0 {
                        0.0
                    } else if sine > 0.0 {
                        k / sine * (1.0 + gamma(2))
                    } else {
                        f64::INFINITY
                    };
                    spans = spans.max(spin);
                }
            }
        }
        Ok(scx_make::frame_spin(most, kappa).max(spans))
    }

    /// A tilted profile twisted through a corner stays refused `Placement` (PF3672, PF3708):
    /// the mitred corner section misses the arriving run's walls.
    fn twists_through_corners(&self, shape: &Shape) -> bool {
        shape.twist != 0.0 && !self.corners.is_empty()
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
    /// the zone. With the profile's `outline` the sections are read where they lie too (PF14078),
    /// carried by the stations' frames. `spend` is asked for the work before it is done. Inside
    /// it is the verdict: `Refusal::MeetsItself` for two parts of the path not proved apart.
    ///
    /// # Errors
    ///
    /// [`PathSweepCause::Station`] where a station does not lie on the path; what `spend` gives.
    fn clear_of_itself(
        &self,
        runs: &[Vec<Placed>],
        plane: &Frame,
        (p0, t0): (Point3, UnitVec3),
        (reach, curvature, spread, outline): (
            f64,
            &[f64],
            Option<scx_make::Spread>,
            Option<&scx_make::Outline>,
        ),
        zone: f64,
        spend: &mut impl FnMut(usize) -> Result<(), PathSweepCause>,
    ) -> Result<Result<(), Refusal>, PathSweepCause> {
        let n0 = plane.z().as_vec();
        let offset = plane.origin().distance(p0);
        let sections = scx_make::Sections {
            reach: reach + offset,
            // no tighter in-plane reading here: the reach itself
            width: reach + offset,
            off: n0.dot(p0 - plane.origin()),
            lean: n0.dot(t0.as_vec()).abs(),
            // on a path in one plane, the offsets across it (PF4865, [`across_one_plane`])
            spread,
        };
        let normal = |p: &Placed| {
            p.x.cross(p.y)
                .normalized()
                .map(UnitVec3::as_vec)
                .ok_or(PathSweepCause::Station)
        };
        // the turn carrying the profile's plane to the section's
        let back =
            scx_make::Rotation([plane.x(), plane.y(), plane.z()].map(UnitVec3::as_vec)).inverse();
        let frame = |p: &Placed, n: Vec3| scx_make::Rotation([p.x, p.y, n]).after(&back);
        spend(runs.iter().map(Vec::len).sum())?;
        let mut stretches = scx_make::Stretches::new();
        for run in runs {
            for pair in run.windows(2) {
                let [from, to] = pair else { continue };
                if to.u <= from.u {
                    continue;
                }
                let (n_from, n_to) = (normal(from)?, normal(to)?);
                let (f_from, f_to) = (frame(from, n_from), frame(to, n_to));
                let (i, x0, x1) = self.span_of(from.u, to.u)?;
                let seg = self.segs.get(i).ok_or(PathSweepCause::Station)?;
                let kappa = curvature.get(i).copied().ok_or(PathSweepCause::Station)?;
                let at = [from.u, to.u];
                match *seg {
                    PathSeg::Line { a, b } => {
                        let slack = f_from.angle_to(&f_to);
                        let line = (a.lerp(b, x0), a.lerp(b, x1));
                        stretches.line_framed(line, n_from, slack, at, (i, Some(f_from)));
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
                        let turned = scx_make::Rotation::about(k, part).after(&f_from);
                        let slack = turned.angle_to(&f_to);
                        let arc = (centre, k, start, part);
                        stretches.arc_framed(arc, n_from, slack, at, (i, Some(f_from)));
                    }
                    PathSeg::Helix { .. } => {
                        return Err(PathSweepCause::HelixOblique { piece: i });
                    }
                    PathSeg::Bezier(b) => {
                        let table = self
                            .tables
                            .get(i)
                            .and_then(Option::as_ref)
                            .ok_or(PathCause::Interval)?;
                        let t0 = b.param_along_in(table, x0).ok_or(PathCause::Interval)?;
                        let t1 = b.param_along_in(table, x1).ok_or(PathCause::Interval)?;
                        let piece = b.between(t0, t1).ok_or(PathCause::Interval)?;
                        let frames = Some((f_from, f_to));
                        stretches
                            .span_framed(piece.ctrl(), (n_from, n_to), frames, kappa, at)
                            .ok_or(PathCause::Interval)?;
                    }
                }
            }
        }
        stretches.clear_of_itself_on(&sections, zone, outline, spend)
    }

    /// The fraction of the path's length at the parameter `x`, 0 to 1, of its segment `piece`.
    fn fraction(&self, piece: usize, x: f64) -> f64 {
        let before = self.lengths.iter().take(piece).fold(0.0, |a, l| a + l);
        let within = match self.segs.get(piece) {
            Some(PathSeg::Bezier(b)) => b.length_to(x).unwrap_or(0.0),
            _ => x * self.lengths.get(piece).copied().unwrap_or(0.0),
        };
        (before + within) / self.total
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

    /// For each section of `run`, the later ones the walls may meet it at because of a bend in
    /// `folds` (PF3287): none where no fold is marked. Two sections that reach `r` from the path
    /// meet only at stations within `2 r` of each other, and the bend between them is why only
    /// where the path runs there without leaving that ball: so the sections from the marked
    /// piece's start on, up to the first station farther than `2 r`. A path that goes round and
    /// comes back beside its start is no fold, marked elsewhere or not. Each section charges
    /// one unit for each marked piece and each later section it looks at.
    // perf: for each marked piece, each section up to the piece's end against the later ones
    // within `2 r` of it (PF3287).
    fn folding(
        &self,
        run: &[Placed],
        folds: &[Fold],
        budget: &mut Budget,
        stop: &scx_num::budget::Stop,
    ) -> Result<Vec<Range<usize>>, PathSweepCause> {
        if folds.is_empty() {
            return Ok(Vec::new());
        }
        let spent = |e| MakeError::Loft(LoftError::Exhausted(e));
        // each marked piece's stretch of the path, by arc length, and its profile's reach
        let mut starts = Vec::with_capacity(self.lengths.len());
        let mut run_on = 0.0;
        for l in &self.lengths {
            starts.push(run_on);
            run_on += l;
        }
        let marked: Vec<([f64; 2], f64)> = folds
            .iter()
            .map(|f| {
                let from = starts.get(f.piece).copied().unwrap_or(run_on);
                let on = self.lengths.get(f.piece).copied().unwrap_or(0.0);
                ([from / self.total, (from + on) / self.total], f.reach)
            })
            .collect();
        let mut out = Vec::with_capacity(run.len());
        for (i, s) in run.iter().enumerate() {
            stop.check().map_err(MakeError::from)?;
            let after = run.get(i + 1..).unwrap_or_default();
            let mut at: Option<Range<usize>> = None;
            for ([from, to], reach) in &marked {
                budget.charge(1).map_err(spent)?;
                if s.u >= *to {
                    continue;
                }
                let mut near = 0;
                for o in after {
                    budget.charge(1).map_err(spent)?;
                    if o.origin.distance(s.origin) > 2.0 * reach {
                        break;
                    }
                    near += 1;
                }
                // the stations run on along the path
                let before = after.partition_point(|o| o.u <= *from);
                if before < near {
                    let r = i + 1 + before..i + 1 + near;
                    at = Some(match at {
                        Some(a) => a.start.min(r.start)..a.end.max(r.end),
                        None => r,
                    });
                }
            }
            out.push(at.unwrap_or(0..0));
        }
        Ok(out)
    }

    /// The point and unit tangent a fraction `f` of the way along by arc length.
    fn at(&self, f: f64) -> Result<(Point3, Vec3), PathSweepCause> {
        let mut left = f.clamp(0.0, 1.0) * self.total;
        let last = self.segs.len().saturating_sub(1);
        for (i, (seg, &l)) in self.segs.iter().zip(&self.lengths).enumerate() {
            if left <= l || i == last {
                let x = if l > 0.0 { (left / l).min(1.0) } else { 0.0 };
                let table = self.tables.get(i).and_then(Option::as_ref);
                return seg
                    .along_in(table, x)
                    .ok_or_else(|| PathCause::Interval.into());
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

    /// The fractions each piece of the path takes, `numbers` the piece each segment is of.
    fn taken(&self, numbers: &[usize]) -> Vec<Vec<[f64; 2]>> {
        let ends = self.joints().into_iter().chain([1.0]);
        let mut taken: Vec<Vec<[f64; 2]>> = Vec::with_capacity(numbers.len());
        let mut from = 0.0;
        for (&number, to) in numbers.iter().zip(ends) {
            match taken.get_mut(number).and_then(|p| p.last_mut()) {
                Some(piece) => piece[1] = to,
                None => taken.push(vec![[from, to]]),
            }
            from = to;
        }
        taken
    }

    /// The path's helices, each with the fractions where it starts and ends (the joints'),
    /// its radius and its turn.
    fn helices(&self) -> Vec<scx_make::HelixSpan> {
        let ends: Vec<f64> = core::iter::once(0.0)
            .chain(self.joints())
            .chain(core::iter::once(1.0))
            .collect();
        self.segs
            .iter()
            .zip(ends.windows(2))
            .enumerate()
            .filter_map(|(piece, (s, w))| {
                let PathSeg::Helix {
                    a,
                    centre,
                    axis,
                    angle,
                    ..
                } = *s
                else {
                    return None;
                };
                axis.normalized()?;
                Some(scx_make::HelixSpan {
                    piece,
                    at: [*w.first()?, *w.get(1)?],
                    radius: radial_from_axis(centre, axis, a).length(),
                    angle,
                })
            })
            .collect()
    }

    /// The tangent's turn (radians): arcs in closed form, spans by sampled tangents.
    fn turn(&self) -> f64 {
        self.segs
            .iter()
            .map(|s| match *s {
                PathSeg::Line { .. } => 0.0,
                PathSeg::Arc { angle, .. } => angle.abs(),
                // the tangent runs round a cone, turning r / sqrt(r^2 + c^2) per radian of
                // the helix's own turn (radius r, rise c per radian)
                PathSeg::Helix {
                    a,
                    centre,
                    axis,
                    angle,
                    rise,
                } => axis.normalized().map_or_else(
                    || angle.abs(),
                    |_| {
                        let r = radial_from_axis(centre, axis, a).length();
                        let speed = fmath::hypot(r, rise);
                        if speed > 0.0 {
                            angle.abs() * r / speed
                        } else {
                            0.0
                        }
                    },
                ),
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

    /// The path's unit tangent and curvature vector just before and just on from the fraction
    /// `u`: a joint's are its two segments' own, elsewhere they are one.
    fn sides_at(&self, u: f64, joints: &[f64]) -> Result<[(Vec3, Bend); 2], PathSweepCause> {
        let sides = || -> Option<[(Vec3, Bend); 2]> {
            if let Some(j) = joints.iter().position(|&x| x == u) {
                return self.sides_of_joint(j);
            }
            let (i, x, _) = self.span_of(u, u).ok()?;
            let table = self.tables.get(i).and_then(Option::as_ref);
            let seg = self.segs.get(i)?;
            let one = (seg.along_in(table, x)?.1, seg.bend_in(table, x)?);
            Some([one, one])
        };
        sides().ok_or_else(|| PathCause::Interval.into())
    }

    /// How each section of `run`, a plain profile `across` the plane of a smooth path, moves on
    /// there: along the path's tangent, turning about the plane's normal at its curvature, on both
    /// sides of a joint. A joint where the profile's own rates jump by less than a thousandth
    /// ([`RATE_STEP`]) of the least of them is taken as one, their mean.
    ///
    /// The sections go along the path, and so do the segments they lie on ([`Along`]): a unit for
    /// each section and for each segment gone past.
    fn motions(
        &self,
        run: &[Placed],
        across: &Across,
        budget: &mut Budget,
        stop: &scx_num::budget::Stop,
    ) -> Result<Vec<Motion>, PathSweepCause> {
        let far = across.sides[0].max(across.sides[1]);
        let (mut joint, mut span) = (Along::default(), Along::default());
        run.iter()
            .map(|p| {
                paid(1, budget, stop)?;
                // [`Self::span_of`]'s segment, and [`Self::sides_at`]'s joint: its rules at a
                // boundary, each kept by its own sum
                let at = p.u * self.total;
                span.on(&self.lengths, |end| at <= end, budget, stop)?;
                joint.on(&self.lengths, |end| p.u <= end / self.total, budget, stop)?;
                let (about, one) = self.in_segment(&span, at)?;
                let sides = if joint.ends_at(&self.lengths, |end| end / self.total == p.u) {
                    self.sides_of_joint(joint.piece)
                        .ok_or(PathCause::Interval)?
                } else {
                    [one, one]
                };
                let turn = sides.map(|(t, bend)| t.cross(bend.k));
                let least = turn
                    .iter()
                    .map(|w| 1.0 - w.length() * far)
                    .fold(f64::INFINITY, f64::min);
                let step = (turn[1] - turn[0]).length() * far;
                let turn = if step <= RATE_STEP * least {
                    [(turn[0] + turn[1]) * 0.5; 2]
                } else {
                    turn
                };
                // one tangent for both: the path is smooth there
                let way = p.along * self.total;
                Ok(Motion {
                    at: p.u,
                    about,
                    sides: turn.map(|w| (way, w * self.total)),
                })
            })
            .collect()
    }

    /// The path's point `at` of its length along, in the segment `on` that holds it, and its
    /// tangent and bend there.
    fn in_segment(&self, on: &Along, at: f64) -> Result<(Point3, (Vec3, Bend)), PathSweepCause> {
        let read = || {
            let (seg, &l) = (self.segs.get(on.piece)?, self.lengths.get(on.piece)?);
            let x = if l > 0.0 {
                ((at - on.before) / l).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let table = self.tables.get(on.piece).and_then(Option::as_ref);
            let (point, tangent) = seg.along_in(table, x)?;
            Some((point, (tangent, seg.bend_in(table, x)?)))
        };
        read().ok_or_else(|| PathCause::Interval.into())
    }

    /// The path's tangent and bend into and out of joint `j`, each segment's own.
    fn sides_of_joint(&self, j: usize) -> Option<[(Vec3, Bend); 2]> {
        let unit = |t: Vec3| t.normalized().map(UnitVec3::as_vec);
        let (a, b) = (self.segs.get(j)?, self.segs.get(j + 1)?);
        let before = (unit(a.tangents()?.1)?, a.bends()?[1]);
        let after = (unit(b.tangents()?.0)?, b.bends()?[0]);
        Some([before, after])
    }

    /// The fractions among `joints` (the path's own, the start of a path that closes smoothly
    /// as 0, and the rails' corners) where the walls crease (PF2847, [`creases`]), and the
    /// stations that hold one skin across the others (PF6371).
    ///
    /// The section is one on both sides of a joint; what turns the wall is the jump of the
    /// rate it is carried at ([`Laid::rates`]: the path's curvature, a frame kept upright, a
    /// rail's own direction, a ramp onto a mitre beginning or ending there), read whole for
    /// any law by [`wall_turn`] (module `crease`; PF6801).
    ///
    /// - A turn that may reach the angle under which two faces run on smoothly
    ///   ([`PARALLEL_ANGLE_RAD`]) is an edge of the body: the skin is cut there. The skins on
    ///   its two sides take one section, already placed: nothing the laws or the frame carry
    ///   starts again.
    /// - Under it the walls have no edge there, and one cubic skin across the joint rounds the
    ///   step off: by how much is computed for the stations there are, and stations are added
    ///   either side until it is within the zone (module `kink`, sampled, part of what
    ///   [`Owed::PathSkin`] owes). Where none can hold it the skin is cut there too. A drawn
    ///   helix's fit spline steps so at every fit point
    ///   (0.06 degrees, its frame 1.8 degrees off the profile), where the jump alone cut its
    ///   walls into a face a span.
    fn creased(
        &self,
        laid: &Laid,
        joints: &[f64],
        outline: Option<&Outline>,
        meter: &mut Meter<'_>,
    ) -> Result<Creased, PathSweepCause> {
        let smooth = fmath::tan(PARALLEL_ANGLE_RAD);
        let (mut cut, mut across, mut untold) = (Vec::new(), Vec::new(), 0);
        let read = |u: f64| laid.rates.iter().find(|r| r.u == u);
        for &u in joints {
            meter.spend(1)?;
            let here = read(u).ok_or(PathSweepCause::Station)?;
            let before = if u == 0.0 {
                read(1.0).and_then(|end| end.carried_onto(&here.section))
            } else {
                here.sides[0]
            };
            let mut rates = before.zip(here.sides[1]);
            let mut axes = (here.section.x, here.section.y);
            // within a shrinking end the section grows as it moves on
            if let Some([size, grows]) = self.ends.as_ref().and_then(|e| e.rate(u)) {
                rates = rates.map(|(before, after)| {
                    let by = |r: Rate| r.sized((size, grows), axes);
                    (by(before), by(after))
                });
                axes = (axes.0 * size, axes.1 * size);
            }
            // no jump: nothing creases, also where a section turns back (PF6369), whose walls run
            // along the outline somewhere and tell no turn there
            if rates.is_some_and(|(before, after)| before.runs_on(&after)) {
                continue;
            }
            let turn = rates
                .zip(outline)
                .map_or(JointTurn::Untold, |((before, after), outline)| {
                    wall_turn(outline, axes, [&before, &after], smooth)
                });
            // also where the turn is not told: a cut there is no proof of a crease
            let JointTurn::Under(turn) = turn else {
                untold += usize::from(turn == JointTurn::Untold);
                cut.push(u);
                continue;
            };
            across.push(Kink {
                u,
                at: u * self.total,
                step: turn.step,
            });
        }
        Ok(Creased {
            cut,
            across,
            untold,
        })
    }

    /// The sections of `run` its skin is cut at ([`creases`]), with shrinking ends each stretch read on
    /// its own: where an end begins the skin is cut whatever is beside it.
    fn creases(&self, run: &[Placed], cut: &[f64], round: bool) -> Vec<usize> {
        if self.ends.is_none() {
            return creases(run, cut, round);
        }
        let mut out = Vec::new();
        let mut start = 0;
        let begun = self.begun().chain(core::iter::once(1.0));
        for end in begun {
            let stop = run.iter().position(|p| p.u == end);
            let stop = stop.unwrap_or_else(|| run.len().saturating_sub(1));
            let part = run.get(start..=stop).unwrap_or_default();
            // a cut at the stretch's own ends is made already
            let inner: Vec<f64> = (cut.iter().copied())
                .filter(|&u| {
                    let at_end = |p: Option<&Placed>| p.is_some_and(|p| p.u == u);
                    !(at_end(part.first()) || at_end(part.last()))
                })
                .collect();
            out.extend(creases(part, &inner, round).into_iter().map(|k| k + start));
            start = stop;
        }
        out
    }

    /// Where the shrinking ends begin, each a break of the skin; none where the sweep has none.
    fn begun(&self) -> impl Iterator<Item = f64> {
        let cuts = self.ends.as_ref().map(|e| e.cuts);
        cuts.into_iter().flatten().filter(|&u| u > 0.0 && u < 1.0)
    }

    /// The stations `at` and the breaks of the skin (`cut`, the pin's `run_cuts` and the corners)
    /// by the path's length, for [`crate::kink`].
    fn pieces(&self, at: &[f64], cut: &[f64], run_cuts: &[f64]) -> (Vec<f64>, Vec<f64>, bool) {
        let joints = self.joints();
        let round = self.closed && !self.closes_on_corner() && !cut.contains(&0.0);
        let cuts = cut
            .iter()
            .chain(run_cuts)
            .copied()
            .chain(self.corners.iter().filter_map(|&j| joints.get(j).copied()))
            .chain(self.begun())
            .map(|u| u * self.total)
            .collect();
        (at.iter().map(|u| u * self.total).collect(), cuts, round)
    }

    /// Adds to the stations `at` those the skin needs: beside the joints `across` it runs across
    /// ([`crate::kink::held`]), and in each piece between its cuts enough for its degree. A joint
    /// no stations hold is added to `cut`. How many were.
    fn held(
        &self,
        at: &mut Vec<f64>,
        cut: &mut Vec<f64>,
        (run_cuts, across): (&[f64], &[Kink]),
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<usize, PathSweepCause> {
        let joints = self.joints();
        let mut across = across.to_vec();
        let mut lost = 0;
        // each pass but the last cuts at one joint or more
        loop {
            // each piece between the cuts needs sections enough for the skin's degree across
            // them on its own, `ROUND_DEGREE + 1`, but one no longer than the zone; round a smooth
            // close with no cut there the last runs on into the first
            let round = self.closed && !self.closes_on_corner() && !cut.contains(&0.0);
            let mut ends: Vec<f64> = core::iter::once(0.0)
                .chain(cut.iter().copied().filter(|&u| u > 0.0))
                .chain(self.corners.iter().filter_map(|&j| joints.get(j).copied()))
                .chain(self.begun())
                .chain(core::iter::once(1.0))
                .collect();
            ends.sort_by(f64::total_cmp);
            ends.dedup();
            let mut placed = at.clone();
            if !cut.is_empty() {
                for w in ends.windows(2) {
                    let [a, b] = *w else { continue };
                    if round && (a == 0.0 || b == 1.0) {
                        continue;
                    }
                    // between two corners, or a corner and an end of the path, nothing is cut
                    if !cut.contains(&a) && !cut.contains(&b) {
                        continue;
                    }
                    let inside = placed.iter().filter(|&&u| u > a && u < b).count();
                    if inside + 1 < ROUND_DEGREE {
                        // a joint or a rail's corner the skin runs across there stays
                        let held = |u: f64| joints.contains(&u) || across.iter().any(|k| k.u == u);
                        placed.retain(|&u| !(u > a && u < b) || held(u));
                        // a zone apart, but in a piece too short for that, longer than the zone
                        // itself: there an even share of it, or one of its two creases was lost
                        // (PF6801, t2 1227J)
                        let long = (b - a) * self.total;
                        let apart = if long > zone {
                            zone.min(0.5 * long / ROUND_DEGREE as f64)
                        } else {
                            zone
                        };
                        // `placed` has the path's joints too
                        let clear = |u: f64, placed: &[f64]| {
                            placed.iter().all(|&p| (u - p).abs() * self.total > apart)
                        };
                        for k in 1..ROUND_DEGREE {
                            let u = a + (b - a) * (k as f64 / ROUND_DEGREE as f64);
                            if clear(u, &placed) {
                                placed.push(u);
                            }
                        }
                    }
                }
            }
            placed.sort_by(f64::total_cmp);
            placed.dedup();
            let (lengths, cuts, round) = self.pieces(&placed, cut, run_cuts);
            let line = kink::Line {
                at: &lengths,
                cuts: &cuts,
                round: round.then_some(self.total),
            };
            // what the graded stations may not stand for: joints, cuts and the few a short piece has
            let fixed: Vec<f64> = joints
                .iter()
                .chain(across.iter().map(|k| &k.u))
                .chain(&ends)
                .chain(run_cuts)
                .chain(placed.iter().filter(|u| !at.contains(u)))
                .map(|u| u * self.total)
                .collect();
            match kink::held(line, &fixed, &across, KINK_SHARE * zone, zone, meter)? {
                Held::By(change) => {
                    let mut i = 0;
                    placed.retain(|_| {
                        i += 1;
                        !change.dropped.contains(&(i - 1))
                    });
                    placed.extend(change.added.iter().map(|d| d / self.total));
                    placed.sort_by(f64::total_cmp);
                    placed.dedup();
                    *at = placed;
                    return Ok(lost);
                }
                Held::Not(which) => {
                    if which.is_empty() {
                        return Err(PathSweepCause::Station);
                    }
                    lost += which.len();
                    cut.extend(fractions_of(&across, &which));
                    cut.sort_by(f64::total_cmp);
                    let mut i = 0;
                    across.retain(|_| {
                        i += 1;
                        !which.contains(&(i - 1))
                    });
                }
            }
        }
    }

    /// The joints of `across` beside which the skin through the stations `at` runs further than
    /// the zone from the walls.
    fn unheld(
        &self,
        at: &[f64],
        cut: &[f64],
        (run_cuts, across): (&[f64], &[Kink]),
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<Vec<f64>, PathSweepCause> {
        let (lengths, cuts, round) = self.pieces(at, cut, run_cuts);
        let line = kink::Line {
            at: &lengths,
            cuts: &cuts,
            round: round.then_some(self.total),
        };
        let missed = kink::missed(line, across, meter)?.ok_or(PathSweepCause::Station)?;
        let which: Vec<usize> = (0..across.len())
            .filter(|&i| missed.get(i).is_none_or(|&m| m.is_nan() || m > zone))
            .collect();
        Ok(fractions_of(across, &which))
    }

    /// Where the path between the fractions `a < b` has `q` in the plane square to it, `q`
    /// ahead of the plane at `a` and behind it at `b` (a guide rail's corner between two
    /// stations), to a rounding of the fraction.
    fn abreast(&self, q: Point3, (mut a, mut b): (f64, f64)) -> Result<f64, PathSweepCause> {
        let ahead = |u: f64| -> Result<f64, PathSweepCause> {
            let (x, t) = self.at(u)?;
            Ok((q - x).dot(t))
        };
        let (mut fa, mut fb) = (ahead(a)?, ahead(b)?);
        if fa <= 0.0 {
            return Ok(a);
        }
        if fb >= 0.0 {
            return Ok(b);
        }
        // the chord's zero, each third step the middle, until a step moves by a rounding
        let mut last = f64::INFINITY;
        let mut step = 0_usize;
        loop {
            step += 1;
            let mid = 0.5 * (a + b);
            if mid <= a || mid >= b {
                return Ok(mid);
            }
            let chord = a + (b - a) * (fa / (fa - fb));
            let u = if step.is_multiple_of(3) || chord.is_nan() {
                mid
            } else if chord <= a || chord >= b {
                // the zero is within a rounding of that end
                return Ok(chord.clamp(a, b));
            } else {
                chord
            };
            let f = ahead(u)?;
            if f == 0.0 || (u - last).abs() <= 2.0 * f64::EPSILON {
                return Ok(u);
            }
            last = u;
            if f > 0.0 {
                (a, fa) = (u, f);
            } else {
                (b, fb) = (u, f);
            }
        }
    }

    /// Whether the pin's station rule places the stations (PF3626): a path with a free-form
    /// span, by shape laws with no twist and no end scale; the other laws the pin places by
    /// other rules. The one test of [`Walk::stations`]'s `pin_rule` and of the decision's mark.
    fn pins_stations(&self, laws: &Laws<'_>) -> bool {
        let free_form = self.segs.iter().any(|s| matches!(s, PathSeg::Bezier(_)));
        // the pin has no helix span (its helix arrives as Bezier spans, whose halving is no
        // rule for the exact helix): a path holding one takes the turn rule (PF5848)
        let helix = self.segs.iter().any(|s| matches!(s, PathSeg::Helix { .. }));
        free_form
            && !helix
            && matches!(laws, Laws::Shaped(shape) if shape.twist == 0.0 && shape.end_scale == 1.0)
    }

    /// The sections at the stations, in runs between the corners (module docs): each run's
    /// last section the mitre its next run starts on, the square stations near a mitre slid
    /// towards it ([`Walk::ramp`]). `reach` is the profile's, unscaled.
    ///
    /// Where the stations go is a fork (PF3626, the skin [`Owed::PathSkin`] in every mode):
    /// with `pin_rule` (under `Proofs::samples`: the pin's sampled decision, Sample only) a
    /// path with a free-form span by shape laws with no twist and no end scale takes the pin's
    /// stations ([`crate::pin_stations`]: a station at every joint, each span halved to the
    /// pin's chord tolerance), which reports whether the pin's coarsening loop ran (the last
    /// element, [`Owed::PinRetry`]); otherwise (Prove and Defer, and the laws the pin places by
    /// other rules) one station per degree of the tangent's turn and the twist, evenly in arc
    /// length, every joint added.
    fn stations(
        &self,
        plane: &Frame,
        laws: &Laws<'_>,
        (zone, pin_rule): (f64, bool),
        reach: f64,
        loops: &[&[Segment]],
        (folds, open): (Option<Leaning<'_>>, bool),
        meter: &mut Meter<'_>,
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
        // A profile not square to the path by guide rails, kept upright to a direction, or
        // turned or sized by a twist or an end scale (PF3091: SolidCraft's square and circle
        // drawn flat at a dense polyline's start, half a step off its first line; PF3565) is
        // carried from where it lies, as the pin's `controlled_stations` and
        // `railed_stations` place it: every station's map, taken from the start's frame to
        // its own, moves the profile as drawn, the twist turning and the scale sizing it about
        // the start's tangent (`scx_make::placement_at`). Its plane must cross the path (the
        // pin's `crossing_check`, refused as a plain one's is, `|n . t0|` past its rounding).
        // A twist and an end scale together through corners stay refused tilted: the skin
        // there fails Full for a square profile too (PF3672), and a tilted one is not built
        // with the same findings.
        let lawful_tilt = tilt > G1_TANGENTS
            && plane.z().dot(*t0).abs() > gamma(8)
            && match laws {
                Laws::Railed { .. } => true,
                Laws::Shaped(shape) if self.twists_through_corners(shape) => false,
                Laws::Shaped(shape) => match shape.orientation {
                    scx_make::Orientation::Direction { .. } => true,
                    scx_make::Orientation::Perpendicular => {
                        shape.twist != 0.0 || shape.end_scale != 1.0
                    }
                    _ => false,
                },
            };
        if !(offset <= zone && (!square || oblique || lawful_tilt || tilt <= G1_TANGENTS)) {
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
        let mut retried = None;
        let mut run_cuts = Vec::new();
        let mut cut_at_start = false;
        let mut at: Vec<f64> = if pin_rule && self.pins_stations(laws) {
            // Sample arm (PF3626): the pin's stations; Prove keeps the turn rule below
            let pin = crate::pin_stations::pin_stations(self.segs, &self.lengths, self.total, zone)
                .ok_or(PathCause::Interval)?;
            // perf: fewer stations than the turn rule's on a dense path; the halving is one
            // pass per span, again for each tenfold coarsening (RD90)
            // The pin's own retry (RD90, `srf_adv::p6::sweep_scale`): a run's polyline past
            // MAXPTS made again at ten times the tolerance, recorded owing PinRetry.
            retried = pin.coarsened.then_some(Owed::PinRetry);
            run_cuts = pin.cuts;
            cut_at_start = pin.turns_at_start;
            // a vertex within `zone` of a joint or of the station before stands for it, as
            // the turn rule's do (the pin drops only those within a hundredth of its tolerance)
            let mut kept: Vec<f64> = Vec::with_capacity(pin.at.len());
            for u in pin.at {
                let crowded = kept.last().is_some_and(|&v| (u - v) * self.total <= zone);
                if !near_joint(u) && !crowded {
                    kept.push(u);
                } else if u == 1.0 && crowded && kept.len() > 1 {
                    // the path's end replaces the vertex just before it
                    kept.pop();
                    kept.push(u);
                }
            }
            kept
        } else {
            (0..=n)
                .map(|j| j as f64 / n as f64)
                .filter(|&u| !near_joint(u))
                .collect()
        };
        at.extend(joints.iter().copied());
        at.sort_by(f64::total_cmp);
        at.dedup();
        // each helix covered by its own turns (PF5848, `scx_make::cover_helices`, as
        // `scx_make`'s skin covers its own): neither rule above reads a coil whose tangent
        // barely turns, nor its place in a long path
        at = scx_make::cover_helices(at, &self.helices(), zone)
            .map_err(|r| PathSweepCause::Make(MakeError::Refused(r)))?;
        at.dedup();
        if let Some(ends) = &self.ends {
            ends.place(&mut at, &joints, n, zone, meter)?;
        }
        // The walls crease where the rate the section is carried at jumps (PF2847, PF6801,
        // [`Walk::creased`]): at the path's joints, where a path closes smoothly, and at the
        // rails' own corners. A profile kept parallel moves on along the path's tangent,
        // which does not jump, and so does each point of a plain one square to an open path.
        let plain = matches!(laws, Laws::Shaped(shape) if **shape == Shape::PLAIN);
        let mut read: Vec<f64> = Vec::new();
        if square && (oblique || !plain || self.closed) {
            if self.closed && !self.closes_on_corner() {
                read.push(0.0);
            }
            read.extend(
                joints
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| !self.corners.contains(j))
                    .map(|(_, &u)| u),
            );
        } else if let Some(ends) = &self.ends {
            // a section that shrinks moves off the path's tangent
            read.extend(
                joints
                    .iter()
                    .filter(|&&u| u < 1.0 && ends.rate(u).is_some()),
            );
        }
        let lay = |at: &[f64], read: &[f64], knots: Option<Vec<Knot>>, meter: &mut Meter<'_>| {
            meter.spend(at.len())?;
            let carried = (oblique || lawful_tilt, zone, reach);
            self.lay(plane, laws, at, carried, loops, (read, folds, knots), meter)
        };
        let mut laid = lay(&at, &read, None, meter)?;
        // the ramps' ends and the rails' knots, each with a station while it is read
        let mut ends: Vec<f64> = Vec::new();
        let bare = at.clone();
        if !laid.knots.is_empty() || !(plain || laid.ramps.is_empty()) {
            // each knot of a guide rail that is not one curve across it, and where a ramp onto a
            // mitre ends: the sections stop sliding along the path there, a jump along the walls'
            // own velocity but where a law or a rail moves them off the path
            let mut met: Vec<f64> = if plain {
                Vec::new()
            } else {
                laid.ramps.clone()
            };
            met.retain(|&u| !near_joint(u));
            for u in laid.knots.iter().map(|k| k.u) {
                if !near_joint(u) && u * self.total > zone && (1.0 - u) * self.total > zone {
                    met.push(u);
                }
            }
            met.sort_by(f64::total_cmp);
            met.dedup_by(|b, a| (*b - *a) * self.total <= zone);
            // one at a joint of the path has its station already
            if !met.is_empty() {
                // perf: laid again with a station at each
                at.retain(|&x| {
                    joints.contains(&x) || met.iter().all(|&u| (x - u).abs() * self.total > zone)
                });
                at.extend(&met);
                at.sort_by(f64::total_cmp);
                read.extend(&met);
                read.sort_by(f64::total_cmp);
                laid = lay(&at, &read, Some(laid.knots), meter)?;
                ends = met;
            }
        }
        let (creased, mut untold) = if read.is_empty() {
            (Vec::new(), 0)
        } else {
            let outline = Outline::of(loops, open);
            let Creased {
                mut cut,
                mut across,
                mut untold,
            } = self.creased(&laid, &read, outline.as_ref(), meter)?;
            let had = at.clone();
            // a ramp's end or a rail's knot where the walls run on (a law that moves them within
            // themselves, as a disc turned about the path) is no break: its station goes again
            let idle = |u: f64| {
                ends.contains(&u) && !cut.contains(&u) && {
                    let cell = cell_about(&bare, u) * self.total;
                    across
                        .iter()
                        .find(|k| k.u == u)
                        .is_none_or(|k| k.step * cell <= KINK_SHARE * zone)
                }
            };
            let gone: Vec<f64> = read.iter().copied().filter(|&u| idle(u)).collect();
            if !gone.is_empty() {
                read.retain(|u| !gone.contains(u));
                across.retain(|k| !gone.contains(&k.u));
                at.retain(|u| !gone.contains(u));
                // and the station it stood for comes back
                at.extend(
                    bare.iter()
                        .copied()
                        .filter(|&x| {
                            gone.iter().any(|&u| (x - u).abs() * self.total <= zone)
                                && at.iter().all(|&u| (x - u).abs() * self.total > zone)
                        })
                        .collect::<Vec<_>>(),
                );
                at.sort_by(f64::total_cmp);
            }
            untold += self.held(&mut at, &mut cut, (&run_cuts, &across), zone, meter)?;
            if at != had {
                // perf: laid again with the stations beside a joint the skin runs across, or
                // in a piece between two cuts; the cuts stay as read
                laid = lay(&at, &read, Some(laid.knots), meter)?;
                // read again on the sections the skin is lofted through: the frame and the
                // rails' crossings are walked through the stations
                let again = self.creased(&laid, &read, outline.as_ref(), meter)?;
                cut.extend(again.cut);
                cut.sort_by(f64::total_cmp);
                cut.dedup();
                untold = untold.max(again.untold);
                // what those stations do not hold of the steps as read now is cut: no other lay
                cut.extend(self.unheld(&at, &cut, (&run_cuts, &again.across), zone, meter)?);
                cut.sort_by(f64::total_cmp);
                cut.dedup();
            }
            (cut, untold)
        };
        let Laid {
            mut runs,
            placed,
            middle,
            ..
        } = laid;
        cut_at_start |= creased.contains(&0.0);
        // each run's skin is cut at its creases and, under the pin's stations, where one of
        // the pin's runs meets the next: the pin skins its straight and curved runs each on
        // its own (`sweep_scale`), and one skin through its stations across such a joint (a few
        // long chords beside many short ones) strays from the profile's sweep there (PF3665: a
        // line run on into a quarter arc, -1.2e-5 of the volume)
        let round = self.closed && !self.closes_on_corner() && !cut_at_start;
        let mut cut: Vec<f64> = run_cuts;
        cut.extend(&creased);
        cut.sort_by(f64::total_cmp);
        cut.dedup();
        if self.ends.is_some() {
            // each stretch between the ends goes over them
            let laid: usize = runs.iter().map(Vec::len).sum();
            meter.spend(3 * (laid + cut.len()))?;
        }
        let mut creases: Vec<Vec<usize>> = runs
            .iter()
            .map(|run| {
                if cut.is_empty() {
                    Vec::new()
                } else {
                    self.creases(run, &cut, round && runs.len() == 1)
                }
            })
            .collect();
        // a crease whose piece has too few sections to be cut is left whole, and counted
        for (run, cuts) in runs.iter().zip(&creases) {
            let inner = run.get(1..run.len().saturating_sub(1)).unwrap_or_default();
            // one where a shrinking end begins is cut there
            let begun: Vec<f64> = self.begun().collect();
            let asked = (inner.iter())
                .filter(|p| creased.contains(&p.u) && !begun.contains(&p.u))
                .count();
            let made = cuts
                .iter()
                .filter_map(|&k| run.get(k))
                .filter(|p| creased.contains(&p.u))
                .count();
            untold += asked.saturating_sub(made);
        }
        // a closed path's one run closing on its corner comes back onto its first section, where
        // a skin is not cut: there the run is split at its cuts into runs that meet on them,
        // stitched as at a corner
        if self.closes_on_corner()
            && let ([run], [cut]) = (runs.as_slice(), creases.as_slice())
            && !cut.is_empty()
        {
            let mut parts = Vec::with_capacity(cut.len() + 1);
            let mut from = 0;
            for &k in cut.iter().chain(core::iter::once(&(run.len() - 1))) {
                parts.push(run.get(from..=k).ok_or(PathSweepCause::Station)?.to_vec());
                from = k;
            }
            creases = vec![Vec::new(); parts.len()];
            runs = parts;
            return Ok(Stations {
                runs,
                placed,
                middle,
                creases,
                retried,
                untold,
            });
        }
        // round a smooth closed path the start is a joint like the others, its cut the run's
        // first section ([`split_round`])
        if self.closed
            && !self.closes_on_corner()
            && cut_at_start
            && let [cut] = creases.as_mut_slice()
        {
            cut.insert(0, 0);
        }
        Ok(Stations {
            runs,
            placed,
            middle,
            creases,
            retried,
            untold,
        })
    }

    /// The sections at the fractions `at`, in runs between the corners, and how each moves on
    /// at the fractions `read` ([`Laid::rates`]); `leans` whether the profile is carried
    /// tilted from where it lies. With `folds` (a profile that leans and is not proved clear
    /// of folding) every section's walls are read against its plane ([`Walk::folds_at`]). They may
    /// run back through it where rails carry the profile along a smooth open path and each loop's walls
    /// are shown clear of each other all the same (`scx_make::shown_clear`, asked along lines, arcs and
    /// helices by `scx_make::sweep` too, PF7963); where they are not, it is sized past itself and
    /// refused by that name (PF8122).
    #[expect(
        clippy::too_many_lines,
        reason = "one walk along the path: the frames, then the laws and rails that place each section"
    )]
    fn lay(
        &self,
        plane: &Frame,
        laws: &Laws<'_>,
        at: &[f64],
        (leans, zone, reach): (bool, f64, f64),
        loops: &[&[Segment]],
        (read, folds, known): (&[f64], Option<Leaning<'_>>, Option<Vec<Knot>>),
        meter: &mut Meter<'_>,
    ) -> Result<Laid, PathSweepCause> {
        let (p0, t0v) = self.at(0.0)?;
        let t0 = t0v.normalized().ok_or(PathCause::Interval)?;
        let joints = self.joints();
        // The frame chain: the reference axis r carried by double reflection, turned at a
        // corner by the corner's rotation (the arriving and the leaving station both kept),
        // and round a closed path its closing turn spread over the path (module docs).
        // the reference axis at the start, square to the tangent: the plane's own x axis, or
        // for an oblique profile its x (else y) axis taken square to the tangent
        let r0 = if leans {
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
        for &u in at {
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
        // the closing turn round a closed path, per unit of its length, on every section but
        // one kept upright (which reads no frame)
        let mut closing = 0.0;
        if self.closed {
            if let (Some(a), Some(b)) = (chain.first(), chain.last()) {
                let (n0, n1) = (a.normal.as_vec(), b.normal.as_vec());
                closing = fmath::atan2(n1.cross(n0).dot(*b.tangent), n1.dot(n0)) / self.total;
            }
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
        let mut hits = Vec::new();
        let mut corners: Vec<(RailKnot, usize, (f64, f64))> = Vec::new();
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
                if let (Some((run, _)), Some(before)) =
                    (walk, i.checked_sub(1).and_then(|i| chain.get(i)))
                    && run == k
                    && known.is_none()
                {
                    let over = (before.param, c.param);
                    corners.extend(
                        guide
                            .corners_between(from, at)
                            .into_iter()
                            .map(|q| (q, k, over)),
                    );
                }
                hits.push(at);
                walk = Some((k, at));
                carried.push(placed);
            }
        }
        // the rails' knots by their place along the path, and those each station the walls are
        // read at, a joint or an end stands for: the ones within the resolution it is nearest to
        let knots = if let Some(knots) = known {
            knots
        } else {
            meter.spend(corners.len())?;
            let mut knots = Vec::with_capacity(corners.len());
            for (knot, run, over) in corners {
                let u = self.abreast(knot.at, over)?;
                knots.push(Knot { u, run, on: knot });
            }
            knots
        };
        let mut fixed: Vec<f64> = read
            .iter()
            .chain(&joints)
            .copied()
            .chain([0.0, 1.0])
            .collect();
        fixed.sort_by(f64::total_cmp);
        fixed.dedup();
        let mut held: Vec<(f64, Knot)> = knots
            .iter()
            .filter_map(|k| {
                let next = fixed.partition_point(|&u| u < k.u);
                let near = [next.checked_sub(1), Some(next)]
                    .into_iter()
                    .flatten()
                    .filter_map(|i| fixed.get(i).copied())
                    .min_by(|a, b| (a - k.u).abs().total_cmp(&(b - k.u).abs()))?;
                ((near - k.u).abs() * self.total <= zone).then_some((near, *k))
            })
            .collect();
        held.sort_by(|a, b| a.0.total_cmp(&b.0));
        let stands_for = |u: f64, run: usize| -> Vec<RailKnot> {
            let from = held.partition_point(|h| h.0 < u);
            held.iter()
                .skip(from)
                .take_while(|h| h.0 == u)
                .filter(|h| h.1.run == run)
                .map(|h| h.1.on)
                .collect()
        };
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
        // one section stands for several knots, or one beside it, only where what the rails do
        // between moves the outline by less than the share of the zone a wall may be off there
        if let Laws::Railed { guides, .. } = laws {
            for (i, c) in chain.iter().enumerate() {
                let knots = stands_for(c.param, run_of(i));
                let (Some(knot), Some(&here)) = (knots.first(), hits.get(i)) else {
                    continue;
                };
                let guide = guides.get(run_of(i)).ok_or(PathSweepCause::Station)?;
                let section = square(i)?;
                let wide = fmath::hypot(section.x.length(), section.y.length()) * reach;
                let off = guide
                    .strays((c.at, c.tangent), here, &knots)
                    .map_or(f64::INFINITY, |(anchor, [off, share])| {
                        off + share * (section.origin.distance(anchor) + wide)
                    });
                if off > KINK_SHARE * zone {
                    let (rail, stop) = (knot.rail, Stop::At(c.param));
                    let fault = scx_make::RailFault::Crowded;
                    let law = scx_make::LawFault::Rail { rail, stop, fault };
                    return Err(MakeError::Refused(Refusal::Law(law)).into());
                }
            }
        }
        // how the laws or the rails move the section on the two sides of station `i`
        let motions = |i: usize| -> Result<[Option<SectionMotion>; 2], PathSweepCause> {
            let c = chain.get(i).ok_or(PathSweepCause::Station)?;
            let sides = self.sides_at(c.param, &joints)?;
            let shape = match laws {
                Laws::Railed { guides, .. } => {
                    let guide = guides.get(run_of(i)).ok_or(PathSweepCause::Station)?;
                    let here = *hits.get(i).ok_or(PathSweepCause::Station)?;
                    let sides = sides.map(|(t, b)| [(t, b.along_off), (b.k, b.off)]);
                    let knots = stands_for(c.param, run_of(i));
                    return Ok(guide.motions((c.at, c.tangent), sides, here, &knots));
                }
                Laws::Shaped(shape) => shape,
            };
            let back = run_of(i).checked_sub(1).and_then(|k| offsets.get(k));
            let back = match back {
                Some(&(turn, u0, u1)) if u1 > u0 => -turn / ((u1 - u0) * self.total),
                _ => 0.0,
            };
            let growth = shape.end_scale - 1.0;
            let scale = 1.0 + growth * c.param;
            let grow = growth / self.total / scale;
            // the scale's own rounding, over what is left of it
            let grow_off = grow.abs() * gamma(8) / scale.abs();
            Ok(sides.map(|(t, bend)| {
                let k = bend.k;
                // past the rotation-minimising frame, which turns at `t x k`: a frame kept
                // upright to `a` spins at `-(a . t) (k . b) / |b|^2`, `b = t x a`
                let kappa = k.length();
                let (spin, spin_off) = match shape.orientation {
                    scx_make::Orientation::Direction { along, .. } => {
                        let a = along.as_vec();
                        let b = t.cross(a);
                        let sine = b.length();
                        // `b` and `a . t` are off by the tangent's own `o`, so the quotient by
                        // `(k_off + 4 kappa o / |b|) / |b|`, the second order within the rest
                        // of the 4 while `o` is under an eighth of `|b|` (past it: not told)
                        let along = bend.along_off + gamma(16);
                        let off = if along <= 0.125 * sine {
                            4.0 * (bend.off + 2.0 * kappa * along / sine) / sine
                        } else {
                            f64::INFINITY
                        };
                        (back - a.dot(t) * k.dot(b) / b.dot(b), off)
                    }
                    _ => (closing, 0.0),
                };
                let spin = shape.twist / self.total + spin;
                let rates = kappa + spin.abs() + grow.abs();
                let unsure = [
                    bend.along_off,
                    bend.off + spin_off + grow_off + rates * (2.0 * bend.along_off + gamma(16)),
                ];
                unsure
                    .iter()
                    .all(|x| x.is_finite())
                    .then_some(SectionMotion {
                        at: c.at,
                        velocity: t,
                        tangent: t,
                        turn: t.cross(k) + t * spin,
                        grow,
                        stretch: None,
                        unsure,
                    })
            }))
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
        // the sections whose moves may be read: a mitre once by each of its runs, on that run's
        // side of it
        let mut from: Vec<Read> = Vec::new();
        let mut slides: Vec<[Option<Slide>; 2]> = vec![[None, None]];
        let mut skip = false;
        for (i, c) in chain.iter().enumerate() {
            if core::mem::take(&mut skip) {
                continue;
            }
            let Some((_, corner, half, _)) = mitres.iter().find(|(m, ..)| *m == i) else {
                let r = runs.len() - 1;
                let run = runs.last_mut().ok_or(PathSweepCause::Station)?;
                from.push(Read {
                    run: r,
                    at: run.len(),
                    station: i,
                    side: None,
                });
                run.push(square(i)?);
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
            let r = runs.len();
            let last = runs.last_mut().ok_or(PathSweepCause::Station)?;
            from.push(Read {
                run: r - 1,
                at: last.len(),
                station: i,
                side: Some(0),
            });
            from.push(Read {
                run: r,
                at: 0,
                station: i + 1,
                side: Some(1),
            });
            last.push(mitre);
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
        let mut ramps = Vec::with_capacity(runs.len());
        for (run, ends) in runs.iter_mut().zip(slides) {
            ramps.push(self.ramp(run, ends)?);
        }
        let mut rates = Vec::new();
        let railed = matches!(laws, Laws::Railed { .. });
        // for each loop the stations its walls run back through the plane of, and the first refusal
        let mut back = vec![Vec::new(); loops.len()];
        let mut first_fold = None;
        for Read {
            run: r,
            at: k,
            station: i,
            side,
        } in from
        {
            if r == runs.len() {
                // the closing mitre as the first run leaves it: read as that run's first section
                continue;
            }
            let u = chain.get(i).ok_or(PathSweepCause::Station)?.param;
            let wanted = side.is_none() && (read.contains(&u) || (u == 1.0 && read.contains(&0.0)));
            if !wanted && folds.is_none() {
                continue;
            }
            let (Some(section), Some(ramp)) = (runs.get(r).and_then(|x| x.get(k)), ramps.get(r))
            else {
                return Err(PathSweepCause::Station);
            };
            let square = square(i)?;
            let sides = self.sides_at(u, &joints)?;
            let one = |which: usize, m: Option<SectionMotion>| {
                let after = which == 1;
                Some(ramp.moved(&square, &m?, sides.get(which)?, after))
            };
            let [before, after] = motions(i)?;
            let rated = Rated {
                u,
                section: *section,
                sides: [one(0, before), one(1, after)],
            };
            if let Some(Leaning { extent, .. }) = folds
                && let Err(fold) = Self::folds_at(&rated, side, plane.z().dot(*t0), extent)
            {
                // the outer loop's walls may, and a hole's still go on
                for (outline, back) in loops.iter().zip(&mut back) {
                    let own = |d: Vec2| scx_make::outline_extent_along(outline, d);
                    if Self::folds_at(&rated, side, plane.z().dot(*t0), &own).is_err() {
                        back.push(i);
                    }
                }
                first_fold = first_fold.or(Some((u, fold)));
            }
            if wanted {
                rates.push(rated);
            }
        }
        if let (Some((u, fold)), Some(Leaning { open, .. })) = (first_fold, folds) {
            let smooth = railed && self.corners.is_empty() && !self.closed;
            let placed = if smooth {
                (0..chain.len()).map(&law).collect::<Result<Vec<_>, _>>()?
            } else {
                Vec::new()
            };
            let shown = (loops, open);
            if !(smooth && scx_make::shown_clear(shown, plane, (p0, t0), (&placed, &back), zone)) {
                let stop = Stop::At(u);
                let past = Refusal::Law(scx_make::LawFault::SizedPast { stop });
                return Err(if railed {
                    MakeError::Refused(past).into()
                } else {
                    fold
                });
            }
        }
        Ok(Laid {
            // a run of its two mitres alone is one ruled wall between them: no section of it is
            // slid part way, so no ramp ends in it
            ramps: runs
                .iter()
                .zip(&ramps)
                .filter(|(run, _)| run.len() > 2)
                .flat_map(|(_, ramp)| ramp.inner_ends())
                .collect(),
            runs,
            placed,
            middle,
            rates,
            knots,
        })
    }

    /// Refuses a section whose walls run back through it (PF6917): some point of the profile
    /// moves against the plane's normal, taken to the side the path starts on (`facing` its
    /// part along the start's tangent), by more than the rounding. A tie is no refusal, and
    /// nothing is said of the sections between the stations ([`Owed::LeanFold`]).
    ///
    /// The velocity is linear in the drawn point ([`Rate`]), so its least part along the
    /// normal is at the profile's extent, a point of it. `side` where the section is a mitre: the
    /// one of its sides its run has. The rounding is that of the terms before they cancel, about
    /// the section's own anchor, and the rates' own ([`Rate::unsure`]).
    /// Where a rate is not told nothing is refused: the station is left to [`Owed::LeanFold`].
    fn folds_at(
        here: &Rated,
        side: Option<usize>,
        facing: f64,
        extent: &Extent<'_>,
    ) -> Result<(), PathSweepCause> {
        let normal = here.section.x.cross(here.section.y);
        let n = if facing < 0.0 { -normal } else { normal };
        for (i, rate) in here.sides.iter().enumerate() {
            if side.is_some_and(|s| s != i) {
                continue;
            }
            let Some(r) = rate else { continue };
            let d = Vec2::new(n.dot(r.x), n.dot(r.y));
            let (least, most) = extent(d);
            let far = |d: Vec2| {
                let (a, b) = extent(d);
                a.abs().max(b.abs())
            };
            let far = far(Vec2::new(1.0, 0.0)) + far(Vec2::new(0.0, 1.0));
            let size = r.origin.length() + r.x.length().max(r.y.length()) * far;
            let area = here.section.x.length() * here.section.y.length();
            let slack =
                area * (gamma(256) * size + r.off(far)) + gamma(64) * (least.abs() + most.abs());
            if n.dot(r.origin) + least < -slack {
                let stop = Stop::At(here.u);
                let fault = Refusal::Law(scx_make::LawFault::Crossing { stop });
                return Err(MakeError::Refused(fault).into());
            }
        }
        Ok(())
    }

    /// Slides the square stations of `run` near its mitres onto them (module docs): a station
    /// `d` from a mitre whose slide reaches at most `most`, within `z = RAMP most` of it, is
    /// slid `1 - d / z` of the way. Refused (`Refusal::MitresMeet`, the run's first segment
    /// as the piece) where the slides of its two ends reach across the run, whose walls
    /// would fold; the ramps are shortened to fit a shorter run.
    fn ramp(&self, run: &mut [Placed], [a, b]: [Option<Slide>; 2]) -> Result<Ramp, PathSweepCause> {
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
        let ramp = Ramp {
            ends: [first.u, last.u],
            total: self.total,
            slides: [a, b].map(|s| s.map(|s| (s, ramp * s.most)).filter(|(_, z)| *z > 0.0)),
        };
        let n = run.len();
        for p in run.iter_mut().take(n.saturating_sub(1)).skip(1) {
            for (slide, (by, _)) in ramp.slides.iter().zip(ramp.at(p.u, false)) {
                if let (Some((slide, _)), true) = (slide, by > 0.0) {
                    *p = p.slid(slide, by);
                }
            }
        }
        Ok(ramp)
    }
}

/// The length of the cell of the stations `at`, increasing, that holds `u`.
fn cell_about(at: &[f64], u: f64) -> f64 {
    let k = at.partition_point(|&x| x <= u);
    let before = k.checked_sub(1).and_then(|i| at.get(i));
    let after = at.get(k).or_else(|| at.last());
    before.zip(after).map_or(f64::INFINITY, |(a, b)| b - a)
}

/// The fractions of the path the kinks `which` of `across` stand at.
fn fractions_of(across: &[Kink], which: &[usize]) -> Vec<f64> {
    which
        .iter()
        .filter_map(|&i| across.get(i))
        .map(|k| k.u)
        .collect()
}

/// A profile's least and most `d . q` over its points `q`.
type Extent<'a> = dyn Fn(Vec2) -> (f64, f64) + 'a;

/// A profile whose walls are held to its plane at the stations ([`Walk::folds_at`]).
#[derive(Clone, Copy)]
struct Leaning<'a> {
    extent: &'a Extent<'a>,
    /// Whether it is a chain whose two ends are apart.
    open: bool,
}

/// The sections [`Walk::lay`] places.
struct Laid {
    runs: Vec<Vec<Placed>>,
    /// The profile's placements at the start, the station nearest half way and the end.
    placed: [Placement; 3],
    /// The fraction of the half way one.
    middle: f64,
    /// How the sections asked for move on.
    rates: Vec<Rated>,
    /// The guide rails' own knots the walls may crease at.
    knots: Vec<Knot>,
    /// Where the ramps onto the mitres end, by fractions of the path.
    ramps: Vec<f64>,
}

/// A guide rail's knot: the fraction of the path whose plane passes it, and its run.
#[derive(Debug, Clone, Copy)]
struct Knot {
    u: f64,
    run: usize,
    on: RailKnot,
}

/// A section [`Walk::lay`] may read the moves of: its place in the runs, its station in the frame
/// chain, and for a mitre the side of it its run has.
struct Read {
    run: usize,
    at: usize,
    station: usize,
    side: Option<usize>,
}

/// A section and how it moves just before it and just on from it (`None` where that is not told:
/// a rail runs along its plane, or nearly).
struct Rated {
    u: f64,
    section: Placed,
    sides: [Option<Rate>; 2],
}

impl Rated {
    /// How this last section round a closed path moves on, read as the first section `onto`
    /// it comes back to, whichever of the profile's points lands where: the two lie in one
    /// plane, so each vector of the one is read by the axes of the other.
    fn carried_onto(&self, onto: &Placed) -> Option<Rate> {
        let (before, end) = (self.sides[0].as_ref()?, &self.section);
        let (xx, xy, yy) = (end.x.dot(end.x), end.x.dot(end.y), end.y.dot(end.y));
        let area = xx * yy - xy * xy;
        let rate = |v: Vec3| {
            let (a, b) = (v.dot(end.x), v.dot(end.y));
            before.x * ((a * yy - b * xy) / area) + before.y * ((b * xx - a * xy) / area)
        };
        // the axes' inverse is off by this share of what it gives, the more the nearer they
        // are to one line
        let off = gamma(32) * xx * yy / area;
        let size = |v: Vec3| (before.x.length() + before.y.length()) * v.length();
        let least = (area / xx.max(yy)).sqrt();
        let away = onto.origin - end.origin;
        let carried = |v: Vec3| (before.unsure[1] * v.length() * 2.0 + size(v) * off) / least;
        (area > 0.0 && off < 1e-3).then(|| Rate {
            origin: before.origin + rate(away),
            x: rate(onto.x),
            y: rate(onto.y),
            unsure: [
                before.unsure[0] + carried(away),
                carried(onto.x).max(carried(onto.y)),
            ],
        })
    }
}

/// How the sections of a run are slid onto the mitres at its two ends ([`Walk::ramp`]).
struct Ramp {
    /// The fractions of the path at the run's ends.
    ends: [f64; 2],
    total: f64,
    /// Each end's slide and the length it is spread over.
    slides: [Option<(Slide, f64)>; 2],
}

impl Ramp {
    /// The fractions of the path the ramps end at, those inside the run.
    fn inner_ends(&self) -> impl Iterator<Item = f64> + '_ {
        let [first, last] = self.ends;
        let end = |k: usize, from: f64, way: f64| {
            self.slides
                .get(k)
                .and_then(Option::as_ref)
                .map(|(_, z)| from + way * z / self.total)
        };
        [end(0, first, 1.0), end(1, last, -1.0)]
            .into_iter()
            .flatten()
            .filter(move |&u| u > first && u < last)
    }

    /// How far of each end's slide the section at the fraction `u` is slid, and the rate of
    /// that per unit of the path, just on from it (`after`) or just before it: a ramp that
    /// ends at the section, within the rounding, has a rate on one side only.
    fn at(&self, u: f64, after: bool) -> [(f64, f64); 2] {
        let [first, last] = self.ends;
        let edge = gamma(64) * self.total;
        let one = |slide: Option<(Slide, f64)>, d: f64, leaving: bool, way: f64| {
            let Some((_, z)) = slide else {
                return (0.0, 0.0);
            };
            let share = if d < z { 1.0 - d / z } else { 0.0 };
            // on the side the ramp leaves its mitre by, its end is out of it
            let rated = if leaving { d < z - edge } else { d <= z + edge };
            (share, if rated { way / z } else { 0.0 })
        };
        let (from, to) = ((u - first) * self.total, (last - u) * self.total);
        [
            one(self.slides[0], from, after, -1.0),
            one(self.slides[1], to, !after, 1.0),
        ]
    }

    /// How the section `square`, moving by `motion`, moves once slid: a point slid by `l m`
    /// along the tangent `t` also moves at `(l' t + l k) m`, `k` the path's curvature.
    fn moved(
        &self,
        square: &Placed,
        motion: &SectionMotion,
        (t, bend): &(Vec3, Bend),
        after: bool,
    ) -> Rate {
        let (t, k) = (*t, bend.k);
        let [off, rate_off] = motion.unsure;
        let turning = motion.rate();
        let wide = square.x.length().max(square.y.length());
        let away = square.origin - motion.at;
        let world = square.origin.to_vec().length();
        let mut unsure = [
            off + rate_off * away.length()
                + gamma(8) * (turning * world + motion.velocity.length()),
            (rate_off + gamma(8) * turning) * wide,
        ];
        let mut rate = Rate {
            origin: motion.point(square.origin),
            x: motion.vector(square.x),
            y: motion.vector(square.y),
            unsure,
        };
        let at = square.u;
        for (slide, (by, way)) in self.slides.iter().zip(self.at(at, after)) {
            let Some((slide, _)) = slide else { continue };
            let slack = bend.off * by
                + way.abs() * bend.along_off
                + gamma(64) * (way.abs() + k.length() * by);
            unsure[0] += slack * slide.off.abs();
            unsure[1] += slack * slide.sx.abs().max(slide.sy.abs());
            let moves = t * way + k * by;
            rate.origin += moves * slide.off;
            rate.x += moves * slide.sx;
            rate.y += moves * slide.sy;
        }
        rate.unsure = unsure;
        rate
    }
}

/// What [`Walk::creased`] reads: the fractions the skin is cut at, the joints it runs across, and
/// how many of the cuts are where the turn is not told.
struct Creased {
    cut: Vec<f64>,
    across: Vec<Kink>,
    untold: usize,
}

/// The sections a skin is lofted through ([`Walk::stations`]).
struct Stations {
    /// The sections in runs between the corners.
    runs: Vec<Vec<Placed>>,
    /// The profile's placements at the start, the station nearest half way and the end
    /// ([`PathSwept::placed`]).
    placed: [Placement; 3],
    /// The fraction of the half way one.
    middle: f64,
    /// The sections of each run its skin is cut at ([`creases`]).
    creases: Vec<Vec<usize>>,
    retried: Option<Owed>,
    /// [`PathSwept::untold`].
    untold: usize,
}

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

    /// Whether the section is no similar image of the profile: its axes are not square to each
    /// other and of one length to 8 roundings, half of what a circle's image is held to
    /// (`Circle::transformed`), so a circle in a section that is not stretched stays one.
    fn stretched(&self) -> bool {
        let (xx, yy) = (self.x.dot(self.x), self.y.dot(self.y));
        let round = gamma(8) * xx.max(yy);
        (xx - yy).abs() > round || self.x.dot(self.y).abs() > round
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

    /// The section `scale` times as large, about the path.
    fn sized(&self, scale: f64) -> Self {
        Self {
            x: self.x * scale,
            y: self.y * scale,
            ..*self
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
/// than `ROUND_DEGREE + 1` sections, which the loft cannot cut, is left whole and counted untold
/// (the stations give every piece longer than the zone that many).
///
/// Round a path that closes smoothly with no cut at its start (`round`) the piece after the
/// last cut runs on into the one before the first ([`split_round`]), and only their sections
/// together are counted: a start a hair from a cut does not lose it.
fn creases(run: &[Placed], joints: &[f64], round: bool) -> Vec<usize> {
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
        let (first, last) = (n == 0, n + 1 == at.len());
        let held = if round {
            let (a, z) = (
                at.first().copied().unwrap_or(0),
                at.last().copied().unwrap_or(0),
            );
            let across = a + (run.len() - z) >= piece;
            (if first { across } else { k + 1 >= from + piece })
                && (if last { across } else { next + 1 >= k + piece })
        } else {
            k + 1 >= from + piece && next + 1 >= k + piece && k + piece <= run.len()
        };
        if held {
            out.push(k);
            from = k;
        }
    }
    out
}

/// The runs of a smooth closed path's one `run` split at the sections `cut` (increasing; 0 its
/// start), each piece to be skinned on its own. Where the start is no cut the last piece runs
/// on through it into the first, so no wall ends there but one whose profile lands on itself
/// `shifted` round its loops ([`close`]), whose last section is not its first.
fn split_round(run: &[Placed], cut: &[usize], shifted: bool) -> Option<Vec<Vec<Placed>>> {
    let inner = cut.iter().copied().filter(|&k| k > 0);
    let mut parts = Vec::with_capacity(cut.len() + 1);
    let mut from = 0;
    for k in inner.chain(core::iter::once(run.len().checked_sub(1)?)) {
        parts.push(run.get(from..=k)?.to_vec());
        from = k;
    }
    if cut.first() != Some(&0) && !shifted && parts.len() > 1 {
        let first = parts.remove(0);
        let on = first.iter().skip(1).map(|p| Placed { u: p.u + 1.0, ..*p });
        parts.last_mut()?.extend(on);
    }
    Some(parts)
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
        // the seam where the circle puts it (PF1043), as its closed edge's vertex
        Segment::Circle { centre, .. } => Some(vec![centre, s.start()]),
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

/// Which of a loop's `n` segments each curve of [`loop_sides`] runs over, in its order.
fn side_runs(n: usize, kept: Option<&[bool]>) -> Vec<Vec<usize>> {
    let joined = |i: usize| kept.and_then(|k| k.get(i)).copied().unwrap_or(false);
    let start = (0..n).find(|&i| !joined(i)).unwrap_or(0);
    let mut runs: Vec<Vec<usize>> = Vec::with_capacity(n);
    for j in 0..n {
        let i = (start + j) % n;
        match runs.last_mut() {
            Some(run) if j > 0 && joined(i) => run.push(i),
            _ => runs.push(vec![i]),
        }
    }
    runs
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
    let mut groups: Vec<Vec<Segment>> = Vec::with_capacity(segments.len());
    for run in side_runs(segments.len(), kept) {
        let of = run.iter().map(|&i| segments.get(i).copied());
        groups.push(of.collect::<Option<_>>().ok_or(PathSweepCause::Segment)?);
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

/// How a plain profile's sections lie across the plane a path lies in ([`across_one_plane`]).
#[derive(Debug, Clone, Copy)]
struct Across {
    /// The path's plane's unit normal `B`.
    normal: Vec3,
    /// How far the profile reaches from the path's start towards the centre of a bend turning
    /// right-handed about `B`, and of one turning left-handed, along `B x n0`; 0 for a profile
    /// wholly on the bend's other side.
    sides: [f64; 2],
    /// The box of its points' offsets.
    spread: scx_make::Spread,
}

/// How a plain profile's sections lie across the plane a path lies in (PF4865), `None` for a
/// path not in one plane ([`crate::bend::one_plane`]): the least and most `f = (B x n0) . (q -
/// p0)` over the profile's points `q` (`B` the path's plane's unit normal, `n0` the profile's,
/// `p0` the path's start), as its reach to either side ([`Across::sides`]), and the box of the
/// offsets `w` of its points from the foot of `p0` on its plane, along the unit `x` along `B x
/// n0` and `y = n0 x x` ([`scx_make::Spread`]).
///
/// The frame carrying the profile rigidly along a path in one plane turns about `B` with the
/// tangent (`M(s) B = B`), so `(B x n(s)) . (X - p(s)) = (B x n0) . (q - p0)`, the carried
/// point's `f` of `scx_make::Stretches`'s bent window, stays put. A point crosses the carried
/// plane at `a - kappa f` per unit of path, `a = n0 . t0` and `kappa` the curvature signed
/// about `B`: the walls cross it one way while `kappa f < a` (for `a` above 0). So the fold
/// rule reads the reach `max f / a` against a bend right-handed about `B` and `max -f / a`
/// against a left-handed one, in place of `R / a`; a profile standing off the path on a bend's
/// outside is not folded by it (PF6369). The two agree for a profile leaning about `B` (`|B x n0|
/// = 1`, its farthest point across it); a profile leaning out of the plane (`B . n0 = c`) has
/// `|B x n0| = sqrt(1 - c^2)`, and a disc of radius `r` about the start folds only at `kappa r
/// = 1` where `R / a` read `kappa r = a`. The exact sweep reads its arcs' sections by their
/// carried points (`scx_make`'s `crosses_one_way`) and builds these; the pin skins them unchecked.
fn across_one_plane(
    segs: &[PathSeg],
    profile: Carried<'_>,
    plane: &Frame,
    (p0, t0): (Point3, UnitVec3),
) -> Option<Across> {
    let b = crate::bend::one_plane(segs)?;
    let n0 = plane.z().as_vec();
    let u = b.as_vec().cross(n0);
    let size = u.length();
    let x = u.normalized()?.as_vec();
    let y = n0.cross(x);
    let (ex, ey) = (plane.x().as_vec(), plane.y().as_vec());
    // a profile point `q = origin + qx ex + qy ey`: `v . (q - p0) = v . (origin - p0) + (v .
    // ex) qx + (v . ey) qy` for `v` in its plane
    let read = |v: Vec3| {
        let (lo, hi) = profile.extent_along(Vec2::new(v.dot(ex), v.dot(ey)));
        let shift = v.dot(plane.origin() - p0);
        (lo + shift, hi + shift)
    };
    let ((lx, hx), (ly, hy)) = (read(x), read(y));
    // the unit axes' and the shift's own rounding, the box's corners
    let pad = gamma(16) * (lx.abs().max(hx.abs()).max(ly.abs()).max(hy.abs()));
    let side = |f: f64| (size * f * (1.0 + gamma(8)) + pad).max(0.0);
    // a profile facing back along the path crosses it the other way: its sides change over
    let (right, left) = if n0.dot(t0.as_vec()) < 0.0 {
        (side(-lx), side(hx))
    } else {
        (side(hx), side(-lx))
    };
    Some(Across {
        normal: b.as_vec(),
        sides: [right, left],
        spread: scx_make::Spread {
            x,
            y,
            lo: [lx - pad, ly - pad],
            hi: [hx + pad, hy + pad],
        },
    })
}
