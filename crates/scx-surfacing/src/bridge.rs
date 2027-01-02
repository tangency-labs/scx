// Written for solidcorex. Apache-2.0.
//! Bridges, boundary patches and boundary surfaces: the face-level entries of the pin's
//! kernel crate `bridge`, `boundary`, `boundary_network` and `loft_blend` (research 88 PT37).
//!
//! These make *sheets* (one B-spline face), not closed solids, so they return the sheet as
//! [`scx_make::Made`] and do not pass through [`exit`](crate::exit), whose contract is a
//! closed outward body. The surfaces come from the core: [`scx_make::section_blend`] holds
//! the Hermite rows (position, tangent, curvature, change of curvature at a section's end) and
//! the skin across sections, [`scx_make::coons`] and [`scx_make::gordon`] the patches through
//! curves, [`scx_make::sheet_blend`]'s frame builders the support face's shape along an edge
//! chain, and [`scx_stitch::stitch`] the sewing. This module adds what those lack: the
//! entries over boundaries and edge chains with the pin's refusals typed.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `bridge::bridge`, `bridge::section`, `third_derivative` | [`boundary_patch`] over [`scx_make::section_blend`] (replaced by scx design, MK12: the skin along the stations, `Edge::Held` Hermite ends, instead of a cubic through each station's cross-section Bézier) |
//! | `bridge::Frame` | [`scx_make::SectionFrame`] |
//! | `bridge::frames`, `frames_across`, `frames_on`, `Support`, `shape` | [`scx_make::section_frames`] (`Leave::Along`), [`scx_make::section_frames_across`] (`Leave::Across`), both read along a chain with corners by [`scx_make::ChainLine`], and [`scx_make::section_frames_outward`] (duplicate: the frame reading exists in `MK12b`) |
//! | `bridge::chain`, `ChainLine` stations | the caller's `EdgeId` chain, [`scx_make::section_frames`] stations (the pin picked edges by points: app level) |
//! | `bridge::pair_with` | [`scx_make::rings_run_against`] and [`scx_make::ChainLine::nearest_start`]: the pin's rule for the way round and the start, moved between the stations; corners pair in order (`cuts`, private), which the pin does not see |
//! | `bridge::support_faces` (a face per edge) | [`scx_make::ChainLine::new`]: one face bounding every chain edge where it holds enough of the direction, else a face per edge |
//! | `bridge::blend_between` | [`blend_between`] (a face a run between corners, where the pin's one face strays from the edges beside them) and [`stitch_blend`] |
//! | `bridge::bridge_round` (closed) | [`scx_make::section_blend_closed`]: the periodic cubic along closed chains (#3458) |
//! | `bridge::boundary_gap` | [`boundary_gap`]: the certified distance both ways between the chains and the blend surface's boundary rows, not the pin's 257 samples; [`blend_between`] refines its stations until it is within the zone, else refuses [`BridgeError::GapPastZone`], and [`stitch_blend`] sews within it, unpadded (row PF3068) |
//! | `boundary::boundary_patch`, `check_input`, `boundary_length` | [`boundary_patch`] (whole) |
//! | `loft_blend::loft_blend` | [`loft_blend`] over [`scx_make::section_blend`] (replaced by scx design: interior sections are interpolated by the skin, not given finite-difference rows) |
//! | `loft_blend::section_frames` | [`scx_make::section_frames`] (duplicate) |
//! | `boundary_network::boundary_surface` | [`boundary_surface`]: Coons (two curves each way) and Gordon (more), G0; a loft through curves in one direction is `scx_make::loft_curves`, its first and last curve held G1 or G2 against an edge's face `scx_make::loft_curves_across` (row `PT37c`, Sampled [`Owed::BoundaryContinuity`](scx_num::cert::Owed::BoundaryContinuity)); an edge chain is `scx_make::chain_side`; a network's first and last curves held G1 or G2 `scx_make::gordon_across` (row `PT37d`, the cross curves kept exact; held both ways G1, #23840) |
//! | `boundary_network::boundary_join` | [`boundary_join`] |
//! | `boundary_network::{SketchChain, EdgeChain, EdgeFaces, cuts_on, face_of, input_gap}` | not ported: [`CurveSource`] takes curves as [`scx_make::PatchSide`] and the patch's own certificate replaces `input_gap` |
//! | `nurbs::network::sources::Polyline::new`, `resample` | `side_of` on [`CurveSource::Points`] (a cubic through them by chord length, repeated points dropped, past [`MAX_WIRE_POINTS`] resampled) and `resample` whole |
//!
//! Every surface is the core's, certified to its stations ([`Bridged::through`]); only a loft
//! held against a face owes a proof ([`Owed::BoundaryContinuity`](scx_num::cert::Owed::BoundaryContinuity), its continuity is the
//! fit's at samples). The pairing of two closed chains is a choice,
//! not an accuracy.

use core::fmt;

use scx_bodyq::edge_closest_point;
use scx_brep::op::Cx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::plane_of::plane_of;
use scx_curve::{Curve, CurveError, Meeting};
use scx_make::{
    AcrossFace, BlendError, Blended, ChainLine, ChainPoint, ChainWay as Way, CornerLeave, EndOrder,
    HeldStations, Leave, LoopJoins, Made, MakeError, PatchError, PatchRefusal, PatchSide,
    SectionFrame, SheetBlendError, nurbs_sheet, rings_run_against, section_blend,
    section_blend_closed, section_blend_held,
};

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError, ParamAxis, PlanarFold, TrimSide};
use scx_planar::{
    CrossError, CurveRegion, CurveRegions, CurveRegionsError, LoopCrossing, LoopId, Place,
    PlanarError, SegmentRef, loop_crossing_wider, region_of_curves,
};
use scx_stitch::{StitchError, Want, gather, sew_within, stitch};
use scx_surface::certificate::SpanBound;
use scx_surface::{
    Aim, Bracket, Flaw, GapError, Short, Surface, curve_curve_gap, nurbs_health, partials_flat,
};

use crate::drawn_past::{Drawn, drawn_past, failed, nearest_apart};

/// The most stations a boundary of a patch may carry (the pin's `MAX_SAMPLES`).
pub const MAX_SAMPLES: usize = 512;
/// The fewest and most stations a blend between chains takes.
pub const BETWEEN_STATIONS: core::ops::RangeInclusive<usize> = 5..=401;
/// The crown range every bridge takes.
pub const CROWN: core::ops::RangeInclusive<f64> = -0.9..=3.0;
/// The most a boundary surface's curve may turn at a joint of its pieces, in radians (the
/// pin's `TANGENT_TOL` of `nurbs::network`, the angle past which its fit breaks at a joint).
pub const CORNER_TURN: f64 = 0.0175;
/// The share of the direction towards the other boundary a support face must hold at a
/// chain's edge (the pin's `support_faces` threshold).
pub const MIN_IN_PLANE: f64 = 0.2;

/// What a bridge or boundary construction refuses, as data.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BridgeError {
    /// Not 2 to 4 boundaries.
    BoundaryCount(usize),
    /// A patch needs 2 to [`MAX_SAMPLES`] stations per boundary.
    Samples(usize),
    /// The crown is outside [`CROWN`].
    Crown(f64),
    /// A boundary carries a different number of stations from the patch's.
    StationCount {
        /// The boundary.
        boundary: usize,
        /// Its stations.
        count: usize,
        /// The patch's.
        samples: usize,
    },
    /// A boundary has a station that is not finite.
    NotFinite {
        /// The boundary.
        boundary: usize,
    },
    /// A boundary has a station with no leave direction.
    NoLeave {
        /// The boundary.
        boundary: usize,
    },
    /// A boundary of no length (a single point).
    NoLength {
        /// The boundary.
        boundary: usize,
    },
    /// The boundaries of a loop of three or four do not run on into one another.
    LoopGap {
        /// The boundary that ends apart from the next.
        boundary: usize,
        /// How far apart.
        gap: f64,
    },
    /// A blend takes 5 to 401 stations.
    BetweenStations(usize),
    /// `align` or `seam` is not finite, or `align` sits on the boundary.
    AlignSeam,
    /// A closed chain blends only to a closed chain, and an open one to an open one.
    ClosedOpen,
    /// Closed curves in both directions of a boundary surface (a network round a torus): the
    /// surface would close both ways, which is not built.
    ClosedBothWays {
        /// The first closed u-curve.
        u: usize,
        /// The first closed v-curve, counted after the u-curves.
        v: usize,
    },
    /// The curves of one direction of a boundary surface are all closed (rings round a tube) or
    /// all open.
    ClosedAndOpen {
        /// The first closed curve.
        closed: usize,
        /// The first open one of its direction.
        open: usize,
    },
    /// A closed curve of a boundary surface held G1 or G2, which is not built.
    ClosedHeld {
        /// The curve.
        curve: usize,
    },
    /// The two chains coincide: there is nothing to blend.
    Coincide,
    /// The blend's boundaries are not decided within the document's zone of its chains (past
    /// it at the most stations a blend takes, or within the width [`Aim::near`] leaves
    /// undecided): [`stitch_blend`] does not sew a join wider than the zone.
    GapPastZone {
        /// The certified distance between the blend's boundaries and the chains, in mm
        /// ([`boundary_gap`]).
        gap: Bracket,
        /// The stations of the blend it was read on.
        stations: usize,
    },
    /// The boundary surface's sides are not 2 and 2 or at least 2 each way.
    Curves {
        /// The u curves.
        us: usize,
        /// The v curves.
        vs: usize,
    },
    /// A curve's points are not finite, or fewer than two distinct ones.
    Points {
        /// The curve.
        curve: usize,
    },
    /// The two surfaces share no edge.
    NoSharedEdge,
    /// A curve held G1 or G2 is not an edge or an edge chain: there is no face to hold it
    /// against (the pin's "has no face").
    NoFace {
        /// The curve.
        curve: usize,
    },
    /// A curve held G1 or G2 lies inside the network or the loft: continuity applies only to
    /// a first or last curve (the pin's "continuity applies only to a boundary curve").
    InnerHeld {
        /// The curve.
        curve: usize,
    },
    /// A point stands for a curve that is neither the first nor the last of its direction: a
    /// point can stand only for a side (the pin's `PointInside`).
    PointInside {
        /// The curve (the u-curves counted first, then the v-curves).
        curve: usize,
    },
    /// A curve not held G1 or G2 has a tangent strength other than 1 (the pin's "a tangent
    /// strength applies only to a curve with G1 or G2").
    StrengthUnheld {
        /// The curve.
        curve: usize,
    },
    /// A boundary u-curve and a boundary v-curve of a network meet tangent to each other at
    /// `at`, so a surface through them has its two directions parallel there (a flat corner,
    /// which the check refuses: the pin's `Bad Surf FlatCorner`), and the network is not a
    /// loop of curves in one plane, whose face is the plane region inside it.
    FlatCorner {
        /// The u-curve.
        u: usize,
        /// The v-curve (the u-curves counted first).
        v: usize,
        /// The corner.
        at: Point3,
    },
    /// A u-curve and a v-curve of a network of two curves each way do not meet: their ends
    /// are further apart than the zone (the pin's network `Miss`, read on the patch's loop).
    /// The network's curves are joined before its corners are judged, as the pin builds the
    /// network before it looks for a flat corner.
    Miss {
        /// The one curve (the u-curves counted first, then the v-curves).
        a: usize,
        /// The other.
        b: usize,
        /// How far apart two points of them are, the nearest two that were found: an upper bound
        /// of how near the curves come. They may come nearer.
        gap: Length,
    },
    /// The drawing of a network of two curves each way doesn't say which side the sheet faces,
    /// and only the order of the lists could choose. Either both curves of one direction are
    /// points and the two curves between them are drawn the same way (the pin refuses any two
    /// points in one direction: `PointMisplaced`); drawn one each way they give the side, and given
    /// alone, without the points, they are a loft, which faces by the order they are listed in.
    /// Or ends lie so close together that it can't be told which curve meets which: a curve's
    /// two ends both meet one end of a curve beside it, or a curve could run from either curve of
    /// the other direction to the other (all four between the same two points, say). Drawing a
    /// curve the other way need not help there; the ends have to lie further apart.
    NoSide {
        /// The one curve (the u-curves counted first, then the v-curves).
        a: usize,
        /// The other.
        b: usize,
    },
    /// A curve of a loft or of a network of two curves each way turns at a joint of its pieces
    /// by more than [`CORNER_TURN`]: no smooth surface runs through it (the pin's `NotFitted`
    /// naming the curve's sharpest joint, its fit refusing a corner that is not at a
    /// crossing). Built through, the face would crease along the joint's iso line, which the
    /// surface check flags.
    Corner {
        /// The curve (the u-curves counted first, then the v-curves).
        curve: usize,
        /// The joint.
        at: Point3,
        /// How far the curve turns there, in radians.
        turn: f64,
    },
    /// A blend between chains cannot leave a corner of one of them ([`blend_between`]).
    ChainCorner {
        /// The chain: 0 the first, 1 the second.
        side: usize,
        /// The edges that meet there, the one before and the one after.
        edges: Option<[EdgeId; 2]>,
        /// The corner.
        at: Point3,
        /// Why.
        fault: CornerFault,
    },
    /// Two places where a blend's faces end lie within the zone of each other on one chain, so
    /// the face between them has no run there ([`blend_between`]): a very short edge between two
    /// corners stands against a shorter chain.
    ShortRun {
        /// The chain: 0 the first, 1 the second.
        side: usize,
        /// Where the face would start on it.
        at: Point3,
        /// The arc length between the two places.
        length: Length,
    },
    /// The work of pairing the chains' corners ran out of budget.
    Exhausted(Exhausted),
    /// The caller stopped the pairing of the chains' corners.
    Stopped(Stopped),
    /// The foot of a [`ChainSide::seam`] point on its chain could not be found.
    Seam(Box<scx_bodyq::BodyqError>),
    /// The plane loop of a network with a flat corner, with one that points in, or whose patch
    /// lies over itself, bounds no region (it crosses itself), or none that can be read.
    Region(CurveRegionsError),
    /// The plane loop of a network with a corner that points in, or whose patch lies over itself,
    /// touches itself at a corner, so it bounds this many regions, not one.
    Regions(usize),
    /// The patch of a network in one plane lies over itself, and the plane region inside its loop
    /// is not its face: the outer curves run past each other or are fewer than two each way, or the
    /// region lies on the side of a held curve where the face is that holds it.
    Folds {
        /// A place where the patch lies over itself (shown, not proved: [`PlanarFold::Folds`]), or
        /// the middle of that held curve.
        at: Point3,
    },
    /// The surface between the crossings of curves drawn on past them has a flaw the full check
    /// ([`nurbs_health`]) would name: most often it
    /// finds the two opposite sides to overlap ([`Flaw::SidesOverlap`]).
    Unfit {
        /// The first flaw found.
        flaw: Flaw,
    },
    /// The patch of a network in one plane lies over itself, and this curve inside the network
    /// leaves the plane region inside its loop, so that region does not hold it.
    OutsideLoop {
        /// The curve (the u-curves counted first, then the v-curves).
        curve: usize,
        /// A point of it outside the loop, or on it where the curve is not proved to stay inside.
        at: Point3,
    },
    /// Where a curve inside a network meets the loop round it could not be found.
    Inner {
        /// The curve (the u-curves counted first, then the v-curves).
        curve: usize,
        /// Why.
        cause: CurveError,
    },
    /// Whether the patch of a network lies over itself could not be asked: the budget ran out or
    /// the caller stopped it.
    Fold(NurbsSurfaceError),
    /// The input is valid and this build does not make it; names the pin's case.
    Unsupported(BridgeUnsupported),
    /// The frames of an edge chain were refused.
    Frames(SheetBlendError),
    /// The blend was refused.
    Blend(BlendError),
    /// The patch was refused.
    Patch(PatchError),
    /// The sheet was refused.
    Make(MakeError),
    /// The stitch was refused.
    Stitch(StitchError),
    /// A distance between the blend's boundary and its chain could not be bounded.
    Gap(GapError),
    /// The point of a blend's boundary nearest its chain's vertex could not be found.
    Foot(CurveError),
    /// A boundary row of the blend's surface could not be read.
    Row(NurbsSurfaceError),
    /// A curve fit through points failed.
    Fit(scx_nurbs::fit::FitError),
}

/// What the pin builds and this port does not yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BridgeUnsupported {
    /// A patch through three or four boundaries (the pin refuses it too: it needs a
    /// Gregory-type corner, issue 763).
    GregoryCorner {
        /// The boundaries.
        sides: usize,
    },
}

impl BridgeError {
    /// The cause's kind: the caller's input, or a method's limit.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Frames(e) => e.kind(),
            Self::Blend(e) => e.kind(),
            Self::Patch(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
            Self::Gap(e) => e.kind(),
            Self::Seam(e) => e.kind(),
            Self::Foot(e) => e.kind(),
            Self::Row(e) | Self::Fold(e) => e.kind(),
            Self::Fit(e) => e.kind(),
            Self::Region(e) => e.kind(),
            Self::Inner { cause, .. } => cause.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped(e) => e.kind(),
            _ => ErrorKind::Refused,
        }
    }
}

impl fmt::Display for BridgeUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GregoryCorner { sides } => write!(
                f,
                "a patch through {sides} boundaries needs a Gregory-type corner"
            ),
        }
    }
}

impl fmt::Display for BridgeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BoundaryCount(n) => write!(f, "a patch takes 2 to 4 boundaries, not {n}"),
            Self::Samples(n) => write!(
                f,
                "a patch needs 2 to {MAX_SAMPLES} stations per boundary, not {n}"
            ),
            Self::Crown(c) => write!(
                f,
                "the crown {c} is outside {} to {}",
                CROWN.start(),
                CROWN.end()
            ),
            Self::StationCount { count, samples, .. } => write!(
                f,
                "a boundary carries {count} stations where the patch's carry {samples}"
            ),
            Self::NotFinite { .. } => f.write_str("a boundary has a station that is not finite"),
            Self::NoLeave { .. } => f.write_str("a boundary has a station with no leave direction"),
            Self::NoLength { .. } => f.write_str("a boundary has no length"),
            Self::LoopGap { gap, .. } => write!(
                f,
                "a boundary ends {gap} mm from the start of the next of the loop"
            ),
            Self::BetweenStations(n) => write!(
                f,
                "a blend takes {} to {} stations, not {n}",
                BETWEEN_STATIONS.start(),
                BETWEEN_STATIONS.end()
            ),
            Self::AlignSeam => {
                f.write_str("the align or seam is not finite, or the align sits on the boundary")
            }
            Self::ClosedOpen => f.write_str(
                "a closed chain blends only to a closed chain, and an open one to an open one",
            ),
            Self::ClosedBothWays { u, v } => write!(
                f,
                "curves {u} and {v} are both closed: closed curves in both directions are not \
                 built"
            ),
            Self::ClosedAndOpen { closed, open } => write!(
                f,
                "curve {closed} is closed and curve {open} is open: the curves of one direction \
                 are all closed or all open"
            ),
            Self::ClosedHeld { curve } => write!(
                f,
                "curve {curve} is closed: a closed curve is not held to the face beside it"
            ),
            Self::Coincide => f.write_str("the two chains coincide: there is nothing to blend"),
            Self::GapPastZone { gap, stations } => write!(
                f,
                "at {stations} stations the blend's boundaries stray {} to {} mm from its \
                 chains, not within the zone",
                gap.lower(),
                gap.upper()
            ),
            Self::Curves { us, vs } => write!(
                f,
                "a boundary surface takes 2 and 2 or at least 2 curves each way, not {us} and {vs}"
            ),
            Self::Points { .. } => {
                f.write_str("a curve's points are not finite or are fewer than two distinct points")
            }
            Self::NoSharedEdge => f.write_str("the two surfaces share no edge"),
            Self::NoFace { .. } => f.write_str(
                "a curve held for continuity is not an edge or an edge chain: it has no face",
            ),
            Self::PointInside { .. } => {
                f.write_str("a point lies inside the network: a point can only stand for a side")
            }
            Self::InnerHeld { .. } => {
                f.write_str("a curve held for continuity lies inside the network or the loft")
            }
            Self::StrengthUnheld { .. } => {
                f.write_str("a tangent strength applies only to a curve held G1 or G2")
            }
            Self::FlatCorner { at, .. } => write!(
                f,
                "two sides meet tangent to each other at ({}, {}, {}), so the surface's two \
                 directions run parallel there; give sides that meet at an angle at every \
                 corner, or a loop of curves in one plane",
                at.x, at.y, at.z
            ),
            Self::Miss { gap, .. } => write!(
                f,
                "two curves of the network don't meet: the nearest points found on them are {} mm apart",
                gap.mm()
            ),
            Self::NoSide { .. } => f.write_str(
                "the curves don't say which side the surface faces; if two curves run the same \
                 way between two points, draw one of them the other way or leave out the points; \
                 otherwise curve ends lie too close together to tell which curves meet, so move \
                 them further apart",
            ),
            Self::Corner { at, turn, .. } => write!(
                f,
                "a curve turns by {} degrees at ({}, {}, {}): a curve with a sharp corner can't \
                 be part of a boundary surface",
                turn.to_degrees(),
                at.x,
                at.y,
                at.z
            ),
            Self::ChainCorner {
                side, at, fault, ..
            } => write!(
                f,
                "the blend cannot leave the corner of the {} boundary at ({}, {}, {}): {}",
                if *side == 0 { "first" } else { "second" },
                at.x,
                at.y,
                at.z,
                match fault {
                    CornerFault::NoDirection =>
                        "no direction there leaves both of its edges along their faces",
                    CornerFault::Curvature =>
                        "the faces beside its edges are tangent there and curve differently, so no \
                         edge holds that continuity against both",
                }
            ),
            Self::ShortRun { side, at, length } => write!(
                f,
                "two ends of the blend's faces come out {} mm apart on the {} boundary at \
                 ({}, {}, {}), too close for a face between them",
                length.mm(),
                if *side == 0 { "first" } else { "second" },
                at.x,
                at.y,
                at.z
            ),
            Self::Exhausted(e) => write!(f, "the pairing of the chains' corners: {e}"),
            Self::Stopped(e) => write!(f, "the pairing of the chains' corners: {e}"),
            Self::Seam(e) => write!(f, "the seam point's foot on its chain: {e}"),
            Self::Region(e) => write!(f, "the plane loop: {e}"),
            Self::Regions(n) => write!(f, "the plane loop bounds {n} regions, not one"),
            Self::Folds { at } => write!(
                f,
                "the flat surface through these curves lies over itself near ({}, {}, {})",
                at.x, at.y, at.z
            ),
            Self::Unfit {
                flaw: Flaw::SidesOverlap { .. },
            } => f.write_str(
                "the two sides of the surface between the crossings overlap: move the curves \
                 further apart",
            ),
            Self::Unfit {
                flaw: Flaw::Point | Flaw::Curve,
            } => f.write_str("the crossings of the curves leave no surface between them"),
            Self::Unfit { .. } => f.write_str(
                "the surface between the crossings folds, or has a crease or a point where it has \
                 no one direction: smooth the curves",
            ),
            Self::OutsideLoop { curve, at } => write!(
                f,
                "curve {curve} leaves the loop of the outer curves at ({}, {}, {}), so the flat \
                 face inside the loop doesn't hold it",
                at.x, at.y, at.z
            ),
            Self::Inner { curve, cause } => {
                write!(f, "where curve {curve} meets the loop round it: {cause}")
            }
            Self::Fold(e) => write!(f, "whether the patch lies over itself: {e}"),
            Self::Unsupported(u) => write!(f, "not built: {u}"),
            Self::Frames(e) => write!(f, "the chain's frames: {e}"),
            Self::Blend(e) => write!(f, "the blend: {e}"),
            Self::Patch(e) => write!(f, "the patch: {e}"),
            Self::Make(e) => write!(f, "the sheet: {e}"),
            Self::Stitch(e) => write!(f, "the stitch: {e}"),
            Self::Gap(e) => write!(f, "the blend's boundary gap: {e}"),
            Self::Foot(e) => write!(f, "the blend's boundary beside a vertex: {e}"),
            Self::Row(e) => write!(f, "the blend's boundary row: {e}"),
            Self::Fit(e) => write!(f, "the fit: {e}"),
        }
    }
}

impl core::error::Error for BridgeError {}

impl From<BlendError> for BridgeError {
    fn from(e: BlendError) -> Self {
        Self::Blend(e)
    }
}
impl From<MakeError> for BridgeError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}
impl From<Exhausted> for BridgeError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}
impl From<Stopped> for BridgeError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}
impl From<SheetBlendError> for BridgeError {
    fn from(e: SheetBlendError) -> Self {
        Self::Frames(e)
    }
}

fn finite(v: Vec3) -> bool {
    v.x.is_finite() && v.y.is_finite() && v.z.is_finite()
}

fn point_ok(p: Point3) -> bool {
    p.x.is_finite() && p.y.is_finite() && p.z.is_finite()
}

/// One boundary of a patch: the stations along it, and how much of the surface it was taken
/// from the patch repeats there.
#[derive(Debug, Clone)]
pub struct Boundary {
    /// The stations along the boundary, in the order they run: the end of one boundary meets
    /// the start of the next, and the last meets the first.
    pub frames: Vec<SectionFrame>,
    /// How much of the neighbouring surface the patch repeats at this boundary.
    pub order: EndOrder,
}

/// The length of a run of stations.
fn boundary_length(frames: &[SectionFrame]) -> f64 {
    frames
        .windows(2)
        .filter_map(|w| match w {
            [a, b] => Some(a.p.distance(b.p)),
            _ => None,
        })
        .sum()
}

/// Everything a patch refuses, before any geometry is built (the pin's `check_input`).
fn check_input(boundaries: &[Boundary], crown: f64, samples: usize) -> Result<(), BridgeError> {
    let n = boundaries.len();
    if !(2..=4).contains(&n) {
        return Err(BridgeError::BoundaryCount(n));
    }
    if !(2..=MAX_SAMPLES).contains(&samples) {
        return Err(BridgeError::Samples(samples));
    }
    if !(crown.is_finite() && CROWN.contains(&crown)) {
        return Err(BridgeError::Crown(crown));
    }
    for (i, b) in boundaries.iter().enumerate() {
        if b.frames.len() != samples {
            return Err(BridgeError::StationCount {
                boundary: i,
                count: b.frames.len(),
                samples,
            });
        }
        for f in &b.frames {
            if !(point_ok(f.p) && finite(f.leave) && finite(f.bend) && finite(f.bend_change)) {
                return Err(BridgeError::NotFinite { boundary: i });
            }
            if f.leave.normalized().is_none() {
                return Err(BridgeError::NoLeave { boundary: i });
            }
        }
        if boundary_length(&b.frames) <= 1e-9 {
            return Err(BridgeError::NoLength { boundary: i });
        }
    }
    // Two boundaries are the two sides of a bridge, which do not meet; three or four would run
    // round a loop, so each one would have to end where the next one begins.
    if n >= 3 {
        let scale = boundaries
            .iter()
            .map(|b| boundary_length(&b.frames))
            .fold(1.0_f64, f64::max);
        let tol = scale * 1e-4 + 1e-9;
        for i in 0..n {
            let (Some(a), Some(b)) = (boundaries.get(i), boundaries.get((i + 1) % n)) else {
                continue;
            };
            if let (Some(end), Some(start)) = (a.frames.last(), b.frames.first()) {
                let gap = end.p.distance(start.p);
                if gap > tol {
                    return Err(BridgeError::LoopGap { boundary: i, gap });
                }
            }
        }
    }
    Ok(())
}

/// A bridge sheet and what is known of it.
#[derive(Debug, Clone)]
pub struct Bridged {
    /// The surface: boundary 0 at `u = 0`, boundary 1 at `u = 1`, the stations along `v`.
    pub surface: NurbsSurface<3>,
    /// The one-face sheet on it, or why there is none (a surface closed in both parameters,
    /// `Unsupported::NurbsFace`; a tube closed in one has its seam edge used twice).
    pub made: Result<Made<FaceId>, MakeError>,
    /// A certified bound of the surface's miss of its boundaries' stations
    /// ([`scx_make::Blended::through`]).
    pub through: f64,
}

fn sheet(blended: Blended, cx: &mut Cx<'_>) -> Bridged {
    let made = nurbs_sheet(blended.surface.clone(), None, cx);
    Bridged {
        surface: blended.surface,
        made,
        through: blended.through,
    }
}

/// A two-sided patch: one face that meets boundary `i` at the continuity its order asks for
/// (G0 up to G3), with `samples` stations every boundary must carry and `crown` shaping the
/// middle of the patch without touching any boundary condition (0 the plain blend, up to 3
/// fuller, down to -0.9 flatter). This is also the pin's `bridge`: the bridge between two
/// boundaries of frames. Three or four boundaries are refused as the pin refuses them
/// ([`BridgeUnsupported::GregoryCorner`]).
///
/// # Errors
///
/// [`BridgeError`]: the counts, crown, stations, lengths and loop gaps of `check_input`;
/// [`BridgeError::Unsupported`] for three or four boundaries; the blend's and the sheet's
/// refusals.
pub fn boundary_patch(
    boundaries: &[Boundary],
    crown: f64,
    samples: usize,
    cx: &mut Cx<'_>,
) -> Result<Bridged, BridgeError> {
    check_input(boundaries, crown, samples)?;
    if boundaries.len() > 2 {
        return Err(BridgeError::Unsupported(BridgeUnsupported::GregoryCorner {
            sides: boundaries.len(),
        }));
    }
    let (Some(a), Some(b)) = (boundaries.first(), boundaries.get(1)) else {
        return Err(BridgeError::BoundaryCount(boundaries.len()));
    };
    let orders = [a.order, b.order];
    let blended = section_blend(
        &[a.frames.clone(), b.frames.clone()],
        orders,
        [crown, crown],
    )?;
    Ok(sheet(blended, cx))
}

/// A multi-section blend (the pin's `loft_blend`): one face through `sections` (each with the
/// same number of stations) that leaves the first and the last as `orders` ask, with the
/// crown `crown` at each end. The interior sections are interpolated.
///
/// # Errors
///
/// [`BridgeError::Blend`] for the blend's refusals; [`BridgeError::Make`] for the sheet's.
pub fn loft_blend(
    sections: &[Vec<SectionFrame>],
    orders: [EndOrder; 2],
    crown: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Bridged, BridgeError> {
    let blended = section_blend(sections, orders, crown)?;
    Ok(sheet(blended, cx))
}

/// One side of a blend between chains.
#[derive(Debug, Clone, Copy)]
pub struct ChainSide<'a> {
    /// The body.
    pub body: &'a Brep,
    /// The chain of its edges, each running on from the one before.
    pub chain: &'a [EdgeId],
    /// What the blend holds against the body's face along the chain.
    pub order: EndOrder,
    /// A point the blend leaves towards on this side (the pin's `align`): the direction is
    /// from the chain's middle to it, projected into the support face. `None`: square to the
    /// chain in the support face, on the side of the other chain's middle (the pin's
    /// unaligned blend), so the blend carries the face on past its edge.
    pub align: Option<Point3>,
    /// A point on the chain where the stations start (the pin's `seam`).
    pub seam: Option<Point3>,
}

/// What an end of a blend's face is on one of the two chains ([`BetweenFace::ends`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceEnd {
    /// The open chain's end.
    ChainEnd,
    /// A corner of the chain: the next face starts there, across an edge that is a crease.
    Corner,
    /// The chain runs on smoothly and its partner turns a corner: the next face starts there,
    /// and the edge between them is no crease on this side.
    Smooth,
    /// The face runs round the whole ring onto itself, without a crease.
    Round,
}

/// One face of a blend between two chains: the blend over a run of each chain that turns no
/// corner.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct BetweenFace {
    /// The sheet and its bounds: the first chain's run at `u = 0`, the second's at `u = 1`.
    pub blend: Bridged,
    /// The stations it took along the runs: the caller's count shared out by length, or more
    /// where the blend's boundaries strayed past the zone from the chains between them.
    pub stations: usize,
    /// How far its boundaries stray from their runs, both ways (as [`boundary_gap`]).
    pub gap: Bracket,
    /// The edges of each chain it runs along, in the order it runs (`v` rising). An edge split
    /// between two faces is in both.
    pub edges: [Vec<EdgeId>; 2],
    /// On each chain, what the face's ends `v = 0` and `v = 1` are.
    pub ends: [[FaceEnd; 2]; 2],
}

/// A blend between two edge chains.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Between {
    /// Its faces in the order they run along the chains, each sharing the edge at its `v = 1`
    /// with the next (round a ring, the last with the first): one where neither chain turns a
    /// corner.
    pub faces: Vec<BetweenFace>,
    /// Whether the chains are closed.
    pub closed: bool,
    /// The largest of the faces' gaps to their own runs of the chains ([`BetweenFace::gap`],
    /// certified): decided within the document's zone, or not where the stations could not
    /// bring it within, and then [`stitch_blend`] refuses it.
    pub gap: Bracket,
}

/// Why a blend cannot leave a chain's corner ([`BridgeError::ChainCorner`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CornerFault {
    /// No direction there leaves both edges the way the blend goes: the edges' support faces
    /// meet in a line along or behind an edge, or the edges' own directions are opposed.
    NoDirection,
    /// The support faces are tangent there with different curvatures (or changes of curvature),
    /// so no edge holds the order asked against both.
    Curvature,
}

fn middle(points: &[Point3], closed: bool) -> Option<Point3> {
    let n = points.len();
    if !closed {
        let (a, b) = (points.get((n - 1) / 2)?, points.get(n / 2)?);
        return Some(Point3::new(
            0.5 * (a.x + b.x),
            0.5 * (a.y + b.y),
            0.5 * (a.z + b.z),
        ));
    }
    // a closed chain's middle is its centroid: the last station is the first again
    let ring = points.get(..n.saturating_sub(1))?;
    #[allow(clippy::cast_precision_loss)]
    let k = ring.len() as f64;
    let sum = ring
        .iter()
        .fold([0.0; 3], |s, p| [s[0] + p.x, s[1] + p.y, s[2] + p.z]);
    Some(Point3::new(sum[0] / k, sum[1] / k, sum[2] / k))
}

/// The one of a pair, a value for each chain, that is chain `i`'s: 0 the first's.
const fn of<T>(pair: &[T; 2], i: usize) -> &T {
    let [first, second] = pair;
    if i == 0 { first } else { second }
}

/// A place where one face of the blend ends and the next starts: a point of each chain, and
/// whether each is a corner of it.
#[derive(Debug, Clone, Copy)]
struct Cut {
    at: [ChainPoint; 2],
    corner: [bool; 2],
}

/// The foot of `p` on the chain ([`scx_bodyq::edge_closest_point`] over its edges), or the
/// chain's vertex within the zone of it.
fn foot(
    line: &ChainLine<'_>,
    side: &ChainSide<'_>,
    p: Point3,
    cx: &Cx<'_>,
) -> Result<ChainPoint, BridgeError> {
    let mut budget = cx.budget();
    let mut best: Option<(f64, usize, f64)> = None;
    for (i, &e) in side.chain.iter().enumerate() {
        let c = edge_closest_point(side.body, e, p, &mut budget, cx.stop)
            .map_err(|e| BridgeError::Seam(Box::new(e)))?;
        if best.is_none_or(|(d, ..)| c.distance.mm() < d) {
            best = Some((c.distance.mm(), i, c.parameter));
        }
    }
    let (_, edge, t) = best.ok_or(BridgeError::Coincide)?;
    Ok(line.on_edge(edge, t)?)
}

/// The point `share` of the chain's whole length on from where it starts, the way it runs, as it
/// stands ([`settle`] puts it on a vertex beside it).
fn shared(line: &ChainLine<'_>, way: Way, share: f64) -> Result<ChainPoint, BridgeError> {
    let d = line.length() * share;
    let s = way.from.along() + if way.backwards { -d } else { d };
    Ok(line.exactly(s)?)
}

/// The corners of a chain in the order a way runs over them, from where it starts.
fn in_order(line: &ChainLine<'_>, way: Way, corners: &[ChainPoint]) -> Vec<ChainPoint> {
    let on = |c: &ChainPoint| {
        if *c == way.from {
            0.0
        } else {
            line.between(&way.from, c, way.backwards)
        }
    };
    let mut out = corners.to_vec();
    out.sort_by(|x, y| on(x).total_cmp(&on(y)));
    out
}

/// How many pairs of corners a unit of the budget reads: a pair is one distance and one
/// comparison, some nanoseconds against a unit's microsecond ([`Budget`]).
const PAIRS_A_UNIT: usize = 128;

/// Which of `many` each of `few` pairs with, in order, at the least summed distance; with
/// `first`, the first of `few` with the first of `many`. As many of each pair one to one.
///
/// # Errors
///
/// [`BridgeError::Exhausted`] and [`BridgeError::Stopped`], both asked before any of the work, the stop
/// again a row.
fn matched(
    few: &[ChainPoint],
    many: &[ChainPoint],
    first: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Vec<usize>), BridgeError> {
    stop.check()?;
    let equal = few.len() == many.len();
    let pairs = if equal {
        few.len()
    } else {
        few.len().saturating_mul(many.len())
    };
    budget.charge(u64::try_from(pairs.div_ceil(PAIRS_A_UNIT)).unwrap_or(u64::MAX))?;
    if equal {
        let sum = (few.iter().zip(many))
            .map(|(a, b)| a.point().distance(b.point()))
            .sum();
        return Ok((sum, (0..few.len()).collect()));
    }
    // costs[j]: the least sum for the `few` read so far with the last of them on many[j];
    // partners: for each of `few`, the partner of the one before it at that sum
    let mut costs: Vec<f64> = Vec::new();
    let mut partners: Vec<Vec<usize>> = Vec::with_capacity(few.len());
    for (i, a) in few.iter().enumerate() {
        stop.check()?;
        // the least of the row before over the places before `j`, the first of equals
        let mut least = (f64::INFINITY, 0);
        let mut before = Vec::with_capacity(many.len());
        let mut row = Vec::with_capacity(many.len());
        for (j, b) in many.iter().enumerate() {
            let (cost, k) = match i {
                0 if first && j > 0 => (f64::INFINITY, 0),
                0 => (0.0, 0),
                _ => least,
            };
            row.push(cost + a.point().distance(b.point()));
            before.push(k);
            if let Some(&c) = costs.get(j)
                && c < least.0
            {
                least = (c, j);
            }
        }
        costs = row;
        partners.push(before);
    }
    let (cost, mut j) = costs
        .iter()
        .enumerate()
        .map(|(j, &c)| (c, j))
        .min_by(|x, y| x.0.total_cmp(&y.0))
        .unwrap_or((0.0, 0));
    let mut out = Vec::with_capacity(few.len());
    for before in partners.iter().rev() {
        out.push(j);
        j = before.get(j).copied().unwrap_or(0);
    }
    out.reverse();
    Ok((cost, out))
}

fn nearest(points: &[ChainPoint], p: Point3) -> Option<usize> {
    points
        .iter()
        .enumerate()
        .min_by(|(_, x), (_, y)| x.point().distance(p).total_cmp(&y.point().distance(p)))
        .map(|(i, _)| i)
}

/// Puts each cut's point that is no corner on the chain's vertex within the zone of it, except
/// where a cut next to it stands at that vertex too: two places apart are not made one, so each
/// keeps its own.
fn settle(lines: [&ChainLine<'_>; 2], cuts: &mut [Cut]) -> Result<(), BridgeError> {
    let n = cuts.len();
    for (i, line) in lines.into_iter().enumerate() {
        let set = cuts
            .iter()
            .map(|c| {
                let at = *of(&c.at, i);
                Ok(if *of(&c.corner, i) {
                    at
                } else {
                    line.settled(at)?
                })
            })
            .collect::<Result<Vec<_>, BridgeError>>()?;
        for (k, (cut, vertex)) in cuts.iter_mut().zip(&set).enumerate() {
            let round = |edge: usize| line.closed().then_some(edge);
            let before = k.checked_sub(1).or_else(|| round(n - 1));
            let after = if k + 1 < n { Some(k + 1) } else { round(0) };
            let shared = [before, after]
                .into_iter()
                .flatten()
                .any(|o| o != k && set.get(o) == Some(vertex));
            if !shared {
                let [first, second] = &mut cut.at;
                *(if i == 0 { first } else { second }) = *vertex;
            }
        }
    }
    Ok(())
}

/// Checks that the cuts' runs cover each chain once: measured from the first cut the way the
/// blend runs, each stands more than the zone past the one before, and round a ring the first
/// again more than the zone past the last. Only the sole cut of a ring runs the whole way round
/// to itself.
fn once_round(
    lines: [&ChainLine<'_>; 2],
    backwards: [bool; 2],
    cuts: &[Cut],
    zone: f64,
) -> Result<(), BridgeError> {
    let n = cuts.len();
    let Some(first) = cuts.first() else {
        return Err(BridgeError::Coincide);
    };
    for (i, line) in lines.into_iter().enumerate() {
        let way =
            |from: &Cut, to: &Cut| line.between(of(&from.at, i), of(&to.at, i), *of(&backwards, i));
        let mut from = (first, 0.0);
        let ring = line.closed().then_some((first, line.length()));
        for to in (cuts.iter().skip(1).map(|c| (c, way(first, c)))).chain(ring) {
            let run = way(from.0, to.0);
            // two cuts a whole turn apart are as close as two at one place
            let apart = if line.closed() && n > 1 {
                run.min(line.length() - run)
            } else {
                run
            };
            if apart <= zone || to.1 - from.1 <= zone {
                return Err(BridgeError::ShortRun {
                    side: i,
                    at: of(&from.0.at, i).point(),
                    length: Length::from_mm(apart),
                });
            }
            from = to;
        }
    }
    Ok(())
}

/// Two chains' corners in the order the blend runs over them, and which pair, as places in each.
type Paired = ([Vec<ChainPoint>; 2], Vec<[usize; 2]>);

/// Where the blend's faces end: at every corner of either chain, in order, with the partner of
/// each on the other chain. Corners pair in order; where one chain turns more of them than the
/// other, those left over stand against the point at the same share of the way between the
/// paired ones either side. An open blend's two ends are its first and last cuts. A ring with
/// no corner on either chain has one cut, where its one face starts.
fn cuts(
    lines: [&ChainLine<'_>; 2],
    sides: [&ChainSide<'_>; 2],
    samples: usize,
    cx: &Cx<'_>,
) -> Result<([bool; 2], Vec<Cut>), BridgeError> {
    let [a, b] = lines;
    let closed = a.closed();
    let corners = [a.corners()?, b.corners()?];
    let seams = [
        sides[0]
            .seam
            .map(|p| foot(a, sides[0], p, cx))
            .transpose()?,
        sides[1]
            .seam
            .map(|p| foot(b, sides[1], p, cx))
            .transpose()?,
    ];
    if !closed {
        // an open chain runs from the end its seam is nearer
        let from_end = |line: &ChainLine<'_>, at: ChainPoint| at.along() > 0.5 * line.length();
        let way = |line: &ChainLine<'_>, backwards: bool| -> Result<Way, BridgeError> {
            let from = if backwards {
                line.end()?
            } else {
                line.start()?
            };
            Ok(Way { from, backwards })
        };
        let wa = way(a, seams[0].is_some_and(|s| from_end(a, s)))?;
        let wb = if let Some(s) = seams[1] {
            way(b, from_end(b, s))?
        } else {
            let stations = a.even(wa, samples)?;
            let cost = |w: Way| -> Result<f64, BridgeError> {
                Ok(stations
                    .iter()
                    .zip(b.even(w, samples)?)
                    .map(|(p, q)| p.0.distance(q.0))
                    .sum())
            };
            let (on, back) = (way(b, false)?, way(b, true)?);
            if cost(back)? < cost(on)? { back } else { on }
        };
        let ends = |line: &ChainLine<'_>, w: Way| -> Result<[ChainPoint; 2], BridgeError> {
            let (s, e) = (line.start()?, line.end()?);
            Ok(if w.backwards { [e, s] } else { [s, e] })
        };
        let (ea, eb) = (ends(a, wa)?, ends(b, wb)?);
        let ordered = [in_order(a, wa, &corners[0]), in_order(b, wb, &corners[1])];
        let pairs = pairs_of(&ordered, false, &mut cx.budget(), cx.stop)?.1;
        let mut out = vec![Cut {
            at: [ea[0], eb[0]],
            corner: [false; 2],
        }];
        let mut before = [None; 2];
        for p in pairs {
            let at = [ordered[0].get(p[0]), ordered[1].get(p[1])];
            let (Some(&x), Some(&y)) = (at[0], at[1]) else {
                return Err(BridgeError::Coincide);
            };
            between_pairs(
                lines,
                [wa, wb],
                &ordered,
                before,
                p.map(Some),
                [x, y],
                &mut out,
            )?;
            out.push(Cut {
                at: [x, y],
                corner: [true; 2],
            });
            before = p.map(Some);
        }
        between_pairs(
            lines,
            [wa, wb],
            &ordered,
            before,
            [None; 2],
            [ea[1], eb[1]],
            &mut out,
        )?;
        out.push(Cut {
            at: [ea[1], eb[1]],
            corner: [false; 2],
        });
        return Ok(([wa.backwards, wb.backwards], out));
    }
    let start = a.start()?;
    let wa = Way {
        from: seams[0].unwrap_or(start),
        backwards: false,
    };
    let stations = a.even(wa, samples)?;
    let from = b.start()?;
    let on = Way {
        from,
        backwards: false,
    };
    let sure = rings_run_against(&stations, &b.even(on, samples)?);
    let ways: &[bool] = match sure {
        Some(false) => &[false],
        Some(true) => &[true],
        None => &[false, true],
    };
    if corners.iter().any(Vec::is_empty) {
        // no corner to pair: the rings run from one pair of points, each as long as it is
        let wb = match (seams[1], sure) {
            (Some(from), Some(backwards)) => Way { from, backwards },
            (seam, _) => {
                let w = b.nearest_start(&stations, ways)?;
                Way {
                    from: seam.unwrap_or(w.from),
                    ..w
                }
            }
        };
        let back = [false, wb.backwards];
        let w = [wa, wb];
        let mut out = Vec::new();
        for (i, own) in corners.iter().enumerate() {
            let (line, way, other, partner) = (
                *of(&lines, i),
                *of(&w, i),
                *of(&lines, 1 - i),
                *of(&w, 1 - i),
            );
            for c in in_order(line, way, own) {
                let share = if c == way.from {
                    0.0
                } else {
                    line.between(&way.from, &c, way.backwards) / line.length()
                };
                let q = shared(other, partner, share)?;
                out.push(Cut {
                    at: if i == 0 { [c, q] } else { [q, c] },
                    corner: [i == 0, i == 1],
                });
            }
        }
        if out.is_empty() {
            out.push(Cut {
                at: [wa.from, wb.from],
                corner: [false; 2],
            });
        }
        return Ok((back, out));
    }
    // the first chain's faces start at its corner nearest its pick, or its first
    let first = sides[0]
        .seam
        .and_then(|p| nearest(&corners[0], p))
        .and_then(|i| corners[0].get(i).copied())
        .or_else(|| corners[0].first().copied())
        .ok_or(BridgeError::Coincide)?;
    let wa = Way {
        from: first,
        backwards: false,
    };
    let ca = in_order(a, wa, &corners[0]);
    // one budget for every turn of the order
    let mut budget = cx.budget();
    let mut best: Option<(f64, Way, Paired)> = None;
    for &backwards in ways {
        let picked = sides[1].seam.and_then(|p| nearest(&corners[1], p));
        // a pick on the second chain pairs its corner with the first chain's start; otherwise
        // every turn of the corners' order is tried. The fewer keep their order from a start
        // and the more are turned past it.
        let turned = |line: &ChainLine<'_>, all: &[ChainPoint], back: bool, i: usize| {
            all.get(i).map(|&from| {
                let w = Way {
                    from,
                    backwards: back,
                };
                (w, in_order(line, w, all))
            })
        };
        let starts: Vec<(usize, usize)> = match picked {
            Some(j) => vec![(0, j)],
            None if ca.len() <= corners[1].len() => (0..corners[1].len()).map(|j| (0, j)).collect(),
            None => (0..ca.len()).map(|i| (i, 0)).collect(),
        };
        for (i, j) in starts {
            let (Some((_, oa)), Some((wb, ob))) = (
                turned(a, &ca, false, i),
                turned(b, &corners[1], backwards, j),
            ) else {
                continue;
            };
            let ordered = [oa, ob];
            let (cost, pairs) = pairs_of(&ordered, true, &mut budget, cx.stop)?;
            // a tie, within the zone, keeps the first
            if best
                .as_ref()
                .is_none_or(|(c, ..)| cost < c - cx.doc.resolution().zone().mm())
            {
                best = Some((cost, wb, (ordered, pairs)));
            }
        }
    }
    let (_, wb, (ordered, pairs)) = best.ok_or(BridgeError::Coincide)?;
    let mut out = Vec::new();
    let place = |p: [usize; 2]| -> Result<[ChainPoint; 2], BridgeError> {
        match (ordered[0].get(p[0]), ordered[1].get(p[1])) {
            (Some(&x), Some(&y)) => Ok([x, y]),
            _ => Err(BridgeError::Coincide),
        }
    };
    let home = pairs.first().copied().ok_or(BridgeError::Coincide)?;
    for (k, &p) in pairs.iter().enumerate() {
        out.push(Cut {
            at: place(p)?,
            corner: [true; 2],
        });
        let (to, next) = match pairs.get(k + 1) {
            Some(&n) => (place(n)?, n.map(Some)),
            None => (place(home)?, [None; 2]),
        };
        between_pairs(lines, [wa, wb], &ordered, p.map(Some), next, to, &mut out)?;
    }
    if let Some(i) = out.iter().position(|c| c.at[0] == first) {
        out.rotate_left(i);
    }
    Ok(([false, wb.backwards], out))
}

/// The corners of two chains paired in order, all of the chain with fewer, as places in each
/// ([`matched`]).
fn pairs_of(
    ordered: &[Vec<ChainPoint>; 2],
    first: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, Vec<[usize; 2]>), BridgeError> {
    let [a, b] = ordered;
    Ok(if a.len() <= b.len() {
        let (c, m) = matched(a, b, first, budget, stop)?;
        (c, m.into_iter().enumerate().map(|(i, j)| [i, j]).collect())
    } else {
        let (c, m) = matched(b, a, first, budget, stop)?;
        (c, m.into_iter().enumerate().map(|(j, i)| [i, j]).collect())
    })
}

/// The cuts at the corners left over between two paired places: `before` and `next` the pairs
/// either side (`None`: the chain's end, or round a ring its first pair again), the last cut
/// of `out` being the one before and `to` the points after.
fn between_pairs(
    lines: [&ChainLine<'_>; 2],
    ways: [Way; 2],
    ordered: &[Vec<ChainPoint>; 2],
    before: [Option<usize>; 2],
    next: [Option<usize>; 2],
    to: [ChainPoint; 2],
    out: &mut Vec<Cut>,
) -> Result<(), BridgeError> {
    let from = out.last().ok_or(BridgeError::Coincide)?.at;
    for i in 0..2 {
        let (line, way) = (*of(&lines, i), *of(&ways, i));
        let other = *of(&lines, 1 - i);
        let whole = line.between(of(&from, i), of(&to, i), way.backwards);
        let theirs = other.between(of(&from, 1 - i), of(&to, 1 - i), of(&ways, 1 - i).backwards);
        let skip = of(&before, i).map_or(0, |k| k + 1);
        let stop = of(&next, i).unwrap_or_else(|| of(ordered, i).len());
        for &c in of(ordered, i).iter().take(stop).skip(skip) {
            let share = line.between(of(&from, i), &c, way.backwards) / whole;
            let q = shared(
                other,
                Way {
                    from: *of(&from, 1 - i),
                    backwards: of(&ways, 1 - i).backwards,
                },
                share * theirs / other.length(),
            )?;
            out.push(Cut {
                at: if i == 0 { [c, q] } else { [q, c] },
                corner: [i == 0, i == 1],
            });
        }
    }
    Ok(())
}

/// A blend between two chains of edges of two bodies (the pin's `blend_between`): each side
/// leaves the face its chain bounds, repeating that face up to its requested continuity, and
/// the two sides blend station to station. Each side leaves its face square to the chain, on
/// the side towards the other chain's middle ([`Leave::Across`]: one side for the whole chain,
/// also where a long rim turns away from that middle), so the
/// blend carries the face on past its edge and its ends meet faces that run square to the
/// chains without a corner; a side given an `align` point leaves towards it instead, projected
/// into the face ([`Leave::Along`]). The support face's tangent plane must hold at
/// least [`MIN_IN_PLANE`] of the direction towards the other chain (or the `align` point): one
/// face that bounds the whole chain and does, or each edge's own that holds most of it.
/// Without an `align` point, the face of a chain that runs once round a free boundary of it (a
/// ring's edge) needs no minimum projection, so the other chain's middle may be right above its
/// own (row PF11492).
///
/// **Corners.** The blend is one face between two chains that turn no corner (a run of tangent
/// lines and arcs, a round rim), closed along closed chains without a crease at its seam
/// ([`scx_make::section_blend_closed`]). At every corner of either chain it breaks into
/// another face, each a blend over its own run with a station exactly at the corner
/// (rows PF3349, PF7323). The corners pair in order; one with no partner stands against a point
/// at the same share of the way on the other chain, where the faces meet without a crease on
/// that side ([`BetweenFace::ends`]); that point is the other chain's vertex where one lies
/// within the zone of it and no other face ends there. The faces cover each chain once: two that
/// would end within the zone of each other on one are refused before anything is fitted
/// ([`BridgeError::ShortRun`]). Two neighbours share the edge that leaves the corner:
/// along the line both support faces continue in, or the mitre of the two edges' own
/// directions where the support is one plane ([`ChainLine::corner`]); a corner with no such
/// direction is refused by name ([`BridgeError::ChainCorner`]). The pin fits one cubic past the
/// corners, which strays from the edges beside each (by 0.33 mm round a 40 mm square at its
/// 41 stations), and
/// closes the difference by sewing within it.
///
/// **Pairing.** A closed chain does not blend to an open one. Two rings run the same way round
/// by their area vectors, or the nearer way where those stand almost at right angles. With no
/// corner on either they start at the [`ChainSide::seam`] points' feet, a station there; a side
/// with none starts at its chain's start, the second where the stations stand closest to the
/// first's (moved between its own stations, as the pin moves it). Where only one ring turns
/// corners its faces still end at them, so the two starts say which point of the smooth ring
/// goes with which of the other, and need not be stations themselves. With corners on both, a
/// picked point says only which corner is meant, and otherwise the pairing of least summed
/// distance is taken. An open chain runs from the end its seam is nearer.
///
/// **Stations** are even in arc length along each run, the caller's count shared out by length
/// with at least five a run. The blend passes through its stations only, so between them its
/// boundaries stray from a curved chain (a rim of radius 25 at the pin's 41 stations by 2 to 5
/// zones). Where a face's certified gap ([`boundary_gap`]) is past the document's zone, its
/// stations are refined before the blend is given back (as a tessellation refines to its stated
/// bound): their spacing is divided by the fourth root of the gap over the zone, rounded up,
/// since a cubic fit through even stations strays as the fourth power of their spacing; each
/// step is decided by the certified gap of the blend it read, up to [`BETWEEN_STATIONS`]'s most
/// (row PF3068). Where a chain's curvature jumps inside a run ([`ChainLine::jumps`]: a line runs
/// smoothly into an arc, #2637), that place is a station of both sides, the surface has a double
/// knot there ([`scx_make::section_blend_held`]), and the stretches between such places have
/// their own even stations, each refined where its own border is past the zone; a run without one
/// keeps the stations it had. A gap still past the zone there, or undecided at it, is given back in
/// [`Between::gap`] with the blend, as the pin gives its blend at its count; [`stitch_blend`]
/// refuses to sew it. The pin keeps its count and sews within the gap it samples.
///
/// # Errors
///
/// [`BridgeError`]: the stations count, `align` and `seam`, chains of different closure, the
/// chains' frames, a face with no run on one chain, a corner no blend leaves, a pairing stopped
/// or out of budget, the blend's and the sheet's refusals, and
/// [`boundary_gap`]'s.
pub fn blend_between(
    a: &ChainSide<'_>,
    b: &ChainSide<'_>,
    crown: [f64; 2],
    samples: usize,
    cx: &mut Cx<'_>,
) -> Result<Between, BridgeError> {
    if !BETWEEN_STATIONS.contains(&samples) {
        return Err(BridgeError::BetweenStations(samples));
    }
    for p in [a.align, a.seam, b.align, b.seam].into_iter().flatten() {
        if !point_ok(p) {
            return Err(BridgeError::AlignSeam);
        }
    }
    let (line_a, line_b) = chain_lines(a, b, samples, cx)?;
    let (lines, sides) = ([&line_a, &line_b], [a, b]);
    let closed = line_a.closed();
    let (backwards, mut cuts) = cuts(lines, sides, samples, cx)?;
    settle(lines, &mut cuts)?;
    once_round(lines, backwards, &cuts, cx.doc.resolution().zone().mm())?;
    let round = closed && cuts.iter().all(|c| c.corner == [false; 2]);
    let mut budget = cx.budget();
    let jumps = [
        line_a.jumps(&mut budget, cx.stop)?,
        line_b.jumps(&mut budget, cx.stop)?,
    ];
    let leaves = cuts
        .iter()
        .map(|c| corner_leaves(lines, sides, c, cx))
        .collect::<Result<Vec<_>, _>>()?;
    let mut runs: Vec<(usize, usize)> = (1..cuts.len()).map(|k| (k - 1, k)).collect();
    if closed {
        runs.push((cuts.len() - 1, 0));
    }
    let mut faces = Vec::with_capacity(runs.len());
    for (from, to) in runs {
        let (Some(c0), Some(c1), Some(l0), Some(l1)) = (
            cuts.get(from),
            cuts.get(to),
            leaves.get(from),
            leaves.get(to),
        ) else {
            return Err(BridgeError::Coincide);
        };
        let end = |c: &Cut, i: usize| match (round, c.corner) {
            (true, _) => FaceEnd::Round,
            (_, [false, false]) => FaceEnd::ChainEnd,
            (_, corner) if *of(&corner, i) => FaceEnd::Corner,
            _ => FaceEnd::Smooth,
        };
        let run = Run {
            lines,
            backwards,
            from: c0.at,
            to: c1.at,
            leaves: [
                [l0[0].as_ref(), l1[0].as_ref()],
                [l0[1].as_ref(), l1[1].as_ref()],
            ],
            round,
            jumps: [&jumps[0], &jumps[1]],
        };
        let ends = [[end(c0, 0), end(c1, 0)], [end(c0, 1), end(c1, 1)]];
        faces.push(run.face([a.order, b.order], crown, samples, ends, cx)?);
    }
    let worst = faces.iter().fold((0.0_f64, 0.0_f64), |w, f| {
        (w.0.max(f.gap.lower()), w.1.max(f.gap.upper()))
    });
    Ok(Between {
        faces,
        closed,
        gap: Bracket::new(worst.0, worst.1).ok_or(BridgeError::Coincide)?,
    })
}

/// The two chains read by arc length, each leaving towards the other's middle or its own
/// `align` point.
fn chain_lines<'b>(
    a: &ChainSide<'b>,
    b: &ChainSide<'b>,
    samples: usize,
    cx: &Cx<'_>,
) -> Result<(ChainLine<'b>, ChainLine<'b>), BridgeError> {
    // the chains' own points, for their closure and middles: the leave directions need them
    // before the frames can be read
    let (pa, closed) = chain_points(a.body, a.chain, samples)?;
    let (pb, closed_b) = chain_points(b.body, b.chain, samples)?;
    if closed != closed_b {
        return Err(BridgeError::ClosedOpen);
    }
    let (ma, mb) = (
        middle(&pa, closed).ok_or(BridgeError::Coincide)?,
        middle(&pb, closed).ok_or(BridgeError::Coincide)?,
    );
    // one budget for the two sides: they are chosen in one step
    let mut budget = cx.budget();
    let mut line = |s: &ChainSide<'b>, own: Point3, other: Point3| {
        // the pin's `Leave::Along` for an aligned side, `Leave::Across` otherwise
        let (to, how, none) = match s.align {
            Some(p) => (p, Leave::Along, BridgeError::AlignSeam),
            None => (other, Leave::Across, BridgeError::Coincide),
        };
        let toward = (to - own).normalized().map(Vec3::from).ok_or(none)?;
        let res = cx.doc.resolution();
        ChainLine::new(
            s.body,
            s.chain,
            closed,
            toward,
            how,
            MIN_IN_PLANE,
            s.order,
            res,
            &mut budget,
            cx.stop,
        )
        .map_err(BridgeError::Frames)
    };
    Ok((line(a, ma, mb)?, line(b, mb, ma)?))
}

/// How the blend leaves each chain at a cut that is a corner of it.
fn corner_leaves(
    lines: [&ChainLine<'_>; 2],
    sides: [&ChainSide<'_>; 2],
    cut: &Cut,
    cx: &Cx<'_>,
) -> Result<[Option<CornerLeave>; 2], BridgeError> {
    let zone = cx.doc.resolution().zone().mm();
    let chord = cut.at[0].point().distance(cut.at[1].point());
    let mut out = [None; 2];
    for (i, leave) in out.iter_mut().enumerate() {
        // a side held in position only takes no direction there
        if !*of(&cut.corner, i) || of(&sides, i).order == EndOrder::G0 {
            continue;
        }
        let at = of(&cut.at, i);
        let refuse = |fault: CornerFault| BridgeError::ChainCorner {
            side: i,
            edges: of(&lines, i).edges_at(at),
            at: at.point(),
            fault,
        };
        let c = of(&lines, i)
            .corner(at, MIN_IN_PLANE)?
            .ok_or_else(|| refuse(CornerFault::NoDirection))?;
        // two curves whose curvatures (changes of curvature) differ part by the difference
        // times the length squared over 2 (cubed over 6), over the blend's own reach here
        let held = of(&sides, i).order.conditions();
        let part = [
            c.apart[0] * chord * chord / 2.0,
            c.apart[1] * chord * chord * chord / 6.0,
        ];
        if part.iter().take(held - 2).any(|&d| d > zone) {
            return Err(refuse(CornerFault::Curvature));
        }
        *leave = Some(c);
    }
    Ok(out)
}

/// One face's run of the two chains.
struct Run<'r, 'b> {
    lines: [&'r ChainLine<'b>; 2],
    backwards: [bool; 2],
    from: [ChainPoint; 2],
    to: [ChainPoint; 2],
    /// Each chain's leave at the run's two ends, where they are corners.
    leaves: [[Option<&'r CornerLeave>; 2]; 2],
    /// Whether the run is the whole of two rings that turn no corner.
    round: bool,
    /// Each chain's places where its curvature jumps.
    jumps: [&'r [ChainPoint]; 2],
}

/// The spans every stretch between two jumps of curvature starts with at least: a quarter turn in
/// four spans strays from its arc by about a millionth of the radius.
const STRETCH_SPANS: usize = 4;

/// The stations of a run in stretches between the places where a chain's curvature jumps.
struct Stretches {
    /// The places, as shares of the run: 0, those inside, and 1.
    ends: Vec<f64>,
    /// The spans each stretch asks for.
    want: Vec<usize>,
    /// The spans each has: what it asks for, the largest cut to one size where they are more
    /// than `most` together.
    spans: Vec<usize>,
    most: usize,
}

impl Stretches {
    /// `None` where there are more stretches than spans to give.
    fn new(ends: Vec<f64>, spans: usize, most: usize) -> Option<Self> {
        let count = ends.len().checked_sub(1)?;
        let least = STRETCH_SPANS.min(most.checked_div(count)?);
        if least == 0 {
            return None;
        }
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let want = ends
            .windows(2)
            .map(|w| match w {
                [a, b] => (((b - a) * spans as f64).round() as usize).max(least),
                _ => least,
            })
            .collect();
        let mut out = Self {
            ends,
            want,
            spans: Vec::new(),
            most,
        };
        out.share_out();
        Some(out)
    }

    fn share_out(&mut self) {
        let mut cap = self.want.iter().copied().max().unwrap_or(1).min(self.most);
        let at = |cap: usize| self.want.iter().map(move |&w| w.min(cap));
        while cap > 1 && at(cap).sum::<usize>() > self.most {
            cap -= 1;
        }
        self.spans = at(cap).collect();
    }

    /// Asks for `split` times the spans in the stretches that hold one of `past`, or in all where
    /// it is empty: whether any stretch gets more.
    fn refine(&mut self, past: &[f64], split: usize) -> bool {
        let before = self.spans.clone();
        for (w, want) in self.ends.windows(2).zip(&mut self.want) {
            let holds = |v: &f64| matches!(w, [a, b] if a <= v && v <= b);
            if past.is_empty() || past.iter().any(holds) {
                *want = want.saturating_mul(split).min(self.most);
            }
        }
        self.share_out();
        self.spans.iter().zip(&before).any(|(now, was)| now > was)
    }

    /// The stations' shares of the run, and the numbers of those at the stretches' ends.
    fn stations(&self) -> (Vec<f64>, Vec<usize>) {
        let (mut at, mut held) = (vec![0.0], vec![0]);
        for (w, &spans) in self.ends.windows(2).zip(&self.spans) {
            let &[a, b] = w else { continue };
            #[allow(clippy::cast_precision_loss)] // a count of spans
            at.extend((1..spans).map(|k| a + (b - a) * (k as f64 / spans as f64)));
            at.push(b);
            held.push(at.len() - 1);
        }
        (at, held)
    }
}

impl Run<'_, '_> {
    /// The places where either chain's curvature jumps, as shares of the run with its two ends, or
    /// `None` where there are none. Places the two chains have within the zone of each other are
    /// one, half way between them: no station can lie between.
    fn stretches(&self, zone: f64) -> Option<Vec<f64>> {
        let (mut inside, mut any, mut longest) = (Vec::new(), false, 0.0_f64);
        for i in 0..2 {
            let (line, from) = (*of(&self.lines, i), of(&self.from, i));
            let backwards = *of(&self.backwards, i);
            let length = line.between(from, of(&self.to, i), backwards);
            longest = longest.max(length);
            for at in *of(&self.jumps, i) {
                let way = line.between(from, at, backwards);
                if way > zone && way < length - zone {
                    inside.push(way / length);
                } else {
                    // at the ends of a run its faces' edges stand, or round a ring its seam
                    any |= self.round;
                }
            }
        }
        if inside.is_empty() && !any {
            return None;
        }
        inside.sort_by(f64::total_cmp);
        let mut out = vec![0.0];
        let mut left = inside.as_slice();
        while let Some(&first) = left.first() {
            let count = left.partition_point(|&s| (s - first) * longest <= zone);
            let (one, rest) = left.split_at(count);
            out.push(0.5 * (first + one.last().copied().unwrap_or(first)));
            left = rest;
        }
        out.push(1.0);
        Some(out)
    }

    /// The blend over this run, its stations refined until its certified gap is not past the
    /// zone.
    fn face(
        &self,
        orders: [EndOrder; 2],
        crown: [f64; 2],
        samples: usize,
        ends: [[FaceEnd; 2]; 2],
        cx: &mut Cx<'_>,
    ) -> Result<BetweenFace, BridgeError> {
        let zone = cx.doc.resolution().zone().mm();
        let (least, most) = (*BETWEEN_STATIONS.start(), *BETWEEN_STATIONS.end());
        let mut share = 0.0_f64;
        let mut pieces = [Vec::new(), Vec::new()];
        for (i, out) in pieces.iter_mut().enumerate() {
            let line = *of(&self.lines, i);
            let length = line.between(of(&self.from, i), of(&self.to, i), *of(&self.backwards, i));
            share = share.max(length / line.length());
            *out = line.pieces(of(&self.from, i), of(&self.to, i), *of(&self.backwards, i))?;
        }
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let mut stations = (((samples - 1) as f64 * share).round() as usize + 1).clamp(least, most);
        let runs: [Vec<(&Curve, Extent1d)>; 2] = [0, 1].map(|i| {
            of(&pieces, i)
                .iter()
                .map(|&(_, c, over)| (c, over))
                .collect()
        });
        let places = of(&self.jumps, 0).len() + of(&self.jumps, 1).len();
        cx.stop.check()?;
        cx.budget().charge(1 + (places / PAIRS_A_UNIT) as u64)?;
        let mut stretches =
            (self.stretches(zone)).and_then(|ends| Stretches::new(ends, stations - 1, most - 1));
        loop {
            let held = stretches.as_ref().map(Stretches::stations);
            let read = |i: usize| {
                let (line, from, to) = (of(&self.lines, i), of(&self.from, i), of(&self.to, i));
                let (backwards, leaves) = (*of(&self.backwards, i), *of(&self.leaves, i));
                match &held {
                    Some((at, _)) => line.frames_at(from, to, backwards, at, leaves),
                    None => line.frames(from, to, backwards, stations, leaves),
                }
            };
            let sections = [read(0)?, read(1)?];
            let blended = if let Some((at, held)) = &held {
                stations = at.len();
                let places: Vec<f64> = held.iter().filter_map(|&k| at.get(k).copied()).collect();
                let slopes = [self.slopes(0, &places)?, self.slopes(1, &places)?];
                let along = HeldStations {
                    at,
                    held,
                    slopes: &slopes,
                    ring: self.round,
                };
                section_blend_held(&sections, orders, crown, along)?
            } else if self.round {
                section_blend_closed(&sections, orders, crown)?
            } else {
                section_blend(&sections, orders, crown)?
            };
            let (gap, past) = rows_gap(&runs, &blended.surface, cx)?;
            // decided within the zone; or past it at the most stations, or within `NEAR` of the
            // zone undecided: the blend as it stands, its gap recorded ([`stitch_blend`]
            // refuses to sew it)
            let more = if gap.exceeds(zone) == Some(true) {
                // perf: a blend refined past its stations is fitted and its gap read again (SD393)
                // A fit of degree p through even stations strays as the (p + 1)th power of their
                // spacing, so the spacing is divided by the (p + 1)th root of how far past the zone
                // the gap is at least, rounded up. The gap is decided past the zone, so the root is
                // past 1 and its ceiling at least 2, except where it rounds to 1 for a gap within an
                // ulp or so of the zone: at least halved, so every step takes more stations.
                let p = blended.surface.degree(ParamAxis::V);
                #[allow(clippy::cast_precision_loss)]
                let root = scx_num::fmath::powf(gap.lower() / zone, 1.0 / (p + 1) as f64);
                #[allow(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    clippy::cast_precision_loss
                )]
                let split = root.ceil().clamp(2.0, most as f64) as usize;
                // a run's stations stay where they were, more between them; at the most the
                // count is clamped and they move (each blend is fitted afresh)
                match &mut stretches {
                    Some(s) => s.refine(&past, split),
                    None if stations >= most => false,
                    None => {
                        stations = ((stations - 1) * split + 1).min(most);
                        true
                    }
                }
            } else {
                false
            };
            if !more {
                let gap = if gap.exceeds(zone) == Some(true) {
                    stated_gap(&runs, &blended.surface, gap, cx)?
                } else {
                    gap
                };
                let edges = [0, 1].map(|i| {
                    let mut out: Vec<EdgeId> = Vec::new();
                    for &(e, ..) in of(&pieces, i) {
                        if !out.contains(&e) {
                            out.push(e);
                        }
                    }
                    out
                });
                return Ok(BetweenFace {
                    blend: sheet(blended, cx),
                    stations,
                    gap,
                    edges,
                    ends,
                });
            }
        }
    }
}

impl Run<'_, '_> {
    /// Chain `i`'s derivatives by the share of the run at `places`; round a ring the first and the
    /// last are one.
    fn slopes(&self, i: usize, places: &[f64]) -> Result<Vec<Vec3>, BridgeError> {
        let (from, to) = (of(&self.from, i), of(&self.to, i));
        let mut out = of(&self.lines, i).slopes(from, to, *of(&self.backwards, i), places)?;
        if self.round
            && let [first, .., last] = out.as_mut_slice()
        {
            let mean = (*first + *last) * 0.5;
            (*first, *last) = (mean, mean);
        }
        Ok(out)
    }
}

/// The points of an edge chain at `count` stations of even parameter along each edge in turn,
/// each edge run on from the one before (the first into the second), and whether the chain
/// closes: every vertex it touches is an end of two of its edges. A read for the chain's
/// closure and middle only; the frames are read by [`scx_make::section_frames`].
fn chain_points(
    body: &Brep,
    chain: &[EdgeId],
    count: usize,
) -> Result<(Vec<Point3>, bool), BridgeError> {
    let edge_of = |e: EdgeId| body.edge(e).ok_or(BridgeError::Coincide);
    let mut incidence: Vec<(scx_brep::VertexId, usize)> = Vec::new();
    let mut at: Option<scx_brep::VertexId> = None;
    let mut out = Vec::new();
    for &e in chain {
        let edge = edge_of(e)?;
        let [s, t] = edge.ends();
        for v in [s, t] {
            match incidence.iter_mut().find(|(w, _)| *w == v) {
                Some((_, n)) => *n += 1,
                None => incidence.push((v, 1)),
            }
        }
        let backwards = match at {
            Some(v) if v == s => false,
            Some(v) if v == t => true,
            Some(_) => return Err(BridgeError::Coincide),
            None => match chain.get(1) {
                Some(&next) => {
                    let [ns, nt] = edge_of(next)?.ends();
                    !(t == ns || t == nt)
                }
                None => false,
            },
        };
        at = Some(if backwards { s } else { t });
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Err(BridgeError::Coincide);
        };
        for k in 0..count {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / (count - 1) as f64;
            let f = if backwards { 1.0 - f } else { f };
            out.push(curve.point(interval.min() + (interval.max() - interval.min()) * f));
        }
    }
    let closed = incidence.iter().all(|&(_, n)| n == 2);
    Ok((out, closed))
}

/// The blend sewn to the two bodies it leaves, where their edges meet its boundaries (the
/// pin's `stitch` option of `blend_between`): the three gathered ([`scx_stitch::gather`]) and
/// sewn ([`scx_stitch::sew_within`]) within the blend's certified boundary gap to its chains
/// ([`Between::gap`], decided within the zone by [`blend_between`]), as the pin sews within
/// its `boundary_gap`. The pin pads its sampled gap (`gap * 1.05 + 1e-9`) since 257 samples
/// may miss its sup; the gap here is a certified bound both ways, so it is the reach as it
/// stands, and a real gap between the bodies is still left open. `want` [`Want::Solid`] closes
/// the three into a solid (two cylinders less their facing caps and the blend between their
/// rims).
///
/// # Errors
///
/// [`BridgeError::GapPastZone`] where [`Between::gap`] is not decided within the zone;
/// [`BridgeError::Make`] where `between` has no sheet; [`BridgeError::Stitch`].
pub fn stitch_blend(
    a: &ChainSide<'_>,
    b: &ChainSide<'_>,
    between: &Between,
    want: Want,
    cx: &mut Cx<'_>,
) -> Result<Brep, BridgeError> {
    let zone = cx.doc.resolution().zone().mm();
    if between.gap.exceeds(zone) != Some(false) {
        return Err(BridgeError::GapPastZone {
            gap: between.gap,
            stations: (between.faces.iter())
                .filter(|f| f.gap.exceeds(zone) != Some(false))
                .map(|f| f.stations)
                .max()
                .unwrap_or(0),
        });
    }
    let mut bodies = vec![a.body, b.body];
    for f in &between.faces {
        let made = f.blend.made.as_ref();
        bodies.push(&made.map_err(|e| BridgeError::Make(e.clone()))?.body);
    }
    let reach = Length::from_mm(between.gap.upper());
    let gathered = gather(&bodies, cx).map_err(BridgeError::Stitch)?;
    sew_within(&gathered.body, reach, want, cx)
        .map(|s| s.done.body)
        .map_err(BridgeError::Stitch)
}

/// How far a blend surface's two boundaries stray from the chains it was built on (the pin's
/// `boundary_gap`, there sampled at 257 points of each boundary row), both ways: chain `a`
/// against the surface's `u` low row and `b` against its high row ([`Blended`]'s boundary 0
/// and 1), the larger of the two, as a bracket. Each one-sided distance is
/// [`scx_surface::curve_curve_gap`], searched until it is decided against the document's zone
/// ([`Aim::near`]).
///
/// - Chain to row: each chain edge to the row; the largest over the edges.
/// - Row to chain: the row to its chain's one edge; for a chain of several edges, each of the
///   row's knot spans, split beside the edges' ends, to the nearest of the chain's edges. A span's distance to the union of
///   the edges is at most the least of its distances to each, so the upper bound is sound; its
///   lower bound is that of the chain's one edge, or zero for several.
///
/// # Errors
///
/// [`BridgeError::Coincide`] for a chain edge that is not a curve; [`BridgeError::Row`] where
/// a boundary row cannot be read; [`BridgeError::Gap`] when a distance cannot be bounded.
pub fn boundary_gap(
    a: &ChainSide<'_>,
    b: &ChainSide<'_>,
    surface: &NurbsSurface<3>,
    cx: &mut Cx<'_>,
) -> Result<Bracket, BridgeError> {
    let read = |side: &ChainSide<'_>| {
        side.chain
            .iter()
            .map(|&e| match side.body.edge(e).map(scx_brep::Edge::shape) {
                Some(EdgeShape::Curve { curve, interval }) => Ok((curve.clone(), *interval)),
                _ => Err(BridgeError::Coincide),
            })
            .collect::<Result<Vec<_>, _>>()
    };
    let chains = [read(a)?, read(b)?];
    let runs = [0, 1].map(|i| of(&chains, i).iter().map(|(c, over)| (c, *over)).collect());
    Ok(rows_gap(&runs, surface, cx)?.0)
}

/// [`boundary_gap`] to a run of each chain, as pieces of its edges' curves, and the places along
/// the rows, one in each part of them, that are not decided within the zone of a chain of several
/// pieces.
fn rows_gap(
    runs: &[Vec<(&Curve, Extent1d)>; 2],
    surface: &NurbsSurface<3>,
    cx: &mut Cx<'_>,
) -> Result<(Bracket, Vec<f64>), BridgeError> {
    let zone = cx.doc.resolution().zone().mm();
    let aim = Aim::near(zone);
    let mut budget = cx.budget();
    let stop = cx.stop;
    let (lo, hi) = surface.knot_vector(ParamAxis::U).ends();
    let mut worst = [0.0_f64; 2];
    let mut past = Vec::new();
    for (edges, u) in runs.iter().zip([lo, hi]) {
        let row = surface.iso(ParamAxis::U, u).map_err(BridgeError::Row)?;
        let knots = row.knots().to_vec();
        let row_over = row.domain();
        let row = Curve::Nurbs(std::sync::Arc::new(row));
        // the row's points nearest the pieces' ends: a span across one is split there, so each
        // part has one piece to lie on. Where they are put bounds nothing.
        let mut joints = Vec::new();
        if edges.len() > 1 {
            for (c, over) in edges {
                for t in [over.min(), over.max()] {
                    let foot = row
                        .invert_within(c.point(t), Some(&row_over), &mut budget, stop)
                        .map_err(BridgeError::Foot)?;
                    joints.push(row.foot_within(&row_over, c.point(t), foot).at);
                }
            }
        }
        let mut gap = |c: &Curve, over: &Extent1d, to: &Curve, to_over: &Extent1d| {
            curve_curve_gap(c, over, to, to_over, aim, &mut budget, stop).map_err(BridgeError::Gap)
        };
        // chain to row
        for &(c, ref over) in edges {
            let g = gap(c, over, &row, &row_over)?;
            worst = [worst[0].max(g.lower()), worst[1].max(g.upper())];
        }
        // row to chain
        if let &[(c, ref over)] = edges.as_slice() {
            let g = gap(&row, &row_over, c, over)?;
            worst = [worst[0].max(g.lower()), worst[1].max(g.upper())];
            continue;
        }
        let mut cuts: Vec<f64> = knots
            .into_iter()
            .chain(joints)
            .filter(|&k| k > row_over.min() && k < row_over.max())
            .collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        cuts.insert(0, row_over.min());
        cuts.push(row_over.max());
        for (&lo, &hi) in cuts.iter().zip(cuts.iter().skip(1)) {
            let span = Extent1d::new(lo, hi).ok_or(BridgeError::Coincide)?;
            let (mut least, mut within) = (f64::INFINITY, false);
            for &(c, ref over) in edges {
                let g = gap(&row, &span, c, over)?;
                least = least.min(g.upper());
                // decided within against one edge: within against their union
                within = g.exceeds(zone) == Some(false);
                if within {
                    break;
                }
            }
            worst[1] = worst[1].max(least);
            if !within {
                past.push(0.5 * (lo + hi));
            }
        }
    }
    let gap = Bracket::new(worst[0], worst[1]).ok_or(BridgeError::Coincide)?;
    Ok((gap, past))
}

/// `gap`, decided past the zone, as it is to be stated: the search that decided it stops there,
/// its upper bound as far as the whole curves are apart (1.99 mm for a gap of 7.5e-5). Each
/// chain's pieces are read against their row again, to a width of the gap's lower bound, and each
/// part of a row against the piece it is nearest.
fn stated_gap(
    runs: &[Vec<(&Curve, Extent1d)>; 2],
    surface: &NurbsSurface<3>,
    gap: Bracket,
    cx: &mut Cx<'_>,
) -> Result<Bracket, BridgeError> {
    // perf: about as long again as the searches that decided the gap, on a blend that is not sewn;
    // a width of half or a quarter took two to three times that
    let width = gap.lower();
    let mut budget = cx.budget();
    let stop = cx.stop;
    // a bracket the arithmetic cannot narrow further is a bound all the same
    let mut read = |c: &Curve, over: &Extent1d, to: &Curve, to_over: &Extent1d, aim: Aim| {
        match curve_curve_gap(c, over, to, to_over, aim, &mut budget, stop) {
            Err(GapError::Undecided {
                reached,
                why: Short::Precision,
            }) => Ok(reached),
            other => other.map_err(BridgeError::Gap),
        }
    };
    let (lo, hi) = surface.knot_vector(ParamAxis::U).ends();
    let mut worst = [gap.lower(), 0.0_f64];
    for (edges, u) in runs.iter().zip([lo, hi]) {
        let row = surface.iso(ParamAxis::U, u).map_err(BridgeError::Row)?;
        let row_over = row.domain();
        let mut cuts = vec![row_over.min()];
        cuts.extend(row.knot_vector().interior_breakpoints().map(|(k, _)| k));
        cuts.push(row_over.max());
        let row = Curve::Nurbs(std::sync::Arc::new(row));
        for &(c, ref over) in edges {
            let g = read(c, over, &row, &row_over, Aim::Width(width))?;
            worst = [worst[0].max(g.lower()), worst[1].max(g.upper())];
        }
        for (&lo, &hi) in cuts.iter().zip(cuts.iter().skip(1)) {
            let span = Extent1d::new(lo, hi).ok_or(BridgeError::Coincide)?;
            let allowance = worst[1];
            let mut nearest: Option<(f64, usize)> = None;
            for (k, &(c, ref over)) in edges.iter().enumerate() {
                let g = read(&row, &span, c, over, Aim::Decide { allowance, width })?;
                if g.upper() <= allowance + width {
                    nearest = None;
                    worst[1] = worst[1].max(g.upper());
                    break;
                }
                if nearest.is_none_or(|(d, _)| g.lower() < d) {
                    nearest = Some((g.lower(), k));
                }
            }
            if let Some(&(c, ref over)) = nearest.and_then(|(_, k)| edges.get(k)) {
                let g = read(&row, &span, c, over, Aim::Width(width))?;
                worst[1] = worst[1].max(g.upper());
            }
        }
    }
    Bracket::new(worst[0], worst[1].min(gap.upper())).ok_or(BridgeError::Coincide)
}

/// Where a curve of a boundary surface comes from.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum CurveSource {
    /// A curve over an interval of it (the pin's sketch segments, built by the caller).
    Side(PatchSide),
    /// Points followed smoothly through (a cubic through them, chord-length parameters).
    Points(Vec<Point3>),
    /// A single edge of a body, over its interval.
    Edge {
        /// The body.
        body: Brep,
        /// The edge.
        edge: EdgeId,
    },
    /// An edge chain of one or several edges (chained into one curve: `scx_make::chain_side`).
    Chain {
        /// The body.
        body: Brep,
        /// The edges.
        edges: Vec<EdgeId>,
    },
    /// A side collapsed to a point: the apex of a three-sided patch (two curves each way, one a
    /// point, make a Coons patch).
    Point(Point3),
}

/// A curve of a boundary surface: where it comes from and its continuity with the face beside
/// it (G1 and G2 for the first and last curve of a loft, an edge or a chain; G0 otherwise).
#[derive(Debug, Clone)]
pub struct BoundaryCurve {
    /// The curve's source.
    pub source: CurveSource,
    /// The continuity with the face beside it, for an edge.
    pub order: EndOrder,
    /// The tangent strength across it, for a curve held G1 or G2: a factor on the length of the
    /// surface's tangent across the curve ([`scx_make::AcrossFace::strength`]). `None` where
    /// none is given: the natural tangent, shortened where a surface through curves one way
    /// folds ([`BoundaryFace::shortened`]). One given, 1 too, is kept or refused. For a 1 saved
    /// before the two were told apart an application passes `None`; one that folded then changes.
    pub strength: Option<f64>,
}

/// Most points a curve through points follows; a longer list is resampled (the pin's
/// `sources::MAX_WIRE_POINTS`).
pub const MAX_WIRE_POINTS: usize = 400;

/// At most `max` points evenly along the polyline `pts` by arc length, its ends kept (the
/// pin's `sources::resample`).
fn resample(pts: &[Point3], max: usize) -> Vec<Point3> {
    if pts.len() <= max || max < 2 {
        return pts.to_vec();
    }
    let mut cum = Vec::with_capacity(pts.len());
    cum.push(0.0);
    let mut total = 0.0;
    for w in pts.windows(2) {
        if let [a, b] = w {
            total += a.distance(*b);
            cum.push(total);
        }
    }
    (0..max)
        .filter_map(|i| {
            let at = total * i as f64 / (max - 1) as f64;
            let j = cum
                .partition_point(|c| *c <= at)
                .saturating_sub(1)
                .min(pts.len().saturating_sub(2));
            let (c0, c1) = (*cum.get(j)?, *cum.get(j + 1)?);
            let w = if c1 > c0 {
                ((at - c0) / (c1 - c0)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let (p, q) = (*pts.get(j)?, *pts.get(j + 1)?);
            Some(p + (q - p) * w)
        })
        .collect()
}

fn side_of(k: usize, c: &BoundaryCurve, doc: Document) -> Result<PatchSide, BridgeError> {
    match &c.source {
        CurveSource::Side(s) => Ok(s.clone()),
        CurveSource::Points(pts) => {
            // The pin's `Polyline::new`: points within 1e-9 of the one before dropped (the
            // pin's constant), a long list resampled to `MAX_WIRE_POINTS`.
            if !pts.iter().all(|p| point_ok(*p)) {
                return Err(BridgeError::Points { curve: k });
            }
            let mut clean: Vec<Point3> = Vec::with_capacity(pts.len());
            for &p in pts {
                if clean.last().is_none_or(|q| q.distance(p) > 1e-9) {
                    clean.push(p);
                }
            }
            let pts = resample(&clean, MAX_WIRE_POINTS);
            if pts.len() < 2 {
                return Err(BridgeError::Points { curve: k });
            }
            let data: Vec<[f64; 3]> = pts.iter().map(|p| [p.x, p.y, p.z]).collect();
            let t = parameters(&data, Param::ChordLength).map_err(BridgeError::Fit)?;
            let degree = 3.min(data.len() - 1);
            let spline = interpolate(&data, &t, degree, &End::Point, &End::Point)
                .map_err(BridgeError::Fit)?;
            let curve = spline
                .into_curve()
                .map_err(|_| BridgeError::Points { curve: k })?;
            let interval = Extent1d::new(0.0, 1.0).ok_or(BridgeError::Points { curve: k })?;
            Ok(PatchSide::new(
                Curve::Nurbs(std::sync::Arc::new(curve)),
                interval,
            ))
        }
        CurveSource::Edge { body, edge } => {
            let e = body.edge(*edge).ok_or(BridgeError::Points { curve: k })?;
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Err(BridgeError::Points { curve: k });
            };
            Ok(PatchSide::new(curve.clone(), *interval))
        }
        CurveSource::Chain { edges, body } => {
            // The edges chained into one curve: each turned to run on from the one before.
            let sides: Vec<PatchSide> = edges
                .iter()
                .map(|e| {
                    side_of(
                        k,
                        &BoundaryCurve {
                            source: CurveSource::Edge {
                                body: body.clone(),
                                edge: *e,
                            },
                            order: EndOrder::G0,
                            strength: None,
                        },
                        doc,
                    )
                })
                .collect::<Result<_, _>>()?;
            scx_make::chain_side(&sides, &doc).map_err(BridgeError::Patch)
        }
        CurveSource::Point(p) => {
            // A side collapsed to a point: a curve of two equal points, the apex of a three-sided
            // patch (a Coons patch with one side a point).
            if !point_ok(*p) {
                return Err(BridgeError::Points { curve: k });
            }
            let kv = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
                .map_err(|_| BridgeError::Points { curve: k })?;
            let at = [p.x, p.y, p.z];
            let curve = scx_nurbs::NurbsCurve::<3>::new(kv, vec![at, at], None)
                .map_err(|_| BridgeError::Points { curve: k })?;
            let interval = Extent1d::new(0.0, 1.0).ok_or(BridgeError::Points { curve: k })?;
            Ok(PatchSide::new(
                Curve::Nurbs(std::sync::Arc::new(curve)),
                interval,
            ))
        }
    }
}

/// A boundary surface's face and what its continuity rests on.
#[derive(Debug, Clone, PartialEq)]
pub struct BoundaryFace {
    /// The face.
    pub face: FaceId,
    /// `Some(Basis::Sampled { owed: Owed::BoundaryContinuity })` for a loft held G1 or G2
    /// against a face (`scx_make::loft_curves_across`); [`Owed::InnerMeetings`] for a flat face
    /// on which a curve inside the network is not proved to stay in the loop, as where it leaves
    /// a side along it, and for sides drawn on past a corner where two of them are not proved to
    /// meet once; `None` for any other at G0, every curve proved on the face.
    pub basis: Option<Basis>,
    /// The largest proved distance of a curve given from the face: at most half the document's zone
    /// where a curve was refitted to run by its length. The face's edge is then the refit and not
    /// the curve: an arc opposite a line, or opposite an arc of another sweep, is no longer kept
    /// exactly, and nothing else says so (no `basis`, no warning). `None` for a plane face.
    pub off: Option<SpanBound>,
    /// For the first and the last curve of a surface through curves one way, the strength its
    /// tangent was shortened to because the surface folds at the natural one
    /// (`scx_make::HeldLoftFaces::shortened`). `None` where it wasn't.
    pub shortened: [Option<f64>; 2],
    /// Whether a surface through curves one way is shown locally regular, without a fold in a small
    /// neighbourhood of any of its points: not that it can't meet itself, nor that the full check
    /// finds nothing (`scx_make::HeldLoftFaces::unfolded`); `None` where that isn't checked.
    pub unfolded: Option<bool>,
}

impl BoundaryFace {
    /// A face whose tangents are not checked for a fold; `off` as in [`Self::off`].
    const fn of(face: FaceId, basis: Option<Basis>, off: Option<SpanBound>) -> Self {
        Self {
            face,
            basis,
            off,
            shortened: [None; 2],
            unfolded: None,
        }
    }
}

/// The largest of the curves' `bounds`; unbounded where one is.
fn largest<'b>(bounds: impl IntoIterator<Item = &'b SpanBound>) -> Option<SpanBound> {
    bounds.into_iter().copied().reduce(|a, b| match (a, b) {
        (SpanBound::Bounded(x), SpanBound::Bounded(y)) => SpanBound::Bounded(x.max(y)),
        _ => SpanBound::Unbounded,
    })
}

/// Roles only: nothing to say ([`scx_make::Record`]).
impl scx_make::Record for BoundaryFace {}

/// The face a held loft curve runs against: its edges.
fn across_of(k: usize, c: &BoundaryCurve) -> Result<Option<(&Brep, Vec<EdgeId>)>, BridgeError> {
    if c.order == EndOrder::G0 {
        return Ok(None);
    }
    match &c.source {
        CurveSource::Edge { body, edge } => Ok(Some((body, vec![*edge]))),
        CurveSource::Chain { body, edges } => Ok(Some((body, edges.clone()))),
        _ => Err(BridgeError::NoFace { curve: k }),
    }
}

/// One B-spline face through curves `u` and `v`: two each way is a Coons patch, more is a
/// Gordon surface through the network (the pin's `network_surface`), one curve across two or
/// more is `scx_make::gordon`'s family of one curve. Curves in one direction only (`u`, or `v`
/// with `u` empty) are a loft (`scx_make::loft_curves`), whose first and last curve may be
/// held G1 or G2 against the face beside its edge (`scx_make::loft_curves_across`, Sampled).
/// The first and last curves of a network may be held likewise (`scx_make::gordon_across`,
/// Sampled, two each way included; both ways G1 only), and a family of one held curve with
/// curves across it starting on it, or one curve across held curves (row PF1825); with only
/// the `v` curves held
/// the families are swapped, so the patch's per-curve refusals count the `v` curves first.
/// Closed curves in one direction are rings round a tube ([`scx_make::tube`], solidcraft#34061):
/// the face is closed round them, on one seam edge along the first curve across.
/// Two curves each way that lie in one plane, with a corner that is tangent or points into their
/// loop, are the plane region inside the loop, a plane face: a patch has no normal at the one
/// corner and lies over itself beside the other (scx#2715). So is any other network of curves in
/// one plane whose finished patch is found to lie over itself ([`NurbsSurface::planar_fold`],
/// scx#3379), where that region holds its curves. Where the search does not decide whether the
/// patch lies over itself, that region is given too, if it holds the curves; every other patch
/// stays as it is made, also one not decided. The plane face is the one the outline, the curves
/// inside and the held sides ask for: its parameters are not the patch's.
/// A sheet; its face and edges are new.
///
/// Curves of a network may run on past the corners, however far and at either end or both: each
/// runs from its first crossing to its last, and what lies outside counts for nothing. A u-curve
/// and a v-curve that come within the resolution of each other more than once, or run together,
/// have no one crossing and are refused ([`scx_make::PatchRefusal::Crossings`],
/// [`scx_make::PatchRefusal::Touching`]). Of two each way that are cut so, a sheet
/// that the health check finds to have overlapping sides, or another flaw, is refused
/// ([`BridgeError::Unfit`]). Two each way whose ends meet are the loop of their ends wherever else
/// they cross. Two curves cross once where they are within the resolution along one
/// connected run, with however many roots in it. A crossing that is found where that run is not
/// proved to be the only one, as where two sides touch, is on record ([`Owed::InnerMeetings`]).
///
/// The budget of `cx` is one for all of it, the making of the patch and the asking whether it
/// folds: an answer was never charged more, and what a try that led nowhere spent counts. The
/// curves are paid for by what they store before they are read.
///
/// **By length** (scx#2841, the pin's rule). Every curve runs by its length: points of opposite
/// curves are joined where they are at equal shares of their lengths (between two curves across,
/// at equal shares between those), so how a curve is written (its knots, the pieces of a chain, its
/// weights) is meant to change nothing. What is proved is the distance of the given curves from
/// the face; between them, sheets of the same curves written otherwise were compared with their
/// closed forms and came within two resolutions, and that is no bound. Curves that give that sheet
/// as they are written keep their exact forms: lines, and alike arcs opposite each other with lines
/// across.
/// The others are refitted, and the face's edge is then the refit and not the curve: an arc opposite
/// a line, or opposite an arc of another sweep, is no longer kept exactly.
/// [`BoundaryFace::off`] states how far the face is from the curves given, at most half the
/// resolution where one is refitted; where that can't be reached the sheet is refused.
///
/// **Its side** follows the drawing (the pin's rule, solidcore 0.77.0): the face's normal is
/// `u x v`, with `v` the way the first of the curves `v` is drawn and `u` the way the curve of
/// `u` it starts on is drawn. With one curve in a direction, the other direction counts as U,
/// whichever way round they are given; so does the one direction that is closed, or the one
/// that is held G1 or G2. Curves in one direction only face the way the first is drawn, times the way
/// from the first to the next. An edge is drawn the way its curve runs, a chain from its first
/// edge into its second. The rest changes nothing: the order `u` is listed in, how the other
/// curves are drawn, and the order of `v` after its first curve. Another first curve of `v` can
/// turn the face over, where it is drawn the other way. A point runs no way: the other curve of
/// its direction stands for it. With two points in one direction, the two curves between them
/// have to be drawn one each way, and the normal is the right-hand rule round their loop.
///
/// # Errors
///
/// [`BridgeError::ClosedBothWays`], [`BridgeError::ClosedAndOpen`] and
/// [`BridgeError::ClosedHeld`] for closed curves no tube is made of;
/// [`BridgeError::Curves`] for no curve in a direction with curves in the other, one curve
/// with none, or one curve each way not held;
/// [`BridgeError::NoFace`] for a held curve that is not an edge or a chain;
/// [`BridgeError::InnerHeld`] for a held curve that is neither first nor last;
/// [`BridgeError::StrengthUnheld`] for a strength other than 1 on a curve not held;
/// [`BridgeError::NoSide`] where the drawing gives no side: two points in one direction and the
/// other two curves drawn the same way, or ends so close together that it can't be told which
/// curves meet (four curves between the same two points, say);
/// [`BridgeError::Region`] and [`BridgeError::Regions`] for a flat loop with a corner that is
/// tangent or points in, or whose patch lies over itself, and that crosses or touches itself, also
/// where two neighbours cross again beside the corner they share and the strip between is wider
/// than the resolution;
/// [`BridgeError::OutsideLoop`] and [`BridgeError::Folds`] for a flat network whose patch lies over
/// itself where the region inside its loop is not its face; [`BridgeError::Fold`] and
/// [`BridgeError::Inner`] where the budget or the stop ends the asking;
/// the patch's refusals ([`BridgeError::Patch`]).
pub fn boundary_surface(
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
    cx: &mut Cx<'_>,
) -> Result<Made<BoundaryFace>, BridgeError> {
    cx.counted(|cx| {
        let mut budget = cx.budget();
        let made = boundary_surface_within(u, v, &mut budget, cx);
        (made, budget.used())
    })
}

/// Runs `step`, a constructor that takes its budget from its context, on what `budget` has left,
/// and charges `budget` what it cost, also where it fails.
///
/// # Errors
///
/// The step's, and a budget that it ran past.
fn step<R>(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    step: impl FnOnce(&mut Cx<'_>) -> Result<R, BridgeError>,
) -> Result<R, BridgeError> {
    let made = cx.metered(budget, step)?;
    // `metered` records the work and does not ask whether it fits
    budget.charge(0)?;
    Ok(made)
}

/// How many stored numbers of a curve one unit of the budget reads through.
const NUMBERS_A_UNIT: u64 = 16;

/// Pays for reading the `curves` given before they are read, each once for the closed ones and once
/// for its side, by what they store: a curve's numbers, a list's points, a chain's edges. The stop is
/// polled at each.
fn pay_for_curves<'c>(
    curves: impl Iterator<Item = &'c BoundaryCurve>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BridgeError> {
    let edge = |body: &Brep, e: EdgeId| match body.edge(e).map(scx_brep::Edge::shape) {
        Some(EdgeShape::Curve { curve, .. }) => numbers(curve).div_ceil(NUMBERS_A_UNIT),
        _ => 1,
    };
    stop.check()?;
    for c in curves {
        stop.check()?;
        match &c.source {
            CurveSource::Side(s) => {
                budget.charge(2 * numbers(&s.curve).div_ceil(NUMBERS_A_UNIT))?;
            }
            CurveSource::Points(p) => budget.charge(2 * p.len() as u64)?,
            CurveSource::Edge { body, edge: e } => budget.charge(2 * edge(body, *e))?,
            CurveSource::Chain { body, edges, .. } => {
                for e in edges {
                    stop.check()?;
                    budget.charge(2 * edge(body, *e))?;
                }
            }
            CurveSource::Point(_) => budget.charge(1)?,
        }
    }
    Ok(())
}

/// [`boundary_surface`] under the caller's `budget`.
fn boundary_surface_within(
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Made<BoundaryFace>, BridgeError> {
    pay_for_curves(u.iter().chain(v), budget, cx.stop)?;
    let doc = cx.doc;
    let plain = |face: FaceId, off| BoundaryFace::of(face, None, off);
    if let Some(curve) = u
        .iter()
        .chain(v)
        .position(|c| c.strength.is_some_and(|s| s != 1.0) && c.order == EndOrder::G0)
    {
        return Err(BridgeError::StrengthUnheld { curve });
    }
    // a point stands only for a side: the first or last curve of its direction
    for (at, cs) in [(0, u), (u.len(), v)] {
        let last = cs.len().saturating_sub(1);
        if let Some(k) = cs
            .iter()
            .enumerate()
            .position(|(k, c)| k != 0 && k != last && matches!(c.source, CurveSource::Point(_)))
        {
            return Err(BridgeError::PointInside { curve: at + k });
        }
    }
    if let Some(made) = tube_of(u, v, budget, cx)? {
        return Ok(made);
    }
    if v.is_empty() && u.len() >= 2 {
        // Curves in one direction: the skin through them (the pin's `network_surface` with no
        // cross curves, `S = P_u`), its first and last curve held against their faces.
        let sides: Vec<PatchSide> = u
            .iter()
            .enumerate()
            .map(|(k, c)| side_of(k, c, *doc))
            .collect::<Result<_, _>>()?;
        refuse_corners(&sides, 0, budget, cx.stop)?;
        let (Some((first, rest)), Some(end)) = (u.split_first(), u.last()) else {
            return Err(BridgeError::Curves { us: u.len(), vs: 0 });
        };
        let inner = rest.len().saturating_sub(1);
        if let Some(k) = rest
            .iter()
            .take(inner)
            .position(|c| c.order != EndOrder::G0)
        {
            return Err(BridgeError::InnerHeld { curve: k + 1 });
        }
        let held = [
            (across_of(0, first)?, first.order, first.strength),
            (across_of(u.len() - 1, end)?, end.order, end.strength),
        ];
        if held.iter().all(|(h, ..)| h.is_none()) {
            let m = step(budget, cx, |cx| {
                scx_make::loft_curves(&sides, cx).map_err(BridgeError::Patch)
            })?;
            return Ok(Made {
                body: m.body,
                faces: plain(m.faces.face, largest(&m.faces.curves)),
            });
        }
        let across = held.each_ref().map(|(h, order, strength)| {
            h.as_ref().map(|(body, edges)| AcrossFace {
                body,
                edges,
                order: *order,
                strength: *strength,
            })
        });
        let m = step(budget, cx, |cx| {
            scx_make::loft_curves_across(&sides, across, cx).map_err(BridgeError::Patch)
        })?;
        return Ok(Made {
            body: m.body,
            faces: BoundaryFace {
                face: m.faces.face,
                basis: m.faces.basis,
                off: largest(&m.faces.curves),
                shortened: m.faces.shortened,
                unfolded: Some(m.faces.unfolded),
            },
        });
    }
    // Curves given only as `v`: the loft through them (the pin swaps the families so the
    // u-curves are the two or more).
    if u.is_empty() && v.len() >= 2 {
        return boundary_surface_within(v, u, budget, cx);
    }
    let count = BridgeError::Curves {
        us: u.len(),
        vs: v.len(),
    };
    if u.is_empty() || v.is_empty() {
        return Err(count);
    }
    let is_held = |c: &BoundaryCurve| c.order != EndOrder::G0;
    if u.iter().chain(v).any(is_held) {
        // a family of one curve, held or across a held one, is `scx_make::gordon_across`'s
        // (row PF1825)
        return held_network(u, v, budget, cx);
    }
    // One curve each way is no surface (the pin's `OneCurve`); one curve across two or more
    // is `scx_make::gordon`'s family of one curve.
    if u.len() < 2 && v.len() < 2 {
        return Err(count);
    }
    let mut us: Vec<PatchSide> = u
        .iter()
        .enumerate()
        .map(|(k, c)| side_of(k, c, *doc))
        .collect::<Result<_, _>>()?;
    let mut vs: Vec<PatchSide> = v
        .iter()
        .enumerate()
        .map(|(k, c)| side_of(u.len() + k, c, *doc))
        .collect::<Result<_, _>>()?;
    let zone = doc.resolution().zone().mm();
    // The pin builds the network (refusing curves that miss) before it looks for a flat
    // corner: a network of two each way whose loop does not close is the patch's to refuse.
    let mut closes = match (us.as_slice(), vs.as_slice()) {
        ([u0, u1], [v0, v1]) => {
            let sides = [u0, v1, u1, v0];
            loop_runs(&sides, zone).is_some() || can_close(&sides, reach_of(&sides, zone))
        }
        _ => true,
    };
    // Sides drawn on past the corners run from crossing to crossing, as `scx_make::gordon`'s do.
    // Sides that don't cross are the patch's to refuse.
    let mut apart = Vec::new();
    let mut owes = None;
    let mut past = false;
    if let (false, [u0, u1], [v0, v1]) = (closes, us.as_slice(), vs.as_slice()) {
        match drawn_past([u0, u1], [v0, v1], zone, budget, cx.stop)? {
            Drawn::Past(cut) => {
                (us, vs, owes) = (cut.us, cut.vs, cut.owes);
                (closes, past) = (true, true);
            }
            Drawn::Apart(pairs) => apart = pairs,
        }
    }
    if closes && us.len() == 2 && vs.len() == 2 {
        // a network of two each way meets only at its ends: no joint inside a curve is at a
        // crossing
        refuse_corners(&us, 0, budget, cx.stop)?;
        refuse_corners(&vs, u.len(), budget, cx.stop)?;
    }
    let corner = if closes {
        flat_corner(&us, &vs, zone)
    } else {
        None
    };
    if let ([u0, u1], [v0, v1]) = (us.as_slice(), vs.as_slice()) {
        // The patch runs from the first side towards the second: the sides are placed so its
        // normal is the drawing's. A loop that does not close keeps the order given, for its
        // refusal.
        let ([a, b], [c, d]) = if closes {
            placed_four([u0, u1], [v0, v1], zone)?
        } else {
            ([0, 1], [0, 1])
        };
        let of = |cs: &[PatchSide], k: usize| cs.get(k).cloned().ok_or_else(|| count.clone());
        let sides = [of(&us, a)?, of(&vs, d)?, of(&us, b)?, of(&vs, c)?];
        let owing = |mut made: Made<BoundaryFace>| {
            made.faces.basis = join(made.faces.basis, owes);
            made
        };
        if let Some(corner) = corner {
            return flat_loop(&sides, corner, budget, cx).map(owing);
        }
        if let Some(flat) = PlaneLoop::of(&sides, zone, budget, cx.stop)?
            && flat.points_in(zone) == Some(true)
        {
            return flat.face(true, budget, cx).map(owing);
        }
        // the curve each side is, the u-curves counted first
        let ids = [a, 2 + d, b, 2 + c];
        let m = match step(budget, cx, |cx| {
            scx_make::coons_by_length(&sides, cx).map_err(|e| missed(e, ids))
        }) {
            Err(BridgeError::Miss { a, b, gap }) => {
                return Err(misses([a, b], gap, &apart, [&us, &vs], budget, cx.stop));
            }
            made => made?,
        };
        let made = Made {
            body: m.body,
            faces: plain(m.faces.face, largest(&m.faces.sides)),
        };
        let place = |side, id| Placed {
            side,
            id,
            held: false,
        };
        let [s0, s1, s2, s3] = sides.each_ref();
        let network = Network {
            ways: [
                vec![place(s0, a), place(s2, b)],
                vec![place(s3, 2 + c), place(s1, 2 + d)],
            ],
            in_order: true,
            or_flat: false,
        };
        let made = network.unfolded(made, budget, cx)?;
        if past {
            fit(&made, budget, cx.stop)?;
        }
        return Ok(owing(made));
    }
    if let Some((u, v, at)) = corner {
        return Err(BridgeError::FlatCorner { u, v, at });
    }
    let network = Network::given([&us, &vs], [0, u.len()], [[false; 2]; 2]);
    let m = step(budget, cx, |cx| {
        scx_make::gordon_or_flat(&us, &vs, cx).map_err(BridgeError::Patch)
    })?;
    let made = Made {
        body: m.body,
        faces: plain(m.faces.face, largest(m.faces.us.iter().chain(&m.faces.vs))),
    };
    network.unfolded(made, budget, cx)
}

/// The tube of a network with closed curves (the pin's `network_surface`, #35147), or `None`
/// where every curve is open: the rings on their own or with curves across them, given either
/// way round.
fn tube_of(
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Made<BoundaryFace>>, BridgeError> {
    let doc = *cx.doc;
    let sides = |cs: &[BoundaryCurve], at: usize| -> Result<Vec<PatchSide>, BridgeError> {
        cs.iter()
            .enumerate()
            .map(|(k, c)| side_of(at + k, c, doc))
            .collect()
    };
    let (us, vs) = (sides(u, 0)?, sides(v, u.len())?);
    let closed = |sides: &[PatchSide], at: usize| -> Result<Vec<bool>, BridgeError> {
        sides
            .iter()
            .enumerate()
            .map(|(k, s)| scx_make::is_ring(at + k, s, &doc).map_err(BridgeError::Patch))
            .collect()
    };
    let (cu, cv) = (closed(&us, 0)?, closed(&vs, u.len())?);
    let first = |c: &[bool]| c.iter().position(|x| *x);
    let (curves, across, rings, lines, is_ring, at, across_at, ring) =
        match (first(&cu), first(&cv)) {
            (None, None) => return Ok(None),
            (Some(a), Some(b)) => {
                return Err(BridgeError::ClosedBothWays {
                    u: a,
                    v: u.len() + b,
                });
            }
            (Some(k), None) => (u, v, us, vs, cu, 0, u.len(), k),
            (None, Some(k)) => (v, u, vs, us, cv, u.len(), 0, k),
        };
    let open = curves
        .iter()
        .zip(&is_ring)
        .position(|(c, r)| !r && !matches!(c.source, CurveSource::Point(_)));
    if let Some(open) = open {
        return Err(BridgeError::ClosedAndOpen {
            closed: at + ring,
            open: at + open,
        });
    }
    let held = |cs: &[BoundaryCurve]| cs.iter().position(|c| c.order != EndOrder::G0);
    if let Some(k) = held(curves) {
        return Err(BridgeError::ClosedHeld { curve: at + k });
    }
    // the curves across a tube lie inside the network
    if let Some(k) = held(across) {
        return Err(BridgeError::InnerHeld {
            curve: across_at + k,
        });
    }
    let seamed = step(budget, cx, |cx| {
        scx_make::seamed(&rings, &lines, cx).map_err(BridgeError::Patch)
    })?;
    for (sides, order, at) in [
        (seamed.rings(), seamed.ring_order(), at),
        (seamed.across(), seamed.across_order(), across_at),
    ] {
        for (s, k) in sides.iter().zip(order) {
            refuse_corners(core::slice::from_ref(s), at + k, budget, cx.stop)?;
        }
    }
    let m = step(budget, cx, |cx| {
        scx_make::tube(&seamed, cx).map_err(BridgeError::Patch)
    })?;
    Ok(Some(Made {
        body: m.body,
        faces: BoundaryFace::of(
            m.faces.face,
            None,
            largest(m.faces.us.iter().chain(&m.faces.vs)),
        ),
    }))
}

/// [`BridgeError::Corner`] for the first of `sides` (curve `at` the first) that turns at a
/// joint by more than [`CORNER_TURN`]: the sharpest joint of that curve. The joints are the
/// inner knots of its NURBS form of full multiplicity inside its interval (where a chain's
/// pieces meet, `scx_make::chain_side`); the turn is the angle between the one-sided
/// tangents there (the pin's `breaks_at` on a curve, its `sharpest_joint` named).
/// The walk is paid for before it starts, and each joint whose tangents are read by a unit more.
fn refuse_corners(
    sides: &[PatchSide],
    at: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BridgeError> {
    for (k, s) in sides.iter().enumerate() {
        budget.charge(numbers(&s.curve).div_ceil(NUMBERS_A_UNIT))?;
        let Curve::Nurbs(form) = &s.curve else {
            continue;
        };
        let kv = form.knot_vector();
        let (lo, hi) = (s.interval.min(), s.interval.max());
        let mut sharpest: Option<(f64, Point3)> = None;
        for (t, m) in kv.breakpoints() {
            stop.check()?;
            if t <= lo || t >= hi || m < kv.degree() {
                continue;
            }
            budget.charge(1)?;
            let (before, after) = (
                s.curve.jet::<1>(t, Approach::Below),
                s.curve.jet::<1>(t, Approach::Above),
            );
            let (l, r) = (before.d[0], after.d[0]);
            let turn = l.angle_between(r).unwrap_or(f64::NAN);
            // a piece that stands still turns by no number: a corner too
            if (turn.is_nan() || turn > CORNER_TURN)
                && sharpest.is_none_or(|(worst, _)| turn.is_nan() || turn > worst)
            {
                sharpest = Some((turn, before.point));
            }
        }
        if let Some((turn, point)) = sharpest {
            return Err(BridgeError::Corner {
                curve: at + k,
                at: point,
                turn,
            });
        }
    }
    Ok(())
}

/// The order the curves of a network of two each way are placed in (indices into `us` and `vs`),
/// so that the patch of the loop `u0, v1, u1, v0` has the normal `u x v` of the drawing: `v` the
/// way the first of `vs` runs, `u` the way the u-curve it starts on runs (the pin's `build`;
/// `scx_make::gordon`'s rule). A side collapsed to a point runs no way: the other curve of its
/// direction stands for it. Whether the loop can close at all is asked first (`can_close`).
///
/// Where both curves of one direction are points no curve runs that way (the pin refuses it:
/// `PointMisplaced`). The other two then join the same two points. Drawn one each way they run
/// round the loop, and the normal is the right-hand rule about it. Drawn the same way they give
/// no side ([`BridgeError::NoSide`]): half a turn about the line through the points exchanges
/// them and turns the normal over, so only the order of the list could choose.
///
/// Each decision is read from which ends meet (within the `zone`, and the rounding of the ends),
/// never from which is nearer, and one that could go either way is refused as `NoSide` too: a
/// curve both of whose ends meet one end of a curve beside it (they lie at most two zones apart),
/// and a curve that could run from either curve of the other direction to the other. That is
/// asked of every curve of both directions, before the first ones stand for the rest, so the
/// list never decides. A network that can't close keeps the order given, for the patch's refusal.
fn placed_four(
    us: [&PatchSide; 2],
    vs: [&PatchSide; 2],
    zone: f64,
) -> Result<([usize; 2], [usize; 2]), BridgeError> {
    let ends = |s: &PatchSide| [s.interval.min(), s.interval.max()].map(|t| s.curve.point(t));
    let ([u0, u1], [v0, v1]) = (us, vs);
    let as_given = ([0, 1], [0, 1]);
    let reach = reach_of(&[u0, v1, u1, v0], zone);
    if !can_close(&[u0, v1, u1, v0], reach) {
        return Ok(as_given);
    }
    let points = |[a, b]: [&PatchSide; 2]| [is_point(a, zone), is_point(b, zone)];
    let (pus, pvs) = (points(us), points(vs));
    let first = |[p, _]: [bool; 2]| usize::from(p);
    let no_side = match (pus, pvs) {
        ([true, true], _) => BridgeError::NoSide { a: 2, b: 3 },
        (_, [true, true]) => BridgeError::NoSide { a: 0, b: 1 },
        _ => BridgeError::NoSide {
            a: first(pus),
            b: 2 + first(pvs),
        },
    };
    // whether an end of `s` meets `p`
    let meets = |s: &PatchSide, p: Point3| ends(s).iter().any(|q| q.distance(p) <= reach);
    // whether `c`'s two ends can't be told apart by what they meet of `s`
    let unclear = |c: &PatchSide, s: &PatchSide| {
        let [p, q] = ends(c);
        if is_point(s, zone) {
            meets(s, p) && meets(s, q)
        } else {
            ends(s)
                .iter()
                .any(|e| e.distance(p) <= reach && e.distance(q) <= reach)
        }
    };
    for (u, pu) in us.into_iter().zip(pus) {
        for (v, pv) in vs.into_iter().zip(pvs) {
            if (!pu && unclear(u, v)) || (!pv && unclear(v, u)) {
                return Err(no_side);
            }
        }
    }
    // the order in which `along` runs from the one of `cs` to the other, read at both its ends:
    // where one of them is a point, the other can end there too. `None`: it runs to neither
    let order = |[a, b]: [&PatchSide; 2], along: &PatchSide| {
        let [from, to] = ends(along);
        match (
            meets(a, from) && meets(b, to),
            meets(b, from) && meets(a, to),
        ) {
            (true, true) => Err(no_side.clone()),
            (true, false) => Ok(Some([0, 1])),
            (false, true) => Ok(Some([1, 0])),
            (false, false) => Ok(None),
        }
    };
    // every curve that runs, not only those the side is read from below
    for (cs, along, points) in [(us, vs, pvs), (vs, us, pus)] {
        for (c, point) in along.into_iter().zip(points) {
            if !point {
                order(cs, c)?;
            }
        }
    }
    match (pus, pvs) {
        ([true, true], [false, false]) => match (order(us, v0)?, order(us, v1)?) {
            (Some(x), Some(y)) if x == y => Err(no_side),
            // the loop runs along `v0` as it is drawn, so `v0` is its second side
            (Some(x), Some(_)) => Ok((x, [1, 0])),
            _ => Ok(as_given),
        },
        ([false, false], [true, true]) => match (order(vs, u0)?, order(vs, u1)?) {
            (Some(x), Some(y)) if x == y => Err(no_side),
            (Some(x), Some(_)) => Ok(([0, 1], x)),
            _ => Ok(as_given),
        },
        // no two curves are left to run anywhere: the patch refuses it
        ([true, true], _) | (_, [true, true]) => Ok(as_given),
        ([pu0, pu1], [pv0, _]) => {
            let Some(u_order) = order(us, if pv0 { v1 } else { v0 })? else {
                return Ok(as_given);
            };
            let first = match u_order {
                [0, _] if pu0 => u1,
                [0, _] => u0,
                _ if pu1 => u0,
                _ => u1,
            };
            Ok(order(vs, first)?.map_or(as_given, |v_order| (u_order, v_order)))
        }
    }
}

/// How far apart two ends of `sides` can be read and still lie within the `zone`: the zone and
/// the rounding of a distance between two points this far from the origin.
fn reach_of(sides: &[&PatchSide; 4], zone: f64) -> f64 {
    let far = sides
        .iter()
        .flat_map(|s| [s.interval.min(), s.interval.max()].map(|t| s.curve.point(t)))
        .flat_map(|p| [p.x.abs(), p.y.abs(), p.z.abs()])
        .fold(0.0, f64::max);
    zone + 8.0 * f64::EPSILON * far
}

/// Whether the loop's `sides` can close: some choice of the way each is run brings their ends
/// together in turn within `reach`. The answer is the same whichever of a network's curves are
/// listed first. It doesn't say that the run a given traversal takes ([`loop_runs`], the patch
/// maker's) closes.
fn can_close(sides: &[&PatchSide; 4], reach: f64) -> bool {
    let ends = sides.map(|s| [s.interval.min(), s.interval.max()].map(|t| s.curve.point(t)));
    (0..16_u32).any(|turns| {
        let mut run = ends;
        for (k, r) in run.iter_mut().enumerate() {
            if turns >> k & 1 == 1 {
                r.reverse();
            }
        }
        let next = run.iter().cycle().skip(1);
        run.iter()
            .zip(next)
            .all(|([_, to], [from, _])| to.distance(*from) <= reach)
    })
}

/// The Coons patch's refusal of a network of two curves each way, its sides the curves `ids`
/// (the u-curves counted first): a loop that does not close at a join
/// ([`scx_make::PatchRefusal::Gap`]) is the two curves either side of it not meeting
/// ([`BridgeError::Miss`]). A refusal of one side counts the sides as the curves are given,
/// round the loop `u0, v1, u1, v0`.
fn missed(e: PatchError, ids: [usize; 4]) -> BridgeError {
    use scx_make::PatchRefusal as R;
    let id = |k: usize| ids.get(k % ids.len()).copied().unwrap_or(0);
    let side = |k: usize| [0, 2, 3, 1].get(id(k)).copied().unwrap_or(k);
    match e {
        PatchError::Refused(R::Gap { join, gap }) => BridgeError::Miss {
            a: id(join),
            b: id(join + 1),
            gap,
        },
        other => BridgeError::Patch(other.with_sides(side)),
    }
}

/// Refuses a sheet whose surface has a flaw, as the full check reads it. A flat corner is left to
/// [`flat_corner`], which has refused or laid flat those of the sides.
fn fit(made: &Made<BoundaryFace>, budget: &mut Budget, stop: &Stop) -> Result<(), BridgeError> {
    let Some(face) = made.body.face(made.faces.face) else {
        return Ok(());
    };
    let Surface::Nurbs(net) = face.surface() else {
        return Ok(());
    };
    stop.check()?;
    budget.charge(net.points().points().len() as u64)?;
    let flaws = nurbs_health(net).flaws;
    match flaws
        .into_iter()
        .find(|f| !matches!(f, Flaw::FlatCorner { .. }))
    {
        Some(flaw) => Err(BridgeError::Unfit { flaw }),
        None => Ok(()),
    }
}

/// The refusal of a network of two each way whose loop does not close at the join of the curves
/// `ids`, `gap` apart at their ends (the u-curves `us` counted first). Where only others are
/// `apart` (the pairs, each counted in its own direction), those two cross and it names the first
/// that don't. The gap is how near the two are found to come ([`nearest_apart`]).
fn misses(
    ids: [usize; 2],
    gap: Length,
    apart: &[[usize; 2]],
    [us, vs]: [&[PatchSide]; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> BridgeError {
    let [mut a, mut b] = ids;
    let named = [a.min(b), a.max(b).saturating_sub(us.len())];
    let [i, j] = if apart.contains(&named) {
        named
    } else if let Some(&[i, j]) = apart.first() {
        (a, b) = (i, us.len() + j);
        [i, j]
    } else {
        return BridgeError::Miss { a, b, gap };
    };
    let (Some(u), Some(v)) = (us.get(i), vs.get(j)) else {
        return BridgeError::Miss { a, b, gap };
    };
    match nearest_apart(u, v, budget, stop) {
        Ok(near) => BridgeError::Miss {
            a,
            b,
            gap: Length::from_mm(near),
        },
        Err(cause) => failed(a, cause, stop),
    }
}

/// Where a boundary u-curve and a boundary v-curve of a network meet tangent to each other: a
/// corner of the network's patch, whose two partials there are the two curves' tangents (each
/// side runs over the patch's whole parameter, so its derivative is the curve's times its
/// interval's length). The first corner whose partials make it flat by the surface check's own
/// test ([`partials_flat`], the pin's `Bad Surf FlatCorner`), decided from the sides before any
/// surface is built: its u-curve and v-curve (the u-curves counted first) and its point. Ends
/// meet within the `zone`; a side collapsed to a point has no tangent, so no corner of it is
/// flat.
fn flat_corner<'s>(
    us: &'s [PatchSide],
    vs: &'s [PatchSide],
    zone: f64,
) -> Option<(usize, usize, Point3)> {
    let ends = |s: &PatchSide| {
        let (t0, t1) = (s.interval.min(), s.interval.max());
        let len = t1 - t0;
        [(t0, Approach::Above), (t1, Approach::Below)].map(|(t, side)| {
            let j = s.curve.jet::<1>(t, side);
            (j.point, j.d[0] * len)
        })
    };
    // each family's first and last curve (one, for a family of one), by index
    let boundary = |cs: &'s [PatchSide], at: usize| -> Vec<(usize, &'s PatchSide)> {
        let last = cs.len().saturating_sub(1);
        cs.iter()
            .enumerate()
            .filter(|(k, _)| *k == 0 || *k == last)
            .map(|(k, s)| (at + k, s))
            .collect()
    };
    for (iu, su) in boundary(us, 0) {
        for (iv, sv) in boundary(vs, us.len()) {
            for (pu, du) in ends(su) {
                for (pv, dv) in ends(sv) {
                    if pu.distance(pv) <= zone && partials_flat(du, dv) {
                        return Some((iu, iv, pu));
                    }
                }
            }
        }
    }
    None
}

/// The face of a network with a flat corner (`corner`, from [`flat_corner`]): where the network
/// is only its boundary (two curves each way, a side collapsed to a point allowed, no curve
/// inside) and its curves lie in one plane, the plane region they bound ([`region_of_curves`],
/// [`scx_make::sheet`]), exact: every curve lies in the plane, so the network's surface is that
/// region whatever its corners (SolidCraft's `flat_loop`, #23407). Any other network with such a
/// corner has no surface here: no four-sided surface through those sides has a corner the check
/// accepts.
///
/// The face's normal is the one the patch route gives the same `sides`: the right-hand rule about
/// the loop run from the first towards the second, as the patch maker orders it
/// ([`loop_runs`]), so a network's normal does not turn over with whether a corner is tangent.
fn flat_loop(
    sides: &[PatchSide; 4],
    (u, v, at): (usize, usize, Point3),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Made<BoundaryFace>, BridgeError> {
    let refused = BridgeError::FlatCorner { u, v, at };
    let zone = cx.doc.resolution().zone().mm();
    let Some(flat) = PlaneLoop::of(sides, zone, budget, cx.stop)? else {
        return Err(refused);
    };
    match flat.face(false, budget, cx) {
        Err(BridgeError::Regions(_)) => Err(refused),
        made => made,
    }
}

/// The loop of the four sides of a network of two curves each way, placed as its patch takes them,
/// where it lies in one plane; a side collapsed to a point (the apex of a three-sided loop) is left
/// out: the sides beside it meet there.
struct PlaneLoop {
    /// The curves in the loop's order. The first is run the way the loop runs: the region's frame
    /// takes its normal by the right-hand rule about the first piece's loop.
    pieces: Vec<(Curve, Extent1d)>,
    /// Whether the loop runs each piece the way it is given.
    forward: Vec<bool>,
    /// The plane's unit normal, either way.
    normal: Vec3,
}

impl PlaneLoop {
    /// The loop of `sides`, `None` for one that does not close within the `zone`, or one that no
    /// plane holds within it. The plane and the corners are read from every number the curves
    /// store, so those are paid for before they are read here.
    ///
    /// # Errors
    ///
    /// A spent budget or a stop.
    fn of(
        sides: &[PatchSide; 4],
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, BridgeError> {
        stop.check()?;
        for s in sides {
            budget.charge(numbers(&s.curve))?;
        }
        Ok(Self::read(sides, zone))
    }

    /// [`PlaneLoop::of`] the four sides, paid for.
    fn read(sides: &[PatchSide; 4], zone: f64) -> Option<Self> {
        let sides = sides.each_ref();
        let runs = loop_runs(&sides, zone)?;
        let mut pieces: Vec<(Curve, Extent1d)> = Vec::with_capacity(sides.len());
        let mut forward = Vec::with_capacity(sides.len());
        for (s, run) in sides.iter().zip(runs) {
            if is_point(s, zone) {
                continue;
            }
            if pieces.is_empty() && !run {
                let back = Extent1d::new(-s.interval.max(), -s.interval.min())?;
                pieces.push((s.curve.reversed(), back));
                forward.push(true);
            } else {
                pieces.push((s.curve.clone(), s.interval));
                forward.push(run);
            }
        }
        let refs: Vec<(&Curve, Extent1d)> = pieces.iter().map(|(c, e)| (c, *e)).collect();
        let plane = plane_of(&refs, zone).ok()??;
        Some(Self {
            pieces,
            forward,
            normal: plane.normal.as_vec(),
        })
    }

    /// Whether a corner of the loop points into it: the loop turns there against the way it runs.
    ///
    /// The patch's two directions at a corner are the two sides' tangents, so its normal there is
    /// to the side the loop turns to. The patch covers the inside once the way the loop runs, so
    /// where a corner turns the other way it lies over itself. Read from the sides alone, before
    /// a patch is made: the way the loop runs is the sign of its area ([`Curve::area_part`]), and
    /// a corner's turn is that of the tangents. A corner is straight, and turns neither way, where
    /// the shorter of its sides, run on along its tangent for its whole length, stays within the
    /// `zone` of the other's line. A loop whose area has no sign (its two lobes are alike) runs
    /// neither way, and each corner that turns counts.
    ///
    /// `None`, not known, where a side's area cannot be read (a weight not positive, which the patch
    /// refuses, or a degree past the binomial table): the finished patch tells
    /// ([`Network::unfolded`]).
    fn points_in(&self, zone: f64) -> Option<bool> {
        let (first, over) = self.pieces.first()?;
        let about = first.point(over.min());
        let (mut area, mut rounding) = (0.0, 0.0);
        // each piece's directions at its start and its end, the way the loop runs, and its length
        let mut ends = Vec::with_capacity(self.pieces.len());
        for ((c, over), &forward) in self.pieces.iter().zip(&self.forward) {
            let part = c.area_part(about, *over)?;
            let first = c.tangent_dir(over.min(), Approach::Above)?.as_vec();
            let last = c.tangent_dir(over.max(), Approach::Below)?.as_vec();
            let twice = part.twice_area.dot(self.normal);
            rounding += part.rounding;
            if forward {
                area += twice;
                ends.push((first, last, part.length));
            } else {
                area -= twice;
                ends.push((-last, -first, part.length));
            }
        }
        let way = if area.abs() > rounding {
            area.signum()
        } else {
            0.0
        };
        let before = ends.iter().cycle().skip(ends.len().saturating_sub(1));
        let mut corners = ends.iter().zip(before);
        Some(corners.any(|(&(leave, _, len), &(_, arrive, len_before))| {
            let turn = arrive.cross(leave).dot(self.normal);
            turn.abs() * len.min(len_before) > zone && turn * way <= 0.0
        }))
    }

    /// The plane region the loop bounds, as a sheet of one face. A spline is cut at its knots to
    /// read the region; `whole` makes it one edge again, as on a patch.
    fn face(
        &self,
        whole: bool,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Made<BoundaryFace>, BridgeError> {
        let (one, frame) = self.region(cx.doc.resolution(), budget, cx.stop)?;
        Self::sheet(&one, &frame, whole, budget, cx)
    }

    /// The one plane region the loop bounds, in its frame.
    fn region(
        &self,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(CurveRegion, Frame), BridgeError> {
        let CurveRegions { frame, regions } =
            region_of_curves(&self.pieces, res, budget, stop).map_err(BridgeError::Region)?;
        let count = regions.len();
        let Ok([one]) = <[CurveRegion; 1]>::try_from(regions) else {
            return Err(BridgeError::Regions(count));
        };
        uncrossed(&one, res, budget, stop)?;
        Ok((one, frame))
    }

    /// The region `one` in `frame` as a sheet of one face ([`Self::face`]).
    fn sheet(
        one: &CurveRegion,
        frame: &Frame,
        whole: bool,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Made<BoundaryFace>, BridgeError> {
        let joins: Vec<LoopJoins> = if whole {
            one.joins.iter().cloned().map(Some).collect()
        } else {
            Vec::new()
        };
        let region = core::slice::from_ref(&one.region);
        let m = step(budget, cx, |cx| {
            Ok(scx_make::sheet_joined(region, &[joins], frame, cx)?)
        })?;
        let [face] = m.faces.faces.as_slice() else {
            return Err(BridgeError::Regions(m.faces.faces.len()));
        };
        Ok(Made {
            body: m.body,
            faces: BoundaryFace::of(*face, None, None),
        })
    }
}

/// Refuses the region of one loop two of whose curves are proved to cross away from a corner they
/// share, the strip between them wider than the resolution. [`region_of_curves`] gives all that
/// lies within a corner's reach (some hundredths of a millimetre for curves of a few) to the
/// corner, so it passes two neighbours that cross again in there. The refusal is the one it has
/// for a crossing further off.
// perf: the box pairs of the loop, and the crossings of neighbours that turn enough to meet again.
fn uncrossed(
    one: &CurveRegion,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BridgeError> {
    match loop_crossing_wider(one.region.outer().segments(), res, budget, stop) {
        Ok(LoopCrossing::Crosses {
            segments: [a, b], ..
        }) => {
            let given = |segment| {
                let at = SegmentRef {
                    in_loop: LoopId::Outer,
                    segment,
                };
                one.region.given(at).unwrap_or(at)
            };
            Err(BridgeError::Region(CurveRegionsError::Loop {
                piece: 0,
                cause: PlanarError::Crossing {
                    a: given(a),
                    b: given(b),
                },
            }))
        }
        Err(CrossError::Exhausted(e)) => Err(e.into()),
        Err(CrossError::Stopped(e)) => Err(e.into()),
        // A doubt is no proof of a crossing, and `loop_crossing_wider` has no other error.
        Ok(_) | Err(_) => Ok(()),
    }
}

/// The knots and poles a curve stores, one for a curve that is not a spline.
fn numbers(c: &Curve) -> u64 {
    match c {
        Curve::Nurbs(n) => (n.points().len() + n.knots().len()) as u64,
        _ => 1,
    }
}

/// The units the search for a fold in a network's patch may take before the plane region is asked in
/// its place, and as many more for each point of the net. Of 10,400 patches the largest count that
/// decided was 20,648, on a net of 396 points; the six not decided took ten million and more, up
/// to seven seconds.
const FOLD_UNITS: u64 = 1 << 16;
/// See [`FOLD_UNITS`].
const FOLD_UNITS_A_POINT: u64 = 64;

/// A curve of a network whose patch is asked.
#[derive(Clone, Copy)]
struct Placed<'a> {
    side: &'a PatchSide,
    /// Its number, as the caller counts the curves.
    id: usize,
    /// Whether it is held to a face.
    held: bool,
}

/// A network whose patch is asked whether it lies over itself.
struct Network<'a> {
    /// Its u-curves, then its v-curves.
    ways: [Vec<Placed<'a>>; 2],
    /// Whether they are listed in the order the patch has them, not as they were given.
    in_order: bool,
    /// Whether the patch is from `scx_make::gordon_or_flat` or `gordon_across_or_flat`, which leave
    /// it to be unfolded or refused here.
    or_flat: bool,
}

impl<'a> Network<'a> {
    /// The curves `ways` as they were given, each way's first the number `at`, its first and last
    /// `held` to a face or not.
    fn given(ways: [&'a [PatchSide]; 2], at: [usize; 2], held: [[bool; 2]; 2]) -> Self {
        let [us, vs] = ways;
        let ([at_u, at_v], [held_u, held_v]) = (at, held);
        let list = |cs: &'a [PatchSide], at: usize, [first, end]: [bool; 2]| {
            let last = cs.len().saturating_sub(1);
            let one = |(k, side)| Placed {
                side,
                id: at + k,
                held: (k == 0 && first) || (k == last && end),
            };
            cs.iter().enumerate().map(one).collect()
        };
        Self {
            ways: [list(us, at_u, held_u), list(vs, at_v, held_v)],
            in_order: false,
            or_flat: true,
        }
    }

    /// The curves in the order the patch has them (`scx_make::gordon`'s "Its side"): the u-curves
    /// rising along the first v-curve, as it is drawn, then the v-curves rising along the first of
    /// the u-curves so placed. A curve collapsed to a point has no order along it and is passed
    /// over.
    fn ordered(
        &self,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<[Vec<Placed<'a>>; 2], BridgeError> {
        let [us, vs] = &self.ways;
        if self.in_order {
            return Ok([us.clone(), vs.clone()]);
        }
        let mut rising = |cs: &[Placed<'a>], along: &[Placed<'a>]| {
            let Some(line) = along.iter().find(|l| !is_point(l.side, zone)) else {
                return Ok(cs.to_vec());
            };
            let mut at = Vec::with_capacity(cs.len());
            for c in cs {
                let (met, _) = meets(line.side, c.side, zone, budget, stop)
                    .map_err(|cause| BridgeError::Inner { curve: c.id, cause })?;
                at.push((met.into_iter().fold(f64::INFINITY, f64::min), *c));
            }
            at.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ok::<_, BridgeError>(at.into_iter().map(|(_, c)| c).collect())
        };
        let us = rising(us, vs)?;
        let vs = rising(vs, &us)?;
        Ok([us, vs])
    }

    /// `made`, the network's patch, unless it lies over itself in one plane by more than the zone
    /// ([`NurbsSurface::planar_fold`]). Then the face is the plane region inside the loop of the
    /// outer curves, as [`flat_loop`] has it, where that region holds the network: every curve
    /// inside runs in it, and at its middle each held curve has it on the side the patch leaves it
    /// to. The patch lies in the plane, so the faces its curves are held to are tangent to the
    /// plane there (for G2, and do not bend out of it), and the region owes what the patch does.
    ///
    /// Where the search does not decide whether the patch folds, or is cut short ([`folds`]), the
    /// region stands in for it too: the flat face that the outline, the curves inside and the held
    /// sides ask for. A patch that covers its image once has that region as its image, but that it
    /// does is what is not known here: the two need not cover the same, and their parameters
    /// differ. A loop that crosses itself, a curve that leaves the region or a held side turned
    /// back shows that the patch folds. Where no region stands in, a search cut short is made
    /// again to its end; it can end undecided like any other, and then the patch stays, unsaid,
    /// unless it is a network's and turns back on itself (`scx_make::surface_turns_back`, #4531).
    ///
    /// Asked of the patch, not of its corners: a side that comes back on itself, a curve inside or
    /// a held side folds it where no corner shows. A net not planar to the zone is asked no more
    /// than that.
    ///
    /// All of it, the search cut short included, is charged to `budget`.
    fn unfolded(
        &self,
        made: Made<BoundaryFace>,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Made<BoundaryFace>, BridgeError> {
        let (res, stop) = (cx.doc.resolution(), cx.stop);
        let zone = res.zone().mm();
        let Some(patch) = made.body.face(made.faces.face).map(|f| f.surface().clone()) else {
            return Ok(made);
        };
        let Surface::Nurbs(net) = &patch else {
            return Ok(made);
        };
        let found = folds(net, zone, true, budget, stop)?;
        // where the patch lies over itself; `None` where that is not decided
        let shown = match found {
            Some(PlanarFold::NotPlanar | PlanarFold::Unfolded) => return Ok(made),
            Some(PlanarFold::Folds([at, _])) => Some(patch.point(at)),
            Some(PlanarFold::Undecided) | None => None,
        };
        // no region to stand in: a patch that is not shown to fold stays
        let without = |made, budget: &mut Budget| match settled(found, || {
            folds(net, zone, false, budget, stop)
        })? {
            Some(PlanarFold::Folds([at, _])) => Err(BridgeError::Folds {
                at: patch.point(at),
            }),
            _ if self.or_flat => runs_on(net, budget, stop).map(|()| made),
            _ => Ok(made),
        };
        let ways = self.ordered(zone, budget, stop)?;
        let [us, vs] = &ways;
        let ([u0, .., u1], [v0, .., v1]) = (us.as_slice(), vs.as_slice()) else {
            return without(made, budget);
        };
        let sides = [u0, v1, u1, v0].map(|c| c.side.clone());
        let Some(flat) = PlaneLoop::of(&sides, zone, budget, stop)? else {
            return without(made, budget);
        };
        let (one, frame) = match flat.region(res, budget, stop) {
            // a side the region can't read tells nothing of the patch
            Err(BridgeError::Region(
                CurveRegionsError::Spans { .. } | CurveRegionsError::NotRead { .. },
            )) if shown.is_none() => return without(made, budget),
            found => found?,
        };
        let held = [u0, u1, v0, v1].map(|c| c.held);
        if let Some(turned) = turns_back(held, &patch, net.domain(), &frame) {
            let at = shown.unwrap_or(turned);
            return Err(BridgeError::Folds { at });
        }
        let Some(inner) = holds(&ways, &one, &frame, zone, budget, stop)? else {
            return without(made, budget);
        };
        let mut face = PlaneLoop::sheet(&one, &frame, true, budget, cx)?;
        face.faces.basis = join(made.faces.basis, inner.owes);
        Ok(face)
    }
}

/// Refuses a network's patch that turns back on itself, as `scx_make::gordon` does.
fn runs_on(net: &NurbsSurface<3>, budget: &mut Budget, stop: &Stop) -> Result<(), BridgeError> {
    match scx_make::surface_turns_back(net, budget, stop).map_err(BridgeError::Patch)? {
        Some(uv) => Err(BridgeError::Patch(PatchError::Refused(
            PatchRefusal::SurfaceTurnsBack { uv },
        ))),
        None => Ok(()),
    }
}

/// What a search [`found`](folds): only one that was cut short can tell more if it is made `again`.
/// One that ended by itself, undecided too, would end the same.
fn settled<E>(
    found: Option<PlanarFold>,
    again: impl FnOnce() -> Result<Option<PlanarFold>, E>,
) -> Result<Option<PlanarFold>, E> {
    match found {
        Some(_) => Ok(found),
        None => again(),
    }
}

/// Whether the patch `net` lies over itself in one plane ([`NurbsSurface::planar_fold`]). With
/// `short`, a search is cut off past [`FOLD_UNITS`] and [`FOLD_UNITS_A_POINT`] where the `budget`
/// has more left than that: `None`. That is not [`PlanarFold::Undecided`], the answer of a search
/// that ended by itself, which it would give again. What either spent is charged to `budget`.
// perf: where nothing stands in for the patch, a search cut short is made again to its end.
fn folds(
    net: &NurbsSurface<3>,
    zone: f64,
    short: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<PlanarFold>, BridgeError> {
    stop.check()?;
    let points = net.points().points().len() as u64;
    let enough = FOLD_UNITS.saturating_add(points.saturating_mul(FOLD_UNITS_A_POINT));
    let ask = |budget: &mut Budget| {
        // the first look goes through the net's points and charges nothing itself: a unit for each
        // 64, as passes that only look are charged
        budget
            .charge(points.div_ceil(64))
            .map_err(NurbsSurfaceError::Exhausted)?;
        net.planar_fold(zone, &mut |_| TrimSide::Inside, stop, budget)
    };
    if !short || budget.remaining() <= enough {
        return ask(budget).map(Some).map_err(BridgeError::Fold);
    }
    let mut share = Budget::new(enough);
    let found = ask(&mut share);
    budget.record(share.used());
    // the charge that ran past the share may have run past the whole
    budget.charge(0)?;
    match found {
        Err(NurbsSurfaceError::Exhausted(_)) => Ok(None),
        found => found.map(Some).map_err(BridgeError::Fold),
    }
}

/// The middle of the first `held` curve (the first and last u-curve, the first and last v-curve) at
/// which the plane region with the normal of `frame` lies on the side of the face that holds it,
/// not on the one the network's `patch`, `over` its parameters, leaves it to. Both run the loop of
/// the outer curves the same way round, so the region lies where the patch does if the patch's
/// normal at the curve is the region's. Read at the curve's middle alone: a patch with a singular
/// place on a held curve can leave it to the other side further along, which this does not tell.
fn turns_back(held: [bool; 4], patch: &Surface, over: Extent2d, frame: &Frame) -> Option<Point3> {
    let (lo, mid, hi) = (over.min(), over.mid(), over.max());
    let (above, below) = (Approach::Above, Approach::Below);
    // the first and last u-curve run along v's ends, the v-curves along u's
    let places = [
        (Point2::new(mid.x, lo.y), [above, above]),
        (Point2::new(mid.x, hi.y), [above, below]),
        (Point2::new(lo.x, mid.y), [above, above]),
        (Point2::new(hi.x, mid.y), [below, above]),
    ];
    let mut held = held.into_iter().zip(places).filter(|(held, _)| *held);
    let (_, (uv, _)) = held.find(|(_, (uv, side))| {
        let normal = patch.normal(*uv, *side);
        !normal.is_some_and(|n| n.as_vec().dot(frame.z().as_vec()) > 0.0)
    })?;
    Some(patch.point(uv))
}

/// The curves inside a network lie in its region ([`holds`]).
struct Held {
    /// What that rests on where it is not proved.
    owes: Option<Basis>,
}

/// Refuses the first curve inside a network, `ways` its curves in the patch's order, that leaves
/// the region `one` in `frame` by more than the zone, with a point of it outside
/// ([`BridgeError::OutsideLoop`]). Each is read between the outer curves it crosses (the patch is
/// cut there where it runs on past them), and cut where it comes within the zone of the loop
/// ([`Curve::meetings`]): between two such places it stays on one side, so its middle tells, and a
/// middle not proved further than the zone from the loop is on it.
///
/// `None` where a curve is not found to run from the one outer curve it crosses to the other: with
/// no such stretch to read there is nothing to say of where it lies.
///
/// What holding them owes: [`Owed::InnerMeetings`] where the places a curve was cut at are not
/// proved to be all, as where it leaves a side along it. Its pieces then have to be proved inside
/// at their middles; one on the loop is refused as one outside is.
fn holds(
    ways: &[Vec<Placed<'_>>; 2],
    one: &CurveRegion,
    frame: &Frame,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Held>, BridgeError> {
    let [us, vs] = ways;
    let mut owes = None;
    for (own, across) in [(us, vs), (vs, us)] {
        let ([own0, inner @ .., own1], [across0, .., across1]) =
            (own.as_slice(), across.as_slice())
        else {
            continue;
        };
        for Placed { side: c, id, .. } in inner {
            let mut all = true;
            let mut cuts = |sides: &[&Placed<'_>]| {
                let mut out = Vec::new();
                for s in sides {
                    let (at, proved) = meets(c, s.side, zone, budget, stop)
                        .map_err(|cause| BridgeError::Inner { curve: *id, cause })?;
                    out.extend(at);
                    all &= proved;
                }
                Ok::<_, BridgeError>(out)
            };
            let [from, to] = [cuts(&[across0])?, cuts(&[across1])?];
            if from.is_empty() || to.is_empty() {
                return Ok(None);
            }
            let mut ts = [from, to].concat();
            let lo = ts.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = ts.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if lo >= hi {
                return Ok(None);
            }
            let beside = cuts(&[own0, own1])?;
            ts.extend(beside.into_iter().filter(|t| lo < *t && *t < hi));
            ts.sort_by(f64::total_cmp);
            ts.dedup();
            for w in ts.windows(2) {
                let &[a, b] = w else { continue };
                // the region's segments, gone through for each place
                stop.check().map_err(BridgeError::Stopped)?;
                budget
                    .charge(one.region.outer().segments().len() as u64)
                    .map_err(BridgeError::Exhausted)?;
                let p = c.curve.point(0.5 * (a + b));
                let q = frame.to_local(p);
                let place = one
                    .region
                    .classify(Point2::new(q.x, q.y))
                    .map_err(|cause| {
                        BridgeError::Region(CurveRegionsError::Loop { piece: 0, cause })
                    })?;
                if place == Place::Outside || (place == Place::Boundary && !all) {
                    return Err(BridgeError::OutsideLoop { curve: *id, at: p });
                }
            }
            if !all {
                // sampled: the search's places, not proved to be all (Owed::InnerMeetings)
                owes = Some(Basis::Sampled {
                    owed: Owed::InnerMeetings,
                });
            }
        }
    }
    Ok(Some(Held { owes }))
}

/// What two readings of one face owe together.
fn join(a: Option<Basis>, b: Option<Basis>) -> Option<Basis> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.join(b)),
        (a, b) => a.or(b),
    }
}

/// The parameters of `c` where it comes within the `zone` of `side`: a point's, both ends of a
/// stretch's; for a side collapsed to a point, the ends of `c` there. With whether they are proved
/// to be all.
fn meets(
    c: &PatchSide,
    side: &PatchSide,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<f64>, bool), CurveError> {
    if is_point(side, zone) {
        let p = side.curve.point(side.interval.min());
        let ends = [c.interval.min(), c.interval.max()].into_iter();
        let at = ends.filter(|t| c.curve.point(*t).distance(p) <= zone);
        return Ok((at.collect(), true));
    }
    let met = c
        .curve
        .meetings(c.interval, &side.curve, side.interval, zone, budget, stop)?;
    let at = |m: &Meeting| match m {
        Meeting::Point { t: [t, _], .. } => [*t, *t],
        Meeting::Overlap { over: [o, _], .. } => [o.min(), o.max()],
    };
    let all = met.proved && met.owed.is_none();
    Ok((met.meets.iter().flat_map(at).collect(), all))
}

/// A side collapsed to a point within the `zone`: its ends and its middle meet.
pub(crate) fn is_point(s: &PatchSide, zone: f64) -> bool {
    let (a, b) = (s.interval.min(), s.interval.max());
    s.curve.point(a).distance(s.curve.point(b)) <= zone
        && s.curve.point(0.5 * (a + b)).distance(s.curve.point(a)) <= zone
}

/// Whether each of the loop's `sides` is run as it is given (`true`) or the other way, as the
/// patch maker chains them (`scx_make::coons`): the first runs towards an end of the second,
/// each next one on from where the one before it ends, and the last ends where the first starts.
/// `None` where an end meets nothing within the `zone` (the loop does not close).
fn loop_runs(sides: &[&PatchSide; 4], zone: f64) -> Option<[bool; 4]> {
    let ends = |s: &PatchSide| {
        [
            s.curve.point(s.interval.min()),
            s.curve.point(s.interval.max()),
        ]
    };
    let [first, second, ..] = *sides;
    let ([a0, a1], [b0, b1]) = (ends(first), ends(second));
    let near = |q: Point3| q.distance(b0).min(q.distance(b1));
    // the runs with the first as told, where the last ends where the first starts
    let chain = |first_runs: bool| {
        let (start, mut prev) = if first_runs { (a0, a1) } else { (a1, a0) };
        let mut runs = [first_runs; 4];
        for (s, run) in sides.iter().zip(runs.iter_mut()).skip(1) {
            let [p, q] = ends(s);
            if p.distance(prev) <= zone {
                (*run, prev) = (true, q);
            } else if q.distance(prev) <= zone {
                (*run, prev) = (false, p);
            } else {
                return None;
            }
        }
        (prev.distance(start) <= zone).then_some(runs)
    };
    match (near(a0) <= zone, near(a1) <= zone) {
        (false, false) => None,
        (true, false) => chain(false),
        (false, true) => chain(true),
        // both its ends lie on the second's: the other way where only that closes
        (true, true) => chain(true).or_else(|| chain(false)),
    }
}

/// A network with a first or last curve held G1 or G2 (`scx_make::gordon_across`, row
/// `PT37d`), its inner curves refused if held. Held in one direction, that direction is taken
/// as the u-curves (the pin swaps the families likewise); held both ways, as given (#23840).
fn held_network(
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Made<BoundaryFace>, BridgeError> {
    let doc = *cx.doc;
    let held = |cs: &[BoundaryCurve]| cs.iter().any(|c| c.order != EndOrder::G0);
    // (curves, index of its first curve) of the first direction, then of the other.
    let ((hu, hu0), (hv, hv0)) = if held(v) && !held(u) {
        ((v, u.len()), (u, 0))
    } else {
        ((u, 0), (v, u.len()))
    };
    let sides = |cs: &[BoundaryCurve], at: usize| -> Result<Vec<PatchSide>, BridgeError> {
        cs.iter()
            .enumerate()
            .map(|(k, c)| side_of(at + k, c, doc))
            .collect()
    };
    let (us, vs) = (sides(hu, hu0)?, sides(hv, hv0)?);
    let faces = [held_ends(hu, hu0, u, v)?, held_ends(hv, hv0, u, v)?];
    let order = |cs: &[BoundaryCurve], e: usize| {
        let c = if e == 0 { cs.first() } else { cs.last() };
        c.map_or(EndOrder::G0, |c| c.order)
    };
    let strength = |cs: &[BoundaryCurve], e: usize| {
        let c = if e == 0 { cs.first() } else { cs.last() };
        c.and_then(|c| c.strength)
    };
    let mut across: [[Option<AcrossFace<'_>>; 2]; 2] = [[None, None], [None, None]];
    for ((f, cs), slots) in faces.iter().zip([hu, hv]).zip(&mut across) {
        for (e, (h, slot)) in f.iter().zip(slots.iter_mut()).enumerate() {
            *slot = h.as_ref().map(|(body, edges)| AcrossFace {
                body,
                edges,
                order: order(cs, e),
                strength: strength(cs, e),
            });
        }
    }
    let held = across.map(|way| way.map(|a| a.is_some()));
    let network = Network::given([&us, &vs], [hu0, hv0], held);
    let m = step(budget, cx, |cx| {
        scx_make::gordon_across_or_flat(&us, &vs, across, cx).map_err(BridgeError::Patch)
    })?;
    let made = Made {
        body: m.body,
        faces: BoundaryFace::of(
            m.faces.face,
            m.faces.basis,
            largest(m.faces.us.iter().chain(&m.faces.vs)),
        ),
    };
    network.unfolded(made, budget, cx)
}

/// The faces held at the first and last of `cs` (curve `at` the first), refusing a held inner
/// curve; `u` and `v` for the count refusal.
#[allow(clippy::type_complexity)]
fn held_ends<'c>(
    cs: &'c [BoundaryCurve],
    at: usize,
    u: &[BoundaryCurve],
    v: &[BoundaryCurve],
) -> Result<[Option<(&'c Brep, Vec<EdgeId>)>; 2], BridgeError> {
    let last = cs.len().saturating_sub(1);
    if let Some(k) = cs
        .iter()
        .enumerate()
        .position(|(k, c)| k != 0 && k != last && c.order != EndOrder::G0)
    {
        return Err(BridgeError::InnerHeld { curve: at + k });
    }
    let (Some(first), Some(end)) = (cs.first(), cs.last()) else {
        return Err(BridgeError::Curves {
            us: u.len(),
            vs: v.len(),
        });
    };
    Ok([across_of(at, first)?, across_of(at + last, end)?])
}

/// `made` sewn into `target` along the edges they share (the pin's `boundary_join`): one body,
/// refused when they share no edge.
///
/// # Errors
///
/// [`BridgeError::Stitch`]; [`BridgeError::NoSharedEdge`] when the stitch joined nothing.
pub fn boundary_join(target: &Brep, made: &Brep, cx: &mut Cx<'_>) -> Result<Brep, BridgeError> {
    let s = stitch(&[target, made], Want::Sheets, cx).map_err(BridgeError::Stitch)?;
    if s.report.joined.is_empty() && s.report.identified.is_empty() {
        return Err(BridgeError::NoSharedEdge);
    }
    Ok(s.done.body)
}

impl scx_brep::Located for BridgeError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::FlatCorner { at, .. }
            | Self::Corner { at, .. }
            | Self::ShortRun { at, .. }
            | Self::Folds { at }
            | Self::OutsideLoop { at, .. } => at.loci(),
            Self::ChainCorner { edges, at, .. } => {
                let mut out = at.loci();
                out.extend(edges.iter().flat_map(scx_brep::Located::loci));
                out
            }
            Self::Seam(c0) => c0.loci(),
            Self::Frames(c0) => c0.loci(),
            Self::Patch(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Stitch(c0) => c0.loci(),
            Self::BoundaryCount(..)
            | Self::Samples(..)
            | Self::Crown(..)
            | Self::StationCount { .. }
            | Self::NotFinite { .. }
            | Self::NoLeave { .. }
            | Self::NoLength { .. }
            | Self::LoopGap { .. }
            | Self::BetweenStations(..)
            | Self::AlignSeam
            | Self::ClosedOpen
            | Self::ClosedBothWays { .. }
            | Self::ClosedAndOpen { .. }
            | Self::ClosedHeld { .. }
            | Self::Coincide
            | Self::GapPastZone { .. }
            | Self::Curves { .. }
            | Self::Points { .. }
            | Self::NoSharedEdge
            | Self::NoFace { .. }
            | Self::InnerHeld { .. }
            | Self::PointInside { .. }
            | Self::StrengthUnheld { .. }
            | Self::Miss { .. }
            | Self::NoSide { .. }
            | Self::Exhausted(..)
            | Self::Stopped(..)
            | Self::Region(..)
            | Self::Regions(..)
            | Self::Unfit { .. }
            | Self::Inner { .. }
            | Self::Fold(..)
            | Self::Unsupported(..)
            | Self::Blend(..)
            | Self::Gap(..)
            | Self::Foot(..)
            | Self::Row(..)
            | Self::Fit(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_curve::Line;

    use super::*;

    /// Stretches get spans by their length, at least four, more only where asked, and no more than
    /// there are.
    #[test]
    fn stretches_share_their_spans_and_refine_where_asked() {
        let ends = vec![0.0, 0.5, 0.505, 1.0];
        let mut s = Stretches::new(ends.clone(), 40, 400).unwrap();
        assert_eq!(s.spans, [20, 4, 20]);
        let (at, held) = s.stations();
        assert_eq!((at.len(), held), (45, vec![0, 20, 24, 44]));
        assert_eq!((at[20], at[24], at[44]), (0.5, 0.505, 1.0));
        // only the stretch that holds the place
        assert!(s.refine(&[0.502], 3));
        assert_eq!(s.spans, [20, 12, 20]);
        // everywhere, and then no more than there are: the largest give way
        assert!(s.refine(&[], 5));
        assert_eq!(s.spans, [100, 60, 100]);
        assert!(s.refine(&[], 4));
        assert_eq!(s.spans, [133; 3]);
        assert!(!s.refine(&[], 4));
        // more stretches than spans
        assert!(Stretches::new(ends, 40, 2).is_none());
    }

    /// The folded patch over the lines round (6, 6) with a third line inside is asked under every
    /// grant: it ends as the flat face or as exhausted, never as another refusal, and one unit
    /// less than the least grant that is enough is not enough. A stop is told as a stop, though
    /// the patch is there.
    #[test]
    fn a_patch_is_asked_within_the_budget_and_the_stop() {
        let line = |a: [f64; 2], b: [f64; 2]| {
            let [p, q] = [a, b].map(|p| Point3::new(p[0], p[1], 0.0));
            let over = Extent1d::new(0.0, 1.0).unwrap();
            PatchSide::new(Curve::Line(Line::through(p, q).unwrap()), over)
        };
        let us = [
            line([0.0, 0.0], [20.0, 0.0]),
            line([0.0, 8.0], [14.4, 2.4]),
            line([0.0, 20.0], [6.0, 6.0]),
        ];
        let vs = [line([0.0, 0.0], [0.0, 20.0]), line([20.0, 0.0], [6.0, 6.0])];
        let network = Network::given([&us, &vs], [0, 3], [[false; 2]; 2]);
        let doc = Document::default();
        let run = |grant: u64, stopped: bool| {
            let (stop, mut scratch) = (Stop::new(), Scratch::new());
            let whole = Settings::new();
            let mut cx = Cx::new(&doc, &whole, &mut scratch, &stop, &NoTrace);
            let m = scx_make::gordon_or_flat(&us, &vs, &mut cx).unwrap();
            let made = Made {
                body: m.body,
                faces: BoundaryFace::of(m.faces.face, None, None),
            };
            if stopped {
                stop.set();
            }
            let mut cx = Cx::new(&doc, &whole, &mut scratch, &stop, &NoTrace);
            let made = network.unfolded(made, &mut Budget::new(grant), &mut cx)?;
            let face = made.body.face(made.faces.face).unwrap();
            assert!(matches!(face.surface(), Surface::Plane(_)));
            Ok::<_, BridgeError>(())
        };
        let (mut few, mut enough) = (0, 1 << 20);
        run(enough, false).unwrap();
        while enough - few > 1 {
            let grant = few + (enough - few) / 2;
            match run(grant, false) {
                Ok(()) => enough = grant,
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
                    few = grant;
                }
            }
        }
        let e = run(1 << 20, true);
        assert!(matches!(e, Err(BridgeError::Stopped(_))), "{e:?}");
    }

    /// A line from `a` to `b` in the plane, over 0 to 1.
    fn drawn(a: [f64; 2], b: [f64; 2]) -> PatchSide {
        let [p, q] = [a, b].map(|p| Point3::new(p[0], p[1], 0.0));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        PatchSide::new(Curve::Line(Line::through(p, q).unwrap()), over)
    }

    /// A cubic on the points `c` in the plane.
    fn cubic(c: [[f64; 2]; 4]) -> PatchSide {
        let knots = [[0.0; 4], [1.0; 4]].concat();
        let knots = scx_nurbs::KnotVector::new(3, knots).unwrap();
        let points = c.map(|p| [p[0], p[1], 0.0]).to_vec();
        let c = scx_nurbs::NurbsCurve::<3>::new(knots, points, None).unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        PatchSide::new(Curve::Nurbs(std::sync::Arc::new(c)), over)
    }

    /// What the patch over `sides` is found to be under `grant` where no region can stand in for
    /// it (the network has one curve only the one way), with the units spent; and the same of the
    /// first, short search alone.
    #[allow(clippy::type_complexity)]
    fn without_a_region(
        sides: &[PatchSide; 4],
        grant: u64,
    ) -> [(Result<Option<PlanarFold>, BridgeError>, u64); 2] {
        let doc = Document::default();
        let (stop, mut scratch, all) = (Stop::new(), Scratch::new(), Settings::new());
        let mut cx = Cx::new(&doc, &all, &mut scratch, &stop, &NoTrace);
        let m = scx_make::coons(sides, &mut cx).unwrap();
        let faces = BoundaryFace::of(m.faces.face, None, None);
        let patch = m.body.face(m.faces.face).unwrap().surface().clone();
        let Surface::Nurbs(net) = &patch else {
            panic!("{patch:?}");
        };
        let mut first = Budget::new(grant);
        let zone = doc.resolution().zone().mm();
        let short = folds(net, zone, true, &mut first, &stop);
        let [s0, s1, s2, _] = sides.each_ref();
        let place = |side, id| Placed {
            side,
            id,
            held: false,
        };
        let network = Network {
            ways: [vec![place(s0, 0), place(s2, 1)], vec![place(s1, 2)]],
            in_order: true,
            or_flat: false,
        };
        let mut budget = Budget::new(grant);
        let made = Made {
            body: m.body,
            faces,
        };
        let kept = network.unfolded(made, &mut budget, &mut cx).map(|made| {
            let face = made.body.face(made.faces.face).unwrap();
            assert!(matches!(face.surface(), Surface::Nurbs(_)), "the patch");
            None
        });
        [(kept, budget.used()), (short, first.used())]
    }

    /// A network's flat patch whose fold is not decided, and for which no region stands in, is refused
    /// where it turns back on itself, and kept where it does not.
    #[test]
    fn a_flat_patch_that_stays_does_not_turn_back() {
        let doc = Document::default();
        for (far, turns) in [([6.0, 6.0], true), ([18.0, 18.0], false)] {
            let corners = [[0.0, 0.0], [0.0, 20.0], [20.0, 0.0], far];
            let points = corners.map(|[x, y]| [x, y, 0.0]).to_vec();
            let line = || scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = scx_nurbs_surface::Net::new(2, 2, points).unwrap();
            let net = NurbsSurface::new(line(), line(), net, None).unwrap();
            assert!(net.is_planar(doc.resolution().zone().mm()));
            let got = runs_on(&net, &mut Budget::new(1 << 20), &Stop::new());
            let refused = matches!(
                got,
                Err(BridgeError::Patch(PatchError::Refused(
                    PatchRefusal::SurfaceTurnsBack { .. }
                )))
            );
            assert_eq!((refused, got.is_ok()), (turns, !turns), "{far:?}: {got:?}");
        }
    }

    /// Only a search that was cut short is made again. One that ends undecided by itself is not: it
    /// would cost as much again and tell the same.
    #[test]
    fn a_search_undecided_by_itself_is_made_once() {
        for found in [PlanarFold::Undecided, PlanarFold::Unfolded] {
            let mut made = 0;
            let got = settled(Some(found), || {
                made += 1;
                Ok::<_, BridgeError>(None)
            });
            assert_eq!((got.unwrap(), made), (Some(found), 0));
        }
        let got = settled(None, || Ok::<_, BridgeError>(Some(PlanarFold::Undecided)));
        assert_eq!(got.unwrap(), Some(PlanarFold::Undecided));
    }

    /// A search cut short is made again on what it left of the grant, not on a new one. The patch
    /// is one whose search takes millions of units.
    #[test]
    fn a_search_cut_short_is_made_again_on_the_same_grant() {
        let sides = [
            [[-0.26, 9.03], [5.12, 3.34], [18.48, -1.02], [29.63, -11.32]],
            [
                [29.63, -11.32],
                [26.72, -1.11],
                [24.11, 5.26],
                [15.31, 11.67],
            ],
            [[15.31, 11.67], [8.38, 14.49], [0.63, 27.93], [-8.99, 28.96]],
            [
                [-8.99, 28.96],
                [-5.72, 21.45],
                [-2.29, 18.06],
                [-0.26, 9.03],
            ],
        ]
        .map(cubic);
        let [_, (short, cut)] = without_a_region(&sides, 1 << 17);
        assert_eq!(short.unwrap(), None);
        assert!(cut > FOLD_UNITS, "{cut}");
        // the first search takes all of the grant, or leaves some of it to the second
        for grant in [cut - 1, cut, cut + 1, cut + 20_000] {
            let [(kept, used), _] = without_a_region(&sides, grant);
            let e = kept.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
            assert!(
                (grant..grant + 1000).contains(&(used - 1)),
                "{grant} {used}"
            );
        }
    }

    /// A curve inside that is not found to reach both outer curves it crosses has no stretch to
    /// read, and is not called held.
    #[test]
    fn a_curve_inside_is_held_only_from_side_to_side() {
        let sides = [
            drawn([0.0, 0.0], [20.0, 0.0]),
            drawn([20.0, 0.0], [6.0, 6.0]),
            drawn([0.0, 20.0], [6.0, 6.0]),
            drawn([0.0, 0.0], [0.0, 20.0]),
        ];
        let (doc, stop) = (Document::default(), Stop::new());
        let (res, mut budget) = (doc.resolution(), Budget::unlimited());
        let zone = res.zone().mm();
        let flat = PlaneLoop::of(&sides, zone, &mut budget, &stop).unwrap();
        let (one, frame) = flat.unwrap().region(res, &mut budget, &stop).unwrap();
        let [s0, s1, s2, s3] = sides.each_ref();
        let mut found = |a, b| {
            let inner = drawn(a, b);
            let place = |side, id| Placed {
                side,
                id,
                held: false,
            };
            let ways = [
                vec![place(s0, 0), place(&inner, 1), place(s2, 2)],
                vec![place(s3, 3), place(s1, 4)],
            ];
            let held = holds(&ways, &one, &frame, zone, &mut budget, &stop).unwrap();
            held.map(|h| h.owes)
        };
        assert_eq!(found([0.0, 8.0], [14.4, 2.4]), Some(None));
        // short of the second side, short of the last, short of both
        assert_eq!(found([0.0, 8.0], [10.0, 3.0]), None);
        assert_eq!(found([1.0, 8.0], [14.4, 2.4]), None);
        assert_eq!(found([1.0, 8.0], [10.0, 3.0]), None);
    }
}
