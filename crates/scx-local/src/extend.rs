// Written for solidcorex. Apache-2.0.
//! A sheet grown past its boundary edges (research 78 LO8, §2.1 Extend):
//! [`extend_sheet`] for line, arc, ellipse and spline edges on planes (the pin's
//! `trim_extend`), and for the edges of cylinders, cones, spheres and tori whose curves at a
//! distance are again closed-form curves (`LO8n`).
//!
//! Each picked edge `e` on face `f` (surface `S`) moves `by` outward across `f`, the
//! distance measured along `S` (geodesically; on a plane, straight): it becomes
//! the curve where `S` meets a **wall** `W_e`, built in closed form from `e`'s curve and the
//! outward direction `o = t × N` (`t` the loop's direction along `e`, `N` the natural normal;
//! the face lies to the left of its uses):
//!
//! - a line on a plane: the plane through the line moved `by·o`, square to `o`; the new edge
//!   is the line moved `by·o`;
//! - an arc on a plane: the cylinder about the arc's axis of radius `r ± by`; the new edge is
//!   the circle of that radius (refused where the radius would reach the centre);
//! - an ellipse arc or a NURBS curve on a plane: the new edge is its offset in the plane over
//!   the edge's interval ([`Curve::planar_offset`], proved within a tenth of the tolerance as
//!   the pin's `trim_extend::offset` asked, else [`ExtendUnsupported::Offset`]), its wall
//!   that offset raised square to the plane through the work box, as the exact net of the
//!   extrusion; a NURBS curve within the tolerance of a line ([`Curve::line_within`], the
//!   pin's `is_straight`) moves as that line;
//! - a cross-section circle of a cylinder: the plane square to the axis moved `by` along
//!   it; the new edge is the circle moved so;
//! - a ruling of a cylinder: the ruling turned `by/r` about the axis, its wall the plane
//!   through the axis and the new ruling (a turn of a full period or more wraps the face onto
//!   itself and is refused; of a sheet of several faces round the axis, one past the room its
//!   other side leaves, [`round`]);
//! - a parallel of a cone: the circle moved `by` along the generators (its height changes by
//!   `by/√(1 + k²)`, `k` the slope), its wall the plane square to the axis there;
//! - any circle on a sphere: the circle whose polar angle about its own axis through the
//!   centre changes by `by/R`, its wall the plane square to that axis;
//! - a parallel of a torus: the parallel whose tube angle changes by `by/r`, its wall the
//!   plane square to the axis where the tube's tangent is steep (`|cos w| ≥ 1/√2`), else the
//!   coaxial cylinder through it, so the wall always crosses the meridians at 45° or more.
//!
//! - a ruling of a cone or a meridian of a torus or sphere, on a face of a sheet of several: the
//!   curve turned about the axis so that the length across at the edge's middle, along the
//!   parallel there, is `by` (the pin's side extension, measured at the side's middle); its wall
//!   the plane through the axis and the new curve. No curve at one distance from it is of its
//!   kind, so on a sheet of that one face it moves to its geodesic offset instead ([`curved`]).
//!
//! Each but the offset is exact, and each but the last two is the curve at a constant
//! geodesic distance from the edge (the surface's symmetry carries one to the other). A circle
//! off a cone's or torus's axis has no closed-form curve at a distance and is unsupported,
//! as are NURBS faces of several faces, holes or picked edges.
//!
//! A sheet of **one NURBS face** that is its surface's whole box, one edge picked along a
//! side of it past which one step of the surface is one distance all along
//! ([`scx_surface::distance_is_uniform`]: its rows across are one row moved square to itself),
//! grows as the pin's `one_face` / `surface_grown` grows it: the
//! surface continued past that side by [`scx_surface::extend_by_distance`] (the length across
//! the side's middle is `by`, to `1e-9 by`), the picked edge moved to the new side and the
//! edges along the two sides beside it run on along their iso curves. The box sides are read
//! exactly from the uses' straight pcurves (the pin samples them within ten tolerances).
//! Tangent and Curvature are the pin's mirror constructions, which start at the net's end:
//! a side inside the net is [`ExtendUnsupported::Continuation`]. As in the pin, more than one
//! picked edge is not grown. A one-face NURBS sheet trimmed within its surface (holes, not its
//! surface's whole box, or the edge along no one side of it), and one whose rows across the side
//! differ (a loft's end: solidcore#33017), grows its trim within the
//! surface instead, the surface continued past the sides of its box the new trim crosses
//! (the pin's `extend_trim_on_surface`, [`curved`]): every point of the new edge is the distance
//! from the old one. Where that is not built (the offset folds over itself, leaves the surface,
//! or does not meet the edges beside it), it is refused by that name (D102): the pin grows the
//! surface by one step after all and notes that the distance holds at the side's middle only
//! (`ExtendNote::MiddleOnly`). A caller whose distance is only a reach asks that step up front,
//! [`Measure::AtMiddle`].
//!
//! A sheet of **several NURBS faces** grows as the pieces of one surface where it is that
//! (the pin's `pieces_extended`), and otherwise **face by face** (SolidCraft's kernel
//! `continued`, PF3217): the picked edges and, across each side they lengthen onto a face
//! meeting it tangent, that face's continuing edge, each face grown alone as a one-face sheet
//! is and the seams kept shared ([`ExtendRefusal::PickAcross`] across a crease not picked on
//! both sides, [`ExtendRefusal::Parts`] where the grown faces do not meet again).
//! So does a sheet with a NURBS or procedural face picked beside faces neither route takes. There a
//! side runs on free past a corner where the face beside it cannot grow (its next edge carries
//! another face), as it does on a sheet of planes: the corner stays, and the rest of the side is an
//! edge of the grown face alone.
//!
//! A centre or pole reached, or passed, is refused ([`ExtendRefusal::PastCentre`]).
//!
//! **Flat** ([`Continuation::Ruled`], the pin's): the surface goes on straight along its tangent
//! across the edge. Where the surface is itself straight there (a plane, a cylinder or cone past a
//! circle square to its axis, a net's rulings past an edge square to them) that is the surface
//! itself; a face that is its surface's whole box is continued by its B-spline form's rows, each
//! straight on, one face, and the faces of a sheet each so, face by face; any other edge has no
//! run-off on its surface and is [`ExtendUnsupported::FlatRunOff`], for the caller to build the
//! strip from the edge (`scx_surfacing::law::law_extend` at 0).
//!
//! The surfaces themselves are extended through LO1 ([`scx_surface::extend`]), which is the
//! identity on analytic kinds: an analytic face stores no uv box, so only its trim moves, and
//! the trim moves exactly. On an analytic surface every [`Continuation`] is the surface
//! itself (it is `C∞`), so all three give one result.
//!
//! **The sides** follow the edges (LO3's engine: [`intersect_curve`] within the work box,
//! and each edge's interval between its moved ends with the curve kept running its way). At
//! each end `v` of a picked edge:
//!
//! - a **seam** (an edge shared by two faces of the sheet) at `v` runs on as its own curve to
//!   the wall; every boundary edge at `v` is then picked too, so the whole side rises from
//!   any one pick. Where the two faces' walls meet it at different places, it is shared to the
//!   nearer, and an edge of the other face alone goes on from there to its own wall
//!   ([`Measure::AllAlong`]; Brett, D108), unless the two places are within one vertex's and one
//!   edge's reach, which is one vertex at the nearer; at the middle ([`Measure::AtMiddle`]) the
//!   nearer's face moves on to the farther;
//! - a picked **neighbour** meets it where the moved curve crosses the neighbour's wall;
//! - an unpicked **straight neighbour** is lengthened along its line to the wall (a NURBS
//!   one within the tolerance of a line on a plane becomes that line);
//! - an unpicked **conic neighbour on a curved face** is lengthened along its own conic: a
//!   line or conic with an arc on an algebraic surface lies on it whole (a cylinder's or
//!   torus's circles, a cone's rulings, a sphere's meridians); a NURBS one is unsupported;
//! - an unpicked **curved neighbour on a plane** is kept, and a straight edge is added from
//!   `v` along its end tangent to the wall (`G1`, the pin's `trim_extend`);
//! - an unpicked neighbour that **runs along the edge** at `v` (within [`TANGENT_ANGLE`]: a round, or
//!   the other half of an edge in two) can't bound the strip on a plane or a cylinder so: it is kept,
//!   and a side is added from `v` square to the edge, unless it leaves the edge outward, where it is
//!   cut back as at an inner corner ([`beside`]);
//! - at an **inner corner**, where the angle inside the face is more than 180 degrees, an unpicked
//!   neighbour of any kind is cut back on its own curve to the wall, at the crossing nearest `v`:
//!   the sheet grows, the neighbour gets shorter. One the edge moves to the end of, or past, is
//!   refused ([`ExtendRefusal::UsedUp`]). A face grown by its trim within its surface (`curved`: a
//!   NURBS face trimmed within its box, an edge with no closed form on a curved one) does not do
//!   this yet, and is refused as below;
//! - a closed picked edge takes its vertex onto its moved curve.
//!
//! Anywhere else a neighbour is followed forward only, away from its own edge, and only within the work
//! box (the body's box grown by its diagonal and twice `by`, not a reach constant): one that
//! never meets the wall there, or meets it only behind `v`, is refused
//! ([`ExtendRefusal::NeverMeets`]). Where the wall meets the surface in a second curve (a
//! torus's, a turned ruling's or meridian's plane), only hits on the new curve count. An edge
//! whose ends cross is refused ([`ExtendRefusal::Flips`]); a neighbour arc grown to a full turn wraps
//! ([`ExtendRefusal::Wraps`]). Each plane face's new loops are checked for crossings exactly
//! ([`scx_planar::Region::new`]), and a curved face's likewise in its uv when every pcurve is
//! straight there and no loop crosses a seam (any other curved face is not checked); a
//! crossing is [`ExtendRefusal::Crosses`].
//!
//! **The mate** ([`mate_sheet_edge`], the pin's `MateLaminaEdgeToSurface`) moves one
//! boundary edge onto a given surface instead of a distance: the given surface is the wall,
//! and the edge's new curve is the piece of the face's surface's section with it
//! (`scx_ssi`, closed forms first, else the general method's certified branches) nearest the
//! edge's middle (two as near are refused, [`ExtendRefusal::TwoAsNear`]); only hits on that
//! piece count. The face may shrink as well as grow: each
//! neighbour is first cut back on its own curve where it crosses the surface between its
//! ends (the nearest crossing to the moved corner), and only then followed forward as above.
//! A corner already on the surface stays. [`mate_sheet_edges`] moves several edges at once, each
//! onto a surface of its own: a corner between two of them is where their new curves meet.
//! The face's surface is one of the analytic kinds
//! above (its continuation is itself), or the NURBS surface of a one-face sheet that is its
//! whole box, the edge one side of it: that face takes the pin's own route, its surface
//! extended ruled past every side and its neighbours run on along their isos (`mate_net`,
//! row `PF1896`). The pin samples the edge's distance to the
//! surface at 21 points, extends the face's surface by 1.5 times it and its neighbours' uv
//! curves ten times their length, and takes the first section curve both extended
//! neighbours hit; here the work box bounds the search and the piece is picked by distance,
//! with no sampled step or factor. The pin's `uv_curve_extension_factor` is unused upstream
//! and not taken.
//!
//! The result contract is not run (research 78 R11); the input is read only.

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::{BodyqError, PastCorner, Tangency, past_corner, tangent_all_along};
use scx_brep::op::{Cx, Done, Event, Mm, Owing, Raise, Report, record_owed, sampled_warnings};
use scx_brep::{
    Brep, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FinishCause, GeometryCause,
    PcurveWriteError, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, Boundary, NurbsSurface, ParamAxis};
use scx_planar::PlanarError;
use scx_surface::{
    CurveSurfaceHit, Cylinder, Definition, Extrusion, Plane, Procedural, Surface, SurfaceError,
    intersect_curve,
};

use crate::crossing::pay_uses;
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::loops::{
    BoxVerdict, UvLoops, face_region, plane_frame, plane_region_loops, uv_boxes_apart, uv_loops,
};
use crate::motion::TANGENT_ANGLE;
use crate::remove::remove_faces;
use crate::replace::{NewCurve, Work, absent, closure, restarted};
use crate::runs_on::Meter;
use crate::seams::ball::{self, Lifted, Unlaid};
use crate::turns::{before, cut_range, holds_step, past, trimmed, whole_turn};

mod beside;
mod curved;
mod each_other;
mod mate_net;
mod own_face;
mod rim;
mod round;

use beside::Leaves;
use each_other::{STRAIGHT, crosses_nothing_now};

pub use each_other::{MeetRefusal, MeetUnsupported, extend_each_other};

/// How the surface is continued past its old trim. On a plane or a cylinder each is the
/// surface itself: it is smooth to every order, so it meets the old face with any continuity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Continuation {
    /// The surface's own continuation.
    Natural,
    /// Tangent to the old face across the old edge.
    Tangent,
    /// Curvature-continuous across the old edge.
    Curvature,
    /// Tangent and flat: the surface goes on straight along its tangent across the old edge,
    /// where Tangent mirrors a NURBS surface, which bends back the way it came, and carries on
    /// an analytic one, which bends as it does (the pin's `Continuation::Ruled`).
    Ruled,
}

impl From<Continuation> for scx_surface::ContinueAs {
    fn from(how: Continuation) -> Self {
        match how {
            Continuation::Natural => Self::Natural,
            Continuation::Tangent => Self::Tangent,
            Continuation::Curvature => Self::Curvature,
            Continuation::Ruled => Self::Ruled,
        }
    }
}

/// Nothing is skipped by an extension: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extended {}

/// Why an extension is refused: the input asks for a sheet that cannot be grown.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExtendRefusal {
    /// No edge was picked.
    NoEdges,
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// An edge is picked twice.
    Repeated(EdgeId),
    /// The edge is not on the sheet's boundary (it has other than one face).
    NotBoundary(EdgeId),
    /// The distance is not finite or not positive.
    NotPositive,
    /// The distance is within the resolution: the edge would not move.
    BelowResolution,
    /// The arc would shrink to its centre or past it; a circle on a cone, sphere or torus
    /// would reach the apex, a pole or the axis.
    PastCentre(EdgeId),
    /// The face would wrap round its surface onto itself: the edge would turn a whole turn
    /// or more round the axis or the tube, a neighbour carried round its circle would close on
    /// itself, or the edge would come round to another face of the sheet on the same surface.
    Wraps(EdgeId),
    /// The neighbour, followed forward from its end, never meets the moved edge's wall
    /// within the work box (it runs along the picked edge's line, or turns away).
    NeverMeets(EdgeId),
    /// The side's picked edges move to walls that do not meet on the seam at this vertex.
    WallsDisagree(VertexId),
    /// The edge's moved ends meet or cross: the neighbours cross before the distance.
    Flips(EdgeId),
    /// A NURBS face's surface cannot be continued that far past the edge's side: a continued
    /// weight would not be positive, or the length across never reaches the distance (the
    /// pin's `TooFar`).
    TooFar(EdgeId),
    /// The edge's surface, continued as itself, ends before the edge is moved that far all along
    /// it. `reach`: how far the surface goes past the edge, the least over the edge's stations (not
    /// its middle's), measured. It is no promise that every shorter distance builds. The limit is the net's parametrisation's: a conic's parameter reaches its
    /// infinity where its weights put it, so two nets of one ball may stop at different
    /// distances.
    SurfaceEnds {
        /// The edge.
        edge: EdgeId,
        /// How far the surface was measured to go.
        reach: Mm,
    },
    /// Several edges of one face are picked, two of them meeting at a corner, and one step of the
    /// surface past one of them does not move it the distance all along ([`Measure::AllAlong`]):
    /// pick one of the two at a time, or ask [`Measure::AtMiddle`], which can grow them together
    /// (not where they meet at a pole or an apex). The face.
    SeveralUneven(FaceId),
    /// The sheet has several faces, and one step of this one's surface past its edge (a picked
    /// one, or one that goes on from it over a smooth seam) does not move it the distance all
    /// along ([`Measure::AllAlong`]): not built (row `PF6811`); [`Measure::AtMiddle`] grows it.
    UnevenInSheet(FaceId),
    /// The surface has room for the moved edge, but ends before the edge beside it, `neighbour`,
    /// is carried on to meet it. No distance is named: how far the edge could move is set by
    /// where that neighbour would meet it, which is not known short of it.
    NeighbourEnds {
        /// The edge asked to move.
        edge: EdgeId,
        /// The edge beside it whose carried run leaves the surface.
        neighbour: EdgeId,
    },
    /// The face's grown loops cross or touch.
    Crosses(FaceId),
    /// The extension would run back through the face it continues, or through itself: a curve on
    /// which the grown face's surface crosses itself is proved to lie in it, off the face as it was
    /// ([`own_face`]; the pin's "the extension would run back through the face it extends"). A
    /// shorter distance, or another continuation, may build.
    RunsBack(FaceId),
    /// The grown face would run a whole turn or more round its surface's axis or its tube, onto
    /// itself.
    Laps(FaceId),
    /// The edge's offset along its curved face folds over itself: the distance is past the
    /// edge's radius of curvature on the surface (the pin's "the offset folds over itself").
    Folds(EdgeId),
    /// The face's surface does not meet the mating surface within the work box
    /// ([`mate_sheet_edge`]; the pin's `NoMatingCurve`).
    NoSection(EdgeId),
    /// The face's surface meets the mating surface in two curves as near to the edge's middle as
    /// each other, within the tolerance, so neither is the one to move the edge onto
    /// ([`mate_sheet_edge`]).
    TwoAsNear(EdgeId),
    /// The face's surface is the mating surface.
    OnMating(EdgeId),
    /// A sheet of NURBS faces grown face by face ([`Grow::face_by_face`]): the faces on
    /// either side of this seam, each grown on its own surface, part along it (their
    /// corners or their runs-on of the seam do not meet again), SolidCraft's "the extended
    /// faces part along the sides they lengthen".
    Parts(EdgeId),
    /// A sheet of several faces: the grown face lengthens along a crease with the face
    /// beside it, whose edge continuing the grown one (this edge) is not
    /// picked, so the extension would run past that face (SolidCraft's "pick that face's
    /// edge too").
    PickAcross(EdgeId),
    /// A side running on free past a corner (the face beside it can't grow with it) would
    /// run on across a face round that corner: a re-entrant corner, or a face the corner lies
    /// on the side of (the pin's `runs_free`, `Enters`). The side.
    ReEntrant(EdgeId),
    /// A second face grows past this edge, which ends at a corner where a side runs on free:
    /// the two extensions would cross there (the pin's `grown`; extend the two at each other,
    /// [`extend_each_other`]).
    CrossesAtCorner(EdgeId),
    /// A face grown with a side running on free past a corner, or with a neighbour cut back at an
    /// inner corner, would cross this face of the sheet, or end on it (the pin's
    /// `crosses_nothing_now`).
    CrossesFace(FaceId),
    /// A side lengthened along the edge of a face that does not grow would run to this edge's
    /// far end or past it (SolidCraft's `sewn_along`, "runs past the end").
    PastEnd(EdgeId),
    /// The neighbour at an inner corner gets shorter as the edge moves out, and the edge moves
    /// to where its far end is or past it, or leaves no more of it than the section tolerance
    /// (twice the resolution): it is used up, also where that end is on another picked edge and
    /// moves too. The neighbour.
    UsedUp(EdgeId),
}

/// What an extension does not do yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExtendUnsupported {
    /// The face is on a procedural surface no net stands for, or on a NURBS surface with holes or
    /// with more than one edge picked: no distance across it is built (research 78, `LO8n` as built; a one-face
    /// NURBS sheet grows by its surface's extension, the pin's `surface_grown`, and a sheet of
    /// NURBS faces that are the pieces of one surface by that surface's, the pin's
    /// `pieces_extended`).
    Surface(FaceId),
    /// A NURBS face asked to continue other than naturally past a side inside its net: the
    /// pin's Tangent and Curvature mirrors start at the net's end.
    Continuation(FaceId),
    /// A flat run-off ([`Continuation::Ruled`]) of an edge whose surface bends across it and is
    /// not grown past it by its rows (an edge trimmed within the surface, a cone's ruling, a
    /// torus's or sphere's meridian, a closed edge): the flat strip is built from the edge
    /// instead (the pin's `FLAT_RUN_OFF_OF_A_TRIMMED_EDGE`).
    FlatRunOff(EdgeId),
    /// Whether the extension runs back through the face it continues is not decided
    /// ([`own_face`]): refused under [`Proofs::Prove`] only, any other mode builds the sheet and
    /// it owes [`Owed::RunsBack`](scx_num::cert::Owed::RunsBack).
    RunBackUndecided(FaceId),
    /// The picked edge of a one-face NURBS sheet is not all of one side of its surface's box,
    /// or a side of the box is not on the face's edges (the face is not its surface's whole
    /// box), or a side beside the grown one is collapsed to a point.
    NotSide(EdgeId),
    /// The length across a NURBS face's side could not be measured to the stop (the pin's
    /// `NotExact`).
    NotExact(EdgeId),
    /// The picked edge is not one whose curves at a distance `by` on this face's kind are
    /// known in closed form: on a curved face, a cone's ruling, a torus's meridian or other
    /// circle off its axis, a conic other than a circle, a NURBS curve, or a circle off a
    /// cylinder's or cone's axis.
    Curve(EdgeId),
    /// The picked curved edge on a plane has no offset proved within a tenth of the
    /// tolerance (the pin's `NotConverged`): its offset jumps at a tangent break, its tangent
    /// runs along the plane's normal, or the fit was not proved.
    Offset(EdgeId),
    /// The neighbour is a NURBS curve and the face is not a plane: carried on, it would
    /// leave the surface.
    Neighbour(EdgeId),
    /// The picked edge turns at a corner within it (a knot where it is only continuous): its
    /// pieces' offsets across a curved face do not meet within the tolerance there.
    Kinked(EdgeId),
    /// The picked edge's offset across a curved face is proved farther than the tolerance
    /// from the surface between the points it was measured at.
    OffSurface(EdgeId),
    /// The vertex has more than one seam, a closed neighbour, or an arrangement of edges
    /// this build does not follow.
    Vertex(VertexId),
    /// The face's loops are not checked for crossings: a plane face with an edge other than a
    /// line, an arc, an ellipse arc, a polynomial NURBS curve of degree at most 3 or a rational
    /// quadratic one proved a circle's arc; a curved face with a neighbour cut back at an inner
    /// corner and an edge that is neither straight nor such a polynomial curve in its uv; or one
    /// the check does not decide.
    Unchecked(FaceId),
    /// A side that would run on free past a corner meets the face beside it tangent: that face
    /// would have to grow with it, past an edge it shares with another face (the pin's
    /// `grown`). The side.
    TangentPastCorner(EdgeId),
    /// A side that would run on free past a corner runs on along an edge of a face round the
    /// corner, or the corner can't be read (the pin's `runs_free`, `Along`). The side.
    Along(EdgeId),
    /// The face falls short of its neighbour at a corner and must move its edge on to meet it,
    /// but has another picked edge, which would move on too: it grows once, by one distance,
    /// past all its picked edges (the pin's corner solve, `TWO`). The face.
    CornerSecondPick(FaceId),
    /// The face would have to move its edge more than four times the distance to meet its
    /// neighbour at a corner: they meet the seam at very different angles (the pin's corner
    /// solve, `SHALLOW`). The face.
    CornerShallow(FaceId),
    /// A mated rim of a ball comes so near one of the ball's poles that the pole's side of it is not
    /// told, or runs through a pole where the ball's seam can't end. The rim's edge.
    PoleOnRim(EdgeId),
    /// The mated rims of a ball are not circles apart from each other, or what the seam would leave of
    /// one of their edges is too short to be an edge, so its seam can't be laid again between them. The
    /// face.
    BallRims(FaceId),
    /// A ball's edges were mated onto more than one surface, or its rims are no circles, and where its
    /// seam and poles are now they don't bound a part of it: a pole came into the face or left it, or
    /// an edge runs over one. The face.
    BallSeam(FaceId),
    /// The face falls short of its neighbour at a corner, but its corner does not move on along
    /// the seam as its edge moves out (the pin's corner solve, secant rule). The face.
    CornerStill(FaceId),
    /// The face falls short of its neighbour at a corner, and the secant rule did not meet the
    /// corner within half the tolerance in 24 steps (the pin's corner solve, `NotConverged`).
    /// The face.
    CornerUnmet(FaceId),
}

/// Where an extended edge is the distance asked from where it was ([`extend_sheet`]), on a
/// sheet whose surface one step past the edge does not move by one distance (a cone's
/// ruling, a sphere's or torus's meridian, a loft's end); elsewhere the two are one (the pin's
/// `solidcore_ops::extend::Measure`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Measure {
    /// All along the edge, or the extension is refused: a distance someone typed. Two picked
    /// edges that end at a crease between their faces each move it, though they carry the crease
    /// on by different lengths: the faces are joined up to the shorter, and the rest of the longer
    /// face's side is a free edge.
    AllAlong,
    /// At the middle of the side only, the surface grown past it by one step: a distance that is
    /// only a reach, trimmed back afterwards, and designs saved with that rule. At a crease the
    /// face that carries it on less moves farther than asked, to end where the other does.
    AtMiddle,
}

/// `sheet` grown by `by` past each of `edges` (module docs), the neighbours carried along.
/// `how` is honoured exactly: on an analytic surface every continuation but Ruled is the
/// surface.
/// `measure` says where along an edge `by` is met; one is never answered with the other, so
/// several edges of a one-face sheet, one of them uneven and two meeting at a corner, are refused
/// all along ([`ExtendRefusal::SeveralUneven`]), and so is a sheet of several faces, one of which would
/// step unevenly ([`ExtendRefusal::UnevenInSheet`]).
///
/// A rim that goes all round its curved faces is one rim in however many arcs, wherever their
/// vertices lie: a pick of any arc is a pick of all, and each comes back as an edge ([`rim`]). An
/// arc there keeps its id, or is a new edge cut from the one that does.
///
/// The work in the report is the curve-surface intersections made.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s; [`LocalRefusal::Extend`] for edges, a distance or a shape that cannot be
/// grown ([`ExtendRefusal`]); [`LocalCause::Extend`](crate::LocalCause::Extend) for faces,
/// edges and vertices not built yet ([`ExtendUnsupported`]); a [`LocalDefect`] when a stage
/// fails its own postcondition; [`LocalError::Stopped`] when the stop flag was set.
pub fn extend_sheet(
    sheet: &Brep,
    edges: &[EdgeId],
    by: Length,
    how: Continuation,
    measure: Measure,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    let mut budget = cx.budget();
    grow_sheet(sheet, edges, by, how, measure, true, &mut budget, cx)
}

/// [`extend_sheet`] for a sheet the caller cuts back afterwards, as an extension up to a target
/// does: `by` is only a reach, so what runs back through the sheet out there may be cut off, and
/// whether it does ([`ExtendRefusal::RunsBack`]) is not asked. The body returned may cross itself:
/// it is not a result. The pin asks it of a distance alone too, and of nothing it cuts back.
///
/// # Errors
///
/// [`extend_sheet`]'s, less [`ExtendRefusal::RunsBack`] and
/// [`ExtendUnsupported::RunBackUndecided`].
pub fn extend_sheet_to_cut(
    sheet: &Brep,
    edges: &[EdgeId],
    by: Length,
    how: Continuation,
    measure: Measure,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    let mut budget = cx.budget();
    grow_sheet(sheet, edges, by, how, measure, false, &mut budget, cx)
}

/// [`extend_sheet`]; `whole`: the sheet is the result, so no grown face may cross itself. All of it
/// is paid from `budget`: a rim in arcs is joined, grown in one piece by a second call, and cut
/// again, each step on what the one before left.
#[allow(clippy::too_many_arguments)]
fn grow_sheet(
    sheet: &Brep,
    edges: &[EdgeId],
    by: Length,
    how: Continuation,
    measure: Measure,
    whole: bool,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    let res = cx.doc.resolution();
    if sheet.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let d = by.mm();
    if !d.is_finite() || d <= 0.0 {
        return Err(ExtendRefusal::NotPositive.into());
    }
    if d <= res.zone().mm() {
        return Err(ExtendRefusal::BelowResolution.into());
    }
    if edges.is_empty() {
        return Err(ExtendRefusal::NoEdges.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut picked: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in edges {
        let edge = sheet.edge(e).ok_or(ExtendRefusal::NoEdge(e))?;
        if !picked.insert(e) {
            return Err(ExtendRefusal::Repeated(e).into());
        }
        if edge.fins().len() != 1 {
            return Err(ExtendRefusal::NotBoundary(e).into());
        }
    }
    let proofs = cx.settings.proofs;
    let mark = cx.scratch.owed_mark();
    let stop = cx.stop;
    let mut x = Grow::new(sheet, res, &mut *budget, stop, d, None, measure);
    let rims = x.rims(&picked)?;
    if let Some(joined) = x.rims_in_one(rims, cx)? {
        // perf: a copy of the sheet, joined, and one of the grown sheet, cut again, only for a rim
        // or a side in several edges, which no route below takes.
        let (body, edges) = (&joined.done.body, &joined.picked);
        let grown = grow_sheet(body, edges, by, how, measure, whole, &mut *budget, cx)?;
        return joined.cut_again(grown, budget, cx);
    }
    x.corners = x.corners()?;
    let band = NEAR * x.work.tol;
    // A flat run-off that is every grown face's own surface is that surface continued.
    let how = if how == Continuation::Ruled && x.straight_on(&picked)? {
        Continuation::Natural
    } else {
        how
    };
    let wise = face_wise(sheet, &picked, band)
        || (how == Continuation::Ruled && sheet.faces().count() > 1 && !several_nurbs(sheet));
    let pieces = if !wise && several_nurbs(sheet) {
        one_surface(sheet, band)?
    } else {
        None
    };
    // The edge moved the distance all along, where one step of the surface past it is not one
    // distance.
    let along = measure == Measure::AllAlong
        && curved::steps_unevenly(
            sheet,
            &picked,
            band,
            d,
            how,
            &mut x.seams,
            x.work.budget,
            stop,
        )?;
    let (mut made, changes, grew) = if along {
        x.all_along(&picked, proofs, how, cx)?
    } else {
        let plan = if let Some(pieces) = pieces {
            x.pieces(&pieces, &picked, how)?
        } else if wise || several_nurbs(sheet) {
            // perf: each grown face taken alone, as SolidCraft's `continued` takes it, a copy of
            // the sheet less its other faces per grown face.
            let (grow, free) = grown(sheet, &picked, &mut x.seams, x.work.budget, stop)?;
            let mut alone: BTreeMap<FaceId, Brep> = BTreeMap::new();
            for &f in grow.keys() {
                let others: Vec<FaceId> = sheet
                    .faces()
                    .map(scx_brep::Face::id)
                    .filter(|g| *g != f)
                    .collect();
                alone.insert(f, remove_faces(sheet, &others, cx)?.done.body);
            }
            x.face_by_face(&grow, &free, &alone, proofs, how)?
        } else {
            x.by_kind(&picked, proofs, how)?
        };
        let (made, changes, _) = build(sheet, &plan, None, x.work.budget, cx)?;
        let cut = x.cut_faces()?;
        check_loops(&made, &plan.faces, &cut, x.work.budget, stop)?;
        let free = core::mem::take(&mut x.free);
        if !(free.is_empty() && cut.is_empty()) {
            // perf: one face taken alone per face and an intersection per pair, only where a side
            // runs on free past a corner: one the pin's `runs_free` reads (refused before), or the
            // longer face's at a step (D108), or a neighbour was cut back at an inner corner.
            crosses_nothing_now(&made, &free, &cut, x.work.budget, cx)?;
        }
        (made, changes, plan.faces)
    };
    let calls = x.work.calls;
    if whole {
        // perf: nothing for a face still on an analytic surface; else the enclosures that prove
        // its surface one to one or apart, and a crossing searched for where parts come near.
        own_face::runs_back(sheet, &made, &grew, proofs, x.work.budget, cx)?;
    }
    for o in x.take_owed() {
        cx.scratch.owe(o.owed, o.at);
    }
    // a retry taken (a face grown by a shorter ask, RD4) is recorded and warned of
    let report = match record_owed(&mut made, cx.scratch, mark) {
        Some(mut warnings) => {
            warnings.extend(sampled_warnings(&made));
            Report::new(warnings, Vec::new(), Vec::new(), calls)
        }
        None => Report::empty(calls),
    };
    Ok(Done::new(made, changes, report))
}

/// `sheet`'s boundary edge `edge` moved onto `mating` (the pin's `MateLaminaEdgeToSurface`,
/// `brep::p2`): the edge becomes the piece of its face's surface's section with `mating`
/// nearest its middle, and its neighbours run on along their own curves, or are cut back on
/// them, to where they cross `mating` (module docs, the mate). A corner already on `mating`
/// stays, so an edge on it is left as it is.
///
/// The work in the report is all the budget the call used: reading the edges, the sections and
/// intersections, and the fits of the moved face's pcurves.
///
/// # Errors
///
/// As [`extend_sheet`], less the distance's; [`ExtendRefusal::NoSection`] where the surfaces
/// do not meet within the work box, [`ExtendRefusal::TwoAsNear`] where they meet in two curves as
/// near, [`ExtendRefusal::OnMating`] where they are one.
pub fn mate_sheet_edge(
    sheet: &Brep,
    edge: EdgeId,
    mating: &Surface,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    mate_sheet_edges(sheet, &[(edge, mating)], cx)
}

/// Several of `sheet`'s boundary edges moved at once, each onto its own surface, as
/// [`mate_sheet_edge`] moves one. Two of them that share a corner meet anew where their new curves
/// do, so an edge that can't be moved without the one beside it is: two arcs of one rim, or a line
/// that runs smoothly into an arc.
///
/// A ball's whole rim moves over the ball's poles too, where the rims are circles before and after: its
/// seam is laid again where the new rims meet it, in the same place on the ball, and the rim's edges
/// are cut there. A ball whose edges go onto more than one surface keeps its seam's ends, and is refused
/// by name ([`ExtendUnsupported::BallSeam`]) where a pole comes into its face or leaves it.
///
/// # Errors
///
/// As [`mate_sheet_edge`]; [`ExtendRefusal::NoEdges`] for no edge,
/// [`ExtendRefusal::Repeated`] for one given twice, and
/// [`ExtendUnsupported::NotSide`] for more than one edge of a face on a NURBS surface or of a sheet
/// of one procedural face. What a failed call spent is noted in the scratch
/// ([`Scratch::unreported`](scx_brep::op::Scratch::unreported)); a finished one's report has all of it.
pub fn mate_sheet_edges(
    sheet: &Brep,
    onto: &[(EdgeId, &Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    if sheet.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.own_budget(|budget, cx| mated_edges(sheet, onto, Ties::Refused, budget, cx))
}

/// [`mate_sheet_edges`] for two sheets that are each moved onto the other's surface, to be joined
/// there: where the surfaces meet in two curves as near to an edge, the first of them in their
/// section's order is taken and not refused, for both sheets are to take the same one. A line that
/// runs smoothly into an arc is so placed whenever one of the two was moved: the line's new place
/// cuts the arc's circle as far to one side of the old joint as to the other.
///
/// Which of two such curves is first depends on the order the surfaces are met in: turning a sheet over or
/// swapping the surface's axis can give the other, and two calls of their own are not shown to take the same
/// one. Only the curve taken is searched for where a corner goes, away from a tie too.
///
/// # Errors
///
/// As [`mate_sheet_edges`], less [`ExtendRefusal::TwoAsNear`].
pub fn meet_sheet_edges(
    sheet: &Brep,
    onto: &[(EdgeId, &Surface)],
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    if sheet.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    cx.own_budget(|budget, cx| mated_edges(sheet, onto, Ties::First, budget, cx))
}

/// What a mate does where its surface meets a face's in two curves as near to the edge.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Ties {
    Refused,
    /// The first is taken ([`meet_sheet_edges`]), which depends on the order the surfaces are met in, and only
    /// it is looked at for where a corner goes.
    First,
}

/// [`mate_sheet_edges`] on `budget`.
fn mated_edges(
    sheet: &Brep,
    onto: &[(EdgeId, &Surface)],
    ties: Ties,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    let res = cx.doc.resolution();
    let mut on_net = false;
    let alone = sheet.faces().len() == 1;
    let mut mating: BTreeMap<EdgeId, Surface> = BTreeMap::new();
    for &(edge, surface) in onto {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        budget.charge(1).map_err(CurveError::from)?;
        let e = sheet.edge(edge).ok_or(ExtendRefusal::NoEdge(edge))?;
        let (Some(fin), 1) = (e.fins().next(), e.fins().len()) else {
            return Err(ExtendRefusal::NotBoundary(edge).into());
        };
        let f = sheet
            .face(fin.face)
            .ok_or_else(|| absent(fin.face.into()))?;
        on_net = on_net
            || matches!(f.surface(), Surface::Nurbs(_))
            || (alone && grown_by_net(f.surface()));
        if mating.insert(edge, surface.clone()).is_some() {
            return Err(ExtendRefusal::Repeated(edge).into());
        }
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let picked: BTreeSet<EdgeId> = mating.keys().copied().collect();
    if picked.is_empty() {
        return Err(ExtendRefusal::NoEdges.into());
    }
    let mark = cx.scratch.owed_mark();
    let mut x = Grow::new(
        sheet,
        res,
        budget,
        cx.stop,
        0.0,
        Some(mating),
        Measure::AllAlong,
    );
    x.ties = ties;
    let plan = if on_net {
        let edge = one_pick(&picked)?;
        let &(_, mating) = onto.first().ok_or(ExtendRefusal::NoEdges)?;
        let fin = sheet.edge(edge).and_then(|e| e.fins().next());
        let face = fin.ok_or(ExtendRefusal::NotBoundary(edge))?.face;
        x.mated_net(edge, face, mating)?
    } else {
        // The work box reaches past the farthest corner's distance from its edge's surface.
        for &(edge, mating) in onto {
            for v in sheet.edge(edge).ok_or_else(|| absent(edge.into()))?.ends() {
                let p = sheet.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                let (_, dist) = x.work.foot(mating, p)?;
                x.d = x.d.max(dist);
            }
        }
        x.corners = x.corners()?;
        x.lift_balls(&picked)?;
        x.plan(picked, cx.settings.proofs)?
    };
    let owed = x.take_owed();
    let balls = core::mem::take(&mut x.work.balls);
    let squared = core::mem::take(&mut x.squared);
    let (mut made, changes, raised) = build(sheet, &plan, Some(&balls.of), budget, cx)?;
    let work = budget.used();
    check_loops(&made, &plan.faces, &squared, budget, cx.stop)?;
    for o in owed {
        cx.scratch.owe(o.owed, o.at);
    }
    // fitted pcurves that raised a degree are reported, as the replace's are
    let report = match record_owed(&mut made, cx.scratch, mark) {
        Some(mut warnings) => {
            warnings.extend(sampled_warnings(&made));
            Report::new(warnings, Vec::new(), raised, work)
        }
        None => Report::new(Vec::new(), Vec::new(), raised, work),
    };
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    Ok(Done::new(made, changes, report))
}

/// `why` face `f` of a mated sheet was not written, by name where that shows its seam to be lost: `f` is
/// a ball that kept its seam (it is not among `balls`), and `why` says that its loops do not close on the
/// sphere with the seam and the pole edges they have, or that one of those edges itself does not stand.
/// Any other cause is given as it is, a spent budget or a stop first of all.
pub(crate) fn ball_unbounded(
    body: &Brep,
    f: FaceId,
    balls: Option<&BTreeMap<FaceId, Lifted>>,
    why: LocalDefect,
) -> LocalError {
    let why = LocalError::Defect(why);
    let kept = balls.is_some_and(|balls| !balls.contains_key(&f))
        && (body.face(f)).is_some_and(|f| matches!(f.surface(), Surface::Sphere(_)));
    if why.spent() || !kept {
        return why;
    }
    let seam = |e: EdgeId| lone_on(body, e) == Some(f);
    let lost = match &why {
        LocalError::Defect(LocalDefect::Pcurves(why)) => match *why {
            PcurveWriteError::CrossesPole { .. }
            | PcurveWriteError::LoopOpen { .. }
            | PcurveWriteError::PoleNeedsEdge { .. }
            | PcurveWriteError::PoleEdgeOffPole { .. }
            | PcurveWriteError::Winds { .. }
            | PcurveWriteError::CollapsedRun { .. } => true,
            PcurveWriteError::OffSurface { edge, .. } | PcurveWriteError::Pcurve { edge, .. } => {
                seam(edge)
            }
            _ => false,
        },
        LocalError::Defect(LocalDefect::Finish(FinishCause::Geometry(why))) => match *why {
            GeometryCause::PeriodJump { .. }
            | GeometryCause::DogLeg { .. }
            | GeometryCause::PoleNotVertex { .. }
            | GeometryCause::LoopOpenInUv { .. }
            | GeometryCause::LoopOrientation { .. }
            | GeometryCause::FaceWraps { .. } => true,
            GeometryCause::EdgeEndOffVertex { edge, .. }
            | GeometryCause::EdgeTooShort { edge, .. }
            | GeometryCause::UseEndOffVertex { edge, .. } => seam(edge),
            _ => false,
        },
        _ => false,
    };
    if lost {
        ExtendUnsupported::BallSeam(f).into()
    } else {
        why
    }
}

/// The face whose seam or pole edge the edge is that `why` names alone.
fn seam_of(body: &Brep, why: &GeometryCause) -> Option<FaceId> {
    match *why {
        GeometryCause::EdgeEndOffVertex { edge, .. } | GeometryCause::EdgeTooShort { edge, .. } => {
            lone_on(body, edge)
        }
        _ => None,
    }
}

/// The one face that the seam or pole edge `e` of `body` lies inside; `None` for any other edge.
fn lone_on(body: &Brep, e: EdgeId) -> Option<FaceId> {
    let edge = body.edge(e)?;
    let f = edge.fins().next()?.face;
    (ball::goes(edge.geometry(), edge.fins(), |g| g == f) == Some(true)).then_some(f)
}

/// What the extension reads while it plans.
struct Grow<'a, 'b> {
    work: Work<'a, 'b>,
    /// The distance, mm.
    d: f64,
    corners: [Point3; 8],
    /// The straight NURBS neighbours carried as their lines, each with its line.
    lines: BTreeMap<EdgeId, Curve>,
    /// The neighbours cut back at an inner corner, each with its end there ([`Grow::inner`]).
    cut: BTreeSet<(EdgeId, VertexId)>,
    /// The faces grown past an edge by a side square to it ([`Grow::square_side`]).
    squared: BTreeSet<FaceId>,
    /// For a face of a sheet grown alone, the whole sheet, its ids the same: an edge another face
    /// has too is not cut back, as that face would have to follow.
    whole: Option<&'b Brep>,
    /// Edges moved by their own distance rather than `d`: a plane leg's edge beside a grown
    /// NURBS face, moved through the corner the face's seam runs on to ([`Grow::nurbs`]).
    through: BTreeMap<EdgeId, f64>,
    /// The surface a mate moves each picked edge onto ([`mate_sheet_edges`]); `None` for an
    /// extension.
    mating: Option<BTreeMap<EdgeId, Surface>>,
    ties: Ties,
    /// The retries taken (a surface grown by a shorter ask, RD4), each with the face it grew:
    /// noted on the operation when it finishes (`Scratch::owe`).
    owed: Vec<Owing>,
    /// The faces grown with a side run on free past a corner ([`runs_free`]): checked against
    /// the other faces once built ([`crosses_nothing_now`]).
    free: BTreeSet<FaceId>,
    /// The vertices where a side lengthened along a crease runs on along an edge of the face
    /// beside it, which does not grow ([`Grow::along_at`]): the vertex moves along both.
    along: BTreeSet<VertexId>,
    /// Which of the sheet's seams are smooth, as far as they were asked.
    seams: Seams,
    /// The box of each procedural face's pcurves, as far as it was asked ([`Grow::side_of`]).
    boxes: BTreeMap<FaceId, Option<Extent2d>>,
    /// Where the distance is met: all along, two faces that carry a seam on by different
    /// lengths end in a step ([`Step`]); at the middle, the nearer moves on to the farther
    /// ([`Grow::meet_corners`], [`Grow::corner_distances`]).
    measure: Measure,
}

/// The two faces of a seam carry it on by different lengths (Brett, D108): each has moved its
/// own edge the distance asked, the seam is shared up to the shorter length, and what the longer
/// face runs on past it is an edge of that face alone.
struct Step {
    /// The seam's new end, where the shorter face's new edge starts.
    near: Point3,
    /// The longer face's edge past it, with that face's picked edge moved to its far end.
    added: Added,
}

/// The seam at a corner as one face's plan carries it on past the corner.
#[derive(Clone)]
struct Carry {
    curve: Curve,
    /// The seam's whole new interval.
    over: Extent1d,
    /// The part of `over` past the old corner.
    past: Extent1d,
    /// Whether the corner is at the upper end of `over`.
    at_max: bool,
}

impl Carry {
    /// The seam `seam` over `was`, that ended at `corner` (its upper end where `at_max`), carried
    /// on along `curve` over `over`. On the seam's own curve the old corner's parameter is where it
    /// was, taken by the whole periods the interval's kept end was. A face may carry it on along a
    /// curve of its own (its surface's iso curve, in the surface's parameter): there it is the
    /// corner's foot, and what the curve runs before it is as long as the old seam, to `tol`, so
    /// the foot is not on a later pass of a curve that comes back. `None` where that is not so,
    /// where the curve is farther than `tol` from the corner there, or where nothing lies past it.
    #[allow(clippy::too_many_arguments)]
    fn of(
        (curve, over): (&Curve, Extent1d),
        (seam, was): (&Curve, Extent1d),
        at_max: bool,
        corner: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LocalError> {
        let own = curve == seam;
        let from = if own {
            let shift = if at_max {
                over.min() - was.min()
            } else {
                over.max() - was.max()
            };
            let turned = if curve.domain().period().is_some() {
                shift
            } else {
                0.0
            };
            turned + if at_max { was.max() } else { was.min() }
        } else {
            curve
                .invert_within(corner, Some(&over), budget, stop)?
                .foot()
                .at
        };
        let (kept, past) = if at_max {
            (
                Extent1d::new(over.min(), from),
                Extent1d::new(from, over.max()),
            )
        } else {
            (
                Extent1d::new(from, over.max()),
                Extent1d::new(over.min(), from),
            )
        };
        let (Some(kept), Some(past)) = (kept, past) else {
            return Ok(None);
        };
        if past.length() <= 0.0 || curve.point(from).distance(corner) > tol {
            return Ok(None);
        }
        if !own {
            let width = 0.125 * tol;
            let (now, then) = (
                curve.length_bracket(kept, width)?,
                seam.length_bracket(was, width)?,
            );
            if (now.upper - then.lower).max(then.upper - now.lower) > tol {
                return Ok(None);
            }
        }
        Ok(Some(Self {
            curve: curve.clone(),
            over,
            past,
            at_max,
        }))
    }

    /// Where `p` lies on the seam past the old corner and short of its new end, or `None`: past
    /// that end, or farther than `tol` from that part of the curve. The part before the corner
    /// is no witness: the curve may come back to where it already ran.
    fn passes(
        &self,
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, LocalError> {
        let t = self
            .curve
            .invert_within(p, Some(&self.past), budget, stop)?
            .foot()
            .at;
        let t = match self.curve.domain().period() {
            Some(per) => past(t, self.past.min(), per),
            None => t,
        };
        let inside = t > self.past.min() && t < self.past.max();
        Ok((inside && self.curve.point(t).distance(p) <= tol).then_some(t))
    }

    /// The piece from parameter `t` to the new end, as an edge that leaves the point at `t`.
    fn rest(&self, t: f64, end: Point3) -> Option<Leg> {
        let over = if self.at_max {
            Extent1d::new(t, self.over.max())
        } else {
            Extent1d::new(self.over.min(), t)
        }?;
        Some(Leg {
            end,
            curve: self.curve.clone(),
            over,
            back: !self.at_max,
        })
    }
}

/// Whether two ends of a seam are one vertex: `Some(true)` where a vertex at `near` holds an edge
/// that ends at `far`, within `tol` of it (the vertex's reach and the edge's, a zone each);
/// `Some(false)` where the rest of the seam from the one to the other, `leg` its two ends on its own
/// curve, is longer than both reaches; `None` where neither is so: `near` is too far off
/// that curve for either.
///
/// Points this near differ by coordinates whose differences are exact, so how far they stand from
/// the origin is no part of it: each distance is off by a few roundings of itself.
fn one_place(near: Point3, far: Point3, leg: [Point3; 2], tol: f64) -> Option<bool> {
    if near.distance(far) <= tol {
        return Some(true);
    }
    (leg[0].distance(leg[1]) > tol).then_some(false)
}

/// An edge's middle and the directions across it there ([`Grow::outward`]).
struct Outward {
    p: Point3,
    o: Vec3,
    n: UnitVec3,
    sense: Sense,
}

/// Where a curve followed from a corner first meets a wall ([`Grow::first_hit`]).
struct Hit {
    /// How far its parameter has gone from the corner's, above 0.
    gone: f64,
    t: f64,
    point: Point3,
}

/// A picked edge's move.
struct Moved {
    face: FaceId,
    curve: Curve,
    wall: Surface,
    /// The turn that took a ruling or a meridian there.
    turn: Option<Turn>,
    /// The roll about the tube that took a ring's parallel there.
    roll: Option<Roll>,
}

/// A ruling's or meridian's turn about its surface's axis.
#[derive(Clone, Copy)]
struct Turn {
    rot: Affine,
    /// A point of the axis, and the direction from it, square to the axis, to the turned
    /// curve.
    base: Point3,
    side: Vec3,
    /// The axis, a unit; the direction from it to the curve as it stood; and the angle turned
    /// about it, below nought clockwise.
    axis: Vec3,
    from: Vec3,
    by: f64,
}

/// How a moved edge's curve runs against the old one's.
#[derive(Clone, Copy)]
enum Runs {
    /// As it, at its start.
    Alike,
    /// As it once taken round by this turn: a ruling or a meridian.
    Turned(Turn),
    /// As it all round the axis: a parallel beside a turned ruling or meridian, whose ends go
    /// outward only, by any angle.
    Round,
}

impl Runs {
    /// How edge `e` runs, of ends `ends`, beside the moved edges `moved`.
    fn of(e: EdgeId, ends: [VertexId; 2], moved: &BTreeMap<EdgeId, Moved>, body: &Brep) -> Self {
        if let Some(t) = moved.get(&e).and_then(|m| m.turn) {
            return Self::Turned(t);
        }
        let beside = moved.iter().any(|(&k, m)| {
            m.turn.is_some()
                && body
                    .edge(k)
                    .is_some_and(|x| x.ends().iter().any(|v| ends.contains(v)))
        });
        if beside { Self::Round } else { Self::Alike }
    }
}

/// Which hits of a wall count, where it meets the face's surface in more than the new curve.
enum Keep {
    /// Those on this curve.
    On(Curve),
    /// Those on this turn's side of the axis.
    Side(Turn),
}

impl Keep {
    /// Whether the hit `p` counts, within `tol`.
    fn holds(
        &self,
        p: Point3,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LocalError> {
        match self {
            Self::On(c) => on_curve(c, p, tol, budget, stop),
            // a pole or an apex, on the axis, is on every side
            Self::Side(t) => Ok((p - t.base).dot(t.side) >= -tol * t.side.length()),
        }
    }
}

/// A straight edge added along a curved neighbour's end tangent.
struct Added {
    /// The neighbour's end, which stays.
    at: VertexId,
    /// Where the added edge meets the wall: the picked edge's new end.
    to: Point3,
    /// The picked edge.
    edge: EdgeId,
    /// Where the added edge's use goes in the face: `(loop, position, sense)`.
    face: FaceId,
    slot: (usize, usize, Sense),
    /// The added edges in order from `at` out to `to`, one after the other (a curved trim's
    /// curved neighbour carried on along its geodesic to the corner, then the moved edge
    /// carried on along its own to that corner, [`curved`]); none: the line from `at` to `to`.
    legs: Vec<Leg>,
}

/// One edge of an [`Added`] run: its far end (from the run's start), its curve over its
/// interval, and whether the curve runs from that end back toward the start.
struct Leg {
    end: Point3,
    curve: Curve,
    over: Extent1d,
    back: bool,
}

/// The geometry the draft is given.
struct Plan {
    vertices: BTreeMap<VertexId, Point3>,
    added: Vec<Added>,
    /// Every edge whose curve or ends change, with its new curve and interval; a picked
    /// edge with an added neighbour ends at the added vertex, given by `added`.
    edges: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// The faces whose trim changes.
    faces: BTreeSet<FaceId>,
    /// The faces whose surface changes, with the new surface.
    surfaces: BTreeMap<FaceId, Surface>,
    /// The faces given a traced edge (a mate's section on a NURBS face, [`Grow::mated_net`]):
    /// their pcurves have no closed form and are fitted.
    fitted: BTreeSet<FaceId>,
}

impl<'a, 'b> Grow<'a, 'b> {
    fn new(
        body: &'a Brep,
        res: Resolution,
        budget: &'b mut Budget,
        stop: &'b Stop,
        d: f64,
        mating: Option<BTreeMap<EdgeId, Surface>>,
        measure: Measure,
    ) -> Self {
        Self {
            work: Work::new(body, res, budget, stop),
            d,
            corners: [Point3::ORIGIN; 8],
            lines: BTreeMap::new(),
            cut: BTreeSet::new(),
            squared: BTreeSet::new(),
            whole: None,
            through: BTreeMap::new(),
            mating,
            ties: Ties::Refused,
            owed: Vec::new(),
            free: BTreeSet::new(),
            along: BTreeSet::new(),
            seams: Seams::default(),
            boxes: BTreeMap::new(),
            measure,
        }
    }
}

impl Grow<'_, '_> {
    /// What the growth owes so far: its retries, and its traces' debts, the whole body's
    /// ([`Work::traced`]).
    fn take_owed(&mut self) -> Vec<Owing> {
        let traced = core::mem::take(&mut self.work.traced).into_iter();
        let mut owed = core::mem::take(&mut self.owed);
        owed.extend(traced.map(|owed| Owing {
            owed,
            at: None,
            basis: Basis::Sampled { owed },
        }));
        owed
    }

    /// The balls whose seam is taken up and laid again once their rims have moved
    /// ([`ball::lifted_onto`]): every rim a circle, before the mate and
    /// after it, and one of them about another axis than the ball's. Its seam then meets the moved
    /// rim elsewhere or not at all, and the rim may pass over a pole.
    fn lift_balls(&mut self, picked: &BTreeSet<EdgeId>) -> Result<(), LocalError> {
        let (body, res) = (self.work.body, self.work.res);
        let Some(mating) = &self.mating else {
            return Ok(());
        };
        // each face is read once, whether its seam is taken up or not
        let mut read = BTreeSet::new();
        for &e in picked {
            self.work.stop.check().map_err(|_| LocalError::Stopped)?;
            self.work.budget.charge(1).map_err(CurveError::from)?;
            let Some(fin) = body.edge(e).and_then(|x| x.fins().next()) else {
                continue;
            };
            if !read.insert(fin.face) {
                continue;
            }
            let face = body.face(fin.face).ok_or_else(|| absent(fin.face.into()))?;
            let onto = |u: &EdgeUse| mating.get(&u.edge);
            let meter = &mut Meter::new(self.work.budget, self.work.stop);
            if let Some(own) = ball::lifted_onto(body, face, onto, res, meter)? {
                self.work.balls.insert(fin.face, own);
            }
        }
        Ok(())
    }

    /// The work box's corners: the body's box grown by its diagonal, twice the distance and
    /// one millimetre.
    fn corners(&self) -> Result<[Point3; 8], LocalError> {
        let b = self.work.body.bounding_box().ok_or(LocalDefect::NoBox)?;
        let (lo, hi) = (b.min(), b.max());
        let m = lo.distance(hi) + 2.0 * self.d + 1.0;
        let (lo, hi) = (
            Point3::new(lo.x - m, lo.y - m, lo.z - m),
            Point3::new(hi.x + m, hi.y + m, hi.z + m),
        );
        let mut out = [lo; 8];
        for (i, c) in out.iter_mut().enumerate() {
            *c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
        }
        Ok(out)
    }

    fn plan(&mut self, mut picked: BTreeSet<EdgeId>, proofs: Proofs) -> Result<Plan, LocalError> {
        let body = self.work.body;
        // The sides that run on free past a corner (the pin's `grown`, `runs_free`): their
        // vertex stays, so it takes no closure; an edge is added along the side instead.
        let mut free: BTreeMap<VertexId, EdgeId> = BTreeMap::new();
        if self.mating.is_none() {
            for &e in &picked {
                for (v, side) in
                    runs_free(body, e, &mut self.seams, self.work.budget, self.work.stop)?
                {
                    free.insert(v, side);
                    if let Some(fin) = body.edge(e).and_then(|x| x.fins().next()) {
                        self.free.insert(fin.face);
                    }
                }
            }
        }
        // The side's closure (SolidCraft's `grown`): across a smooth side the face beside grows
        // past its continuing edge too; across a crease that edge must be picked as well
        // ([`ExtendRefusal::PickAcross`]), but where the side runs on along an edge of a face
        // that does not grow (the pin's `Along`). The mate takes every boundary edge at a seam.
        let asked = picked.clone();
        let mut along: BTreeMap<VertexId, (FaceId, EdgeId)> = BTreeMap::new();
        let mut queue: Vec<EdgeId> = picked.iter().copied().collect();
        // The face across's continuing edges at creased sides: each must be picked.
        let mut creased: Vec<EdgeId> = Vec::new();
        while let Some(e) = queue.pop() {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for v in edge.ends() {
                if free.contains_key(&v) || along.contains_key(&v) {
                    continue;
                }
                if self.mating.is_none()
                    && let Some(at) = self.along_at(v, e, &asked)?
                {
                    along.insert(v, at);
                    continue;
                }
                let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
                let mut seam = false;
                let mut boundary = Vec::new();
                for n in vx.edges().filter(|n| !self.work.lifts(n.id())) {
                    match n.fins().len() {
                        1 => boundary.push(n.id()),
                        2 => seam = true,
                        _ => return Err(ExtendUnsupported::Vertex(v).into()),
                    }
                }
                if !seam {
                    continue;
                }
                if let Some(mating) = &mut self.mating {
                    // onto the surface of the edge it goes on from
                    let onto = mating.get(&e).ok_or_else(|| absent(e.into()))?.clone();
                    for n in boundary {
                        if picked.insert(n) {
                            mating.insert(n, onto.clone());
                            queue.push(n);
                        }
                    }
                    continue;
                }
                // The face's side at `v` onto the face across (SolidCraft's `grown`): a
                // smooth side grows that face past its continuing edge too; across a crease
                // that edge must be picked as well (checked once the closure is whole).
                let f = edge
                    .fins()
                    .next()
                    .ok_or(ExtendRefusal::NotBoundary(e))?
                    .face;
                for (side, at) in next_to(body, f, e)? {
                    if at != v {
                        continue;
                    }
                    let sv = body.edge(side).ok_or_else(|| absent(side.into()))?;
                    let g = match sv.fins().map(|x| x.face).collect::<Vec<_>>().as_slice() {
                        [a, b] if a != b => {
                            if *a == f {
                                *b
                            } else {
                                *a
                            }
                        }
                        _ => continue,
                    };
                    let cont = continuing(body, g, side, v)?;
                    if self.smooth(side)? {
                        if picked.insert(cont) {
                            queue.push(cont);
                        }
                    } else {
                        creased.push(cont);
                    }
                }
            }
        }
        if let Some(&c) = creased.iter().find(|c| !picked.contains(c)) {
            return Err(ExtendRefusal::PickAcross(c).into());
        }
        // A face beside a side run along its edge must not grow at all: the side would run on
        // past its grown edge (the pin's crease).
        for (&v, &(g, c)) in &along {
            let grows = picked.iter().any(|&e| {
                body.edge(e)
                    .is_some_and(|x| x.fins().any(|fin| fin.face == g))
            });
            if grows {
                return Err(ExtendRefusal::PickAcross(c).into());
            }
            self.along.insert(v);
        }
        // The surfaces, extended through LO1, and each picked edge's wall and new curve.
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        let mut moved: BTreeMap<EdgeId, Moved> = BTreeMap::new();
        for &e in &picked {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let face = edge
                .fins()
                .next()
                .ok_or(ExtendRefusal::NotBoundary(e))?
                .face;
            if faces.insert(face) {
                self.lo1(face)?;
            }
            let m = match &self.mating {
                Some(mating) => {
                    let onto = mating.get(&e).ok_or_else(|| absent(e.into()))?.clone();
                    self.mated(e, face, onto)?
                }
                None => self.wall(e, face)?,
            };
            moved.insert(e, m);
        }
        // At the middle, faces meeting at a corner end on one point of the seam (the pin's
        // corner solve); all along, each keeps its distance and the corner may be a step.
        if self.mating.is_none() && self.measure == Measure::AtMiddle {
            self.meet_corners(&picked, &mut moved)?;
        }
        self.room_round(&moved, proofs)?;
        // The vertices.
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &picked {
            ends.extend(body.edge(e).ok_or_else(|| absent(e.into()))?.ends());
        }
        let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
        let mut added: Vec<Added> = Vec::new();
        for &v in &ends {
            self.work.stop.check().map_err(|_| LocalError::Stopped)?;
            match self.vertex(v, &picked, &moved, free.get(&v).copied())? {
                End::Moves(p) => {
                    vertices.insert(v, p);
                }
                End::Adds(a) => added.push(a),
                End::Steps(step) => {
                    vertices.insert(v, step.near);
                    self.free.insert(step.added.face);
                    added.push(step.added);
                }
            }
        }
        // The edges: the picked ones on their new curves, and every edge at a moved vertex
        // on its own.
        let mut changed: BTreeSet<EdgeId> = picked.clone();
        for &v in vertices.keys() {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let at = vx.edges().map(scx_brep::Edge::id);
            changed.extend(at.filter(|&e| !self.work.lifts(e)));
        }
        let mut edges: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        for &e in &changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.ends();
            let place = |v: VertexId| -> Result<Point3, LocalError> {
                if let Some(a) = added.iter().find(|a| a.edge == e && a.at == v) {
                    return Ok(a.to);
                }
                match vertices.get(&v) {
                    Some(p) => Ok(*p),
                    None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
                }
            };
            let (p0, p1) = (place(v0)?, place(v1)?);
            let runs = Runs::of(e, [v0, v1], &moved, body);
            let new = moved
                .get(&e)
                .map(|m| &m.curve)
                .or_else(|| self.lines.get(&e))
                .cloned();
            edges.insert(e, self.span(e, new.as_ref(), runs, p0, p1, v0 == v1)?);
            faces.extend(edge.fins().map(|f| f.face));
        }
        Ok(Plan {
            vertices,
            added,
            edges,
            faces,
            surfaces: BTreeMap::new(),
            fitted: BTreeSet::new(),
        })
    }

    /// [`Measure::AtMiddle`]'s corners, the pin's corner solve
    /// (`trim_extend::corner::corner_distances`, which SolidCraft's `continued` reaches through
    /// ops' `extend_distances_at_corners`): where the two picked
    /// edges of a seam's two faces end at one of its vertices (a corner: two walls' tops at
    /// the edge between the walls), each face's wall carries the seam on to its own point, and
    /// a face whose edge is trimmed within its surface generally carries it to another point
    /// than its neighbour's. The corner is the farther of the two, so that every face moves out
    /// at least `d`: the face that falls short moves its edge on, still parallel to the old one,
    /// through that point. On a plane with a straight edge that distance is exact (the pin's
    /// `through_distance`: the point's distance from the edge's line across the face); on any
    /// other face it is found by the pin's secant rule on how far along the seam the face's
    /// wall carries it ([`Grow::secant`]). A face moved for a corner at each end is moved for each
    /// in turn, the rounds repeated until every corner is one point, as many rounds as picks
    /// (distances only grow). A corner whose walls already meet (both edges whole sides of
    /// their planes' boxes, square to the seam) is left as it is.
    ///
    /// Refused as the pin refuses: [`ExtendUnsupported::CornerSecondPick`] for a face that must
    /// move on with another picked edge (it grows once, by one distance, past all of them);
    /// [`ExtendUnsupported::CornerShallow`] for one that would move more than [`STRETCH`]
    /// times `d`; [`ExtendRefusal::WallsDisagree`] where the face would have to move back (its
    /// wall carries the seam elsewhere: the faces part) or the corners do not settle; and the
    /// secant rule's own ([`Grow::secant`]).
    fn meet_corners(
        &mut self,
        picked: &BTreeSet<EdgeId>,
        moved: &mut BTreeMap<EdgeId, Moved>,
    ) -> Result<(), LocalError> {
        let body = self.work.body;
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for &e in picked {
            ends.extend(body.edge(e).ok_or_else(|| absent(e.into()))?.ends());
        }
        // (vertex, seam, the picks on either face)
        let mut corners: Vec<(VertexId, EdgeId, [EdgeId; 2])> = Vec::new();
        for v in ends {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let (mut mine, mut seams, mut others) = (Vec::new(), Vec::new(), 0usize);
            for e in vx.edges() {
                if picked.contains(&e.id()) {
                    mine.push(e.id());
                } else if e.fins().len() == 2 {
                    seams.push(e.id());
                } else {
                    others += 1;
                }
            }
            let (&[a, b], &[s], 0) = (mine.as_slice(), seams.as_slice(), others) else {
                continue;
            };
            let (fa, fb) = (
                moved.get(&a).ok_or_else(|| absent(a.into()))?.face,
                moved.get(&b).ok_or_else(|| absent(b.into()))?.face,
            );
            if fa != fb {
                corners.push((v, s, [a, b]));
            }
        }
        if corners.is_empty() {
            return Ok(());
        }
        let meet = 0.5 * self.work.tol;
        for _ in 0..=picked.len() {
            let mut changed = false;
            for &(v, s, [a, b]) in &corners {
                self.work.stop.check().map_err(|_| LocalError::Stopped)?;
                let old = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                let (k, out) = self.carried(s, v)?;
                let mut on = [None, None];
                for (slot, e) in on.iter_mut().zip([a, b]) {
                    let m = moved.get(&e).ok_or_else(|| absent(e.into()))?;
                    let (wall, keep) = (m.wall.clone(), self.filter(m)?);
                    *slot = self.reach(&k, old, out, &wall, keep.as_ref(), None)?;
                }
                // a wall that never meets the seam is refused where the vertex is placed
                let [Some(pa), Some(pb)] = on else { continue };
                if pa.distance(pb) <= meet {
                    continue;
                }
                // the face whose corner is the nearer moves on to the farther
                let (short, target) = if pa.distance(old) < pb.distance(old) {
                    (a, pb)
                } else {
                    (b, pa)
                };
                let m = moved.get(&short).ok_or_else(|| absent(short.into()))?;
                let face = m.face;
                let exact = matches!(self.work.surface_of(face)?, Surface::Plane(_))
                    && matches!(m.curve, Curve::Line(_));
                let other = picked
                    .iter()
                    .any(|&e| e != short && moved.get(&e).is_some_and(|n| n.face == face));
                if other {
                    return Err(ExtendUnsupported::CornerSecondPick(face).into());
                }
                let now = self.through.get(&short).copied().unwrap_or(self.d);
                let from = if short == a { pa } else { pb };
                let (through, m) = if exact {
                    let Outward { p, o, .. } = self.outward(short, face)?;
                    let through = (target - p).dot(o);
                    if through.is_nan() || through <= now {
                        return Err(ExtendRefusal::WallsDisagree(v).into());
                    }
                    if through > STRETCH * self.d {
                        return Err(ExtendUnsupported::CornerShallow(face).into());
                    }
                    self.through.insert(short, through);
                    (through, self.wall(short, face)?)
                } else {
                    // each step re-makes the face's wall moved `d1` and reads where the seam
                    // meets it
                    self.secant(face, (v, old), (now, from), target, |x, d1| {
                        x.through.insert(short, d1);
                        let m = x.wall(short, face)?;
                        let keep = x.filter(&m)?;
                        let w = x.reach(&k, old, out, &m.wall, keep.as_ref(), None)?;
                        Ok((w, m))
                    })?
                };
                // a face that must move no farther to meet the farther point carries the
                // seam elsewhere: the faces part
                if through <= now {
                    return Err(ExtendRefusal::WallsDisagree(v).into());
                }
                moved.insert(short, m);
                changed = true;
            }
            if !changed {
                return Ok(());
            }
        }
        // corners whose faces keep moving each other on (a ring that does not settle)
        match corners.first() {
            Some(&(v, ..)) => Err(ExtendRefusal::WallsDisagree(v).into()),
            None => Ok(()),
        }
    }

    /// The pin's secant arm of the corner solve (`trim_extend::corner::reach` for any face
    /// other than a plane with a straight edge): `face`'s picked edge, moved `from.0` with its
    /// corner at `from.1` on the seam leaving vertex `v` (at `old`), moved on until its
    /// corner is `target` (farther along the seam), within half the tolerance: the distance
    /// and what `corner_at` made there. `corner_at(d)` grows the face by `d` its own way (a
    /// wall's moved edge, [`Grow::meet_corners`]; the face's grown trim alone,
    /// [`Grow::face_by_face`]) and gives where it carries the seam (`None`: not at all). The
    /// first step takes the corner's distance along the seam in proportion to the edge's
    /// (exact where it is linear, as on a cylinder's level top moved up its rulings); then
    /// the secant rule on how far along the seam the corner lies, at most [`CORNER_STEPS`]
    /// steps.
    ///
    /// Refused as the pin refuses: [`ExtendUnsupported::CornerShallow`] for a distance past
    /// [`STRETCH`] times `d` (or not finite and positive); [`ExtendUnsupported::CornerStill`]
    /// where the corner does not move on along the seam as the edge moves out;
    /// [`ExtendRefusal::WallsDisagree`] where the moved face reaches as far along the seam as
    /// the target but elsewhere, or not at all (the faces carry the seam on differently);
    /// [`ExtendUnsupported::CornerUnmet`] for no meeting within the steps (the pin's
    /// `NotConverged`).
    fn secant<T>(
        &mut self,
        face: FaceId,
        (v, old): (VertexId, Point3),
        from: (f64, Point3),
        target: Point3,
        mut corner_at: impl FnMut(&mut Self, f64) -> Result<(Option<Point3>, T), LocalError>,
    ) -> Result<(f64, T), LocalError> {
        let tol = self.work.tol;
        let meet = 0.5 * tol;
        let want = target.distance(old);
        let (mut d0, w0) = from;
        let r0 = w0.distance(old);
        // a corner moves along the seam at least as far as the edge moves (the distance over
        // the sine of the angle they meet at): one that moved less than half of that, or of
        // the tolerance, has not moved
        if r0.is_nan() || r0 <= 0.5 * d0.min(tol) {
            return Err(ExtendUnsupported::CornerStill(face).into());
        }
        let mut g0 = r0 - want;
        let mut d1 = d0 * want / r0;
        for _ in 0..CORNER_STEPS {
            self.work.stop.check().map_err(|_| LocalError::Stopped)?;
            if !(d1.is_finite() && d1 > 0.0 && d1 <= STRETCH * self.d) {
                return Err(ExtendUnsupported::CornerShallow(face).into());
            }
            let (w1, made) = corner_at(self, d1)?;
            let Some(w1) = w1 else {
                return Err(ExtendRefusal::WallsDisagree(v).into());
            };
            if w1.distance(target) <= meet {
                return Ok((d1, made));
            }
            let g1 = w1.distance(old) - want;
            // as far along the seam but elsewhere: the faces carry it on differently
            if g1.abs() <= meet {
                return Err(ExtendRefusal::WallsDisagree(v).into());
            }
            let slope = (g1 - g0) / (d1 - d0);
            if !(slope.is_finite() && slope > 0.0) {
                return Err(ExtendUnsupported::CornerStill(face).into());
            }
            (d0, g0) = (d1, g1);
            d1 -= g1 / slope;
        }
        Err(ExtendUnsupported::CornerUnmet(face).into())
    }

    /// Calls LO1 on the face's surface over the work box: the identity on the kinds built.
    fn lo1(&mut self, face: FaceId) -> Result<(), LocalError> {
        let s = self.work.surface_of(face)?.clone();
        if !s.is_analytic() {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        let over = self.work.extent(&s, &self.corners)?;
        let grown = scx_surface::extend(&s, over)?;
        if grown.surface != s || !grown.joints.is_empty() {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        Ok(())
    }

    /// The middle of edge `e` of `face`, the unit direction out of the face across it there,
    /// square to the edge in the face's surface (`o = t x N`), the surface's normal there and
    /// the edge's sense in the face.
    fn outward(&mut self, e: EdgeId, face: FaceId) -> Result<Outward, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        let used = f
            .uses()
            .find(|u| u.record().edge == e)
            .ok_or_else(|| absent(e.into()))?;
        let sense = used.sense();
        let t = interval.mid();
        let p = curve.point(t);
        let along = curve.jet::<1>(t, Approach::Above).d[0] * sense.sign();
        let s = f.surface().clone();
        let uv = self
            .work
            .foot_by(&s, p, used.uv_at(t))?
            .ok_or(ExtendUnsupported::Curve(e))?;
        let n = s
            .normal(uv, [Approach::Above; 2])
            .ok_or(ExtendUnsupported::Curve(e))?;
        let o = along
            .cross(n.as_vec())
            .normalized()
            .ok_or(ExtendUnsupported::Curve(e))?
            .as_vec();
        Ok(Outward { p, o, n, sense })
    }

    /// The picked edge's wall and new curve (module docs).
    fn wall(&mut self, e: EdgeId, face: FaceId) -> Result<Moved, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let s = self.work.surface_of(face)?.clone();
        let Outward { p, o, n, sense } = self.outward(e, face)?;
        let d = self.through.get(&e).copied().unwrap_or(self.d);
        let tol = self.work.tol;
        let frame = |at: Point3, z: Vec3, x: Vec3| Frame::new(at, z, x).ok_or(LocalDefect::NoBox);
        // A NURBS edge on a plane within `tol` of a line moves as that line, exactly (the
        // pin's `trim_extend::is_straight`: a skin's rails and flat sections are such).
        let as_line: Option<Curve> = match (&s, curve) {
            (Surface::Plane(_), Curve::Nurbs(_)) => curve
                .line_within(*interval, tol)
                .map(|(a, dir)| Line::new(a, dir))
                .transpose()?
                .map(Curve::Line),
            _ => None,
        };
        let curve = as_line.as_ref().unwrap_or(curve);
        match (&s, curve) {
            (Surface::Plane(_), Curve::Line(l)) => {
                let new = Line::new(l.origin() + o * d, l.direction())?;
                let wall = Plane::new(frame(p + o * d, o, l.direction())?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                    turn: None,
                    roll: None,
                })
            }
            (Surface::Plane(pl), Curve::Circle(c)) => {
                let z = c.frame().z().as_vec();
                if z.cross(pl.frame().z().as_vec()).length() > SQUARE {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let r = c.radius().mm();
                let radial = (p - c.frame().origin()) * (1.0 / r);
                let r2 = if radial.dot(o) > 0.0 { r + d } else { r - d };
                if r2 <= tol {
                    return Err(ExtendRefusal::PastCentre(e).into());
                }
                let new = Circle::new(*c.frame(), Length::from_mm(r2), c.sense())?;
                let wall = Cylinder::new(*c.frame(), Length::from_mm(r2), Sense::Forward)?;
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Cylinder(wall),
                    turn: None,
                    roll: None,
                })
            }
            (Surface::Cylinder(cy), Curve::Circle(c)) => {
                let axis = cy.frame().z().as_vec();
                let z = c.frame().z().as_vec();
                let centre = c.frame().origin();
                let off = centre - cy.frame().origin();
                let off_axis = (off - axis * off.dot(axis)).length();
                if z.cross(axis).length() > SQUARE
                    || off_axis > tol
                    || (c.radius().mm() - cy.radius().mm()).abs() > tol
                {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let up = if o.dot(axis) > 0.0 { axis } else { axis * -1.0 };
                let x = c.frame().x().as_vec();
                let new_frame = frame(centre + up * d, z, x)?;
                let new = Circle::new(new_frame, c.radius(), c.sense())?;
                let wall = Plane::new(frame(centre + up * d, up, x)?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                    turn: None,
                    roll: None,
                })
            }
            (Surface::Cylinder(cy), Curve::Line(l)) => {
                let (axis, base) = (cy.frame().z().as_vec(), cy.frame().origin());
                if l.direction().cross(axis).length() > SQUARE * l.direction().length() {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let r = cy.radius().mm();
                let turn = d / r;
                if turn >= TAU {
                    return Err(ExtendRefusal::Wraps(e).into());
                }
                let rel = p - base;
                let radial = (rel - axis * rel.dot(axis)) * (1.0 / r);
                let round = axis.cross(radial);
                let phi = if o.dot(round) > 0.0 { turn } else { -turn };
                let (sin, cos) = (fmath::sin(phi), fmath::cos(phi));
                let radial2 = radial * cos + round * sin;
                let foot = base + axis * (l.origin() - base).dot(axis);
                let new = Line::new(foot + radial2 * r, l.direction())?;
                let wall = Plane::new(frame(base, axis.cross(radial2), axis)?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                    turn: Some(Turn {
                        rot: Affine::rotation(base, axis, phi)
                            .map_err(|_| ExtendUnsupported::Curve(e))?,
                        base,
                        side: radial2,
                        axis,
                        from: radial,
                        by: phi,
                    }),
                    roll: None,
                })
            }
            (Surface::Cone(k), Curve::Line(_)) => {
                // A line on a cone is a ruling.
                let fr = k.frame();
                self.turned(
                    e,
                    face,
                    curve,
                    *interval,
                    (fr.origin(), fr.z().as_vec()),
                    p,
                    o,
                    d,
                )
            }
            (Surface::Torus(t), Curve::Circle(c))
                if meridian(t.frame(), t.major().mm(), t.minor().mm(), c, tol) =>
            {
                let fr = t.frame();
                self.turned(
                    e,
                    face,
                    curve,
                    *interval,
                    (fr.origin(), fr.z().as_vec()),
                    p,
                    o,
                    d,
                )
            }
            (Surface::Sphere(sp), Curve::Circle(c))
                if meridian(sp.frame(), 0.0, sp.radius().mm(), c, tol) =>
            {
                let fr = sp.frame();
                self.turned(
                    e,
                    face,
                    curve,
                    *interval,
                    (fr.origin(), fr.z().as_vec()),
                    p,
                    o,
                    d,
                )
            }
            (Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_), Curve::Circle(c)) => {
                let par = parallel(&s, c, p, o, d, tol).ok_or(ExtendUnsupported::Curve(e))?;
                let (centre, radius, wall, roll) = par.map_err(|why| why.of(e))?;
                let new_frame = frame(centre, c.frame().z().as_vec(), c.frame().x().as_vec())?;
                let new = Circle::new(new_frame, Length::from_mm(radius), c.sense())?;
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall,
                    turn: None,
                    roll,
                })
            }
            (Surface::Plane(_), Curve::Nurbs(_) | Curve::Ellipse(_)) => {
                // Its offset in the plane over its own interval (the pin's
                // `trim_extend::offset`), to the right of its run seen from the normal the face
                // lies to the left of, within a tenth of the tolerance: the pin's `0.1 * tol`.
                let up = if sense == Sense::Forward { n } else { -n };
                let off = curve
                    .planar_offset(
                        *interval,
                        up,
                        d,
                        0.1 * tol,
                        self.work.budget,
                        self.work.stop,
                    )
                    .map_err(|err| match err {
                        CurveError::Offset(_) => ExtendUnsupported::Offset(e).into(),
                        other => LocalError::from(other),
                    })?;
                // Its wall: the offset raised square to the plane through the work box, as
                // the exact net of that extrusion (a NURBS wall, which the hits search).
                let reach = self.corners[0].distance(self.corners[7]);
                let v = Extent1d::new(-reach, reach).ok_or(LocalDefect::NoBox)?;
                let raised = Extrusion::new(&off.curve, off.over, n.as_vec(), v)
                    .and_then(Procedural::new)
                    .map_err(SurfaceError::Procedural)?;
                Ok(Moved {
                    face,
                    curve: off.curve,
                    wall: Surface::Nurbs(Arc::clone(raised.shared_net())),
                    turn: None,
                    roll: None,
                })
            }
            _ => Err(ExtendUnsupported::Curve(e).into()),
        }
    }

    /// A cone's ruling or a torus's or sphere's meridian (`curve` over `interval`) turned about the axis
    /// `(base, axis)` (unit) so that the length across at the edge's middle, along the
    /// parallel there, is `d`: the pin's `one_face` / `surface_grown`, which extends the
    /// surface's box past that side by `Surface::extended_by_distance`, the length across
    /// measured at the side's middle. Its wall is the plane through the axis and the new
    /// curve. `p` and `o` are the edge's point and outward direction ([`Grow::outward`]).
    #[allow(clippy::too_many_arguments)]
    fn turned(
        &self,
        e: EdgeId,
        face: FaceId,
        curve: &Curve,
        interval: Extent1d,
        (base, axis): (Point3, Vec3),
        p: Point3,
        o: Vec3,
        d: f64,
    ) -> Result<Moved, LocalError> {
        let tol = self.work.tol;
        let radial = |q: Point3| {
            let rel = q - base;
            rel - axis * rel.dot(axis)
        };
        let m = curve.point(interval.mid());
        let rm = radial(m);
        let rho = rm.length();
        if rho <= tol {
            return Err(ExtendUnsupported::Curve(e).into());
        }
        let turn = d / rho;
        if turn >= TAU {
            return Err(ExtendRefusal::Wraps(e).into());
        }
        // The way round the axis `o` points, read where it was taken (the middle's radial if
        // `p` is on the axis, a ruling's end at the apex).
        let rp = radial(p);
        let from = if rp.length() > tol { rp } else { rm };
        let phi = if o.dot(axis.cross(from)) > 0.0 {
            turn
        } else {
            -turn
        };
        let rot = Affine::rotation(base, axis, phi).map_err(|_| ExtendUnsupported::Curve(e))?;
        let (new, _) = curve.transformed(&rot)?;
        let r2 = rot.apply_vec(rm);
        let wall = Frame::new(base, axis.cross(r2), axis).ok_or(LocalDefect::NoBox)?;
        Ok(Moved {
            face,
            curve: new,
            wall: Surface::Plane(Plane::new(wall)),
            turn: Some(Turn {
                rot,
                base,
                side: r2,
                axis,
                from: rm,
                by: phi,
            }),
            roll: None,
        })
    }

    /// Where the vertex goes (module docs); `free`, the side of a picked edge's face that runs
    /// on free past `v` ([`runs_free`]).
    fn vertex(
        &mut self,
        v: VertexId,
        picked: &BTreeSet<EdgeId>,
        moved: &BTreeMap<EdgeId, Moved>,
        free: Option<EdgeId>,
    ) -> Result<End, LocalError> {
        let body = self.work.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        if let Some(side) = free {
            return self.run_free(v, side, picked, moved);
        }
        // A mated corner already on the surface of each picked edge there stays.
        if self.mating.is_some() {
            let mut stays = true;
            for e in vx.edges().map(scx_brep::Edge::id) {
                if let Some(m) = moved.get(&e) {
                    stays = stays && self.work.foot(&m.wall, old)?.1 <= self.work.tol;
                }
            }
            if stays {
                return Ok(End::Moves(old));
            }
        }
        let (mut mine, mut seams, mut others) = (Vec::new(), Vec::new(), Vec::new());
        for e in vx.edges().filter(|e| !self.work.lifts(e.id())) {
            let id = e.id();
            if picked.contains(&id) {
                mine.push(id);
            } else if e.fins().len() == 2 {
                seams.push(id);
            } else {
                others.push(id);
            }
        }
        let wall_of = |e: EdgeId| moved.get(&e).ok_or_else(|| absent(e.into()));
        match (mine.as_slice(), seams.as_slice(), others.as_slice()) {
            // Two faces' picked edges at the seam between them, each moved its own distance.
            (&[a, b], &[s], &[])
                if self.mating.is_none()
                    && self.measure == Measure::AllAlong
                    && wall_of(a)?.face != wall_of(b)?.face =>
            {
                let (k, out) = self.carried(s, v)?;
                let mut on = Vec::with_capacity(2);
                for e in [a, b] {
                    let m = wall_of(e)?;
                    let (wall, keep, face) = (m.wall.clone(), self.filter(m)?, m.face);
                    let hit = self
                        .first_hit(&k, old, out, &wall, keep.as_ref())?
                        .ok_or(ExtendRefusal::NeverMeets(s))?;
                    on.push((hit, e, face));
                }
                // in order along the seam's own curve, not by how far from the old corner
                on.sort_by(|(x, ..), (y, ..)| x.gone.total_cmp(&y.gone));
                let [(near, ..), (far, long, face)] = on.as_slice() else {
                    return Err(ExtendUnsupported::Vertex(v).into());
                };
                let ends = [k.point(near.t), k.point(far.t)];
                match one_place(near.point, far.point, ends, self.work.tol) {
                    Some(true) => return Ok(End::Moves(near.point)),
                    Some(false) => {}
                    None => return Err(ExtendRefusal::Parts(s).into()),
                }
                let over = Extent1d::new(near.t.min(far.t), near.t.max(far.t))
                    .ok_or(ExtendUnsupported::Vertex(v))?;
                Ok(End::Steps(Step {
                    near: near.point,
                    added: Added {
                        at: v,
                        to: far.point,
                        edge: *long,
                        face: *face,
                        slot: slot(body, *face, s, *long, v)?,
                        legs: vec![Leg {
                            end: far.point,
                            curve: k,
                            over,
                            back: far.t < near.t,
                        }],
                    },
                }))
            }
            // A seam runs on to the side's walls.
            (&[first, ..], &[s], &[]) => {
                let (k, out) = self.carried(s, v)?;
                let wall = wall_of(first)?.wall.clone();
                let on = self.filter(wall_of(first)?)?;
                let far = self.far(s, v)?;
                let p = self
                    .reach(&k, old, out, &wall, on.as_ref(), far)?
                    .ok_or(ExtendRefusal::NeverMeets(s))?;
                for &e in &mine {
                    let w = wall_of(e)?.wall.clone();
                    let (_, dist) = self.work.foot(&w, p)?;
                    if dist > self.work.tol {
                        return Err(ExtendRefusal::WallsDisagree(v).into());
                    }
                }
                Ok(End::Moves(p))
            }
            // Two picked edges meet where one's new curve crosses the other's wall.
            (&[a, b], &[], &[]) => {
                let pair = [(a, wall_of(a)?), (b, wall_of(b)?)];
                if let Some(p) = self.level_corner(pair, v)? {
                    return Ok(End::Moves(p));
                }
                let c = wall_of(a)?.curve.clone();
                // Two mated edges that run on into each other smoothly, or along one curve, touch
                // and don't cross: they meet beside the old corner, where both curves pass.
                if self.mating.is_some() {
                    let d = wall_of(b)?.curve.clone();
                    let (on_c, on_d) = (self.foot_of(&c, old)?, self.foot_of(&d, old)?);
                    let (p, q) = (c.point(on_c), d.point(on_d));
                    if p.distance(q) <= self.work.tol {
                        return Ok(End::Moves(p));
                    }
                }
                let w = wall_of(b)?.wall.clone();
                let corners = self.corners;
                // Looked for from where a turn takes the corner: past a quarter turn the
                // axis's far side is the nearer to where it was.
                let turn = wall_of(a)?.turn.or(wall_of(b)?.turn);
                let from = turn.map_or(old, |t| t.rot.apply(old));
                let p = self
                    .work
                    .hit(&c, &w, from, &corners)?
                    .ok_or(ExtendRefusal::NeverMeets(b))?;
                if let Some(on) = self.filter(wall_of(b)?)?
                    && !on.holds(p, self.work.tol, self.work.budget, self.work.stop)?
                {
                    return Err(ExtendRefusal::NeverMeets(b).into());
                }
                Ok(End::Moves(p))
            }
            // A closed picked edge alone: its vertex onto its new curve.
            (&[e], &[], &[]) => {
                let c = &wall_of(e)?.curve;
                let at = c
                    .invert_within(old, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                Ok(End::Moves(c.point(at)))
            }
            // A neighbour carried along.
            (&[e], &[], &[n]) => {
                let face = wall_of(e)?.face;
                let wall = wall_of(e)?.wall.clone();
                let nb = body.edge(n).ok_or_else(|| absent(n.into()))?;
                let EdgeShape::Curve { curve, interval } = &nb.geometry().shape else {
                    return Err(ExtendUnsupported::Vertex(v).into());
                };
                let (k, out) = self.carried(n, v)?;
                let on = self.filter(wall_of(e)?)?;
                // One that runs along the edge there bounds the strip only if it leaves it outward
                // ([`beside`]).
                let out_of = if !self.shared(n)
                    && self.tangent_at([e, n], v)?
                    && !self.carried_meets(wall_of(e)?, old, out)?
                {
                    self.out_at(face, e, v)?
                } else {
                    None
                };
                let rises = match out_of {
                    Some(o) if self.mating.is_none() => Some(
                        self.goes([e, n], v, o)?
                            .ok_or(ExtendRefusal::NeverMeets(n))?
                            == Leaves::Outward,
                    ),
                    _ => None,
                };
                // At an inner corner the sheet grows and the neighbour gets shorter.
                if self.mating.is_none()
                    && !self.shared(n)
                    && match rises {
                        Some(rises) => rises,
                        None => self.inner(face, [e, n], v)?,
                    }
                {
                    let far = Some(self.other_end(n, v)?);
                    let p = self
                        .back(&k, old, out, &wall, on.as_ref(), far)?
                        .ok_or(ExtendRefusal::UsedUp(n))?;
                    self.cut.insert((n, v));
                    return Ok(End::Moves(p));
                }
                let far = self.far(n, v)?;
                if let Some(o) = out_of {
                    // A mate that trims the face back cuts the neighbour on its own curve.
                    if let Some(p) = self.back(&k, old, out, &wall, on.as_ref(), far)? {
                        return Ok(End::Moves(p));
                    }
                    if let Some(end) = self.square_side([e, n], v, o, wall_of(e)?)? {
                        // A mate past a neighbour that leaves the edge outward has used it up.
                        if self.mating.is_some()
                            && self
                                .goes([e, n], v, o)?
                                .ok_or(ExtendRefusal::NeverMeets(n))?
                                == Leaves::Outward
                        {
                            return Err(ExtendRefusal::UsedUp(n).into());
                        }
                        return Ok(end);
                    }
                }
                let plane = matches!(self.work.surface_of(face)?, Surface::Plane(_));
                // A NURBS neighbour on a plane within `tol` of a line is carried as that line
                // and becomes it, lengthened (the pin's `trim_extend::is_straight`).
                if plane
                    && matches!(curve, Curve::Nurbs(_))
                    && let Some((a, dir)) = curve.line_within(*interval, self.work.tol)
                {
                    let line: Curve = Line::new(a, dir)?.into();
                    let p = self
                        .reach(&line, old, out, &wall, on.as_ref(), far)?
                        .ok_or(ExtendRefusal::NeverMeets(n))?;
                    self.lines.insert(n, line);
                    return Ok(End::Moves(p));
                }
                // A line on any face, and a conic on a curved one, is carried on as its own
                // curve: a conic with an arc on an algebraic surface lies on it whole.
                if matches!(curve, Curve::Line(_)) || (!plane && !matches!(curve, Curve::Nurbs(_)))
                {
                    let p = self
                        .reach(&k, old, out, &wall, on.as_ref(), far)?
                        .ok_or(ExtendRefusal::NeverMeets(n))?;
                    return Ok(End::Moves(p));
                }
                if !plane {
                    return Err(ExtendUnsupported::Neighbour(n).into());
                }
                // A mate that trims the face back cuts the curved neighbour on its own curve.
                if far.is_some()
                    && let Some(p) = self.back(&k, old, out, &wall, on.as_ref(), far)?
                {
                    return Ok(End::Moves(p));
                }
                let tangent: Curve = Line::new(old, out)?.into();
                let to = self
                    .reach(&tangent, old, out, &wall, on.as_ref(), None)?
                    .ok_or(ExtendRefusal::NeverMeets(n))?;
                let slot = slot(body, face, n, e, v)?;
                Ok(End::Adds(Added {
                    at: v,
                    to,
                    edge: e,
                    face,
                    slot,
                    legs: Vec::new(),
                }))
            }
            // A side run on along an edge of the face beside it (the pin's `Along`): the vertex
            // moves along the side, the edge beside it shortened to the new vertex.
            (&[e], &[s], &[c]) if self.along.contains(&v) => {
                let (k, out) = self.carried(s, v)?;
                let wall = wall_of(e)?.wall.clone();
                let on = self.filter(wall_of(e)?)?;
                let p = self
                    .reach(&k, old, out, &wall, on.as_ref(), None)?
                    .ok_or(ExtendRefusal::NeverMeets(s))?;
                // at or past the edge's far end the edge would vanish or turn back
                let ce = body.edge(c).ok_or_else(|| absent(c.into()))?;
                let [c0, c1] = ce.ends();
                let w = if c0 == v { c1 } else { c0 };
                let far = body.vertex(w).ok_or_else(|| absent(w.into()))?.point();
                let tol = self.work.tol;
                if old.distance(p) >= old.distance(far) - tol || (far - p).dot(out) <= tol {
                    return Err(ExtendRefusal::PastEnd(c).into());
                }
                Ok(End::Moves(p))
            }
            _ => Err(ExtendUnsupported::Vertex(v).into()),
        }
    }

    /// The pin's `Along` (SolidCraft's `grown`, `rest_pieces`, `join_along`): at the end `v`
    /// of picked edge `e`, the side the face lengthens is a seam at a crease with a face `g`
    /// that grows nowhere (no edge of it in `asked`), and `g`'s boundary edge going on from the
    /// side at `v` lies on the side's own curve, so the two run on as one edge. The side is
    /// then lengthened along that edge, which is shortened to the new corner, and `g` does not
    /// grow; the face `g` and the edge going on, else `None` (the closure picks `g`'s edge, as
    /// for a smooth seam). At or past the edge's far end:
    /// [`ExtendRefusal::PastEnd`].
    fn along_at(
        &mut self,
        v: VertexId,
        e: EdgeId,
        asked: &BTreeSet<EdgeId>,
    ) -> Result<Option<(FaceId, EdgeId)>, LocalError> {
        let body = self.work.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let (mut seams, mut boundary) = (Vec::new(), Vec::new());
        for n in vx.edges() {
            match n.fins().len() {
                2 => seams.push(n.id()),
                1 if n.id() != e => boundary.push(n.id()),
                _ => {}
            }
        }
        let (&[s], &[c]) = (seams.as_slice(), boundary.as_slice()) else {
            return Ok(None);
        };
        if asked.contains(&c) {
            return Ok(None);
        }
        let f = body
            .edge(e)
            .and_then(|x| x.fins().next())
            .ok_or(ExtendRefusal::NotBoundary(e))?
            .face;
        let sv = body.edge(s).ok_or_else(|| absent(s.into()))?;
        let faces: Vec<FaceId> = sv.fins().map(|x| x.face).collect();
        let (&[a, b], true) = (faces.as_slice(), faces.contains(&f)) else {
            return Ok(None);
        };
        let g = if a == f { b } else { a };
        if g == f || goes_on(body, g, s, v)? != Some(c) {
            return Ok(None);
        }
        let on_g = |x: EdgeId| {
            body.edge(x)
                .is_some_and(|y| y.fins().any(|fin| fin.face == g))
        };
        if asked.iter().any(|&x| on_g(x)) {
            return Ok(None);
        }
        // the edge going on lies on the side's curve: its far end and middle
        let EdgeShape::Curve { curve: side, .. } = &sv.geometry().shape else {
            return Ok(None);
        };
        let cv = body.edge(c).ok_or_else(|| absent(c.into()))?;
        let EdgeShape::Curve { curve, interval } = &cv.geometry().shape else {
            return Ok(None);
        };
        let tol = self.work.tol;
        for t in [interval.min(), interval.mid(), interval.max()] {
            if !on_curve(side, curve.point(t), tol, self.work.budget, self.work.stop)? {
                return Ok(None);
            }
        }
        // a smooth seam grows the face beside it with the face, as the closure does
        if self.smooth(s)? {
            return Ok(None);
        }
        Ok(Some((g, c)))
    }

    /// Whether seam `s` is smooth ([`Seams::smooth`]).
    fn smooth(&mut self, s: EdgeId) -> Result<bool, LocalError> {
        let work = &mut self.work;
        self.seams.smooth(work.body, s, work.budget, work.stop)
    }

    /// A side running on free past its corner `v` (the pin's `continued` with a free side: the
    /// face grown alone, its side split where the corner lies on it): `v` stays where the
    /// faces round it meet, and an edge is added from it along `side` (a line carried on as
    /// itself, a curved side on a plane along its end tangent) to the picked edge's wall. A
    /// second face grown past an edge ending at `v` would cross the first there (the pin's
    /// `grown`): [`ExtendRefusal::CrossesAtCorner`].
    fn run_free(
        &mut self,
        v: VertexId,
        side: EdgeId,
        picked: &BTreeSet<EdgeId>,
        moved: &BTreeMap<EdgeId, Moved>,
    ) -> Result<End, LocalError> {
        let body = self.work.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let mine: Vec<EdgeId> = vx
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|x| picked.contains(x))
            .collect();
        let sv = body.edge(side).ok_or_else(|| absent(side.into()))?;
        let [e] = mine.as_slice() else {
            // The edge whose face is not the side's: the second face grown at the corner.
            let beside = |x: &EdgeId| {
                moved
                    .get(x)
                    .is_some_and(|m| !sv.fins().any(|f| f.face == m.face))
            };
            let other = mine.iter().copied().find(beside).unwrap_or(side);
            return Err(ExtendRefusal::CrossesAtCorner(other).into());
        };
        let e = *e;
        let m = moved.get(&e).ok_or_else(|| absent(e.into()))?;
        let (face, wall) = (m.face, m.wall.clone());
        let on = self.filter(m)?;
        let plane = matches!(self.work.surface_of(face)?, Surface::Plane(_));
        let EdgeShape::Curve { curve, .. } = &sv.geometry().shape else {
            return Err(ExtendUnsupported::Vertex(v).into());
        };
        if !plane && !matches!(curve, Curve::Line(_)) {
            return Err(ExtendUnsupported::Vertex(v).into());
        }
        let old = vx.point();
        let (_, out) = self.carried(side, v)?;
        let along: Curve = Line::new(old, out)?.into();
        let to = self
            .reach(&along, old, out, &wall, on.as_ref(), None)?
            .ok_or(ExtendRefusal::NeverMeets(side))?;
        let slot = slot(body, face, side, e, v)?;
        Ok(End::Adds(Added {
            at: v,
            to,
            edge: e,
            face,
            slot,
            legs: Vec::new(),
        }))
    }

    /// The edge's curve and its direction out of the edge at its end `v`.
    fn carried(&self, e: EdgeId, v: VertexId) -> Result<(Curve, Vec3), LocalError> {
        let edge = self.work.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Vertex(v).into());
        };
        let [a, b] = edge.ends();
        let out = if a == b {
            return Err(ExtendUnsupported::Vertex(v).into());
        } else if b == v {
            curve.jet::<1>(interval.max(), Approach::Below).d[0]
        } else {
            curve.jet::<1>(interval.min(), Approach::Above).d[0] * -1.0
        };
        Ok((curve.clone(), out))
    }

    /// Which of a wall's hits count, where the wall meets the face's surface in more than the
    /// new curve: a torus's parallel's plane or cylinder meets it in a second circle, and the
    /// plane through the axis of a turned ruling or meridian in the opposite one, which a side
    /// turned past half a turn crosses first. A sphere's two are one circle, so the axis's side
    /// decides, not the curve.
    /// Elsewhere the wall meets the surface in the new curve alone and no hit is filtered
    /// (research 78, `LO8n` as built).
    fn filter(&self, m: &Moved) -> Result<Option<Keep>, LocalError> {
        // A mating surface may meet the face's surface in several pieces: the chosen one.
        if self.mating.is_some() {
            return Ok(Some(Keep::On(m.curve.clone())));
        }
        Ok(match self.work.surface_of(m.face)? {
            Surface::Torus(_) => Some(Keep::On(m.curve.clone())),
            _ => m.turn.map(Keep::Side),
        })
    }

    /// Where `k` crosses `wall` (on `on`, when given) going back from `from`, against `out`,
    /// short of the neighbour's other end `far`: the crossing nearest to `from`. `None`
    /// without `far` or without such a crossing. One within the tolerance of
    /// `far` is none, and for a mate, whose surface may hold the corner already, one within it of
    /// `from`: an extension's wall stands its whole distance from the corner.
    fn back(
        &mut self,
        k: &Curve,
        from: Point3,
        out: Vec3,
        wall: &Surface,
        on: Option<&Keep>,
        far: Option<Point3>,
    ) -> Result<Option<Point3>, LocalError> {
        let Some(far) = far else {
            return Ok(None);
        };
        let t = k
            .invert_within(from, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        let mut tf = k
            .invert_within(far, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        let vel = k.jet::<1>(t, Approach::Above).d[0];
        let ahead = vel.dot(out) >= 0.0;
        // Back is against `out`: below `t` where `k` runs out, above it otherwise.
        if let Some(per) = k.domain().period() {
            tf = if ahead {
                before(tf, t, per)
            } else {
                past(tf, t, per)
            };
        }
        let Some(ce) = Extent1d::new(t.min(tf), t.max(tf)) else {
            return Ok(None);
        };
        let se = self.work.extent(wall, &self.corners)?;
        self.work.calls += 1;
        let hits = intersect_curve(
            k,
            &ce,
            wall,
            &se,
            self.work.res,
            self.work.budget,
            self.work.stop,
        )?;
        let tol = self.work.tol;
        let mates = self.mating.is_some();
        let mut best: Option<(f64, Point3)> = None;
        for h in &hits {
            self.pay(1)?;
            let CurveSurfaceHit::Point { t: th, point, .. } = h else {
                continue;
            };
            if point.distance(far) <= tol || (mates && point.distance(from) <= tol) {
                continue;
            }
            if let Some(c) = on
                && !c.holds(*point, tol, self.work.budget, self.work.stop)?
            {
                continue;
            }
            let gone = (th - t).abs();
            if best.is_none_or(|(g, _)| gone < g) {
                best = Some((gone, *point));
            }
        }
        Ok(best.map(|(_, p)| p))
    }

    /// The other end of neighbour `n` at `v`, for a mate; `None` for an extension, which
    /// goes back along a neighbour only at an inner corner ([`Self::inner`]).
    fn far(&self, n: EdgeId, v: VertexId) -> Result<Option<Point3>, LocalError> {
        self.mating
            .is_some()
            .then(|| self.other_end(n, v))
            .transpose()
    }

    /// Where edge `n` ends other than at `v`.
    fn other_end(&self, n: EdgeId, v: VertexId) -> Result<Point3, LocalError> {
        let body = self.work.body;
        let edge = body.edge(n).ok_or_else(|| absent(n.into()))?;
        let [a, b] = edge.ends();
        let w = if a == v { b } else { a };
        let far = body.vertex(w).ok_or_else(|| absent(w.into()))?;
        Ok(far.point())
    }

    /// Whether another face of the sheet this face was taken from has edge `n` too.
    fn shared(&self, n: EdgeId) -> bool {
        self.whole
            .and_then(|b| b.edge(n))
            .is_some_and(|e| e.fins().len() > 1)
    }

    /// The faces with a neighbour cut back at an inner corner, or a side square to a picked edge:
    /// what grows there may run into the rest of the sheet.
    fn cut_faces(&self) -> Result<BTreeSet<FaceId>, LocalError> {
        let body = self.work.body;
        let mut out = self.squared.clone();
        for &(n, _) in &self.cut {
            let edge = body.edge(n).ok_or_else(|| absent(n.into()))?;
            out.extend(edge.fins().map(|x| x.face));
        }
        Ok(out)
    }

    /// Whether the angle inside `face` between its two boundary edges at `v` is more than 180
    /// degrees, by more than [`SQUARE`]: with the face to the left of its boundary seen from its
    /// normal, the boundary turns right there. A level corner, and one where the two edges run
    /// back along each other, are none.
    fn inner(&mut self, face: FaceId, pair: [EdgeId; 2], v: VertexId) -> Result<bool, LocalError> {
        let body = self.work.body;
        let (mut into, mut away, mut at) = (None, None, None);
        for e in pair {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
                return Ok(false);
            };
            let fin = edge.fins().find(|x| x.face == face);
            let sense = fin.ok_or_else(|| absent(e.into()))?.sense;
            // the curve's own start or end at `v`, and whether the boundary leaves `v` along it
            let starts = edge.ends()[0] == v;
            let (t, side) = if starts {
                (interval.min(), Approach::Above)
            } else {
                (interval.max(), Approach::Below)
            };
            let along = curve.jet::<1>(t, side).d[0] * sense.sign();
            let Some(along) = along.normalized() else {
                return Ok(false);
            };
            if starts == (sense == Sense::Forward) {
                away = Some(along.as_vec());
            } else {
                into = Some(along.as_vec());
            }
            at = Some((e, t, curve.point(t)));
        }
        let (Some(into), Some(away), Some((e, t, p))) = (into, away, at) else {
            return Ok(false);
        };
        let normal = self.normal_on(face, e, t, p)?;
        Ok(normal.is_some_and(|n| into.cross(away).dot(n) < -SQUARE))
    }

    /// The unit normal of `face`'s surface at `p`, the point of its edge `e` at `t`.
    fn normal_on(
        &mut self,
        face: FaceId,
        e: EdgeId,
        t: f64,
        p: Point3,
    ) -> Result<Option<Vec3>, LocalError> {
        let Some(near) = self.work.uv_on_edge(face, e, t)? else {
            return Ok(None);
        };
        let f = self.work.body.face(face);
        let s = f.ok_or_else(|| absent(face.into()))?.surface().clone();
        let at = self.work.foot_by(&s, p, near)?;
        Ok(at
            .and_then(|at| s.normal(at, [Approach::Above; 2]))
            .map(UnitVec3::as_vec))
    }

    /// The picked edge's new curve on `mating`: the piece of the face's surface's section
    /// with it nearest the edge's middle (module docs, the mate).
    fn mated(&mut self, e: EdgeId, face: FaceId, mating: Surface) -> Result<Moved, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let mid = curve.point(interval.mid());
        let s = self.work.surface_of(face)?.clone();
        let corners = self.corners;
        let pieces = match self.work.section_of(e, &s, &mating, &corners)? {
            NewCurve::Pieces(pieces, _) => pieces,
            NewCurve::Coincident => return Err(ExtendRefusal::OnMating(e).into()),
            // A section of two surfaces gives pieces or one surface, never these (a kept
            // section is the replacement's own edges').
            NewCurve::Seam(_) | NewCurve::Carried(..) | NewCurve::Given(_) | NewCurve::Kept(_) => {
                Vec::new()
            }
        };
        let pieces = by_nearness(pieces, mid, self.work.budget, self.work.stop)?;
        self.one_nearest(e, &pieces)?;
        let first = pieces.into_iter().next();
        let (_, _, curve) = first.ok_or(ExtendRefusal::NoSection(e))?;
        Ok(Moved {
            face,
            curve,
            wall: mating,
            turn: None,
            roll: None,
        })
    }

    /// Refuses picked edge `e` where two of its section's `pieces` are as near ([`two_as_near`]),
    /// unless the first is to be taken.
    fn one_nearest(&mut self, e: EdgeId, pieces: &[Near]) -> Result<(), LocalError> {
        if self.ties == Ties::Refused
            && two_as_near(pieces, self.work.tol, self.work.budget, self.work.stop)?
        {
            return Err(ExtendRefusal::TwoAsNear(e).into());
        }
        Ok(())
    }

    /// Where `k`, followed from `from` in the direction `out`, first crosses `wall` past
    /// `from` (on the curve `on`, when given), within the work box, first by `k`'s parameter.
    /// With `far` (a mate: the neighbour's other end), a crossing back between `from` and
    /// `far` is taken first, the nearest to `from` ([`Self::back`]).
    fn reach(
        &mut self,
        k: &Curve,
        from: Point3,
        out: Vec3,
        wall: &Surface,
        on: Option<&Keep>,
        far: Option<Point3>,
    ) -> Result<Option<Point3>, LocalError> {
        if far.is_some()
            && let Some(p) = self.back(k, from, out, wall, on, far)?
        {
            return Ok(Some(p));
        }
        if far.is_some() && k.domain().period().is_some() {
            return Ok(self.mate_hit(k, from, out, wall, on)?.map(|h| h.point));
        }
        Ok(self.first_hit(k, from, out, wall, on)?.map(|h| h.point))
    }

    /// [`Grow::first_hit`] for a mate that `k` did not cross on its way back: nothing where the
    /// wall, in any of its pieces, is as near behind `from` as ahead of it, within the tolerance,
    /// or nearer. Such a mate trims the face back, and a ring followed on would come to it round
    /// the back of its cylinder. Nothing either where the wall's nearest place ahead is not on
    /// the piece `on`: the strip would run through the wall. With [`Ties::First`] only the piece
    /// `on` is looked at.
    fn mate_hit(
        &mut self,
        k: &Curve,
        from: Point3,
        out: Vec3,
        wall: &Surface,
        on: Option<&Keep>,
    ) -> Result<Option<Hit>, LocalError> {
        let seen = on.filter(|_| self.ties == Ties::First);
        let Some(hit) = self.first_hit(k, from, out, wall, seen)? else {
            return Ok(None);
        };
        if let Some(behind) = self.first_hit(k, from, -out, wall, seen)? {
            let speed = k.jet::<1>(hit.t, Approach::Above).d[0].length();
            if (behind.gone - hit.gone) * speed <= self.work.tol {
                return Ok(None);
            }
        }
        if let Some(c) = on
            && !c.holds(hit.point, self.work.tol, self.work.budget, self.work.stop)?
        {
            return Ok(None);
        }
        Ok(Some(hit))
    }

    /// The crossing [`Grow::reach`] gives an extension.
    fn first_hit(
        &mut self,
        k: &Curve,
        from: Point3,
        out: Vec3,
        wall: &Surface,
        on: Option<&Keep>,
    ) -> Result<Option<Hit>, LocalError> {
        let t = k
            .invert_within(from, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        let vel = k.jet::<1>(t, Approach::Above).d[0];
        let length = match k.domain().period() {
            Some(p) => p,
            None => self.corners[0].distance(self.corners[7]) / vel.length().max(f64::MIN_POSITIVE),
        };
        let ahead = vel.dot(out) >= 0.0;
        let ce = if ahead {
            Extent1d::new(t, t + length)
        } else {
            Extent1d::new(t - length, t)
        };
        // A bounded curve (a NURBS face's iso, [`Grow::mated_net`]) is followed to its end.
        let ce = match (ce, k.domain()) {
            (Some(ce), ParamDomain::Bounded(d)) => {
                Extent1d::new(ce.min().max(d.min()), ce.max().min(d.max()))
            }
            (ce, _) => ce,
        };
        let Some(ce) = ce else {
            return Ok(None);
        };
        let se = self.work.extent(wall, &self.corners)?;
        self.work.calls += 1;
        let hits = intersect_curve(
            k,
            &ce,
            wall,
            &se,
            self.work.res,
            self.work.budget,
            self.work.stop,
        )?;
        let tol = self.work.tol;
        let least = tol / vel.length().max(f64::MIN_POSITIVE);
        let mut best: Option<Hit> = None;
        for h in &hits {
            self.pay(1)?;
            let CurveSurfaceHit::Point { t: th, point, .. } = h else {
                continue;
            };
            let gone = if ahead { th - t } else { t - th };
            if gone <= least || point.distance(from) <= tol {
                continue;
            }
            if let Some(c) = on
                && !c.holds(*point, tol, self.work.budget, self.work.stop)?
            {
                continue;
            }
            if best.as_ref().is_none_or(|b| gone < b.gone) {
                best = Some(Hit {
                    gone,
                    t: *th,
                    point: *point,
                });
            }
        }
        Ok(best)
    }

    /// The edge's curve (its new one when given, turned to run as the old one did, as
    /// `runs` says) over its new ends; a closed edge takes a full turn.
    fn span(
        &mut self,
        e: EdgeId,
        new: Option<&Curve>,
        runs: Runs,
        p0: Point3,
        p1: Point3,
        closed: bool,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let edge = self.work.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: old,
            interval,
        } = &edge.geometry().shape
        else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let tol = self.work.tol;
        if let (None, Some(per), false) = (new, old.domain().period(), closed) {
            // The old curve grown at its ends. A mate may trim the curve back: ends inside the
            // old interval stay there.
            if self.mating.is_some() {
                if !holds_step(old, interval, tol) {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let feet = [self.foot_of(old, p0)?, self.foot_of(old, p1)?];
                if let Some(ivl) = trimmed(old, interval, feet, per, tol)? {
                    return Ok((old.clone(), ivl));
                }
            }
            let cut = edge.ends().map(|v| self.cut.contains(&(e, v)));
            let ivl = self.grown_round(e, old, interval, per, ([p0, p1], cut))?;
            return Ok((old.clone(), ivl));
        }
        let mut curve = new.unwrap_or(old).clone();
        let dir_at = |t: f64| old.jet::<1>(t, Approach::Above).d[0];
        let old_dir = match (runs, old.domain().period()) {
            (Runs::Turned(t), _) => t.rot.apply_vec(dir_at(interval.min())),
            // read where the new start is, not where the old one was
            (Runs::Round, Some(per)) if new.is_some() && !closed => {
                let ends = ([p0, p1], [false; 2]);
                dir_at(self.grown_round(e, old, interval, per, ends)?.min())
            }
            _ => dir_at(interval.min()),
        };
        let mut t0 = curve
            .invert_within(p0, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        // An edge cut back on its own curve runs as it did, however far it has turned by its new
        // start.
        let kept = new.is_none() && edge.ends().iter().any(|&v| self.cut.contains(&(e, v)));
        if !kept && curve.jet::<1>(t0, Approach::Above).d[0].dot(old_dir) < 0.0 {
            curve = curve.reversed();
            t0 = curve
                .invert_within(p0, None, self.work.budget, self.work.stop)?
                .foot()
                .at;
        }
        let mut t1 = match curve.domain().period() {
            Some(per) if closed => t0 + per,
            Some(per) => {
                let t1 = curve
                    .invert_within(p1, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                past(t1, t0, per)
            }
            None => {
                curve
                    .invert_within(p1, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at
            }
        };
        if !closed && p0.distance(p1) <= tol {
            return Err(ExtendRefusal::Flips(e).into());
        }
        // A traced section that closes on itself may start anywhere, between the new ends too: the
        // edge then runs on over that point, on the curve started again on its far side, as a
        // replaced face's does. Only the shorter way is taken for it: an edge that has turned round
        // is as good as the whole curve long that way.
        if t1 < t0
            && !closed
            && new.is_some()
            && let Some(d) = closure(&curve, tol)
            && 2.0 * (t0 - t1) > d.length()
        {
            if let Curve::Nurbs(net) = &curve {
                self.pay(net.points().len() as u64)?;
            }
            if let Some(again) = restarted(&curve, 0.5 * (t0 + t1), tol) {
                curve = again;
                t1 += d.length();
            }
        }
        match Extent1d::new(t0, t1) {
            Some(ivl) if t1 > t0 => Ok((curve, ivl)),
            _ => Err(ExtendRefusal::Flips(e).into()),
        }
    }

    /// The parameter of `curve` nearest `p`.
    fn foot_of(&mut self, curve: &Curve, p: Point3) -> Result<f64, LocalError> {
        Ok(curve
            .invert_within(p, None, self.work.budget, self.work.stop)?
            .foot()
            .at)
    }

    /// The range of edge `e`'s old periodic curve (period `per`) from beside `p0` to beside `p1`,
    /// each outward of its old range `was` or at its end to within the tolerance along the curve,
    /// or inside it where the end is `cut` ([`cut_range`]); a full turn, one short of it by no
    /// more than that, or more is refused, and an edge whose range lies so many turns from zero
    /// that its parameter cannot hold a step of the tolerance there is not taken
    /// ([`ExtendUnsupported::Curve`]).
    fn grown_round(
        &mut self,
        e: EdgeId,
        old: &Curve,
        was: &Extent1d,
        per: f64,
        ([p0, p1], cut): ([Point3; 2], [bool; 2]),
    ) -> Result<Extent1d, LocalError> {
        let tol = self.work.tol;
        if !holds_step(old, was, tol) {
            return Err(ExtendUnsupported::Curve(e).into());
        }
        let feet = [self.foot_of(old, p0)?, self.foot_of(old, p1)?];
        let [t0, t1] = cut_range(old, was, feet, cut, per, tol)?;
        let Some(ivl) = Extent1d::new(t0, t1).filter(|_| t1 > t0) else {
            return Err(ExtendRefusal::Flips(e).into());
        };
        if whole_turn(old, t0, t1, per, tol)? {
            return Err(ExtendRefusal::Wraps(e).into());
        }
        Ok(ivl)
    }
}

/// The pin's `near` (ops `extend.rs`): an edge within ten tolerances of a box side runs along
/// it.
const NEAR: f64 = 10.0;

/// The pin's `trim_extend::corner::STRETCH`: a face that falls short of a corner moves its edge
/// on at most four times the distance to meet it.
const STRETCH: f64 = 4.0;

/// Secant steps that find the distance a face moves to meet a corner (the pin's
/// `trim_extend::corner::STEPS`).
const CORNER_STEPS: u32 = 24;

/// A corner of a sheet grown face by face (the pin's `trim_extend::corner::Corner`): the seam
/// two grown faces share, its vertex at both faces' picked edges and where that was, and the
/// two faces.
struct Corner {
    seam: EdgeId,
    v: VertexId,
    old: Point3,
    faces: [FaceId; 2],
}

/// Where a face's grown trim `plan` carries the seam at vertex `v` (the pin's
/// `trim_extend::corner::corner_on`): the vertex's new place where the seam is lengthened,
/// else the end of the piece carried on from it (an added edge's first leg, or the added line
/// along the seam's end tangent). [`ExtendUnsupported::Vertex`] for neither: the face does not
/// keep the seam or carry it on.
fn corner_on(plan: &Plan, v: VertexId) -> Result<Point3, LocalError> {
    if let Some(p) = plan.vertices.get(&v) {
        return Ok(*p);
    }
    plan.added
        .iter()
        .find(|a| a.at == v)
        .map(|a| a.legs.first().map_or(a.to, |l| l.end))
        .ok_or_else(|| ExtendUnsupported::Vertex(v).into())
}

/// Whether a sheet of several faces grows face by face, as the pin's SolidCraft `continued`
/// grows every sheet of several faces (each face alone by its kind's route): where a picked
/// edge's face grows its trim within its surface ([`curved::trims_within`]: a curved face's
/// edge with no closed-form curve at a distance, or a NURBS face trimmed within it), is a free-form
/// face among faces no other route grows it with ([`free_form_among`]), or a
/// NURBS face is trimmed within its surface whatever is picked ([`curved::off_box`]), which
/// no route by surface extension grows. Chosen up front from the geometry.
fn face_wise(sheet: &Brep, picked: &BTreeSet<EdgeId>, band: f64) -> bool {
    let mut faces = sheet.faces();
    if faces.next().is_none() || faces.next().is_none() {
        return false;
    }
    sheet.faces().any(|f| curved::off_box(f, band))
        || picked.iter().any(|&e| {
            sheet
                .edge(e)
                .and_then(|x| x.fins().next())
                .and_then(|fin| sheet.face(fin.face))
                .is_some_and(|f| curved::trims_within(f, e, band) || free_form_among(sheet, f, e))
        })
}

/// Whether `f`, a NURBS or procedural face of a sheet of several, grown past its edge `e`, stands
/// among faces no other route grows it with: faces other than planes ([`Grow::nurbs`] takes one
/// NURBS face and planes) that are not all NURBS ([`Grow::pieces`]), or a plane whose edge going
/// on from the grown face's side is shared too (that plane cannot grow as a leg, and the side runs
/// on free, [`free_side`]).
fn free_form_among(sheet: &Brep, f: scx_brep::Face<'_>, e: EdgeId) -> bool {
    if !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) || several_nurbs(sheet) {
        return false;
    }
    !nurbs_and_planes(sheet)
        || next_to(sheet, f.id(), e).is_ok_and(|sides| {
            sides.into_iter().any(|(side, at)| {
                let across = sheet.edge(side).into_iter().flat_map(|x| {
                    x.fins()
                        .map(|fin| fin.face)
                        .filter(|&g| g != f.id())
                        .collect::<Vec<_>>()
                });
                across
                    .filter_map(|g| goes_on(sheet, g, side, at).ok().flatten())
                    .any(|cont| sheet.edge(cont).is_some_and(|x| x.fins().len() > 1))
            })
        })
}

/// Whether the sheet is one face on a NURBS surface and plane faces beside it: grown by the
/// surface's extension ([`Grow::nurbs`]).
fn nurbs_and_planes(sheet: &Brep) -> bool {
    let mut nurbs = 0;
    for f in sheet.faces() {
        match f.surface() {
            Surface::Nurbs(_) => nurbs += 1,
            Surface::Plane(_) => {}
            _ => return false,
        }
    }
    nurbs == 1
}

/// Whether the sheet is one face on a blend, an offset, a revolution or an extrusion: grown
/// by that surface's extension as the pin's ops `one_face` grows any surface that does not
/// reach past its trims (`surface_grown` over `Surface::extended_by_distance`: a blend by its
/// definition, an offset by its base, a revolution or an extrusion by its exact B-spline
/// form), PF1883.
fn one_procedural(sheet: &Brep) -> bool {
    sheet.faces().len() == 1 && sheet.faces().all(|f| grown_by_net(f.surface()))
}

/// Whether `surface` is procedural and of a kind [`one_procedural`] takes.
fn grown_by_net(surface: &Surface) -> bool {
    match surface {
        Surface::Procedural(p) => matches!(
            p.definition(),
            Definition::Blend(_)
                | Definition::Offset(_)
                | Definition::Revolution(_)
                | Definition::Extrusion(_)
        ),
        _ => false,
    }
}

/// The NURBS surface that stands for `s` over its face box `dom` where the extension reads
/// sides, partials and iso curves: a NURBS surface itself; a blend's net (its points
/// exactly); an offset's net (within its certified bound, over its box); a revolution's or an
/// extrusion's exact form over `dom`, and an analytic surface's (a face run off flat, whose
/// ends in uv are its form's). `None` for any other kind.
fn net_view(s: &Surface, dom: Extent2d) -> Option<Cow<'_, NurbsSurface<3>>> {
    match s {
        Surface::Nurbs(n) => Some(Cow::Borrowed(&**n)),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(_) => p.exact_net().map(Cow::Borrowed),
            Definition::Offset(_) => p.net_over(&dom).map(|(n, _)| Cow::Borrowed(&**n)),
            Definition::Revolution(_) | Definition::Extrusion(_) => {
                p.to_nurbs(&dom).ok().map(Cow::Owned)
            }
            _ => None,
        },
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => {
            s.to_nurbs(&dom).ok().map(Cow::Owned)
        }
        _ => None,
    }
}

/// Whether pcurve `c` of a face on `s` stays in the box of its two ends, so that ends on one side
/// of a box put all of it there: a line, a segment written as a spline (as solidcore's records
/// hold a line: PF11328), and on an analytic surface a circle's pcurve, which goes one way in each
/// parameter ([`Curve2::AngleLine`]).
fn straight_between(s: &Surface, c: &Curve2) -> bool {
    match c {
        Curve2::Line(_) => true,
        Curve2::Nurbs(n) => n.segment().is_some(),
        Curve2::AngleLine(_) => matches!(
            s,
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
        ),
        _ => false,
    }
}

/// The box face `f`'s straight pcurves span (a pole's point use adds nothing: its side's
/// corners are its neighbours' ends); `None` where a use is not a straight pcurve or a point.
fn pcurve_box(f: scx_brep::Face<'_>) -> Option<Extent2d> {
    let mut pts: Vec<Point2> = Vec::new();
    for u in f.uses() {
        match u.geom() {
            UseGeom::Point(_) => {}
            UseGeom::Pcurve { curve: c, interval } if straight_between(f.surface(), c) => {
                pts.push(c.point(interval.min()));
                pts.push(c.point(interval.max()));
            }
            UseGeom::Pcurve { .. } => return None,
        }
    }
    let (first, rest) = pts.split_first()?;
    let (mut lo, mut hi) = (*first, *first);
    for p in rest {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y)
}

/// Whether the sheet is several faces, each on a NURBS surface: grown as the pieces of one
/// surface ([`Grow::pieces`]), or face by face where they are not ([`Grow::face_by_face`]).
fn several_nurbs(sheet: &Brep) -> bool {
    sheet.faces().count() > 1
        && sheet
            .faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// The NURBS face to grow and its edge on the side, for the one edge `e` picked (the pin's
/// `side_extend::curved_of`): `e`'s own face where that is the NURBS one (or a one-face
/// procedural sheet's, [`one_procedural`]); for a plane's edge,
/// the NURBS face across the seam that meets `e` at a vertex, and its edge there other than
/// the seam.
fn curved_of(body: &Brep, e: EdgeId) -> Result<(FaceId, EdgeId), LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let f = edge
        .fins()
        .next()
        .ok_or(ExtendRefusal::NotBoundary(e))?
        .face;
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    // A one-face sheet is its own, of any kind (an analytic face run off flat by its form's rows).
    if matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
        || body.faces().count() == 1
    {
        return Ok((f, e));
    }
    let ends = edge.ends();
    let mut found = None;
    for u in face.uses() {
        let seam = u.edge();
        if seam.id() == e || seam.fins().len() != 2 {
            continue;
        }
        let Some(&at) = seam.ends().iter().find(|v| ends.contains(v)) else {
            continue;
        };
        for g in seam.fins().map(|x| x.face).filter(|&g| g != f) {
            let gf = body.face(g).ok_or_else(|| absent(g.into()))?;
            if !matches!(gf.surface(), Surface::Nurbs(_)) {
                continue;
            }
            if found.is_some() {
                return Err(ExtendUnsupported::NotSide(e).into());
            }
            found = Some((g, seam.id(), at));
        }
    }
    let (g, seam, at) = found.ok_or(ExtendUnsupported::NotSide(e))?;
    let gf = body.face(g).ok_or_else(|| absent(g.into()))?;
    let mut side = None;
    for u in gf.uses() {
        let c = u.edge();
        if c.id() != seam && c.ends().contains(&at) {
            if side.is_some() {
                return Err(ExtendUnsupported::Vertex(at).into());
            }
            side = Some(c.id());
        }
    }
    Ok((g, side.ok_or(ExtendUnsupported::NotSide(e))?))
}

/// The one edge picked of a NURBS route (the pin's ops take one edge), refused as not a side
/// for more.
fn one_pick(picked: &BTreeSet<EdgeId>) -> Result<EdgeId, LocalError> {
    let mut it = picked.iter().copied();
    match (it.next(), it.next()) {
        (Some(e), None) => Ok(e),
        (Some(first), Some(_)) => Err(ExtendUnsupported::NotSide(first).into()),
        (None, _) => Err(ExtendRefusal::NoEdges.into()),
    }
}

/// Each use of a face with the side of its box it runs along.
type SideUses = Vec<(EdgeId, Boundary)>;

/// A sheet's faces as the pieces of one NURBS surface ([`one_surface`], the pin's kernel
/// `sheet::Pieces`); a one-face NURBS sheet is the one piece of its own surface.
struct Pieces {
    /// The surface the faces are the pieces of.
    surface: Surface,
    /// Its whole box: the faces' boxes together.
    whole: Extent2d,
    /// Each face and its box, by u interval, then by v interval within it.
    faces: Vec<(FaceId, Extent2d)>,
    /// The u parameters between the pieces, increasing.
    u_cuts: Vec<f64>,
    /// The v parameters between the pieces, increasing.
    v_cuts: Vec<f64>,
}

impl Pieces {
    /// Whether side `side` of a face's box `bx` is on the same side of the whole box.
    fn on_side(&self, bx: Extent2d, side: Boundary) -> bool {
        side_at(bx, side) == side_at(self.whole, side)
    }

    /// The pieces of `surface` cut where the faces were (the pin's kernel `sheet::sheet_of`,
    /// its split): at the u cuts, then each column at the v cuts, in the order of
    /// [`Pieces::faces`].
    fn cut(&self, surface: &NurbsSurface<3>) -> Result<Vec<NurbsSurface<3>>, LocalError> {
        let split = |s: &NurbsSurface<3>, axis: ParamAxis, cuts: &[f64]| {
            let mut out = Vec::with_capacity(cuts.len() + 1);
            let mut rest = s.clone();
            for &t in cuts {
                let (low, high) = rest.split(axis, t).map_err(SurfaceError::Nurbs)?;
                out.push(low);
                rest = high;
            }
            out.push(rest);
            Ok::<_, LocalError>(out)
        };
        let mut out = Vec::with_capacity(self.faces.len());
        for column in split(surface, ParamAxis::U, &self.u_cuts)? {
            out.extend(split(&column, ParamAxis::V, &self.v_cuts)?);
        }
        Ok(out)
    }
}

/// The fixed parameter of side `side` of box `bx`.
fn side_at(bx: Extent2d, side: Boundary) -> f64 {
    match side {
        Boundary::UMin => bx.x_min(),
        Boundary::UMax => bx.x_max(),
        Boundary::VMin => bx.y_min(),
        Boundary::VMax => bx.y_max(),
    }
}

/// Each use of `face` (on `n`, its box `dom`) and the side of the box it runs along
/// ([`box_side`]), a pole's point use left out; `None` where a use is not a straight pcurve
/// on a side.
fn use_sides(
    face: scx_brep::Face<'_>,
    n: &NurbsSurface<3>,
    dom: Extent2d,
    band: f64,
) -> Option<Vec<(EdgeId, Boundary)>> {
    let mut out = Vec::new();
    for u in face.uses() {
        match u.geom() {
            UseGeom::Point(_) => {}
            UseGeom::Pcurve { curve: c, interval } if straight_between(face.surface(), c) => {
                let ends = [c.point(interval.min()), c.point(interval.max())];
                let (side, _) = box_side(n, dom, ends, band)?;
                out.push((u.record().edge, side));
            }
            UseGeom::Pcurve { .. } => return None,
        }
    }
    Some(out)
}

/// The parameters of side `side` of the box of face `f` where the use of `e`, an edge along it,
/// starts and ends, as `e` runs: a pcurve runs with its edge.
fn span_on(body: &Brep, f: FaceId, e: EdgeId, side: Boundary) -> Option<[f64; 2]> {
    let mut uses = body.face(f)?.uses();
    let u = uses.find(|u| u.record().edge == e)?;
    let UseGeom::Pcurve { curve, interval } = u.geom() else {
        return None;
    };
    Some([interval.min(), interval.max()].map(|t| {
        let p = curve.point(t);
        match side {
            Boundary::UMin | Boundary::UMax => p.y,
            Boundary::VMin | Boundary::VMax => p.x,
        }
    }))
}

/// The closed edge `h` on its moved side `iso`, over the side's parameters `from` to `to`, the way
/// `h` runs. Its two ends are one point, and at a corner there its direction does not tell the way,
/// so the parameters do.
fn ring_over(h: EdgeId, iso: Curve, [from, to]: [f64; 2]) -> Result<(Curve, Extent1d), LocalError> {
    let (curve, over) = if from < to {
        (iso, Extent1d::new(from, to))
    } else {
        (iso.reversed(), Extent1d::new(-from, -to))
    };
    let over = over.filter(|o| o.max() > o.min());
    Ok((curve, over.ok_or(ExtendRefusal::Flips(h))?))
}

/// Whether the sides `on` cover every side of `n`'s box `dom` but those collapsed to a point
/// within `band` (a pole): the face is its surface's whole box.
fn whole_box(n: &Surface, dom: Extent2d, on: &[(EdgeId, Boundary)], band: f64) -> bool {
    Boundary::ALL.into_iter().all(|side| {
        on.iter().any(|&(_, s)| s == side)
            || n.point(box_corner(dom, side, 0))
                .distance(n.point(box_corner(dom, side, 1)))
                <= band
    })
}

/// The sheet's faces as the pieces of one NURBS surface, as a split leaves them, or `None`
/// where they are not (the pin's kernel `sheet::one_surface`): each face on a NURBS surface,
/// one loop, its surface's whole box ([`whole_box`]), the boxes tiling one grid of
/// parameters exactly, and each piece continuing its neighbour exactly
/// ([`NurbsSurface::continues`]). The pieces are joined back in v within each u interval,
/// then in u ([`NurbsSurface::joined`] at tolerance 0, which then moves nothing).
fn one_surface(body: &Brep, band: f64) -> Result<Option<Pieces>, LocalError> {
    let mut cells: Vec<(FaceId, Extent2d, &NurbsSurface<3>)> = Vec::new();
    for f in body.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            return Ok(None);
        };
        let dom = n.domain();
        if f.loops().count() != 1 {
            return Ok(None);
        }
        let Some(on) = use_sides(f, n, dom, band) else {
            return Ok(None);
        };
        if !whole_box(f.surface(), dom, &on, band) {
            return Ok(None);
        }
        cells.push((f.id(), dom, n));
    }
    // The grid: every face's box one cell of it, each cell one face's.
    let breaks = |of: &dyn Fn(Extent2d) -> [f64; 2]| -> Vec<f64> {
        let mut x: Vec<f64> = cells.iter().flat_map(|c| of(c.1)).collect();
        x.sort_by(f64::total_cmp);
        x.dedup();
        x
    };
    let us = breaks(&|b| [b.x_min(), b.x_max()]);
    let vs = breaks(&|b| [b.y_min(), b.y_max()]);
    let (columns, rows) = (us.len().saturating_sub(1), vs.len().saturating_sub(1));
    if cells.is_empty() || columns.checked_mul(rows) != Some(cells.len()) {
        return Ok(None);
    }
    let interval = |x: &[f64], a: f64, b: f64| {
        x.windows(2)
            .position(|w| matches!(w, [p, q] if *p == a && *q == b))
    };
    let mut grid: Vec<Option<(FaceId, Extent2d, &NurbsSurface<3>)>> = vec![None; cells.len()];
    for cell in cells {
        let b = cell.1;
        let (Some(i), Some(j)) = (
            interval(&us, b.x_min(), b.x_max()),
            interval(&vs, b.y_min(), b.y_max()),
        ) else {
            return Ok(None);
        };
        let Some(slot) = grid.get_mut(i * rows + j) else {
            return Ok(None);
        };
        if slot.is_some() {
            return Ok(None);
        }
        *slot = Some(cell);
    }
    let grid: Vec<(FaceId, Extent2d, &NurbsSurface<3>)> = grid.into_iter().flatten().collect();
    let joined = |pieces: &[&NurbsSurface<3>],
                  axis: ParamAxis|
     -> Result<Option<NurbsSurface<3>>, LocalError> {
        let Some((&first, rest)) = pieces.split_first() else {
            return Ok(None);
        };
        let mut out = first.clone();
        for &next in rest {
            if !out.continues(next, axis) {
                return Ok(None);
            }
            out = out
                .joined(next, axis, 0.0)
                .map_err(SurfaceError::Nurbs)?
                .surface;
        }
        Ok(Some(out))
    };
    let mut joined_columns = Vec::with_capacity(columns);
    for column in grid.chunks(rows.max(1)) {
        let pieces: Vec<&NurbsSurface<3>> = column.iter().map(|c| c.2).collect();
        let Some(c) = joined(&pieces, ParamAxis::V)? else {
            return Ok(None);
        };
        joined_columns.push(c);
    }
    let Some(whole) = joined(&joined_columns.iter().collect::<Vec<_>>(), ParamAxis::U)? else {
        return Ok(None);
    };
    let inner = |x: &[f64]| {
        x.get(1..x.len().saturating_sub(1))
            .unwrap_or_default()
            .to_vec()
    };
    Ok(Some(Pieces {
        whole: whole.domain(),
        surface: Surface::Nurbs(Arc::new(whole)),
        faces: grid.iter().map(|c| (c.0, c.1)).collect(),
        u_cuts: inner(&us),
        v_cuts: inner(&vs),
    }))
}

impl Grow<'_, '_> {
    /// The one-face NURBS sheet grown past the side of its surface's box that the one picked
    /// edge runs along all of (the pin's ops `surface_grown`, `grown_side` and `collapsed`
    /// over `Surface::extended_by_distance`): the face as the one piece of its own surface
    /// ([`Grow::grown_pieces`]), then the plane legs beside it ([`Grow::legs`]).
    fn nurbs(&mut self, picked: &BTreeSet<EdgeId>, how: Continuation) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let (face, e) = curved_of(body, one_pick(picked)?)?;
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        // A NURBS face's box is its net's; another kind's (`one_procedural`) the box its
        // straight pcurves span, which [`Grow::grown_pieces`] checks is its whole box.
        let dom = match f.surface() {
            Surface::Nurbs(n) => n.domain(),
            Surface::Procedural(_) => pcurve_box(f).ok_or(ExtendUnsupported::Surface(face))?,
            // An analytic face run off flat ([`Grow::flat`]), by its B-spline form.
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
                if how == Continuation::Ruled =>
            {
                pcurve_box(f).ok_or(ExtendUnsupported::FlatRunOff(e))?
            }
            _ => return Err(ExtendUnsupported::Surface(face).into()),
        };
        if f.loops().count() != 1 {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        let pieces = Pieces {
            surface: f.surface().clone(),
            whole: dom,
            faces: vec![(face, dom)],
            u_cuts: Vec::new(),
            v_cuts: Vec::new(),
        };
        let mut plan = self.grown_pieces(&pieces, face, e, how)?;
        let edges: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
        self.legs(face, &edges, &mut plan)?;
        Ok(plan)
    }

    /// A sheet of several NURBS faces that are the pieces of one surface (the pin's ops
    /// `pieces_extended` over the kernel's `one_surface`): that surface grown once past the
    /// side of the whole box the picked edges lie on, one or several ([`Grow::grown_pieces`]).
    fn pieces(
        &mut self,
        pieces: &Pieces,
        picked: &BTreeSet<EdgeId>,
        how: Continuation,
    ) -> Result<Plan, LocalError> {
        let body = self.work.body;
        // each piece's box, for several picks
        let mut boxes: BTreeMap<FaceId, Extent2d> = BTreeMap::new();
        if picked.len() > 1 {
            self.pay(pieces.faces.len() as u64)?;
            boxes.extend(pieces.faces.iter().copied());
        }
        let mut first: Option<(FaceId, EdgeId, Boundary)> = None;
        for &e in picked {
            let face = body
                .edge(e)
                .ok_or_else(|| absent(e.into()))?
                .fins()
                .next()
                .ok_or(ExtendRefusal::NotBoundary(e))?
                .face;
            if picked.len() == 1 {
                return self.grown_pieces(pieces, face, e, how);
            }
            // Several picks are one where they lie on one side of the whole: all of it moves.
            let side = self.side_of(face, e)?;
            let on_whole = side
                .zip(boxes.get(&face))
                .filter(|&(s, &b)| pieces.on_side(b, s));
            match (on_whole, first) {
                (Some((side, _)), None) => first = Some((face, e, side)),
                (Some((side, _)), Some((.., other))) if side == other => {}
                _ => return Err(ExtendUnsupported::NotSide(e).into()),
            }
        }
        let (face, e, _) = first.ok_or(ExtendRefusal::NoEdges)?;
        self.grown_pieces(pieces, face, e, how)
    }

    /// The one-face sheet with its picked edges moved the distance all along ([`curved`]), where
    /// one step of its surface past one of them does not do that ([`curved::steps_unevenly`]). A
    /// refusal of the offset is the answer (D102); the pin's ops `all_along` (solidcore#33017)
    /// grows the surface by one step instead, the distance met at the middle.
    fn all_along(
        &mut self,
        picked: &BTreeSet<EdgeId>,
        proofs: Proofs,
        how: Continuation,
        cx: &mut Cx<'_>,
    ) -> Result<(Brep, scx_brep::Changes, BTreeSet<FaceId>), LocalError> {
        let sheet = self.work.body;
        let plan = self.curved_trim(picked, proofs, how)?;
        let (made, changes, _) = build(sheet, &plan, None, self.work.budget, cx)?;
        let cut = self.cut_faces()?;
        check_loops(&made, &plan.faces, &cut, self.work.budget, self.work.stop)?;
        curved::laps(sheet, &made, &plan.faces)?;
        Ok((made, changes, plan.faces))
    }

    /// The sheet grown by the route its kind takes, as one face alone is (the pin's ops
    /// `one_face` at `Measure::AtMiddle` and SolidCraft's kernel `one_face`): a face trimmed
    /// within its curved surface by its trim ([`Grow::curved_trim`]); a NURBS or procedural face
    /// by its surface's extension, with the plane legs beside it ([`Grow::nurbs`]); analytic
    /// faces by their walls ([`Grow::plan`]).
    fn by_kind(
        &mut self,
        picked: &BTreeSet<EdgeId>,
        proofs: Proofs,
        how: Continuation,
    ) -> Result<Plan, LocalError> {
        let sheet = self.work.body;
        let band = NEAR * self.work.tol;
        let trim = curved::takes_curved_trim(sheet, picked, band);
        let (how, rows) = if how == Continuation::Ruled {
            self.flat(picked, trim, band)?
        } else {
            (how, false)
        };
        if trim {
            self.curved_trim(picked, proofs, how)
        } else if rows || nurbs_and_planes(sheet) || one_procedural(sheet) {
            self.nurbs(picked, how)
        } else {
            self.plan(picked.clone(), proofs)
        }
    }

    /// Whether every face `picked` grows ([`steps`]) is, past its edge, its own flat run-off
    /// ([`curved::straight_across`]), and none is a NURBS or procedural face, whose rows run on
    /// flat by themselves ([`Grow::flat`]).
    fn straight_on(&mut self, picked: &BTreeSet<EdgeId>) -> Result<bool, LocalError> {
        let sheet = self.work.body;
        for (f, e) in steps(
            sheet,
            picked,
            &mut self.seams,
            self.work.budget,
            self.work.stop,
        )? {
            let f = sheet.face(f).ok_or_else(|| absent(f.into()))?;
            if matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
                || !curved::straight_across(f, e, self.d, self.work.tol)
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// How a flat run-off ([`Continuation::Ruled`]) of `picked` is grown, decided from the
    /// geometry (`trim`: the face grows its trim, [`curved::takes_curved_trim`]): as the surface
    /// itself (Natural) where every picked edge's surface is straight across it
    /// ([`curved::straight_across`]) and is not a NURBS face growing by its rows, else by the
    /// face's rows, `true` for an analytic face, which takes [`Grow::nurbs`] by its B-spline
    /// form. [`ExtendUnsupported::FlatRunOff`] where neither is so.
    fn flat(
        &self,
        picked: &BTreeSet<EdgeId>,
        trim: bool,
        band: f64,
    ) -> Result<(Continuation, bool), LocalError> {
        let sheet = self.work.body;
        let mut itself = true;
        for &e in picked {
            let f = sheet
                .edge(e)
                .and_then(|x| x.fins().next())
                .and_then(|fin| sheet.face(fin.face))
                .ok_or(ExtendRefusal::NotBoundary(e))?;
            if !trim && matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
                return Ok((Continuation::Ruled, false));
            }
            if curved::straight_across(f, e, self.d, self.work.tol) {
                continue;
            }
            itself = false;
            let closed = sheet.edge(e).is_some_and(|x| x.ends()[0] == x.ends()[1]);
            let alone = picked.len() == 1 && sheet.faces().count() == 1;
            if trim || closed || !alone || curved::uneven(f, e, band, self.d, Continuation::Ruled)?
            {
                return Err(ExtendUnsupported::FlatRunOff(e).into());
            }
        }
        Ok(if itself {
            (Continuation::Natural, false)
        } else {
            (Continuation::Ruled, true)
        })
    }

    /// A sheet grown face by face (SolidCraft's kernel `surface_extend::continued` over
    /// `grown`, #3830): `grow`, the faces to grow and the edge each grows past ([`grown`]: the
    /// picked edges, and across each seam a grown edge lengthens along onto a face meeting it
    /// tangent, that face's edge continuing the grown one); each face taken alone (`alone`,
    /// its ids kept) and grown past its edge as a one-face sheet of it is, by its own kind's
    /// route ([`Grow::by_kind`]: a plane by its walls, a curved face trimmed within its
    /// surface by its trim, a NURBS face that is its surface's whole box by its surface's
    /// extension); and the faces kept sharing their seams: a corner two faces move lands on
    /// one point, and a seam two faces run on lies on both grown surfaces (its pcurve on the
    /// second written exactly, as the draft will write it), else [`ExtendRefusal::Parts`]
    /// (SolidCraft sews the grown faces back and refuses a sheet whose counts change). Where
    /// two grown faces meet at a corner, each moves as far as the pin's corner solve says
    /// ([`Grow::corner_distances`]). A face asked to grow past two edges is
    /// [`ExtendUnsupported::NotSide`], as a one-face sheet with two picks is (SolidCraft
    /// extends such a face once per edge). Every face, edge and vertex is the one it was. All
    /// along, each face moves the distance itself and a corner may be a step ([`Grow::step`]).
    /// A side of `free` runs on past its corner as the grown face's alone ([`Grow::leave_corner`]).
    fn face_by_face(
        &mut self,
        grow: &BTreeMap<FaceId, BTreeSet<EdgeId>>,
        free: &[FreeSide],
        alone: &BTreeMap<FaceId, Brep>,
        proofs: Proofs,
        how: Continuation,
    ) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let mut picks: BTreeMap<FaceId, EdgeId> = BTreeMap::new();
        for (&face, edges) in grow {
            picks.insert(face, one_pick(edges)?);
        }
        let mut made = match self.measure {
            Measure::AtMiddle => self.corner_distances(&picks, alone, proofs, how)?,
            Measure::AllAlong => {
                let mut each = BTreeMap::new();
                for (&f, &e) in &picks {
                    each.insert(f, self.alone_grown(alone, (f, e), self.d, proofs, how)?);
                }
                for c in self.corners_between(&picks)? {
                    self.step(&c, &picks, &mut each)?;
                }
                each
            }
        };
        let mut plan = Plan {
            vertices: BTreeMap::new(),
            added: Vec::new(),
            edges: BTreeMap::new(),
            faces: BTreeSet::new(),
            surfaces: BTreeMap::new(),
            fitted: BTreeSet::new(),
        };
        // Which face's plan gave each seam's run-on, to check it on the other face.
        let mut seams: BTreeMap<EdgeId, FaceId> = BTreeMap::new();
        for (&face, &e) in &picks {
            let (mut one, owed) = match made.remove(&face) {
                Some(grown) => grown,
                None => self.alone_grown(alone, (face, e), self.d, proofs, how)?,
            };
            for side in free.iter().filter(|x| x.face == face) {
                self.leave_corner(side, e, &mut one)?;
            }
            self.owed.extend(owed);
            for (v, p) in one.vertices {
                match plan.vertices.get(&v) {
                    Some(q) if q.distance(p) > self.work.tol => {
                        let seam = body
                            .vertex(v)
                            .ok_or_else(|| absent(v.into()))?
                            .edges()
                            .find(|x| x.fins().len() == 2)
                            .map_or(e, scx_brep::Edge::id);
                        return Err(ExtendRefusal::Parts(seam).into());
                    }
                    Some(_) => {}
                    None => {
                        plan.vertices.insert(v, p);
                    }
                }
            }
            for (h, span) in one.edges {
                if let Some(&first) = seams.get(&h) {
                    // The seam's run-on from the first face, written on this face's grown
                    // surface (its own where it keeps it): it must lie on it, as the draft's
                    // writer will ask.
                    let (curve, interval) = plan.edges.get(&h).ok_or_else(|| absent(h.into()))?;
                    let on = match one.surfaces.get(&face) {
                        Some(s) => s.clone(),
                        None => self.work.surface_of(face)?.clone(),
                    };
                    if scx_surface::pcurve_of(curve, &on, *interval, self.work.res).is_err() {
                        return Err(ExtendRefusal::Parts(h).into());
                    }
                    debug_assert_ne!(first, face);
                    continue;
                }
                seams.insert(h, face);
                plan.edges.insert(h, span);
            }
            plan.added.extend(one.added);
            plan.faces.extend(one.faces);
            plan.surfaces.extend(one.surfaces);
            plan.fitted.extend(one.fitted);
        }
        // Every edge at a moved corner is run on by a grown face (SolidCraft's sew keeps the
        // counts): one left as it was would end off its curve.
        for &v in plan.vertices.keys() {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            if vx.edges().any(|x| !plan.edges.contains_key(&x.id())) {
                return Err(ExtendUnsupported::Vertex(v).into());
            }
        }
        Ok(plan)
    }

    /// The side `free` of a face grown alone past its edge `e` (`one`, its plan), left at the
    /// corner the faces round it share: the side up to it is the edge it was, and what the grown
    /// face runs on past it is one new edge of that face alone (the pin's `continued`, which sews
    /// the lengthened side back split where the corner lies on it). A plan that adds its own piece
    /// from the corner keeps it. [`ExtendRefusal::Parts`] where the side is not carried on from the
    /// corner, or the grown surface no longer holds the side.
    fn leave_corner(
        &mut self,
        free: &FreeSide,
        e: EdgeId,
        one: &mut Plan,
    ) -> Result<(), LocalError> {
        let &FreeSide { face, side, at } = free;
        self.free.insert(face);
        if one.added.iter().any(|a| a.at == at && a.edge == e) {
            return Ok(());
        }
        let body = self.work.body;
        let parts = || LocalError::from(ExtendRefusal::Parts(side));
        let sv = body.edge(side).ok_or_else(|| absent(side.into()))?;
        let EdgeShape::Curve {
            curve: old,
            interval: was,
        } = &sv.geometry().shape
        else {
            return Err(parts());
        };
        let corner = body.vertex(at).ok_or_else(|| absent(at.into()))?.point();
        let far = one.vertices.remove(&at).ok_or_else(parts)?;
        let (curve, over) = one.edges.remove(&side).ok_or_else(parts)?;
        let at_max = sv.ends()[1] == at;
        let carry = Carry::of(
            (&curve, over),
            (old, *was),
            at_max,
            corner,
            self.work.tol,
            self.work.budget,
            self.work.stop,
        )?
        .ok_or_else(parts)?;
        if let Some(s) = one.surfaces.get(&face)
            && scx_surface::pcurve_of(old, s, *was, self.work.res).is_err()
        {
            return Err(parts());
        }
        let from = if at_max {
            carry.past.min()
        } else {
            carry.past.max()
        };
        let leg = carry.rest(from, far).ok_or_else(parts)?;
        one.added.push(Added {
            at,
            to: far,
            edge: e,
            face,
            slot: slot(body, face, side, e, at)?,
            legs: vec![leg],
        });
        Ok(())
    }

    /// Face `face` of the sheet taken alone (`alone`, its ids kept) and grown `d` past its
    /// edge `e` as a one-face sheet of it is ([`Grow::by_kind`]; SolidCraft's `one_face` on
    /// the face `taken`): the plan, in the sheet's ids, and the samples it owes. The work done
    /// counts toward this extension's.
    fn alone_grown(
        &mut self,
        alone: &BTreeMap<FaceId, Brep>,
        (face, e): (FaceId, EdgeId),
        d: f64,
        proofs: Proofs,
        how: Continuation,
    ) -> Result<(Plan, Vec<Owing>), LocalError> {
        let b = alone.get(&face).ok_or_else(|| absent(face.into()))?;
        let (body, res, stop) = (self.work.body, self.work.res, self.work.stop);
        let mut g = Grow::new(b, res, &mut *self.work.budget, stop, d, None, self.measure);
        g.whole = Some(body);
        let plan = g.corners().and_then(|c| {
            g.corners = c;
            g.by_kind(&BTreeSet::from([e]), proofs, how)
        });
        let (calls, owed) = (g.work.calls, g.take_owed());
        let (cut, squared) = (core::mem::take(&mut g.cut), core::mem::take(&mut g.squared));
        self.work.calls += calls;
        self.cut.extend(cut);
        self.squared.extend(squared);
        Ok((plan?, owed))
    }

    /// [`Measure::AtMiddle`]'s corners, the pin's corner solve
    /// (`trim_extend::corner::corner_distances`, which SolidCraft's `continued` reaches through
    /// ops' `extend_distances_at_corners`), for a sheet grown face by face: `picks`, each grown face's edge. A corner is a seam two grown faces share,
    /// at whose vertex both faces' picked edges end (each the seam's neighbour round its
    /// face's loop), one of the faces trimmed within its surface (a plane's trim, a curved
    /// face's, or a NURBS face's trimmed within it: not one grown by its surface's
    /// extension, whose sides run on as they are). Each face at a corner is grown alone by
    /// `d` ([`Grow::alone_grown`]) and the point it carries the seam to read off its grown
    /// trim ([`corner_on`]); where the two differ, the face whose point is the nearer moves on
    /// to the farther (so that every face moves out at least `d`): a plane with a straight
    /// edge by its exact distance from the point (the pin's `through_distance`), any other
    /// face by the secant rule, re-growing it alone at each step ([`Grow::secant`]). The rounds
    /// repeat until every corner is one point, as many rounds as faces (distances only grow).
    /// The faces grown, each with the plan it was grown by (moved on or not) and what it owes.
    ///
    /// Refused as the pin refuses: [`ExtendUnsupported::CornerShallow`] for a face that would
    /// move more than [`STRETCH`] times `d`; [`ExtendRefusal::WallsDisagree`] where a face
    /// would have to move back, or its moved trim misses the point (the faces carry the seam
    /// on differently: they part), or the corners do not settle; the secant rule's own;
    /// [`ExtendUnsupported::Vertex`] for a grown face that neither lengthens the seam nor
    /// carries it on at the corner.
    fn corner_distances(
        &mut self,
        picks: &BTreeMap<FaceId, EdgeId>,
        alone: &BTreeMap<FaceId, Brep>,
        proofs: Proofs,
        how: Continuation,
    ) -> Result<BTreeMap<FaceId, (Plan, Vec<Owing>)>, LocalError> {
        let body = self.work.body;
        let band = NEAR * self.work.tol;
        let mut made: BTreeMap<FaceId, (Plan, Vec<Owing>)> = BTreeMap::new();
        // Each face's trim grows within its surface but a NURBS or procedural face's that is
        // its surface's whole box, which grows by its surface's extension.
        let mut trimmed: BTreeSet<FaceId> = BTreeSet::new();
        for (&f, &e) in picks {
            let fv = body.face(f).ok_or_else(|| absent(f.into()))?;
            let boxed = matches!(fv.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
                && !curved::trimmed_within(fv, e, band);
            if !boxed {
                trimmed.insert(f);
            }
        }
        let mut corners = self.corners_between(picks)?;
        corners.retain(|c| c.faces.iter().any(|f| trimmed.contains(f)));
        if corners.is_empty() {
            return Ok(made);
        }
        for c in &corners {
            for f in c.faces {
                if let std::collections::btree_map::Entry::Vacant(slot) = made.entry(f) {
                    let e = *picks.get(&f).ok_or_else(|| absent(f.into()))?;
                    slot.insert(self.alone_grown(alone, (f, e), self.d, proofs, how)?);
                }
            }
        }
        let meet = 0.5 * self.work.tol;
        let mut moved: BTreeMap<FaceId, f64> = BTreeMap::new();
        for _ in 0..=picks.len() {
            let mut changed = false;
            for c in &corners {
                self.work.stop.check().map_err(|_| LocalError::Stopped)?;
                let [a, b] = c.faces;
                let on = |f: FaceId| -> Result<Point3, LocalError> {
                    let (p, _) = made.get(&f).ok_or_else(|| absent(f.into()))?;
                    corner_on(p, c.v)
                };
                let (pa, pb) = (on(a)?, on(b)?);
                if pa.distance(pb) <= meet {
                    continue;
                }
                // the face whose corner is the nearer moves on to the farther
                let (short, from, target) = if pa.distance(c.old) < pb.distance(c.old) {
                    (a, pa, pb)
                } else {
                    (b, pb, pa)
                };
                let e = *picks.get(&short).ok_or_else(|| absent(short.into()))?;
                let now = moved.get(&short).copied().unwrap_or(self.d);
                let (d, grown) =
                    self.reach_corner(alone, (short, e), c, (now, from), target, proofs, how)?;
                // a face that must move no farther to meet the farther point carries the seam
                // elsewhere: the faces part
                if d <= now {
                    return Err(ExtendRefusal::WallsDisagree(c.v).into());
                }
                moved.insert(short, d);
                made.insert(short, grown);
                changed = true;
            }
            if !changed {
                return Ok(made);
            }
        }
        // corners whose faces keep moving each other on (a ring that does not settle)
        match corners.first() {
            Some(c) => Err(ExtendRefusal::WallsDisagree(c.v).into()),
            None => Ok(made),
        }
    }

    /// The corners between the faces grown past `picks`: a seam two of them share, at whose
    /// vertex both faces' picked edges end (each the seam's neighbour round its face's loop).
    fn corners_between(&self, picks: &BTreeMap<FaceId, EdgeId>) -> Result<Vec<Corner>, LocalError> {
        let body = self.work.body;
        let mut corners: Vec<Corner> = Vec::new();
        for (&f, &e) in picks {
            for (seam, v) in next_to(body, f, e)? {
                if corners.iter().any(|c| c.seam == seam && c.v == v) {
                    continue;
                }
                let sv = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
                let g = match sv.fins().map(|x| x.face).collect::<Vec<_>>().as_slice() {
                    [a, b] if a != b => {
                        if *a == f {
                            *b
                        } else {
                            *a
                        }
                    }
                    _ => continue,
                };
                let Some(&eg) = picks.get(&g) else { continue };
                if !next_to(body, g, eg)?.contains(&(seam, v)) {
                    continue;
                }
                let old = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                corners.push(Corner {
                    seam,
                    v,
                    old,
                    faces: [f, g],
                });
            }
        }
        Ok(corners)
    }

    /// Corner `c` of two faces each grown alone (`made`), joined ([`Step`]): both lengthen the
    /// seam, and the one that reaches farther takes the other's length of it and its end, the
    /// rest of its own an edge added to it alone. Two ends one vertex holds ([`one_place`]) are
    /// one, the shorter. [`ExtendRefusal::Parts`] where the two do not carry the seam on along
    /// one curve: neither end lies on the other's, or a face does not lengthen the seam itself but
    /// adds a piece of its own from its old end.
    fn step(
        &mut self,
        c: &Corner,
        picks: &BTreeMap<FaceId, EdgeId>,
        made: &mut BTreeMap<FaceId, (Plan, Vec<Owing>)>,
    ) -> Result<(), LocalError> {
        let body = self.work.body;
        let tol = self.work.tol;
        let parts = || LocalError::from(ExtendRefusal::Parts(c.seam));
        let seam = body.edge(c.seam).ok_or_else(|| absent(c.seam.into()))?;
        let at_max = seam.ends()[1] == c.v;
        let EdgeShape::Curve {
            curve: old,
            interval: was,
        } = &seam.geometry().shape
        else {
            return Err(parts());
        };
        let mut ends = Vec::with_capacity(2);
        for f in c.faces {
            let (plan, _) = made.get(&f).ok_or_else(|| absent(f.into()))?;
            let (Some(&p), Some((curve, over))) =
                (plan.vertices.get(&c.v), plan.edges.get(&c.seam))
            else {
                return Err(parts());
            };
            let carry = Carry::of(
                (curve, *over),
                (old, *was),
                at_max,
                c.old,
                tol,
                self.work.budget,
                self.work.stop,
            )?
            .ok_or_else(parts)?;
            ends.push((f, p, carry));
        }
        let [a, b] = ends.as_slice() else {
            return Err(parts());
        };
        // The longer is the one whose seam, past the old corner, runs through the other's end. Each
        // through the other's is an order only between two ends of one place: else a curve
        // comes back on itself, and says nothing of which is the shorter.
        let past_b = a.2.passes(b.1, tol, self.work.budget, self.work.stop)?;
        let past_a = b.2.passes(a.1, tol, self.work.budget, self.work.stop)?;
        let by_b = match (past_a, past_b) {
            (None, Some(_)) => true,
            (Some(_), None) => false,
            // one place or refused below: the nearer the old corner, whichever face is first
            _ => b.1.distance(c.old) < a.1.distance(c.old),
        };
        let ((_, near, shared), (long, far, carry), t) =
            if by_b { (b, a, past_b) } else { (a, b, past_a) };
        let (near, long, far) = (*near, *long, *far);
        let ordered = past_a.is_some() != past_b.is_some();
        let from = t.map_or(near, |t| carry.curve.point(t));
        let one = match one_place(near, far, [from, far], tol) {
            Some(false) if !ordered => return Err(parts()),
            one => one.ok_or_else(parts)?,
        };
        // the shared length lies on the longer face's surface too, as the draft will write it
        let grown = made.get(&long).and_then(|(p, _)| p.surfaces.get(&long));
        let surface = match grown {
            Some(s) => s.clone(),
            None => self.work.surface_of(long)?.clone(),
        };
        if scx_surface::pcurve_of(&shared.curve, &surface, shared.over, self.work.res).is_err() {
            return Err(parts());
        }
        let span = (shared.curve.clone(), shared.over);
        let rest = if one {
            None
        } else {
            Some(t.and_then(|t| carry.rest(t, far)).ok_or_else(parts)?)
        };
        let edge = *picks.get(&long).ok_or_else(|| absent(long.into()))?;
        let slot = slot(body, long, c.seam, edge, c.v)?;
        let (plan, _) = made.get_mut(&long).ok_or_else(|| absent(long.into()))?;
        plan.vertices.insert(c.v, near);
        plan.edges.insert(c.seam, span);
        if let Some(leg) = rest {
            // the moved edge's own carried end, if it has one, goes on from the step's far end
            match plan
                .added
                .iter_mut()
                .find(|a| a.at == c.v && a.edge == edge)
            {
                Some(a) => a.legs.insert(0, leg),
                None => plan.added.push(Added {
                    at: c.v,
                    to: far,
                    edge,
                    face: long,
                    slot,
                    legs: vec![leg],
                }),
            }
            self.free.insert(long);
        }
        Ok(())
    }

    /// Face `face`'s edge `e`, moved `from.0` with its corner at `from.1` on corner `c`'s
    /// seam, moved on until its corner is `target`, within half the tolerance (the pin's
    /// `trim_extend::corner::reach`): the distance and the face grown alone there. A
    /// straight edge of a plane by its exact distance from the target, the moved face's
    /// corner then checked on it ([`ExtendRefusal::WallsDisagree`] off it, the faces part;
    /// [`ExtendUnsupported::CornerShallow`] past [`STRETCH`] times `d`); any other by the
    /// secant rule ([`Grow::secant`]).
    #[allow(clippy::too_many_arguments)]
    fn reach_corner(
        &mut self,
        alone: &BTreeMap<FaceId, Brep>,
        (face, e): (FaceId, EdgeId),
        c: &Corner,
        from: (f64, Point3),
        target: Point3,
        proofs: Proofs,
        how: Continuation,
    ) -> Result<(f64, (Plan, Vec<Owing>)), LocalError> {
        let body = self.work.body;
        let tol = self.work.tol;
        let meet = 0.5 * tol;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let plane = matches!(self.work.surface_of(face)?, Surface::Plane(_));
        if plane && curved::straight(curve, *interval, tol) {
            let Outward { p, o, .. } = self.outward(e, face)?;
            let d = (target - p).dot(o);
            // a face that must move no farther carries the seam elsewhere: the faces part
            if d.is_nan() || d <= from.0 {
                return Err(ExtendRefusal::WallsDisagree(c.v).into());
            }
            if d > STRETCH * self.d {
                return Err(ExtendUnsupported::CornerShallow(face).into());
            }
            let grown = self.alone_grown(alone, (face, e), d, proofs, how)?;
            // the moved line passes through the target; its carried seam must too
            if corner_on(&grown.0, c.v)?.distance(target) > meet {
                return Err(ExtendRefusal::WallsDisagree(c.v).into());
            }
            return Ok((d, grown));
        }
        self.secant(face, (c.v, c.old), from, target, |x, d1| {
            let grown = x.alone_grown(alone, (face, e), d1, proofs, how)?;
            let w = corner_on(&grown.0, c.v)?;
            Ok((Some(w), grown))
        })
    }

    /// The pieces' surface grown past the side of the whole box that edge `e` of `face` runs
    /// all of (the pin's ops `surface_grown` and `pieces_extended`, `grown_side` and
    /// `collapsed`, over `Surface::extended_by_distance_at`): the surface extended by
    /// [`scx_surface::extend_by_distance_at`], the length across measured at `face`'s side;
    /// cut again where the faces were ([`Pieces::cut`]); each face on the side given its new
    /// piece, its edge on the side moved to the new side, and the edges at the side's corners
    /// (the sides beside it and the seams between the faces on it) run on along their iso
    /// curves across to the new corners. Every other face and edge is kept. The box sides are
    /// read exactly from the uses' straight pcurves ([`box_side`]).
    fn grown_pieces(
        &mut self,
        pieces: &Pieces,
        face: FaceId,
        e: EdgeId,
        how: Continuation,
    ) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let band = NEAR * self.work.tol;
        let sides = |f: FaceId| -> Result<(&Surface, Extent2d, SideUses), LocalError> {
            let fv = body.face(f).ok_or_else(|| absent(f.into()))?;
            let dom = match fv.surface() {
                Surface::Nurbs(n) => n.domain(),
                Surface::Procedural(_) => pcurve_box(fv).ok_or(ExtendUnsupported::Surface(f))?,
                Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)
                    if how == Continuation::Ruled =>
                {
                    pcurve_box(fv).ok_or(ExtendUnsupported::FlatRunOff(e))?
                }
                _ => return Err(ExtendUnsupported::Surface(f).into()),
            };
            let n = net_view(fv.surface(), dom).ok_or(ExtendUnsupported::Surface(f))?;
            let on = use_sides(fv, &n, dom, band).ok_or(ExtendUnsupported::NotSide(e))?;
            Ok((fv.surface(), dom, on))
        };
        // The face is its surface's whole box: every use runs along a side of it (a pole's
        // use is a point); the grown side is the one the picked edge runs all of.
        let (n, dom, on) = sides(face)?;
        let mut grow = None;
        for &(h, side) in &on {
            if h == e {
                if grow.is_some() {
                    return Err(ExtendUnsupported::NotSide(e).into());
                }
                grow = Some(side);
            }
        }
        let side = grow.ok_or(ExtendUnsupported::NotSide(e))?;
        let beside = match side {
            Boundary::UMin | Boundary::UMax => [Boundary::VMin, Boundary::VMax],
            Boundary::VMin | Boundary::VMax => [Boundary::UMin, Boundary::UMax],
        };
        if beside.iter().any(|b| !on.iter().any(|&(_, s)| s == *b)) {
            return Err(ExtendUnsupported::NotSide(e).into());
        }
        // A side inside the whole box is a seam between two faces.
        if !pieces.on_side(dom, side) {
            return Err(ExtendUnsupported::NotSide(e).into());
        }
        // An offset grows by its base (the pin's `offset_extended`), the distance measured
        // across the offset (the pin measures it on the base): one face, so at the face's own
        // side.
        let is_offset = matches!(&pieces.surface, Surface::Procedural(p)
            if matches!(p.definition(), Definition::Offset(_)));
        let by = if is_offset {
            scx_surface::extend_offset_across(
                &pieces.surface,
                pieces.whole,
                side,
                self.d,
                how.into(),
                self.work.budget,
                self.work.stop,
            )
            .map(|across| {
                self.owed.extend(across.sampled.map(|owed| Owing {
                    owed,
                    at: Some(Entity::Face(face)),
                    basis: Basis::Sampled { owed },
                }));
                across.by
            })
        } else {
            scx_surface::extend_by_distance_at(
                &pieces.surface,
                pieces.whole,
                dom,
                side,
                self.d,
                how.into(),
            )
        }
        .map_err(|err| grow_error(err, face, e))?;
        if let Some(owed) = by.retried {
            self.owed.push(Owing {
                owed,
                at: Some(Entity::Face(face)),
                basis: Basis::Sampled { owed },
            });
        }
        let far = side_at(by.to, side);
        // Each face on the side and its new piece: the grown surface itself for one face.
        let cut: Vec<Surface> = if pieces.faces.len() == 1 {
            vec![by.extended.surface.clone()]
        } else {
            let Surface::Nurbs(grown) = &by.extended.surface else {
                return Err(ExtendUnsupported::Surface(face).into());
            };
            pieces
                .cut(grown)?
                .into_iter()
                .map(|c| Surface::Nurbs(Arc::new(c)))
                .collect()
        };
        let mut touched: Vec<(FaceId, Surface)> = Vec::new();
        // The old corners of the side, their parameters on each face (one on a closed surface's
        // seam has two) and where they go.
        let mut corner_uv: BTreeMap<(FaceId, VertexId), Point2> = BTreeMap::new();
        let mut vertices = BTreeMap::new();
        let mut on_sides: Vec<(EdgeId, Boundary)> = Vec::new();
        for (&(f, bx), g) in pieces.faces.iter().zip(cut) {
            if !pieces.on_side(bx, side) {
                continue;
            }
            let (s, sdom, son) = if f == face {
                (n, dom, on.clone())
            } else {
                sides(f)?
            };
            let mut along = son.iter().filter(|&&(_, x)| x == side).map(|&(h, _)| h);
            let (Some(h), None) = (along.next(), along.next()) else {
                return Err(ExtendUnsupported::NotSide(e).into());
            };
            let b = sdom;
            let to = match side {
                Boundary::UMin => Extent2d::from_bounds(far, b.y_min(), b.x_max(), b.y_max()),
                Boundary::UMax => Extent2d::from_bounds(b.x_min(), b.y_min(), far, b.y_max()),
                Boundary::VMin => Extent2d::from_bounds(b.x_min(), far, b.x_max(), b.y_max()),
                Boundary::VMax => Extent2d::from_bounds(b.x_min(), b.y_min(), b.x_max(), far),
            }
            .ok_or(ExtendRefusal::Flips(h))?;
            for v in body.edge(h).ok_or_else(|| absent(h.into()))?.ends() {
                // The side's edge runs all of it: each end at a corner of it, within the
                // pin's ten tolerances.
                let p = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                let at = [0, 1]
                    .into_iter()
                    .find(|&i| s.point(box_corner(sdom, side, i)).distance(p) <= band)
                    .ok_or(ExtendUnsupported::NotSide(h))?;
                corner_uv.insert((f, v), box_corner(sdom, side, at));
                vertices.insert(v, g.point(box_corner(to, side, at)));
            }
            on_sides.extend(son.iter().copied());
            touched.push((f, g));
        }
        // Each edge on the side moved to the new side; each edge at a moved corner along its
        // iso curve across. Their new ends: the moved corners, the other ends where they were.
        let place = |v: VertexId| -> Result<Point3, LocalError> {
            match vertices.get(&v) {
                Some(p) => Ok(*p),
                None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
            }
        };
        let mut new_edges = BTreeMap::new();
        for (f, gs) in &touched {
            // A procedural result's iso curves are its net's: a blend's exactly, an offset's
            // within its certified bound.
            let g = net_view(gs, by.to).ok_or(ExtendUnsupported::Surface(*f))?;
            let fv = body.face(*f).ok_or_else(|| absent((*f).into()))?;
            for u in fv.uses() {
                let h = u.record().edge;
                if new_edges.contains_key(&h) {
                    continue;
                }
                let ends = body.edge(h).ok_or_else(|| absent(h.into()))?.ends();
                let on_side = on_sides.iter().any(|&(x, b)| x == h && b == side);
                if !on_side && !ends.iter().any(|v| vertices.contains_key(v)) {
                    continue;
                }
                let iso = if on_side {
                    match side {
                        Boundary::UMin | Boundary::UMax => g.iso(ParamAxis::U, far),
                        Boundary::VMin | Boundary::VMax => g.iso(ParamAxis::V, far),
                    }
                } else {
                    // The side beside, or the seam, this edge runs along: the one whose
                    // fixed parameter is its moved corner's.
                    let v = ends
                        .iter()
                        .copied()
                        .find(|v| vertices.contains_key(v))
                        .ok_or_else(|| absent(h.into()))?;
                    let fixed = *corner_uv.get(&(*f, v)).ok_or_else(|| absent(v.into()))?;
                    match side {
                        Boundary::UMin | Boundary::UMax => g.iso(ParamAxis::V, fixed.y),
                        Boundary::VMin | Boundary::VMax => g.iso(ParamAxis::U, fixed.x),
                    }
                }
                .map_err(SurfaceError::Nurbs)?;
                let mut curve = Curve::Nurbs(Arc::new(iso));
                let [a, b] = ends;
                if a == b && on_side {
                    self.pay_uses(body.face(*f).ok_or_else(|| absent((*f).into()))?)?;
                    if let Some(span) = span_on(body, *f, h, side) {
                        new_edges.insert(h, ring_over(h, curve, span)?);
                        continue;
                    }
                }
                let (pa, pb) = (place(a)?, place(b)?);
                let mut t0 = curve
                    .invert_within(pa, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                let mut t1 = curve
                    .invert_within(pb, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                if t1 < t0 {
                    curve = curve.reversed();
                    (t0, t1) = (-t0, -t1);
                }
                let interval = Extent1d::new(t0, t1)
                    .filter(|_| t1 > t0)
                    .ok_or(ExtendRefusal::Flips(h))?;
                new_edges.insert(h, (curve, interval));
            }
        }
        Ok(Plan {
            vertices,
            added: Vec::new(),
            edges: new_edges,
            faces: touched.iter().map(|(f, _)| *f).collect(),
            surfaces: touched.into_iter().collect(),
            fitted: BTreeSet::new(),
        })
    }

    /// The plane faces beside the grown NURBS face `face` (the pin's `side_extend::
    /// extended_side`): each seam of `edges` at a moved corner has run on, along its straight
    /// iso, to the corner's new place; the plane across it grows until its edge at the old
    /// corner passes through the new one (the pin's `trim_extend` `Move::Through`), that edge
    /// moved parallel in the plane and its far neighbour carried as a picked edge's is. Any
    /// other face stays as it is (a lid across a side that does not move) and has no corner that
    /// moves.
    fn legs(&mut self, face: FaceId, edges: &[EdgeId], plan: &mut Plan) -> Result<(), LocalError> {
        let body = self.work.body;
        let mut legs: Vec<FaceId> = Vec::new();
        let mut moved: BTreeMap<EdgeId, Moved> = BTreeMap::new();
        let mut corners: Vec<(EdgeId, VertexId)> = Vec::new();
        for &seam in edges {
            let sv = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
            let others: Vec<FaceId> = sv.fins().map(|x| x.face).filter(|&g| g != face).collect();
            let leg = match others.as_slice() {
                [] => continue,
                [g] => *g,
                _ => return Err(ExtendUnsupported::NotSide(seam).into()),
            };
            let Some(&corner) = sv.ends().iter().find(|v| plan.vertices.contains_key(v)) else {
                // a face beside a side that stays, a lid: it stays too
                continue;
            };
            if !matches!(self.work.surface_of(leg)?, Surface::Plane(_)) || legs.contains(&leg) {
                return Err(ExtendUnsupported::Surface(leg).into());
            }
            legs.push(leg);
            // The leg's edge at the old corner, other than the seam.
            let lf = body.face(leg).ok_or_else(|| absent(leg.into()))?;
            let mut at = None;
            for u in lf.uses() {
                let c = u.edge();
                if c.id() != seam && c.ends().contains(&corner) {
                    if at.is_some() {
                        return Err(ExtendUnsupported::Vertex(corner).into());
                    }
                    at = Some(c.id());
                }
            }
            let le = at.ok_or(ExtendUnsupported::Vertex(corner))?;
            if body.edge(le).ok_or_else(|| absent(le.into()))?.fins().len() != 1 {
                return Err(ExtendUnsupported::Vertex(corner).into());
            }
            let q = *plan
                .vertices
                .get(&corner)
                .ok_or_else(|| absent(corner.into()))?;
            let out = self.outward(le, leg)?;
            let through = (q - out.p).dot(out.o);
            if through <= self.work.tol {
                return Err(ExtendUnsupported::Vertex(corner).into());
            }
            self.through.insert(le, through);
            moved.insert(le, self.wall(le, leg)?);
            corners.push((le, corner));
        }
        // Any other face has to stay whole: none of its corners moves. The walk steps over the ids
        // no face has any more.
        self.pay((plan.vertices.len() + moved.len() + body.face_slots()) as u64)?;
        let mut moving: BTreeSet<VertexId> = plan.vertices.keys().copied().collect();
        for le in moved.keys() {
            moving.extend(body.edge(*le).ok_or_else(|| absent((*le).into()))?.ends());
        }
        for other in body.faces() {
            if other.id() == face || legs.contains(&other.id()) {
                continue;
            }
            self.pay_uses(other)?;
            if other.uses().any(|u| moving.contains(&u.start().id())) {
                return Err(ExtendUnsupported::Surface(other.id()).into());
            }
        }
        // Each moved leg edge's far end, carried as a picked edge's is; then the edges there.
        let picked: BTreeSet<EdgeId> = moved.keys().copied().collect();
        let mut fresh: BTreeSet<VertexId> = BTreeSet::new();
        for &(le, corner) in &corners {
            let ends = body.edge(le).ok_or_else(|| absent(le.into()))?.ends();
            for v in ends {
                if v == corner || plan.vertices.contains_key(&v) {
                    continue;
                }
                match self.vertex(v, &picked, &moved, None)? {
                    End::Moves(p) => {
                        plan.vertices.insert(v, p);
                        fresh.insert(v);
                    }
                    End::Adds(a) => plan.added.push(a),
                    // two legs of one NURBS face share no corner
                    End::Steps(_) => return Err(ExtendUnsupported::Vertex(v).into()),
                }
            }
        }
        let mut changed: BTreeSet<EdgeId> = picked.clone();
        for &v in &fresh {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            changed.extend(vx.edges().map(scx_brep::Edge::id));
        }
        for &h in &changed {
            if plan.edges.contains_key(&h) {
                continue;
            }
            let edge = body.edge(h).ok_or_else(|| absent(h.into()))?;
            let [v0, v1] = edge.ends();
            let place = |v: VertexId| -> Result<Point3, LocalError> {
                if let Some(a) = plan.added.iter().find(|a| a.edge == h && a.at == v) {
                    return Ok(a.to);
                }
                match plan.vertices.get(&v) {
                    Some(p) => Ok(*p),
                    None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
                }
            };
            let (p0, p1) = (place(v0)?, place(v1)?);
            let runs = Runs::of(h, [v0, v1], &moved, body);
            let new = moved
                .get(&h)
                .map(|m| &m.curve)
                .or_else(|| self.lines.get(&h))
                .cloned();
            let span = self.span(h, new.as_ref(), runs, p0, p1, v0 == v1)?;
            plan.edges.insert(h, span);
        }
        plan.faces.extend(legs);
        Ok(())
    }
}

/// Which seams of one sheet are smooth, each proved once an operation: [`steps`] judges the
/// faces by the same seams [`grown`] then walks over.
#[derive(Default)]
struct Seams(BTreeMap<EdgeId, bool>);

impl Seams {
    /// Whether the faces across `side` meet tangent all along it ([`tangent_all_along`] at
    /// [`TANGENT_ANGLE`]); refuted or undecided is no.
    ///
    /// # Errors
    ///
    /// [`LocalError::SeamProofExhausted`] where the budget ran out first: no answer, so neither
    /// a crease to refuse the pick for nor an end to what the growth runs on to.
    fn smooth(
        &mut self,
        body: &Brep,
        side: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, LocalError> {
        if let Some(&known) = self.0.get(&side) {
            return Ok(known);
        }
        let smooth = match tangent_all_along(body, side, TANGENT_ANGLE, budget, stop) {
            Ok(Tangency::Tangent { .. }) => true,
            Ok(Tangency::NotTangent { .. } | Tangency::Undecided { .. }) => false,
            Err(BodyqError::Exhausted { .. }) => return Err(LocalError::SeamProofExhausted(side)),
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        };
        self.0.insert(side, smooth);
        Ok(smooth)
    }
}

/// The edges each face of a sheet grown face by face grows past (SolidCraft's kernel
/// `surface_extend::grown`): the picked ones, and those that continue a grown edge across a
/// side it lengthens (the face's edge beside it round its outer loop) onto the face across
/// that side, where the two faces meet tangent there (proved all along the side,
/// [`tangent_all_along`] at [`TANGENT_ANGLE`]; refuted or undecided is a crease, as SolidCraft's
/// `smooth_joins` takes an undecided edge as not smooth; `seams` keeps each answer). A side
/// that is a crease is refused ([`ExtendRefusal::PickAcross`]) unless the face across grows
/// past its continuing edge anyway. A side between more than two faces, one whose continuing
/// edge is not a boundary edge of the outer loop across, or the only side of the face across
/// is [`ExtendUnsupported::Vertex`] at their shared vertex.
///
/// With them the sides that run on free past a corner ([`free_side`]): the face across cannot grow
/// there, so the grown one goes on alone. A second face grown past an edge ending at that corner
/// is [`ExtendRefusal::CrossesAtCorner`].
#[allow(clippy::type_complexity)]
fn grown(
    body: &Brep,
    picked: &BTreeSet<EdgeId>,
    seams: &mut Seams,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(BTreeMap<FaceId, BTreeSet<EdgeId>>, Vec<FreeSide>), LocalError> {
    let mut grow: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
    let mut free: Vec<FreeSide> = Vec::new();
    let mut todo: Vec<(EdgeId, FaceId)> = Vec::new();
    for &e in picked {
        let f = body
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .fins()
            .next()
            .ok_or(ExtendRefusal::NotBoundary(e))?
            .face;
        todo.push((e, f));
    }
    // (face, its edge that must grow, the creased side between): checked once all have grown.
    let mut creased: Vec<(FaceId, EdgeId, EdgeId)> = Vec::new();
    while let Some((e, f)) = todo.pop() {
        if !grow.entry(f).or_default().insert(e) {
            continue;
        }
        for (side, at) in next_to(body, f, e)? {
            let sv = body.edge(side).ok_or_else(|| absent(side.into()))?;
            let g = match sv.fins().map(|x| x.face).collect::<Vec<_>>().as_slice() {
                [_] => continue,
                [a, b] if a == b => continue,
                [a, b] => {
                    if *a == f {
                        *b
                    } else {
                        *a
                    }
                }
                _ => return Err(ExtendUnsupported::Vertex(at).into()),
            };
            if free_side(body, f, (side, at), seams, budget, stop)? {
                free.push(FreeSide { face: f, side, at });
                continue;
            }
            let cont = continuing(body, g, side, at)?;
            let is_smooth = seams.smooth(body, side, budget, stop)?;
            if is_smooth {
                todo.push((cont, g));
            } else {
                creased.push((g, cont, side));
            }
        }
    }
    for (g, cont, _) in creased {
        if !grow.get(&g).is_some_and(|edges| edges.contains(&cont)) {
            return Err(ExtendRefusal::PickAcross(cont).into());
        }
    }
    for x in &free {
        let others = grow.iter().filter(|(g, _)| **g != x.face);
        for &e in others.flat_map(|(_, edges)| edges) {
            let ends = body.edge(e).ok_or_else(|| absent(e.into()))?.ends();
            if ends.contains(&x.at) {
                return Err(ExtendRefusal::CrossesAtCorner(e).into());
            }
        }
    }
    Ok((grow, free))
}

/// A side of a grown face that runs on free past a corner of the face beside it.
struct FreeSide {
    /// The face that grows.
    face: FaceId,
    /// Its side, shared with the face beside it.
    side: EdgeId,
    /// The corner.
    at: VertexId,
}

/// The faces `picked` grows and the edge each grows past, as [`grown`] walks them, refusing
/// nothing: a side that is a crease, or whose continuing edge is not a boundary edge, ends the
/// walk there. For judging how the faces step, whichever route then grows them.
fn steps(
    body: &Brep,
    picked: &BTreeSet<EdgeId>,
    seams: &mut Seams,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<(FaceId, EdgeId)>, LocalError> {
    let mut found: BTreeSet<(FaceId, EdgeId)> = BTreeSet::new();
    let mut todo: Vec<(FaceId, EdgeId)> = Vec::new();
    for &e in picked {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fin = edge.fins().next().ok_or(ExtendRefusal::NotBoundary(e))?;
        todo.push((fin.face, e));
    }
    while let Some((f, e)) = todo.pop() {
        if !found.insert((f, e)) {
            continue;
        }
        for (side, at) in next_to(body, f, e)? {
            let seam = body.edge(side).ok_or_else(|| absent(side.into()))?;
            let across = seam.fins().map(|x| x.face).filter(|&g| g != f);
            for g in across.collect::<BTreeSet<_>>() {
                let Some(cont) = goes_on(body, g, side, at)? else {
                    continue;
                };
                let free = body.edge(cont).is_some_and(|x| x.fins().len() == 1);
                if !free || found.contains(&(g, cont)) {
                    continue;
                }
                if seams.smooth(body, side, budget, stop)? {
                    todo.push((g, cont));
                }
            }
        }
    }
    Ok(found)
}

/// The sides of face `f` next to its edge `e` round the loop holding `e`, each with the
/// vertex it shares with `e` (SolidCraft's `next_to`): the edges an extension past `e`
/// lengthens.
fn next_to(body: &Brep, f: FaceId, e: EdgeId) -> Result<Vec<(EdgeId, VertexId)>, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let u = face
        .uses()
        .find(|u| u.record().edge == e)
        .ok_or_else(|| absent(e.into()))?;
    let mut out: Vec<(EdgeId, VertexId)> = Vec::with_capacity(2);
    for (n, v) in [(u.prev(), u.start().id()), (u.next(), u.end().id())] {
        let side = n.record().edge;
        if side != e && !out.iter().any(|(s, _)| *s == side) {
            out.push((side, v));
        }
    }
    Ok(out)
}

/// The ends of picked edge `e` (on a sheet's face `f`) where `f`'s side runs on free past a
/// corner, each with that side (the pin's `grown` and `runs_free`, SolidCraft #31078): the
/// side is a seam with a face `g` whose edge continuing the side there lies between `g` and
/// another face (a base whose next edge carries a second strip), so `g` can't grow with
/// `f`, which grows alone. The side must meet `g` at a crease (tangent all along at
/// [`TANGENT_ANGLE`], as [`grown`] reads a smooth side, is
/// [`ExtendUnsupported::TangentPastCorner`]) and its continuation must leave every face round
/// the corner ([`scx_bodyq::past_corner`] at the pin's smooth-join angle): into a face is
/// [`ExtendRefusal::ReEntrant`], along a face's edge [`ExtendUnsupported::Along`].
fn runs_free(
    body: &Brep,
    e: EdgeId,
    seams: &mut Seams,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(VertexId, EdgeId)>, LocalError> {
    let f = body
        .edge(e)
        .ok_or_else(|| absent(e.into()))?
        .fins()
        .next()
        .ok_or(ExtendRefusal::NotBoundary(e))?
        .face;
    let mut out = Vec::new();
    for (side, at) in next_to(body, f, e)? {
        if free_side(body, f, (side, at), seams, budget, stop)? {
            out.push((at, side));
        }
    }
    Ok(out)
}

/// Whether the side `side` of face `f` runs on free past its corner `at` when `f` grows there
/// ([`runs_free`], which says when, and what is refused).
fn free_side(
    body: &Brep,
    f: FaceId,
    (side, at): (EdgeId, VertexId),
    seams: &mut Seams,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let sv = body.edge(side).ok_or_else(|| absent(side.into()))?;
    let g = match sv.fins().map(|x| x.face).collect::<Vec<_>>().as_slice() {
        [a, b] if a != b => {
            if *a == f {
                *b
            } else {
                *a
            }
        }
        _ => return Ok(false),
    };
    let Some(cont) = goes_on(body, g, side, at)? else {
        return Ok(false);
    };
    let next = body.edge(cont).ok_or_else(|| absent(cont.into()))?;
    if next.fins().len() == 1 {
        return Ok(false);
    }
    if seams.smooth(body, side, budget, stop)? {
        return Err(ExtendUnsupported::TangentPastCorner(side).into());
    }
    match past_corner(body, side, f, at, STRAIGHT).map_err(LocalDefect::Corner)? {
        PastCorner::Leaves => Ok(true),
        PastCorner::Enters => Err(ExtendRefusal::ReEntrant(side).into()),
        PastCorner::Along => Err(ExtendUnsupported::Along(side).into()),
    }
}

/// The edge of face `g`'s outer loop that meets its side `side` at vertex `at`, whatever
/// it lies between; `None` where the side is not in that loop or is the loop's only edge
/// there.
fn goes_on(
    body: &Brep,
    g: FaceId,
    side: EdgeId,
    at: VertexId,
) -> Result<Option<EdgeId>, LocalError> {
    let face = body.face(g).ok_or_else(|| absent(g.into()))?;
    let outer = face.loops().next().ok_or_else(|| absent(g.into()))?;
    let Some(u) = outer.uses().find(|u| u.record().edge == side) else {
        return Ok(None);
    };
    let n = if u.start().id() == at {
        u.prev()
    } else if u.end().id() == at {
        u.next()
    } else {
        return Ok(None);
    };
    let cont = n.record().edge;
    Ok((cont != side).then_some(cont))
}

/// The edge of face `g`'s outer loop that meets its side `side` at vertex `at`, a boundary
/// edge (SolidCraft's `continuing`, with its check that the side runs on into the boundary
/// and not into the face's inside); else [`ExtendUnsupported::Vertex`].
fn continuing(body: &Brep, g: FaceId, side: EdgeId, at: VertexId) -> Result<EdgeId, LocalError> {
    let face = body.face(g).ok_or_else(|| absent(g.into()))?;
    let outer = face.loops().next().ok_or_else(|| absent(g.into()))?;
    let u = outer
        .uses()
        .find(|u| u.record().edge == side)
        .ok_or(ExtendUnsupported::Vertex(at))?;
    let n = if u.start().id() == at {
        u.prev()
    } else if u.end().id() == at {
        u.next()
    } else {
        return Err(ExtendUnsupported::Vertex(at).into());
    };
    let cont = n.record().edge;
    let boundary = body
        .edge(cont)
        .ok_or_else(|| absent(cont.into()))?
        .fins()
        .len()
        == 1;
    if cont == side || !boundary {
        return Err(ExtendUnsupported::Vertex(at).into());
    }
    Ok(cont)
}

/// A surface extension's error, for face `face` grown past its edge `e`.
fn grow_error(err: SurfaceError, face: FaceId, e: EdgeId) -> LocalError {
    match err {
        SurfaceError::SideNotAtFormEnd { .. } => ExtendUnsupported::Continuation(face).into(),
        SurfaceError::BelowLeastStep { .. } => ExtendRefusal::BelowResolution.into(),
        SurfaceError::Across(_) | SurfaceError::AcrossSide(_) | SurfaceError::NotExact { .. } => {
            ExtendUnsupported::NotExact(e).into()
        }
        SurfaceError::NotReached { .. }
        | SurfaceError::WeightVanishes { .. }
        | SurfaceError::OverATurn { .. } => ExtendRefusal::TooFar(e).into(),
        SurfaceError::Nurbs(c) if c.kind() == ErrorKind::Refused => ExtendRefusal::TooFar(e).into(),
        other => LocalError::from(other),
    }
}

/// The corner of box `dom` at the low (`0`) or high (`1`) end of side `side`.
fn box_corner(dom: Extent2d, side: Boundary, end: usize) -> Point2 {
    let (u, v) = (dom.x_interval(), dom.y_interval());
    let pick = |e: Extent1d| if end == 0 { e.min() } else { e.max() };
    match side {
        Boundary::UMin => Point2::new(u.min(), pick(v)),
        Boundary::UMax => Point2::new(u.max(), pick(v)),
        Boundary::VMin => Point2::new(pick(u), v.min()),
        Boundary::VMax => Point2::new(pick(u), v.max()),
    }
}

/// The side of box `dom` of surface `n` that a straight pcurve from `ends[0]` to `ends[1]`
/// runs along within `band` in space (the pin's `grown_side` / `on_edges`, which sample nine
/// points within ten tolerances), and the span of the other parameter it covers, low end
/// first. Decided by an enclosed bound, not samples: the pcurve lies within `δ` in uv of the
/// side over its whole span (it is straight, so its ends' offsets bound it), and the surface
/// moves at most `δ · |S_u|` (or `|S_v|`) across that strip, `|S_u|` enclosed over the strip
/// ([`NurbsSurface::partials_over`]). The nearest side in uv that the bound puts within
/// `band`; `None` for none.
fn box_side(
    n: &NurbsSurface<3>,
    dom: Extent2d,
    ends: [Point2; 2],
    band: f64,
) -> Option<(Boundary, [f64; 2])> {
    let (u, v) = (dom.x_interval(), dom.y_interval());
    let [a, b] = ends;
    let span = |x: f64, y: f64| [x.min(y), x.max(y)];
    let mut best: Option<(f64, Boundary, [f64; 2])> = None;
    for side in Boundary::ALL {
        // The side's fixed parameter, the pcurve's ends there, and the strip's other range.
        let (axis, at, offs, along) = match side {
            Boundary::UMin => (0, u.min(), [a.x, b.x], span(a.y, b.y)),
            Boundary::UMax => (0, u.max(), [a.x, b.x], span(a.y, b.y)),
            Boundary::VMin => (1, v.min(), [a.y, b.y], span(a.x, b.x)),
            Boundary::VMax => (1, v.max(), [a.y, b.y], span(a.x, b.x)),
        };
        let delta = (offs[0] - at).abs().max((offs[1] - at).abs());
        if best.is_some_and(|(d, _, _)| d <= delta) {
            continue;
        }
        if delta > 0.0 {
            let (lo, hi) = (offs[0].min(offs[1]).min(at), offs[0].max(offs[1]).max(at));
            let (across, other) = if axis == 0 { (u, v) } else { (v, u) };
            let strip = Ivl::new(lo.max(across.min()), hi.min(across.max()));
            let wide = Ivl::new(along[0].max(other.min()), along[1].min(other.max()));
            let uv = if axis == 0 {
                [strip, wide]
            } else {
                [wide, strip]
            };
            let Ok(jet) = n.partials_over::<1>(uv, 0, About::Middle) else {
                continue;
            };
            let d = if axis == 0 {
                jet.get(1, 0)
            } else {
                jet.get(0, 1)
            };
            let Some(d) = d else {
                continue;
            };
            let speed = d.iter().map(|c| c.mag() * c.mag()).sum::<f64>().sqrt();
            if speed.is_nan() || delta * speed > band {
                continue;
            }
        }
        best = Some((delta, side, along));
    }
    best.map(|(_, side, along)| (side, along))
}

/// Whether `p` lies on `c` within `tol` (a NURBS curve's foot by a budgeted search).
fn on_curve(
    c: &Curve,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let at = c.invert_within(p, None, budget, stop)?.foot().at;
    Ok(c.point(at).distance(p) <= tol)
}

/// Where a picked edge's end goes.
enum End {
    Moves(Point3),
    Adds(Added),
    Steps(Step),
}

/// Below this sine two axes are taken as parallel.
const SQUARE: f64 = 1.0e-9;

/// Whether `c` is a meridian of the torus (or, with `spine` 0, the sphere) about `fr`'s
/// axis: its plane holds the axis, its centre is `spine` from the axis in the frame's plane
/// and its radius is `tube`, each within `tol`.
fn meridian(fr: &Frame, spine: f64, tube: f64, c: &Circle, tol: f64) -> bool {
    let (o, z) = (fr.origin(), fr.z().as_vec());
    let off = c.frame().origin() - o;
    let h = off.dot(z);
    let ring = (off - z * h).length();
    c.frame().z().as_vec().dot(z).abs() <= SQUARE
        && h.abs() <= tol
        && (ring - spine).abs() <= tol
        && (c.radius().mm() - tube).abs() <= tol
}

/// Why a parallel cannot move as asked.
#[derive(Clone, Copy)]
enum Past {
    /// It would reach the apex, a pole or the axis.
    Centre,
    /// It would turn a whole turn round the tube.
    Wraps,
}

impl Past {
    fn of(self, e: EdgeId) -> LocalError {
        match self {
            Self::Centre => ExtendRefusal::PastCentre(e).into(),
            Self::Wraps => ExtendRefusal::Wraps(e).into(),
        }
    }
}

/// How a ring's parallel went round the tube.
#[derive(Clone, Copy)]
struct Roll {
    /// The axis of the ring's frame.
    axis: Vec3,
    /// The angle about the tube, above nought from the outside to the top, the side the axis
    /// points to.
    by: f64,
}

/// A moved parallel's centre, radius and wall, and a torus's roll about the tube.
type Rolled = (Point3, f64, Surface, Option<Roll>);

/// The circle `c` on the cone, sphere or torus `s`, moved `d` along the surface's meridians
/// the way `o` points at its point `p` (a meridian meets every parallel square, and its arc
/// length is the distance on the surface, so the moved circle is the parallel at geodesic
/// distance `d`): its centre, radius and wall. The wall is a plane square to the axis, or
/// for a torus near its top or bottom a coaxial cylinder, which the meridians cross
/// transversally. On a torus with the angle round the tube too, from the outside up. `None` when
/// `c` is not a parallel of `s` (a torus's meridian, a circle
/// off the cone's or torus's axis): those move by no closed form.
fn parallel(
    s: &Surface,
    c: &Circle,
    p: Point3,
    o: Vec3,
    d: f64,
    tol: f64,
) -> Option<Result<Rolled, Past>> {
    let centre = c.frame().origin();
    let rho = c.radius().mm();
    let along = |fr: &Frame| -> Option<(Vec3, Point3, f64)> {
        let axis = fr.z().as_vec();
        let off = centre - fr.origin();
        let h = off.dot(axis);
        let square = c.frame().z().as_vec().cross(axis).length() <= SQUARE;
        let on_axis = (off - axis * h).length() <= tol;
        (square && on_axis).then_some((axis, fr.origin(), h))
    };
    let flat = |at: Point3, z: Vec3, x: Vec3| Frame::new(at, z, x).map(Plane::new);
    let x = c.frame().x().as_vec();
    let radial = (p - centre) * (1.0 / rho);
    let out = match s {
        Surface::Cone(k) => {
            let (axis, base, h) = along(k.frame())?;
            let slope = k.slope_along_z();
            let speed = (1.0 + slope * slope).sqrt();
            let up = (radial * slope + axis) * (1.0 / speed);
            let dh = if o.dot(up) > 0.0 {
                d / speed
            } else {
                -d / speed
            };
            let r2 = k.radius().mm() + slope * (h + dh);
            if r2 <= tol {
                return Some(Err(Past::Centre));
            }
            let at = base + axis * (h + dh);
            Ok((at, r2, Surface::Plane(flat(at, axis, x)?), None))
        }
        Surface::Sphere(sp) => {
            // Every circle on a sphere is a parallel about the line through its centre.
            let (base, big) = (sp.frame().origin(), sp.radius().mm());
            let n = c.frame().z().as_vec();
            let h = (centre - base).dot(n);
            if ((centre - base) - n * h).length() > tol {
                return None;
            }
            let phi = fmath::atan2(rho, h);
            let down = radial * fmath::cos(phi) - n * fmath::sin(phi);
            let phi2 = if o.dot(down) > 0.0 {
                phi + d / big
            } else {
                phi - d / big
            };
            let r2 = big * fmath::sin(phi2);
            if phi2 <= 0.0 || phi2 >= PI || r2 <= tol {
                return Some(Err(Past::Centre));
            }
            let at = base + n * (big * fmath::cos(phi2));
            Ok((at, r2, Surface::Plane(flat(at, n, x)?), None))
        }
        Surface::Torus(t) => {
            let (axis, base, h) = along(t.frame())?;
            let (big, small) = (t.major().mm(), t.minor().mm());
            if d / small >= TAU {
                return Some(Err(Past::Wraps));
            }
            let w = fmath::atan2(h, rho - big);
            let round = axis * fmath::cos(w) - radial * fmath::sin(w);
            let roll = if o.dot(round) > 0.0 {
                d / small
            } else {
                -d / small
            };
            let w2 = w + roll;
            let (sin, cos) = (fmath::sin(w2), fmath::cos(w2));
            let r2 = big + small * cos;
            if r2 <= tol {
                return Some(Err(Past::Centre));
            }
            let at = base + axis * (small * sin);
            let wall = if cos.abs() >= FRAC_1_SQRT_2 {
                Surface::Plane(flat(at, axis, x)?)
            } else {
                let fr = Frame::new(base, axis, x)?;
                Surface::Cylinder(Cylinder::new(fr, Length::from_mm(r2), Sense::Forward).ok()?)
            };
            Ok((at, r2, wall, Some(Roll { axis, by: roll })))
        }
        _ => return None,
    };
    Some(out)
}

/// Where an edge added at `v` between the neighbour `n` and the picked edge `e` goes in the
/// face's loops, and its sense: it runs from `v` out to the wall.
fn slot(
    body: &Brep,
    face: FaceId,
    n: EdgeId,
    e: EdgeId,
    v: VertexId,
) -> Result<(usize, usize, Sense), LocalError> {
    let f = body.face(face).ok_or_else(|| absent(face.into()))?;
    for (li, lp) in f.loops().enumerate() {
        let uses: Vec<_> = lp.uses().collect();
        let next = uses.iter().cycle().skip(1);
        for (i, (&a, &b)) in uses.iter().zip(next).enumerate() {
            let (ea, eb) = (a.record().edge, b.record().edge);
            if a.end().id() != v || b.start().id() != v {
                continue;
            }
            if ea == n && eb == e {
                return Ok((li, i + 1, Sense::Forward));
            }
            if ea == e && eb == n {
                return Ok((li, i + 1, Sense::Reversed));
            }
        }
    }
    Err(ExtendUnsupported::Vertex(v).into())
}

/// The phase told before a moved face's pcurves are fitted.
const FIT: &str = "extend: fit";

/// The draft of the plan, finished; its fits and the balls' seams are paid from `budget`. `balls` are those
/// of a mated sheet whose seam is laid again, `None` for a sheet grown along itself: a mated ball that is not
/// among them keeps its seam, and is named where the seam then doesn't fit ([`ball_unbounded`]).
fn build(
    body: &Brep,
    plan: &Plan,
    balls: Option<&BTreeMap<FaceId, Lifted>>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, scx_brep::Changes, Vec<Raise>), LocalError> {
    let mut draft = body.edit();
    for (f, surface) in &plan.surfaces {
        let rec = draft.face_mut(*f).ok_or_else(|| absent((*f).into()))?;
        rec.surface = surface.clone();
    }
    for (v, p) in &plan.vertices {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        scx_brep::op::rewrite(&mut rec.accuracy, None);
    }
    for (e, (curve, interval)) in &plan.edges {
        let geom: &mut EdgeGeom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        scx_brep::op::rewrite(&mut geom.accuracy, None);
    }
    // Added edges, last slot first within a loop so earlier positions hold.
    let mut order: Vec<&Added> = plan.added.iter().collect();
    order.sort_by_key(|a| (a.face, a.slot.0, core::cmp::Reverse(a.slot.1)));
    for a in order {
        let from = body
            .vertex(a.at)
            .ok_or_else(|| absent(a.at.into()))?
            .point();
        let legs: Vec<(Point3, Curve, Extent1d, bool)> = if a.legs.is_empty() {
            let line: Curve = Line::through(from, a.to)?.into();
            let unit = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::NoBox)?;
            vec![(a.to, line, unit, false)]
        } else {
            a.legs
                .iter()
                .map(|l| (l.end, l.curve.clone(), l.over, l.back))
                .collect()
        };
        let (li, at, sense) = a.slot;
        let mut prev = a.at;
        for (i, (end, curve, interval, back)) in legs.into_iter().enumerate() {
            let w = draft.add_vertex(VertexRecord::new(end))?;
            let ends = if back { [w, prev] } else { [prev, w] };
            let g = draft.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))?;
            // a curve run from its far end back is used against its own sense; the loop runs
            // the legs outward after the neighbour (each next one after the last), inward
            // before it (each next one before the last)
            let use_sense = if back { sense.reversed() } else { sense };
            let pos = if sense == Sense::Forward { at + i } else { at };
            let placed = draft.edit_face(a.face, |rec| {
                rec.loops.get_mut(li).is_some_and(|lp| {
                    let fits = pos <= lp.uses.len();
                    if fits {
                        lp.uses.insert(
                            pos,
                            EdgeUse::new(g, use_sense, UseGeom::Point(Point2::ORIGIN)),
                        );
                    }
                    fits
                })
            });
            if placed != Some(true) {
                return Err(absent(a.face.into()));
            }
            prev = w;
        }
        let geom = draft
            .edge_mut(a.edge)
            .ok_or_else(|| absent(a.edge.into()))?;
        for end in &mut geom.ends {
            if *end == a.at {
                *end = prev;
            }
        }
    }
    // the balls with a rim through a pole, whose pcurves are fitted
    let mut through = BTreeSet::new();
    let mut loose = BTreeSet::new();
    let (res, stop) = (cx.doc.resolution(), cx.stop);
    for (&g, ball) in balls.into_iter().flatten() {
        let own = &ball.own;
        let meter = &mut Meter::new(budget, stop);
        let laying = ball::read(&draft, &[g], own, res, meter)?.map_err(|why| match why {
            Unlaid::PoleOnRim(edge) => ExtendUnsupported::PoleOnRim(edge),
            Unlaid::Rims | Unlaid::Short(_) => ExtendUnsupported::BallRims(g),
        })?;
        let laid = ball::write(&mut draft, g, own, laying, meter)?;
        loose.extend(laid.loose);
        if laid.fits {
            through.insert(g);
        }
    }
    ball::drop_loose(&mut draft, loose, &mut Meter::new(budget, stop))?;
    let seam_lost = |f: FaceId, why: LocalDefect| ball_unbounded(body, f, balls, why);
    let mut raised = Vec::new();
    for f in &plan.faces {
        if plan.fitted.contains(f) || through.contains(f) {
            cx.trace.event(Event::Phase(FIT));
            cx.stop.check().map_err(|_| LocalError::Stopped)?;
            let fitted = draft
                .write_pcurves_fitting(*f, cx.doc, cx.settings.proofs, budget, cx.stop)
                .map_err(|e| match cx.stop.check() {
                    Err(_) => LocalError::Stopped,
                    Ok(()) => seam_lost(*f, LocalDefect::Pcurves(e)),
                })?;
            raised.extend(fitted.into_iter().filter_map(|u| u.raise));
        } else {
            draft
                .write_pcurves(*f, cx.doc)
                .map_err(|e| seam_lost(*f, LocalDefect::Pcurves(e)))?;
        }
    }
    let (made, changes) = draft.finish(cx.doc).map_err(|u| {
        let on = match &u.cause {
            FinishCause::Geometry(why) => why.face().or_else(|| seam_of(body, why)),
            _ => None,
        };
        let why = LocalDefect::Finish(u.cause);
        match on {
            Some(f) => seam_lost(f, why),
            None => why.into(),
        }
    })?;
    Ok((made, changes, raised))
}

/// Each plane face's loops, read back from the result in the plane's own coordinates, are a
/// region: no two of their segments cross or touch. A curved face of `cut` (one with a neighbour
/// cut back at an inner corner, or a side square to a picked edge) has to be proved one too, where
/// its outline isn't read by its pcurves' boxes ([`uv_boxes_apart`]); any other is as [`check_uv`] says.
fn check_loops(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    cut: &BTreeSet<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), LocalError> {
    for &f in faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let Some(frame) = plane_frame(face) else {
            if !check_uv(body, face)? && cut.contains(&f) {
                // perf: the boxes of the outline's pieces, only for a face refused before
                pay_uses(face, budget, stop)?;
                let zone = body.resolution().zone().mm();
                let read = uv_boxes_apart(face, zone, stop).map_err(|_| LocalError::Stopped)?;
                match read {
                    BoxVerdict::Apart => {}
                    BoxVerdict::Near | BoxVerdict::NearItself => {
                        return Err(ExtendRefusal::Crosses(f).into());
                    }
                    BoxVerdict::Unchecked => return Err(ExtendUnsupported::Unchecked(f).into()),
                }
            }
            continue;
        };
        let tol = body.resolution().xsect().mm();
        let mut loops = plane_region_loops(face, tol).ok_or(ExtendUnsupported::Unchecked(f))?;
        if loops.is_empty() {
            continue;
        }
        let outer = loops.remove(0);
        match face_region(frame, outer, loops, body.resolution()) {
            Ok(_) => {}
            Err(PlanarError::Undecided { .. }) => {
                return Err(ExtendUnsupported::Unchecked(f).into());
            }
            Err(_) => return Err(ExtendRefusal::Crosses(f).into()),
        }
    }
    Ok(())
}

/// A curved face's loops in its uv ([`uv_loops`]: every pcurve straight or a traced cubic, no
/// loop across a seam), checked as a region; any other face is left unchecked here, as
/// before (research 78, `LO8n` as built; traced pcurves since task `CO29b`). Whether it was
/// checked, and is a region.
fn check_uv(body: &Brep, face: scx_brep::Face<'_>) -> Result<bool, LocalError> {
    uv_loops(face, body.resolution().zone().mm()).map_or(Ok(false), |read| {
        uv_holds(face.id(), read, body.resolution())
    })
}

/// [`check_uv`] of face `f`, whose loops read as `read`.
pub(crate) fn uv_holds(f: FaceId, read: UvLoops, res: Resolution) -> Result<bool, LocalError> {
    let UvLoops {
        loops,
        lines,
        kept,
        far,
    } = read;
    if kept {
        return Err(ExtendRefusal::Crosses(f).into());
    }
    let Some(region) = UvLoops::region(loops, far, res) else {
        return Ok(false);
    };
    match region {
        Ok(region) if !region.holds_lines(&lines) => Err(ExtendRefusal::Crosses(f).into()),
        Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) => Err(ExtendRefusal::Crosses(f).into()),
        // No region to hold the lines against.
        Err(_) if !lines.is_empty() => Err(ExtendUnsupported::Unchecked(f).into()),
        other => Ok(other.is_ok()),
    }
}

/// A piece of a mate's section: how far it is from the picked edge's middle, its nearest point, its
/// two ends and the middle of its span, and its curve.
type Near = (f64, [Point3; 4], Curve);

/// The section's `pieces`, the nearest to `mid` (the picked edge's middle, for a mate) first:
/// each by its own nearest point over its span, an analytic piece's foot past its span
/// the nearer end's ([`Curve::foot_within`], row `PF1492`), not its curve's run on past the
/// piece.
fn by_nearness(
    pieces: Vec<scx_ssi::analytic::IntersectionCurve>,
    mid: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Near>, CurveError> {
    let mut out: Vec<Near> = Vec::with_capacity(pieces.len());
    for piece in pieces {
        stop.check()?;
        budget.charge(1)?;
        let inv = piece
            .curve
            .invert_within(mid, Some(&piece.span), budget, stop)?;
        let foot = piece
            .curve
            .foot_within_metered(&piece.span, mid, inv, budget, stop)?;
        let [a, m, b] =
            [piece.span.min(), piece.span.mid(), piece.span.max()].map(|t| piece.curve.point(t));
        out.push((foot.distance, [foot.point, a, m, b], piece.curve));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}

/// Whether another of `pieces` ([`by_nearness`]) is as near as the first, within `tol`, and runs
/// on another curve: its nearest point, its ends or its middle are off the first one's. Two arcs of
/// one circle are one curve.
fn two_as_near(
    pieces: &[Near],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    let Some(((least, _, first), rest)) = pieces.split_first() else {
        return Ok(false);
    };
    for (_, places, _) in rest.iter().take_while(|(dist, ..)| dist - least <= tol) {
        for at in places {
            stop.check()?;
            budget.charge(1)?;
            let on = first.invert_within(*at, None, budget, stop)?;
            if on.foot().distance > tol {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

impl scx_brep::Located for ExtendRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoEdge(c0)
            | Self::Repeated(c0)
            | Self::NotBoundary(c0)
            | Self::PastCentre(c0)
            | Self::Wraps(c0)
            | Self::NeverMeets(c0)
            | Self::Flips(c0)
            | Self::TooFar(c0)
            | Self::Folds(c0)
            | Self::NoSection(c0)
            | Self::TwoAsNear(c0)
            | Self::OnMating(c0)
            | Self::Parts(c0)
            | Self::PickAcross(c0)
            | Self::ReEntrant(c0)
            | Self::CrossesAtCorner(c0)
            | Self::PastEnd(c0)
            | Self::UsedUp(c0)
            | Self::SurfaceEnds { edge: c0, .. }
            | Self::NeighbourEnds { neighbour: c0, .. } => c0.loci(),
            Self::WallsDisagree(c0) => c0.loci(),
            Self::Crosses(c0)
            | Self::Laps(c0)
            | Self::RunsBack(c0)
            | Self::CrossesFace(c0)
            | Self::SeveralUneven(c0)
            | Self::UnevenInSheet(c0) => c0.loci(),
            Self::NoEdges | Self::NotPositive | Self::BelowResolution => Vec::new(),
        }
    }
}

impl scx_brep::Located for ExtendUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Surface(c0)
            | Self::Continuation(c0)
            | Self::RunBackUndecided(c0)
            | Self::Unchecked(c0)
            | Self::CornerSecondPick(c0)
            | Self::CornerShallow(c0)
            | Self::BallRims(c0)
            | Self::BallSeam(c0)
            | Self::CornerStill(c0)
            | Self::CornerUnmet(c0) => c0.loci(),
            Self::NotSide(c0)
            | Self::FlatRunOff(c0)
            | Self::NotExact(c0)
            | Self::Curve(c0)
            | Self::Offset(c0)
            | Self::Neighbour(c0)
            | Self::Kinked(c0)
            | Self::OffSurface(c0)
            | Self::TangentPastCorner(c0)
            | Self::PoleOnRim(c0)
            | Self::Along(c0) => c0.loci(),
            Self::Vertex(c0) => c0.loci(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_ssi::analytic::{Contact, IntersectionCurve};

    use super::*;

    /// Row `PF1492`: the mate takes the section piece nearest the edge's middle by the piece
    /// itself. A line piece far along its line (10 to 20) whose line runs through the middle
    /// is 10 away, farther than a piece 1 away beside it.
    #[test]
    fn the_nearest_piece_is_judged_over_its_span() {
        let piece = |origin: Point3, span: [f64; 2]| {
            IntersectionCurve::new(
                Curve::Line(Line::new(origin, Vec3::X).unwrap()),
                Extent1d::new(span[0], span[1]).unwrap(),
                Contact::Transversal,
            )
        };
        let far = piece(Point3::ORIGIN, [10.0, 20.0]);
        let beside = piece(Point3::new(0.0, 1.0, 0.0), [-1.0, 1.0]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut near = |pieces: Vec<_>| {
            let near = by_nearness(pieces, Point3::ORIGIN, &mut budget, &stop).unwrap();
            let two = two_as_near(&near, 1e-5, &mut budget, &stop).unwrap();
            (near.into_iter().next().map(|(.., c)| c), two)
        };
        let alone = (Some(beside.curve.clone()), false);
        assert_eq!(near(vec![far, beside.clone()]), alone);
        // One as near on the other side: neither, in either order. Two halves of one line are one.
        let across = piece(Point3::new(0.0, -1.0, 0.0), [-1.0, 1.0]);
        assert!(near(vec![across.clone(), beside.clone()]).1);
        assert!(near(vec![beside.clone(), across]).1);
        let y = Point3::new(0.0, 1.0, 0.0);
        let halves = vec![piece(y, [-1.0, 0.0]), piece(y, [0.0, 1.0])];
        assert_eq!(near(halves), alone);
        assert_eq!(near(vec![]), (None, false));
    }

    /// Row `PF6811`, review 1222qS: whether two ends are one place is the same wherever they stand.
    /// The default tolerance is 2e-5; at x = 2^33 a coordinate shows steps of 1.9e-6.
    #[test]
    fn one_place_is_read_the_same_far_from_the_origin() {
        let tol = 2e-5;
        for x in [0.0, 8_589_934_592.0, 17_179_869_184.0] {
            let at = |z: f64| Point3::new(x, 0.0, z);
            for (gap, want) in [(0.0, true), (8e-6, true), (1.99e-5, true), (2.01e-5, false)] {
                let (a, b) = (at(13.0), at(13.0 + gap));
                assert_eq!(one_place(a, b, [a, b], tol), Some(want), "{gap} at {x}");
            }
        }
        // the shorter end stands 1.5e-5 off the longer's curve, 1.5e-5 short of its end along it:
        // too far for one vertex, and too short a rest for an edge
        let (near, far) = (Point3::new(1.5e-5, 0.0, 0.0), Point3::new(0.0, 0.0, 1.5e-5));
        assert_eq!(one_place(near, far, [Point3::ORIGIN, far], tol), None);
    }

    /// Row `PF6811`, review 1222qS: a seam carried on that comes back to where it already ran is no
    /// witness there. The seam runs up the y axis to the origin; its curve goes on round and comes
    /// back down the same line, 1e-6 beside it. A point of the old seam, though on the curve twice
    /// over, is found past the corner only.
    #[test]
    fn a_seam_is_followed_past_its_old_corner_only() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let points = [
            [0.0, -10.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 5.0, 0.0],
            [1e-6, 5.0, 0.0],
            [1e-6, -5.0, 0.0],
        ];
        let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let curve: Curve = scx_nurbs::NurbsCurve::new(knots, points.to_vec(), None)
            .unwrap()
            .into();
        let (was, over) = (
            Extent1d::new(0.0, 1.0).unwrap(),
            Extent1d::new(0.0, 4.0).unwrap(),
        );
        let (o, seam) = (Point3::ORIGIN, (&curve, was));
        let k = Carry::of((&curve, over), seam, true, o, 2e-5, &mut budget, &stop);
        let k = k.unwrap().unwrap();
        // nearest on the old seam (t = 0.6), and 1e-6 off the way back (t = 3.9)
        let t = k.passes(Point3::new(0.0, -4.0, 0.0), 2e-5, &mut budget, &stop);
        assert!((t.unwrap().unwrap() - 3.9).abs() < 1e-3);
        let t = k.passes(Point3::new(0.0, -8.0, 0.0), 2e-5, &mut budget, &stop);
        assert_eq!(t.unwrap(), None, "on the old seam alone");
        // the seam run the other way, its corner at the interval's start
        let back = Extent1d::new(3.0, 4.0).unwrap();
        let (corner, seam) = (Point3::new(1e-6, 5.0, 0.0), (&curve, back));
        let k = Carry::of(
            (&curve, over),
            seam,
            false,
            corner,
            2e-5,
            &mut budget,
            &stop,
        );
        let k = k.unwrap().unwrap();
        let t = k.passes(Point3::new(0.0, -4.0, 0.0), 2e-5, &mut budget, &stop);
        assert!((t.unwrap().unwrap() - 0.6).abs() < 1e-3);
        // a curve that is not at the old corner there is not the seam carried on
        let (off, seam) = (Point3::new(0.0, 1.0, 0.0), (&curve, was));
        let k = Carry::of((&curve, over), seam, true, off, 2e-5, &mut budget, &stop);
        assert!(k.unwrap().is_none());
        // the seam as a line of its own, the curve in another parameter: the corner is its foot,
        // but not where the curve before that foot is longer than the seam (its way back)
        let line: Curve = Line::new(Point3::new(0.0, -10.0, 0.0), Vec3::Y)
            .unwrap()
            .into();
        for (long, at) in [(10.0, Some(1.0)), (8.0, None)] {
            let seam = (&line, Extent1d::new(0.0, long).unwrap());
            let k = Carry::of((&curve, over), seam, true, o, 2e-5, &mut budget, &stop).unwrap();
            assert_eq!(k.map(|k| k.past.min()), at, "a seam {long} long");
        }
        // round a circle the kept end may have moved by whole turns
        let circle = Circle::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward);
        let circle: Curve = circle.unwrap().into();
        let k = Carry::of(
            (&circle, Extent1d::new(TAU - 1.0, TAU + 1.0).unwrap()),
            (&circle, Extent1d::new(-1.0, 0.0).unwrap()),
            true,
            Point3::new(10.0, 0.0, 0.0),
            2e-5,
            &mut budget,
            &stop,
        );
        let k = k.unwrap().unwrap();
        let on = |a: f64| circle.point(a);
        let t = k
            .passes(on(0.5), 2e-5, &mut budget, &stop)
            .unwrap()
            .unwrap();
        assert!((t - TAU - 0.5).abs() < 1e-9);
        assert_eq!(k.passes(on(-0.5), 2e-5, &mut budget, &stop).unwrap(), None);
    }
}
