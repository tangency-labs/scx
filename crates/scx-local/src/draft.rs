// Written for solidcorex. Apache-2.0.
//! The face draft (research 78 LO11): planar, cylindrical and conical faces turned by an angle
//! about their line or circle on a neutral plane, so that the part pulls free along a pull
//! direction, and the body closed around them by [`replace_faces`].
//!
//! Each drafted face's new surface is a closed form, with `n` the face's outward normal, `N`
//! the neutral plane's unit normal, `p` the unit pull and `theta` the angle:
//!
//! - **plane.** The pull must leave the neutral plane (`|p . N| >= PULL_ACROSS_PLANE`).
//!   The hinge is the face's trace on the neutral plane. Its existence is proved in interval
//!   arithmetic (`m = N - n (n . N)` with `m . N` proved positive to [`HINGE_CONDITION`]),
//!   as is the sign of `((n x N) x n) . p`. Orient the unit hinge direction `a` so that
//!   `a x n` leans with the pull. A face holding the pull (`n . p` no more than
//!   rounding) starts from `b = n`, a leaning one from the plane through the hinge that holds
//!   the pull, `b = unit(p x a)` (#96). With `l = a x b` and `sin alpha = l . p`, the new outward
//!   normal is `b cos phi + l sin phi` where `sin phi = sin lean / sin alpha`: its lean to the
//!   pull, `sin lean = n . p`, is `theta` measured from the pull, and the face's own lean plus
//!   `theta` measured from where it stands ([`DraftAngle`], row `PF12203`). A lean steeper than
//!   `alpha`, or of a quarter turn, is [`DraftRefusal::AngleTooSteep`].
//! - **cylinder and cone.** The axis must lie along the pull and cross the neutral plane. With
//!   `Z` the surface's effective axis (frame z times its sense), `s_p = sign(Z . p)` and
//!   `s = +1` for a pin (material on the axis side) or `-1` for a hole, the new half-angle is
//!   `-s_p s theta` measured from the pull and `half - s_p s theta` from where the face stands,
//!   about the circle where the old surface meets the neutral plane:
//!   a pin narrows along the pull and a hole widens. Half-angle 0 is a cylinder; a half-angle
//!   at a quarter turn is [`DraftRefusal::ConeCloses`]. The frame's axes and the sense are
//!   kept, so the drafted surface keeps its source axis to the bit.
//!
//! - **NURBS face swept along the pull** (the side of an extruded spline outline, row
//!   `PF866`, or any net the pull lies in all over, flat or bent: `swept_net` module, row
//!   `PF12574`): the wall each point of its section on the neutral plane sweeps moving along
//!   the outward normal by `-h tan(theta)` at height `h`, a [`scx_surface::DraftWall`] whose
//!   certified net is the new surface (`wall` module). Any other NURBS face is
//!   [`DraftRefusal::NotSweptAlongPull`].
//!
//! **A face with no draft among others** (row `PF3130`, 07 §12 rule 4). A face asked with
//! others that has no drafted surface of its own (the refusals [`DraftRefusal::undrafted`]
//! names: a sphere, a plane across the pull, a hinge too shallow for the angle, a cone that
//! closes, a NURBS wall that folds, ...) is not drafted, and the rest is, as if it had not
//! been asked, the face named by a [`WarningKind::PickNotHonoured`] warning
//! ([`NotHonoured::NotDrafted`]). This is decided from each face and the draft alone before
//! anything is built, each face's surface made once: no draft is tried again without it. It
//! is refused instead, as alone, where every face asked has no draft, and where another asked
//! face that drafts meets it across an edge with no point proved a crease
//! ([`tangent_all_along`] at [`TANGENT_ANGLE`] refutes tangency at one point at least): faces
//! joined smoothly are one wall, and leaving one undrafted would change the others' result.
//! An edge tangent over only part of its length passes as a crease. A budget that ends in that
//! proof is the draft's exhaustion, never the face's refusal (row `PF6291`). Caller errors (a face
//! named twice or not in the body, one with no material side) and what is not built yet stay
//! refusals: a NURBS face not read as a sweep along the pull, and a drafted wall whose net is
//! not fitted, are refused, never left undrafted.
//!
//! A swept wall holds the pull, so its draft is one wherever it is measured from; one drafted
//! before is no such sweep and is refused.
//!
//! Positive `theta` turns every outward normal toward the pull. Spheres and tori are
//! [`DraftRefusal::NotPlaneOrCone`]; a procedural face to be drafted is
//! [`DraftUnsupported::NotAnalytic`]. Its neighbours may be NURBS: [`replace_faces`] traces
//! those sections (`LO3n`).
//!
//! **A whole round wall contracting** (the pin's `contract_complete_cone`): one cylinder or
//! cone face that is its whole wall, between two plane ends, on a pin that the draft
//! narrows below its old surface at one end at least, is the body less the radial sweep
//! between the old and new surfaces, chosen by geometry before the build (`contract`
//! module): a face inside the sweep goes with it.
//!
//! **Break-through.** After [`replace_faces`] (which judges every face that shares a vertex
//! with a drafted face), each other face `g` is checked against each drafted face `D`:
//!
//! 1. where their boxes meet, the intersection of their surfaces over their uv boxes (the
//!    closed form when `g` is analytic; when `g` is NURBS (`LO11n`), the general method's
//!    trace held to the approximation tolerance, as [`replace_faces`] holds its sections) is
//!    cut where it crosses an edge of either face (a curve-surface intersection against the
//!    edge's other face, kept when the point lies on the edge; where that pair is a NURBS
//!    curve on a NURBS surface, the edge's own curve against the pair's other surface
//!    instead) and each piece's middle, each cut and each isolated point is tested against
//!    both faces' regions (`contains_uv`); a point on both is [`DraftRefusal::BreaksThrough`];
//! 2. a vertex of `g` strictly on different sides of `D`'s old and new surfaces (the swept
//!    band) whose foot falls on `D`'s new region is also [`DraftRefusal::BreaksThrough`]: `g`
//!    lies in the material the draft adds or takes away.
//!
//! The refusal names both faces and carries a certified lower bound on the angle at which
//! `D`'s new surface first reaches `g`'s box (`clear`), when one is proved, and, read only
//! once the refusal is certain, the pin's point of `g` in the band with how far it reaches
//! past the new surface ([`CutThrough`]: `g`'s vertices and 17 points along each edge). The pin tested
//! 17 points per edge of every face; the work here is one surface intersection per pair whose
//! boxes meet plus one curve-surface intersection per edge of the two faces.
//!
//! **Walls that meet in a point.** Where the draft turns every round wall round a flat cap into
//! a cone whose pole stands on the cap, to within the resolution, no curve is left for
//! [`replace_faces`] to find: a post is made a cone, a slot shape a ridge, a hole is closed at
//! one end, and the round corners of a block end in points (`apex`). The break-through check
//! reads the result as any other.
//!
//! **A wall passed.** Where [`replace_faces`] does not close the gap (or make a section) at a
//! drafted face and a kept cylinder or cone, such as a notch's wall through the rim, and the
//! new surface is proved, in interval arithmetic, to pass the wall at their corner (no common
//! point on the corner's third face, a plane, and none within `clear` of the corner), the
//! refusal is [`DraftRefusal::MissesWall`], naming both (the pin's #24982). Only a failed
//! replacement is examined, so a draft that builds does no more work.
//!
//! [`replace_faces`]: crate::replace_faces

use core::f64::consts::FRAC_PI_2;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_boolean::BooleanError;
use scx_brep::op::{Cx, Done, NotHonoured, Rad, Report, Undrafted, Warning, WarningKind};
use scx_brep::{
    Brep, EdgeShape, Entity, FaceId, FaceSide, FitCause, PcurveWriteError, RegionId, UvSide,
    VertexId,
};
use scx_curve::{Curve, CurveError};
use scx_make::{Defect, MakeError};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::expansion::{Expansion, difference3, dot3, vec3};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection, IntersectionCurve};
use scx_ssi::general::Implicit;
use scx_ssi::general::axial;
use scx_surface::{
    ApproximateError, Closed, Cone, CurveSurfaceHit, Cylinder, DraftWall, GapError, Plane,
    ProceduralError, Short, Surface, SurfaceError, intersect_curve,
};

use crate::crossing::AtTouch;
use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::motion::TANGENT_ANGLE;
use crate::motion::{AtPlate, Tilt, Tilted, closing_end, stop_named, tilted};
use crate::replace::{
    Known, ReplaceRefusal, ReplaceUnsupported, Trace, Work, absent, loops_hold_read, replace_open,
};
use crate::roof::{Roof, roof_draft, solid_behind};

mod apex;
pub(crate) mod contract;
mod covered;
mod rim;
mod swept_net;
mod wall;

impl scx_brep::Located for CutThrough {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        self.at.loci()
    }
}

impl scx_brep::Located for DraftRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoMaterialSide { face }
            | Self::NotPlaneOrCone { face }
            | Self::PlaneAcrossPull { face }
            | Self::PullInNeutralPlane { face }
            | Self::PlaneParallelToNeutral { face }
            | Self::HingeAlongPull { face }
            | Self::AngleTooSteep { face, .. }
            | Self::AxisNotAlongPull { face }
            | Self::AxisInNeutralPlane { face }
            | Self::NeutralPlanePastApex { face }
            | Self::ConeCloses { face }
            | Self::NotSweptAlongPull { face }
            | Self::WallFolds { face }
            | Self::WallNet { face, .. } => face.loci(),
            Self::BreaksThrough {
                face,
                hole,
                through,
                ..
            } => [face.loci(), hole.loci(), through.loci()].concat(),
            Self::MissesWall {
                face, wall, vertex, ..
            } => [face.loci(), wall.loci(), vertex.loci()].concat(),
            Self::AngleOutOfRange => Vec::new(),
        }
    }
}

impl scx_brep::Located for DraftUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotAnalytic { face }
            | Self::WallUndecided { face }
            | Self::WallNotCertified { face }
            | Self::WallNet { face, .. }
            | Self::RimRebuilt { face } => face.loci(),
            Self::Section { face, other, cause } => {
                [face.loci(), other.loci(), cause.at().loci()].concat()
            }
            Self::EdgeCut { face, other, edge } => {
                [face.loci(), other.loci(), edge.loci()].concat()
            }
            Self::Coincident { face, other } => [face.loci(), other.loci()].concat(),
            Self::Roof { top } => top.loci(),
        }
    }
}

#[cfg(test)]
mod tests;

/// The angle of a draft, radians, and where it is measured from: the same for a flat, a round and
/// a swept face. Positive turns the outward normal toward the pull either way, and on a face that
/// holds the pull the two are one.
///
/// A face's own lean is its outward normal's angle off the plane square to the pull,
/// `sin lean = n . p`. It is what both read and set, also where an oblique neutral plane makes the
/// turn about the hinge a larger angle.
///
/// ```
/// use scx_local::DraftAngle;
/// // A side drafted by 5 degrees before:
/// let three = 3f64.to_radians();
/// let _leans_by_3 = DraftAngle::FromPull(three);
/// let _leans_by_8 = DraftAngle::FromFace(three);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DraftAngle {
    /// The lean the face is to have: one that leans already is set to it, and 0 sets the face
    /// parallel to the pull.
    FromPull(f64),
    /// What the face's lean grows by, from where it stands: two drafts one after the other are one
    /// draft of their sum, and 0 moves nothing.
    FromFace(f64),
}

impl DraftAngle {
    /// The number asked, whatever it is measured from.
    #[must_use]
    pub const fn radians(self) -> f64 {
        match self {
            Self::FromPull(a) | Self::FromFace(a) => a,
        }
    }

    /// Refused where the number asked is not finite or not under a quarter turn.
    fn in_range(self) -> Result<(), DraftRefusal> {
        let a = self.radians();
        if a.is_finite() && a.abs() < FRAC_PI_2 {
            Ok(())
        } else {
            Err(DraftRefusal::AngleOutOfRange)
        }
    }
}

/// The round-off of a direction after a rigid placement.
const ROUND_OFF: f64 = 64.0 * f64::EPSILON;

/// The largest `|n . p|` of a planar face taken to hold the pull where its hinge is not proved.
/// Where it is, every lean past rounding is drafted from, for a zero too; one over this has no
/// break-through bound from the pull.
pub const PLANE_ACROSS_PULL: f64 = 1e-6;
/// The least `|p . N|` of a pull that leaves the neutral plane (and `|Z . N|` of an axis
/// that crosses it).
pub const PULL_ACROSS_PLANE: f64 = 1e-12;
/// The largest `||Z . p| - 1|` of an axis along the pull.
pub const AXIS_ALONG_PULL: f64 = 1e-9;
/// The widest relative enclosure of `m . N` that proves a hinge: `2^-20`.
pub const HINGE_CONDITION: f64 = 1.0 / 1_048_576.0;

/// The result kind of [`draft_faces`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Drafted {}

impl scx_brep::op::NoSkips for Drafted {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// Why a draft was refused. Each names the face.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DraftRefusal {
    /// The angle is not finite or not under a quarter turn.
    AngleOutOfRange,
    /// The face has solid on both sides or neither, so it has no outward normal.
    NoMaterialSide {
        /// The face.
        face: FaceId,
    },
    /// Not a plane, cylinder or cone (a sphere or a torus).
    NotPlaneOrCone {
        /// The face.
        face: FaceId,
    },
    /// The planar face does not hold the pull ([`PLANE_ACROSS_PULL`]) and has no
    /// proved hinge about which to set its angle from the pull.
    PlaneAcrossPull {
        /// The face.
        face: FaceId,
    },
    /// The pull lies in the neutral plane ([`PULL_ACROSS_PLANE`]).
    PullInNeutralPlane {
        /// The face.
        face: FaceId,
    },
    /// The planar face is parallel to the neutral plane, or its hinge is not proved to
    /// [`HINGE_CONDITION`].
    PlaneParallelToNeutral {
        /// The face.
        face: FaceId,
    },
    /// The hinge lies along the pull, so the face leans to neither side of it.
    HingeAlongPull {
        /// The face.
        face: FaceId,
    },
    /// The angle is steeper than the hinge allows: the new normal cannot meet the pull at
    /// `sin theta`.
    AngleTooSteep {
        /// The face.
        face: FaceId,
        /// A certified lower bound on the largest `|angle|` the hinge allows on the side asked,
        /// measured as the one asked, when proved.
        clear: Option<f64>,
    },
    /// The axis of the cylinder or cone is not along the pull ([`AXIS_ALONG_PULL`]).
    AxisNotAlongPull {
        /// The face.
        face: FaceId,
    },
    /// The axis lies in the neutral plane.
    AxisInNeutralPlane {
        /// The face.
        face: FaceId,
    },
    /// The neutral plane meets the cone's axis at its apex (within the resolution) or past it.
    NeutralPlanePastApex {
        /// The face.
        face: FaceId,
    },
    /// The drafted cone's half-angle reaches a quarter turn.
    ConeCloses {
        /// The face.
        face: FaceId,
    },
    /// The pull was not shown to lie in the NURBS face all over, to the zone: it curves or leans along
    /// it, or its net is one the reading does not decide (`swept_net` module). So it has no drafted
    /// wall. A flat or bent wall along the pull is read whatever its degrees.
    NotSweptAlongPull {
        /// The face.
        face: FaceId,
    },
    /// The swept face's drafted wall folds over its heights: the section's offset passes a
    /// radius of curvature on its side.
    WallFolds {
        /// The face.
        face: FaceId,
    },
    /// The swept face's drafted wall has no net the wall's shape allows: a row with no proved
    /// fit (too many spans, or not proved within the aim) or one turning tighter than an edge may
    /// (just short of the wall's fold), or a generator tangent along the pull. The cause is the
    /// wall's own, of kind `Refused` (row `PF2645`).
    WallNet {
        /// The face.
        face: FaceId,
        /// The wall's refusal.
        cause: ProceduralError,
    },
    /// The drafted face's new surface meets `hole`, a face that shares no vertex with it,
    /// inside both faces, or `hole` lies in the band the draft sweeps.
    BreaksThrough {
        /// The drafted face.
        face: FaceId,
        /// The face it breaks into.
        hole: FaceId,
        /// A certified lower bound on the `|angle|`, measured as the one asked, at which the new
        /// surface first reaches `hole`'s box, when proved: every smaller draft keeps clear of
        /// `hole`. None for a face that leans already and is drafted from the pull.
        clear: Option<f64>,
        /// A point of `hole` in the band over `face` and how far it reaches past the new
        /// surface ([`CutThrough`], the pin's `drafted_through`), when one of `hole`'s
        /// vertices or edge points lies there; `None` when the surfaces meet between them.
        through: Option<CutThrough>,
    },
    /// The drafted face's new surface passes `wall`, a kept cylinder or cone it crossed at
    /// `vertex` (a notch through the rim it bounds, passed leaning in or left inside the top
    /// leaning out): the corner there has no image, and `wall` would have to be cut back or
    /// closed (the pin's #24982).
    MissesWall {
        /// The drafted face.
        face: FaceId,
        /// The kept wall.
        wall: FaceId,
        /// Their corner.
        vertex: VertexId,
        /// A certified distance from `vertex`, mm, within which the new surface and `wall`
        /// have no common point.
        clear: f64,
    },
}

/// A point of the face a draft breaks into ([`DraftRefusal::BreaksThrough`]) that lies
/// strictly between the drafted face's old and new surfaces, with its foot on the old surface
/// inside the drafted face (off its edges), and how far past the new surface it lies: the face
/// reaches at least that far into the material the draft adds or takes away. The pin's
/// `DraftedThrough` (solidcore-offset `offset::draft::drafted_through`, #19686), which names a
/// hole's wall near the side by such a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CutThrough {
    /// The point: a vertex of the face, or one of [`THROUGH_POINTS`] points along one of its
    /// edges.
    pub at: Point3,
    /// Its distance past the drafted face's new surface, mm, the deepest of those tried.
    pub depth: f64,
}

/// How many points along each edge of a face a draft breaks into are tried for its
/// [`CutThrough`] (ends included): the pin's `THROUGH_POINTS`.
pub const THROUGH_POINTS: usize = 17;

/// Valid drafts this build cannot do.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DraftUnsupported {
    /// A drafted face is not analytic or NURBS, or a face a drafted face's new surface may
    /// cross is procedural.
    NotAnalytic {
        /// The face.
        face: FaceId,
    },
    /// The fold check of a swept face's drafted wall did not decide within its pieces.
    WallUndecided {
        /// The face.
        face: FaceId,
    },
    /// A swept face's drafted wall's net is not certified within the approximation
    /// tolerance.
    WallNotCertified {
        /// The face.
        face: FaceId,
    },
    /// A swept face's drafted wall's net was not made within its budget or aim (a row of more
    /// spans than are built, a fit that ended past its aim): the cause is the wall's own, of
    /// kind `Unsupported` or `Exhausted` (row `PF2645`).
    WallNet {
        /// The face.
        face: FaceId,
        /// The wall's cause.
        cause: ProceduralError,
    },
    /// The general method's section of the drafted face's new surface with a NURBS face, or
    /// with an analytic face it has no closed form with, did not finish, or its certificate is
    /// looser than the approximation tolerance.
    Section {
        /// The drafted face.
        face: FaceId,
        /// The NURBS face.
        other: FaceId,
        /// Why.
        cause: SsiError,
    },
    /// Where the section of the drafted face and `other` crosses `edge` is a NURBS curve on
    /// a NURBS surface both ways (the section against the edge's other face, and the
    /// edge's curve against the pair's other surface): not built.
    EdgeCut {
        /// The drafted face.
        face: FaceId,
        /// The other face.
        other: FaceId,
        /// The edge.
        edge: scx_brep::EdgeId,
    },
    /// The drafted face's new surface is the other face's surface where their boxes meet.
    Coincident {
        /// The drafted face.
        face: FaceId,
        /// The other face.
        other: FaceId,
    },
    /// A flat drafted past a round bar's far rim (`rim` module docs) rebuilt a body that does
    /// not hold the route's checks: not one solid of one shell, a face that is no image of
    /// the body's, no one face on the new plane facing out, or no one edge of it on the
    /// neutral cap between the old chord's ends (the pin's `ReachUncertified`).
    RimRebuilt {
        /// The drafted face.
        face: FaceId,
    },
    /// The drafted sides of a right prism meet over its floor and consume `top`, but the
    /// roof they make failed its check: a side whose face is not one ring, a corner off its
    /// plane, or faces that do not cover the floor once (`roof` module docs).
    Roof {
        /// The consumed top face.
        top: FaceId,
    },
}

/// `body` with each of `faces` drafted by `angle` (measured from the pull or from where the
/// face stands: [`DraftAngle`]) about its trace on `neutral`, and closed around them by
/// [`replace_faces`] (module docs). A zero from the pull brings a tilted plane or a cone back
/// parallel to it, naming the face with its tilt before in a
/// [`WarningKind::DraftStraightened`] warning (row `PF5888`). With no such face, and with a zero
/// from where the faces stand, it gives the body back as it was, after every face is checked.
///
/// Where the body is a right prism whose drafted sides meet over the floor by its top, the sides
/// run on to their ridges and the top is dropped: the roof (`roof` module docs), chosen from the
/// drafted planes before anything is replaced.
///
/// A face asked with others that has no drafted surface of its own is left as it was and
/// named by a [`WarningKind::PickNotHonoured`] warning ([`NotHonoured::NotDrafted`]), the rest
/// drafted as if it had not been asked, unless every face has none or it meets a face that
/// drafts across an edge with no point proved a crease (module docs, "A face with no draft
/// among others", row `PF3130`).
///
/// One end of a right prism drafted until it reaches the other end is made as the prism clipped
/// by the drafted plane, as [`move_faces`](crate::move_faces) makes a turned one (#741): a
/// [`WarningKind::FaceUsedUp`] warning names each run of walls used up.
/// The top of a block that stands on a plate, drafted below the plate's face, ends at that face and
/// the plate stays whole ([`AtPlate::Stop`]); [`draft_faces_with`] takes the other choice too.
///
/// A closed sheet that records the space it encloses is drafted as that space's solid, and stays a
/// sheet ([`with_sheet_filled`](crate::with_sheet_filled)).
///
/// The work in the report is the clip's, or the reading of round walls that may meet in a point at
/// their cap (one unit a wall and an edge use, more where they do; `apex` module docs), the roof's
/// reading, what [`replace_faces`]' and the break-through check's surface and curve-surface
/// intersections took, and the reading of the new faces' loops. A budget of just that work is
/// enough, and one that runs out is told by the limit given, whichever step it ends in.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`],
/// [`ReplaceRefusal::Repeated`] and [`LocalRefusal::Draft`] ([`DraftRefusal`]) for input the
/// draft does not take (a face with no draft only as above: the first such face's refusal);
/// [`LocalCause::Draft`] ([`DraftUnsupported`]) and
/// [`LocalCause::NoUvBox`] for faces not handled yet, and [`DraftUnsupported::Roof`] for a
/// roof that fails its check; every error of [`replace_faces`];
/// [`LocalError::Stopped`] when the stop flag was set.
///
/// [`replace_faces`]: crate::replace_faces
pub fn draft_faces(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: DraftAngle,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    draft_faces_with(body, faces, neutral, (pull, angle), AtPlate::Stop, cx)
}

/// [`draft_faces`] by `angle` along `pull`, the flat top of a block that is drafted below the face of
/// the plate it stands on going on from there as `at` says ([`AtPlate`]).
///
/// # Errors
///
/// As [`draft_faces`], and [`MoveUnsupported::StopAtPlate`](crate::MoveUnsupported::StopAtPlate)
/// where stopping at the plate is not made.
pub fn draft_faces_with(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    (pull, angle): (UnitVec3, DraftAngle),
    at: AtPlate,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    let (mut budget, short) = (cx.budget(), cx.scratch.overruns());
    let made = cx.metered(&mut budget, |cx| {
        crate::with_sheet_filled(body, cx, core::convert::identity, |body, cx| {
            drafted(body, faces, neutral, (pull, angle, at), cx)
        })
    });
    let done = match made {
        // A step is given what those before it left, and names that.
        Err(e) if cx.scratch.overruns() > short => return Err(of_limit(e, budget.limit())),
        made => made?,
    };
    // What it reports past what it charged is settled once: the limit that is enough is the work told.
    let extra = done.report.work.saturating_sub(budget.used());
    cx.scratch.note_charged(extra);
    if let Err(e) = budget.charge(extra) {
        cx.scratch.note_unreported(budget.used());
        return Err(CurveError::Exhausted(e).into());
    }
    Ok(done)
}

/// The error of a step on what was left of an operation's budget, as the operation's: what runs out
/// of that ran out of `given`.
///
/// These are the causes with a limit that a draft's steps raise, and a replacement's and a move's
/// ([`crate::told`]). Others with one do not come here: a
/// short charge in a section is [`CurveError::Exhausted`] before it is a refusal, one under
/// [`LocalDefect::Cap`] or [`LocalDefect::Extension`] is passed on as itself, a
/// [`BooleanError`] has it in no other variant, [`LocalDefect::Finish`] has one from
/// `Draft::finish_within` alone, which nothing here calls, and [`LocalDefect::Image`],
/// [`LocalDefect::Editable`] and [`LocalError::Stitch`] are of edits of nets, of sheets and of fans.
/// Of the makers' errors, those of sweeps, lofts and threads are none of a draft's tools.
pub(crate) fn of_limit(mut e: LocalError, given: u64) -> LocalError {
    match &mut e {
        LocalError::Boolean(BooleanError::Exhausted { limit })
        | LocalError::Defect(
            LocalDefect::Query(BodyqError::Exhausted { limit })
            | LocalDefect::Tangency(BodyqError::Exhausted { limit })
            | LocalDefect::Corner(BodyqError::Exhausted { limit })
            | LocalDefect::Curve(CurveError::Exhausted(Exhausted { limit }))
            | LocalDefect::Surface(SurfaceError::Exhausted(Exhausted { limit }))
            | LocalDefect::Make(MakeError::Defect(
                Defect::Curve(CurveError::Exhausted(Exhausted { limit }))
                | Defect::Surface(SurfaceError::Exhausted(Exhausted { limit })),
            ))
            | LocalDefect::Pcurves(
                PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(Exhausted { limit }),
                    ..
                }
                | PcurveWriteError::Gap {
                    cause:
                        GapError::Undecided {
                            why: Short::Exhausted(Exhausted { limit }),
                            ..
                        },
                    ..
                },
            ),
        )
        | LocalError::Unsupported(LocalCause::Draft(DraftUnsupported::WallNet {
            cause: ProceduralError::Fit(ApproximateError::Exhausted(Exhausted { limit })),
            ..
        })) => *limit = given,
        _ => {}
    }
    e
}

/// [`draft_faces_with`] of a body that says where its material is.
fn drafted(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    (pull, angle, at): (UnitVec3, DraftAngle, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    angle.in_range()?;
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let draft = Pull {
        normal: neutral.frame().z().as_vec(),
        origin: neutral.frame().origin(),
        dir: pull.as_vec(),
        angle,
        tol: body.resolution().xsect().mm(),
    };
    let mut budget = cx.budget();
    let read = picked(body, faces, &draft, &mut budget, cx.stop).and_then(|(each, warnings)| {
        let kept: Vec<FaceId> = each.iter().map(|(f, _)| *f).collect();
        // Every crease before any net is fitted.
        let past = each
            .iter()
            .filter(|(_, s)| matches!(s, Stated::Wall(_)))
            .map(|&(f, _)| {
                Ok((
                    f,
                    wall::past_creases(body, f, &draft, &mut budget, cx.stop)?,
                ))
            })
            .collect::<Result<_, LocalError>>()?;
        let made = made_each(body, each, &draft, &past, (&mut budget, cx.stop))?;
        Ok((made, kept, warnings))
    });
    // What the picks and the creases cost is charged however the draft ends, and the rest is
    // built on what is left.
    let spent = budget.used();
    cx.scratch.note_charged(spent);
    let done = read.and_then(|(made, kept, warnings)| {
        let done = cx.metered(&mut budget, |cx| {
            draft_made(body, &kept, made, (neutral, pull, angle, at), &draft, cx)
        })?;
        Ok((done, warnings))
    });
    if done.is_err() {
        cx.scratch.note_unreported(spent);
    }
    let (mut done, unhonoured) = done?;
    done.report.work = done.report.work.saturating_add(spent);
    if !unhonoured.is_empty() {
        let warnings = &mut done.report.warnings;
        warnings.extend(unhonoured);
        warnings.sort();
        warnings.dedup();
    }
    Ok(done)
}

/// Which faces asked of [`draft_faces`] it drafts, and a warning naming each it does not
/// (module docs, "A face with no draft among others").
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct DraftPicks {
    /// The faces drafted, in the order asked.
    pub kept: Vec<FaceId>,
    /// A [`WarningKind::PickNotHonoured`] warning, [`NotHonoured::NotDrafted`], on each face
    /// asked that is not drafted, and a [`WarningKind::DraftStraightened`] warning on each
    /// tilted plane or cone a zero angle from the pull sets parallel to it.
    pub warnings: Vec<Warning>,
}

/// The faces of `faces` [`draft_faces`] drafts with the same arguments, and the warnings it
/// gives for the rest, decided before anything is built: for a caller that drafts with more
/// around it (`scx_offset`'s draft, whose blends follow) and must read the same picks. No
/// drafted wall's net is fitted here, only its fold checked: a refusal of the fit alone is the
/// whole draft's, met when [`draft_faces`] makes the faces kept.
///
/// # Errors
///
/// [`draft_faces`]' refusals of its input ([`LocalRefusal::OtherDocument`],
/// [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`], [`ReplaceRefusal::Repeated`],
/// [`LocalRefusal::Draft`]) and [`LocalCause::Draft`] for a face not handled yet, but those
/// of a drafted wall's net fit; [`LocalError::Stopped`] when the stop flag was set.
pub fn draft_picks(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: DraftAngle,
    cx: &mut Cx<'_>,
) -> Result<DraftPicks, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    angle.in_range()?;
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let draft = Pull {
        normal: neutral.frame().z().as_vec(),
        origin: neutral.frame().origin(),
        dir: pull.as_vec(),
        angle,
        tol: body.resolution().xsect().mm(),
    };
    let mut budget = cx.budget();
    let read = picked(body, faces, &draft, &mut budget, cx.stop);
    cx.scratch.note_charged(budget.used());
    // No report carries it, whether or not the picks are taken.
    cx.scratch.note_unreported(budget.used());
    let (each, warnings) = read?;
    Ok(DraftPicks {
        kept: each.into_iter().map(|(f, _)| f).collect(),
        warnings,
    })
}

/// [`draft_faces`] of the faces `faces`, each of which drafts, onto `made` (their new
/// surfaces, moves, leans and fits).
fn draft_made(
    body: &Brep,
    faces: &[FaceId],
    made: Made,
    (neutral, pull, angle, at): (&Plane, UnitVec3, DraftAngle, AtPlate),
    draft: &Pull,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    let zero = angle.radians() == 0.0;
    if zero
        && !made
            .1
            .iter()
            .any(|(_, mv)| matches!(mv, Move::Tilted { .. }))
    {
        let (same, changes) = body
            .edit()
            .finish(cx.doc)
            .map_err(|u| LocalDefect::Finish(u.cause))?;
        return Ok(Done::new(same, changes, Report::empty(0)));
    }
    let mut budget = cx.budget();
    let mut stopping = None;
    let ended = if zero {
        None
    } else if let Some(done) = closing_end(body, &made.0, cx, &mut budget)? {
        Some(done)
    } else {
        let carried = budget.used();
        let ended = tilted(body, &made.0, (Tilt::Draft, at), cx, &mut budget);
        match ended.inspect_err(|_| cx.scratch.note_unreported(carried))? {
            Tilted::Made(done) => Some(*done),
            Tilted::Stopping(face) => {
                stopping = Some(face);
                None
            }
            Tilted::Plain => None,
        }
    };
    if let Some(done) = ended {
        return Ok(done
            .say_used_up(body, faces, || {
                cx.stop.check().map_err(|_| LocalError::Stopped)
            })?
            .kind());
    }
    let read = budget.used();
    if read == 0 {
        let made = draft_around(body, faces, made, (neutral, pull, angle, at), draft, cx);
        return stop_named(made, stopping);
    }
    // What the reading cost comes off the next method's budget and goes into its report.
    let mut drafted = cx.metered(&mut budget, |cx| {
        let made = draft_around(body, faces, made, (neutral, pull, angle, at), draft, cx);
        stop_named(made, stopping)
    });
    if let Ok(done) = &mut drafted {
        done.report.work = done.report.work.saturating_add(read);
    } else {
        cx.scratch.note_unreported(read);
    }
    drafted
}

/// [`draft_made`] of a draft that ends no prism on its other end.
fn draft_around(
    body: &Brep,
    faces: &[FaceId],
    made: Made,
    (neutral, pull, angle, at): (&Plane, UnitVec3, DraftAngle, AtPlate),
    draft: &Pull,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    let (with, moves, leans, fits) = made;
    // A flat on a round bar drafted past the bar's far rim: the bar made whole and cut by the
    // drafted plane (`rim`).
    if let Some(r) = rim::choose(body, &with)? {
        return rim::build(body, &r, cx);
    }
    // Round walls that meet in a point at their cap (`apex`). The reading is charged whether or
    // not they do, and what is built is built on what it left.
    let mut budget = cx.budget();
    let mut read = apex::Reading {
        budget: &mut budget,
        stop: cx.stop,
    };
    let end = apex::closing(body, &with, draft, &mut read);
    let spent = budget.used();
    cx.scratch.note_charged(spent);
    let made = (with, moves, leans, fits);
    let done = end.and_then(|end| {
        cx.metered(&mut budget, |cx| match end {
            Some(end) => draft_closed(body, &end, cx),
            None => draft_open(body, faces, made, (neutral, pull, angle, at), draft, cx),
        })
    });
    if done.is_err() {
        cx.scratch.note_unreported(spent);
    }
    let mut done = done?;
    done.report.work = done.report.work.saturating_add(spent);
    Ok(done)
}

/// The body closed as `end` says. On the way the walls may sweep over a face they do not touch: a
/// pin in the hole they close, a void or a blind hole in the post.
fn draft_closed(
    body: &Brep,
    end: &apex::Closing,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    let mut done = end.build(body, cx)?;
    let checked = break_through(
        body,
        &done.body,
        &end.moves,
        end.angle,
        (&[], end.met()),
        cx,
    )?;
    done.report.work = done.report.work.saturating_add(checked);
    Ok(done)
}

/// [`draft_made`] where the walls do not close the body at a cap.
fn draft_open(
    body: &Brep,
    faces: &[FaceId],
    (with, moves, leans, fits): Made,
    (neutral, pull, angle, at): (&Plane, UnitVec3, DraftAngle, AtPlate),
    draft: &Pull,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    // A whole round wall contracting: the body less its radial sweep (`contract`).
    if let Some(c) = contract::choose(body, &with)? {
        return contract::build(body, &c, cx);
    }
    // A recess through a drafted face's rim that the draft leans out past closes into a
    // pocket: the draft made without it, the pocket cut after (`covered`).
    let recesses = covered::choose(body, &with);
    if !recesses.is_empty() {
        return covered::build(body, &recesses, faces, cx, |b, cx| {
            draft_faces_with(b, faces, neutral, (pull, angle), at, cx)
        });
    }
    // The sides of a right prism may meet and consume its top: the roof route (`roof` module
    // docs), decided from the drafted planes, each lump's sides by themselves. The roofs are
    // built first and the lumps whose tops stay are drafted on the body they leave.
    // perf: every draft of a prism whose top stays pays one reading of the front, each corner
    // against its neighbours and each reflex corner against every side; beside a lump that
    // is roofed it is read once more.
    // All of it is on one balance, and so is what is drafted after it.
    let mut budget = cx.budget();
    let looked = roofs(body, &with, neutral, pull, &mut budget, cx);
    let spent = budget.used();
    cx.scratch.note_charged(spent);
    let (roofed, under) = looked.inspect_err(|_| cx.scratch.note_unreported(spent))?;
    if roofed.is_none() && spent == 0 {
        return draft_standing(body, (with, moves, leans, fits), angle, draft, cx);
    }
    let left = |f: FaceId| !under.contains(&f);
    let rest: Vec<FaceId> = faces.iter().copied().filter(|&f| left(f)).collect();
    let roofed = match roofed {
        Some(mut done) if rest.is_empty() => {
            done.report.work = spent;
            return Ok(done);
        }
        roofed => roofed,
    };
    let next = cx.metered(&mut budget, |cx| match &roofed {
        Some(done) => {
            let made = (
                with.into_iter().filter(|w| left(w.0)).collect(),
                moves.into_iter().filter(|m| left(m.0)).collect(),
                leans.into_iter().filter(|l| left(l.0)).collect(),
                fits.into_iter().filter(|f| left(f.0)).collect(),
            );
            let how = (neutral, pull, angle, at);
            draft_made(&done.body, &rest, made, how, draft, cx)
        }
        None => draft_standing(body, (with, moves, leans, fits), angle, draft, cx),
    });
    let next = next.inspect_err(|_| cx.scratch.note_unreported(spent))?;
    // What it reports past what it charged is settled once.
    let said = next.report.work;
    let extra = said.saturating_sub(budget.used() - spent);
    cx.scratch.note_charged(extra);
    if let Err(e) = budget.charge(extra) {
        cx.scratch.note_unreported(budget.used());
        return Err(CurveError::Exhausted(e).into());
    }
    let mut done = match roofed {
        Some(roofed) => roofed.then(next),
        None => next,
    };
    done.report.work = spent.saturating_add(said);
    Ok(done)
}

/// The roofs over the lumps of `body` whose walls meet, one after the other on `budget`, and the drafted
/// faces under them.
///
/// # Errors
///
/// Those of [`roof_draft`].
fn roofs(
    body: &Brep,
    with: &[(FaceId, Surface)],
    neutral: &Plane,
    pull: UnitVec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Option<Done<Drafted>>, BTreeSet<FaceId>), LocalError> {
    let mut roofed: Option<Done<Drafted>> = None;
    let mut under: BTreeSet<FaceId> = BTreeSet::new();
    for sides in by_lump(body, with).values() {
        let on = roofed.as_ref().map_or(body, |done| &done.body);
        if let Roof::Built(roof) = roof_draft(on, sides, neutral, pull, budget, cx)? {
            under.extend(sides.iter().map(|w| w.0));
            roofed = Some(match roofed.take() {
                Some(done) => done.then(*roof),
                None => *roof,
            });
        }
    }
    Ok((roofed, under))
}

/// [`draft_open`] of walls that all leave their tops standing.
fn draft_standing(
    body: &Brep,
    (with, moves, leans, fits): Made,
    angle: DraftAngle,
    draft: &Pull,
    cx: &mut Cx<'_>,
) -> Result<Done<Drafted>, LocalError> {
    // Drafted faces sharing a smooth ruling have no transverse section there: give
    // the common line (`wall`).
    let known = Known {
        given: wall::given_edges(body, &leans, draft),
        fits,
        ..Known::default()
    };
    let (replaced, mut met) = match replace_open(body, &with, known, cx) {
        Err(e) => {
            return Err(passed_wall(body, &with, &e)?.map_or(e, |m| DraftRefusal::from(m).into()));
        }
        Ok(r) => r,
    };
    // A face whose loops now cross is rebuilt from the stretches that bound it, the pin's
    // `resolve_crossing_loops` on its offset faces (`crossing` module docs), before the
    // checks read the body.
    // Where it makes no body, its reading is work no report carries, till this one does.
    let since = cx.scratch.unreported();
    let (rebuilt, crossed) =
        crate::crossing::resolved(&replaced.body, &met.faces, &BTreeSet::new(), cx)?;
    let looked = cx.scratch.unreported().saturating_sub(since);
    let (replaced, caps) = match rebuilt {
        Some(r) => {
            met.cut.clear();
            // The faces rebuilt: their surfaces cap the band the drafted faces sweep.
            let caps: Vec<Surface> = crossed
                .iter()
                .filter(|&&f| !crate::crossing::loops_cross(&r.body, f))
                .filter_map(|&f| r.body.face(f).map(|x| x.surface().clone()))
                .collect();
            let changes = replaced.changes.then(r.changes, &r.body, |o| o);
            let work = replaced.report.work.saturating_add(r.report.work);
            (Done::new(r.body, changes, Report::empty(work)), caps)
        }
        None => (replaced, Vec::new()),
    };
    // A curved face whose one loop now crosses itself (a boss's wall whose foot, carried
    // across by a drafted side, passes its own end rim) is rebuilt as by `replace_faces`
    // (PF1998); one of a kind not rebuilt is refused by `loops_hold` below.
    // perf: a face found crossing itself pays the meetings of each pair of its edges and one
    // section; the uv loops read here are taken by loops_hold where nothing was rebuilt.
    // What the loops' checks here and below read is noted in the scratch alone.
    let noted = cx.scratch.charged();
    let (replaced, found) = crate::replace::themselves_resolved(replaced, &mut met, cx)?;
    // It reads boxes in uv before `loops_hold` below judges the loops: a flat face with none, having
    // lost its outer loop, is named as that here.
    let checked = break_through(
        body,
        &replaced.body,
        &moves,
        angle.radians(),
        (&caps, None),
        cx,
    )
    .map_err(|e| crate::replace::no_box(body, &replaced.body, e, cx.stop))?;
    // A break-through names the face and the hole; any other crossing of the faces' loops
    // is the replacement's own refusal.
    loops_hold_read(
        body,
        &replaced.body,
        &met.faces,
        (&found.read, &met.cut),
        cx,
    )?;
    let read = cx.scratch.charged().saturating_sub(noted);
    // Taken back only now: a check that refuses leaves it told as it was.
    let lost = cx.scratch.unreported();
    cx.scratch.take_unreported(lost.saturating_sub(looked));
    // The replacement says how many meetings it made, and not all that they took.
    let work = [met.untold, looked, read, checked]
        .iter()
        .fold(replaced.report.work, |w, &more| w.saturating_add(more));
    Ok(Done::new(
        replaced.body,
        replaced.changes,
        Report::empty(work),
    ))
}

/// `with` by the lump each face bounds, those of no one lump together.
fn by_lump(
    body: &Brep,
    with: &[(FaceId, Surface)],
) -> BTreeMap<Option<RegionId>, Vec<(FaceId, Surface)>> {
    let mut lumps: BTreeMap<_, Vec<_>> = BTreeMap::new();
    for (f, s) in with {
        let lump = solid_behind(body, *f);
        lumps.entry(lump).or_default().push((*f, s.clone()));
    }
    lumps
}

/// The drafted faces' new surfaces, their moves for the break-through bound, the leans of the
/// drafted walls and rounds, and the certified fit accuracies of the drafted walls' nets (row
/// `PF2557`).
type Made = (
    Vec<(FaceId, Surface)>,
    Vec<(FaceId, Move)>,
    BTreeMap<FaceId, wall::Lean>,
    BTreeMap<FaceId, Accuracy>,
);

/// A face asked that has no drafted surface: its refusal asked alone, and why.
type NoDraft = (FaceId, DraftRefusal, Undrafted);

/// A face that drafts, as stated from the face and the draft alone: nothing is fitted and no
/// face beside it is read.
enum Stated {
    /// Its new surface and how it moved, with its rulings' lean where it has one.
    Moved(Box<(Surface, Move, Option<wall::Lean>)>),
    /// A drafted wall, its fold checked: its net is fitted once it is continued past its
    /// creases ([`made_each`]).
    Wall(Box<(DraftWall, wall::Lean)>),
}

/// The faces that draft, in the order asked.
type Kept = Vec<(FaceId, Stated)>;

/// The faces that draft and those with no draft.
type Picked = (Kept, Vec<NoDraft>);

/// Each of `faces` under the draft `draft`, each decided once from the face and the draft
/// alone; caller errors (a face not of the body or asked twice, looked for in all of them
/// first) and faces not handled yet are refused at once.
fn stated_each(
    body: &Brep,
    faces: &[FaceId],
    draft: &Pull,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Picked, LocalError> {
    let mut seen = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(LocalRefusal::NoFace(f).into());
        }
        if !seen.insert(f) {
            return Err(ReplaceRefusal::Repeated { face: f }.into());
        }
    }
    let mut kept = Vec::with_capacity(faces.len());
    let mut not = Vec::new();
    for &f in faces {
        let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        let out = out_sign(body, f)?;
        // The face's own draft, or the refusal that says it has none (`undrafted`); any other
        // refusal is the whole draft's.
        let none = |r: DraftRefusal| match r.undrafted() {
            Some(why) => Ok(Err((f, r, why))),
            None => Err(LocalError::from(r)),
        };
        let made = match face.surface() {
            Surface::Plane(p) => match plane_draft(p, out, draft, f) {
                Ok((s, mv)) => {
                    let lean = match &s {
                        Surface::Plane(q) => wall::Lean::plane(
                            q.frame().x().as_vec(),
                            q.frame().z().as_vec(),
                            draft.dir,
                        ),
                        _ => None,
                    };
                    Ok(Ok(Stated::Moved(Box::new((s, mv, lean)))))
                }
                Err(r) => none(r),
            },
            Surface::Cylinder(c) => {
                let axial = Axial {
                    frame: *c.frame(),
                    radius: c.radius().mm(),
                    half: 0.0,
                    sense: c.sense(),
                };
                match cone_draft(&axial, out, draft, f) {
                    Ok(m) => Ok(Ok(round_lean(m))),
                    Err(r) => none(r),
                }
            }
            Surface::Cone(c) => {
                let axial = Axial {
                    frame: *c.frame(),
                    radius: c.radius().mm(),
                    half: c.half_angle(),
                    sense: c.sense(),
                };
                match cone_draft(&axial, out, draft, f) {
                    Ok(m) => Ok(Ok(round_lean(m))),
                    Err(r) => none(r),
                }
            }
            Surface::Sphere(_) | Surface::Torus(_) => {
                none(DraftRefusal::NotPlaneOrCone { face: f })
            }
            Surface::Nurbs(n) => {
                let read = (body.resolution(), &mut *budget, stop);
                match wall::wall_checked(n, out, draft, f, &[], read) {
                    Ok(wall) => Ok(Ok(Stated::Wall(Box::new(wall)))),
                    Err(LocalError::Refused(LocalRefusal::Draft(r))) => none(r),
                    Err(e) => Err(e),
                }
            }
            _ => Err(DraftUnsupported::NotAnalytic { face: f }.into()),
        }?;
        match made {
            // A zero from where it stands keeps the face's own surface, to the bit.
            Ok(_) if draft.angle == DraftAngle::FromFace(0.0) => {
                let own = (face.surface().clone(), Move::Still, None);
                kept.push((f, Stated::Moved(Box::new(own))));
            }
            Ok(m) => kept.push((f, m)),
            Err(n) => not.push(n),
        }
    }
    Ok((kept, not))
}

/// The new surfaces of the faces that draft ([`stated_each`]): a drafted wall is continued past
/// its creases by `past` ([`wall::past_creases`]) and its net fitted. A refusal here is the
/// whole draft's: what the continuation adds is straight and never folds, so whether the face
/// drafts did not depend on it.
fn made_each(
    body: &Brep,
    stated: Kept,
    draft: &Pull,
    past: &BTreeMap<FaceId, wall::Past>,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Made, LocalError> {
    let mut with = Vec::with_capacity(stated.len());
    let mut moves = Vec::with_capacity(stated.len());
    let mut leans = BTreeMap::new();
    let mut fits = BTreeMap::new();
    for (f, s) in stated {
        let (surface, mv, lean) = match s {
            Stated::Moved(own) => *own,
            Stated::Wall(own) => {
                let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
                let past = past.get(&f).map_or(&[][..], Vec::as_slice);
                let (wall, lean) = match face.surface() {
                    // perf: a wall with a crease is stated, its fold checked, once more, over
                    // the continued section.
                    Surface::Nurbs(n) if !past.is_empty() => {
                        let out = out_sign(body, f)?;
                        let read = (body.resolution(), &mut *budget, stop);
                        wall::wall_checked(n, out, draft, f, past, read)?
                    }
                    _ => *own,
                };
                let (surface, fit) = wall::wall_net(wall, f)?;
                if let Some(fit) = fit {
                    fits.insert(f, fit);
                }
                (surface, Move::Wall, Some(lean))
            }
        };
        if let Some(lean) = lean {
            leans.insert(f, lean);
        }
        with.push((f, surface));
        moves.push((f, mv));
    }
    Ok((with, moves, leans, fits))
}

/// [`stated_each`], with the faces that have no draft left out and each named by a warning
/// (module docs, "A face with no draft among others"); refused, as alone, by the first face
/// asked with no draft where none drafts or where it meets a face that drafts across an edge
/// with no point proved a crease; [`CurveError::Exhausted`] where the budget ends in that
/// proof, and [`LocalDefect::Tangency`] where it fails on a valid body.
fn picked(
    body: &Brep,
    faces: &[FaceId],
    draft: &Pull,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Kept, Vec<Warning>), LocalError> {
    let (kept, not) = stated_each(body, faces, draft, budget, stop)?;
    let mut warnings = straightened(&kept, draft.angle);
    let Some(&(_, first, _)) = not.first() else {
        return Ok((kept, warnings));
    };
    if kept.is_empty() {
        return Err(first.into());
    }
    let drafts: BTreeSet<FaceId> = kept.iter().map(|(f, _)| *f).collect();
    warnings.reserve(not.len());
    for (f, refusal, why) in not {
        let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        let edges: BTreeSet<scx_brep::EdgeId> = face.uses().map(|u| u.edge().id()).collect();
        for e in edges {
            let beside = body
                .edge(e)
                .is_some_and(|edge| edge.fins().any(|x| x.face != f && drafts.contains(&x.face)));
            if !beside {
                continue;
            }
            // perf: one tangency proof per edge between a face with no draft and a face that
            // drafts, only where some face asked has no draft (row `PF3130`).
            // A crease is read where the faces' angle is refuted below `TANGENT_ANGLE` at one
            // point of the edge (`NotTangent`); an edge tangent over only part of its length
            // passes as one.
            match tangent_all_along(body, e, TANGENT_ANGLE, budget, stop) {
                Ok(Tangency::NotTangent { .. }) => {}
                // Tangent, or undecided (at the asked angle to rounding, or a face the proof
                // cannot read yet): not read as a crease, so one wall, refused as the face alone.
                Ok(Tangency::Tangent { .. } | Tangency::Undecided { .. })
                | Err(BodyqError::Unsupported(_)) => {
                    return Err(refusal.into());
                }
                // a short charge is the draft's exhaustion, and says nothing of the face (PF6291)
                Err(BodyqError::Exhausted { limit }) => {
                    return Err(CurveError::Exhausted(Exhausted { limit }).into());
                }
                Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
                Err(other) => return Err(LocalDefect::Tangency(other).into()),
            }
        }
        warnings.push(Warning {
            entity: Entity::Face(f),
            kind: WarningKind::PickNotHonoured {
                why: NotHonoured::NotDrafted { why },
            },
        });
    }
    Ok((kept, warnings))
}

/// A [`WarningKind::DraftStraightened`] warning on each already tilted plane or cone among
/// `stated` that a zero `angle` from the pull sets parallel to it (row `PF5888`): the zero read
/// as upright is an assumption made for the user, so the face is named with its tilt before. None at any
/// other angle, none for a zero from where the faces stand, nor on a face that already holds
/// the pull.
fn straightened(stated: &[(FaceId, Stated)], angle: DraftAngle) -> Vec<Warning> {
    if angle.radians() != 0.0 {
        return Vec::new();
    }
    stated
        .iter()
        .filter_map(|(f, s)| {
            let Stated::Moved(own) = s else {
                return None;
            };
            let Move::Tilted { tilt } = own.1 else {
                return None;
            };
            Some(Warning {
                entity: Entity::Face(*f),
                kind: WarningKind::DraftStraightened {
                    tilt: Rad::new(tilt),
                },
            })
        })
        .collect()
}

/// The new surface of each of `faces` under the draft [`draft_faces`] makes with the same
/// arguments, in the order asked: what each drafted face moves onto, before the body is
/// closed around them. A drafted wall is given over the face's own section, not continued past
/// its creases as [`draft_faces`] continues it to meet the faces beside it.
///
/// # Errors
///
/// [`draft_faces`]' refusals of its input ([`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`],
/// [`ReplaceRefusal::Repeated`], [`LocalRefusal::Draft`]) and [`LocalCause::Draft`] for a face
/// not handled yet. A face with no drafted surface is refused here, never left out: read
/// [`draft_picks`] first for the faces [`draft_faces`] drafts.
pub fn draft_surfaces(
    body: &Brep,
    faces: &[FaceId],
    neutral: &Plane,
    pull: UnitVec3,
    angle: DraftAngle,
) -> Result<Vec<(FaceId, Surface)>, LocalError> {
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    angle.in_range()?;
    let draft = Pull {
        normal: neutral.frame().z().as_vec(),
        origin: neutral.frame().origin(),
        dir: pull.as_vec(),
        angle,
        tol: body.resolution().xsect().mm(),
    };
    // It has no budget and no stop to read a net on, as it has none to fit one on.
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (stated, not) = stated_each(body, faces, &draft, &mut budget, &stop)?;
    match not.first() {
        Some(&(_, refusal, _)) => Err(refusal.into()),
        None => Ok(made_each(body, stated, &draft, &BTreeMap::new(), (&mut budget, &stop))?.0),
    }
}

/// A drafted cylinder or cone, stated with its lean for the edges beside a drafted wall
/// (`wall`).
fn round_lean((surface, mv): (Surface, Move)) -> Stated {
    let lean = match &surface {
        Surface::Cylinder(c) => Some((*c.frame(), c.sense(), 0.0)),
        Surface::Cone(c) => Some((*c.frame(), c.sense(), c.slope())),
        _ => None,
    };
    let lean = lean.map(|(frame, sense, k)| {
        wall::Lean::round(frame.origin(), frame.z().as_vec() * sense.sign(), k)
    });
    Stated::Moved(Box::new((surface, mv, lean)))
}

/// The draft's neutral plane, pull and angle.
struct Pull {
    /// `N`, unit.
    normal: Vec3,
    origin: Point3,
    /// `p`, unit.
    dir: Vec3,
    angle: DraftAngle,
    /// The body's intersection resolution, mm: a circle no wider is the apex.
    tol: f64,
}

impl Pull {
    /// How far `p` is above the neutral plane, along its normal: the exact sum of the exact
    /// products of the stored numbers, rounded once. Where the plane's own point lies along the
    /// plane is no part of it: subtracted and multiplied in doubles, a point 2^40 mm along would
    /// put a hinge 4.7e-5 mm off the plane (row `PF10840`).
    fn above(&self, p: Point3) -> f64 {
        dot3(&difference3(p, self.origin), &vec3(self.normal)).quotient(&Expansion::of(1.0))
    }
}

/// A cylinder (half-angle 0) or cone.
struct Axial {
    frame: Frame,
    radius: f64,
    half: f64,
    sense: Sense,
}

/// How a drafted face's surface moved, for the break-through bound.
#[derive(Clone, Copy)]
enum Move {
    /// About `hinge`, from outward normal `n` toward `lean`, square to both; `rise` encloses
    /// `n . p`, the sine of the draft it starts at (0 for a face that holds the pull), and
    /// `sin_alpha` encloses `lean . p`.
    Plane {
        hinge: Point3,
        n: Vec3,
        lean: Vec3,
        rise: Ivl,
        sin_alpha: Ivl,
    },
    /// About the circle of radius `r0` at `centre` square to `up` (the axis along the
    /// pull), from the generator at `psi0` (the angle of `d rho / d h` along the pull);
    /// `s` is +1 for a pin.
    Cone {
        centre: Point3,
        up: Vec3,
        r0: f64,
        psi0: f64,
        s: f64,
    },
    /// An already tilted plane or cone given its draft from the pull, `tilt` its draft before
    /// (positive leaning its outward normal toward the pull): the sweep does not begin at the
    /// zero of the asked angle, so no asked angle bounds it from there.
    Tilted { tilt: f64 },
    /// A swept face's drafted wall (`wall`): no closed-form bound on where it first
    /// reaches a box.
    Wall,
    /// Not at all: a zero draft from where the face stands.
    Still,
}

/// The angles of the sines `x`, those past 1 taken as 1.
fn asin_ivl(x: Ivl) -> Ivl {
    let at = |v: f64| fmath::asin(v.clamp(-1.0, 1.0));
    Ivl::new(round_down(at(x.lo)), round_up(at(x.hi)))
}

/// +1 when the face's natural normal points out of the material, -1 when into it.
fn out_sign(body: &Brep, face: FaceId) -> Result<f64, LocalError> {
    out_side(body, face)?.ok_or_else(|| DraftRefusal::NoMaterialSide { face }.into())
}

/// +1 when the face's natural normal points out of the material, -1 when into it, and `None`
/// for a face with solid on both sides or neither (a sheet's).
pub(crate) fn out_side(body: &Brep, face: FaceId) -> Result<Option<f64>, LocalError> {
    let f = body.face(face).ok_or(LocalRefusal::NoFace(face))?;
    Ok(
        match (
            f.shell(FaceSide::Front).region().is_solid(),
            f.shell(FaceSide::Back).region().is_solid(),
        ) {
            (false, true) => Some(1.0),
            (true, false) => Some(-1.0),
            _ => None,
        },
    )
}

/// `Some(1)` or `Some(-1)` when every number in `x` has that sign.
fn proved_sign(x: Ivl) -> Option<f64> {
    if x.lo > 0.0 {
        Some(1.0)
    } else if x.hi < 0.0 {
        Some(-1.0)
    } else {
        None
    }
}

/// The planar face's new plane (module docs).
fn plane_draft(
    plane: &Plane,
    out: f64,
    d: &Pull,
    face: FaceId,
) -> Result<(Surface, Move), DraftRefusal> {
    let (big_n, p) = (d.normal, d.dir);
    let n = plane.frame().z().as_vec() * out;
    let tilted = n.dot(p).abs() > PLANE_ACROSS_PULL;
    // A tilted face with no proved hinge keeps its original refusal.
    let across = DraftRefusal::PlaneAcrossPull { face };
    let no_hinge = |why| if tilted { across } else { why };
    if p.dot(big_n).abs() < PULL_ACROSS_PLANE {
        return Err(DraftRefusal::PullInNeutralPlane { face });
    }
    let parallel = no_hinge(DraftRefusal::PlaneParallelToNeutral { face });
    // the hinge proof, in intervals
    let (ni, bi, pi) = (n.map(Ivl::from), big_n.map(Ivl::from), p.map(Ivl::from));
    let along = ni.cross(bi);
    let m = bi - ni * ni.dot(bi);
    let mn = m.dot(bi);
    if !(mn.lo > 0.0 && mn.hi - mn.lo <= HINGE_CONDITION * mn.lo) {
        return Err(parallel);
    }
    let Some(lean) = proved_sign(along.cross(ni).dot(pi)) else {
        return Err(no_hinge(DraftRefusal::HingeAlongPull { face }));
    };
    let axis = n.cross(big_n).normalized().ok_or(parallel)?.as_vec() * lean;
    let mf = big_n - n * n.dot(big_n);
    let o = plane.frame().origin();
    let hinge = o - mf * (d.above(o) / mf.dot(big_n));
    if !hinge.is_finite() {
        return Err(parallel);
    }
    // Keep the actual hinge, but measure from the plane through it holding
    // the pull. The sign proved above gives (p x axis) . n > 0, so its
    // outward normal faces the same way, even with an oblique neutral plane.
    let was = n;
    let (angle, standing) = match d.angle {
        DraftAngle::FromPull(a) => (a, false),
        DraftAngle::FromFace(a) => (a, true),
    };
    if standing && angle == 0.0 {
        return Ok((Surface::Plane(*plane), Move::Still));
    }
    // The old draft angle: the outward normal's signed angle off the plane square to
    // the pull (`sin theta = n . p`), not its turn about the hinge, which differs from it
    // where the hinge is not square to the pull (an oblique neutral plane).
    let tilt = fmath::atan2(was.dot(p), was.cross(p).length());
    // From where it stands every lean counts, however small.
    let own = if standing { tilt } else { 0.0 };
    // From the pull every lean past rounding counts too, for a zero as for any other angle.
    let off = !standing && n.dot(p).abs() > ROUND_OFF;
    let n = if own != 0.0 || off {
        p.cross(axis).normalized().ok_or(across)?.as_vec()
    } else {
        n
    };
    let lean_dir = axis.cross(n);
    let sin_alpha = lean_dir.map(Ivl::from).dot(pi);
    let sa = lean_dir.dot(p);
    let theta = own + angle;
    let ratio = fmath::sin(theta) / sa;
    if !(sa > 0.0 && ratio.abs() <= 1.0 && theta.abs() < FRAC_PI_2) {
        let clear = (sin_alpha.lo > 0.0)
            .then(|| {
                let steepest = round_down(fmath::asin(sin_alpha.lo.min(1.0)));
                if own == 0.0 {
                    return steepest;
                }
                // What is left of it on the side asked, the lean enclosed.
                let own = asin_ivl(ni.dot(pi)) * Ivl::from(angle.signum());
                (Ivl::from(steepest) - own).lo
            })
            .filter(|&a| a > 0.0);
        return Err(DraftRefusal::AngleTooSteep { face, clear });
    }
    let (sp, cp) = fmath::sin_cos(fmath::asin(ratio));
    let normal = n * cp + lean_dir * sp;
    let frame = Frame::new(hinge, normal * out, axis).ok_or(parallel)?;
    let mv = if own != 0.0 {
        let lean = axis.cross(was);
        Move::Plane {
            hinge,
            n: was,
            lean,
            rise: ni.dot(pi),
            sin_alpha: lean.map(Ivl::from).dot(pi),
        }
    } else if tilted || (off && angle == 0.0) {
        Move::Tilted { tilt }
    } else {
        Move::Plane {
            hinge,
            n,
            lean: lean_dir,
            rise: Ivl::from(0.0),
            sin_alpha,
        }
    };
    Ok((Surface::Plane(Plane::new(frame)), mv))
}

/// The cylinder's or cone's new surface (module docs).
fn cone_draft(
    c: &Axial,
    out: f64,
    d: &Pull,
    face: FaceId,
) -> Result<(Surface, Move), DraftRefusal> {
    // `v`, along which the radius grows, runs along the frame's z times the sense.
    let z = c.frame.z().as_vec() * c.sense.sign();
    let along = z.dot(d.dir);
    if (along.abs() - 1.0).abs() > AXIS_ALONG_PULL {
        return Err(DraftRefusal::AxisNotAlongPull { face });
    }
    let sp = along.signum();
    let zn = z.dot(d.normal);
    if zn.abs() < PULL_ACROSS_PLANE {
        return Err(DraftRefusal::AxisInNeutralPlane { face });
    }
    let o = c.frame.origin();
    let v0 = -d.above(o) / zn;
    let k = if c.half == 0.0 {
        0.0
    } else {
        fmath::tan(c.half)
    };
    let r0 = k * v0 + c.radius;
    // The apex's own height `-r / k` is a rounding away from the stored slope's, so a
    // circle within the resolution of a point is the apex.
    if r0.partial_cmp(&d.tol) != Some(core::cmp::Ordering::Greater) {
        return Err(DraftRefusal::NeutralPlanePastApex { face });
    }
    let s = if c.sense.sign() * out > 0.0 {
        1.0
    } else {
        -1.0
    };
    let half = match d.angle {
        // `0 - x`, not `-x`: a cylinder's stored 0 either way.
        DraftAngle::FromPull(a) => 0.0 - sp * s * a,
        DraftAngle::FromFace(a) => c.half - sp * s * a,
    };
    if half.abs() >= FRAC_PI_2 {
        return Err(DraftRefusal::ConeCloses { face });
    }
    let centre = o + z * v0;
    let frame = Frame::from_axes(centre, c.frame.x().as_vec(), c.frame.z().as_vec())
        .map_err(|_| DraftRefusal::AxisInNeutralPlane { face })?;
    let surface = if half == 0.0 {
        Cylinder::new(frame, Length::from_mm(r0), c.sense).map(Surface::Cylinder)
    } else {
        Cone::new(frame, Length::from_mm(r0), half, c.sense).map(Surface::Cone)
    }
    .map_err(|_| DraftRefusal::ConeCloses { face })?;
    let mv = match d.angle {
        DraftAngle::FromPull(_) if c.half != 0.0 => Move::Tilted {
            tilt: 0.0 - sp * s * c.half,
        },
        _ => Move::Cone {
            centre,
            up: z * sp,
            r0,
            psi0: sp * c.half,
            s,
        },
    };
    Ok((surface, mv))
}

/// Enclosed vectors, for [`missed_wall`]'s proofs.
type Iv3 = Vec3<Ivl>;

/// The surface of a drafted face or of the third face at its corner, enclosed.
#[derive(Clone, Copy)]
enum Carrier {
    /// The points `x` with `n . (x - point) = 0`.
    Plane {
        point: Iv3,
        n: Iv3,
    },
    Round(Round),
}

/// A cylinder or cone, enclosed: the points `x` whose distance from the axis is
/// `|r + t z|` at the height `z = axis . (x - origin)`. The enclosure of an
/// [`axial::Axial`] ([`Round::of`]), so the draft's proofs and the local reach read one form of
/// the surface.
#[derive(Clone, Copy)]
struct Round {
    origin: Iv3,
    /// Unit.
    axis: Iv3,
    r: Ivl,
    t: Ivl,
}

/// `v` over its length.
fn unit_ivl(v: Iv3) -> Iv3 {
    v * (Ivl::from(1.0) / v.dot(v).sqrt())
}

impl Carrier {
    fn of(s: &Surface) -> Option<Self> {
        match s {
            Surface::Plane(p) => Some(Self::Plane {
                point: p.frame().origin().to_vec().map(Ivl::from),
                n: p.frame().z().as_vec().map(Ivl::from),
            }),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                Round::of(&Implicit::of(s)?.axial()?).map(Self::Round)
            }
            _ => None,
        }
    }

    /// A normal of the surface at `p` on it.
    fn normal(&self, p: Iv3) -> Iv3 {
        match self {
            Self::Plane { n, .. } => *n,
            Self::Round(q) => {
                let w = p - q.origin;
                let z = w.dot(q.axis);
                w - q.axis * (z + q.t * (q.r + q.t * z))
            }
        }
    }
}

impl Round {
    /// The enclosure of the cylinder or cone `q` (the axial form the local reach reads,
    /// [`Implicit::axial`]): its axis made unit in intervals, its slope (the half angle's
    /// tangent, which `fmath::tan` rounds) widened by two units either way. `None` for a
    /// sphere.
    fn of(q: &axial::Axial) -> Option<Self> {
        let axial::Axial::Cone {
            origin,
            axis,
            radius,
            slope,
        } = *q
        else {
            return None;
        };
        #[allow(clippy::float_cmp)] // a cylinder's slope is exactly nought
        let t = if slope == 0.0 {
            Ivl::from(0.0)
        } else {
            Ivl::new(round_down(round_down(slope)), round_up(round_up(slope)))
        };
        Some(Self {
            origin: origin.map(Ivl::from),
            axis: unit_ivl(axis.map(Ivl::from)),
            r: Ivl::from(radius),
            t,
        })
    }

    /// The distance from the axis of every point at a height in `z`.
    fn rho(&self, z: Ivl) -> Ivl {
        let x = self.r + self.t * z;
        Ivl::new(x.mig(), x.mag())
    }

    /// Whether `self` and `other` are proved to have no common point within `reach` of `p` at
    /// the heights along `self`'s axis within `band` of `p`'s.
    ///
    /// At such a point each surface's distance from its own axis line is known, `other`'s up
    /// to the tilt between the axes; `self`'s circle and `other`'s, about lines `d` apart,
    /// share no point where `d` is over the sum of the radii or under their difference. With
    /// the axes within `e` of one line and the point within `l` of `other`'s origin, its
    /// height along one axis is within `e l` of that along the other, and the squares of its
    /// distances from the two lines through that origin are within `e l (2 + e) l`.
    fn apart(&self, other: &Carrier, p: Iv3, band: f64, reach: f64) -> bool {
        let z = (p - self.origin).dot(self.axis) + Ivl::new(-band, band);
        let mine = self.rho(z);
        match other {
            Carrier::Plane { point, n } => {
                // n . (x - point), x = origin + z axis + rho w, w unit and square to the axis
                let along = n.dot(self.axis);
                let across = *n - self.axis * along;
                let swing = (Ivl::from(mine.mag()) * across.dot(across).sqrt()).mag();
                let f = n.dot(self.origin - *point) + along * z + Ivl::new(-swing, swing);
                f.mig() > 0.0
            }
            Carrier::Round(q) => {
                let Some(sense) = proved_sign(q.axis.dot(self.axis)) else {
                    return false;
                };
                let sense = Ivl::from(sense);
                let off = q.axis - self.axis * sense;
                let e = Ivl::from(off.dot(off).sqrt().mag());
                let from = p - q.origin;
                let l = Ivl::from((from.dot(from).sqrt() + Ivl::from(reach)).mag());
                let shift = (e * l).mag();
                let between = q.origin - self.origin;
                let height = between.dot(self.axis);
                let theirs = q.rho((z - height) * sense + Ivl::new(-shift, shift));
                let lean = (e * l * (Ivl::from(2.0) + e) * l).mag();
                let (lean, square) = (Ivl::new(-lean, lean), theirs * theirs);
                let theirs = (square + lean).sqrt();
                let side = between - self.axis * height;
                let d = side.dot(side).sqrt();
                (mine + theirs).hi < d.lo || (mine - theirs).mig() > d.hi
            }
        }
    }

    /// A distance from `p` within which `self` and `other` are proved to have no common
    /// point: `size` halved until the proof holds, 64 times at most.
    fn clear(&self, other: &Carrier, p: Iv3, size: f64) -> Option<f64> {
        core::iter::successors(Some(size), |h| Some(0.5 * h))
            .take(64)
            .find(|&h| h.is_finite() && h > 0.0 && self.apart(other, p, h, h))
    }

    /// Whether `self` and `other` are proved to have no common point on the plane through
    /// `point` with normal `n`: anywhere, for a plane `other` (the line of the planes misses
    /// `self`), or within `reach` of `p` where the plane lies square to `self`'s axis.
    fn apart_on(&self, other: &Carrier, (point, n): (Iv3, Iv3), p: Iv3, reach: f64) -> bool {
        match other {
            Carrier::Plane { point: q, n: m } => {
                // the line's points are q + w0 + s d; `self`'s equation there is
                // a s^2 + 2 b s + c
                let d = n.cross(*m);
                let dd = d.dot(d);
                if !dd.is_positive() {
                    return false;
                }
                let w0 = m.cross(d) * (n.dot(point - *q) / dd) + (*q - self.origin);
                let (zd, z0) = (d.dot(self.axis), w0.dot(self.axis));
                let x0 = self.r + self.t * z0;
                let a = dd - zd * zd - self.t * zd * (self.t * zd);
                let b = w0.dot(d) - z0 * zd - x0 * self.t * zd;
                let c = w0.dot(w0) - z0 * z0 - x0 * x0;
                (b * b - a * c).hi < 0.0
            }
            Carrier::Round(_) => {
                let Some(sense) = proved_sign(n.dot(self.axis)) else {
                    return false;
                };
                // n . (x - p) = n . (point - p) on the plane, so the height is within this
                let off = n - self.axis * Ivl::from(sense);
                let tilt = off.dot(off).sqrt() * Ivl::from(reach);
                let band = Ivl::from(n.dot(point - p).mag()) + tilt;
                self.apart(other, p, band.mag(), reach)
            }
        }
    }
}

/// A moved face's new surface proved to pass a kept cylinder or cone wall it crossed at a
/// corner, so the corner has no image and the wall would have to be cut back or closed (the
/// pin's `reach::corner_refusal` and `side_misses_face`, #18252, #24982).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MissedWall {
    /// The moved face.
    pub face: FaceId,
    /// The kept wall.
    pub wall: FaceId,
    /// Their corner.
    pub vertex: VertexId,
    /// A certified distance from `vertex`, mm, within which the new surface and `wall` have
    /// no common point.
    pub clear: f64,
}

impl From<MissedWall> for DraftRefusal {
    fn from(m: MissedWall) -> Self {
        Self::MissesWall {
            face: m.face,
            wall: m.wall,
            vertex: m.vertex,
            clear: m.clear,
        }
    }
}

/// The wall passed where a replacement that failed with `e` failed at a corner the draft has
/// no image for ([`missed_wall`] on the faces `e` names): a gap that does not close or a
/// section not made. `None` where that is not shown: `e` stands.
fn passed_wall(
    body: &Brep,
    with: &[(FaceId, Surface)],
    e: &LocalError,
) -> Result<Option<MissedWall>, LocalError> {
    let named: BTreeSet<FaceId> = match e {
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose {
            faces,
            ..
        })) => faces.iter().copied().collect(),
        LocalError::Unsupported(LocalCause::Replace(ReplaceUnsupported::Section {
            edge, ..
        })) => body
            .edge(*edge)
            .ok_or_else(|| absent((*edge).into()))?
            .fins()
            .map(|f| f.face)
            .collect(),
        _ => return Ok(None),
    };
    missed_wall(body, with, &named)
}

/// Of the faces `named` where a replacement of the faces of `with` on their new surfaces
/// failed, a moved face and a kept cylinder or cone crossing at a vertex of three faces whose
/// third is a plane, where the new surface and the wall are proved to have no common point on
/// the third face's plane and none within more than the resolution of the vertex: the corner
/// has no image (the pin's `reach::corner_refusal`, #18252). `None` where that is not shown.
///
/// # Errors
///
/// [`LocalError`] for a dangling id.
pub fn missed_wall(
    body: &Brep,
    with: &[(FaceId, Surface)],
    named: &BTreeSet<FaceId>,
) -> Result<Option<MissedWall>, LocalError> {
    let tol = body.resolution().xsect().mm();
    let moved = |f: FaceId| with.iter().find(|(g, _)| *g == f).map(|(_, s)| s);
    let old = |f: FaceId| body.face(f).and_then(|g| Carrier::of(g.surface()));
    for &wall in named {
        let Some(Carrier::Round(round)) = old(wall).filter(|_| moved(wall).is_none()) else {
            continue;
        };
        for &face in named {
            let (Some(new), Some(was)) = (moved(face).and_then(Carrier::of), old(face)) else {
                continue;
            };
            for vertex in face_vertices(body, face).intersection(&face_vertices(body, wall)) {
                let v = body
                    .vertex(*vertex)
                    .ok_or_else(|| absent((*vertex).into()))?;
                let around: BTreeSet<FaceId> = v
                    .edges()
                    .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                    .collect();
                let mut rest = around.iter().filter(|f| **f != face && **f != wall);
                let (Some(&third), None) = (rest.next(), rest.next()) else {
                    continue;
                };
                let third = moved(third).map_or_else(|| old(third), Carrier::of);
                let Some(Carrier::Plane { point, n }) = third else {
                    continue;
                };
                let p = v.point().to_vec().map(Ivl::from);
                let (a, b) = (was.normal(p), Carrier::Round(round).normal(p));
                let cross = a.cross(b);
                let least = Ivl::from(TANGENT_ANGLE * TANGENT_ANGLE) * a.dot(a) * b.dot(b);
                let crossed = cross.dot(cross).lo > least.hi;
                let Some(size) = body
                    .bounding_box()
                    .map(|b| b.min().distance(b.max()))
                    .filter(|_| crossed)
                else {
                    continue;
                };
                if !round.apart_on(&new, (point, n), p, size) {
                    continue;
                }
                if let Some(clear) = round.clear(&new, p, size).filter(|h| *h > tol) {
                    return Ok(Some(MissedWall {
                        face,
                        wall,
                        vertex: *vertex,
                        clear,
                    }));
                }
            }
        }
    }
    Ok(None)
}

/// What the break-through check reads the sections of `body` with.
fn reading<'a, 'b>(body: &'a Brep, budget: &'b mut Budget, stop: &'b Stop) -> Work<'a, 'b> {
    Work::new(body, body.resolution(), budget, stop)
}

/// Whether the two faces `walls` of `body` meet anywhere but at the touch `at`.
pub(crate) fn walls_meet(
    body: &Brep,
    walls: [FaceId; 2],
    at: &AtTouch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    sections_meet(
        &mut reading(body, budget, stop),
        walls[0],
        walls[1],
        Some(at),
    )
}

/// The break-through check on the replaced body `new` (module docs): the work done. `met` is a
/// face the drafted ones meet in a point no vertex of it stands at: a closed hole's cap.
fn break_through(
    old: &Brep,
    new: &Brep,
    moves: &[(FaceId, Move)],
    angle: f64,
    (caps, met): (&[Surface], Option<FaceId>),
    cx: &mut Cx<'_>,
) -> Result<u64, LocalError> {
    let mut budget = cx.budget();
    let mut work = reading(new, &mut budget, cx.stop);
    let drafted: BTreeSet<FaceId> = moves.iter().map(|(f, _)| *f).collect();
    // Each face of the replaced body keeps the same vertices and grown
    // box throughout. Read each once, on first use, in the body's order.
    let mut others: Vec<_> = new.faces().map(|g| (g, None, None)).collect();
    let mut last = vec![None; new.vertex_slots()];
    for &(d, mv) in moves {
        let df = new.face(d).ok_or(LocalRefusal::NoFace(d))?;
        let near = face_vertices(new, d);
        let dbox = df.bounding_box();
        let old_surface = old
            .face(d)
            .ok_or(LocalRefusal::NoFace(d))?
            .surface()
            .clone();
        let signs = (out_sign(old, d)?, out_sign(new, d)?);
        // The band test at a vertex depends on d and the point, not on
        // which incident face supplied it. Reuse a negative answer only
        // where every inversion is closed form and charges no budget.
        let seen = if old_surface.is_analytic()
            && df.surface().is_analytic()
            && caps.iter().all(Surface::is_analytic)
        {
            last.as_mut_slice()
        } else {
            &mut []
        };
        for (g, vertices, bounds) in &mut others {
            let gid = g.id();
            // a pair of drafted faces is checked once
            if gid == d || Some(gid) == met || (drafted.contains(&gid) && gid < d) {
                continue;
            }
            let verts = vertices.get_or_insert_with(|| face_vertices(new, gid));
            if !verts.is_disjoint(&near) {
                continue;
            }
            work.stop.check().map_err(|_| LocalError::Stopped)?;
            let gbox = *bounds.get_or_insert_with(|| g.bounding_box());
            let meet = match (dbox, gbox) {
                (Some(a), Some(b)) => a.intersect(b).is_some(),
                _ => true,
            };
            if (meet && sections_meet(&mut work, d, gid, None)?)
                || in_band(&mut work, d, &old_surface, signs, (gid, verts), caps, seen)?
            {
                // the refusal's point, read only once it is certain (no work on a draft that
                // builds)
                let through = cut_through(&mut work, old, d, &old_surface, signs, gid)?;
                let clear = gbox.and_then(|b| clear_angle(&mv, &b, angle));
                return Err(DraftRefusal::BreaksThrough {
                    face: d,
                    hole: gid,
                    clear,
                    through,
                }
                .into());
            }
        }
    }
    let calls = work.calls;
    Ok(calls.max(budget.used()))
}

/// The pin's `drafted_through` for the refused pair: of `g`'s vertices and
/// [`THROUGH_POINTS`] points along each of its edges (in the replaced body `work.body`), the
/// one deepest past `d`'s new surface among those strictly between its old surface `old` and
/// its new one (each beyond the crossing resolution) whose foot on the old surface lies inside
/// `d`'s old face, off its edges. `signs` turn each surface's natural normal outward.
fn cut_through(
    work: &mut Work<'_, '_>,
    before: &Brep,
    d: FaceId,
    old: &Surface,
    signs: (f64, f64),
    g: FaceId,
) -> Result<Option<CutThrough>, LocalError> {
    let body = work.body;
    let gf = body.face(g).ok_or(LocalRefusal::NoFace(g))?;
    let mut points: Vec<Point3> = gf.uses().map(|u| u.start().point()).collect();
    let edges: BTreeSet<_> = gf.uses().map(|u| u.edge().id()).collect();
    for e in edges {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            continue;
        };
        let (t0, t1) = (interval.min(), interval.max());
        points.extend((0..THROUGH_POINTS).map(|i| {
            let s = i as f64 / (THROUGH_POINTS - 1) as f64;
            curve.point(t0 + (t1 - t0) * s)
        }));
    }
    let new = body
        .face(d)
        .ok_or(LocalRefusal::NoFace(d))?
        .surface()
        .clone();
    let was = before.face(d).ok_or(LocalRefusal::NoFace(d))?;
    let tol = work.tol;
    let mut deepest: Option<CutThrough> = None;
    for q in points {
        let side = |work: &mut Work<'_, '_>, s: &Surface, sign: f64| {
            let (uv, _) = work.foot(s, q)?;
            let n = s
                .normal(uv, [Approach::Above; 2])
                .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec);
            Ok::<(f64, Point2), LocalError>(((q - s.point(uv)).dot(n) * sign, uv))
        };
        let (a, uv) = side(work, old, signs.0)?;
        let (b, _) = side(work, &new, signs.1)?;
        let between = (a < -tol && b > tol) || (a > tol && b < -tol);
        if !between || deepest.is_some_and(|w| b.abs() <= w.depth) {
            continue;
        }
        if matches!(was.contains_uv(uv), Some(UvSide::Inside)) {
            deepest = Some(CutThrough {
                at: q,
                depth: b.abs(),
            });
        }
    }
    Ok(deepest)
}

/// The vertices of the face's loops.
fn face_vertices(body: &Brep, face: FaceId) -> BTreeSet<VertexId> {
    body.face(face)
        .map_or_default(|f| f.uses().map(|u| u.start().id()).collect())
}

/// Whether `p` (on both surfaces) lies on face `f`'s region, its boundary included.
fn on_face(work: &mut Work<'_, '_>, f: FaceId, p: Point3) -> Result<bool, LocalError> {
    let body = work.body;
    let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    let (uv, _) = work.foot(face.surface(), p)?;
    Ok(matches!(
        face.contains_uv(uv),
        Some(UvSide::Inside | UvSide::Near) | None
    ))
}

/// Whether the surfaces of `d` and `g` meet inside both faces, away from their touch `at`.
fn sections_meet(
    work: &mut Work<'_, '_>,
    d: FaceId,
    g: FaceId,
    at: Option<&AtTouch>,
) -> Result<bool, LocalError> {
    let body = work.body;
    let (df, gf) = (
        body.face(d).ok_or(LocalRefusal::NoFace(d))?,
        body.face(g).ok_or(LocalRefusal::NoFace(g))?,
    );
    let nurbs =
        matches!(gf.surface(), Surface::Nurbs(_)) || matches!(df.surface(), Surface::Nurbs(_));
    if !nurbs && !gf.surface().is_analytic() {
        return Err(DraftUnsupported::NotAnalytic { face: g }.into());
    }
    let ed = df.uv_box().ok_or(LocalCause::NoUvBox(d))?;
    let eg = gf.uv_box().ok_or(LocalCause::NoUvBox(g))?;
    work.calls += 1;
    // An analytic pair with no closed form here meets by the general method, as a pair with a
    // NURBS side does and as `replace` sections one (row `PF737`: a drafted cone beside a
    // boss's cylinder off its axis).
    let closed = if nurbs {
        Closed::General
    } else {
        analytic::intersect(
            df.surface(),
            &ed,
            gf.surface(),
            &eg,
            [Accuracy::ZERO; 2],
            work.res,
        )
    };
    let (curves, points) = match closed {
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            (curves, points.iter().map(|p| p.point).collect())
        }
        // Wholly or partly one surface (`Mixed`: an extrusion partly in a plane).
        Closed::Solved(Intersection::Coincident(_) | Intersection::Mixed { .. }) => {
            return Err(DraftUnsupported::Coincident { face: d, other: g }.into());
        }
        Closed::Solved(_) => return Ok(false),
        _ => match work.trace((df.surface(), &ed), (gf.surface(), &eg)) {
            Ok(Trace::Pieces { pieces, touches }) => (pieces, touches),
            Ok(Trace::Coincident) => {
                return Err(DraftUnsupported::Coincident { face: d, other: g }.into());
            }
            Err(SsiError::Stopped) => return Err(LocalError::Stopped),
            // a short charge is the draft's exhaustion, not an unsupported section (PF6291)
            Err(SsiError::Budget(x)) => return Err(CurveError::Exhausted(x).into()),
            Err(cause) => {
                return Err(DraftUnsupported::Section {
                    face: d,
                    other: g,
                    cause,
                }
                .into());
            }
        },
    };
    let on_both = |work: &mut Work<'_, '_>, p: Point3| -> Result<bool, LocalError> {
        if at.is_some() {
            pay_walk(work, d)?;
            pay_walk(work, g)?;
        }
        Ok(on_face(work, d, p)? && on_face(work, g, p)?)
    };
    for &p in &points {
        if !at.is_some_and(|touch| touch.holds(p)) && on_both(work, p)? {
            return Ok(true);
        }
    }
    for piece in &curves {
        let mut cuts = Vec::new();
        for (f, pair) in [(d, g), (g, d)] {
            if at.is_some() {
                pay_walk(work, f)?;
            }
            cuts.extend(edge_cuts(work, (d, g), f, pair, piece)?);
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        // Between two cuts the meet is all on a face or all off it, so one place of a part tells
        // for the whole. At a touch a part is let off only where all of it is within the touch: a
        // part that leaves it anywhere, or may, is asked for as any other.
        let (t0, t1) = (piece.span.min(), piece.span.max());
        cuts.retain(|&t| t > t0 && t < t1);
        let mut from = t0;
        for to in cuts.into_iter().map(Some).chain([None]) {
            let end = to.unwrap_or(t1);
            let within = match at {
                Some(touch) => {
                    touch.holds_all(&piece.curve, (from, end), work.budget, work.stop)?
                }
                None => false,
            };
            if !within && on_both(work, piece.curve.point(0.5 * (from + end)))? {
                return Ok(true);
            }
            if let Some(t) = to {
                let within = match at {
                    Some(touch) => touch.holds_all(&piece.curve, (t, t), work.budget, work.stop)?,
                    None => false,
                };
                if !within && on_both(work, piece.curve.point(t))? {
                    return Ok(true);
                }
            }
            from = end;
        }
    }
    Ok(false)
}

/// Pays for one walk over the uses of face `f`.
fn pay_walk(work: &mut Work<'_, '_>, f: FaceId) -> Result<(), LocalError> {
    let face = work.body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    crate::crossing::pay_uses(face, work.budget, work.stop)
}

/// The parameters over `piece`'s span where it (on face `f`'s surface and `pair`'s) crosses
/// an edge of `f`: one curve-surface intersection per edge, against the surface of its other
/// face, the hits on the edge kept. Where that is a NURBS curve against a NURBS surface, the
/// edge's own curve is met with `pair`'s surface instead and the hits on the piece kept.
/// Seams and collapsed edges bound nothing in uv and are passed over. `(d, g)` name the
/// pair for a refusal.
fn edge_cuts(
    work: &mut Work<'_, '_>,
    (d, g): (FaceId, FaceId),
    f: FaceId,
    pair: FaceId,
    piece: &IntersectionCurve,
) -> Result<Vec<f64>, LocalError> {
    let body = work.body;
    let (c, span) = (&piece.curve, &piece.span);
    let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
    let edges: BTreeSet<_> = face.uses().map(|u| u.edge().id()).collect();
    let near = 16.0 * work.tol;
    let mut cuts = Vec::new();
    for e in edges {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        // A cone's tip cuts nothing, and only the one face is at it.
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            continue;
        };
        let [a, b] = work.fins(e)?;
        let other = if a == f { b } else { a };
        if other == f {
            continue;
        }
        let of = body.face(other).ok_or(LocalRefusal::NoFace(other))?;
        let se = of.uv_box().ok_or(LocalCause::NoUvBox(other))?;
        work.calls += 1;
        let hits =
            match intersect_curve(c, span, of.surface(), &se, work.res, work.budget, work.stop) {
                Err(SurfaceError::NurbsIntersection) => {
                    cuts.extend(edge_on_pair(
                        work,
                        (d, g),
                        e,
                        (curve, interval),
                        pair,
                        piece,
                    )?);
                    continue;
                }
                hits => hits?,
            };
        for h in hits {
            match h {
                CurveSurfaceHit::Point { t, point, .. } => {
                    let inv = curve.invert_within(point, None, work.budget, work.stop)?;
                    let foot = inv.foot();
                    if foot.distance <= near && within(curve, interval, foot.at, near) {
                        cuts.push(t);
                    }
                }
                CurveSurfaceHit::Overlap { t } => cuts.extend([t.min(), t.max()]),
            }
        }
    }
    Ok(cuts)
}

/// The parameters on `piece` where edge `e`'s curve meets the surface of face `pair` (the
/// pair's face across from the edge's): the points on the edge and on both surfaces, so on
/// the section; each kept when its foot on `piece` lies on it and within its span.
fn edge_on_pair(
    work: &mut Work<'_, '_>,
    (d, g): (FaceId, FaceId),
    e: scx_brep::EdgeId,
    (curve, interval): (&Curve, &Extent1d),
    pair: FaceId,
    piece: &IntersectionCurve,
) -> Result<Vec<f64>, LocalError> {
    let body = work.body;
    let pf = body.face(pair).ok_or(LocalRefusal::NoFace(pair))?;
    let se = pf.uv_box().ok_or(LocalCause::NoUvBox(pair))?;
    let near = 16.0 * work.tol;
    work.calls += 1;
    let hits = match intersect_curve(
        curve,
        interval,
        pf.surface(),
        &se,
        work.res,
        work.budget,
        work.stop,
    ) {
        Err(SurfaceError::NurbsIntersection) => {
            return Err(DraftUnsupported::EdgeCut {
                face: d,
                other: g,
                edge: e,
            }
            .into());
        }
        hits => hits?,
    };
    let mut points = Vec::new();
    for h in hits {
        match h {
            CurveSurfaceHit::Point { point, .. } => points.push(point),
            CurveSurfaceHit::Overlap { t } => {
                points.extend([curve.point(t.min()), curve.point(t.max())]);
            }
        }
    }
    let mut cuts = Vec::with_capacity(points.len());
    for p in points {
        let inverted = piece
            .curve
            .invert_within(p, Some(&piece.span), work.budget, work.stop)?;
        let foot = inverted.foot();
        if foot.distance <= near {
            cuts.push(foot.at);
        }
    }
    Ok(cuts)
}

/// Whether `t` (or a period's shift of it) is in `interval`, within `near` of length along
/// `curve`.
fn within(curve: &Curve, interval: &Extent1d, t: f64, near: f64) -> bool {
    let speed = curve
        .jet::<1>(t, Approach::Above)
        .d
        .first()
        .map_or(1.0, |v| v.length().max(f64::MIN_POSITIVE));
    let slack = near / speed;
    let shifts = match curve.domain() {
        scx_num::domain::ParamDomain::Periodic { period, .. } => [0.0, period, -period],
        _ => [0.0; 3],
    };
    shifts.iter().any(|s| interval.contains_value(t + s, slack))
}

/// Whether a vertex of `g` (the middle of its uv box for a face without one) lies strictly
/// between `d`'s old surface and its new one, over `d`'s new region; a vertex on one of the
/// `caps` (the surfaces of faces the crossing resolution rebuilt) is on the band's boundary.
fn in_band(
    work: &mut Work<'_, '_>,
    d: FaceId,
    old: &Surface,
    signs: (f64, f64),
    (g, verts): (FaceId, &BTreeSet<VertexId>),
    caps: &[Surface],
    seen: &mut [Option<FaceId>],
) -> Result<bool, LocalError> {
    let body = work.body;
    // A vertex on a face the crossing resolution rebuilt lies on the band's cap, not
    // strictly inside it: that face's loops now bound it as the stretches do.
    let mut capped = Vec::new();
    for &v in verts {
        if seen
            .get_mut(v.index())
            .is_some_and(|last| last.replace(d) == Some(d))
        {
            continue;
        }
        let Some(q) = body.vertex(v).map(scx_brep::Vertex::point) else {
            continue;
        };
        let mut on_cap = false;
        for s in caps {
            if work.foot(s, q)?.1 <= work.tol {
                on_cap = true;
                break;
            }
        }
        if !on_cap {
            capped.push(q);
        }
    }
    if capped.is_empty() && !verts.is_empty() {
        return Ok(false);
    }
    let mut points = capped;
    if points.is_empty() {
        let gf = body.face(g).ok_or(LocalRefusal::NoFace(g))?;
        if let Some(b) = gf.uv_box() {
            points.push(gf.surface().point(b.mid()));
        }
    }
    let new = body.face(d).ok_or(LocalRefusal::NoFace(d))?.surface();
    let tol = work.tol;
    for q in points {
        let side = |work: &mut Work<'_, '_>, s: &Surface, sign: f64| {
            let (uv, _) = work.foot(s, q)?;
            let n = s
                .normal(uv, [Approach::Above; 2])
                .map_or(Vec3::new(0.0, 0.0, 0.0), UnitVec3::as_vec);
            Ok::<(f64, Point2), LocalError>(((q - s.point(uv)).dot(n) * sign, uv))
        };
        let (a, _) = side(work, old, signs.0)?;
        let (b, uv) = side(work, new, signs.1)?;
        if a.abs() > tol && b.abs() > tol && a.signum() != b.signum() {
            let face = body.face(d).ok_or(LocalRefusal::NoFace(d))?;
            if matches!(face.contains_uv(uv), Some(UvSide::Inside | UvSide::Near)) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A certified lower bound on the `|angle|` at which the drafted surface first reaches the
/// box `b`, sweeping from 0 toward `angle`; `None` when the old surface already passes
/// through the box or no bound is proved.
fn clear_angle(mv: &Move, b: &Extent3d, angle: f64) -> Option<f64> {
    let s = angle.signum();
    let cs = b.corners();
    match *mv {
        Move::Plane {
            hinge,
            n,
            lean,
            rise,
            sin_alpha,
        } => {
            let (n, lean) = (n.map(Ivl::from), lean.map(Ivl::from));
            let hinge = hinge.to_vec().map(Ivl::from);
            let mut side = None;
            let mut r_min = f64::INFINITY;
            for c in cs {
                let q = c.to_vec().map(Ivl::from) - hinge;
                let (a, bb) = (q.dot(n), q.dot(lean));
                let sa = proved_sign(a)?;
                if *side.get_or_insert(sa) != sa {
                    return None;
                }
                // reached as phi turns toward s when -s a / b > 0
                if (Ivl::from(-s) * a * bb).hi < 0.0 || bb.mag() == 0.0 {
                    continue;
                }
                r_min = r_min.min((Ivl::from(a.mig()) / Ivl::from(bb.mag())).lo);
            }
            if !r_min.is_finite() {
                return None;
            }
            let r = Ivl::from(r_min);
            let sin_psi = r / (Ivl::from(1.0) + r * r).sqrt();
            if rise.mag() == 0.0 {
                let sin_theta = (sin_psi * sin_alpha).lo;
                return (sin_theta > 0.0).then(|| round_down(fmath::asin(sin_theta.min(1.0))));
            }
            // From a lean of its own the normal turned by `psi` toward `s` meets the pull at
            // `rise cos psi + s lean . p sin psi`, which goes one way while its slope keeps
            // its sign; the draft gone through is that angle less the one it stood at.
            let cos_psi = Ivl::from(1.0) / (Ivl::from(1.0) + r * r).sqrt();
            let s = Ivl::from(s);
            if (sin_alpha * cos_psi - s * rise * sin_psi).lo <= 0.0 {
                return None;
            }
            let at = asin_ivl(rise * cos_psi + s * sin_alpha * sin_psi);
            let clear = ((at - asin_ivl(rise)) * s).lo;
            (clear > 0.0).then_some(clear)
        }
        Move::Cone {
            centre,
            up,
            r0,
            psi0,
            s: pin,
        } => {
            let (up, centre) = (up.map(Ivl::from), centre.to_vec().map(Ivl::from));
            let mut h = Ivl::new(f64::INFINITY, f64::NEG_INFINITY);
            let mut rho_hi = 0.0_f64;
            for c in cs {
                let q = c.to_vec().map(Ivl::from) - centre;
                let hc = q.dot(up);
                let radial = q - up * hc;
                h = Ivl::new(h.lo.min(hc.lo), h.hi.max(hc.hi));
                rho_hi = rho_hi.max(radial.dot(radial).sqrt().hi);
            }
            proved_sign(h)?;
            let mid = b.mid().to_vec().map(Ivl::from) - centre;
            let radial = mid - up * mid.dot(up);
            let half_diag = round_up(round_up(0.5 * b.min().distance(b.max())));
            let rho_lo = round_down(radial.dot(radial).sqrt().lo - half_diag).max(0.0);
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for hh in [h.lo, h.hi] {
                for rho in [rho_lo, rho_hi] {
                    let sigma = (Ivl::from(rho) - Ivl::from(r0)) / Ivl::from(hh);
                    lo = lo.min(round_down(fmath::atan(sigma.lo)));
                    hi = hi.max(round_up(fmath::atan(sigma.hi)));
                }
            }
            if !(lo.is_finite() && hi.is_finite()) {
                return None;
            }
            let turn = (Ivl::from(psi0) - Ivl::new(lo, hi)) * Ivl::from(pin);
            (proved_sign(turn)? == s).then(|| turn.mig())
        }
        Move::Tilted { .. } | Move::Wall | Move::Still => None,
    }
}

impl DraftRefusal {
    /// Why the face this names has no drafted surface, where this refusal says it of one
    /// face alone, decided from that face and the draft before anything is built (row
    /// `PF3130`): `None` for a refusal of the whole draft (the angle, a pull in the neutral
    /// plane), of the caller's input (a face with no material side), one met while
    /// building (a break-through, a wall passed), or a limit of what is built so far, not of
    /// the face ([`Self::NotSweptAlongPull`] for a NURBS face not read as a sweep along the
    /// pull, [`Self::WallNet`] for a drafted wall whose net is not fitted).
    #[must_use]
    pub const fn undrafted(&self) -> Option<Undrafted> {
        Some(match self {
            Self::NotPlaneOrCone { .. } => Undrafted::NotPlaneOrCone,
            Self::PlaneAcrossPull { .. } => Undrafted::PlaneAcrossPull,
            Self::PlaneParallelToNeutral { .. } => Undrafted::PlaneParallelToNeutral,
            Self::HingeAlongPull { .. } => Undrafted::HingeAlongPull,
            Self::AngleTooSteep { .. } => Undrafted::AngleTooSteep,
            Self::AxisNotAlongPull { .. } => Undrafted::AxisNotAlongPull,
            Self::NeutralPlanePastApex { .. } => Undrafted::NeutralPlanePastApex,
            Self::ConeCloses { .. } => Undrafted::ConeCloses,
            Self::WallFolds { .. } => Undrafted::WallFolds,
            // A NURBS face not read as a sweep along the pull (one that leans, say), and a wall
            // whose net is not fitted, have a drafted surface this draft does not build yet:
            // refused, never left undrafted.
            Self::NotSweptAlongPull { .. }
            | Self::WallNet { .. }
            | Self::AngleOutOfRange
            | Self::NoMaterialSide { .. }
            | Self::PullInNeutralPlane { .. }
            | Self::AxisInNeutralPlane { .. }
            | Self::BreaksThrough { .. }
            | Self::MissesWall { .. } => return None,
        })
    }
}

impl From<DraftRefusal> for LocalError {
    fn from(r: DraftRefusal) -> Self {
        Self::Refused(LocalRefusal::Draft(r))
    }
}

impl From<DraftUnsupported> for LocalError {
    fn from(u: DraftUnsupported) -> Self {
        Self::Unsupported(LocalCause::Draft(u))
    }
}
