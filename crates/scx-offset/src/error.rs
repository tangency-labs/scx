// Written for solidcorex. Apache-2.0.
//! Why a face or surface has no offset (research 80 §6c.3: a collapse is named, with the
//! size the offset would have and the distance at which it reaches zero).

use core::fmt;

use scx_blend::InsertError;
use scx_boolean::BooleanError;
use scx_brep::{
    EdgeId, FaceId, FinishCause, LineageError, PcurveWriteError, TableFull, TransformError,
    VertexId,
};
use scx_check::Why;
use scx_local::LocalError;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_ssi::SsiError;
use scx_surface::OffsetError as SurfaceOffsetError;

use crate::sheets::OffsetSheetsError;

/// What collapsed ([`OffsetSurfaceError::Collapses`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Part {
    /// A cylinder's or sphere's radius reached zero or less.
    Radius,
    /// A torus's minor radius reached zero or less.
    Tube,
    /// A cone face's least radius went below zero: the face reaches past the offset's apex.
    Apex,
    /// A circular round's radius reached zero or less (research 80 `OF1`).
    Round,
    /// The offset passed a radius of curvature of the surface: it folds (77 `PK2`'s check).
    Fold {
        /// Where the fold was found, in the source's uv.
        at: Point2,
    },
    /// A surface of revolution's offset passed the radius of curvature of every piece of its
    /// meridian: the whole face collapses (the pin's WR-567 `OffsetCollapses`).
    Everywhere,
}

impl Part {
    /// The part in words.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Radius => "radius",
            Self::Tube => "tube radius",
            Self::Apex => "cone apex",
            Self::Round => "round's radius",
            Self::Fold { .. } => "fold",
            Self::Everywhere => "collapses everywhere",
        }
    }
}

/// Why a surface has no offset by a distance ([`crate::offset_surface`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetSurfaceError {
    /// The distance is not finite.
    NotFinite {
        /// The value.
        value: f64,
    },
    /// The offset collapses: a size reaches zero or less over the face, or it folds.
    Collapses {
        /// What collapsed.
        part: Part,
        /// The size the offset would have, zero or below: the radius, the minor radius, a
        /// cone face's least radius, the round's radius, or the radius of curvature less the
        /// distance.
        radius: f64,
        /// The signed distance (along the natural normal) at which that size is zero: an
        /// offset of this distance or beyond collapses, and one short of it does not.
        at: f64,
    },
    /// A torus's minor radius would exceed its major: a spindle torus, no kind here.
    Spindle {
        /// The major radius.
        major: f64,
        /// The minor radius the offset would have.
        minor: f64,
    },
    /// A NURBS or procedural surface's offset needs a box of its uv and none was given (the
    /// face's region is unbounded or its pcurves cannot be enclosed).
    NoBox,
    /// The stop flag was set while a round's net was built again.
    Stopped,
    /// The surface's offset failed otherwise ([`scx_surface::Surface::offset`]: an overflow,
    /// a fit's refusal, a nesting limit, the budget or the stop). A context frame: the cause
    /// through [`std::error::Error::source`].
    Surface(SurfaceOffsetError),
}

impl OffsetSurfaceError {
    /// The cause's kind: [`ErrorKind::Unsupported`] for the spindle, [`ErrorKind::Cancelled`]
    /// for the stop, the surface's own kind for [`OffsetSurfaceError::Surface`], else
    /// [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. } | Self::Collapses { .. } | Self::NoBox => ErrorKind::Refused,
            Self::Spindle { .. } => ErrorKind::Unsupported,
            Self::Stopped => ErrorKind::Cancelled,
            Self::Surface(e) => e.kind(),
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "offset_surface_not_finite",
            Self::Collapses { .. } => "offset_surface_collapses",
            Self::Spindle { .. } => "offset_surface_spindle_torus",
            Self::NoBox => "offset_surface_no_box",
            Self::Stopped => "offset_surface_stopped",
            Self::Surface(_) => "offset_surface_failed",
        }
    }
}

impl fmt::Display for OffsetSurfaceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { value } => write!(f, "offset distance {value} is not finite"),
            Self::Collapses { part, radius, at } => write!(
                f,
                "the offset collapses ({}): its size would be {radius}, zero at a \
                 distance of {at}",
                part.name()
            ),
            Self::Spindle { major, minor } => write!(
                f,
                "the offset's minor radius {minor} exceeds the major radius {major}: a spindle \
                 torus"
            ),
            Self::NoBox => f.write_str("the face has no bounded box in uv to offset over"),
            Self::Stopped => f.write_str("stopped"),
            Self::Surface(_) => f.write_str("the surface's offset could not be made"),
        }
    }
}

impl std::error::Error for OffsetSurfaceError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Surface(e) => Some(e),
            _ => None,
        }
    }
}

/// Why faces have no offsets ([`crate::offset_surfaces`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetFacesError {
    /// The face is not in the body.
    NoFace {
        /// The face.
        face: FaceId,
    },
    /// The face is asked for twice.
    Repeated {
        /// The face.
        face: FaceId,
    },
    /// The face has solid on both sides, so no side is away from the material.
    Interior {
        /// The face.
        face: FaceId,
    },
    /// The face's surface has no offset by its distance.
    Face {
        /// The face.
        face: FaceId,
        /// Why.
        cause: OffsetSurfaceError,
    },
    /// The stop flag was set between faces.
    Stopped,
}

impl OffsetFacesError {
    /// The cause's kind: the face's own for [`OffsetFacesError::Face`],
    /// [`ErrorKind::Cancelled`] for the stop, else [`ErrorKind::Refused`].
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFace { .. } | Self::Repeated { .. } | Self::Interior { .. } => {
                ErrorKind::Refused
            }
            Self::Face { cause, .. } => cause.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFace { .. } => "offset_faces_no_face",
            Self::Repeated { .. } => "offset_faces_repeated",
            Self::Interior { .. } => "offset_faces_interior",
            Self::Face { .. } => "offset_faces_face",
            Self::Stopped => "offset_faces_stopped",
        }
    }
}

impl fmt::Display for OffsetFacesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFace { .. } => write!(f, "a face is not in the body"),
            Self::Repeated { .. } => write!(f, "a face is asked for twice"),
            Self::Interior { .. } => {
                write!(f, "a face has solid on both sides: no side to offset to")
            }
            Self::Face { .. } => write!(f, "a face has no offset"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl std::error::Error for OffsetFacesError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Face { cause, .. } => Some(cause),
            _ => None,
        }
    }
}

/// Why a join cannot be made ([`OffsetUnsupported::Join`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinWhy {
    /// [`Join::Round`](crate::Join::Round) is not built for this operation (a thicken;
    /// `offset_faces` and `shell` build it, research 80 `OF4`, research 74 §95).
    Round,
    /// [`Join::Round`](crate::Join::Round): the offsets part across the edge, but its two
    /// faces move by different distances, so no one ball rounds it.
    Unequal,
    /// [`Join::Round`](crate::Join::Round): whether the edge is convex or concave is not
    /// proved, or not the same along it, so whether its offsets part is not known.
    Convexity,
    /// [`Join::Extend`](crate::Join::Extend): the edge is a crease between two faces on
    /// certified nets that turns tangent at an end (their moves agree there), and its meet,
    /// solved station by station on the faces' exact offsets (row `PF1511`), does not settle.
    Crease,
}

/// What the offset executive does not do yet ([`OffsetError::Unsupported`]).
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum OffsetUnsupported {
    /// The edge cannot be joined by this join.
    Join {
        /// The edge; `None` where the join itself is not built.
        edge: Option<EdgeId>,
        /// Why.
        why: JoinWhy,
    },
    /// The face, or a neighbour across an edge of an asked face, is procedural (a sweep, an
    /// offset, a blend not carried as one): the general SSI reads no procedural surface yet
    /// (research 75 §13.27), so its edge meets are not made (`OF3n` as built).
    Kind {
        /// The face.
        face: FaceId,
    },
    /// An asked NURBS face's offset has no NURBS stand-in that holds the offset face
    /// (research 80 `OF3n`).
    Net {
        /// The face.
        face: FaceId,
        /// Why.
        why: NetWhy,
    },
    /// The offsets do not meet where the old edges and vertices can follow: an edge's ends
    /// meet or cross, a pair never meets, or a face's loops cross or two faces pass through
    /// each other. The offset changes the body's topology; resolving the crossing loops and
    /// closing the gaps by one merge is not built (`OF3a`'s open half). From
    /// [`crate::thicken`] of a spline sheet, also one the proof that the thickened sheet does
    /// not meet itself is not found for within its limits.
    TopologyChanges {
        /// The faces where it was found, in id order.
        faces: Vec<FaceId>,
    },
    /// [`Join::Round`](crate::Join::Round): the face is a cone that reaches its apex, and
    /// the offsets part there (a convex tip grown, a concave tip shrunk). The rounded join
    /// is a ball about the apex, which the extended join's sharp tip is not, and no edge
    /// carries it; a solid of revolution is built by its meridian section instead
    /// (research 74 §97, `CO18`).
    Apex {
        /// The cone face.
        face: FaceId,
    },
    /// The shell cannot be built this way yet ([`crate::shell`], research 80 `OF5`).
    Shell(ShellWhy),
    /// The sheet cannot be thickened or offset this way yet ([`crate::thicken`],
    /// [`crate::offset_sheet`]).
    Sheet(SheetWhy),
    /// A blend the offset touches cannot be carried this way (research 80 `OF6`).
    Blend {
        /// The blend face.
        face: FaceId,
        /// Why.
        why: BlendWhy,
    },
}

/// Why an asked NURBS face's offset has no stand-in ([`OffsetUnsupported::Net`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum NetWhy {
    /// The offset's fitted net is not certified within the approximation tolerance over its
    /// box, or the box is not proved free of folds.
    Uncertified,
    /// A moved round's fitted net is farther from the round moved along its normals than a
    /// tenth of the zone, at a point that judges it (row `PF742`).
    Apart,
}

/// Why a blend is not carried through an offset ([`OffsetUnsupported::Blend`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BlendWhy {
    /// The blend face is asked with a distance other than both its supports': its offset
    /// alone is no blend of its supports.
    Distance,
    /// Every support moves by one distance and the blend is one that is not moved in place:
    /// - a chamfer stored by its definition (a straight section): it is not tangent to its
    ///   supports, so its moved rails are not its net's rows, and their meets are not built;
    /// - a smooth round (G2 or higher): it parts from its supports so slowly beside its rails
    ///   that the check can't tell a moved net from one that crosses them (row `PF918`).
    NotExact,
    /// The blend meets another blend (a chain or a corner), and they are not a chain of rounds
    /// that all follow the asked faces.
    Chain,
    /// The blend's supports are not one face on each side.
    Supports,
    /// The blend's size is a law, offsets or setbacks: reblending those is not built.
    Size,
    /// The supports no longer meet in one edge after the offset.
    NoEdge,
    /// Something stands over the blend on its flat support (a boss past a rounded edge), and
    /// it does not come off the body, move with a moved support, or go back on the drafted
    /// or moved one, whole.
    Standing,
    /// A NURBS round's section across its rails is not read: the middle of a rail does not
    /// invert onto it to give its normal there (the pin's `BlendSectionNotFound`).
    NoSection,
}

/// How two loops of a face of the offset meet without crossing ([`OffsetError::WallsTouch`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum WallContact {
    /// They run along one another.
    RunAlong,
    /// They meet without crossing: tangent, or coming up to one another and going back on
    /// the same side.
    Touch,
}

/// Why a shell is not built ([`OffsetUnsupported::Shell`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ShellWhy {
    /// The open face's rim is not one face with one new hole: the offset of the open face
    /// keeps several loops (the open face had a hole, so the rim splits), or the face that
    /// takes the rim's outer loop has more than one.
    RimSplits {
        /// The open face.
        face: FaceId,
    },
    /// The body's faces bound more than one pair of shells (a body already hollow, or
    /// several solids).
    Shells,
    /// An inward shell with a feature standing on an open face that crosses onto a face
    /// tangent to it (a boss over a round's tangent edge): the cavity reaching the open face's
    /// plane would leave the feature held only along the curve where it meets that face, not
    /// a manifold solid (the pin's `FeatureOverhangsOpening`, #25732; `crate::overhang`).
    /// Decided from the input before anything is offset.
    OverhangsRound {
        /// The vertex where the feature's foot crosses the tangent edge.
        vertex: VertexId,
    },
}

/// Why a sheet is not thickened or offset ([`OffsetUnsupported::Sheet`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SheetWhy {
    /// The sheet has this many faces: only a sheet of one face is built (the joins between
    /// a sheet's faces are `OF3a`'s open half).
    Faces {
        /// The count.
        count: usize,
    },
    /// The face is not on a plane.
    NotPlane {
        /// The face.
        face: FaceId,
    },
    /// The edge is not a line or a circle, or the face uses it twice ([`crate::offset_sheet`]);
    /// for [`crate::thicken`], an edge with no faces or more than two, or a rim or smooth
    /// edge whose image on the offset is not built: not a line or circle in closed form, nor
    /// on an iso line of a spline face.
    Edge {
        /// The edge.
        edge: EdgeId,
    },
    /// The sheet falls into this many pieces (faces joined through edges): [`crate::thicken`]
    /// builds one piece, whose faces' natural normals give one side.
    Pieces {
        /// The count.
        count: usize,
    },
    /// The sheet has no consistent side across this edge (a Moebius band): the two faces'
    /// uses of it name opposite sides.
    NotOrientable {
        /// The edge.
        edge: EdgeId,
    },
    /// The faces meet at a sharp edge whose offsets do not meet in a line (two planes are
    /// built), or the edge is sharp in part of its length only.
    Crease {
        /// The edge.
        edge: EdgeId,
    },
    /// A vertex whose offset is not placed: where sharp edges end and the walls or offsets
    /// round it are not planes meeting in one point, or a rim vertex shared by more than
    /// one rim loop.
    Corner {
        /// The vertex.
        vertex: VertexId,
    },
    /// The rim edge's wall (the surface swept by the face's normal along it) is not a plane,
    /// cylinder or cone (the normal turns along the edge other than about a circle's axis),
    /// nor, on a spline face's rim, ruled between the rim's images.
    Wall {
        /// The edge.
        edge: EdgeId,
    },
    /// A spline face's offset has no certified net within the resolution, or its own surface
    /// no exact net (an offset surface).
    Net {
        /// The face.
        face: FaceId,
    },
}

/// A stage the shell or thicken builds through refused what it was given: the
/// operation's own defect, not the caller's.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetDefect {
    /// The result did not finish.
    Finish(FinishCause),
    /// A face's exact pcurves could not be written.
    Pcurve(PcurveWriteError),
    /// A table ran out of ids.
    Table(TableFull),
    /// A lineage the operation declared was refused.
    Lineage(LineageError),
    /// The sheet could not be moved.
    Transform(TransformError),
    /// A curve or surface of the result could not be made.
    Geometry,
    /// A sampled meet of two offsets (`owed` names which: [`Owed::TracedSpan`], a traced
    /// crease image; [`Owed::CreaseStations`], a crease met station by station) deviates
    /// from its samples by no finite distance: the trace failed, so whether and where the
    /// faces meet is unknown (row `PF1549`).
    NotFinite {
        /// The meet's sampled kind.
        owed: Owed,
    },
}

impl fmt::Display for OffsetUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Join { .. } => "the join of an edge is not built",
            Self::Kind { .. } => "a face is procedural, which the intersection does not read yet",
            Self::Net { .. } => "a NURBS face's offset has no certified net",
            Self::TopologyChanges { .. } => "the offsets change the body's topology",
            Self::Apex { .. } => "a cone's apex under a round join is not built",
            Self::Shell(_) => "this shell is not built yet",
            Self::Sheet(_) => "this sheet is not built yet",
            Self::Blend { .. } => "a blend cannot be carried through the offset",
        })
    }
}

impl fmt::Display for OffsetDefect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Finish(c) => write!(f, "the body did not finish: {c}"),
            Self::Pcurve(e) => write!(f, "a face's pcurves could not be written: {e}"),
            Self::Table(e) => write!(f, "{e}"),
            Self::Lineage(e) => write!(f, "a lineage was refused: {e}"),
            Self::Transform(e) => write!(f, "the sheet could not be moved: {e}"),
            Self::Geometry => f.write_str("a curve or surface of the result could not be made"),
            Self::NotFinite { owed } => f.write_str(if *owed == Owed::CreaseStations {
                "a crease met station by station deviates by no finite distance"
            } else {
                "a traced crease image deviates by no finite distance"
            }),
        }
    }
}

/// Why faces of a body have no offset ([`crate::offset_faces`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// No face was asked.
    NoFaces,
    /// The body was finished under another resolution than the operation's document.
    OtherDocument,
    /// A face's surface has no offset ([`crate::offset_surfaces`]: a face not in the body or
    /// asked twice, a face with solid on both sides, a collapse of its surface).
    Faces(OffsetFacesError),
    /// The offset leaves no solid: the faces' offsets enclose nothing. `short` is how far the
    /// deepest offset overshoots: for one inward distance `d` on every face, the largest
    /// inward distance that leaves a solid is `|d| - short` (half the least width of a
    /// block).
    Collapses {
        /// The overshoot, millimetres, zero or more.
        short: f64,
    },
    /// The offset leaves no solid where how far short is not measured: the moved faces of a
    /// body that is not convex wind round nothing (research 80 `OF3b`), or a body proved the
    /// intersection of its faces' sides, a sphere among them, is moved in until its moved
    /// sides hold nothing (PF1947, `crate::terms::inset`).
    NoSolid,
    /// Valid input this build cannot offset.
    Unsupported(OffsetUnsupported),
    /// The budget ran out before the offset's reach was decided.
    Exhausted,
    /// The offset's result could not be shown free of two faces passing through each other:
    /// the crossing search left the pair `a`, `b` (faces of the result, lower id first)
    /// undecided, for `why` (a spent share of the budget, a contact it cannot enclose, a
    /// tangent meeting). Not a change of topology and not a spent budget as such (PF2490).
    FacesUndecided {
        /// The lower face of the result.
        a: FaceId,
        /// The higher face of the result.
        b: FaceId,
        /// Why the search could not decide the pair.
        why: Why,
    },
    /// A stage the executive builds on failed for a reason the offset does not name (the
    /// replacement's refusal or defect). A context frame: the cause through
    /// [`std::error::Error::source`].
    Local(LocalError),
    /// The stop flag was set.
    Stopped,
    /// The wall asked does not fit ([`crate::shell`]): `room` is the largest wall that
    /// does. `face` is the face whose offset collapses first, or `None` where the offsets
    /// of the faces miss each other as a whole (a convex body of planes, read by the reach).
    WallTooThin {
        /// The face, where one face decides.
        face: Option<FaceId>,
        /// The largest wall the body has room for.
        room: Length,
        /// The wall asked.
        asked: Length,
    },
    /// A thickness is not finite, or not above the resolution where it must be.
    Thickness {
        /// The value, millimetres.
        value: f64,
    },
    /// The body is not one solid: a shell or a solid's offset needs every face between the
    /// solid and the void.
    NotSolid,
    /// The body is not a sheet: [`crate::thicken`] takes a body with no solid region.
    NotSheet,
    /// The point that names a thicken's side ([`crate::Thicken::Toward`]) is within the
    /// resolution of the sheet's plane, so it names no side.
    SideOnPlane {
        /// The point's signed distance from the plane, along the natural normal, millimetres.
        distance: f64,
    },
    /// Every face of the body is asked open: nothing is left to offset.
    AllOpen,
    /// The operation's own defect ([`OffsetDefect`]).
    Defect(OffsetDefect),
    /// [`Join::Round`](crate::Join::Round)'s tubes and balls on the extended offset are
    /// refused by the rolling ball (`scx_blend`, the row that builds it in
    /// [`InsertError::row`]). A context frame: the cause through
    /// [`std::error::Error::source`].
    Round(InsertError),
    /// A blend removed for the offset is refused when made again on the moved supports at
    /// its recorded size and section (research 80 `OF6`). A context frame: the cause through
    /// [`std::error::Error::source`].
    Reblend(InsertError),
    /// The tube [`Join::Round`](crate::Join::Round) caps a parting edge with folds over
    /// itself: past a radius of curvature of the edge on the offset's side
    /// ([`scx_bodyq::tube_regularity`], the pin's #13685 refusal). Its round's face would
    /// count the fold twice in its area while its volume cancels it.
    TubeFolds {
        /// The edge.
        edge: EdgeId,
        /// The largest tube radius proved regular, where one of the sizes tried is.
        largest: Option<Length>,
    },
    /// The tube about a parting edge is neither proved regular nor proved to fold within
    /// [`scx_bodyq::tube_regularity`]'s halvings.
    TubeNotCertified {
        /// The edge.
        edge: EdgeId,
    },
    /// The shell's Boolean of the body and its offset (where the rim is not one face gaining
    /// one hole: open faces that meet, an open face of several loops or with a pole) is
    /// refused. A context frame: the cause through [`std::error::Error::source`].
    Boolean(BooleanError),
    /// The cavity's ceiling under a bridged open face (`bridge`), taken as a sheet to
    /// thicken up to the open plane, is refused by [`crate::offset_sheets`]. A context frame:
    /// the cause through [`std::error::Error::source`].
    Ceiling(OffsetSheetsError),
    /// A face between two others that the move closes: its two sides, each where its surface
    /// meets the one across it, pass over each other, so the face would come out inside out
    /// (the pin's `FaceCloses`, #19904; [`crate::closes`]). The three surfaces are planes,
    /// cylinders and cones about one axis, every moved one moved by one distance. Named
    /// before the join's own refusal, where the join cannot follow the change.
    FaceCloses {
        /// The face that closes, of the input.
        face: FaceId,
        /// The two faces across its sides.
        beside: [FaceId; 2],
        /// How far its moved faces could move before it closes.
        largest: Length,
    },
    /// A moved plane passes where the kept sphere, cylinder or torus beside it ends, so no
    /// extension of that side meets it (the pin's `PastSide`, #18564; [`crate::closes`]).
    /// The two met at an angle before the move.
    PastSide {
        /// The moved face, of the input.
        face: FaceId,
        /// The face beside it whose surface ends.
        side: FaceId,
        /// How far the face could move and still meet the side.
        largest: Length,
    },
    /// A moved face's new surface passes a kept cylinder or cone it crossed at `vertex`, a
    /// corner of three faces whose third is a plane: no common point of the two near the
    /// corner, so the wall would have to be cut back or closed (the pin's `SideMissesFace`,
    /// #18252; [`scx_local::missed_wall`]).
    MissesWall {
        /// The moved face, of the input.
        face: FaceId,
        /// The kept wall.
        wall: FaceId,
        /// Their corner.
        vertex: VertexId,
        /// A certified distance from `vertex`, mm, within which the new surface and `wall`
        /// have no common point.
        clear: f64,
    },
    /// Two loops of a plane face of the offset touch without crossing, or run along one
    /// another: the offset walls they come from meet there along a line, so the offset pinches
    /// to nothing and bounds no solid (the pin's `WallsTouch`, solidcore#1442).
    WallsTouch {
        /// The face, of the offset body the join built.
        face: FaceId,
        /// How the loops meet.
        contact: WallContact,
    },
    /// A closed inward shell whose dome (a sphere face standing only on planes, holding its
    /// material inside) keeps its inset ball as a void of its own, and that ball touches the
    /// main cavity's inset of one of those planes at one point: the two voids would meet there
    /// and bound no manifold solid (the pin's `ShellVoidsTouch`, solidcraft#22788;
    /// [`crate::thin`]).
    VoidsTouch {
        /// The dome's face, of the input.
        face: FaceId,
        /// Where the two voids touch.
        at: Point3,
    },
    /// Edge `edge`'s section failed (`cause`, stalled or unresolved) where its two faces are
    /// proved tangent at an end of it that lies on a face not offset (a shell's open face),
    /// and both faces' sides part, so they are continued Ruled: the two offsets meet
    /// tangentially at that end's offset, off both faces in their continuations, a tangent
    /// contact of the section that the general intersector does not resolve (row PF2941).
    /// A slot lofted to a circle, shelled open at its bottom (its walls tangent where the
    /// slot's lines meet its arcs). The pin builds these; a capability gap, not an impossible
    /// input: the cause through [`std::error::Error::source`].
    TangentEndOutside {
        /// The edge, of the input.
        edge: EdgeId,
        /// The end where its faces are tangent, on the input.
        at: Point3,
        /// The section's own refusal.
        cause: SsiError,
    },
}

impl OffsetError {
    /// Whether this is a change of topology the join cannot follow: the routes that take
    /// another way past one ([`OffsetUnsupported::TopologyChanges`], or walls that touch)
    /// read it so.
    pub(crate) const fn changes_topology(&self) -> bool {
        matches!(
            self,
            Self::Unsupported(OffsetUnsupported::TopologyChanges { .. }) | Self::WallsTouch { .. }
        )
    }

    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFaces
            | Self::OtherDocument
            | Self::Collapses { .. }
            | Self::WallTooThin { .. }
            | Self::Thickness { .. }
            | Self::NotSolid
            | Self::NotSheet
            | Self::SideOnPlane { .. }
            | Self::AllOpen
            | Self::FaceCloses { .. }
            | Self::PastSide { .. }
            | Self::MissesWall { .. }
            | Self::WallsTouch { .. }
            | Self::VoidsTouch { .. }
            | Self::NoSolid => ErrorKind::Refused,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Faces(e) => e.kind(),
            Self::Unsupported(_)
            | Self::TubeFolds { .. }
            | Self::TubeNotCertified { .. }
            | Self::TangentEndOutside { .. } => ErrorKind::Unsupported,
            Self::Exhausted | Self::FacesUndecided { .. } => ErrorKind::Exhausted,
            Self::Local(e) => e.kind(),
            Self::Round(e) | Self::Reblend(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::Ceiling(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFaces => "offset_no_faces",
            Self::OtherDocument => "offset_other_document",
            Self::Faces(_) => "offset_face",
            Self::Collapses { .. } => "offset_collapses",
            Self::NoSolid => "offset_no_solid",
            Self::Unsupported(OffsetUnsupported::Join { .. }) => "offset_unsupported_join",
            Self::Unsupported(OffsetUnsupported::Kind { .. }) => "offset_unsupported_kind",
            Self::Unsupported(OffsetUnsupported::Net { .. }) => "offset_unsupported_net",
            Self::Unsupported(OffsetUnsupported::TopologyChanges { .. }) => {
                "offset_unsupported_topology_change"
            }
            Self::Unsupported(OffsetUnsupported::Apex { .. }) => "offset_unsupported_apex",
            Self::Unsupported(OffsetUnsupported::Shell(_)) => "offset_unsupported_shell",
            Self::Unsupported(OffsetUnsupported::Sheet(_)) => "offset_unsupported_sheet",
            Self::Unsupported(OffsetUnsupported::Blend { .. }) => "offset_unsupported_blend",
            Self::WallTooThin { .. } => "offset_wall_too_thin",
            Self::Thickness { .. } => "offset_thickness",
            Self::NotSolid => "offset_not_solid",
            Self::NotSheet => "offset_not_sheet",
            Self::SideOnPlane { .. } => "offset_side_on_plane",
            Self::AllOpen => "offset_all_open",
            Self::Defect(_) => "offset_defect",
            Self::Exhausted => "offset_exhausted",
            Self::FacesUndecided { .. } => "offset_faces_undecided",
            Self::Local(_) => "offset_local",
            Self::Round(_) => "offset_round",
            Self::Reblend(_) => "offset_reblend",
            Self::TubeFolds { .. } => "offset_tube_folds",
            Self::TubeNotCertified { .. } => "offset_tube_not_certified",
            Self::Boolean(_) => "offset_boolean",
            Self::Ceiling(_) => "offset_ceiling",
            Self::Stopped => "offset_stopped",
            Self::FaceCloses { .. } => "offset_face_closes",
            Self::PastSide { .. } => "offset_past_side",
            Self::MissesWall { .. } => "offset_misses_wall",
            Self::WallsTouch { .. } => "offset_walls_touch",
            Self::VoidsTouch { .. } => "offset_voids_touch",
            Self::TangentEndOutside { .. } => "offset_tangent_end_outside",
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFaces => f.write_str("no face was asked"),
            Self::OtherDocument => f.write_str("the body belongs to another document"),
            Self::Faces(_) => f.write_str("a face has no offset"),
            Self::Collapses { short } => {
                write!(f, "the offset leaves no solid: it overshoots by {short}")
            }
            Self::NoSolid => f.write_str("the offset leaves no solid"),
            Self::Unsupported(u) => write!(f, "offset not supported: {u}"),
            Self::Exhausted => f.write_str("the budget ran out deciding the offset's reach"),
            Self::FacesUndecided { a, b, why } => write!(
                f,
                "faces {a} and {b} of the offset could not be shown not to cross: {}",
                match why {
                    Why::Exhausted => "the search's share of the budget ran out",
                    Why::Precision => "the search cannot cut finer in floating point",
                    Why::AtAllowance => "their depth is the allowance, to the search's width",
                    Why::Enclosure => "a boundary could not be enclosed",
                    Why::Tangent => "they leave an edge in one direction",
                    Why::Contact => "they lie along each other",
                    Why::TangentCorner { .. } => "they are tangent at a corner they share",
                    _ => "the search could not settle it",
                }
            ),
            Self::Local(_) => f.write_str("the faces could not be put on their offsets"),
            Self::Stopped => f.write_str("stopped"),
            Self::WallTooThin { room, asked, .. } => write!(
                f,
                "a wall of {} does not fit on a face: the room is {}",
                asked.mm(),
                room.mm()
            ),
            Self::Thickness { value } => write!(f, "thickness {value} is not usable"),
            Self::NotSolid => f.write_str("the body is not one solid"),
            Self::NotSheet => f.write_str("the body is not a sheet"),
            Self::SideOnPlane { distance } => write!(
                f,
                "the point naming the side is {distance} from the sheet's plane: no side"
            ),
            Self::AllOpen => f.write_str("every face is asked open"),
            Self::Defect(d) => write!(f, "the result could not be built: {d}"),
            Self::Round(_) => f.write_str("the round join's tubes and balls could not be built"),
            Self::Reblend(_) => f.write_str("a blend could not be made again on the offset"),
            Self::Boolean(_) => f.write_str("the shell's Boolean with the offset was refused"),
            Self::Ceiling(_) => f.write_str("the ceiling under a bridged open face was refused as a sheet"),
            Self::TubeFolds { largest, .. } => match largest {
                Some(r) => write!(
                    f,
                    "the round's tube about an edge folds over itself; the largest radius proved \
                     regular there is {} mm",
                    r.mm()
                ),
                None => f.write_str(
                    "the round's tube about an edge folds over itself; no radius tried is \
                     proved regular",
                ),
            },
            Self::TubeNotCertified { .. } => f.write_str(
                "the round's tube about an edge is not proved regular or folding",
            ),
            Self::FaceCloses { largest, .. } => write!(
                f,
                "a face between its two neighbours closes: its faces can move at most {}",
                largest.mm()
            ),
            Self::PastSide { largest, .. } => write!(
                f,
                "a face moves past where its neighbouring face ends: it can move at most {}",
                largest.mm()
            ),
            Self::MissesWall { clear, .. } => write!(
                f,
                "a kept wall never meets a moved face's new surface: they are apart within {clear} of their corner"
            ),
            Self::WallsTouch { contact, .. } => f.write_str(match contact {
                WallContact::RunAlong => {
                    "two loops of an offset face run along one another, so the offset walls would meet there"
                }
                WallContact::Touch => {
                    "two loops of an offset face touch without crossing, so the offset walls would meet there"
                }
            }),
            Self::VoidsTouch { .. } => f.write_str(
                "a dome's inset ball would touch the main cavity at one point, so the two voids would meet there",
            ),
            Self::TangentEndOutside { .. } => f.write_str(
                "an edge's faces are tangent at an end on an open face, and the section of their offsets through that contact is not made",
            ),
        }
    }
}

impl std::error::Error for OffsetError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Faces(e) => Some(e),
            Self::Local(e) => Some(e),
            Self::Round(e) | Self::Reblend(e) => Some(e),
            Self::Boolean(e) => Some(e),
            Self::Ceiling(e) => Some(e),
            Self::TangentEndOutside { cause, .. } => Some(cause),
            _ => None,
        }
    }
}
