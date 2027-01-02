// Written for solidcorex. Apache-2.0.
//! Why a face or surface has no offset (research 80 §6c.3: a collapse is named, with the
//! size the offset would have and the distance at which it reaches zero).

use core::fmt;

use scx_blend::InsertError;
use scx_boolean::BooleanError;
use scx_brep::op::Done;
use scx_brep::{
    EdgeId, FaceId, FinishCause, LineageError, PcurveWriteError, TableFull, TransformError,
    VertexId,
};
use scx_check::Why;
use scx_local::LocalError;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_ssi::SsiError;
use scx_surface::blend::{Section, Size};
use scx_surface::{
    ApproximateError, Definition, OffsetError as SurfaceOffsetError, ProceduralError,
    RevolvedError, ScrewedError, Surface,
};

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

impl OffsetSurfaceError {
    /// The stop, or the caller's budget spent, as the operation's own error. `None` for a refusal of the offset
    /// itself: a fit past its aim and a check past its own halvings are such, though their kind is
    /// [`ErrorKind::Exhausted`] too.
    pub(crate) const fn halt(&self) -> Option<OffsetError> {
        match self {
            Self::Surface(SurfaceOffsetError::Definition(e)) => halt_of_definition(e),
            Self::Surface(
                SurfaceOffsetError::Revolved(RevolvedError::Exhausted)
                | SurfaceOffsetError::Screwed(ScrewedError::Exhausted),
            ) => Some(OffsetError::Exhausted),
            e if matches!(e.kind(), ErrorKind::Cancelled) => Some(OffsetError::Stopped),
            _ => None,
        }
    }
}

/// [`OffsetSurfaceError::halt`] of an offset by its definition.
pub(crate) const fn halt_of_definition(e: &ProceduralError) -> Option<OffsetError> {
    match e {
        ProceduralError::Fit(ApproximateError::Exhausted(_)) => Some(OffsetError::Exhausted),
        e if matches!(e.kind(), ErrorKind::Cancelled) => Some(OffsetError::Stopped),
        _ => None,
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

    /// The cause's stable name (62 D6); the face's own cause's for
    /// [`OffsetFacesError::Face`] (row `PF3739`).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFace { .. } => "offset_faces_no_face",
            Self::Repeated { .. } => "offset_faces_repeated",
            Self::Interior { .. } => "offset_faces_interior",
            Self::Face { cause, .. } => cause.name(),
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

/// How the offsets change a body's topology ([`OffsetUnsupported::TopologyChanges`]): the
/// pin's `OffsetCause`, with the entity it is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum TopologyCause {
    /// The gap the moved faces leave does not close, and what does not follow them.
    Gap(scx_local::GapCause),
    /// The two radii along a cut on a divided torus cannot be joined by a step.
    RingStep {
        /// The piece asked to move.
        face: FaceId,
    },
    /// A face's loop crosses itself, or another of its loops, on its new surface (the pin's `LoopsCross`).
    LoopCrossesItself {
        /// The face.
        face: FaceId,
    },
    /// Possible interference: a moved face may pass another whole on its way, which the edit
    /// would leave where it was. Read by heights, so the other may as well stand clear.
    MayPass {
        /// The moved face.
        face: FaceId,
        /// The one it may pass.
        passed: FaceId,
    },
    /// Two edges come to lie on one another: the faces beside them meet along a line and the
    /// material, or the space, between them is pinched to nothing there (row `PF9027`).
    EdgesMeet {
        /// The edges of the input that do; `None` for one that the offset first makes, between faces that
        /// share none there.
        edges: [Option<EdgeId>; 2],
    },
    /// Two shells that stood clear come to touch where they share no corner: the corner of a hollow on
    /// an edge or a face of a pocket. Nothing joins them there (row `PF9487`).
    ShellsMeet {
        /// What of the input meets, a vertex, an edge or a face of each shell; `None` for what the
        /// offset first makes.
        on: [Option<scx_brep::Entity>; 2],
    },
    /// A cylinder between two flat sides that is a round in their corner or a bore opened through
    /// them, by which side of its circle they meet on, and the enclosure of that corner does not
    /// tell (row PF9505). The two move by different edits.
    CornerUndecided {
        /// The cylinder's face.
        face: FaceId,
    },
    /// Two flanks of a thread, moved, leave less than the resolution between them at some radius of the
    /// thread, or are not shown to leave as much: neighbouring turns of its groove run into each other,
    /// or the groove closes (row `PF11388`). Past each other at every radius, the flanks' edges lie
    /// on helices that close up a turn further on, and the faces moved one by one would be a sound
    /// body with a groove that is not there.
    ThreadFlanksMeet {
        /// The two flanks.
        faces: [FaceId; 2],
    },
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
    /// The face, or a neighbour across an edge of an asked face, is held by its definition (a
    /// sweep, an offset, a blend not carried as one) and neither the blends' route nor its net
    /// carries it: the general SSI reads no such surface (research 75 §13.27), so its edge
    /// meets are not made (`OF3n` as built).
    Kind {
        /// The face.
        face: FaceId,
        /// What of it is not carried.
        why: KindWhy,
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
        /// What the offsets do there, where the route that found it can tell.
        cause: Option<TopologyCause>,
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
    /// A hole through a round beside a moved face: the round follows the face with the hole filled
    /// and drilled again after the move (`crate::bend_holes`, row `PF9349`), and this hole does
    /// not go back.
    Hole {
        /// The hole's faces, of the input, in id order.
        faces: Vec<FaceId>,
        /// Why.
        why: HoleWhy,
    },
}

/// Why a hole through a round does not go back after a move ([`OffsetUnsupported::Hole`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum HoleWhy {
    /// The faces it opens on do not run on over its openings.
    Fill,
    /// Its walls do not make a solid to drill with.
    Tool,
    /// The Boolean that drills it is refused.
    Drill,
    /// Drilled as far past its ends as the move takes the round and its own half width, it still
    /// ends inside the material.
    Short,
    /// Drilled so far, it goes through a second wall too.
    SecondWall,
    /// The moved body has no material left where it was.
    Gone,
    /// Another solid of the body stands in the drill's way and is not told from the hole's own, or
    /// touches it, or one lies in a hollow of the other, or the body holds a sheet, a wire or a vertex
    /// in space that setting the solid aside would lose. Or, whatever its solids, one of these lies
    /// in the drill's way, whole or in part.
    OtherSolid,
    /// The drill would take away a whole hollow or loose piece past the hole's end.
    Swallows,
}

/// What of a face held by its definition an offset does not carry
/// ([`OffsetUnsupported::Kind`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum KindWhy {
    /// A curvature-continuous round: its offset is no such round, and its net is not proved.
    SmoothRound,
    /// A round whose radius varies along its edge, beside faces it is not carried with.
    VaryingRound,
    /// Another round whose faces beside it are not the ones it was rolled on.
    Round,
    /// A chamfer not carried with the faces beside it.
    Chamfer,
    /// A swept, drafted or offset surface whose spline net is not proved close enough to it.
    Net,
}

impl KindWhy {
    /// The cause for a face on `surface`.
    pub(crate) fn of(surface: &Surface) -> Self {
        let Surface::Procedural(p) = surface else {
            return Self::Net;
        };
        let Definition::Blend(b) = p.definition() else {
            return Self::Net;
        };
        let blend = b.base().blend();
        match (blend.section(), blend.size()) {
            (Section::Smooth { .. }, _) => Self::SmoothRound,
            (Section::Chord, _) => Self::Chamfer,
            (_, Size::Law(_)) => Self::VaryingRound,
            _ => Self::Round,
        }
    }

    /// What is not carried, and what the caller can do.
    const fn text(self) -> &'static str {
        match self {
            Self::SmoothRound => {
                "is a curvature-continuous round, whose offset is not built yet; use a circular \
                 round there, or offset or shell the body before rounding it"
            }
            Self::VaryingRound => {
                "is a round of varying radius that cannot be moved with the faces beside it yet; \
                 offset or shell the body before rounding it"
            }
            Self::Round => {
                "is a round that cannot be moved with the faces beside it yet; offset or shell \
                 the body before rounding it"
            }
            Self::Chamfer => {
                "is a chamfer that cannot be moved with the faces beside it yet; offset or shell \
                 the body before chamfering it"
            }
            Self::Net => {
                "is a swept, drafted or offset surface whose spline form is not proved accurate \
                 enough to offset"
            }
        }
    }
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
    /// A thread's end round kept on its cap that stays (`crate::round_end`, row `PF4279`):
    /// its offset reads as no torus about the round's axis, or moved along the axis onto the
    /// cap it does not fit the cap.
    OffCap,
    /// A torus face taken on its exact image over a whole turn round the axis (row `PF5101`): the
    /// face's loops run past the turn by more than the zone (a seam that leans round the axis),
    /// or the net does not close, so a part of the face has no place on it.
    Turn,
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
    /// The face is the patch of a corner between two rounds that bend opposite ways, and
    /// the kernel could not reproduce it from them, by today's construction or the one before
    /// (row `PF8439`): it may be shaped by hand or made by a still older version. The edit would
    /// replace it. With the rounds taken off and made again the edit has a patch it knows.
    OtherPatch,
    /// The blend meets another blend (a chain or a corner), and they are not a chain of rounds
    /// that all follow the asked faces.
    Chain,
    /// Three rounds or more meet in one point with no other face there, so that one blend of them all may
    /// give another corner ([`BlendWhy::Chain`]), and which of them each new edge belongs to is not told:
    /// alike rounds between the same two faces, whose pieces of the edge can't be matched (row `PF9234`).
    WhichEdge,
    /// The blend's supports are not one face on each side.
    Supports,
    /// The blend's size is a law, offsets or setbacks: reblending those is not built.
    Size,
    /// The supports no longer meet in one edge after the offset.
    NoEdge,
    /// The supports' new edge `edge` runs on into an edge the input had that did not border
    /// the blend (a step's tread raised flush with the top beside it, its edge now one with
    /// the top's, rows `PF3484`, `PF3859`), and the stretch the blend was asked on is not cut
    /// from it exactly (an edge that is not a line, or no end of the sharp edge inside it):
    /// the blend made again would round past that stretch, onto an edge that was never
    /// picked. Where the cut is made, the blend goes back on its own stretch and ends against
    /// the sharp edge with a flat end wall.
    ///
    /// Also where the blend made again passes a narrow stop at its end and takes the sharp edge
    /// beyond it, `edge` (row `PF10396`).
    RunsOn {
        /// The edge of the offset body the round would run on along.
        edge: EdgeId,
    },
    /// Something stands over the blend on its flat support (a boss past a rounded edge), and
    /// it does not come off the body, move with a moved support, or go back on the drafted
    /// or moved one, whole.
    Standing,
    /// The face is a round to the body's resolution, but its rail `edge` is not tangent
    /// closely enough to read it as one, so it can be neither made again nor moved as an
    /// ordinary face (that would slide it off its supports, row `PF7932`).
    NotTangent {
        /// The rail.
        edge: EdgeId,
    },
    /// A round moved in place ends short of the corner it moves to: its mitre with the round
    /// beside it moves past the round's end (a wall outward at a corner its spline does not run
    /// on past), and the round is not run on there (row `PF9011`).
    Short,
    /// Made again beside the moved face, the round ends on a flat whose side runs along an edge of
    /// the face it stands on, and that edge is not cut back: the face would fold back on itself
    /// there (row `PF10396`).
    FoldsBack,
    /// The round is cut along its length by a relief or a slot, and beside the moved face it is not
    /// made again: the blend of its edge is refused, or the cut would no longer cut the round as it
    /// does (row `PF9490`).
    Cut {
        /// The wall that would no longer cut it, or the only one that runs along it. `None` where
        /// several do and which is in the way is not told.
        by: Option<FaceId>,
    },
    /// The round or chamfer round a boss's foot would be left hanging over the edge of the moved
    /// face or of a round that follows it (the pin's `hanging_feet`, row `PF10364`).
    Hanging,
    /// Two rounds that run into each other in an S, with both their flats or both of them asked, would
    /// have to shift sideways, and nothing says which of the two holds its place (#3771).
    WhichHolds,
    /// The round runs into the next one in an S, and would roll past the end of that one (#3771).
    PastEnd,
    /// The round runs into the next one in an S, and the body stands so far from the origin that rounding hides
    /// whether a wall as high as the resolution opens between them (#3771).
    InDoubt,
    /// A NURBS round's section across its rails is not read: the middle of a rail does not
    /// invert onto it to give its normal there (the pin's `BlendSectionNotFound`).
    NoSection,
    /// The face is a net that runs on smoothly into the moved face and into another one, as a
    /// round between them does, and it is not read as a round of one radius. Moved as an
    /// ordinary face it would be cut where the moved face now passes, and touch it no more
    /// (row `PF8350`). So too a round, a cylinder or a torus, that a third face cuts along its rails:
    /// a bar out of its side, or a slot in it (row `PF9819`).
    Unread,
    /// The ball of a corner is picked, and it can't go along with the rounds that meet in it: they
    /// would not all have its new radius, or would be gone (row `PF9762`). A ball that was not
    /// picked is made again, or not, as its rounds need.
    Ball,
    /// The round stops square at the round `at` of another radius, both tangent to one face there,
    /// and both grow with the body. Grown, they meet along a curve that starts in the point where
    /// they touch the face and each other, and that curve is not built (row `PF9234`).
    StopsAt {
        /// The round it stops at.
        at: FaceId,
    },
    /// The round is a tip between two flat sides, and cannot go along to where they meet once moved. Left
    /// where it is it would stand back from a side moved out by a step (row `PF9592`). Sides moved in cut
    /// the tip instead ([`WarningKind::RoundCutBySide`](scx_brep::op::WarningKind::RoundCutBySide)), and it
    /// is refused only where that is not built either.
    TipCannotFollow {
        /// What keeps it.
        why: TipWhy,
    },
}

/// What keeps a round tip from following a side ([`BlendWhy::TipCannotFollow`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TipWhy {
    /// Its sides could not be carried on to an edge they meet in.
    NoEdge,
    /// It could not be made again on the edge they now meet in, or lies past the end of a side there.
    NoRoom,
    /// Made again there it would take a hole of the part, or break into one.
    Hole,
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
    /// The body's faces bound more than one pair of shells and the shell is not taken shell
    /// by shell (`PF4579`): a body already hollow shelled outward or opened at a cavity's
    /// wall, or several solids.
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
    /// An inward shell with no face open whose Boolean of the body and its offset came out
    /// with no cavity: no region more than the body had, so the offset's walls were lost
    /// (the pin's `shell_with` refusal, #29729, issue #29727; row `PF4751`). Never the solid
    /// returned unchanged. A cavity gone under the resolution is not this: it is decided up
    /// front and warned ([`crate::shell`]).
    NoCavity,
    /// An inward shell whose cavity's source loses an open face: deleting the rounds the
    /// wall drops (`crate::drop`, `crate::sharpen`) took this opening with them (a ball where
    /// rounds meet, asked open with them dropped), so the cavity would be sealed there. The
    /// pin's defect "sharpening the shell cavity removed a selected opening"
    /// (`offset_faces::sharpen_inside_rounds`, #33441), here a refusal. Also any shell whose
    /// result still holds an open face as it was, whatever made it (row `PF7356`). Also a side a
    /// pocket cuts in pieces, some open, where a closed piece is not flat or not square to a face
    /// it meets at a concave edge, so that its own wall is not read (row `PF10232`). Also an
    /// opening that the material filling a pocket, grown by the wall, may stand under (row
    /// `PF10834`: the V between two bars' overlapping mouths, its two faces left closed).
    OpeningLost {
        /// The open face lost or narrowed, or the closed piece.
        face: FaceId,
    },
    /// An inward shell with a slot or notch whose floor, moved in, lands on the wall behind it
    /// (row `PF5723`, `crate::landing`), where the rest of the body's offset comes within the
    /// wall of the cut away from the faces the cut runs out through: the cut's walls may not
    /// be taken off that offset on their own.
    LandedCut {
        /// The floor that lands.
        face: FaceId,
    },
    /// A pocket with a thread whose turns run into each other at this wall (row `PF10713`,
    /// `crate::thread_bands`), where the pocket's filling is not read as that thread: its grown
    /// groove may not be taken off in bands, and no other way gives it.
    ThreadTurnsMeet {
        /// One of the thread's flanks.
        face: FaceId,
    },
    /// A pocket's wall in one plane with the outside of the body beside it (row `PF11361`), such that
    /// its thickness is not told apart from the cavity over that outside: no prism is made for it, as
    /// beside a wall that is not square to it, and the pocket grown whole would take out both.
    WallInCap {
        /// The pocket's wall.
        face: FaceId,
    },
    /// Open faces beside each other are one ball in pieces, each held as a net or a sphere of its own,
    /// and this one could not be put on the sphere of the others (row `PF7670`): opened apart, the
    /// cavity would end on each alone, a sound solid with a wrong volume.
    SplitBall {
        /// The piece.
        face: FaceId,
    },
    /// The hollow would touch itself along a line: a wall put outside a body that touches itself along
    /// this edge, as a plate whose round holes touch does (row `PF12294`). The body is the hollow there,
    /// touch and all, and the walls either side of the line could not be made. A closed wall round it
    /// may still build.
    HollowTouches {
        /// The body's edge it touches itself along.
        edge: EdgeId,
    },
}

/// Why the walls of three or more faces that meet in one edge are not joined there
/// ([`SheetWhy::Shared`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SharedWhy {
    /// No two of an even number of faces run on, and the two ways to pair neighbours into bends have
    /// the same sum of angles, within half a degree: neither is taken.
    PairsAlike,
    /// Which faces run on into each other is not clear: one has more than one possible
    /// continuation, or the proof leaves a pair open.
    Unclear,
    /// Faces that are one part elsewhere come back to the edge: the part would stand on itself.
    OnItself,
    /// The wall is not the same on both sides of the sheet, and which side each part grows to is
    /// not said.
    SideNotSaid,
}

impl SharedWhy {
    /// The cause in words.
    #[must_use]
    pub const fn words(&self) -> &'static str {
        match self {
            Self::PairsAlike => {
                "faces that meet in an edge pair into bends in two ways, and the angles of both add up to the same"
            }
            Self::Unclear => {
                "three or more faces meet in an edge and it is not clear which of them run on through it"
            }
            Self::OnItself => "a part of the sheet comes back to an edge it stands on itself",
            Self::SideNotSaid => {
                "three or more faces meet in an edge and the wall is not the same on both sides: which side each part grows to must be said"
            }
        }
    }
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
    /// for [`crate::thicken`], an edge with no faces, or a rim or smooth
    /// edge whose image on the offset is not built: not a line or circle in closed form, nor
    /// on an iso line of a spline face; or an edge of a spline face recorded farther off it than the
    /// resolution, unless it is an outer edge of a NURBS face that ends at its vertices, is less than
    /// 1000 resolutions off, leaves a resolution or more of a wall that stands on it, and has its curve on
    /// the face shown within a resolution of the face's net and of its offset's.
    Edge {
        /// The edge.
        edge: EdgeId,
    },
    /// Three or more faces meet in the edge and [`crate::thicken`] does not join them there (row
    /// `PF7243`).
    Shared {
        /// The edge.
        edge: EdgeId,
        /// Why.
        why: SharedWhy,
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
    /// Two neighbouring faces of the sheet face different ways: they run along the edge they
    /// share the same way, so one's natural normal is on the other's back side.
    /// [`crate::thicken`] grows a sheet one way and refuses it, naming the two faces (the
    /// pin's `thicken` refusal through `record_check::faces_facing_apart`, row `PF3086`): no
    /// one-way growth honours both faces' sides, and turning one silently would drop it.
    FacingApart {
        /// The two faces, the lower id first.
        faces: [FaceId; 2],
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
    /// The side of the sheet the point of [`Thicken::Toward`](crate::Thicken::Toward) lies on is not read: the
    /// nearest point of a face or edge is not found.
    Side(scx_bodyq::BodyqUnsupported),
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
    /// A body query the operation relies on failed on its own body (a draft's scan for the
    /// features it passes whole).
    Query(scx_bodyq::BodyqError),
}

impl fmt::Display for OffsetUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Self::Kind { face, why } = self {
            return write!(f, "face {} {}", face.raw(), why.text());
        }
        if let Self::TopologyChanges {
            cause: Some(TopologyCause::Gap(gap @ scx_local::GapCause::MeetingEnded { .. })),
            ..
        } = self
        {
            return write!(f, "{gap}");
        }
        f.write_str(match self {
            Self::Join { .. } => "the join of an edge is not built",
            // Written above, with its face.
            Self::Kind { .. } => "a face cannot be offset",
            Self::Net { .. } => "a NURBS face's offset folds or is not fitted within the tolerance",
            Self::TopologyChanges {
                cause: Some(TopologyCause::RingStep { .. }),
                ..
            } => "a step along the cut on the torus could not be built",
            Self::TopologyChanges { .. } => "the offsets change the body's topology",
            Self::Apex { .. } => "a cone's apex under a round join is not built",
            Self::Shell(ShellWhy::SplitBall { .. }) => {
                "the open pieces of a ball could not be put on one ball"
            }
            Self::Shell(ShellWhy::HollowTouches { .. }) => {
                "the hollow would touch itself along a line, because the body does"
            }
            Self::Shell(_) => "this shell is not built yet",
            Self::Sheet(SheetWhy::Shared { why, .. }) => why.words(),
            Self::Sheet(_) => "this sheet is not built yet",
            Self::Blend {
                why: BlendWhy::OtherPatch,
                ..
            } => {
                "could not reproduce the patch where two rounds meet, so the edit would replace it with another shape; remove the rounds, make them again, and repeat the edit"
            }
            Self::Blend {
                why: BlendWhy::Cut { .. },
                ..
            } => {
                "a relief or slot cuts the round beside the moved face, and the round could not be made again there"
            }
            Self::Blend {
                why: BlendWhy::Hanging,
                ..
            } => {
                "the round or chamfer round a boss's foot would be left hanging over the edge of the moved face or of a round that follows it"
            }
            Self::Blend {
                why: BlendWhy::Ball,
                ..
            } => {
                "the ball picked at a corner would be lost, because the rounds that meet in it would not all have its new radius; pick the rounds without the ball, or move them so that they stay equal"
            }
            Self::Blend {
                why: BlendWhy::StopsAt { .. },
                ..
            } => {
                "a round stops square at a round of another radius, and the wall that grows from both is not built"
            }
            Self::Blend {
                why: BlendWhy::TipCannotFollow { why },
                ..
            } => match why {
                TipWhy::NoEdge => {
                    "the round tip cannot follow the moved side, because its two sides could not be carried on to where they meet"
                }
                TipWhy::NoRoom => {
                    "the round tip cannot follow the moved side, because it could not be made again where the two sides now meet"
                }
                TipWhy::Hole => {
                    "the round tip cannot follow the moved side, because it would break into a hole of the part"
                }
            },
            Self::Blend { .. } => "a blend cannot be carried through the offset",
            Self::Hole { why, .. } => match why {
                HoleWhy::Fill => {
                    "a hole through a round beside the moved face could not be closed to move the round"
                }
                HoleWhy::Tool | HoleWhy::Drill => {
                    "a hole through a round beside the moved face could not be drilled again after the move"
                }
                HoleWhy::Short => {
                    "a hole through a round beside the moved face would end inside the moved part"
                }
                HoleWhy::SecondWall => {
                    "a hole through a round beside the moved face would go through a second wall of the moved part"
                }
                HoleWhy::OtherSolid => {
                    "a hole through a round beside the moved face cannot be drilled again clear of the body's other parts"
                }
                HoleWhy::Swallows => {
                    "a hole through a round beside the moved face would take away a hollow or a loose piece whole"
                }
                HoleWhy::Gone => {
                    "the move leaves nothing of a hole through a round beside the moved face"
                }
            },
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
            Self::Query(e) => write!(f, "a query of the body failed: {e}"),
            Self::NotFinite { owed } => f.write_str(if *owed == Owed::CreaseStations {
                "a crease met station by station deviates by no finite distance"
            } else {
                "a traced crease image deviates by no finite distance"
            }),
        }
    }
}

/// What bounds an inward wall that does not fit ([`OffsetError::WallTooThin`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum WallLimit {
    /// The body has no room for it: a face's size (a radius, a tube's) collapses at that
    /// wall, or the faces' offsets miss each other as a whole (the reach).
    Room,
    /// A face's offset folds at that wall: past the face's least radius of curvature on
    /// the side the wall moves to (the pin's `WallFolds`).
    Fold,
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
    /// undecided, for `why` (a spent share of the budget, a contact it cannot enclose, or the
    /// check could not separate the faces at their shared corner). Not a change of topology and
    /// not a spent budget as such (PF2490).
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
    /// The wall asked does not fit ([`crate::shell`]): `room` is the wall at or past which
    /// the body's offset collapses or folds, so an upper bound on any wall that builds, not
    /// the largest one that does. A wall short of it may still be refused (for a fold, the
    /// continuation the meets need may be undefined at it:
    /// [`OffsetError::ContinuationUndefined`]), and the pin's "largest wall that works" is
    /// the same number. Where `room` is a fold's, a search over the face by the pin's method,
    /// it is sampled ([`Owed::FoldWall`]). `face` is the face whose offset collapses first,
    /// or `None` where the offsets of the faces miss each other as a whole (a convex body of
    /// planes, read by the reach).
    WallTooThin {
        /// The face, where one face decides.
        face: Option<FaceId>,
        /// The wall the body has room for, by cause. Where a face's surface collapses, a wall
        /// that builds: its collapsing size left at two zones, a zone clear of the limit where
        /// the cavity is gone (`crate::shell`'s wall room, row PF3061). Where a face folds, the
        /// wall at or past which it folds, unshifted: an upper bound on any wall that builds
        /// (PF3342, sampled: [`Owed::FoldWall`]).
        room: Length,
        /// The wall asked.
        asked: Length,
        /// What bounds the wall: the body's room (a size collapsing, the reach) or a face's
        /// fold.
        limit: WallLimit,
    },
    /// The wall is short of the face's fold, but the offset's continuation past the face
    /// (the extension the meets with its neighbours need) is not defined at this wall: it
    /// turns back on itself over `cell` of the face's uv, outside the face's own box. Not
    /// [`OffsetError::WallTooThin`], whose room this wall is under; a thinner wall may build.
    ContinuationUndefined {
        /// The face whose continuation is undefined.
        face: FaceId,
        /// The wall asked, millimetres, positive.
        wall: Length,
        /// The part of the face's uv where no enclosure of the offset's normal exists.
        cell: Extent2d,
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
    /// count the fold twice in its area while its volume cancels it. [`ErrorKind::Refused`]:
    /// the distance is past what the edge's bend holds (the pin's `OffsetFolds` kind), and
    /// `largest` is the tube radius proved to build.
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
    /// before the join's own refusal, where the join cannot follow the change. Also a flat between
    /// a face left open and a wall, whose inset runs backwards past `largest` while the wall's does
    /// not end on the open face (`crate::strip::opening`).
    FaceCloses {
        /// The face that closes, of the input.
        face: FaceId,
        /// The two faces across its sides.
        beside: [FaceId; 2],
        /// How far its moved faces could move before it closes: this face's own limit, not a
        /// promise that the whole body takes that much, nor that no larger move builds.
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
    /// An inward shell where two planar faces face each other across material exactly twice
    /// the wall apart, so that their insets meet on one plane (a square boss inset by half its
    /// width): the material between them has no offset left (the pin's `WallsMeetAcross`,
    /// #18239; `crate::meeting`). Named only where the shell is refused otherwise.
    WallsMeetAcross {
        /// The first face of the narrowest such pair, of the input.
        face: FaceId,
        /// Half that pair's gap: the largest wall that fits.
        largest: Length,
    },
    /// The room test ([`crate::room`], the pin's `shell_wall_room`) shows no point inside the
    /// solid farther than `needs` from every offset face: a closed sheet thickened toward the
    /// space it encloses (the pin's `thicken_closed`, `NoRoom`, its `WallLeavesNoRoom`, row
    /// `PF4474`), faces moved in (row `PF4533`), or an inward shell's wall (the pin's
    /// `shell_with`, `WallLeavesNoRoom`, row `PF4924`). Named only where the op is refused
    /// otherwise. The search is sampled, so this is no proof that the wall does not fit, and
    /// `deepest` is no bound.
    NoRoom {
        /// The wall asked.
        wall: Length,
        /// How far in a witness had to be shown to be: the wall and five zones (half a zone
        /// for a closed shell's wall, the pin's `Margin::cavity_width`).
        needs: Length,
        /// The farthest from the offset faces any point the search reached inside was, by
        /// the closest-point solves, or for one planar face moved in its depth along the
        /// face's inward normal (not certified, not a bound on the room, never a safe move);
        /// `None` where it reached no point.
        deepest: Option<Length>,
    },
    /// A closed inward shell of two bosses whose cylinder sides cross along a reflex edge, where
    /// the wall parts their insets (radii less the wall, on the same axes) so that they miss
    /// each other or only touch: the edge has no offset, and the hollow would split under the
    /// bosses' shared top (the pin's `BossInsetsPart`, solidcraft#18284;
    /// `crate::thin::crossing_bosses`). Named only where the shell is refused otherwise.
    BossInsetsPart {
        /// The first boss's side face, of the input.
        face: FaceId,
        /// The wall every thinner one of which keeps the insets crossing; this one does not.
        below: Length,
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
    /// Whether the offset or a step of it ran out of budget or was stopped, however deep the
    /// error is wrapped: no refusal, so no other way is tried past it (row PF9764). Faces left
    /// undecided ([`Self::FacesUndecided`]) are an answer of the search, not a spent budget.
    pub(crate) const fn spent(&self) -> bool {
        !matches!(self, Self::FacesUndecided { .. })
            && matches!(self.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled)
    }

    /// Whether the grant ran out in it: [`Self::spent`], or faces left undecided because the caller's budget ended, not the
    /// search's own limit. A route that declines on it would have a refusal stand that nothing shows.
    pub(crate) const fn out_of_work(&self) -> bool {
        self.spent()
            || matches!(
                self,
                Self::FacesUndecided {
                    why: Why::Exhausted,
                    ..
                }
            )
    }

    /// Whether this says of the input that it is not to be made this way: a named refusal, or a search
    /// that left faces undecided. Then another construction may be tried. After a stop, a spent budget
    /// or a defect none may.
    pub(crate) const fn declines(&self) -> bool {
        matches!(self, Self::FacesUndecided { .. })
            || matches!(self.kind(), ErrorKind::Refused | ErrorKind::Unsupported)
    }

    /// The offset's error where a step's error of `kind` is a stop or a spent budget; `None` for a
    /// refusal or a defect of the step, which its caller reads.
    pub(crate) const fn of_spent(kind: ErrorKind) -> Option<Self> {
        match kind {
            ErrorKind::Cancelled => Some(Self::Stopped),
            ErrorKind::Exhausted => Some(Self::Exhausted),
            _ => None,
        }
    }

    /// The offset's error for one of a reading that only spends and polls: the stop and the spent budget
    /// as its own.
    pub(crate) fn of_read(e: LocalError) -> Self {
        Self::of_spent(e.kind()).unwrap_or(Self::Local(e))
    }

    /// Whether a move that this refused may still be made so that it stops ([`scx_local::EndsPassed::open`]).
    pub(crate) fn may_stop(&self) -> Option<Vec<FaceId>> {
        match self {
            Self::Local(e) => scx_local::EndsPassed::open(e),
            // It goes out through the part's far side; or the request itself is wrong, which no other construction cures.
            Self::NoRoom { .. }
            | Self::OtherDocument
            | Self::Faces(
                OffsetFacesError::NoFace { .. }
                | OffsetFacesError::Repeated { .. }
                | OffsetFacesError::Interior { .. },
            ) => None,
            _ => matches!(self.kind(), ErrorKind::Refused | ErrorKind::Unsupported).then(Vec::new),
        }
    }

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
            | Self::ContinuationUndefined { .. }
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
            | Self::BossInsetsPart { .. }
            | Self::WallsMeetAcross { .. }
            | Self::NoRoom { .. }
            | Self::TubeFolds { .. }
            | Self::NoSolid => ErrorKind::Refused,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Faces(e) => e.kind(),
            Self::Unsupported(_)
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

    /// The cause's stable name (62 D6): a context frame's cause's own for
    /// [`OffsetError::Faces`], [`OffsetError::Round`], [`OffsetError::Reblend`],
    /// [`OffsetError::Boolean`] and [`OffsetError::Ceiling`], so the refusal names what stopped
    /// it (row `PF3739`, as `scx_blend::PlanError::name` since `PF3727`).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFaces => "offset_no_faces",
            Self::OtherDocument => "offset_other_document",
            Self::Faces(e) => e.name(),
            Self::Collapses { .. } => "offset_collapses",
            Self::NoSolid => "offset_no_solid",
            Self::Unsupported(OffsetUnsupported::Join { .. }) => "offset_unsupported_join",
            Self::Unsupported(OffsetUnsupported::Kind { .. }) => "offset_unsupported_kind",
            Self::Unsupported(OffsetUnsupported::Net { .. }) => "offset_unsupported_net",
            Self::Unsupported(OffsetUnsupported::TopologyChanges { .. }) => {
                "offset_unsupported_topology_change"
            }
            Self::Unsupported(OffsetUnsupported::Apex { .. }) => "offset_unsupported_apex",
            Self::Unsupported(OffsetUnsupported::Hole { .. }) => "offset_unsupported_hole",
            Self::Unsupported(OffsetUnsupported::Shell(_)) => "offset_unsupported_shell",
            Self::Unsupported(OffsetUnsupported::Sheet(_)) => "offset_unsupported_sheet",
            Self::Unsupported(OffsetUnsupported::Blend { .. }) => "offset_unsupported_blend",
            Self::WallTooThin { .. } => "offset_wall_too_thin",
            Self::ContinuationUndefined { .. } => "offset_continuation_undefined",
            Self::Thickness { .. } => "offset_thickness",
            Self::NotSolid => "offset_not_solid",
            Self::NotSheet => "offset_not_sheet",
            Self::SideOnPlane { .. } => "offset_side_on_plane",
            Self::AllOpen => "offset_all_open",
            Self::Defect(_) => "offset_defect",
            Self::Exhausted => "offset_exhausted",
            Self::FacesUndecided { .. } => "offset_faces_undecided",
            Self::Local(_) => "offset_local",
            Self::Round(e) | Self::Reblend(e) => e.name(),
            Self::TubeFolds { .. } => "offset_tube_folds",
            Self::TubeNotCertified { .. } => "offset_tube_not_certified",
            Self::Boolean(e) => e.name(),
            Self::Ceiling(e) => e.name(),
            Self::Stopped => "offset_stopped",
            Self::FaceCloses { .. } => "offset_face_closes",
            Self::PastSide { .. } => "offset_past_side",
            Self::MissesWall { .. } => "offset_misses_wall",
            Self::WallsTouch { .. } => "offset_walls_touch",
            Self::VoidsTouch { .. } => "offset_voids_touch",
            Self::BossInsetsPart { .. } => "offset_boss_insets_part",
            Self::WallsMeetAcross { .. } => "offset_walls_meet_across",
            Self::NoRoom { .. } => "offset_no_room",
            Self::TangentEndOutside { .. } => "offset_tangent_end_outside",
        }
    }

    /// The row that builds what was refused, where one names it: the rolling ball's own
    /// ([`InsertError::row`]) for [`OffsetError::Round`] and [`OffsetError::Reblend`], and
    /// `PF2941` for [`OffsetError::TangentEndOutside`] (the pin builds that offset); `None`
    /// for a refusal of the input and for a route no row names yet.
    #[must_use]
    pub const fn row(&self) -> Option<&'static str> {
        match self {
            Self::Round(e) | Self::Reblend(e) => e.row(),
            Self::TangentEndOutside { .. } => Some("PF2941"),
            _ => None,
        }
    }
}

impl OffsetError {
    /// A move's error as the offset's: a move that leaves nothing is [`Self::NoSolid`].
    pub(crate) fn of_move(e: LocalError) -> Self {
        match e {
            LocalError::Refused(scx_local::LocalRefusal::Move(
                scx_local::MoveRefusal::NoSolid { .. },
            )) => Self::NoSolid,
            e => Self::Local(e),
        }
    }

    /// [`Self::of_move`] of a step's error: a stop is this operation's stop, and a budget spent its own.
    pub(crate) fn of_step(e: LocalError) -> Self {
        Self::of_spent(e.kind()).unwrap_or_else(|| Self::of_move(e))
    }
}

/// `made`, or [`OffsetError::NoSolid`] where it has no face left: what an operation of this crate
/// hands out is never a body of nothing.
pub(crate) fn something_left<K>(made: Done<K>) -> Result<Done<K>, OffsetError> {
    if made.body.faces().next().is_none() {
        return Err(OffsetError::NoSolid);
    }
    Ok(made)
}

/// The most places a sentence names; [`Located::loci`](scx_brep::Located::loci) holds them all.
const PLACES_SAID: usize = 8;

/// Writes the entities and points of `loci` after a sentence, in their order: the first
/// [`PLACES_SAID`], each once, and how many more there are; nothing for none. Past those named an
/// entity counts once and a point as often as it is listed.
fn places(f: &mut fmt::Formatter<'_>, loci: &[scx_brep::Locus]) -> fmt::Result {
    let mut said: Vec<scx_brep::Locus> = Vec::new();
    // the entities past the places said, each once (points past them are few and all counted)
    let (mut more, mut seen) = (0_usize, std::collections::BTreeSet::new());
    for &at in loci {
        if said.contains(&at) {
            continue;
        }
        if said.len() == PLACES_SAID {
            let new = match at {
                scx_brep::Locus::Entity(e) => seen.insert(e),
                _ => true,
            };
            more += usize::from(new);
            continue;
        }
        f.write_str(if said.is_empty() { " (at " } else { ", " })?;
        match at {
            scx_brep::Locus::Entity(e) => write!(f, "{e}")?,
            scx_brep::Locus::Point(p) => write!(f, "[{}, {}, {}]", p.x, p.y, p.z)?,
            // a kind of place with no words here yet
            _ => f.write_str("a place")?,
        }
        said.push(at);
    }
    if more > 0 {
        write!(f, " and {more} more")?;
    }
    if said.is_empty() {
        Ok(())
    } else {
        f.write_str(")")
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
                    Why::Ceiling => "the search reached its own limit",
                    Why::Precision => "the search cannot cut finer in floating point",
                    Why::AtAllowance => "their depth is the allowance, to the search's width",
                    Why::Enclosure => "a boundary could not be enclosed",
                    Why::Tangent => "they leave an edge in one direction",
                    Why::Contact => "they lie along each other",
                    Why::TangentCorner { .. } => {
                        "the check could not separate the faces at their shared corner"
                    }
                    _ => "the search could not settle it",
                }
            ),
            Self::Local(e) => {
                write!(f, "the faces could not be put on their offsets: {e}")?;
                places(f, &scx_brep::Located::loci(e))
            }
            Self::Stopped => f.write_str("stopped"),
            Self::WallTooThin {
                room, asked, limit, ..
            } => write!(
                f,
                "a wall of {} does not fit on a face: a wall of {} or more {} it (an upper \
                 bound on any wall that builds)",
                asked.mm(),
                room.mm(),
                match limit {
                    WallLimit::Room => "collapses",
                    WallLimit::Fold => "folds",
                }
            ),
            Self::ContinuationUndefined { face, wall, .. } => write!(
                f,
                "the continuation past face {} is not defined at a wall of {}: its offset \
                 turns back on itself beyond the face",
                face.raw(),
                wall.mm()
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
                "a face moves past where its neighbouring face ends: a move of less than {} mm stays short of that",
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
            Self::WallsMeetAcross { largest, .. } => write!(
                f,
                "the wall reaches half the width between two opposite faces of a boss; the largest wall that fits is {}",
                largest.mm()
            ),
            Self::NoRoom { wall, deepest, .. } => match deepest {
                Some(d) => write!(
                    f,
                    "no room inside for a wall of {}: the deepest point found is {} from the faces",
                    wall.mm(),
                    d.mm()
                ),
                None => write!(f, "no room inside for a wall of {}", wall.mm()),
            },
            Self::BossInsetsPart { below, .. } => write!(
                f,
                "the wall parts the insets of two bosses whose sides cross, so there is no offset where the sides meet; a wall must be thinner than {}",
                below.mm()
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

impl scx_brep::Located for BlendWhy {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::RunsOn { edge } | Self::NotTangent { edge } => edge.loci(),
            Self::Cut { by } => by.map_or_else(Vec::new, |f| f.loci()),
            Self::StopsAt { at } => at.loci(),
            Self::Distance
            | Self::Hanging
            | Self::NotExact
            | Self::OtherPatch
            | Self::Chain
            | Self::WhichEdge
            | Self::WhichHolds
            | Self::PastEnd
            | Self::InDoubt
            | Self::Supports
            | Self::Size
            | Self::NoEdge
            | Self::Standing
            | Self::NoSection
            | Self::Unread
            | Self::Short
            | Self::FoldsBack
            | Self::TipCannotFollow { .. }
            | Self::Ball => Vec::new(),
        }
    }
}

impl scx_brep::Located for OffsetDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Finish(c0) => c0.loci(),
            Self::Pcurve(c0) => c0.loci(),
            Self::Lineage(c0) => c0.loci(),
            Self::Transform(c0) => c0.loci(),
            Self::Query(c0) => c0.loci(),
            Self::Table(..) | Self::Geometry | Self::NotFinite { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for OffsetError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Faces(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::FacesUndecided { a, b, why } => [a.loci(), b.loci(), why.loci()].concat(),
            Self::Local(c0) => c0.loci(),
            Self::WallTooThin { face, .. } => face.loci(),
            Self::ContinuationUndefined { face, .. }
            | Self::WallsTouch { face, .. }
            | Self::WallsMeetAcross { face, .. }
            | Self::BossInsetsPart { face, .. } => face.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Round(c0) | Self::Reblend(c0) => c0.loci(),
            Self::TubeFolds { edge, .. } | Self::TubeNotCertified { edge } => edge.loci(),
            Self::Boolean(c0) => c0.loci(),
            Self::Ceiling(c0) => c0.loci(),
            Self::FaceCloses { face, beside, .. } => [face.loci(), beside.loci()].concat(),
            Self::PastSide { face, side, .. } => [face.loci(), side.loci()].concat(),
            Self::MissesWall {
                face, wall, vertex, ..
            } => [face.loci(), wall.loci(), vertex.loci()].concat(),
            Self::VoidsTouch { face, at } => [face.loci(), at.loci()].concat(),
            Self::TangentEndOutside { edge, at, cause } => {
                [edge.loci(), at.loci(), cause.at().loci()].concat()
            }
            Self::NoFaces
            | Self::OtherDocument
            | Self::Collapses { .. }
            | Self::NoSolid
            | Self::Exhausted
            | Self::Stopped
            | Self::Thickness { .. }
            | Self::NotSolid
            | Self::NotSheet
            | Self::SideOnPlane { .. }
            | Self::AllOpen
            | Self::NoRoom { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for OffsetFacesError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFace { face }
            | Self::Repeated { face }
            | Self::Interior { face }
            | Self::Face { face, .. } => face.loci(),
            Self::Stopped => Vec::new(),
        }
    }
}

impl scx_brep::Located for OffsetUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Join { edge, .. } => edge.loci(),
            Self::Kind { face, .. } | Self::Net { face, .. } | Self::Apex { face } => face.loci(),
            Self::TopologyChanges { faces, .. } | Self::Hole { faces, .. } => faces.loci(),
            Self::Shell(c0) => c0.loci(),
            Self::Sheet(c0) => c0.loci(),
            Self::Blend { face, why } => [face.loci(), why.loci()].concat(),
        }
    }
}

impl scx_brep::Located for SheetWhy {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotPlane { face } | Self::Net { face } => face.loci(),
            Self::Edge { edge }
            | Self::Shared { edge, .. }
            | Self::NotOrientable { edge }
            | Self::Crease { edge }
            | Self::Wall { edge } => edge.loci(),
            Self::FacingApart { faces } => faces.loci(),
            Self::Corner { vertex } => vertex.loci(),
            Self::Side(why) => why.loci(),
            Self::Faces { .. } | Self::Pieces { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for ShellWhy {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::RimSplits { face }
            | Self::OpeningLost { face }
            | Self::LandedCut { face }
            | Self::ThreadTurnsMeet { face }
            | Self::WallInCap { face }
            | Self::SplitBall { face } => face.loci(),
            Self::OverhangsRound { vertex } => vertex.loci(),
            Self::HollowTouches { edge } => edge.loci(),
            Self::Shells | Self::NoCavity => Vec::new(),
        }
    }
}
