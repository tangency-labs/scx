// Written for solidcorex. Apache-2.0.
//! Why a loft was not made: the causes of [`MakeError::Loft`](crate::MakeError::Loft).

use core::fmt;

use scx_brep::op::LoftFault;
use scx_curve::{CurveError, PropertyError};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsError;
use scx_nurbs_surface::NurbsSurfaceError;
use scx_nurbs_surface::fit::SurfaceFitError;
use scx_nurbs_surface::skin::SkinError;
use scx_planar::SegmentKind;
use scx_surface::SurfaceError;

use super::guide::WireAt;
use super::pair::PairError;
use crate::sweep::RailFault;

/// Which end of a loft.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum End {
    /// The first section's.
    Start,
    /// The last section's.
    End,
}

impl End {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Start => "start",
            Self::End => "end",
        }
    }
}

/// Why a drafted end's section is not one it follows exactly ([`LoftRefusal::DraftNotExact`]):
/// a drafted end leaves along the drafted extrusion of one closed loop of lines and circle
/// arcs whose corners join two lines or are smooth.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum DraftMiss {
    /// The sections are open: a draft leans outward from a loop's inside (the pin's "a drafted
    /// end needs a closed section").
    Open,
    /// The section does not wind about the end's direction.
    NoWinding,
    /// A piece is neither a line nor a circle arc about the end's direction, by type or as
    /// proved ([`Segment::exact_form`](scx_planar::Segment::exact_form)).
    NotLineOrArc,
    /// A corner where a circle arc meets another piece without joining it smoothly.
    ArcCorner,
    /// A corner of two lines whose drafted planes share no line that rises from the section.
    NoRise,
}

impl DraftMiss {
    /// The reason in words.
    #[must_use]
    pub const fn describe(self) -> &'static str {
        match self {
            Self::Open => "its section is not closed",
            Self::NoWinding => "its section does not wind about the end's direction",
            Self::NotLineOrArc => "a piece of its section is neither a line nor a circle arc",
            Self::ArcCorner => "a circle arc of its section meets a corner",
            Self::NoRise => {
                "two lines of its section meet where their drafted planes share no rising line"
            }
        }
    }
}

/// `x` to two figures, the nearest.
pub(super) fn two_figures(x: f64) -> f64 {
    format!("{x:.1e}").parse().unwrap_or(x)
}

/// What a [`LoftRefusal::WallsCross`] found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Crossed {
    /// Two walls that would go through each other.
    Walls,
    /// One flat wall that turns round, its own two rails changing places: what is beside it was
    /// not looked at.
    Width,
    /// The whole wall, which runs through its own centre between two sections and back through
    /// it: a lobe between that no section asks for (PF7644).
    Centre,
}

/// An end angle to try for a loft refused as [`LoftRefusal::WallsCross`], everything else as asked
/// (PF8730): a suggestion. The loft's skin at that angle was made, found regular and passed the
/// screen for crossing walls, which leaves open what it cannot decide; no body was made. It was
/// found by halving, so an angle nearer the one asked may do too.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Apart {
    /// The end whose angle it is.
    pub end: End,
    /// The angle ([`Leave::angle`](super::Leave::angle), radians), between 0 and the one asked.
    pub angle: f64,
}

/// Why the input of a loft is refused: the caller can change it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LoftRefusal {
    /// A loft needs two sections at least.
    TooFewSections {
        /// How many were given.
        count: usize,
    },
    /// A section's segments do not join end to start within the resolution, round to the
    /// first, or a section has none.
    Open {
        /// Which section.
        section: usize,
        /// Which segment does not end where the next starts.
        segment: usize,
    },
    /// A segment of a section has no length: an arc of no turn or no radius, a circle of no
    /// radius or an elliptical arc of no turn, any of a section that is points only, or a curve of
    /// one point in a section matched curve by curve whose partner has a length. Every other
    /// segment that is one point within the resolution is left out.
    Degenerate {
        /// Which section.
        section: usize,
        /// Which segment.
        segment: usize,
    },
    /// A coordinate of a section is not finite.
    NotFinite {
        /// Which section.
        section: usize,
    },
    /// A square end's weight is not a finite number above 0, or is so large that the end's
    /// derivative (the weight times a control point's chord to the next section over the
    /// parameter step) overflows.
    Weight {
        /// Which end.
        end: End,
        /// The weight given.
        value: f64,
    },
    /// A square end fixes a number of derivatives across its section outside 1 to
    /// [`SQUARE_MOST_ORDER`](super::build::SQUARE_MOST_ORDER) (the pin's `Error::Argument`).
    Order {
        /// Which end.
        end: End,
        /// The order given.
        order: usize,
    },
    /// A drafted end's draft is not a number within
    /// [`DRAFT_MOST_ANGLE`](super::build::DRAFT_MOST_ANGLE) either way (the pin's
    /// `Error::Argument`).
    Draft {
        /// Which end.
        end: End,
        /// The draft given, radians.
        value: f64,
    },
    /// A drafted end's section is not one a drafted end follows exactly ([`DraftMiss`]).
    DraftNotExact {
        /// Which end.
        end: End,
        /// Why.
        why: DraftMiss,
    },
    /// A square end's section lies in no plane (a straight section, or one off any plane):
    /// it has none to be square to (the pin's `section_spans_plane`).
    SquareOffPlane {
        /// Which end.
        end: End,
    },
    /// A square end's neighbouring section has its centre within the resolution of the end
    /// section's plane: the end has no side to leave to.
    NoSide {
        /// Which end.
        end: End,
    },
    /// The second section's centre is within the resolution of the first section's plane:
    /// the loft has no direction to run in.
    StepInPlane,
    /// The tolerance of a guided loft is not above the document's resolution.
    Tolerance {
        /// The tolerance given, in mm.
        value: f64,
    },
    /// A guide's node is outside its rail's or the skin's domain.
    Node {
        /// Which rail.
        rail: usize,
        /// Which wire.
        wire: usize,
    },
    /// A guide gave no node, or a station of another form than the sections'.
    Guide {
        /// Which wire.
        wire: usize,
    },
    /// A rail loft given no rail or more than [`MAX_RAILS`](super::MAX_RAILS).
    Rails {
        /// The count given.
        count: usize,
    },
    /// A rail does not cross a wire's plane once.
    RailCrossing {
        /// Which rail.
        rail: usize,
        /// Which wire.
        at: WireAt,
        /// Why.
        fault: RailFault,
    },
    /// A rail meets a section (crosses its plane, or for a section in space passes nearest)
    /// farther from it than both the resolution and the loft's tolerance; within the
    /// tolerance it is held through the section's point ([`RailHeld`](super::RailHeld)).
    OffSection {
        /// Which rail.
        rail: usize,
        /// Which section.
        section: usize,
    },
    /// A connector has no point on a section: a segment that is not there, a fraction of it
    /// outside 0 to 1, or no point given ([`Loft::with_connectors`](super::Loft::with_connectors)).
    ConnectorOffSection {
        /// Which connector.
        connector: usize,
        /// Which section.
        section: usize,
    },
    /// Two connectors meet on a section, but not on every one.
    ConnectorsCoincide {
        /// The earlier connector.
        first: usize,
        /// The later.
        second: usize,
        /// Which section.
        section: usize,
    },
    /// Two connectors come round, or along, a section in another order than the first one.
    ConnectorsCross {
        /// The earlier connector.
        first: usize,
        /// The later.
        second: usize,
        /// Which section.
        section: usize,
    },
    /// A connector and a rail come round a section in another order than round the first, or meet
    /// on some sections only.
    ConnectorCrossesRail {
        /// Which connector.
        connector: usize,
        /// Which rail.
        rail: usize,
        /// Which section.
        section: usize,
    },
    /// Two rails come round a section with connectors in another order than round the first.
    RailsCross {
        /// The earlier rail.
        first: usize,
        /// The later.
        second: usize,
        /// Which section.
        section: usize,
    },
    /// A connector is at the end of an open section, but not of every one
    /// ([`loft_open`](super::loft_open)).
    ConnectorAtEnd {
        /// Which connector.
        connector: usize,
        /// A section it is at the end of.
        section: usize,
    },
    /// A [`Leave`](super::Leave)'s strength is not a number above 0 and below
    /// [`LEAVE_STRENGTH_BELOW`](super::LEAVE_STRENGTH_BELOW).
    LeaveStrength {
        /// Which end.
        end: End,
        /// The strength given.
        value: f64,
    },
    /// A [`Leave`](super::Leave)'s angle is not a number within
    /// [`LEAVE_MOST_ANGLE`](super::LEAVE_MOST_ANGLE) either way.
    LeaveAngle {
        /// Which end.
        end: End,
        /// The angle given (radians).
        value: f64,
    },
    /// An end with an angle or a strength beside one square to its section.
    LeaveBesideSquare,
    /// An angle at an end section whose control points do not lie in one plane, or that
    /// sweeps no area about its normal.
    LeaveOffPlane {
        /// Which end.
        end: End,
    },
    /// The loft leaves an end along the section's plane, or its angle turns a corner of it
    /// into the plane: no side to turn towards.
    LeaveTurnedFlat {
        /// Which end.
        end: End,
    },
    /// The angle turns a corner of an end section along one of the corner's sides: the
    /// wall there leaves the section within the flat-corner angle of the side's tangent (the
    /// surface check's half degree, [`scx_surface::partials_flat`]), so it has no normal at
    /// the corner. Near a cusp the corner's two turned walls meet along a line that closes
    /// onto the sides.
    LeaveAlongSide {
        /// Which end.
        end: End,
    },
    /// The walls of a loft with an angle or a strength at an end are not proved free of
    /// zero normals, or, where the free wall is one made again by the planes' heights, not proved to
    /// rise from the first section to the last. They may fold; that they do is not said.
    LeaveFolds {
        /// Whether the first end's leave is not the default.
        first: bool,
        /// Whether the last end's leave is not the default.
        last: bool,
    },
    /// An angle or a strength on a sheet lofted at a degree below the cubic across its
    /// sections ([`loft_sheet`](super::loft_sheet)).
    LeaveDegree {
        /// The degree asked.
        degree: usize,
        /// How many sections.
        sections: usize,
    },
    /// An angle or a strength on a loft that is not a plain loft through sections (rails,
    /// guides, spirals, or to a point).
    LeaveNotPlain,
    /// A corner ([`Loft::with_corners`](super::Loft::with_corners)) at a section that is not an
    /// inner one after the corner before, with fewer than four sections to either side of it up
    /// to the next corner or end, beside an end that is not free, or on a loft that is not a
    /// plain loft through sections.
    Corner {
        /// The section.
        section: usize,
    },
    /// A section given to a piece-by-piece loft ([`loft_piecewise`](super::loft_piecewise))
    /// says which of its segments are one curve ([`Section::with_joins`](super::Section)):
    /// that loft skins every segment on its own and cannot join runs; the ordinary
    /// [`loft`](super::loft) does.
    JoinsOnPiecewise {
        /// The section.
        section: usize,
    },
    /// A point given on a loft's section is not on it: a segment that is not there, a fraction
    /// outside 0 to 1 or not a number, or (at an end) not on the loft's end within the model
    /// tolerance.
    PointOffSection {
        /// Which section.
        section: usize,
    },
    /// The nearest point of a section has no fraction of its curve that reads back as it, in space:
    /// the curve runs farther between one double and the next than the search answers to, as on a
    /// knot span far shorter than its curve's interval.
    PointNotHeld {
        /// Which section (0 for a curve drawn by itself).
        section: usize,
        /// Which of its curves.
        segment: usize,
    },
    /// The loft has no derivative along or across an end section at a point of it.
    EndNoDerivative {
        /// Which end.
        end: End,
    },
    /// Two rails meet a section at one point (within the resolution).
    RailsMeet {
        /// Which section.
        section: usize,
    },
    /// A station of one or two rails would shrink to nothing: one rail through the middle of
    /// the loft without guiding every section at its middle, or two rails meeting.
    Shrinks {
        /// Between which sections (`span` and `span + 1`).
        span: usize,
    },
    /// The one rail of a loft comes to the loft's middle between two sections. The rail sizes the section
    /// about that middle, so it would shrink to almost nothing there (PF11666).
    RailMeetsMiddle {
        /// Between which sections (`span` and `span + 1`).
        span: usize,
        /// The loft's middle there, in space.
        place: Point3,
    },
    /// Three or more rails along one line at a station: no plane to fit them in.
    RailsInLine {
        /// Between which sections.
        span: usize,
    },
    /// The rails keep their order round a closed loft, but turning the sections either way
    /// round moves them equally (on average half a loop), or too nearly so for where they meet
    /// the sections to tell; or rails that swap places include one going half a loop round.
    /// Nothing in the rails says which way the sections turn (`PF5446`).
    TurnUndecided {
        /// Between which sections (`span` and `span + 1`).
        span: usize,
    },
    /// A span decided to keep its side planes throughout (`PF5455`, a sampled decision) has a
    /// station, finer than the decision read, where the sizes the rails ask cannot keep them:
    /// the span is neither switched part-way (its skin would fold) nor built unchecked.
    KeptPlanesLost {
        /// Between which sections (`span` and `span + 1`).
        span: usize,
    },
    /// Two rails pass each other round the sections between two of them: at one height both guide
    /// the same point of the station, but ask for points farther apart than the loft's tolerance,
    /// so no station passes through both (`PF5446`, `PF12938`). Rails that end on their own sides
    /// of each other are lofted, and so are rails that pass while all run along the walls the loft
    /// has without them; so are these with a section more between, where that keeps them from
    /// passing.
    RailsMeetApart {
        /// Between which sections.
        span: usize,
        /// How far across the span they meet (`0` to `1`).
        at: f64,
        /// The two rails.
        rails: [usize; 2],
    },
    /// Two rails cross at one point between two sections, off the walls the loft has without them,
    /// and beside that point the stations through both would be sized and turned by how the two
    /// draw apart alone: neither only moved with the rails nor sized about their own middle. How
    /// large the loft is there is then nothing the rails say (`PF12938`).
    CrossingUnsized {
        /// Between which sections.
        span: usize,
        /// How far across the span they cross (`0` to `1`).
        at: f64,
        /// The two rails.
        rails: [usize; 2],
    },
    /// Three or more rails cross between sections, so a station's points on them, taken in the
    /// order the station reaches them, fold it: two sides of their polygon meet where the
    /// station's own do not, or it turns the other way (inside out). Warped through them the
    /// station would fold, a wrong body (`PF3317`).
    StationFolds {
        /// Between which sections.
        span: usize,
        /// The station's place across the span, 0 to 1.
        at: f64,
        /// The rails leading the two sides that meet, or twice the rail at the corner that
        /// turns the other way.
        rails: [usize; 2],
    },
    /// A rail of a loft to a point ends farther from the apex than both the resolution and the
    /// loft's tolerance; within the tolerance it is held through the apex
    /// ([`RailHeld`](super::RailHeld), its `section` the sections' count).
    OffApex {
        /// Which rail.
        rail: usize,
    },
    /// Three or more rails too close at a station for the warp's solve.
    RailsTooClose {
        /// Between which sections.
        span: usize,
    },
    /// Two neighbouring sections face opposite ways: a station has no plane between them.
    Turning {
        /// Between which sections.
        span: usize,
    },
    /// A hull loft's section is not convex: it turns right somewhere, or winds round more
    /// than once ([`loft_hull`](super::loft_hull)).
    NotConvex {
        /// Which section.
        section: usize,
    },
    /// A hull loft's sections are not on parallel planes: the second tilts past the
    /// resolution over its own extent ([`loft_hull`](super::loft_hull)).
    NotParallel,
    /// A hull loft's section has an elliptical arc or a cubic: its walls are built from
    /// lines and circular arcs only
    /// ([`loft_hull`](super::loft_hull), [`loft_hull_to_point`](super::loft_hull_to_point)).
    FreeForm {
        /// Which section.
        section: usize,
        /// Which segment.
        segment: usize,
    },
    /// The walls and caps enclose their volume on the wrong side: the sections run one way at
    /// the first and the other way over most of the loft. [`loft`](super::loft) has then been made
    /// both ways round; a loft to a point or along rails or guides is made one way only.
    InsideOut,
    /// A sweep through stations joined at its ends whose last section is not its first,
    /// started at one of its joints and running the same way (within the resolution), or that
    /// has fewer than three stations, open sections or a first section in no plane
    /// ([`sweep_stations`](super::sweep_stations) with [`StationEnds::Joined`](super::StationEnds::Joined)).
    NotJoined,
    /// A sweep through stations needs from two to
    /// [`MAX_STATIONS`](super::MAX_STATIONS) stations.
    StationCount {
        /// How many were given.
        count: usize,
    },
    /// A station's map is not finite, moves the origin past `MAX_COORD`, stretches an axis to
    /// 1e6 or more, or is not proved regular (the pin's `maps_ok`).
    StationMap {
        /// Which station.
        station: usize,
    },
    /// Sections on parallel planes whose skin at their chord lengths (with free ends, its ends
    /// leaving toward their neighbours where its net goes behind an end plane) leaves the slab
    /// beside an end section and comes back through that section's inside, so the wall would
    /// cross the end face, while the skin at the planes' heights swings farther out of the slab
    /// or the sections' box than it.
    ///
    /// Or, on any planes, a solid loft's wall proved to have a point on an end face, off that
    /// face's own section (PF6872).
    BackThroughEnd {
        /// Which end.
        end: End,
    },
    /// The wall of a loft that leaves an end at an angle, with a strength, square or drafted, and is
    /// spaced by its curves ([`LoftRules::curve_spacing_at_ends`](super::LoftRules::curve_spacing_at_ends)), turns on
    /// a radius too small for an edge: the check of a body refuses such an edge. Seen at a place of it.
    HeldTooSharp {
        /// The end to change: of those that ask for something the nearer one.
        end: End,
        /// About where.
        place: Point3,
    },
    /// A solid loft thins to nothing between its ends: a whole slice across it is within the zone
    /// of a line, along which its wall would meet itself; or, of a loft to a point that only its
    /// sections' heights can place, within the zone of a point (PF6872); or its wall goes through
    /// one point, which is built as two lobes that share a vertex (PF7206), but not with a wall
    /// left out, nor where the sections share a corner.
    Pinched {
        /// Where across the sections, in the skin's parameter.
        at: f64,
    },
    /// A solid loft through level sections turns over on the way: the area its slices go round
    /// changes sign, so its wall crosses itself and is inside out from there on (PF6872).
    TurnsOver {
        /// About where across the sections, in the skin's parameter.
        at: f64,
    },
    /// Walls of a loft would cross between the sections: neighbours that change places along the
    /// rail they share (PF6872), the walls either side of a straight one that turns round, its
    /// width passing through 0, or in walls alone such a flat wall itself (PF7471); or the whole
    /// wall runs through its own centre and back (PF7644).
    WallsCross {
        /// About where, in space.
        place: Point3,
        /// About by how much, in mm: how far one wall gets past the other before they part again,
        /// or how wide what is turned round is.
        by: f64,
        /// What crosses.
        how: Crossed,
        /// An angle to try at one end, where a solid loft's ends ask for angles and one was found,
        /// rounded toward 0 to two figures in degrees.
        apart: Option<Apart>,
    },
    /// The wall of a loft between free ends on parallel planes is seen to run back or through
    /// itself, and so is each one made in its place, or it turns too sharply for an edge (PF12910).
    /// Seen on samples of the walls, not proved.
    NoSoundWall {
        /// About where, on the last wall tried.
        place: Point3,
        /// What was seen of that wall there.
        seen: LoftFault,
    },
    /// One part of the loft's skin goes through another, or through a part of its own wall, between
    /// the sections: proved to stand out of it on both sides (PF10040).
    PassesThrough {
        /// About where, in space.
        place: Point3,
        /// By how much at least, in mm.
        by: f64,
    },
    /// A section of a solid loft reaches an end section's plane inside that section, so the
    /// wall would lie on the end face or go through it (PF3287). Or the two end sections' planes
    /// meet in a line through the inside of both, so the end faces would go through each other
    /// (issue #639).
    BackOnCap {
        /// The section that reaches the plane.
        section: usize,
        /// The end section.
        end: usize,
    },
    /// A loft to a point's apex is not past the last section's plane along the loft: within
    /// the resolution of it, or behind it ([`loft_to_point`](super::loft_to_point)).
    ApexNotAhead,
    /// A loft to a point whose walls the face-crossing check cannot yet decide where they
    /// meet at the apex, so not certified. Kept for
    /// [`loft_hull_to_point`](super::loft_hull_to_point)'s walls (ruling 12-05). No maker
    /// returns it today: [`loft_to_point`](super::loft_to_point) and
    /// [`loft_to_point_tangent`](super::loft_to_point_tangent) build sections of more than
    /// one piece, their walls proved apart by construction (PF1047).
    ApexUndecided,
    /// A spiral guide not finite, within the resolution of its axis at an end, or not rising
    /// ([`loft_spirals`](super::loft_spirals)).
    Spiral {
        /// Which spiral.
        rail: usize,
    },
    /// A spiral guide whose cubic fit could not be proved within half the tolerance
    /// ([`loft_spirals`](super::loft_spirals)).
    SpiralFit {
        /// Which spiral.
        rail: usize,
        /// The bound the fit reached (mm); infinite when the fit failed.
        bound: f64,
    },
    /// A two-rail sweep's profile ends where it starts.
    ProfileClosed,
    /// A curve's spans are so short beside its whole parameter range that two of its knots are
    /// one number on `[0, 1]`, the range a loft's sections share.
    SpansTooShort,
    /// A section of a loft through curves ends where it starts: it takes open curves.
    SectionClosed {
        /// Which section.
        section: usize,
    },
    /// A section of a loft through curves lies on the one before it.
    SectionsTogether {
        /// The later section.
        section: usize,
    },
    /// A lofted sheet's degree across its sections is not 1, 2 or 3
    /// ([`loft_sheet`](super::loft_sheet)).
    Degree {
        /// The degree given.
        degree: usize,
    },
    /// A lofted sheet's section does not have as many curves as the first, or has none.
    Count {
        /// Which section.
        section: usize,
        /// How many curves it has.
        count: usize,
    },
    /// A lofted sheet's sections have more curves in all than
    /// [`MAX_SECTION_CURVES`](super::MAX_SECTION_CURVES).
    TooManyCurves {
        /// How many they have.
        count: usize,
    },
    /// A curve of a lofted sheet's section does not end where the next one starts, within the
    /// resolution, or no longer does once the curves between them that are points are left out; the
    /// last of a closed section's then is to end where the first starts.
    Gap {
        /// Which section.
        section: usize,
        /// Which curve.
        curve: usize,
    },
    /// A curve of a lofted sheet's section has no exact NURBS form.
    Form {
        /// Which section.
        section: usize,
        /// Which curve.
        curve: usize,
    },
    /// Some of a lofted sheet's sections are closed and others are not.
    Mixed {
        /// The first section unlike the ones before it.
        section: usize,
    },
    /// A closed rational section whose weight changes round it by another factor than the
    /// first one's: the skin's two ends would be one curve at different parameters.
    Seam {
        /// Which section.
        section: usize,
    },
    /// A lofted sheet's sections meet at a point inside a wall, or at an end of some of them
    /// only: its faces would touch themselves there. (Where every section passes through one
    /// point at a joint of their curves, the sheet is split there instead, PF946.) Or some of a
    /// solid loft's sections share a point the others do not pass through (PF3287).
    SectionsMeet {
        /// The parameters of the skin there, along the sections and across them.
        at: [f64; 2],
    },
    /// A flat wall of a lofted sheet has no area or folds over itself: the sections run
    /// against each other along it. Both are proved: the area is read from the sides' curves and
    /// is thinner than the resolution over the wall's size, or two sides pass each other by more
    /// than that. A wall where neither is settled is built and owes
    /// [`Owed::FlatWallFold`](scx_num::cert::Owed::FlatWallFold) (PF6572). A loft's solid is refused so where a wall with no area
    /// touches a corner the sections share, or a wall collapses onto a curve the sections share
    /// in some bands only (PF3059). And where a wall's sides all lie on one line, unless the wall
    /// does too and its two sections share a stretch of it (issue 1477).
    Folded {
        /// The parameters of the skin at the wall's low corner.
        at: [f64; 2],
    },
    /// Two segments of a closed section cross ([`scx_planar::loop_crossing`]), so the loop
    /// bounds no one region and the walls over it would pass through each other. The pin does not
    /// look (`bug:loft-section-crosses-itself`).
    SectionCrosses {
        /// Which section.
        section: usize,
        /// The two segments as given, the lesser first; the same twice for one that crosses
        /// itself.
        segments: [usize; 2],
    },
    /// The ruled walls between two sections in parallel planes, paired as matched, would fold
    /// through themselves (their normal turns over), from every start of a smooth section (the
    /// pin's `LoftWallsFold`, #27055). A fold inside a wall that is shown to be no deeper than the
    /// resolution is not refused. The search is sampled: a loft that is built owes `Owed::WallsFold`,
    /// for a fold may be missed.
    WallsFold {
        /// The first of the two sections.
        section: usize,
        /// About where, in space: where they fold deepest.
        place: Point3,
        /// About how far they lie over themselves there, in mm: read at places. It may be less than the
        /// resolution, where the fold is not shown to be.
        by: f64,
    },
    /// A G1 sheet's crown ([`loft_sheet_planar_g1`](super::loft_sheet_planar_g1)) is not a
    /// number from -0.9 to 3 (the pin's range).
    Crown {
        /// The crown given.
        value: f64,
    },
    /// The chords between a G1 sheet's two sections at one parameter
    /// ([`loft_sheet_planar_g1`](super::loft_sheet_planar_g1)) are not shown apart from zero
    /// within ten halvings of a span along the sections: the sections meet, or nearly, near
    /// the parameter `at` of the matched sections (piece `j` over `[j, j + 1]`).
    ChordsMeet {
        /// Where along the matched sections.
        at: f64,
    },
    /// A rail's parameters at the sections do not run one way: it turns back between sections
    /// (with a section in space, two sections met at one parameter too; `in_slab`).
    RailTurnsBack {
        /// Which rail.
        rail: usize,
    },
    /// A tube's rails between them pass every point round its closed sections, so no seam
    /// can be put where no rail crosses it.
    RailsRoundLoop,
    /// A capped loft in space whose sections are open, or whose first or last section names
    /// no plane to cap it with.
    NoCap {
        /// Which section.
        section: usize,
    },
    /// A two-rail sweep's profile does not start on one rail's start and end on the other's.
    ProfileOffRails,
    /// A two-rail sweep's rails start the opposite ways.
    RailsOpposite,
    /// A two-rail sweep's rails come together at the common parameter `f`.
    ChordShrinks {
        /// The common parameter.
        f: f64,
    },
    /// A two-rail sweep has no direction of travel at the common parameter `f`: a rail with
    /// no tangent, or the rails running along the line between them.
    NoTravel {
        /// The common parameter.
        f: f64,
    },
    /// A loft along a centerline whose pieces meet at a corner: they have to meet tangent.
    CenterlineCorner {
        /// The fraction of the centerline's length at the corner.
        fraction: f64,
    },
    /// A spline of a loft's centerline with a point where it stops, so has no tangent, or no
    /// length.
    CenterlineStops {
        /// The piece, as given.
        piece: usize,
    },
    /// A spline of a loft's centerline whose length or frame was not found to the accuracy asked.
    CenterlineFrame {
        /// The piece, as given.
        piece: usize,
    },
    /// A loft along a centerline with a bend between two sections so short that no station is found
    /// inside it.
    CenterlineBend {
        /// The span: the bend is between sections `span` and `span + 1`.
        span: usize,
    },
    /// Two sections of a loft so near each other along its centerline, or a bend so near a joint
    /// between them, that the stations between cannot be spaced: the fractions of the length run out
    /// of numbers.
    CenterlineSpacing {
        /// The span: between sections `span` and `span + 1`.
        span: usize,
    },
    /// A loft along a centerline that does not reach section `section`'s plane.
    CenterlineMissesPlane {
        /// The section.
        section: usize,
    },
    /// A centerline that meets section `section`'s plane at two places as near the section's
    /// middle as each other (within the resolution).
    CenterlineTie {
        /// The section.
        section: usize,
    },
    /// A centerline that does not meet the sections' planes in their order, one way along it.
    CenterlineOrder,
    /// A capped loft's section is not closed, or its last section is its first: there is no
    /// end to cap ([`loft_capped`](super::loft_capped)).
    CapOpen,
    /// A capped loft's end section does not lie in a plane, so no plane caps it.
    CapOffPlane {
        /// Which end.
        end: End,
    },
    /// A capped loft's sections all lie in one plane: the loft has no depth to cap (the pin's
    /// "cannot cap a planar loft").
    CapFlat,
    /// A capped loft's section with no loops, or not as many loops (its outer one and its
    /// holes) as the first section ([`loft_capped_loops`](super::loft_capped_loops)): its
    /// holes cannot be paired with the first section's.
    Loops {
        /// The section.
        section: usize,
        /// Its loops.
        count: usize,
    },
    /// Sections with more holes than [`MAX_HOLES`](super::MAX_HOLES) for
    /// [`pair_holes`](super::pair_holes).
    TooManyHoles {
        /// How many each section has.
        count: usize,
    },
    /// A section whose holes no position pairs with the section before it in
    /// [`pair_holes`](super::pair_holes): two holes nearest one, or a nearest that ties.
    HolesAmbiguous {
        /// The section.
        section: usize,
    },
    /// A rail held loft (guided, rails in space, two rails) with a rail span still not
    /// proved within the tolerance at [`MAX_WIRES`](super::MAX_WIRES) wires (the pin's
    /// `RailPastStationCap`, PF1775): the rail, the tolerance asked, the largest bound the last
    /// skin proved, and the wires used. No tolerance is loosened and no unproved loft returned.
    RailPastStationCap {
        /// The rail the bound is largest for.
        rail: usize,
        /// The tolerance asked (mm).
        asked: f64,
        /// The largest bound proved on any span at the cap (mm).
        reached: f64,
        /// The wires skinned.
        wires: usize,
    },
    /// The one rail cuts a corner of the loft by a step the tolerance shows, or is not proved to hide
    /// (`shown`), and the section there is on the step: neither of the step's two corners has a section
    /// across it.
    StepAtCorner {
        /// The section on the step.
        section: usize,
        /// The step's length (mm).
        long: f64,
        /// Whether the step is proved to show: the corner is farther from the rail than the tolerance.
        /// Else refused on doubt: it was not proved within the tolerance, nor past it.
        shown: bool,
    },
    /// The one rail turns between two sections more tightly than the loft reaches across: a section put
    /// where the turn begins or ends, or across its corner, would cut through the next one, and the loft
    /// would fold over itself there. Or the two themselves cut each other.
    TurnsWithin {
        /// The first of the two sections.
        span: usize,
    },
    /// The one rail turns a corner, or runs straight and then round a bend, and the loft is to leave this end
    /// square or drafted where it does not go straight on from it by itself: the skin with such an end runs
    /// smooth through every section, and would lose the turn.
    EndAtTurn {
        /// The end section.
        section: usize,
    },
    /// A loft that bends with its sections (PF11321) round so far a turn that
    /// [`MAX_WIRES`](super::MAX_WIRES) wires are too few to follow it, though every rail is held
    /// within the tolerance.
    BendPastStationCap {
        /// The first step between two sections, `span` and the next, that wants more wires.
        span: usize,
        /// The tolerance asked (mm).
        asked: f64,
        /// The wires skinned.
        wires: usize,
    },
    /// The rails thin a loft whose flat sides they keep down to the resolution between two sections:
    /// two of its corners come within it of each other on a station, or are not proved to stay farther
    /// apart than that on the skin between the stations of [`MAX_WIRES`](super::MAX_WIRES) wires, where its
    /// sides could go through each other (PF4923).
    WidthLost {
        /// Between which sections (`span` and `span + 1`).
        span: usize,
        /// The wires skinned.
        wires: usize,
    },
    /// Both [`LoftRules::weighted_spacing`](super::LoftRules::weighted_spacing) and
    /// [`LoftRules::curve_spacing`](super::LoftRules::curve_spacing) are asked for: each spaces the
    /// sections in its own way, and no loft was made by both.
    TwoSpacings,
    /// The last skin measured asked for more stations, and spaced with them by
    /// [`LoftRules::weighted_spacing`](super::LoftRules::weighted_spacing) two neighbouring wires come
    /// to one parameter, which no skin goes through. No skin of the larger set was made: all but `wire`
    /// is of the last one measured, however few its wires.
    StationsTogether {
        /// The first wire no way past the one before it, counted with the stations asked for.
        wire: usize,
        /// The wires of the last skin measured.
        wires: usize,
        /// The rail its largest bound is for, or the first with none.
        rail: usize,
        /// The tolerance asked (mm).
        asked: f64,
        /// The largest bound proved on that skin (mm), `None` where a span had none. Within `asked`
        /// where only the loft's bend or a corner asked for the stations.
        reached: Option<f64>,
    },
}

/// Something that went wrong inside the loft: our fault, never the input's.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LoftDefect {
    /// A section curve could not be built.
    Nurbs(NurbsError),
    /// The skin could not be cut into walls or have its boundaries read.
    Surface(NurbsSurfaceError),
    /// The skin could not be made.
    Skin(SkinError),
    /// The sections' parameters across the skin could not be found.
    Fit(SurfaceFitError),
    /// The certificate failed for a reason other than the budget or the stop.
    Certificate(SurfaceError),
    /// The matched sections came out with different counts of segments.
    Matching,
    /// A rail point could not be inverted onto a section in space.
    Inversion(CurveError),
    /// A search along one of the loft's curves could not be asked.
    Search(PropertyError),
}

/// Why no loft was made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LoftError {
    /// The input is wrong.
    Refused(LoftRefusal),
    /// The pairing of section `section` with the one before it failed.
    Pair {
        /// The later section of the pair.
        section: usize,
        /// Why.
        cause: PairError,
    },
    /// A span of a guided loft has no bound at all at the wire cap: a weight of the skin not
    /// proved positive, or a degree past what the certificate reads.
    Unbounded {
        /// Which rail.
        rail: usize,
        /// Which span, between wires `span` and `span + 1`.
        span: usize,
    },
    /// A section's segment of a kind the loft does not read yet (it reads lines, arcs,
    /// circles, elliptical arcs and cubics).
    Segment {
        /// Which section.
        section: usize,
        /// Which segment of it.
        segment: usize,
        /// The segment's kind.
        kind: SegmentKind,
    },
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the loft.
    Stopped(Stopped),
    /// Our fault.
    Defect(LoftDefect),
}

impl LoftError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Pair { cause, .. } => cause.kind(),
            Self::Unbounded { .. } | Self::Segment { .. } => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped(_) => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(LoftRefusal::TooFewSections { .. }) => "loft_too_few_sections",
            Self::Refused(LoftRefusal::Open { .. }) => "loft_section_open",
            Self::Refused(LoftRefusal::Degenerate { .. }) => "loft_segment_degenerate",
            Self::Refused(LoftRefusal::NotFinite { .. }) => "loft_not_finite",
            Self::Refused(LoftRefusal::Weight { .. }) => "loft_end_weight",
            Self::Refused(LoftRefusal::Order { .. }) => "loft_end_order",
            Self::Refused(LoftRefusal::SquareOffPlane { .. }) => "loft_end_square_off_plane",
            Self::Refused(LoftRefusal::Draft { .. }) => "loft_end_draft",
            Self::Refused(LoftRefusal::DraftNotExact { .. }) => "loft_end_draft_not_exact",
            Self::Refused(LoftRefusal::NoSide { .. }) => "loft_end_no_side",
            Self::Refused(LoftRefusal::StepInPlane) => "loft_step_in_plane",
            Self::Refused(LoftRefusal::Tolerance { .. }) => "loft_tolerance",
            Self::Refused(LoftRefusal::Node { .. }) => "loft_guide_node",
            Self::Refused(LoftRefusal::Guide { .. }) => "loft_guide",
            Self::Refused(LoftRefusal::Rails { .. }) => "loft_rail_count",
            Self::Refused(LoftRefusal::RailCrossing { .. }) => "loft_rail_crossing",
            Self::Refused(LoftRefusal::OffSection { .. }) => "loft_rail_off_section",
            Self::Refused(LoftRefusal::ConnectorOffSection { .. }) => "loft_connector_off_section",
            Self::Refused(LoftRefusal::ConnectorsCoincide { .. }) => "loft_connectors_coincide",
            Self::Refused(LoftRefusal::ConnectorsCross { .. }) => "loft_connectors_cross",
            Self::Refused(LoftRefusal::ConnectorCrossesRail { .. }) => {
                "loft_connector_crosses_rail"
            }
            Self::Refused(LoftRefusal::RailsCross { .. }) => "loft_rails_cross",
            Self::Refused(LoftRefusal::ConnectorAtEnd { .. }) => "loft_connector_at_end",
            Self::Refused(LoftRefusal::LeaveStrength { .. }) => "loft_end_strength",
            Self::Refused(LoftRefusal::LeaveAngle { .. }) => "loft_end_angle",
            Self::Refused(LoftRefusal::LeaveBesideSquare) => "loft_end_leave_beside_square",
            Self::Refused(LoftRefusal::LeaveOffPlane { .. }) => "loft_end_angle_off_plane",
            Self::Refused(LoftRefusal::LeaveTurnedFlat { .. }) => "loft_end_turned_flat",
            Self::Refused(LoftRefusal::LeaveAlongSide { .. }) => "loft_end_along_side",
            Self::Refused(LoftRefusal::LeaveFolds { .. }) => "loft_end_folds",
            Self::Refused(LoftRefusal::LeaveDegree { .. }) => "loft_end_degree",
            Self::Refused(LoftRefusal::LeaveNotPlain) => "loft_end_leave_not_plain",
            Self::Refused(LoftRefusal::Corner { .. }) => "loft_corner",
            Self::Refused(LoftRefusal::JoinsOnPiecewise { .. }) => "loft_joins_on_piecewise",
            Self::Refused(LoftRefusal::PointOffSection { .. }) => "loft_point_off_section",
            Self::Refused(LoftRefusal::PointNotHeld { .. }) => "loft_point_not_held",
            Self::Refused(LoftRefusal::EndNoDerivative { .. }) => "loft_end_no_derivative",
            Self::Refused(LoftRefusal::RailsMeet { .. }) => "loft_rails_meet",
            Self::Refused(LoftRefusal::Shrinks { .. }) => "loft_station_shrinks",
            Self::Refused(LoftRefusal::RailMeetsMiddle { .. }) => "loft_rail_meets_middle",
            Self::Refused(LoftRefusal::RailsInLine { .. }) => "loft_rails_in_line",
            Self::Refused(LoftRefusal::RailsTooClose { .. }) => "loft_rails_too_close",
            Self::Refused(LoftRefusal::StationFolds { .. }) => "loft_station_folds",
            Self::Refused(LoftRefusal::TurnUndecided { .. }) => "loft_turn_undecided",
            Self::Refused(LoftRefusal::KeptPlanesLost { .. }) => "loft_kept_planes_lost",
            Self::Refused(LoftRefusal::RailsMeetApart { .. }) => "loft_rails_meet_apart",
            Self::Refused(LoftRefusal::CrossingUnsized { .. }) => "loft_crossing_unsized",
            Self::Refused(LoftRefusal::OffApex { .. }) => "loft_rail_off_apex",
            Self::Refused(LoftRefusal::Turning { .. }) => "loft_sections_turn",
            Self::Refused(LoftRefusal::NotConvex { .. }) => "loft_hull_not_convex",
            Self::Refused(LoftRefusal::NotParallel) => "loft_hull_not_parallel",
            Self::Refused(LoftRefusal::FreeForm { .. }) => "loft_hull_free_form",
            Self::Refused(LoftRefusal::InsideOut) => "loft_inside_out",
            Self::Refused(LoftRefusal::NotJoined) => "loft_not_joined",
            Self::Refused(LoftRefusal::StationCount { .. }) => "loft_station_count",
            Self::Refused(LoftRefusal::StationMap { .. }) => "loft_station_map",
            Self::Refused(LoftRefusal::BackThroughEnd { .. }) => "loft_back_through_end",
            Self::Refused(LoftRefusal::HeldTooSharp { .. }) => "loft_held_too_sharp",
            Self::Refused(LoftRefusal::BackOnCap { .. }) => "loft_back_on_cap",
            Self::Refused(LoftRefusal::Pinched { .. }) => "loft_pinched",
            Self::Refused(LoftRefusal::TurnsOver { .. }) => "loft_turns_over",
            Self::Refused(LoftRefusal::WallsCross { .. }) => "loft_walls_cross",
            Self::Refused(LoftRefusal::NoSoundWall { .. }) => "loft_no_sound_wall",
            Self::Refused(LoftRefusal::PassesThrough { .. }) => "loft_passes_through",
            Self::Refused(LoftRefusal::ApexNotAhead) => "loft_apex_not_ahead",
            Self::Refused(LoftRefusal::ApexUndecided) => "loft_apex_undecided",
            Self::Refused(LoftRefusal::Spiral { .. }) => "loft_spiral",
            Self::Refused(LoftRefusal::SpiralFit { .. }) => "loft_spiral_fit",
            Self::Refused(LoftRefusal::ProfileClosed) => "birail_profile_closed",
            Self::Refused(LoftRefusal::SpansTooShort) => "loft_spans_too_short",
            Self::Refused(LoftRefusal::SectionClosed { .. }) => "loft_section_closed",
            Self::Refused(LoftRefusal::SectionsTogether { .. }) => "loft_sections_together",
            Self::Refused(LoftRefusal::Degree { .. }) => "loft_sheet_degree",
            Self::Refused(LoftRefusal::Count { .. }) => "loft_sheet_curve_count",
            Self::Refused(LoftRefusal::TooManyCurves { .. }) => "loft_sheet_too_many_curves",
            Self::Refused(LoftRefusal::Gap { .. }) => "loft_section_gap",
            Self::Refused(LoftRefusal::Form { .. }) => "loft_section_form",
            Self::Refused(LoftRefusal::Mixed { .. }) => "loft_sections_mixed",
            Self::Refused(LoftRefusal::Seam { .. }) => "loft_section_seam",
            Self::Refused(LoftRefusal::SectionsMeet { .. }) => "loft_sections_meet",
            Self::Refused(LoftRefusal::Folded { .. }) => "loft_wall_folded",
            Self::Refused(LoftRefusal::SectionCrosses { .. }) => "loft_section_crosses",
            Self::Refused(LoftRefusal::WallsFold { .. }) => "loft_walls_fold",
            Self::Refused(LoftRefusal::Crown { .. }) => "loft_crown",
            Self::Refused(LoftRefusal::ChordsMeet { .. }) => "loft_chords_meet",
            Self::Refused(LoftRefusal::RailTurnsBack { .. }) => "loft_rail_turns_back",
            Self::Refused(LoftRefusal::RailsRoundLoop) => "loft_rails_round_loop",
            Self::Refused(LoftRefusal::NoCap { .. }) => "loft_space_no_cap",
            Self::Refused(LoftRefusal::ProfileOffRails) => "birail_profile_off_rails",
            Self::Refused(LoftRefusal::RailsOpposite) => "birail_rails_opposite",
            Self::Refused(LoftRefusal::ChordShrinks { .. }) => "birail_chord_shrinks",
            Self::Refused(LoftRefusal::NoTravel { .. }) => "birail_no_travel",
            Self::Refused(LoftRefusal::CenterlineCorner { .. }) => "loft_centerline_corner",
            Self::Refused(LoftRefusal::CenterlineStops { .. }) => "loft_centerline_stops",
            Self::Refused(LoftRefusal::CenterlineFrame { .. }) => "loft_centerline_frame",
            Self::Refused(LoftRefusal::CenterlineBend { .. }) => "loft_centerline_bend",
            Self::Refused(LoftRefusal::CenterlineSpacing { .. }) => "loft_centerline_spacing",
            Self::Refused(LoftRefusal::CenterlineMissesPlane { .. }) => {
                "loft_centerline_misses_plane"
            }
            Self::Refused(LoftRefusal::CenterlineTie { .. }) => "loft_centerline_tie",
            Self::Refused(LoftRefusal::CenterlineOrder) => "loft_centerline_order",
            Self::Refused(LoftRefusal::CapOpen) => "loft_cap_open",
            Self::Refused(LoftRefusal::CapOffPlane { .. }) => "loft_cap_off_plane",
            Self::Refused(LoftRefusal::CapFlat) => "loft_cap_flat",
            Self::Refused(LoftRefusal::Loops { .. }) => "loft_loops",
            Self::Refused(LoftRefusal::TooManyHoles { .. }) => "loft_too_many_holes",
            Self::Refused(LoftRefusal::HolesAmbiguous { .. }) => "loft_holes_ambiguous",
            Self::Refused(LoftRefusal::RailPastStationCap { .. }) => "loft_rail_past_station_cap",
            Self::Refused(LoftRefusal::BendPastStationCap { .. }) => "loft_bend_past_station_cap",
            Self::Refused(LoftRefusal::WidthLost { .. }) => "loft_width_lost",
            Self::Refused(LoftRefusal::StationsTogether { .. }) => "loft_stations_together",
            Self::Refused(LoftRefusal::TwoSpacings) => "loft_two_spacings",
            Self::Refused(LoftRefusal::StepAtCorner { .. }) => "loft_step_at_corner",
            Self::Refused(LoftRefusal::TurnsWithin { .. }) => "loft_turns_within",
            Self::Refused(LoftRefusal::EndAtTurn { .. }) => "loft_end_at_turn",
            Self::Pair { cause, .. } => cause.name(),
            Self::Unbounded { .. } => "loft_unbounded",
            Self::Segment { .. } => "loft_segment_kind",
            Self::Exhausted(_) => "exhausted",
            Self::Stopped(_) => "stopped",
            Self::Defect(LoftDefect::Nurbs(_)) => "loft_curve",
            Self::Defect(LoftDefect::Surface(_)) => "loft_surface",
            Self::Defect(LoftDefect::Skin(_)) => "loft_skin",
            Self::Defect(LoftDefect::Fit(_)) => "loft_parameters",
            Self::Defect(LoftDefect::Certificate(_)) => "loft_certificate",
            Self::Defect(LoftDefect::Matching) => "loft_matching",
            Self::Defect(LoftDefect::Inversion(_)) => "loft_inversion",
            Self::Defect(LoftDefect::Search(_)) => "loft_search",
        }
    }
}

impl fmt::Display for LoftError {
    #[expect(clippy::too_many_lines, reason = "one arm for each message")]
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(LoftRefusal::TooFewSections { count }) => {
                write!(f, "a loft needs two sections at least, not {count}")
            }
            Self::Refused(LoftRefusal::Open { section, segment }) => write!(
                f,
                "section {section} is not closed: segment {segment} does not end where the next starts"
            ),
            Self::Refused(LoftRefusal::Degenerate { section, segment }) => {
                write!(f, "segment {segment} of section {section} is degenerate")
            }
            Self::Refused(LoftRefusal::NotFinite { section }) => {
                write!(f, "section {section} has a coordinate that is not finite")
            }
            Self::Refused(LoftRefusal::Weight { end, value }) => write!(
                f,
                "the {} end's weight {value} is not a finite number above 0 or overflows the end's derivative",
                end.name()
            ),
            Self::Refused(LoftRefusal::Order { end, order }) => write!(
                f,
                "the {} end fixes {order} derivatives across its section, not 1 to {}",
                end.name(),
                super::build::SQUARE_MOST_ORDER
            ),
            Self::Refused(LoftRefusal::Draft { end, value }) => write!(
                f,
                "the {} end's draft {value} is not a number within {} radians either way",
                end.name(),
                super::build::DRAFT_MOST_ANGLE
            ),
            Self::Refused(LoftRefusal::DraftNotExact { end, why }) => write!(
                f,
                "the {} end is drafted but {}",
                end.name(),
                why.describe()
            ),
            Self::Refused(LoftRefusal::SquareOffPlane { end }) => write!(
                f,
                "the {} end is square to its section's plane but the section lies in no plane",
                end.name()
            ),
            Self::Refused(LoftRefusal::NoSide { end }) => write!(
                f,
                "the {} end is square to its plane but the next section's centre lies in it",
                end.name()
            ),
            Self::Refused(LoftRefusal::StepInPlane) => {
                write!(f, "the second section's centre lies in the first's plane")
            }
            Self::Refused(LoftRefusal::Tolerance { value }) => write!(
                f,
                "the loft's tolerance {value} mm is not above the resolution"
            ),
            Self::Refused(LoftRefusal::Node { rail, wire }) => write!(
                f,
                "rail {rail}'s node on wire {wire} is outside the rail's or the skin's domain"
            ),
            Self::Refused(LoftRefusal::Guide { wire }) => write!(
                f,
                "the guide gave no node for wire {wire}, or a station unlike the sections"
            ),
            Self::Refused(LoftRefusal::Rails { count }) => {
                write!(f, "a rail loft takes 1 to 16 rails, not {count}")
            }
            Self::Refused(LoftRefusal::RailCrossing { rail, at, fault }) => match at {
                WireAt::Section(k) => write!(
                    f,
                    "rail {rail} does not cross section {k}'s plane once: {}",
                    fault.name()
                ),
                WireAt::Station { span, f: share } => write!(
                    f,
                    "rail {rail} does not cross the plane of the station {share} of the way across span {span} once: {}",
                    fault.name()
                ),
            },
            Self::Refused(LoftRefusal::OffSection { rail, section }) => write!(
                f,
                "rail {rail} crosses section {section}'s plane away from the section"
            ),
            Self::Refused(LoftRefusal::ConnectorOffSection { connector, section }) => {
                write!(f, "connector {connector} has no point on section {section}")
            }
            Self::Refused(LoftRefusal::ConnectorsCoincide {
                first,
                second,
                section,
            }) => write!(
                f,
                "connectors {first} and {second} meet on section {section} but not on every section"
            ),
            Self::Refused(LoftRefusal::ConnectorsCross {
                first,
                second,
                section,
            }) => write!(
                f,
                "connectors {first} and {second} come in another order on section {section} than on the first"
            ),
            Self::Refused(LoftRefusal::ConnectorCrossesRail {
                connector,
                rail,
                section,
            }) => write!(
                f,
                "connector {connector} crosses rail {rail} at section {section}"
            ),
            Self::Refused(LoftRefusal::RailsCross {
                first,
                second,
                section,
            }) => write!(f, "rails {first} and {second} cross at section {section}"),
            Self::Refused(LoftRefusal::ConnectorAtEnd { connector, section }) => write!(
                f,
                "connector {connector} is at the end of section {section} but not of every section"
            ),
            Self::Refused(LoftRefusal::LeaveStrength { end, value }) => write!(
                f,
                "the {} section's strength {value} is not a number above 0 and below 3",
                end.name()
            ),
            Self::Refused(LoftRefusal::LeaveAngle { end, value }) => write!(
                f,
                "the {} section's angle {value} is not a number within 85 degrees either way",
                end.name()
            ),
            Self::Refused(LoftRefusal::LeaveBesideSquare) => write!(
                f,
                "an end with an angle or a strength beside an end square to its section"
            ),
            Self::Refused(LoftRefusal::LeaveOffPlane { end }) => write!(
                f,
                "an angle at the {} section needs a section that lies in a plane",
                end.name()
            ),
            Self::Refused(LoftRefusal::LeaveTurnedFlat { end }) => write!(
                f,
                "the {} section's angle turns the loft into the section's plane: another angle or a free end may help",
                end.name()
            ),
            Self::Refused(LoftRefusal::LeaveAlongSide { end }) => write!(
                f,
                "the {} section's angle turns a corner of it along one of its sides, so the loft's wall has no normal there: lower the angle or blunt the corner",
                end.name()
            ),
            Self::Refused(LoftRefusal::LeaveFolds { first, last }) => {
                let at = match (first, last) {
                    (true, true) => "at both ends",
                    (true, false) => "at the first section",
                    _ => "at the last section",
                };
                write!(
                    f,
                    "the loft's walls may fold with the angle and strength {at}: lower the strength or the angle, or leave that end free"
                )
            }
            Self::Refused(LoftRefusal::LeaveDegree { degree, sections }) => write!(
                f,
                "an angle or strength at a loft end needs the cubic loft across its sections, not degree {degree} through {sections}"
            ),
            Self::Refused(LoftRefusal::LeaveNotPlain) => write!(
                f,
                "an angle or strength at a loft end is taken by a plain loft or sheet only"
            ),
            Self::Refused(LoftRefusal::Corner { section }) => write!(
                f,
                "the loft cannot turn a corner at section {section}: a corner needs four sections to each side of it, free ends and a plain loft"
            ),
            Self::Refused(LoftRefusal::JoinsOnPiecewise { section }) => write!(
                f,
                "section {section} joins segments into one curve: a piece-by-piece loft skins each segment on its own"
            ),
            Self::Refused(LoftRefusal::PointOffSection { section }) => {
                write!(f, "the point given is not on section {section}")
            }
            Self::Refused(LoftRefusal::PointNotHeld { section, segment }) => write!(
                f,
                "the nearest point is on curve {segment} of section {section}, on a part of it too short for a fraction of the curve to name"
            ),
            Self::Refused(LoftRefusal::EndNoDerivative { end }) => write!(
                f,
                "the loft has no derivative at the point given on the {} section",
                end.name()
            ),
            Self::Refused(LoftRefusal::RailsMeet { section }) => {
                write!(f, "two rails meet section {section} at one point")
            }
            Self::Refused(LoftRefusal::RailMeetsMiddle { span, place }) => {
                f.write_str("the rail comes to the middle of the loft ")?;
                match span.checked_add(1) {
                    Some(next) => write!(f, "between sections {span} and {next}")?,
                    None => write!(f, "after section {span}")?,
                }
                write!(
                    f,
                    ", near ({}, {}, {}): its section would shrink to almost nothing there",
                    place.x, place.y, place.z
                )
            }
            Self::Refused(LoftRefusal::Shrinks { span }) => write!(
                f,
                "a station on span {span} would shrink to nothing: a rail through its middle, or two rails meeting"
            ),
            Self::Refused(LoftRefusal::RailsInLine { span }) => {
                write!(
                    f,
                    "the rails lie along one line at a station on span {span}"
                )
            }
            Self::Refused(LoftRefusal::KeptPlanesLost { span }) => write!(
                f,
                "the side planes span {span} keeps cannot be kept at a station between its checked ones"
            ),
            Self::Refused(LoftRefusal::TurnUndecided { span }) => write!(
                f,
                "the rails on span {span} do not say which way round the sections turn: either way moves them equally"
            ),
            Self::Refused(LoftRefusal::RailsMeetApart {
                span,
                at,
                rails: [a, b],
            }) => write!(
                f,
                "rails {a} and {b} pass each other round the sections {at} of the way across span {span}: both guide the same point there but are apart; start the rails so that they do not pass, or add a section between"
            ),
            Self::Refused(LoftRefusal::CrossingUnsized {
                span,
                at,
                rails: [a, b],
            }) => write!(
                f,
                "rails {a} and {b} cross {at} of the way across span {span}, and do not say how large the loft is there; draw them so that they do not cross, or add a section where they do"
            ),
            Self::Refused(LoftRefusal::StationFolds { span, at, rails }) => {
                let [a, b] = rails;
                if a == b {
                    write!(
                        f,
                        "the rails cross on span {span}: the station {at} of the way across turns inside out at rail {a}"
                    )
                } else {
                    write!(
                        f,
                        "the rails cross on span {span}: the station {at} of the way across folds between rails {a} and {b}"
                    )
                }
            }
            Self::Refused(LoftRefusal::OffApex { rail }) => write!(
                f,
                "rail {rail} does not end at the apex: it misses it by more than the loft's tolerance"
            ),
            Self::Refused(LoftRefusal::RailsTooClose { span }) => write!(
                f,
                "the rails are too close at a station on span {span} to warp it through them"
            ),
            Self::Refused(LoftRefusal::Turning { span }) => write!(
                f,
                "sections {span} and {} face opposite ways: no station plane between them",
                span + 1
            ),
            Self::Refused(LoftRefusal::NotConvex { section }) => {
                write!(f, "section {section} of a hull loft is not convex")
            }
            Self::Refused(LoftRefusal::NotParallel) => {
                write!(f, "the sections of a hull loft are not on parallel planes")
            }
            Self::Refused(LoftRefusal::FreeForm { section, segment }) => write!(
                f,
                "segment {segment} of section {section} is an elliptical arc or a cubic, which a hull loft does not take"
            ),
            Self::Refused(LoftRefusal::BackOnCap { section, end }) => write!(
                f,
                "section {section} reaches the plane of end section {end} inside it: the loft's wall would lie back on the end face"
            ),
            Self::Refused(LoftRefusal::BackThroughEnd { end }) => write!(
                f,
                "the loft's wall would come back through the inside of its {} section: where an end asks an angle, a strength or to be square, another one or a free end may help",
                end.name()
            ),
            Self::Refused(LoftRefusal::HeldTooSharp { end, place }) => {
                let Point3 { x, y, z } = place;
                write!(
                    f,
                    "the loft's wall turns too sharply near ({x}, {y}, {z}) with what its {} section asks: another angle, strength or weight there, or a free end, may help",
                    end.name()
                )
            }
            Self::Refused(LoftRefusal::Pinched { at }) => write!(
                f,
                "the loft would thin to nothing between its ends, at v = {at}"
            ),
            Self::Refused(LoftRefusal::TurnsOver { at }) => write!(
                f,
                "the loft would turn inside out between its sections, at v = {at}"
            ),
            Self::Refused(LoftRefusal::PassesThrough { place, by }) => write!(
                f,
                "the loft passes through itself between sections, by {} mm at least, near ({}, {}, {})",
                super::apart::rounded_in(*by),
                place.x,
                place.y,
                place.z
            ),
            Self::Refused(LoftRefusal::WallsCross {
                place,
                by,
                how,
                apart,
            }) => {
                let (by, Point3 { x, y, z }) = (two_figures(*by), place);
                match (how, apart) {
                    (Crossed::Walls, Some(Apart { end, angle })) => write!(
                        f,
                        "the loft walls cross between sections, by about {by} mm near ({x}, {y}, {z}): try {} degrees at the loft's {}",
                        two_figures(angle.to_degrees()),
                        end.name()
                    ),
                    (Crossed::Walls, None) => write!(
                        f,
                        "the loft walls cross between sections, by about {by} mm near ({x}, {y}, {z}): where an end asks an angle or a strength, a smaller one may keep them apart"
                    ),
                    (Crossed::Width, _) => write!(
                        f,
                        "a flat wall of the loft turns round between sections: its width goes through 0 near ({x}, {y}, {z}), and is about {by} mm the other way round"
                    ),
                    (Crossed::Centre, _) => write!(
                        f,
                        "the loft wall runs through its own centre and back between sections, near ({x}, {y}, {z}), by about {by} mm: where an end asks an angle, a strength or to be square, another one or a free end may help"
                    ),
                }
            }
            Self::Refused(LoftRefusal::NoSoundWall { place, seen }) => {
                let Point3 { x, y, z } = place;
                let what = match seen {
                    LoftFault::PastEnd => "runs out past an end section",
                    LoftFault::RunsBack => "runs back through a section",
                    LoftFault::ThroughPoint => "shrinks to a point between two sections",
                    LoftFault::Crosses => "crosses itself between two sections",
                    LoftFault::InsideOut => "is inside out between two sections",
                    LoftFault::TooSharp => "turns too sharply at a section",
                    _ => "is not sound",
                };
                write!(
                    f,
                    "no sound wall was found for the loft: the last one tried {what}, near ({x}, {y}, {z}); a wider narrow section, one more section between, or sections farther apart may help"
                )
            }
            Self::Refused(LoftRefusal::InsideOut) => write!(
                f,
                "the loft is inside out: its first step runs against the rest of it"
            ),
            Self::Refused(LoftRefusal::NotJoined) => write!(
                f,
                "the sweep's last section is not its first started at one of its joints, so its ends cannot be joined"
            ),
            Self::Refused(LoftRefusal::StationCount { count }) => write!(
                f,
                "a sweep through stations needs from 2 to {} stations, not {count}",
                super::MAX_STATIONS
            ),
            Self::Refused(LoftRefusal::StationMap { station }) => write!(
                f,
                "station {station}'s map is not finite, too large or not proved regular"
            ),
            Self::Refused(LoftRefusal::ApexNotAhead) => write!(
                f,
                "the apex of a loft to a point is not past the last section's plane"
            ),
            Self::Refused(LoftRefusal::Spiral { rail }) => write!(
                f,
                "spiral guide {rail} is not finite, meets its axis or does not rise"
            ),
            Self::Refused(LoftRefusal::SpiralFit { rail, bound }) => write!(
                f,
                "spiral guide {rail} could not be fitted within half the tolerance (reached {bound:e} mm)"
            ),
            Self::Refused(LoftRefusal::ApexUndecided) => write!(
                f,
                "the walls of a loft to a point meet at the apex where the crossing check cannot decide them"
            ),
            Self::Refused(LoftRefusal::SectionClosed { section }) => write!(
                f,
                "section {section} is closed: a loft through curves takes open ones"
            ),
            Self::Refused(LoftRefusal::SectionsTogether { section }) => write!(
                f,
                "section {section} lies on section {}",
                section.saturating_sub(1)
            ),
            Self::Refused(LoftRefusal::Degree { degree }) => {
                write!(f, "a lofted sheet's degree is 1, 2 or 3, not {degree}")
            }
            Self::Refused(LoftRefusal::Count { section, count }) => write!(
                f,
                "section {section} has {count} curves: every section has as many as the first, one at least"
            ),
            Self::Refused(LoftRefusal::TooManyCurves { count }) => {
                write!(f, "the sections have {count} curves in all, too many")
            }
            Self::Refused(LoftRefusal::Gap { section, curve }) => write!(
                f,
                "curve {curve} of section {section} does not end where the next one starts"
            ),
            Self::Refused(LoftRefusal::Form { section, curve }) => write!(
                f,
                "curve {curve} of section {section} has no exact NURBS form"
            ),
            Self::Refused(LoftRefusal::Mixed { section }) => write!(
                f,
                "section {section} is closed and the ones before it are not, or the other way round"
            ),
            Self::Refused(LoftRefusal::Seam { section }) => write!(
                f,
                "the weights of closed section {section} change round it unlike the first section's"
            ),
            Self::Refused(LoftRefusal::SectionsMeet { at: [u, v] }) => write!(
                f,
                "the sections meet at one point inside the sheet, or some of them at an end, at ({u}, {v})"
            ),
            Self::Refused(LoftRefusal::Crown { value }) => {
                write!(f, "the crown {value} is not a number from -0.9 to 3")
            }
            Self::Refused(LoftRefusal::ChordsMeet { at }) => write!(
                f,
                "the chords between the two sections are not shown apart from zero near {at}"
            ),
            Self::Refused(LoftRefusal::SectionCrosses {
                section,
                segments: [a, b],
            }) => {
                let section = section + 1;
                if a == b {
                    write!(f, "segment {} of section {section} crosses itself", a + 1)
                } else {
                    let (a, b) = (a + 1, b + 1);
                    write!(f, "segments {a} and {b} of section {section} cross")
                }
            }
            Self::Refused(LoftRefusal::WallsFold { section, place, by }) => write!(
                f,
                "the loft's walls would fold through themselves between sections {} and {}, by about {} mm near ({}, {}, {})",
                section + 1,
                section + 2,
                two_figures(*by),
                place.x,
                place.y,
                place.z
            ),
            Self::Refused(LoftRefusal::Folded { at: [u, v] }) => write!(
                f,
                "the flat wall from ({u}, {v}) has no area or folds over itself"
            ),
            Self::Refused(LoftRefusal::RailTurnsBack { rail }) => write!(
                f,
                "rail {rail} turns back between sections: it has to run on from one section to the next"
            ),
            Self::Refused(LoftRefusal::RailsRoundLoop) => write!(
                f,
                "the rails pass every point round the closed sections: no seam is clear of them"
            ),
            Self::Refused(LoftRefusal::NoCap { section }) => write!(
                f,
                "section {section} cannot be capped: the sections are open, or it names no plane"
            ),
            Self::Refused(LoftRefusal::SpansTooShort) => write!(
                f,
                "a curve has spans too short beside its whole parameter range to be told apart \
                 on [0, 1]"
            ),
            Self::Refused(LoftRefusal::ProfileClosed) => {
                write!(
                    f,
                    "a two-rail sweep's profile is closed: it takes open profiles"
                )
            }
            Self::Refused(LoftRefusal::ProfileOffRails) => write!(
                f,
                "a two-rail sweep's profile does not run from one rail's start to the other's"
            ),
            Self::Refused(LoftRefusal::RailsOpposite) => {
                write!(f, "a two-rail sweep's rails start the opposite ways")
            }
            Self::Refused(LoftRefusal::ChordShrinks { f: share }) => write!(
                f,
                "a two-rail sweep's rails come together at {share} of their length"
            ),
            Self::Refused(LoftRefusal::NoTravel { f: share }) => write!(
                f,
                "a two-rail sweep has no direction of travel at {share} of the rails' length"
            ),
            Self::Refused(LoftRefusal::CenterlineCorner { fraction }) => write!(
                f,
                "a centerline with a corner at {fraction} of its length: its pieces have to meet tangent"
            ),
            Self::Refused(LoftRefusal::CenterlineStops { piece }) => write!(
                f,
                "piece {piece} of the centerline stops at a point, where it has no direction to follow"
            ),
            Self::Refused(LoftRefusal::CenterlineFrame { piece }) => write!(
                f,
                "the length of piece {piece} of the centerline, or the turn of the section along it, could not be found accurately enough"
            ),
            Self::Refused(LoftRefusal::CenterlineBend { span }) => write!(
                f,
                "the centerline bends too sharply between sections {span} and {} for a section to turn round",
                span + 1
            ),
            Self::Refused(LoftRefusal::CenterlineSpacing { span }) => write!(
                f,
                "sections {span} and {} leave no room along the centerline to space the sections between them",
                span + 1
            ),
            Self::Refused(LoftRefusal::CenterlineMissesPlane { section }) => write!(
                f,
                "the centerline does not reach the plane of section {section}: it has to cross or touch the plane of every section"
            ),
            Self::Refused(LoftRefusal::CenterlineTie { section }) => write!(
                f,
                "the centerline crosses the plane of section {section} at two places as near the section as each other"
            ),
            Self::Refused(LoftRefusal::CenterlineOrder) => f.write_str(
                "the centerline does not run on from one section to the next: it has to meet the sections' planes in their order"
            ),
            Self::Refused(LoftRefusal::CapOpen) => f.write_str(
                "a capped loft needs closed sections, and a last section that is not the first"
            ),
            Self::Refused(LoftRefusal::CapOffPlane { end }) => write!(
                f,
                "the {} section of a capped loft must lie in a plane to be capped",
                end.name()
            ),
            Self::Refused(LoftRefusal::CapFlat) => f.write_str(
                "the sections all lie in one plane: a capped loft needs depth"
            ),
            Self::Refused(LoftRefusal::Loops { section, count }) => write!(
                f,
                "section {section} of a capped loft has {count} loops: every section needs an outer loop and as many holes as the first, hole k of one lofted to hole k of the next"
            ),
            Self::Refused(LoftRefusal::TooManyHoles { count }) => write!(
                f,
                "the loft sections have {count} holes each: at most {} can be paired",
                super::MAX_HOLES
            ),
            Self::Refused(LoftRefusal::HolesAmbiguous { section }) => write!(
                f,
                "the holes of loft section {section} cannot be paired by position: each hole needs one nearest match"
            ),
            Self::Refused(LoftRefusal::RailPastStationCap {
                rail,
                asked,
                reached,
                wires,
            }) => write!(
                f,
                "rail {rail} is not held within {asked} mm by {wires} wires: the bound reached is {reached} mm"
            ),
            Self::Refused(LoftRefusal::StepAtCorner {
                section,
                long,
                shown,
            }) => write!(
                f,
                "the rail {} the corner at section {section} by a step {long} mm long{}: it needs a section across each end of the step, or a rail that turns there at one point"
                , if *shown { "cuts" } else { "may cut" },
                if *shown { "" } else { ", not proved to be within the tolerance" }
            ),
            Self::Refused(LoftRefusal::TurnsWithin { span }) => write!(
                f,
                "after section {span} the rail turns more tightly than the loft is wide there: the loft would fold over itself; it needs a wider turn or a narrower section"
            ),
            Self::Refused(LoftRefusal::EndAtTurn { section }) => write!(
                f,
                "the loft is to leave section {section} square or drafted, and would run smooth past the turn of its rail: it needs a free end there, or a section of the same shape square across the straight part of the rail"
            ),
            Self::Refused(LoftRefusal::BendPastStationCap { span, asked, wires }) => write!(
                f,
                "{wires} wires are too few for the loft to follow its bend after section {span} within {asked} mm; its rails are held"
            ),
            Self::Refused(LoftRefusal::WidthLost { span, wires }) => write!(
                f,
                "the rails thin the loft to almost nothing after section {span}: on {wires} wires two of its corners are not proved to stay farther apart than the resolution"
            ),
            Self::Refused(LoftRefusal::TwoSpacings) => write!(
                f,
                "the loft is asked for with two ways to space its sections, by weighted control points and by points on the curves: ask for one"
            ),
            Self::Refused(LoftRefusal::StationsTogether {
                wire,
                wires,
                rail,
                asked,
                reached,
            }) => {
                write!(
                    f,
                    "the skin through {wires} wires needs more stations, and with them the weighted spacing puts wire {wire} no way past the one before: "
                )?;
                match reached {
                    Some(reached) => write!(
                        f,
                        "rail {rail} was held within {reached} mm there, {asked} mm asked"
                    ),
                    None => write!(f, "rail {rail} had no bound there, {asked} mm asked"),
                }
            }
            Self::Pair { section, cause } => {
                write!(f, "pairing section {section} with the one before: {cause}")
            }
            Self::Unbounded { rail, span } => {
                write!(f, "rail {rail} has no bound on span {span} at the wire cap")
            }
            Self::Segment {
                section,
                segment,
                kind,
            } => write!(
                f,
                "segment {segment} of section {section} is a {kind}, which the loft does not read yet"
            ),
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped(e) => e.fmt(f),
            Self::Defect(LoftDefect::Nurbs(e)) => write!(f, "a loft section curve: {e}"),
            Self::Defect(LoftDefect::Surface(e)) => write!(f, "the loft's skin: {e}"),
            Self::Defect(LoftDefect::Skin(e)) => write!(f, "skinning the loft: {e}"),
            Self::Defect(LoftDefect::Fit(e)) => write!(f, "the loft's parameters: {e}"),
            Self::Defect(LoftDefect::Certificate(e)) => write!(f, "the loft's certificate: {e}"),
            Self::Defect(LoftDefect::Inversion(e)) => {
                write!(f, "a rail point's nearest point on a section: {e}")
            }
            Self::Defect(LoftDefect::Search(e)) => {
                write!(f, "a search along one of the loft's curves: {e}")
            }
            Self::Defect(LoftDefect::Matching) => {
                write!(f, "the matched sections have different segment counts")
            }
        }
    }
}

impl core::error::Error for LoftError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Pair { cause, .. } => Some(cause),
            Self::Exhausted(e) => Some(e),
            Self::Stopped(e) => Some(e),
            Self::Defect(LoftDefect::Nurbs(e)) => Some(e),
            Self::Defect(LoftDefect::Surface(e)) => Some(e),
            Self::Defect(LoftDefect::Skin(e)) => Some(e),
            Self::Defect(LoftDefect::Fit(e)) => Some(e),
            Self::Defect(LoftDefect::Certificate(e)) => Some(e),
            Self::Defect(LoftDefect::Inversion(e)) => Some(e),
            Self::Defect(LoftDefect::Search(e)) => Some(e),
            Self::Refused(_)
            | Self::Unbounded { .. }
            | Self::Segment { .. }
            | Self::Defect(LoftDefect::Matching) => None,
        }
    }
}

impl scx_brep::Located for LoftError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(
                LoftRefusal::PassesThrough { place, .. }
                | LoftRefusal::WallsCross { place, .. }
                | LoftRefusal::NoSoundWall { place, .. }
                | LoftRefusal::WallsFold { place, .. }
                | LoftRefusal::RailMeetsMiddle { place, .. },
            ) => place.loci(),
            _ => Vec::new(),
        }
    }
}

impl From<LoftDefect> for LoftError {
    fn from(d: LoftDefect) -> Self {
        Self::Defect(d)
    }
}

impl From<LoftRefusal> for LoftError {
    fn from(r: LoftRefusal) -> Self {
        Self::Refused(r)
    }
}

impl From<PropertyError> for LoftError {
    fn from(e: PropertyError) -> Self {
        match e {
            PropertyError::Exhausted(e) => Self::Exhausted(e),
            PropertyError::Stopped => Self::Stopped(Stopped),
            e => Self::Defect(LoftDefect::Search(e)),
        }
    }
}

impl From<NurbsError> for LoftError {
    fn from(e: NurbsError) -> Self {
        Self::Defect(LoftDefect::Nurbs(e))
    }
}

impl From<NurbsSurfaceError> for LoftError {
    fn from(e: NurbsSurfaceError) -> Self {
        match e {
            NurbsSurfaceError::Stopped(s) => Self::Stopped(s),
            NurbsSurfaceError::Exhausted(x) => Self::Exhausted(x),
            other => Self::Defect(LoftDefect::Surface(other)),
        }
    }
}

impl From<SkinError> for LoftError {
    fn from(e: SkinError) -> Self {
        Self::Defect(LoftDefect::Skin(e))
    }
}

impl From<SurfaceError> for LoftError {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::Exhausted(x),
            SurfaceError::Stopped => Self::Stopped(Stopped),
            other => Self::Defect(LoftDefect::Certificate(other)),
        }
    }
}
