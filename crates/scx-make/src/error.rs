// Written for solidcorex. Apache-2.0.
//! The errors of making a body (research 62 shape; 72 S3): each has a `kind()` and a stable
//! `name()`, and its causes are typed.

use core::fmt;

use scx_boolean::BooleanError;
use scx_brep::{Absent, FinishCause, PcurveWriteError, ReverseError, TableFull};
use scx_curve::CurveError;
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs_surface::parameter_line::ParameterLineError;
use scx_planar::{CrossError, LinesFault, PlanarError, RegionBooleanError, SegmentRef};
use scx_surface::SurfaceError;

use crate::blended_revolve::BlendedFault;
use crate::cavity::CavityFault;
use crate::circle_hull::{CircleHullRefusal, CircleHullShape};
use crate::frames::{FrameError, Stop};
use crate::loft::LoftError;
use crate::nurbs_solid::NurbsSolidFault;
use crate::polyhedron::PolyhedronFault;
use crate::screw::ScrewFault;
use crate::sewn::{SewFault, SewUnsupported};
use crate::spline_body::{CavityCause, SplineBodyFault};
use crate::sweep::{LawFault, Needed};

/// Which size of a constructor is meant.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Dimension {
    /// The extent along the frame's x axis.
    X,
    /// The extent along the frame's y axis.
    Y,
    /// The extent along the frame's z axis.
    Z,
    /// A cylinder's or sphere's radius.
    Radius,
    /// A cylinder's or cone's height, along the frame's z axis.
    Height,
    /// A cone's radius on the frame's `z = 0`.
    BaseRadius,
    /// A cone's radius on `z = height`.
    TopRadius,
    /// A hollow cone's inner radius on `z = 0`.
    InnerBaseRadius,
    /// A hollow cone's inner radius on `z = height`.
    InnerTopRadius,
    /// A torus's major radius: the frame's origin to the tube's centre.
    Major,
    /// A torus's minor radius: the tube's.
    Minor,
}

impl Dimension {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::X => "x",
            Self::Y => "y",
            Self::Z => "z",
            Self::Radius => "radius",
            Self::Height => "height",
            Self::BaseRadius => "base_radius",
            Self::TopRadius => "top_radius",
            Self::InnerBaseRadius => "inner_base_radius",
            Self::InnerTopRadius => "inner_top_radius",
            Self::Major => "major",
            Self::Minor => "minor",
        }
    }
}

/// Why the input is refused: the caller can change it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Refusal {
    /// A size is not finite, or is not above `floor`, the document's resolution. NaN is
    /// refused too.
    Size {
        /// Which size.
        dimension: Dimension,
        /// What was given (mm).
        value: f64,
        /// What it must exceed.
        floor: Length,
    },
    /// The profile is not a region: the planar layer's verdict, as it gave it.
    Profile(PlanarError),
    /// An extrusion's heights are not finite, or are not more than `floor`, the document's
    /// resolution, apart (mm).
    Span {
        /// The start height.
        start: f64,
        /// The end height.
        end: f64,
        /// What their distance must exceed.
        floor: Length,
    },
    /// The region was validated at a resolution other than the document's: its segments are
    /// proved apart, and its joints closed, at the wrong length.
    Resolution {
        /// The region's.
        region: Resolution,
        /// The document's.
        document: Resolution,
    },
    /// A hollow cone whose inner cone is not inside its outer one with a wall between: at
    /// some end the inner radius is above the outer, or is below it by no more than the
    /// resolution without being equal, or both ends are hinges (no volume).
    Annulus {
        /// The outer radii at the base and the top (mm).
        outer: [f64; 2],
        /// The inner radii (mm).
        inner: [f64; 2],
    },
    /// A cone whose radii are both zero: a segment, not a solid.
    ZeroRadii,
    /// A prism or sheet of no regions.
    NoRegions,
    /// Lines drawn on a sheet ([`sheet_with_lines`](crate::sheet_with_lines)) that its region does
    /// not hold, or that would cut it in two.
    Lines(LinesFault),
    /// A face's uv box that is empty, not finite, longer than a period of the surface, or
    /// past its domain (a sphere's `v` outside `[0, 1]`, a cone's beyond its apex).
    UvBox {
        /// The box's `u` ends.
        u: [f64; 2],
        /// The box's `v` ends.
        v: [f64; 2],
    },
    /// A face's side (an edge of its box or region) no longer than the document's resolution
    /// zone, by the check's own measure of an edge (`scx_brep::edge_too_short`): the face is
    /// thinner than the resolution there (PF2810).
    SideTooShort {
        /// The side's length (mm), as the check measures it.
        length: Length,
        /// What it must exceed: the zone.
        floor: Length,
    },
    /// A spindle torus: the minor radius exceeds the major one by more than the resolution,
    /// so the tube crosses its own axis.
    SelfIntersecting {
        /// The major radius (mm).
        major: f64,
        /// The minor radius (mm).
        minor: f64,
    },
    /// A polyhedron's corners or rings are not a closed outward solid of flat faces.
    Polyhedron(PolyhedronFault),
    /// A surface is not the whole boundary of a closed NURBS solid.
    NurbsSolid(NurbsSolidFault),
    /// A cavity is refused: it has holes, or is not inside the block.
    Cavity(CavityFault),
    /// Two circles have no hull to make ([`hull_of_circles`](crate::hull_of_circles)).
    CircleHull(CircleHullRefusal),
    /// A sweep's laws or rails are out of range, or do not place the profile.
    Law(LawFault),
    /// A screw's motion is refused.
    Screw(ScrewFault),
    /// A blended revolve's two profiles do not pair up ([`blended_revolve`](crate::blended_revolve)).
    Blended(BlendedFault),
    /// A revolve's profile reaches more than the resolution across the axis, so the body
    /// would pass through itself: `at` is the first segment that does.
    CrossesAxis {
        /// The segment.
        at: SegmentRef,
    },
    /// A partial turn's angles (radians) are not finite, not increasing, a whole turn or
    /// more apart, or do not take the profile's farthest point more than the resolution
    /// from the other cap either way round.
    Turn {
        /// The start angle.
        from: f64,
        /// The end angle.
        to: f64,
    },
    /// Walls that close on themselves are to look out of what they enclose, and the side they
    /// enclose is not told: the profile's area, counted by the way it is drawn (for a sweep by
    /// the way it crosses the path too), is no more than `bound` from nothing.
    ClosedSide {
        /// The signed area (mm2).
        area: f64,
        /// How far off it may be: its rounding, and for a revolve what putting the profile's
        /// points on the axis moves.
        bound: f64,
    },
    /// A sweep's path is not a path: the frames' verdict, as they gave it.
    Path(FrameError),
    /// A sweep's profile frame is not at the path's start along its tangent: its origin is
    /// `offset` mm from the start (more than the resolution), or its z axis is `tilt` from
    /// the start's unit tangent (more than [`G1_TANGENTS`](crate::G1_TANGENTS)).
    Placement {
        /// The origin's distance from the path's start (mm).
        offset: f64,
        /// The length of the z axis's difference from the tangent.
        tilt: f64,
    },
    /// An open sweep's profile segment whose crossings of corner `corner`'s mitre plane cannot
    /// be sought from its numbers: a coordinate or weight not finite, outside the exact
    /// predicates' range, or a degenerate curve ([`CrossError`]'s input errors).
    MitreCrossing {
        /// The corner, counted along the path.
        corner: usize,
        /// Why the crossings were not sought.
        cause: CrossError,
    },
    /// A sweep's arc piece is too tight for the profile: the profile reaches `reach` mm
    /// towards the arc's axis from the path, more than the arc's `radius` by more than the
    /// corner band, so the swept profile would pass through the axis and itself; or it
    /// reaches the axis other than at outer-loop vertices between two lines. For a helix
    /// piece (the skinned sweep), `radius` is its radius of curvature, the profile square to
    /// the path reaching its centre of curvature. For a free-form span of a point path
    /// (`scx_paths::sweep_point_path`), `piece` is its segment and `radius` the least radius
    /// of curvature met on it. On a cornered path (module `sweep::cornered`), also an arc
    /// turning more than half way next to a mitre whose lead, cut past the mitre, would take
    /// points of the arc's own sweep that come back round its axis (`reach` within `radius`;
    /// PF3571), where the cut cannot be kept short of the arc's far end, or where the lead
    /// itself reaches back past the plane through the axis and that far end, so the run's
    /// sweep would hold the arc's points twice.
    TightArc {
        /// The path piece.
        piece: usize,
        /// The arc's radius (mm).
        radius: f64,
        /// How far the profile reaches towards the axis (mm).
        reach: f64,
    },
    /// A skin with a helix piece would take more intervals than
    /// [`crate::MAX_HELIX_SKIN_STATIONS`] (`needed`, the whole skin's) to put a station each
    /// [`crate::helix_step`] of every helix's turn ([`crate::cover_helices`], PF5848); `piece`
    /// is the helix asking most. For a point path (`scx_paths::sweep_point_path`), `piece` is
    /// its segment.
    HelixStations {
        /// The path piece.
        piece: usize,
        /// The intervals the whole skin would take.
        needed: usize,
    },
    /// A skin's helix piece is too small a part of the path for its stations, each
    /// [`crate::helix_step`] of its turn, to be told apart in the path's fractions
    /// ([`crate::cover_helices`], PF5848): a coil after a line ten thousand million times its
    /// length. For a point path, `piece` is its segment.
    HelixPrecision {
        /// The path piece.
        piece: usize,
    },
    /// The coils of a sweep along a helix piece of more than one turn run into each other: the
    /// samples of the search indicate an outer-wall crossing (no certified passage), or the helix rises no more than the
    /// resolution in a turn, so that each coil lies on the one before. Only the profile's outer
    /// outline is read, so a hollow profile is refused as the solid one is, though its walls may
    /// share no more than thin rims. Helix pieces that run on as one are named by the first.
    CoilsMeet {
        /// The path piece.
        piece: usize,
        /// The helix's pitch: how far it rises along its axis in a whole turn (mm).
        pitch: f64,
        /// A larger pitch to try (mm): the same search finds the coils apart there, with the same
        /// radius, turns and laws. It is no limit: a lower pitch may do, the coils may meet again
        /// at a higher one where the profile turns, the search reads places of the profile and not
        /// all of it, and the sweep may still be refused for another reason, as at its end faces.
        clear_at: f64,
    },
    /// A sweep's line piece is too short for the mitres at its ends: some profile point's
    /// two mitres are not more than the resolution apart along it, so the walls would fold. Or the
    /// line lies between turns that leave one of its neighbours short past it, and the neighbours'
    /// own lines do not meet: they are not in one plane with it, or run past each other.
    MitresMeet {
        /// The path piece.
        piece: usize,
    },
    /// A sweep's path piece carries a profile vertex along an edge not provably longer than
    /// the resolution: the piece is about the resolution long (or an arc piece turns that
    /// vertex through about that much), so the body would have an edge no longer than its
    /// own accuracy. `length` is the edge's computed length; with its rounding bound it is
    /// not above the resolution (80 "SW1 as built").
    ShortPiece {
        /// The path piece.
        piece: usize,
        /// The edge's computed length (mm).
        length: f64,
    },
    /// A sweep's arc piece turns `angle` radians: a whole turn or more (or so near one that
    /// its end sections are within the resolution) on a path that is not that one turn, so
    /// the swept profile would meet itself.
    ArcTurn {
        /// The path piece.
        piece: usize,
        /// Its angle (radians).
        angle: f64,
    },
    /// A sweep's profile, carried rigidly along a path that comes back near itself, is not
    /// proved to keep clear of itself (PF2805): its sections near the fractions `first` and
    /// `second` of the path are not proved apart by more than the resolution, so the swept
    /// body may pass through itself (an oblique profile sticks out along the path past its
    /// section, `sweep::clear`; or one piece of a square plain sweep cut in halves where its
    /// path comes back near itself, PF4127).
    MeetsItself {
        /// The earlier part's fraction of the path.
        first: f64,
        /// The later part's fraction of the path.
        second: f64,
    },
    /// A plain sweep runs into itself and is not one solid: its path comes back, and the walls of
    /// two of its pieces that are not next to each other cross at `at` where the pieces cannot be
    /// united (a loop with no corner between the two, an arc of a tube), or, round a whole circle, touch there
    /// along a line (issue 638, `sweep::walls::crossing`). The face the path starts or ends with
    /// counts as a wall of its piece, one lying flush on it too.
    PiecesMeet {
        /// The earlier path piece.
        first: usize,
        /// The later path piece.
        second: usize,
        /// A point where they meet.
        at: Point3,
    },
    /// Two pieces of a sweep's path that are not next to each other come so near that whether
    /// the profile's walls along them (or the path's own end face on one) cross is not decided, and
    /// their runs cannot be united.
    PiecesUndecided {
        /// The earlier path piece.
        first: usize,
        /// The later path piece.
        second: usize,
    },
    /// An open sweep's chain leans to the path, and the arc `piece` carries it back into what the
    /// piece `beside` it sweeps (issue 3921): the walls of the two cross at `at`. An arc carries a
    /// point of a leaning chain back once it is far enough to the side, never farther out than the
    /// arc's radius: a larger radius moves that place out past the chain, and a chain nearer to the
    /// path lies before it.
    TurnsBack {
        /// The arc.
        piece: usize,
        /// The piece before or after it.
        beside: usize,
        /// A point where their walls are proved to cross.
        at: Point3,
    },
    /// A sweep's closed path carries the profile back turned: the transported profile is
    /// `off` mm from where it started (more than the resolution), so its ends do not meet
    /// without a twist law.
    ClosedTurned {
        /// The farthest a profile point comes back from itself (mm).
        off: f64,
    },
    /// A wedge's top spans ([`wedge`](crate::wedge)) are not finite and ordered (low not above
    /// high), are both collapsed (an apex: a pyramid, not a wedge), or one is wider than
    /// nothing but not wider than the resolution (a top edge no longer than the body's
    /// accuracy).
    WedgeTop {
        /// The span along the frame's x axis (mm).
        x: [f64; 2],
        /// The span along its z axis (mm).
        z: [f64; 2],
    },
}

/// A sweep route that does not join runs of segments yet ([`Unsupported::JoinedRun`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinedRoute {
    /// A pinched region ([`Region::with_pinches`](scx_planar::Region::with_pinches)) on the
    /// procedural walls (module `sweep::along`), whose walls and rims are walked segment by
    /// segment through the pinches.
    Pinched,
}

/// Valid input this build does not make yet, by name.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Unsupported {
    /// The planar layer could not decide the profile (its `Undecided`).
    Profile(PlanarError),
    /// A profile segment of a kind this constructor does not sweep yet.
    Segment(SegmentRef),
    /// An oblique trim segment of a NURBS face whose edge, the surface restricted to the
    /// line, cannot be formed: a knot it crosses where the surface is not continuous, the
    /// restriction's limits, or the caller's budget spent (kind
    /// [`ErrorKind::Exhausted`]: SolidCraft's fixed budget there is a speed guard).
    ObliqueTrim(ParameterLineError),
    /// Two regions of a sheet overlap, touch or cross: they would merge in the plane
    /// first, which [`sheet`](crate::sheet) does not do ([`prism`](crate::prism) unites
    /// them).
    RegionsMeet {
        /// The index of the first region.
        first: usize,
        /// The index of the second.
        second: usize,
    },
    /// Two pieces of a prism's regions united in the plane touch, at a point or along a
    /// stretch of boundary without sharing area (the pin's "planar material pieces touch at
    /// a boundary"): one solid each would share an edge or a vertex. Named by the least
    /// input region in each piece.
    RegionsTouch {
        /// An input region of the first piece.
        first: usize,
        /// An input region of the second.
        second: usize,
    },
    /// The planar union of a prism's regions, or of the two cutters of one run of a sweep between
    /// its corners, was not decided: the planar Boolean's cause, other than its stop and its
    /// defect. The kind is the cause's.
    RegionUnion(RegionBooleanError),
    /// A face on a NURBS surface whose boundary meets itself (a seam of a closed surface), or
    /// that has an end of its domain no knot insertion reaches.
    NurbsFace,
    /// A face on a procedural surface whose net is a fit of its definition (a path sweep, a
    /// surface in a volume, an offset, a draft wall), not an exact image: a face on the net
    /// would owe the fit's read, which [`face`](crate::face) does not record.
    FittedSurface,
    /// The construction needs a surface kind this build does not have yet (step 5's).
    NeedsKind {
        /// The kind.
        kind: Needed,
    },
    /// A profile reaching past the axis of a bend between two straight stretches, where the
    /// stretches' walls past the axis run beside each other within the resolution: `reach`
    /// past the axis, `e (1 - cos turn)` apart, `apart`. The union of the parts cannot tell the
    /// walls apart there (row `PF5372`: it left a body of zero-length edges, or failed). A
    /// profile that is one stretch past the axis at every height is swept there, its walls
    /// mitred, whatever the reach (row `PF5371`); it is refused here only where
    /// two of its points on the axis are one place to the resolution, `apart` their distance.
    WallsBesideAxis {
        /// The bend.
        piece: usize,
        /// How far the profile reaches past its axis, mm.
        reach: f64,
        /// How far apart the stretches' walls stand at the bend's end, mm.
        apart: f64,
    },
    /// Guide rails along a path with a corner: the stations' planes at a mitre are not
    /// square to the path, so the rails' crossings there are not defined yet.
    RailsAtCorner,
    /// An open (uncapped) sweep by shape laws or guide rails along a path with a corner:
    /// SolidCraft's `sweep_sheet_with` sweeps a controlled chain along one smooth run only
    /// (KC-18 item 4).
    OpenFrameAtCorner,
    /// A sweep with runs of segments joined into one wall each
    /// ([`sweep_joined`](crate::sweep_joined)) on a route that does not join them yet, rather
    /// than sweep them a wall per segment where the pin joins them (PF2611).
    JoinedRun {
        /// The route.
        route: JoinedRoute,
    },
    /// The hull of two circles has walls or flat faces
    /// [`hull_of_circles`](crate::hull_of_circles) does not make yet.
    CircleHull(CircleHullShape),
    /// An arc whose circle crosses the axis outside the arc, where its revolution is not
    /// made: a whole spindle torus, or (a sweep) an arc in a section that is not rigid.
    SpindleTorus {
        /// The segment.
        at: SegmentRef,
    },
    /// A revolve's ellipse arc that touches the axis inside itself, or meets it at an end
    /// tangent to it: its surface has a cusp or a pinch there, not made.
    EllipseTouch {
        /// The segment.
        at: SegmentRef,
    },
    /// An extrusion of a segment the region holds as several pieces
    /// ([`scx_planar::SourceMap`]) whose walls do not go on across a cut as one: the result
    /// names one wall for each segment given.
    SplitWall {
        /// The segment given.
        at: SegmentRef,
    },
    /// A sweep's helix piece in a path with a corner or a closed path, or carrying an
    /// oblique plain profile: its walls are not of an analytic kind, the procedural path
    /// sweep's net along a helix does not certify in reasonable time (three turns of a unit
    /// circle: over two minutes, the bound short of the tolerance), and the skin
    /// (`sweep::skin`) takes smooth open paths only, as the pin's `sweep_controlled` does.
    HelixPiece {
        /// The path piece.
        piece: usize,
    },
    /// A sweep's corner next to an arc piece, met by the walls in closed form: the mitre
    /// plane cuts the arc's walls (a cone, sphere or torus) in curves that are not conics.
    /// [`sweep`](crate::sweep()) decides such a path up front and sweeps it run by run, cut back
    /// to the mitres and united (module `sweep::cornered`). It returns this only round a closed
    /// path cut at that corner alone, which is one run unless it can be opened at a smooth joint
    /// too: not where the cuts at the corner reach every such joint, nor where the path brings the
    /// profile back turned.
    /// [`sweep_open`](crate::sweep_open) fills the gap where the two runs' cuts part (module
    /// `sweep::gap`, PF1536) and returns it only where that fill is not made: a segment whose
    /// crossings of the mitre plane the certified arithmetic leaves undecided, or a run's cut
    /// that is not one path through the ends found for the gap; and where no point of the chain
    /// goes once from one corner's cut to the next, so that which part of the run is kept is not
    /// known.
    /// Corner `j` is [`Stop::Corner`](crate::Stop::Corner)`(j)`; a closed path's closing
    /// corner is the one after the path's last.
    CornerOnArc {
        /// The corner.
        corner: usize,
    },
    /// The union of a plain sweep's two stretches, swept apart because the path's ends lie
    /// back to back sharing area (the pin's `swept_open`, #25022), was not made: the
    /// Boolean's cause, whose kind it keeps.
    EndsJoin(BooleanError),
    /// A hole's skin was not cut from a skinned sweep's outer one (a sweep by rails or along a
    /// helix, module `sweep::skin`): the Boolean's cause, other than its stop, whose kind it keeps.
    SkinHole(BooleanError),
    /// Whether the two ends of a plain sweep share area in the plane they lie in was not
    /// decided ([`scx_planar::regions_overlap`]'s cause, other than its stop; the kind is
    /// the cause's).
    EndsOverlap(RegionBooleanError),
    /// A wall of a sweep whose ends lie back to back has no face left after the union of its
    /// two stretches (the other stretch covers it).
    EndsWallLost {
        /// The path piece.
        piece: usize,
    },
    /// A plain sweep through a corner next to an arc piece is swept run by run, each run cut
    /// back to its mitre planes and the runs united (SolidCraft's `cornered`, module
    /// `sweep::cornered`); a cut or the union was not made: the Boolean's cause, whose kind it
    /// keeps.
    CornerJoin(BooleanError),
    /// The caller's budget ran out before it was decided whether a sweep whose path comes back
    /// near itself runs into itself.
    CrossingWork(Exhausted),
    /// The caller's budget ran out before an open sweep found where along the path its chain is
    /// drawn, or before the walls of a closed sheet were turned to look out of it
    /// ([`closed_walls_face_out`](crate::closed_walls_face_out)).
    SideWork(Exhausted),
    /// The cut of a sweep's profile along the axis of a bend it reaches past (module
    /// `sweep::bent`, KC-1) was not decided: the planar Boolean's cause, other than its
    /// stop. The kind is the cause's.
    BendCut(RegionBooleanError),
    /// A wall of a plain sweep through a corner next to an arc piece has no face left after
    /// its run is cut back to its mitre planes and the runs are united (the mitre takes it
    /// whole).
    CornerWallLost {
        /// The path piece.
        piece: usize,
    },
    /// A sweep through a sharp corner of its path beside an arc, whose profile reaches inside the
    /// corner: the two runs meet there on a curve, and the cut made, on the plane halving the
    /// corner, would leave out or add material (PF10913).
    CornerCurved {
        /// The corner.
        corner: usize,
    },
    /// The cut runs of a sweep through a corner next to an arc piece were not stitched into one
    /// sheet (module `sweep::cornered`, "Sheets") or, along the wall that cut both, into one
    /// solid: the stitch's cause, whose kind it keeps, by its name.
    CornerSew {
        /// The stitch's kind.
        kind: ErrorKind,
        /// The stitch's name for its cause.
        name: &'static str,
    },
    /// The cut runs of an open sweep through a corner next to an arc piece, decided up front
    /// to meet on one curve of each mitre plane, were stitched with `open` edges there left
    /// open: a seam the stitch could not certify within coincidence (never sewn over).
    CornerSeamOpen {
        /// The edges left open.
        open: usize,
    },
    /// The walls and caps of a [`blended_revolve`](crate::blended_revolve) were not stitched
    /// into one solid: the stitch's cause, whose kind it keeps, by its name.
    BlendedJoin {
        /// The stitch's kind.
        kind: ErrorKind,
        /// The stitch's name for its cause.
        name: &'static str,
    },
}

/// A fault of the constructor itself, detected: our bug.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Defect {
    /// A curve of the body could not be made.
    Curve(CurveError),
    /// The draft holds no entity the constructor just made.
    Absent(Absent),
    /// An edge's parameter interval is empty.
    Interval,
    /// A face's plane has no frame: its normal and an edge direction do not span one.
    PlaneFrame,
    /// A surface of the body could not be made from sizes already validated.
    Surface(SurfaceError),
    /// The writer gave a face no exact pcurves.
    Pcurve(PcurveWriteError),
    /// A solid face was written to a draft that has no solid region (a sheet's).
    NoSolid,
    /// `Draft::finish` refused the draft the constructor built.
    Finish(FinishCause),
    /// The faces of a closed sheet that look into it were not turned over.
    Turn(Box<ReverseError>),
    /// A sweep's own stations were refused by the frames of a path already validated.
    ///
    /// A [`FrameError::Gap`] here is one of the path as the sweep restates it, not of the path as
    /// given: a part of it read at the document's resolution, or a closed path taken from its
    /// first corner, the two halves it was started between made one arc about the first's centre,
    /// which can put the arc's end farther from the next piece than either half's was. Its `index`
    /// is still the given path's piece after the gap.
    Station(FrameError),
    /// The planar union of a prism's regions, or of the two cutters of one run of a sweep, did
    /// not close its kept pieces into loops ([`RegionBooleanError::Defect`]).
    RegionUnion,
    /// A cornered sweep named a face at a cut corner that no run leaves: the corner's runs
    /// were found without it.
    CornerUnrun {
        /// The corner's index along the path.
        corner: usize,
    },
}

/// The pieces and corners a frame error names, as [`MakeError::renumbered`] has them.
pub(crate) fn renumber_frame(
    e: &mut FrameError,
    piece: impl Fn(usize) -> usize,
    corner: impl Fn(usize) -> usize,
) {
    match e {
        FrameError::Gap { index, .. }
        | FrameError::DoublesBack { index }
        | FrameError::InPlane { index }
        | FrameError::HelixCrossing { index } => *index = piece(*index),
        FrameError::NoCorner(k) => *k = corner(*k),
        // `Pieces`, `Piece`, `Normal`, and `Fraction`, a number that is no place on a path; the
        // enum is another crate's, which leaves no match of it whole
        _ => {}
    }
}

/// `e` with the place along the path it names read as `corner` and `fraction` take it.
fn renumber_law(e: &mut LawFault, corner: impl Fn(usize) -> usize, fraction: impl Fn(f64) -> f64) {
    let stop = match e {
        LawFault::Crossing { stop }
        | LawFault::SizedPast { stop }
        | LawFault::Folds { stop, .. }
        | LawFault::AlongDirection { stop }
        | LawFault::Rail { stop, .. }
        | LawFault::RailsMeet { stop } => stop,
        LawFault::Twist(_)
        | LawFault::EndScale(_)
        | LawFault::LeastCrossing(_)
        | LawFault::LeastSine(_)
        | LawFault::InPathPlane => return,
    };
    match stop {
        Stop::At(f) => *f = fraction(*f),
        Stop::Corner(k) => *k = corner(*k),
        _ => {}
    }
}

/// Why no body was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MakeError {
    /// The input is wrong.
    Refused(Refusal),
    /// The input is valid but this build does not make it.
    Unsupported(Unsupported),
    /// The constructor's own fault.
    Defect(Defect),
    /// A table ran out of ids.
    Full(TableFull),
    /// The caller stopped the constructor.
    Stopped(Stopped),
    /// A loft was not made ([`loft`](crate::loft::loft)), with its own cause.
    Loft(LoftError),
    /// The faces and edges of a [`spline_body`](crate::spline_body) make no body: the
    /// caller's input, with its own cause.
    SplineBody(SplineBodyFault),
    /// Face descriptions [`sew`](crate::sew) refuses: the caller's input, with its own cause.
    Sew(SewFault),
    /// Face descriptions [`sew`](crate::sew) does not make yet.
    SewUnsupported(SewUnsupported),
}

impl MakeError {
    /// The error with each path piece it names read as `piece` takes it, each corner as `corner`
    /// and each fraction of the path's length as `fraction`: of a sweep of another path than the
    /// caller's, a part of it or the same restated. Two pieces, or two fractions, stay in order.
    ///
    /// A variant that names a place along a path has an arm here; the regions and segments the
    /// others name are none. The matches name every variant, so a new one has to be put on one
    /// side or the other.
    #[must_use]
    pub(crate) fn renumbered(
        self,
        piece: impl Fn(usize) -> usize,
        corner: impl Fn(usize) -> usize,
        fraction: impl Fn(f64) -> f64,
    ) -> Self {
        let mut e = self;
        let pair = |a: &mut usize, b: &mut usize| {
            let (i, j) = (piece(*a), piece(*b));
            (*a, *b) = (i.min(j), i.max(j));
        };
        match &mut e {
            Self::Refused(r) => match r {
                Refusal::TightArc { piece: p, .. }
                | Refusal::MitresMeet { piece: p }
                | Refusal::ShortPiece { piece: p, .. }
                | Refusal::ArcTurn { piece: p, .. }
                | Refusal::HelixStations { piece: p, .. }
                | Refusal::HelixPrecision { piece: p }
                | Refusal::CoilsMeet { piece: p, .. } => *p = piece(*p),
                Refusal::PiecesMeet { first, second, .. }
                | Refusal::PiecesUndecided { first, second } => pair(first, second),
                Refusal::TurnsBack {
                    piece: p, beside, ..
                } => (*p, *beside) = (piece(*p), piece(*beside)),
                Refusal::MitreCrossing { corner: k, .. } => *k = corner(*k),
                Refusal::MeetsItself { first, second } => {
                    let (a, b) = (fraction(*first), fraction(*second));
                    (*first, *second) = (a.min(b), a.max(b));
                }
                Refusal::Path(f) => renumber_frame(f, piece, corner),
                Refusal::Law(e) => renumber_law(e, corner, fraction),
                Refusal::Size { .. }
                | Refusal::Profile(_)
                | Refusal::Span { .. }
                | Refusal::Resolution { .. }
                | Refusal::Annulus { .. }
                | Refusal::ZeroRadii
                | Refusal::NoRegions
                | Refusal::UvBox { .. }
                | Refusal::SideTooShort { .. }
                | Refusal::SelfIntersecting { .. }
                | Refusal::Polyhedron(_)
                | Refusal::NurbsSolid(_)
                | Refusal::Cavity(_)
                | Refusal::CircleHull(_)
                | Refusal::Screw(_)
                | Refusal::Blended(_)
                | Refusal::CrossesAxis { .. }
                | Refusal::Turn { .. }
                | Refusal::Placement { .. }
                | Refusal::ClosedTurned { .. }
                | Refusal::Lines(_)
                | Refusal::ClosedSide { .. }
                | Refusal::WedgeTop { .. } => {}
            },
            Self::Unsupported(u) => match u {
                Unsupported::HelixPiece { piece: p }
                | Unsupported::WallsBesideAxis { piece: p, .. }
                | Unsupported::EndsWallLost { piece: p }
                | Unsupported::CornerWallLost { piece: p } => *p = piece(*p),
                Unsupported::CornerOnArc { corner: k }
                | Unsupported::CornerCurved { corner: k } => {
                    *k = corner(*k);
                }
                Unsupported::Profile(_)
                | Unsupported::Segment(_)
                | Unsupported::ObliqueTrim(_)
                | Unsupported::RegionsMeet { .. }
                | Unsupported::RegionsTouch { .. }
                | Unsupported::RegionUnion(_)
                | Unsupported::NurbsFace
                | Unsupported::FittedSurface
                | Unsupported::NeedsKind { .. }
                | Unsupported::RailsAtCorner
                | Unsupported::OpenFrameAtCorner
                | Unsupported::JoinedRun { .. }
                | Unsupported::CircleHull(_)
                | Unsupported::SpindleTorus { .. }
                | Unsupported::EllipseTouch { .. }
                | Unsupported::SplitWall { .. }
                | Unsupported::EndsJoin(_)
                | Unsupported::SkinHole(_)
                | Unsupported::EndsOverlap(_)
                | Unsupported::CornerJoin(_)
                | Unsupported::CrossingWork(_)
                | Unsupported::BendCut(_)
                | Unsupported::SideWork(_)
                | Unsupported::CornerSew { .. }
                | Unsupported::CornerSeamOpen { .. }
                | Unsupported::BlendedJoin { .. } => {}
            },
            Self::Defect(d) => match d {
                Defect::CornerUnrun { corner: k } => *k = corner(*k),
                Defect::Station(f) => renumber_frame(f, piece, corner),
                Defect::Curve(_)
                | Defect::Absent(_)
                | Defect::Interval
                | Defect::PlaneFrame
                | Defect::Surface(_)
                | Defect::Pcurve(_)
                | Defect::NoSolid
                | Defect::Finish(_)
                | Defect::Turn(_)
                | Defect::RegionUnion => {}
            },
            Self::Full(_)
            | Self::Stopped(_)
            | Self::Loft(_)
            | Self::SplineBody(_)
            | Self::Sew(_)
            | Self::SewUnsupported(_) => {}
        }
        e
    }

    /// The kind: [`ErrorKind::Refused`] for a refusal, [`ErrorKind::Unsupported`] for an
    /// unsupported input, [`ErrorKind::Defect`] for a defect, [`ErrorKind::Exhausted`] for a
    /// full table. A coil whose turns meet has its own ([`MeetingFault::kind`]).
    ///
    /// [`MeetingFault::kind`]: crate::MeetingFault::kind
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(Refusal::Screw(ScrewFault::Meeting(e))) => e.kind(),
            Self::Refused(Refusal::Lines(LinesFault::Exhausted(e))) => e.kind(),
            Self::Refused(Refusal::Lines(LinesFault::Stopped(e))) | Self::Stopped(e) => e.kind(),
            Self::Unsupported(
                Unsupported::EndsJoin(e) | Unsupported::SkinHole(e) | Unsupported::CornerJoin(e),
            ) => e.kind(),
            Self::Unsupported(
                Unsupported::CornerSew { kind, .. } | Unsupported::BlendedJoin { kind, .. },
            ) => *kind,
            // a spent budget or a set stop met in a surface or curve is a limit, not a fault
            Self::Unsupported(
                Unsupported::ObliqueTrim(ParameterLineError::Exhausted(_))
                | Unsupported::CrossingWork(_)
                | Unsupported::SideWork(_),
            )
            | Self::Defect(
                Defect::Surface(SurfaceError::Exhausted(_))
                | Defect::Curve(CurveError::Exhausted(_)),
            )
            | Self::Full(_) => ErrorKind::Exhausted,
            Self::Unsupported(
                Unsupported::EndsOverlap(e) | Unsupported::RegionUnion(e) | Unsupported::BendCut(e),
            ) => e.kind(),
            Self::Defect(
                Defect::Surface(SurfaceError::Stopped) | Defect::Curve(CurveError::Stopped),
            ) => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
            // where a cavity lies was not answered: the question's own kind
            Self::SplineBody(SplineBodyFault::Cavity {
                cause: CavityCause::Query(e),
                ..
            }) => e.kind(),
            Self::Refused(_) | Self::SplineBody(_) | Self::Sew(_) => ErrorKind::Refused,
            Self::Unsupported(_) | Self::SewUnsupported(_) => ErrorKind::Unsupported,
            Self::Loft(e) => e.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(Refusal::Size { .. }) => "size",
            Self::Refused(Refusal::Profile(_)) => "profile",
            Self::Refused(Refusal::Span { .. }) => "span",
            Self::Refused(Refusal::Resolution { .. }) => "resolution",
            Self::Unsupported(Unsupported::Profile(_)) => "profile_undecided",
            Self::Unsupported(Unsupported::Segment(_)) => "segment_kind",
            Self::Unsupported(Unsupported::ObliqueTrim(_)) => "oblique_trim",
            Self::Refused(Refusal::Annulus { .. }) => "annulus",
            Self::Refused(Refusal::ZeroRadii) => "zero_radii",
            Self::Refused(Refusal::NoRegions) => "no_regions",
            Self::Refused(Refusal::Lines(_)) => "lines",
            Self::Unsupported(Unsupported::RegionsMeet { .. }) => "regions_meet",
            Self::Unsupported(Unsupported::RegionsTouch { .. }) => "regions_touch",
            Self::Unsupported(Unsupported::RegionUnion(_)) => "region_union",
            Self::Defect(Defect::RegionUnion) => "region_union_defect",
            Self::Defect(Defect::CornerUnrun { .. }) => "corner_unrun_defect",
            Self::Refused(Refusal::SelfIntersecting { .. }) => "self_intersecting",
            Self::Refused(Refusal::UvBox { .. }) => "uv_box",
            Self::Refused(Refusal::SideTooShort { .. }) => "side_too_short",
            Self::Unsupported(Unsupported::NurbsFace) => "nurbs_face",
            Self::Unsupported(Unsupported::FittedSurface) => "fitted_surface",
            Self::Refused(Refusal::Polyhedron(_)) => "polyhedron",
            Self::Refused(Refusal::NurbsSolid(_)) => "nurbs_solid",
            Self::Refused(Refusal::Cavity(_)) => "cavity",
            Self::Refused(Refusal::CircleHull(_)) => "circle_hull",
            Self::Unsupported(Unsupported::CircleHull(_)) => "circle_hull_shape",
            Self::Refused(Refusal::Law(_)) => "sweep_law",
            Self::Refused(Refusal::Screw(_)) => "screw",
            Self::Refused(Refusal::Blended(_)) => "blended_revolve",
            Self::Unsupported(Unsupported::NeedsKind { .. }) => "needs_kind",
            Self::Unsupported(Unsupported::WallsBesideAxis { .. }) => "walls_beside_axis",
            Self::Unsupported(Unsupported::RailsAtCorner) => "rails_at_corner",
            Self::Unsupported(Unsupported::OpenFrameAtCorner) => "open_frame_at_corner",
            Self::Unsupported(Unsupported::JoinedRun { .. }) => "joined_run",
            Self::Refused(Refusal::CrossesAxis { .. }) => "crosses_axis",
            Self::Refused(Refusal::Turn { .. }) => "turn",
            Self::Refused(Refusal::ClosedSide { .. }) => "closed_side",
            Self::Unsupported(Unsupported::SpindleTorus { .. }) => "spindle_torus",
            Self::Unsupported(Unsupported::EllipseTouch { .. }) => "ellipse_touch",
            Self::Unsupported(Unsupported::SplitWall { .. }) => "split_wall",
            Self::Refused(Refusal::Path(_)) => "path",
            Self::Refused(Refusal::Placement { .. }) => "placement",
            Self::Refused(Refusal::MitreCrossing { .. }) => "mitre_crossing",
            Self::Refused(Refusal::TightArc { .. }) => "tight_arc",
            Self::Refused(Refusal::CoilsMeet { .. }) => "coils_meet",
            Self::Refused(Refusal::MitresMeet { .. }) => "mitres_meet",
            Self::Refused(Refusal::HelixStations { .. }) => "helix_stations",
            Self::Refused(Refusal::HelixPrecision { .. }) => "helix_precision",
            Self::Refused(Refusal::ShortPiece { .. }) => "short_piece",
            Self::Refused(Refusal::ArcTurn { .. }) => "arc_turn",
            Self::Refused(Refusal::ClosedTurned { .. }) => "closed_turned",
            Self::Refused(Refusal::MeetsItself { .. }) => "meets_itself",
            Self::Refused(Refusal::PiecesMeet { .. }) => "pieces_meet",
            Self::Refused(Refusal::PiecesUndecided { .. }) => "pieces_undecided",
            Self::Refused(Refusal::TurnsBack { .. }) => "turns_back",
            Self::Refused(Refusal::WedgeTop { .. }) => "wedge_top",
            Self::Unsupported(Unsupported::HelixPiece { .. }) => "helix_piece",
            Self::Unsupported(Unsupported::CornerOnArc { .. }) => "corner_on_arc",
            Self::Unsupported(Unsupported::EndsJoin(_)) => "ends_join",
            Self::Unsupported(Unsupported::SkinHole(_)) => "skin_hole",
            Self::Unsupported(Unsupported::EndsOverlap(_)) => "ends_overlap",
            Self::Unsupported(Unsupported::EndsWallLost { .. }) => "ends_wall_lost",
            Self::Unsupported(Unsupported::CornerJoin(_)) => "corner_join",
            Self::Unsupported(Unsupported::CrossingWork(e) | Unsupported::SideWork(e)) => e.name(),
            Self::Unsupported(Unsupported::BendCut(_)) => "bend_cut",
            Self::Unsupported(Unsupported::CornerWallLost { .. }) => "corner_wall_lost",
            Self::Unsupported(Unsupported::CornerCurved { .. }) => "corner_curved",
            Self::Unsupported(Unsupported::CornerSew { .. }) => "corner_sew",
            Self::Unsupported(Unsupported::CornerSeamOpen { .. }) => "corner_seam_open",
            Self::Unsupported(Unsupported::BlendedJoin { .. }) => "blended_join",
            Self::Defect(Defect::Turn(_)) => "turn-sheet",
            Self::Defect(Defect::Station(_)) => "station",
            Self::Defect(Defect::Surface(_)) => "surface",
            Self::Defect(Defect::Curve(_)) => "curve",
            Self::Defect(Defect::Absent(_)) => "absent",
            Self::Defect(Defect::Interval) => "interval",
            Self::Defect(Defect::PlaneFrame) => "plane_frame",
            Self::Defect(Defect::Pcurve(_)) => "pcurve",
            Self::Defect(Defect::Finish(_)) => "finish",
            Self::Defect(Defect::NoSolid) => "no_solid",
            Self::Full(_) => "table_full",
            Self::Stopped(e) => e.name(),
            Self::Loft(e) => e.name(),
            Self::SplineBody(_) => "spline_body",
            Self::Sew(_) => "sew",
            Self::SewUnsupported(_) => "sew_unsupported",
        }
    }
}

impl fmt::Display for Defect {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&MakeError::Defect(self.clone()), f)
    }
}

impl fmt::Display for MakeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(Refusal::Size {
                dimension,
                value,
                floor,
            }) => write!(
                f,
                "the {} size {value} mm is not finite and above the resolution {} mm",
                dimension.name(),
                floor.mm()
            ),
            Self::Refused(Refusal::Profile(e)) => write!(f, "the profile: {e}"),
            Self::Refused(Refusal::Span { start, end, floor }) => write!(
                f,
                "the heights {start} mm and {end} mm are not finite and more than the resolution {} mm apart",
                floor.mm()
            ),
            Self::Refused(Refusal::Resolution { region, document }) => write!(
                f,
                "the region's resolution {} mm is not the document's {} mm",
                region.zone().mm(),
                document.zone().mm()
            ),
            Self::Unsupported(Unsupported::Profile(e)) => {
                write!(f, "the profile is undecided: {e}")
            }
            Self::Unsupported(Unsupported::Segment(at)) => {
                write!(f, "{at} is of a kind not swept yet")
            }
            Self::Unsupported(Unsupported::ObliqueTrim(e)) => {
                write!(f, "an oblique trim's edge cannot be formed: {e}")
            }
            Self::Refused(Refusal::Annulus { outer, inner }) => write!(
                f,
                "the inner radii {}, {} mm are not inside the outer radii {}, {} mm with a wall between",
                inner[0], inner[1], outer[0], outer[1]
            ),
            Self::Refused(Refusal::ZeroRadii) => write!(f, "both radii of the cone are zero"),
            Self::Refused(Refusal::NoRegions) => write!(f, "no regions were given"),
            Self::Refused(Refusal::Lines(e)) => write!(f, "{e}"),
            Self::Unsupported(Unsupported::RegionsMeet { first, second }) => write!(
                f,
                "regions {first} and {second} overlap, touch or cross: merging them is not done yet"
            ),
            Self::Unsupported(Unsupported::RegionsTouch { first, second }) => write!(
                f,
                "the pieces of regions {first} and {second} united touch at their boundaries"
            ),
            Self::Unsupported(Unsupported::RegionUnion(e)) => {
                write!(f, "the union of the regions is undecided: {e}")
            }
            Self::Defect(Defect::RegionUnion) => {
                write!(f, "the union of the regions did not close into loops")
            }
            Self::Defect(Defect::CornerUnrun { corner }) => {
                write!(
                    f,
                    "a face was named at corner {corner}, which no run leaves"
                )
            }
            Self::Refused(Refusal::SelfIntersecting { major, minor }) => write!(
                f,
                "the torus's minor radius {minor} mm exceeds its major radius {major} mm: the tube crosses its axis"
            ),
            Self::Refused(Refusal::SideTooShort { length, floor }) => write!(
                f,
                "a side of the face is {} mm long, not above the resolution's {} mm",
                length.mm(),
                floor.mm()
            ),
            Self::Refused(Refusal::UvBox { u, v }) => write!(
                f,
                "the uv box u {}..{}, v {}..{} is empty, longer than a period or past the surface's domain",
                u[0], u[1], v[0], v[1]
            ),
            Self::Unsupported(Unsupported::NurbsFace) => {
                write!(
                    f,
                    "a face on a NURBS surface whose boundary meets itself is not made yet"
                )
            }
            Self::Unsupported(Unsupported::FittedSurface) => write!(
                f,
                "a face on a procedural surface with no exact NURBS image (a fitted net) is not made yet"
            ),
            Self::Refused(Refusal::Polyhedron(e)) => write!(f, "the polyhedron: {e}"),
            Self::Refused(Refusal::NurbsSolid(e)) => write!(f, "the NURBS solid: {e}"),
            Self::Refused(Refusal::Cavity(e)) => write!(f, "the cavity: {e}"),
            Self::Refused(Refusal::CircleHull(e)) => write!(f, "the hull of two circles: {e}"),
            Self::Unsupported(Unsupported::CircleHull(e)) => {
                write!(f, "the hull of two circles is not made yet: {e}")
            }
            Self::Refused(Refusal::Law(e)) => write!(f, "the sweep's laws: {e}"),
            Self::Refused(Refusal::Screw(e)) => write!(f, "the screw: {e}"),
            Self::Refused(Refusal::Blended(e)) => write!(f, "the blended revolve: {e}"),
            Self::Unsupported(Unsupported::NeedsKind { kind }) => {
                write!(
                    f,
                    "this needs the {} surface kind, not built yet",
                    kind.name()
                )
            }
            Self::Unsupported(Unsupported::WallsBesideAxis {
                piece,
                reach,
                apart,
            }) => write!(
                f,
                "the profile reaches {reach} mm past the axis of path piece {piece}, where the straight walls either side of the bend are only {apart} mm apart"
            ),
            Self::Unsupported(Unsupported::RailsAtCorner) => {
                write!(
                    f,
                    "guide rails along a path with a corner are not followed yet"
                )
            }
            Self::Unsupported(Unsupported::OpenFrameAtCorner) => write!(
                f,
                "an open sweep by shape laws or guide rails is along one smooth run only"
            ),
            Self::Unsupported(Unsupported::JoinedRun { route }) => write!(
                f,
                "a sweep {} does not join a run of segments into one wall yet",
                match route {
                    JoinedRoute::Pinched => "of a pinched region",
                }
            ),
            Self::Refused(Refusal::CrossesAxis { at }) => {
                write!(f, "{at} crosses the axis of the revolve")
            }
            Self::Refused(Refusal::ClosedSide { area, bound }) => write!(
                f,
                "which side the closed walls enclose is not told: the profile's area {area} mm2 is within {bound} mm2 of nothing"
            ),
            Self::Refused(Refusal::Turn { from, to }) => write!(
                f,
                "the turn from {from} to {to} radians is not increasing, finite, less than a whole turn and more than the resolution from either cap to the other"
            ),
            Self::Unsupported(Unsupported::SpindleTorus { at }) => {
                write!(f, "{at} revolves to a spindle torus, which is not made yet")
            }
            Self::Unsupported(Unsupported::SplitWall { at }) => {
                write!(
                    f,
                    "segment {} of {} is held in pieces whose walls do not make one",
                    at.segment, at.in_loop
                )
            }
            Self::Unsupported(Unsupported::EllipseTouch { at }) => {
                write!(
                    f,
                    "{at} is an ellipse that touches the axis, which is not made"
                )
            }
            Self::Refused(Refusal::Path(e)) => write!(f, "the path: {e}"),
            Self::Refused(Refusal::MitreCrossing { corner, cause }) => write!(
                f,
                "a profile segment's crossings of corner {corner}'s mitre plane: {cause}"
            ),
            Self::Refused(Refusal::Placement { offset, tilt }) => write!(
                f,
                "the profile's frame is {offset} mm from the path's start and its z axis {tilt} from the start's tangent"
            ),
            Self::Refused(Refusal::TightArc {
                piece,
                radius,
                reach,
            }) => write!(
                f,
                "path piece {piece}'s arc of radius {radius} mm is too tight: the profile reaches {reach} mm towards its axis"
            ),
            Self::Refused(Refusal::HelixStations { piece, needed }) => write!(
                f,
                "path piece {piece}'s helix asks a skin of {needed} stations, one each step of its turn, past the most a skin takes"
            ),
            Self::Refused(Refusal::HelixPrecision { piece }) => write!(
                f,
                "path piece {piece}'s helix is too small a part of the path for its skin stations to be told apart"
            ),
            Self::Refused(Refusal::CoilsMeet {
                piece,
                pitch,
                clear_at,
            }) => write!(
                f,
                "path piece {piece}'s helix rises {pitch} mm a turn, and the samples indicate an outer-wall crossing of neighbouring coils, or the coils lie on each other: try a pitch of {clear_at} mm"
            ),
            Self::Refused(Refusal::MitresMeet { piece }) => write!(
                f,
                "path piece {piece} is too short for the mitres at its ends: the walls would fold"
            ),
            Self::Refused(Refusal::ShortPiece { piece, length }) => write!(
                f,
                "path piece {piece} sweeps a profile vertex along an edge of {length} mm, not provably longer than the resolution"
            ),
            Self::Refused(Refusal::ArcTurn { piece, angle }) => write!(
                f,
                "path piece {piece}'s arc turns {angle} radians: the swept profile would meet itself"
            ),
            Self::Refused(Refusal::MeetsItself { first, second }) => write!(
                f,
                "the swept profile near the fractions {first} and {second} of the path is not proved clear of itself: the path comes back within its reach"
            ),
            Self::Refused(Refusal::PiecesMeet { first, second, at }) => write!(
                f,
                "the sweep of path piece {second} runs into that of path piece {first} at ({}, {}, {})",
                at.x, at.y, at.z
            ),
            Self::Refused(Refusal::PiecesUndecided { first, second }) => write!(
                f,
                "whether the sweep of path piece {second} runs into that of path piece {first} is \
                 not decided, and the two cannot be united"
            ),
            Self::Refused(Refusal::TurnsBack { piece, beside, at }) => write!(
                f,
                "the chain leans to the path, and the arc of path piece {piece} carries it back into \
                 the sweep of path piece {beside} at ({}, {}, {}): give the arc a larger \
                 radius or move the chain nearer to the path",
                at.x, at.y, at.z
            ),
            Self::Refused(Refusal::ClosedTurned { off }) => write!(
                f,
                "the closed path brings the profile back {off} mm from itself: its ends need a twist to meet"
            ),
            Self::Refused(Refusal::WedgeTop {
                x: [x0, x1],
                z: [z0, z1],
            }) => write!(
                f,
                "the wedge's top spans x {x0} to {x1} mm and z {z0} to {z1} mm are not finite and ordered, both collapsed, or one is narrower than the resolution"
            ),
            Self::Unsupported(Unsupported::HelixPiece { piece }) => write!(
                f,
                "path piece {piece} is a helix, whose swept walls are not made yet"
            ),
            Self::Unsupported(Unsupported::CornerOnArc { corner }) => write!(
                f,
                "corner {corner} is next to an arc piece, whose mitre is not made yet"
            ),
            Self::Unsupported(Unsupported::EndsJoin(e)) => write!(
                f,
                "the two stretches of a sweep whose ends lie back to back were not united: {e}"
            ),
            Self::Unsupported(Unsupported::SkinHole(e)) => {
                write!(f, "a hole's skin was not cut from the swept skin: {e}")
            }
            Self::Unsupported(Unsupported::EndsOverlap(e)) => write!(
                f,
                "whether a sweep's ends share area in their plane was not decided: {e}"
            ),
            Self::Unsupported(Unsupported::BendCut(e)) => write!(
                f,
                "a sweep's profile was not cut along the axis of a bend it reaches past: {e}"
            ),
            Self::Unsupported(Unsupported::EndsWallLost { piece }) => write!(
                f,
                "the wall along path piece {piece} is lost in the union of a sweep whose ends lie back to back"
            ),
            Self::Unsupported(Unsupported::SideWork(e)) => {
                write!(
                    f,
                    "placing a sheet's chain or turning its closed walls outward: {e}"
                )
            }
            Self::Unsupported(Unsupported::CrossingWork(e)) => write!(
                f,
                "whether the sweep's path runs into itself is not decided: {e}"
            ),
            Self::Unsupported(Unsupported::CornerJoin(e)) => write!(
                f,
                "the runs of a sweep between its corners were not cut and united: {e}"
            ),
            Self::Unsupported(Unsupported::CornerWallLost { piece }) => write!(
                f,
                "the wall along path piece {piece} is lost to a mitre of a sweep through a corner next to an arc piece"
            ),
            Self::Unsupported(Unsupported::CornerCurved { corner }) => write!(
                f,
                "inside corner {corner} of the path, beside an arc, the walls of a sweep meet on a curve, which is not cut yet"
            ),
            Self::Unsupported(Unsupported::BlendedJoin { name, .. }) => write!(
                f,
                "the walls and caps of a blended revolve were not stitched into a solid: {name}"
            ),
            Self::Unsupported(Unsupported::CornerSew { name, .. }) => write!(
                f,
                "the cut runs of an open sweep through a corner next to an arc piece were not stitched: {name}"
            ),
            Self::Unsupported(Unsupported::CornerSeamOpen { open }) => write!(
                f,
                "{open} edges of the mitres of an open sweep through a corner next to an arc piece were left open by the stitch"
            ),
            Self::Defect(Defect::Station(e @ FrameError::Gap { .. })) => {
                write!(f, "the path as the sweep restates it: {e}")
            }
            Self::Defect(Defect::Turn(e)) => write!(f, "a closed sheet's faces: {e}"),
            Self::Defect(Defect::Station(e)) => write!(f, "a sweep's station: {e}"),
            Self::Defect(Defect::Surface(e)) => write!(f, "a surface of the body: {e}"),
            Self::Defect(Defect::Curve(e)) => write!(f, "a curve of the body: {e}"),
            Self::Defect(Defect::Absent(e)) => e.fmt(f),
            Self::Defect(Defect::Interval) => write!(f, "an edge's interval is empty"),
            Self::Defect(Defect::PlaneFrame) => write!(f, "a face's plane has no frame"),
            Self::Defect(Defect::Pcurve(e)) => write!(f, "no exact pcurves: {e}"),
            Self::Defect(Defect::Finish(c)) => write!(f, "the draft is not a body: {c}"),
            Self::Defect(Defect::NoSolid) => write!(f, "a solid face was written to a sheet"),
            Self::Full(e) => e.fmt(f),
            Self::Stopped(_) => write!(f, "the construction was stopped"),
            Self::Loft(e) => e.fmt(f),
            Self::SplineBody(e) => write!(f, "the spline body: {e}"),
            Self::Sew(e) => write!(f, "sew: {e}"),
            Self::SewUnsupported(e) => write!(f, "sew: not supported yet: {e}"),
        }
    }
}

impl core::error::Error for MakeError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Defect(Defect::Curve(e)) => Some(e),
            Self::Defect(Defect::Absent(e)) => Some(e),
            Self::Defect(Defect::Pcurve(e)) => Some(e),
            Self::Defect(Defect::Surface(e)) => Some(e),
            Self::Defect(Defect::Finish(c)) => Some(c),
            Self::Defect(Defect::Turn(e)) => Some(e.as_ref()),
            Self::Refused(Refusal::Profile(e)) | Self::Unsupported(Unsupported::Profile(e)) => {
                Some(e)
            }
            Self::Refused(Refusal::Path(e)) | Self::Defect(Defect::Station(e)) => Some(e),
            Self::Full(e) => Some(e),
            Self::Stopped(e) => Some(e),
            Self::Unsupported(Unsupported::CrossingWork(e) | Unsupported::SideWork(e)) => Some(e),
            Self::Loft(e) => Some(e),
            Self::SplineBody(e) => Some(e),
            Self::Sew(e) => Some(e),
            Self::SewUnsupported(e) => Some(e),
            Self::Unsupported(
                Unsupported::EndsJoin(e) | Unsupported::SkinHole(e) | Unsupported::CornerJoin(e),
            ) => Some(e),
            Self::Unsupported(
                Unsupported::EndsOverlap(e) | Unsupported::RegionUnion(e) | Unsupported::BendCut(e),
            ) => Some(e),
            Self::Refused(_)
            | Self::Unsupported(_)
            | Self::Defect(
                Defect::PlaneFrame
                | Defect::Interval
                | Defect::NoSolid
                | Defect::RegionUnion
                | Defect::CornerUnrun { .. },
            ) => None,
        }
    }
}

impl From<Stopped> for MakeError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl From<LoftError> for MakeError {
    fn from(e: LoftError) -> Self {
        Self::Loft(e)
    }
}

impl From<TableFull> for MakeError {
    fn from(e: TableFull) -> Self {
        Self::Full(e)
    }
}

impl From<PcurveWriteError> for MakeError {
    fn from(e: PcurveWriteError) -> Self {
        Self::Defect(Defect::Pcurve(e))
    }
}

impl From<CurveError> for MakeError {
    fn from(e: CurveError) -> Self {
        Self::Defect(Defect::Curve(e))
    }
}

impl From<SurfaceError> for MakeError {
    fn from(e: SurfaceError) -> Self {
        Self::Defect(Defect::Surface(e))
    }
}

/// A path the frames refused is the caller's to change.
impl From<FrameError> for MakeError {
    fn from(e: FrameError) -> Self {
        Self::Refused(Refusal::Path(e))
    }
}

/// A profile the planar layer refused is the caller's to change; one it could not decide is
/// a limit of this build.
impl From<PlanarError> for MakeError {
    fn from(e: PlanarError) -> Self {
        match e.kind() {
            ErrorKind::Unsupported => Self::Unsupported(Unsupported::Profile(e)),
            _ => Self::Refused(Refusal::Profile(e)),
        }
    }
}

/// The error of a planar union that a body needs: a stop is the caller's, pieces that do not
/// close are [`Defect::RegionUnion`], and any other cause is held by
/// [`Unsupported::RegionUnion`], a spent budget too.
pub(crate) const fn region_union(e: RegionBooleanError) -> MakeError {
    match e {
        RegionBooleanError::Stopped => MakeError::Stopped(Stopped),
        RegionBooleanError::Defect => MakeError::Defect(Defect::RegionUnion),
        e => MakeError::Unsupported(Unsupported::RegionUnion(e)),
    }
}

/// The error of a Boolean of a sweep's own parts: a stop is the caller's, and any other cause is
/// held by `held`.
pub(crate) fn of_boolean(e: BooleanError, held: fn(BooleanError) -> Unsupported) -> MakeError {
    match e {
        BooleanError::Cancelled => MakeError::Stopped(Stopped),
        e => MakeError::Unsupported(held(e)),
    }
}

/// `value` in mm if it is finite and above `floor`, else [`Refusal::Size`] naming
/// `dimension`. NaN is not above the floor, so it is refused too.
pub(crate) fn size(dimension: Dimension, value: Length, floor: Length) -> Result<f64, MakeError> {
    let mm = value.mm();
    if mm.is_finite() && mm > floor.mm() {
        Ok(mm)
    } else {
        Err(MakeError::Refused(Refusal::Size {
            dimension,
            value: mm,
            floor,
        }))
    }
}

impl scx_brep::Located for Defect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Absent(c0) => c0.loci(),
            Self::Pcurve(c0) => c0.loci(),
            Self::Finish(c0) => c0.loci(),
            Self::Turn(c0) => c0.loci(),
            Self::Curve(..)
            | Self::Interval
            | Self::PlaneFrame
            | Self::Surface(..)
            | Self::NoSolid
            | Self::Station(..)
            | Self::RegionUnion
            | Self::CornerUnrun { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for MakeError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::SplineBody(c0) => c0.loci(),
            Self::Loft(c0) => c0.loci(),
            Self::Refused(Refusal::CircleHull(c0)) => c0.loci(),
            Self::Refused(Refusal::PiecesMeet { at, .. } | Refusal::TurnsBack { at, .. }) => {
                vec![scx_brep::Locus::Point(*at)]
            }
            Self::Refused(..)
            | Self::Full(..)
            | Self::Stopped(..)
            | Self::Sew(..)
            | Self::SewUnsupported(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for Unsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::EndsJoin(c0) | Self::SkinHole(c0) | Self::CornerJoin(c0) => c0.loci(),
            Self::CircleHull(c0) => c0.loci(),
            Self::Profile(..)
            | Self::Segment(..)
            | Self::ObliqueTrim(..)
            | Self::RegionsMeet { .. }
            | Self::RegionsTouch { .. }
            | Self::RegionUnion(..)
            | Self::CrossingWork(..)
            | Self::SideWork(..)
            | Self::NurbsFace
            | Self::FittedSurface
            | Self::NeedsKind { .. }
            | Self::WallsBesideAxis { .. }
            | Self::RailsAtCorner
            | Self::OpenFrameAtCorner
            | Self::JoinedRun { .. }
            | Self::SpindleTorus { .. }
            | Self::EllipseTouch { .. }
            | Self::SplitWall { .. }
            | Self::HelixPiece { .. }
            | Self::CornerOnArc { .. }
            | Self::EndsOverlap(..)
            | Self::EndsWallLost { .. }
            | Self::BendCut(..)
            | Self::CornerWallLost { .. }
            | Self::CornerCurved { .. }
            | Self::CornerSew { .. }
            | Self::CornerSeamOpen { .. }
            | Self::BlendedJoin { .. } => Vec::new(),
        }
    }
}
