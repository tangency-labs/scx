// Written for solidcorex. Apache-2.0.
//! [`BodyqError`]: why a query did not answer, by [`ErrorKind`].
//!
//! No variant carries a solver status number; each names the entity it failed at.

use core::fmt;

use scx_brep::{EdgeId, Entity, EntityKind, FaceId, ShellId, VertexId};
use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_surface::{CurveKind, SurfaceError, SurfaceKind};

/// Why a query did not answer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyqError {
    /// The request is not one a body can answer.
    Refused(BodyqRefusal),
    /// The body is valid and this method cannot answer for it yet.
    Unsupported(BodyqUnsupported),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The query failed on a valid body: a bug.
    Defect(BodyqDefect),
}

/// Why a request was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyqRefusal {
    /// A point with a coordinate that is not finite.
    NotFinite,
    /// A shell the body does not have.
    NoShell {
        /// The shell asked for.
        shell: ShellId,
    },
    /// An entity the body does not have.
    NoEntity {
        /// The entity asked for.
        entity: Entity,
    },
    /// A body with no face, edge or vertex to box.
    EmptyBody,
    /// A frame so far from the body that its coordinates carry less than the body's
    /// coincidence: the section would be read at a precision it does not have
    /// (`prism_section`).
    FrameTooFar,
    /// A request option that is not a finite length above zero (`hole_stacks`).
    BadOption {
        /// Which option.
        name: &'static str,
    },
    /// A tolerance that is not finite or is negative, or an angle not below pi.
    Tolerance,
    /// An edge with fewer than two faces: nothing to compare across it.
    OneSided {
        /// The edge asked about.
        edge: EdgeId,
    },
    /// A rim edge meets the plane of an outline inside it, and the outline meets the surface
    /// of the face across the edge nowhere within the edge's coincidence
    /// ([`outline_cuts`](crate::outline_cuts)).
    NoCut {
        /// The rim edge.
        edge: EdgeId,
        /// The face across it.
        face: FaceId,
    },
    /// An edge collapsed to a point: there is no curve to run along.
    Collapsed {
        /// The edge asked about.
        edge: EdgeId,
    },
    /// A normal, axis or direction of no length (BW11).
    NoDirection,
    /// A radius, thickness or length that is not above zero (BW11).
    NotPositive,
    /// A distance cap below zero. A cap of zero is valid.
    NegativeCap,
    /// A point on the axis, where no direction leads away from it (BW11).
    OnAxis,
    /// A line that does not lie in the polygon's plane (BW11).
    OffPlane,
    /// A moved corner whose place, as rounded, is off its lines by more than the coincidence: the
    /// coordinates are too large for it.
    Unplaced,
    /// An index past the corners, or a polygon with fewer than three (BW11).
    Corners,
    /// A vertex that is not an end of the edge asked about (BW11).
    NotAnEnd {
        /// The edge.
        edge: EdgeId,
        /// The vertex.
        vertex: VertexId,
    },
    /// A seat whose plane's axes span no plane (BW11).
    Seat,
    /// A face of a surface kind the question does not take (BW11): a plane or a cylinder
    /// was asked for.
    WrongSurface {
        /// The face.
        face: FaceId,
    },
    /// A kind of entity that cannot be picked by position: a region or a shell has no place
    /// of its own (BW8).
    NotPickable {
        /// The kind asked for.
        kind: EntityKind,
    },
    /// A face that does not separate material from air: both its sides are solid, or
    /// neither is, so it has no outward side (BW11).
    NoMaterialSide {
        /// The face.
        face: FaceId,
    },
    /// Fewer than two teeth of a comb or stations of a seam (BW10): the ends are two.
    Count,
    /// A point of a face where its surface has no normal or no second form to read: a
    /// pole, an apex or a collapsed edge of the parametrisation (BW10).
    Singular {
        /// The face.
        face: FaceId,
    },
    /// Fewer than two or more than 64 items to space (#23124).
    Items {
        /// How many were given.
        given: usize,
    },
    /// A coordinate past ±1e9 (#23124).
    OutOfRange,
    /// An item whose axis is not parallel to the first item's (#23124).
    NotParallel {
        /// The item, an index into those given.
        item: usize,
    },
    /// Two items whose centres project to one point across the axis (#23124).
    SharedCentre {
        /// The one given first, an index into those given.
        first: usize,
        /// The other.
        second: usize,
    },
    /// An edge that does not bound the face asked about (PF14).
    NotOnFace {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// A seam of the face: the face lies on both sides of the edge, so no one direction
    /// leads into it (PF14).
    Seam {
        /// The edge.
        edge: EdgeId,
        /// The face.
        face: FaceId,
    },
    /// A pick by points ([`pick_by_points`](crate::pick_by_points)) whose point is farther
    /// than the tolerance from every entity of the kind (the pin's `Miss::None`).
    PickNone {
        /// The kind picked: a face, an edge or a vertex (a corner).
        kind: EntityKind,
        /// The first point that picks none, an index into those given.
        point: usize,
    },
    /// A pick by points whose point is as near two entities of the kind, both within the
    /// tolerance and apart by no more than their coincidence (the pin's `Miss::Ambiguous`).
    PickAmbiguous {
        /// The kind picked: a face, an edge or a vertex (a corner).
        kind: EntityKind,
        /// The first point that is ambiguous, an index into those given.
        point: usize,
    },
    /// A point farther from the face's surface than the iso-curve query takes it on the face
    /// (KC-6, [`iso_through`](crate::iso_through)).
    OffFace {
        /// The face.
        face: FaceId,
    },
    /// An iso line that runs wholly outside the face (KC-6).
    IsoOutside {
        /// The face.
        face: FaceId,
    },
    /// An iso-grid count outside `1..=`[`MAX_ISO_COUNT`](crate::MAX_ISO_COUNT) (KC-6).
    IsoCount {
        /// The count asked for.
        given: usize,
    },
    /// A cylindrical face whose boundary reaches no length along its axis, or cannot be read
    /// along it ([`cylinder_extent`](crate::cylinder_extent), PF4754).
    NoExtent {
        /// The face.
        face: FaceId,
    },
    /// A wall scan's query part outside what the scan takes ([`wall_scan`](crate::wall_scan),
    /// the pin's caps): no faces or more than [`WALL_MAX_FACES`](crate::WALL_MAX_FACES), more
    /// points or lines than its caps, or a reach or front outside `0..=`
    /// [`WALL_MAX_REACH`](crate::WALL_MAX_REACH) (a reach of 0 too).
    WallQuery {
        /// The part of the query: `faces`, `points`, `lines`, `reach` or `front`.
        part: &'static str,
    },
    /// A joint meeting that names a sheet past those given ([`joint_lines`](crate::joint_lines),
    /// #24556).
    NoSheet {
        /// The meeting, an index into those given.
        meeting: usize,
    },
    /// A sheet whose outline crosses a joint line an odd number of times, so no stretch of
    /// the line is read as inside it ([`joint_lines`](crate::joint_lines), #24556).
    OddCrossings {
        /// The sheet, an index into those given.
        sheet: usize,
    },
    /// A direction across a round wall that runs along its axis within coincidence, so no
    /// direction round the axis follows ([`wall_steps`](crate::wall_steps), #21904).
    AlongAxis,
    /// The boundaries of the two bodies cross here by more than coincidence, so their gap is 0 all
    /// along the crossing and there is no nearest place ([`nearest_places`](crate::nearest_places)).
    Crossing {
        /// The face, edge or vertex of the first body.
        a: Entity,
        /// The face, edge or vertex of the second body.
        b: Entity,
    },
    /// The boundaries of the two bodies touch here and have no common normal: on an edge or a vertex
    /// of both, or on faces with no outward side. No rate of the gap follows
    /// ([`NearestPlaces::rate`](crate::NearestPlaces::rate)).
    NoCommonNormal {
        /// The face, edge or vertex of the first body.
        a: Entity,
        /// The face, edge or vertex of the second body.
        b: Entity,
    },
}

/// What this method does not answer yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyqUnsupported {
    /// A face outside the scope of [`trimmed_spline_distance`](crate::trimmed_spline_distance).
    TrimmedSpline {
        /// The face asked about.
        face: FaceId,
        /// The first condition that prevents the search.
        reason: SplineDistanceUnsupported,
    },
    /// A NURBS or procedural face or edge a query came near that it does not read: a
    /// procedural face with no net within the zone, or a free-form face where a query has no
    /// certified form yet (the tangent and G2 fields of
    /// [`tangent_all_along`](crate::tangent_all_along), 88 PT400 open).
    Nurbs {
        /// The face or edge.
        at: Entity,
    },
    /// The nearest point of a parabola's or hyperbola's edge, where the whole curve's is off
    /// the edge, was not found by the point solver
    /// ([`edge_closest_point`](crate::edge_closest_point)).
    EdgeFoot {
        /// The edge.
        at: Entity,
    },
    /// The certified search of a ray against a NURBS or procedural face, or a NURBS edge,
    /// could not prove a box near `at` (a ray through a pole of a degenerate patch, or one
    /// running along a patch's edge within tolerance): no hit is guessed (PT400).
    RayUndecided {
        /// The face or edge.
        at: Entity,
    },
    /// No ray was clean and the nearest boundary point is an edge or vertex where more than
    /// two regions meet, or where one face does not separate the two that do: the normal
    /// cone does not name one region there.
    NonManifold {
        /// The edge or vertex.
        at: Entity,
    },
    /// A probe's answer ([`Met::Unread`](crate::Met::Unread)) could not be read by the caller
    /// that made it (BW11).
    Probe,
    /// A probe curve whose nearest point search fails
    /// ([`curve_contact`](crate::curve_contact)): a NURBS curve with a weight that is not
    /// positive, or a parabola or hyperbola whose kept arc the point solver does not resolve.
    ProbeCurve,
    /// No side of `face` could be read where `other` meets it (BQ2): the crossing is too
    /// shallow at every sample, the surfaces agree to second order across the curve or
    /// round the touch point, or neither has a normal there. The caller falls back to
    /// classifying a point.
    NoClearSide {
        /// The face whose sides were asked for.
        face: FaceId,
        /// The other body's face.
        other: FaceId,
    },
    /// A face whose surface has no closed form for a curve's projection
    /// ([`project_curve_onto_body`](crate::project_curve_onto_body)), and a curve the fitter
    /// does not take: one whose exact NURBS form over the extent is refused (its ends not
    /// finite, or no extent).
    NeedsFitter {
        /// The face.
        face: FaceId,
        /// The curve's kind.
        curve: CurveKind,
        /// The surface's kind.
        surface: SurfaceKind,
    },
    /// The fitter's intersection of the curve's sweep with a face's surface
    /// ([`project_curve_onto_body`](crate::project_curve_onto_body)) did not answer.
    Fitter {
        /// The face.
        face: FaceId,
        /// The intersector's cause, by its stable name.
        cause: &'static str,
    },
    /// A cylindrical face's boundary whose extent along the axis the halving budget left
    /// wider than the tolerance asked ([`cylinder_extent`](crate::cylinder_extent): the pin's
    /// `cylinder_face` answers nothing there either).
    ExtentUndecided {
        /// The face.
        face: FaceId,
    },
    /// Where a parameter line across `face` meets one of its pcurves is not decided
    /// ([`iso_pieces`](crate::iso_pieces), [`TrimmedFace::v_spans`](crate::TrimmedFace::v_spans)):
    /// the curve runs a long way between two neighbouring parameters, or its speed has no bound.
    LineUndecided {
        /// The face.
        face: FaceId,
    },
    /// The pin's local search on `face` did not settle (row PF4587, the wall reading's
    /// [`medial_ball`](crate::medial_ball)): its steps ran out, or it stood where the surface's
    /// metric is singular or its partials are not finite. Local to the point asked: the
    /// reading counts that point as finding no ball and goes on.
    NotSettled {
        /// The face searched.
        face: FaceId,
    },
    /// A region Boolean of circle joint `circle` cannot be decided at the resolution
    /// ([`join_on_circles`](crate::join_on_circles)).
    Joint {
        /// The circle, an index into those given.
        circle: usize,
    },
    /// At circle joint `circle` a sheet touches itself at a point, and no face is made of it
    /// ([`join_on_circles`](crate::join_on_circles)).
    JointPinched {
        /// The circle, an index into those given.
        circle: usize,
    },
}

/// Why a trimmed spline distance search could not start.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SplineDistanceUnsupported {
    /// The surface is not a NURBS net.
    NotSpline,
    /// The face has no trimming edges.
    NoTrim,
    /// No UV box is known to cover the full trim.
    NoCover,
    /// The net evaluates on a different chart's formula.
    CopiedChart,
    /// The trim cover extends beyond the natural knot spans.
    OutsideDomain,
    /// An axis has a period.
    Periodic,
    /// An axis has an unclamped knot vector.
    Unclamped,
    /// A degree exceeds seven.
    Degree,
    /// A knot vector has more than 8192 entries.
    KnotLimit,
    /// The multiplicity of an interior knot exceeds the degree.
    Discontinuous,
    /// The initial grid cannot fit into 8192 cells.
    GridLimit,
}

impl fmt::Display for SplineDistanceUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotSpline => "the surface is not a NURBS net",
            Self::NoTrim => "the face has no trimming edges",
            Self::NoCover => "the full trim has no known UV box",
            Self::CopiedChart => "the net uses another chart's formula",
            Self::OutsideDomain => "the trim cover extends outside the knot domain",
            Self::Periodic => "the net has a periodic axis",
            Self::Unclamped => "a knot vector is unclamped",
            Self::Degree => "a degree exceeds seven",
            Self::KnotLimit => "a knot vector exceeds 8192 entries",
            Self::Discontinuous => "an interior knot has multiplicity above the degree",
            Self::GridLimit => "the initial grid exceeds 8192 cells",
        })
    }
}

/// The query's own failure on a valid body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BodyqDefect {
    /// A capped distance search produced invalid bounds.
    DistanceBracket {
        /// The face searched.
        face: FaceId,
    },
    /// A face of a finished body with no box: it reaches infinity, or cannot be enclosed.
    NoFaceBox {
        /// The face.
        face: FaceId,
    },
    /// A face whose boundary cannot say which side of it a uv lies on (BW8).
    NoUvSide {
        /// The face.
        face: FaceId,
    },
    /// A face whose uv region has no box.
    NoUvBox {
        /// The face.
        face: FaceId,
    },
    /// A surface refused an inversion or an intersection with a ray it should take.
    Surface {
        /// The face.
        face: FaceId,
    },
    /// The nearest boundary point has no normal to read a side from (a face's foot where
    /// its surface has none, or a vertex whose faces' sectors have no area).
    NoNormal {
        /// The face, edge or vertex.
        at: Entity,
    },
    /// The ray or its tube from a finite point was refused by the curve or surface kinds.
    Ray,
    /// No boundary point was found for a point inside the body's box: a body whose faces
    /// do not enclose its box.
    NoBoundary,
    /// The overlay of two faces' regions did not close into loops (`flush_contact`).
    Overlay {
        /// The face of the first body.
        face: FaceId,
    },
    /// An edge whose curve over its interval cannot be enclosed: a value that is not
    /// finite.
    NoEdgeBox {
        /// The edge.
        edge: EdgeId,
    },
    /// The body could not be moved into a seat's frame (BW11): the move is a rigid map, so
    /// this is a bug.
    Moved,
    /// The certified gap between an edge's curve and another's failed inside, or could not
    /// enclose the curve (BW10).
    Gap {
        /// The edge whose curve was measured.
        edge: EdgeId,
    },
    /// A shell whose cells give a negative first Betti number (`betti`).
    Betti {
        /// The shell.
        shell: ShellId,
    },
    /// A coincidence or accuracy that is not a finite length: a body whose recorded
    /// accuracy is not valid.
    Tolerance,
    /// A region Boolean of circle joint `circle` gave pieces that do not close
    /// (`join_on_circles`).
    Joint {
        /// The circle, an index into those given.
        circle: usize,
    },
}

impl BodyqError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Exhausted { .. } => ErrorKind::Exhausted,
            Self::Cancelled => ErrorKind::Cancelled,
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(BodyqRefusal::NotFinite) => "not_finite",
            Self::Refused(BodyqRefusal::NoShell { .. }) => "no_shell",
            Self::Refused(BodyqRefusal::NoEntity { .. }) => "no_entity",
            Self::Refused(BodyqRefusal::EmptyBody) => "empty_body",
            Self::Refused(BodyqRefusal::FrameTooFar) => "frame_too_far",
            Self::Refused(BodyqRefusal::BadOption { .. }) => "bad_option",
            Self::Refused(BodyqRefusal::Tolerance) => "tolerance",
            Self::Refused(BodyqRefusal::OneSided { .. }) => "one_sided",
            Self::Refused(BodyqRefusal::NoCut { .. }) => "no_cut",
            Self::Refused(BodyqRefusal::Collapsed { .. }) => "collapsed",
            Self::Refused(BodyqRefusal::NoDirection) => "no_direction",
            Self::Refused(BodyqRefusal::NotPositive) => "not_positive",
            Self::Refused(BodyqRefusal::NegativeCap) => "negative_cap",
            Self::Refused(BodyqRefusal::OnAxis) => "on_axis",
            Self::Refused(BodyqRefusal::OffPlane) => "off_plane",
            Self::Refused(BodyqRefusal::Unplaced) => "unplaced",
            Self::Refused(BodyqRefusal::Corners) => "corners",
            Self::Refused(BodyqRefusal::NotAnEnd { .. }) => "not_an_end",
            Self::Refused(BodyqRefusal::Seat) => "seat",
            Self::Refused(BodyqRefusal::WrongSurface { .. }) => "wrong_surface",
            Self::Refused(BodyqRefusal::NoMaterialSide { .. }) => "no_material_side",
            Self::Refused(BodyqRefusal::NotPickable { .. }) => "not_pickable",
            Self::Refused(BodyqRefusal::Count) => "count",
            Self::Refused(BodyqRefusal::Singular { .. }) => "singular",
            Self::Refused(BodyqRefusal::Items { .. }) => "items",
            Self::Refused(BodyqRefusal::OutOfRange) => "out_of_range",
            Self::Refused(BodyqRefusal::NotParallel { .. }) => "not_parallel",
            Self::Refused(BodyqRefusal::SharedCentre { .. }) => "shared_centre",
            Self::Refused(BodyqRefusal::PickNone { .. }) => "pick_none",
            Self::Refused(BodyqRefusal::PickAmbiguous { .. }) => "pick_ambiguous",
            Self::Refused(BodyqRefusal::NotOnFace { .. }) => "not_on_face",
            Self::Refused(BodyqRefusal::Seam { .. }) => "seam",
            Self::Refused(BodyqRefusal::OffFace { .. }) => "off_face",
            Self::Refused(BodyqRefusal::IsoOutside { .. }) => "iso_outside",
            Self::Refused(BodyqRefusal::IsoCount { .. }) => "iso_count",
            Self::Refused(BodyqRefusal::NoExtent { .. }) => "no_extent",
            Self::Refused(BodyqRefusal::WallQuery { .. }) => "wall_query",
            Self::Refused(BodyqRefusal::NoSheet { .. }) => "no_sheet",
            Self::Refused(BodyqRefusal::OddCrossings { .. }) => "odd_crossings",
            Self::Refused(BodyqRefusal::AlongAxis) => "along_axis",
            Self::Refused(BodyqRefusal::Crossing { .. }) => "crossing",
            Self::Refused(BodyqRefusal::NoCommonNormal { .. }) => "no_common_normal",
            Self::Unsupported(BodyqUnsupported::ExtentUndecided { .. }) => "extent_undecided",
            Self::Unsupported(BodyqUnsupported::LineUndecided { .. }) => "line_undecided",
            Self::Defect(BodyqDefect::Gap { .. }) => "gap",
            Self::Unsupported(BodyqUnsupported::Nurbs { .. }) => "nurbs",
            Self::Unsupported(BodyqUnsupported::EdgeFoot { .. }) => "edge_foot",
            Self::Unsupported(BodyqUnsupported::TrimmedSpline { .. }) => "trimmed_spline",
            Self::Unsupported(BodyqUnsupported::RayUndecided { .. }) => "ray_undecided",
            Self::Unsupported(BodyqUnsupported::NonManifold { .. }) => "non_manifold",
            Self::Unsupported(BodyqUnsupported::NoClearSide { .. }) => "no_clear_side",
            Self::Unsupported(BodyqUnsupported::Probe) => "probe",
            Self::Unsupported(BodyqUnsupported::ProbeCurve) => "probe_curve",
            Self::Unsupported(BodyqUnsupported::NotSettled { .. }) => "not_settled",
            Self::Unsupported(BodyqUnsupported::NeedsFitter { .. }) => "needs_fitter",
            Self::Unsupported(BodyqUnsupported::Fitter { .. }) => "fitter",
            Self::Unsupported(BodyqUnsupported::Joint { .. }) => "joint_undecided",
            Self::Unsupported(BodyqUnsupported::JointPinched { .. }) => "joint_pinched",
            Self::Defect(BodyqDefect::Moved) => "moved",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(BodyqDefect::NoFaceBox { .. }) => "no_face_box",
            Self::Defect(BodyqDefect::DistanceBracket { .. }) => "distance_bracket",
            Self::Defect(BodyqDefect::NoUvBox { .. }) => "no_uv_box",
            Self::Defect(BodyqDefect::NoUvSide { .. }) => "no_uv_side",
            Self::Defect(BodyqDefect::Surface { .. }) => "surface",
            Self::Defect(BodyqDefect::NoNormal { .. }) => "no_normal",
            Self::Defect(BodyqDefect::Ray) => "ray",
            Self::Defect(BodyqDefect::NoBoundary) => "no_boundary",
            Self::Defect(BodyqDefect::Overlay { .. }) => "overlay",
            Self::Defect(BodyqDefect::NoEdgeBox { .. }) => "no_edge_box",
            Self::Defect(BodyqDefect::Betti { .. }) => "betti",
            Self::Defect(BodyqDefect::Tolerance) => "bad_accuracy",
            Self::Defect(BodyqDefect::Joint { .. }) => "joint_open",
        }
    }

    /// The error a surface's inversion or intersection gave at `face`.
    #[must_use]
    pub const fn of_surface(e: SurfaceError, face: FaceId) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::of_budget(x),
            SurfaceError::Stopped => Self::Cancelled,
            SurfaceError::NurbsIntersection | SurfaceError::Undecided { .. } => {
                Self::Unsupported(BodyqUnsupported::Nurbs {
                    at: Entity::Face(face),
                })
            }
            _ => Self::Defect(BodyqDefect::Surface { face }),
        }
    }

    /// The budget's exhaustion.
    pub(crate) const fn of_budget(e: Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<Exhausted> for BodyqError {
    fn from(e: Exhausted) -> Self {
        Self::of_budget(e)
    }
}

impl From<Stopped> for BodyqError {
    fn from(_: Stopped) -> Self {
        Self::Cancelled
    }
}

impl fmt::Display for BodyqError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Refused(BodyqRefusal::NotFinite) => f.write_str("the point is not finite"),
            Self::Refused(BodyqRefusal::NegativeCap) => f.write_str("the distance cap is negative"),
            Self::Refused(BodyqRefusal::NoShell { shell }) => write!(f, "{shell}: no such shell"),
            Self::Refused(BodyqRefusal::NoEntity { entity }) => {
                write!(f, "{entity}: no such entity")
            }
            Self::Refused(BodyqRefusal::EmptyBody) => f.write_str("the body has nothing to box"),
            Self::Refused(BodyqRefusal::FrameTooFar) => {
                f.write_str("the frame is too far from the body for its coordinates to hold")
            }
            Self::Refused(BodyqRefusal::BadOption { name }) => {
                write!(f, "the option `{name}` is not a finite length above zero")
            }
            Self::Refused(BodyqRefusal::Tolerance) => {
                f.write_str("a tolerance is not finite or negative, or an angle is not below pi")
            }
            Self::Refused(BodyqRefusal::OneSided { edge }) => {
                write!(f, "{edge}: fewer than two faces meet there")
            }
            Self::Refused(BodyqRefusal::NoCut { edge, face }) => {
                write!(f, "{edge}: the outline meets {face} nowhere near it")
            }
            Self::Refused(BodyqRefusal::Collapsed { edge }) => {
                write!(f, "{edge}: collapsed to a point")
            }
            Self::Refused(BodyqRefusal::NoDirection) => {
                f.write_str("a normal, axis or direction has no length")
            }
            Self::Refused(BodyqRefusal::NotPositive) => {
                f.write_str("a radius, thickness or length is not above zero")
            }
            Self::Refused(BodyqRefusal::OnAxis) => f.write_str("the point lies on the axis"),
            Self::Refused(BodyqRefusal::OffPlane) => {
                f.write_str("the line is not in the polygon's plane")
            }
            Self::Refused(BodyqRefusal::Unplaced) => {
                f.write_str("the coordinates are too large to place a corner within coincidence")
            }
            Self::Refused(BodyqRefusal::Corners) => {
                f.write_str("an index past the corners, or fewer than three corners")
            }
            Self::Refused(BodyqRefusal::NotAnEnd { edge, vertex }) => {
                write!(f, "{vertex} is not an end of {edge}")
            }
            Self::Refused(BodyqRefusal::Seat) => f.write_str("the seat's plane axes span no plane"),
            Self::Refused(BodyqRefusal::WrongSurface { face }) => {
                write!(f, "{face}: not a surface of the kind asked for")
            }
            Self::Refused(BodyqRefusal::NoMaterialSide { face }) => {
                write!(
                    f,
                    "{face}: has no outward side, material is on both or neither"
                )
            }
            Self::Refused(BodyqRefusal::Count) => {
                f.write_str("fewer than two teeth or stations: the ends are two")
            }
            Self::Refused(BodyqRefusal::Items { given }) => {
                write!(f, "{given} items: spacing takes 2 to 64")
            }
            Self::Refused(BodyqRefusal::OutOfRange) => {
                f.write_str("a coordinate is past the limit of 1e9")
            }
            Self::Refused(BodyqRefusal::NotParallel { item }) => {
                write!(f, "item {item}: its axis is not parallel to the first")
            }
            Self::Refused(BodyqRefusal::SharedCentre { first, second }) => {
                write!(
                    f,
                    "items {first} and {second} share one centre across the axis"
                )
            }
            Self::Refused(BodyqRefusal::NotOnFace { edge, face }) => {
                write!(f, "{edge} does not bound {face}")
            }
            Self::Refused(BodyqRefusal::Seam { edge, face }) => {
                write!(f, "{edge} is a seam of {face}: the face lies on both sides")
            }
            Self::Refused(BodyqRefusal::OffFace { face }) => {
                write!(f, "the point is not on {face}")
            }
            Self::Refused(BodyqRefusal::IsoOutside { face }) => {
                write!(f, "the iso curve runs outside {face}")
            }
            Self::Refused(BodyqRefusal::IsoCount { given }) => write!(
                f,
                "{given} iso curves: 1 to {} each way",
                crate::MAX_ISO_COUNT
            ),
            Self::Refused(BodyqRefusal::Singular { face }) => {
                write!(
                    f,
                    "{face}: no normal or curvature there (a pole or an apex)"
                )
            }
            Self::Refused(BodyqRefusal::NotPickable { kind }) => {
                write!(f, "a {} has no place to pick by", kind.name())
            }
            Self::Refused(BodyqRefusal::PickNone { kind, point }) => {
                write!(
                    f,
                    "point {point} is near no {} within the tolerance",
                    kind.name()
                )
            }
            Self::Refused(BodyqRefusal::PickAmbiguous { kind, point }) => {
                write!(f, "point {point} is as near two of the {}s", kind.name())
            }
            Self::Unsupported(BodyqUnsupported::Probe) => {
                f.write_str("what a probe met of the body was not read")
            }
            Self::Unsupported(BodyqUnsupported::ProbeCurve) => {
                f.write_str("the probe curve's nearest points are not searched")
            }
            Self::Unsupported(BodyqUnsupported::NotSettled { face }) => {
                write!(f, "{face}: the local search did not settle")
            }
            Self::Defect(BodyqDefect::Moved) => {
                f.write_str("the body could not be moved into the seat's frame")
            }
            Self::Unsupported(BodyqUnsupported::Nurbs { at }) => {
                write!(f, "{at}: NURBS geometry is not queried yet")
            }
            Self::Unsupported(BodyqUnsupported::EdgeFoot { at }) => {
                write!(f, "{at}: the nearest point of its kept arc was not found")
            }
            Self::Unsupported(BodyqUnsupported::TrimmedSpline { face, reason }) => {
                write!(
                    f,
                    "{face}: cannot bracket the trimmed spline distance ({reason})"
                )
            }
            Self::Unsupported(BodyqUnsupported::RayUndecided { at }) => {
                write!(f, "{at}: the ray's meeting with it could not be proved")
            }
            Self::Unsupported(BodyqUnsupported::NonManifold { at }) => {
                write!(f, "{at}: the normal cone names no one region")
            }
            Self::Unsupported(BodyqUnsupported::NoClearSide { face, other }) => {
                write!(f, "{face}: no clear side where {other} meets it")
            }
            Self::Unsupported(BodyqUnsupported::NeedsFitter {
                face,
                curve,
                surface,
            }) => write!(
                f,
                "{face}: projecting a {curve} onto its {surface} needs the fitter"
            ),
            Self::Refused(BodyqRefusal::NoExtent { face }) => {
                write!(f, "{face}: its boundary reaches no length along its axis")
            }
            Self::Refused(BodyqRefusal::WallQuery { part }) => {
                write!(f, "the wall scan's `{part}` is outside what the scan takes")
            }
            Self::Refused(BodyqRefusal::NoSheet { meeting }) => {
                write!(f, "joint meeting {meeting} names a sheet past those given")
            }
            Self::Refused(BodyqRefusal::OddCrossings { sheet }) => write!(
                f,
                "sheet {sheet}'s outline crosses the joint line an odd number of times"
            ),
            Self::Refused(BodyqRefusal::AlongAxis) => {
                f.write_str("the direction across the wall runs along its axis")
            }
            Self::Refused(BodyqRefusal::Crossing { a, b }) => write!(
                f,
                "the boundaries cross at {a} of the first body and {b} of the second"
            ),
            Self::Refused(BodyqRefusal::NoCommonNormal { a, b }) => write!(
                f,
                "{a} of the first body and {b} of the second touch with no common normal"
            ),
            Self::Unsupported(BodyqUnsupported::ExtentUndecided { face }) => {
                write!(
                    f,
                    "{face}: its extent along its axis was not read to the tolerance"
                )
            }
            Self::Unsupported(BodyqUnsupported::LineUndecided { face }) => {
                write!(
                    f,
                    "{face}: where a parameter line meets its boundary is not decided"
                )
            }
            Self::Unsupported(BodyqUnsupported::Fitter { face, cause }) => {
                write!(
                    f,
                    "{face}: the projection's fitter did not answer ({cause})"
                )
            }
            Self::Unsupported(BodyqUnsupported::Joint { circle }) => write!(
                f,
                "circle joint {circle}: where the sheet meets it cannot be decided at the resolution"
            ),
            Self::Unsupported(BodyqUnsupported::JointPinched { circle }) => write!(
                f,
                "circle joint {circle}: a sheet that touches itself at a point there is not joined"
            ),
            Self::Exhausted { limit } => write!(f, "the budget of {limit} ran out"),
            Self::Cancelled => f.write_str("stopped"),
            Self::Defect(BodyqDefect::NoFaceBox { face }) => write!(f, "{face}: no box"),
            Self::Defect(BodyqDefect::DistanceBracket { face }) => {
                write!(f, "{face}: invalid distance bounds")
            }
            Self::Defect(BodyqDefect::NoUvBox { face }) => write!(f, "{face}: no uv box"),
            Self::Defect(BodyqDefect::NoUvSide { face }) => {
                write!(f, "{face}: the boundary cannot say which side a uv is on")
            }
            Self::Defect(BodyqDefect::Surface { face }) => {
                write!(f, "{face}: the surface refused a query")
            }
            Self::Defect(BodyqDefect::Gap { edge }) => {
                write!(
                    f,
                    "{edge}: the gap to the other curve could not be bracketed"
                )
            }
            Self::Defect(BodyqDefect::NoNormal { at }) => {
                write!(f, "{at}: no normal at the nearest point")
            }
            Self::Defect(BodyqDefect::Ray) => f.write_str("a ray from the point was refused"),
            Self::Defect(BodyqDefect::NoEdgeBox { edge }) => {
                write!(f, "{edge}: the curve cannot be enclosed")
            }
            Self::Defect(BodyqDefect::Tolerance) => {
                f.write_str("a coincidence or accuracy is not a finite length")
            }
            Self::Defect(BodyqDefect::Joint { circle }) => write!(
                f,
                "circle joint {circle}: a region Boolean's pieces did not close"
            ),
            Self::Defect(BodyqDefect::Betti { shell }) => {
                write!(f, "{shell}: the cells give a negative first Betti number")
            }
            Self::Defect(BodyqDefect::Overlay { face }) => {
                write!(f, "{face}: the overlay of two faces' regions did not close")
            }
            Self::Defect(BodyqDefect::NoBoundary) => {
                f.write_str("no boundary point inside the body's box")
            }
        }
    }
}

impl core::error::Error for BodyqError {}

impl scx_brep::Located for BodyqDefect {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoFaceBox { face }
            | Self::DistanceBracket { face }
            | Self::NoUvSide { face }
            | Self::NoUvBox { face }
            | Self::Surface { face }
            | Self::Overlay { face } => face.loci(),
            Self::NoNormal { at } => at.loci(),
            Self::NoEdgeBox { edge } | Self::Gap { edge } => edge.loci(),
            Self::Ray
            | Self::NoBoundary
            | Self::Moved
            | Self::Betti { .. }
            | Self::Tolerance
            | Self::Joint { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for BodyqError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::Exhausted { .. } | Self::Cancelled => Vec::new(),
        }
    }
}

impl scx_brep::Located for BodyqRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoEntity { entity } => entity.loci(),
            Self::OneSided { edge } | Self::Collapsed { edge } => edge.loci(),
            Self::NoCut { edge, face }
            | Self::NotOnFace { edge, face }
            | Self::Seam { edge, face } => [edge.loci(), face.loci()].concat(),
            Self::NotAnEnd { edge, vertex } => [edge.loci(), vertex.loci()].concat(),
            Self::Crossing { a, b } | Self::NoCommonNormal { a, b } => {
                [a.loci(), b.loci()].concat()
            }
            Self::WrongSurface { face }
            | Self::NoMaterialSide { face }
            | Self::Singular { face }
            | Self::OffFace { face }
            | Self::IsoOutside { face }
            | Self::NoExtent { face } => face.loci(),
            Self::NotFinite
            | Self::NoShell { .. }
            | Self::EmptyBody
            | Self::FrameTooFar
            | Self::BadOption { .. }
            | Self::Tolerance
            | Self::NoDirection
            | Self::NotPositive
            | Self::NegativeCap
            | Self::OnAxis
            | Self::OffPlane
            | Self::Unplaced
            | Self::Corners
            | Self::Seat
            | Self::NotPickable { .. }
            | Self::Count
            | Self::Items { .. }
            | Self::OutOfRange
            | Self::NotParallel { .. }
            | Self::SharedCentre { .. }
            | Self::PickNone { .. }
            | Self::PickAmbiguous { .. }
            | Self::IsoCount { .. }
            | Self::WallQuery { .. }
            | Self::NoSheet { .. }
            | Self::OddCrossings { .. }
            | Self::AlongAxis => Vec::new(),
        }
    }
}

impl scx_brep::Located for BodyqUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Nurbs { at }
            | Self::EdgeFoot { at }
            | Self::RayUndecided { at }
            | Self::NonManifold { at } => at.loci(),
            Self::NoClearSide { face, other } => [face.loci(), other.loci()].concat(),
            Self::NeedsFitter { face, .. }
            | Self::TrimmedSpline { face, .. }
            | Self::Fitter { face, .. }
            | Self::ExtentUndecided { face }
            | Self::LineUndecided { face }
            | Self::NotSettled { face } => face.loci(),
            Self::Probe | Self::ProbeCurve | Self::Joint { .. } | Self::JointPinched { .. } => {
                Vec::new()
            }
        }
    }
}
