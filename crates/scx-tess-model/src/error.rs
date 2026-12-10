// Written for solidcorex. Apache-2.0.
//! [`TessError`]: why a tessellation did not finish, by [`ErrorKind`].
//!
//! No variant carries a string; each names the value or entity it failed at.

use core::fmt;

use crate::index::{EdgeIndex, FaceIndex};
use scx_num::error::ErrorKind;
use scx_surface::{CurveKind, SurfaceKind};

/// Why a tessellation did not finish.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TessError {
    /// The request is not one a tessellation can answer.
    Refused(TessRefusal),
    /// The body is valid and this mesher cannot bound it yet.
    Unsupported(TessUnsupported),
    /// The budget ran out.
    Exhausted {
        /// The budget's limit.
        limit: u64,
    },
    /// The stop flag was set.
    Cancelled,
    /// The mesher failed on a valid body: a bug.
    Defect(TessDefect),
}

/// Why a request was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TessRefusal {
    /// A chord that is not finite or not above the resolution's zone.
    Chord {
        /// The value asked for, in mm.
        value: f64,
    },
    /// A turning bound that is not finite or not above zero.
    Angle {
        /// The value asked for, in radians.
        value: f64,
    },
    /// A smallest angle to shape to outside (0, [`crate::MAX_MESH_MIN_ANGLE`]].
    MinAngle {
        /// The value asked for, in radians.
        value: f64,
    },
    /// An angle floor that is not finite or is negative.
    AngleFloor {
        /// The value asked for, in mm.
        value: f64,
    },
    /// A motion that is not a rotation and a translation.
    Motion,
    /// A mesh charged to a preview with a point that is not finite.
    NotFinite,
    /// A preview that needs more triangles than its budget has left: one per face before
    /// meshing, its triangles after.
    Preview {
        /// The triangles it needs.
        needed: usize,
        /// The triangles left.
        remaining: usize,
    },
    /// A longest segment that is not finite or not above the resolution's zone.
    EdgeLength {
        /// The value asked for, in mm.
        value: f64,
    },
    /// A body of another resolution than the spec was checked against.
    Resolution {
        /// The spec's zone, in mm.
        spec: f64,
        /// The body's zone, in mm.
        body: f64,
    },
    /// An edge would need more segments than a mesh can index.
    TooFine {
        /// The edge.
        edge: EdgeIndex,
        /// The segments it would need.
        needed: f64,
    },
    /// A face would need more points than a mesh can index.
    FaceTooFine {
        /// The face.
        face: FaceIndex,
        /// The points it would need.
        needed: f64,
    },
    /// More isoparm lines in one direction of a face than [`crate::MAX_ISOPARMS`].
    Isoparms {
        /// The lines asked in `u`.
        u: usize,
        /// The lines asked in `v`.
        v: usize,
    },
    /// A face id that is not a live face of the body.
    NoFace {
        /// The id.
        face: FaceIndex,
    },
    /// An edge id that is not a live edge of the body.
    NoEdge {
        /// The id.
        edge: EdgeIndex,
    },
    /// Display guides a guided mesh (scx-tess's `mesh_with_guides`) cannot take as asked.
    Guide {
        /// The guide's place in the list given, none for the request as a whole.
        guide: Option<usize>,
        /// What is wrong with it.
        fault: GuideFault,
    },
}

/// What is wrong with display guides given to scx-tess's `mesh_with_guides`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GuideFault {
    /// More faces, guides, stations or mesh points than a guided mesh takes (the pin's
    /// `MAX_FACES`, `MAX_STATIONS`, `MAX_PLAN_NODES`), or a body with no face.
    TooMany {
        /// How many were asked or made.
        count: usize,
    },
    /// A path of fewer than two stations.
    Short,
    /// A face id that is not a live face of the body.
    NoFace,
    /// An edge station on an edge its face does not use, or at a parameter that is not
    /// finite or not in the edge's interval.
    Edge,
    /// An edge station on an edge its face uses twice: which side it is on is not given.
    Ambiguous,
    /// A surface station not strictly inside its face's chart: one on the boundary is
    /// given by its edge and parameter, so the faces either side share it.
    Boundary,
    /// A spec that shapes the triangles to a smallest angle: shaping cuts the sides that
    /// hold the guides.
    Shaped,
}

/// Why a face is not a chart a guided mesh takes: the pin's full nonperiodic spline
/// rectangle, bounded by four straight pcurves corner to corner.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChartFault {
    /// The surface is not a NURBS surface.
    NotSpline,
    /// The surface's domain is not finite and wide.
    Interval,
    /// Not one loop of four uses.
    Loop,
    /// A use whose pcurve is not a straight segment.
    NotStraight,
    /// A pcurve that does not start or end at a corner of the domain.
    NotCorner,
    /// The pcurves do not run once round the domain's sides.
    NotClosed,
}

/// What this mesher does not bound yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TessUnsupported {
    /// An edge on a curve kind with no sampling rule: none of today's kinds (every one has
    /// a rule), a kind added after this sampler.
    EdgeKind {
        /// The edge.
        edge: EdgeIndex,
        /// Its curve's kind.
        kind: CurveKind,
    },
    /// A face with no curvature bound: a NURBS or procedural face whose net or second
    /// partials give none, or under an angle bound one with a box near a pole whose turn
    /// is not proved or a C0 knot line its boundary crosses between samples.
    FaceKind {
        /// The face.
        face: FaceIndex,
        /// Its surface's kind.
        kind: SurfaceKind,
    },
    /// A NURBS edge whose derivative enclosures bound no count: a speed that may vanish, or
    /// an enclosure that is not finite.
    NoBound {
        /// The edge.
        edge: EdgeIndex,
    },
    /// A face that is not a chart a guided mesh takes.
    GuidedChart {
        /// The face.
        face: FaceIndex,
        /// Why.
        fault: ChartFault,
    },
    /// Display guides on a face that cross where their crossing is not placed exactly: two
    /// pieces too near parallel, a piece of no length, a crossing rounded onto another
    /// point, or more crossings than the pin's bound.
    GuideArrangement {
        /// The face.
        face: FaceIndex,
    },
}

/// The mesher's own failure on a valid body.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TessDefect {
    /// The closed-form count missed the chord in its own check: a rounding the count's
    /// margin did not cover.
    Sagitta {
        /// The edge.
        edge: EdgeIndex,
    },
    /// An edge's end vertex is not among the body's live vertices.
    Unindexed {
        /// The edge.
        edge: EdgeIndex,
    },
    /// Two of a face's boundary segments cross in its `uv`: two edges closer than their
    /// chords, or a face whose loops cross.
    Crossing {
        /// The face.
        face: FaceIndex,
    },
    /// Two of a face's boundary points coincide in its `uv`, or on a planar face three on one
    /// triangle are on a line to rounding: two edges that touch where the body has no vertex
    /// for both.
    Duplicate {
        /// The face.
        face: FaceIndex,
    },
    /// The triangulation lost its own structure, or its constraints bound no region.
    Triangulation {
        /// The face.
        face: FaceIndex,
    },
    /// A curved face still has a triangle past its chord, angle or edge-length bound, or
    /// folded over, after the most rounds of added points.
    Refinement {
        /// The face.
        face: FaceIndex,
    },
    /// An edge's polyline segment is not a triangle side once on each of its two faces, the
    /// two the opposite way round: the faces' triangles do not meet along it (a face
    /// triangulated past its boundary). Checked once every face is meshed.
    Crack {
        /// The edge.
        edge: EdgeIndex,
    },
    /// A chord off every edge is a side of two faces' triangles, four in all, after one of
    /// them was meshed again with a point on it: the mesh would not be a manifold.
    Doubled {
        /// One of the two faces.
        face: FaceIndex,
    },
    /// Two of a face's triangles still fold back on each other after the most rounds of
    /// mending: a strip of the face far thinner than its bend between its points.
    Folded {
        /// The face.
        face: FaceIndex,
    },
    /// A display guide's station or piece is not a node or a run of triangle sides of its
    /// face's mesh.
    GuideLost {
        /// The face.
        face: FaceIndex,
    },
}

impl TessError {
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

    /// Whether it ends a whole run, not one face or edge of it: the budget ran out or the
    /// stop flag was set.
    #[must_use]
    pub const fn ends_run(&self) -> bool {
        matches!(self, Self::Exhausted { .. } | Self::Cancelled)
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(TessRefusal::Chord { .. }) => "chord",
            Self::Refused(TessRefusal::Angle { .. }) => "angle",
            Self::Refused(TessRefusal::EdgeLength { .. }) => "edge_length",
            Self::Refused(TessRefusal::AngleFloor { .. }) => "angle_floor",
            Self::Refused(TessRefusal::MinAngle { .. }) => "min_angle",
            Self::Refused(TessRefusal::Motion) => "motion",
            Self::Refused(TessRefusal::Preview { .. }) => "preview",
            Self::Refused(TessRefusal::Isoparms { .. }) => "isoparms",
            Self::Refused(TessRefusal::NotFinite) => "not_finite",
            Self::Refused(TessRefusal::Resolution { .. }) => "resolution",
            Self::Refused(TessRefusal::TooFine { .. }) => "too_fine",
            Self::Refused(TessRefusal::FaceTooFine { .. }) => "face_too_fine",
            Self::Refused(TessRefusal::NoFace { .. }) => "no_face",
            Self::Refused(TessRefusal::NoEdge { .. }) => "no_edge",
            Self::Refused(TessRefusal::Guide { .. }) => "guide",
            Self::Unsupported(TessUnsupported::EdgeKind { .. }) => "edge_kind",
            Self::Unsupported(TessUnsupported::FaceKind { .. }) => "face_kind",
            Self::Unsupported(TessUnsupported::NoBound { .. }) => "no_bound",
            Self::Unsupported(TessUnsupported::GuidedChart { .. }) => "guided_chart",
            Self::Unsupported(TessUnsupported::GuideArrangement { .. }) => "guide_arrangement",
            Self::Exhausted { .. } => "exhausted",
            Self::Cancelled => "cancelled",
            Self::Defect(TessDefect::Sagitta { .. }) => "sagitta",
            Self::Defect(TessDefect::Unindexed { .. }) => "unindexed",
            Self::Defect(TessDefect::Crossing { .. }) => "crossing",
            Self::Defect(TessDefect::Duplicate { .. }) => "duplicate",
            Self::Defect(TessDefect::Triangulation { .. }) => "triangulation",
            Self::Defect(TessDefect::Refinement { .. }) => "refinement",
            Self::Defect(TessDefect::Crack { .. }) => "crack",
            Self::Defect(TessDefect::Doubled { .. }) => "doubled",
            Self::Defect(TessDefect::Folded { .. }) => "folded",
            Self::Defect(TessDefect::GuideLost { .. }) => "guide_lost",
        }
    }
}

impl fmt::Display for TessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Refused(TessRefusal::Chord { value }) => {
                write!(f, "chord {value} mm is not finite and above the resolution")
            }
            Self::Refused(TessRefusal::Angle { value }) => {
                write!(f, "angle {value} rad is not finite and above zero")
            }
            Self::Refused(TessRefusal::EdgeLength { value }) => {
                write!(
                    f,
                    "edge length {value} mm is not finite and above the resolution"
                )
            }
            Self::Refused(TessRefusal::MinAngle { value }) => {
                write!(
                    f,
                    "smallest angle {value} rad is not above zero and at most {} rad",
                    crate::MAX_MESH_MIN_ANGLE
                )
            }
            Self::Refused(TessRefusal::AngleFloor { value }) => {
                write!(f, "angle floor {value} mm is not finite and at least zero")
            }
            Self::Refused(TessRefusal::Motion) => {
                f.write_str("the motion is not a rotation and a translation")
            }
            Self::Refused(TessRefusal::NotFinite) => f.write_str("a point is not finite"),
            Self::Refused(TessRefusal::Isoparms { u, v }) => {
                write!(
                    f,
                    "{u} by {v} isoparm lines, at most {} a direction",
                    crate::MAX_ISOPARMS
                )
            }
            Self::Refused(TessRefusal::Preview { needed, remaining }) => {
                write!(
                    f,
                    "the preview needs {needed} triangles and {remaining} are left"
                )
            }
            Self::Refused(TessRefusal::Resolution { spec, body }) => {
                write!(
                    f,
                    "the spec is for resolution {spec} mm and the body's is {body} mm"
                )
            }
            Self::Refused(TessRefusal::TooFine { edge, needed }) => {
                write!(
                    f,
                    "e{}: {needed} segments are more than a mesh indexes",
                    edge.raw()
                )
            }
            Self::Refused(TessRefusal::FaceTooFine { face, needed }) => {
                write!(
                    f,
                    "f{}: {needed} points are more than a mesh indexes",
                    face.raw()
                )
            }
            Self::Refused(TessRefusal::NoFace { face }) => {
                write!(f, "f{} is not a live face", face.raw())
            }
            Self::Refused(TessRefusal::NoEdge { edge }) => {
                write!(f, "e{} is not a live edge", edge.raw())
            }
            Self::Refused(TessRefusal::Guide { guide, fault }) => {
                if let Some(g) = guide {
                    write!(f, "display guide {g}: ")?;
                }
                fault.fmt(f)
            }
            Self::Unsupported(TessUnsupported::EdgeKind { edge, kind }) => {
                write!(f, "e{}: no sampling rule for a {kind} edge", edge.raw())
            }
            Self::Unsupported(TessUnsupported::FaceKind { face, kind }) => {
                write!(f, "f{}: no curvature bound for a {kind} face", face.raw())
            }
            Self::Unsupported(TessUnsupported::NoBound { edge }) => {
                write!(
                    f,
                    "e{}: the derivative enclosures bound no count",
                    edge.raw()
                )
            }
            Self::Unsupported(TessUnsupported::GuidedChart { face, fault }) => {
                write!(f, "f{}: not a guided chart: {fault}", face.raw())
            }
            Self::Unsupported(TessUnsupported::GuideArrangement { face }) => {
                write!(
                    f,
                    "f{}: its display guides' crossings are not placed exactly",
                    face.raw()
                )
            }
            Self::Exhausted { limit } => write!(f, "the budget of {limit} ran out"),
            Self::Cancelled => f.write_str("stopped"),
            Self::Defect(TessDefect::Sagitta { edge }) => {
                write!(f, "e{}: the closed-form count missed the chord", edge.raw())
            }
            Self::Defect(TessDefect::Unindexed { edge }) => {
                write!(f, "e{}: an end vertex is not live", edge.raw())
            }
            Self::Defect(TessDefect::Crossing { face }) => {
                write!(f, "f{}: two boundary segments cross in uv", face.raw())
            }
            Self::Defect(TessDefect::Duplicate { face }) => {
                write!(f, "f{}: two boundary points coincide", face.raw())
            }
            Self::Defect(TessDefect::Triangulation { face }) => {
                write!(f, "f{}: the triangulation failed", face.raw())
            }
            Self::Defect(TessDefect::Refinement { face }) => {
                write!(
                    f,
                    "f{}: a triangle still misses its bound after the most rounds",
                    face.raw()
                )
            }
            Self::Defect(TessDefect::Crack { edge }) => {
                write!(
                    f,
                    "e{}: its faces' triangles do not meet along it",
                    edge.raw()
                )
            }
            Self::Defect(TessDefect::Doubled { face }) => {
                write!(
                    f,
                    "f{}: a chord of its triangles is another face's too",
                    face.raw()
                )
            }
            Self::Defect(TessDefect::Folded { face }) => {
                write!(f, "f{}: its triangles fold back on each other", face.raw())
            }
            Self::Defect(TessDefect::GuideLost { face }) => {
                write!(
                    f,
                    "f{}: a display guide is not held by its triangles",
                    face.raw()
                )
            }
        }
    }
}

impl fmt::Display for GuideFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::TooMany { count } => write!(f, "{count} are more than a guided mesh takes"),
            Self::Short => f.write_str("a path of fewer than two stations"),
            Self::NoFace => f.write_str("its face is not a live face"),
            Self::Edge => f.write_str("an edge station off its face's edges or interval"),
            Self::Ambiguous => f.write_str("an edge station on an edge its face uses twice"),
            Self::Boundary => {
                f.write_str("a surface station on the chart's boundary needs its edge")
            }
            Self::Shaped => f.write_str("a shaped spec cuts the guides' sides"),
        }
    }
}

impl fmt::Display for ChartFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotSpline => "the surface is not a spline",
            Self::Interval => "the domain is not finite and wide",
            Self::Loop => "not one loop of four uses",
            Self::NotStraight => "a pcurve is not straight",
            Self::NotCorner => "a pcurve does not end at a corner",
            Self::NotClosed => "the pcurves do not close round the domain once",
        })
    }
}

impl std::error::Error for TessError {}

impl From<scx_num::budget::Exhausted> for TessError {
    fn from(e: scx_num::budget::Exhausted) -> Self {
        Self::Exhausted { limit: e.limit }
    }
}

impl From<scx_num::budget::Stopped> for TessError {
    fn from(_: scx_num::budget::Stopped) -> Self {
        Self::Cancelled
    }
}
