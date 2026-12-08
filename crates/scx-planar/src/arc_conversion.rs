// Written for solidcorex. Apache-2.0.
//! Arc conversion and the scalar-encoding certificate (research 79 DX3): a planar path of
//! lines, arcs, conics and Béziers as the shapes a writer can state (lines, circles, arcs in
//! degrees, ellipses, splines, polylines with bulges), each certified against the caller's
//! scalar encoding; the checks that a degree-valued arc and a centre/major/ratio ellipse are
//! representable; and the writer-side [`bulge_arc`].
//!
//! Ported from the pin's `prism/arc_conversion.rs`. Admission precedes recognition and
//! conversion. A failed conversion returns no partial path, and a refusal names the original
//! piece, also after a split. Arc degree conversion is bounded by one canonical turn of
//! arithmetic roundoff before the caller's encoding; an unreduced phase cannot enlarge it.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `PathRefusal { piece, reason: String }` | [`PathRefusal`] `{ piece: Option<PieceRef>, cause: PathCause }`, kind `Refused` or `Exhausted` |
//! | `PathStyle::Arcs { tolerance_mm }` refused below a fixed `1e-9` mm | `PathStyle::Arcs { tolerance: Resolution }`: finite and positive by construction, no floor |
//! | `bulge_arc(..) -> Option<Seg2>` | [`bulge_arc`] `-> Result<Seg2, BulgeError>`, refusing `|b| > 1` (a DXF reader's any-bulge reading is DX2's, not this) |
//! | `PathShape<P>` generic over the vector type | [`PathShape`] over [`Point2`] and [`Vec2`] |
//! | libm `tan`, `atan`, `cos`, `sin`, `atan2`, `hypot` and `mul_add` | `scx_num::fmath` and `eft::fma` |
//! | `ellipse_support`, `arc_fields_finite`, `axis_nonzero`, `finite_span`, `finite_degrees`, `distinct_degrees` | the same functions (the writer's field checks) |

use core::fmt;
use std::f64::consts::{PI, TAU};

use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::{eft, fmath};

use crate::fit::{FitError, FitOptions, fit_path};
use crate::recognition::{EllipseScalar, conic_ellipse, loop_circle, loop_ellipse};
use scx_profile::{Loop2, MAX_BEZIER_DEGREE, Seg2};

fn next_up(x: f64) -> f64 {
    x.next_up()
}

fn next_down(x: f64) -> f64 {
    x.next_down()
}

/// Which source piece a refusal is about: its index in the path as given, and the path's
/// piece count.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PieceRef {
    /// Zero-based index of the original piece.
    pub index: usize,
    /// The number of pieces in the original path.
    pub total: usize,
}

/// A quantity that must be positive at the writer's precision.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Quantity {
    /// An arc's radius.
    ArcRadius,
    /// A whole circle's radius.
    CircleRadius,
    /// A conic's weight.
    ConicWeight,
}

/// Why a path cannot be converted.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PathCause {
    /// The path has more than [`MAX_PATH_ITEMS`] pieces.
    InputBudget,
    /// A circular arc has a non-finite centre, radius or angle.
    NonFiniteArc,
    /// An arc's radius is not above zero.
    ArcRadius,
    /// An arc's sweep is zero.
    ArcSweepZero,
    /// An arc's sweep is past one turn.
    ArcSweepTurn,
    /// An arc's end angle is non-finite or equal to its start at its precision.
    ArcEndUnresolved,
    /// An arc's angles have no finite value in degrees.
    ArcDegreesNotFinite,
    /// A circular support's box (centre plus or minus the radius) is not finite.
    ArcSupportBounds,
    /// A coordinate of a piece is not finite.
    NonFiniteCoordinate,
    /// A conic's weight is not finite and above zero.
    ConicWeight,
    /// A Bézier's degree is outside 4 to [`MAX_BEZIER_DEGREE`] (a cubic is its own piece).
    BezierDegree {
        /// The degree.
        degree: usize,
    },
    /// A free-form piece was given with the arc style and no fit was made (kept for callers
    /// that convert already-fitted pieces; [`path_shapes`] fits with [`fit_piece`] itself).
    FreeFormNotFitted,
    /// The arc style's fit of a free-form piece failed: its cause.
    Fit(FitError),
    /// A line end cannot be encoded.
    LineEndpointEncoding,
    /// A line's ends are one point at the writer's precision.
    LineCollapse,
    /// An arc's centre cannot be encoded.
    ArcCentreEncoding,
    /// A circle's centre cannot be encoded.
    CircleCentreEncoding,
    /// A quantity is not above zero as the writer states it.
    NotPositiveAtPrecision {
        /// Which.
        what: Quantity,
    },
    /// An arc's end angles in degrees are further from the source than the rounding budget.
    ArcDegreeBudget,
    /// An arc's angle cannot be encoded.
    ArcAngleEncoding,
    /// An arc's ends are one angle as the writer states it.
    ArcAnglesCollapse,
    /// A spline control cannot be encoded.
    SplineControlEncoding,
    /// A spline's controls are one point at the writer's precision.
    SplineCollapse,
    /// More output entities than [`MAX_PATH_ITEMS`].
    OutputBudget,
    /// An output entity could not be allocated.
    OutputAlloc,
    /// More polyline vertices than [`MAX_PATH_ITEMS`].
    PolylineVertexBudget,
    /// A polyline vertex could not be allocated.
    PolylineAlloc,
    /// A polyline vertex or bulge is not finite.
    PolylineNonFinite,
    /// A bulged edge is not an arc, or its geometry is not finite.
    BulgeArc(BulgeError),
    /// A bulged edge's bounds are not finite.
    BulgeBoundsNotFinite,
}

impl PathCause {
    /// What the caller does next: the budgets are `Exhausted`, the rest `Refused` (the path
    /// or its encoding is the caller's).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Fit(e) => e.kind(),
            Self::InputBudget
            | Self::OutputBudget
            | Self::OutputAlloc
            | Self::PolylineVertexBudget
            | Self::PolylineAlloc => ErrorKind::Exhausted,
            _ => ErrorKind::Refused,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::InputBudget => "path_input_budget",
            Self::NonFiniteArc => "path_non_finite_arc",
            Self::ArcRadius => "path_arc_radius",
            Self::ArcSweepZero => "path_arc_sweep_zero",
            Self::ArcSweepTurn => "path_arc_sweep_turn",
            Self::ArcEndUnresolved => "path_arc_end_unresolved",
            Self::ArcDegreesNotFinite => "path_arc_degrees_not_finite",
            Self::ArcSupportBounds => "path_arc_support_bounds",
            Self::NonFiniteCoordinate => "path_non_finite_coordinate",
            Self::ConicWeight => "path_conic_weight",
            Self::BezierDegree { .. } => "path_bezier_degree",
            Self::FreeFormNotFitted => "path_free_form_not_fitted",
            Self::Fit(_) => "path_fit",
            Self::LineEndpointEncoding => "path_line_endpoint_encoding",
            Self::LineCollapse => "path_line_collapse",
            Self::ArcCentreEncoding => "path_arc_centre_encoding",
            Self::CircleCentreEncoding => "path_circle_centre_encoding",
            Self::NotPositiveAtPrecision { .. } => "path_not_positive_at_precision",
            Self::ArcDegreeBudget => "path_arc_degree_budget",
            Self::ArcAngleEncoding => "path_arc_angle_encoding",
            Self::ArcAnglesCollapse => "path_arc_angles_collapse",
            Self::SplineControlEncoding => "path_spline_control_encoding",
            Self::SplineCollapse => "path_spline_collapse",
            Self::OutputBudget => "path_output_budget",
            Self::OutputAlloc => "path_output_alloc",
            Self::PolylineVertexBudget => "path_polyline_vertex_budget",
            Self::PolylineAlloc => "path_polyline_alloc",
            Self::PolylineNonFinite => "path_polyline_non_finite",
            Self::BulgeArc(_) => "path_bulge_arc",
            Self::BulgeBoundsNotFinite => "path_bulge_bounds_not_finite",
        }
    }
}

impl fmt::Display for PathCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InputBudget => f.write_str("input piece budget exceeded"),
            Self::NonFiniteArc => f.write_str("non-finite circular arc"),
            Self::ArcRadius => f.write_str("arc radius must be positive"),
            Self::ArcSweepZero => f.write_str("arc sweep must be nonzero"),
            Self::ArcSweepTurn => f.write_str("arc sweep exceeds one turn"),
            Self::ArcEndUnresolved => f.write_str("arc end angle is non-finite or unresolved"),
            Self::ArcDegreesNotFinite => f.write_str("arc angles cannot be represented in degrees"),
            Self::ArcSupportBounds => f.write_str("circular support bounds are not finite"),
            Self::NonFiniteCoordinate => f.write_str("non-finite coordinate"),
            Self::ConicWeight => f.write_str("conic weight must be finite and positive"),
            Self::BezierDegree { degree } => write!(f, "unsupported Bezier degree {degree}"),
            Self::FreeFormNotFitted => {
                f.write_str("free-form arc fitting must precede exact conversion")
            }
            Self::Fit(e) => write!(f, "arc fitting failed: {e}"),
            Self::LineEndpointEncoding => f.write_str("line endpoint cannot be encoded"),
            Self::LineCollapse => f.write_str("line endpoints collapse at writer precision"),
            Self::ArcCentreEncoding => f.write_str("arc centre cannot be encoded"),
            Self::CircleCentreEncoding => f.write_str("circle centre cannot be encoded"),
            Self::NotPositiveAtPrecision { what } => {
                let name = match what {
                    Quantity::ArcRadius => "arc radius",
                    Quantity::CircleRadius => "circle radius",
                    Quantity::ConicWeight => "conic weight",
                };
                write!(f, "{name} is not positive at writer precision")
            }
            Self::ArcDegreeBudget => {
                f.write_str("arc degree endpoints exceed the angular rounding budget")
            }
            Self::ArcAngleEncoding => f.write_str("arc angle cannot be encoded"),
            Self::ArcAnglesCollapse => {
                f.write_str("arc endpoints collapse in the angular representation")
            }
            Self::SplineControlEncoding => f.write_str("spline control cannot be encoded"),
            Self::SplineCollapse => f.write_str("spline controls collapse at writer precision"),
            Self::OutputBudget => f.write_str("output entity budget exceeded"),
            Self::OutputAlloc => f.write_str("cannot allocate output entities"),
            Self::PolylineVertexBudget => f.write_str("polyline vertex budget exceeded"),
            Self::PolylineAlloc => f.write_str("cannot allocate polyline vertices"),
            Self::PolylineNonFinite => f.write_str("non-finite polyline vertex or bulge"),
            Self::BulgeArc(_) => {
                f.write_str("bulged polyline arc has collapsed or non-finite geometry")
            }
            Self::BulgeBoundsNotFinite => f.write_str("bulged polyline arc bounds are not finite"),
        }
    }
}

/// A refused path conversion: why, and which original piece when it is about one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PathRefusal {
    /// The source piece, when the cause is about one.
    pub piece: Option<PieceRef>,
    /// Why.
    pub cause: PathCause,
}

impl PathRefusal {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        self.cause.kind()
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        self.cause.name()
    }
}

impl fmt::Display for PathRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.piece {
            Some(p) => write!(f, "piece {} of {}: {}", p.index, p.total, self.cause),
            None => self.cause.fmt(f),
        }
    }
}

impl core::error::Error for PathRefusal {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match &self.cause {
            PathCause::BulgeArc(e) => Some(e),
            PathCause::Fit(e) => Some(e),
            _ => None,
        }
    }
}

/// Why a polyline edge with a bulge is not an arc (the writer's reading: a half turn at
/// most, as a DXF polyline vertex writes it).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BulgeError {
    /// A coordinate or the bulge is not finite.
    NotFinite,
    /// The bulge is zero: the edge is a line.
    Straight,
    /// The bulge is past one in size: more than a half turn, which this writer does not
    /// state as a bulge.
    PastHalfTurn,
    /// The chord has no length, or its length overflows.
    ZeroChord,
    /// The arc's centre, radius or start is not finite, or its support box overflows.
    Geometry,
}

impl BulgeError {
    /// Always [`ErrorKind::Refused`]: the edge is the caller's.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite => "bulge_not_finite",
            Self::Straight => "bulge_straight",
            Self::PastHalfTurn => "bulge_past_half_turn",
            Self::ZeroChord => "bulge_zero_chord",
            Self::Geometry => "bulge_geometry",
        }
    }
}

impl fmt::Display for BulgeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::NotFinite => "a coordinate or the bulge is not finite",
            Self::Straight => "a zero bulge is a line",
            Self::PastHalfTurn => "a bulge past 1 is more than a half turn",
            Self::ZeroChord => "the chord has no length",
            Self::Geometry => "the arc's centre, radius or start is not finite",
        })
    }
}

impl core::error::Error for BulgeError {}

type Result<T> = core::result::Result<T, PathRefusal>;

/// Caller-supplied scalar encoding used only to certify representability. Results keep their
/// original coordinates and controls. Each callback must be deterministic and return the
/// decoded scalar actually written by the caller.
#[derive(Clone, Copy, Debug)]
pub struct ScalarEncoding {
    /// Encode and decode one length (a coordinate, axis or radius), or refuse it.
    pub length: fn(f64) -> Option<f64>,
    /// Encode and decode one dimensionless scalar (an angle, parameter or weight), or
    /// refuse it.
    pub dimensionless: fn(f64) -> Option<f64>,
    /// Smallest minor-to-major ratio the caller's representation supports.
    pub min_ellipse_ratio: f64,
    /// Parameters this close to a full turn are written as zero by the caller.
    pub turn_snap_radians: f64,
}

/// Exact export geometry.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum PathShape {
    /// A line with its stored ends.
    Line(Point2, Point2),
    /// A circle with a centre and positive radius.
    Circle {
        /// Centre.
        c: Point2,
        /// Radius.
        r: f64,
    },
    /// A counter-clockwise arc in degrees.
    Arc {
        /// Centre.
        c: Point2,
        /// Radius.
        r: f64,
        /// Start angle.
        a0: f64,
        /// End angle.
        a1: f64,
    },
    /// An ellipse in its axis frame.
    Ellipse {
        /// Centre.
        c: Point2,
        /// Major semi-axis, from the centre.
        major: Vec2,
        /// Minor-to-major ratio.
        ratio: f64,
        /// Start parameter.
        t0: f64,
        /// End parameter.
        t1: f64,
    },
    /// A spline keeping its original control values.
    Spline {
        /// Polynomial degree.
        degree: u8,
        /// Clamped knots.
        knots: Vec<f64>,
        /// Control points.
        ctrl: Vec<Point2>,
        /// Rational weights when present.
        weights: Option<Vec<f64>>,
    },
    /// A run of circular arcs and lines.
    BulgedPolyline {
        /// Vertices in input order.
        vertices: Vec<Vertex>,
        /// Whether the last edge ends at the first vertex.
        closed: bool,
    },
}

/// A borrowed sequence of planar pieces, with the caller's closed-loop intent. This is not a
/// certificate of continuity or topology. Whole-circle recognition uses the stored angles'
/// rounding cells, not bitwise end identity. Polyline joins need equal stored ends and
/// otherwise emit separate open runs without filling or snapping.
#[derive(Clone, Copy, Debug)]
pub enum PlanarPath<'a> {
    /// A path with no whole-loop recognition intent.
    Open(&'a [Seg2]),
    /// Permit whole-loop recognition and a closing flag when demonstrated. This does not
    /// certify or repair the input topology.
    Closed(&'a Loop2),
}

/// How a path's curves are represented. Coordinates and tolerances are in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum PathStyle {
    /// Keep analytic curves and the original polynomial or rational spline controls.
    Exact,
    /// Collect consecutive lines and circular arcs into polylines with signed bulges. Other
    /// curves keep their exact form and end the run. An arc that cannot keep its support as
    /// a bulge keeps its ARC entity.
    Polyline,
    /// Free-form pieces were fitted with line and arc pieces first (the fitter's sampling is
    /// not a uniform error certificate); only lines and arcs convert.
    Arcs {
        /// The distance the fit was asked for.
        tolerance: Resolution,
    },
}

/// A polyline vertex. `bulge` describes the edge leaving `at`: `tan(sweep / 4)`. The last
/// vertex of an open polyline has zero bulge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vertex {
    /// Stored vertex.
    pub at: Point2,
    /// Signed bulge of the departing edge.
    pub bulge: f64,
}

/// Maximum source pieces, result entities, or accumulated polyline vertices, each its own
/// budget per path. They do not bound a drawing made of many calls.
pub const MAX_PATH_ITEMS: usize = 200_000;

#[derive(Clone, Copy)]
struct Piece {
    index: usize,
    total: usize,
}

impl Piece {
    const fn refuse(self, cause: PathCause) -> PathRefusal {
        PathRefusal {
            piece: Some(PieceRef {
                index: self.index,
                total: self.total,
            }),
            cause,
        }
    }
}

const fn refuse(cause: PathCause) -> PathRefusal {
    PathRefusal { piece: None, cause }
}

/// Check only the original path's input budget and supported source geometry.
///
/// The style is not an input: the pin's only style check refused an arc tolerance below a fixed
/// `1e-9` mm or not finite, and [`PathStyle::Arcs`] carries a [`Resolution`], finite and positive
/// by construction. On success every source piece was checked; errors keep the original input index. No
/// recognition, fitting, output allocation or wire rounding happens. Success does not certify
/// a final representation: callers still pass their selected result through [`path_shapes`].
///
/// # Errors
///
/// [`PathRefusal`]: the budget, or the first piece that is not admitted.
pub fn admit_path(path: PlanarPath<'_>) -> Result<()> {
    let segs = match path {
        PlanarPath::Open(segs) => segs,
        PlanarPath::Closed(lp) => lp.segs.as_slice(),
    };
    if segs.len() > MAX_PATH_ITEMS {
        return Err(refuse(PathCause::InputBudget));
    }
    for (index, seg) in segs.iter().enumerate() {
        admit(
            seg,
            Piece {
                index,
                total: segs.len(),
            },
        )?;
    }
    Ok(())
}

/// Convert a path without changing it, dropping pieces or reordering them.
///
/// Input pieces, output entities and accumulated polyline vertices each have their own limit
/// of [`MAX_PATH_ITEMS`]. The caller fits free-form pieces first when it asks for line and arc
/// output. Positive finite conic weights are supported. `Closed` permits recognition, not an
/// invented closing edge: only equal stored ends share a polyline vertex, and a mixed or
/// fragmented run stays open, in original piece order.
///
/// # Errors
///
/// [`PathRefusal`], with the original piece index where it is about one. No partial path is
/// returned.
pub fn path_shapes(
    path: PlanarPath<'_>,
    style: PathStyle,
    encoding: ScalarEncoding,
) -> Result<Vec<PathShape>> {
    admit_path(path)?;
    let (segs, closed) = match path {
        PlanarPath::Open(segs) => (segs, None),
        PlanarPath::Closed(lp) => (lp.segs.as_slice(), Some(lp)),
    };
    if let Some(shape) = recognized_path(path, style, encoding)? {
        return Ok(vec![shape]);
    }
    match style {
        PathStyle::Polyline => polylines(segs, closed.is_some(), encoding),
        PathStyle::Arcs { tolerance } => {
            // Free-form pieces become lines and arcs within the tolerance (two-sided, proved);
            // a refusal names the original piece.
            let total = segs.len();
            let fitted = fit_path(segs, &FitOptions::new(tolerance))
                .map_err(|(index, e)| Piece { index, total }.refuse(PathCause::Fit(e)))?;
            let mut shapes = Vec::new();
            for (index, seg) in &fitted.pieces {
                push_shape(
                    &mut shapes,
                    exact(
                        seg,
                        Piece {
                            index: *index,
                            total,
                        },
                        encoding,
                    )?,
                )?;
            }
            Ok(shapes)
        }
        PathStyle::Exact => {
            let mut shapes = Vec::new();
            for (index, seg) in segs.iter().enumerate() {
                push_shape(
                    &mut shapes,
                    exact(
                        seg,
                        Piece {
                            index,
                            total: segs.len(),
                        },
                        encoding,
                    )?,
                )?;
            }
            Ok(shapes)
        }
    }
}

/// A complete recognised analytic loop, without fitting or converting individual pieces. The
/// caller admits every source piece first.
///
/// # Errors
///
/// [`PathRefusal`] when the recognised circle's centre or radius cannot be encoded.
pub fn recognized_path(
    path: PlanarPath<'_>,
    style: PathStyle,
    encoding: ScalarEncoding,
) -> Result<Option<PathShape>> {
    let (segs, closed) = match path {
        PlanarPath::Open(segs) => (segs, None),
        PlanarPath::Closed(lp) => (lp.segs.as_slice(), Some(lp)),
    };
    let first_piece = Piece {
        index: 0,
        total: segs.len(),
    };
    if let Some(lp) = closed {
        if let Some(found) = loop_circle(lp) {
            if encoded_point(found.centre.to_vec(), encoding).is_none() {
                return Err(first_piece.refuse(PathCause::CircleCentreEncoding));
            }
            encoded_positive(
                found.radius,
                first_piece,
                Quantity::CircleRadius,
                encoding.length,
            )?;
            return Ok(Some(PathShape::Circle {
                c: found.centre,
                r: found.radius,
            }));
        }
        if !matches!(style, PathStyle::Arcs { .. })
            && let Some(found) = loop_ellipse(lp)
        {
            let (c, mut major, ratio) = (found.centre.to_vec(), found.major, found.ratio);
            // Keep the recogniser's validated support. Only the axis sign may follow the
            // first conic's frame: negating the axis keeps a full ellipse, where another
            // extraction's centre or ratio need not.
            let first = lp.segs.first().and_then(|seg| match *seg {
                Seg2::Conic { a, apex, b, w } => conic_ellipse(a, apex, b, w),
                _ => None,
            });
            if let Some(first) = first {
                let scale = major.x.abs().max(major.y.abs());
                let first_scale = first.major.x.abs().max(first.major.y.abs());
                if scale > 0.0
                    && first_scale > 0.0
                    && divide(major, scale).dot(divide(first.major, first_scale)) < 0.0
                {
                    major = -major;
                }
            }
            if ellipse_representable(c, major, ratio, 0.0, TAU, encoding) {
                return Ok(Some(PathShape::Ellipse {
                    c: c.to_point(),
                    major,
                    ratio,
                    t0: 0.0,
                    t1: TAU,
                }));
            }
        }
    }
    Ok(None)
}

/// Admit one original source piece with its source index.
///
/// # Errors
///
/// [`PathRefusal`] naming the piece.
pub fn admit_piece(seg: &Seg2, index: usize, total: usize) -> Result<()> {
    admit(seg, Piece { index, total })
}

/// Convert one admitted piece, keeping its original source index in refusals.
///
/// # Errors
///
/// [`PathRefusal`] naming the piece.
pub fn exact_piece(
    seg: &Seg2,
    index: usize,
    total: usize,
    encoding: ScalarEncoding,
) -> Result<PathShape> {
    exact(seg, Piece { index, total }, encoding)
}

fn finite(p: Point2) -> bool {
    p.to_vec().is_finite()
}

fn admit(seg: &Seg2, piece: Piece) -> Result<()> {
    let all_finite = match *seg {
        Seg2::Line { a, b } => finite(a) && finite(b),
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => {
            if !(finite(centre) && radius.is_finite() && start.is_finite() && sweep.is_finite()) {
                return Err(piece.refuse(PathCause::NonFiniteArc));
            }
            if radius <= 0.0 {
                return Err(piece.refuse(PathCause::ArcRadius));
            }
            if sweep == 0.0 {
                return Err(piece.refuse(PathCause::ArcSweepZero));
            }
            if sweep.abs() > TAU {
                return Err(piece.refuse(PathCause::ArcSweepTurn));
            }
            let end = start + sweep;
            if !end.is_finite() || end == start {
                return Err(piece.refuse(PathCause::ArcEndUnresolved));
            }
            if !(start.to_degrees().is_finite() && end.to_degrees().is_finite()) {
                return Err(piece.refuse(PathCause::ArcDegreesNotFinite));
            }
            if !circle_bounds_finite(centre.to_vec(), radius) {
                return Err(piece.refuse(PathCause::ArcSupportBounds));
            }
            seg.start().is_some() && seg.end().is_some()
        }
        Seg2::Conic { a, apex, b, w } => {
            if !(w.is_finite() && w > 0.0) {
                return Err(piece.refuse(PathCause::ConicWeight));
            }
            finite(a) && finite(apex) && finite(b)
        }
        Seg2::Cubic { p0, p1, p2, p3 } => [p0, p1, p2, p3].into_iter().all(finite),
        Seg2::Bezier(b) => {
            if !(4..=MAX_BEZIER_DEGREE).contains(&b.degree()) {
                return Err(piece.refuse(PathCause::BezierDegree { degree: b.degree() }));
            }
            b.controls().iter().all(|&c| finite(c))
        }
    };
    if !all_finite {
        return Err(piece.refuse(PathCause::NonFiniteCoordinate));
    }
    Ok(())
}

fn circle_bounds_finite(c: Vec2, r: f64) -> bool {
    c.is_finite()
        && r.is_finite()
        && r > 0.0
        && (c - Vec2::new(r, r)).is_finite()
        && (c + Vec2::new(r, r)).is_finite()
}

// Preserve the original rational controls rather than clamp a thinner ellipse's
// ratio to the caller's encoding resolution. This is a representation
// restriction, not a minimum permitted size for source geometry.
pub(crate) fn ellipse_representable(
    c: Vec2,
    major: Vec2,
    ratio: f64,
    t0: f64,
    t1: f64,
    encoding: ScalarEncoding,
) -> bool {
    if !(c.is_finite()
        && major.is_finite()
        && ratio.is_finite()
        && (encoding.min_ellipse_ratio..=1.0).contains(&ratio)
        && t0.is_finite()
        && t1.is_finite())
    {
        return false;
    }
    let (Some(_), Some(encoded_major), Some(encoded_t0), Some(encoded_t1)) = (
        encoded_point(c, encoding),
        encoded_point(major, encoding),
        encoded_scalar(t0, encoding.dimensionless),
        encoded_scalar(t1, encoding.dimensionless),
    ) else {
        return false;
    };
    if major == Vec2::ZERO || encoded_major == Vec2::ZERO || encoded_t0 == encoded_t1 {
        return false;
    }
    let minor = major.perp() * ratio;
    // Bound the writer's actual c + major*cos(t) + minor*sin(t) evaluation, including
    // intermediate additions; a finite centre and two finite axes alone are insufficient.
    let extent = Vec2::new(major.x.abs() + minor.x.abs(), major.y.abs() + minor.y.abs());
    minor.is_finite() && extent.is_finite() && (c - extent).is_finite() && (c + extent).is_finite()
}

// Certify the unchanged conversion against the error of evaluating a canonical
// one-turn angle: one rounded 180/pi constant, one multiplication, and at most
// one addition of 360 for a negative remainder. The budget never scales with
// the unreduced input angle. A chord moves by at most radius * angular error.
fn arc_degrees_certified(start: f64, sweep: f64, d0: f64, d1: f64) -> Option<bool> {
    // PI + lo +/- 2^-105 encloses mathematical pi. The split is certified by
    // pi = 16 atan(1/5) - 4 atan(1/239), with alternating rational remainder
    // bounds; this radius is arithmetic uncertainty, not geometric tolerance.
    let pi = EllipseScalar {
        hi: PI,
        lo: 1.2246467991473532e-16,
        radius: 2.465190328815662e-32,
    };
    let degree_scale = EllipseScalar::exact(180.0)?.divided_by(pi)?;
    let budget = next_up(next_up(next_up(gamma(2)) * 360.0) + (next_up(360.0) - 360.0) * 0.5);
    let source_start = EllipseScalar::exact(start)?;
    let source_end = source_start.plus(EllipseScalar::exact(sweep)?)?;
    let endpoints = if sweep > 0.0 {
        [(source_start, start, d0), (source_end, start + sweep, d1)]
    } else {
        [(source_end, start + sweep, d0), (source_start, start, d1)]
    };
    for (source_angle, rounded_angle, degrees) in endpoints {
        // This is only an integer candidate. The enclosure proves its phase;
        // an inaccurate quotient or exhausted precision produces a refusal.
        let turns = ((rounded_angle.to_degrees() - degrees) / 360.0).round();
        // Keep the exact source sum in the certificate; the rounded endpoint
        // above only predicts the integral number of turns.
        let residual = source_angle
            .times(degree_scale)?
            .minus(EllipseScalar::exact(turns)?.times(EllipseScalar::exact(360.0)?)?)?
            .minus(EllipseScalar::exact(degrees)?)?;
        if !residual.fits(budget) {
            return Some(false);
        }
    }
    // Also certify the directed span, so a wrap or a rounded start+sweep
    // cannot silently select a different arc with individually close ends.
    let mut written_span = EllipseScalar::exact(d1)?.minus(EllipseScalar::exact(d0)?)?;
    if d1 < d0 {
        written_span = written_span.plus(EllipseScalar::exact(360.0)?)?;
    }
    let source_span = EllipseScalar::exact(sweep.abs())?.times(degree_scale)?;
    Some(
        source_span
            .minus(written_span)?
            .fits(next_up(budget + budget)),
    )
}

fn exact(seg: &Seg2, piece: Piece, encoding: ScalarEncoding) -> Result<PathShape> {
    let shape = match *seg {
        Seg2::Line { a, b } => {
            let encoded_a = encoded_point(a.to_vec(), encoding)
                .ok_or_else(|| piece.refuse(PathCause::LineEndpointEncoding))?;
            let encoded_b = encoded_point(b.to_vec(), encoding)
                .ok_or_else(|| piece.refuse(PathCause::LineEndpointEncoding))?;
            if a != b && encoded_a == encoded_b {
                return Err(piece.refuse(PathCause::LineCollapse));
            }
            PathShape::Line(a, b)
        }
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => {
            encoded_point(centre.to_vec(), encoding)
                .ok_or_else(|| piece.refuse(PathCause::ArcCentreEncoding))?;
            encoded_positive(radius, piece, Quantity::ArcRadius, encoding.length)?;
            // Admission refused past a turn. A shorter arc must not gain a closing edge.
            if sweep.abs() == TAU {
                return Ok(PathShape::Circle {
                    c: centre,
                    r: radius,
                });
            }
            let (a0, a1) = if sweep > 0.0 {
                (start, start + sweep)
            } else {
                (start + sweep, start)
            };
            let (d0, d1) = (
                a0.to_degrees().rem_euclid(360.0),
                a1.to_degrees().rem_euclid(360.0),
            );
            if arc_degrees_certified(start, sweep, d0, d1) != Some(true) {
                return Err(piece.refuse(PathCause::ArcDegreeBudget));
            }
            let encoded_a0 = encoded_scalar(d0, encoding.dimensionless)
                .ok_or_else(|| piece.refuse(PathCause::ArcAngleEncoding))?;
            let encoded_a1 = encoded_scalar(d1, encoding.dimensionless)
                .ok_or_else(|| piece.refuse(PathCause::ArcAngleEncoding))?;
            if encoded_a0.rem_euclid(360.0) == encoded_a1.rem_euclid(360.0) {
                return Err(piece.refuse(PathCause::ArcAnglesCollapse));
            }
            PathShape::Arc {
                c: centre,
                r: radius,
                a0: d0,
                a1: d1,
            }
        }
        Seg2::Conic { a, apex, b, w } => {
            if let Some(e) = conic_ellipse(a, apex, b, w) {
                // The recogniser keeps the direction; DXF ELLIPSE parameters run
                // counter-clockwise. Keep its endpoint expressions, including the clockwise order.
                let (start, end) = if e.end > e.start {
                    (e.start, e.end)
                } else {
                    (e.end, e.start)
                };
                let (t0, t1) = (
                    wrap(start, encoding.turn_snap_radians),
                    wrap(end, encoding.turn_snap_radians),
                );
                if ellipse_representable(e.centre.to_vec(), e.major, e.ratio, t0, t1, encoding) {
                    return Ok(PathShape::Ellipse {
                        c: e.centre,
                        major: e.major,
                        ratio: e.ratio,
                        t0,
                        t1,
                    });
                }
            }
            // A recognition miss is not invalid input. A positive weight keeps this spline
            // inside the finite control hull even where the ellipse would overflow.
            encoded_positive(w, piece, Quantity::ConicWeight, encoding.dimensionless)?;
            bezier_spline(&[a, apex, b], (w != 1.0).then(|| vec![1.0, w, 1.0]))
        }
        Seg2::Cubic { p0, p1, p2, p3 } => bezier_spline(&[p0, p1, p2, p3], None),
        Seg2::Bezier(b) => bezier_spline(b.controls(), None),
    };
    if let PathShape::Spline { ctrl, .. } = &shape
        && let Some(first) = ctrl.first()
    {
        let encoded_first = encoded_point(first.to_vec(), encoding)
            .ok_or_else(|| piece.refuse(PathCause::SplineControlEncoding))?;
        let mut all_equal = true;
        for point in ctrl {
            let encoded = encoded_point(point.to_vec(), encoding)
                .ok_or_else(|| piece.refuse(PathCause::SplineControlEncoding))?;
            all_equal &= encoded == encoded_first;
        }
        if ctrl.iter().any(|p| p != first) && all_equal {
            return Err(piece.refuse(PathCause::SplineCollapse));
        }
    }
    Ok(shape)
}

fn encoded_scalar(value: f64, round_trip: fn(f64) -> Option<f64>) -> Option<f64> {
    round_trip(value).filter(|decoded| decoded.is_finite())
}

fn encoded_point(point: Vec2, encoding: ScalarEncoding) -> Option<Vec2> {
    Some(Vec2::new(
        encoded_scalar(point.x, encoding.length)?,
        encoded_scalar(point.y, encoding.length)?,
    ))
}

fn encoded_positive(
    value: f64,
    piece: Piece,
    what: Quantity,
    round_trip: fn(f64) -> Option<f64>,
) -> Result<()> {
    if !encoded_scalar(value, round_trip).is_some_and(|v| v > 0.0) {
        return Err(piece.refuse(PathCause::NotPositiveAtPrecision { what }));
    }
    Ok(())
}

fn push_shape(shapes: &mut Vec<PathShape>, shape: PathShape) -> Result<()> {
    if shapes.len() >= MAX_PATH_ITEMS {
        return Err(refuse(PathCause::OutputBudget));
    }
    shapes
        .try_reserve(1)
        .map_err(|_| refuse(PathCause::OutputAlloc))?;
    shapes.push(shape);
    Ok(())
}

#[derive(Default)]
struct Run {
    vertices: Vec<Vertex>,
    end: Option<Point2>,
    /// Start index in `vertices` of the contiguous trailing suffix of zero-length straight
    /// vertices whose stored position tracks `end` (the pin's #23467).
    ///
    /// Invariant: whenever `end` is `Some(end)`, every vertex in `vertices[zero_suffix_start..]`
    /// has `bulge == 0.0` and logically lies at `end` (written lazily when `zero_suffix_dirty`).
    /// No earlier vertex can satisfy `at == end && bulge == 0.0` when [`Polylines::point`] runs
    /// with `end == a`:
    /// - packed arc edges always have `bulge != 0.0` ([`arc_bulge`] rejects 0);
    /// - non-zero-length straight edges passed `exact`, so their ends encode apart, and the
    ///   trailing zero-length edges and slivers keep `end` under coordinate equality (including
    ///   `-0.0 == +0.0`) or its encoded point, so `end` stays distinct from the vertex before.
    zero_suffix_start: usize,
    /// True when one or more [`Polylines::point`] shifts moved `end` after the trailing
    /// zero-length straight vertices were pushed.
    zero_suffix_dirty: bool,
}

impl Run {
    /// Applies the deferred endpoint shifts of [`Polylines::point`] to the trailing zero-length
    /// straight suffix in one pass.
    fn materialize_zero_suffix(&mut self) {
        if !self.zero_suffix_dirty {
            return;
        }
        if let (Some(end), Some(suffix)) =
            (self.end, self.vertices.get_mut(self.zero_suffix_start..))
        {
            for vertex in suffix {
                vertex.at = end;
            }
        }
        self.zero_suffix_dirty = false;
    }
}

struct Polylines {
    shapes: Vec<PathShape>,
    run: Run,
    vertices: usize,
    uninterrupted: bool,
    /// Pieces written as one point before the first non-zero-length edge of an uninterrupted
    /// path: the original start and the current first vertex's position. A closed path may
    /// close through them.
    lead: Option<(Point2, Point2)>,
}

impl Polylines {
    fn reserve_vertices(&self, additional: usize) -> Result<()> {
        if self
            .vertices
            .checked_add(additional)
            .is_none_or(|n| n > MAX_PATH_ITEMS)
        {
            return Err(refuse(PathCause::PolylineVertexBudget));
        }
        Ok(())
    }

    fn vertex(&mut self, vertex: Vertex) -> Result<()> {
        self.reserve_vertices(1)?;
        self.run
            .vertices
            .try_reserve(1)
            .map_err(|_| refuse(PathCause::PolylineAlloc))?;
        self.run.vertices.push(vertex);
        self.vertices += 1;
        Ok(())
    }

    fn edge(&mut self, a: Point2, b: Point2, bulge: f64, piece: Piece) -> Result<()> {
        if self.run.end.is_some_and(|end| end != a) {
            // Sharing is exact in stored coordinates (including +/-0). Never replace an
            // incoming end with the outgoing one, or bridge them with a straight edge.
            self.flush(false)?;
            self.uninterrupted = false;
        } else if self.run.vertices.is_empty() && self.lead.is_some_and(|(_, end)| end != a) {
            self.uninterrupted = false;
        }
        if !(finite(a) && finite(b) && bulge.is_finite()) {
            return Err(piece.refuse(PathCause::PolylineNonFinite));
        }
        let zero_straight = a == b && bulge == 0.0;
        if !zero_straight {
            // Finalize any deferred trailing zero-length shifts before advancing the suffix
            // boundary past this non-zero-length or curved edge.
            self.run.materialize_zero_suffix();
        }
        self.vertex(Vertex { at: a, bulge })?;
        self.run.end = Some(b);
        if !zero_straight {
            self.run.zero_suffix_start = self.run.vertices.len();
        }
        Ok(())
    }

    fn flush(&mut self, closed: bool) -> Result<()> {
        let Some(end) = self.run.end else {
            return Ok(());
        };
        self.run.materialize_zero_suffix();
        if !closed {
            self.vertex(Vertex {
                at: end,
                bulge: 0.0,
            })?;
        }
        let vertices = std::mem::take(&mut self.run.vertices);
        self.run.end = None;
        self.run.zero_suffix_start = 0;
        self.run.zero_suffix_dirty = false;
        push_shape(
            &mut self.shapes,
            PathShape::BulgedPolyline { vertices, closed },
        )
    }

    fn exact(&mut self, shape: PathShape) -> Result<()> {
        self.flush(false)?;
        self.uninterrupted = false;
        push_shape(&mut self.shapes, shape)
    }

    fn extend_lead(&mut self, a: Point2, b: Point2) {
        self.lead = match self.lead {
            None => Some((a, b)),
            Some((start, end)) if end == a => Some((start, b)),
            Some(_) => {
                self.uninterrupted = false;
                None
            }
        };
    }

    /// A piece from `a` to `b` that is written as one point ([`written_as_one_point`]). It adds
    /// no vertex: a run ending at `a` goes on from `b`, which is written where `a` is, so the
    /// file holds the same polyline without two vertices on one written point. Trailing stored
    /// zero-length straight vertices at `a` move to `b` with the run's end, so adjacent vertices
    /// never differ in storage while encoding to the same point; if that shifts vertex 0 of an
    /// uninterrupted first run, `lead` records the shift so a closed path can still close to it.
    fn point(&mut self, a: Point2, b: Point2) {
        match self.run.end {
            Some(end) if end == a => {
                // The shift of the zero-length suffix waits for a non-zero or curved edge, a
                // flush or the loop-close check, so chains and interleavings of slivers stay
                // linear.
                let shifted = self
                    .run
                    .vertices
                    .len()
                    .saturating_sub(self.run.zero_suffix_start);
                if shifted > 0 {
                    self.run.zero_suffix_dirty = true;
                }
                self.run.end = Some(b);
                if shifted > 0
                    && shifted == self.run.vertices.len()
                    && self.uninterrupted
                    && self.shapes.is_empty()
                {
                    self.extend_lead(a, b);
                }
            }
            None if self.uninterrupted
                && self.run.vertices.is_empty()
                && self.shapes.is_empty() =>
            {
                self.extend_lead(a, b);
            }
            // Apart from the run or after another entity: nothing to draw, but the path is no
            // longer one run.
            Some(_) | None => self.uninterrupted = false,
        }
    }
}

/// Whether the caller writes every support point of `seg` as one and the same point although
/// they are not all equal in storage: a line whose ends meet on the writer's grid, or a
/// free-form piece whose controls (and so, inside their hull, the whole curve) do. Written as
/// its own entity it would be a zero-length one. An arc is never one: its written ends can
/// meet while it sweeps a whole turn, and its centre, radius and angles are certified
/// separately. A point that cannot be encoded is left to the exact conversion's refusal.
fn written_as_one_point(seg: &Seg2, encoding: ScalarEncoding) -> bool {
    let (line, conic, cubic);
    let support: &[Point2] = match *seg {
        Seg2::Line { a, b } => {
            line = [a, b];
            &line
        }
        Seg2::Conic { a, apex, b, .. } => {
            conic = [a, apex, b];
            &conic
        }
        Seg2::Cubic { p0, p1, p2, p3 } => {
            cubic = [p0, p1, p2, p3];
            &cubic
        }
        Seg2::Bezier(ref bezier) => bezier.controls(),
        // An arc: not written as one point.
        Seg2::Arc { .. } => return false,
    };
    let Some(first) = support.first() else {
        return false;
    };
    let Some(written) = encoded_point(first.to_vec(), encoding) else {
        return false;
    };
    support.iter().any(|p| p != first)
        && support
            .iter()
            .all(|p| encoded_point(p.to_vec(), encoding) == Some(written))
}

fn polylines(segs: &[Seg2], closed: bool, encoding: ScalarEncoding) -> Result<Vec<PathShape>> {
    let mut out = Polylines {
        shapes: Vec::new(),
        run: Run::default(),
        vertices: 0,
        uninterrupted: true,
        lead: None,
    };
    for (index, seg) in segs.iter().enumerate() {
        let piece = Piece {
            index,
            total: segs.len(),
        };
        if written_as_one_point(seg, encoding)
            && let (Some(a), Some(b)) = (seg.start(), seg.end())
        {
            // Its own entity would have zero length as written: it joins its neighbours.
            out.point(a, b);
            continue;
        }
        match *seg {
            Seg2::Line { a, b } => {
                // The exact conversion refuses ends that cannot be written or that collapse.
                exact(seg, piece, encoding)?;
                out.edge(a, b, 0.0, piece)?;
            }
            Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            } if sweep.abs() < TAU => {
                let (Some(a), Some(b)) = (seg.start(), seg.end()) else {
                    return Err(piece.refuse(PathCause::NonFiniteCoordinate));
                };
                if sweep.abs() > PI {
                    // Split at the actual midpoint angle, keeping both source ends.
                    let mid_angle = start + sweep * 0.5;
                    if mid_angle == start || mid_angle == start + sweep {
                        out.exact(exact(seg, piece, encoding)?)?;
                        continue;
                    }
                    let mid = (centre.to_vec() + unit(mid_angle) * radius).to_point();
                    let Some(bulge) = arc_bulge(sweep * 0.5) else {
                        out.exact(exact(seg, piece, encoding)?)?;
                        continue;
                    };
                    let (av, mv, bv, cv) = (a.to_vec(), mid.to_vec(), b.to_vec(), centre.to_vec());
                    if !can_pack(av, mv, bulge, cv, radius, sweep * 0.5)
                        || !can_pack(mv, bv, bulge, cv, radius, sweep * 0.5)
                        || !survives(av, mv, bulge, encoding)
                        || !survives(mv, bv, bulge, encoding)
                    {
                        out.exact(exact(seg, piece, encoding)?)?;
                        continue;
                    }
                    // Both halves must qualify before either is appended. A prior disjoint
                    // run also needs its terminal zero-bulge vertex.
                    let terminal = usize::from(out.run.end.is_some_and(|end| end != a));
                    out.reserve_vertices(2 + terminal)?;
                    out.edge(a, mid, bulge, piece)?;
                    out.edge(mid, b, bulge, piece)?;
                } else if let Some(bulge) = arc_bulge(sweep) {
                    if can_pack(
                        a.to_vec(),
                        b.to_vec(),
                        bulge,
                        centre.to_vec(),
                        radius,
                        sweep,
                    ) && survives(a.to_vec(), b.to_vec(), bulge, encoding)
                    {
                        out.edge(a, b, bulge, piece)?;
                    } else {
                        out.exact(exact(seg, piece, encoding)?)?;
                    }
                } else {
                    out.exact(exact(seg, piece, encoding)?)?;
                }
            }
            _ => out.exact(exact(seg, piece, encoding)?)?,
        }
    }
    // Materialize any deferred trailing zero-length shifts before reading `first.at`/`last.at`.
    out.run.materialize_zero_suffix();
    // Only a run that covers the whole closed path can take the closing flag. Its last outgoing
    // bulge stays on the final vertex; the first vertex is not appended again. A single authored
    // zero-length line, or a loop whose last vertex encodes to the same point as its first (such
    // as one ending with a zero-length line), stays an open entity: a closed polyline cannot
    // repeat or collapse its closing edge. Pieces written as one point before the first
    // non-zero-length edge close the loop when they lead from the run's end to its first vertex.
    let close = closed
        && out.uninterrupted
        && out.run.vertices.len() >= 2
        && out
            .run
            .vertices
            .first()
            .zip(out.run.vertices.last())
            .is_some_and(|(first, last)| {
                (Some(first.at) == out.run.end
                    || out
                        .lead
                        .is_some_and(|(start, end)| end == first.at && Some(start) == out.run.end))
                    && encoded_point(first.at.to_vec(), encoding)
                        .zip(encoded_point(last.at.to_vec(), encoding))
                        .is_some_and(|(a, b)| a != b)
            });
    out.flush(close)?;
    Ok(out.shapes)
}

// A packed arc edge as written: both ends encodable and still distinct, and its bulge still an
// arc. Otherwise the arc is written exactly instead.
fn survives(a: Vec2, b: Vec2, bulge: f64, encoding: ScalarEncoding) -> bool {
    let ends = encoded_point(a, encoding).zip(encoded_point(b, encoding));
    ends.is_some_and(|(a, b)| a != b)
        && encoded_scalar(bulge, encoding.dimensionless).is_some_and(|w| w != 0.0)
}

fn arc_bulge(sweep: f64) -> Option<f64> {
    // A semicircle has bulge exactly +/-1; all other admitted pieces use tan(sweep/4).
    let bulge = if sweep.abs() == PI {
        sweep.signum()
    } else {
        fmath::tan(sweep * 0.25)
    };
    (bulge.is_finite() && bulge != 0.0 && bulge.abs() <= 1.0).then_some(bulge)
}

// Packing is optional. Check algebraic support residuals of the values that will actually
// be serialized, normalized around the ORIGINAL centre/radius. A world-coordinate ULP
// allowance would hide local distortion (for example radius .75 at centre (2^52, 2^52)).
// This is an operational acceptance policy at arithmetic roundoff scale, not an identity
// proof or a universal error guarantee for sin/cos/tan. No coordinates or parameters are
// adjusted to pass it. `survives` then checks these vertices and bulges as the caller's
// encoding writes them.
fn can_pack(a: Vec2, z: Vec2, bulge: f64, center: Vec2, radius: f64, sweep: f64) -> bool {
    if !radius.is_normal() || bulge.signum() != sweep.signum() || sweep.abs() > PI {
        return false;
    }
    let (from, to) = (a - center, z - center);
    if [from.x, from.y, to.x, to.y]
        .iter()
        .any(|&value| normal_or_zero(value).is_none())
    {
        return false;
    }
    let (u, v) = (divide(from, radius), divide(to, radius));
    if [(from.x, u.x), (from.y, u.y), (to.x, v.x), (to.y, v.y)]
        .iter()
        .any(|&(input, output)| input != 0.0 && output == 0.0)
    {
        return false;
    }
    let Some((ui, vi)) = SupportPoint::normalized(a, center, radius)
        .zip(SupportPoint::normalized(z, center, radius))
    else {
        return false;
    };
    support_residuals(u, v, bulge, ui, vi).is_some() && bulge_raw(a, bulge, z).is_ok()
}

// The gamma_n relative-error model applies to normal arithmetic. Conservatively retain
// ARC on subnormal intermediate results instead of adding an unbounded underflow margin.
fn normal_or_zero(value: f64) -> Option<f64> {
    (value == 0.0 || value.is_normal()).then_some(value)
}

fn normal_product(a: f64, b: f64) -> Option<f64> {
    let product = normal_or_zero(a * b)?;
    (product != 0.0 || a == 0.0 || b == 0.0).then_some(product)
}

// These nonnegative quantities are admission limits, so round DOWN: uncertainty in the
// comparison must not enlarge the allowed geometric discrepancy.
fn lower_add(a: f64, b: f64) -> f64 {
    if a == 0.0 {
        b
    } else if b == 0.0 {
        a
    } else {
        next_down(a + b)
    }
}

fn lower_mul(a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 {
        0.0
    } else {
        next_down(a * b)
    }
}

fn gamma_lower(operations: f64) -> f64 {
    let nu = lower_mul(operations, f64::EPSILON * 0.5);
    next_down(nu / next_up(1.0 - nu))
}

/// Outward enclosure starting at the actual serialized vertices and original support,
/// including their normalization. This does not enclose a hypothetical exact trigonometric
/// construction of those vertices; their stored f64 values are the operands being checked.
#[derive(Clone, Copy)]
struct SupportInterval {
    lo: f64,
    hi: f64,
}

impl SupportInterval {
    fn exact(value: f64) -> Self {
        Self {
            lo: value,
            hi: value,
        }
    }

    fn enclosing(lo: f64, hi: f64) -> Option<Self> {
        let (lo, hi) = (next_down(lo), next_up(hi));
        Self::checked(lo, hi)
    }

    fn checked(lo: f64, hi: f64) -> Option<Self> {
        (lo.is_finite() && hi.is_finite() && lo <= hi).then_some(Self { lo, hi })
    }

    fn is_exact(self, value: f64) -> bool {
        self.lo == value && self.hi == value
    }

    fn negated(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    fn from_residual(value: f64, residual: f64, exact_zero: bool) -> Option<Self> {
        if !value.is_finite() || !residual.is_finite() {
            return None;
        }
        if residual == 0.0 && !exact_zero {
            // An FMA residual can underflow. Zero alone does not prove exactness.
            return Self::enclosing(value, value);
        }
        let lo = if residual < 0.0 {
            next_down(value)
        } else {
            value
        };
        let hi = if residual > 0.0 {
            next_up(value)
        } else {
            value
        };
        Self::checked(lo, hi)
    }

    fn sum(a: f64, b: f64) -> Option<Self> {
        // TwoSum recovers the exact addition residual in the absence of overflow.
        let sum = a + b;
        let virtual_b = sum - a;
        let virtual_a = sum - virtual_b;
        let error_a = a - virtual_a;
        let error_b = b - virtual_b;
        let residual = error_a + error_b;
        if [sum, virtual_b, virtual_a, error_a, error_b, residual]
            .iter()
            .any(|v| !v.is_finite())
        {
            return Self::enclosing(sum, sum);
        }
        Self::from_residual(sum, residual, true)
    }

    fn product(a: f64, b: f64) -> Option<Self> {
        let product = a * b;
        if !product.is_finite() {
            return None;
        }
        if a == 0.0
            || b == 0.0
            || a.abs() == 1.0
            || b.abs() == 1.0
            || (product.is_normal()
                && ((power_of_two(a) && b.is_normal()) || (power_of_two(b) && a.is_normal())))
        {
            return Some(Self::exact(product));
        }
        Self::from_residual(product, eft::fma(a, b, -product), false)
    }

    fn quotient(a: f64, divisor: f64) -> Option<Self> {
        let quotient = a / divisor;
        if !quotient.is_finite() {
            return None;
        }
        if a == 0.0
            || divisor == 1.0
            || a.abs() == divisor
            || (power_of_two(divisor) && a.is_normal() && quotient.is_normal())
        {
            return Some(Self::exact(quotient));
        }
        // A positive divisor preserves the sign of a - quotient*divisor.
        Self::from_residual(quotient, eft::fma(-quotient, divisor, a), false)
    }

    fn add(self, rhs: Self) -> Option<Self> {
        if self.is_exact(0.0) {
            return Some(rhs);
        }
        if rhs.is_exact(0.0) {
            return Some(self);
        }
        Self::checked(
            Self::sum(self.lo, rhs.lo)?.lo,
            Self::sum(self.hi, rhs.hi)?.hi,
        )
    }

    fn sub(self, rhs: Self) -> Option<Self> {
        self.add(rhs.negated())
    }

    fn mul(self, rhs: Self) -> Option<Self> {
        if self.is_exact(0.0) || rhs.is_exact(0.0) {
            return Some(Self::exact(0.0));
        }
        if self.is_exact(1.0) {
            return Some(rhs);
        }
        if rhs.is_exact(1.0) {
            return Some(self);
        }
        if self.is_exact(-1.0) {
            return Some(rhs.negated());
        }
        if rhs.is_exact(-1.0) {
            return Some(self.negated());
        }
        let products = [
            Self::product(self.lo, rhs.lo)?,
            Self::product(self.lo, rhs.hi)?,
            Self::product(self.hi, rhs.lo)?,
            Self::product(self.hi, rhs.hi)?,
        ];
        let lo = products.iter().map(|p| p.lo).fold(f64::INFINITY, f64::min);
        let hi = products
            .iter()
            .map(|p| p.hi)
            .fold(f64::NEG_INFINITY, f64::max);
        Self::checked(lo, hi)
    }

    fn div_positive(self, divisor: f64) -> Option<Self> {
        if !divisor.is_finite() || divisor <= 0.0 {
            return None;
        }
        Self::checked(
            Self::quotient(self.lo, divisor)?.lo,
            Self::quotient(self.hi, divisor)?.hi,
        )
    }

    fn fits(self, bound: f64) -> bool {
        bound.is_normal() && bound > 0.0 && self.lo >= -bound && self.hi <= bound
    }
}

fn power_of_two(value: f64) -> bool {
    // A normal binary64 power of two has no fraction bits, independent of its sign.
    value.is_normal() && value.to_bits() & ((1_u64 << 52) - 1) == 0
}

#[derive(Clone, Copy)]
struct SupportPoint {
    x: SupportInterval,
    y: SupportInterval,
}

impl SupportPoint {
    fn normalized(point: Vec2, center: Vec2, radius: f64) -> Option<Self> {
        let exact = SupportInterval::exact;
        Some(Self {
            x: exact(point.x).sub(exact(center.x))?.div_positive(radius)?,
            y: exact(point.y).sub(exact(center.y))?.div_positive(radius)?,
        })
    }
}

fn support_residuals(u: Vec2, v: Vec2, b: f64, ui: SupportPoint, vi: SupportPoint) -> Option<()> {
    if [u.x, u.y, v.x, v.y, b]
        .iter()
        .any(|&value| normal_or_zero(value).is_none())
    {
        return None;
    }
    let sum = u + v;
    let d = v - u;
    if [sum.x, sum.y, d.x, d.y]
        .iter()
        .any(|&value| normal_or_zero(value).is_none())
    {
        return None;
    }
    let square = normal_product(b, b)?;
    if square == 0.0 {
        return None;
    }
    let twice = normal_product(2.0, b)?;
    let minus = normal_or_zero(1.0 - square)?;
    normal_or_zero(normal_product(twice, sum.x)? - normal_product(d.y, minus)?)?;
    normal_or_zero(normal_product(twice, sum.y)? + normal_product(d.x, minus)?)?;
    let plus = normal_or_zero(1.0 + square)?;
    let chord2 = normal_or_zero(normal_product(d.x, d.x)? + normal_product(d.y, d.y)?)?;
    if chord2 == 0.0 {
        return None;
    }
    let left = normal_product(chord2, normal_product(plus, plus)?)?;
    let right = normal_product(16.0, square)?;
    normal_or_zero(left - right)?;

    // qC = 2*b*(u+v) + perp(v-u)*(1-b*b); qC/(4*b) is the reconstructed
    // centre relative to the original. qR = |v-u|²*(1+b²)² - 16*b²;
    // qR/(16*b²) is its squared-radius discrepancy. Bounds use unit-circle scale,
    // with a shared infinity norm for centre coordinates, including near-zero ones.
    let norm = |p: Vec2| p.x.abs().max(p.y.abs());
    let b2_lo = lower_mul(b.abs(), b.abs());
    let plus_lo = lower_add(1.0, b2_lo);
    let center_scale = lower_add(
        lower_mul(lower_mul(2.0, b.abs()), lower_add(norm(u), norm(v))),
        lower_mul(norm(d), plus_lo),
    );
    let chord2_lo = lower_add(
        lower_mul(d.x.abs(), d.x.abs()),
        lower_mul(d.y.abs(), d.y.abs()),
    );
    let radius_scale = lower_add(
        lower_mul(chord2_lo, lower_mul(plus_lo, plus_lo)),
        lower_mul(16.0, b2_lo),
    );

    // Centre: 8 scalar normalizations, 4 vector +/- components, b² and 2b,
    // 1-b², four products and two final +/- = 21 operations.
    // Radius: 8 normalizations, 2 chord components, b², 1+b², three operations
    // for |d|², a square, a product, scaling by 16 and a subtraction = 19.
    // Also cap normalized centre and squared-radius error independently of conditioning:
    // |qC|/(4|b|) <= gamma_21 and |qR|/(16b²) <= gamma_19. Small b must not amplify
    // an accepted residual into large geometric distortion. Limits round inward.
    let center_bound = lower_mul(gamma_lower(21.0), center_scale)
        .min(lower_mul(lower_mul(4.0, b.abs()), gamma_lower(21.0)));
    let radius_bound = lower_mul(gamma_lower(19.0), radius_scale)
        .min(lower_mul(lower_mul(16.0, b2_lo), gamma_lower(19.0)));

    let exact = SupportInterval::exact;
    let ib = exact(b);
    let square = ib.mul(ib)?;
    let twice = exact(2.0).mul(ib)?;
    let minus = exact(1.0).sub(square)?;
    let plus = exact(1.0).add(square)?;
    let dx = vi.x.sub(ui.x)?;
    let dy = vi.y.sub(ui.y)?;
    let qx = twice.mul(ui.x.add(vi.x)?)?.sub(dy.mul(minus)?)?;
    let qy = twice.mul(ui.y.add(vi.y)?)?.add(dx.mul(minus)?)?;
    let qr = dx
        .mul(dx)?
        .add(dy.mul(dy)?)?
        .mul(plus.mul(plus)?)?
        .sub(exact(16.0).mul(square)?)?;
    // Inclusion of the WHOLE enclosure is required; merely containing zero is insufficient.
    (qx.fits(center_bound) && qy.fits(center_bound) && qr.fits(radius_bound)).then_some(())
}

/// The arc a polyline edge from `from` to `to` with `bulge` makes, for bounds and validation:
/// its centre, radius, start angle and signed sweep (`4 atan b`). Chord length is not squared
/// and `1/bulge` is not formed, as either can overflow where the radius is finite.
///
/// This is the writer's reading, a half turn at most (`|b| <= 1`); a reader that takes any
/// bulge (DX2) has its own.
///
/// # Errors
///
/// [`BulgeError`]: not finite, a zero bulge (a line), a bulge past 1, a zero chord, or
/// geometry that is not finite.
pub fn bulge_arc(from: Vertex, to: Point2) -> core::result::Result<Seg2, BulgeError> {
    let (centre, radius, start, sweep) = bulge_raw(from.at.to_vec(), from.bulge, to.to_vec())?;
    Ok(Seg2::Arc {
        centre: centre.to_point(),
        radius,
        start,
        sweep,
    })
}

fn bulge_raw(
    from: Vec2,
    b: f64,
    to: Vec2,
) -> core::result::Result<(Vec2, f64, f64, f64), BulgeError> {
    if !(from.is_finite() && to.is_finite() && b.is_finite()) {
        return Err(BulgeError::NotFinite);
    }
    if b == 0.0 {
        return Err(BulgeError::Straight);
    }
    if b.abs() > 1.0 {
        return Err(BulgeError::PastHalfTurn);
    }
    let chord = to - from;
    let length = chord.length();
    if !chord.is_finite() || !length.is_finite() || length == 0.0 {
        return Err(BulgeError::ZeroChord);
    }
    let scaled = (length * 0.25) / b;
    let radius = scaled.abs() * (1.0 + b * b);
    let centre = from * 0.5 + to * 0.5 + divide(chord, length).perp() * (scaled * (1.0 - b * b));
    if !circle_bounds_finite(centre, radius) {
        return Err(BulgeError::Geometry);
    }
    let radial = from - centre;
    if !radial.is_finite() || radial == Vec2::ZERO {
        return Err(BulgeError::Geometry);
    }
    let start = radial.angle();
    let sweep = 4.0 * fmath::atan(b);
    if start.is_finite() && sweep.is_finite() && sweep != 0.0 {
        Ok((centre, radius, start, sweep))
    } else {
        Err(BulgeError::Geometry)
    }
}

fn divide(value: Vec2, divisor: f64) -> Vec2 {
    Vec2::new(value.x / divisor, value.y / divisor)
}

fn unit(angle: f64) -> Vec2 {
    let (s, c) = fmath::sin_cos(angle);
    Vec2::new(c, s)
}

fn wrap(t: f64, turn_snap_radians: f64) -> f64 {
    let r = t.rem_euclid(TAU);
    if r > TAU - turn_snap_radians { 0.0 } else { r }
}

fn bezier_spline(pts: &[Point2], weights: Option<Vec<f64>>) -> PathShape {
    let degree = pts.len().saturating_sub(1).max(1);
    let knots = std::iter::repeat_n(0.0, degree + 1)
        .chain(std::iter::repeat_n(1.0, degree + 1))
        .collect();
    PathShape::Spline {
        // `Bezier` caps the degree at 9, and a conic or cubic is 2 or 3.
        degree: u8::try_from(degree).unwrap_or(u8::MAX),
        knots,
        ctrl: pts.to_vec(),
        weights,
    }
}

/// Ends and directed cardinal extrema of one admitted bulged edge (at most six points).
///
/// # Errors
///
/// [`PathRefusal`] when the edge is not an arc, or its extrema are not finite.
pub fn bulged_edge_points(from: Vertex, to: Point2) -> Result<Vec<Point2>> {
    let mut out = vec![from.at, to];
    if from.bulge == 0.0 {
        return Ok(out);
    }
    let (centre, radius, start, sweep) = bulge_raw(from.at.to_vec(), from.bulge, to.to_vec())
        .map_err(|e| refuse(PathCause::BulgeArc(e)))?;
    for (angle, offset) in [
        (0.0, Vec2::new(radius, 0.0)),
        (core::f64::consts::FRAC_PI_2, Vec2::new(0.0, radius)),
        (PI, Vec2::new(-radius, 0.0)),
        (3.0 * core::f64::consts::FRAC_PI_2, Vec2::new(0.0, -radius)),
    ] {
        let delta = if sweep > 0.0 {
            (angle - start).rem_euclid(TAU)
        } else {
            (start - angle).rem_euclid(TAU)
        };
        if delta <= sweep.abs() {
            let point = centre + offset;
            if !point.is_finite() {
                return Err(refuse(PathCause::BulgeBoundsNotFinite));
            }
            out.push(point.to_point());
        }
    }
    Ok(out)
}

/// Whether the original degree-valued arc fields can be sampled finitely.
#[must_use]
pub fn arc_fields_finite(a0: f64, a1: f64) -> bool {
    a0.is_finite()
        && a1.is_finite()
        && (a1 - a0).is_finite()
        && a0.to_radians().is_finite()
        && a1.to_radians().is_finite()
}

/// Whether an axis has a finite nonzero Euclidean length.
#[must_use]
pub fn axis_nonzero(axis: Vec2) -> bool {
    axis.is_finite() && axis.length().is_finite() && axis.length() > 0.0
}

/// Whether the interval difference is finite.
#[must_use]
pub fn finite_span(start: f64, end: f64) -> bool {
    (end - start).is_finite()
}

/// Whether a degree value has a finite radian representation.
#[must_use]
pub fn finite_degrees(angle: f64) -> bool {
    angle.is_finite() && angle.to_radians().is_finite()
}

/// Whether rounded degree ends remain distinct modulo one turn.
#[must_use]
pub fn distinct_degrees(start: f64, end: f64) -> bool {
    let span = end - start;
    span.is_finite() && span.rem_euclid(360.0) != 0.0
}

/// What is wrong with an ellipse support, if anything.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum EllipseSupport {
    /// Finite, nondegenerate supporting axes.
    Valid,
    /// Invalid centre, major axis or ratio.
    InvalidMajor,
    /// The minor axis collapses in represented units.
    CollapsedMinor,
}

/// Admit the original major and minor support without repairing a collapsed axis.
#[must_use]
pub fn ellipse_support(centre: Point2, major: Vec2, ratio: f64) -> EllipseSupport {
    let radius = fmath::hypot(major.x, major.y);
    if !finite(centre)
        || !major.is_finite()
        || major == Vec2::ZERO
        || !radius.is_finite()
        || radius <= 0.0
        || !ratio.is_finite()
        || ratio <= 0.0
        || ratio > 1.0
    {
        return EllipseSupport::InvalidMajor;
    }
    let minor = Vec2::new(-major.y * ratio, major.x * ratio);
    let minor_radius = radius * ratio;
    if !minor.is_finite() || minor == Vec2::ZERO || !minor_radius.is_finite() || minor_radius <= 0.0
    {
        return EllipseSupport::CollapsedMinor;
    }
    EllipseSupport::Valid
}
