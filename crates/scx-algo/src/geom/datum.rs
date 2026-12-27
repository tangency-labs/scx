// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/datum.rs` (pin
// 08ddd4cd09, #23716), which has no upstream: SMLib has no datum constructions.
// Changes: a plane with a frame is `scx_num::frame::Frame` (origin, x, normal `z`, y = z × x:
// the pin's `Plane { origin, normal, x }` with `y = normal × x`); a line is [`Line`] with a
// `UnitVec3` direction; the pin's `DatumFailure` and its `invalid_input` refusals are one
// typed [`DatumError`]; the three-plane point is `plane::cramer`, shared with
// `intersect_three_planes`. Results unchanged except for rounding: a frame's x axis is made
// square to its normal again by `Frame::new`.
//! Datums: the planes, lines and points a model is laid out on, constructed from other
//! geometry (two planes' line, three planes' point, the plane through three points). Each
//! construction decides whether its input has one answer from the model's tolerances
//! ([`Tolerances`]) and refuses it with a typed [`DatumError`] when it has none (parallel
//! planes, collinear points, a point on an axis).
//!
//! A surface's axis, centre, foot and facing point are in `scx_surface::datum`; a curve's
//! line, circle and the point a fraction along it in `scx_curve::datum`.
//!
//! | Rust | solidcore (`geom::datum`) |
//! |---|---|
//! | [`Line`], [`Line::new`] | `Line`, `Line::new` |
//! | `Frame` | `Plane` (`Plane::y` is `Frame::y`) |
//! | [`plane_from_axes`], [`plane_from_normal`], [`plane_new`] | `Plane::from_axes`, `Plane::from_normal`, `Plane::new` |
//! | [`Tolerances`], [`Tolerances::of_model`] | `Tolerances`, `Tolerances::of_model` |
//! | [`extent`], [`tilt_within`] | `extent`, `tilt_within` |
//! | [`unit_or_no_direction`] | `unit_or_no_direction` |
//! | [`line_through_points`], [`planes_meet`], [`three_planes`], [`line_meets_plane`], [`lines_closest`] | the same names |
//! | [`plane_through_lines`], [`plane_through_points`], [`plane_nearest_points`], [`plane_through_line_and_point`] | the same names (`plane_nearest_points` is new) |
//! | [`midplane`], [`plane_perpendicular_through_line`], [`plane_square_to_line`] | the same names |
//! | [`plane_through_point`], [`plane_at_angle`], [`centroid`], [`nearest_point`] | the same names |
//! | [`plane_onto_line`], [`PLANE_ONTO_LINE_SQUARE_SIN`] | `math::plane_onto_line`, `math::PLANE_ONTO_LINE_SQUARE_SIN` (#6297) |
//! | [`path_directions`], [`plane_along_path`] | the same names (#26950) |
//! | [`DatumError`] | `DatumFailure` and the module's `invalid_input` refusals |
//!
//! There is no angle tolerance. A direction is parallel or square to another when the tilt
//! between them (the sine of the angle off parallel or off square), carried across the
//! region the datum is used in, stays within the linear tolerance: no point of one leaves the
//! other's tolerance band there. A fixed angle would refuse two planes that meet in a
//! well-defined line.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Point3;
use scx_num::matrix::Matrix;
use scx_num::tol::SmallTopoType;
use scx_num::vector3d::{UnitVec3, Vec3, sqrt};
use scx_num::{Length, Resolution};

use super::line::{line_line_closest_point, line_point_distance};
use super::plane::cramer;

/// Why a datum construction has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum DatumError {
    /// Two planes are parallel: they meet in no line (or in every point, when they coincide).
    ParallelPlanes,
    /// Two lines are parallel: they have no one pair of closest points (or a third plane is
    /// parallel to the line two others meet in).
    ParallelLines,
    /// A line is parallel to a plane: it meets it nowhere, or lies in it.
    LineParallelToPlane,
    /// A line is square to a plane: every plane through the line is square to it, so none is
    /// singled out.
    LineSquareToPlane,
    /// Two points coincide.
    CoincidentPoints,
    /// Three points lie on one line: every plane through the line holds them.
    CollinearPoints,
    /// A point lies on an axis (or at a centre) where the construction has no one answer:
    /// every plane through the axis holds it, or every point of a ring is as near.
    PointOnAxis,
    /// Two lines are skew: no plane holds both.
    NotCoplanar,
    /// The curve is not straight within the linear tolerance.
    NotStraight,
    /// The curve is not a circle or an arc of one.
    NotCircular,
    /// The surface has no axis: it is not a cylinder, cone or torus (a sphere, turned about
    /// no axis, refuses so too).
    NoAxis,
    /// The surface has no centre: it is not a sphere or a torus.
    NoCentre,
    /// The surface is not one of the analytic kinds (plane, cylinder, cone, sphere, torus).
    NotAnalytic,
    /// A fraction of the way along a curve outside 0 (its start) to 1 (its end).
    PastEnd {
        /// The fraction asked.
        fraction: f64,
    },
    /// A reference direction is parallel to the surface's axis: it picks out no direction
    /// round the axis.
    ReferenceAlongAxis,
    /// A point lies behind a cone's apex, on the axis's far side from the cone: the cone has
    /// no surface at its height.
    BehindApex,
    /// The tolerance asks for a length narrower than the curve's certified length can be.
    LengthBelowFloor {
        /// The width the tolerance needs.
        asked: f64,
        /// The narrowest the curve's certified length reaches.
        floor: f64,
    },
    /// The parameter at a length cannot be enclosed at all (an end's rounding not finite);
    /// a length too fine for the curve's rounding is [`DatumError::LengthBelowFloor`].
    LengthNotEnclosed {
        /// The bracket width the tolerance needs.
        asked: f64,
    },
    /// No parameter is enclosed at the length asked.
    ArcLengthNotSolved,
    /// A direction has no length.
    NoDirection,
    /// There are no points to choose from (the nearest of none).
    NoPoints,
    /// A chain of curves is not connected head to tail: piece `after` does not end within
    /// the linear tolerance of where piece `after + 1` starts.
    ChainNotConnected {
        /// The piece whose end is apart from the next piece's start.
        after: usize,
    },
    /// A chain of no pieces.
    NoPieces,
    /// A coordinate, angle, radius, fraction or tolerance that is not finite (or a radius not
    /// positive, a parameter interval not increasing).
    NotFinite,
    /// Fewer points than the construction requires (fewer than two for [`centroid`], fewer
    /// than three for [`plane_nearest_points`]).
    TooFewPoints,
    /// A datum is given so far from where it is read, or from the others, that the rounding of a
    /// direction moves it by more than the linear tolerance.
    PlaceLost,
}

impl DatumError {
    /// What the caller does next: [`ErrorKind::Unsupported`] where the input is valid and the
    /// length cannot be certified to the tolerance ([`DatumError::LengthBelowFloor`],
    /// [`DatumError::LengthNotEnclosed`], [`DatumError::ArcLengthNotSolved`]), [`ErrorKind::Refused`] for the rest (the input has
    /// no datum, or is not of the kind asked).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::LengthBelowFloor { .. }
            | Self::LengthNotEnclosed { .. }
            | Self::ArcLengthNotSolved => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::ParallelPlanes => "datum_parallel_planes",
            Self::ParallelLines => "datum_parallel_lines",
            Self::LineParallelToPlane => "datum_line_parallel_to_plane",
            Self::LineSquareToPlane => "datum_line_square_to_plane",
            Self::CoincidentPoints => "datum_coincident_points",
            Self::CollinearPoints => "datum_collinear_points",
            Self::PointOnAxis => "datum_point_on_axis",
            Self::NotCoplanar => "datum_not_coplanar",
            Self::NotStraight => "datum_not_straight",
            Self::NotCircular => "datum_not_circular",
            Self::NoAxis => "datum_no_axis",
            Self::NoCentre => "datum_no_centre",
            Self::NotAnalytic => "datum_not_analytic",
            Self::PastEnd { .. } => "datum_past_end",
            Self::ReferenceAlongAxis => "datum_reference_along_axis",
            Self::BehindApex => "datum_behind_apex",
            Self::LengthBelowFloor { .. } => "datum_length_below_floor",
            Self::LengthNotEnclosed { .. } => "datum_length_not_enclosed",
            Self::ArcLengthNotSolved => "datum_arc_length_not_solved",
            Self::NoDirection => "datum_no_direction",
            Self::NoPoints => "datum_no_points",
            Self::ChainNotConnected { .. } => "datum_chain_not_connected",
            Self::NoPieces => "datum_no_pieces",
            Self::NotFinite => "datum_not_finite",
            Self::TooFewPoints => "datum_too_few_points",
            Self::PlaceLost => "datum_place_lost",
        }
    }
}

impl fmt::Display for DatumError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ParallelPlanes => f.write_str("the planes are parallel"),
            Self::ParallelLines => f.write_str("the lines are parallel"),
            Self::LineParallelToPlane => f.write_str("the line is parallel to the plane"),
            Self::LineSquareToPlane => f.write_str("the line is square to the plane"),
            Self::CoincidentPoints => f.write_str("two points coincide"),
            Self::CollinearPoints => f.write_str("the points lie on one line"),
            Self::PointOnAxis => f.write_str("the point lies on the axis"),
            Self::NotCoplanar => f.write_str("the lines are skew"),
            Self::NotStraight => f.write_str("the curve is not straight"),
            Self::NotCircular => f.write_str("the curve is not a circle"),
            Self::NoAxis => f.write_str("the surface has no axis"),
            Self::NoCentre => f.write_str("the surface has no centre"),
            Self::NotAnalytic => f.write_str("the surface is not analytic"),
            Self::PastEnd { fraction } => {
                write!(f, "the fraction {fraction} is outside 0 to 1")
            }
            Self::ReferenceAlongAxis => f.write_str("the reference direction is along the axis"),
            Self::BehindApex => f.write_str("the point is behind the cone's apex"),
            Self::LengthBelowFloor { asked, floor } => write!(
                f,
                "the length is certified to {floor:e}, wider than the {asked:e} asked"
            ),
            Self::LengthNotEnclosed { asked } => {
                write!(f, "the length cannot be bracketed to {asked:e}")
            }
            Self::ArcLengthNotSolved => f.write_str("no parameter is enclosed at the length"),
            Self::NoDirection => f.write_str("a direction has no length"),
            Self::NoPoints => f.write_str("there are no points"),
            Self::ChainNotConnected { after } => {
                write!(f, "the chain is not connected after piece {after}")
            }
            Self::NoPieces => f.write_str("a chain of no pieces"),
            Self::NotFinite => f.write_str("a number is not finite"),
            Self::TooFewPoints => f.write_str("too few points"),
            Self::PlaceLost => f.write_str(
                "it is given too far from the others: the rounding of a direction hides where it is",
            ),
        }
    }
}

impl std::error::Error for DatumError {}

/// A datum construction's result.
pub type Result<T> = core::result::Result<T, DatumError>;

/// A line: a point of it and its unit direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line {
    /// A point of the line.
    pub origin: Point3,
    /// Its unit direction.
    pub direction: UnitVec3,
}

impl Line {
    /// A line through `origin` along `direction` (made unit): the caller's frame.
    ///
    /// # Errors
    ///
    /// [`DatumError::NoDirection`] when `direction` has no length; [`DatumError::NotFinite`]
    /// for a coordinate not finite.
    pub fn new(origin: Point3, direction: Vec3) -> Result<Self> {
        check_finite(&[origin], &[direction])?;
        Ok(Self {
            origin,
            direction: unit_or_no_direction(direction)?,
        })
    }
}

/// The plane with origin `origin`, x axis `x` (made unit) and normal `x × y` (made unit):
/// the frame of two in-plane axes, in the caller's frame.
///
/// # Errors
///
/// [`DatumError::NoDirection`] when `x` or `x × y` has no length; [`DatumError::NotFinite`]
/// for a coordinate not finite.
pub fn plane_from_axes(origin: Point3, x: Vec3, y: Vec3) -> Result<Frame> {
    check_finite(&[origin], &[x, y])?;
    let x = unit_or_no_direction(x)?;
    let normal = unit_or_no_direction(x.cross(y))?;
    frame(origin, normal, x)
}

/// The plane through `origin` with normal `normal` (made unit). Its x axis is the second
/// vector of [`Vec3::make_unit_ortho_vectors`], the kernel's own pick.
///
/// # Errors
///
/// [`DatumError::NoDirection`] when `normal` has no length; [`DatumError::NotFinite`] for a
/// coordinate not finite.
pub fn plane_from_normal(origin: Point3, normal: Vec3) -> Result<Frame> {
    check_finite(&[origin], &[normal])?;
    let normal = unit_or_no_direction(normal)?;
    let [_, x, _] = normal
        .make_unit_ortho_vectors(None)
        .map_err(|_| DatumError::NoDirection)?;
    frame(origin, normal, x)
}

/// The sketch plane through `origin` with normal `normal` (made unit), its axes by the app's
/// rule (SolidCraft's `PlaneGeom::from_normal`): a level plane (within about 26 degrees,
/// `|z · normal| > 0.9`) has sketch x along world X, any other has it level, along `Z × normal`,
/// so sketch y runs uphill. [`plane_from_normal`] takes the kernel's own axes.
///
/// The normal is made unit by [`Vec3::normalized`], which keeps one already unit to the bit: a
/// sketch's coordinates are saved in these axes, and a normal whose z is 0.9 must not be rounded
/// over the threshold, which would turn them a quarter turn.
///
/// # Errors
///
/// [`DatumError::NoDirection`] when `normal` has a squared length below 1e-24
/// ([`Vec3::normalized`]); [`DatumError::NotFinite`] for a coordinate not finite.
pub fn sketch_plane(origin: Point3, normal: Vec3) -> Result<Frame> {
    check_finite(&[origin], &[normal])?;
    let normal = normal.normalized().ok_or(DatumError::NoDirection)?;
    let hint = if normal.z.abs() > 0.9 {
        Vec3::X
    } else {
        Vec3::Z.cross(*normal)
    };
    Frame::new(origin, *normal, hint).ok_or(DatumError::NoDirection)
}

/// The plane through `origin` with normal `normal` and x axis `x` made square to it: `x` is
/// projected off the normal, then made unit.
///
/// # Errors
///
/// [`DatumError::NoDirection`] when `normal` has no length or `x` lies along it;
/// [`DatumError::NotFinite`] for a coordinate not finite.
pub fn plane_new(origin: Point3, normal: Vec3, x: Vec3) -> Result<Frame> {
    check_finite(&[origin], &[normal, x])?;
    let normal = unit_or_no_direction(normal)?;
    let x = unit_or_no_direction(x - *normal * normal.dot(x))?;
    frame(origin, normal, x)
}

/// The frame at `origin` with unit normal `normal` and unit x axis `x` square to it: `x` is
/// made square again within rounding ([`Frame::new`]).
pub(super) fn frame(origin: Point3, normal: UnitVec3, x: UnitVec3) -> Result<Frame> {
    Frame::new(origin, *normal, *x).ok_or(DatumError::NoDirection)
}

/// `base` moved to `origin`, its axes kept to the bit ([`Frame::from_axes`] of a frame's own
/// axes).
pub(super) fn moved(base: &Frame, origin: Point3) -> Result<Frame> {
    Frame::from_axes(origin, *base.x(), *base.z()).map_err(|_| DatumError::NotFinite)
}

/// The tolerances a datum construction decides with: `linear`, a length, for points that
/// coincide, points on one line, a point on an axis and lines in one plane; and `reach`, the
/// model's size, over which a tilt is read ([`extent`], [`tilt_within`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tolerances {
    /// The linear tolerance.
    pub linear: Length,
    /// The model's size: how far past its given points a datum is used.
    pub reach: Length,
}

impl Tolerances {
    /// The model's: the zone tolerance of normal-size topology of `res`
    /// ([`Resolution::topology_zone`]) and the model's size estimate `model_size` (the pin's
    /// `model_size_estimate`, `scx_num::tol::MODEL_SIZE_ESTIMATE` by default).
    #[must_use]
    pub fn of_model(res: Resolution, model_size: Length) -> Self {
        Self {
            linear: res.topology_zone(SmallTopoType::NormalSize),
            reach: model_size,
        }
    }
}

/// The extent a tilt between the inputs' directions is read over: the diagonal of the box
/// that holds `points` (the inputs' given points: plane origins, line origins, points), at
/// least `tol.linear`, grown by `tol.reach`, the model's size.
#[must_use]
pub fn extent(points: &[Point3], tol: &Tolerances) -> f64 {
    let diagonal = match points.split_first() {
        None => 0.0,
        Some((first, rest)) => {
            let (lo, hi) = rest.iter().fold((*first, *first), |(lo, hi), p| {
                (
                    Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z)),
                    Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z)),
                )
            });
            (hi - lo).length()
        }
    };
    diagonal.max(tol.linear.mm()) + tol.reach.mm()
}

/// Whether a tilt whose sine is `sine` moves a point by at most `tol.linear` across `extent`
/// ([`extent`]): `|sine| extent <= linear`. Directions whose tilt is within it are parallel
/// (for the sine of the angle between them) or square (for the cosine). A comparison with
/// NaN is not within.
#[must_use]
pub fn tilt_within(sine: f64, extent: f64, tol: &Tolerances) -> bool {
    sine.abs() * extent <= tol.linear.mm()
}

/// Refuses a coordinate that is not finite: a datum is built from finite numbers only.
pub(super) fn check_finite(points: &[Point3], vectors: &[Vec3]) -> Result<()> {
    if points.iter().all(|p| p.is_finite()) && vectors.iter().all(|v| v.is_finite()) {
        Ok(())
    } else {
        Err(DatumError::NotFinite)
    }
}

/// The unit vector along `v`, or [`DatumError::NoDirection`] when `v` is the zero vector (or
/// not finite). A short vector is a direction like any other: the tolerance has already
/// decided what is too short, so no second length cut is made here
/// ([`Vec3::length_and_unit`]).
///
/// # Errors
///
/// [`DatumError::NoDirection`] as above.
pub fn unit_or_no_direction(v: Vec3) -> Result<UnitVec3> {
    v.length_and_unit()
        .map(|(_, unit)| unit)
        .ok_or(DatumError::NoDirection)
}

/// Whether two unit directions are parallel over `ext` ([`tilt_within`] of their cross
/// product).
fn parallel(u: Vec3, v: Vec3, ext: f64, tol: &Tolerances) -> bool {
    tilt_within(u.cross(v).length(), ext, tol)
}

/// The distance from `p` to the line through `origin` along `direction`.
fn off_line(origin: Point3, direction: Vec3, p: Point3) -> Result<f64> {
    line_point_distance(origin, direction, p)
        .map(|(distance, _)| distance)
        .ok_or(DatumError::NoDirection)
}

/// The line through `a` and `b`, from `a` along `b - a` (unit): the caller's frame.
///
/// # Errors
///
/// [`DatumError::CoincidentPoints`] when `a` and `b` are within `tol.linear`;
/// [`DatumError::NotFinite`] for a coordinate not finite.
pub fn line_through_points(a: Point3, b: Point3, tol: &Tolerances) -> Result<Line> {
    check_finite(&[a, b], &[])?;
    if a.distance(b) <= tol.linear.mm() {
        return Err(DatumError::CoincidentPoints);
    }
    Ok(Line {
        origin: a,
        direction: unit_or_no_direction(b - a)?,
    })
}

/// The line where two planes meet, in the world frame. Its origin is the point of the line
/// nearest the midpoint of the planes' origins; its direction is `na × nb` (unit).
///
/// The planes are parallel when the tilt of their normals over the extent of their origins
/// stays within `tol.linear` ([`extent`]).
///
/// # Errors
///
/// [`DatumError::ParallelPlanes`] when the planes are parallel (they meet in no line, or
/// coincide).
pub fn planes_meet(a: &Frame, b: &Frame, tol: &Tolerances) -> Result<Line> {
    let ext = extent(&[a.origin(), b.origin()], tol);
    if parallel(*a.z(), *b.z(), ext, tol) {
        return Err(DatumError::ParallelPlanes);
    }
    let direction = unit_or_no_direction(a.z().cross(*b.z()))?;
    // The point of the line nearest the midpoint of the origins: the third plane is square
    // to the line through that midpoint.
    let origin = three_plane_point([
        (a.origin(), *a.z()),
        (b.origin(), *b.z()),
        (a.origin().midpoint(b.origin()), *direction),
    ])
    .ok_or(DatumError::ParallelPlanes)?;
    Ok(Line { origin, direction })
}

/// The point common to three planes `n_i . (x - o_i) = 0` by Cramer's rule. The caller has
/// decided from the tolerances that the normals are independent; `None` only when the
/// determinant is exactly 0 or not finite, where the division has no value, or the point is
/// not finite.
fn three_plane_point(planes: [(Point3, Vec3); 3]) -> Option<Point3> {
    let [(_, n1), (_, n2), (_, n3)] = planes;
    let det = n1.triple_product(n2, n3);
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    cramer(planes, det)
}

/// The point common to three planes, in the world frame.
///
/// The extent is that of the three origins ([`extent`]); it decides every pair's parallelism
/// and whether the third plane is parallel to the line of the first two.
///
/// # Errors
///
/// [`DatumError::ParallelPlanes`] when any two planes are parallel;
/// [`DatumError::ParallelLines`] when the third is parallel to the line of the first two.
pub fn three_planes(a: &Frame, b: &Frame, c: &Frame, tol: &Tolerances) -> Result<Point3> {
    let ext = extent(&[a.origin(), b.origin(), c.origin()], tol);
    let any_pair_parallel = [(a, b), (a, c), (b, c)]
        .iter()
        .any(|(p, q)| parallel(*p.z(), *q.z(), ext, tol));
    if any_pair_parallel {
        return Err(DatumError::ParallelPlanes);
    }
    let l = planes_meet(a, b, tol)?;
    if tilt_within(l.direction.dot(*c.z()), ext, tol) {
        return Err(DatumError::ParallelLines);
    }
    three_plane_point([
        (a.origin(), *a.z()),
        (b.origin(), *b.z()),
        (c.origin(), *c.z()),
    ])
    .ok_or(DatumError::ParallelLines)
}

/// The point where a line meets a plane, in the world frame: `origin + t direction`.
///
/// The line is parallel to the plane when its direction's sine against the normal, over the
/// extent of the two origins ([`extent`]), stays within `tol.linear`.
///
/// # Errors
///
/// [`DatumError::LineParallelToPlane`] when the line lies along the plane or misses it.
pub fn line_meets_plane(l: &Line, p: &Frame, tol: &Tolerances) -> Result<Point3> {
    check_finite(&[l.origin], &[])?;
    let ext = extent(&[l.origin, p.origin()], tol);
    let denom = l.direction.dot(*p.z());
    // `n . (o + t d - q) = 0`; the tilt decision leaves `n . d` non-zero, and only an exact
    // zero (a tolerance of 0) has no value to divide by.
    if tilt_within(denom, ext, tol) || denom == 0.0 {
        return Err(DatumError::LineParallelToPlane);
    }
    let t = (p.origin() - l.origin).dot(*p.z()) / denom;
    Ok(l.origin + *l.direction * t)
}

/// The midpoint of the closest points of two lines, and their gap (the distance between
/// those points), in the world frame. The gap lets the caller decide whether the lines meet.
///
/// # Errors
///
/// [`DatumError::ParallelLines`] when the directions are parallel over the extent of the two
/// origins ([`extent`]): the lines have no one pair of closest points.
pub fn lines_closest(a: &Line, b: &Line, tol: &Tolerances) -> Result<(Point3, f64)> {
    check_finite(&[a.origin, b.origin], &[])?;
    let ext = extent(&[a.origin, b.origin], tol);
    if parallel(*a.direction, *b.direction, ext, tol) {
        return Err(DatumError::ParallelLines);
    }
    let (t1, t2) = line_line_closest_point(a.origin, *a.direction, b.origin, *b.direction)
        .ok_or(DatumError::ParallelLines)?;
    let pa = a.origin + *a.direction * t1;
    let pb = b.origin + *b.direction * t2;
    Ok((pa.midpoint(pb), pa.distance(pb)))
}

/// The plane through two edges, in the world frame. Its origin and x are `a`'s; its normal
/// is `a × b` (unit), or `a × (b.origin - a.origin)` for parallel edges.
///
/// Parallel edges (over the extent of the two origins, [`extent`]) span a plane only when
/// they are distinct lines. Otherwise the edges must meet: their gap ([`lines_closest`]) is
/// within `tol.linear`.
///
/// # Errors
///
/// [`DatumError::CollinearPoints`] when parallel edges are one line;
/// [`DatumError::NotCoplanar`] when the edges are skew.
pub fn plane_through_lines(a: &Line, b: &Line, tol: &Tolerances) -> Result<Frame> {
    check_finite(&[a.origin, b.origin], &[])?;
    let ext = extent(&[a.origin, b.origin], tol);
    let normal = if parallel(*a.direction, *b.direction, ext, tol) {
        if off_line(a.origin, *a.direction, b.origin)? <= tol.linear.mm() {
            return Err(DatumError::CollinearPoints);
        }
        a.direction.cross(b.origin - a.origin)
    } else {
        let (_, gap) = lines_closest(a, b, tol)?;
        if gap > tol.linear.mm() {
            return Err(DatumError::NotCoplanar);
        }
        a.direction.cross(*b.direction)
    };
    frame(a.origin, unit_or_no_direction(normal)?, a.direction)
}

/// The plane through three points, in the world frame: origin `a`, x along `b - a`, normal
/// `(b - a) × (c - a)`, right-handed in the order a, b, c.
///
/// # Errors
///
/// [`DatumError::CoincidentPoints`] when two points are within `tol.linear`;
/// [`DatumError::CollinearPoints`] when `c` is within `tol.linear` of the line through `a`
/// and `b`.
pub fn plane_through_points(a: Point3, b: Point3, c: Point3, tol: &Tolerances) -> Result<Frame> {
    check_finite(&[a, b, c], &[])?;
    let linear = tol.linear.mm();
    if a.distance(b) <= linear || b.distance(c) <= linear || a.distance(c) <= linear {
        return Err(DatumError::CoincidentPoints);
    }
    let ab = b - a;
    if off_line(a, ab, c)? <= linear {
        return Err(DatumError::CollinearPoints);
    }
    frame(
        a,
        unit_or_no_direction(ab.cross(c - a))?,
        unit_or_no_direction(ab)?,
    )
}

/// A plane fitted to three or more points, and how far they lie from it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FittedPlane {
    /// The fitted plane's frame: origin on the plane, `x` in the plane, `z` the normal.
    pub frame: Frame,
    /// The root mean square of the points' distances from the plane.
    pub rms: f64,
    /// The largest distance of any point from the plane.
    pub largest: f64,
}

/// Euclidean length of `v` without intermediate squaring overflow or underflow.
fn scaled_length(v: Vec3) -> f64 {
    let scale = v.x.abs().max(v.y.abs()).max(v.z.abs());
    if !scale.is_finite() {
        return f64::INFINITY;
    }
    if scale == 0.0 {
        return 0.0;
    }
    let sx = v.x / scale;
    let sy = v.y / scale;
    let sz = v.z / scale;
    scale * sqrt(sx * sx + sy * sy + sz * sz)
}

/// The plane nearest three or more points, in the world frame, and how far they lie from it.
///
/// For exactly three points this reduces to [`plane_through_points`] with its frame (origin at
/// the first point) and zero deviations. For four or more points it fits the least-squares
/// plane (normalized by the point cloud's spread so small and large extents solve accurately)
/// with origin at the points' centroid, and derives `x` and the normal's facing from the order
/// of the points projected into the plane so the whole frame turns rigidly with the points:
/// `x` runs from the first point towards the first projected point well separated from it, and
/// `z` faces the side from which the first projected point well off that line lies to its left.
/// When the smallest scatter eigenvalue is repeated (a symmetric 3-D point set with no unique
/// least-squares normal), the normal is selected within the tied minimum-eigenvalue subspace
/// from the ordered point directions so rigid equivariance still holds.
///
/// # Errors
///
/// [`DatumError::TooFewPoints`] for fewer than three points; [`DatumError::NotFinite`] for a
/// non-finite coordinate or tolerance (or negative tolerance); [`DatumError::CoincidentPoints`]
/// when two of three points coincide; [`DatumError::CollinearPoints`] when the points lie
/// within `tol.linear` of a point or a single line.
pub fn plane_nearest_points(points: &[Point3], tol: &Tolerances) -> Result<FittedPlane> {
    // Share of the largest separation that counts as well separated, chosen away from simple
    // fractions (1/2, 1/3) that regularly occur on grids so small noise does not flip axis
    // selection.
    const WELL_AWAY: f64 = 0.37;
    // Relative gap below which two scatter eigenvalues are treated as numerically tied,
    // matching the Jacobi eigensolver's off-diagonal convergence tolerance.
    const TIE_REL: f64 = 1e-12;

    let linear = tol.linear.mm();
    if !(linear.is_finite() && linear >= 0.0) {
        return Err(DatumError::NotFinite);
    }
    let [first, _, _, ..] = points else {
        return Err(DatumError::TooFewPoints);
    };
    if let [a, b, c] = points {
        return Ok(FittedPlane {
            frame: plane_through_points(*a, *b, *c, tol)?,
            rms: 0.0,
            largest: 0.0,
        });
    }
    check_finite(points, &[])?;

    // Compute the centroid relative to `first` to preserve precision far from the origin.
    // a count of points is exact in an f64 up to 2^53
    #[allow(clippy::cast_precision_loss)]
    let count = points.len() as f64;
    let mut mean_offset = Vec3::ZERO;
    for p in points {
        let diff = *p - *first;
        if !diff.is_finite() {
            return Err(DatumError::NotFinite);
        }
        mean_offset += diff * (1.0 / count);
    }
    let origin = *first + mean_offset;
    if !origin.is_finite() {
        return Err(DatumError::NotFinite);
    }

    // Center each point relative to `first` (avoiding cancellation at large coordinates) and
    // scale by the maximum radius using overflow/underflow-safe lengths so the scatter matrix
    // trace lies in [1, N] and all subsequent direction math operates on O(1) vectors.
    let mut max_radius = 0.0_f64;
    for p in points {
        let centered = (*p - *first) - mean_offset;
        let r = scaled_length(centered);
        if !r.is_finite() {
            return Err(DatumError::NotFinite);
        }
        max_radius = max_radius.max(r);
    }
    if max_radius <= linear {
        return Err(DatumError::CollinearPoints);
    }

    let mut qs = Vec::with_capacity(points.len());
    let mut m = Matrix::new(3, 3);
    for p in points {
        let centered = (*p - *first) - mean_offset;
        let u = Vec3::new(
            centered.x / max_radius,
            centered.y / max_radius,
            centered.z / max_radius,
        );
        if !u.is_finite() {
            return Err(DatumError::NotFinite);
        }
        qs.push(u);
        m.add_to(0, 0, u.x * u.x)
            .map_err(|_| DatumError::NotFinite)?;
        m.add_to(0, 1, u.x * u.y)
            .map_err(|_| DatumError::NotFinite)?;
        m.add_to(0, 2, u.x * u.z)
            .map_err(|_| DatumError::NotFinite)?;
        m.add_to(1, 1, u.y * u.y)
            .map_err(|_| DatumError::NotFinite)?;
        m.add_to(1, 2, u.y * u.z)
            .map_err(|_| DatumError::NotFinite)?;
        m.add_to(2, 2, u.z * u.z)
            .map_err(|_| DatumError::NotFinite)?;
    }
    m.set_at(1, 0, m.at(0, 1).map_err(|_| DatumError::NotFinite)?)
        .map_err(|_| DatumError::NotFinite)?;
    m.set_at(2, 0, m.at(0, 2).map_err(|_| DatumError::NotFinite)?)
        .map_err(|_| DatumError::NotFinite)?;
    m.set_at(2, 1, m.at(1, 2).map_err(|_| DatumError::NotFinite)?)
        .map_err(|_| DatumError::NotFinite)?;

    let (evals, evecs) = m
        .compute_3x3_eigen_vectors()
        .map_err(|_| DatumError::NotFinite)?;
    let q0 = qs.first().copied().ok_or(DatumError::TooFewPoints)?;

    let well_away = |of: &dyn Fn(Vec3) -> Vec3| -> Result<Vec3> {
        let longest = qs
            .iter()
            .map(|&q| scaled_length(of(q)))
            .fold(0.0_f64, f64::max);
        if !longest.is_finite() {
            return Err(DatumError::NotFinite);
        }
        if longest == 0.0 {
            return Err(DatumError::CollinearPoints);
        }
        qs.iter()
            .map(|&q| of(q))
            .find(|&v| scaled_length(v) >= WELL_AWAY * longest)
            .ok_or(DatumError::CollinearPoints)
    };

    // Select both the major axis (for the collinearity check) and the plane normal in a
    // rigidly equivariant way: unique eigenvectors stay untouched, while genuinely repeated
    // eigenspaces are broken deterministically from the ordered normalized points.
    let floor = 256.0 * f64::EPSILON * evals[2].max(1.0);
    let tie_02 = (TIE_REL * evals[2]).max(floor);
    let tie_01 = (TIE_REL * evals[1]).max(floor);
    let tie_12 = (TIE_REL * evals[2]).max(floor);

    let (major, n) = if evals[2] - evals[0] <= tie_02 {
        // 3-fold tie: every direction has identical scatter; derive both major and normal
        // from ordered points.
        let along3 = unit_or_no_direction(well_away(&|q| q - q0)?)?;
        let side3 = well_away(&|q| along3.as_vec().cross(q - q0))?;
        (along3, unit_or_no_direction(side3)?)
    } else if evals[1] - evals[0] <= tie_01 {
        // 2-fold minor tie: `evecs[2]` is unique, while every plane containing it has
        // identical RMS; pick a direction orthogonal to `major` from ordered points.
        let major = unit_or_no_direction(evecs[2])?;
        let major_vec = major.as_vec();
        let u = well_away(&|q| {
            let v = q - q0;
            v - major_vec * major_vec.dot(v)
        })?;
        (major, unit_or_no_direction(major_vec.cross(u))?)
    } else if evals[2] - evals[1] <= tie_12 {
        // 2-fold major tie: `evecs[0]` is unique, while every in-plane axis has identical
        // scatter; derive `major` in the plane from ordered points for equivariant collinearity.
        let n = unit_or_no_direction(evecs[0])?;
        let n_vec = n.as_vec();
        let along = well_away(&|q| {
            let v = q - q0;
            v - n_vec * n_vec.dot(v)
        })?;
        (unit_or_no_direction(along)?, n)
    } else {
        (
            unit_or_no_direction(evecs[2])?,
            unit_or_no_direction(evecs[0])?,
        )
    };

    // Points lying within `linear` of their major axis do not define a plane.
    let mut max_line_gap = 0.0_f64;
    for &q in &qs {
        let d = scaled_length(q.cross(*major)) * max_radius;
        if !d.is_finite() {
            return Err(DatumError::NotFinite);
        }
        max_line_gap = max_line_gap.max(d);
    }
    if max_line_gap <= linear {
        return Err(DatumError::CollinearPoints);
    }

    let n_vec = n.as_vec();
    let projected = |q: Vec3| {
        let v = q - q0;
        v - n_vec * n_vec.dot(v)
    };
    let along_unit = unit_or_no_direction(well_away(&projected)?)?;
    let side = well_away(&|q| along_unit.as_vec().cross(projected(q)))?;

    let normal = if n_vec.dot(side) < 0.0 { -n } else { n };
    let fitted = frame(origin, normal, along_unit)?;

    let mut largest = 0.0_f64;
    for p in points {
        let d = normal.dot((*p - *first) - mean_offset).abs();
        if !d.is_finite() {
            return Err(DatumError::NotFinite);
        }
        largest = largest.max(d);
    }
    let rms = if largest == 0.0 {
        0.0
    } else {
        let sum_sq: f64 = points
            .iter()
            .map(|p| {
                let scaled = normal.dot((*p - *first) - mean_offset) / largest;
                scaled * scaled
            })
            .sum();
        largest * sqrt(sum_sq / count)
    };
    if !rms.is_finite() {
        return Err(DatumError::NotFinite);
    }

    Ok(FittedPlane {
        frame: fitted,
        rms,
        largest,
    })
}

/// The plane through a line and a point, in the world frame: origin the line's origin, x
/// along the line, normal `direction × (p - origin)`, so the plane holds `p`.
///
/// # Errors
///
/// [`DatumError::PointOnAxis`] when `p` is within `tol.linear` of the line: every plane
/// through the line holds it.
pub fn plane_through_line_and_point(l: &Line, p: Point3, tol: &Tolerances) -> Result<Frame> {
    check_finite(&[l.origin, p], &[])?;
    if off_line(l.origin, *l.direction, p)? <= tol.linear.mm() {
        return Err(DatumError::PointOnAxis);
    }
    frame(
        l.origin,
        unit_or_no_direction(l.direction.cross(p - l.origin))?,
        l.direction,
    )
}

/// The plane midway between two planes, in the world frame.
///
/// Parallel planes (the tilt of their normals over the extent of their origins, [`extent`],
/// within `tol.linear`): the plane half way along `a`'s normal, with `a`'s frame. Coincident
/// planes give `a` itself. Planes that meet: the bisector through their line, with x along
/// the line. Two bisector planes pass through the line, with normals `na + nb` and
/// `na - nb`; the one taken has normal `na + s nb` (unit), `s` the sign of `na . nb` (-1 when
/// it is 0). It is the one that tends to the parallel midplane as the normals tend to each
/// other, so the result is continuous across the tilt that separates parallel from meeting
/// planes. Facing planes (`na . nb < 0`) give `na - nb`, which halves the angle between `na`
/// and `-nb`.
///
/// # Errors
///
/// As [`planes_meet`], for planes that meet.
pub fn midplane(a: &Frame, b: &Frame, tol: &Tolerances) -> Result<Frame> {
    let (na, nb) = (*a.z(), *b.z());
    let ext = extent(&[a.origin(), b.origin()], tol);
    if parallel(na, nb, ext, tol) {
        let h = (b.origin() - a.origin()).dot(na);
        return moved(a, a.origin() + na * (h * 0.5));
    }
    let l = planes_meet(a, b, tol)?;
    let s = if na.dot(nb) > 0.0 { 1.0 } else { -1.0 };
    frame(l.origin, unit_or_no_direction(na + nb * s)?, l.direction)
}

/// The plane through a line square to a plane, in the world frame: origin the line's origin,
/// x along the line, normal `direction × p.normal` (unit).
///
/// # Errors
///
/// [`DatumError::LineSquareToPlane`] when the line's direction is parallel to the plane's
/// normal over the extent of the two origins ([`extent`]): every plane through the line is
/// square to `p`, so none is singled out.
pub fn plane_perpendicular_through_line(p: &Frame, l: &Line, tol: &Tolerances) -> Result<Frame> {
    check_finite(&[l.origin], &[])?;
    let ext = extent(&[l.origin, p.origin()], tol);
    if parallel(*l.direction, *p.z(), ext, tol) {
        return Err(DatumError::LineSquareToPlane);
    }
    frame(
        l.origin,
        unit_or_no_direction(l.direction.cross(*p.z()))?,
        l.direction,
    )
}

/// The plane square to a line, through a point, in the world frame: normal the line's
/// direction, origin `at`.
///
/// # Errors
///
/// As [`plane_from_normal`].
pub fn plane_square_to_line(l: &Line, at: Point3) -> Result<Frame> {
    plane_from_normal(at, *l.direction)
}

/// The plane `base` moved along its normal to hold `p`, its frame kept: origin
/// `o + n ((p - o) . n)` (the foot of `p` on the normal line through the base's origin), and
/// the base's normal and x.
///
/// # Errors
///
/// [`DatumError::NotFinite`] for a coordinate not finite.
pub fn plane_through_point(base: &Frame, p: Point3) -> Result<Frame> {
    check_finite(&[p], &[])?;
    let (o, n) = (base.origin(), *base.z());
    moved(base, o + n * (p - o).dot(n))
}

/// The plane turned by `angle` (radians, right-hand rule) about the line `axis`, in the
/// world frame. Its frame turns with it: the origin turns about the line, x and the normal
/// about its direction.
///
/// # Errors
///
/// [`DatumError::NotFinite`] for an angle or coordinate not finite.
pub fn plane_at_angle(p: &Frame, axis: &Line, angle: f64) -> Result<Frame> {
    if !angle.is_finite() {
        return Err(DatumError::NotFinite);
    }
    check_finite(&[axis.origin], &[])?;
    let d = *axis.direction;
    let turn = |v: Vec3| v.rotate_vec_about_axis(d, angle);
    let origin = axis.origin + turn(p.origin() - axis.origin);
    frame(
        origin,
        unit_or_no_direction(turn(*p.z()))?,
        unit_or_no_direction(turn(*p.x()))?,
    )
}

/// The sine of the angle to a plane's normal below which [`plane_onto_line`] takes a line as
/// square to the plane: nearer than that, which way the plane tilts would come from rounding
/// in the line's direction (the pin's `math::PLANE_ONTO_LINE_SQUARE_SIN`, #6297).
pub const PLANE_ONTO_LINE_SQUARE_SIN: f64 = 1e-6;

/// The plane `base` brought onto the line through `at` along `dir`, as a plane at an angle
/// through an axis starts from its base: tilted by the least turn that makes it parallel to
/// the line (about the axis square to both its normal and the line), then moved along its
/// normal until it holds the line. A plane already parallel to the line only moves, its axes
/// kept to the bit.
///
/// # Errors
///
/// [`DatumError::LineSquareToPlane`] for a line within [`PLANE_ONTO_LINE_SQUARE_SIN`] of the
/// normal, which no tilt makes the plane hold; [`DatumError::NotFinite`] for a coordinate not
/// finite.
pub fn plane_onto_line(base: &Frame, at: Point3, dir: UnitVec3) -> Result<Frame> {
    check_finite(&[at], &[])?;
    let (n, d) = (*base.z(), *dir);
    let along = n - d * d.dot(n);
    if along.length() <= PLANE_ONTO_LINE_SQUARE_SIN {
        return Err(DatumError::LineSquareToPlane);
    }
    let to = *unit_or_no_direction(along)?;
    let origin = base.origin() - to * to.dot(base.origin() - at);
    let k = n.cross(to);
    let (sin, cos) = (k.length(), n.dot(to));
    // the pin skipped turns of sine 1e-12 and below; only an exact zero (no turn) is skipped
    // here, and any other turn is made
    let Some(k) = k.normalized().filter(|_| sin > 0.0) else {
        return moved(base, origin);
    };
    let k = *k;
    let tilt = |v: Vec3| v * cos + k.cross(v) * sin + k * (k.dot(v) * (1.0 - cos));
    frame(
        origin,
        unit_or_no_direction(tilt(n))?,
        unit_or_no_direction(tilt(*base.x()))?,
    )
}

/// How many even steps [`path_directions`] first reads a path's direction at (the pin's
/// `geom::datum::PATH_STEPS`, #26950).
pub const PATH_STEPS: u32 = 16;
/// At most this many of a path's directions are read in all, however many steps are halved
/// (the pin's `PATH_READS_MAX`).
pub const PATH_READS_MAX: usize = 256;
/// A step narrower than this (of the path's length, 0 to 1) is not halved again: a corner
/// between two curves stays sharp however small the step round it (the pin's
/// `PATH_STEP_NARROWEST`).
pub const PATH_STEP_NARROWEST: f64 = 1e-6;
/// The cosine of the widest angle (60°) a wall's normal may make with a plane along a path's
/// normal, either way, and still decide which side the plane faces (the pin's `0.5` in
/// `plane_along_path`).
pub const PATH_WALL_COS: f64 = 0.5;

/// A path's unit directions at steps along it, in order, for [`plane_along_path`].
/// `direction_at(s)` gives the direction `s` (0 to 1) of the way along; a step where it gives
/// none, or one with no length, is left out. The path is read at [`PATH_STEPS`] even steps,
/// and each step again at its middle; a step that turns a right angle or more on either side
/// of its middle is halved until neither does (or it is [`PATH_STEP_NARROWEST`] wide, or
/// [`PATH_READS_MAX`] reads are made), so no step's turn reads the wrong way round. It decides
/// by the signs of directions' dot products only, so it needs no tolerance, and it calls
/// `direction_at` and nothing else.
pub fn path_directions(mut direction_at: impl FnMut(f64) -> Option<Vec3>) -> Vec<UnitVec3> {
    let mut read = |s: f64| {
        direction_at(s)
            .and_then(Vec3::length_and_unit)
            .map(|(_, unit)| (s, unit))
    };
    let even: Vec<(f64, UnitVec3)> = (0..=PATH_STEPS)
        .filter_map(|k| read(f64::from(k) / f64::from(PATH_STEPS)))
        .collect();
    let mut reads = PATH_STEPS as usize + 1;
    let mut directions: Vec<UnitVec3> = even.first().map(|&(_, d)| d).into_iter().collect();
    for (&start, &end) in even.iter().zip(even.iter().skip(1)) {
        // From `from`, reach each of `ahead` in turn (the last first): a sharp half is
        // reached through its own middle.
        let mut from = start;
        let mut ahead = vec![end];
        while let Some(&to) = ahead.last() {
            let middle = if reads < PATH_READS_MAX && to.0 - from.0 > PATH_STEP_NARROWEST {
                reads += 1;
                read(0.5 * (from.0 + to.0))
            } else {
                None
            };
            if let Some(m) = middle {
                if from.1.dot(*m.1) <= 0.0 || m.1.dot(*to.1) <= 0.0 {
                    ahead.push(m);
                    continue;
                }
                directions.push(m.1);
            }
            directions.push(to.1);
            from = to;
            ahead.pop();
        }
    }
    directions
}

/// The plane that lies along a path at `origin`, where the path runs along `tangent`: it
/// holds the tangent, its x axis, and stands square to the plane the path turns in.
/// `directions` are the path's unit directions at steps along it, in order
/// ([`path_directions`]).
///
/// The path's plane is square to the turns between neighbouring directions, each counted the
/// same way round as the widest, so a path that bends both ways (an S) has one too. The plane
/// faces out of the way the path turns in all: on a loop, out of the loop on every stretch, a
/// hollow one too; an open path that turns as much each way faces out of its first bend.
/// Where one of `walls` (the outward normals of the faces the path runs along at `origin`;
/// one not finite or of no length is left out) is within 60° ([`PATH_WALL_COS`]) of the
/// plane's normal either way, the plane faces the side the nearest such wall faces: out of
/// the material, on a hole's rim too. Whether the path turns at all, and whether the tangent
/// leaves its plane, are decided over the model's extent at `origin` ([`tilt_within`]).
///
/// # Errors
///
/// [`DatumError::NoDirection`] for a straight path, which turns in no plane, or a `tangent`
/// with no length; [`DatumError::LineSquareToPlane`] where the tangent is square to the
/// path's plane (a path that leaves its plane there); [`DatumError::NotFinite`] for a
/// coordinate of `origin` or `tangent` not finite.
pub fn plane_along_path(
    origin: Point3,
    tangent: Vec3,
    walls: &[Vec3],
    directions: &[UnitVec3],
    tol: &Tolerances,
) -> Result<Frame> {
    check_finite(&[origin], &[tangent])?;
    let tangent = unit_or_no_direction(tangent)?;
    let ext = extent(&[origin], tol);
    let turns: Vec<(Vec3, f64)> = directions
        .iter()
        .zip(directions.iter().skip(1))
        .map(|(a, b)| (a.cross(**b), a.dot(**b)))
        .collect();
    let widest = turns
        .iter()
        .map(|t| t.0)
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .unwrap_or(Vec3::ZERO);
    let spanned = turns.iter().fold(Vec3::ZERO, |sum, (c, _)| {
        if c.dot(widest) < 0.0 {
            sum - *c
        } else {
            sum + *c
        }
    });
    if tilt_within(spanned.length(), ext, tol) {
        return Err(DatumError::NoDirection);
    }
    let axis = unit_or_no_direction(spanned)?;
    // The path turns anticlockwise in all about the axis it keeps; a path that turns as much
    // each way, about its first bend.
    let angles: Vec<f64> = turns
        .iter()
        .map(|(c, cos)| fmath::atan2(c.dot(*axis), *cos))
        .collect();
    let total: f64 = angles.iter().sum();
    let sense = if tilt_within(total, ext, tol) {
        angles
            .iter()
            .copied()
            .find(|a| !tilt_within(*a, ext, tol))
            .unwrap_or(1.0)
    } else {
        total
    };
    let up = if sense < 0.0 { -*axis } else { *axis };
    let out = tangent.cross(up);
    if tilt_within(out.length(), ext, tol) {
        return Err(DatumError::LineSquareToPlane);
    }
    let normal = unit_or_no_direction(out)?;
    let wall = walls
        .iter()
        .filter_map(|w| w.length_and_unit().map(|(_, unit)| unit.dot(*normal)))
        .filter(|cos| cos.abs() >= PATH_WALL_COS)
        .max_by(|a, b| a.abs().total_cmp(&b.abs()));
    let normal = match wall {
        Some(cos) if cos < 0.0 => -*normal,
        _ => *normal,
    };
    frame(origin, unit_or_no_direction(normal)?, tangent)
}

/// The centroid of points (their mean), in the world frame.
///
/// # Errors
///
/// [`DatumError::TooFewPoints`] for fewer than two points; [`DatumError::NotFinite`] for a
/// coordinate not finite.
pub fn centroid(points: &[Point3]) -> Result<Point3> {
    if points.len() < 2 {
        return Err(DatumError::TooFewPoints);
    }
    check_finite(points, &[])?;
    // a count of points is exact in an f64 up to 2^53
    #[allow(clippy::cast_precision_loss)]
    let count = points.len() as f64;
    let sum = points.iter().fold(Vec3::ZERO, |acc, p| acc + p.to_vec());
    Ok((sum * (1.0 / count)).to_point())
}

/// The index and distance of the point nearest `p`, in the world frame. Ties go to the
/// lowest index.
///
/// # Errors
///
/// [`DatumError::NoPoints`] for no points; [`DatumError::NotFinite`] for a coordinate not
/// finite.
pub fn nearest_point(points: &[Point3], p: Point3) -> Result<(usize, f64)> {
    if points.is_empty() {
        return Err(DatumError::NoPoints);
    }
    check_finite(points, &[])?;
    check_finite(&[p], &[])?;
    let mut best: Option<(usize, f64)> = None;
    for (i, q) in points.iter().enumerate() {
        let d = q.distance(p);
        if best.is_none_or(|(_, bd)| d < bd) {
            best = Some((i, d));
        }
    }
    best.ok_or(DatumError::NoPoints)
}

#[cfg(test)]
mod tests;
