// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-kernel/src/geom/datum.rs` (pin
// 08ddd4cd09, #23716), which has no upstream: SMLib has no datum constructions.
// Changes: a plane with a frame is `scx_num::frame::Frame` (origin, x, normal `z`, y = z × x:
// the pin's `Plane { origin, normal, x }` with `y = normal × x`); a line is [`Line`] with a
// `UnitVec3` direction; the pin's `DatumFailure` and its `invalid_input` refusals are one
// typed [`DatumError`]; the three-plane point is `plane::common_point`, shared
// with `intersect_three_planes`. Results unchanged except for rounding: a frame's x axis is made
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
//!
//! Not in the pin: a direction that `f64` cannot tell is refused. Two unit directions whose
//! cross product is not longer than its own rounding are not parallel for that: the tilt may
//! still leave the tolerance band, so a construction for parallel inputs asks the tolerance
//! alone. Points and axes as the caller gave them are read exactly, and refused only where one
//! of them is on the line of the others but for its own rounding.

use core::fmt;

use scx_num::certified::gamma;
use scx_num::eft::two_sum;
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Point3;
use scx_num::rational::scale_by_pow2;
use scx_num::tol::SmallTopoType;
use scx_num::vector3d::{UnitVec3, Vec3, sqrt};
use scx_num::{Length, Resolution};

use super::line::{line_line_closest_point, line_point_distance};
use super::plane::common_point;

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
/// The axes can have any length and any angle between them. They are refused as parallel when
/// one of them is a multiple of the other, exactly or with each coordinate rounded to `f64` by
/// less than half a unit in the last place: the side it lies on is then only that rounding. Such
/// axes are at most `2^-53` rad apart. This rule and this angle hold for coordinates that are 0
/// or normal numbers. All other axes give the normal of the axes as given, to 1e-6 rad: at a
/// small angle `x × y` is read exactly. The rounding of the caller's own coordinates turns it
/// further, by that rounding over the angle.
///
/// # Errors
///
/// [`DatumError::NoDirection`] when `x` or `y` has no length, or the axes are parallel;
/// [`DatumError::NotFinite`] for a coordinate not finite.
pub fn plane_from_axes(origin: Point3, x: Vec3, y: Vec3) -> Result<Frame> {
    check_finite(&[origin], &[x, y])?;
    let unit = unit_or_no_direction(x)?;
    let normal = match clear_cross(*unit, y, MADE_UNIT + CROSS, LEAST_OF_UNIT) {
        Some(cross) => cross,
        None => turn(Point3::ORIGIN, x.to_point(), y.to_point()).ok_or(DatumError::NoDirection)?,
    };
    frame(origin, unit_or_no_direction(normal)?, unit)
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
/// The vectors can have any length. `x` lies along the normal as two axes are parallel in
/// [`plane_from_axes`]; every other `x` gives an axis as near to the true one as the normal is
/// there.
///
/// # Errors
///
/// [`DatumError::NoDirection`] when `normal` or `x` has no length or `x` lies along the normal;
/// [`DatumError::NotFinite`] for a coordinate not finite.
pub fn plane_new(origin: Point3, normal: Vec3, x: Vec3) -> Result<Frame> {
    check_finite(&[origin], &[normal, x])?;
    let unit = unit_or_no_direction(normal)?;
    // `normal × x` is as long as the part of `x` square to the normal. Where that is clear of
    // rounding the part is too: the rounding of `normal · x` moves it along the normal, and
    // `frame` removes that. Else the part is `(normal × x) × normal`, from the exact product.
    let across = if clear_cross(*unit, x, MADE_UNIT + CROSS, LEAST_OF_UNIT).is_some() {
        let x = mid_range(x).ok_or(DatumError::NoDirection)?;
        x - *unit * unit.dot(x)
    } else {
        turn(Point3::ORIGIN, normal.to_point(), x.to_point())
            .ok_or(DatumError::NoDirection)?
            .cross(*unit)
    };
    frame(origin, unit, unit_or_no_direction(across)?)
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

/// The roundings of a coordinate of a vector that [`Vec3::length_and_unit`] makes unit: the
/// division by the largest coordinate and the division by the length. The rounding of the length
/// itself is the same factor for each coordinate, so it does not turn the vector.
const MADE_UNIT: usize = 2;
/// The roundings of a coordinate of a [`UnitVec3`] that a line or a frame holds: [`MADE_UNIT`],
/// and the division when [`Frame::new`] makes it unit again.
const HELD_UNIT: usize = MADE_UNIT + 1;
/// The rounding of a coordinate of the difference of two points.
const DIFFERENCE: usize = 1;
/// The roundings of a cross product: the product, the difference of the products, and one for
/// the rounding of the bound and of the lengths in [`crossed`].
///
/// The two products of a coordinate are nearly equal when the vectors are nearly parallel. Their
/// difference is then exact, and its rounding pays for one rounding of the vector as given. Thus
/// a vector and its multiple rounded to `f64` are parallel.
const CROSS: usize = 3;

/// What [`cross_rounding`] adds for numbers below the normal range, whose rounding is absolute:
/// half of the least `f64` for a coordinate of a vector as given, brought to [`mid_range`], or a
/// product. The other factor, below `2^501`, multiplies it, so for the four factors and the
/// products of a coordinate it is below `2^503` of them, and in the length below `2^504`.
const LEAST: f64 = f64::from_bits((1023 + 504 - 1074) << 52);
/// [`LEAST`] where a factor is a unit vector: the same rounding was made before [`mid_range`]
/// scaled it by up to `2^501`, up to three times ([`HELD_UNIT`]), so a coordinate can be all
/// lost. Below `2^(503 + 501 + 2)` of the least `f64`.
const LEAST_OF_UNIT: f64 = f64::from_bits((1023 + 1006 - 1074) << 52);

/// The most that the rounding moves `u × v`, as a length. `roundings` is the count for one
/// product: those of its two factors and [`CROSS`]; `least` is [`LEAST`] or [`LEAST_OF_UNIT`].
///
/// A coordinate of the cross product is `a b - c d`. Each of the two products has a relative
/// error of at most `gamma(roundings)` ([`gamma`]), so the coordinate is off by at most
/// `gamma(roundings) (|a b| + |c d|)`. The length of these three sums is at most
/// `2 / sqrt(3) |u| |v|`. The vectors have coordinates below `2^501`
/// ([`mid_range`]).
fn cross_rounding(u: Vec3, v: Vec3, roundings: usize, least: f64) -> f64 {
    let [a, b] = [u, v].map(|w| w.map(f64::abs));
    let sums = Vec3::new(
        a.y * b.z + a.z * b.y,
        a.z * b.x + a.x * b.z,
        a.x * b.y + a.y * b.x,
    );
    length_at_any_size(sums) * gamma(roundings) + least
}

/// `u × v` of two unit vectors times a power of two, or `None` when it is not longer than its own rounding
/// ([`cross_rounding`], which gives the count `roundings`): the vectors are then parallel as far
/// as `f64` can tell, and the direction of the product is only rounding. This is no tolerance:
/// it does not depend on the lengths of the vectors.
fn crossed(u: Vec3, v: Vec3, roundings: usize) -> Option<Vec3> {
    let (u, v) = (mid_range(u)?, mid_range(v)?);
    let cross = u.cross(v);
    (length_at_any_size(cross) > cross_rounding(u, v, roundings, LEAST_OF_UNIT)).then_some(cross)
}

/// `v` times the power of two that brings its largest coordinate below `2^501` and, for a normal
/// number, to at least `2^500`: no product of two such vectors overflows, and none falls below
/// the normal range but for coordinates some `2^1500` apart. The scale is exact but for a
/// coordinate that falls below the normal range. `None` for the zero vector.
fn mid_range(v: Vec3) -> Option<Vec3> {
    let largest = v.max_dimension();
    let exponent = i64::from((largest.to_bits() >> 52) as u32) - 1023 - 500;
    (largest > 0.0).then(|| v.map(|c| scale_by_pow2(c, -exponent)))
}

/// The length of `v`, also where its square is below the range of `f64`.
fn length_at_any_size(v: Vec3) -> f64 {
    v.length_and_unit().map_or(0.0, |(length, _)| length)
}

/// `u × v` times a power of two where its rounding ([`cross_rounding`]) turns it by less than
/// [`CLEAR`], else `None`: it is then to be read exactly ([`turn`]). `least` as there.
fn clear_cross(u: Vec3, v: Vec3, roundings: usize, least: f64) -> Option<Vec3> {
    let (u, v) = (mid_range(u)?, mid_range(v)?);
    let cross = u.cross(v);
    (length_at_any_size(cross) * CLEAR > cross_rounding(u, v, roundings, least)).then_some(cross)
}

/// The sine of the angle that rounding may turn a cross product by before it is read exactly.
const CLEAR: f64 = 1.0 / (1u64 << 20) as f64;

/// Three exact coordinates.
type Exact = [Expansion; 3];

/// How far below and above a coordinate its value may have been before it was rounded to `f64`:
/// half the way to the next number. A zero is exact.
fn half_gaps(c: f64) -> [Expansion; 2] {
    let half = |next: f64| {
        let gap = Expansion::of(next).sub(&Expansion::of(c));
        size(&gap).mul(&Expansion::of(0.5))
    };
    match (c.next_down(), c.next_up()) {
        _ if c == 0.0 => Default::default(),
        // the last number has the gap of its other side
        (below, above) if !above.is_finite() => [half(below), half(below)],
        (below, above) if !below.is_finite() => [half(above), half(above)],
        (below, above) => [half(below), half(above)],
    }
}

/// `|x|`.
fn size(x: &Expansion) -> Expansion {
    if x.sign() < 0 { x.neg() } else { x.clone() }
}

/// `b - a`, exactly.
fn difference(a: Point3, b: Point3) -> Exact {
    let ([ax, ay, az], [bx, by, bz]) = (a.to_array(), b.to_array());
    [
        Expansion::difference(bx, ax),
        Expansion::difference(by, ay),
        Expansion::difference(bz, az),
    ]
}

/// Whether no multiple of `u` is `w`, with each coordinate of `w` anywhere from its first
/// `slack` below it to its second above it. The multiples that give a coordinate are an
/// interval, and two of the three intervals must be apart. Two that only touch are apart.
fn off_multiples(u: &Exact, w: &Exact, slack: &[[Expansion; 2]; 3]) -> bool {
    // each coordinate with `u` at least 0: its `u`, its `w` and the slack below and above
    let axes = [0, 1, 2].map(|i| {
        let (Some(u), Some(w), Some([below, above])) = (u.get(i), w.get(i), slack.get(i)) else {
            return Default::default();
        };
        if u.sign() < 0 {
            (u.neg(), w.neg(), above.clone(), below.clone())
        } else {
            (u.clone(), w.clone(), below.clone(), above.clone())
        }
    });
    let apart = |i: usize, j: usize| {
        let (Some((ui, wi, below, _)), Some((uj, wj, _, above))) = (axes.get(i), axes.get(j))
        else {
            return false;
        };
        let gap = wi.mul(uj).sub(&wj.mul(ui));
        gap.sign() > 0 && gap.sub(&below.mul(uj).add(&above.mul(ui))).sign() >= 0
    };
    [(0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1)]
        .iter()
        .any(|&(i, j)| apart(i, j))
}

/// The direction of `u × w`, read once from the exact product: its largest coordinate is made
/// 1 or -1. `None` when the product is zero.
fn exact_cross(u: &Exact, w: &Exact) -> Option<Vec3> {
    let ([ux, uy, uz], [wx, wy, wz]) = (u, w);
    let minor =
        |a: &Expansion, b: &Expansion, c: &Expansion, d: &Expansion| a.mul(b).sub(&c.mul(d));
    let cross = [
        minor(uy, wz, uz, wy),
        minor(uz, wx, ux, wz),
        minor(ux, wy, uy, wx),
    ];
    let largest = cross
        .iter()
        .map(size)
        .reduce(|a, b| if b.sub(&a).sign() > 0 { b } else { a })?;
    (largest.sign() > 0).then(|| Vec3::from_array(cross.map(|c| c.quotient(&largest))))
}

/// The direction of `(b - a) × (c - a)` for the points as given, to a few units in the last
/// place at any angle. `None` when they are on one line, or when one of them is on the line of
/// the other two but for the rounding of its coordinates to `f64`: the direction is then only
/// that rounding. This is no tolerance: it does not depend on the distances.
fn turn(a: Point3, b: Point3, c: Point3) -> Option<Vec3> {
    let off = |p: Point3, q: Point3, r: Point3| {
        let slack = r.to_array().map(half_gaps);
        off_multiples(&difference(p, q), &difference(p, r), &slack)
    };
    if !(off(a, b, c) && off(a, c, b) && off(b, c, a)) {
        return None;
    }
    exact_cross(&difference(a, b), &difference(a, c))
}

/// The direction of `direction × (p - origin)`, `direction` a unit vector that holds the
/// rounding of [`HELD_UNIT`] and of [`LEAST_OF_UNIT`]. `None` when `p` is on the line but for that
/// rounding and that of its own coordinates. Where [`clear_cross`] gives the product, the second
/// is not tested: `p` then counts as given.
fn turn_off_line(origin: Point3, direction: Vec3, p: Point3) -> Option<Vec3> {
    if let Some(cross) = clear_cross(
        direction,
        p - origin,
        HELD_UNIT + DIFFERENCE + CROSS,
        LEAST_OF_UNIT,
    ) {
        return Some(cross);
    }
    let (u, w) = (
        direction.to_array().map(Expansion::of),
        difference(origin, p),
    );
    let unit = Expansion::of(gamma(HELD_UNIT));
    // and what the unit vector lost below the normal range, times the distance along it
    let least = w
        .iter()
        .fold(Expansion::of(0.0), |sum, w| sum.add(&size(w)));
    let least = least.mul(&Expansion::of(4.0 * f64::from_bits(1)));
    let mut slack = p.to_array().map(half_gaps);
    for (gaps, w) in slack.iter_mut().zip(&w) {
        let turned = size(w).mul(&unit).add(&least);
        *gaps = gaps.each_ref().map(|gap| gap.add(&turned));
    }
    if off_multiples(&u, &w, &slack) {
        exact_cross(&u, &w)
    } else {
        None
    }
}

/// Whether two unit directions are parallel over `ext`: [`tilt_within`] of their cross product.
/// Only this licenses what is built for parallel inputs.
fn parallel(u: Vec3, v: Vec3, ext: f64, tol: &Tolerances) -> bool {
    tilt_within(u.cross(v).length(), ext, tol)
}

/// Whether two unit directions span no plane that can be told: they are [`parallel`], or their
/// cross product is not longer than its own rounding ([`crossed`]). The second is no answer
/// that they are parallel: where the tolerance over `ext` is finer than `f64` holds a
/// direction, it only refuses.
fn spans_nothing(u: Vec3, v: Vec3, ext: f64, tol: &Tolerances) -> bool {
    parallel(u, v, ext, tol) || crossed(u, v, 2 * HELD_UNIT + CROSS).is_none()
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
    if spans_nothing(*a.z(), *b.z(), ext, tol) {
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

/// The point common to three planes `n_i . (x - o_i) = 0` ([`common_point`]). The caller has
/// decided from the tolerances that the normals are independent; `None` only when the
/// determinant is exactly 0 or not finite, or the point is not finite.
fn three_plane_point(planes: [(Point3, Vec3); 3]) -> Option<Point3> {
    let [(_, n1), (_, n2), (_, n3)] = planes;
    let det = n1.triple_product(n2, n3);
    if det == 0.0 || !det.is_finite() {
        return None;
    }
    common_point(planes, det)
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
        .any(|(p, q)| spans_nothing(*p.z(), *q.z(), ext, tol));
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
    if spans_nothing(*a.direction, *b.direction, ext, tol) {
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
/// [`DatumError::NotCoplanar`] when the edges are skew; [`DatumError::ParallelLines`] when they
/// are not parallel over the extent but too near it for `f64` to tell where they meet.
pub fn plane_through_lines(a: &Line, b: &Line, tol: &Tolerances) -> Result<Frame> {
    check_finite(&[a.origin, b.origin], &[])?;
    let ext = extent(&[a.origin, b.origin], tol);
    let normal = if parallel(*a.direction, *b.direction, ext, tol) {
        if off_line(a.origin, *a.direction, b.origin)? <= tol.linear.mm() {
            return Err(DatumError::CollinearPoints);
        }
        // far along the line, the rounding of the distance can be more than the tolerance
        turn_off_line(a.origin, *a.direction, b.origin).ok_or(DatumError::CollinearPoints)?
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
/// [`DatumError::NotFinite`] for a coordinate not finite. [`DatumError::CoincidentPoints`] when
/// two points are within `tol.linear`: for a tolerance of 0, also two that are not equal, where
/// [`Point3::distance`] rounds to 0 (less than about 1e-162 apart). [`DatumError::NoDirection`]
/// when `a` and `b` are more than `tol.linear` but less than 1e-12 apart, or when the calculation
/// of the distance of `c` from their line overflows. [`DatumError::CollinearPoints`] when `c` is
/// within `tol.linear` of the line through `a` and `b`.
///
/// [`DatumError::CollinearPoints`] too when one of the points is on the line of the other two but
/// for its own rounding, where the rounding of the cross product could turn the normal. That is
/// only where the sine of the angle at `a` is below about 7e-10, and only for a far smaller one
/// where the line is near a world axis.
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
    // far along the line, the rounding of the distance can be more than the tolerance
    let normal = match clear_cross(ab, c - a, 2 * DIFFERENCE + CROSS, LEAST) {
        Some(cross) => cross,
        None => turn(a, b, c).ok_or(DatumError::CollinearPoints)?,
    };
    frame(a, unit_or_no_direction(normal)?, unit_or_no_direction(ab)?)
}

/// A plane fitted to three or more points, and how far they lie from it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FittedPlane {
    /// The fitted plane's frame: origin on the plane, `x` in the plane, `z` the normal.
    pub frame: Frame,
    /// The root mean square of the points' distances from the plane of `frame`.
    pub rms: f64,
    /// The largest distance of any point from the plane of `frame`.
    pub largest: f64,
}

impl FittedPlane {
    /// `frame` with the distances of `points` from its own plane, as a caller measures them: the
    /// origin and the axes are rounded, which far from the world's origin moves the plane.
    fn measured(frame: Frame, points: &[Point3]) -> Result<Self> {
        let off = |p: &Point3| frame.z().dot(*p - frame.origin()).abs();
        let mut largest = 0.0_f64;
        for d in points.iter().map(off) {
            if !d.is_finite() {
                return Err(DatumError::NotFinite);
            }
            largest = largest.max(d);
        }
        let squares = if largest > 0.0 {
            let shares = points.iter().map(|p| off(p) / largest);
            sum_of(shares.map(|share| share * share))
        } else {
            0.0
        };
        let rms = largest * sqrt(squares / count_of(points));
        Ok(Self {
            frame,
            rms,
            largest,
        })
    }
}

/// How many points there are: exact up to 2^53.
#[allow(clippy::cast_precision_loss)]
fn count_of<T>(points: &[T]) -> f64 {
    points.len() as f64
}

/// Compensated sum. Accumulate each addition's residual in a second f64 and add that correction
/// once at the end. A plain sum of many terms drifts by more than the rounding of one: many copies
/// of a point then move the centroid off the line they lie on, and a set repeated is no longer as
/// wide one way as another.
fn sum_of(terms: impl Iterator<Item = f64>) -> f64 {
    let (sum, lost) = terms.fold((0.0, 0.0), |(sum, lost), term| {
        let (sum, error) = two_sum(sum, term);
        (sum, lost + error)
    });
    sum + lost
}

/// One of three square directions, and how far along it each point of a set lies.
struct Spread {
    direction: Vec3,
    along: Vec<f64>,
}

impl Spread {
    /// The root of the sum of the squares of `along`.
    fn size(&self) -> f64 {
        sqrt(sum_of(self.along.iter().map(|a| a * a)))
    }

    /// Turns the two directions in their plane until the points' places along them do not go
    /// together (their products sum to 0 but for rounding). Whether it had to.
    fn turn_apart(&mut self, other: &mut Self) -> bool {
        let here = sum_of(self.along.iter().map(|a| a * a));
        let there = sum_of(other.along.iter().map(|b| b * b));
        let both = sum_of(self.along.iter().zip(&other.along).map(|(a, b)| a * b));
        if both.abs() <= 4.0 * f64::EPSILON * sqrt(here) * sqrt(there) {
            return false;
        }
        let half = (there - here) / (2.0 * both);
        let tan = half.signum() / (half.abs() + sqrt(1.0 + half * half));
        let cos = 1.0 / sqrt(1.0 + tan * tan);
        let sin = cos * tan;
        for (a, b) in self.along.iter_mut().zip(&mut other.along) {
            (*a, *b) = (cos * *a - sin * *b, sin * *a + cos * *b);
        }
        (self.direction, other.direction) = (
            self.direction * cos - other.direction * sin,
            self.direction * sin + other.direction * cos,
        );
        true
    }
}

/// The square directions a set of points about their centroid is spread along, the least first,
/// each with its [`Spread::size`]: the eigenvectors of the scatter matrix and the roots of its
/// eigenvalues.
///
/// The points themselves are turned (the one-sided Jacobi method), not their scatter matrix.
/// That matrix holds the squares of the sizes, so of a set 1e8 times as long as it is wide it
/// holds no width.
fn spreads(points: &[Vec3]) -> [(f64, Vec3); 3] {
    /// The turns settle in some six rounds; past this only rounding is left.
    const ROUNDS_MAX: usize = 30;
    let spread = |direction: Vec3| Spread {
        direction,
        along: points.iter().map(|q| q.dot(direction)).collect(),
    };
    let (mut a, mut b, mut c) = (spread(Vec3::X), spread(Vec3::Y), spread(Vec3::Z));
    for _ in 0..ROUNDS_MAX {
        let turned = [
            a.turn_apart(&mut b),
            a.turn_apart(&mut c),
            b.turn_apart(&mut c),
        ];
        if turned == [false; 3] {
            break;
        }
    }
    let mut sizes = [a, b, c].map(|s| (s.size(), s.direction));
    sizes.sort_by(|(a, _), (b, _)| a.total_cmp(b));
    sizes
}

/// The first of `vectors` that is well away from zero: at least 0.37 of the longest. The share is
/// away from simple fractions (1/2, 1/3) that grids are full of, so a little noise does not
/// change which one it is. `None` where all are zero.
fn first_well_away(vectors: impl Iterator<Item = Vec3> + Clone) -> Option<Vec3> {
    const WELL_AWAY: f64 = 0.37;
    let longest = vectors.clone().map(Vec3::length).fold(0.0, f64::max);
    vectors
        .into_iter()
        .find(|v| longest > 0.0 && v.length() >= WELL_AWAY * longest)
}

/// The plane nearest three or more points, in the world frame, and how far they lie from it.
///
/// Three points give the frame of [`plane_through_points`] (origin at the first point). Four or
/// more give the least-squares plane, with its origin at their centroid. `x` and the side the
/// normal faces come from the order of the points, each moved square onto the plane, so the frame
/// turns and moves with the points: `x` runs from the first point towards the first one well away
/// from it, and the first one well off that line lies to its left as `z` faces the reader.
///
/// A point is well away when it is at least 0.37 times as far as the farthest. Where a small move
/// takes a point past that share, `x` jumps to another point and `z` can turn over; in another
/// order the points can give another `x` and the other side. A caller that keeps a frame while
/// its points move keeps its own `x` and side.
///
/// Some sets have no one nearest plane: of a cube's corners, or those of a long square bar, more
/// than one plane is as near. Where the coordinates cannot tell the planes apart, the order of the
/// points chooses among them too. A set only near to that has a nearest plane, but points moved a
/// little can turn it far.
///
/// `rms` and `largest` are distances from the plane of the frame given back. For three points, or
/// more on one plane, they are 0 but for rounding.
///
/// # Errors
///
/// [`DatumError::TooFewPoints`] for fewer than three points. [`DatumError::NotFinite`] for a
/// coordinate or tolerance not finite, or a tolerance below zero. For more than three points, also
/// when the offset of one from the first, or its distance from the plane, overflows. Three points
/// give the errors of [`plane_through_points`] too.
/// [`DatumError::CollinearPoints`] when more points all lie within `tol.linear` of the line nearest
/// them. More points are refused as well when they lie so near that line that no coordinate is off
/// it by some 64 times its rounding to `f64`: about 1e-8 mm for points 1e6 mm from the world's
/// origin. The side they lie on would be little more than that rounding. Where more than one line
/// is as near, the order of the points chooses the line, and so it can decide whether they are
/// refused: a unit cube's corners at a tolerance of 0.75 are refused in one order and not in
/// another.
pub fn plane_nearest_points(points: &[Point3], tol: &Tolerances) -> Result<FittedPlane> {
    /// How many times its rounding a coordinate must be off the line for a set to have a plane.
    const CLEAR_OF_ROUNDING: f64 = 64.0;
    /// How many times their rounding two sizes of a set may differ and count as one: a set that
    /// was turned and moved has been rounded more than once.
    const SAME_SIZE: f64 = 2.0;

    let linear = tol.linear.mm();
    if !(linear.is_finite() && linear >= 0.0) {
        return Err(DatumError::NotFinite);
    }
    let [first, _, _, ..] = points else {
        return Err(DatumError::TooFewPoints);
    };
    check_finite(points, &[])?;
    if let [a, b, c] = points {
        return FittedPlane::measured(plane_through_points(*a, *b, *c, tol)?, points);
    }

    // All below is from the first point, times a power of two: the largest differences stay near
    // unit size.
    let farthest = |of: &dyn Fn(&Point3) -> Vec3| {
        let sizes = points.iter().map(|p| of(p).max_dimension());
        sizes.fold(0.0, f64::max)
    };
    let reach = farthest(&|p| *p - *first);
    if !reach.is_finite() {
        return Err(DatumError::NotFinite);
    }
    if reach == 0.0 {
        return Err(DatumError::CollinearPoints);
    }
    let exponent = i64::from((reach.to_bits() >> 52) as u32) - 1023;
    let scaled = |c: f64| scale_by_pow2(c, -exponent);
    let from_first: Vec<Vec3> = points.iter().map(|p| (*p - *first).map(scaled)).collect();
    let sum = |of: fn(&Vec3) -> f64| sum_of(from_first.iter().map(of));
    let centre = Vec3::new(sum(|q| q.x), sum(|q| q.y), sum(|q| q.z)) * (1.0 / count_of(points));
    let centred: Vec<Vec3> = from_first.iter().map(|q| *q - centre).collect();
    // the most that rounding to `f64` moves a coordinate, by axis: a set far off along one axis
    // is as exact along the others as it was. A coordinate all points share is no part of the
    // differences. One they do not differs by a last bit at least, so its rounding is at most
    // some 2 when scaled, however far off it is; scaled first, it could pass the range of `f64`
    let rounding = |of: fn(Point3) -> f64| {
        let shared = points.iter().all(|p| of(*p) == of(*first));
        let sizes = points.iter().map(|p| of(*p).abs());
        let largest = if shared {
            0.0
        } else {
            sizes.fold(0.0, f64::max)
        };
        scaled(largest * f64::EPSILON) + f64::EPSILON + scaled(f64::from_bits(1))
    };
    let rounding = Vec3::new(rounding(|p| p.x), rounding(|p| p.y), rounding(|p| p.z));
    let rounding_along = |axis: Vec3| axis.map(f64::abs).dot(rounding);

    let [thin, middle, long] = spreads(&centred);
    // whether rounding may be all that two sizes differ by
    let same = |a: (f64, Vec3), b: (f64, Vec3)| {
        let rounding = rounding_along(a.1).max(rounding_along(b.1));
        (a.0 - b.0).abs() <= SAME_SIZE * rounding * sqrt(count_of(points))
    };
    // the part of each point, from the first, square to a direction
    let square_to = |axis: UnitVec3| {
        let flat = from_first.iter();
        flat.map(move |q| *q - *axis * axis.dot(*q))
    };
    // a direction is missing only where the points span no plane
    let unit = |v: Option<Vec3>| {
        let (_, unit) = v
            .and_then(Vec3::length_and_unit)
            .ok_or(DatumError::CollinearPoints)?;
        Ok(unit)
    };
    let (long, normal) = match (same(thin, middle), same(middle, long)) {
        // no direction is its own: the plane of the first points
        (true, true) => {
            let long = unit(first_well_away(from_first.iter().copied()))?;
            let across = unit(first_well_away(square_to(long)))?;
            (long, unit(Some(long.cross(*across)))?)
        }
        // every plane along the longest direction is as near
        (true, false) => {
            let long = unit(Some(long.1))?;
            let across = unit(first_well_away(square_to(long)))?;
            (long, unit(Some(long.cross(*across)))?)
        }
        // every line in the plane is as near
        (false, true) => {
            let normal = unit(Some(thin.1))?;
            (unit(first_well_away(square_to(normal)))?, normal)
        }
        (false, false) => (unit(Some(long.1))?, unit(Some(thin.1))?),
    };

    let off_line = || centred.iter().map(|q| *q - *long * long.dot(*q));
    let farthest_off = off_line().map(Vec3::length).fold(0.0, f64::max);
    // each coordinate of such a part holds its own rounding, and that along the line
    let clear = (rounding + long.map(f64::abs) * rounding_along(*long)) * CLEAR_OF_ROUNDING;
    let spans = off_line().any(|q| {
        let q = q.map(f64::abs);
        q.x > clear.x || q.y > clear.y || q.z > clear.z
    });
    if scale_by_pow2(farthest_off, exponent) <= linear || !spans {
        return Err(DatumError::CollinearPoints);
    }

    let x = unit(first_well_away(square_to(normal)))?;
    let side = first_well_away(square_to(normal).map(|q| x.cross(q)));
    let facing = normal.dot(side.ok_or(DatumError::CollinearPoints)?);
    let normal = if facing < 0.0 { -normal } else { normal };
    let origin = *first + centre.map(|c| scale_by_pow2(c, exponent));
    FittedPlane::measured(frame(origin, normal, x)?, points)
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
    // far along the line, the rounding of the distance can be more than the tolerance
    let normal = turn_off_line(l.origin, *l.direction, p).ok_or(DatumError::PointOnAxis)?;
    frame(l.origin, unit_or_no_direction(normal)?, l.direction)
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
/// and `-nb`. Where the planes are not parallel over the extent but so near it that rounding
/// moves their line, it is the same bisector, with its origin nearest the midpoint of theirs and x
/// from `a`'s. That is only for a sine below 1.21e-9, and only for a far smaller one where a normal
/// is near a world axis.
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
    let s = if na.dot(nb) > 0.0 { 1.0 } else { -1.0 };
    let normal = na + nb * s;
    if clear_cross(na, nb, 2 * HELD_UNIT + CROSS, LEAST_OF_UNIT).is_none() {
        // the line is far off and rounding moves it: the bisector as the points the same
        // distance from both, which asks for no line
        let mid = a.origin().midpoint(b.origin());
        let off = (a.origin() - mid).dot(na) + (b.origin() - mid).dot(nb) * s;
        let origin = mid + normal * (off / normal.length_squared());
        return frame(origin, unit_or_no_direction(normal)?, a.x());
    }
    let l = planes_meet(a, b, tol)?;
    frame(l.origin, unit_or_no_direction(normal)?, l.direction)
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
    if spans_nothing(*l.direction, *p.z(), ext, tol) {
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
    let turn = |v: Vec3| v.rotate_vec_about_axis(axis.direction, angle);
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
/// [`PATH_READS_MAX`] reads are made), so that a step's turn reads the right way round. A turn
/// above 180° can still read the wrong way: for example where the halving stops first, where
/// `direction_at` gives none at a middle, or where the path turns more than 270° between two
/// neighbouring reads. It decides by the signs of directions' dot products only, so it needs no
/// tolerance, and it calls `direction_at` and nothing else.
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
    // the turns of a straight path are only rounding, and so is their sum; equal directions in a
    // row are one direction, so a long straight part does not hide a small turn after it
    let rounding: f64 = directions
        .iter()
        .zip(directions.iter().skip(1))
        .filter(|(a, b)| a != b)
        .map(|(a, b)| cross_rounding(**a, **b, 2 * HELD_UNIT + CROSS, LEAST))
        .sum();
    if tilt_within(spanned.length(), ext, tol) || spanned.length() <= rounding {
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
    if spans_nothing(*tangent, up, ext, tol) {
        return Err(DatumError::LineSquareToPlane);
    }
    let out = tangent.cross(up);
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
