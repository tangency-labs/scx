// Written for solidcorex. Apache-2.0.
// Ported from solidcore's app crate `crates/feature-mesh-fit/src/ops/scan_align.rs` and the
// `scan_frame` it calls (pin 08ddd4cd09, #14353), which have no upstream.
// Changes: a frame is `scx_num::frame::Frame` (unit, right-handed by construction: no
// determinant or orthogonality check is needed after it) and the motion an
// `scx_num::math::Affine` (its product composes motions; the pin's 4×4 column- and row-major
// arrays and `compose_column_major` are those); the pin's string refusals are one typed
// [`Align321Error`]. Results unchanged except for rounding.
//! The 3-2-1 datum alignment of measured points: a primary plane (fitted through at least
//! three points, or given), a secondary direction in it (from two points, or given, projected
//! into the plane), and an origin (projected onto the plane) make a right-handed frame, and
//! the rigid motion takes that frame onto a target frame.
//!
//! | solidcore (`scan_align`, `scan_frame`) | here |
//! |---|---|
//! | `solve_alignment` | [`align_321`] |
//! | `fit_plane` | [`fit_primary`] (on [`best_fit_plane`]) |
//! | `plane_from_origin_normal` | [`Primary::Given`] |
//! | `project_direction_onto_plane`, `project_points_direction_onto_plane` | [`Secondary`], private `in_plane` |
//! | `project_origin_onto_plane` | [`Aligned::origin`], [`Aligned::off_plane`] |
//! | `Frame3D::from_plane_direction_origin`, `build_frame` | [`source_frame`] |
//! | `rigid_alignment` | [`Aligned::motion`] |
//! | `Frame3D::world` | `Frame::WORLD` |
//! | `compose_column_major` | `Affine`'s product |
//!
//! A direction is an axis, not a length: an explicit direction is refused only when it has
//! no length or lies within `1e-5` (sine) of the plane's normal (the pin's
//! `MIN_IN_PLANE_SIN`), so a unit direction is taken at any tolerance. Two direction points
//! closer than the tolerance, or whose in-plane part is, are refused.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::{Affine, Point3, UnitVec3, Vec3};

use crate::geom::fit::{PointSetType, best_fit_plane};

/// The pin's default tolerance for planarity and direction points, in mm.
pub const DEFAULT_TOL: f64 = 1e-6;

/// The least sine between a direction and the plane's normal (the pin's
/// `MIN_IN_PLANE_SIN`).
pub const MIN_IN_PLANE_SIN: f64 = 1e-5;

/// The primary plane: fitted through measured points, or given.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Primary<'a> {
    /// Fit a least-squares plane through at least three points not on one line.
    Points(&'a [Point3]),
    /// A given plane through `origin` square to `normal` (any length but zero).
    Given {
        /// A point of the plane.
        origin: Point3,
        /// Its normal.
        normal: Vec3,
    },
}

/// The secondary direction, projected into the primary plane.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Secondary {
    /// From `from` to `to`.
    Points {
        /// The start.
        from: Point3,
        /// The end.
        to: Point3,
    },
    /// A given direction.
    Direction(Vec3),
}

/// The primary plane as fitted or given, with its residuals.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PrimaryFit {
    /// A point of the plane: the samples' centroid for a fitted plane.
    pub origin: Point3,
    /// Its unit normal.
    pub normal: UnitVec3,
    /// The number of samples (0 for a given plane).
    pub samples: usize,
    /// The root mean square of the samples' distances from the plane.
    pub rms: f64,
    /// The largest of them.
    pub max: f64,
    /// Whether the largest is within the tolerance.
    pub planar: bool,
}

/// A 3-2-1 alignment ([`align_321`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aligned {
    /// The primary plane.
    pub plane: PrimaryFit,
    /// The origin given, projected onto the plane: the source frame's origin.
    pub origin: Point3,
    /// The given origin's distance from the plane.
    pub off_plane: f64,
    /// The source frame: origin on the plane, z its normal (reversed when asked), x the
    /// secondary direction in it (reversed when asked), y = z × x.
    pub source: Frame,
    /// The rigid motion taking the source frame onto the target frame.
    pub motion: Affine,
}

/// Why an alignment has no answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Align321Error {
    /// The tolerance is not finite and positive.
    Tolerance,
    /// A coordinate is not finite, or the points of a fit are so far apart (about 1e153 mm) that
    /// the sum of the squares of their distances is not finite.
    NotFinite,
    /// Fewer than three points for the plane fit.
    TooFewPoints,
    /// The plane's points coincide or lie on one line.
    CollinearPoints,
    /// The given normal or direction has no length.
    NoDirection,
    /// The two direction points are closer than the tolerance.
    CoincidentPoints,
    /// The direction lies along the plane's normal: it has no part in the plane.
    AlongNormal,
}

impl Align321Error {
    /// [`ErrorKind::Refused`]: each is a question with no answer.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }
}

impl fmt::Display for Align321Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Tolerance => "the tolerance is not finite and positive",
            Self::NotFinite => "a coordinate is not finite",
            Self::TooFewPoints => "a plane fit needs at least three points",
            Self::CollinearPoints => "the plane's points coincide or lie on one line",
            Self::NoDirection => "a normal or direction has no length",
            Self::CoincidentPoints => "the direction points are closer than the tolerance",
            Self::AlongNormal => "the direction lies along the plane's normal",
        })
    }
}

impl std::error::Error for Align321Error {}

fn finite(v: [f64; 3]) -> bool {
    v.iter().all(|x| x.is_finite())
}

/// The least-squares plane through `points` (at least three, not on one line), its
/// residuals, and whether they are all within `tol`.
///
/// # Errors
///
/// [`Align321Error::Tolerance`], [`Align321Error::TooFewPoints`],
/// [`Align321Error::NotFinite`], [`Align321Error::CollinearPoints`].
pub fn fit_primary(points: &[Point3], tol: f64) -> Result<PrimaryFit, Align321Error> {
    if !(tol.is_finite() && tol > 0.0) {
        return Err(Align321Error::Tolerance);
    }
    if points.len() < 3 {
        return Err(Align321Error::TooFewPoints);
    }
    if !points.iter().all(|p| finite([p.x, p.y, p.z])) {
        return Err(Align321Error::NotFinite);
    }
    let fit = best_fit_plane(points, tol).map_err(|_| Align321Error::NotFinite)?;
    // This sum is the trace of the fit's matrix, so no eigenvalue of the matrix and no sum of
    // squares below is larger. Where it overflows, the fit can give a wrong normal.
    let spread: f64 = points.iter().map(|p| p.distance_squared(fit.point)).sum();
    if !spread.is_finite() {
        return Err(Align321Error::NotFinite);
    }
    let (PointSetType::Planar | PointSetType::Scattered, Some(normal)) =
        (fit.set_type, fit.direction)
    else {
        return Err(Align321Error::CollinearPoints);
    };
    let mut sum = 0.0_f64;
    let mut max = 0.0_f64;
    for &p in points {
        let d = normal.dot(p - fit.point).abs();
        sum += d * d;
        max = max.max(d);
    }
    let rms = (sum / points.len() as f64).sqrt();
    Ok(PrimaryFit {
        origin: fit.point,
        normal,
        samples: points.len(),
        rms,
        max,
        planar: max <= tol,
    })
}

/// The unit part of `d` square to `n`, `d` being `length` long; refused when `d` is no
/// longer than `least` or its in-plane part is, or lies within [`MIN_IN_PLANE_SIN`] of `n`.
fn in_plane(d: Vec3, n: UnitVec3, least: f64) -> Result<UnitVec3, Align321Error> {
    let length = d.length();
    let part = d - n.as_vec() * d.dot(n.as_vec());
    let along = part.length();
    if !(along.is_finite() && along > least && along / length > MIN_IN_PLANE_SIN) {
        return Err(Align321Error::AlongNormal);
    }
    part.normalized().ok_or(Align321Error::AlongNormal)
}

/// The source frame of the 3-2-1 datums: origin `origin` projected onto `plane`, z its
/// normal, x the secondary direction projected into it, reversed as `flip` says (normal,
/// direction), y = z × x; with the projected origin's distance from the plane.
///
/// # Errors
///
/// As [`align_321`] for the direction and origin.
pub fn source_frame(
    plane: &PrimaryFit,
    secondary: Secondary,
    origin: Point3,
    flip: [bool; 2],
    tol: f64,
) -> Result<(Frame, f64), Align321Error> {
    if !(tol.is_finite() && tol > 0.0) {
        return Err(Align321Error::Tolerance);
    }
    if !finite([origin.x, origin.y, origin.z]) {
        return Err(Align321Error::NotFinite);
    }
    let n = plane.normal;
    let x = match secondary {
        Secondary::Points { from, to } => {
            if !(finite([from.x, from.y, from.z]) && finite([to.x, to.y, to.z])) {
                return Err(Align321Error::NotFinite);
            }
            let d = to - from;
            if d.length() <= tol {
                return Err(Align321Error::CoincidentPoints);
            }
            in_plane(d, n, tol)?
        }
        Secondary::Direction(d) => {
            if !finite([d.x, d.y, d.z]) {
                return Err(Align321Error::NotFinite);
            }
            if d.length() <= 1e-12 {
                return Err(Align321Error::NoDirection);
            }
            in_plane(d, n, 1e-12)?
        }
    };
    let signed = (origin - plane.origin).dot(n.as_vec());
    let on = origin - n.as_vec() * signed;
    let z = if flip[0] { -n } else { n };
    let x = if flip[1] { -x } else { x };
    let frame = Frame::new(on, z.as_vec(), x.as_vec()).ok_or(Align321Error::AlongNormal)?;
    Ok((frame, signed.abs()))
}

/// The rigid motion taking frame `from` onto frame `to`: `to`'s map from its coordinates
/// after `from`'s map into its own.
#[must_use]
pub fn frame_motion(from: &Frame, to: &Frame) -> Affine {
    let (sx, sy, sz) = (from.x().as_vec(), from.y().as_vec(), from.z().as_vec());
    let o = from.origin();
    let ov = Vec3::new(o.x, o.y, o.z);
    let into = Affine::from_axes(
        Vec3::new(sx.x, sy.x, sz.x),
        Vec3::new(sx.y, sy.y, sz.y),
        Vec3::new(sx.z, sy.z, sz.z),
        Point3::new(-sx.dot(ov), -sy.dot(ov), -sz.dot(ov)),
    );
    to.to_affine() * into
}

/// The 3-2-1 alignment (the pin's `solve_alignment`): the primary plane `primary`, the
/// secondary direction `secondary` projected into it and `origin` projected onto it make the
/// source frame ([`source_frame`], reversed as `flip` says: normal, direction), and the
/// motion takes it onto `target`. `tol` is the planarity tolerance of a fitted plane and the
/// least distance between direction points.
///
/// # Errors
///
/// [`Align321Error::Tolerance`] for a tolerance not finite and positive;
/// [`Align321Error::NotFinite`]; [`Align321Error::TooFewPoints`] and
/// [`Align321Error::CollinearPoints`] for the fit; [`Align321Error::NoDirection`] for a given
/// normal or direction of no length; [`Align321Error::CoincidentPoints`] for direction points
/// within `tol`; [`Align321Error::AlongNormal`] for a direction along the normal.
pub fn align_321(
    primary: Primary<'_>,
    secondary: Secondary,
    origin: Point3,
    flip: [bool; 2],
    target: &Frame,
    tol: f64,
) -> Result<Aligned, Align321Error> {
    if !(tol.is_finite() && tol > 0.0) {
        return Err(Align321Error::Tolerance);
    }
    let plane = match primary {
        Primary::Points(points) => fit_primary(points, tol)?,
        Primary::Given { origin, normal } => {
            if !(finite([origin.x, origin.y, origin.z]) && finite([normal.x, normal.y, normal.z])) {
                return Err(Align321Error::NotFinite);
            }
            PrimaryFit {
                origin,
                normal: normal.normalized().ok_or(Align321Error::NoDirection)?,
                samples: 0,
                rms: 0.0,
                max: 0.0,
                planar: true,
            }
        }
    };
    let (source, off_plane) = source_frame(&plane, secondary, origin, flip, tol)?;
    Ok(Aligned {
        plane,
        origin: source.origin(),
        off_plane,
        source,
        motion: frame_motion(&source, target),
    })
}

#[cfg(test)]
mod tests;
