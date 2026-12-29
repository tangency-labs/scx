// Written for solidcorex. Apache-2.0.
//! The plane-to-plane core of projecting a sketch's geometry onto another sketch plane
//! (research 86 IN3; the pin's `curve::conic_projection`, which moved there from the
//! application's document layer and is not upstream).
//!
//! | scx                       | pin                                     |
//! |---------------------------|-----------------------------------------|
//! | [`PlaneRelation`], [`plane_relation`] | `PlaneRelation`, `plane_relation` |
//! | [`project_points`]        | `project_points`                        |
//! | [`projection_scale`]      | `projection_scale`                      |
//! | [`project_ellipse`]       | `project_ellipse`                       |
//! | [`line_or_point`]         | `line_or_point`                         |
//! | [`coalesce_linear`]       | `coalesce_linear`                       |
//! | [`circle_plane`]          | `circle_plane`                          |
//! | [`classify_control`]      | `classify_control`                      |
//! | [`classify_control_at_plane`] | `classify_control_at_plane`         |
//! | [`project_control`]       | `project_control_between`; ops `project_control` |
//! | [`project_beziers`]       | ops `project_beziers`                   |
//! | [`project_fit`]           | ops `project_fit`                       |
//! | [`one_arc_chain`]         | `one_arc_chain`                         |
//! | [`project_arcs`]          | `project_arcs`; ops `project_arcs` (the chain check first) |
//! | [`classify_pieces`]       | `classify_pieces`; ops `classify_pieces` (joints merged first) |
//! | [`SketchImage`]           | `Projection`                            |
//! | [`SketchPiece`]           | `PlanarPiece`                           |
//! | [`split_spline_at`]       | `split_planar_at`; ops `split_spline_at` |
//! | [`read_in_plane`]         | `spline_projection::project_curve` (`prism::read::planar_curves`); ops `project_curve` |
//! | [`has_parallel_projection`] | `spline_projection::has_parallel_projection` (`prism::read::parallel_curves`) |
//! | [`project_full_ellipse`]  | `spline_projection::full_ellipse_projection` |
//! | [`circle_edge`]           | `spline_projection::circle_projection` |
//! | [`end_tangent_circle`]    | `spline_projection::end_tangent_circle_projection` |
//! | [`cylinder_projection`]   | `spline_projection::cylinder_projection` (`prism::read::circular_boundary`) |
//! | [`project_edge_curve`]    | ops `projected_edge` and `projected_part` over a curve |
//! | [`sketch_cubic`]          | none: a rational spline of degree above 2 refitted as a cubic for the sketch (PF4655) |
//!
//! The native-edge reads ([`read_in_plane`], [`has_parallel_projection`], [`circle_edge`],
//! [`classify_pieces`], [`project_edge_curve`]) take the caller's work budget and stop: each
//! is the pin's plain form and its `*_within` form at once (PF1390; the pin's `NET_WORK`).
//!
//! The kernel and ops layers of the pin are one function each here (research 88 R10K2).
//! A control spline is a [`NurbsCurve`] (the pin's `PlanarSpline`), checked and bounded by
//! [`control_spline`](crate::control_spline). A projected arc piece that stays a conic is
//! [`SketchImage::Segment`] of a [`Seg2::Conic`] carrying the apex weight `w` (the pin's
//! `Conic` arm carries `rho = w / (1 + w)`).
//!
//! **Tolerances.** Unlike the rest of this crate these are the pin's fixed sketch
//! tolerances, kept as the pin's, each named: [`PARALLEL`] (`|a x b|` of the unit
//! normals), [`MIN_LENGTH`] (a line shorter than this is its point; an ellipse whose minor
//! radius is not above it is not an ellipse), [`COLLAPSE`] (a linear image with no
//! length), and the relative roundoff budgets `64 eps` and `128 eps`. They are the
//! application's sketch rules, not a modelling tolerance of the kernel.
//!
//! Differences from the pin, in scx idiom: frames are [`Frame`] (right-handed, so its `z`
//! is the pin's `x x y`; a pin frame that is not right-handed has no [`Frame`]); an image
//! is a [`SketchImage`]; an ellipse or control point past the sketch's limits is
//! [`SketchProjectionError::OutOfRange`]; a control spline refused is
//! [`SketchProjectionError::Control`].
//!
//! **Joints merged.** [`classify_pieces`] first takes out of a polynomial spline of degree 2
//! or more the copies of its interior knots it loses within `EFF_ZERO (1 + extent)` per copy
//! ([`NurbsCurve::remove_knot`], certified against the curve before each knot), its ends
//! kept bit for bit, as the pin's ops layer (`spline_projection::merge_planar_joints`): a
//! fillet rail stored a Hermite piece per station is one spline again.
//!
//! **Native edges.** An scx edge carries its exact curve, so of the pin's reading of a net
//! (`prism::read`) only what a sketch projection needs is here: a curve's exact NURBS form
//! ([`Curve::nurbs_form`]) moved into the plane, and the certificate that a rational curve or a
//! cylinder's boundary is a circular arc: the curve within `tol` of the circle
//! ([`scx_curve::certificate::on_circle`]) and its sweep proved
//! ([`scx_curve::certificate::arc_sweep`]: turning one way, each span inside a half plane
//! about the centre), within [`EDGE_WORK`] pieces.

use core::fmt;

use scx_curve::certificate::{Proof, arc_sweep, on_circle};
use scx_curve::{Circle, Curve, Ellipse, Foot, Inversion};
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::{EFF_ZERO, is_square_to_radius_2d, tangent_arc_centre_2d, unit_between_2d};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::Segment;
use crate::control_spline::{
    ControlError, check_control, fit_splines, linear_image, split_to_limit, uniform_spline,
};
use crate::spline::{Closure, MAX_SPLINE_POINTS};
use scx_profile::{MAX_BEZIER_DEGREE, Seg2};

/// Two unit normals whose cross product is shorter than this are parallel.
pub const PARALLEL: f64 = 1e-9;
/// A sketch's shortest line (and smallest minor radius), millimetres.
pub const MIN_LENGTH: f64 = 1e-7;
/// A linear image spanning no more than this is its first point.
pub const COLLAPSE: f64 = 1e-9;

/// The relation of two sketch planes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PlaneRelation {
    /// Their normals are parallel ([`PARALLEL`]).
    pub parallel: bool,
    /// The source plane is seen edge on: its normals' dot is within `64 eps` of zero.
    pub edge_on: bool,
    /// The projection reverses orientation (the normals point apart).
    pub flip: bool,
}

/// The image of sketch geometry in the target plane.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SketchImage {
    /// An exact native piece as it is, or a projected arc piece as a [`Seg2::Conic`].
    Segment(Seg2),
    /// An exact control spline.
    Spline {
        /// The spline.
        curve: NurbsCurve<2>,
        /// The degree the source asked for when it gave no knots (uniform knots; a short
        /// spline's `curve` has a lower degree), `None` for explicit knots.
        uniform: Option<usize>,
    },
    /// A point.
    Point(Point2),
    /// The whole extent of a linear image.
    Line(Point2, Point2),
    /// A full ellipse: its centre, a point at the end of its major axis, its minor radius.
    Ellipse {
        /// Its centre.
        centre: Point2,
        /// The end of its major semi-axis.
        major: Point2,
        /// Its minor radius.
        minor: f64,
    },
}

/// A piece of sketch geometry already in the target plane.
#[derive(Debug, Clone, PartialEq)]
pub enum SketchPiece {
    /// A native piece.
    Seg(Seg2),
    /// A control spline.
    Spline(NurbsCurve<2>),
}

/// A control spline to project or classify.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ControlSpline<'a> {
    /// Points with no knots: the clamped uniform spline of `degree`
    /// ([`uniform_spline`](crate::control_spline::uniform_spline)).
    Uniform {
        /// The control points.
        points: &'a [Point2],
        /// The degree asked for.
        degree: usize,
    },
    /// A spline with its own knots and weights.
    Curve(&'a NurbsCurve<2>),
}

impl ControlSpline<'_> {
    fn points(&self) -> Vec<Point2> {
        match self {
            Self::Uniform { points, .. } => points.to_vec(),
            Self::Curve(c) => c.points().iter().map(|p| Point2::new(p[0], p[1])).collect(),
        }
    }
}

/// Why a projection is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SketchProjectionError {
    /// The image reaches past the sketch's coordinate limit (or the limit is not a
    /// positive finite number).
    OutOfRange,
    /// A control spline is refused.
    Control(ControlError),
    /// The read ran past the caller's work budget (`SketchProjectionError::Exhausted` names
    /// it). The pin's `*_within` reads degrade instead (an edge past the body's `NET_WORK` is
    /// not read, a spline whose joint merge it cannot pay is classified unmerged); scx refuses,
    /// so an answer never depends on how much budget was left.
    Exhausted(Exhausted),
    /// The caller stopped the read.
    Stopped(Stopped),
    /// A rational spline of degree above 2, which no sketch piece holds, has no polynomial
    /// cubic proved within the zone of it ([`sketch_cubic`]); `bound` is the closest proved
    /// (infinite when the fit itself failed).
    Unfitted {
        /// The certified distance of the last fit from the spline, millimetres.
        bound: f64,
    },
}

impl SketchProjectionError {
    /// [`ErrorKind::Refused`](scx_num::error::ErrorKind::Refused), or the budget's and the
    /// stop's own kinds.
    #[must_use]
    pub const fn kind(&self) -> scx_num::error::ErrorKind {
        match self {
            Self::Exhausted(e) => e.kind(),
            Self::Stopped(e) => e.kind(),
            Self::OutOfRange | Self::Control(_) | Self::Unfitted { .. } => {
                scx_num::error::ErrorKind::Refused
            }
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::OutOfRange => "sketch_projection_out_of_range",
            Self::Control(e) => e.name(),
            Self::Exhausted(e) => e.name(),
            Self::Stopped(e) => e.name(),
            Self::Unfitted { .. } => "sketch_projection_unfitted",
        }
    }
}

impl fmt::Display for SketchProjectionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutOfRange => f.write_str("the projected geometry exceeds the sketch's limits"),
            Self::Control(e) => e.fmt(f),
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped(e) => e.fmt(f),
            Self::Unfitted { bound } => write!(
                f,
                "a rational spline of degree above 2 has no cubic proved within the zone of it \
                 (the closest is {bound} mm off)"
            ),
        }
    }
}

impl core::error::Error for SketchProjectionError {}

impl From<Exhausted> for SketchProjectionError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for SketchProjectionError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

/// Charges `units` of work to `budget` after polling `stop`: one unit per control point read,
/// tested or merged (the 12-06 budget units: one charged evaluation each).
fn charge(budget: &mut Budget, stop: &Stop, units: usize) -> Result<(), SketchProjectionError> {
    stop.check()?;
    budget.charge(u64::try_from(units).unwrap_or(u64::MAX))?;
    Ok(())
}

impl From<ControlError> for SketchProjectionError {
    fn from(e: ControlError) -> Self {
        Self::Control(e)
    }
}

impl From<scx_nurbs::NurbsError> for SketchProjectionError {
    fn from(e: scx_nurbs::NurbsError) -> Self {
        Self::Control(ControlError::Nurbs(e))
    }
}

fn on_plane(f: &Frame, p: Point2) -> Point3 {
    f.origin() + Vec3::from(f.x()) * p.x + Vec3::from(f.y()) * p.y
}

fn in_plane(f: &Frame, w: Point3) -> Point2 {
    let d = w - f.origin();
    Point2::new(d.dot(f.x().into()), d.dot(f.y().into()))
}

/// The relation of the `source` and `target` sketch planes.
#[must_use]
pub fn plane_relation(source: &Frame, target: &Frame) -> PlaneRelation {
    let (a, b) = (Vec3::from(source.z()), Vec3::from(target.z()));
    let dot = a.dot(b);
    PlaneRelation {
        parallel: a.cross(b).length() < PARALLEL,
        edge_on: dot.abs() <= f64::EPSILON * 64.0,
        flip: dot < 0.0,
    }
}

/// `points` of the `source` plane projected square onto the `target` plane.
#[must_use]
pub fn project_points(source: &Frame, target: &Frame, points: &[Point2]) -> Vec<Point2> {
    points
        .iter()
        .map(|&p| in_plane(target, on_plane(source, p)))
        .collect()
}

/// The arithmetic scale of a projection: the larger of the planes' origins' distances
/// summed and the farthest of `points` from its plane's origin.
#[must_use]
pub fn projection_scale(source: &Frame, target: &Frame, points: &[Point2]) -> f64 {
    let o = |f: &Frame| (f.origin() - Point3::ORIGIN).length();
    points.iter().fold(o(source) + o(target), |s, p| {
        s.max(Vec2::new(p.x, p.y).length())
    })
}

/// The image of the ellipse about `source`'s origin with semi-axes `radii` along its x and
/// y: `Ok(None)` when the image is no ellipse (rank deficient, or its minor radius within
/// roundoff or [`MIN_LENGTH`]), left to the control-curve classifier as the pin's.
///
/// # Errors
///
/// [`SketchProjectionError::OutOfRange`] when the image's bounding box reaches `max_coord`.
pub fn project_ellipse(
    source: &Frame,
    radii: [f64; 2],
    target: &Frame,
    max_coord: f64,
) -> Result<Option<SketchImage>, SketchProjectionError> {
    let x = Vec3::from(source.x()) * radii[0];
    let y = Vec3::from(source.y()) * radii[1];
    let (tx, ty) = (Vec3::from(target.x()), Vec3::from(target.y()));
    let u = Vec2::new(x.dot(tx), x.dot(ty));
    let v = Vec2::new(y.dot(tx), y.dot(ty));
    let scale = u.length().max(v.length());
    if !(scale > 0.0 && scale.is_finite()) {
        return Ok(None);
    }
    let (u, v) = (u * (1.0 / scale), v * (1.0 / scale));
    // The image's Gram matrix [xx xy; xy yy]: its larger eigenvalue's root is the major
    // semi-axis; the determinant's root over it the minor.
    let xx = u.x * u.x + v.x * v.x;
    let yy = u.y * u.y + v.y * v.y;
    let xy = u.x * u.y + v.x * v.y;
    let large = ((xx + yy + fmath::hypot(xx - yy, 2.0 * xy)) * 0.5).sqrt();
    let small = (u.x * v.y - u.y * v.x).abs() / large;
    let major_radius = scale * large;
    let minor = scale * small;
    if !(minor > major_radius * f64::EPSILON * 128.0 && minor > MIN_LENGTH) {
        return Ok(None);
    }
    let angle = fmath::atan2(2.0 * xy, xx - yy) * 0.5;
    let centre = in_plane(target, source.origin());
    let o = |f: &Frame| (f.origin() - Point3::ORIGIN).length();
    let roundoff = (o(source) + o(target) + major_radius) * f64::EPSILON * 128.0;
    if minor <= roundoff {
        return Ok(None);
    }
    let major = centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * major_radius;
    if !(max_coord.is_finite()
        && max_coord > 0.0
        && centre.x.abs() + scale * fmath::hypot(u.x, v.x) < max_coord
        && centre.y.abs() + scale * fmath::hypot(u.y, v.y) < max_coord
        && major.x.is_finite()
        && major.y.is_finite())
    {
        return Err(SketchProjectionError::OutOfRange);
    }
    Ok(Some(SketchImage::Ellipse {
        centre,
        major,
        minor,
    }))
}

/// The line from `a` to `b`, or `a` alone when they are within [`MIN_LENGTH`].
#[must_use]
pub fn line_or_point(a: Point2, b: Point2) -> SketchImage {
    if (b - a).length() <= MIN_LENGTH {
        SketchImage::Point(a)
    } else {
        SketchImage::Line(a, b)
    }
}

/// One source's linear images (points and lines, retracing or split) as its one complete
/// extent: the line through them from end to end, or its first point when it spans no more
/// than [`MIN_LENGTH`] (or [`COLLAPSE`] to its farthest point). Unchanged when there are
/// fewer than two, any is not linear, or they are not on one line within `128 eps` of their
/// scale.
#[must_use]
pub fn coalesce_linear(images: Vec<SketchImage>) -> Vec<SketchImage> {
    if images.len() < 2
        || images
            .iter()
            .any(|g| !matches!(g, SketchImage::Point(_) | SketchImage::Line(..)))
    {
        return images;
    }
    let points: Vec<Point2> = images
        .iter()
        .flat_map(|g| match *g {
            SketchImage::Point(p) => vec![p],
            SketchImage::Line(a, b) => vec![a, b],
            _ => Vec::new(),
        })
        .collect();
    let Some(&a) = points.first() else {
        return images;
    };
    let far = points
        .iter()
        .copied()
        .max_by(|p, q| (*p - a).length().total_cmp(&(*q - a).length()))
        .unwrap_or(a);
    let delta = far - a;
    let len = delta.length();
    if !len.is_finite() || len <= COLLAPSE {
        return vec![SketchImage::Point(a)];
    }
    let axis = Vec2::new(delta.x / len, delta.y / len);
    let tol = points
        .iter()
        .fold(1.0_f64, |s, p| s.max(Vec2::new(p.x, p.y).length()))
        * f64::EPSILON
        * 128.0;
    if points.iter().any(|&p| {
        let d = p - a;
        (axis.x * d.y - axis.y * d.x).abs() > tol
    }) {
        return images;
    }
    let [lo, hi] = points
        .iter()
        .map(|&p| (p - a).dot(axis))
        .fold([0.0_f64; 2], |[lo, hi], x| [lo.min(x), hi.max(x)]);
    if hi - lo <= MIN_LENGTH {
        vec![SketchImage::Point(a)]
    } else {
        vec![SketchImage::Line(a + axis * lo, a + axis * hi)]
    }
}

/// A candidate plane of a circular edge through its `samples` (at least four): the circle
/// through the first, a middle and the last sample (for a closed run, the first and the
/// thirds), with every sample within `1e-7` of its radius (at least 1) of it, as a frame
/// at its centre with x towards the first sample. A proposal only: the caller certifies the
/// circle in the frame before projecting its arcs, as the pin's.
#[must_use]
pub fn circle_plane(samples: &[Point3]) -> Option<Frame> {
    let n = samples.len();
    if n < 4 {
        return None;
    }
    let first = *samples.first()?;
    let last = *samples.last()?;
    let o = |p: Point3| (p - Point3::ORIGIN).length();
    let closed = first.distance(last) <= 1e-9 * o(first).max(1.0);
    let (a, b, c) = if closed {
        (
            first,
            *samples.get(n / 3)?,
            *samples.get(n.checked_mul(2)? / 3)?,
        )
    } else {
        (first, *samples.get(n / 2)?, last)
    };
    let (ab, ac) = (b - a, c - a);
    let nrm = ab.cross(ac);
    let l2 = nrm.length_squared();
    if l2 < 1e-24 {
        return None;
    }
    let centre = a
        + (nrm.cross(ab) * ac.length_squared() + ac.cross(nrm) * ab.length_squared())
            * (1.0 / (2.0 * l2));
    let radius = centre.distance(a);
    let len = nrm.length();
    if !(len > 1e-9 && len.is_finite()) {
        return None;
    }
    let normal = nrm * (1.0 / len);
    let tol = 1e-7 * radius.max(1.0);
    if !samples
        .iter()
        .all(|&p| (p.distance(centre) - radius).abs() < tol && (p - centre).dot(normal).abs() < tol)
    {
        return None;
    }
    let delta = first - centre;
    let dl = delta.length();
    if !(dl > 1e-9 && dl.is_finite()) {
        return None;
    }
    Frame::new(centre, normal, delta)
}

fn origin_length(f: &Frame) -> f64 {
    (f.origin() - Point3::ORIGIN).length()
}

/// The control spline `spline` with its points replaced by `points` (already in the target
/// plane), kept as a spline or certified to its point or line: the pin's `classify_control`.
fn classify(
    points: &[Point2],
    spline: &ControlSpline<'_>,
    world_scale: f64,
    collapse: bool,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    let representable = |p: Point2| {
        p.x.is_finite() && p.y.is_finite() && p.x.abs() < max_coord && p.y.abs() < max_coord
    };
    if !points.iter().all(|&p| representable(p)) {
        return Err(SketchProjectionError::OutOfRange);
    }
    let (curve, uniform) = match *spline {
        ControlSpline::Uniform { degree, .. } => (uniform_spline(points, degree)?, Some(degree)),
        ControlSpline::Curve(c) => {
            let raw = points.iter().map(|p| [p.x, p.y]).collect();
            let weights = c.weights().map(<[f64]>::to_vec);
            (
                NurbsCurve::new(c.knot_vector().clone(), raw, weights)?,
                None,
            )
        }
    };
    if collapse {
        // `linear_image` checks the spline itself.
        let scale = points.iter().fold(world_scale.max(1.0), |s, p| {
            let square = p.x * p.x + p.y * p.y;
            s.max(if square.is_finite() {
                square.sqrt()
            } else {
                Vec2::new(p.x, p.y).length()
            })
        });
        if let Some([a, b]) = linear_image(&curve, scale * f64::EPSILON * 64.0)? {
            if !(representable(a) && representable(b)) {
                return Err(SketchProjectionError::OutOfRange);
            }
            return Ok(line_or_point(a, b));
        }
    } else {
        check_control(&curve, MAX_SPLINE_POINTS)?;
    }
    Ok(SketchImage::Spline { curve, uniform })
}

/// `spline`, already in the target plane, kept exactly ([`SketchImage::Spline`]) or, with
/// `collapse`, its point or the complete extent of its line when its controls lie on one
/// line within `64 eps` of the larger of `world_scale`, 1 and its farthest point from the
/// origin ([`linear_image`]): a rank collapse to roundoff, never a modelling tolerance.
///
/// # Errors
///
/// [`SketchProjectionError::OutOfRange`] when a control point or the line's extent reaches
/// `max_coord` (checked before anything is built); [`SketchProjectionError::Control`] for a
/// spline [`check_control`] refuses.
pub fn classify_control(
    spline: ControlSpline<'_>,
    world_scale: f64,
    collapse: bool,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    classify(&spline.points(), &spline, world_scale, collapse, max_coord)
}

/// [`classify_control`] of a spline already in the `target` plane, collapsing, at the scale
/// of the target's origin.
///
/// # Errors
///
/// As [`classify_control`].
pub fn classify_control_at_plane(
    target: &Frame,
    curve: &NurbsCurve<2>,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    classify_control(
        ControlSpline::Curve(curve),
        origin_length(target),
        true,
        max_coord,
    )
}

/// `spline` of the `source` plane projected onto the `target` plane: its control points
/// projected ([`project_points`]), then [`classify_control`] at the [`projection_scale`].
///
/// # Errors
///
/// As [`classify_control`].
pub fn project_control(
    source: &Frame,
    target: &Frame,
    spline: ControlSpline<'_>,
    collapse: bool,
    max_coord: f64,
) -> Result<SketchImage, SketchProjectionError> {
    let points = spline.points();
    let scale = projection_scale(source, target, &points);
    classify(
        &project_points(source, target, &points),
        &spline,
        scale,
        collapse,
        max_coord,
    )
}

/// Cubic Bézier `pieces` of the `source` plane projected onto the `target` plane, each as
/// [`project_control`] (uniform, degree 3), linear images joined ([`coalesce_linear`]).
///
/// # Errors
///
/// As [`classify_control`].
pub fn project_beziers(
    source: &Frame,
    target: &Frame,
    pieces: &[[Point2; 4]],
    collapse: bool,
    max_coord: f64,
) -> Result<Vec<SketchImage>, SketchProjectionError> {
    let out = pieces
        .iter()
        .map(|piece| {
            project_control(
                source,
                target,
                ControlSpline::Uniform {
                    points: piece,
                    degree: 3,
                },
                collapse,
                max_coord,
            )
        })
        .collect::<Result<_, _>>()?;
    Ok(coalesce_linear(out))
}

/// The fit spline through `points` of the `source` plane projected onto the `target` plane:
/// its control splines of at most `limit` controls
/// ([`fit_splines`](crate::control_spline::fit_splines)) each projected and classified at
/// the scale of the fit points, linear images joined ([`coalesce_linear`]).
///
/// # Errors
///
/// As [`fit_splines`](crate::control_spline::fit_splines) and [`classify_control`].
pub fn project_fit(
    source: &Frame,
    target: &Frame,
    points: &[Point2],
    closure: Closure,
    limit: usize,
    collapse: bool,
    max_coord: f64,
) -> Result<Vec<SketchImage>, SketchProjectionError> {
    let scale = projection_scale(source, target, points);
    let out = fit_splines(points, closure, limit)?
        .iter()
        .map(|s| {
            let spline = ControlSpline::Curve(s);
            let projected = project_points(source, target, &spline.points());
            classify(&projected, &spline, scale, collapse, max_coord)
        })
        .collect::<Result<_, _>>()?;
    Ok(coalesce_linear(out))
}

/// The visits [`merge_joints`] makes on `curve`: each control for each distinct interior knot
/// (it offers each for removal, working through the whole spline); none for a spline it
/// returns as it is. The pin's `spline_projection::merge_planar_joints_cost` (one
/// `JOINT_MERGE_UNITS` a visit).
fn merge_joints_cost(curve: &NurbsCurve<2>) -> usize {
    if curve.degree() < 2 || curve.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) {
        return 0;
    }
    let (lo, hi) = curve.knot_vector().ends();
    let interior = curve
        .knot_vector()
        .breakpoints()
        .filter(|&(u, _)| lo < u && u < hi)
        .count();
    interior.saturating_mul(curve.points().len())
}

/// A polynomial spline of degree 2 or more without the copies of its interior knots it
/// loses within `EFF_ZERO (1 + extent)` per copy (module notes), its ends as they were;
/// `None` when it loses none (or is rational with unequal weights, or a polyline).
fn merge_joints(curve: &NurbsCurve<2>) -> Option<NurbsCurve<2>> {
    if curve.degree() < 2 || curve.weights().is_some_and(|w| w.iter().any(|&w| w != 1.0)) {
        return None;
    }
    let points = curve.points();
    let polynomial = NurbsCurve::new(curve.knot_vector().clone(), points.to_vec(), None).ok()?;
    let extent = (0..2)
        .map(|k| {
            let (lo, hi) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                    let x = p.get(k).copied().unwrap_or(0.0);
                    (a.min(x), b.max(x))
                });
            (hi - lo).next_up()
        })
        .fold(0.0_f64, f64::max);
    let tol = (EFF_ZERO * (1.0 + extent).next_up()).next_up();
    if !tol.is_finite() {
        return None;
    }
    let (lo, hi) = curve.knot_vector().ends();
    let interior: Vec<(f64, usize)> = curve
        .knot_vector()
        .breakpoints()
        .filter(|&(u, _)| lo < u && u < hi)
        .collect();
    let mut merged = polynomial;
    for (u, copies) in interior {
        let budget = (tol * copies as f64).next_up();
        if let Ok(r) = merged.remove_knot(u, copies, budget)
            && r.removed > 0
        {
            merged = r.curve;
        }
    }
    if merged.points().len() == points.len() {
        return None;
    }
    let mut kept = merged.points().to_vec();
    if let (Some(a), Some(&b)) = (kept.first_mut(), points.first()) {
        *a = b;
    }
    if let (Some(a), Some(&b)) = (kept.last_mut(), points.last()) {
        *a = b;
    }
    NurbsCurve::new(merged.knot_vector().clone(), kept, None).ok()
}

/// Native `pieces` already in the `target` plane, classified: a control spline with its
/// joints merged (module notes), cut to `limit` controls
/// ([`split_to_limit`](crate::control_spline::split_to_limit)) and each piece
/// [`classify_control_at_plane`]; a line as [`line_or_point`]; a cubic or Bézier as a
/// uniform control spline, collapsing; any other piece as it is. Linear images are joined
/// ([`coalesce_linear`]).
///
/// Work is charged to `budget` (`stop` polled at each charge): the joint merge's `k n`
/// visits before it runs (`n` controls, `k` distinct interior knots; the pin's
/// `merge_planar_joints_cost`), then one unit per control point of each piece classified. The
/// pin's `conic_projection::classify_pieces` and `classify_pieces_within` in one: the pin's
/// plain form pays no merge, its `_within` form pays big nets' merges from the body's
/// `NET_WORK` and classifies a spline it cannot pay unmerged; here every merge is charged and
/// a budget too small refuses ([`SketchProjectionError::Exhausted`]).
///
/// # Errors
///
/// [`ControlError::Degree`] for a spline of degree above [`crate::MAX_BEZIER_DEGREE`]; those of
/// the split and of [`classify_control`]; [`SketchProjectionError::Exhausted`] and
/// [`SketchProjectionError::Stopped`].
pub fn classify_pieces(
    target: &Frame,
    pieces: &[SketchPiece],
    limit: usize,
    max_coord: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SketchImage>, SketchProjectionError> {
    let scale = origin_length(target);
    let mut out = Vec::new();
    for piece in pieces {
        match piece {
            SketchPiece::Spline(s) => {
                let degree = s.degree();
                if !(1..=MAX_BEZIER_DEGREE).contains(&degree) {
                    return Err(ControlError::Degree { degree }.into());
                }
                charge(budget, stop, merge_joints_cost(s))?;
                let merged = merge_joints(s);
                for p in split_to_limit(merged.as_ref().unwrap_or(s), limit)? {
                    charge(budget, stop, p.points().len())?;
                    out.push(classify_control_at_plane(target, &p, max_coord)?);
                }
            }
            SketchPiece::Seg(Seg2::Line { a, b }) => out.push(line_or_point(*a, *b)),
            SketchPiece::Seg(Seg2::Cubic { p0, p1, p2, p3 }) => out.push(classify_control(
                ControlSpline::Uniform {
                    points: &[*p0, *p1, *p2, *p3],
                    degree: 3,
                },
                scale,
                true,
                max_coord,
            )?),
            SketchPiece::Seg(Seg2::Bezier(b)) => out.push(classify_control(
                ControlSpline::Uniform {
                    points: b.controls(),
                    degree: b.degree(),
                },
                scale,
                true,
                max_coord,
            )?),
            SketchPiece::Seg(s) => out.push(SketchImage::Segment(*s)),
        }
    }
    Ok(coalesce_linear(out))
}

/// Whether `arcs` are one chain of arcs on one circle: the same centre and radius, each
/// starting where the one before ends (to `64 eps tau` of angle), all turning one way, at
/// most a full turn in all. Two arcs over the same half turn sum to a full turn but cover
/// only half the circle.
#[must_use]
pub fn one_arc_chain(arcs: &[Seg2]) -> bool {
    let tau = core::f64::consts::TAU;
    let roundoff = f64::EPSILON * 64.0 * tau;
    let mut first: Option<(Point2, f64, f64)> = None;
    let mut end = 0.0;
    let mut total = 0.0_f64;
    for arc in arcs {
        let Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } = *arc
        else {
            return false;
        };
        if !(start.is_finite() && sweep.is_finite() && sweep != 0.0) {
            return false;
        }
        match first {
            None => first = Some((centre, radius, sweep.signum())),
            Some((c, r, turn)) => {
                let gap = (start - end).rem_euclid(tau);
                if centre != c
                    || radius != r
                    || sweep.signum() != turn
                    || gap.min(tau - gap) > roundoff
                {
                    return false;
                }
            }
        }
        end = start + sweep;
        total += sweep;
    }
    first.is_some() && total.abs() <= tau + roundoff
}

/// Certified circular `arcs` of the `source` plane, [`one_arc_chain`], projected onto the
/// `target` plane: a full turn seen at an angle as its [`SketchImage::Ellipse`]; otherwise
/// each arc in up to eight equal pieces of at most a quarter turn, each the rational
/// quadratic of its ends and apex (weight `cos` of half its sweep) projected and classified
/// ([`classify_control`], collapsing, at the planes' origins' scale), kept as a
/// [`Seg2::Conic`] when it stays a spline with its three points more than [`MIN_LENGTH`]
/// apart. Linear images are joined ([`coalesce_linear`]). Only the arcs' centre, radius and
/// sweep decide the result. `None` when `arcs` are not one chain.
///
/// # Errors
///
/// As [`classify_control`].
pub fn project_arcs(
    source: &Frame,
    target: &Frame,
    arcs: &[Seg2],
    max_coord: f64,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    if !one_arc_chain(arcs) {
        return Ok(None);
    }
    let arcs: Vec<(Point2, f64, f64, f64)> = arcs
        .iter()
        .filter_map(|a| match *a {
            Seg2::Arc {
                centre,
                radius,
                start,
                sweep,
            } => Some((centre, radius, start, sweep)),
            _ => None,
        })
        .collect();
    let Some(&(c, r, _, _)) = arcs.first() else {
        return Ok(None);
    };
    let sweep: f64 = arcs.iter().map(|a| a.3).sum();
    let (ns, nt) = (Vec3::from(source.z()), Vec3::from(target.z()));
    let cosang = ns.dot(nt).abs().min(1.0);
    if arcs.iter().all(|a| a.0 == c && a.1 == r)
        && (sweep.abs() - core::f64::consts::TAU).abs() <= f64::EPSILON * 64.0
        && r * cosang > 1e-9
    {
        let world = on_plane(source, c);
        let cross = ns.cross(nt);
        let len = cross.length();
        let major = if len > 0.0 && len.is_finite() {
            cross * (1.0 / len)
        } else {
            Vec3::from(source.x())
        };
        return Ok(Some(vec![SketchImage::Ellipse {
            centre: in_plane(target, world),
            major: in_plane(target, world + major * r),
            minor: r * cosang,
        }]));
    }
    let scale = origin_length(source) + origin_length(target);
    let mut out = Vec::new();
    for (centre, radius, start, sweep) in arcs {
        if !radius.is_finite() {
            return Err(SketchProjectionError::OutOfRange);
        }
        // `sweep` is finite and at most a turn (`one_arc_chain`): 1 to 4 pieces.
        let count = (sweep.abs() / core::f64::consts::FRAC_PI_2)
            .ceil()
            .clamp(1.0, 8.0) as u32;
        let step = sweep / f64::from(count);
        let w = fmath::cos(step / 2.0);
        let at = |angle: f64, size: f64| {
            in_plane(
                target,
                on_plane(
                    source,
                    centre + Vec2::new(fmath::cos(angle), fmath::sin(angle)) * size,
                ),
            )
        };
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0])?;
        for i in 0..count {
            let a = start + step * f64::from(i);
            let b = start + step * f64::from(i + 1);
            let points = [at(a, radius), at((a + b) / 2.0, radius / w), at(b, radius)];
            let raw = points.iter().map(|p| [p.x, p.y]).collect();
            // The weights make the curve; the points are checked before it is built.
            let representable = points.iter().all(|p| {
                p.x.is_finite() && p.y.is_finite() && p.x.abs() < max_coord && p.y.abs() < max_coord
            });
            if !representable {
                return Err(SketchProjectionError::OutOfRange);
            }
            let piece = NurbsCurve::new(knots.clone(), raw, Some(vec![1.0, w, 1.0]))?;
            let g = classify_control(ControlSpline::Curve(&piece), scale, true, max_coord)?;
            let [pa, apex, pb] = points;
            let apart = pa.distance(apex) > MIN_LENGTH
                && pa.distance(pb) > MIN_LENGTH
                && apex.distance(pb) > MIN_LENGTH;
            if matches!(g, SketchImage::Spline { .. }) && apart {
                out.push(SketchImage::Segment(Seg2::Conic {
                    a: pa,
                    apex,
                    b: pb,
                    w,
                }));
            } else {
                out.push(g);
            }
        }
    }
    Ok(Some(coalesce_linear(out)))
}

/// `curve` cut exactly, in order along it, at the interior knot nearest each of `at` that
/// passes within `rel (1 + extent)` of it, `extent` the larger spread of its control points
/// along x or y (its size, which a move leaves alone); a point that near an end of `curve`
/// cuts nothing. Each piece is the curve over its span ([`NurbsCurve::split`]): its own
/// controls, weights and parameter. A saved sketch can hold a projected edge as pieces that a
/// fresh projection gives as one spline ([`classify_pieces`] merges its joints); its pieces
/// are named from outside (a profile's loop), and it keeps them cut where they met, or at the
/// knot nearest that after the edge moved. A point no knot passes that near cuts `curve` at
/// its nearest point when that is within the same distance and inside the domain: the edge
/// re-read on other knots (a round's rail built compactly, where the saved pieces were cut
/// from its old stations) is the same curve within that distance, cut exactly there (knot
/// insertion). `None` when no point of `at` cuts it.
///
/// The pin's `spline_projection::split_planar_at` (behind ops `split_spline_at`), with its
/// nearest-point cut (#27512). The pin finds that point by 16 samples a span and Gauss-Newton
/// on the foot condition; here it is the certified nearest point of the curve over its
/// domain ([`Curve::invert_within`], a branch and bound over its Bezier pieces), so a curve
/// that comes back near the joint elsewhere cannot cut at a local foot. Unmetered: the pin's
/// search takes no budget, and the certified one ends (its narrowest piece is settled by its
/// ends).
///
/// # Errors
///
/// [`ControlError::Roundoff`] for a `rel` not finite and positive; [`ControlError::Nurbs`]
/// from a split.
pub fn split_spline_at(
    curve: &NurbsCurve<2>,
    at: &[Point2],
    rel: f64,
) -> Result<Option<Vec<NurbsCurve<2>>>, ControlError> {
    if !(rel.is_finite() && rel > 0.0) {
        return Err(ControlError::Roundoff);
    }
    let spread = |pick: fn(&[f64; 2]) -> f64| {
        let (lo, hi) = curve
            .points()
            .iter()
            .map(pick)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            });
        hi - lo
    };
    let tol = rel * (1.0 + spread(|&[x, _]| x).max(spread(|&[_, y]| y)));
    let domain = curve.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let point = |p: [f64; 2]| Point2::new(p[0], p[1]);
    let (Some(&first), Some(&last)) = (curve.points().first(), curve.points().last()) else {
        return Ok(None);
    };
    let (first, last) = (point(first), point(last));
    // Each distinct interior knot with the curve's point there, from the span ending at it.
    let mut knot_points: Vec<(f64, Point2)> = Vec::new();
    for (u, _) in curve.knot_vector().breakpoints() {
        if u <= lo || u >= hi {
            continue;
        }
        knot_points.push((u, point(curve.point(u, Approach::Below)?)));
    }
    // The point of `curve` nearest `q` over its domain, certified: the curve in its plane
    // (height zero), built once, only when a point of `at` passes near no knot.
    let lifted = std::cell::OnceCell::new();
    let nearest = |q: &Point2| -> Option<Foot<f64, Point3>> {
        let lifted = lifted.get_or_init(|| {
            NurbsCurve::new(
                curve.knot_vector().clone(),
                curve.points().iter().map(|&[x, y]| [x, y, 0.0]).collect(),
                curve.weights().map(<[f64]>::to_vec),
            )
            .ok()
            .map(|c| Curve::Nurbs(std::sync::Arc::new(c)))
        });
        // An unlimited budget and a clear stop: the only error left is a weight not positive,
        // which a curve built from `curve`'s own weights cannot have.
        match lifted.as_ref()?.invert_within(
            Point3::new(q.x, q.y, 0.0),
            Some(&domain),
            &mut Budget::unlimited(),
            &Stop::new(),
        ) {
            Ok(Inversion::Inside(f)) => Some(f),
            Ok(Inversion::Outside(_)) | Err(_) => None,
        }
    };
    let mut cuts: Vec<f64> = at
        .iter()
        .filter(|q| q.distance(first) > tol && q.distance(last) > tol)
        .filter_map(|q| {
            knot_points
                .iter()
                .map(|&(u, p)| (u, q.distance(p)))
                .filter(|&(_, d)| d <= tol)
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .map(|(u, _)| u)
                .or_else(|| {
                    nearest(q)
                        .filter(|f| f.distance <= tol && f.at > lo && f.at < hi)
                        .map(|f| f.at)
                })
        })
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    if cuts.is_empty() {
        return Ok(None);
    }
    let mut pieces = Vec::with_capacity(cuts.len() + 1);
    let mut rest = curve.clone();
    for u in cuts {
        let (head, tail) = rest.split(u)?;
        pieces.push(head);
        rest = tail;
    }
    pieces.push(rest);
    Ok(Some(pieces))
}

// ---------------------------------------------------------------- native edges

/// The certificate work an edge's exact projection may take before it is not read: the
/// pin's `EDGE_WORK` (ops `spline_projection`), one unit per Bézier piece looked at.
pub const EDGE_WORK: u64 = 262_144;
/// How far an arc read off a curve may end from the curve's end, millimetres: the pin's
/// `ARC_END_TOL` (`prism::read`), half the gap a profile loop may have and still close.
const ARC_END: f64 = 5e-7;

fn local(f: &Frame, p: Point3) -> [f64; 3] {
    let d = p - f.origin();
    [
        d.dot(f.x().into()),
        d.dot(f.y().into()),
        d.dot(f.z().into()),
    ]
}

fn local2(f: &Frame, p: Point3) -> Point2 {
    let [x, y, _] = local(f, p);
    Point2::new(x, y)
}

/// `curve` over `extent`, the way it runs, as a NURBS curve in `frame`'s coordinates (x, y
/// and height): its exact form ([`Curve::nurbs_form`]) moved rigidly. `None` when the form
/// is refused or a control point is not finite.
fn local_form(curve: &Curve, extent: Extent1d, frame: &Frame) -> Option<NurbsCurve<3>> {
    let form = curve.nurbs_form(extent).ok()?;
    let c = &*form.curve;
    let points: Vec<[f64; 3]> = c
        .points()
        .iter()
        .map(|p| local(frame, Point3::from_array(*p)))
        .collect();
    if !points.iter().flatten().all(|v| v.is_finite()) {
        return None;
    }
    NurbsCurve::new(
        c.knot_vector().clone(),
        points,
        c.weights().map(<[f64]>::to_vec),
    )
    .ok()
}

/// `l` with every height set to zero: its image on its frame's plane (the square projection
/// is affine, so the image is exact).
fn flattened(l: &NurbsCurve<3>) -> Option<NurbsCurve<3>> {
    let points = l.points().iter().map(|p| [p[0], p[1], 0.0]).collect();
    NurbsCurve::new(
        l.knot_vector().clone(),
        points,
        l.weights().map(<[f64]>::to_vec),
    )
    .ok()
}

/// The signed sweep about `centre` (in `l`'s frame's plane) of `l` when it is proved within
/// `tol` of the circle of `radius` there ([`on_circle`]) and its sweep is proved
/// ([`arc_sweep`]), within `budget`.
fn proved_sweep(
    l: &NurbsCurve<3>,
    centre: Point2,
    radius: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let frame = Frame::from_axes(
        Point3::new(centre.x, centre.y, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .ok()?;
    let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward).ok()?;
    let accuracy = Accuracy::new(Length::from_mm(tol))?;
    match on_circle(l, &circle, accuracy, budget, stop) {
        Ok(Proof::Proved { .. }) => arc_sweep(l, &circle, budget, stop).ok().flatten(),
        _ => None,
    }
}

/// The angle `a` in (-pi, pi]: unchanged when it is already.
fn principal(a: f64) -> f64 {
    use core::f64::consts::{PI, TAU};
    if a > -PI && a <= PI {
        return a;
    }
    let r = a.rem_euclid(TAU);
    if r > PI { r - TAU } else { r }
}

/// `l` (from `a` to `b`) as one arc about `centre` of `radius` when it is proved on that
/// circle with its sweep ([`proved_sweep`], within [`EDGE_WORK`]) and the arc ends within
/// `tol` (at most [`ARC_END`]) of `b`; a whole turn (`a` and `b` within `tol`) as one arc
/// of a full turn. The pin's `prism::read::arc` with `whole`. Unmetered: the readers that
/// take no caller budget ([`edge_segment`], [`circle_edge`], [`cylinder_projection`]).
fn support_arc(
    l: &NurbsCurve<3>,
    centre: Point2,
    radius: f64,
    ends: (Point2, Point2),
    tol: f64,
) -> Option<Seg2> {
    support_arc_metered(
        l,
        centre,
        radius,
        ends,
        tol,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .ok()
    .flatten()
}

/// [`support_arc`] charging the certificate work it did (at most [`EDGE_WORK`], the pin's
/// per-edge cap, past which the arc is not proved: `Ok(None)`) to the caller's `budget`, with
/// the caller's `stop` polled inside the certificate.
fn support_arc_metered(
    l: &NurbsCurve<3>,
    centre: Point2,
    radius: f64,
    (a, b): (Point2, Point2),
    tol: f64,
    outer: &mut Budget,
    stop: &Stop,
) -> Result<Option<Seg2>, SketchProjectionError> {
    let mut budget = Budget::new(EDGE_WORK);
    let sweep = proved_sweep(l, centre, radius, tol, &mut budget, stop);
    charge(
        outer,
        stop,
        usize::try_from(budget.used().min(EDGE_WORK)).unwrap_or(usize::MAX),
    )?;
    Ok(sweep.and_then(|sweep| arc_of_sweep(sweep, centre, radius, (a, b), tol)))
}

/// The arc about `centre` of `radius` from `a` with the proved `sweep`, when it ends within
/// `tol` (at most [`ARC_END`]) of `b` ([`support_arc`]).
fn arc_of_sweep(
    sweep: f64,
    centre: Point2,
    radius: f64,
    (a, b): (Point2, Point2),
    tol: f64,
) -> Option<Seg2> {
    use core::f64::consts::TAU;
    let ac = a - centre;
    let start = fmath::atan2(ac.y, ac.x);
    let end = centre + Vec2::new(fmath::cos(start + sweep), fmath::sin(start + sweep)) * radius;
    if end.distance(b) > tol.min(ARC_END) {
        return None;
    }
    let angular = tol / radius;
    if sweep.abs() > TAU + angular || sweep.abs() < angular {
        return None;
    }
    let sweep = if a.distance(b) < tol {
        if (sweep.abs() - TAU).abs() > angular {
            return None;
        }
        sweep.signum() * TAU
    } else {
        sweep
    };
    Some(Seg2::Arc {
        centre,
        radius,
        start: principal(start),
        sweep,
    })
}

/// Whether `l` is rational: its weights not all equal. Only a rational curve can be an exact
/// arc: a short span of a polynomial spline lies within `tol` of its osculating circle yet
/// stays the free-form curve it is (the pin's rule in `prism::read::read_pieces`).
fn is_rational(l: &NurbsCurve<3>) -> bool {
    l.weights()
        .is_some_and(|w| w.first().is_some_and(|f| w.iter().any(|x| x != f)))
}

/// The circle through three points: its centre and radius.
fn through(p: Point2, q: Point2, r: Point2) -> Option<(Point2, f64)> {
    let (b, c) = (q - p, r - p);
    let d = 2.0 * (b.x * c.y - b.y * c.x);
    let (bb, cc) = (b.length_squared(), c.length_squared());
    let centre = p + Vec2::new((c.y * bb - b.y * cc) / d, (b.x * cc - c.x * bb) / d);
    let radius = centre.distance(p);
    (radius.is_finite() && radius > 0.0).then_some((centre, radius))
}

/// A rational `curve` over `extent` (its form `l` in `target`'s coordinates) in a plane
/// parallel to `target` that is a circular arc: the circle through its start and its points
/// 5/16 and 11/16 along (a proposal only), its image proved on it ([`support_arc`]). The
/// pin's `prism::read::read_pieces` with `through_three` and `arc` (`whole`).
fn parallel_arc(
    curve: &Curve,
    extent: Extent1d,
    l: &NurbsCurve<3>,
    target: &Frame,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Seg2>, SketchProjectionError> {
    if !is_rational(l) {
        return Ok(None);
    }
    // the height test of each control point, and the four points proposing the circle
    charge(budget, stop, l.points().len() + 4)?;
    if !level(l, target, tol) {
        return Ok(None);
    }
    let (lo, hi) = (extent.min(), extent.max());
    let at = |f: f64| local2(target, curve.point(lo + (hi - lo) * f));
    let (a, b) = (at(0.0), at(1.0));
    let (Some((centre, radius)), Some(flat)) =
        (through(a, at(5.0 / 16.0), at(11.0 / 16.0)), flattened(l))
    else {
        return Ok(None);
    };
    support_arc_metered(&flat, centre, radius, (a, b), tol, budget, stop)
}

/// `curve` over `extent` read in the `target` plane exactly, for a sketch to project it: a
/// line as the line between its ends' images; a circle whose plane is parallel to the
/// target (its radius times the sine between the normals within `tol`) as its arc, and a
/// rational curve in a parallel plane proved on a circle as that arc (`parallel_arc`), a
/// whole turn one arc; any other curve as its exact NURBS form with its control points moved
/// into the plane (the square projection is affine, so the image is exact). `None` for a
/// tolerance not finite and positive or a form not finite. The pin's
/// `spline_projection::project_curve` over `prism::read::planar_curves`; an scx edge carries
/// its exact curve, so of the pin's reading of a net only the rational arc is needed.
///
/// Work is charged to `budget` (`stop` polled at each charge): one unit per point evaluated,
/// per control point moved into the plane and per control point tested, and the arc
/// certificate's own work ([`EDGE_WORK`] at most). The pin's `project_curve` and
/// `project_curve_within` in one: the pin's plain form reads no net past 4096 controls and its
/// `_within` form charges such a net to the body's `NET_WORK` (small nets free); here every
/// net is read and charged, and a budget too small refuses.
///
/// # Errors
///
/// [`SketchProjectionError::Exhausted`] and [`SketchProjectionError::Stopped`].
pub fn read_in_plane(
    curve: &Curve,
    extent: Extent1d,
    target: &Frame,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<SketchPiece>>, SketchProjectionError> {
    if !(tol.is_finite() && tol > 0.0) {
        return Ok(None);
    }
    let (lo, hi) = (extent.min(), extent.max());
    Ok(match curve {
        Curve::Line(_) => {
            charge(budget, stop, 2)?;
            let (a, b) = (
                local2(target, curve.point(lo)),
                local2(target, curve.point(hi)),
            );
            (a.x.is_finite() && a.y.is_finite() && b.x.is_finite() && b.y.is_finite())
                .then(|| vec![SketchPiece::Seg(Seg2::Line { a, b })])
        }
        Curve::Circle(c)
            if c.radius().mm() * Vec3::from(c.frame().z()).cross(target.z().into()).length()
                <= tol =>
        {
            charge(budget, stop, 1)?;
            let f = c.frame();
            let flip = Vec3::from(f.z()).dot(target.z().into()).signum();
            let x = Vec3::from(f.x());
            let phase = fmath::atan2(x.dot(target.y().into()), x.dot(target.x().into()));
            let turn = flip * c.sense().sign();
            Some(vec![SketchPiece::Seg(Seg2::Arc {
                centre: local2(target, f.origin()),
                radius: c.radius().mm(),
                start: principal(phase + turn * lo),
                sweep: turn * (hi - lo),
            })])
        }
        _ => {
            let Some(l) = local_form(curve, extent, target) else {
                return Ok(None);
            };
            charge(budget, stop, l.points().len())?;
            if let Some(arc) = parallel_arc(curve, extent, &l, target, tol, budget, stop)? {
                return Ok(Some(vec![SketchPiece::Seg(arc)]));
            }
            let points = l.points().iter().map(|p| [p[0], p[1]]).collect();
            NurbsCurve::new(
                l.knot_vector().clone(),
                points,
                l.weights().map(<[f64]>::to_vec),
            )
            .ok()
            .map(|s| vec![SketchPiece::Spline(s)])
        }
    })
}

/// A NURBS edge curve over `extent` read in `frame`'s plane as the one [`Segment`] it is,
/// from `ends[0]` (the image of its point at `extent`'s start) to `ends[1]`: the pin's
/// `prism::read::read_pieces` for one edge of a planar face, with `line_span`, `circle_span`
/// and `arc`, and `free_form` for a single polynomial span. Each reading is proved, never
/// fitted:
///
/// - the curve lies in a plane parallel to `frame` within `zone` ([`has_parallel_projection`]),
///   and its ends lie within `zone` of `ends`;
/// - a line: its image's control points all within `zone` of the chord and running along it
///   one way ([`Curve::line_within`], the curve lies in their hull), the chord longer than
///   `zone`;
/// - else, for a rational curve only, a circular arc: the circle through three of its points
///   proposed, the image proved within `zone` of it ([`on_circle`]) and its sweep proved
///   ([`arc_sweep`]), as [`read_in_plane`]'s arcs; a whole turn is the [`Segment::circle`];
/// - else, for one rational quadratic span, the arc of the ellipse it is ([`conic_segment`],
///   the pin's `free_form` reading it as its `Seg2::Conic`);
/// - else one polynomial span of degree at most 3 is the cubic it is (a lower degree raised
///   exactly), and one of degree 4 to [`crate::MAX_BEZIER_DEGREE`] the [`Segment::Bezier`] it
///   is (the pin's `Seg2::Bezier`), its end points `ends`.
///
/// `None` for anything else: several free-form spans, a degree past
/// [`crate::MAX_BEZIER_DEGREE`], a rational curve that is no circle and no one-span conic arc
/// ([`conic_segment`]; scx's [`Segment`] carries no rational spline), a `zone` not finite and
/// positive, or a form not finite. The pin's reading tolerance scales with the body; here it
/// is the caller's `zone`, which also bounds the bend (the pin's `bend_tol`), so a rational
/// span within `zone` of its chord is that line, as the pin's `arc_before_line` reads it.
#[must_use]
pub fn edge_segment(
    curve: &Curve,
    extent: Extent1d,
    frame: &Frame,
    ends: [Point2; 2],
    zone: f64,
) -> Option<Segment> {
    let l = edge_form(curve, extent, frame, ends, zone)?;
    let flat = flattened(&l)?;
    read_whole(curve, extent, frame, (&l, &flat), ends, zone)
}

/// [`edge_segment`]'s reading of an edge whose checks passed ([`edge_form`]), `forms` its form
/// in the frame and that form's image on the plane: one line or one circular arc where it is
/// proved to be one ([`line_or_arc`]), else the free-form segment its one span is
/// ([`one_span`]).
fn read_whole(
    curve: &Curve,
    extent: Extent1d,
    frame: &Frame,
    (l, flat): (&NurbsCurve<3>, &NurbsCurve<3>),
    ends: [Point2; 2],
    zone: f64,
) -> Option<Segment> {
    if let Some(whole) = line_or_arc(curve, extent, frame, flat, ends, zone) {
        return Some(whole);
    }
    one_span(l, flat, ends)
}

/// The checks every edge read makes once, before its route is chosen: the curve over
/// `extent` lies in a plane parallel to `frame` within `zone` ([`has_parallel_projection`],
/// which refuses a `zone` not finite and positive) and its ends lie within `zone` of `ends`.
/// Its exact form in `frame`'s coordinates ([`local_form`]), or `None` where a check fails.
fn edge_form(
    curve: &Curve,
    extent: Extent1d,
    frame: &Frame,
    ends: [Point2; 2],
    zone: f64,
) -> Option<NurbsCurve<3>> {
    if !parallel(curve, extent, frame, zone) {
        return None;
    }
    let [s, e] = ends;
    if !(local2(frame, curve.point(extent.min())).distance(s) <= zone
        && local2(frame, curve.point(extent.max())).distance(e) <= zone)
    {
        return None;
    }
    local_form(curve, extent, frame)
}

/// The whole edge (`flat`, its image in `frame`'s plane) as one line or one circular arc,
/// each proved, never fitted: the line where its image's control points all lie within `zone`
/// of the chord and run along it one way, the chord longer than `zone` (the pin's
/// `line_span` over every span); else, for a rational curve only, the arc of the circle
/// through three of its points, proved on within `zone` ([`support_arc`], the pin's
/// `proved`). `None` where the edge is neither: each test decides what the curve is, so
/// `None` is that answer, not a refusal to be asked again.
fn line_or_arc(
    curve: &Curve,
    extent: Extent1d,
    frame: &Frame,
    flat: &NurbsCurve<3>,
    ends: [Point2; 2],
    zone: f64,
) -> Option<Segment> {
    use core::f64::consts::TAU;
    let [s, e] = ends;
    let image = Curve::Nurbs(std::sync::Arc::new(flat.clone()));
    if s.distance(e) > zone && image.line_within(flat.domain(), zone).is_some() {
        return Some(Segment::line(s, e));
    }
    if !is_rational(flat) {
        return None;
    }
    let (lo, hi) = (extent.min(), extent.max());
    let at = |f: f64| local2(frame, curve.point(lo + (hi - lo) * f));
    let (a, b) = (
        local2(frame, curve.point(lo)),
        local2(frame, curve.point(hi)),
    );
    let (centre, radius) = through(a, at(5.0 / 16.0), at(11.0 / 16.0))?;
    let Some(Seg2::Arc { sweep, .. }) = support_arc(flat, centre, radius, (a, b), zone) else {
        return None;
    };
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    // a whole turn starts at the edge's vertex (PF1373)
    Some(if sweep.abs() == TAU {
        Segment::circle_seamed_at(centre, radius, s, sense)?
    } else {
        Segment::arc(centre, s, e, sense)
    })
}

/// An edge of one Bezier span that is no line and no circular arc, as the free-form segment
/// it is, from `ends[0]` to `ends[1]` (the pin's `free_form`): a rational quadratic span the
/// conic arc it is ([`conic_segment`]); a polynomial span of degree at most 3 the cubic it is
/// (a lower degree raised exactly), of degree 4 to [`crate::MAX_BEZIER_DEGREE`] its
/// [`Segment::Bezier`]. `None` for several spans and for any other span.
fn one_span(l: &NurbsCurve<3>, flat: &NurbsCurve<3>, ends: [Point2; 2]) -> Option<Segment> {
    let [s, e] = ends;
    if is_rational(l) {
        let spans = scx_nurbs::bezier::bezier_spans(flat)?;
        let [span] = spans.as_slice() else {
            return None;
        };
        return conic_segment(span, s, e);
    }
    let one_span = flat.knot_vector().breakpoints().count() == 2;
    if !one_span || flat.degree() > MAX_BEZIER_DEGREE {
        return None;
    }
    if flat.degree() > 3 {
        // the pin's `free_form` `Seg2::Bezier`: the span as the Bézier it is
        return bezier_segment(flat, s, e);
    }
    let cubic = flat.elevate(3 - flat.degree()).ok()?;
    let p = |i: usize| cubic.points().get(i).map(|q| Point2::new(q[0], q[1]));
    Some(Segment::cubic(s, p(1)?, p(2)?, e))
}

/// One polynomial Bézier span `span` (degree 4 or more) as its [`Segment::Bezier`] from
/// `start` to `end` (within the reading zone of its own end points, which they replace).
fn bezier_segment(span: &NurbsCurve<3>, start: Point2, end: Point2) -> Option<Segment> {
    let mut pts: Vec<Point2> = span
        .points()
        .iter()
        .map(|q| Point2::new(q[0], q[1]))
        .collect();
    *pts.first_mut()? = start;
    *pts.last_mut()? = end;
    Segment::bezier(&pts)
}

/// The held conic arc [`Segment::Conic`] from `start` to `end` about `apex` with middle weight
/// `weight` below 1, as the circular arc it is within `zone`, proved, never fitted: the circle
/// through its ends and its middle proposed, the rational quadratic proved on it and its sweep
/// proved ([`support_arc`], the pin's `prism::read::circle_span` and `arc`, which read a
/// rational span's circle the same way because its pieces carry no axes). `None` for a conic
/// that is not proved on that circle (an ellipse's arc, or one past the certificate's work).
pub(crate) fn conic_circle_arc(
    start: Point2,
    apex: Point2,
    end: Point2,
    weight: f64,
    zone: f64,
) -> Option<Segment> {
    if !(weight > 0.0 && weight < 1.0) {
        return None;
    }
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).ok()?;
    let points = [start, apex, end].iter().map(|p| [p.x, p.y, 0.0]).collect();
    let l = NurbsCurve::new(knots, points, Some(vec![1.0, weight, 1.0])).ok()?;
    // the middle, `s = 1/2`: (start + 2 w apex + end) / (2 + 2 w)
    let over = 1.0 / (2.0 + 2.0 * weight);
    let mid = Point2::new(
        (start.x + 2.0 * weight * apex.x + end.x) * over,
        (start.y + 2.0 * weight * apex.y + end.y) * over,
    );
    let (centre, radius) = through(start, mid, end)?;
    let Seg2::Arc { sweep, .. } = support_arc(&l, centre, radius, (start, end), zone)? else {
        return None;
    };
    let sense = if sweep > 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Some(Segment::arc(centre, start, end, sense))
}

/// One rational quadratic Bezier span (homogeneous control points `(w P, w)`) as the arc of
/// the ellipse it is, from `start` to `end` (within the reading zone of the span's own end
/// points): the pin's `prism::read::free_form` for a rational span of three control points,
/// its `Seg2::Conic` with the middle weight over the end weights' geometric mean. The ellipse
/// is [`crate::conic_ellipse`]'s exact construction from the span's control points, which
/// certifies its own rounding.
///
/// A middle weight past 1 is a hyperbola's arc ([`Segment::Conic`], its rational form as
/// it is), and a weight of exactly 1 a parabola, the polynomial quadratic of the same control
/// points raised exactly to its [`Segment::Cubic`]. Below 1, an ellipse whose axes are not
/// certified (within [`crate::conic_ellipse`]'s margin of 1) is held as its rational form
/// too, as the pin reads it as its `Seg2::Conic` (PF1614).
///
/// `None` for any other span.
fn conic_segment(span: &[([f64; 3], f64)], start: Point2, end: Point2) -> Option<Segment> {
    let [(h0, w0), (h1, w1), (h2, w2)] = *span else {
        return None;
    };
    if !(w0 > 0.0 && w1 > 0.0 && w2 > 0.0) {
        return None;
    }
    let at = |h: [f64; 3], w: f64| Point2::new(h[0] / w, h[1] / w);
    let w = w1 / (w0 * w2).sqrt();
    Segment::conic_between([at(h0, w0), at(h1, w1), at(h2, w2)], w, [start, end])
}

/// A NURBS edge curve over `extent` read in `frame`'s plane as the segments it is, from
/// `ends[0]` to `ends[1]` (the pin's `prism::read::read_pieces` with `each_span`). The route is
/// chosen from the curve's form, with the checks every read makes ([`edge_form`]) made once:
///
/// - one Bezier span: the one segment [`edge_segment`] reads;
/// - several spans: one line or one circular arc where the whole edge is proved to be one
///   ([`line_or_arc`]); else one segment per span (the pin's `span_by_span`), for a polynomial
///   curve of degree at most [`crate::MAX_BEZIER_DEGREE`] or a rational quadratic one.
///
/// Read span by span, a rational span is the conic arc it is ([`conic_segment`]); a polynomial
/// span is the line along its chord where its control points are within `zone` of it and run
/// along it one way ([`Curve::line_within`]), else the cubic it is (a lower degree raised
/// exactly) or, past degree 3, its [`Segment::Bezier`]; each segment starts where the one
/// before ended, an inner span's end its last control point. A span lying within `zone` of its
/// start (every control point) is left out, as the pin leaves out a span whose ends meet; one
/// whose ends meet but whose hull reaches farther (a loop) is not read (the pin drops it on its
/// ends alone).
///
/// The pin writes this as `proved`, then `free_form`, then `span_by_span` chained on refusal;
/// `free_form` reads one span only and `span_by_span` two or more, so the span count chooses
/// between them up front, and `proved` (with the line before it) is the exact test of whether
/// the whole edge is one line or arc. Nothing is read twice and no read is a retry (PF1207).
///
/// `None` where the curve is not in a plane parallel to `frame` within `zone` or its ends lie
/// past `zone` from `ends`; for one span, where [`edge_segment`] reads nothing; for several,
/// where the curve is rational of a degree other than 2 or has a span that is no conic arc, is
/// of degree past [`crate::MAX_BEZIER_DEGREE`], or keeps fewer than two spans once the ones
/// within `zone` of a point are left out.
#[must_use]
pub fn edge_segments(
    curve: &Curve,
    extent: Extent1d,
    frame: &Frame,
    ends: [Point2; 2],
    zone: f64,
) -> Option<Vec<Segment>> {
    let l = edge_form(curve, extent, frame, ends, zone)?;
    let flat = flattened(&l)?;
    if l.knot_vector().breakpoints().count() <= 2 {
        return read_whole(curve, extent, frame, (&l, &flat), ends, zone).map(|g| vec![g]);
    }
    if let Some(whole) = line_or_arc(curve, extent, frame, &flat, ends, zone) {
        return Some(vec![whole]);
    }
    span_by_span(&l, ends, zone)
}

/// [`edge_segments`]'s read of a curve of several spans span by span (the pin's
/// `span_by_span`); `l` is its form in the frame ([`edge_form`]).
fn span_by_span(l: &NurbsCurve<3>, ends: [Point2; 2], zone: f64) -> Option<Vec<Segment>> {
    let [s, e] = ends;
    let rational = is_rational(l);
    if l.degree() > MAX_BEZIER_DEGREE || (rational && l.degree() != 2) {
        return None;
    }
    let degree = l.degree();
    let mut spans = Vec::new();
    for span in scx_nurbs::bezier::bezier_spans(l)? {
        let pts: Vec<Point2> = span
            .iter()
            .map(|&(q, w)| Point2::new(q[0] / w, q[1] / w))
            .collect();
        let first = *pts.first()?;
        if pts.iter().all(|q| q.distance(first) <= zone) {
            continue;
        }
        if pts.last()?.distance(first) <= zone {
            return None;
        }
        spans.push((pts, span));
    }
    if spans.len() < 2 {
        return None;
    }
    let bezier = KnotVector::new(
        degree,
        [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat(),
    )
    .ok()?;
    let count = spans.len();
    let mut out = Vec::with_capacity(count);
    let mut start = s;
    for (i, (pts, homogeneous)) in spans.into_iter().enumerate() {
        let end = if i + 1 == count { e } else { *pts.last()? };
        // a rational span is read as the conic it is, as the pin's `free_form` reads it in
        // `span_by_span`; one that is no ellipse's arc is not read
        if rational {
            out.push(conic_segment(&homogeneous, start, end)?);
            start = end;
            continue;
        }
        let points = pts.iter().map(|q| [q.x, q.y, 0.0]).collect();
        let span = NurbsCurve::new(bezier.clone(), points, None).ok()?;
        let image = Curve::Nurbs(std::sync::Arc::new(span.clone()));
        out.push(if image.line_within(span.domain(), zone).is_some() {
            Segment::line(start, end)
        } else if degree > 3 {
            bezier_segment(&span, start, end)?
        } else {
            let cubic = span.elevate(3 - degree).ok()?;
            let p = |i: usize| cubic.points().get(i).map(|q| Point2::new(q[0], q[1]));
            Segment::cubic(start, p(1)?, p(2)?, end)
        });
        start = end;
    }
    Some(out)
}

/// Whether `curve` over `extent` is proved to lie in a plane parallel to `target` within `tol`:
/// every control point of its exact form at the first's height within `tol` past its rounding
/// (the curve lies in their hull).
///
/// One-sided: `true` is a proof, `false` is only that there is none, never that the curve leaves
/// every such plane. It is `false` too for a curve with no exact form (a circle past one turn,
/// a form that overflows), for a net whose control points stand off the plane farther than the
/// curve does, for a `tol` inside the rounding of far coordinates, and for a `tol` not finite
/// and positive. A caller may read the edge by another route on `false`, or not read it; it
/// may not conclude that the edge is out of plane.
///
/// The pin's `spline_projection::has_parallel_projection` (its
/// `prism::read::parallel_curves`, which reads the same net with the same height check).
///
/// One unit is charged to `budget` (`stop` polled) for each control point of the form read
/// and each tested. The pin's plain and `_within` forms in one: the pin reads no net past 4096
/// controls in its plain form and charges such a net to the body's `NET_WORK` in its
/// `_within` form; here every net is read and charged.
///
/// # Errors
///
/// [`SketchProjectionError::Exhausted`] and [`SketchProjectionError::Stopped`].
pub fn has_parallel_projection(
    curve: &Curve,
    extent: Extent1d,
    target: &Frame,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SketchProjectionError> {
    if !(tol.is_finite() && tol > 0.0) {
        return Ok(false);
    }
    let Some(l) = local_form(curve, extent, target) else {
        return Ok(false);
    };
    charge(budget, stop, 2 * l.points().len())?;
    Ok(level(&l, target, tol))
}

/// [`has_parallel_projection`] for the readers that take no caller budget: one-sided as it is,
/// so a reader answers `None` (not read) on `false`.
fn parallel(curve: &Curve, extent: Extent1d, target: &Frame, tol: f64) -> bool {
    tol.is_finite()
        && tol > 0.0
        && local_form(curve, extent, target).is_some_and(|l| level(&l, target, tol))
}

/// Whether every control point of `l` (a form in `target`'s coordinates) is at the first's
/// height within `tol` past its rounding.
fn level(l: &NurbsCurve<3>, target: &Frame, tol: f64) -> bool {
    let o = origin_length(target);
    let mut heights = l.points().iter().map(|p| {
        let error = (p[0].abs() + p[1].abs() + p[2].abs() + o) * f64::EPSILON * 256.0;
        (p[2], error)
    });
    let Some((first, _)) = heights.next() else {
        return false;
    };
    heights.all(|(h, error)| (h - first).abs() + error <= tol)
}

/// The image of a whole ellipse ([`project_ellipse`]) when `extent` is one turn, else
/// `Ok(None)`: a partial one keeps its exact spline form. The pin's
/// `spline_projection::full_ellipse_projection`; its checks that a separate NURBS form is a
/// clamped closed turn are not needed, as an scx ellipse is its own angle-parametrised curve.
///
/// One turn is `extent`'s length equal to `TAU` up to the rounding of its ends: an edge seamed
/// off angle 0 runs over `[a, a + TAU]` as rounded (a drafted cylinder's rim), whose length can
/// be `TAU` and an ulp. The pin reads such an edge whole by its closed NURBS form over the same
/// interval (sc-911 G4, PF4602); its form-less arm asks for `TAU` exactly, as this did.
///
/// # Errors
///
/// As [`project_ellipse`].
pub fn project_full_ellipse(
    ellipse: &Ellipse,
    extent: Extent1d,
    target: &Frame,
    max_coord: f64,
) -> Result<Option<SketchImage>, SketchProjectionError> {
    if !is_one_turn(extent) {
        return Ok(None);
    }
    project_ellipse(
        ellipse.frame(),
        [ellipse.semi_x().mm(), ellipse.semi_y().mm()],
        target,
        max_coord,
    )
}

/// Whether `extent` is one turn: its length `TAU` within two units in the last place of its
/// larger end (each end rounded once when the extent was stated as `[a, a + TAU]`).
fn is_one_turn(extent: Extent1d) -> bool {
    let (lo, hi) = (extent.min(), extent.max());
    let end = lo.abs().max(hi.abs()).max(core::f64::consts::TAU);
    ((hi - lo) - core::f64::consts::TAU).abs() <= 2.0 * f64::EPSILON * end
}

/// A circular edge projected onto `target` ([`project_arcs`]): a native circle as its arc in
/// its own plane; another curve when it is rational and proved on the circle its samples
/// propose ([`circle_plane`] through 17 even samples; its exact form within `tol` of that
/// circle and its sweep proved, [`support_arc`]). Samples
/// never decide the circle's closure, radius or extent. `Ok(None)` when it is no such arc.
/// The pin's `spline_projection::circle_projection` (ops `circle_edge`).
///
/// # Errors
///
/// As [`project_arcs`]; [`SketchProjectionError::Exhausted`] and
/// [`SketchProjectionError::Stopped`] (one unit charged per sample, per control point read and
/// tested, and the arc certificate's work).
pub fn circle_edge(
    curve: &Curve,
    extent: Extent1d,
    target: &Frame,
    tol: f64,
    max_coord: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    let (lo, hi) = (extent.min(), extent.max());
    if let Curve::Circle(c) = curve {
        let s = c.sense().sign();
        let arc = Seg2::Arc {
            centre: Point2::new(0.0, 0.0),
            radius: c.radius().mm(),
            start: s * lo,
            sweep: s * (hi - lo),
        };
        return project_arcs(c.frame(), target, &[arc], max_coord);
    }
    if !(tol.is_finite() && tol > 0.0) || matches!(curve, Curve::Line(_)) {
        return Ok(None);
    }
    charge(budget, stop, 17)?;
    let samples: Vec<Point3> = (0..=16)
        .map(|i| curve.point(lo + (hi - lo) * f64::from(i) / 16.0))
        .collect();
    let Some(source) = circle_plane(&samples) else {
        return Ok(None);
    };
    let Some(l) = local_form(curve, extent, &source) else {
        return Ok(None);
    };
    charge(budget, stop, l.points().len() + 2)?;
    if !is_rational(&l) {
        return Ok(None);
    }
    let ends = (
        local2(&source, curve.point(lo)),
        local2(&source, curve.point(hi)),
    );
    let radius = Vec2::new(ends.0.x, ends.0.y).length();
    match support_arc_metered(&l, Point2::new(0.0, 0.0), radius, ends, tol, budget, stop)? {
        Some(arc) => project_arcs(&source, target, &[arc], max_coord),
        None => Ok(None),
    }
}

/// A boundary of a cylinder (frame `support`, its z the axis, and `radius`) projected along
/// its axis onto `target`: the arc of the support's own circle that `curve` over `extent`
/// runs, when its axis is parallel to the target's normal ([`PARALLEL`]) and the image of its
/// exact form is proved within `tol` of that circle with its sweep ([`support_arc`]); its ends are moved onto the circle (each within `tol` of where it was). A
/// whole turn is one arc. `None` for a line, a tilted axis, or a curve not proved on the
/// circle. The circle comes from the support, never a fit. The pin's
/// `spline_projection::cylinder_projection` (its `prism::read::circular_boundary`).
#[must_use]
pub fn cylinder_projection(
    curve: &Curve,
    extent: Extent1d,
    (support, radius): (&Frame, f64),
    target: &Frame,
    tol: f64,
) -> Option<Vec<Seg2>> {
    if !(tol.is_finite() && tol > 0.0 && radius.is_finite() && radius > tol)
        || matches!(curve, Curve::Line(_))
    {
        return None;
    }
    let tilt = Vec3::from(support.z()).cross(target.z().into()).length();
    if !(tilt.is_finite() && tilt <= PARALLEL) {
        return None;
    }
    let centre = local2(target, support.origin());
    let l = flattened(&local_form(curve, extent, target)?)?;
    let onto = |p: Point2| {
        let d = p - centre;
        let length = d.length();
        let q = centre + d * (radius / length);
        (length.is_finite() && length > tol && q.distance(p) <= tol).then_some(q)
    };
    let a = onto(local2(target, curve.point(extent.min())))?;
    let b = onto(local2(target, curve.point(extent.max())))?;
    support_arc(&l, centre, radius, (a, b), tol).map(|arc| vec![arc])
}

/// `curve` over `extent` read in `target` as the arc of the circle its ends and its directions
/// there give: the circle through both ends that touches the curve at its start
/// ([`tangent_arc_centre_2d`]) and is square to the radius at its end too
/// ([`is_square_to_radius_2d`], the pin's `1e-6`), the curve's image proved within `tol` of
/// it with its sweep ([`support_arc`]). The circle comes from the curve's own end data, never
/// from a fit through its points. A variable round's end is such a curve: it ends on the
/// round's ball there, square to its two faces, so the circle is that ball's.
///
/// `Ok(None)` for a line, a `tol` not finite and positive, ends within `tol` of each other, an
/// end with no direction in the plane, a start direction along the chord, an end direction
/// not square to the radius, a circle standing off its chord by no more than `tol` (the curve
/// is as much its chord), or a curve not proved on the circle. The caller checks that the
/// curve lies in a plane parallel to `target` ([`has_parallel_projection`]). The pin's
/// `spline_projection::end_tangent_circle_projection` (ops and kernel); its ends are the
/// curve's own (an scx edge's curve ends on its vertices).
///
/// # Errors
///
/// [`SketchProjectionError::Exhausted`] and [`SketchProjectionError::Stopped`]: two units for
/// the end jets, one per control point read, and the arc certificate's work.
pub fn end_tangent_circle(
    curve: &Curve,
    extent: Extent1d,
    target: &Frame,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Seg2>, SketchProjectionError> {
    if !(tol.is_finite() && tol > 0.0) || matches!(curve, Curve::Line(_)) {
        return Ok(None);
    }
    charge(budget, stop, 2)?;
    // each end and its direction there read on the curve's own side of a knot
    let start = curve.jet::<1>(extent.min(), Approach::Above);
    let end = curve.jet::<1>(extent.max(), Approach::Below);
    let along = |v: Vec3| {
        let d = [v.dot(target.x().into()), v.dot(target.y().into())];
        unit_between_2d([0.0, 0.0], d).ok()
    };
    let (a, b) = (local2(target, start.point), local2(target, end.point));
    let (Some(leaving), Some(arriving)) = (along(start.d[0]), along(end.d[0])) else {
        return Ok(None);
    };
    let chord = a.distance(b);
    if !(chord.is_finite() && chord > tol) {
        return Ok(None);
    }
    let Ok(circle) = tangent_arc_centre_2d([a.x, a.y], [b.x, b.y], leaving) else {
        return Ok(None);
    };
    if is_square_to_radius_2d(circle.centre, [b.x, b.y], arriving) != Ok(true) {
        return Ok(None);
    }
    // how far the arc stands off its chord, r (1 - cos h) for the angle h between the start
    // direction and the chord, written so that a shallow arc keeps its digits
    let u = (b - a) / chord;
    let (cos, sin) = (
        leaving[0] * u.x + leaving[1] * u.y,
        leaving[0] * u.y - leaving[1] * u.x,
    );
    let radius = circle.radius;
    let rise = if cos > 0.0 {
        radius * sin * sin / (1.0 + cos)
    } else {
        radius * (1.0 - cos)
    };
    if !(rise.is_finite() && rise > tol) {
        return Ok(None);
    }
    let Some(l) = local_form(curve, extent, target) else {
        return Ok(None);
    };
    charge(budget, stop, l.points().len())?;
    let Some(flat) = flattened(&l) else {
        return Ok(None);
    };
    let centre = Point2::new(circle.centre[0], circle.centre[1]);
    support_arc_metered(&flat, centre, radius, (a, b), tol, budget, stop)
}

/// `curve` over `extent` projected onto `target` as sketch geometry: a whole ellipse as its
/// image ([`project_full_ellipse`]); else its exact reading ([`read_in_plane`]), a free-form
/// one first offered the circle certificate ([`circle_edge`]); else classified
/// ([`classify_pieces`] within `limit` and `max_coord`), a rational spline of degree above 2
/// first refitted as a cubic proved within `tol` of it ([`sketch_cubic`]). `Ok(None)` when it is not read. The
/// pin's ops `spline_projection::projected_edge` and `projected_part` over a curve.
///
/// # Errors
///
/// As [`project_full_ellipse`], [`circle_edge`], [`sketch_cubic`] and [`classify_pieces`].
/// The work of each part is charged to `budget` (`stop` polled): the pin's
/// `projected_edge_within` for a curve, every net charged (the pin charges only nets past 4096
/// controls, to the body's `NET_WORK`, and refuses an edge past 9500 controls or of degree
/// above 9 past 4096: here the budget alone bounds the work).
pub fn project_edge_curve(
    curve: &Curve,
    extent: Extent1d,
    target: &Frame,
    tol: f64,
    limit: usize,
    max_coord: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    if let Curve::Ellipse(e) = curve
        && let Some(image) = project_full_ellipse(e, extent, target, max_coord)?
    {
        return Ok(Some(vec![image]));
    }
    let Some(pieces) = read_in_plane(curve, extent, target, tol, budget, stop)? else {
        return Ok(None);
    };
    let free_form = pieces.iter().any(|p| {
        matches!(
            p,
            SketchPiece::Spline(_) | SketchPiece::Seg(Seg2::Cubic { .. } | Seg2::Bezier(_))
        )
    });
    if free_form
        && let Some(images) = circle_edge(curve, extent, target, tol, max_coord, budget, stop)?
    {
        return Ok(Some(images));
    }
    let pieces = pieces
        .into_iter()
        .map(|p| match p {
            SketchPiece::Spline(s) => sketch_cubic(s, tol, budget, stop).map(SketchPiece::Spline),
            other @ SketchPiece::Seg(_) => Ok(other),
        })
        .collect::<Result<Vec<_>, _>>()?;
    classify_pieces(target, &pieces, limit, max_coord, budget, stop).map(Some)
}

/// `spline` as a sketch holds it: itself when of degree 2 or less or polynomial. A sketch
/// piece holds a rational span only as a conic, so a rational spline of degree above 2 is
/// lowered to degree 2 where [`NurbsCurve::reduce_degree`] certifies that within `zone` (a
/// raised conic); otherwise such a spline (a G2 round's section, an exact rational Bézier of degree
/// 7) is refitted as the polynomial cubic B-spline through its ends, leaving and reaching
/// them along its own end directions, with every span proved within `zone` of it at the same
/// parameter ([`scx_nurbs::fit::fit_within`]: the certificate counts every rounding, none is
/// sampled). One route in every proofs mode. The pin's projected edge is SMLib's polynomial
/// cubic already, so it never meets this case; the exact rational profile is row PF4671.
///
/// # Errors
///
/// [`SketchProjectionError::Unfitted`] when no fit is proved within `zone` (the search's cap,
/// floor or rounding); [`SketchProjectionError::Exhausted`] and
/// [`SketchProjectionError::Stopped`] from the fit's budget (one unit per evaluation).
pub fn sketch_cubic(
    spline: NurbsCurve<2>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<2>, SketchProjectionError> {
    use scx_nurbs::fit::{Ended, FitAim, FitError, fit_within};
    if spline.degree() <= 2 || spline.as_polynomial().is_some() {
        return Ok(spline);
    }
    if let Ok(lowered) = spline.reduce_degree(zone)
        && lowered.curve.degree() <= 2
    {
        return Ok(lowered.curve);
    }
    let domain = spline.domain();
    let end_direction = |u: f64, side: Approach| {
        spline
            .derivs::<2>(u, side)
            .ok()
            .map(|[_, d]| d)
            .filter(|d| d.iter().all(|x| x.is_finite()) && d.iter().any(|x| *x != 0.0))
    };
    let aim = FitAim {
        within: zone,
        degree: 3,
        start: end_direction(domain.min(), Approach::Above),
        end: end_direction(domain.max(), Approach::Below),
    };
    let fitted = fit_within(&spline, &aim, budget, stop).map_err(|e| match e {
        FitError::Exhausted(x) => SketchProjectionError::Exhausted(x),
        FitError::Stopped(x) => SketchProjectionError::Stopped(x),
        _ => SketchProjectionError::Unfitted {
            bound: f64::INFINITY,
        },
    })?;
    if fitted.ended != Ended::Within || fitted.bound.is_nan() || fitted.bound > zone {
        return Err(SketchProjectionError::Unfitted {
            bound: fitted.bound,
        });
    }
    Ok(fitted.curve)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spline(degree: usize, knots: &[f64], weights: Option<Vec<f64>>) -> NurbsCurve<2> {
        let n = knots.len() - degree - 1;
        #[allow(clippy::cast_precision_loss)]
        let points = (0..n).map(|i| [i as f64, 0.0]).collect();
        NurbsCurve::new(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            points,
            weights,
        )
        .unwrap()
    }

    /// The pin's `the_merge_cost_counts_distinct_interior_knots_on_every_control`
    /// (`curve::spline_projection`): each control for each distinct interior knot; a line
    /// (degree 1) or a rational spline (a weight other than 1) costs nothing.
    #[test]
    fn the_merge_cost_counts_distinct_interior_knots_on_every_control() {
        let simple = [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
        assert_eq!(merge_joints_cost(&spline(3, &simple, None)), 21);
        let doubled = [
            0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0, 4.0,
        ];
        assert_eq!(merge_joints_cost(&spline(3, &doubled, None)), 27);
        let line = [0.0, 0.0, 1.0, 2.0, 3.0, 3.0];
        assert_eq!(merge_joints_cost(&spline(1, &line, None)), 0);
        let mut weights = vec![1.0; 7];
        weights[3] = 2.0;
        assert_eq!(merge_joints_cost(&spline(3, &simple, Some(weights))), 0);
    }
}
