// Written for solidcorex. Apache-2.0.
//! Where a flat wall meets a round one (#24166): the curved joint between their mid-surfaces.
//! The halfway plane meets the halfway cylinder in a circle (the plane square to the axis: a
//! tube standing on a plate, a ring round a tube), an ellipse (across it at a slant), or lines
//! (along it: a rib on a tube) ([`plane_meets_cylinder`]). A bore through a flat wall crosses
//! its halfway plane in the same curve, the exact edge of the hole the sheet carries. An
//! ellipse is read in a sheet's frame as four exact rational quadratic quarters
//! ([`ellipse_in_frame`]); a round sheet's end is carried along the axis to the joint
//! ([`along_axis_to_plane`], [`onto_cylinder`]). A flat sheet ends on such a circle through
//! exact regions about it ([`circle_joint_bands`]), and reaches all the way round the wall
//! only when it covers the whole band beside it ([`band_coverage`]).
//!
//! | pin (`surface::mid_joint`) | here |
//! |---|---|
//! | `plane_meets_cylinder`: `Option`, `None` for a plane along the axis beyond the radius; lines that touch and a square cut within the kernel's zone tolerance | [`PlaneCylinder::Misses`]; within the [`Near`]'s coincidence. "Along the axis" stays the pin's working precision, `EFF_ZERO` |
//! | `Ellipse3`, `Conic2` with `[f64; 2]` points | [`Ellipse3`], [`Conic2`] with [`Point2`]s |
//! | `along_axis_to_plane`: `None` for an axis along the plane within the half degree | `None` for an axis that stays within coincidence of the plane's direction over the reach |
//! | `circle_on_plane(.., tol)` | [`circle_on_plane`] within the [`Near`]'s coincidence |
//! | `circle_joint_bands`: `Region2`s of full-circle arcs; a rim of no width when the joint's radius is the inner one | [`scx_planar::Region`]s of whole circles at a resolution; [`JointBands::rim`] `None` there (a ring of no width is no region) |
//! | `regions_area`, `regions_area_bounded`, `length_at_most` | [`Region::area`] summed, `Loop::signed_area_bounded`, `Segment::length_bound` |
//! | `band_coverage(.., tol)`, `area_left(.., tol)` | [`band_coverage`], [`area_left`] with the [`Near`]'s coincidence |
//! | ops `join_on_circles(shared, filled, filled_over, circles, tol)`, `covers`, `CircleJoints` | [`join_on_circles`], [`CircleJoints`]: the region Booleans `scx_planar::boolean_chorded` at the bands' resolution (the pin's fixed `1e-7`), with the budget and stop; a chorded result's basis kept |

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::certified::gamma;
use scx_num::frame::{Frame, Sense};
use scx_num::math::EFF_ZERO;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Loop, Region, RegionBooleanError, RegionOp, Segment, boolean_chorded};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::face_pair::OutwardPlane;
use crate::mid_joint::Line3;
use crate::mid_sheet::in_frame;
use crate::reach::{Near, finite, finite_point, positive, unit3};

/// An ellipse in space: its centre and two semi-axes at right angles (a circle when they are
/// equally long).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse3 {
    /// The centre.
    pub centre: Point3,
    /// The first semi-axis: from the centre to the ellipse, the longer one.
    pub major: Vec3,
    /// The second semi-axis, at right angles to the first.
    pub minor: Vec3,
}

/// Where a plane meets a cylinder: what the halfway plane of a flat wall and the halfway
/// cylinder of a round wall have in common (the curve their joint lies on), or where a bore
/// crosses a flat wall's halfway plane (the edge of the hole the sheet carries).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PlaneCylinder {
    /// The plane runs along the axis (the normal at right angles to it to working precision:
    /// a line tilted by any more leaves the cylinder): the lines it cuts the cylinder in, two,
    /// or one where it touches the cylinder within coincidence.
    Lines(Vec<Line3>),
    /// The plane crosses the axis: the exact ellipse, whose minor semi-axis is the radius and
    /// whose major one is the radius over the cosine of the angle `t` between the plane's
    /// normal and the axis.
    Ellipse {
        /// The curve.
        ellipse: Ellipse3,
        /// `r tan t` is within coincidence: the circle of the radius about the centre square
        /// to the axis lies within coincidence of the plane, and of the ellipse, everywhere
        /// (it leaves the plane by `r tan t cos p` at the angle `p` from the major axis; the
        /// semi-axes differ by `r (1 - cos t) / cos t`, no more than `r tan t`). A circle-only
        /// joint may be made on it.
        square: bool,
        /// The plane's normal and the axis are not parallel to working precision, however
        /// small the tilt: a bore so tilted opens the two faces of a wall in two ellipses side
        /// by side, a bore not tilted in one circle.
        tilted: bool,
    },
    /// The plane runs along the axis farther from it than the radius and coincidence.
    Misses,
}

/// Where `plane` meets the cylinder of `radius` about the axis through `axis_point` along
/// `axis`.
///
/// Along the axis (the unit normal `n` and the unit axis `a` at right angles to working
/// precision), the plane lies `d` from the axis and cuts the cylinder in the lines along `a`
/// through its foot on the plane moved `+-r sqrt((1 - d/r)(1 + d/r))` along `a x n`
/// (`sqrt(r^2 - d^2)`, without squaring `r`). Across it, the axis meets the plane at the
/// centre; the minor semi-axis `r` runs along `a x n` (any direction in the plane when the two
/// are parallel to working precision) and the major one `r / |a . n|` along `n x (a x n)`. A
/// plane tilted by a hair still gets its exact ellipse: no tolerance turns a section into
/// another.
///
/// # Errors
///
/// Refused for a plane, axis or radius that is not finite, a radius not above zero, a normal
/// or axis of no length, and ([`OutOfRange`](BodyqRefusal::OutOfRange)) for lines or an
/// ellipse that cannot be placed in finite numbers (a crossing so shallow the ellipse
/// overflows), or an ellipse whose centre, as placed, lies farther than coincidence from the
/// plane (an axis point so far from the plane that the travel to it rounds the plane's offset
/// away).
pub fn plane_meets_cylinder(
    plane: &OutwardPlane,
    axis_point: Point3,
    axis: Vec3,
    radius: Length,
    near: &Near,
) -> Result<PlaneCylinder, BodyqError> {
    finite_point(plane.point)?;
    finite_point(axis_point)?;
    let radius = positive(radius)?;
    let (n, a) = (unit3(plane.outward)?, unit3(axis)?);
    let cosine = a.dot(n);
    let zone = near.coincidence().mm();
    let far = || BodyqError::Refused(BodyqRefusal::OutOfRange);
    // The pin's working precision: a plane tilted by more than this crosses the axis.
    if cosine.abs() <= EFF_ZERO {
        // Along the axis: the axis's direction in the plane, and the way across it there.
        let along = unit3(a - n * cosine)?;
        let across = unit3(along.cross(n))?;
        let d = axis_point.distance_along(plane.point, n);
        if d.abs() > radius + zone {
            return Ok(PlaneCylinder::Misses);
        }
        let foot = axis_point - n * d;
        let lines: Vec<Line3> = if d.abs() >= radius - zone {
            vec![Line3 {
                point: foot,
                direction: along,
            }]
        } else {
            // sqrt(r^2 - d^2) as r sqrt((1 - q)(1 + q)), q = d / r in (-1, 1): no square of r
            // to overflow.
            let q = d / radius;
            let half = radius * ((1.0 - q) * (1.0 + q)).sqrt();
            [half, -half]
                .into_iter()
                .map(|s| Line3 {
                    point: foot + across * s,
                    direction: along,
                })
                .collect()
        };
        if !lines.iter().all(|l| l.point.is_finite()) {
            return Err(far());
        }
        return Ok(PlaneCylinder::Lines(lines));
    }
    // The axis meets the plane at the centre.
    let t = plane.point.distance_along(axis_point, n) / cosine;
    let centre = axis_point + a * t;
    // The exact ellipse whatever the tilt: the minor semi-axis along a x n, the major across
    // it. Only when a x n has no direction to working precision (the plane square to the
    // axis) will any direction in the plane do, and the ellipse is the circle.
    let across = a.cross(n);
    let (minor, major, tilted) = if let Ok(m) = unit3(across) {
        (m * radius, n.cross(m) * (radius / cosine.abs()), true)
    } else {
        let m = n.any_perp().as_vec();
        (m * radius, n.cross(m) * radius, false)
    };
    if !(centre.is_finite() && major.is_finite()) {
        return Err(far());
    }
    // The centre as placed must lie on the plane: an axis given far from where it meets the
    // plane carries a travel that rounds away the plane's own offset.
    if !near.within(centre.distance_along(plane.point, n)) {
        return Err(far());
    }
    // r tan t = r (sin t / cos t), sin t = |a x n| of the unit vectors: no square of the
    // radius to overflow. Not tilted: 0 exactly.
    let spread = if tilted {
        radius * (across.length() / cosine.abs())
    } else {
        0.0
    };
    Ok(PlaneCylinder::Ellipse {
        ellipse: Ellipse3 {
            centre,
            major,
            minor,
        },
        square: spread <= zone,
        tilted,
    })
}

/// A rational quadratic arc in a plane frame's coordinates: from `a` to `b` with the control
/// point `apex` weighted `w` (the ends weighted 1). A quarter of an ellipse is one exactly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Conic2 {
    /// Its start.
    pub a: Point2,
    /// Its control point.
    pub apex: Point2,
    /// Its end.
    pub b: Point2,
    /// The control point's weight.
    pub w: f64,
}

/// `ellipse` read in `frame` (dropped onto the frame's plane along its normal when it lies in
/// another, which keeps an ellipse an ellipse) as its four quarters, exact rational quadratic
/// arcs running counter-clockwise in the frame's coordinates: from the end of one semi-axis to
/// the next, the control point at the corner of the box the two span, weighted `cos 45`
/// degrees. Two conjugate semi-axes `U` and `V` give the ellipse `c + U cos t + V sin t`,
/// which those quarters are.
///
/// # Errors
///
/// Refused for an ellipse that is not finite, ([`NoDirection`](BodyqRefusal::NoDirection)) one
/// that is a segment or a point in the frame (its plane at right angles to the frame's), and
/// ([`FrameTooFar`](BodyqRefusal::FrameTooFar)) one so small for its distance from the
/// frame's origin that its quarters' points, placed in the frame's coordinates, no longer span
/// it (the area they span off its own by more than a millionth).
pub fn ellipse_in_frame(frame: &Frame, ellipse: &Ellipse3) -> Result<[Conic2; 4], BodyqError> {
    if !(ellipse.major.is_finite() && ellipse.minor.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let c = in_frame(frame, ellipse.centre)?;
    // A vector's coordinates: its components along the frame's axes, read directly (adding it
    // to a distant origin first would round a short vector away).
    let read = |v: Vec3| Vec2::new(v.dot(*frame.x()), v.dot(*frame.y()));
    let (u, mut v) = (read(ellipse.major), read(ellipse.minor));
    let turn = u.x * v.y - u.y * v.x;
    let size = (u.x.abs() + u.y.abs()).max(v.x.abs() + v.y.abs());
    // The pin's edge-on test: the semi-axes span a trillionth of their square.
    if !turn.is_finite() || turn.abs() <= size * size * 1e-12 {
        return Err(BodyqError::Refused(BodyqRefusal::NoDirection));
    }
    // Counter-clockwise: the second semi-axis a quarter turn on from the first.
    if turn < 0.0 {
        v = -v;
    }
    let at = |s: f64, t: f64| c + u * s + v * t;
    let (e0, e1, e2, e3) = (at(1.0, 0.0), at(0.0, 1.0), at(-1.0, 0.0), at(0.0, -1.0));
    // The points as placed: the semi-axes they span (half the way between opposite ends) must
    // still be the ellipse's. Far from the frame's origin, adding a short semi-axis to the
    // centre rounds it away, and the quarters would be a point or a segment.
    let (pu, pv) = ((e0 - e2) * 0.5, (e1 - e3) * 0.5);
    let placed = pu.x * pv.y - pu.y * pv.x;
    // The pin's millionth.
    if !(placed.is_finite() && (placed - turn.abs()).abs() <= turn.abs() * 1e-6) {
        return Err(BodyqError::Refused(BodyqRefusal::FrameTooFar));
    }
    let quarter = |a: Point2, apex: Point2, b: Point2| Conic2 {
        a,
        apex,
        b,
        w: FRAC_1_SQRT_2,
    };
    Ok([
        quarter(e0, at(1.0, 1.0), e1),
        quarter(e1, at(-1.0, 1.0), e2),
        quarter(e2, at(-1.0, -1.0), e3),
        quarter(e3, at(1.0, -1.0), e0),
    ])
}

/// How far `point` lies from `plane` measured along `axis` (signed: positive where the plane
/// lies ahead along the axis). `None` when the axis runs along the plane: it stays within
/// coincidence of the plane's direction over the reach.
///
/// # Errors
///
/// Refused for a point, plane or axis that is not finite, a normal or axis of no length, or
/// ([`OutOfRange`](BodyqRefusal::OutOfRange)) a distance too large to represent.
pub fn along_axis_to_plane(
    plane: &OutwardPlane,
    point: Point3,
    axis: Vec3,
    near: &Near,
) -> Result<Option<Length>, BodyqError> {
    finite_point(plane.point)?;
    finite_point(point)?;
    let (n, a) = (unit3(plane.outward)?, unit3(axis)?);
    let cosine = a.dot(n);
    if near.within(cosine * near.reach().mm()) {
        return Ok(None);
    }
    let distance = plane.point.distance_along(point, n) / cosine;
    if !distance.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
    }
    Ok(Some(Length::from_mm(distance)))
}

/// The farthest the whole circle `centre + radius (cos t x + sin t y)` (`x` and `y` its
/// frame's unit axes, at right angles) lies from `plane`, exactly and with no sampling: with
/// `n` the plane's unit normal and `m` the circle's (`x cross y`, unit), a point of the
/// circle lies `n . (centre - p) + radius (cos t (n . x) + sin t (n . y))` from it, whose
/// largest size over `t` is `|n . (centre - p)| + radius sqrt(1 - (n . m)^2)`. The root is
/// taken as `|n x m|`, the same number without the cancellation at a small tilt.
///
/// # Errors
///
/// Refused for a plane, centre, axis or radius that is not finite, a negative radius, a normal
/// of no length, axes that span no plane, or ([`OutOfRange`](BodyqRefusal::OutOfRange)) a
/// distance too large to represent.
pub fn circle_off_plane(
    plane: &OutwardPlane,
    centre: Point3,
    x: Vec3,
    y: Vec3,
    radius: Length,
) -> Result<Length, BodyqError> {
    finite_point(plane.point)?;
    finite_point(centre)?;
    let radius = finite(radius.mm())?;
    if radius < 0.0 {
        return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
    }
    let n = unit3(plane.outward)?;
    if !(x.is_finite() && y.is_finite()) {
        return Err(BodyqError::Refused(BodyqRefusal::NotFinite));
    }
    let m = unit3(x.cross(y))?;
    let off = centre.distance_along(plane.point, n).abs() + radius * n.cross(m).length();
    if !off.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
    }
    Ok(Length::from_mm(off))
}

/// Whether the whole circle of [`circle_off_plane`] lies within coincidence of `plane`.
///
/// # Errors
///
/// Those of [`circle_off_plane`].
pub fn circle_on_plane(
    plane: &OutwardPlane,
    centre: Point3,
    x: Vec3,
    y: Vec3,
    radius: Length,
    near: &Near,
) -> Result<bool, BodyqError> {
    Ok(near.within(circle_off_plane(plane, centre, x, y, radius)?.mm()))
}

/// `point` moved straight out from (or in toward) the axis through `axis_point` along `axis`
/// onto the cylinder of `radius` about it: the same place along the axis and the same angle
/// round it. The point moves only across the axis, by its radial offset read from the point
/// itself: no foot on the axis is rebuilt, so a reference point far along the axis does not
/// round the point's own place along it away.
///
/// # Errors
///
/// Refused for a point, axis or radius that is not finite, a radius not above zero, an axis of
/// no length, ([`OnAxis`](BodyqRefusal::OnAxis)) a point on the axis, or
/// ([`OutOfRange`](BodyqRefusal::OutOfRange)) a result that cannot be placed in finite
/// numbers.
pub fn onto_cylinder(
    axis_point: Point3,
    axis: Vec3,
    radius: Length,
    point: Point3,
) -> Result<Point3, BodyqError> {
    finite_point(axis_point)?;
    finite_point(point)?;
    let radius = positive(radius)?;
    let a = unit3(axis)?;
    let rel = point - axis_point;
    let radial = rel - a * rel.dot(a);
    let out = unit3(radial).map_err(|e| match e {
        BodyqError::Refused(BodyqRefusal::NoDirection) => BodyqError::Refused(BodyqRefusal::OnAxis),
        other => other,
    })?;
    let moved = point + out * (radius - radial.length());
    if !moved.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
    }
    Ok(moved)
}

/// A circle a flat sheet is joined to a round wall on, read in the flat sheet's frame: its
/// centre (on the wall's axis), the joint's radius (the wall's halfway radius), and the round
/// wall's inner and outer radii.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointCircle {
    /// The centre, on the round wall's axis.
    pub centre: Point2,
    /// The joint's radius: the round wall's halfway radius.
    pub radius: Length,
    /// The round wall's inner radius.
    pub inner: Length,
    /// The round wall's outer radius.
    pub outer: Length,
}

/// The regions a circle joint is made with ([`circle_joint_bands`]), each about the circle's
/// centre, in the flat sheet's frame.
#[derive(Debug, Clone, PartialEq)]
pub struct JointBands {
    /// The disc of the round wall's outer radius: a plate the wall stands on closes its sheet
    /// over it (the wall's foot is the joint's).
    pub outer_disc: Region,
    /// The disc of the joint's radius: what that plate's sheet leaves open.
    pub joint_disc: Region,
    /// The disc of the wall's inner radius: what the floor of a bore keeps of its sheet.
    pub inner_disc: Region,
    /// The ring from the inner radius out to the joint's: what the floor's sheet gains (its
    /// own holes stay open). `None` when the joint's radius is the inner one within the
    /// resolution: the ring has no width.
    pub rim: Option<Region>,
    /// The ring from the inner radius to the outer (the wall's foot): what the floor of a bore
    /// takes away from its sheet before it gains the rim, so the sheet's other parts are kept.
    pub foot: Region,
    /// The ring just outside the wall, as wide as the wall is thick: a plate reaches all the
    /// way round the wall when its sheet covers all of it.
    pub outside: Region,
    /// The band just inside the bore, as wide as the wall is thick (the whole disc of the
    /// inner radius when the bore is narrower): a floor reaches all the way round when its
    /// sheet covers all of it.
    pub inside: Region,
}

/// The regions circle joint `c` is made with, at `res`: the discs of the wall's outer radius,
/// of the joint's and of the wall's inner radius, the rings from the inner radius to the
/// joint's and to the outer radius, the ring a wall thickness wide just outside the wall, and
/// the band a wall thickness wide just inside the bore. Circles are exact whole circles; holes
/// run clockwise.
///
/// # Errors
///
/// Refused for a circle that is not finite, ([`NotPositive`](BodyqRefusal::NotPositive))
/// radii not ordered `0 < inner <= radius <= outer` with the inner and outer more than the
/// resolution apart (a wall of no thickness), and ([`OutOfRange`](BodyqRefusal::OutOfRange))
/// a band too wide to represent or a circle the resolution cannot hold.
pub fn circle_joint_bands(c: &JointCircle, res: Resolution) -> Result<JointBands, BodyqError> {
    let centre = Point2::new(finite(c.centre.x)?, finite(c.centre.y)?);
    let (radius, inner, outer) = (
        finite(c.radius.mm())?,
        finite(c.inner.mm())?,
        finite(c.outer.mm())?,
    );
    let zone = res.zone().mm();
    if inner <= 0.0 || radius < inner || outer < radius || outer - inner <= zone {
        return Err(BodyqError::Refused(BodyqRefusal::NotPositive));
    }
    let width = outer - inner;
    let beyond = outer + width;
    if !beyond.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
    }
    let circle = |r: f64, sense| vec![Segment::circle(centre, r, sense)];
    let region = |outer_r: f64, hole: Option<f64>| {
        Region::new(
            circle(outer_r, Sense::Forward),
            hole.map(|h| circle(h, Sense::Reversed))
                .into_iter()
                .collect(),
            res,
        )
        .map_err(|_| BodyqError::Refused(BodyqRefusal::OutOfRange))
    };
    let disc = |r: f64| region(r, None);
    let ring = |from: f64, to: f64| region(to, Some(from));
    Ok(JointBands {
        outer_disc: disc(outer)?,
        joint_disc: disc(radius)?,
        inner_disc: disc(inner)?,
        rim: if radius - inner > zone {
            Some(ring(inner, radius)?)
        } else {
            None
        },
        foot: ring(inner, outer)?,
        outside: ring(outer, beyond)?,
        inside: if inner - width > zone {
            ring(inner - width, inner)?
        } else {
            disc(inner)?
        },
    })
}

/// How much of a band a sheet covers ([`band_coverage`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Coverage {
    /// None of it.
    Clear,
    /// Some of it, not all.
    Part,
    /// All of it.
    Whole,
}

/// The area `regions` cover, each region's outer loop's area less its holes', with a proved
/// bound on its rounding: each loop's own bound, and the sum's, `gamma(k + 1)` times the sum
/// of the loops' sizes for `k` loops (Higham 3.1).
fn regions_area_bounded(regions: &[Region]) -> (f64, f64) {
    let (mut value, mut bound, mut size, mut terms) = (0.0, 0.0, 0.0, 0);
    for r in regions {
        for (i, lp) in core::iter::once(r.outer()).chain(r.holes()).enumerate() {
            let (a, b) = lp.signed_area_bounded();
            let v = a.abs();
            value += if i == 0 { v } else { -v };
            bound += b;
            size += v;
            terms += 1;
        }
    }
    (value, bound + gamma(terms + 1) * size)
}

/// How much of `band` a sheet covers, from `touched`, what of the sheet lies in the band (the
/// two intersected): [`Coverage::Clear`] for an area of at most coincidence squared,
/// [`Coverage::Whole`] when it falls short of the band's area by at most coincidence times the
/// band's perimeter (outer loop and holes) plus the two areas' proved rounding bounds, else
/// [`Coverage::Part`]. The allowance is the most a sheet whose edges lie within coincidence of
/// the band's edges can leave uncovered: a strip that wide along every edge of the band.
///
/// # Errors
///
/// Refused ([`OutOfRange`](BodyqRefusal::OutOfRange)) for a band whose allowance is not
/// finite.
pub fn band_coverage(
    touched: &[Region],
    band: &Region,
    near: &Near,
) -> Result<Coverage, BodyqError> {
    let tol = near.coincidence().mm();
    let (touched, touched_bound) = regions_area_bounded(touched);
    if touched <= tol * tol {
        return Ok(Coverage::Clear);
    }
    let (whole, whole_bound) = regions_area_bounded(core::slice::from_ref(band));
    let perimeter: f64 = core::iter::once(band.outer())
        .chain(band.holes())
        .flat_map(Loop::segments)
        .map(Segment::length_bound)
        .sum();
    let allowance = tol * perimeter + whole_bound + touched_bound;
    if !allowance.is_finite() {
        return Err(BodyqError::Refused(BodyqRefusal::OutOfRange));
    }
    Ok(if whole - touched <= allowance {
        Coverage::Whole
    } else {
        Coverage::Part
    })
}

/// The area `regions` cover when more than coincidence squared, else 0: what of a sheet is
/// still filled over openings once its joints are made.
#[must_use]
pub fn area_left(regions: &[Region], near: &Near) -> f64 {
    let tol = near.coincidence().mm();
    let left: f64 = regions.iter().map(Region::area).sum();
    if left > tol * tol { left } else { 0.0 }
}

/// A flat sheet with its circle joints made ([`join_on_circles`]).
#[derive(Debug, Clone, PartialEq)]
pub struct CircleJoints {
    /// What the sheet covers, ended on each circle joined.
    pub shared: Vec<Region>,
    /// What of it is still filled over openings (mm²).
    pub filled_over: f64,
    /// The circles it was joined on (indices into those given).
    pub joined: Vec<usize>,
    /// The circles it was not joined on because the flat wall does not reach all the way round
    /// the round wall (indices into those given).
    pub partial: Vec<usize>,
    /// `None` where every region Boolean was exact; the chorded basis where a region had an
    /// ellipse arc or a cubic ([`scx_planar::boolean_chorded`]).
    pub basis: Option<Basis>,
}

/// The region Booleans of one joint, at one resolution, charged to one budget.
struct Joiner<'a> {
    res: Resolution,
    budget: &'a mut Budget,
    stop: &'a Stop,
    basis: Option<Basis>,
}

impl Joiner<'_> {
    /// `op` of `a` and `b` for circle `circle`, the regions kept.
    fn regions(
        &mut self,
        a: &[Region],
        b: &Region,
        op: RegionOp,
        circle: usize,
    ) -> Result<Vec<Region>, BodyqError> {
        let a: Vec<&Region> = a.iter().collect();
        let pinched = || BodyqError::Unsupported(BodyqUnsupported::JointPinched { circle });
        let pieces = boolean_chorded(&a, &[b], op, self.res, self.budget, self.stop).map_err(
            |e| match e {
                RegionBooleanError::Exhausted(e) => e.into(),
                RegionBooleanError::Stopped => BodyqError::Cancelled,
                RegionBooleanError::Undecided | RegionBooleanError::TouchAtResolution => {
                    BodyqError::Unsupported(BodyqUnsupported::Joint { circle })
                }
                RegionBooleanError::Pinched => pinched(),
                // Pieces that do not close. A curve that is not taken is a fault as well: the
                // chorded Boolean takes them all. The list of causes is open to other crates, so a new
                // one lands here too until it is placed.
                RegionBooleanError::GeneralCurve | RegionBooleanError::Defect | _ => {
                    BodyqError::Defect(BodyqDefect::Joint { circle })
                }
            },
        )?;
        // A sheet that touches itself at a point is no face's.
        if pieces.iter().any(|p| !p.region.pinches().is_empty()) {
            return Err(pinched());
        }
        Ok(pieces
            .into_iter()
            .map(|p| {
                self.basis = self.basis.or(p.basis);
                p.region
            })
            .collect())
    }

    /// How much of `band` the sheet `shared` covers: [`band_coverage`] of the two intersected
    /// (the pin's ops `covers`).
    fn covers(
        &mut self,
        shared: &[Region],
        band: &Region,
        near: &Near,
        circle: usize,
    ) -> Result<Coverage, BodyqError> {
        let touched = self.regions(shared, band, RegionOp::Intersect, circle)?;
        band_coverage(&touched, band, near)
    }
}

/// A flat sheet `shared` (with `filled`, where it is filled over openings, `filled_over` mm² of
/// them) ended on each of `circles`, on the side the flat wall lies (the pin's ops
/// `join_on_circles`, #24166).
///
/// - A plate a tube stands on (or a ring round a tube) reaches in to the circle from outside:
///   `(shared ∪ disc(outer)) − disc(radius)`.
/// - The floor of a bore (a cup's bottom) reaches out to it from inside:
///   `(shared − foot) ∪ rim`. Only the wall's foot is taken away, so the sheet's other parts are
///   kept, and only the ring from the floor's rim at the bore out to the circle is added, so
///   holes in the floor stay open.
///
/// What the faces left open of the round wall's foot is the joint's, not an opening filled
/// over. Only a flat wall that reaches all the way round the round wall is joined to it: the
/// sheet covers the whole band a wall thickness wide beside the wall (outside it for a plate,
/// inside the bore for a floor; [`band_coverage`]). A plate the tube stands at the edge of
/// would otherwise gain the tube's foot past its own outline; such a circle is `partial`, and
/// the sheet keeps its own edge there. A circle whose bands the sheet does not touch is
/// neither joined nor partial. Once the sheet is empty the circles left are neither.
///
/// The regions are [`circle_joint_bands`]'s at `res`, combined by the planar Boolean at `res`
/// charged to `budget`; `near`'s coincidence is how small an area counts as none.
///
/// # Errors
///
/// Those of [`circle_joint_bands`] for a circle that is not finite or whose radii are not
/// ordered; [`BodyqUnsupported::Joint`] where a region Boolean cannot be decided at `res`,
/// [`BodyqUnsupported::JointPinched`] where a sheet touches itself at a point, and
/// [`BodyqDefect::Joint`] where a Boolean's pieces do not close; the budget's and the stop's.
#[allow(clippy::too_many_arguments)]
pub fn join_on_circles(
    shared: &[Region],
    filled: &[Region],
    filled_over: f64,
    circles: &[JointCircle],
    res: Resolution,
    near: &Near,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<CircleJoints, BodyqError> {
    let mut j = Joiner {
        res,
        budget,
        stop,
        basis: None,
    };
    let mut out = shared.to_vec();
    let mut left = filled.to_vec();
    let mut joined = Vec::new();
    let mut partial = Vec::new();
    for (i, c) in circles.iter().enumerate() {
        if out.is_empty() {
            break;
        }
        let bands = circle_joint_bands(c, res)?;
        let outside = j.covers(&out, &bands.outside, near, i)?;
        let inside = if outside == Coverage::Clear {
            j.covers(&out, &bands.inside, near, i)?
        } else {
            Coverage::Clear
        };
        if outside == Coverage::Part || inside == Coverage::Part {
            partial.push(i);
            continue;
        }
        if outside == Coverage::Whole {
            let closed = j.regions(&out, &bands.outer_disc, RegionOp::Union, i)?;
            out = j.regions(&closed, &bands.joint_disc, RegionOp::Subtract, i)?;
            if !left.is_empty() {
                left = j.regions(&left, &bands.outer_disc, RegionOp::Subtract, i)?;
            }
        } else if inside == Coverage::Whole {
            // Only the wall's foot is taken away: the floor keeps what lies inside the bore,
            // and the sheet's other parts (clear of the band outside the wall, so not this
            // floor) are kept for the circles after.
            let kept = j.regions(&out, &bands.foot, RegionOp::Subtract, i)?;
            // The ring between the floor's rim (the bore) and the circle: the floor's own
            // holes are left as they are. A rim of no width adds nothing.
            out = match &bands.rim {
                Some(rim) => j.regions(&kept, rim, RegionOp::Union, i)?,
                None => kept,
            };
            if !left.is_empty() {
                left = j.regions(&left, &bands.foot, RegionOp::Subtract, i)?;
            }
        } else {
            continue;
        }
        joined.push(i);
    }
    let filled_over = if joined.is_empty() || filled.is_empty() {
        filled_over
    } else {
        area_left(&left, near)
    };
    Ok(CircleJoints {
        shared: out,
        filled_over,
        joined,
        partial,
        basis: j.basis,
    })
}
