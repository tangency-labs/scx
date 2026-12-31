// Written for solidcorex. Apache-2.0.
//! One surface's shape across its own parameter lines (row `PT70`): whether it closes across
//! the ends of a direction and how smoothly ([`closure`]), whether it is periodic there
//! ([`periodic`]), and how smoothly it joins across each interior knot of a direction
//! ([`knot_joins`]). A port of the pin's `surface::surface` queries `base_is_closed`
//! (`SmSurface::IsClosed`), `Surface::is_periodic` (`IsPeriodic`) and
//! `Surface::calculate_continuities` (`CalculateContinuities`), with the join of two curve
//! ends they share ([`join`], the pin's `geom_utility::evaluate_curve_continuity` without
//! its G3 test in [`third_join`], which none of these asks for).
//!
//! Every answer is read at samples, as the pin's: six iso lines across the domain for the
//! seam, one to five iso lines across a knot line. A seam that opens or a knot line that
//! creases between the samples is not seen. Each answer's `basis` is [`Basis::Sampled`],
//! owed [`Owed::SurfaceClosure`].
//!
//! | pin | here |
//! |---|---|
//! | `SmContinuityType`, ordered by its integer code (`G1G2` below `C1`) | [`Join`]: the geometric and the parametric order kept apart, each a chain, and the lesser of two joins taken on each |
//! | `IsClosed(uv_domain, param, opt_tol, want_continuity)` | [`closure`] over the surface's whole domain (a caller wanting part of it restricts the surface first) for one direction, the seam's join always read |
//! | `IsPeriodic(uv_domain, param)` | [`periodic`] |
//! | `CalculateContinuities(param)`: the iso curves made and classified at their knots | [`knot_joins`]: the one-sided jets of the surface across each knot read directly, no curve made |
//! | `FindKnotsByMaxContinuity(max, at_continuity)` | [`KnotJoins::knots_up_to`] on each direction's [`knot_joins`] |
//!
//! Decisions where the pin's answer is not the true one (each in its function's doc): the
//! short-iso-line filter of [`closure`] runs whether or not the seam's join is read (the pin
//! runs it only when its continuity is not yet `Discontinuous`, so asking for the continuity
//! changed whether a surface was closed); and in [`periodic`] a partial with no direction on
//! one side of the seam is not periodic (the pin answered `true` when `Unitize` failed).

use core::convert::Infallible;
use core::ops::Range;
use std::sync::Arc;

use scx_algo::geom::line::line_point_distance;
use scx_num::cert::{Basis, Owed};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::eft;
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::math::{Affine, EFF_ZERO, EFF_ZERO_SQRT, PI};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector};

use crate::surface::{check_knots, line_on};
use crate::{Net, NurbsSurface, ParamAxis, SideOrigin};

/// The basis of every answer here: read at samples.
pub const BASIS: Basis = Basis::Sampled {
    owed: Owed::SurfaceClosure,
};

/// The iso lines across the seam [`closure`] reads (the pin's `NUM_TEST_POINTS + 1`).
const SEAM_SAMPLES: usize = 6;
/// The steps of [`periodic`]'s diagonal: samples at `1/7 .. 6/7` (its `NUM_TEST_POINTS`).
const PERIODIC_STEPS: usize = 7;
/// The largest angle between two tangents, or two curvature normals, of a join, degrees (the
/// pin's `CONTINUITY_ANGLE`).
pub const JOIN_ANGLE_DEG: f64 = 0.5;
/// [`periodic`]'s angle between the tangents across the seam, radians (`ANG_TOL_RAD`, half a
/// degree).
const PERIODIC_ANGLE: f64 = 0.5 * PI / 180.0;
/// The cosine of one degree: normals closer than this across a knot are one tangent plane.
const COS_ONE_DEG: f64 = 0.999_847_695_156_391_3;
/// The most iso lines [`knot_joins`] reads across a knot line.
const MAX_KNOT_SAMPLES: usize = 5;
/// Where [`knot_joins`] reads when the other direction has more breakpoints than that, as
/// fractions of its domain.
const KNOT_SAMPLE_AT: [f64; MAX_KNOT_SAMPLES] = [0.0, 0.345, 0.5, 0.845, 1.0];

/// The most the partial across a cut may turn there, as a part of its length, on a net that
/// takes its period where it is made ([`NurbsSurface::with_smooth_periods`]): the angle in
/// radians up to which the offset takes an edge as smooth.
const SMOOTH_CUT: f64 = 1e-4;

/// How far apart, as a part of `1 + |p|max`, the ends of a net may be whose period is read
/// from a stored copy ([`NurbsSurface::with_stated_period`]): rounding at `1e8` times the
/// net's own size, a net moved that far off and back.
const STATED_CLOSURE: f64 = 1e-8;

/// The copies of a periodic net as one net ([`NurbsSurface::repeated`]), and bounds at every
/// parameter, with the weights in them, on how far it is from the net it was made of, each side
/// of a knot by itself. All are zero where the net's end rows are equal to the bit and every knot
/// is moved by whole periods exactly.
#[derive(Debug, Clone, PartialEq)]
pub struct Repeated {
    /// The net, with no period along the axis.
    pub surface: NurbsSurface<3>,
    /// On the distance between the points.
    pub gap: f64,
    /// On the distance between the first partials by `u` and by `v`, **side by side**: the
    /// copies' on one side of a knot against the net's on the same side of it. Where `shift` is 0
    /// that is at one parameter. Else it is not a bound at one parameter within `shift` of a knot
    /// of full multiplicity, for the partial along the axis: there the copies may be past a corner
    /// the net is still before. A caller that compares normals at one parameter must add the
    /// copies' own jump at that knot, or decline.
    pub slopes: [f64; 2],
    /// On the distance between the mixed partials, side by side as `slopes`.
    pub twist: f64,
    /// How far a knot of the copies is at most from the net's own moved by whole periods, which
    /// rounds: how near a knot of full multiplicity `slopes` and `twist` are no bounds at one
    /// parameter. Between the knot's two places, and nowhere else, the partial along the axis and
    /// the mixed one differ besides by what they jump by at that knot of the copies. The points
    /// and the partial across do not.
    pub shift: f64,
}

/// Bounds on the points, the partials along the axis of the copies and across it, and the mixed
/// partial.
#[derive(Debug, Clone, Copy, Default)]
struct Off {
    gap: f64,
    along: f64,
    across: f64,
    twist: f64,
}

/// How the first row of a net moves where the last stands in for it.
#[derive(Debug, Clone, Copy, Default)]
struct RowMoved {
    /// The most the surface moves, at every parameter.
    gap: f64,
    /// The most a weight moves, as a part of the new one, times the net's reach from one point.
    weight: f64,
}

/// An order of smoothness, lowest first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Order {
    /// Only the positions meet.
    Zero,
    /// And the first derivatives: their directions (geometric) or the vectors (parametric).
    One,
    /// And the second: the curvature vectors (geometric) or the second derivatives
    /// (parametric).
    Two,
}

/// How two curve ends that meet in position join: geometrically (G0 to G2) and
/// parametrically (C0 to C2). Parametric `Two` needs geometric `Two`, as the pin's grades
/// (its `C1C2` follows `C1G2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Join {
    /// The geometric order: positions, tangent directions, curvature vectors.
    pub geometric: Order,
    /// The parametric order: positions, first derivatives, second derivatives.
    pub parametric: Order,
}

impl Join {
    /// The smoothest join.
    pub const TOP: Self = Self {
        geometric: Order::Two,
        parametric: Order::Two,
    };

    /// The join's place on the pin's ladder of `SmContinuityType` codes: by parametric order,
    /// then geometric (`C0 < G1 < G1G2 < C1 < C1G2 < C2`).
    #[must_use]
    pub const fn rank(self) -> (Order, Order) {
        (self.parametric, self.geometric)
    }

    /// The lesser of two joins, order by order.
    #[must_use]
    pub fn min(self, other: Self) -> Self {
        Self {
            geometric: self.geometric.min(other.geometric),
            parametric: self.parametric.min(other.parametric),
        }
    }
}

/// The lesser of two joins where `None` (a gap, or not read) is below every join.
fn lesser(a: Option<Join>, b: Option<Join>) -> Option<Join> {
    Some(a?.min(b?))
}

/// A curve's position and first two derivatives at one end of a join.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct End {
    /// The position.
    pub point: Vec3,
    /// The first derivative.
    pub d1: Vec3,
    /// The second derivative.
    pub d2: Vec3,
}

/// The largest absolute coordinate.
fn max_abs(v: Vec3) -> f64 {
    v.x.abs().max(v.y.abs()).max(v.z.abs())
}

/// The Frenet curvature vector `((d1 x d2) x d1) / |d1|^4` (length the curvature, along the
/// principal normal); `None` for a first derivative of no length.
fn curvature_vector(d1: Vec3, d2: Vec3) -> Option<Vec3> {
    let l2 = d1.length_squared();
    (l2 > 0.0 && l2.is_finite()).then(|| d1.cross(d2).cross(d1) * (1.0 / (l2 * l2)))
}

/// The angle between two vectors, degrees; `0` where one has no direction.
fn angle_deg(a: Vec3, b: Vec3) -> f64 {
    a.angle_between(b).unwrap_or(0.0) * 180.0 / PI
}

/// How the ends `a` and `b` join, `None` when their positions are apart (the pin's
/// `evaluate_curve_continuity`, G3 in [`third_join`]).
///
/// G0: the positions within `EFF_ZERO (1 + |p|max)`. A first derivative shorter than
/// `EFF_ZERO (1 + |d1|max)` leaves the join at G0. G1: the tangents within `angle_deg`. C1:
/// the first derivatives within a tenth of the zone tolerance, scaled. G2 (geometric, WR-380
/// of the pin): the Frenet curvature vectors; where both curvatures exceed
/// `EFF_ZERO_SQRT / 10 (1 + max)` their lengths within that and their normals within
/// `angle_deg`, otherwise the vectors within it of each other. C2: C1 and G2 and the second
/// derivatives within a tenth of the zone tolerance, scaled. A length that is not finite
/// stops the grading where it is.
#[must_use]
pub fn join(a: &End, b: &End, angle: f64) -> Option<Join> {
    let param_zero = ZONE_DEFAULT / 10.0;
    let pos_max = max_abs(a.point).max(max_abs(b.point));
    if (a.point - b.point).length() > EFF_ZERO * (1.0 + pos_max) {
        return None;
    }
    let mut out = Join {
        geometric: Order::Zero,
        parametric: Order::Zero,
    };
    let (l1, l2) = (a.d1.length(), b.d1.length());
    let short = |l: f64, d: Vec3| l < EFF_ZERO * (1.0 + max_abs(d));
    if short(l1, a.d1) || short(l2, b.d1) || !(l1.is_finite() && l2.is_finite()) {
        return Some(out);
    }
    if angle_deg(a.d1, b.d1) > angle {
        return Some(out);
    }
    out.geometric = Order::One;
    let d1_max = max_abs(a.d1).max(max_abs(b.d1));
    if (a.d1 - b.d1).length() < param_zero * (1.0 + d1_max) {
        out.parametric = Order::One;
    }
    let (Some(k1), Some(k2)) = (curvature_vector(a.d1, a.d2), curvature_vector(b.d1, b.d2)) else {
        return Some(out);
    };
    let (c1, c2) = (k1.length(), k2.length());
    if !(c1.is_finite() && c2.is_finite()) {
        return Some(out);
    }
    let gap = EFF_ZERO_SQRT / 10.0 * (1.0 + c1.max(c2));
    let g2 = if c1 > gap && c2 > gap {
        (c1 - c2).abs() <= gap && angle_deg(k1, k2) <= angle
    } else {
        (k1 - k2).length() <= gap
    };
    if !g2 {
        return Some(out);
    }
    out.geometric = Order::Two;
    let d2_max = max_abs(a.d2).max(max_abs(b.d2));
    if out.parametric == Order::One && (a.d2 - b.d2).length() < param_zero * (1.0 + d2_max) {
        out.parametric = Order::Two;
    }
    Some(out)
}

/// Whether a join of curve ends also joins in the third derivative, geometrically (G3) and
/// parametrically (C3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ThirdJoin {
    /// The third derivatives agree as the Taylor series of one curve does across the join.
    pub geometric: bool,
    /// And the third derivatives themselves are within a tenth of the zone tolerance, scaled
    /// (needs parametric [`Order::Two`]).
    pub parametric: bool,
}

/// The third-order grades of the join `grade` of the ends `a` and `b` whose third derivatives
/// are `third.0` and `third.1` (the G3 and C3 test of the pin's `evaluate_curve_continuity`,
/// which [`join`] leaves out; `grade` is `join`'s answer for the same ends).
///
/// Only a join that is geometrically [`Order::Two`] is tested. G3 is the algebraic Taylor test:
/// with `a1` the part of `a.d1` along `b.d1` and `a2` the part along it of `a.d2 - a1^2 b.d2`,
/// the part of `a.d3 - a1^3 b.d3 - 3 a1 a2 b.d2` across `b.d1` must be within the largest of
/// a tenth of the zone tolerance scaled by the first derivatives, the same by all three
/// derivatives, and the gaps of the first two orders (each the part of its target across
/// `b.d1`). A gap or tolerance that is not finite (an overflow) is not G3. C3 is G3 with
/// parametric `Two` and the third derivatives within a tenth of the zone tolerance, scaled.
#[must_use]
pub fn third_join(a: &End, b: &End, third: (Vec3, Vec3), grade: Join) -> ThirdJoin {
    let none = ThirdJoin {
        geometric: false,
        parametric: false,
    };
    if grade.geometric != Order::Two {
        return none;
    }
    let (t1, t2) = third;
    let param_zero = ZONE_DEFAULT / 10.0;
    let d1_max = max_abs(a.d1).max(max_abs(b.d1));
    let d2_max = max_abs(a.d2).max(max_abs(b.d2));
    let d3_max = max_abs(t1).max(max_abs(t2));
    let across =
        |target: Vec3| line_point_distance(Point3::new(0.0, 0.0, 0.0), b.d1, target.to_point());
    let mut tol = param_zero * (1.0 + d1_max);
    let Some((g1_gap, a1)) = across(a.d1) else {
        return none;
    };
    tol = tol.max(g1_gap);
    let Some((g2_gap, a2)) = across(a.d2 - b.d2 * (a1 * a1)) else {
        return none;
    };
    tol = tol.max(g2_gap);
    tol = tol.max(param_zero * (1.0 + d1_max.max(d2_max).max(d3_max)));
    let g3_target = t1 - t2 * (a1 * a1 * a1) - b.d2 * (3.0 * a1 * a2);
    // an overflow makes the gap not finite (`None`) or the tolerance infinite: neither passes
    let geometric = tol.is_finite() && across(g3_target).is_some_and(|(gap, _)| gap <= tol);
    let parametric = geometric
        && grade.parametric == Order::Two
        && (t1 - t2).length() < param_zero * (1.0 + d3_max);
    ThirdJoin {
        geometric,
        parametric,
    }
}

/// How far apart the two ends of an iso line may be for the surface to close.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Tol {
    /// `1000 EFF_ZERO (1 + |p|max)` of the far end `p` (the pin's default).
    Scaled,
    /// This distance, in model units.
    Within(f64),
}

/// Whether a surface closes across the ends of a direction, and how smoothly.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Closure {
    /// Every sampled iso line along the direction ends where it starts, and none is a short
    /// open arc.
    pub closed: bool,
    /// The lesser join of the iso lines' two ends across the seam; `None` when open, or when
    /// some line's ends do not join even at G0 or its jets could not be read.
    pub seam: Option<Join>,
    /// [`BASIS`].
    pub basis: Basis,
}

/// The other direction.
const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// `uv` with `axis`'s coordinate `along` and the other's `across`.
const fn at(axis: ParamAxis, along: f64, across: f64) -> [f64; 2] {
    match axis {
        ParamAxis::U => [along, across],
        ParamAxis::V => [across, along],
    }
}

/// The approach of each coordinate: `along` for `axis`, `Above` for the other.
const fn sides(axis: ParamAxis, along: Approach) -> [Approach; 2] {
    match axis {
        ParamAxis::U => [along, Approach::Above],
        ParamAxis::V => [Approach::Above, along],
    }
}

/// The point and the first two derivatives along `axis` at `uv`, from the side `along`.
fn end_along(s: &NurbsSurface<3>, axis: ParamAxis, uv: [f64; 2], along: Approach) -> Option<End> {
    let jet = s.jet::<2>(uv, sides(axis, along)).ok()?;
    let (i1, i2) = match axis {
        ParamAxis::U => ((1, 0), (2, 0)),
        ParamAxis::V => ((0, 1), (0, 2)),
    };
    Some(End {
        point: Vec3::from_array(jet.point()),
        d1: Vec3::from_array(jet.get(i1.0, i1.1)?),
        d2: Vec3::from_array(jet.get(i2.0, i2.1)?),
    })
}

/// Whether `s` closes across the two ends of `axis` (the pin's `base_is_closed`, without
/// the seam's join): [`closure`]'s `closed`, read from points alone.
///
/// At six iso lines along `axis`, through the points `f = 1/7 .. 6/7` of the domain's
/// diagonal, the line's two ends must be within `tol`. A line whose middle is within `2 tol`
/// of both its ends is a short curve passing as closed unless it is a small circle: its
/// curvature radius at the middle must be within `tol`, else the surface is open. The
/// short-line filter runs at every line, where the pin ran it only while its continuity was
/// above `Discontinuous` (so the pin's answer could change with `want_continuity`). Where an
/// end cannot be read the surface is not shown closed.
///
/// Three points per line, and a second-order jet only at a short line: the cost of the
/// two-point check it replaced plus one point a line.
#[must_use]
pub fn closes(s: &NurbsSurface<3>, axis: ParamAxis, tol: Tol) -> bool {
    let (a0, a1) = s.knot_vector(axis).ends();
    let (b0, b1) = s.knot_vector(other(axis)).ends();
    let mid = 0.5 * (a0 + a1);
    let point = |uv, along| s.point(uv, sides(axis, along)).ok().map(Vec3::from_array);
    (0..SEAM_SAMPLES).all(|j| {
        #[allow(clippy::cast_precision_loss)]
        let f = (j as f64 + 1.0) / (SEAM_SAMPLES as f64 + 1.0);
        let across = b0 + f * (b1 - b0);
        let (Some(p_lo), Some(p_hi)) = (
            point(at(axis, a0, across), Approach::Above),
            point(at(axis, a1, across), Approach::Below),
        ) else {
            return false;
        };
        let t = match tol {
            Tol::Scaled => 1000.0 * EFF_ZERO * (1.0 + max_abs(p_hi)),
            Tol::Within(t) => t,
        };
        if (p_lo - p_hi).length_squared() > t * t {
            return false;
        }
        // A short line passing as closed: closed only if a small circle.
        let m_at = at(axis, mid, across);
        let Some(m) = point(m_at, Approach::Above) else {
            return true;
        };
        let gap = (m - p_lo).length_squared().max((m - p_hi).length_squared());
        if gap >= 4.0 * t * t {
            return true;
        }
        let Some(k) =
            end_along(s, axis, m_at, Approach::Above).and_then(|m| curvature_vector(m.d1, m.d2))
        else {
            return false;
        };
        let k = k.length();
        k * k > EFF_ZERO * EFF_ZERO && 1.0 / k <= t
    })
}

/// Whether `s` closes across the two ends of `axis`, and the seam's join (the pin's
/// `base_is_closed`).
///
/// Closed as [`closes`]. The seam's join is the lesser of each of the six lines' two ends'
/// [`join`] at [`JOIN_ANGLE_DEG`], the ends approached from inside the domain; `None` where
/// some end's jet cannot be read (a pole), as the pin's.
#[must_use]
pub fn closure(s: &NurbsSurface<3>, axis: ParamAxis, tol: Tol) -> Closure {
    if !closes(s, axis, tol) {
        return Closure {
            closed: false,
            seam: None,
            basis: BASIS,
        };
    }
    let (a0, a1) = s.knot_vector(axis).ends();
    let (b0, b1) = s.knot_vector(other(axis)).ends();
    let seam = (0..SEAM_SAMPLES).try_fold(Join::TOP, |seam, j| {
        #[allow(clippy::cast_precision_loss)]
        let f = (j as f64 + 1.0) / (SEAM_SAMPLES as f64 + 1.0);
        let across = b0 + f * (b1 - b0);
        let lo = end_along(s, axis, at(axis, a0, across), Approach::Above)?;
        let hi = end_along(s, axis, at(axis, a1, across), Approach::Below)?;
        Some(seam.min(join(&lo, &hi, JOIN_ANGLE_DEG)?))
    });
    Closure {
        closed: true,
        seam,
        basis: BASIS,
    }
}

/// Whether the iso curves at the two ends of `axis` are one curve to within `tol`, proved: the
/// most they are apart, rounded up ([`NurbsSurface::cut_gap`]: the control points and the
/// quotients of the stored homogeneous points, rows whose weights differ by rounding included,
/// row `PF1840`), is no more than `tol`. At `0.0` the two end rows are the same as stored:
/// points, weights and homogeneous points.
///
/// This is a certificate, not a sample, and one-sided: ends exactly `tol` apart may be refused
/// by the rounding. `false` too where the knots of `axis` are not clamped, and for weights too
/// far apart for a bound, even where the curves are one (weights scaled by a constant).
#[must_use]
pub fn ends_within(s: &NurbsSurface<3>, axis: ParamAxis, tol: f64) -> bool {
    !apart_at_first(s, axis, tol) && s.cut_gap(axis).is_some_and(|gap| gap <= tol)
}

/// The domain's length along `axis` where `s` closes exactly across it: the end iso curves
/// are one curve ([`ends_within`] at `0.0`: the same control points, weights and homogeneous
/// points, bit for bit) and the length `b - a` is an exact difference. Then `S(a, v) = S(b, v)`
/// at every `v`, and `s` read with that length as its period ([`NurbsSurface::with_period`]) is
/// continuous across its seam with no gap at all. `None` where either fails.
#[must_use]
pub fn closed_exactly(s: &NurbsSurface<3>, axis: ParamAxis) -> Option<f64> {
    let d = s.knot_vector(axis).domain();
    let (l, err) = eft::two_sum(d.max(), -d.min());
    (err == 0.0 && l.is_finite() && l > 0.0 && ends_within(s, axis, 0.0)).then_some(l)
}

/// The most rounding is taken to part a net's two end rows by, as a part of one more than its
/// largest coordinate, and their weights by, as a part of themselves ([`closed_to_rounding`]): the
/// ends of a turn are a few roundings apart, and each of some hundred maps may add a few more.
/// A choice, about a thousandth of a thousandth of the kernel's rounding scale.
const ROUNDED: f64 = 1024.0 * f64::EPSILON;

/// How a net closes across the ends of its domain along an axis ([`closed_to_rounding`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Closing {
    /// The domain's length `fl(b - a)` along the axis.
    pub length: f64,
    /// Whether it closes exactly ([`closed_exactly`]): no gap at the ends, and `length` is no
    /// rounded difference.
    pub exact: bool,
}

/// How `s` closes along `axis` where its two ends across it are one, exactly or but for
/// the rounding of its numbers: the end iso curves are no farther apart than `most`, the caller's
/// tolerance, nor than [`ROUNDED`] of the net's coordinates allows, and no weight of one end row is
/// farther from its twin than that. `None` where they are not, or `axis` is not clamped.
///
/// The image of a full turn under an uneven stretch closes so: its ends are the cosine of two
/// angles a turn apart, each rounded, and so are its weights. What either row in the other's place
/// moves the surface by is [`NurbsSurface::row_swap_gap`], for whoever puts it there to carry.
/// [`NurbsSurface::with_period`]'s scale is some thousand times as wide: 100 m from the origin it
/// takes an opening of twice the resolution for rounding.
///
/// The end rows are read first and by themselves, so a net open by more than `most` costs its first
/// pair of points or its rows, however large it is, and one closed exactly its rows. Any other whose
/// ends lie within `most` has every point read once, for the coordinates, though these may then
/// show it open. `pay` is asked before each block of a read, of 64 points of the rows or 1,024 of
/// the net, with the points in it (none for a block read again), but for the first pair.
///
/// # Errors
///
/// The first error of `pay`; nothing more is read then.
pub fn closed_to_rounding<E>(
    s: &NurbsSurface<3>,
    axis: ParamAxis,
    most: f64,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Option<Closing>, E> {
    const BLOCK: usize = 1 << 10;
    let kv = s.knot_vector(axis);
    let (a, b) = kv.ends();
    let (length, lost) = eft::two_sum(b, -a);
    if !(kv.is_clamped() && length.is_finite() && length > 0.0) || apart_at_first(s, axis, most) {
        return Ok(None);
    }
    let gap = s.cut_gap_paid(axis, |blocks| {
        pay(usize::try_from(blocks)
            .unwrap_or(usize::MAX)
            .saturating_mul(ROW))
    })?;
    let Some(gap) = gap.filter(|&gap| gap <= most) else {
        return Ok(None);
    };
    if gap == 0.0 && lost == 0.0 {
        let exact = true;
        return Ok(Some(Closing { length, exact }));
    }
    if let Some(w) = s.weights() {
        for over in blocks(row_len(w, axis)) {
            pay(over.len())?;
            let moved = end_rows_over(w, axis, over).and_then(|[first, last]| {
                let there = weight_moved(&last, &first)?;
                Some(there.max(weight_moved(&first, &last)?))
            });
            if !moved.is_some_and(|e| e <= ROUNDED) {
                return Ok(None);
            }
        }
    }
    let mut size = 0.0_f64;
    for block in s.points().points().chunks(BLOCK) {
        pay(block.len())?;
        size = (block.iter()).fold(size, |m, p| m.max(max_abs(Vec3::from_array(*p))));
    }
    let exact = false;
    Ok((gap <= ROUNDED * (1.0 + size)).then_some(Closing { length, exact }))
}

/// Whether the first pair of points of the end rows across `axis` is by itself farther apart than
/// `tol`: for most surfaces asked are open. Apart by twice the tolerance as computed is apart by more
/// than it. `true` for a net without such a pair.
fn apart_at_first(s: &NurbsSurface<3>, axis: ParamAxis, tol: f64) -> bool {
    let points = s.points();
    let last = match axis {
        ParamAxis::U => points.get(points.nrows().saturating_sub(1), 0),
        ParamAxis::V => points.get(0, points.ncols().saturating_sub(1)),
    };
    let (Some(p), Some(q)) = (points.get(0, 0), last) else {
        return true;
    };
    let first = Vec3::from_array(*p) - Vec3::from_array(*q);
    first.length_squared() > 4.0 * tol * tol
}

/// The one axis along which `s` closes exactly ([`closed_exactly`]), with its length; `None`
/// where neither or both do.
#[must_use]
pub fn closed_exactly_axis(s: &NurbsSurface<3>) -> Option<(ParamAxis, f64)> {
    match [ParamAxis::U, ParamAxis::V].map(|axis| closed_exactly(s, axis)) {
        [Some(l), None] => Some((ParamAxis::U, l)),
        [None, Some(l)] => Some((ParamAxis::V, l)),
        _ => None,
    }
}

/// Whether a net on `knots` read backward has the same basis: every knot and its twin from the
/// other end sum to exactly what the two ends do. The sums are compared unrounded: distances from
/// the ends rounded to doubles can agree where the knots are not each other's mirror, and across
/// a narrow span that is no small difference.
fn mirrored_knots(knots: &[f64]) -> bool {
    let sum = |a: f64, b: f64| {
        let (s, e) = eft::two_sum(a, b);
        (s.is_finite() && e.is_finite()).then_some((s, e))
    };
    let ends = knots
        .first()
        .zip(knots.last())
        .and_then(|(&a, &b)| sum(a, b));
    let mut twins = knots.iter().zip(knots.iter().rev());
    ends.is_some() && twins.all(|(&a, &b)| sum(a, b) == ends)
}

/// How far apart the rational curves on one knot vector with points `P`, weights `w` and points
/// `Q`, weights `v` are at most, at every parameter; `None` where that is not finite.
///
/// At a parameter the curves are `C = sum a_i P_i` and `D = sum b_i Q_i`, `a_i = N_i w_i / sum
/// N_j w_j` and `b_i` the same with `v`, both convex weights (all positive). With `v_i = w_i
/// (1 + e_i)`, `|e_i| <= e < 1`, `b_i = a_i (1 + e_i) / (1 + E)` for `E = sum a_j e_j`, so
/// `|a_i - b_i| = a_i |E - e_i| / (1 + E) <= a_i 2 e / (1 - e)`. As `sum (a_i - b_i) = 0`,
/// `C - D = sum a_i (P_i - Q_i) + sum (a_i - b_i) (Q_i - Q_0)`, of length at most
/// `max |P_i - Q_i| + 2 e / (1 - e) max |Q_i - Q_0|`. Every step is rounded outward.
///
/// Past an open end the shares `a_i` still add up to 1, but some are negative: with `sum |a_i|` at
/// most `held` ([`held_by`]; 1 over the domain), `|E| <= held e`, and the bound is `held` times
/// that with `(held + 1) e / (1 - held e)` in the place of `2 e / (1 - e)`.
///
/// Given the three, each at least what it is: `gap` for `max |P_i - Q_i|`, `share` for `2 e /
/// (1 - e)` ([`share_moved`]) and `reach` for `max |Q_i - Q_0|`.
fn weights_apart(gap: f64, share: f64, reach: f64, held: f64) -> Option<f64> {
    let bound = Ivl::from(times(gap, held)) + Ivl::from(share) * Ivl::from(reach);
    bound.is_finite().then_some(bound.hi)
}

/// `x` times `held`, rounded up: `x` itself over the domain, where `held` is 1.
fn times(x: f64, held: f64) -> f64 {
    if held == 1.0 || x == 0.0 {
        x
    } else {
        (Ivl::from(x) * Ivl::from(held)).hi
    }
}

fn is_one(k: Ivl) -> bool {
    (k.lo, k.hi) == (1.0, 1.0)
}

/// The least and the greatest of no weights ([`with_weight`]).
const NO_WEIGHT: (f64, f64) = (f64::INFINITY, 0.0);

/// The least and the greatest weight with `x` among them; `None` where `x` is not positive or not
/// finite.
fn with_weight((least, most): (f64, f64), x: f64) -> Option<(f64, f64)> {
    (x > 0.0 && x.is_finite()).then(|| (least.min(x), most.max(x)))
}

/// `K` of [`held_by`], the most `sum |N_i|` is over the parameters `(lo, hi)`; exactly 1 inside
/// the domain.
fn bases_held(knots: &KnotVector, (lo, hi): (f64, f64)) -> Option<Ivl> {
    let (first, last) = knots.ends();
    let one = Ivl::from(1.0);
    if first <= lo && hi <= last {
        return Some(one);
    }
    let all = knots.knots();
    let second = *all.get(all.partition_point(|&k| k <= first))?;
    let before = *all.get(all.partition_point(|&k| k < last).checked_sub(1)?)?;
    let past = |by: Ivl, span: Ivl| (by / span).hi.max(0.0);
    let far = past(
        Ivl::from(first) - Ivl::from(lo),
        Ivl::from(second) - Ivl::from(first),
    )
    .max(past(
        Ivl::from(hi) - Ivl::from(last),
        Ivl::from(last) - Ivl::from(before),
    ));
    let step = one + Ivl::from(2.0) * Ivl::from(far);
    Some((0..knots.degree()).fold(one, |k, _| k * step))
}

/// The most `sum |a_i|` is of the shares `a_i = N_i w_i / sum N_j w_j` that the poles have of a
/// curve on `knots`, with `k` the most `sum |N_i|` is
/// ([`bases_held`]) and weights from the least to the greatest of `w`: exactly 1 inside the domain,
/// where none is negative. Past an open end the curve is its end span continued. That span's `N_i` are
/// combinations of its Bernstein polynomials with parts from 0 to 1 that add up to 1 for each, so at
/// `r` times the span's length past it `sum |N_i| <= K = (1 + 2 r)^p`, the negative ones at most
/// `(K - 1) / 2` of it. With the greatest weight `m` times the least, `sum N_j w_j` is at least
/// `((K + 1) - m (K - 1)) / 2` of the least, and `sum |a_i| <= 1 + 2 m (K - 1) / ((K + 1) -
/// m (K - 1))`: `K` for equal weights. `None` where that has no bound, the weights being too far
/// apart for it, and where the weights are not all positive. Rounded up.
/// The same of a net, whose functions are the products of its two directions' and `k` the product of
/// theirs.
fn held_by(k: Ivl, w: Option<(f64, f64)>) -> Option<f64> {
    let one = Ivl::from(1.0);
    if is_one(k) {
        return Some(1.0);
    }
    let m = w.map_or(one, |(least, most)| Ivl::from(most) / Ivl::from(least));
    let (more, less) = (k - one, k + one);
    let least = less - m * more;
    if least.lo.is_nan() || least.lo <= 0.0 {
        return None;
    }
    let held = one + Ivl::from(2.0) * m * more / least;
    held.hi.is_finite().then_some(held.hi.max(1.0))
}

/// `2 e / (1 - e)` of [`weights_apart`], rounded up: how much of itself a pole's share of
/// a curve moves by at most, between the weights `w` and `v`; with `held` over 1, the bound there of
/// what all the shares move by. Zero for equal weights; `None`
/// where they are not all positive, or one is apart from its twin by its whole size.
fn share_moved(w: &[f64], v: &[f64], held: f64) -> Option<f64> {
    share_of(weight_moved(w, v)?, held)
}

/// [`share_moved`] of rows whose weights are `e` of themselves apart at most ([`weight_moved`]).
fn share_of(e: f64, held: f64) -> Option<f64> {
    if e == 0.0 {
        return Some(0.0);
    }
    if e >= 1.0 {
        return None;
    }
    let (one, e) = (Ivl::from(1.0), Ivl::from(e));
    let f = if held == 1.0 {
        Ivl::from(2.0) * e / (one - e)
    } else {
        let held = Ivl::from(held);
        let rest = one - held * e;
        if rest.lo.is_nan() || rest.lo <= 0.0 {
            return None;
        }
        held * (held + one) * e / rest
    };
    f.is_finite().then_some(f.hi)
}

/// The most a weight of `v` is from its twin in `w`, as a part of that twin, rounded up. Zero for
/// equal weights only; `None` where they are not all positive.
fn weight_moved(w: &[f64], v: &[f64]) -> Option<f64> {
    if !w.iter().chain(v).all(|&x| x.is_finite() && x > 0.0) {
        return None;
    }
    if w == v {
        return Some(0.0);
    }
    let mut e = 0.0_f64;
    for (&a, &b) in w.iter().zip(v) {
        let r = (Ivl::from(b) - Ivl::from(a)) / Ivl::from(a);
        if r.mag().is_nan() {
            return None;
        }
        e = e.max(r.mag());
    }
    Some(e)
}

/// The distance between the points `a / w` and `b / v`, rounded up: the numerators' difference
/// over the weight where that is one, which loses nothing to the size of the coordinates, and
/// `(a - b) / w + b (v - w) / (w v)` where the weights are two, which loses little to it where
/// they differ by rounding. Nothing for two equal pairs.
fn quotient_apart(a: &[f64; 3], w: f64, b: &[f64; 3], v: f64) -> f64 {
    if w == v && a == b {
        return 0.0;
    }
    let ([ax, ay, az], [bx, by, bz]) = (*a, *b);
    let d = |s: f64, t: f64| {
        if w == v {
            (Ivl::from(s) - Ivl::from(t)) / Ivl::from(w)
        } else {
            (Ivl::from(s) - Ivl::from(t)) / Ivl::from(w)
                + Ivl::from(t) * (Ivl::from(v) - Ivl::from(w)) / (Ivl::from(w) * Ivl::from(v))
        }
    };
    let (x, y, z) = (d(ax, bx), d(ay, by), d(az, bz));
    round_up((x * x + y * y + z * z).sqrt().hi)
}

/// The distance between two points, rounded up.
fn apart(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let ([ax, ay, az], [bx, by, bz]) = (*a, *b);
    let d = |s: f64, t: f64| Ivl::from(s) - Ivl::from(t);
    let (x, y, z) = (d(ax, bx), d(ay, by), d(az, bz));
    round_up((x * x + y * y + z * z).sqrt().hi)
}

/// The most a point of the box `a` and one of the box `b` are apart, rounded up; infinite where
/// that is not known.
fn boxes_apart(a: &[Ivl; 3], b: &[Ivl; 3]) -> f64 {
    let ([ax, ay, az], [bx, by, bz]) = (*a, *b);
    norm3_upper([ax - bx, ay - by, az - bz].map(|d| {
        let m = d.mag();
        if m.is_nan() { f64::INFINITY } else { m }
    }))
}

/// The most two rows of points are apart, point by point, rounded up; nothing for equal rows.
fn most_apart(p: &[[f64; 3]], q: &[[f64; 3]]) -> f64 {
    p.iter()
        .zip(q)
        .filter(|(a, b)| a != b)
        .fold(0.0_f64, |m, (a, b)| m.max(apart(a, b)))
}

/// The first and the last row of `net` across `axis`.
fn end_rows<P: Copy>(net: &Net<P>, axis: ParamAxis) -> Option<[Vec<P>; 2]> {
    end_rows_over(net, axis, 0..row_len(net, axis))
}

/// How many points a row of `net` across `axis` has.
fn row_len<P>(net: &Net<P>, axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => net.ncols(),
        ParamAxis::V => net.nrows(),
    }
}

/// [`end_rows`], the points `over` of each alone.
fn end_rows_over<P: Copy>(
    net: &Net<P>,
    axis: ParamAxis,
    over: Range<usize>,
) -> Option<[Vec<P>; 2]> {
    let last = match axis {
        ParamAxis::U => net.nrows(),
        ParamAxis::V => net.ncols(),
    }
    .checked_sub(1)?;
    let row = |i: usize| -> Option<Vec<P>> {
        let at = |j: usize| match axis {
            ParamAxis::U => net.get(i, j),
            ParamAxis::V => net.get(j, i),
        };
        over.clone().map(|j| at(j).copied()).collect()
    };
    Some([row(0)?, row(last)?])
}

/// The points of a cut's two rows read between two looks at the caller's limits
/// ([`NurbsSurface::cut_gap_paid`]): a bound on the work done unasked, not a tolerance.
const ROW: usize = 64;

/// A row of `n` points in blocks of [`ROW`].
fn blocks(n: usize) -> impl Iterator<Item = Range<usize>> {
    (0..n).step_by(ROW).map(move |i| i..(i + ROW).min(n))
}

/// What a walk over a net's two end rows has found so far, each rounded up: how far a point of the
/// first is from its twin in the last at most, and how far one of the last is from the last's own
/// first, of the control points and of the quotients of the homogeneous points.
#[derive(Default)]
struct RowsApart {
    points: [f64; 2],
    quotients: [f64; 2],
}

impl RowsApart {
    /// Reads the points `over` of the end rows of `n` across `axis`; the points' own reach only
    /// where the weights have `moved`, and nothing for it is counted elsewhere. `None` where a row
    /// has no such points.
    fn read(
        &mut self,
        n: &NurbsSurface<3>,
        axis: ParamAxis,
        over: Range<usize>,
        moved: bool,
    ) -> Option<()> {
        let last_first = |net: &Net<[f64; 3]>| {
            Some(match axis {
                ParamAxis::U => *net.get(net.nrows().checked_sub(1)?, 0)?,
                ParamAxis::V => *net.get(0, net.ncols().checked_sub(1)?)?,
            })
        };
        let [p, q] = end_rows_over(n.points(), axis, over.clone())?;
        let [gap, reach] = &mut self.points;
        *gap = gap.max(most_apart(&p, &q));
        if moved {
            let q0 = last_first(n.points())?;
            *reach = q.iter().fold(*reach, |m, b| m.max(apart(b, &q0)));
        }
        let Some((w, weighted)) = n.weights().zip(n.weighted_points()) else {
            return Some(());
        };
        let v0 = match axis {
            ParamAxis::U => *w.get(w.nrows().checked_sub(1)?, 0)?,
            ParamAxis::V => *w.get(0, w.ncols().checked_sub(1)?)?,
        };
        let y0 = last_first(weighted)?;
        let [w, v] = end_rows_over(w, axis, over.clone())?;
        let [x, y] = end_rows_over(weighted, axis, over)?;
        let [gap, reach] = &mut self.quotients;
        for ((a, &wa), (b, &wb)) in x.iter().zip(&w).zip(y.iter().zip(&v)) {
            *gap = gap.max(quotient_apart(a, wa, b, wb));
            *reach = reach.max(quotient_apart(b, wb, &y0, v0));
        }
        Some(())
    }

    /// The larger bound of the two readings ([`weights_apart`]), the weights' share moved by
    /// `share`; nothing for rows equal to the bit.
    fn bound(&self, share: f64, held: f64) -> Option<f64> {
        let [points, quotients] = [self.points, self.quotients]
            .map(|[gap, reach]| Some((gap, weights_apart(gap, share, reach, held)?)));
        let ((p, of_points), (q, of_quotients)) = (points?, quotients?);
        // no share moved: without the sum's outward rounding, which is no part of the points' own
        let of_points = if share == 0.0 {
            times(p, held)
        } else {
            of_points
        };
        let same = share == 0.0 && q == 0.0;
        Some(of_points.max(if same { 0.0 } else { of_quotients }))
    }
}

/// The rounding scale [`NurbsSurface::with_period`] proves a closure to: `1000 EFF_ZERO (1 +
/// |p|max)` over the net's points (the pin's default closure tolerance, [`Tol::Scaled`]).
fn rounding_scale(s: &NurbsSurface<3>) -> f64 {
    1000.0 * EFF_ZERO * (1.0 + largest(s))
}

/// The largest coordinate of the net's points, as a size.
fn largest(s: &NurbsSurface<3>) -> f64 {
    s.points()
        .points()
        .iter()
        .fold(0.0_f64, |m, p| m.max(max_abs(Vec3::from_array(*p))))
}

/// The box of all the poles of a net, and the least and the greatest of its weights
/// ([`NurbsSurface::pole_box`]).
#[derive(Clone, Copy, Debug)]
pub struct PoleBox {
    lo: [f64; 3],
    hi: [f64; 3],
    weights: Option<(f64, f64)>,
}

impl NurbsSurface<3> {
    /// The surface repeating along `axis` with the domain's length as its period: every
    /// evaluation takes a parameter outside the domain into it by whole periods, so a curve
    /// on the surface may run on across the domain's end (a seam that bows across it), and
    /// the surface's domain is periodic there (the pin's closed-surface period, PR #19561's
    /// `is_closed` at the kernel's rounding scale).
    ///
    /// Proved, not sampled: the knots of `axis` are clamped and the end iso curves are one
    /// curve to the rounding scale `1000 EFF_ZERO (1 + |p|max)` ([`ends_within`]). The
    /// surface then closes across its ends to within that scale everywhere, and what is
    /// evaluated past an end is the surface at the other end by definition.
    ///
    /// The period is the domain's length as computed, `L = fl(b - a)` (row `PF1840`): exact
    /// where the difference is, else within half an ulp of `L` of the true length by correct
    /// rounding (a net made over a face's box may start a rounding below 0, and no float
    /// length then takes each end to the other exactly). A parameter taken into the domain by
    /// `k` whole periods is so off by at most `k` half ulps of `L` as a parameter: the same
    /// order as the rounding every parameter carries, and as [`NurbsSurface::seam_moved`]
    /// moves its seam. No point tolerance changes.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::NotClosed`](crate::NurbsSurfaceError::NotClosed) where any of
    /// these fails.
    pub fn with_period(mut self, axis: ParamAxis) -> crate::Result<Self> {
        let l = self
            .closed_length(axis)
            .ok_or(crate::NurbsSurfaceError::NotClosed { axis })?;
        self.set_period(axis, l);
        Ok(self)
    }

    /// The surface with the period along `axis` a stored copy of it states (a record's flag).
    /// [`NurbsSurface::with_period`]'s proof was made on the net the period was first recorded
    /// on; an image of that net keeps the period and not the proof: moved far off and back, its
    /// ends are apart by the rounding made there. So the same conditions are shown here to
    /// [`STATED_CLOSURE`] in place of the rounding scale.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::NotClosed`](crate::NurbsSurfaceError::NotClosed) where the ends are
    /// further apart than that, or any other of the conditions fails.
    pub fn with_stated_period(mut self, axis: ParamAxis) -> crate::Result<Self> {
        let l = self
            .closed_to(axis, STATED_CLOSURE * (1.0 + largest(&self)))
            .ok_or(crate::NurbsSurfaceError::NotClosed { axis })?;
        self.set_period(axis, l);
        Ok(self)
    }

    /// The same point set with its seam along `axis` moved to the iso line at `t`: the
    /// surface over `[t, t + L]`, `L` the period, which is this surface on `[t, b]` and this
    /// surface moved by one period on `[b, b + t - a]` for the domain `[a, b]` (the pin's
    /// `surface::spline_seam::spline_seam_at`, SolidCraft #19691: a seam is the
    /// parameterisation, not a feature of the body).
    ///
    /// The net is split at `t` by knot insertion to the degree's multiplicity
    /// ([`NurbsSurface::split`]), and the two parts are joined the other way round on the old
    /// seam: the part above `t` first, then the part below with its first row (the old
    /// seam's, the same curve as the part above's last) left out and its knots moved by the
    /// period. The old seam becomes an inner knot line of multiplicity the degree; the new
    /// seam's two end rows are the one row the insertion made at `t`, which is moved by at
    /// most an ulp of `t + L` to where the new domain's length is exact. Knot insertion is
    /// convex combinations of the control points, so the moved surface is this one to their
    /// rounding, and it is closed across its new ends ([`NurbsSurface::with_period`]).
    ///
    /// Only a smooth seam moves: closed across `axis` (its period, or
    /// [`NurbsSurface::with_period`]'s proof) and the partial along `axis` one side of the
    /// seam the other's times one positive factor at every parameter across
    /// ([`NurbsSurface::smooth_at_cut`]). A crease there is part of the shape.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::NotClosed`](crate::NurbsSurfaceError::NotClosed) for a surface not
    /// closed across `axis`; [`NurbsSurfaceError::SeamCrease`](crate::NurbsSurfaceError::SeamCrease)
    /// for one closed with a crease there, and `NotClosed` where no `t` an ulp away gives the
    /// new domain an exact length; [`NurbsSurfaceError::Edit`](crate::NurbsSurfaceError::Edit)
    /// for a `t` not strictly inside the domain (the split's).
    pub fn seam_moved(&self, axis: ParamAxis, t: f64) -> crate::Result<Self> {
        if axis == ParamAxis::V {
            // The swapped surface's u is this one's v: its refusals name v.
            return match self.swapped().seam_moved(ParamAxis::U, t) {
                Ok(s) => Ok(s.swapped()),
                Err(crate::NurbsSurfaceError::NotClosed { .. }) => {
                    Err(crate::NurbsSurfaceError::NotClosed { axis })
                }
                Err(crate::NurbsSurfaceError::SeamCrease { .. }) => {
                    Err(crate::NurbsSurfaceError::SeamCrease { axis })
                }
                Err(crate::NurbsSurfaceError::Edit { cause, .. }) => {
                    Err(crate::NurbsSurfaceError::Edit { axis, cause })
                }
                Err(e) => Err(e),
            };
        }
        let closed = match self.period(axis) {
            Some(_) => self.clone(),
            None => self.clone().with_period(axis)?,
        };
        let period = closed
            .period(axis)
            .ok_or(crate::NurbsSurfaceError::NotClosed { axis })?;
        if !closed.smooth_at_cut(axis) {
            return Err(crate::NurbsSurfaceError::SeamCrease { axis });
        }
        // The new domain `[t, t + L]` must have an exact length for the period's proof: `t`
        // is taken where `t + L` is exact, `fl(fl(t + L) - L)`, an ulp of `t + L` from it at
        // most (the seam lies there, the point set is the same).
        let end = t + period;
        let seam = end - period;
        if !(eft::two_sum(seam, period).1 == 0.0 && eft::two_sum(end, -seam) == (period, 0.0)) {
            return Err(crate::NurbsSurfaceError::NotClosed { axis });
        }
        // A knot within that rounding of `t` or of the seam (a seam asked on a knot whose move
        // by the period rounds) is where the net is cut, adding no knot an ulp beside it
        // (whose copy moved by the period would round onto the old one, more than the
        // degree's multiplicity there, PF1975); its parameter is then the seam's, an ulp of
        // `t + L` away, as any `t` is moved.
        let rounding = end.abs() * f64::EPSILON;
        let cut = closed
            .knot_vector(axis)
            .knots()
            .iter()
            .copied()
            .find(|&k| (k - t).abs() <= rounding || (k - seam).abs() <= rounding)
            .unwrap_or(seam);
        let (below, above) = closed.split(axis, cut)?;
        let kv = above.knot_vector(axis);
        let p = kv.degree();
        let mut knots: Vec<f64> = kv
            .knots()
            .iter()
            .map(|&k| if k == cut { seam } else { k })
            .collect();
        knots.pop();
        knots.extend(
            below
                .knot_vector(axis)
                .knots()
                .iter()
                .skip(p + 1)
                .map(|&k| if k == cut { end } else { k + period }),
        );
        let u = KnotVector::new(p, knots)
            .map_err(|cause| crate::NurbsSurfaceError::Edit { axis, cause })?;
        let points = joined(above.points(), below.points())?;
        let weights = match (above.weights(), below.weights()) {
            (Some(a), Some(b)) => Some(joined(a, b)?),
            _ => None,
        };
        let v = self.knot_vector(ParamAxis::V).clone();
        // the new seam is an inner line of the old net
        let ([_, _, a2, a3], [_, _, b2, b3]) = (*above.side_origins(), *below.side_origins());
        let unstated = SideOrigin::Unstated;
        let sides = [unstated, unstated, a2.joined(b2), a3.joined(b3)];
        let moved = Self::remade(u, v, points, weights, sides)?
            .with_periods_of([None, self.period(ParamAxis::V)]);
        moved.with_period(axis)
    }

    /// The one net this surface and `next` are two pieces of, `next` running on past this one's
    /// end along `axis`; `None` where that is not shown (row `PF9081`).
    ///
    /// Shown from the control points and knots alone, as a closure is: this one's last line across
    /// and `next`'s first are one curve to [`NurbsSurface::with_period`]'s scale, and the partials
    /// along `axis` leave that line the same way on both sides at every parameter of it
    /// ([`NurbsSurface::smooth_at_cut`]'s proof), so it is no crease. Where `next` starts further
    /// back, the two overlap (a piece is often cut a little past its face) and `next` is taken from
    /// this one's end on.
    ///
    /// The net's parameters are both pieces' own, and at every parameter of either's domain it lies
    /// within `within` (mm) of that piece, certified ([`NurbsSurface::apart_over`]): so the overlap
    /// is one surface at the same parameters, whatever its knots and weights are written as, and a
    /// gap or a move between the two along `axis` counts by what it does to the points, however far
    /// out the net or its parameters lie. No scale of rounding stands for that bound. A `next` that
    /// starts a rounding from this one's end has its first knots alone moved there: moved whole, as
    /// many roundings as joints would add up in the period of a ring.
    #[must_use]
    pub fn run_on(&self, next: &Self, axis: ParamAxis, within: f64) -> Option<Self> {
        let (to, from) = (self.knot_vector(axis).ends(), next.knot_vector(axis).ends());
        // (a column of the one is a column of the other)
        if [ParamAxis::U, ParamAxis::V].map(|a| self.degree(a))
            != [ParamAxis::U, ParamAxis::V].map(|a| next.degree(a))
            || self.knots(other(axis)) != next.knots(other(axis))
            || from.0 <= to.0
            || from.1 <= to.1
        {
            return None;
        }
        // a start within the rounding of the end is the end: no piece as short is cut off
        let hair = EFF_ZERO * to.0.abs().max(to.1.abs()).max(from.1.abs());
        let rest = if to.1 - from.0 > hair {
            next.split(axis, to.1).ok()?.1
        } else if from.0 - to.1 <= hair {
            next.starting_at(axis, to.1)?
        } else {
            return None;
        };
        let scale = rounding_scale(self).max(rounding_scale(&rest));
        let last = match axis {
            ParamAxis::U => self.points().nrows() - 1,
            ParamAxis::V => self.points().ncols() - 1,
        };
        let (after, before) = (rest.legs(axis, 0, 1)?, self.legs(axis, last, last - 1)?);
        self.leg_factor(&after, &before)?;
        let scale = scale.min(within);
        let joined = self.joined(&rest, axis, scale).ok()?;
        let joined = (joined.bound <= scale).then_some(joined.surface)?;
        [self, next]
            .into_iter()
            .all(|own| {
                let gap = joined.once().apart_over(&own.once(), own.domain());
                gap.is_some_and(|gap| gap <= within)
            })
            .then_some(joined)
    }

    /// The net with its domain along `axis` starting at `t`, a rounding from where it does: only
    /// its first knots move, so every other line of it, its end too, stays at its parameter, and a
    /// ring put together from pieces has the length its ends say.
    fn starting_at(&self, axis: ParamAxis, t: f64) -> Option<Self> {
        let kv = self.knot_vector(axis);
        let mut knots = kv.knots().to_vec();
        knots.iter_mut().take(kv.degree() + 1).for_each(|k| *k = t);
        self.laid(axis, KnotVector::new(kv.degree(), knots).ok()?, 1)
    }

    /// The net over its own domain, repeating nowhere.
    fn once(&self) -> Self {
        self.clone().with_periods_of([None; 2])
    }

    /// [`NurbsSurface::apart_over`] of two nets that may repeat: a bound on how far `other` lies
    /// from this one at any parameter of `region`, each read there as evaluation reads it, its
    /// copies past a cut and the step at the cut in the bound ([`NurbsSurface::repeated`]). That
    /// step is taken over all of the region the other way, past the net's ends too, where its end
    /// piece run on can widen it.
    ///
    /// `None` as there, and for a region more than a period past a net that repeats.
    #[must_use]
    pub fn apart_repeating(&self, other: &Self, region: Extent2d) -> Option<f64> {
        let (mut a, mut b, mut off) = (self.clone(), other.clone(), 0.0);
        let (mut lo, mut hi) = (region.min(), region.max());
        for axis in [ParamAxis::U, ParamAxis::V] {
            // the region the other way, which this axis leaves as it is
            let across = match axis {
                ParamAxis::U => (lo.y, hi.y),
                ParamAxis::V => (lo.x, hi.x),
            };
            let (l, h) = match axis {
                ParamAxis::U => (&mut lo.x, &mut hi.x),
                ParamAxis::V => (&mut lo.y, &mut hi.y),
            };
            let ends = |s: &Self| s.knot_vector(axis).ends();
            // both take every parameter to the same one of their one domain
            if a.period(axis).is_some() && a.period(axis) == b.period(axis) && ends(&a) == ends(&b)
            {
                (*l, *h) = ends(&a);
                (a, b) = (a.open_along(axis), b.open_along(axis));
                continue;
            }
            for s in [&mut a, &mut b] {
                let (from, to) = ends(s);
                let Some(period) = s.period(axis) else {
                    continue;
                };
                if from <= *l && *h <= to {
                    *s = s.open_along(axis);
                } else if from - period <= *l && *h <= to + period {
                    let (whole, past) = s.run_on_across(axis, across)?;
                    let copies = whole.repeated(axis, -1..=1)?;
                    off += past + copies.gap;
                    *s = copies.surface;
                } else {
                    return None;
                }
            }
        }
        let region = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y)?;
        let gap = (a.apart_over(&b, region)? + off) * (1.0 + 4.0 * f64::EPSILON);
        gap.is_finite().then_some(gap)
    }

    /// The net with its lines along `axis` run on over `across` the other way, where it does not
    /// repeat that way, its period along `axis` kept, and a bound on how far that is from what
    /// evaluation reads there ([`NurbsSurface::extended_within`]).
    fn run_on_across(&self, axis: ParamAxis, across: (f64, f64)) -> Option<(Self, f64)> {
        let other = match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let ends = self.knot_vector(other).ends();
        // (one that repeats that way is read on its own domain there, wherever the region is)
        if self.period(other).is_some() || (ends.0 <= across.0 && across.1 <= ends.1) {
            return Some((self.clone(), 0.0));
        }
        let own = self.knot_vector(axis).ends();
        let over = match axis {
            ParamAxis::U => Extent2d::from_bounds(own.0, across.0, own.1, across.1),
            ParamAxis::V => Extent2d::from_bounds(across.0, own.0, across.1, own.1),
        };
        let (longer, past) = self.extended_within(over?).ok()?;
        Some((longer.with_periods_of(self.periods()), past?))
    }

    /// The net without a period along `axis`.
    fn open_along(&self, axis: ParamAxis) -> Self {
        let [u, v] = self.periods();
        self.clone().with_periods_of(match axis {
            ParamAxis::U => [None, v],
            ParamAxis::V => [u, None],
        })
    }

    /// Whether the surface closes across its ends along `axis` as [`NurbsSurface::with_period`]
    /// proves it (clamped knots, the two end iso curves one curve to the rounding scale),
    /// whatever period it records: a net closed there but creased across its cut, which
    /// [`NurbsSurface::with_smooth_periods`] leaves without a period, closes too.
    #[must_use]
    pub fn closes(&self, axis: ParamAxis) -> bool {
        self.closed_length(axis).is_some()
    }

    /// Whether the surface [`closes`](Self::closes) along `axis` with no crease at the cut
    /// ([`NurbsSurface::with_smooth_periods`]' reading), whatever period it records: past
    /// either end it goes on as its own other end.
    #[must_use]
    pub fn closes_smoothly(&self, axis: ParamAxis) -> bool {
        self.closes(axis) && self.smooth_at_cut(axis)
    }

    /// The surface with its period in each direction [`NurbsSurface::with_period`] proves
    /// one in, and in no other: a surface closed in neither is returned as it was.
    #[must_use]
    pub fn with_periods(mut self) -> Self {
        for axis in [ParamAxis::U, ParamAxis::V] {
            if let Some(l) = self.closed_length(axis) {
                self.set_period(axis, l);
            }
        }
        self
    }

    /// The shared surface with its period in each direction [`NurbsSurface::with_period`]
    /// proves one in and the surface has no crease at the cut
    /// ([`NurbsSurface::smooth_at_cut`]). A face that ends at a cut reads the normal there
    /// from its own side on a net without a period, and from the other side on one with it:
    /// the same normal only where the two sides are one smooth surface. An open surface is
    /// neither copied nor unshared.
    #[must_use]
    pub fn with_smooth_periods(self: Arc<Self>) -> Arc<Self> {
        let new = [ParamAxis::U, ParamAxis::V].map(|axis| {
            let l = match self.period(axis) {
                None => self.closed_length(axis),
                Some(_) => None,
            };
            (axis, l.filter(|_| self.smooth_at_cut(axis)))
        });
        if new.iter().all(|(_, l)| l.is_none()) {
            return self;
        }
        let mut s = Arc::unwrap_or_clone(self);
        for (axis, l) in new {
            if let Some(l) = l {
                s.set_period(axis, l);
            }
        }
        Arc::new(s)
    }

    /// The surface over its domain's copies `copies.start() ..= copies.end()` along `axis`, the
    /// domain itself being copy 0, as one net with no period there, and bounds on how far it is
    /// from this surface: what a caller that reads the knot spans of a box past the cut reads.
    /// `None` where `axis` has no period, the range is empty, the end rows' weights are too far
    /// apart for a bound ([`NurbsSurface::cut_gap`]), or a span is hardly longer than its knots
    /// round by when moved.
    ///
    /// Each copy's first row is left out for the last row of the one before, the same curve to
    /// within the gap, so each cut is a knot of multiplicity equal to the degree.
    ///
    /// **The bounds.** A copy differs in its first row only, whose points move by `g_j`, at most
    /// `gap` long. Where the weights stay, the two surfaces are apart by `A / W`, `A = N_0(t)
    /// sum w_j B_j g_j` and `W` the weight, which is a convex combination: at most `gap`. With
    /// `t` along `axis`, `N_0` is zero past the first span and falls there at most at `k`, the
    /// degree over the span. A derivative across is the degree times differences of neighbours
    /// over their knots' distance: `l` is the largest such factor. With `r` the largest weight
    /// over the least and `q = r - 1`, over `W`: `A_t` is at most `k r gap`, `A_s` `2 l r gap`,
    /// `A_ts` `2 k l r gap`, `W_t` `k q`, `W_s` `l q` and `W_ts` `2 k l q`. The quotient rule
    /// gives `k (r + q) gap` along, `l (2 r + q) gap` across, and the mixed one.
    ///
    /// The copies' knots may round, which moves the surface besides ([`NurbsSurface::knots_moved`]).
    ///
    /// Where the row's weights move too, by `d_j`, at most `e` times the new weight, the moved
    /// `A` is `N_0 sum B_j (v_j g_j + d_j (P_j - S)) / W`, `S` the surface: with `R` the net's
    /// reach from one of its points, all of the above holds with `gap + 2 e R` for `gap`, and `S`
    /// has partials of its own, which add `e S_t` along, `e S_s` across and `e (S_ts + l (2 r +
    /// q) S_t + k (r + q) S_s)` to the mixed one. In the first span `S_t` is at most `k (2 r +
    /// q) R`, `S_s` `l (2 r + q) R` and `S_ts` `k l (4 r + 2 q (2 r + q) + 2 q) R`.
    #[must_use]
    pub fn repeated(
        &self,
        axis: ParamAxis,
        copies: core::ops::RangeInclusive<i32>,
    ) -> Option<Repeated> {
        let period = self.period(axis)?;
        let (from, to) = (*copies.start(), *copies.end());
        if from > to {
            return None;
        }
        let kv = self.knot_vector(axis);
        let p = kv.degree();
        // A clamped vector's knots are `p + 1` at each end and the rest between.
        let inner = kv
            .knots()
            .get(p + 1..kv.knots().len().checked_sub(p + 1)?)?;
        let (a, b) = kv.ends();
        // `t` moved by `k` periods, and a bound on how far `at` is from where that is exactly
        let moved = |t: f64, k: i32| t + f64::from(k) * period;
        let off = |at: f64, t: f64, k: i32| {
            let (by, low) = eft::two_prod(f64::from(k), period);
            let (sum, rest) = eft::two_sum(t, by);
            if at == sum && rest == 0.0 && low == 0.0 {
                0.0
            } else {
                (Ivl::from(at) - Ivl::from(sum) - Ivl::from(rest) - Ivl::from(low)).mag()
            }
        };
        let mut knots = vec![moved(a, from); p + 1];
        let (mut shift, mut cut) = (off(moved(a, from), a, from), 0.0_f64);
        for k in from..=to {
            for &t in inner {
                knots.push(moved(t, k));
                shift = shift.max(off(moved(t, k), t, k));
            }
            let end = moved(b, k);
            knots.extend(core::iter::repeat_n(end, p));
            shift = shift.max(off(end, b, k));
            if k < to {
                cut = cut.max(off(end, b, k)).max(off(end, a, k + 1));
            }
        }
        knots.push(moved(b, to));
        let long = KnotVector::new(p, knots).ok()?;
        let count = usize::try_from(i64::from(to) - i64::from(from) + 1).ok()?;
        let s = self.laid(axis, long, count)?;
        let moved = if from == to {
            RowMoved::default()
        } else {
            self.row_moved(axis)?
        };
        let rows = if moved.gap > 0.0 {
            self.row_moves(axis, moved)
        } else {
            Off::default()
        };
        // A cut's knot stands for the end of one copy and the start of the next, which a rounded
        // period leaves up to `2 cut` apart: the way over the cut passes both.
        let shift = if shift > 0.0 || cut > 0.0 {
            round_up(shift.max(cut) + 2.0 * cut)
        } else {
            0.0
        };
        let off = if shift > 0.0 {
            let by = self.knots_moved(axis, shift)?;
            let sum = |a: f64, b: f64| if a > 0.0 { round_up(a + b) } else { b };
            Off {
                gap: sum(rows.gap, by.gap),
                along: sum(rows.along, by.along),
                across: sum(rows.across, by.across),
                twist: sum(rows.twist, by.twist),
            }
        } else {
            rows
        };
        Some(Repeated {
            surface: s,
            gap: off.gap,
            slopes: match axis {
                ParamAxis::U => [off.along, off.across],
                ParamAxis::V => [off.across, off.along],
            },
            twist: off.twist,
            shift,
        })
    }

    /// The surface over the copies `copies.start() ..= copies.end()` along `axis` as one net, for a
    /// piece of it to be cut from. Its knots are the lines [`NurbsSurface::knot_lines`] writes, bit
    /// for bit, and the copy `whole` keeps both its end rows: a cut past it has the row of the copy
    /// before the cut, one before it the row of the copy after.
    ///
    /// Points are read on it as on any net. Its knots may round, so proofs do not read its own
    /// formula: they read this surface's, moved by whole periods ([`NurbsSurface::piece_of`]).
    /// `None` where `axis` has no period, its knots are not clamped, or the range is empty.
    #[must_use]
    pub fn copies_about(
        &self,
        axis: ParamAxis,
        copies: core::ops::RangeInclusive<i32>,
        whole: i32,
    ) -> Option<Self> {
        let period = self.period(axis)?;
        let (from, to) = (*copies.start(), *copies.end());
        let kv = self.knot_vector(axis);
        if from > to || !kv.is_clamped() {
            return None;
        }
        let p = kv.degree();
        // A clamped vector's knots are `p + 1` at each end and the rest between.
        let inner = kv
            .knots()
            .get(p + 1..kv.knots().len().checked_sub(p + 1)?)?;
        let (a, b) = kv.ends();
        let line = |own: f64, k: i32| line_on([a, b], period, own, f64::from(k));
        let mut knots = vec![line(b, from.checked_sub(1)?); p + 1];
        for k in from..=to {
            knots.extend(inner.iter().map(|&t| line(t, k)));
            knots.extend(core::iter::repeat_n(line(b, k), p));
        }
        knots.push(line(b, to));
        self.laid_about(axis, KnotVector::new(p, knots).ok()?, copies, whole)
    }

    /// The net's rows across `axis` once for each of `copies` copies, one after the other on
    /// `knots`, each copy's first row left out for the last of the one before, with no period along
    /// `axis`: the control points, the weights and the homogeneous points as this net stores them
    /// (made again from `P` and `w`, the homogeneous ones would round, and evaluation reads those).
    /// `None` where `knots` is not of the degree or the length for them, or `copies` is 0.
    #[must_use]
    pub fn laid(&self, axis: ParamAxis, knots: KnotVector, copies: usize) -> Option<Self> {
        let last = i32::try_from(copies).ok()?.checked_sub(1)?;
        self.laid_about(axis, knots, 0..=last, 0)
    }

    /// [`NurbsSurface::laid`], the copy `whole` of `copies` keeping both its end rows: a cut past it
    /// has the row of the copy before the cut, one before it the row of the copy after.
    #[must_use]
    pub fn laid_about(
        &self,
        axis: ParamAxis,
        knots: KnotVector,
        copies: core::ops::RangeInclusive<i32>,
        whole: i32,
    ) -> Option<Self> {
        let p = self.degree(axis);
        let points = repeat(self.points(), axis, copies.clone(), whole)?;
        let rows = match axis {
            ParamAxis::U => points.nrows(),
            ParamAxis::V => points.ncols(),
        };
        if knots.degree() != p || knots.knots().len() != rows + p + 1 {
            return None;
        }
        let rational = match self.weights().zip(self.weighted_points()) {
            Some((w, x)) => Some((
                repeat(w, axis, copies.clone(), whole)?,
                repeat(x, axis, copies, whole)?,
            )),
            None => None,
        };
        let (u, v) = match axis {
            ParamAxis::U => (knots, self.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (self.knot_vector(ParamAxis::U).clone(), knots),
        };
        check_knots(&u, &v).ok()?;
        let [pu, pv] = self.periods();
        // Whole lines, bit for bit: a side across them is each copy's own. The end lines may be the
        // other end's, one curve with them to rounding.
        let [u0, u1, v0, v1] = *self.side_origins();
        let sides = match axis {
            ParamAxis::U => [u0.joined(u1).older(), u0.joined(u1).older(), v0, v1],
            ParamAxis::V => [u0, u1, v0.joined(v1).older(), v0.joined(v1).older()],
        };
        Some(
            Self::from_valid_parts(u, v, points, rational, sides).with_periods_of(match axis {
                ParamAxis::U => [None, pv],
                ParamAxis::V => [pu, None],
            }),
        )
    }

    /// Bounds on how far the surface `S` is from `T`, itself with its knots along `axis` each
    /// moved by at most `e` on its own, knots at one place together: at every parameter, and for
    /// the partial along and the mixed one save between the two places of a knot of full
    /// multiplicity ([`Repeated::shift`]). `None` where `e` is not small beside the shortest span.
    /// The points jump at no knot: no surface's knots repeat past the degree.
    ///
    /// **Why.** At a parameter across, `S` is a function of the vector `n` of basis values along
    /// `axis`, a convex combination: `S(n) = A(n) / W(n)`. Its derivative along a vector `h` of
    /// sum 0 is `D[h] = sum h_i sum B_j w_ij (P_ij - S) / W`, at most `c |h|`, `c = 2 r R`, `|h|`
    /// the sum of the sizes, `R` the net's reach from one of its points and `r` the largest
    /// weight over the least. The weight's own is `W[h] / W`, at most `o |h|`, `o = (r - 1) / 2`,
    /// and the second is `-(D[h] W[k] + D[k] W[h]) / W`. With `l` the degree over the least span
    /// across, the partial across of `D[h]` is at most `d |h|`, `d = 4 l r r R`, and that of
    /// `W[h] / W` at most `m |h|`, `m = l (r - 1) (1 + o)`.
    ///
    /// Let `h` be the least span, `g = h - 2 e` and `p` the degree. A parameter `u` in a span of
    /// `T` has an `x` in the same span of `S` at most `e` away. There de Boor's `p` steps take
    /// ratios `A / D <= 1` over spans, `D` at least `g`, `A` and `D` moved by at most `2 e`: each
    /// ratio by at most `4 e / g`. So the values `n` move by at most `d0 = 8 p e / g`. Their
    /// derivatives, `p` times differences of the values one degree lower over spans, move by at
    /// most `d1 = 2 p (8 (p - 1) e / g + 2 e / h) / g`, and are at most `n1 = 2 p / h` and
    /// `n2 = 4 p (p - 1) / h^2`. From `x` to `u` on `S` itself the way is at most `e`.
    /// Together, with `y = d0 + e n1`:
    ///
    /// - the points: `c y`; the partial across: `d y`;
    /// - the partial along: `f(c, 2 c o)`, and the mixed one: `f(d, 2 (d o + c m))`, where
    ///   `f(a, b) = 3 (a d1 + b d0 n1) + e (a n2 + b n1^2)`.
    ///
    /// The first part of `f` is counted three times, so that a jump of `S` at a knot is one of `T`
    /// there and no more than what is stated.
    fn knots_moved(&self, axis: ParamAxis, e: f64) -> Option<Off> {
        let kv = self.knot_vector(axis);
        let h = (kv.knots().windows(2))
            .filter_map(|w| match w {
                [a, b] if b > a => Some(b - a),
                _ => None,
            })
            .fold(f64::INFINITY, f64::min)
            * (1.0 - f64::EPSILON);
        let g = (h - 2.0 * e) * (1.0 - 2.0 * f64::EPSILON);
        // Half the span left, so that no way passes two knots.
        if !(g.is_finite() && g >= 0.5 * h) {
            return None;
        }
        let p = kv.degree() as f64;
        let reach = self.reach()?;
        let r = self.weight_ratio();
        let q = r - 1.0;
        let l = self.rate_across(axis);
        let (c, o) = (2.0 * r * reach, 0.5 * q);
        let (d, m) = (4.0 * l * r * r * reach, l * q * (1.0 + o));
        let d0 = 8.0 * p * e / g;
        let d1 = 2.0 * p * (8.0 * (p - 1.0) * e / g + 2.0 * e / h) / g;
        let (n1, n2) = (2.0 * p / h, 4.0 * p * (p - 1.0) / (h * h));
        let y = d0 + e * n1;
        let f = |a: f64, b: f64| 3.0 * (a * d1 + b * d0 * n1) + e * (a * n2 + b * n1 * n1);
        // Sums and products of numbers that are not negative: each rounds by half an ulp.
        let up = 1.0 + 128.0 * f64::EPSILON;
        let off = Off {
            gap: c * y * up,
            along: f(c, 2.0 * c * o) * up,
            across: d * y * up,
            twist: f(d, 2.0 * (d * o + c * m)) * up,
        };
        [off.gap, off.along, off.across, off.twist]
            .iter()
            .all(|x| x.is_finite())
            .then_some(off)
    }

    /// The net's reach from its first point, as evaluation reads its points: the largest distance,
    /// from above.
    // perf: read in plain numbers, their rounding added at the end. In enclosures it was most of
    // the cost of a net's copies: 2.8M of 3.2M instructions on 40 by 40 rational points.
    fn reach(&self) -> Option<f64> {
        fn far(points: impl Iterator<Item = [f64; 3]> + Clone) -> Option<f64> {
            let [x, y, z] = points.clone().next()?;
            let (mut square, mut size) = (0.0_f64, 0.0_f64);
            for [a, b, c] in points {
                size = size.max(a.abs()).max(b.abs()).max(c.abs());
                let (a, b, c) = (a - x, b - y, c - z);
                square = square.max(a * a + b * b + c * c);
            }
            // Two quotients rounded by half an ulp each, three coordinates; the few roundings of
            // the length; and squares lost under the least number.
            let up = 1.0 + 8.0 * f64::EPSILON;
            Some(square.sqrt() * up + 4.0 * f64::EPSILON * size + 1e-150)
        }
        match self.weights().zip(self.weighted_points()) {
            None => far(self.points().points().iter().copied()),
            Some((w, x)) => {
                let all = x.points().iter().zip(w.points());
                far(all.map(|(x, &w)| x.map(|c| c / w)))
            }
        }
    }

    /// The largest weight over the least; 1 without weights.
    fn weight_ratio(&self) -> f64 {
        self.weights().map_or(1.0, |w| {
            let (lo, hi) = w
                .points()
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(a, b), x| (a.min(*x), b.max(*x)));
            hi / lo
        })
    }

    /// The largest factor of a difference of neighbours among the first `n` rows across `axis` in
    /// the partial along it.
    fn rate(&self, axis: ParamAxis, n: usize) -> f64 {
        let kv = self.knot_vector(axis);
        let p = kv.degree();
        let widths = kv.knots().iter().skip(1).zip(kv.knots().iter().skip(p + 1));
        let least = widths
            .take(n)
            .map(|(a, b)| b - a)
            .filter(|w| *w > 0.0)
            .fold(f64::INFINITY, f64::min);
        p as f64 / least
    }

    /// [`NurbsSurface::rate`] over every row in the direction across `axis`.
    fn rate_across(&self, axis: ParamAxis) -> f64 {
        match other(axis) {
            ParamAxis::U => self.rate(ParamAxis::U, self.points().nrows() - 1),
            ParamAxis::V => self.rate(ParamAxis::V, self.points().ncols() - 1),
        }
    }

    /// The most the surface moves, at every parameter of its domain, where either end row across
    /// `axis` stands in for the other, rounded up: [`NurbsSurface::cut_gap`], and more where the
    /// rows' weights differ. Nothing for end rows equal to the bit; `None` where there is no bound.
    ///
    /// With `g_j` what the row's points move by and `d_j` its weights, at most `e` times the weight
    /// that stands in, the surface moves by `N (sum B_j (v_j g_j + d_j (P_j - S))) / W`, `N` the
    /// row's own basis function ([`NurbsSurface::repeated`]): at most the gap and `2 e R`, `R` the
    /// net's reach from one of its points. `e` is read against both rows, so it holds both ways.
    #[must_use]
    pub fn row_swap_gap(&self, axis: ParamAxis) -> Option<f64> {
        let gap = self.cut_gap(axis)?;
        let Some(w) = self.weights() else {
            return Some(gap);
        };
        let [first, last] = end_rows(w, axis)?;
        let e = weight_moved(&last, &first)?.max(weight_moved(&first, &last)?);
        if e == 0.0 {
            return Some(gap);
        }
        let reach = Ivl::from(self.reach()?) + Ivl::from(gap);
        let gap = (Ivl::from(gap) + Ivl::from(2.0) * Ivl::from(e) * reach).hi;
        gap.is_finite().then_some(gap)
    }

    /// What putting the last row across `axis` in the first one's place moves
    /// ([`NurbsSurface::repeated`]): the gap at the cut, and more where the rows' weights differ.
    fn row_moved(&self, axis: ParamAxis) -> Option<RowMoved> {
        let gap = self.cut_gap(axis)?;
        let still = RowMoved { gap, weight: 0.0 };
        let Some(w) = self.weights() else {
            return Some(still);
        };
        let [first, last] = end_rows(w, axis)?;
        let e = weight_moved(&last, &first)?;
        if e == 0.0 {
            return Some(still);
        }
        let weight = (Ivl::from(e) * Ivl::from(self.reach()?)).hi;
        let gap = (Ivl::from(gap) + Ivl::from(2.0) * Ivl::from(weight)).hi;
        gap.is_finite().then_some(RowMoved { gap, weight })
    }

    /// The bounds of [`NurbsSurface::repeated`] for the first row across `axis` having moved as
    /// `moved` says.
    fn row_moves(&self, axis: ParamAxis, moved: RowMoved) -> Off {
        let (k, l) = (self.rate(axis, 1), self.rate_across(axis));
        let r = self.weight_ratio();
        let q = r - 1.0;
        let up = moved.gap * (1.0 + 32.0 * f64::EPSILON);
        let (mut along, mut over) = (k * (r + q) * up, l * (2.0 * r + q) * up);
        let mut twist = k * l * (2.0 * r + 3.0 * r * q + 2.0 * q + 2.0 * q * q) * up;
        if moved.weight > 0.0 {
            // the surface's own partials, over its reach
            let own = 2.0 * r + q;
            let mixed = 4.0 * r + 2.0 * q * own + 2.0 * q + own * own + own * (r + q);
            let up = moved.weight * (1.0 + 64.0 * f64::EPSILON);
            along += k * own * up;
            over += l * own * up;
            twist += k * l * mixed * up;
        }
        Off {
            gap: moved.gap,
            along,
            across: over,
            twist,
        }
    }

    /// The most the surface at one end of `axis` is from the surface at the other, at every
    /// parameter across, rounded up: the step a line takes at the cut of a net that repeats
    /// there. The proof of a period ([`NurbsSurface::with_period`],
    /// [`NurbsSurface::with_stated_period`]) allows such a gap, which no partial counts. Nothing
    /// for end rows equal to the bit.
    ///
    /// The larger of two readings of a rational net's end rows: its control points, and the
    /// quotients of the homogeneous points it stores, which evaluation reads: a stored point is
    /// its quotient rounded, and two quotients may round to one point.
    ///
    /// `None` where the knots are not clamped (the rows are not the ends then) or the weights
    /// are too far apart for a bound ([`ends_within`]'s, with the weights in it).
    ///
    /// Over the other parameter's domain: a caller that reads the net past an open end of that asks
    /// for [`NurbsSurface::cut_gap_over`].
    #[must_use]
    pub fn cut_gap(&self, axis: ParamAxis) -> Option<f64> {
        let Ok(gap) = self.cut_gap_paid(axis, |_| Ok::<_, Infallible>(()));
        gap
    }

    /// [`NurbsSurface::cut_gap`] for a caller with a limit on its work: a row may be hundreds of
    /// thousands of points long. The rows are read in blocks of 64 points, and `pay` is asked before
    /// each: for one unit the first time a block is read, and for none where a rational net's is
    /// read again, its weights known.
    ///
    /// # Errors
    ///
    /// The first error of `pay`; nothing more is read then.
    pub fn cut_gap_paid<E>(
        &self,
        axis: ParamAxis,
        pay: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<f64>, E> {
        let (lo, hi) = self.knot_vector(axis.opposite()).ends();
        self.cut_gap_over_paid(axis, (lo, hi), pay)
    }

    /// The box of all the net's poles and the range of its weights, which
    /// [`NurbsSurface::box_past`] widens for any range of the net: read once for all of them. The
    /// rounding of a stored point of a rational net is in it. `pay` is asked before each 1,024 poles
    /// with how many numbers and points those are, the weights and the quotients counted; its error
    /// ends the walk. `None` where the net has no such box: a weight is not positive.
    ///
    /// # Errors
    ///
    /// `pay`'s.
    pub fn pole_box<E>(
        &self,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<PoleBox>, E> {
        const BLOCK: usize = 1 << 10;
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let mut hold = |p: [Ivl; 3]| {
            for ((lo, hi), x) in lo.iter_mut().zip(&mut hi).zip(p) {
                *lo = lo.min(x.lo);
                *hi = hi.max(x.hi);
            }
        };
        let mut rational = (self.weights().zip(self.weighted_points()))
            .map(|(w, of)| (w.points().chunks(BLOCK), of.points().chunks(BLOCK)));
        let mut weights = rational.is_some().then_some(NO_WEIGHT);
        for block in self.points().points().chunks(BLOCK) {
            pay(block.len() * if rational.is_some() { 3 } else { 1 })?;
            for p in block {
                hold(p.map(Ivl::from));
            }
            let Some((w, of)) = &mut rational else {
                continue;
            };
            for (&w, p) in w
                .next()
                .into_iter()
                .flatten()
                .zip(of.next().into_iter().flatten())
            {
                let Some(ends) = weights.and_then(|ends| with_weight(ends, w)) else {
                    return Ok(None);
                };
                weights = Some(ends);
                hold(p.map(|x| Ivl::from(x) / Ivl::from(w)));
            }
        }
        Ok(Some(PoleBox { lo, hi, weights }))
    }

    /// The corners of a box that holds the net over `u` and `v`, past an open end too, from the box
    /// of all its `poles` ([`NurbsSurface::pole_box`]), however many spans that is. The point there
    /// is the poles' sum with shares that add up to 1, the negative ones at most `(held - 1) / 2` of
    /// it ([`held_by`]), so it is at most that part of the poles' box past the box. A direction
    /// that repeats is read on its copies. `None` where the weights leave no bound so far out, and
    /// where it is not finite. `poles` must be this very net's: another net's box bounds nothing here,
    /// and is not told.
    #[must_use]
    pub fn box_past(&self, poles: &PoleBox, u: (f64, f64), v: (f64, f64)) -> Option<[Point3; 2]> {
        let of = |axis, over| match self.period(axis) {
            Some(_) => Some(Ivl::from(1.0)),
            None => bases_held(self.knot_vector(axis), over),
        };
        let k = of(ParamAxis::U, u)? * of(ParamAxis::V, v)?;
        let past = (Ivl::from(held_by(k, poles.weights)?) - Ivl::from(1.0)) * Ivl::from(0.5);
        let mut out = [poles.lo, poles.hi];
        let [lo, hi] = &mut out;
        for (lo, hi) in lo.iter_mut().zip(hi) {
            let (a, b) = (Ivl::from(*lo), Ivl::from(*hi));
            let by = Ivl::from((past * (b - a)).hi.max(0.0));
            (*lo, *hi) = ((a - by).lo, (b + by).hi);
            if !(lo.is_finite() && hi.is_finite()) {
                return None;
            }
        }
        Some(out.map(|[x, y, z]| Point3::new(x, y, z)))
    }

    /// [`NurbsSurface::cut_gap`] with the other parameter over `along`: past an open end of that
    /// direction the net's end span runs on, and there the two ends of `axis` part from each other by
    /// more than their rows do ([`held_by`]). On a last span of the length `2^-30` whose rows are
    /// `g` apart at its end, they are `2 g` apart as far again. `None` where
    /// [`NurbsSurface::cut_gap`] is, and where the end rows' weights leave no bound so far out.
    #[must_use]
    pub fn cut_gap_over(&self, axis: ParamAxis, along: (f64, f64)) -> Option<f64> {
        let Ok(gap) = self.cut_gap_over_paid(axis, along, |_| Ok::<_, Infallible>(()));
        gap
    }

    /// [`NurbsSurface::cut_gap_over`], paid for as [`NurbsSurface::cut_gap_paid`] says.
    ///
    /// # Errors
    ///
    /// The first error of `pay`; nothing more is read then.
    pub fn cut_gap_over_paid<E>(
        &self,
        axis: ParamAxis,
        along: (f64, f64),
        mut pay: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Option<f64>, E> {
        if !self.knot_vector(axis).is_clamped() {
            return Ok(None);
        }
        let across = axis.opposite();
        let k = if self.period(across).is_some() {
            Some(Ivl::from(1.0))
        } else {
            bases_held(self.knot_vector(across), along)
        };
        let Some(k) = k else {
            return Ok(None);
        };
        let n = row_len(self.points(), axis);
        // how far the weights are apart first: every point's part of the bound turns on it, and on
        // the range of the first row's
        let (mut moved, mut ends) = (0.0_f64, None);
        if let Some(w) = self.weights() {
            let mut range = NO_WEIGHT;
            for over in blocks(n) {
                pay(1)?;
                let read = end_rows_over(w, axis, over).and_then(|[w, v]| {
                    let range = w.iter().try_fold(range, |ends, &x| with_weight(ends, x))?;
                    Some((weight_moved(&w, &v)?, range))
                });
                let Some((e, held)) = read else {
                    return Ok(None);
                };
                (moved, range) = (moved.max(e), held);
            }
            ends = Some(range);
        }
        let Some(held) = held_by(k, ends) else {
            return Ok(None);
        };
        let Some(share) = share_of(moved, held) else {
            return Ok(None);
        };
        let mut rows = RowsApart::default();
        for over in blocks(n) {
            pay(u64::from(self.weights().is_none()))?;
            if rows.read(self, axis, over, share > 0.0).is_none() {
                return Ok(None);
            }
        }
        Ok(rows.bound(share, held))
    }

    /// How far the image of the surface under `map` is at most from the surface itself, read
    /// straight or backward along each axis, whichever of the four is nearest: at every parameter,
    /// rounded up. Under a reflection, how nearly the plane is a mirror of the whole net, its
    /// parameters' start included: a ring whose start stands off the plane is its own mirror image
    /// as a shape, and gets a wide bound here.
    ///
    /// `map` is taken as its stored coefficients say; the poles are the quotients of the stored
    /// homogeneous points, as evaluation reads them, and they and their images are enclosed. An
    /// affine map takes the surface to the one with its poles mapped, on the same weights, so
    /// [`weights_apart`]'s bound holds. A reading backward along an axis is asked only where the
    /// knots are exactly each other's mirror ([`mirrored_knots`]).
    ///
    /// `None` where no reading has a bound: a value that is not finite, or weights too far apart.
    // perf: one pass over the control points for each reading
    #[must_use]
    pub fn image_gap(&self, map: &Affine) -> Option<f64> {
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let ones = vec![1.0; rows * cols];
        let own = self.weights().map_or(ones.as_slice(), Net::points);
        let stored = self
            .weighted_points()
            .unwrap_or_else(|| self.points())
            .points();
        let poles: Vec<[Ivl; 3]> = stored
            .iter()
            .zip(own)
            .map(|(p, &w)| p.map(|x| Ivl::from(x) / Ivl::from(w)))
            .collect();
        let (axes, shift) = (
            [map.x_axis(), map.y_axis(), map.z_axis()].map(Vec3::to_array),
            map.translation_part().to_array(),
        );
        let images: Vec<[Ivl; 3]> = poles
            .iter()
            .map(|p| {
                let mut q = shift.map(Ivl::from);
                for (a, &x) in axes.iter().zip(p) {
                    for (q, &a) in q.iter_mut().zip(a) {
                        *q = *q + x * Ivl::from(a);
                    }
                }
                q
            })
            .collect();
        let ways = |axis: ParamAxis| {
            let even = mirrored_knots(self.knot_vector(axis).knots());
            [Some(false), even.then_some(true)]
        };
        let mut least: Option<f64> = None;
        for back_u in ways(ParamAxis::U).into_iter().flatten() {
            for back_v in ways(ParamAxis::V).into_iter().flatten() {
                let at = |i: usize, back: bool, n: usize| if back { n - 1 - i } else { i };
                let mut net = Vec::with_capacity(rows * cols);
                let mut w = Vec::with_capacity(rows * cols);
                for i in 0..rows {
                    for j in 0..cols {
                        let k = at(i, back_u, rows) * cols + at(j, back_v, cols);
                        net.push(*images.get(k)?);
                        w.push(*own.get(k)?);
                    }
                }
                let Some(share) = share_moved(own, &w, 1.0) else {
                    continue;
                };
                let first = net.first()?;
                let (mut gap, mut reach) = (0.0_f64, 0.0_f64);
                for (p, q) in poles.iter().zip(&net) {
                    gap = gap.max(boxes_apart(p, q));
                    reach = reach.max(boxes_apart(q, first));
                }
                let bound = Ivl::from(gap) + Ivl::from(share) * Ivl::from(reach);
                if bound.is_finite() {
                    least = Some(least.map_or(bound.hi, |l| l.min(bound.hi)));
                }
            }
        }
        least
    }

    /// The parameters of `axis` at which the surface, taken as one sheet, is cut into faces:
    /// the interior knots of full multiplicity where the two sides make a crease or are two
    /// shapes (a line and the arc tangent to it).
    ///
    /// - A crease: the partials along `axis` from the two sides are not shown to run one way
    ///   (to 1e-4 radians) at every parameter across. Their lengths may differ: a joint of two
    ///   collinear lines is no cut, whatever their lengths.
    /// - Two shapes: neither the partial nor the curvature runs on, as [`knot_joins`] reads
    ///   them. That is read at samples and only ever adds a cut to a smooth joint.
    ///
    /// The pin's `find_knots_by_max_continuity` at `G1`, which reads both at samples and so
    /// misses a crease that is none at any of them.
    #[must_use]
    pub fn cuts(&self, axis: ParamAxis) -> Vec<f64> {
        let kv = self.knot_vector(axis);
        let (a, b) = kv.ends();
        let full: Vec<f64> = kv
            .breakpoints()
            .filter(|&(t, m)| a < t && t < b && m >= kv.degree())
            .map(|(t, _)| t)
            .collect();
        if full.is_empty() {
            return full;
        }
        let joins = knot_joins(self, axis).at;
        let one_shape = |t: f64| {
            let join = joins.iter().find(|&&(k, _)| k == t).and_then(|&(_, j)| j);
            join.is_none_or(|j| j.geometric == Order::Two || j.parametric >= Order::One)
        };
        full.into_iter()
            .filter(|&t| !(self.runs_on(axis, t) && one_shape(t)))
            .collect()
    }

    /// Whether the partials along `axis` on the two sides of the interior knot `t` of
    /// multiplicity `degree` are shown to run one way: they are in proportion
    /// ([`NurbsSurface::leg_factor`]), or every leg of both sides runs along one line.
    fn runs_on(&self, axis: ParamAxis, t: f64) -> bool {
        let legs = || {
            let row = self.knot_vector(axis).span(t, Approach::Below).ok()?;
            let after = self.legs(axis, row, row + 1)?;
            Some((after, self.legs(axis, row, row.checked_sub(1)?)?))
        };
        legs().is_some_and(|(after, before)| {
            self.leg_factor(&after, &before).is_some() || self.legs_in_line(&after, &before)
        })
    }

    /// Whether every leg of both sides points one way to [`SMOOTH_CUT`], each side's weight
    /// ratios one number to rounding: a partial is then a sum of its legs with factors of one
    /// sign (the `m` part of [`NurbsSurface::leg_factor`] is zero), so it points that way too.
    fn legs_in_line(&self, after: &[(Vec3, f64)], before: &[(Vec3, f64)]) -> bool {
        let scale = rounding_scale(self);
        let longest = after
            .iter()
            .map(|&(leg, _)| leg)
            .max_by(|a, b| a.length_squared().total_cmp(&b.length_squared()));
        let Some(way) = longest.and_then(Vec3::normalized) else {
            return false;
        };
        [after, before].iter().all(|side| {
            let m0 = side.first().map_or(f64::NAN, |&(_, m)| m);
            side.iter().all(|&(leg, m)| {
                let length = leg.length();
                let on = (leg - *way * length).length() <= SMOOTH_CUT * length;
                (on || length <= scale) && (m - m0).abs() <= 1000.0 * EFF_ZERO * m0.abs()
            })
        })
    }

    /// Whether the partial along `axis` at the domain's end is that at its start, up to one
    /// positive factor and an angle of [`SMOOTH_CUT`], at every parameter of the cut: shown from
    /// the control points ([`NurbsSurface::leg_factor`]), for a net whose end rows are one
    /// curve.
    fn smooth_at_cut(&self, axis: ParamAxis) -> bool {
        let last = match axis {
            ParamAxis::U => self.points().nrows() - 1,
            ParamAxis::V => self.points().ncols() - 1,
        };
        let legs = self.legs(axis, 0, 1).zip(self.legs(axis, last, last - 1));
        legs.is_some_and(|(start, end)| self.leg_factor(&start, &end).is_some())
    }

    /// The one positive factor by which the partial before a row of the net is the partial
    /// after it times the ratio of the knot spans, up to an angle of [`SMOOTH_CUT`] at every
    /// parameter across; `None` where the control points do not show one. `after` and `before`
    /// are the row's [`NurbsSurface::legs`] on its two sides.
    ///
    /// With `P`, `w` the row and `Q`, `x` the next one, the partial after it is `(p / span) sum
    /// B_j x_j (Q_j - C) / w(v)`, `C` the point. Its sum is `sum B_j (E_j + m_j w_j (P_j - C))`
    /// with the legs `E_j = x_j (Q_j - P_j)` and `m_j = x_j / w_j`, and the `m` part is zero
    /// where `m` is one number for all `j`. So the two partials are in proportion where every
    /// leg before is `k` times its leg after to [`SMOOTH_CUT`] of its length, and the `m`
    /// before less `k` times the one after is one number to rounding. A column with no leg on
    /// either side (a pole of the net) asks nothing.
    fn leg_factor(&self, after: &[(Vec3, f64)], before: &[(Vec3, f64)]) -> Option<f64> {
        let scale = rounding_scale(self);
        let longest = after
            .iter()
            .zip(before)
            .max_by(|a, b| a.0.0.length_squared().total_cmp(&b.0.0.length_squared()));
        let (&(a, _), &(b, _)) = longest?;
        let k = a.dot(b) / a.length_squared();
        if !(k.is_finite() && k > 0.0) {
            return None;
        }
        let m0 = after
            .first()
            .zip(before.first())
            .map(|(a, b)| b.1 - k * a.1);
        after
            .iter()
            .zip(before)
            .all(|(&(a, m), &(b, n))| {
                let apart = (b - a * k).length();
                let turned = apart <= SMOOTH_CUT * (k * a.length()).min(b.length());
                let turn = m0.map_or(f64::NAN, |m0| ((n - k * m) - m0).abs());
                (turned || apart <= scale * (1.0 + k))
                    && turn <= 1000.0 * EFF_ZERO * (n.abs() + k * m.abs())
            })
            .then_some(k)
    }

    /// Per column of the net's row `row` across `axis`, the leg and the weight ratio
    /// [`NurbsSurface::leg_factor`] reads towards the neighbouring row `next`, both forwards.
    fn legs(&self, axis: ParamAxis, row: usize, next: usize) -> Option<Vec<(Vec3, f64)>> {
        let across = match axis {
            ParamAxis::U => self.points().ncols(),
            ParamAxis::V => self.points().nrows(),
        };
        let at = |i: usize, j: usize| {
            let (i, j) = match axis {
                ParamAxis::U => (i, j),
                ParamAxis::V => (j, i),
            };
            let w = match self.weights() {
                Some(w) => *w.get(i, j)?,
                None => 1.0,
            };
            Some((Vec3::from_array(*self.points().get(i, j)?), w))
        };
        let sign = if next > row { 1.0 } else { -1.0 };
        (0..across)
            .map(|j| {
                let ((p, w), (q, x)) = (at(row, j)?, at(next, j)?);
                Some(((q - p) * (sign * x), sign * x / w))
            })
            .collect()
    }

    /// The domain's length along `axis` where [`NurbsSurface::with_period`]'s proof holds.
    fn closed_length(&self, axis: ParamAxis) -> Option<f64> {
        self.closed_to(axis, rounding_scale(self))
    }

    /// The domain's length `fl(b - a)` along `axis` where the knots are clamped and the two
    /// end iso curves are one to `scale` (the period's rounding:
    /// [`NurbsSurface::with_period`]).
    fn closed_to(&self, axis: ParamAxis, scale: f64) -> Option<f64> {
        let kv = self.knot_vector(axis);
        let (a, b) = kv.ends();
        let l = b - a;
        if !(kv.is_clamped() && l.is_finite() && l > 0.0) {
            return None;
        }
        ends_within(self, axis, scale).then_some(l)
    }
}

/// The rows of `a` followed by those of `b` after its first, which stands for `a`'s last.
fn joined<P: Copy>(a: &Net<P>, b: &Net<P>) -> crate::Result<Net<P>> {
    let cols = a.ncols();
    let mut points: Vec<P> = a.rows().flatten().copied().collect();
    points.extend(b.rows().skip(1).flatten().copied());
    Net::new(points.len() / cols, cols, points)
}

/// `net` once for each of `copies` along `axis`, one row at each cut between two: the last of the
/// copy before it from the copy `whole` on, the first of the copy after it before `whole`.
fn repeat<P: Copy>(
    net: &Net<P>,
    axis: ParamAxis,
    copies: core::ops::RangeInclusive<i32>,
    whole: i32,
) -> Option<Net<P>> {
    let (rows, cols) = (net.nrows(), net.ncols());
    let along = match axis {
        ParamAxis::U => rows,
        ParamAxis::V => cols,
    };
    let last = along.checked_sub(1)?;
    let mut line: Vec<usize> = vec![0];
    for k in copies.clone() {
        line.extend(1..last);
        let own = k >= whole || k == *copies.end();
        line.push(if own { last } else { 0 });
    }
    let pts = match axis {
        ParamAxis::U => line
            .iter()
            .filter_map(|&i| net.row(i))
            .flatten()
            .copied()
            .collect(),
        ParamAxis::V => net
            .rows()
            .flat_map(|r| line.iter().filter_map(|&j| r.get(j).copied()))
            .collect(),
    };
    match axis {
        ParamAxis::U => Net::new(line.len(), cols, pts),
        ParamAxis::V => Net::new(rows, line.len(), pts),
    }
    .ok()
}

/// Whether `s` is periodic across the ends of `axis` (the pin's `is_periodic`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Periodic {
    /// The answer.
    pub periodic: bool,
    /// [`BASIS`].
    pub basis: Basis,
}

/// Whether `s` is periodic across the two ends of `axis` (the pin's `is_periodic`): at six
/// points `f = 1/7 .. 6/7` of the domain's diagonal, the two ends of the iso line along
/// `axis` have a squared gap within the scaled zero `EFF_ZERO (1 + |p|max)`, and each first
/// partial (across, then along) is the same on both sides: the vectors within
/// [`PERIODIC_ANGLE`] or, failing that, their directions. A surface nowhere wider across the
/// seam than that gap (its middle within it of the end at every sample), whose squared gap
/// exceeds `EFF_ZERO`, is not periodic: its ends meet only because it lies far from the
/// origin (the pin's #18634).
///
/// A partial with no direction on one side, where the other differs from it, is not
/// periodic; the pin answered `true` there (its `Unitize` failing inside a boolean
/// function). A side whose jet cannot be read is not periodic, as the pin's fork.
#[must_use]
pub fn periodic(s: &NurbsSurface<3>, axis: ParamAxis) -> Periodic {
    let answer = |periodic| Periodic {
        periodic,
        basis: BASIS,
    };
    let (a0, a1) = s.knot_vector(axis).ends();
    let (b0, b1) = s.knot_vector(other(axis)).ends();
    let mid = 0.5 * (a0 + a1);
    let (u_dir, v_dir) = ((1, 0), (0, 1));
    let mut wide = false;
    let mut gap_max = 0.0_f64;
    for i in 1..PERIODIC_STEPS {
        #[allow(clippy::cast_precision_loss)]
        let f = i as f64 / PERIODIC_STEPS as f64;
        let across = b0 + f * (b1 - b0);
        let jet = |along, side| s.jet::<1>(at(axis, along, across), sides(axis, side)).ok();
        let (Some(lo), Some(hi)) = (jet(a0, Approach::Above), jet(a1, Approach::Below)) else {
            return answer(false);
        };
        let (p_lo, p_hi) = (Vec3::from_array(lo.point()), Vec3::from_array(hi.point()));
        let zero = EFF_ZERO * (1.0 + max_abs(p_hi));
        let gap = (p_lo - p_hi).length_squared();
        if gap > zero {
            return answer(false);
        }
        gap_max = gap_max.max(gap);
        if !wide {
            wide = s
                .point(at(axis, mid, across), sides(axis, Approach::Above))
                .map_or(true, |m| {
                    (Vec3::from_array(m) - p_lo).length_squared() > zero
                });
        }
        for (i, j) in [v_dir, u_dir] {
            let (Some(d_lo), Some(d_hi)) = (lo.get(i, j), hi.get(i, j)) else {
                return answer(false);
            };
            let (d_lo, d_hi) = (Vec3::from_array(d_lo), Vec3::from_array(d_hi));
            if (d_lo - d_hi).length_squared() > PERIODIC_ANGLE * PERIODIC_ANGLE {
                let (Some(a), Some(b)) = (d_lo.normalized(), d_hi.normalized()) else {
                    return answer(false);
                };
                if (a.as_vec() - b.as_vec()).length_squared() > PERIODIC_ANGLE * PERIODIC_ANGLE {
                    return answer(false);
                }
            }
        }
    }
    answer(wide || gap_max <= EFF_ZERO)
}

/// How smoothly a surface joins across each interior knot of one direction.
#[derive(Debug, Clone, PartialEq)]
pub struct KnotJoins {
    /// Each interior breakpoint of the direction, in order, with the lesser join of the iso
    /// lines across it; `None` where no iso line could be read across it.
    pub at: Vec<(f64, Option<Join>)>,
    /// The lesser of those; [`Join::TOP`] for a direction with no interior knot.
    pub min: Option<Join>,
    /// [`BASIS`].
    pub basis: Basis,
}

impl KnotJoins {
    /// The knots whose join is at most `max` on the pin's ladder ([`Join::rank`]), a knot no
    /// iso line was read across counting as below all; with `exactly`, those whose join is
    /// `max` (the pin's `find_knots_by_max_continuity` in one direction, `at_continuity`).
    #[must_use]
    pub fn knots_up_to(&self, max: Join, exactly: bool) -> Vec<f64> {
        self.at
            .iter()
            .filter(|&&(_, j)| {
                if exactly {
                    j == Some(max)
                } else {
                    j.is_none_or(|j| j.rank() <= max.rank())
                }
            })
            .map(|&(t, _)| t)
            .collect()
    }
}

/// The values of `axis`'s other direction the iso lines are read at: its breakpoints, the
/// middle added to a single span, five fixed fractions of its domain where there are more
/// than five.
fn knot_samples(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
    let kv = s.knot_vector(other(axis));
    let mut out: Vec<f64> = kv.breakpoints().map(|(k, _)| k).collect();
    let (lo, hi) = kv.ends();
    if out.len() == 2 {
        out.push(0.5 * (lo + hi));
    }
    if out.len() > MAX_KNOT_SAMPLES {
        out = KNOT_SAMPLE_AT.iter().map(|f| lo + f * (hi - lo)).collect();
        if let Some(last) = out.last_mut() {
            *last = hi;
        }
    }
    out
}

/// Whether the iso line of `s` along `axis` at `across` is degenerate (the pin's
/// `BSplineCurve::is_degenerate` at its default `SM_EFF_ZERO`, `sm_IsNCrvDegenerate`): the box
/// of its control points no wider than `EFF_ZERO (1 + m)`, `m` the box's largest absolute
/// coordinate, so a pole far from the origin is one at the rounding of its place (PF1069); or
/// the line cannot be made.
fn degenerate(s: &NurbsSurface<3>, axis: ParamAxis, across: f64) -> bool {
    s.iso(other(axis), across).map_or(true, |c| {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for q in c.points() {
            for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(q) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
        let m = lo.iter().chain(&hi).fold(0.0_f64, |m, x| m.max(x.abs()));
        let tol = EFF_ZERO * (1.0 + m);
        // (no control point: every comparison is with an infinity, and fails)
        lo.iter().zip(&hi).all(|(l, h)| h - l <= tol)
    })
}

/// The values of `axis`'s other direction at which [`knot_joins`] reads the iso lines along
/// `axis`, in order: the samples of the other direction (its breakpoints, the middle added to
/// a single span, five fixed fractions of its domain where there are more than five), a
/// degenerate line (a pole row) skipped and, while no line has been read, the one halfway back
/// to the previous sample tried in its place (the pin's `calculate_continuities`).
#[must_use]
pub fn join_lines(s: &NurbsSurface<3>, axis: ParamAxis) -> Vec<f64> {
    let samples = knot_samples(s, axis);
    let mut out = Vec::with_capacity(samples.len());
    let mut prev: Option<f64> = None;
    for t in samples {
        let mut across = t;
        if degenerate(s, axis, across) {
            let retry = prev.filter(|_| out.is_empty()).map(|p| 0.5 * (p + t));
            prev = Some(t);
            match retry {
                Some(r) if !degenerate(s, axis, r) => across = r,
                _ => continue,
            }
        } else {
            prev = Some(t);
        }
        out.push(across);
    }
    out
}

/// The unit normal `Su x Sv` at `uv` from the side `side` in both coordinates.
fn normal(s: &NurbsSurface<3>, uv: [f64; 2], side: Approach) -> Option<Vec3> {
    let jet = s.jet::<1>(uv, [side; 2]).ok()?;
    let (su, sv) = (
        Vec3::from_array(jet.get(1, 0)?),
        Vec3::from_array(jet.get(0, 1)?),
    );
    su.cross(sv).normalized().map(UnitVec3::as_vec)
}

/// How smoothly `s` joins across each interior knot of `axis` (the pin's
/// `calculate_continuities`).
///
/// The iso lines along `axis` are read at [`join_lines`] (the other direction's breakpoints,
/// the middle too when it has one span, five fixed fractions, `0, 0.345, 0.5, 0.845, 1`, of
/// its domain when it has more than five; a degenerate line skipped). Across each
/// interior knot the line's two one-sided jets give its [`join`] at [`JOIN_ANGLE_DEG`]; a
/// line kinked there (below geometric G1) whose surface normals on the two sides are within
/// one degree is a herringbone, not a crease, and joins at geometric G1. A knot's join is the
/// lesser over the lines.
///
/// The pin made each iso curve and classified it at its own knots, then matched them to the
/// surface's; the one-sided derivatives of the curve at a knot are the surface's partials
/// along `axis` there, read here directly.
#[must_use]
pub fn knot_joins(s: &NurbsSurface<3>, axis: ParamAxis) -> KnotJoins {
    let kv = s.knot_vector(axis);
    let (lo, hi) = kv.ends();
    let knots: Vec<f64> = kv
        .breakpoints()
        .map(|(k, _)| k)
        .filter(|&k| k > lo && k < hi)
        .collect();
    let mut at_knots: Vec<(f64, Option<Join>)> = knots.iter().map(|&k| (k, None)).collect();
    let mut seen = vec![false; at_knots.len()];
    for across in join_lines(s, axis) {
        for ((k, slot), seen) in at_knots.iter_mut().zip(&mut seen) {
            let uv = at(axis, *k, across);
            let ends = end_along(s, axis, uv, Approach::Below).zip(end_along(
                s,
                axis,
                uv,
                Approach::Above,
            ));
            let mut j = ends.and_then(|(b, a)| join(&b, &a, JOIN_ANGLE_DEG));
            if j.is_none_or(|j| j.geometric < Order::One)
                && let (Some(n1), Some(n2)) = (
                    normal(s, uv, Approach::Above),
                    normal(s, uv, Approach::Below),
                )
                && n1.dot(n2) > COS_ONE_DEG
            {
                j = Some(Join {
                    geometric: Order::One,
                    parametric: j.map_or(Order::Zero, |j| j.parametric),
                });
            }
            *slot = if *seen { lesser(*slot, j) } else { j };
            *seen = true;
        }
    }
    let min = at_knots
        .iter()
        .try_fold(Join::TOP, |m, (_, j)| j.map(|j| m.min(j)));
    KnotJoins {
        at: at_knots,
        min,
        basis: BASIS,
    }
}
