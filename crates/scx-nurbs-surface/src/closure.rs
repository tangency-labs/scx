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

use std::sync::Arc;

use scx_algo::geom::line::line_point_distance;
use scx_num::cert::{Basis, Owed};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::eft;
use scx_num::interval::{Ivl, round_up};
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT, PI};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector};

use crate::{Net, NurbsSurface, ParamAxis};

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
/// of a knot by itself. All are zero where the net's end rows are equal to the bit.
#[derive(Debug, Clone, PartialEq)]
pub struct Repeated {
    /// The net, with no period along the axis.
    pub surface: NurbsSurface<3>,
    /// On the distance between the points.
    pub gap: f64,
    /// On the distance between the first partials by `u` and by `v`.
    pub slopes: [f64; 2],
    /// On the distance between the mixed partials.
    pub twist: f64,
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

/// Whether the iso curves at the two ends of `axis` are one curve to within `tol`, proved:
/// both exist (the knots of `axis` are clamped) and have as many control points, and either
/// - they have the same weights and each pair of their control points is within `tol`
///   (`0.0`: the same, exactly): the two curves' difference is then an affine combination
///   of the control points' differences, within `tol` at every parameter; or
/// - their weights differ ([`weights_apart_within`], row `PF1840`: an image whose end rows'
///   weights are apart by rounding): all positive, each of the second within a relative `e
///   < 1` of the first's, and `max |P_i - Q_i| + 2 e / (1 - e) max |Q_i - Q_0|` within `tol`,
///   in outward rounding.
///
/// This is a certificate, not a sample. Weights apart by more than that are not shown one
/// curve even where they are (weights scaled by a constant).
#[must_use]
pub fn ends_within(s: &NurbsSurface<3>, axis: ParamAxis, tol: f64) -> bool {
    let (a0, a1) = s.knot_vector(axis).ends();
    let (Ok(x), Ok(y)) = (s.iso(axis, a0), s.iso(axis, a1)) else {
        return false;
    };
    if x.points().len() != y.points().len() {
        return false;
    }
    match (x.weights(), y.weights()) {
        (wx, wy) if wx == wy => x.points().iter().zip(y.points()).all(|(p, q)| {
            (Vec3::from_array(*p) - Vec3::from_array(*q)).length_squared() <= tol * tol
        }),
        (Some(wx), Some(wy)) => weights_apart_within(x.points(), wx, y.points(), wy, tol),
        _ => false,
    }
}

/// Whether the rational curves on one knot vector with points `p`, weights `w` and points
/// `q`, weights `v` are within `tol` at every parameter, their weights apart ([`ends_within`]).
///
/// The domain's length along `axis` where `s` closes exactly across it: the end iso curves
/// are one curve ([`ends_within`] at `0.0`: the same control points and weights, bit for
/// bit) and the length `b - a` is an exact difference. Then `S(a, v) = S(b, v)` at every
/// `v`, and `s` read with that length as its period ([`NurbsSurface::with_period`]) is
/// continuous across its seam with no gap at all. `None` where either fails.
#[must_use]
pub fn closed_exactly(s: &NurbsSurface<3>, axis: ParamAxis) -> Option<f64> {
    let d = s.knot_vector(axis).domain();
    let (l, err) = eft::two_sum(d.max(), -d.min());
    if !(err == 0.0 && l.is_finite() && l > 0.0) {
        return None;
    }
    // The first point of each end row, before the end curves are taken: an open surface's
    // differ, and most surfaces asked are open.
    let points = s.points();
    let last = match axis {
        ParamAxis::U => points.get(points.nrows().saturating_sub(1), 0),
        ParamAxis::V => points.get(0, points.ncols().saturating_sub(1)),
    };
    if points.get(0, 0) != last {
        return None;
    }
    ends_within(s, axis, 0.0).then_some(l)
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

/// At a parameter the curves are `C = sum a_i P_i` and `D = sum b_i Q_i`, `a_i = N_i w_i / sum
/// N_j w_j` and `b_i` the same with `v`, both convex weights (all positive). With `v_i = w_i
/// (1 + e_i)`, `|e_i| <= e < 1`, `b_i = a_i (1 + e_i) / (1 + E)` for `E = sum a_j e_j`, so
/// `|a_i - b_i| = a_i |E - e_i| / (1 + E) <= a_i 2 e / (1 - e)`. As `sum (a_i - b_i) = 0`,
/// `C - D = sum a_i (P_i - Q_i) + sum (a_i - b_i) (Q_i - Q_0)`, of length at most
/// `max |P_i - Q_i| + 2 e / (1 - e) max |Q_i - Q_0|`. Every step is rounded outward.
fn weights_apart_within(p: &[[f64; 3]], w: &[f64], q: &[[f64; 3]], v: &[f64], tol: f64) -> bool {
    weights_apart(p, w, q, v).is_some_and(|bound| bound <= tol)
}

/// The bound [`weights_apart_within`] holds to its `tol`, finite; `None` where the weights are not
/// all positive, or one is apart from its twin by its whole size.
fn weights_apart(p: &[[f64; 3]], w: &[f64], q: &[[f64; 3]], v: &[f64]) -> Option<f64> {
    if w.len() != p.len() || v.len() != q.len() || p.len() != q.len() {
        return None;
    }
    let f = share_moved(w, v)?;
    let q0 = q.first()?;
    let gap = most_apart(p, q);
    let reach = q.iter().fold(0.0_f64, |m, b| m.max(apart(b, q0)));
    let bound = Ivl::from(gap) + Ivl::from(f) * Ivl::from(reach);
    bound.is_finite().then_some(bound.hi)
}

/// `2 e / (1 - e)` of [`weights_apart_within`], rounded up: how much of itself a pole's share of
/// a curve moves by at most, between the weights `w` and `v`. Zero for equal weights; `None`
/// where they are not all positive, or one is apart from its twin by its whole size.
fn share_moved(w: &[f64], v: &[f64]) -> Option<f64> {
    if !w.iter().chain(v).all(|&x| x.is_finite() && x > 0.0) {
        return None;
    }
    if w == v {
        return Some(0.0);
    }
    let mut e = 0.0_f64;
    for (&a, &b) in w.iter().zip(v) {
        let r = (Ivl::from(b) - Ivl::from(a)) / Ivl::from(a);
        e = e.max(r.mag());
    }
    if e.is_nan() || e >= 1.0 {
        return None;
    }
    let f = Ivl::from(2.0) * Ivl::from(e) / (Ivl::from(1.0) - Ivl::from(e));
    f.is_finite().then_some(f.hi)
}

/// [`weights_apart`] of the curves as evaluation reads them, the poles the quotients `x_i / w_i`
/// and `y_i / v_i` of the stored homogeneous points, each enclosed: a stored point is its
/// quotient rounded, and two quotients may round to one point. Zero for equal rows.
fn quotients_apart(x: &[[f64; 3]], w: &[f64], y: &[[f64; 3]], v: &[f64]) -> Option<f64> {
    if w.len() != x.len() || v.len() != y.len() || x.len() != y.len() {
        return None;
    }
    let f = share_moved(w, v)?;
    let (y0, v0) = (y.first()?, *v.first()?);
    let (mut gap, mut reach) = (0.0_f64, 0.0_f64);
    for ((a, &wa), (b, &wb)) in x.iter().zip(w).zip(y.iter().zip(v)) {
        gap = gap.max(quotient_apart(a, wa, b, wb));
        reach = reach.max(quotient_apart(b, wb, y0, v0));
    }
    let bound = Ivl::from(gap) + Ivl::from(f) * Ivl::from(reach);
    bound.is_finite().then_some(if gap == 0.0 && f == 0.0 {
        0.0
    } else {
        bound.hi
    })
}

/// The distance between the points `a / w` and `b / v`, rounded up: the numerators' difference
/// over the weight where that is one, which loses nothing to the size of the coordinates.
/// Nothing for two equal pairs.
fn quotient_apart(a: &[f64; 3], w: f64, b: &[f64; 3], v: f64) -> f64 {
    if w == v && a == b {
        return 0.0;
    }
    let ([ax, ay, az], [bx, by, bz]) = (*a, *b);
    let d = |s: f64, t: f64| {
        if w == v {
            (Ivl::from(s) - Ivl::from(t)) / Ivl::from(w)
        } else {
            Ivl::from(s) / Ivl::from(w) - Ivl::from(t) / Ivl::from(v)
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

/// The most two rows of points are apart, point by point, rounded up; nothing for equal rows.
fn most_apart(p: &[[f64; 3]], q: &[[f64; 3]]) -> f64 {
    p.iter()
        .zip(q)
        .filter(|(a, b)| a != b)
        .fold(0.0_f64, |m, (a, b)| m.max(apart(a, b)))
}

/// The first and the last row of `net` across `axis`.
fn end_rows<P: Copy>(net: &Net<P>, axis: ParamAxis) -> Option<[Vec<P>; 2]> {
    let (rows, cols) = (net.nrows(), net.ncols());
    let row = |last: bool| -> Option<Vec<P>> {
        match axis {
            ParamAxis::U => {
                let i = if last { rows.checked_sub(1)? } else { 0 };
                (0..cols).map(|j| net.get(i, j).copied()).collect()
            }
            ParamAxis::V => {
                let j = if last { cols.checked_sub(1)? } else { 0 };
                (0..rows).map(|i| net.get(i, j).copied()).collect()
            }
        }
    };
    Some([row(false)?, row(true)?])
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
        let moved =
            Self::new(u, v, points, weights)?.with_periods_of([None, self.period(ParamAxis::V)]);
        moved.with_period(axis)
    }

    /// Whether the surface closes across its ends along `axis` as [`NurbsSurface::with_period`]
    /// proves it (clamped knots, the two end iso curves one curve to the rounding scale),
    /// whatever period it records: a net closed there but creased across its cut, which
    /// [`NurbsSurface::with_smooth_periods`] leaves without a period, closes too.
    #[must_use]
    pub fn closes(&self, axis: ParamAxis) -> bool {
        self.closed_length(axis).is_some()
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
    /// `None` where `axis` has no period or the range is empty.
    ///
    /// Each copy's first row is left out for the last row of the one before, the same curve to
    /// within the gap, so each cut is a knot of multiplicity equal to the degree.
    ///
    /// **The bounds.** A copy differs in its first row only, whose points move by `g_j`, at most
    /// `gap` long, and whose weights stay. So the two surfaces are apart by `A / W`, `A = N_0(t)
    /// sum w_j B_j g_j` and `W` the weight, which is a convex combination: at most `gap`. With
    /// `t` along `axis`, `N_0` is zero past the first span and falls there at most at `k`, the
    /// degree over the span. A derivative across is the degree times differences of neighbours
    /// over their knots' distance: `l` is the largest such factor. With `r` the largest weight
    /// over the least and `q = r - 1`, over `W`: `A_t` is at most `k r gap`, `A_s` `2 l r gap`,
    /// `A_ts` `2 k l r gap`, `W_t` `k q`, `W_s` `l q` and `W_ts` `2 k l q`. The quotient rule
    /// gives `k (r + q) gap` along, `l (2 r + q) gap` across, and the mixed one.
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
        let start = |k: i32| a + f64::from(k) * period;
        let mut knots = vec![start(from); p + 1];
        for k in from..=to {
            let shift = f64::from(k) * period;
            knots.extend(inner.iter().map(|t| t + shift));
            knots.extend(core::iter::repeat_n(b + shift, p));
        }
        knots.push(b + f64::from(to) * period);
        let long = KnotVector::new(p, knots).ok()?;
        let (u, v) = match axis {
            ParamAxis::U => (long, self.knot_vector(ParamAxis::V).clone()),
            ParamAxis::V => (self.knot_vector(ParamAxis::U).clone(), long),
        };
        let points = repeat(self.points(), axis, from..=to)?;
        let weights = match self.weights() {
            Some(w) => Some(repeat(w, axis, from..=to)?),
            None => None,
        };
        let mut s = Self::new(u, v, points, weights).ok()?;
        let [pu, pv] = self.periods();
        s = s.with_periods_of(match axis {
            ParamAxis::U => [None, pv],
            ParamAxis::V => [pu, None],
        });
        let gap = if from == to {
            0.0
        } else {
            self.ends_apart(axis)
        };
        let (slopes, twist) = if gap > 0.0 {
            self.row_moves(axis, gap)
        } else {
            ([0.0; 2], 0.0)
        };
        Some(Repeated {
            surface: s,
            gap,
            slopes,
            twist,
        })
    }

    /// The bounds on the first partials and the mixed one of [`NurbsSurface::repeated`], the
    /// first row across `axis` having moved by at most `gap`.
    fn row_moves(&self, axis: ParamAxis, gap: f64) -> ([f64; 2], f64) {
        // The largest factor of a difference of neighbours among the first `n`.
        let rate = |axis: ParamAxis, n: usize| {
            let kv = self.knot_vector(axis);
            let p = kv.degree();
            let widths = kv.knots().iter().skip(1).zip(kv.knots().iter().skip(p + 1));
            let least = widths
                .take(n)
                .map(|(a, b)| b - a)
                .filter(|w| *w > 0.0)
                .fold(f64::INFINITY, f64::min);
            p as f64 / least
        };
        let net = self.points();
        let across = other(axis);
        let k = rate(axis, 1);
        let l = match across {
            ParamAxis::U => rate(across, net.nrows() - 1),
            ParamAxis::V => rate(across, net.ncols() - 1),
        };
        let r = self.weights().map_or(1.0, |w| {
            let (lo, hi) = w
                .points()
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(a, b), x| (a.min(*x), b.max(*x)));
            hi / lo
        });
        let q = r - 1.0;
        let up = gap * (1.0 + 32.0 * f64::EPSILON);
        let (along, over) = (k * (r + q) * up, l * (2.0 * r + q) * up);
        let twist = k * l * (2.0 * r + 3.0 * r * q + 2.0 * q + 2.0 * q * q) * up;
        let slopes = match axis {
            ParamAxis::U => [along, over],
            ParamAxis::V => [over, along],
        };
        (slopes, twist)
    }

    /// The most the surface at one end of `axis` is from the surface at the other, at every
    /// parameter across, rounded up: the step a line takes at the cut of a net that repeats
    /// there. The proof of a period ([`NurbsSurface::with_period`],
    /// [`NurbsSurface::with_stated_period`]) allows such a gap, which no partial counts. Nothing
    /// for end rows equal to the bit.
    ///
    /// The larger of two readings of a rational net's end rows: its control points, and the
    /// quotients of the homogeneous points it stores, which evaluation reads
    /// ([`quotients_apart`]).
    ///
    /// `None` where the knots are not clamped (the rows are not the ends then) or the weights
    /// are too far apart for a bound ([`ends_within`]'s, with the weights in it).
    #[must_use]
    pub fn cut_gap(&self, axis: ParamAxis) -> Option<f64> {
        if !self.knot_vector(axis).is_clamped() {
            return None;
        }
        let [p, q] = end_rows(self.points(), axis)?;
        let gap = match self.weights().zip(self.weighted_points()) {
            None => most_apart(&p, &q),
            Some((w, weighted)) => {
                let [w, v] = end_rows(w, axis)?;
                let [x, y] = end_rows(weighted, axis)?;
                let of_points = if w == v {
                    most_apart(&p, &q)
                } else {
                    weights_apart(&p, &w, &q, &v)?
                };
                of_points.max(quotients_apart(&x, &w, &y, &v)?)
            }
        };
        gap.is_finite().then_some(gap)
    }

    /// The largest distance between the points of the first and last rows across `axis`.
    fn ends_apart(&self, axis: ParamAxis) -> f64 {
        let net = self.points();
        let (rows, cols) = (net.nrows(), net.ncols());
        let apart = |a: Option<&[f64; 3]>, b: Option<&[f64; 3]>| match (a, b) {
            (Some(a), Some(b)) => (Vec3::from_array(*a) - Vec3::from_array(*b)).length(),
            _ => f64::INFINITY,
        };
        match axis {
            ParamAxis::U => (0..cols)
                .map(|j| apart(net.get(0, j), net.get(rows - 1, j)))
                .fold(0.0, f64::max),
            ParamAxis::V => (0..rows)
                .map(|i| apart(net.get(i, 0), net.get(i, cols - 1)))
                .fold(0.0, f64::max),
        }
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
        // The first pair of the end rows, before the end curves are taken: an open surface's
        // are apart by far more than the rounding between a stored point and a curve's own.
        let points = self.points();
        let (rows, cols) = (points.nrows(), points.ncols());
        let last = match axis {
            ParamAxis::U => points.get(rows - 1, 0),
            ParamAxis::V => points.get(0, cols - 1),
        };
        let apart = Vec3::from_array(*points.get(0, 0)?) - Vec3::from_array(*last?);
        if apart.length_squared() > 4.0 * scale * scale {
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

/// `net` once for each of `copies` along `axis`, each copy's first row left out for the last of
/// the one before.
fn repeat<P: Copy>(
    net: &Net<P>,
    axis: ParamAxis,
    copies: core::ops::RangeInclusive<i32>,
) -> Option<Net<P>> {
    let (rows, cols) = (net.nrows(), net.ncols());
    let along = match axis {
        ParamAxis::U => rows,
        ParamAxis::V => cols,
    };
    let mut line: Vec<usize> = vec![0];
    for _ in copies {
        line.extend(1..along);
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
