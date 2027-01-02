// Derived from solidcore `solidcore/crates/solidcore/src/surface/cone/p2.rs`
// (`iso_arc_exact`, `end_circles`, `twisted`, `Cone::is_nurb_surface_cone`) and
// `solidcore/crates/solidcore/src/surface/surf_of_revolution/p1.rs`
// (`test_for_iso_circles`, `iso_circles_both_ways`, read by `Sphere::is_nurb_surface_sphere`)
// at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8, in their form at pin 22d4cd3e4c.
// Upstream record (verbatim from those files): Upstream: `source/SMLib/src/SmCone.cpp`,
// `source/SMLib/inc/SmCone.h`; `SmCylinder::IsNurbSurfaceCylinder` from
// `source/SMLib/src/SmCylinder.cpp`, `source/SMLib/inc/SmCylinder.h` (ported here, next to the
// cone recogniser whose iso arc test it shares). Upstream:
// `source/SMLib/src/SmSurfOfRevolution.cpp`, `source/SMLib/inc/SmSurfOfRevolution.h`.
// Changes: every iso curve is read as a circle by its control points (the pin's
// `iso_arc_exact`, which its cylinder recogniser uses) where the pin's cone and sphere
// recognisers fit a circle through samples of it (`IsArc`); the tests return whether the net
// has the structure, not the analytic (scx's `recognize_kinds` builds and bounds that).

//! The structure tests the pin's cone and sphere recognisers make before they take a net as
//! that analytic (row `PF5121`): within the pin's scaled zero, `100 EFF_ZERO (1 + |S(min)| +
//! |S(max)|)` (the corners' largest coordinates), far tighter than the zone at which
//! [`scx_surface::recognize_kinds`] then bounds the analytic. So a ruled net over a near-circle
//! (an ellipse's sliver near its axis, a micrometre off its circle of curvature) keeps its net,
//! as in the pin.
//!
//! - **Cone or cylinder** ([`cone`], `Cone::is_nurb_surface_cone`): the circular direction's
//!   knots have the multiplicities `[3, 2, .., 2, 3]`; the iso curves at both ends of the
//!   linear direction are circular arcs (or one an arc and the other a point, an apex) over
//!   the same angles with the same start direction; the line through their centres is square
//!   to the arcs' planes and at least `EFF_ZERO` long; the iso curve halfway is a circle of
//!   the ends' mean radius, its centre on that line and its plane square to it.
//! - **Sphere** ([`sphere`], `Sphere::is_nurb_surface_sphere`'s `iso_circles_both_ways`):
//!   each way, every iso curve at a knot and at the thirds between knots that is not a point
//!   is a circular arc; the arcs one way lie on parallel planes, not one plane, and those the
//!   other way have their centres on one line, the first's axis.
//!
//! A circular arc ([`iso_arc_exact`]) is read from each Bezier segment's control points: equal
//! tangent legs, the middle weight in standard form the half sweep's cosine, the ends and the
//! corner on one circle and the planes parallel (The NURBS Book, Piegl and Tiller, §7.3 and
//! §7.5): a proof by structure, where the pin's recognisers sample.

use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The pin's `ANALYTIC_TOL_SCALE`: the recognisers' zero is this many `EFF_ZERO`s per unit of
/// the corners' size.
const ANALYTIC_TOL_SCALE: f64 = 100.0;

/// The pin's angle tolerance `EFF_ZERO_SQRT` (radians where compared with an angle between
/// vectors, degrees where compared with an arc's angles or passed to `IsParallelTo`, as the
/// pin reads it).
const ANG_TOL: f64 = EFF_ZERO_SQRT;

/// A circular arc read from a curve's control points ([`iso_arc_exact`]), as the pin's `IsArc`
/// gives it: its centre, the unit normal about which it turns counter-clockwise, the unit
/// direction from the centre to its start (its start angle `0`), its radius and its sweep in
/// degrees.
#[derive(Debug, Clone, Copy)]
struct IsoArc {
    centre: Point3,
    normal: Vec3,
    x: Vec3,
    radius: f64,
    sweep_deg: f64,
}

fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(scx_num::math::UnitVec3::as_vec)
}

/// The scaled zero of the pin's cone and sphere recognisers for `net`:
/// `100 EFF_ZERO (1 + |S(min)| + |S(max)|)`, the largest coordinates of its domain's corners.
/// `None` when a corner does not evaluate.
pub(super) fn scaled_zero(net: &NurbsSurface<3>) -> Option<f64> {
    let d = net.domain();
    let corner = |u: f64, v: f64| {
        net.point([u, v], [Approach::Above; 2])
            .ok()
            .map(|[x, y, z]| Point3::new(x, y, z).max_dimension())
    };
    let lo = corner(d.x_interval().min(), d.y_interval().min())?;
    let hi = corner(d.x_interval().max(), d.y_interval().max())?;
    let zero = ANALYTIC_TOL_SCALE * EFF_ZERO * (1.0 + lo + hi);
    zero.is_finite().then_some(zero)
}

/// Whether `c` is one point within `tol` (the pin's `is_ncrv_degenerate`): its control points'
/// box no wider than `tol` or `EFF_ZERO` scaled by the box's size, whichever is larger.
fn degenerate(c: &NurbsCurve<3>, tol: f64) -> bool {
    Extent3d::hull(c.points().iter().map(|&p| Point3::from(p)))
        .is_some_and(|b| b.is_point_sized(tol.max(EFF_ZERO * (1.0 + b.max_dimension()))))
}

/// One Bezier segment of a rational quadratic: its Euclidean control points, half sweep and
/// plane normal.
struct Segment {
    q0: Point3,
    q1: Point3,
    q2: Point3,
    half: f64,
    normal: Option<Vec3>,
}

/// The circular arc `c` is, read from its control points (the pin's `iso_arc_exact`), or
/// `None`: a curve that is a point within `degen`, not of degree 2, or not a circle within
/// `zero`.
///
/// Each Bezier segment `Q0, Q1, Q2` (weights `w0, w1, w2`) of a circular arc has equal tangent
/// legs, and its middle weight in standard form, `w1 / √(w0 w2)`, is the cosine of the half
/// sweep `α`, the angle between the leg `Q1 − Q0` and the chord `Q2 − Q0`. The circle is made
/// from the first segment at least half as wide as the widest (centre `Q0 + r n`,
/// `r = |Q1 − Q0| / tan α`), and every segment must lie on it end to end: legs equal and the
/// weight the half sweep's cosine (within `EFF_ZERO_SQRT`), its plane parallel (within
/// `EFF_ZERO_SQRT`), its ends on the circle and its corner `r / cos α` from the centre, the
/// lengths within `zero`.
fn iso_arc_exact(c: &NurbsCurve<3>, degen: f64, zero: f64) -> Option<IsoArc> {
    if degenerate(c, degen) || c.degree() != 2 {
        return None;
    }
    let mut segments = Vec::new();
    for span in bezier_spans(c)? {
        let [(a, wa), (b, wb), (cc, wc)] = span.as_slice() else {
            return None;
        };
        if !(*wa > 0.0 && *wb > 0.0 && *wc > 0.0) {
            return None;
        }
        let euclid = |p: &[f64; 3], w: f64| Point3::new(p[0] / w, p[1] / w, p[2] / w);
        let (q0, q1, q2) = (euclid(a, *wa), euclid(b, *wb), euclid(cc, *wc));
        let (leg0, leg1, chord) = (q1 - q0, q2 - q1, q2 - q0);
        if (leg0.length() - leg1.length()).abs() > zero {
            return None;
        }
        // the legs made unit before their cross product: a short arc's legs are short, and
        // the product of their lengths would fall under the unit vector's absolute floor
        let (tangent, next) = (unit(leg0)?, unit(leg1)?);
        let half = fmath::atan2(tangent.cross(chord).length(), tangent.dot(chord));
        let weight = wb / (wa * wc).sqrt();
        if (weight - fmath::cos(half)).abs() > EFF_ZERO_SQRT {
            return None;
        }
        segments.push(Segment {
            q0,
            q1,
            q2,
            half,
            normal: unit(tangent.cross(next)),
        });
    }
    // The circle from a segment of large sweep, well conditioned (a segment a hair long fixes
    // its centre only to the rounding of its points): the first at least half as wide as the
    // widest.
    let widest = segments.iter().fold(0.0_f64, |m, s| m.max(s.half));
    let base = segments.iter().find(|s| s.half >= 0.5 * widest)?;
    let normal = base.normal?;
    let (leg0, leg1, chord) = (base.q1 - base.q0, base.q2 - base.q1, base.q2 - base.q0);
    let (tangent, across) = (unit(leg0)?, unit(chord)?);
    // r = |leg| / tan α, from the leg's direction and the chord's
    let radius = leg0.length() * tangent.dot(across) / tangent.cross(across).length();
    // as `IsArc`: a radius too large for the arc's length makes no accurate circle
    if radius.is_nan() || radius > (leg0.length() + leg1.length()) / EFF_ZERO_SQRT {
        return None;
    }
    let centre = base.q0 + normal.cross(tangent) * radius;
    let mut sweep = 0.0_f64;
    for s in &segments {
        let on = |p: Point3| ((p - centre).length() - radius).abs() <= zero;
        // the corner is where the end tangents meet, r / cos α from the centre
        let corner = ((s.q1 - centre).length() * fmath::cos(s.half) - radius).abs() <= zero;
        let flat = s
            .normal
            .is_none_or(|n| n.dot(normal) >= 1.0 - EFF_ZERO_SQRT);
        if !(on(s.q0) && on(s.q2) && corner && flat) {
            return None;
        }
        sweep += 2.0 * s.half;
    }
    let first = segments.first()?;
    let x = unit(first.q1 - first.q0)?.cross(normal);
    // the segments run one way round: each starts where the one before it ends
    if segments.windows(2).any(|w| match w {
        [a, b] => a.q2.distance(b.q0) > zero,
        _ => false,
    }) {
        return None;
    }
    let mut sweep_deg = sweep.to_degrees();
    if !(sweep_deg > 0.0 && sweep_deg <= 360.0 + EFF_ZERO_SQRT) {
        return None;
    }
    // a closed full circle whose half sweeps rounded a little below a turn is a turn
    if segments
        .last()
        .is_some_and(|last| first.q0.distance(last.q2) <= zero)
        && sweep_deg >= 360.0 - EFF_ZERO_SQRT
    {
        sweep_deg = 360.0;
    }
    Some(IsoArc {
        centre,
        normal,
        x,
        radius,
        sweep_deg,
    })
}

/// The distance of `p` from the line through `at` along `dir` (the pin's
/// `line_point_distance`; a direction under `EFF_ZERO` long reads as the point `at`).
fn off_line(at: Point3, dir: Vec3, p: Point3) -> f64 {
    let len_sq = dir.length_squared();
    let t = if len_sq < EFF_ZERO * EFF_ZERO {
        0.0
    } else {
        (p - at).dot(dir) / len_sq
    };
    (at + dir * t).distance(p)
}

/// Whether `a` and `b` are parallel or opposed within the pin's `IsParallelTo` tolerance
/// [`ANG_TOL`] (in degrees there).
fn parallel(a: Vec3, b: Vec3) -> bool {
    a.is_parallel_to(b, ANG_TOL.to_radians())
}

/// Whether the knots of `net` along `axis` have the multiplicities `[3, 2, .., 2, 3]` (the
/// pin's cone test of its circular direction).
fn circle_knots(net: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    let mut mults: Vec<usize> = Vec::new();
    let mut last = None;
    for &k in net.knots(axis) {
        match (last, mults.last_mut()) {
            (Some(l), Some(m)) if l == k => *m += 1,
            _ => mults.push(1),
        }
        last = Some(k);
    }
    let inner = mults.len().saturating_sub(2);
    mults.first() == Some(&3)
        && mults.last() == Some(&3)
        && mults.iter().skip(1).take(inner).all(|&m| m == 2)
}

/// Whether the ruled rational net `net` (degree 1 on two rows along `linear`, 2 the other way)
/// has a cone's or cylinder's structure within `zero` (the pin's `Cone::is_nurb_surface_cone`
/// before it builds the cone): see the module's doc.
pub(super) fn cone(net: &NurbsSurface<3>, linear: ParamAxis, zero: f64) -> bool {
    let circular = match linear {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    if !circle_knots(net, circular) {
        return false;
    }
    let d = net.domain();
    let span = match linear {
        ParamAxis::U => d.x_interval(),
        ParamAxis::V => d.y_interval(),
    };
    let (bot_knot, top_knot) = (span.min(), span.max());
    let (Ok(top_iso), Ok(bot_iso)) = (net.iso(linear, top_knot), net.iso(linear, bot_knot)) else {
        return false;
    };
    // degeneracy at the unscaled floor first, so a small real end circle far from the origin
    // is not an apex; an end that is no arc there but a point within `zero` is still an apex
    let degen = zero / ANALYTIC_TOL_SCALE;
    let end = |iso: &NurbsCurve<3>| {
        let point = degenerate(iso, degen);
        let arc = (!point).then(|| iso_arc_exact(iso, degen, zero)).flatten();
        (arc, point || (arc.is_none() && degenerate(iso, zero)))
    };
    let ((top_arc, top_point), (bot_arc, bot_point)) = (end(&top_iso), end(&bot_iso));
    let apex = |iso: &NurbsCurve<3>, of: IsoArc| {
        let mid = iso.domain().mid();
        iso.point(mid, Approach::Above)
            .ok()
            .map(|[x, y, z]| IsoArc {
                centre: Point3::new(x, y, z),
                radius: 0.0,
                ..of
            })
    };
    let (top, bot) = match (top_arc, bot_arc) {
        (Some(top), _) if bot_point => match apex(&bot_iso, top) {
            Some(bot) => (top, bot),
            None => return false,
        },
        (_, Some(bot)) if top_point => match apex(&top_iso, bot) {
            Some(top) => (top, bot),
            None => return false,
        },
        (Some(top), Some(bot)) => (top, bot),
        _ => return false,
    };
    // twisted: the arcs' angles or start directions differ (`AngleBetween` failing reads 0)
    let twist = top.x.angle_between(bot.x).unwrap_or(0.0);
    if (top.sweep_deg - bot.sweep_deg).abs() > ANG_TOL || twist.abs() > ANG_TOL {
        return false;
    }
    let axis = top.centre - bot.centre;
    let height = axis.length();
    if height < EFF_ZERO || height.max((top.radius - bot.radius).abs()) < EFF_ZERO_SQRT {
        return false;
    }
    let Some(axis) = unit(axis) else {
        return false;
    };
    if !parallel(axis, bot.normal) {
        return false;
    }
    let Ok(mid_iso) = net.iso(linear, 0.5 * (bot_knot + top_knot)) else {
        return false;
    };
    let Some(mid) = iso_arc_exact(&mid_iso, zero, zero) else {
        return false;
    };
    (0.5 * (bot.radius + top.radius) - mid.radius).abs() <= zero
        && parallel(mid.normal, axis)
        && off_line(top.centre, axis, mid.centre) <= zero
}

/// The pin's `test_for_iso_circles` of `net` along `axis` within `zero`: `None` when an iso
/// curve that is not a point is no circular arc, else whether the arcs lie on parallel planes,
/// whether on one plane, and whether their centres are on the first's axis.
fn iso_circles(net: &NurbsSurface<3>, axis: ParamAxis, zero: f64) -> Option<[bool; 3]> {
    let mut knots: Vec<f64> = net.knots(axis).to_vec();
    knots.dedup();
    let d = net.domain();
    let span = match axis {
        ParamAxis::U => d.x_interval(),
        ParamAxis::V => d.y_interval(),
    };
    knots.retain(|&k| k >= span.min() && k <= span.max());
    let mut at = Vec::with_capacity(3 * knots.len());
    at.extend(knots.first());
    for w in knots.windows(2) {
        if let [a, b] = w {
            at.extend([a + (b - a) / 3.0, a + 2.0 * (b - a) / 3.0, *b]);
        }
    }
    let mut first: Option<IsoArc> = None;
    let [mut parallel_planes, mut same_plane, mut coaxial] = [true; 3];
    for t in at {
        let iso = net.iso(axis, t).ok()?;
        if degenerate(&iso, zero) {
            continue;
        }
        let arc = iso_arc_exact(&iso, zero, zero)?;
        let Some(f) = first else {
            first = Some(arc);
            continue;
        };
        if parallel_planes && f.normal.dot(arc.normal) < 1.0 - EFF_ZERO {
            parallel_planes = false;
            same_plane = false;
        }
        if same_plane {
            let diff = arc.centre - f.centre;
            let len = diff.length();
            if len >= zero && (diff / len).dot(f.normal).abs() > zero {
                same_plane = false;
            }
        }
        if coaxial && off_line(f.centre, f.normal, arc.centre) > zero {
            coaxial = false;
        }
    }
    first.map(|_| [parallel_planes, same_plane, coaxial])
}

/// Whether the rational net `net` of degree 2 both ways has a sphere's structure within
/// `zero` (the pin's `Sphere::is_nurb_surface_sphere` iso circle tests): see the module's doc.
pub(super) fn sphere(net: &NurbsSurface<3>, zero: f64) -> bool {
    let (Some([u_par, u_same, u_coax]), Some([v_par, v_same, v_coax])) = (
        iso_circles(net, ParamAxis::U, zero),
        iso_circles(net, ParamAxis::V, zero),
    ) else {
        return false;
    };
    (u_par && !u_same && v_coax) || (v_par && !v_same && u_coax)
}
