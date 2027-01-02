// Written for solidcorex. Apache-2.0.
//! A line in the plane of a flat NURBS patch, answered by the places it passes the patch's
//! sides (research 88 `N1a`).

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{V3, cross, dot, sub, v3};
use crate::error::SurfaceError;
use crate::intersect::{Contact, CurveSurfaceHit, intersect_curve};
use crate::invert::Inversion;
use crate::nurbs_invert;
use crate::plane::Plane;
use crate::surface::Surface;

/// The most times a flat patch's box is quartered to prove its Jacobian's sign ([`turning`]).
const FLAT_DEPTH: u32 = 4;

/// The distance along a line, in tolerances, within which [`along_flat_patch`] reads two
/// places as one.
pub(super) const NEAR_TOLS: f64 = 4.0;

/// Where the line `c` over `ce`, lying in the plane of a flat patch, is on the patch: its
/// stretches as [`CurveSurfaceHit::Overlap`]s, a place it only touches a side at as a
/// [`Contact::Tangent`] point, none where it passes beside the patch. `None` where the line is
/// not in the plane of the net or a step below does not decide: [`Search`](super::Search) then answers as for
/// any other line. [`Search`](super::Search) itself cuts such a line down to the floor where it crosses the
/// patch's side inside the plane, and ends undecided there (research 88 `N1a`).
///
/// Certificate:
///
/// - Every control point is within `H` of one plane and both ends of the line within `h`,
///   `h + H <= tol` (intervals, [`flat_normal`]). The weights are positive, so the patch lies
///   in its points' hull, and a point of the line is within `tol` of the patch wherever the
///   patch, projected on the plane, covers it.
/// - The Jacobian of that projection keeps one sign over `clip` ([`turning`]), so it is an
///   open map and the boundary of what it covers lies in the image of `clip`'s four sides.
/// - The line may therefore enter or leave only where a side, an iso-curve, meets the plane
///   through the line at a right angle to the patch ([`side_cuts`]). Between two such places
///   it is covered throughout or nowhere, and the foot of its middle says which.
/// - Along a straight side whose row of points is within `tol` of the line, the line is within
///   `tol` of the side from the row's one end to its other ([`side_run`]).
/// - At a touch, the line's point has its foot within `tol`.
///
/// Left to [`Search`](super::Search): a line that runs along a side that is not such a row, and one with an
/// end or a middle within `tol` of the patch but neither over its inside nor at such a place.
pub(super) fn along_flat_patch(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<CurveSurfaceHit>>, SurfaceError> {
    let Curve::Line(l) = c else {
        return Ok(None);
    };
    let near = NEAR_TOLS * tol / l.direction().length();
    if !(ce.min().is_finite() && ce.max().is_finite() && ce.length() > 2.0 * near) {
        return Ok(None);
    }
    let Some(m) = flat_normal(l, ce, n, tol) else {
        return Ok(None);
    };
    // A knot that breaks the patch in two is a side of it the steps below do not cut at.
    let whole = |axis| n.knot_vector(axis).check_continuous().is_ok();
    if !(whole(ParamAxis::U) && whole(ParamAxis::V)) {
        return Ok(None);
    }
    // The patch over the extent alone: its sides are rows of its net, its feet its own.
    let Ok(patch) = n.restrict(clip) else {
        return Ok(None);
    };
    let s = Surface::from(patch.clone());
    if turning(&s, patch.domain(), m, FLAT_DEPTH, budget)?.is_none() {
        return Ok(None);
    }
    let Some(Sides { mut cuts, along }) = side_cuts(l, ce, &patch, m, tol, budget, stop)? else {
        return Ok(None);
    };
    cuts.retain(|&t| t >= ce.min() - near && t <= ce.max() + near);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|b, a| *b - *a <= near);
    let at_end = |t: f64| t - ce.min() <= near || ce.max() - t <= near;
    let mut foot = |t: f64| {
        nurbs_invert::invert(&patch, c.point(t), None, None, budget, stop).map(Inversion::into_foot)
    };
    let d = patch.domain();
    let inside =
        |p: Point2| d.x_min() < p.x && p.x < d.x_max() && d.y_min() < p.y && p.y < d.y_max();
    let places: Vec<f64> = core::iter::once(ce.min())
        .chain(cuts.iter().copied().filter(|&t| !at_end(t)))
        .chain(core::iter::once(ce.max()))
        .collect();
    // Whether the line is on the patch between each two places.
    let mut on = Vec::with_capacity(places.len());
    for w in places.windows(2) {
        let &[a, b] = w else { continue };
        let t = 0.5 * (a + b);
        on.push(if along.iter().any(|r| r.min() <= t && t <= r.max()) {
            true
        } else {
            let f = foot(t)?;
            if f.distance <= tol && !inside(f.at) {
                return Ok(None);
            }
            f.distance <= tol
        });
    }
    let mut hits = Vec::new();
    let mut start = None;
    for (i, &t) in places.iter().enumerate() {
        let before = i.checked_sub(1).and_then(|i| on.get(i)).copied();
        let after = on.get(i).copied();
        match (before == Some(true), after == Some(true)) {
            (false, true) => start = Some(t),
            (true, false) => hits.extend(
                start
                    .take()
                    .and_then(|a| Extent1d::new(a, t))
                    .map(|t| CurveSurfaceHit::Overlap { t }),
            ),
            (true, true) => {}
            // Off the patch on both sides of a place where a side passes the line.
            (false, false) => {
                let f = foot(t)?;
                let cut = cuts.iter().any(|&x| (x - t).abs() <= near);
                if cut != (f.distance <= tol) {
                    return Ok(None);
                }
                if cut {
                    hits.push(CurveSurfaceHit::Point {
                        t,
                        uv: f.at,
                        point: c.point(t),
                        contact: Contact::Tangent,
                    });
                }
            }
        }
    }
    Ok(Some(hits))
}

/// The unit normal of the plane through the corners of `n`'s net where they lie in one: across
/// its two diagonals. `None` where those are parallel (a net closed on itself, or run to a line).
/// It says nothing of how near the net lies to that plane.
#[must_use]
pub fn net_normal(n: &NurbsSurface<3>) -> Option<Vec3> {
    let net = n.points();
    let (r, k) = (net.nrows().checked_sub(1)?, net.ncols().checked_sub(1)?);
    let corner = |i, j| net.get(i, j).map(|&p| Point3::from(p));
    let (p00, p01, p10, p11) = (corner(0, 0)?, corner(0, k)?, corner(r, 0)?, corner(r, k)?);
    Some(*(p11 - p00).cross(p01 - p10).normalized()?)
}

/// The unit normal of a plane that `l` over `ce` and `n`'s control points lie within `h` and
/// `H` of, `h + H <= tol` (intervals); `None` where they do not, or a weight is not positive.
/// The line's ends are asked first and the points in order up to the first too far off, so a
/// line or a patch out of the plane costs a few products.
fn flat_normal(l: &Line, ce: &Extent1d, n: &NurbsSurface<3>, tol: f64) -> Option<Vec3> {
    // Room for the rounding of the normal's length.
    const SLACK: f64 = 1.0 + 8.0 * f64::EPSILON;
    let net = n.points();
    let p00 = Point3::from(*net.get(0, 0)?);
    let m = net_normal(n)?;
    let mi: V3 = [m.x, m.y, m.z].map(Ivl::from);
    let base: V3 = [p00.x, p00.y, p00.z].map(Ivl::from);
    let height = |p: V3| dot(mi, sub(p, base)).mag() * SLACK;
    let mut h = 0.0_f64;
    for t in [ce.min(), ce.max()] {
        let p = l.point_over(Ivl::from(t));
        h = h.max(height([p.x, p.y, p.z]));
        if h.is_nan() || h > tol {
            return None;
        }
    }
    let near = |p: &[f64; 3]| h + height(p.map(Ivl::from)) <= tol;
    (net.points().iter().all(near)
        && n.weights()
            .is_none_or(|w| w.points().iter().all(|&w| w > 0.0)))
    .then_some(m)
}

/// The sign of `(S_u x S_v) . m` over `uv`, proved to be one sign there, `uv` quartered at
/// most `depth` times. One unit for each box.
fn turning(
    s: &Surface,
    uv: Extent2d,
    m: Vec3,
    depth: u32,
    budget: &mut Budget,
) -> Result<Option<bool>, SurfaceError> {
    budget.charge(1).map_err(SurfaceError::Exhausted)?;
    if let Some(normal) = s.normal_over(uv) {
        let g = dot(v3(normal), [m.x, m.y, m.z].map(Ivl::from));
        if g.lo > 0.0 || g.hi < 0.0 {
            return Ok(Some(g.lo > 0.0));
        }
    }
    let Some(depth) = depth.checked_sub(1) else {
        return Ok(None);
    };
    let (lo, mid, hi) = (uv.min(), uv.mid(), uv.max());
    let mut sign = None;
    for [x0, y0, x1, y1] in [
        [lo.x, lo.y, mid.x, mid.y],
        [mid.x, lo.y, hi.x, mid.y],
        [lo.x, mid.y, mid.x, hi.y],
        [mid.x, mid.y, hi.x, hi.y],
    ] {
        let Some(part) = Extent2d::from_bounds(x0, y0, x1, y1) else {
            return Ok(None);
        };
        let here = turning(s, part, m, depth, budget)?;
        if here.is_none() || sign.is_some_and(|x| Some(x) != here) {
            return Ok(None);
        }
        sign = here;
    }
    Ok(sign)
}

/// Where a flat patch's sides meet a line in its plane, by the line's parameter ([`side_cuts`]).
struct Sides {
    /// The places a side passes the line, and the ends of `along`.
    cuts: Vec<f64>,
    /// The stretches a side runs along ([`side_run`]).
    along: Vec<Extent1d>,
}

/// Where the sides of `patch` meet the plane through `l` along `m`; `None` where a side runs
/// along that plane and is not a [`side_run`], or one cannot be decided.
fn side_cuts(
    l: &Line,
    ce: &Extent1d,
    patch: &NurbsSurface<3>,
    m: Vec3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Sides>, SurfaceError> {
    let (o, d) = (l.point(ce.mid()), l.direction());
    let (Some(frame), Some(res)) = (
        Frame::new(o, d.cross(m), d),
        Resolution::new(Length::from_mm(tol)),
    ) else {
        return Ok(None);
    };
    // A box of the plane that holds the whole patch, so it cuts nothing off.
    let far = patch
        .points()
        .points()
        .iter()
        .map(|&p| (Point3::from(p) - o).length())
        .fold(0.0, f64::max);
    let r = 2.0 * far + 1.0;
    let Some(reach) = Extent2d::from_bounds(-r, -r, r, r) else {
        return Ok(None);
    };
    let plane = Surface::from(Plane::new(frame));
    let dom = patch.domain();
    let (mut cuts, mut along) = (Vec::new(), Vec::new());
    for (axis, t) in [
        (ParamAxis::U, dom.x_min()),
        (ParamAxis::U, dom.x_max()),
        (ParamAxis::V, dom.y_min()),
        (ParamAxis::V, dom.y_max()),
    ] {
        let Ok(side) = patch.iso(axis, t) else {
            return Ok(None);
        };
        if let Some(run) = side_run(l, &side, tol) {
            cuts.extend([run.min(), run.max()]);
            along.push(run);
            continue;
        }
        let over = side.domain();
        let side = Curve::from(side);
        let hits = match intersect_curve(&side, &over, &plane, &reach, res, budget, stop) {
            Ok(hits) => hits,
            Err(SurfaceError::Undecided { .. }) => return Ok(None),
            Err(e) => return Err(e),
        };
        for hit in hits {
            let CurveSurfaceHit::Point { point, .. } = hit else {
                return Ok(None);
            };
            cuts.push(ce.mid() + (point - o).dot(d) / d.length_squared());
        }
    }
    Ok(Some(Sides { cuts, along }))
}

/// The stretch of the line `l` that the side `c` runs along, its control points all within
/// `tol` of the line (intervals; the weights are positive, [`flat_normal`]): the side lies in
/// their hull, so within `tol` of the line, and passes every place between its two ends' feet.
/// `None` where a point is farther off or the ends have one foot.
pub(super) fn side_run(l: &Line, c: &NurbsCurve<3>, tol: f64) -> Option<Extent1d> {
    let o = l.point_over(Ivl::from(0.0));
    let o: V3 = [o.x, o.y, o.z];
    let d = l.direction();
    let d: V3 = [d.x, d.y, d.z].map(Ivl::from);
    let dd = dot(d, d);
    let near = |p: &[f64; 3]| {
        let w = cross(sub(p.map(Ivl::from), o), d);
        dot(w, w).hi <= (Ivl::from(tol) * Ivl::from(tol) * dd).lo
    };
    if !c.points().iter().all(near) {
        return None;
    }
    let at = |p: &[f64; 3]| (dot(sub(p.map(Ivl::from), o), d) / dd).mid();
    let (a, b) = (at(c.points().first()?), at(c.points().last()?));
    Extent1d::new(a.min(b), a.max(b)).filter(|r| r.length() > 0.0)
}
