// Written for solidcorex. Apache-2.0.
//! A touch on a side of an extent where two curves leave along one line (row PF8568).
//!
//! A drill touches a drum's wall from inside along a whole ruling. Where the wall ends in a round
//! that starts with the wall's own curvature, the gap between the round and the drill is
//! `f = m x^2 / 2 - c h^4` about the point `P` of the ruling on the round's side (`x` across the
//! ruling, `h` along it into the round): two curves leave `P`, both along the ruling, `O(h^2)`
//! apart. The relative second form at `P` is semi-definite, so [`super::contact`] decides nothing
//! there, and the critical-point search has no isolated root to prove.
//!
//! The pin traces such a pair from its start points on the sides and ends each trace where the
//! surfaces' normals run together (`trace_curve_with`). [`parting`] gives the march that end: `P`,
//! the ruling's direction, how far along it the two curves stay within half the coincidence of it,
//! and that two curves leave. Everything is read at points, nothing is proved: the caller's
//! answer owes [`Owed::RimParting`](scx_num::cert::Owed::RimParting) and is asked under the
//! sampled rule only.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{TouchEnd, feet, height_hessian_over, rounding, turn};
use crate::error::SsiError;
use crate::general::march::NEAR;
use crate::general::{End, Ends, NodeKind, Traced};

/// How much farther than the end's reach the signs are read, so the gap there stands well over
/// its rounding (256 times higher where it grows with the fourth power of the distance).
const RING: f64 = 4.0;

/// The share of the form's larger value the smaller may have where the form is read as flat. The
/// round's net meets the wall's curvature to rounding; a share `k` would part the curves by
/// `sqrt(k)` of the distance.
const FLAT: f64 = 1e-9;

/// The end of the two curves that leave the touch `t` along one line, that line's direction into
/// the extents in [`TouchEnd::along`]. `None` for any other touch: off every side by more than its
/// reach, surfaces that do not meet there to their rounding (a near miss, whose curves turn back
/// or run past beside the point), a form that is not flat along one direction, surfaces still
/// within rounding of each other well past the reach, or gaps whose signs do not say two curves.
pub(crate) fn parting(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    t: &TouchEnd,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<TouchEnd>, SsiError> {
    let far = (tol * t.point.max_dimension().max(1.0)).sqrt();
    let Some((near, uv)) = on_side(s, e, t, budget, stop)? else {
        return Ok(None);
    };
    // The touch may have been found a little beside the line too: one step along the side to where
    // the form is level across it, no farther than the surfaces are read as near each other.
    let Some(aside) = across_to_level(s, uv).filter(|d| d.length() <= far) else {
        return Ok(None);
    };
    let at = near + aside;
    let Some(feet_at) = feet(s, e, at, budget, stop)? else {
        return Ok(None);
    };
    let level = TouchEnd {
        point: at,
        uv: feet_at,
        ..*t
    };
    let Some((point, uv)) = on_side(s, e, &level, budget, stop)? else {
        return Ok(None);
    };
    let (Some((along, across, m)), Some(n)) =
        (flat_direction(s, uv), turn(s[0], uv[0]).map(|j| j.n))
    else {
        return Ok(None);
    };
    let grain = rounding(point);
    if (s[0].point(uv[0]) - s[1].point(uv[1])).length() > grain {
        return Ok(None);
    }
    // How far the first surface stands over the second beside `p`; `None` off either extent.
    let mut gap = |p: Point3| -> Result<Option<f64>, SsiError> {
        let Some(at) = feet(s, e, p, budget, stop)? else {
            return Ok(None);
        };
        // A foot held at a side of its extent is not square under the point.
        let slack = 1e-3 * (p - point).length();
        let under = |s: &Surface, at: Point2| -> Option<Point3> {
            let j = turn(s, at)?;
            let d = p - j.p;
            ((d - j.n * d.dot(j.n)).length() <= slack).then_some(j.p)
        };
        Ok(under(s[0], at[0])
            .zip(under(s[1], at[1]))
            .map(|(a, b)| (a - b).dot(n)))
    };
    let (ahead, back) = (gap(point + along * far)?, gap(point - along * far)?);
    let (along, mut g) = match (ahead, back) {
        (Some(g), None) => (along, g),
        (None, Some(g)) => (-along, g),
        _ => return Ok(None),
    };
    // The curves stand `sqrt(2 |g| / m)` from the line; the reach is where that is half the
    // coincidence or less.
    let mut reach = far;
    while (2.0 * (g / m).abs()).sqrt() > 0.5 * tol {
        reach *= 0.5;
        if reach < tol {
            return Ok(None);
        }
        match gap(point + along * reach)? {
            Some(x) => g = x,
            None => return Ok(None),
        }
    }
    // Two curves leave where the gap on the line has the other sign than beside it.
    let ring = RING * reach;
    let (Some(on), Some(left), Some(right)) = (
        gap(point + along * ring)?,
        gap(point + (along + across) * ring)?,
        gap(point + (along - across) * ring)?,
    ) else {
        return Ok(None);
    };
    let clear = |x: f64| x.abs() > grain;
    let two = on * m < 0.0 && left * m > 0.0 && right * m > 0.0;
    if !(two && clear(on) && clear(left) && clear(right)) {
        return Ok(None);
    }
    Ok(Some(TouchEnd {
        point,
        uv,
        err: reach,
        by: reach,
        // The gap there is within the rounding of the points: the curves meet at it.
        bend: None,
        along: Some(along),
        ..*t
    }))
}

/// The place of the touch `t` on the nearest side of an extent within its reach, and its feet
/// there: the touch is found by Newton steps along a line of near touches, so along the line it is
/// known no better than its reach.
#[allow(clippy::type_complexity)]
fn on_side(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    t: &TouchEnd,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, [Point2; 2])>, SsiError> {
    // The place on the side, and which surface's side it is.
    let mut best: Option<(f64, bool, Point2, Point3)> = None;
    for (first, s, x, p) in [(true, s[0], e[0], t.uv[0]), (false, s[1], e[1], t.uv[1])] {
        for q in [
            Point2::new(x.x_min(), p.y),
            Point2::new(x.x_max(), p.y),
            Point2::new(p.x, x.y_min()),
            Point2::new(p.x, x.y_max()),
        ] {
            let on = s.point(q);
            let d = (on - t.point).length();
            if d <= t.err && best.is_none_or(|(b, ..)| d < b) {
                best = Some((d, first, q, on));
            }
        }
    }
    let Some((_, first, q, point)) = best else {
        return Ok(None);
    };
    let Some([a, b]) = feet(s, e, point, budget, stop)? else {
        return Ok(None);
    };
    Ok(Some((point, if first { [q, b] } else { [a, q] })))
}

/// From the feet `uv`, the way across the flat direction to where the surfaces' heights over each
/// other are level: the Newton step of the form's one curved direction.
fn across_to_level(s: [&Surface; 2], uv: [Point2; 2]) -> Option<Vec3> {
    let (_, across, m) = flat_direction(s, uv)?;
    let (n, other) = (turn(s[0], uv[0])?.n, turn(s[1], uv[1])?.n);
    let slope = other.dot(across) / other.dot(n);
    (slope / m).is_finite().then(|| across * (-slope / m))
}

/// The direction the relative second form at the feet `uv` is flat along, the one across it, and
/// the form's value across; `None` where it is not flat along one direction.
fn flat_direction([a, b]: [&Surface; 2], uv: [Point2; 2]) -> Option<(Vec3, Vec3, f64)> {
    let ta = turn(a, uv[0])?;
    let e1: Vec3 = ta.su.normalized()?.into();
    let e2 = ta.n.cross(e1);
    let form = |s: &Surface, p: Point2| {
        let at = Extent2d::from_bounds(p.x, p.y, p.x, p.y)?;
        height_hessian_over(s, at, [e1, e2, ta.n])
    };
    let (ha, hb) = (form(a, uv[0])?, form(b, uv[1])?);
    let [p, q, r] = [ha[0] - hb[0], ha[1] - hb[1], ha[2] - hb[2]].map(|x| 0.5 * (x.lo + x.hi));
    // The eigenvalues of [[p, q], [q, r]], the larger in size first.
    let (half, turn) = (0.5 * (p + r), fmath::hypot(0.5 * (p - r), q));
    let (big, small) = if half >= 0.0 {
        (half + turn, half - turn)
    } else {
        (half - turn, half + turn)
    };
    if big == 0.0 || small.abs() > FLAT * big.abs() {
        return None;
    }
    let (x, y) = if p.abs() >= r.abs() {
        (big - r, q)
    } else {
        (q, big - p)
    };
    let across: Vec3 = (e1 * x + e2 * y).normalized()?.into();
    Some((ta.n.cross(across), across, big))
}

/// Whether the two curves of the parting `end` are found in `t`, traced at the coincidence `tol`:
/// one crossing node lies at the parting, by the distance the march takes two crossings for one
/// (`march::made_node`), and just two ends are that node's. The reach `end.err` says how far the
/// curves may lie close together along their line, far past that distance: an end within it that is
/// not the node's (a curve split at a seam there, another node, a rim) leaves it unclear what meets
/// at the parting, and is refused.
pub(crate) fn both_part(t: &Traced, end: &TouchEnd, tol: f64) -> bool {
    let off = |p: Point3| (p - end.point).length();
    let mut here = (t.nodes.iter().enumerate())
        .filter(|(_, n)| n.kind == NodeKind::Crossing && off(n.point) <= NEAR * tol);
    let (Some((node, _)), None) = (here.next(), here.next()) else {
        return false;
    };
    let mut at = 0_usize;
    for b in &t.branches {
        let Ends::Open { start, end: last } = b.ends else {
            continue;
        };
        let points = b.curve.points();
        for (to, p) in [(start, points.first()), (last, points.last())] {
            let Some(&[x, y, z]) = p else {
                return false;
            };
            if to == End::Node(node) {
                at += 1;
            } else if off(Point3::new(x, y, z)) <= end.err {
                return false;
            }
        }
    }
    at == 2
}
