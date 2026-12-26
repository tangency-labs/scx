// Written for solidcorex. Apache-2.0.
//! The small closed forms the three steps share: coincidence, a face's foot, an edge's
//! foot, the ray against a box.

use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, UvSide};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{round_down, round_up};
use scx_num::units::{Accuracy, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::span_tree::{SpanBox, span_box};
use scx_nurbs::{Approach, NurbsCurve};

use crate::error::{BodyqDefect, BodyqError, BodyqUnsupported};

/// The pieces an analytic normal is read from: every analytic kind's is the same on both.
pub(crate) const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// How far `uv` is to be taken for a place on `face`, to rank the places of one hit
/// ([`Turns::hits`](scx_surface::Turns::hits)): inside its loops, not settled or on one, outside.
pub(crate) fn uv_rank(face: Face<'_>, uv: Point2) -> u8 {
    match face.contains_uv(uv) {
        Some(UvSide::Inside) => 2,
        Some(UvSide::Outside) => 0,
        _ => 1,
    }
}

/// The coincidence distance of an entity with accuracy `acc` on `body`, in mm.
pub(crate) fn coincidence(body: &Brep, acc: Option<Accuracy>) -> f64 {
    coincident(
        body.resolution(),
        acc.unwrap_or(Accuracy::ZERO),
        Accuracy::ZERO,
    )
    .mm()
}

/// The accuracy of a recorded bound.
pub(crate) fn recorded(r: Option<&Recorded>) -> Option<Accuracy> {
    r.map(|r| r.acc)
}

/// The nearest point of a face's surface to `p`, with its uv placed in the face's uv box,
/// and where that uv lies against the face (`None` when the face's test cannot tell).
pub(crate) struct FaceFoot {
    /// The uv.
    pub(crate) uv: Point2,
    /// The point.
    pub(crate) point: Point3,
    /// The distance from `p`.
    pub(crate) distance: f64,
    /// Where the uv lies against the face.
    pub(crate) side: Option<UvSide>,
}

/// The face's foot of `p` (see [`FaceFoot`]): a closed form on every analytic kind, one
/// unit of work.
pub(crate) fn face_foot(
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FaceFoot, BodyqError> {
    let (uv, point, distance) = surface_foot(face, p, budget, stop)?;
    Ok(FaceFoot {
        uv,
        point,
        distance,
        side: face.contains_uv(uv),
    })
}

/// [`face_foot`]'s uv, point and distance, without asking where the uv lies against the face's
/// loops (the dear part near a loop): for a search that reads many feet and keeps few.
pub(crate) fn surface_foot(
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point2, Point3, f64), BodyqError> {
    budget.charge(1)?;
    let uv_box = face
        .uv_box()
        .ok_or_else(|| BodyqError::Defect(BodyqDefect::NoUvBox { face: face.id() }))?;
    let foot = face
        .surface()
        .invert(p, None, Some(&uv_box), budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face.id()))?
        .into_foot();
    Ok((foot.at, foot.point, foot.distance))
}

/// Whether `p` lies on `face` as a whole, boundary included, each piece within its own
/// record: the face's surface within the face's accuracy where the foot's uv is inside or
/// near its loops, else one of its edges or their end vertices within that entity's own
/// record ([`rim_reach`]). A record counts where it is (research 98, PF2329 S3): an edge's
/// or vertex's record reaches only about that entity, never across the face's middle.
pub(crate) fn on_face_or_rim(
    body: &Brep,
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BodyqError> {
    let foot = face_foot(face, p, budget, stop)?;
    match foot.side {
        Some(UvSide::Inside | UvSide::Near) => {
            if foot.distance <= coincidence(body, face.accuracy()) {
                return Ok(true);
            }
        }
        Some(UvSide::Outside) => {}
        None => {
            return Err(BodyqError::Defect(BodyqDefect::NoUvSide {
                face: face.id(),
            }));
        }
    }
    Ok(rim_reach(body, face, p, budget, stop)?.is_some())
}

/// The coincidence of the first of `face`'s edges, then of their end vertices, that `p` lies
/// on within that entity's own record (in use order); `None` when it lies on none. Where a
/// test at the face's rim reads the record of the boundary entity it is at, not the largest
/// record of the whole rim (research 98, PF2329 S3). One edge foot per edge of the face.
pub(crate) fn rim_reach(
    body: &Brep,
    face: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BodyqError> {
    let mut seen = std::collections::BTreeSet::new();
    for u in face.uses() {
        let edge = u.edge();
        if !seen.insert(edge.id()) {
            continue;
        }
        stop.check()?;
        // The edge's own record over its curve and its ends (as `pick_at::edge_distance`
        // reads an edge), then each end vertex's own.
        let ends: Vec<_> = edge
            .ends()
            .into_iter()
            .filter_map(|v| body.vertex(v))
            .collect();
        let c = coincidence(body, recorded(edge.accuracy()));
        let foot = edge_foot(edge, p, budget, stop)?.map(|(_, _, d)| d);
        if foot
            .into_iter()
            .chain(ends.iter().map(|v| v.point().distance(p)))
            .any(|d| d <= c)
        {
            return Ok(Some(c));
        }
        for v in ends {
            let c = coincidence(body, recorded(v.accuracy()));
            if v.point().distance(p) <= c {
                return Ok(Some(c));
            }
        }
    }
    Ok(None)
}

/// The edge's foot of `p` inside its interval: its parameter, point and distance; `None`
/// for a collapsed edge or a foot outside the interval (the nearest point is then an end).
/// One unit of work, another for a second ellipse projection, the
/// point solver's work for an outside foot on an open conic, and for a
/// NURBS edge one more for each span the interval meets plus
/// the search's own.
pub(crate) fn edge_foot(
    edge: Edge<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3, f64)>, BodyqError> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let at = Entity::Edge(edge.id());
    let unread = BodyqError::Unsupported(match curve {
        Curve::Parabola(_) | Curve::Hyperbola(_) => BodyqUnsupported::EdgeFoot { at },
        _ => BodyqUnsupported::Nurbs { at },
    });
    curve_foot(curve, interval, p, unread, budget, stop)
}

/// The foot of `p` on `curve` over `interval`, as [`edge_foot`] finds it: `None` when the
/// nearest point is an end of the interval. `unread` is the error for a curve the search
/// does not take.
pub(crate) fn curve_foot(
    curve: &Curve,
    interval: &Extent1d,
    p: Point3,
    unread: BodyqError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, Point3, f64)>, BodyqError> {
    // A NURBS edge's foot is a certified search charged to `budget` (RY4) for each piece it
    // takes, after it has enclosed every span the interval meets: those are charged here,
    // one unit each. A trimmed conic can need a second projection.
    let spans = match curve {
        Curve::Nurbs(n) => spans_meeting(n, interval),
        _ => 0,
    };
    budget.charge(1 + spans)?;
    let error = |e| match e {
        CurveError::Exhausted(x) => BodyqError::of_budget(x),
        CurveError::Stopped => BodyqError::Cancelled,
        _ => unread,
    };
    let inv = curve
        .invert_within(p, Some(interval), budget, stop)
        .map_err(error)?;
    if inv.is_inside() {
        let f = inv.into_foot();
        return Ok(Some((f.at, f.point, f.distance)));
    }
    let at = match curve {
        Curve::Ellipse(_) => {
            curve
                .foot_within_metered(interval, p, inv, budget, stop)
                .map_err(error)?
                .at
        }
        Curve::Parabola(_) | Curve::Hyperbola(_) if interval.min() < interval.max() => {
            use scx_curve::{PointQuery, PropertyError, Zero};
            // The unrestricted minimum is on the removed branch of
            // the trim. The other local minimum can beat both ends.
            // Solve in the conic frame. Neither moving the edge far
            // from the origin nor extending its remote end should
            // enlarge the tolerance at a nearby minimum.
            use scx_curve::{Hyperbola, Parabola};
            use scx_num::frame::Frame;
            let (local, q) = match curve {
                Curve::Parabola(c) => (
                    Curve::Parabola(
                        Parabola::new(Frame::WORLD, c.focal(), c.sense()).map_err(|_| unread)?,
                    ),
                    c.frame().to_local(p),
                ),
                Curve::Hyperbola(c) => (
                    Curve::Hyperbola(
                        Hyperbola::new(Frame::WORLD, c.semi_x(), c.semi_y(), c.sense())
                            .map_err(|_| unread)?,
                    ),
                    c.frame().to_local(p),
                ),
                _ => return Err(unread),
            };
            let close = local
                .point(interval.min())
                .distance(q)
                .min(local.point(interval.max()).distance(q));
            let size = q.to_vec().length().max(close).max(1.);
            let near = local
                .point_solve(
                    *interval,
                    PointQuery::Nearest(q),
                    1e-12 * size,
                    budget,
                    stop,
                )
                .map_err(|e| match e {
                    PropertyError::Exhausted(x) => BodyqError::of_budget(x),
                    PropertyError::Stopped => BodyqError::Cancelled,
                    _ => unread,
                })?;
            match near.first().map(|a| a.at) {
                Some(Zero::At(t) | Zero::Near(t)) => t,
                Some(Zero::Along(span)) => span.mid(),
                None => return Err(unread),
            }
        }
        _ => return Ok(None),
    };
    // Callers compare the stored vertices separately.
    Ok((interval.min() < at && at < interval.max()).then(|| {
        let q = curve.point(at);
        (at, q, q.distance(p))
    }))
}

/// Where the ray `p + t d`, `t` in `[0, len]`, is inside `b`: `[t_in, t_out]`, or `None`
/// when it misses. A component of `d` that is zero keeps the ray in or out of that slab.
pub(crate) fn slab(b: &Extent3d, p: Point3, d: Vec3, len: f64) -> Option<(f64, f64)> {
    let (mut lo, mut hi) = (0.0_f64, len);
    for (min, max, o, k) in [
        (b.x_min(), b.x_max(), p.x, d.x),
        (b.y_min(), b.y_max(), p.y, d.y),
        (b.z_min(), b.z_max(), p.z, d.z),
    ] {
        if k == 0.0 {
            if o < min || o > max {
                return None;
            }
            continue;
        }
        let (a, z) = ((min - o) / k, (max - o) / k);
        let (a, z) = if a <= z { (a, z) } else { (z, a) };
        lo = lo.max(a);
        hi = hi.min(z);
    }
    (lo <= hi).then_some((lo, hi))
}

/// The distance from `q` to the segment `p + t d`, `t` in `[0, len]` (`d` unit), and the
/// `t` of its nearest point.
pub(crate) fn segment_distance(p: Point3, d: Vec3, len: f64, q: Point3) -> (f64, f64) {
    offset_distance(q - p, d, len)
}

/// [`segment_distance`] of the point at `w` from the segment's start. No coordinate of the
/// start enters, so it rounds by the size of `w`, however far out the start is.
pub(crate) fn offset_distance(w: Vec3, d: Vec3, len: f64) -> (f64, f64) {
    let t = w.dot(d).clamp(0.0, len);
    ((w - d * t).length(), t)
}

/// Spans [`may_reach`] scans for one unit of work: a span's box is a few comparisons, about
/// a thirtieth of an inversion.
const SPANS_PER_UNIT: u64 = 32;

/// Whether `curve` over `interval` may come within `reach` of what `near` accepts: `false`
/// only when the curve is NURBS and `near` rejects the control-point box, grown by `reach`, of every knot span the
/// interval meets. Such a span's piece lies in the convex hull of its control points, so it
/// keeps more than `reach` from anything `near` accepts (a NURBS curve's weights are
/// positive by construction). Any other curve may reach (`true`): the caller asks the exact
/// question.
///
/// The boxes hold the control points and the curve as it is stored ([`span_box`], row PF8573)
/// and are grown with outward rounding, so they hold the exact grown hull; `near` must accept every box that holds a
/// point it is after. One unit of work for each [`SPANS_PER_UNIT`] spans scanned, at least
/// one for a NURBS curve; nothing for any other.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] when `budget` runs out.
pub(crate) fn may_reach(
    curve: &Curve,
    interval: &Extent1d,
    reach: f64,
    budget: &mut Budget,
    near: impl Fn(&Extent3d) -> bool,
) -> Result<bool, BodyqError> {
    let Curve::Nurbs(n) = curve else {
        return Ok(true);
    };
    let (p, knots) = (n.degree(), n.knots());
    let grow = round_up(reach.max(0.0));
    let mut scanned = 0_u64;
    let mut hit = false;
    for s in p..n.points().len() {
        let (Some(&a), Some(&b)) = (knots.get(s), knots.get(s + 1)) else {
            hit = true;
            break;
        };
        // A span meets the interval where their closures meet: a knot at the interval's
        // end keeps both spans beside it.
        if a >= b || b < interval.min() || a > interval.max() {
            continue;
        }
        scanned += 1;
        let SpanBox { lo, hi } = span_box(n, s);
        let bx = Extent3d::from_bounds(
            round_down(lo[0] - grow),
            round_down(lo[1] - grow),
            round_down(lo[2] - grow),
            round_up(hi[0] + grow),
            round_up(hi[1] + grow),
            round_up(hi[2] + grow),
        );
        if bx.is_none_or(|b| near(&b)) {
            hit = true;
            break;
        }
    }
    budget
        .charge(scanned.div_ceil(SPANS_PER_UNIT).max(1))
        .map_err(BodyqError::of_budget)?;
    Ok(hit)
}

/// `b` grown so a slab test against the segment from `p` of length `len` cannot miss it
/// by rounding: by a billionth of the largest coordinate or length in play (the test's
/// quotients carry a few ulps of those).
pub(crate) fn loose(b: &Extent3d, p: Point3, len: f64) -> Extent3d {
    let (lo, hi) = (b.min(), b.max());
    let scale = [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z, p.x, p.y, p.z, len]
        .iter()
        .fold(1.0_f64, |m, x| m.max(x.abs()));
    let g = 1e-9 * scale;
    Extent3d::from_bounds(lo.x - g, lo.y - g, lo.z - g, hi.x + g, hi.y + g, hi.z + g).unwrap_or(*b)
}

/// How many knot spans of `n` of positive length meet `interval`.
fn spans_meeting(n: &NurbsCurve<3>, interval: &Extent1d) -> u64 {
    n.knots()
        .windows(2)
        .filter(|k| matches!(k, [a, b] if a < b && *b > interval.min() && *a < interval.max()))
        .count() as u64
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Line;
    use scx_nurbs::KnotVector;

    use super::*;

    /// Control points `2^-16` off the origin whose stored numerators are zero there, at a
    /// weight of `2^-1060`: the curve passes through the origin, and its span is asked about
    /// (row PF8573).
    #[test]
    fn a_curve_whose_numerators_underflow_may_reach() {
        let y = 1.0 / 65_536.0;
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[-1.0, y, 0.0], [0.0, y, 0.0], [1.0, y, 0.0]];
        let c = NurbsCurve::new(k, points, Some(vec![f64::from_bits(1 << 14); 3])).unwrap();
        assert_eq!(c.point(0.5, Approach::Above).unwrap(), [0.0; 3]);
        let over = c.domain();
        let holds = |b: &Extent3d| b.contains_point(Point3::ORIGIN, 0.0);
        let mut budget = Budget::unlimited();
        let c = Curve::Nurbs(Arc::new(c));
        assert!(may_reach(&c, &over, y / 4.0, &mut budget, holds).unwrap());
    }

    /// A degree-1 NURBS polyline along x through `n + 1` points, `y` and `z` zero, its
    /// knots `0..=n` with clamped ends.
    fn polyline(n: usize) -> Curve {
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(|i| i as f64));
        knots.push(n as f64);
        let k = KnotVector::new(1, knots).unwrap();
        let points = (0..=n).map(|i| [i as f64, 0.0, 0.0]).collect();
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, None).unwrap()))
    }

    fn reach(c: &Curve, iv: (f64, f64), r: f64, q: Point3) -> (bool, u64) {
        let mut b = Budget::new(1_000);
        let iv = Extent1d::new(iv.0, iv.1).unwrap();
        let hit = may_reach(c, &iv, r, &mut b, |bx| bx.contains_point(q, 0.0)).unwrap();
        (hit, b.used())
    }

    #[test]
    fn far_spans_are_ruled_out_near_ones_kept() {
        let c = polyline(100);
        // 1.5 off the line: out of reach 1, in reach 2.
        let q = Point3::new(50.5, 1.5, 0.0);
        assert_eq!(reach(&c, (0.0, 100.0), 1.0, q), (false, 4));
        assert!(reach(&c, (0.0, 100.0), 2.0, q).0);
        // Over a part of the interval that stays away from q.
        assert!(!reach(&c, (0.0, 40.0), 5.0, q).0);
        assert!(reach(&c, (0.0, 40.0), 5.0, Point3::new(40.0, 4.0, 0.0)).0);
    }

    #[test]
    fn a_knot_at_the_interval_end_keeps_both_spans() {
        let c = polyline(4);
        // The interval ends at knot 2; the point is by the span after it.
        assert!(reach(&c, (0.0, 2.0), 0.1, Point3::new(2.05, 0.05, 0.0)).0);
    }

    #[test]
    fn unprovable_curves_may_reach() {
        // An interval past a NURBS curve's domain cannot be written since PF1769
        // (Draft::finish refuses it), so only the non-NURBS case is asked here.
        let q = Point3::new(0.0, 100.0, 0.0);
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        assert_eq!(reach(&line, (0.0, 4.0), 0.1, q), (true, 0));
    }

    #[test]
    fn edge_spans_count_the_open_overlap() {
        let Curve::Nurbs(n) = polyline(10) else {
            unreachable!()
        };
        assert_eq!(spans_meeting(&n, &Extent1d::new(0.0, 10.0).unwrap()), 10);
        assert_eq!(spans_meeting(&n, &Extent1d::new(2.0, 4.0).unwrap()), 2);
        assert_eq!(spans_meeting(&n, &Extent1d::new(2.5, 2.5).unwrap()), 1);
    }
}
