// Written for solidcorex. Apache-2.0.
//! One crossing of two edges, found from several sides (PF8437).
//!
//! Two edges that cross with a gap between them, under the reach, are within the reach of each
//! other over a stretch: `sqrt(reach^2 - gap^2) / sin(angle)` to each side of their closest
//! approach. Each of the four faces beside them crosses the other operand's edge somewhere
//! inside that stretch, and each such crossing is named edge against edge, at its own place. The
//! places can stand farther apart than the reach, and still the edges cross once. Two torus slits'
//! chamfer rails, `3e-6` apart at `0.24` radians, give four contacts over `2.1e-5`; at `6e-6` apart
//! four over `7.1e-5`.
//!
//! The merge refuses such a group where its places spread past twice the reach. There, contacts that
//! all name the same two edges are one crossing where the edges
//!
//! - stay within the reach of each other over the whole stretch between the contacts, shown by an
//!   enclosure ([`stretch_within`]), never at stations;
//! - have one nearest pair of points there ([`nearest`]), the stretch's ends on opposite sides
//!   ([`crosses`]). Two skew edges can cross once as seen along the direction square to both and
//!   still have two nearest places, with a local maximum between them: those are not one place;
//! - and no other place lies in the ball the vertex then states ([`OneCrossing`]).
//!
//! The place is Newton's representative of that pair, inside a proved bracket ([`minimum_within`]).
//! Everything else is refused as before (docs/09 section 2).

use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use crate::contact::{Contact, Member, On};
use crate::geom::{Operands, Side};
use crate::points::as_vertex;

/// A group of contacts that is one crossing of the same two edges.
#[derive(Debug, Clone)]
pub(crate) struct OneCrossing {
    /// The edges' closest approach: `a`'s member, then `b`'s.
    pub(crate) members: [Member; 2],
    /// The middle of the two members' points.
    pub(crate) at: Point3,
    /// The farthest a contact's member stands from `at`, in mm: what the vertex states.
    pub(crate) off: f64,
}

/// Newton steps of [`approach`]. They only place the point: what the crossing states is
/// measured from wherever they end.
const STEPS: usize = 8;

/// The one crossing the contacts `group` are, `None` where that is not shown (module docs).
///
/// perf: asked only of a group whose places spread past the merge's cap, which is refused without
/// it. A few enclosures of the two curves, two points per contact, and a pass over the other
/// contacts and the operands' vertices.
pub(crate) fn one_crossing(
    ops: Operands<'_>,
    group: &[usize],
    contacts: &[Contact],
) -> Option<OneCrossing> {
    let mut pair = None;
    // Each contact's parameter on `a`'s edge and on `b`'s, and its reach.
    let mut hits: Vec<([f64; 2], f64)> = Vec::with_capacity(group.len());
    for c in group.iter().filter_map(|&i| contacts.get(i)) {
        let [On::Edge { edge: a, t: ta }, On::Edge { edge: b, t: tb }] = c.members.map(|m| m.on)
        else {
            return None;
        };
        if c.tangent
            || c.off_end.contains(&true)
            || *pair.get_or_insert((a, b)) != (a, b)
            || Side::BOTH
                .into_iter()
                .any(|s| as_vertex(ops, s, c).is_some())
        {
            return None;
        }
        hits.push(([ta, tb], c.reach));
    }
    let (a, b) = pair?;
    let (Some(ca), Some(cb)) = (curve_of(ops.a, a), curve_of(ops.b, b)) else {
        return None;
    };
    let range = |k: usize| {
        let ts = hits.iter().filter_map(move |h| h.0.get(k).copied());
        ts.fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
            (lo.min(t), hi.max(t))
        })
    };
    let (ra, rb) = (range(0), range(1));
    let [ta, tb] = nearest((ca, ra), (cb, rb))?;
    if !crosses((ca, ra), (cb, rb), tb) || !crosses((cb, rb), (ca, ra), ta) {
        return None;
    }
    hits.sort_by(|p, q| p.0[0].total_cmp(&q.0[0]));
    // Each stretch lies in the rectangle [`nearest`] proves the squared separation convex over.
    let near = hits.windows(2).all(|pair| {
        let [(p, rp), (q, rq)] = *pair else {
            return true;
        };
        stretch_within(ca, cb, [p, q], rp.max(rq))
    });
    if !near {
        return None;
    }
    let (pa, pb) = (ca.point(ta), cb.point(tb));
    let at = pa + (pb - pa) * 0.5;
    let off = group
        .iter()
        .filter_map(|&i| contacts.get(i))
        .flat_map(|c| c.members)
        .map(|m| m.point.distance(at))
        .fold(pa.distance(at).max(pb.distance(at)), f64::max);
    // The vertex's ball, as every reader of a merged point's gap takes it.
    let ball = off + hits.iter().map(|h| h.1).fold(0.0, f64::max);
    let other = |p: Point3| p.distance(at) <= ball;
    let holds_another = contacts.iter().enumerate().any(|(i, c)| {
        !group.contains(&i) && (other(c.mid()) || c.members.iter().any(|m| other(m.point)))
    }) || [ops.a, ops.b]
        .into_iter()
        .any(|body| body.vertices().any(|v| other(v.point())));
    if holds_another || off > ops.capture() {
        return None;
    }
    let member = |edge, t, point| Member {
        on: On::Edge { edge, t },
        point,
    };
    Some(OneCrossing {
        members: [member(a, ta, pa), member(b, tb, pb)],
        at,
        off,
    })
}

/// The curve of `body`'s edge `e`; `None` for a collapsed edge.
pub(crate) fn curve_of(body: &Brep, e: EdgeId) -> Option<&Curve> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve { curve, .. } => Some(curve),
        EdgeShape::Collapsed => None,
    }
}

/// Whether the stretches of `a` and `b` between the two parameter pairs `ends` are proved within
/// `reach` of each other, where the squared separation is convex in the two parameters over a
/// rectangle that holds both pairs ([`nearest`]). Along the straight segment from one pair to the
/// other it is then at most the larger of its two ends' values, and the segment passes every
/// parameter of both stretches, whichever way either runs and where one stands still. The
/// ends' values are enclosed on the curves themselves: the distance of two rounded points is no
/// bound (at coordinates of 6e9 it can read `9.5e-6` for `1.0008e-5`).
fn stretch_within(a: &Curve, b: &Curve, ends: [[f64; 2]; 2], reach: f64) -> bool {
    let reach = Ivl::from(reach);
    let most = (reach * reach).lo;
    ends.into_iter().all(|[s, t]| {
        let d = a.point_over(Ivl::from(s)) - b.point_over(Ivl::from(t));
        d.dot(d).hi <= most
    })
}

/// The parameters where two curves are nearest each other over the given ranges, where they are
/// proved to have one nearest pair there, inside; `None` where that is not proved.
///
/// Half the squared separation, `F(s, t) = |a(s) - b(t)|^2 / 2`, is strictly convex over the whole
/// rectangle: its second derivatives, curvature terms included, are enclosed over it. So it has at
/// most one minimum there, and [`minimum_within`] brackets one about [`approach`]'s place. A curve
/// with a knot inside its range is not proved: its second derivative may jump there.
fn nearest(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
) -> Option<[f64; 2]> {
    let knot_in = |c: &Curve, lo: f64, hi: f64| matches!(c, Curve::Nurbs(n) if n.knots().iter().any(|&k| lo < k && k < hi));
    if !(a0 < a1 && b0 < b1) || knot_in(a, a0, a1) || knot_in(b, b0, b1) {
        return None;
    }
    // The points and first derivatives by the control hull, tighter than the second's jet.
    let over = |c: &Curve, lo: f64, hi: f64| {
        let first = c.enclose_jet_over(lo, hi);
        let bend = c.jet_over::<Ivl, 2>(Ivl::new(lo, hi), Approach::Above).d[1];
        (first.point, first.d[0], bend)
    };
    let ((pa, u, uu), (pb, v, vv)) = (over(a, a0, a1), over(b, b0, b1));
    let d = pa - pb;
    let (ss, tt, st) = (u.dot(u) + d.dot(uu), v.dot(v) - d.dot(vv), u.dot(v));
    if ss.lo.is_nan() || ss.lo <= 0.0 || tt.lo.is_nan() || tt.lo <= 0.0 {
        return None;
    }
    let det = ss * tt - st * st;
    if det.lo.is_nan() || det.lo <= 0.0 {
        return None;
    }
    let at = approach((a, (a0, a1)), (b, (b0, b1)))?;
    minimum_within((a, (a0, a1)), (b, (b0, b1)), at).then_some(at)
}

/// Whether half the squared separation of the two curves is proved to grow outward on every side of
/// a box about `[s, t]` inside the ranges, as long on one curve as on the other: a minimum
/// lies in the box.
fn minimum_within(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
    [s, t]: [f64; 2],
) -> bool {
    let speed = |c: &Curve, x: f64| c.jet::<1>(x, Approach::Above).d[0].length();
    let (sa, sb) = (speed(a, s), speed(b, t));
    let half = 0.5 * (sa * (s - a0).min(a1 - s)).min(sb * (t - b0).min(b1 - t));
    let (hs, ht) = (half / sa, half / sb);
    // As rounded: the box's ends still strictly inside, never at a knot the range ends on.
    let inside = |lo: f64, at: f64, h: f64, hi: f64| {
        lo < at - h && at - h < at && at < at + h && at + h < hi
    };
    if !inside(a0, s, hs, a1) || !inside(b0, t, ht, b1) {
        return false;
    }
    // On the side `x = at +- h` of the box: `(p(x) - q(y)) . p'(x)`, `q` by its mean value from the
    // middle, for every `y` of the other curve's side.
    let outward = |p: &Curve, (at, h): (f64, f64), q: &Curve, (mid, w): (f64, f64)| {
        let along = q.enclose_jet_over(mid - w, mid + w).d[0];
        let from = q.point_over(Ivl::from(mid));
        let off = Ivl::new(mid - w, mid + w) - Ivl::from(mid);
        [-1.0, 1.0].into_iter().all(|way| {
            let x = p.jet_over::<Ivl, 1>(Ivl::from(at + way * h), Approach::Above);
            let grows = (x.point - from).dot(x.d[0]) - along.dot(x.d[0]) * off;
            (grows * Ivl::from(way)).lo > 0.0
        })
    };
    outward(a, (s, hs), b, (t, ht)) && outward(b, (t, ht), a, (s, hs))
}

/// Whether the ends of the first curve's range are proved to stand on opposite sides of the second,
/// seen along the direction square to both: the side of `p` is the sign of
/// `(p - b(t)) . (v x (u x v))`, `u` and `v` the two derivatives enclosed over their ranges.
fn crosses(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
    t: f64,
) -> bool {
    let (u, v) = (
        a.enclose_jet_over(a0, a1).d[0],
        b.enclose_jet_over(b0, b1).d[0],
    );
    let across = v.cross(u.cross(v));
    let from = b.point_over(Ivl::from(t));
    let [p, q] = [a0, a1].map(|s| (a.point_over(Ivl::from(s)) - from).dot(across));
    (p.hi < 0.0 && q.lo > 0.0) || (p.lo > 0.0 && q.hi < 0.0)
}

/// The place [`nearest`] proves: Newton's steps on the squared separation from the ranges' middles,
/// kept inside them. `None` where a step meets no convex place.
fn approach(
    (a, (a0, a1)): (&Curve, (f64, f64)),
    (b, (b0, b1)): (&Curve, (f64, f64)),
) -> Option<[f64; 2]> {
    let (mut s, mut t) = (0.5 * (a0 + a1), 0.5 * (b0 + b1));
    for _ in 0..STEPS {
        let (ja, jb) = (
            a.jet::<2>(s, Approach::Above),
            b.jet::<2>(t, Approach::Above),
        );
        let (d, [u, uu], [v, vv]) = (ja.point - jb.point, ja.d, jb.d);
        let (ss, tt, st) = (u.dot(u) + d.dot(uu), v.dot(v) - d.dot(vv), u.dot(v));
        let det = ss * tt - st * st;
        if det.is_nan() || det <= 0.0 {
            return None;
        }
        let (gs, gt) = (d.dot(u), -d.dot(v));
        s = (s - (gs * tt + gt * st) / det).clamp(a0, a1);
        t = (t - (gt * ss + gs * st) / det).clamp(b0, b1);
    }
    Some([s, t])
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]
mod tests {
    use scx_curve::{Curve, Line};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{crosses, nearest, stretch_within};

    /// One reach, in mm.
    const REACH: f64 = 1e-5;

    /// The degree 2 curve through `points`, in reaches, on `knots`.
    fn quadratic(knots: Vec<f64>, points: &[[f64; 3]]) -> Curve {
        let points = points.iter().map(|p| p.map(|x| x * REACH)).collect();
        let knots = KnotVector::new(2, knots).unwrap();
        Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
    }

    /// The line along `x`, a parameter one reach.
    fn straight() -> Curve {
        quadratic(
            vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0],
            &[[-2.0, 0.0, 0.0], [0.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        )
    }

    /// The 1268P review's pair, in reaches: the line `(s, 0, 0)` and `(t, t / 8, h(t))`, which cross
    /// once in projection and stand `h` apart there, `5/8 - t^2 / 16`, with a nearest place to each
    /// side of it. First its spline, straight past `t = 1/4` either way, then the one parabola,
    /// with no knot. The middle is a local maximum of the distance.
    #[test]
    fn two_nearest_places_are_not_one_crossing() {
        let q = 0.25;
        let far = |t: f64| 161.0 / 256.0 - t / 32.0;
        let spline = quadratic(
            vec![-4.0, -4.0, -4.0, -q, q, 4.0, 4.0, 4.0],
            &[
                [-4.0, -0.5, far(4.0)],
                [-2.125, -2.125 / 8.0, far(2.125)],
                [0.0, 0.0, far(0.0)],
                [2.125, 2.125 / 8.0, far(2.125)],
                [4.0, 0.5, far(4.0)],
            ],
        );
        let parabola = quadratic(
            vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0],
            &[[-2.0, -0.25, 0.375], [0.0, 0.0, 0.875], [2.0, 0.25, 0.375]],
        );
        let line = straight();
        let ends = (-23.0 / 16.0, 23.0 / 16.0);
        // Neither the ends' sides nor the projected crossing tells the spline's two places apart.
        assert!(crosses((&line, ends), (&spline, ends), 0.0));
        for (curve, beside) in [(&spline, far(1.0)), (&parabola, 0.5625)] {
            let p = curve.point(1.0);
            let want = Point3::new(REACH, 0.125 * REACH, beside * REACH);
            assert!(p.distance(want) < 1e-17, "{p:?}");
            assert!((curve.point(0.0).z / REACH - 0.625).abs() < 1e-12);
            assert_eq!(nearest((&line, ends), (curve, ends)), None);
            assert_eq!(nearest((curve, ends), (&line, ends)), None);
        }
    }

    /// The same line and a parabola that bends away from it, `5/8 + t^2 / 16`: one nearest pair, at
    /// the crossing.
    #[test]
    fn one_nearest_place_of_a_skew_pair_is_found() {
        let parabola = quadratic(
            vec![-2.0, -2.0, -2.0, 2.0, 2.0, 2.0],
            &[[-2.0, -0.25, 0.875], [0.0, 0.0, 0.375], [2.0, 0.25, 0.875]],
        );
        let line = straight();
        let ends = (-23.0 / 16.0, 21.0 / 16.0);
        for [s, t] in [
            nearest((&line, ends), (&parabola, ends)).unwrap(),
            nearest((&parabola, ends), (&line, ends)).unwrap(),
        ] {
            assert!(s.abs() < 1e-9 && t.abs() < 1e-9, "{s} {t}");
        }
    }
    /// The 1271W review's control: the lines `(s, Y, 0)` and `(0.8 t, Y + 0.6 t, 0)`, `Y` `1.5 2^32`,
    /// from `t` 16.4e-6 to 16.68e-6, where they stand `1.0008e-5` apart. Every rounded distance
    /// reads ten ulps of `Y`, `9.54e-6`. Not within `1e-5`, run either way or with either
    /// parameter standing still; nor at the origin, where a stretch that ends at 16.6e-6 is.
    #[test]
    fn rounded_points_do_not_put_a_stretch_within_reach() {
        let lines = |y: f64| {
            let from = Point3::new(0.0, y, 0.0);
            [Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.8, 0.6, 0.0)]
                .map(|d| Curve::Line(Line::new(from, d).unwrap()))
        };
        let pair = |t: f64| [0.8 * t, t];
        let within = |[a, b]: &[Curve; 2], p: [f64; 2], q: [f64; 2]| {
            let swap = |[s, t]: [f64; 2]| [t, s];
            let said = stretch_within(a, b, [p, q], REACH);
            assert_eq!(said, stretch_within(a, b, [q, p], REACH));
            assert_eq!(said, stretch_within(b, a, [swap(p), swap(q)], REACH));
            said
        };
        let (near, last) = (pair(16.4e-6), pair(16.68e-6));
        let far = lines(6_442_450_944.0);
        for [s, t] in [near, last] {
            assert!(far[0].point(s).distance(far[1].point(t)) < 9.6e-6);
        }
        assert!(!within(&far, near, last));
        assert!(!within(&far, last, last));
        assert!(!within(&far, [last[0], near[1]], last));
        assert!(!within(&far, [near[0], last[1]], last));
        assert!(within(&far, pair(8e-6), pair(10e-6)));
        let origin = lines(0.0);
        assert!(!within(&origin, near, last));
        assert!(within(&origin, near, pair(16.6e-6)));
        assert!(within(&origin, near, near));
    }
}
