// Written for solidcorex. Apache-2.0.
//! The proof that a net round's rib at a convex N x N corner on NURBS faces (row `PF6552`,
//! [`super::convex_nxn`]) is one the round's own face meets tangent: the patch at the corner is
//! made tangent to the field `R - c` of the rib `R` and its centre path `c`, and `c` is the
//! ball's own only at the rib's ends.
//!
//! Along the rib's pcurve on the round's net the angle between the net's normal and `R - c`
//! is bounded span by span: both are enclosed in boxes over a piece of the rib's parameter,
//! `N` from the net over the pcurve's box and `F` from the two curves' control hulls, and
//! `|N x F| <= tan(angle) |N . F|` over those boxes holds of every point. `N . F` clear of zero
//! keeps `F` off zero and the net regular; its sign, one along the whole rib, keeps the rib
//! on one side of the round. The rib's own speed is proved clear of zero with it. A piece not
//! decided is halved.
//!
//! The pcurve is inside the net the round is trimmed to, by its control points ([`within`]), so
//! the net's normal is read only where the net is, and a box over a piece is cut at the net's end
//! without losing a point of the pcurve. How far the net stands from the rib there is proved by
//! the pcurve's own bound ([`crate::turn::rib_on_net`]).
//!
//! `R` and `c` are the given curves, and the patch's angle is proved against the same two
//! ([`scx_make::Neighbour::Ball`]) at the same parameter: the two angles add.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::sync::Arc;

use scx_brep::EdgeId;
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::Surface;

use super::convex_nxn::RIB_ANGLE;
use crate::corner::CornerError;

/// The most times a piece of the rib is halved. The boxes turn with the round, so a piece
/// decides at about [`RIB_ANGLE`] of turn: some nine halvings of a quarter turn, and four more
/// where the parameter runs unevenly.
const MAX_DEPTH: u32 = 13;

/// Whether the pcurve `on` over `[0, 1]` is inside `dom`, its ends included: a segment by its two
/// ends, a spline by its control points, whose weights are above zero, so that every point is
/// a mean of them. Each is the exact point of the stored numbers, not one computed from them: a
/// segment's end is `o + d`, and a rational spline is evaluated from its homogeneous points, so
/// those are held to the domain times their weights beside the points themselves, which
/// are rounded. No other kind is answered for.
fn within(on: &Curve2, dom: Extent2d) -> bool {
    let of = Expansion::of;
    // `x` in `[lo, hi]` times the weight `w`
    let between = |x: &Expansion, w: f64, [lo, hi]: [f64; 2]| {
        let off = |end: f64| x.sub(&of(end).mul(&of(w))).sign();
        off(lo) >= 0 && off(hi) <= 0
    };
    let (us, vs) = ([dom.x_min(), dom.x_max()], [dom.y_min(), dom.y_max()]);
    let holds = |&[x, y]: &[f64; 2], w: f64| between(&of(x), w, us) && between(&of(y), w, vs);
    match on {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            holds(&o.to_array(), 1.0)
                && between(&of(o.x).add(&of(d.x)), 1.0, us)
                && between(&of(o.y).add(&of(d.y)), 1.0, vs)
        }
        Curve2::Nurbs(n) => {
            let d = n.domain();
            let whole = d.min() <= 0.0 && d.max() >= 1.0;
            let hull = n.points().iter().all(|p| holds(p, 1.0));
            let stored = match (n.weights(), n.weighted_points()) {
                (None, _) => true,
                (Some(w), Some(q)) => {
                    w.iter().all(|w| *w > 0.0) && q.iter().zip(w).all(|(q, &w)| holds(q, w))
                }
                (Some(_), None) => false,
            };
            whole && hull && stored
        }
        _ => false,
    }
}

/// Proves the rib `curve` over `[0, 1]` of centre path `centre`, on net round `edge`'s surface
/// `net` by its pcurve `on`, as the module docs say: within [`RIB_ANGLE`].
///
/// Work: one unit of `budget` per piece.
///
/// # Errors
///
/// [`CornerError::RibOffRound`] where a piece is not proved, or the pcurve is not shown to keep to
/// the net; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`].
// perf: first-order boxes, some hundreds of pieces a rib; only on net rounds at this corner
pub(crate) fn prove(
    edge: EdgeId,
    net: &Surface,
    on: &Curve2,
    curve: &Curve,
    centre: &[Point3; 4],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let off = CornerError::RibOffRound { edge };
    let Surface::Nurbs(n) = net else {
        return Err(CornerError::NotNet { edge });
    };
    let dom = n.domain();
    if !within(on, dom) {
        return Err(off);
    }
    // a box of the pcurve's, rounded outward, cut where the net ends
    let cut = |x: Ivl, lo: f64, hi: f64| Extent1d::new(x.lo.max(lo), x.hi.min(hi));
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]);
    let path = knots
        .and_then(|k| NurbsCurve::new(k, centre.map(Point3::to_array).to_vec(), None))
        .map(|c| Curve::Nurbs(Arc::new(c)))
        .map_err(|_| off)?;
    let length = |v: Vec3<Ivl>| (v.x.square() + v.y.square() + v.z.square()).sqrt();
    let most = scx_num::fmath::tan(RIB_ANGLE);
    let mut side: Option<bool> = None;
    let mut pieces = vec![(0.0_f64, 1.0_f64, 0_u32)];
    while let Some((a, b, depth)) = pieces.pop() {
        budget.charge(1).map_err(CornerError::Exhausted)?;
        stop.check().map_err(|_| CornerError::Stopped)?;
        let proved = || {
            let uv = on.enclose_over(a, b);
            let uv = Extent2d::from_intervals(
                cut(uv.x, dom.x_min(), dom.x_max())?,
                cut(uv.y, dom.y_min(), dom.y_max())?,
            );
            let normal = net.normal_over(uv)?;
            let rib = curve.enclose_jet_over(a, b);
            let [speed] = rib.d;
            let field = rib.point - path.enclose_over(a, b);
            let along = normal.dot(field);
            let way = match along {
                x if x.lo > 0.0 => true,
                x if x.hi < 0.0 => false,
                _ => return None,
            };
            let lean = length(normal.cross(field)).hi;
            (length(speed).lo > 0.0 && lean <= most * along.mig()).then_some(way)
        };
        if let Some(way) = proved() {
            if side.is_some_and(|s| s != way) {
                return Err(off);
            }
            side = Some(way);
            continue;
        }
        let m = 0.5 * (a + b);
        if depth == MAX_DEPTH || !(a < m && m < b) {
            return Err(off);
        }
        pieces.push((m, b, depth + 1));
        pieces.push((a, m, depth + 1));
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};

    use super::*;

    /// Row `PF6552` (t2 1228H): a rational pcurve is inside the net only where the homogeneous
    /// points it is evaluated from are. All its points are on the net's edge `k`; with weight 2.5
    /// and `k` the double 0.1 the middle one is stored `2^-56` short of `2.5 k`, so the pcurve runs
    /// outside. With 0.125 it runs along the edge. The same past the other end, and along the
    /// other parameter.
    #[test]
    fn a_rational_pcurve_is_in_the_net_only_where_its_stored_points_are() {
        let pcurve = |k: f64, w: Option<f64>, turned: bool| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = [0.0, 0.5, 1.0].map(|v| if turned { [v, k] } else { [k, v] });
            let weights = w.map(|w| vec![1.0, w, 1.0]);
            Curve2::Nurbs(Arc::new(
                NurbsCurve::new(knots, points.to_vec(), weights).unwrap(),
            ))
        };
        let dom = |[lo, hi]: [f64; 2], turned: bool| {
            let (k, v) = (
                Extent1d::new(lo, hi).unwrap(),
                Extent1d::new(0.0, 1.0).unwrap(),
            );
            if turned {
                Extent2d::from_intervals(v, k)
            } else {
                Extent2d::from_intervals(k, v)
            }
        };
        // `3 * 0.1` is stored past the exact product, `2.5 * 0.1` short of it
        assert_eq!(2.5 * 0.1, 0.25);
        for turned in [false, true] {
            for (k, w, low, high) in [
                (0.1, None, true, true),
                (0.1, Some(2.0), true, true),
                (0.1, Some(2.5), false, true),
                (0.1, Some(3.0), true, false),
                (0.125, Some(2.5), true, true),
                (0.125, Some(3.0), true, true),
            ] {
                let on = pcurve(k, w, turned);
                let of = format!("{k}, {w:?}, {turned}");
                assert_eq!(within(&on, dom([k, 1.0], turned)), low, "{of}");
                assert_eq!(within(&on, dom([0.0, k], turned)), high, "{of}");
            }
        }
    }

    /// Row `PF6552`: a segment ends at `o + d`, not at that as computed: from 0.1 to 0.7 the stored
    /// step carries it `2.8e-17` past the double it is computed to end on.
    #[test]
    fn a_segment_is_in_the_net_only_where_its_exact_end_is() {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let to = |from: f64, k: f64| {
            let line = Line2::through(Point2::new(from, 0.0), Point2::new(k, 1.0)).unwrap();
            assert_eq!(line.point(1.0).x, k);
            let u = Extent1d::new(0.0, k).unwrap();
            within(&Curve2::Line(line), Extent2d::from_intervals(u, unit))
        };
        assert!(!to(0.1, 0.7));
        assert!(to(0.125, 0.75));
        let up = Line2::new(Point2::new(0.5, 0.0), Vec2::new(0.0, 2.0)).unwrap();
        assert!(!within(
            &Curve2::Line(up),
            Extent2d::from_intervals(unit, unit)
        ));
    }
}
