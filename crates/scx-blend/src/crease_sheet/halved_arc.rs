// Written for solidcorex. Apache-2.0.
//! The pcurve of a section two pieces of a sheet share, where one net writes it as one arc and the other in
//! its two halves (#2724).
//!
//! A net's circle sections are one rational quadratic down `v` while they are narrow, and two, from the
//! feet to the middle, where one of them is wide. So a narrow piece beside one that widens has the other form
//! of the same arc, and its `v` is no even map of the neighbour's. It is a known one. With `2a` the arc's
//! angle and `s` in `[-1, 1]` along one arc, the point at the angle `p` from the middle has
//! `tan(p / 2) = s tan(a / 2)`. The same holds in each half about its own middle. With `k = tan(a / 2)` and
//! `h = tan(a / 4)` the half's own parameter in `[0, 1]` is then
//!
//! ```text
//! (1 + k h) s / ((1 - s) + (1 + k h) s),    0 <= s <= 1,
//! ```
//!
//! and the other half mirrors it: a rational line in each half, with the weights `1` at the middle and
//! `1 + k h` at the feet. The way back has `1 + k h` at the middle and `1` at the feet. The caller proves the
//! edge on the net at this pcurve, as at any other.

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// How many control points a section has as one arc, and as its two halves.
const FORMS: [usize; 2] = [3, 5];

/// The degree of `net`'s sections across it, at a fixed `u`, and how many control points each has: read off
/// its `v` knots, no section made.
pub(super) fn form(net: &NurbsSurface<3>) -> [usize; 2] {
    let degree = net.degree(ParamAxis::V);
    let knots = net.knots(ParamAxis::V).len();
    [degree, knots.saturating_sub(degree + 1)]
}

/// The pcurve at `u` of the circle section `edge` over the whole `over` on a net whose own section there is
/// of the [`form`] `own`, from `v[0]` to `v[1]`, where one of the two is one arc and the other its two halves. `None` where
/// they are of one form, or of any other.
pub(super) fn pcurve(
    (edge, over): (&NurbsCurve<3>, Extent1d),
    own: [usize; 2],
    u: f64,
    v: [f64; 2],
) -> Option<Curve2> {
    let [degree, count] = own;
    if edge.degree() != 2 || degree != 2 {
        return None;
    }
    let [one, two] = FORMS;
    // whether the edge is the one arc
    let whole = match (edge.points().len(), count) {
        (a, b) if (a, b) == (one, two) => true,
        (a, b) if (a, b) == (two, one) => false,
        _ => return None,
    };
    let (lo, mid, hi) = (over.min(), over.mid(), over.max());
    let at = |t: f64| {
        let side = if t < hi {
            Approach::Above
        } else {
            Approach::Below
        };
        edge.point(t, side)
            .ok()
            .map(|[x, y, z]| Point3::new(x, y, z))
    };
    let (a, m, b) = (at(lo)?, at(mid)?, at(hi)?);
    // the rise of the arc over half its chord
    let chord = a + (b - a) * 0.5;
    let k = (m - chord).length() / (b - chord).length();
    let h = k / (1.0 + (1.0 + k * k).sqrt());
    let foot = 1.0 + k * h;
    if !(foot.is_finite() && lo < mid && mid < hi) {
        return None;
    }
    let weights = if whole {
        vec![foot, 1.0, foot]
    } else {
        vec![1.0, foot, 1.0]
    };
    let knots = KnotVector::new(1, vec![lo, lo, mid, hi, hi]).ok()?;
    let points = [v[0], f64::midpoint(v[0], v[1]), v[1]].map(|v| {
        let p = Point2::new(u, v);
        [p.x, p.y]
    });
    let line = NurbsCurve::new(knots, points.to_vec(), Some(weights)).ok()?;
    Some(Curve2::Nurbs(Arc::new(line)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// The arc of `2 a` about the middle direction `x`, of radius 2, as one quadratic or its two halves.
    fn arc(a: f64, halves: bool) -> NurbsCurve<3> {
        let on = |p: f64, r: f64| {
            let (sin, cos) = scx_num::fmath::sin_cos(p);
            [2.0 * r * cos, 2.0 * r * sin, 1.0]
        };
        let (knots, points, weights) = if halves {
            let w = scx_num::fmath::cos(0.5 * a);
            (
                vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
                vec![
                    on(-a, 1.0),
                    on(-0.5 * a, 1.0 / w),
                    on(0.0, 1.0),
                    on(0.5 * a, 1.0 / w),
                    on(a, 1.0),
                ],
                vec![1.0, w, 1.0, w, 1.0],
            )
        } else {
            let w = scx_num::fmath::cos(a);
            (
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                vec![on(-a, 1.0), on(0.0, 1.0 / w), on(a, 1.0)],
                vec![1.0, w, 1.0],
            )
        };
        NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, Some(weights)).unwrap()
    }

    /// The two forms of one arc are at one place at each parameter of the edge, either the edge, and
    /// run the same way or against each other.
    #[test]
    fn the_two_forms_of_an_arc_meet_at_each_parameter() {
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let of = |c: &NurbsCurve<3>| [c.degree(), c.points().len()];
        // from a shallow arc to the widest a net has as one
        for a in [0.05, 0.4, 0.8, 0.98] {
            for halves in [false, true] {
                let (edge, own) = (arc(a, halves), arc(a, !halves));
                for turned in [false, true] {
                    let v = if turned { [1.0, 0.0] } else { [0.0, 1.0] };
                    let pc = pcurve((&edge, over), of(&own), 7.0, v).unwrap();
                    let mut uneven = 0.0_f64;
                    for i in 0..=20 {
                        let t = f64::from(i) / 20.0;
                        let q = pc.point(t);
                        assert!((q.x - 7.0).abs() < 1e-14);
                        let at = |c: &NurbsCurve<3>, t: f64| {
                            let side = if t < 1.0 {
                                Approach::Above
                            } else {
                                Approach::Below
                            };
                            c.point(t, side).unwrap()
                        };
                        let [x, y, z] = at(&own, q.y);
                        let [ex, ey, ez] = at(&edge, t);
                        // against each other, the arc's mirror image is the same arc
                        let y = if turned { -y } else { y };
                        let off = (x - ex).abs() + (y - ey).abs() + (z - ez).abs();
                        assert!(off < 1e-13, "{a} {halves} {turned} {t}: {off}");
                        let even = if turned { 1.0 - t } else { t };
                        uneven = uneven.max((q.y - even).abs());
                    }
                    // an even map is off by what this is for
                    assert!(a < 0.4 || uneven > 1e-3, "{a}: {uneven}");
                }
            }
            let (edge, own) = (arc(a, false), arc(a, false));
            assert!(pcurve((&edge, over), of(&own), 0.0, [0.0, 1.0]).is_none());
        }
    }
}
