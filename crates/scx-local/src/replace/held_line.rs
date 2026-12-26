// Written for solidcorex. Apache-2.0.
//! Whether a pcurve is a line of its net, over the whole of its run (row PF9549).

use scx_curve::{AngleAxis, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The line of `n` that the pcurve `c` runs on over `run`, and the axis whose parameter it holds:
/// one coordinate held to within `tol` in space over the whole of it. A line's two ends hold all
/// of it between them, as do the ends of a line in angle and height for its height; a net curve's
/// control points do (its weights are positive). The net's speed across, bounded over the strip
/// they take, is what a parameter is worth.
///
/// Read on `n`'s own parameters, where the pcurve may stand whole periods off them. The strip is
/// moved there as an enclosure and never by a rounded value: a seam of no width stands on the cut
/// or a rounding to either side of it, and the net reads the two sides on two rows. Where the
/// strip reaches the cut, the piece on each side of it and the step between the two rows count
/// together, and the line is the row at the domain's start. `None` where any of it is not known.
pub(super) fn on(
    n: &NurbsSurface<3>,
    c: &Curve2,
    run: &Extent1d,
    tol: f64,
) -> Option<(ParamAxis, NurbsCurve<3>)> {
    let places: Vec<[f64; 2]> = match c {
        Curve2::Line(_) | Curve2::AngleLine(_) => [run.min(), run.max()]
            .map(|t| c.point(t))
            .map(|p| [p.x, p.y])
            .to_vec(),
        Curve2::Nurbs(c) => c.points().to_vec(),
        _ => return None,
    };
    let range = |k: usize| {
        (places.iter()).try_fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            let x = *p.get(k)?;
            Some((lo.min(x), hi.max(x)))
        })
    };
    let (u, v) = (range(0)?, range(1)?);
    let whole = n.domain();
    let (axis, (lo, hi), own) = if u.1 - u.0 <= v.1 - v.0 {
        (ParamAxis::U, u, whole.x_interval())
    } else {
        (ParamAxis::V, v, whole.y_interval())
    };
    // only the height of a line in angle and height is held by its ends
    if let Curve2::AngleLine(l) = c
        && (l.axis() == AngleAxis::U) == (axis == ParamAxis::U)
    {
        return None;
    }
    // the farthest a parameter from `from` to `to` moves a point
    let across = |from: f64, to: f64| -> Option<f64> {
        let strip = Extent1d::new(from, to)?;
        let over = match axis {
            ParamAxis::U => Extent2d::from_intervals(strip, whole.y_interval()),
            ParamAxis::V => Extent2d::from_intervals(whole.x_interval(), strip),
        };
        let ([su, sv], _) = scx_surface::no_width::partial_bounds_continued(n, &over)?;
        let speed = match axis {
            ParamAxis::U => su,
            ParamAxis::V => sv,
        };
        Some((Ivl::from(speed) * (Ivl::from(to) - Ivl::from(from))).hi)
    };
    let (start, end) = (own.min(), own.max());
    let period = n.period(axis);
    // what reading a parameter, and bringing it home, may round by
    let size = [lo, hi, start, end, period.unwrap_or(0.0)];
    let slack = 4.0 * f64::EPSILON * size.into_iter().fold(0.0, |m, x| x.abs().max(m));
    let held = Ivl::new(lo, hi) + Ivl::new(-slack, slack);
    let held = match period {
        Some(p) => held - Ivl::from(((lo - start) / p).floor()) * Ivl::from(p),
        None => held,
    };
    // past each end of a net that repeats: the piece before the cut, and the one after it
    let cut = match period {
        Some(_) if held.lo <= start && held.hi < end => {
            let before = (Ivl::from(end) - (Ivl::from(start) - Ivl::from(held.lo))).lo;
            Some((before, held.hi))
        }
        Some(_) if held.lo > start && held.hi >= end => {
            let after = (Ivl::from(start) + (Ivl::from(held.hi) - Ivl::from(end))).hi;
            Some((held.lo, after))
        }
        // all the way round
        Some(_) if held.lo <= start => return None,
        _ => None,
    };
    if let Some((before, after)) = cut {
        // no strip, but a turn of the net or more
        if before <= after {
            return None;
        }
        let rows = [start, end].map(|t| n.iso(axis, t).ok());
        let [Some(first), Some(last)] = rows else {
            return None;
        };
        let off = apart(&first, &last)? + across(before, end)? + across(start, after)?;
        return (off <= tol).then_some((axis, first));
    }
    // from the line that is taken to the farthest the pcurve goes from it
    let at = n.home(axis, lo, Approach::Above).0.clamp(start, end);
    if across(at.min(held.lo), at.max(held.hi))? > tol {
        return None;
    }
    Some((axis, n.iso(axis, at).ok()?))
}

/// Whether two lines of one net are one curve within `tol` ([`apart`]).
pub(super) fn are_one(a: &NurbsCurve<3>, b: &NurbsCurve<3>, tol: f64) -> bool {
    apart(a, b).is_some_and(|d| d <= tol)
}

/// How far two curves on the same knots stand apart at one parameter, at most; `None` on other
/// knots, where their control points are not each other's. A point is a mean of the control
/// points by shares. Where the weights' ratios are within `k` of each other the shares move by
/// `k - 1` in all, and the point by that much of the farthest control point's distance from the
/// first, on top of what the control points themselves move.
fn apart(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> Option<f64> {
    if a.knot_vector() != b.knot_vector() {
        return None;
    }
    let (p, q) = (a.points(), b.points());
    let first = Point3::from(*p.first()?);
    let far = |x: f64, p: &[f64; 3]| x.max(first.distance(Point3::from(*p)));
    let moved = (p.iter().zip(q))
        .map(|(p, q)| Point3::from(*p).distance(Point3::from(*q)))
        .fold(0.0, f64::max);
    let weight = |c: &NurbsCurve<3>, i: usize| c.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let ratios: Vec<f64> = (0..p.len())
        .map(|i| Some(weight(a, i)? / weight(b, i)?))
        .collect::<Option<_>>()?;
    let (lo, hi) =
        (ratios.iter()).fold((f64::INFINITY, 0.0_f64), |(l, h), r| (l.min(*r), h.max(*r)));
    Some(moved + (hi / lo - 1.0) * p.iter().fold(0.0, far))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_curve::arcs::Arcs;
    use scx_curve::{AngleLine2, Line2};
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// The flat `(size u, v, 0)` over the unit square.
    fn flat(size: f64) -> NurbsSurface<3> {
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [size, 0.0, 0.0],
            [size, 1.0, 0.0],
        ];
        NurbsSurface::new(line(), line(), Net::new(2, 2, points).unwrap(), None).unwrap()
    }

    /// The cubic with the given `u` and `v = t`.
    fn cubic(u: [f64; 4]) -> Curve2 {
        let v = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let points = u.into_iter().zip(v).map(|(u, v)| [u, v]).collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn at(n: &NurbsSurface<3>, c: &Curve2) -> Option<f64> {
        let (_, line) = on(n, c, &Extent1d::new(0.0, 1.0).unwrap(), 1.0e-5)?;
        Some(line.point(0.5, Approach::Above).unwrap()[0])
    }

    /// Its ends and its middle are at 0.5 and it is at 0.640625 a quarter of the way.
    #[test]
    fn a_curve_on_a_line_at_its_ends_and_middle_only_is_not_that_line() {
        let c = cubic([0.5, 1.0, 0.0, 0.5]);
        for (t, u) in [(0.0, 0.5), (0.25, 0.640625), (0.5, 0.5), (1.0, 0.5)] {
            assert!((c.point(t).x - u).abs() < 1.0e-15);
        }
        assert_eq!(at(&flat(1.0), &c), None);
        assert_eq!(at(&flat(1.0), &cubic([0.5; 4])), Some(0.5));
    }

    /// The same parameters, a millionth apart, are 1e-6 on a face of 1 and 1e-2 on one of 10 000.
    #[test]
    fn how_far_a_curve_may_stand_off_a_line_is_a_length() {
        let c = cubic([0.5, 0.5 + 1.0e-6, 0.5, 0.5]);
        assert_eq!(at(&flat(1.0), &c), Some(0.5));
        assert_eq!(at(&flat(1.0e4), &c), None);
        let slanted = Line2::new(Point2::new(0.5, 0.0), Vec2::new(1.0e-6, 1.0)).unwrap();
        assert!(at(&flat(1.0), &Curve2::Line(slanted)).is_some());
        assert_eq!(at(&flat(1.0e4), &Curve2::Line(slanted)), None);
    }
    /// A meridian's pcurve: its angle runs, its place round the axis stands.
    #[test]
    fn a_line_in_angle_and_height_is_held_by_its_height() {
        let along = |rate| {
            let line = AngleLine2::new(
                Arcs::turn(4.0),
                AngleAxis::V,
                0.0,
                Sense::Forward,
                0.5,
                rate,
            );
            at(&flat(1.0), &Curve2::AngleLine(line.unwrap()))
        };
        assert_eq!(along(0.0), Some(0.5));
        assert_eq!(along(1.0e-3), None);
    }

    /// Two arcs that differ by rounding in their weights are one; a weight a thousandth off is not.
    #[test]
    fn lines_are_one_by_how_far_their_points_part() {
        let arc = |w: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[5.0, 0.0, 0.0], [5.0, 5.0, 0.0], [0.0, 5.0, 0.0]];
            NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0])).unwrap()
        };
        let w = core::f64::consts::FRAC_1_SQRT_2;
        assert!(are_one(
            &arc(w),
            &arc(w * (1.0 + 4.0 * f64::EPSILON)),
            1.0e-5
        ));
        let off = arc(w * 1.001);
        let [p, q] = [&arc(w), &off].map(|c| Point3::from(c.point(0.5, Approach::Above).unwrap()));
        assert!(p.distance(q) > 1.0e-4);
        assert!(!are_one(&arc(w), &off, 1.0e-4));
    }

    /// A net round in `u`, of degree one with the knots `[0, 0, k, 0.5, 0.75, 1, 1]`, whose last
    /// row stands `step` along x off its first, and quadratic in `v`, 1e5 up.
    fn round_with_a_step(k: f64, step: f64) -> NurbsSurface<3> {
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (step, 0.0)];
        let points = (corners.into_iter())
            .flat_map(|(x, y)| {
                [
                    [x, y, 1.0e5],
                    [x + 0.125, y, 1.0e5 + 0.5],
                    [x, y, 1.0e5 + 1.0],
                ]
            })
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, k, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(5, 3, points).unwrap();
        let n = NurbsSurface::new(u, v, net, None).unwrap();
        let n = n.with_period(ParamAxis::U).unwrap();
        assert!(n.period(ParamAxis::U).is_some());
        n
    }

    /// The straight pcurve from `(from, 0)` to `(to, 1)`.
    fn straight(from: f64, to: f64) -> Curve2 {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[from, 0.0], [to, 1.0]];
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// A pcurve from a rounding before the cut to less than one after it: the width rounds away
    /// against the period, and the net may still go far in it, or step across the cut.
    #[test]
    fn a_run_over_the_cut_counts_both_its_sides_and_the_step() {
        let (from, to) = (-(2.0_f64.powi(-52)), 2.0_f64.powi(-55));
        for turn in [0.0, 1.0] {
            let c = straight(from + turn, to + turn);
            // 1e12 a unit after the cut: 2.8e-5 at the pcurve's end
            assert_eq!(at(&round_with_a_step(1.0e-12, 0.0), &c), None);
            assert_eq!(at(&round_with_a_step(0.25, 5.0e-5), &c), None);
            let whole = at(&round_with_a_step(0.25, 0.0), &c);
            assert_eq!(whole, Some(0.0625));
        }
    }

    /// The end of the domain itself reads the row at its start.
    #[test]
    fn a_run_that_ends_on_the_cut_counts_the_step() {
        for c in [
            straight(0.9999999, 1.0),
            straight(1.0, 0.9999999),
            straight(1.0, 1.0),
        ] {
            assert_eq!(at(&round_with_a_step(0.25, 5.0e-5), &c), None);
            assert_eq!(at(&round_with_a_step(0.25, 0.0), &c), Some(0.0625));
        }
        // short of the cut there is no step
        let c = straight(0.9999998, 0.9999999);
        assert!(at(&round_with_a_step(0.25, 5.0e-5), &c).is_some());
    }

    /// As many points on other knots are another curve.
    #[test]
    fn lines_on_other_knots_are_not_one() {
        let on = |k: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, k, 1.0, 1.0]).unwrap();
            let points = vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
            NurbsCurve::new(knots, points, None).unwrap()
        };
        assert!(are_one(&on(0.5), &on(0.5), 0.0));
        assert!(!are_one(&on(0.5), &on(0.25), 1.0e-5));
    }
}
