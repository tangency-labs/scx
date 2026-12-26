// Written for solidcorex. Apache-2.0.
//! Whether a pcurve is a line of its net, over the whole of its run (row PF9549).

use scx_curve::{AngleAxis, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_nurbs::deviation::distance;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The line of `n` that the pcurve `c` runs on over `run`, and the axis whose parameter it holds:
/// one coordinate held to within `tol` in space over the whole of it. A line's two ends hold all
/// of it between them, as do the ends of a line in angle and height for its height; a net curve's
/// control points do (its weights are positive). The net's speed across, bounded over the strip
/// they take, is what a parameter is worth.
///
/// The pcurve is read from the numbers it is stored as, each an enclosure before anything is made of
/// it: beside a line's origin or rate a small parameter is lost in the rounding of their sum, and
/// where the net is fast it is not small in space. Read on `n`'s own parameters, where the pcurve
/// may stand whole periods off them, the strip is moved as an enclosure too: a seam of no width stands on the cut
/// or a rounding to either side of it, and the net reads the two sides on two rows. Where the
/// strip reaches the cut, the piece on each side of it and the step between the two rows count
/// together, and the line is the row at the domain's start. `None` where any of it is not known.
pub(super) fn on(
    n: &NurbsSurface<3>,
    c: &Curve2,
    run: &Extent1d,
    tol: f64,
) -> Option<(ParamAxis, NurbsCurve<3>)> {
    let places = places(c, run)?;
    let range = |k: usize| {
        (places.iter())
            .filter_map(|(_, held)| held.get(k).copied())
            .reduce(Ivl::hull)
    };
    let (u, v) = (range(0)?, range(1)?);
    let whole = n.domain();
    let (axis, held, own) = if u.hi - u.lo <= v.hi - v.lo {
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
    let across = |from: f64, to: f64| -> Option<Ivl> {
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
        Some(Ivl::from(speed) * (Ivl::from(to) - Ivl::from(from)))
    };
    let (start, end) = (own.min(), own.max());
    let period = n.period(axis);
    // what bringing a parameter home rounds by where the net is read
    let size = [held.lo, held.hi, start, end, period.unwrap_or(0.0)];
    let slack = 4.0 * f64::EPSILON * size.into_iter().fold(0.0, |m, x| x.abs().max(m));
    let held = held + Ivl::new(-slack, slack);
    let held = match period {
        Some(p) => held - Ivl::from(((held.mid() - start) / p).floor()) * Ivl::from(p),
        None => held,
    };
    // past each end of a net that repeats: the piece before the cut, and the one after it
    let cut = match period {
        Some(p) if held.lo <= start && held.hi < end => {
            Some(((held + Ivl::from(p)).lo.min(end), held.hi.max(start)))
        }
        Some(p) if held.lo > start && held.hi >= end => {
            Some((held.lo.min(end), (held - Ivl::from(p)).hi.max(start)))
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
        let step = Ivl::from(distance(&first, &last).ok()?);
        let off = step + across(before, end)? + across(start, after)?;
        return (off.hi <= tol).then_some((axis, first));
    }
    // from the line that is taken, where the pcurve reads it, to the farthest the pcurve goes from it
    let seen = (places.iter())
        .map(|([u, v], _)| if axis == ParamAxis::U { *u } else { *v })
        .fold(f64::INFINITY, f64::min);
    let at = n.home(axis, seen, Approach::Above).0.clamp(start, end);
    let line = n.iso(axis, at).ok()?;
    let off = across(at.min(held.lo), at.max(held.hi))? + inserted(n, axis, &line)?;
    (off.hi <= tol).then_some((axis, line))
}

/// Places of `c` that hold all of its run between them, each as it is read and as an enclosure of
/// what it is stored as: a line's ends from its origin, rate and parameter, a net curve's control
/// points from the homogeneous ones, whose quotients its own points are, rounded. The angle of a
/// line in angle and height is given as read: nothing is held by it.
fn places(c: &Curve2, run: &Extent1d) -> Option<Vec<([f64; 2], [Ivl; 2])>> {
    let ends = [run.min(), run.max()];
    let along = |at: f64, rate: f64, t: f64| Ivl::from(at) + Ivl::from(rate) * Ivl::from(t);
    let read = |t: f64| {
        let p = c.point(t);
        [p.x, p.y]
    };
    Some(match c {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            ends.map(|t| (read(t), [along(o.x, d.x, t), along(o.y, d.y, t)]))
                .to_vec()
        }
        Curve2::AngleLine(l) => ends
            .map(|t| {
                let (p, height) = (read(t), along(l.other(), l.rate(), t));
                let held = match l.axis() {
                    AngleAxis::U => [Ivl::from(p[0]), height],
                    AngleAxis::V => [height, Ivl::from(p[1])],
                };
                (p, held)
            })
            .to_vec(),
        Curve2::Nurbs(c) => match (c.weighted_points(), c.weights()) {
            (Some(weighted), Some(weights)) => (c.points().iter().zip(weighted).zip(weights))
                .map(|((p, h), w)| (*p, h.map(|x| Ivl::from(x).div_ulp(Ivl::from(*w)))))
                .collect(),
            _ => (c.points().iter())
                .map(|p| (*p, p.map(Ivl::from)))
                .collect(),
        },
        _ => return None,
    })
}

/// How far `line`, a line of `n` across `axis`, may stand off the net for the rounding of the knots
/// inserted for it. Each homogeneous coordinate goes through at most the degree's number of
/// combinations with shares that sum to 1, each of which rounds by less than 12 units of the
/// largest coordinate in the net (its second share is 1 less the first, so by that much however
/// small it is). A point is the quotient, and the weights' part of it goes with how far out the
/// net lies.
fn inserted(n: &NurbsSurface<3>, axis: ParamAxis, line: &NurbsCurve<3>) -> Option<Ivl> {
    let largest = |all: &[[f64; 3]]| (all.iter().flatten()).fold(0.0_f64, |m, x| x.abs().max(m));
    let points = n.points().points();
    let share = Ivl::from(12.0 * f64::EPSILON) * Ivl::from(n.degree(axis) as f64);
    // what a product may lose below the floating range
    let lost = |most: f64| share * Ivl::from(most) + Ivl::from(f64::MIN_POSITIVE);
    let root = Ivl::from(3.0).sqrt();
    let (Some(weights), Some(own)) = (n.weights(), line.weights()) else {
        return Some(root * lost(largest(points)));
    };
    let least = own.iter().copied().fold(f64::INFINITY, f64::min);
    let most = weights.points().iter().copied().fold(0.0, f64::max);
    let weighted = lost(largest(n.weighted_points()?.points()));
    let moved = root * (weighted + Ivl::from(largest(points)) * lost(most));
    let off = moved / Ivl::from(least);
    off.is_finite().then_some(off)
}

/// Whether two lines of one net are one curve within `tol` at every parameter, every rounding
/// counted ([`distance`]).
pub(super) fn are_one(a: &NurbsCurve<3>, b: &NurbsCurve<3>, tol: f64) -> bool {
    distance(a, b).is_ok_and(|d| d <= tol)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_curve::arcs::Arcs;
    use scx_curve::{AngleLine2, Line2};
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::Point3;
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
        let (from, to) = (-f64::EPSILON, f64::EPSILON / 8.0);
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
        assert!(are_one(&on(0.5), &on(0.5), 1.0e-12));
        assert!(!are_one(&on(0.5), &on(0.25), 1.0e-5));
    }

    /// A line stored from far off, at a parameter near 1e6: its `u` at the end is 5.55e-12, which
    /// the sum of its origin and its way there rounds to 0. Just past the cut a net as fast as 1e7
    /// is 5.55e-5 on by then.
    #[test]
    fn a_line_from_far_off_is_held_by_the_numbers_it_is_stored_as() {
        let run = Extent1d::new(1.0e6 - 1.0 / 524_288.0, 1.0e6).unwrap();
        let slope = Vec2::new(0.1, 524_288.0);
        let line = Line2::new(Point2::new(-1.0e5, -524_287_999_999.0), slope).unwrap();
        let height = AngleLine2::new(
            Arcs::turn(4.0),
            AngleAxis::V,
            -1.0e6,
            Sense::Forward,
            -1.0e5,
            0.1,
        );
        for c in [Curve2::Line(line), Curve2::AngleLine(height.unwrap())] {
            let taken = |k: f64| on(&round_with_a_step(k, 0.0), &c, &run, 1.0e-5).is_some();
            assert!(!taken(1.0e-7), "{c:?}");
            assert!(taken(0.25), "{c:?}");
        }
    }

    /// The control points of a rational pcurve are quotients: the enclosure holds the stored one.
    #[test]
    fn a_rational_pcurve_is_held_by_its_homogeneous_points() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::from_homogeneous(knots, vec![[1.0, 0.0], [1.0, 3.0]], vec![3.0; 2]);
        let all = places(
            &Curve2::Nurbs(Arc::new(c.unwrap())),
            &Extent1d::new(0.0, 1.0).unwrap(),
        );
        for (p, [u, _]) in all.unwrap() {
            assert_eq!(p[0], 1.0 / 3.0);
            assert!(u.lo < p[0] && p[0] < u.hi);
        }
    }

    /// Weights 1 to 1.1 beside equal ones: 0.5238 against 0.5 halfway, whichever is asked first and
    /// however small one curve's weights are beside the other's. A common factor is no difference.
    #[test]
    fn weights_far_apart_in_size_are_compared_by_their_shares() {
        let line = |w: [f64; 2]| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0; 3], [1.0, 0.0, 0.0]];
            NurbsCurve::new(knots, points, Some(w.to_vec())).unwrap()
        };
        let (small, large) = (line([1.0e-300, 1.1e-300]), line([1.0e23, 1.0e23]));
        let halfway = |c: &NurbsCurve<3>| c.point(0.5, Approach::Above).unwrap()[0];
        assert!(halfway(&small) - halfway(&large) > 0.0238);
        assert!(!are_one(&small, &large, 1.0e-5));
        assert!(!are_one(&large, &small, 1.0e-5));
        let even = line([1.0e-300, 1.0e-300]);
        assert!(are_one(&even, &large, 1.0e-5));
        assert!(are_one(&large, &even, 1.0e-5));
    }

    /// Beside a weight of 1e15 the second share of an inserted row, 1 less the first, is a rounding
    /// and moves the row by a part of the net. With even weights it moves it by a rounding.
    #[test]
    fn a_row_between_knots_counts_what_its_insertion_rounds() {
        let net = |w: f64| {
            let u = KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
            let weights = Net::new(2, 2, vec![w, w, 1.0, 1.0]).unwrap();
            NurbsSurface::new(u, v, Net::new(2, 2, points).unwrap(), Some(weights)).unwrap()
        };
        let at = 3.0 - 8.0 * f64::EPSILON;
        // the exact shares are at / 3 and (3 - at) / 3
        let exact = |w: f64| at / (at + w * (3.0 - at));
        let read = |w: f64| {
            let n = net(w);
            let line = n.iso(ParamAxis::U, at).unwrap();
            let off = (line.points()[0][0] - exact(w)).abs();
            (off, inserted(&n, ParamAxis::U, &line).unwrap().hi)
        };
        let (off, bound) = read(1.0e15);
        assert!(1.0e-3 < off && off <= bound, "{off} {bound}");
        let (off, bound) = read(1.0);
        assert!(off <= bound && bound < 1.0e-13, "{off} {bound}");
    }
}
