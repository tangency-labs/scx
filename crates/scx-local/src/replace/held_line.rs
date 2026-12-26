// Written for solidcorex. Apache-2.0.
//! Whether a pcurve is a line of its net, over the whole of its run (row PF9549).

use scx_curve::{AngleAxis, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The line of `n` that the pcurve `c` runs on over `run`: one coordinate held to within `tol` in
/// space over the whole of it. A line's two ends hold all of it between them, as do the ends of a
/// line in angle and height for its height; a net curve's control points do (its weights are
/// positive). The net's speed across, bounded over the strip they take, is what a parameter is
/// worth. Read on `n`'s own parameters, where the pcurve may stand whole periods off them. `None`
/// where that is not known.
pub(super) fn on(
    n: &NurbsSurface<3>,
    c: &Curve2,
    run: &Extent1d,
    tol: f64,
) -> Option<NurbsCurve<3>> {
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
    let home = n.home(axis, lo, Approach::Above).0;
    let at = home.clamp(own.min(), own.max());
    // only the height of a line in angle and height is held by its ends
    if let Curve2::AngleLine(l) = c
        && (l.axis() == AngleAxis::U) == (axis == ParamAxis::U)
    {
        return None;
    }
    // across the cut another piece goes on than the one the bound reads
    if n.period(axis).is_some() && home + (hi - lo) > own.max() {
        return None;
    }
    // from the line that is taken to the farthest the pcurve goes from it
    let (from, to) = (at.min(home), at.max(home + (hi - lo)));
    if from < to {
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
        if speed * (to - from) > tol {
            return None;
        }
    }
    n.iso(axis, at).ok()
}

/// Whether two lines of one net, on the same knots, are one curve within `tol`. A point is a mean
/// of the control points by shares. Where the weights' ratios are within `k` of each other the
/// shares move by `k - 1` in all, and the point by that much of the farthest control point's
/// distance from the first, on top of what the control points themselves move.
pub(super) fn are_one(a: &NurbsCurve<3>, b: &NurbsCurve<3>, tol: f64) -> bool {
    let (p, q) = (a.points(), b.points());
    let Some(first) = p.first().map(|p| Point3::from(*p)) else {
        return false;
    };
    if p.len() != q.len() {
        return false;
    }
    let far = |x: f64, p: &[f64; 3]| x.max(first.distance(Point3::from(*p)));
    let moved = (p.iter().zip(q))
        .map(|(p, q)| Point3::from(*p).distance(Point3::from(*q)))
        .fold(0.0, f64::max);
    let weight = |c: &NurbsCurve<3>, i: usize| c.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let ratios: Option<Vec<f64>> = (0..p.len())
        .map(|i| Some(weight(a, i)? / weight(b, i)?))
        .collect();
    let Some(ratios) = ratios else {
        return false;
    };
    let (lo, hi) =
        (ratios.iter()).fold((f64::INFINITY, 0.0_f64), |(l, h), r| (l.min(*r), h.max(*r)));
    moved + (hi / lo - 1.0) * p.iter().fold(0.0, far) <= tol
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
        let line = on(n, c, &Extent1d::new(0.0, 1.0).unwrap(), 1.0e-5)?;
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
}
