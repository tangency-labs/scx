// Written for solidcorex. Apache-2.0.
//! How far a stored curve goes from a point at most, every rounding counted (PF10170).
//!
//! [`Curve::stays_within`] compares the middles of a hull's enclosures and drops how wide those are, so far
//! from the origin it may hold a stretch that is past its reach. What an end or a vertex is moved over is
//! recorded, so here the bound is on the stored curve itself: a line is read relative to the point before its
//! parameter term is added, any other curve's hull with its rounding. What is not decided is not held.

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::vector3d::Point3;

use crate::error::BooleanError;

/// How often [`stays`] halves a stretch: as [`Curve::stays_within`] does.
const HALVINGS: u32 = 10;

/// An upper bound on how far `q` is from `p`, `q` known to `by` in each coordinate. Infinite where a term is
/// not finite.
pub(crate) fn off(q: Point3, by: f64, p: Point3) -> f64 {
    let along = |x: f64, y: f64| {
        let d = Ivl::difference(x, y);
        if d.is_finite() && by.is_finite() {
            round_up(d.mag() + by)
        } else {
            f64::INFINITY
        }
    };
    norm3_upper([along(q.x, p.x), along(q.y, p.y), along(q.z, p.z)])
}

/// [`Curve::walk_hull`]: its budget and its stop as the Boolean's own, so a walk they end is never read as a
/// curve without a hull.
pub(crate) fn walk(
    curve: &Curve,
    (a, b): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
    piece: impl FnMut(&[Point3], f64) -> bool,
) -> Result<Option<bool>, BooleanError> {
    let walked = curve.walk_hull(a, b, budget, stop, piece);
    walked.map_err(ended)
}

/// The error of a walk its budget or its stop ended, as the Boolean's own.
pub(crate) fn ended(e: CurveError) -> BooleanError {
    match e {
        CurveError::Exhausted(x) => BooleanError::of_budget(x),
        // a walk gives no other than a stop
        _ => BooleanError::Cancelled,
    }
}

/// An upper bound on how far `curve` goes from `p` over `[a, b]` (`a <= b`; one point where they are equal).
/// Infinite where the piece has no hull or a term is not finite. The hull is charged and may be stopped piece
/// by piece ([`walk`]).
pub(crate) fn farthest(
    curve: &Curve,
    (a, b): (f64, f64),
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    budget.charge(1)?;
    if let Curve::Line(l) = curve {
        let (o, d) = (l.origin(), l.direction());
        // the distance is convex along a line: its largest is at an end
        let at = |t: f64| {
            let along = |o: f64, d: f64, p: f64| {
                let x = Ivl::difference(o, p) + Ivl::from(d) * Ivl::from(t);
                if x.is_finite() {
                    x.mag()
                } else {
                    f64::INFINITY
                }
            };
            norm3_upper([
                along(o.x, d.x, p.x),
                along(o.y, d.y, p.y),
                along(o.z, d.z, p.z),
            ])
        };
        return Ok(at(a).max(at(b)));
    }
    let mut far = None::<f64>;
    let whole = walk(curve, (a, b), budget, stop, |hull, by| {
        for &q in hull {
            let d = off(q, by, p);
            far = Some(far.map_or(d, |f| f.max(d)));
        }
        true
    })?;
    Ok(far.filter(|_| whole == Some(true)).unwrap_or(f64::INFINITY))
}

/// Whether the whole of `curve` between `a` and `b` (either order, or one point) is proved within `reach` of
/// `p`. A piece whose bound passes `reach` is halved, up to [`HALVINGS`] deep; not decided by then, it is not
/// held.
pub(crate) fn stays(
    curve: &Curve,
    (a, b): (f64, f64),
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    // a not finite `reach` or parameter holds nothing
    if !(a.is_finite() && b.is_finite() && reach.is_finite()) {
        return Ok(false);
    }
    let mut open = vec![((a.min(b), a.max(b)), HALVINGS)];
    while let Some(((a, b), halvings)) = open.pop() {
        if farthest(curve, (a, b), p, budget, stop)? <= reach {
            continue;
        }
        let mid = 0.5 * (a + b);
        let near = |t: f64| curve.point(t).distance(p) <= reach;
        // a line's bound is its ends' own; a point past it is past it however short the piece
        if matches!(curve, Curve::Line(_))
            || halvings == 0
            || !(a < mid && mid < b)
            || !(near(a) && near(mid) && near(b))
        {
            return Ok(false);
        }
        open.extend([((mid, b), halvings - 1), ((a, mid), halvings - 1)]);
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Circle, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    fn held(curve: &Curve, over: (f64, f64), p: Point3, reach: f64) -> bool {
        stays(
            curve,
            over,
            p,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// A line's stretch past its reach is past it wherever it lies, and one within it is held there: its
    /// distance from its own origin is its parameter, exactly.
    #[test]
    fn a_lines_stretch_is_measured_from_the_point_however_far_out() {
        // 0, 2^26, 2^33 and 2^34
        for h in [0.0, 67_108_864.0, 8_589_934_592.0, 17_179_869_184.0] {
            let p = Point3::new(h, 0.0, 0.0);
            let line = Curve::Line(Line::new(p, Vec3::X).unwrap());
            for (t, reach, want) in [
                (2.06e-5, 2e-5, false),
                (2.00001e-5, 2e-5, false),
                (1.99999e-5, 2e-5, true),
                (1.03e-5, 1e-5, false),
                (0.99e-5, 1e-5, true),
            ] {
                assert_eq!(held(&line, (t, 0.0), p, reach), want, "{h}: {t} of {reach}");
                // one point alone, a stretch of no length
                assert_eq!(held(&line, (t, t), p, reach), want, "{h}: at {t}");
                let far =
                    farthest(&line, (t, t), p, &mut Budget::unlimited(), &Stop::new()).unwrap();
                assert!(t <= far && far <= t * (1.0 + 1e-12), "{h}: {far} for {t}");
            }
        }
    }

    /// Another curve far out: its hull's rounding counts, so what that leaves open is not held.
    #[test]
    fn a_circles_stretch_is_held_with_its_rounding_or_not_at_all() {
        // 0, 2^26 and 2^36, where a coordinate's last bit is 1.5e-5
        for (h, near) in [(0.0, true), (67_108_864.0, true), (68_719_476_736.0, false)] {
            let at = Frame::new(Point3::new(h, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            let circle =
                Curve::Circle(Circle::new(at, Length::from_mm(5.0), Sense::Forward).unwrap());
            let p = Point3::new(h + 5.0, 0.0, 0.0);
            // 2.06e-5 along the circle is past 2e-5 of its start, 1e-5 along it is not
            assert!(!held(&circle, (0.0, 4.12e-6), p, 2e-5), "{h}");
            assert_eq!(held(&circle, (0.0, 2e-6), p, 2e-5), near, "{h}");
        }
    }

    #[test]
    fn what_is_not_finite_is_not_held() {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        assert!(!held(&line, (0.0, f64::NAN), Point3::ORIGIN, 1.0));
        assert!(!held(&line, (0.0, 0.5), Point3::ORIGIN, f64::NAN));
        assert!(!held(
            &line,
            (0.0, 0.5),
            Point3::new(f64::NAN, 0.0, 0.0),
            1.0
        ));
        assert_eq!(off(Point3::ORIGIN, f64::NAN, Point3::ORIGIN), f64::INFINITY);
    }

    /// The segment from the origin to `(long, 0, 0)` as a spline of `spans` straight pieces.
    fn spline(spans: u32, long: f64) -> Curve {
        let n = f64::from(spans);
        let mut knots = vec![0.0];
        knots.extend((0..=spans).map(|i| f64::from(i) / n));
        knots.push(1.0);
        let points = (0..=spans).map(|i| [long * (f64::from(i) / n), 0.0, 0.0]);
        let knots = KnotVector::new(1, knots).unwrap();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, points.collect(), None).unwrap(),
        ))
    }

    /// One trim over many knots, held or past its reach: a budget cut before its knots are listed or among
    /// its pieces is that, and a stop is that, neither ever an answer about the curve.
    #[test]
    fn a_long_trims_work_is_charged_and_stopped_within_it() {
        const SPANS: u32 = 5000;
        let o = Point3::ORIGIN;
        for (long, held) in [(1e-5, true), (3e-5, false)] {
            let c = spline(SPANS, long);
            let go = Stop::new();
            let mut all = Budget::unlimited();
            assert_eq!(stays(&c, (0.0, 1.0), o, 2e-5, &mut all, &go), Ok(held));
            // the listing and one walk at least
            assert!(all.used() >= 2 * u64::from(SPANS), "{}", all.used());
            for limit in [0, 1, 2, 100, 4999, 5002, 5003, 7000, 9999] {
                let mut budget = Budget::new(limit);
                let cut = stays(&c, (0.0, 1.0), o, 2e-5, &mut budget, &go);
                assert_eq!(cut, Err(BooleanError::Exhausted { limit }), "{long}");
                let mut budget = Budget::new(limit);
                let cut = farthest(&c, (0.0, 1.0), o, &mut budget, &go);
                assert_eq!(cut, Err(BooleanError::Exhausted { limit }), "{long}");
            }
            // a stop set while a piece is read ends the walk before the next
            let (stop, mut read) = (Stop::new(), 0);
            let mut budget = Budget::unlimited();
            let halted = walk(&c, (0.0, 1.0), &mut budget, &stop, |_, _| {
                read += 1;
                if read == 10 {
                    stop.set();
                }
                true
            });
            assert_eq!((halted, read), (Err(BooleanError::Cancelled), 10));
            let mut budget = Budget::unlimited();
            let halted = stays(&c, (0.0, 1.0), o, 2e-5, &mut budget, &stop);
            assert_eq!(halted, Err(BooleanError::Cancelled));
        }
    }
}
