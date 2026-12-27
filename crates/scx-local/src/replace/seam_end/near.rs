// Written for solidcorex. Apache-2.0.
//! Where an edge may meet the line of a seam: every stretch of it that is not proved to stay
//! farther from the line than the two are known to.
//!
//! The angle at a crossing does not say how far along the seam the crossing may really be: past
//! it the edge may turn to run beside the seam. So the edge's own curve is read. Its run is cut
//! until each piece is either proved clear of the line by its enclosure or as short as the
//! allowance; the pieces left, joined, are the stretches. What the edge stands for lies within
//! the allowance of it, so it meets the line in one of them or nowhere.

use scx_curve::{Curve, CurveError, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::Ahead;

/// The most pieces one edge is cut in. One that needs more runs beside the line for thousands
/// of allowances: nothing is said of it.
const PIECES: usize = 4096;

/// A stretch of an edge that may meet the line.
#[derive(Clone, Copy, Debug)]
pub(super) struct Near {
    /// Where along the line, from and to, in mm.
    pub(super) span: [f64; 2],
    /// Which of the edge's parameters, from and to.
    pub(super) run: [f64; 2],
    /// Whether the edge goes one way across the line all along the stretch: it meets the line in
    /// one place of it at most.
    pub(super) across: bool,
    /// Whether the stretch reaches the edge's first end, and its last.
    pub(super) ends: [bool; 2],
    /// Whether the edge, for a line that starts where its first end is, or its last, leaves the
    /// line there: past the allowance ahead of the line's start it does not meet it again in the
    /// stretch ([`Ways::leaves`]).
    pub(super) leaves: [bool; 2],
}

impl Near {
    /// Whether the edge crosses the line once in the stretch: it goes one way across it, and
    /// comes clear of it at both ends.
    pub(super) fn once(&self) -> bool {
        self.across && self.ends == [false, false]
    }
}

/// How an edge goes over a stretch.
struct Ways {
    /// [`Near::across`].
    across: bool,
    /// Whether it goes one way along the line all along the stretch: the line's own way (1), back
    /// (-1), or for all that is known neither (0).
    along: i8,
    /// How far ahead of the line's start the edge may be before it is known to be on the side of
    /// the line it goes to, seen from its first end, and from its last: that end itself, and all
    /// of the edge up to where it crosses. In the direction square to the line in which `across`
    /// holds.
    ahead: [f64; 2],
}

impl Ways {
    /// [`Near::leaves`] of a stretch that reaches `ends` and is `far` along the line at the most.
    /// An end may stand off the line by the edge's record, on either side: going one way across
    /// says that the edge crosses once at the most, not that it does so at that end. So the place
    /// it may cross at, or for one that goes back the farthest it is ahead at all, must lie within
    /// `allow` of the start.
    fn leaves(&self, ends: [bool; 2], far: f64, allow: f64) -> [bool; 2] {
        let [first, last] = ends;
        let from = |reached: bool, ahead: f64, back: i8| {
            reached && ((self.across && ahead <= allow) || (self.along == back && far <= allow))
        };
        [from(first, self.ahead[0], -1), from(last, self.ahead[1], 1)]
    }
}

/// Two directions of length 1 square to `along` and to one another.
fn square_to(along: Vec3) -> [Vec3; 2] {
    let axis = [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .min_by(|a, b| along.dot(*a).abs().total_cmp(&along.dot(*b).abs()))
        .unwrap_or(Vec3::X);
    let x = along.cross(axis);
    let x = x * (1.0 / x.length());
    [x, along.cross(x)]
}

/// `p` from the line's start, along it and square to it both ways.
fn seen(ahead: &Ahead, [x, y]: [Vec3; 2], p: Point3<Ivl>) -> [Ivl; 3] {
    let w = p - ahead.known;
    [ahead.along, x, y].map(|n| w.dot(n.map(Ivl::from)))
}

/// The vector `v`, along the line of `ahead` and square to it both ways.
fn seen_way(ahead: &Ahead, [x, y]: [Vec3; 2], v: Vec3) -> [Ivl; 3] {
    let v = v.map(Ivl::from);
    [ahead.along, x, y].map(|n| v.dot(n.map(Ivl::from)))
}

/// The stretches of `curve` over `run` that may come within `allow` of the line of `ahead`, in
/// the curve's order. `None` where they cannot be told in [`PIECES`] pieces.
///
/// # Errors
///
/// A spent budget (one unit a piece) or a stop.
// perf: about 50 enclosures for each crossing, more where the edge meets the line at a slant.
pub(super) fn stretches(
    ahead: &Ahead,
    curve: &Curve,
    run: &Extent1d,
    allow: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Near>>, CurveError> {
    let axes = square_to(ahead.along);
    if let Curve::Line(line) = curve {
        budget.charge(1)?;
        stop.check()?;
        return Ok(straight(ahead, axes, line, run, allow));
    }
    let short = 0.25 * allow;
    // the pieces left: their parameters, and their places along the line
    let mut left: Vec<([f64; 2], [f64; 2])> = Vec::new();
    let mut to_do = vec![[run.min(), run.max()]];
    let mut asked = 0;
    while let Some([a, b]) = to_do.pop() {
        asked += 1;
        if asked > PIECES {
            return Ok(None);
        }
        budget.charge(1)?;
        stop.check()?;
        let [d, x, y] = seen(ahead, axes, curve.enclose_over(a, b));
        if x.mig() > allow || y.mig() > allow {
            continue;
        }
        let wide = [d, x, y]
            .iter()
            .map(|i| i.hi - i.lo)
            .fold(0.0_f64, f64::max);
        let m = 0.5 * (a + b);
        if (wide <= short || !(m > a && m < b)) && d.is_finite() {
            left.push(([a, b], [d.lo, d.hi]));
        } else if m > a && m < b {
            to_do.extend([[m, b], [a, m]]);
        } else {
            return Ok(None);
        }
    }
    let mut out = Vec::new();
    for near in left.chunk_by(|(p, _), (q, _)| p[1].to_bits() == q[0].to_bits()) {
        let (Some((first, _)), Some((last, _))) = (near.first(), near.last()) else {
            continue;
        };
        let over = [first[0], last[1]];
        let span = near
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |s, (_, d)| {
                [s[0].min(d[0]), s[1].max(d[1])]
            });
        let ends = [over[0] <= run.min(), over[1] >= run.max()];
        let ways = ways(ahead, axes, curve, near, budget, stop)?;
        out.push(Near {
            span,
            run: over,
            across: ways.across,
            ends,
            leaves: ways.leaves(ends, span[1], allow),
        });
    }
    Ok(Some(out))
}

/// How `curve` goes over the pieces `near`, one after another.
fn ways(
    ahead: &Ahead,
    [x, y]: [Vec3; 2],
    curve: &Curve,
    near: &[([f64; 2], [f64; 2])],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Ways, CurveError> {
    let (Some(([a, _], first)), Some(([_, b], last))) = (near.first(), near.last()) else {
        return Ok(Ways {
            across: false,
            along: 0,
            ahead: [f64::INFINITY; 2],
        });
    };
    // the way across the line the edge goes in the middle
    let goes = curve.jet::<1>(0.5 * (a + b), Approach::Above).d[0];
    let side = (x * goes.dot(x) + y * goes.dot(y)).map(Ivl::from);
    let (mut across, mut on, mut back) = (true, true, true);
    let mut far = [first[1], last[1]];
    for &([a, b], d) in near {
        budget.charge(1)?;
        stop.check()?;
        let goes = curve.enclose_jet_over(a, b).d[0];
        across &= goes.dot(side).lo > 0.0;
        let up = goes.dot(ahead.along.map(Ivl::from));
        on &= up.lo > 0.0;
        back &= up.hi < 0.0;
        // the side of the line it is on, in the very direction it goes across in
        let off = (curve.enclose_over(a, b) - ahead.known).dot(side);
        if off.lo <= 0.0 || off.lo.is_nan() {
            far[0] = far[0].max(d[1]);
        }
        if off.hi >= 0.0 || off.hi.is_nan() {
            far[1] = far[1].max(d[1]);
        }
    }
    Ok(Ways {
        across,
        along: i8::from(on) - i8::from(back),
        ahead: far,
    })
}

/// [`stretches`] of a straight edge: one at most, worked out from its origin and direction. All
/// of it is enclosed from the seam's start on, before anything is rounded to a point: a line
/// whose origin is far off has points that say nothing of how it lies beside the seam, and there
/// the enclosures are wide. `None` where they are not finite.
fn straight(
    ahead: &Ahead,
    axes: [Vec3; 2],
    line: &Line,
    run: &Extent1d,
    allow: f64,
) -> Option<Vec<Near>> {
    // from the edge's first end, and its way from there to its last, along the seam and square to
    // it both ways
    let [od, ox, oy] = seen(ahead, axes, line.origin().map(Ivl::from));
    let [wd, wx, wy] = seen_way(ahead, axes, line.direction());
    let long = Ivl::difference(run.max(), run.min());
    let first = Ivl::from(run.min());
    let [d, x, y] = [(od, wd), (ox, wx), (oy, wy)].map(|(o, way)| (o + way * first, way * long));
    if ![d, x, y]
        .iter()
        .all(|(p, go)| p.is_finite() && go.is_finite())
    {
        return None;
    }
    let zero = Ivl::from(0.0);
    // the part of it, from 0 to 1, that may be within the allowance
    let mut part = [0.0_f64, 1.0];
    let mut crosses = false;
    for (p, go) in [x, y] {
        if go.lo <= 0.0 && go.hi >= 0.0 {
            if p.hull(p + go).mig() > allow {
                return Some(Vec::new());
            }
            continue;
        }
        crosses = true;
        let [s, t] = [-allow, allow].map(|side| (Ivl::from(side) - p).div_ulp(go));
        let over = s.hull(t);
        part = [part[0].max(over.lo), part[1].min(over.hi)];
    }
    let [s, t] = part;
    if s > t {
        return Some(Vec::new());
    }
    let ends = [s <= 0.0, t >= 1.0];
    let at = |s: f64| run.min() + s * (run.max() - run.min());
    let reach = |s: f64, t: f64| d.0 + d.1 * Ivl::new(s, t);
    let span = reach(s, t);
    // where it crosses, in the direction square to the line it goes in
    let [gx, gy] = [x.1.mid(), y.1.mid()];
    let off = x.0.times_point(gx) + y.0.times_point(gy);
    let goes = x.1.times_point(gx) + y.1.times_point(gy);
    let across = crosses && goes.lo > 0.0;
    // the whole line where it does not go across
    let cross = (zero - off).div_ulp(goes);
    let ways = Ways {
        across,
        along: i8::from(d.1.lo > 0.0) - i8::from(d.1.hi < 0.0),
        ahead: [
            reach(0.0, cross.hi.clamp(0.0, 1.0)).hi,
            reach(cross.lo.clamp(0.0, 1.0), 1.0).hi,
        ],
    };
    Some(vec![Near {
        span: [span.lo, span.hi],
        run: [
            if ends[0] { run.min() } else { at(s) },
            if ends[1] { run.max() } else { at(t) },
        ],
        across,
        ends,
        leaves: ways.leaves(ends, span.hi, allow),
    }])
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_num::frame::{Frame, Sense};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const T: f64 = 1e-5;

    /// The line x = 0, y = 0, going up from the origin.
    fn up() -> Ahead {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Z).unwrap());
        Ahead::new(line, 0.0, Vec3::Z)
    }

    /// An edge at height 6 + t: x = t up to t = 0, then x = a t / (a + t) with a half the
    /// tolerance, up to t = `far`. It crosses the line at a slope of 1 and from there stays
    /// within a of it. Run `back`, from its far end.
    fn bent(far: f64, back: bool) -> (Curve, Extent1d) {
        let (a, h) = (0.5 * T, 100.0 * T);
        let mut points = vec![
            [-h, 0.0, 6.0 - h],
            [-0.5 * h, 0.0, 6.0 - 0.5 * h],
            [0.0, 0.0, 6.0],
        ];
        let mut weights = vec![1.0, 1.0, 1.0];
        // x w = t, z w = (6 + t)(1 + t / a), w = 1 + t / a
        for (xw, zw, w) in [
            (
                0.5 * far,
                6.0 + 0.5 * far * (1.0 + 6.0 / a),
                1.0 + 0.5 * far / a,
            ),
            (far, (6.0 + far) * (1.0 + far / a), 1.0 + far / a),
        ] {
            points.push([xw / w, 0.0, zw / w]);
            weights.push(w);
        }
        if back {
            points.reverse();
            weights.reverse();
        }
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
        let curve = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        (
            Curve::Nurbs(Arc::new(curve)),
            Extent1d::new(0.0, 2.0).unwrap(),
        )
    }

    fn found(curve: &Curve, run: &Extent1d) -> Vec<Near> {
        let mut budget = Budget::unlimited();
        stretches(&up(), curve, run, 2.0 * T, &mut budget, &Stop::new())
            .unwrap()
            .unwrap()
    }

    /// An edge that crosses at a slope of 1 and then runs beside the line may really cross 24.5
    /// tolerances on: the stretch holds that place, whichever way the edge runs. A straight one
    /// of the same slope is held to a few tolerances.
    #[test]
    fn an_edge_that_turns_beside_the_line_is_near_it_all_along() {
        for far in [100.0 * T, 40.0 * T] {
            for back in [false, true] {
                let (curve, run) = bent(far, back);
                // the shape is as described
                for s in [0.1, 0.5, 0.9] {
                    let p = curve.point(if back { 1.0 - s } else { 1.0 + s });
                    let t = p.z - 6.0;
                    assert!((p.x - 0.5 * T * t / (0.5 * T + t)).abs() < 1e-13);
                }
                let near = found(&curve, &run);
                assert_eq!(near.len(), 1, "{near:?}");
                let [lo, hi] = near[0].span;
                assert!(lo < 6.0 - 1.9 * T && lo > 6.0 - 4.0 * T, "{near:?}");
                assert!(hi >= 6.0 + far, "{near:?}");
                // it does not come clear of the line again
                assert!(!near[0].once(), "{near:?}");
            }
        }
        for back in [false, true] {
            let (a, b) = (Point3::new(-1.0, 0.0, 5.0), Point3::new(1.0, 0.0, 7.0));
            let (a, b) = if back { (b, a) } else { (a, b) };
            let line = Curve::Line(Line::through(a, b).unwrap());
            let near = found(&line, &Extent1d::new(0.0, 1.0).unwrap());
            assert_eq!(near.len(), 1);
            let [lo, hi] = near[0].span;
            assert!(
                near[0].once() && (lo - 6.0 + 2.0 * T).abs() < 1e-9,
                "{near:?}"
            );
            assert!((hi - 6.0 - 2.0 * T).abs() < 1e-9, "{near:?}");
        }
    }

    /// A circle through the line is near it at its crossings alone, each crossed once. A small
    /// one that touches it is near it there, and not said to cross; one that is near it over
    /// thousands of allowances is given up.
    #[test]
    fn a_circle_is_near_the_line_where_it_meets_it() {
        let circle = |x: f64, r: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 6.0), Vec3::Y, Vec3::X);
            let r = scx_num::units::Length::from_mm(r);
            Curve::Circle(scx_curve::Circle::new(f.unwrap(), r, Sense::Forward).unwrap())
        };
        let run = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let near = found(&circle(0.6, 1.0), &run);
        assert_eq!(near.len(), 2, "{near:?}");
        for (n, z) in near.iter().zip([[5.2, 6.8], [5.2, 6.8]]) {
            let [lo, hi] = n.span;
            assert!(n.once() && z.iter().any(|z| lo < *z && *z < hi && hi - lo < 10.0 * T));
        }
        for off in [0.0, -5e-6, 5e-6] {
            let near = found(&circle(0.01 + off, 0.01), &run);
            assert!(
                near.iter().all(|n| !n.once()) && !near.is_empty(),
                "{near:?}"
            );
            assert!(near[0].span[0] < 5.9996 && near[0].span[1] > 6.0004);
            let mut budget = Budget::unlimited();
            let big = circle(1.0 + off, 1.0);
            let got = stretches(&up(), &big, &run, 2.0 * T, &mut budget, &Stop::new());
            assert!(matches!(got, Ok(None)), "{got:?}");
        }
        assert!(found(&circle(1.1, 1.0), &run).is_empty());
    }

    /// A stop and a spent budget come back as they are, at every piece; an edge along the line
    /// is given up, not guessed at.
    #[test]
    fn a_stop_and_a_spent_budget_are_the_answer() {
        let (curve, run) = bent(100.0 * T, false);
        let mut budget = Budget::unlimited();
        stretches(&up(), &curve, &run, 2.0 * T, &mut budget, &Stop::new()).unwrap();
        let used = budget.used();
        assert!(used > 20);
        for limit in 0..used {
            let mut short = Budget::new(limit);
            let got = stretches(&up(), &curve, &run, 2.0 * T, &mut short, &Stop::new());
            assert!(matches!(got, Err(CurveError::Exhausted(_))), "{limit}");
        }
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::unlimited();
        let got = stretches(&up(), &curve, &run, 2.0 * T, &mut budget, &stop);
        assert!(matches!(got, Err(CurveError::Stopped)));
        // in the pass over the derivatives too
        let axes = square_to(Vec3::Z);
        let pieces = [([0.9, 1.1], [5.999, 6.001])];
        let got = ways(&up(), axes, &curve, &pieces, &mut budget, &stop);
        assert!(matches!(got, Err(CurveError::Stopped)));

        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ends = vec![[0.0, 0.0, 1.0], [0.0, 0.0, 9.0]];
        let along = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, ends, None).unwrap()));
        let run = Extent1d::new(0.0, 1.0).unwrap();
        let mut budget = Budget::unlimited();
        let got = stretches(&up(), &along, &run, 2.0 * T, &mut budget, &Stop::new());
        assert!(matches!(got, Ok(None)));
    }

    /// An edge that ends on the line meets it nowhere ahead of that end where it goes one way
    /// across it or back along it; not where it goes on along it, or comes back to it.
    #[test]
    fn an_edge_that_ends_on_the_line_leaves_it_or_not() {
        let edge = |points: [[f64; 3]; 3]| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let curve = NurbsCurve::new(knots, points.to_vec(), None).unwrap();
            Curve::Nurbs(Arc::new(curve))
        };
        let run = Extent1d::new(0.0, 1.0).unwrap();
        let leaves = |points: [[f64; 3]; 3]| {
            let mut back = points;
            back.reverse();
            let [a, b] = [(points, false), (back, true)].map(|(points, last)| {
                let near = found(&edge(points), &run);
                let at = near.iter().find(|n| n.ends[usize::from(last)]).unwrap();
                assert!(!at.once(), "{near:?}");
                at.leaves[usize::from(last)]
            });
            assert_eq!(a, b);
            a
        };
        let o = [0.0; 3];
        assert!(leaves([o, [0.5, 0.0, 0.0], [1.0, 0.0, 0.0]]));
        assert!(leaves([o, [0.5, 0.0, 0.2], [1.0, 0.0, 0.8]]));
        assert!(leaves([o, [0.0, 0.0, -50.0 * T], [0.0, 0.0, -100.0 * T]]));
        assert!(!leaves([o, [0.0, 0.0, 50.0 * T], [0.0, 0.0, 100.0 * T]]));
        // it goes off by half the tolerance and crosses the line at 60 tolerances up
        assert!(!leaves([o, [T, 0.0, 50.0 * T], [-T, 0.0, 100.0 * T]]));
        // it goes one way across from half a tolerance on this side, and crosses, or passes the
        // line by a tenth, 20 up; from the far side, or within the allowance, it does not
        let slant = |x: f64, y: f64, z: f64| {
            let p = |s: f64| [(x - 5.0 * s) * T, y * T, z * s * T];
            leaves([p(0.0), p(0.5), p(1.0)])
        };
        assert!(!slant(0.5, 0.0, 200.0) && !slant(0.5, 0.1, 200.0));
        assert!(slant(-0.5, 0.0, 200.0) && slant(0.5, 0.0, 5.0));
        // it goes back, from 10 tolerances ahead or from the start, beside the line
        let back = |z: f64| leaves([z, z - 50.0, z - 100.0].map(|z| [0.5 * T, 0.0, z * T]));
        assert!(!back(10.0) && back(0.0));
    }

    /// One line written with its origin beside the seam and with one 2^39 away. It is 2^-20 off
    /// the seam where its run begins and crosses it 4.07 tolerances up, past the allowance. Its
    /// far form's points are rounded onto the seam: the point it begins at reads as the seam's
    /// very start. Neither form is excused, whichever way it runs.
    #[test]
    fn a_straight_edge_is_read_before_it_is_rounded() {
        let long = scx_num::fmath::powi(2.0, -9);
        let a = scx_num::fmath::powi(2.0, 39) + scx_num::fmath::powi(2.0, -13);
        let far = Point3::new(
            3.0 * scx_num::fmath::powi(2.0, 32) + scx_num::fmath::powi(2.0, -18),
            0.0,
            -a,
        );
        let near = Point3::new(scx_num::fmath::powi(2.0, -20), 0.0, 0.0);
        let way = Vec3::new(-3.0 / 128.0, 0.0, 1.0);
        assert_eq!(Line::new(far, way).unwrap().point(a), Point3::ORIGIN);
        for (origin, from) in [(near, 0.0), (far, a)] {
            for back in [false, true] {
                let (way, run) = if back {
                    (way * -1.0, [-from - long, -from])
                } else {
                    (way, [from, from + long])
                };
                let line = Curve::Line(Line::new(origin, way).unwrap());
                let got = found(&line, &Extent1d::new(run[0], run[1]).unwrap());
                assert_eq!(got.len(), 1);
                assert!(got[0].ends[usize::from(back)], "{got:?}");
                assert_eq!(got[0].leaves, [false; 2], "{got:?}");
                let crosses = 1.0 / 24576.0;
                assert!(
                    got[0].span[0] <= 0.0 && got[0].span[1] >= crosses,
                    "{got:?}"
                );
            }
        }
        // the local form from a thousandth of the tolerance on this side, or from the far side, is excused
        for x in [1e-3 * T, -0.5 * T] {
            let line = Curve::Line(Line::new(Point3::new(x, 0.0, 0.0), way).unwrap());
            let got = found(&line, &Extent1d::new(0.0, long).unwrap());
            assert_eq!(got[0].leaves, [true, false], "{got:?}");
        }
    }
}
