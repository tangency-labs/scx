// Written for solidcorex. Apache-2.0.
//! Two faces that part slowly from an edge they share (row `PF13385`).
//!
//! A wall that leaves the plane of a flat face at their common edge by a part of the allowance `a` a
//! millimetre stays within `a` of it for a while, and the tracer rightly says so: a shared piece. The
//! coincident rule (module doc, "Coincident surfaces") then scores the plane's own rims, which run in
//! that piece far from the wall's rims, and reads two faces laid on each other. They are the two
//! sides of a shallow wedge that opens from its edge: no crossing.
//!
//! **What is proved.** The face `F` lies on a plane, and the wall `W` is a polynomial net swept
//! along the shared edge, a line of direction `t`: all its points along `t` have one place `(s, h)`, `h`
//! their height off the plane and `s` their place in it across `t`. So `W` is one spline `(s, h)(u)`,
//! and `F` lies over `[s0, s1]`, the reach of its rims. A place of `W` within `a` of `F` is in a span of
//! `u` whose control points' hull meets both `[s0, s1]` and `|h| <= a`. For each run of such spans, one
//! after the other (through a closed net's cut):
//! 1. `s` only grows or only falls over the run but for a reversal `ds`: with `S` the running maximum of
//!    the control points' places in the run's order, `ds` is the most any of them is short of its own `S`.
//!    The spline on `S` only grows (a spline changes direction no more often than its control
//!    polygon), and `s` is nowhere above it nor more than `ds` below;
//! 2. `f`, one of `h` and `-h`, first grows and then falls but for a reversal `df`, read in the same way
//!    from either end up to the highest control point: with `E` the spline on those maxima, `f <= E <= f +
//!    df`. So `E <= a + df` is at most a stretch at each end of a part, `E` is nowhere less than at the nearer end,
//!    and every place with `f <= a` is in one of the two stretches;
//! 3. each end of the part over `[s0 - ds, s1 + ds]`, which holds all of the run over `F`, has `f > a + df`, or
//!    it is the shared edge, which runs along all of `F` there, and has `f >= -a + df`. The ends are read
//!    outside that part: the last place read before it and the first one after it, however far apart the places
//!    of two neighbouring parameters are;
//! 4. between two shared edges, `f > r + df` at a place of `W` over `F` itself, `r` the body's resolution.
//!
//! The allowance `a` is `r` and what the rims' records add to it, so `a >= r`. From one shared edge 3 asks
//! for a place past `a` at the other end: a place of the two within `a` of each other lies between the edge and
//! the place where the faces have parted by `a + df` for good. Between two shared edges the faces are the two sides
//! of a lens, and may be within `a` of each other all over it where the edges' records are wide. By 4 it is
//! thicker than the resolution: the places read outside `F` for 3 don't count for it. Either way `W` is nowhere more than `a` on the far side of the plane.
//! `ds` and `df` are of the whole run, not of a step: many steps back, each under the rounding, are a
//! return. Both are held under the rounding of one place, and that rounding is taken off 3 and 4 as
//! well. Faces that stay within `a` of each other to an end that is no shared edge (a fin of no thickness)
//! fail 3, two between shared edges that are nowhere farther apart than `r` fail 4, and a wall that
//! crosses the plane beside the edge and goes on past `a` fails 2 or 3: both are scored as before. A
//! crossing the tracer gives as a curve is scored either way.
//!
//! Two spans of a run that don't meet at their knot or cut to the rounding are declined.
//!
//! The answer reads the whole net and the rims, not the boxes the tracer was asked over: those follow
//! a closed net's cut.
//!
//! perf: asked only for a pair that shares an edge and a piece the coincident rule would score: for each
//! straight shared edge a pass over the net, one over the plane's rims and a spline rim's points, and up to 64
//! points of the spline an end, each paid as the square of its order. Paid and stopped by blocks.

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::{Bound, Halt};

/// The rounding of a place read off the net, as a share of the farthest coordinate: a dozen products
/// and sums.
const ROUNDINGS: f64 = 64.0 * f64::EPSILON;

/// The same of a point of a spline, for each degree of it: a product and a sum a step.
const STEP_ROUNDINGS: f64 = 8.0 * f64::EPSILON;

/// The roundings between a place read and the faces: the plane's own, the net's, the sweep's and the
/// spline's.
const READS: f64 = 4.0;

/// How many places are read between two asks of the stop.
const BLOCK: usize = 1024;

/// Halvings to a place across the plane: past the 52 bits of a parameter.
const HALVINGS: u64 = 64;

/// The axes a face is read in: its plane's normal, the shared edge's direction, and the one across it.
struct Axes {
    at: Point3,
    n: Vec3,
    t: Vec3,
    s: Vec3,
    /// The rounding of a coordinate along any.
    fine: f64,
}

/// Which side of a line a place is read on, in the order of the run.
#[derive(Clone, Copy)]
enum Side {
    Before,
    After,
}

/// The wall as one spline, `(s, h)`, and whether its two ends are one place.
struct Swept {
    line: NurbsCurve<3>,
    closed: bool,
}

/// Whether the wall on `wall` and the face on `plane` with the rims `rims` are within `allowed[0]` of
/// each other only beside the edges `shared` that they part from, by more than the resolution `allowed[1]`
/// (module doc).
fn only_part(
    wall: &NurbsSurface<3>,
    (plane, rims): (&Plane, &[Bound<'_>]),
    shared: &[EdgeId],
    allowed: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    if wall.weights().is_some() {
        return Ok(false);
    }
    let mut edges: Vec<[Point3; 2]> = Vec::new();
    for r in rims {
        pay(shared.len() as u64, budget, stop)?;
        if shared.contains(&r.edge) {
            edges.extend(ends(r));
        }
    }
    // The proof holds from whichever edge it is made: the answer is the same for every order of them.
    for first in &edges {
        if parts_along(first, wall, (plane, rims), &edges, allowed, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`only_part`] for a wall swept along the edge `first`, one of the shared `edges`.
fn parts_along(
    first: &[Point3; 2],
    wall: &NurbsSurface<3>,
    (plane, rims): (&Plane, &[Bound<'_>]),
    edges: &[[Point3; 2]],
    [allowed, thin]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let at = plane.frame().origin();
    let ends = [first[0].x, first[0].y, first[0].z, at.x, at.y, at.z];
    let far = farthest(wall.points().points(), budget, stop)?;
    let far = ends.iter().fold(far, |m, x| m.max(x.abs()));
    let degree = [ParamAxis::U, ParamAxis::V].map(|axis| wall.knot_vector(axis).degree());
    let degree = u32::try_from(degree[0].max(degree[1])).unwrap_or(u32::MAX);
    let share = ROUNDINGS + STEP_ROUNDINGS * f64::from(degree);
    let n = plane.frame().z().as_vec();
    let Some(t) = (first[1] - first[0]).normalized() else {
        return Ok(false);
    };
    let ax = Axes {
        at,
        n,
        t: *t,
        s: n.cross(*t),
        fine: share * far.max(allowed),
    };
    // so far out the roundings are a part of the allowance that says nothing
    if ax.fine.is_nan() || 8.0 * ax.fine >= allowed {
        return Ok(false);
    }
    let Some([[s0, s1], [t0, t1]]) = reach(rims, &ax, budget, stop)? else {
        return Ok(false);
    };
    // which side of the face is a shared edge from end to end
    let mut kept = [false; 2];
    for &[p, q] in edges {
        pay(1, budget, stop)?;
        let along = [p, q].map(|p| (p - ax.at).dot(ax.t));
        let whole =
            along[0].min(along[1]) <= t0 + allowed && t1 - allowed <= along[0].max(along[1]);
        for (kept, side) in kept.iter_mut().zip([s0, s1]) {
            *kept |= whole
                && [p, q]
                    .iter()
                    .all(|&p| ((p - ax.at).dot(ax.s) - side).abs() <= allowed);
        }
    }
    if kept == [false; 2] {
        return Ok(false);
    }
    let Some(swept) = Swept::of(wall, &ax, budget, stop)? else {
        return Ok(false);
    };
    let Some(runs) = swept.near([s0, s1], allowed + READS * ax.fine, budget, stop)? else {
        return Ok(false);
    };
    for run in &runs {
        if !swept.parts(
            run,
            [s0, s1],
            kept,
            ([allowed, thin], ax.fine),
            budget,
            stop,
        )? {
            return Ok(false);
        }
    }
    Ok(!runs.is_empty())
}

/// Charges `units` before the work they stand for, and asks the stop.
fn pay(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(units).map_err(|_| Halt::Exhausted)
}

/// Whether `all` holds of the places up to `count`, a block at a time, each place paid as `unit`.
fn blocks(
    count: usize,
    unit: u64,
    budget: &mut Budget,
    stop: &Stop,
    mut all: impl FnMut(core::ops::Range<usize>) -> bool,
) -> Result<bool, Halt> {
    for from in (0..count).step_by(BLOCK) {
        let to = count.min(from + BLOCK);
        pay((to - from) as u64 * unit, budget, stop)?;
        if !all(from..to) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The farthest coordinate of `points`.
fn farthest(points: &[[f64; 3]], budget: &mut Budget, stop: &Stop) -> Result<f64, Halt> {
    let mut far = 0.0_f64;
    blocks(points.len(), 1, budget, stop, |at| {
        for x in points.get(at).into_iter().flatten().flatten() {
            far = far.max(x.abs());
        }
        true
    })?;
    Ok(far)
}

/// How far `values`, `count` of them one after the other, fall below the most of those before them, 0 where they
/// only grow; and where the first of the highest is.
fn short_of_most(
    values: impl Iterator<Item = f64>,
    count: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, usize), Halt> {
    let (mut most, mut short, mut top) = (f64::NEG_INFINITY, 0.0_f64, 0);
    for (k, x) in values.enumerate() {
        if k % BLOCK == 0 {
            pay(count.saturating_sub(k).min(BLOCK) as u64, budget, stop)?;
        }
        if x > most {
            (most, top) = (x, k);
        }
        // one that is no number is short by any length
        let by = most - x;
        short = short.max(if by.is_nan() { f64::INFINITY } else { by });
    }
    Ok((short, top))
}

/// The two ends of a straight rim.
fn ends(r: &Bound<'_>) -> Option<[Point3; 2]> {
    matches!(r.curve, Curve::Line(_))
        .then(|| [r.over.min(), r.over.max()].map(|t| r.curve.point(t)))
}

/// What the rims reach across the shared edge and along it: a straight one's ends, another's box, and no
/// farther than the control points of a spline of positive weights that the rim runs inside the knots of.
fn reach(
    rims: &[Bound<'_>],
    ax: &Axes,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[[f64; 2]; 2]>, Halt> {
    const NONE: [[f64; 2]; 2] = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    let mut out = NONE;
    let grow = |reach: &mut [[f64; 2]; 2], p: Point3| {
        for ([lo, hi], along) in reach.iter_mut().zip([ax.s, ax.t]) {
            let x = (p - ax.at).dot(along);
            // one that is no number leaves no finite reach
            if x.is_finite() {
                (*lo, *hi) = (lo.min(x), hi.max(x));
            } else {
                (*lo, *hi) = (f64::NEG_INFINITY, f64::INFINITY);
            }
        }
    };
    for r in rims {
        pay(1, budget, stop)?;
        let mut read = NONE;
        if let Some(ends) = ends(r) {
            for p in ends {
                grow(&mut read, p);
            }
        } else {
            let [x, y, z] = &r.bx;
            for k in 0..8 {
                let of = |i: &scx_num::interval::Ivl, bit: usize| {
                    if k & bit == 0 { i.lo } else { i.hi }
                };
                grow(&mut read, Point3::new(of(x, 1), of(y, 2), of(z, 4)));
            }
        }
        // past its knots a spline goes on out of its control points' hull
        if let Curve::Nurbs(n) = r.curve
            && let (p, count) = (n.degree(), n.points().len())
            && let (Some(a), Some(b)) = (n.knots().get(p), n.knots().get(count))
            && *a <= r.over.min()
            && r.over.max() <= *b
            && match n.weights() {
                None => true,
                Some(w) => blocks(w.len(), 1, budget, stop, |at| {
                    w.get(at).is_some_and(|w| w.iter().all(|w| *w > 0.0))
                })?,
            }
        {
            let mut poles = NONE;
            blocks(n.points().len(), 1, budget, stop, |at| {
                for &p in n.points().get(at).into_iter().flatten() {
                    grow(&mut poles, Point3::from(p));
                }
                true
            })?;
            for (x, y) in read.iter_mut().zip(poles) {
                *x = [x[0].max(y[0]), x[1].min(y[1])];
            }
        }
        for ([lo, hi], x) in out.iter_mut().zip(read) {
            (*lo, *hi) = (lo.min(x[0]), hi.max(x[1]));
        }
    }
    let [[s0, s1], [t0, t1]] = out;
    let read = out.iter().flatten().all(|x| x.is_finite()) && s0 < s1 && t0 < t1;
    Ok(read.then_some(out))
}

impl Swept {
    /// The wall `n` as a spline across `t`, where it is swept along it: `None` where its places along `t`
    /// differ by more than the rounding.
    fn of(
        n: &NurbsSurface<3>,
        ax: &Axes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Halt> {
        let net = n.points();
        let count = |axis| n.knot_vector(axis).point_count();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (many, other) = match axis {
                ParamAxis::U => (count(ParamAxis::U), count(ParamAxis::V)),
                ParamAxis::V => (count(ParamAxis::V), count(ParamAxis::U)),
            };
            let place = |i: usize, j: usize| {
                let p = match axis {
                    ParamAxis::U => net.get(i, j),
                    ParamAxis::V => net.get(j, i),
                };
                p.map(|&p| {
                    let d = Point3::from(p) - ax.at;
                    [d.dot(ax.s), d.dot(ax.n), 0.0]
                })
            };
            let mut points = Vec::new();
            for i in 0..many {
                let mut first = None;
                let same = blocks(other, 1, budget, stop, |at| {
                    let mut at = at;
                    at.all(|j| {
                        let Some(p) = place(i, j) else {
                            return false;
                        };
                        let first = first.get_or_insert(p);
                        (p.iter().zip(first.iter())).all(|(x, y)| (x - y).abs() <= ax.fine)
                    })
                })?;
                match first.filter(|_| same) {
                    Some(p) => points.push(p),
                    None => break,
                }
            }
            if points.len() < many {
                continue;
            }
            let closed = matches!((points.first(), points.last()), (Some(a), Some(b))
                if a.iter().zip(b).all(|(x, y)| (x - y).abs() <= ax.fine));
            let knots: &KnotVector = n.knot_vector(axis);
            // the knots and the points copied and read once more
            pay(2 * (2 * many + knots.degree()) as u64, budget, stop)?;
            return Ok(NurbsCurve::new(knots.clone(), points, None)
                .ok()
                .map(|line| Self { line, closed }));
        }
        Ok(None)
    }

    /// The runs of spans whose control points' hull meets both `over` and the heights to `reach`, each in
    /// order; one through the cut of a closed spline ends with its first spans. `None` where every span
    /// is one: there is no place to start.
    fn near(
        &self,
        [s0, s1]: [f64; 2],
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Vec<usize>>>, Halt> {
        let (p, knots, points) = (self.line.degree(), self.line.knots(), self.line.points());
        let mut runs: Vec<Vec<usize>> = Vec::new();
        let (mut first, mut last, mut open) = (None, None, false);
        for k in p..points.len() {
            pay(p as u64 + 1, budget, stop)?;
            let long = matches!((knots.get(k), knots.get(k + 1)), (Some(a), Some(b)) if a < b);
            if !long {
                continue;
            }
            let Some(hull) = points.get(k - p..=k) else {
                return Ok(None);
            };
            let of = |c: usize| {
                hull.iter()
                    .filter_map(|q| q.get(c))
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
                        [a.min(*x), b.max(*x)]
                    })
            };
            let ([a, b], [low, high]) = (of(0), of(1));
            let meets = a <= s1 + reach && s0 - reach <= b && low <= reach && -reach <= high;
            first = first.or(Some(meets));
            last = Some(meets);
            match runs.last_mut().filter(|_| open) {
                Some(run) if meets => run.push(k),
                None if meets => runs.push(vec![k]),
                _ => {}
            }
            open = meets;
        }
        if self.closed && first == Some(true) && last == Some(true) {
            if runs.len() == 1 {
                return Ok(None);
            }
            let head = runs.remove(0);
            if let Some(tail) = runs.last_mut() {
                tail.extend(head);
            }
        }
        Ok(Some(runs))
    }

    /// Whether the spline over the spans `run` meets 1 to 4 of the module doc.
    fn parts(
        &self,
        run: &[usize],
        [s0, s1]: [f64; 2],
        kept: [bool; 2],
        ([allowed, thin], fine): ([f64; 2], f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let (p, points) = (self.line.degree(), self.line.points());
        // the control points of the run, those of the spans before a cut and then those after it
        let mut control: Vec<[f64; 2]> = Vec::new();
        let mut before: Option<usize> = None;
        for &k in run {
            pay(p as u64 + 1, budget, stop)?;
            let from = match before {
                Some(j) if j < k => j + 1,
                _ => k - p,
            };
            control.extend(
                points
                    .get(from..=k)
                    .into_iter()
                    .flatten()
                    .map(|q| [q[0], q[1]]),
            );
            before = Some(k);
        }
        let count = control.len();
        let read = |c: usize, sign: f64| {
            (control.iter()).map(move |q| sign * q.get(c).copied().unwrap_or(f64::NAN))
        };
        let mut way = None;
        for up in [1.0, -1.0] {
            let (back, _) = short_of_most(read(0, up), count, budget, stop)?;
            if way.is_none() && back <= fine {
                way = Some((up, back));
            }
        }
        let Some((up, back)) = way else {
            return Ok(false);
        };
        // where the run crosses the face's two sides, or lines so far out that all of it over the face is
        // between the two; the nearer end where it doesn't reach one
        let (low, high) = if up > 0.0 { (s0, s1) } else { (-s1, -s0) };
        let kept = if up > 0.0 { kept } else { [kept[1], kept[0]] };
        let out = back + READS * fine;
        let gap = READS * fine;
        let enters = |s: f64| up * s >= low - out;
        let leaves = |s: f64| up * s >= high + out;
        let from = self.across(run, enters, (Side::Before, gap), budget, stop)?;
        let to = self.across(run, leaves, (Side::After, gap), budget, stop)?;
        let on = |[s, _]: [f64; 2], side: f64| (up * s - side).abs() <= allowed;
        let (Some(from), Some(to)) = (from, to) else {
            return Ok(false);
        };
        let kept = [kept[0] && on(from, low), kept[1] && on(to, high)];
        // over the face itself: what is read past its sides says nothing of a thickness inside
        let between = |[s, _]: [f64; 2]| low + out < up * s && up * s + out < high;
        let lens = kept == [true, true];
        let mut inner: Vec<[f64; 2]> = Vec::new();
        for &k in run {
            pay(2 * self.point_work(), budget, stop)?;
            let knots = self.line.knots();
            let (Some(a), Some(b)) = (knots.get(k), knots.get(k + 1)) else {
                return Ok(false);
            };
            inner.extend(
                ([*a, 0.5 * (a + b)].map(|u| self.at(u)).into_iter()).filter(|&x| between(x)),
            );
        }
        for side in [1.0, -1.0] {
            let f = || read(1, side);
            let (_, top) = short_of_most(f(), count, budget, stop)?;
            let (rise, _) = short_of_most(f().take(top + 1), top + 1, budget, stop)?;
            let (fall, _) = short_of_most(f().skip(top).rev(), count - top, budget, stop)?;
            let back = rise.max(fall);
            let off = back + READS * fine;
            let end = |[_, h]: [f64; 2], kept: bool| {
                let f = side * h;
                f > allowed + off || (kept && f >= off - allowed)
            };
            pay(inner.len() as u64, budget, stop)?;
            if back <= fine
                && end(from, kept[0])
                && end(to, kept[1])
                && (!lens || inner.iter().any(|x| side * x[1] > thin + off))
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// What a point of the spline costs: the square of its order.
    fn point_work(&self) -> u64 {
        let order = self.line.degree() as u64 + 1;
        order * order
    }

    /// The place `(s, h)` at `u`.
    fn at(&self, u: f64) -> [f64; 2] {
        self.line
            .point(u, Approach::Above)
            .map_or([f64::NAN; 2], |[s, h, _]| [s, h])
    }

    /// The place of the run beside the one where `past` begins to hold of `s`, on the side `side` of it: the
    /// last read where it doesn't hold, or the first read where it does. The run's last place where it never
    /// holds, its first where it does from the start. The two sides may be far apart where a span
    /// is a few parameters wide, and what lies between them belongs to neither, so the caller takes the
    /// side that leaves it in the part it reads.
    ///
    /// `None` where two spans one after the other don't meet within `gap` at their knot or cut.
    fn across(
        &self,
        run: &[usize],
        past: impl Fn(f64) -> bool,
        (side, gap): (Side, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[f64; 2]>, Halt> {
        let knots = self.line.knots();
        let below = |u: f64| {
            (self.line.point(u, Approach::Below).ok()).map_or([f64::NAN; 2], |q| [q[0], q[1]])
        };
        let of = |before: [f64; 2], after: [f64; 2]| match side {
            Side::Before => before,
            Side::After => after,
        };
        let mut last: Option<[f64; 2]> = None;
        for &k in run {
            pay(2 * self.point_work(), budget, stop)?;
            let (Some(&(mut a)), Some(&(mut b))) = (knots.get(k), knots.get(k + 1)) else {
                return Ok(None);
            };
            let (mut before, mut after) = (self.at(a), below(b));
            if !before.iter().chain(&after).all(|x| x.is_finite()) {
                return Ok(None);
            }
            if let Some(end) = last
                && !(end.iter().zip(&before)).all(|(x, y)| (x - y).abs() <= gap)
            {
                return Ok(None);
            }
            if past(before[0]) {
                return Ok(Some(of(last.unwrap_or(before), before)));
            }
            last = Some(after);
            if !past(after[0]) {
                continue;
            }
            for _ in 0..HALVINGS {
                let mid = 0.5 * (a + b);
                if mid <= a || b <= mid {
                    break;
                }
                pay(self.point_work(), budget, stop)?;
                let at = self.at(mid);
                if !at.iter().all(|x| x.is_finite()) {
                    return Ok(None);
                }
                if past(at[0]) {
                    (b, after) = (mid, at);
                } else {
                    (a, before) = (mid, at);
                }
            }
            return Ok(Some(of(before, after)));
        }
        Ok(last)
    }
}

/// The plane of the face on `s`: its own, or for a net the one through its corners where every control
/// point lies on it to the rounding.
fn plane_of(s: &Surface, budget: &mut Budget, stop: &Stop) -> Result<Option<Plane>, Halt> {
    let n = match s {
        Surface::Plane(p) => return Ok(Some(*p)),
        Surface::Nurbs(n) if core::ptr::eq(n.as_ref(), n.formula()) => n.as_ref(),
        _ => return Ok(None),
    };
    let net = n.points();
    let row = |points: Option<&[[f64; 3]]>| {
        points.map(|r| [r.first(), r.last()].map(|p| p.copied().map(Point3::from)))
    };
    let (Some([Some(a), Some(b)]), Some([Some(c), Some(d)])) =
        (row(net.rows().next()), row(net.rows().next_back()))
    else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(a, (d - a).cross(c - b), d - a) else {
        return Ok(None);
    };
    let far = farthest(net.points(), budget, stop)?;
    let normal = frame.z().as_vec();
    let flat = blocks(net.points().len(), 1, budget, stop, |at| {
        (net.points().get(at).into_iter().flatten())
            .all(|&p| (Point3::from(p) - a).dot(normal).abs() <= ROUNDINGS * far)
    })?;
    Ok(flat.then(|| Plane::new(frame)))
}

/// [`only_part`] of the two faces on `s` with the rims `rims`, whichever of them is the wall; `allowed` the
/// pair's allowance and the resolution.
pub(super) fn faces_only_part(
    s: [&Surface; 2],
    rims: [&[Bound<'_>]; 2],
    shared: &[EdgeId],
    allowed: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let [a, b] = s;
    let [ra, rb] = rims;
    let planes = (plane_of(a, budget, stop)?, plane_of(b, budget, stop)?);
    let (wall, plane, rims) = match (&planes, a, b) {
        ((None, Some(p)), Surface::Nurbs(n), _) => (n, p, rb),
        ((Some(p), None), _, Surface::Nurbs(n)) => (n, p, ra),
        _ => return Ok(false),
    };
    if !core::ptr::eq(wall.as_ref(), wall.formula()) {
        return Ok(false);
    }
    only_part(wall, (plane, rims), shared, allowed, budget, stop)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::cast_precision_loss)]
mod tests {
    use scx_brep::{Draft, EdgeGeom, EdgeShape, VertexRecord};
    use scx_curve::Line;
    use scx_num::extent1d::Extent1d;
    use scx_num::interval::Ivl;
    use scx_nurbs_surface::Net;

    use super::*;

    const ALLOWED: f64 = 1e-5;

    /// `[s, h, t]` as it is, or turned by the matrix with the rows `(2, -1, 2) / 3`, `(2, 2, -1) / 3` and
    /// `(-1, 2, 2) / 3`.
    fn placed([s, h, t]: [f64; 3], turned: bool) -> [f64; 3] {
        if turned {
            [
                (2.0 * s - h + 2.0 * t) / 3.0,
                (2.0 * s + 2.0 * h - t) / 3.0,
                (-s + 2.0 * h + 2.0 * t) / 3.0,
            ]
        } else {
            [s, h, t]
        }
    }

    /// A closed wall on the control points `poles`, `(s, h)`, of degree 2, 10 long, cut after the pole `cut`;
    /// `back` runs it the other way round, `swap` has it across `u`.
    fn wall(poles: &[[f64; 2]], cut: usize, [back, swap, turned]: [bool; 3]) -> Surface {
        let n = poles.len();
        let pole = |k: usize| {
            let k = (k + cut) % n;
            poles[if back { n - 1 - k } else { k }]
        };
        let ([a, b], [c, d]) = (pole(0), pole(1));
        let seam = [0.5 * (a + c), 0.5 * (b + d)];
        let section: Vec<[f64; 2]> = ([seam].into_iter())
            .chain((1..=n).map(pole))
            .chain([seam])
            .collect();
        let around: Vec<f64> = ([0.0; 2].into_iter())
            .chain((0..=n).map(|k| k as f64))
            .chain([n as f64; 2])
            .collect();
        let long = [0.0, 0.0, 1.0, 1.0].to_vec();
        let at = |[s, h]: [f64; 2], t: f64| placed([s, h, t], turned);
        let ends = [-2.0, 8.0];
        let (u, v, net) = if swap {
            let points = (ends.iter())
                .flat_map(|&t| section.iter().map(move |&p| at(p, t)))
                .collect();
            ((1, long), (2, around), Net::new(2, section.len(), points))
        } else {
            let points = (section.iter())
                .flat_map(|&p| ends.map(|t| at(p, t)))
                .collect();
            ((2, around), (1, long), Net::new(section.len(), 2, points))
        };
        let knots = |(p, k): (usize, Vec<f64>)| KnotVector::new(p, k).unwrap();
        NurbsSurface::new(knots(u), knots(v), net.unwrap(), None)
            .unwrap()
            .into()
    }

    /// The face `h = 0` over `s` and `t` from 0 to 3, `net` of it a net. Its sides `s[0]` and `s[1]` are
    /// shared as `kept` says.
    struct Asked {
        s: [f64; 2],
        kept: [bool; 2],
        net: bool,
        /// How far along `t` the shared sides go.
        long: f64,
        /// The pair's allowance; the resolution is [`ALLOWED`].
        allowed: f64,
    }

    impl Asked {
        fn only_part(
            &self,
            wall: &Surface,
            turned: bool,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, Halt> {
            let [s0, s1] = self.s;
            let place = |s: f64, t: f64| placed([s, 0.0, t], turned);
            let corners = [
                [place(s0, 0.0), place(s0, self.long)],
                [place(s0, 3.0), place(s1, 3.0)],
                [place(s1, self.long), place(s1, 0.0)],
                [place(s1, 0.0), place(s0, 0.0)],
            ];
            let mut d = Draft::new();
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let lines = corners.map(|[a, b]| {
                let (a, b) = (Point3::from(a), Point3::from(b));
                (Curve::Line(Line::new(a, b - a).unwrap()), a, b)
            });
            let ids: Vec<EdgeId> = (lines.iter())
                .map(|(curve, a, b)| {
                    let ends = [a, b].map(|p| d.add_vertex(VertexRecord::new(*p)).unwrap());
                    let shape = EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: over,
                    };
                    d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
                })
                .collect();
            let rims: Vec<Bound<'_>> = (lines.iter().zip(&ids))
                .map(|((curve, ..), &edge)| Bound {
                    edge,
                    curve,
                    over,
                    bx: [Ivl::new(-1e3, 1e3); 3],
                    uv: None,
                })
                .collect();
            let shared: Vec<EdgeId> = ([0, 2].into_iter().zip(self.kept))
                .filter_map(|(k, kept)| kept.then_some(ids[k]))
                .collect();
            let [o, x, y] =
                [(0.0, 0.0), (5.0, 0.0), (0.0, 5.0)].map(|(s, t)| Point3::from(place(s, t)));
            let flat: Surface = if self.net {
                let points = [(-9.0, -9.0), (-9.0, 9.0), (9.0, -9.0), (9.0, 9.0)]
                    .map(|(s, t)| place(s, t))
                    .to_vec();
                let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None)
                    .unwrap()
                    .into()
            } else {
                let frame = Frame::new(o, (x - o).cross(y - o), x - o).unwrap();
                Surface::Plane(Plane::new(frame))
            };
            let allowed = [self.allowed, ALLOWED];
            let forth =
                faces_only_part([wall, &flat], [&[], &rims], &shared, allowed, budget, stop)?;
            let back =
                faces_only_part([&flat, wall], [&rims, &[]], &shared, allowed, budget, stop)?;
            assert_eq!(forth, back, "the order of the faces");
            Ok(forth)
        }
    }

    /// The wall's section: flat at `h = 0` to `s = 0`, off by half of `e` at `s = 2` and by `e` at 4, then away
    /// to `h = far / 2` at 6, and closed far below.
    fn section(e: f64, far: f64) -> Vec<[f64; 2]> {
        vec![
            [-5.0, 0.0],
            [-3.0, 0.0],
            [-1.0, 0.0],
            [1.0, 0.0],
            [3.0, e],
            [5.0, e],
            [7.0, far],
            [7.0, -30.0],
            [-9.0, -30.0],
            [-9.0, -9.0],
        ]
    }

    /// The answer, the same for every cut, way round, axis, place and kind of the flat face.
    fn told(poles: &[[f64; 2]], asked: &Asked) -> bool {
        let mut all = Vec::new();
        for cut in 0..poles.len() {
            for k in 0..8 {
                let how = [k & 1 == 1, k & 2 == 2, k & 4 == 4];
                for net in [false, true] {
                    let asked = Asked { net, ..*asked };
                    let w = wall(poles, cut, how);
                    let got = asked.only_part(&w, how[2], &mut Budget::unlimited(), &Stop::new());
                    all.push(((cut, how, net), got.ok().unwrap()));
                }
            }
        }
        let first = all[0].1;
        let other: Vec<_> = all.iter().filter(|x| x.1 != first).collect();
        assert!(other.is_empty(), "{first} but for {other:?}");
        first
    }

    fn from_edge(s: [f64; 2]) -> Asked {
        Asked {
            s,
            kept: [true, false],
            net: false,
            long: 3.0,
            allowed: ALLOWED,
        }
    }

    #[test]
    fn a_wedge_that_opens_past_the_allowance_only_parts() {
        for e in [1.1e-5_f64, -1.1e-5, 3e-5] {
            // it goes on away from the face, or comes back through its plane past the face
            for far in [e.signum(), -e.signum()] {
                assert!(told(&section(e, far), &from_edge([2.0, 4.0])), "{e} {far}");
            }
        }
        // from the edge at 0 on, and from one to the other of a lens
        assert!(told(&section(1.1e-5, -1.0), &from_edge([0.0, 4.0])));
        let lens = Asked {
            kept: [true, true],
            ..from_edge([2.0, 4.009_380_7])
        };
        assert!(told(&section(1.1e-5, -1.0), &lens));
    }

    /// The records of its edges may widen the allowance past a lens's height: the resolution tells a lens
    /// from two faces laid on each other.
    #[test]
    fn a_lens_thicker_than_the_resolution_parts_within_a_wider_allowance() {
        let asked = |kept| Asked {
            kept,
            allowed: 1.2e-5,
            ..from_edge([2.0, 4.009_380_7])
        };
        assert!(told(&section(1.1e-5, -1.0), &asked([true, true])));
        assert!(!told(&section(9.9e-6, -1.0), &asked([true, true])));
        assert!(!told(&section(1.1e-5, -1.0), &asked([true, false])));
    }

    #[test]
    fn a_fin_that_stays_within_the_allowance_does_not_part() {
        for e in [0.0, 9e-6, 1e-5] {
            assert!(!told(&section(e, 1.0), &from_edge([2.0, 4.0])), "{e}");
        }
    }

    #[test]
    fn a_wall_that_comes_back_to_the_face_or_goes_through_it_does_not_only_part() {
        // back through the face's plane 1e-5 and more from any shared edge
        assert!(!told(&section(1.1e-5, -1.0), &from_edge([2.0, 6.0])));
        // off by 1.1e-5 one way, then a crossing to 0.001 the other way, still over the face
        let mut there = section(1.1e-5, -1.0);
        there.splice(5..6, [[4.0, -0.001], [5.0, -0.001]]);
        assert!(!told(&there, &from_edge([2.0, 5.0])));
        // off by 3e-5, nearly back, and off again: a touch away from the edge
        let mut again = section(3e-5, 1.0);
        again.splice(5..6, [[4.0, 0.0], [4.5, 0.0], [5.0, 0.0], [6.0, 3e-5]]);
        assert!(!told(&again, &from_edge([2.0, 5.5])));
    }

    #[test]
    fn an_edge_that_is_shared_in_part_or_at_the_other_side_is_none() {
        let poles = section(1.1e-5, 1.0);
        let short = Asked {
            long: 2.0,
            ..from_edge([2.0, 4.0])
        };
        assert!(!told(&poles, &short));
        let other = Asked {
            kept: [false, true],
            ..from_edge([2.0, 4.0])
        };
        assert!(!told(&poles, &other));
    }

    #[test]
    fn the_answer_is_paid_for_and_stops() {
        let (w, asked) = (
            wall(&section(1.1e-5, -1.0), 4, [false; 3]),
            from_edge([2.0, 4.0]),
        );
        let mut all = Budget::unlimited();
        let never = Stop::new();
        assert!(matches!(
            asked.only_part(&w, false, &mut all, &never),
            Ok(true)
        ));
        let cost = all.used();
        let exact = asked.only_part(&w, false, &mut Budget::new(cost), &never);
        assert!(matches!(exact, Ok(true)));
        for short in 1..=cost {
            let got = asked.only_part(&w, false, &mut Budget::new(cost - short), &never);
            assert!(matches!(got, Err(Halt::Exhausted)), "{short}");
        }
        let stop = Stop::new();
        stop.set();
        let got = asked.only_part(&w, false, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(Halt::Cancelled)));
    }

    /// A wall over `s` from 0 on, a hundredth a control point, on the heights `h`: quadratic pieces end to end,
    /// 10 long from `moved` on along `t`. Beside it the face `h = 0` as wide as the wall, from the edge `s = 0`.
    /// Both ways round.
    fn parts_from_edge(h: &[f64], moved: f64) -> bool {
        let wide = 0.01 * (h.len() - 1) as f64;
        let pieces = (h.len() - 1) / 2;
        let mut around = vec![0.0; 3];
        around.extend((1..pieces).flat_map(|k| [k as f64 / pieces as f64; 2]));
        around.extend([1.0; 3]);
        let answers = [false, true].map(|back| {
            let at = |i: usize| {
                let i = if back { h.len() - 1 - i } else { i };
                [0.01 * i as f64, h[i]]
            };
            let points = (0..h.len())
                .flat_map(|i| [0.0, 10.0].map(|t| [at(i)[0], at(i)[1], moved + t]))
                .collect();
            let wall: Surface = NurbsSurface::new(
                KnotVector::new(2, around.clone()).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(h.len(), 2, points).unwrap(),
                None,
            )
            .unwrap()
            .into();
            let mut d = Draft::new();
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let p = |s: f64, t: f64| Point3::new(s, 0.0, moved + t);
            let corners = [p(0.0, 0.0), p(0.0, 10.0), p(wide, 10.0), p(wide, 0.0)];
            let lines: Vec<(Curve, EdgeId)> = (0..4)
                .map(|k| {
                    let (a, b) = (corners[k], corners[(k + 1) % 4]);
                    let curve = Curve::Line(Line::new(a, b - a).unwrap());
                    let ends = [a, b].map(|p| d.add_vertex(VertexRecord::new(p)).unwrap());
                    let shape = EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: over,
                    };
                    (curve, d.add_edge(EdgeGeom::new(shape, ends)).unwrap())
                })
                .collect();
            let rims: Vec<Bound<'_>> = (lines.iter())
                .map(|(curve, edge)| Bound {
                    edge: *edge,
                    curve,
                    over,
                    bx: [Ivl::new(-1e9, 1e9); 3],
                    uv: None,
                })
                .collect();
            let frame = Frame::new(p(0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
            let flat = Surface::Plane(Plane::new(frame));
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let shared = [lines[0].1];
            faces_only_part(
                [&wall, &flat],
                [&[], &rims],
                &shared,
                [ALLOWED; 2],
                &mut budget,
                &stop,
            )
            .ok()
            .unwrap()
        });
        assert_eq!(answers[0], answers[1], "the way round at {moved}");
        answers[0]
    }

    /// Far out along the edge a step back may be under the rounding of a place, and a hundred of them a return:
    /// 1.024e-5 off the face at `s = 0.02`, 2e-7 at 1.04, and off again.
    #[test]
    fn a_return_in_steps_under_the_rounding_is_a_return() {
        let mut h = vec![0.0, 5.12e-6];
        h.extend((0..=102).map(|j| 1.024e-5 + (2e-7 - 1.024e-5) * f64::from(j) / 102.0));
        h.extend([4e-5, 8e-5]);
        let down: Vec<f64> = h.iter().map(|x| -x).collect();
        for moved in [0.0, 1e6, 8e6, 9e6] {
            assert!(!parts_from_edge(&h, moved), "{moved}");
            assert!(!parts_from_edge(&down, moved), "{moved}, down");
        }
    }

    /// The same for a wall that goes 1.02e-5 to one side of the face in such steps and then through it.
    #[test]
    fn a_dip_in_steps_under_the_rounding_and_a_crossing_do_not_only_part() {
        let mut h: Vec<f64> = (0..=102).map(|i| -1e-7 * f64::from(i)).collect();
        h.extend([4e-5, 9.02e-5, 1.404e-4, 1.906e-4]);
        for moved in [0.0, 1e6, 8e6, 9e6] {
            assert!(!parts_from_edge(&h, moved), "{moved}");
        }
    }

    /// A wall that only parts does so as far out, the smallest of its steps under the rounding too.
    #[test]
    fn a_wall_that_parts_in_steps_under_the_rounding_only_parts() {
        for step in [5e-8, 2e-7, 1e-6] {
            // bent a little: a wall that is a plane is not asked here
            let h: Vec<f64> = (0..=160)
                .map(|i| step * f64::from(i) * (1.0 + f64::from(i) / 200.0))
                .collect();
            let down: Vec<f64> = h.iter().map(|x| -x).collect();
            for moved in [0.0, 1e6, 8e6, 9e6] {
                assert!(parts_from_edge(&h, moved), "{step} {moved}");
                assert!(parts_from_edge(&down, moved), "{step} {moved}, down");
            }
        }
    }

    /// The section of a wall that goes through the face's plane on its last span, one straight line from `-1`
    /// to `2` across the edge at 0: `end` is its height there.
    fn through(end: f64) -> Vec<[f64; 2]> {
        let middle = 0.5 * (end - 0.01);
        let mut all = vec![[0.0, 0.0], [1.0, 0.1], [2.0, 0.2], [2.0, 1.0]];
        all.extend([
            [-1.0, 1.0],
            [-1.0, 0.4],
            [-1.0, -0.01],
            [0.5, middle],
            [2.0, end],
        ]);
        all
    }

    /// The wall of degree 2 on the section `points`, swept from 0 to 3, its spans between `knots` in Bezier pieces.
    fn pieces(points: &[[f64; 2]], knots: &[f64], turned: bool) -> Surface {
        let ends = [knots[0], knots[knots.len() - 1]];
        let mut around: Vec<f64> = knots.iter().flat_map(|&k| [k; 2]).collect();
        around.insert(0, ends[0]);
        around.push(ends[1]);
        let net = (points.iter())
            .flat_map(|&[s, h]| [0.0, 3.0].map(|t| placed([s, h, t], turned)))
            .collect();
        NurbsSurface::new(
            KnotVector::new(2, around).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(points.len(), 2, net).unwrap(),
            None,
        )
        .unwrap()
        .into()
    }

    /// The answer for that wall, above and below the face, from either side of the face and run both ways. The
    /// knots are between 1 and 2, where neighbouring parameters are as far apart at either end.
    fn told_of_pieces(points: &[[f64; 2]], knots: &[f64]) -> bool {
        let mut all = Vec::new();
        for k in 0..16 {
            let [down, other, back, turned] = [1, 2, 4, 8].map(|bit| k & bit != 0);
            let mut points: Vec<[f64; 2]> = (points.iter())
                .map(|&[s, h]| [if other { 3.0 - s } else { s }, if down { -h } else { h }])
                .collect();
            let mut knots = knots.to_vec();
            if back {
                points.reverse();
                knots = knots.iter().rev().map(|k| 3.0 - k).collect();
            }
            let asked = Asked {
                kept: [!other, other],
                ..from_edge([0.0, 3.0])
            };
            let w = pieces(&points, &knots, turned);
            let got = asked.only_part(&w, turned, &mut Budget::unlimited(), &Stop::new());
            all.push(got.ok().unwrap());
        }
        assert!(all.iter().all(|x| *x == all[0]), "{all:?}");
        all[0]
    }

    /// A span a few parameters wide goes through the plane between two of them that lie next to each other, 2e-5 deep
    /// at the edge: 1433B.
    #[test]
    fn a_crossing_between_two_parameters_is_read_from_before_it() {
        let crossing = through(0.01994);
        for k in [0.75, f64::from_bits(1_f64.to_bits() - 256)] {
            let w = [false, true].map(|t| pieces(&crossing, &[0.0, 0.25, 0.5, k, 1.0], t));
            for (w, turned) in w.iter().zip([false, true]) {
                let asked = from_edge([0.0, 3.0]);
                let got = asked.only_part(w, turned, &mut Budget::unlimited(), &Stop::new());
                assert!(matches!(got, Ok(false)), "{k} {turned}");
            }
        }
        for k in [1.75, f64::from_bits(2_f64.to_bits() - 256)] {
            assert!(!told_of_pieces(&crossing, &[1.0, 1.25, 1.5, k, 2.0]), "{k}");
        }
        // the same wall through the edge itself only parts, where its places are near enough to tell
        assert!(told_of_pieces(&through(0.02), &[1.0, 1.25, 1.5, 1.75, 2.0]));
        let narrow = f64::from_bits(2_f64.to_bits() - 256);
        assert!(!told_of_pieces(
            &through(0.02),
            &[1.0, 1.25, 1.5, narrow, 2.0]
        ));
    }

    /// The same crossing on a closed wall cut 0.0005 before it, a few parameters wide on both sides of the cut.
    #[test]
    fn a_crossing_beside_the_cut_of_a_closed_wall_is_read_from_before_it() {
        let h = |s: f64| -0.01 + 0.00998 * (s + 1.0);
        let on = |s: f64| [s, h(s)];
        let cut = 0.0015;
        let points = [
            on(cut),
            on(1.0),
            on(2.0),
            [2.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.4],
            on(-1.0),
            on(-0.5),
            on(cut),
        ];
        let ulp = f64::EPSILON;
        for wide in [0.25, 128.0 * ulp] {
            let knots = [1.0, 1.0 + wide, 1.5, 2.0 - wide, 2.0];
            assert!(!told_of_pieces(&points, &knots), "{wide}");
        }
    }

    /// A spline rim read past its last knot runs out of its control points' hull: its box counts there.
    #[test]
    fn a_rim_past_its_knots_is_not_held_to_its_control_points() {
        let n = NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[0.0; 3], [1.0, 2.0, 0.0]],
            None,
        )
        .unwrap();
        let curve: Curve = n.into();
        let mut d = Draft::new();
        let ends = [0.0, 1.0]
            .map(|x| (d.add_vertex(VertexRecord::new(Point3::new(x, 0.0, 0.0)))).unwrap());
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let shape = EdgeShape::Curve {
            curve: line,
            interval,
        };
        let edge = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let ax = Axes {
            at: Point3::ORIGIN,
            n: Vec3::Z,
            t: Vec3::Y,
            s: Vec3::X,
            fine: 1e-14,
        };
        for (to, want) in [(1.0, [1.0, 2.0]), (2.0, [5.0, 5.0])] {
            let rim = Bound {
                edge,
                curve: &curve,
                over: Extent1d::new(0.0, to).unwrap(),
                bx: [Ivl::new(0.0, 5.0); 3],
                uv: None,
            };
            let got = reach(&[rim], &ax, &mut Budget::unlimited(), &Stop::new());
            let [[_, s], [_, t]] = got.ok().unwrap().unwrap();
            assert_eq!([s, t], want, "to {to}");
        }
    }

    /// Two shared edges, and a wall that is told as far off the plane as it takes only at a place past the
    /// first of them: the run starts there, a parameter step before one over the face. Over the face
    /// it is within the resolution of the plane, and that is no lens. A wall as far off over the face is.
    #[test]
    fn a_height_past_a_shared_edge_is_no_thickness_between_two() {
        let step = 1.0 + f64::EPSILON;
        for (inside, told) in [(9e-6, false), (1.1e-5, true)] {
            for side in [1.0, -1.0] {
                let points = [(-1.1e-5, 1.15e-5), (0.5, inside), (1.0, 9e-6)]
                    .map(|(s, h)| [s, side * h, 0.0])
                    .to_vec();
                let knots = KnotVector::new(1, vec![1.0, 1.0, step, 2.0, 2.0]).unwrap();
                let wall = Swept {
                    line: NurbsCurve::new(knots, points, None).unwrap(),
                    closed: false,
                };
                let got = wall.parts(
                    &[1, 2],
                    [0.0, 1.0],
                    [true, true],
                    ([1.2e-5, 1e-5], 1e-13),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert!(matches!(got, Ok(x) if x == told), "{inside} {side}");
            }
        }
    }
}
