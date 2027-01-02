// Written for solidcorex. Apache-2.0.
//! Where a blend's rail can cross the line of a tangent seam (scx #3699).
//!
//! A chamfer that ends on the round at a slope's foot has a rail on the flat beside that round. The two
//! faces are tangent along the seam between them, so the round never cuts the flat: the blend ends where
//! the rail crosses the seam's line, carried on past the vertex. The rail's trace knows nothing of that and
//! runs on over the flat to its far side. Whether that far leave may be dropped rests on where the rail
//! crosses the line: on the stretch past the vertex the blend has ended there, on the seam itself or past
//! its other end it has not.
//!
//! One crossing found by a search doesn't answer it. A rail that turns can cross three times, or touch the
//! line and cross it further on, and which place a search comes to hangs on the rail's weights and on the
//! seam's sense. So no place is searched for: [`crossings`] bounds every place where the rail can cross, and
//! the caller drops the leave only where all of them lie past the vertex.
//!
//! - The support is flat in its parameters ([`Flat`]): a plane, or a net near an affine map of them.
//! - Each span of the rail lies in the hull of its control points (weights above 0). What the hull has in
//!   common with the seam's line lies between the places where the segments between the control points
//!   cross it.
//! - The rail and the net are known within `off`: the strip that wide either side of the line is read in
//!   the line's place, and the range grown by it.
//! - Every step from the stored numbers to a control point's place beside the line is taken in intervals
//!   ([`Ivl`]): the frame's own vectors, the net's knots less one of them, a rational rail's numerators over
//!   its weights. How wide a place comes out goes into the strip and the range like `off`. So rounding, far
//!   from the origin or in a chart a few bits wide, can only widen the answer, and the leave is kept.
//!
//! - A hull holds a spline inside its knots only. A rail is read inside its own domain, and a range that runs
//!   past it is declined. Past a net's end the net is its last span's polynomial ([`Chart`]): it leaves the
//!   map by more there than its control points do, by a factor that is bounded and put into `off`.
//!
//! The rail meant is the exact curve of its stored numbers. A straight rail has its control points on one
//! line, whatever its weights: the range is one place, but for rounding.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::PlanError;

/// Polls the stop and pays `units`, before the work they stand for.
fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), PlanError> {
    stop.check()?;
    budget.charge(units as u64)?;
    Ok(())
}

fn exact(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// `a - b`, enclosed.
fn between(a: Point3, b: Point3) -> Vec3<Ivl> {
    Vec3::new(
        Ivl::difference(a.x, b.x),
        Ivl::difference(a.y, b.y),
        Ivl::difference(a.z, b.z),
    )
}

/// A surface near an affine map of its parameters, `at + (u - less[0]) by[0] + (v - less[1]) by[1]`: the
/// map is exact in these numbers, and the surface lies within `off` of it at the same parameters, those of
/// its `chart` where it has one.
#[derive(Clone, Copy, Debug)]
struct Flat {
    at: Point3,
    less: [f64; 2],
    by: [Vec3; 2],
    off: f64,
    chart: Option<[Chart; 2]>,
}

/// One direction of a net's knots: the domain's ends, the lengths of its first and last spans, the degree.
#[derive(Clone, Copy, Debug)]
struct Chart {
    ends: [f64; 2],
    spans: [Ivl; 2],
    degree: usize,
}

impl Chart {
    fn of(degree: usize, knots: &[f64]) -> Option<Self> {
        let ends = [
            *knots.get(degree)?,
            *knots.get(knots.len().checked_sub(degree + 1)?)?,
        ];
        let [lo, hi] = ends;
        let next = *knots.get(knots.partition_point(|&k| k <= lo))?;
        let last = *knots.get(knots.partition_point(|&k| k < hi).checked_sub(1)?)?;
        Some(Self {
            ends,
            spans: [Ivl::difference(next, lo), Ivl::difference(hi, last)],
            degree,
        })
    }

    /// By how much more than its control points a spline can leave 0 over `at`, 1 inside the domain.
    ///
    /// Past an end the spline is the polynomial of the last span there. That span's own (Bezier) control
    /// points are means of the spline's. At `e` span lengths past the end the sizes of the basis functions
    /// add up to `((1 + e) + e)^degree`.
    fn grows(&self, at: Ivl) -> f64 {
        let ([lo, hi], [first, last]) = (self.ends, self.spans);
        let past = [
            (Ivl::from(lo) - Ivl::from(at.lo), first),
            (Ivl::from(at.hi) - Ivl::from(hi), last),
        ];
        let mut most = 1.0_f64;
        for ((past, span), out) in past.into_iter().zip([at.lo < lo, at.hi > hi]) {
            if out {
                let by = Ivl::from(1.0) + Ivl::from(2.0) * past / span;
                let all = (0..self.degree).fold(Ivl::from(1.0), |all, _| all * by);
                most = most.max(all.hi);
            }
        }
        if at.is_finite() { most } else { f64::INFINITY }
    }
}

impl Flat {
    /// What [`Flat::off_over`] costs: a unit a degree of the net.
    fn units(&self) -> usize {
        let degrees = self.chart.iter().flatten().map(|c| c.degree);
        degrees.sum()
    }

    /// How far the surface can be off the map over the box of `at`, the control points in its parameters of a
    /// curve that lies in their hull.
    fn off_over(&self, at: &[[Ivl; 2]]) -> f64 {
        let (Some([along_u, along_v]), Some((&first, rest))) = (self.chart, at.split_first())
        else {
            return self.off;
        };
        let [u, v] = rest
            .iter()
            .fold(first, |[u, v], &[x, y]| [u.hull(x), v.hull(y)]);
        let [by_u, by_v] = [(along_u, u), (along_v, v)].map(|(c, at): (Chart, Ivl)| c.grows(at));
        if by_u <= 1.0 && by_v <= 1.0 {
            return self.off;
        }
        (Ivl::from(self.off) * Ivl::from(by_u) * Ivl::from(by_v)).hi
    }

    /// `surface` as such a map over all of it; `None` where it is no plane and no net of one weight.
    fn of(surface: &Surface, budget: &mut Budget, stop: &Stop) -> Result<Option<Self>, PlanError> {
        match surface {
            Surface::Plane(p) => {
                let frame = p.frame();
                Ok(Some(Self {
                    at: frame.origin(),
                    less: [0.0; 2],
                    by: [frame.x().into(), frame.y().into()],
                    off: 0.0,
                    chart: None,
                }))
            }
            Surface::Nurbs(n) => Self::of_net(n, budget, stop),
            _ => Ok(None),
        }
    }

    /// A net against the map through three of its corners. A spline of the averaged knots is the parameter
    /// itself, so inside its domain the net is off the map by no more than one of its control points is at its
    /// own averages. `None` for a net with a period: past its end it starts over, where the map runs on.
    // perf: scx #3699: a unit a control point of the net and a knot averaged, once a leave asked of
    fn of_net(
        net: &NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, PlanError> {
        let axes = [ParamAxis::U, ParamAxis::V];
        if axes.iter().any(|&a| net.period(a).is_some()) {
            return Ok(None);
        }
        let [Some(along_u), Some(along_v)] = axes.map(|a| Chart::of(net.degree(a), net.knots(a)))
        else {
            return Ok(None);
        };
        let (Some(us), Some(vs)) = (
            averages(
                net.degree(ParamAxis::U),
                net.knots(ParamAxis::U),
                budget,
                stop,
            )?,
            averages(
                net.degree(ParamAxis::V),
                net.knots(ParamAxis::V),
                budget,
                stop,
            )?,
        ) else {
            return Ok(None);
        };
        let points = net.points();
        let corner = |i: usize, j: usize| points.get(i, j).map(|&p| Point3::from(p));
        let ends = |a: &[Ivl]| Some([a.first()?.mid(), a.last()?.mid()]);
        let (Some([u0, u1]), Some([v0, v1]), Some(first), Some(along), Some(up)) = (
            ends(&us.at),
            ends(&vs.at),
            corner(0, 0),
            corner(us.at.len().saturating_sub(1), 0),
            corner(0, vs.at.len().saturating_sub(1)),
        ) else {
            return Ok(None);
        };
        if !(u1 > u0 && v1 > v0) {
            return Ok(None);
        }
        let by = [(along - first) / (u1 - u0), (up - first) / (v1 - v0)];
        // any map would do: what this one misses, its own rounding too, is measured below
        let at = first - by[0] * u0 - by[1] * v0;
        let [x, y] = by.map(exact);
        let weights = net.weights().zip(net.weighted_points());
        let one = weights.and_then(|(w, _)| w.get(0, 0).copied());
        let mut off = 0.0_f64;
        for (i, &u) in us.at.iter().enumerate() {
            for (j, &v) in vs.at.iter().enumerate() {
                pay(1, budget, stop)?;
                let from = match weights {
                    None => points.get(i, j).map(|&p| between(p.into(), at)),
                    Some((w, stored)) => {
                        if w.get(i, j).copied() != one {
                            return Ok(None);
                        }
                        (stored.get(i, j).zip(one))
                            .map(|(&p, w)| divided(p, w) - exact(at.to_vec()))
                    }
                };
                let Some(from) = from else {
                    return Ok(None);
                };
                let miss = from - x * u - y * v;
                off = off.max(norm3_upper([miss.x.mag(), miss.y.mag(), miss.z.mag()]));
            }
        }
        Ok(off.is_finite().then_some(Self {
            at,
            less: [us.less, vs.less],
            by,
            off,
            chart: Some([along_u, along_v]),
        }))
    }
}

/// The numerators `p` over the weight `w`.
fn divided(p: [f64; 3], w: f64) -> Vec3<Ivl> {
    Vec3::from(p.map(|x| Ivl::from(x) / Ivl::from(w)))
}

/// The averages of a direction's knots that its control points stand at, each less one knot.
struct Averages {
    less: f64,
    at: Vec<Ivl>,
}

/// The averages for `knots`, less the first knot of the domain: taken off knot by knot before anything is
/// summed, so that a domain a few bits long keeps its own shape. `None` where there is none.
fn averages(
    degree: usize,
    knots: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Averages>, PlanError> {
    let Some(&less) = knots.get(degree) else {
        return Ok(None);
    };
    let Some(inner) = knots.get(1..knots.len().saturating_sub(1)) else {
        return Ok(None);
    };
    let mut at = Vec::new();
    for w in inner.windows(degree.max(1)) {
        pay(w.len(), budget, stop)?;
        let sum = (w.iter()).fold(Ivl::from(0.0), |s, &k| s + Ivl::difference(k, less));
        at.push(sum / Ivl::from(w.len() as f64));
    }
    Ok(Some(Averages { less, at }))
}

/// A straight seam at one of its ends.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Seam {
    /// The line's own origin.
    origin: Point3,
    /// The line's direction as it is stored, turned to run on past the end; of any length.
    on: Vec3,
    /// The line's parameter at the end, and by how much it changes for a millimetre past it.
    param: [f64; 2],
    /// Whether the parameter falls past the end.
    falls: bool,
}

impl Seam {
    /// The seam along `curve` over `interval` at its end `near`, one of the interval's two; `None` for a curve
    /// that is no line.
    pub(crate) fn of(curve: &Curve, interval: Extent1d, near: f64) -> Option<Self> {
        let Curve::Line(line) = curve else {
            return None;
        };
        let far = if near <= interval.min() {
            interval.max()
        } else {
            interval.min()
        };
        if near == far {
            return None;
        }
        let falls = near < far;
        let sense = if falls { -1.0 } else { 1.0 };
        let (length, _) = line.direction().length_and_unit()?;
        Some(Self {
            origin: line.origin(),
            on: line.direction() * sense,
            param: [near, sense / length],
            falls,
        })
    }

    /// The line's parameter `past` millimetres past the end.
    pub(crate) fn at(&self, past: f64) -> f64 {
        let [near, pace] = self.param;
        near + past * pace
    }
}

/// How far past a seam's end, and how far to its side, the map of a [`Flat`] puts a pair of parameters:
/// `at + (u - less[0]) by[0] + (v - less[1]) by[1]`, each number enclosed.
struct Seen {
    less: [f64; 2],
    at: [Ivl; 2],
    by: [[Ivl; 2]; 2],
}

impl Seen {
    /// `None` where the seam runs square to the flat, or rounding leaves its side open.
    fn of(flat: &Flat, seam: &Seam) -> Option<Self> {
        let by = flat.by.map(exact);
        let on = exact(seam.on).unit()?;
        let side = by[0].cross(by[1]).unit()?.cross(on).unit()?;
        let [near, _] = seam.param;
        let along = Ivl::from(if seam.falls { -near } else { near });
        let from = between(flat.at, seam.origin) - exact(seam.on) * along;
        let seen = |v: Vec3<Ivl>| [v.dot(on), v.dot(side)];
        Some(Self {
            less: flat.less,
            at: seen(from),
            by: by.map(seen),
        })
    }

    fn point(&self, [u, v]: [Ivl; 2]) -> [Ivl; 2] {
        let (u, v) = (u - Ivl::from(self.less[0]), v - Ivl::from(self.less[1]));
        let ([a, b], [[xa, xb], [ya, yb]]) = (self.at, self.by);
        [a + u * xa + v * ya, b + u * xb + v * yb]
    }
}

/// The least and the greatest distance past the end of `seam` at which `rail` on `support` can cross the
/// seam's line between the parameters `span`, the rail known within `bound`. Below 0 is on the seam's side of
/// its end. `None` where the rail can't cross it there, or where that isn't read: the support is not flat or has
/// a period, the rail is no line and no spline, an end of `span` is not finite or past the
/// spline's domain, or a number is out of range.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: scx #3699: a unit a pair of control points of each span of the rail between the two, and a net's
// degrees for each
pub(crate) fn crossings(
    (support, rail): (&Surface, &Curve2),
    span: [f64; 2],
    seam: &Seam,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, PlanError> {
    stop.check()?;
    // the lesser and the greater of a number and a NaN are both the number
    if !span.iter().all(|t| t.is_finite()) {
        return Ok(None);
    }
    let Some(flat) = Flat::of(support, budget, stop)? else {
        return Ok(None);
    };
    let Some(seen) = Seen::of(&flat, seam) else {
        return Ok(None);
    };
    // the hull of control points of the rail in the parameters, put beside the line
    let grow = |at: &[[Ivl; 2]], found: &mut Option<[f64; 2]>| {
        let off = (Ivl::from(flat.off_over(at)) + Ivl::from(bound)).hi;
        let points: Vec<[Ivl; 2]> = at.iter().map(|&p| seen.point(p)).collect();
        over(&points, off, found)
    };
    let mut found = None;
    match rail {
        Curve2::Line(l) => {
            pay(1 + flat.units(), budget, stop)?;
            let at = span.map(|t| {
                let p = l.point_over(Ivl::from(t));
                [p.x, p.y]
            });
            if !grow(&at, &mut found) {
                return Ok(None);
            }
        }
        Curve2::Nurbs(n) => {
            let (lo, hi) = (span[0].min(span[1]), span[0].max(span[1]));
            let (p, knots) = (n.degree(), n.knots());
            // past its domain a spline is no mean of its control points
            let domain = n.domain();
            if !(domain.min() <= lo && hi <= domain.max()) {
                return Ok(None);
            }
            // the spans that hold some of it, found without a walk along the others
            let first = knots.partition_point(|&k| k <= lo).saturating_sub(1).max(p);
            for s in first..n.points().len() {
                let Some(&[a, b]) = knots.get(s..s + 2) else {
                    break;
                };
                if a >= hi {
                    break;
                }
                pay((p + 1) * (p + 1) + flat.units(), budget, stop)?;
                if a >= b {
                    continue;
                }
                // a curve is made with weights above 0 only
                let own = s - p..=s;
                let points: Option<Vec<[Ivl; 2]>> = match (n.weighted_points(), n.weights()) {
                    (Some(stored), Some(w)) => {
                        stored.get(own.clone()).zip(w.get(own)).map(|(q, w)| {
                            (q.iter().zip(w))
                                .map(|(q, &w)| q.map(|x| Ivl::from(x) / Ivl::from(w)))
                                .collect()
                        })
                    }
                    _ => {
                        (n.points().get(own)).map(|q| q.iter().map(|q| q.map(Ivl::from)).collect())
                    }
                };
                if !points.is_some_and(|points| grow(&points, &mut found)) {
                    return Ok(None);
                }
            }
        }
        _ => return Ok(None),
    }
    Ok(found)
}

/// Grows `found` by the range along the line, `off` more at either end, that the hull of `points` (along it,
/// to its side) has in the strip `off` to either side of it. What the points are open by counts as `off`
/// does. `false` where a number is out of range.
fn over(points: &[[Ivl; 2]], off: f64, found: &mut Option<[f64; 2]>) -> bool {
    // each point is its middle, within `open` of it along the line and to its side
    let mut open = [0.0_f64; 2];
    for p in points {
        for (open, x) in open.iter_mut().zip(p) {
            let m = Ivl::from(x.mid());
            *open = open.max((*x - m).mag());
        }
    }
    let [along, aside] = open.map(|x| (Ivl::from(x) + Ivl::from(off)).hi);
    if !(along.is_finite() && aside.is_finite()) {
        return false;
    }
    let mut take = |x: Ivl| {
        let x = Ivl::new((x - Ivl::from(along)).lo, (x + Ivl::from(along)).hi);
        *found = Some(found.map_or([x.lo, x.hi], |[lo, hi]| [lo.min(x.lo), hi.max(x.hi)]));
    };
    for (i, p) in points.iter().enumerate() {
        let [x, y] = p.map(Ivl::mid);
        if y.abs() <= aside {
            take(Ivl::from(x));
        }
        for q in points.iter().skip(i + 1) {
            let [x1, y1] = q.map(Ivl::mid);
            for level in [-aside, aside] {
                if (y < level) != (y1 < level) {
                    let part = Ivl::difference(level, y) / Ivl::difference(y1, y);
                    let at = Ivl::from(x) + Ivl::difference(x1, x) * part;
                    // no place between two points lies outside them
                    take(at.narrowed(Ivl::new(x.min(x1), x.max(x1))));
                }
            }
        }
    }
    true
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use super::{Flat, Seam, crossings};
    use crate::PlanError;
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::interval::Ivl;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Plane, Surface};

    fn spline(degree: usize, points: &[[f64; 2]], weights: Option<&[f64]>) -> Curve2 {
        let inner = points.len() - degree;
        let mut knots = vec![0.0; degree + 1];
        knots.extend((1..inner).map(|k| k as f64 / inner as f64));
        knots.extend(vec![1.0; degree + 1]);
        let knots = KnotVector::new(degree, knots).unwrap();
        let curve = NurbsCurve::new(knots, points.to_vec(), weights.map(<[f64]>::to_vec));
        Curve2::Nurbs(Arc::new(curve.unwrap()))
    }

    /// The plane z = 0 as a net of 3 x 2 points on [-8, 8] x [-8, 8], its middle row moved along x by `off`.
    fn net(off: f64) -> Surface {
        let rows = [-8.0, off, 8.0];
        let points = rows.iter().flat_map(|&x| [-8.0, 8.0].map(|y| [x, y, 0.0]));
        let of = |p: usize| {
            let ends = [vec![-8.0; p + 1], vec![8.0; p + 1]].concat();
            KnotVector::new(p, ends).unwrap()
        };
        let net = Net::new(3, 2, points.collect()).unwrap();
        let net = NurbsSurface::new(of(2), of(1), net, None).unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// The seam from the origin to `len` along x, its line written along +x or -x, at the origin.
    fn seam(len: f64, sense: f64) -> Seam {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X * sense).unwrap());
        let over = Extent1d::new((len * sense).min(0.0), (len * sense).max(0.0)).unwrap();
        Seam::of(&line, over, 0.0).unwrap()
    }

    /// The range for `rail`, the same for the plane and for its net, for the seam's line written either way,
    /// and for the rail read from either end.
    fn range(rail: &Curve2, len: f64) -> Option<[f64; 2]> {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let mut all = Vec::new();
        for on in [&plane, &net(0.0)] {
            for sense in [1.0, -1.0] {
                for span in [[0.0, 1.0], [1.0, 0.0]] {
                    let seam = seam(len, sense);
                    let mut budget = Budget::unlimited();
                    let at = crossings((on, rail), span, &seam, 0.0, &mut budget, &Stop::new());
                    let at = at.unwrap();
                    if let Some([_, hi]) = at {
                        // the parameter goes with the distance
                        assert!((seam.at(hi) * sense + hi * len.signum()).abs() < 1e-12);
                    }
                    all.push(at);
                }
            }
        }
        let first = all[0];
        for x in &all {
            match (first, x) {
                (Some(a), Some(b)) => {
                    assert!(
                        (a[0] - b[0]).abs().max((a[1] - b[1]).abs()) < 1e-12,
                        "{all:?}"
                    );
                }
                (None, None) => {}
                _ => panic!("{all:?}"),
            }
        }
        first
    }

    /// The rail touches the line past the vertex and crosses it past the seam's other end: no place is
    /// taken for the crossing, so a caller keeps the leave. So too with the touch moved to either side.
    #[test]
    fn a_rail_that_touches_and_then_crosses_is_not_past_the_vertex() {
        for by in [0.0, 0.001, -0.001] {
            let y = [5.25, -3.75, 2.25, -0.75].map(|y| y + by);
            let rail = spline(
                3,
                &[[-2.25, y[0]], [-1.25, y[1]], [-0.25, y[2]], [0.75, y[3]]],
                None,
            );
            let [lo, hi] = range(&rail, 0.1875).unwrap();
            assert!(lo < -0.375 && hi > 0.78, "{by}: {lo} {hi}");
        }
    }

    /// A rail that crosses three times, and the same arc at another pace.
    #[test]
    fn three_crossings_are_all_in_the_range_whatever_the_weights() {
        let points = [
            [-1.5, 0.5625],
            [-0.5, -1.9375],
            [0.5, 4.5625],
            [1.5, -3.9375],
        ];
        for weights in [None, Some(&[64.0, 16.0, 4.0, 1.0][..])] {
            let [lo, hi] = range(&spline(3, &points, weights), 0.1875).unwrap();
            // at x = -1.125, -0.75 and 0.75, the distance past the origin being -x
            assert!(lo < -0.75 && hi > 1.125, "{lo} {hi}");
        }
    }

    /// A straight rail crosses at one place whatever its weights: here 0.1 past the seam's end, or 0.1 onto it.
    #[test]
    fn a_straight_rail_crosses_at_one_place() {
        let ends = [[-0.1, 0.2], [1.0, -0.9]];
        let line = Line2::new(Point2::new(-0.1, 0.2), Vec2::new(1.0, -1.0)).unwrap();
        let rails = [
            spline(1, &ends, None),
            spline(1, &ends, Some(&[1.0, 1.0])),
            spline(1, &ends, Some(&[1e-18, 1.0])),
            spline(1, &ends, Some(&[1.0, 1e-18])),
            Curve2::Line(line),
        ];
        for rail in &rails {
            for (len, want) in [(-2.0, 0.1), (2.0, -0.1)] {
                let [lo, hi] = range(rail, len).unwrap();
                assert!(
                    (lo - want).abs() < 1e-12 && (hi - want).abs() < 1e-12,
                    "{lo} {hi}"
                );
            }
        }
    }

    /// A rail that turns, and is still decided: each place its hull leaves is past the vertex, the crossing
    /// itself (at the middle, x = 1.5) among them. Past the seam's other end the same rail is on the seam.
    #[test]
    fn a_turning_rail_is_past_the_vertex_where_all_of_its_hull_is() {
        let rail = spline(2, &[[1.0, 1.0], [1.5, 0.5], [2.0, -2.0]], None);
        let [lo, hi] = range(&rail, -2.0).unwrap();
        assert!(lo > 1.3 && hi < 1.7, "{lo} {hi}");
        let Curve2::Nurbs(n) = &rail else {
            unreachable!()
        };
        // y = 1 - t - 2 t^2 is 0 at t = 1/2, where x = 1.5
        let at = n.point(0.5, scx_nurbs::Approach::Above).unwrap();
        assert!(at[1].abs() < 1e-15 && lo <= at[0] && at[0] <= hi);
        assert!(range(&rail, 2.0).unwrap()[1] < 0.0);
    }

    /// A rail that stays to one side has no crossing, and a net whose parameters are no even map isn't read.
    #[test]
    fn nothing_is_said_where_nothing_is_read() {
        let aside = spline(2, &[[1.0, 1.0], [1.5, 0.5], [2.0, 2.0]], None);
        assert_eq!(range(&aside, -2.0), None);
        let across = spline(1, &[[-0.1, 0.2], [1.0, -0.9]], None);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut on = |s: &Surface| {
            crossings(
                (s, &across),
                [0.0, 1.0],
                &seam(-2.0, 1.0),
                0.0,
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        assert!(on(&net(0.0)).is_some());
        // a middle row 1 off is a net within 1 of an even map: the range is as wide as that says
        let [lo, hi] = on(&net(1.0)).unwrap();
        assert!(lo < 0.1 - 0.99 && hi > 0.1 + 0.99, "{lo} {hi}");
        // the end known within a bound
        let bound = crossings(
            (&net(0.0), &across),
            [0.0, 1.0],
            &seam(-2.0, 1.0),
            0.01,
            &mut Budget::unlimited(),
            &stop,
        );
        let [lo, hi] = bound.unwrap().unwrap();
        assert!(
            (lo - 0.08).abs() < 1e-9 && (hi - 0.12).abs() < 1e-9,
            "{lo} {hi}"
        );
    }

    /// Only the spans the leave lies along are paid for; the least grant does, one short of it is said, and a
    /// stop is a stop.
    #[test]
    fn the_spans_read_are_paid_for_first() {
        let long = |n: usize| {
            let points: Vec<[f64; 2]> = (0..n)
                .map(|k| {
                    let t = k as f64 / (n - 1) as f64;
                    [t, 0.5 - t]
                })
                .collect();
            spline(3, &points, None)
        };
        let plane = net(0.0);
        let ask = |rail: &Curve2, span: [f64; 2], mut budget: Budget, stop: &Stop| {
            let at = crossings(
                (&plane, rail),
                span,
                &seam(-2.0, 1.0),
                0.0,
                &mut budget,
                stop,
            );
            (at, budget.used())
        };
        let go = Stop::new();
        let work = |n: usize, span: [f64; 2]| {
            let (at, used) = ask(&long(n), span, Budget::unlimited(), &go);
            assert!(at.unwrap().is_some());
            used
        };
        // 6 for the net's points and 8 for the knots averaged, 16 for each span and 3 for the net's degrees
        assert_eq!(work(103, [0.0, 1.0]), 14 + 100 * 19);
        assert_eq!(work(403, [0.0, 1.0]), 14 + 400 * 19);
        assert!(work(403, [0.499, 0.501]) <= 14 + 4 * 19);
        let rail = long(103);
        let all = work(103, [0.0, 1.0]);
        assert!(ask(&rail, [0.0, 1.0], Budget::new(all), &go).0.is_ok());
        for short in [all - 1, all / 2, 6, 5, 0] {
            let (at, _) = ask(&rail, [0.0, 1.0], Budget::new(short), &go);
            assert!(
                matches!(at, Err(PlanError::Exhausted(_))),
                "{short}: {at:?}"
            );
        }
        let stopped = Stop::new();
        stopped.set();
        let (at, used) = ask(&rail, [0.0, 1.0], Budget::unlimited(), &stopped);
        assert!(matches!(at, Err(PlanError::Stopped)) && used == 0);
    }

    /// The range `rail` has on `on` for the seam from `start` to `end`, asked at `end`, its line written
    /// either way.
    fn at_end(
        (on, rail): (&Surface, &Curve2),
        [start, end]: [Point3; 2],
        bound: f64,
    ) -> [Option<[f64; 2]>; 2] {
        let len = (end - start).length();
        [1.0, -1.0].map(|sense| {
            let line = Line::new(end, (end - start) * (sense / len)).unwrap();
            let over = Extent1d::new((-len * sense).min(0.0), (-len * sense).max(0.0)).unwrap();
            let seam = Seam::of(&Curve::Line(line), over, 0.0).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            crossings((on, rail), [0.0, 1.0], &seam, bound, &mut budget, &stop).unwrap()
        })
    }

    /// A net three bits long in v: its middle row stands at 1 + 1.5 d, which is no number of the chart. The
    /// surface is 0.5 off the even map there, so the range is that much wider.
    #[test]
    fn a_net_a_few_bits_long_is_measured_at_its_own_averages() {
        let d = f64::EPSILON;
        let points = [-2.0, 2.0].map(|x| [0.0, 2.0, 3.0].map(|y| [x, y, 0.0]));
        let u = KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
        let v = KnotVector::new(2, [[1.0; 3], [1.0 + 3.0 * d; 3]].concat()).unwrap();
        let net = Net::new(2, 3, points.concat()).unwrap();
        let net = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let rail = spline(1, &[[-1.125, 1.0], [1.875, 1.0 + 3.0 * d]], None);
        let y = 11.0 / 9.0;
        let seam = [Point3::new(-0.5, y, 0.0), Point3::new(0.0, y, 0.0)];
        // at t = 1/3 the surface has the rail at x = -0.125, on the seam
        for at in at_end((&net, &rail), seam, 1e-6) {
            let [lo, hi] = at.unwrap();
            assert!(lo < -0.125 && hi > 0.1, "{lo} {hi}");
        }
    }

    /// A rail nearly along the seam, 100 m from the plane's origin and with the plane's axes turned: the
    /// crossing 0.01 before the end stays in the range, whatever the rail's weights.
    #[test]
    fn a_rail_nearly_along_the_seam_far_from_the_origin_keeps_its_crossing() {
        let hint = Vec3::new(0.6, 0.8, 0.0);
        let origin = Point3::new(1e6, 1e6, 0.0);
        let far = -1e5;
        let end = origin + Vec3::X * far;
        let ends = [-1.0, 1.0].map(|x| {
            let (u, v) = (far + x, 1e-4 * x + 1e-6);
            [0.6 * u + 0.8 * v, -0.8 * u + 0.6 * v]
        });
        let frame = Frame::new(origin, Vec3::Z, hint).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        for weights in [None, Some(&[1e150, 3e150][..]), Some(&[3.0, 1.0][..])] {
            let rail = spline(1, &ends, weights);
            for at in at_end((&plane, &rail), [end - Vec3::X * 2.0, end], 1e-6) {
                let [lo, hi] = at.unwrap();
                assert!(lo < -0.0101 && hi > -0.0099, "{weights:?}: {lo} {hi}");
                // and it is no wider than the bound over the slope and a little rounding
                assert!(hi - lo < 0.03, "{weights:?}: {lo} {hi}");
            }
        }
    }

    /// A rational rail is the curve of its stored numerators. With weights of 3 they are rounded, both ends
    /// stand 2^-25 / 3 higher than the poles, and the crossing changes sides.
    #[test]
    fn a_rational_rail_is_read_from_its_numerators() {
        let y = scx_num::fmath::powi(2.0, 27) + scx_num::fmath::powi(2.0, -25);
        let (a, h) = (
            scx_num::fmath::powi(2.0, -13),
            scx_num::fmath::powi(2.0, -15),
        );
        let ends = [[-1.0 + h, y - a], [1.0 + h, y + a]];
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let end = Point3::new(0.0, y, 0.0);
        let big = scx_num::fmath::powi(2.0, 490);
        for (w, crossing) in [
            (1.0, h),
            (3.0, -5.08626e-5),
            (big, h),
            (3.0 * big, -5.08626e-5),
        ] {
            let rail = spline(1, &ends, Some(&[w, w / 2.0]));
            for at in at_end(
                (&plane, &rail),
                [end - Vec3::X * 2.0, end],
                scx_num::fmath::powi(2.0, -30),
            ) {
                let [lo, hi] = at.unwrap();
                assert!(lo <= crossing && crossing <= hi, "{w}: {lo} {hi}");
            }
        }
    }

    /// The weights of a long rail outside the stretch asked for are neither read nor paid for: the work is
    /// the same for 1,024 and 65,536 spans, a stop set before costs nothing, and a grant of 0 buys nothing.
    #[test]
    fn a_long_weighted_rail_costs_its_own_stretch() {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let ask = |spans: usize, mut budget: Budget, stop: &Stop| {
            let n = spans + 3;
            let points: Vec<[f64; 2]> = (0..n)
                .map(|k| k as f64 / (n - 1) as f64)
                .map(|t| [t, 0.5 - t])
                .collect();
            let weights: Vec<f64> = (0..n).map(|k| 1.0 + (k % 3) as f64).collect();
            let rail = spline(3, &points, Some(&weights));
            // inside one span
            let span = [0.5 + 0.25 / spans as f64, 0.5 + 0.75 / spans as f64];
            let to = &seam(-2.0, 1.0);
            let at = crossings((&plane, &rail), span, to, 0.0, &mut budget, stop);
            (at, budget.used())
        };
        let (go, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        for spans in [1_024, 65_536] {
            let (at, used) = ask(spans, Budget::unlimited(), &go);
            assert!(at.is_ok() && used == 16, "{spans}: {used}");
            assert!(ask(spans, Budget::new(16), &go).0.is_ok());
            for short in [0, 15] {
                let (at, _) = ask(spans, Budget::new(short), &go);
                assert!(matches!(at, Err(PlanError::Exhausted(_))), "{spans} {at:?}");
            }
            let (at, used) = ask(spans, Budget::unlimited(), &stopped);
            assert!(matches!(at, Err(PlanError::Stopped)) && used == 0);
        }
    }

    /// A net is paid for point by point: four times the points, four times the work; a short grant ends
    /// the walk where it runs out, and a stop set before the call costs nothing.
    #[test]
    fn a_long_net_is_paid_for_as_it_is_read() {
        let long = |n: usize| {
            let ends = |p: usize, m: usize| {
                let inner = (1..m - p).map(|k| k as f64 / (m - p) as f64);
                let knots = core::iter::repeat_n(0.0, p + 1).chain(inner);
                KnotVector::new(p, knots.chain(core::iter::repeat_n(1.0, p + 1)).collect()).unwrap()
            };
            let points = (0..n).flat_map(|i| {
                let x = i as f64 / (n - 1) as f64 - 0.5;
                [-0.5, 0.5].map(|y| [x, y, 0.0])
            });
            let net = Net::new(n, 2, points.collect()).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(ends(1, n), ends(1, 2), net, None).unwrap(),
            ))
        };
        let rail = spline(1, &[[0.4, 0.7], [0.9, 0.2]], None);
        let ask = |net: &Surface, mut budget: Budget, stop: &Stop| {
            let to = &seam(-2.0, 1.0);
            let at = crossings((net, &rail), [0.0, 1.0], to, 0.0, &mut budget, stop);
            (at, budget.used())
        };
        let go = Stop::new();
        for n in [1_024, 4_096, 65_536] {
            let net = long(n);
            // a knot an average (n and 2), a unit a point (2 n), 4 for the rail's one span, 2 for the net's degrees
            let all = 3 * n as u64 + 8;
            let (at, used) = ask(&net, Budget::unlimited(), &go);
            let [lo, hi] = at.unwrap().unwrap();
            assert!(
                (lo - 0.1).abs() < 1e-9 && (hi - 0.1).abs() < 1e-9,
                "{lo} {hi}"
            );
            assert_eq!(used, all, "{n}");
            assert!(ask(&net, Budget::new(all), &go).0.is_ok());
            for short in [all - 1, all / 2, n as u64, 0] {
                let (at, used) = ask(&net, Budget::new(short), &go);
                assert!(matches!(at, Err(PlanError::Exhausted(_))), "{n}: {at:?}");
                assert!(used <= short + 1, "{n}: {used} of {short}");
            }
            let stopped = Stop::new();
            stopped.set();
            let (at, used) = ask(&net, Budget::unlimited(), &stopped);
            assert!(matches!(at, Err(PlanError::Stopped)) && used == 0);
        }
    }

    /// A cubic with three roots, one of them inside its domain, asked over a range that runs past the domain:
    /// its control points say nothing there, so nothing is said. Inside the domain it is decided.
    #[test]
    fn a_rail_is_not_read_past_its_own_domain() {
        // y = 3 (t + 3/4) (t + 1/4) (t - 1/2), x = 1/8 + 3 t
        let points = [
            [0.125, -0.28125],
            [1.125, -0.59375],
            [2.125, -0.40625],
            [3.125, 3.28125],
        ];
        let rail = spline(3, &points, None);
        let Curve2::Nurbs(n) = &rail else {
            unreachable!()
        };
        for (t, x) in [(-0.75, -2.125), (-0.25, -0.625), (0.5, 1.625)] {
            let at = n.point(t, scx_nurbs::Approach::Above).unwrap();
            assert!(
                (at[0] - x).abs() < 1e-14 && at[1].abs() < 1e-14,
                "{t}: {at:?}"
            );
        }
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let ask = |[a, b]: [f64; 2]| {
            [[a, b], [b, a]].map(|span| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let to = &seam(-3.0, 1.0);
                crossings((&plane, &rail), span, to, 1e-6, &mut budget, &stop).unwrap()
            })
        };
        for past in [
            [-1.0, 1.0],
            [0.0, 1.0_f64.next_up()],
            [0.0, 1.5],
            [f64::NAN, 1.0],
            [f64::NAN, 0.2],
            [f64::NEG_INFINITY, f64::INFINITY],
        ] {
            assert_eq!(ask(past), [None, None], "{past:?}");
        }
        for at in ask([0.0, 1.0]) {
            let [lo, hi] = at.unwrap();
            assert!(0.3 < lo && lo < 1.625 && hi > 1.625, "{lo} {hi}");
        }
    }

    /// The plane z = 0 with y = v + 0.1 u (1 + u) (u + 8) over u in [-1, 0]. Its control points are within
    /// 0.27 of an even map; past them it leaves the map as its cubic does.
    fn bent() -> Surface {
        let rows = [
            [-1.0, 0.0],
            [-2.0 / 3.0, -0.7 / 3.0],
            [-1.0 / 3.0, -0.8 / 3.0],
            [0.0, 0.0],
        ];
        let points = rows.map(|[x, y]| [-8.0, 8.0].map(|v| [x, y + v, 0.0]));
        let u = KnotVector::new(3, [[-1.0; 4], [0.0; 4]].concat()).unwrap();
        let v = KnotVector::new(1, vec![-8.0, -8.0, 8.0, 8.0]).unwrap();
        let net = Net::new(4, 2, points.concat()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// Two of the three crossings lie behind the vertex, where the rail's path is past the net's chart: the
    /// range holds them all.
    #[test]
    fn a_net_past_its_chart_is_as_far_off_as_its_last_span_runs() {
        let net = bent();
        let y = |u: f64, v: f64| net.point(Point2::new(u, v)).y;
        for (u, want) in [
            (-6.0, -0.7),
            (-4.0, 0.1),
            (-1.0, -1.7),
            (0.0, -0.7),
            (1.0, 2.1),
        ] {
            assert!((y(u, u - 0.7) - want).abs() < 1e-12, "{u}");
        }
        // the rail inside its own domain, its path in the net's parameters far past the chart
        let rail = spline(1, &[[-6.0, -6.7], [1.0, 0.3]], None);
        let ends = [Point3::new(-1.0, 0.0, 0.0), Point3::ORIGIN];
        for at in at_end((&net, &rail), ends, 1e-6) {
            let [lo, hi] = at.unwrap();
            // the first crossing is between u = -6 and -4, the last between 0 and 1
            assert!(lo < -6.0 && hi > 1.0, "{lo} {hi}");
        }
    }

    /// The bound past a net's ends, at places on either side of its chart in both parameters. Inside the chart
    /// nothing is added.
    #[test]
    fn a_net_stays_within_its_bound_past_every_end() {
        let net = bent();
        let flat = Flat::of(&net, &mut Budget::unlimited(), &Stop::new());
        let flat = flat.unwrap().unwrap();
        let ivl = |[u, v]: [f64; 2]| [Ivl::from(u), Ivl::from(v)];
        assert_eq!(
            flat.off_over(&[ivl([-1.0, -8.0]), ivl([0.0, 8.0])]),
            flat.off
        );
        for u in [-6.0, -1.5, -1.0, -0.4, 0.0, 0.3, 4.0] {
            for v in [-20.0, -8.0, 1.0, 8.0, 30.0] {
                let [x, y] = [u - flat.less[0], v - flat.less[1]];
                let on = flat.at + flat.by[0] * x + flat.by[1] * y;
                let off = (net.point(Point2::new(u, v)) - on).length();
                assert!(
                    off <= flat.off_over(&[ivl([u, v])]) + 1e-12,
                    "{u} {v}: {off}"
                );
            }
        }
    }

    /// An even net runs on evenly past its chart: a crossing out there is as sharp as on the plane. The same
    /// net with a period starts over instead, and isn't read.
    #[test]
    fn an_even_net_is_read_past_its_chart_and_one_with_a_period_is_not() {
        let rail = spline(1, &[[8.9, 1.0], [10.9, -1.0]], None);
        let ends = [Point3::ORIGIN, Point3::new(9.0, 0.0, 0.0)];
        for at in at_end((&net(0.0), &rail), ends, 0.0) {
            let [lo, hi] = at.unwrap();
            assert!(
                (lo - 0.9).abs() < 1e-12 && (hi - 0.9).abs() < 1e-12,
                "{lo} {hi}"
            );
        }
        // a flat ring once round: its two ends are one line
        let ring = [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0], [1.0, 0.0]];
        let points = ring.map(|[x, y]| [1.0, 2.0].map(|r| [r * x, r * y, 0.0]));
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ring = NurbsSurface::new(u, v, Net::new(5, 2, points.concat()).unwrap(), None);
        let ring = ring.unwrap();
        let read = |n: NurbsSurface<3>| {
            let on = Surface::Nurbs(Arc::new(n));
            Flat::of(&on, &mut Budget::unlimited(), &Stop::new()).unwrap()
        };
        assert!(read(ring.clone()).is_some());
        let round = ring.with_period(ParamAxis::U).unwrap();
        assert!(round.period(ParamAxis::U).is_some());
        assert!(read(round).is_none());
    }
}
