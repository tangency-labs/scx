// Written for solidcorex. Apache-2.0.
//! Where segments meet, and where a segment runs square to a way or comes nearest a point
//! (research 78 §4.6, row SH4): what the rips' joins, the bands' extents and the zones' free ends
//! read off the outlines' own curves.
//!
//! | pin (`develop/layout.rs`) | here |
//! |---|---|
//! | `crossings` tries every pair of segments | the pairs a [`BoxTree`] of their boxes keeps |
//! | a line and an arc, two arcs: halved as rational spans | each in closed form |
//! | an arc and a curve: halved as rational spans | the curve put into the arc's circle: one Bernstein polynomial's roots |
//! | a piece halved [`ROOT_PIECES`] times, or [`CROSSING_PAIRS`] pairs looked at: its middle given | [`Unresolved`], charged to the call's [`Budget`] as it goes |
//! | `closest_param` by sampling | the roots of `(C - p) · C'` |

use core::f64::consts::TAU;

use scx_algo::bernstein::binomial;
use scx_algo::box_tree::BoxTree;
use scx_num::budget::Budget;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};

use crate::hermite::ROUNDING;
use crate::seg::{SegMeasure, arc_angles};
use scx_planar::Segment;

/// How near (mm) two points are one: a crossing found twice, a rip's end on its outline, two
/// edges' ends that meet.
pub(crate) const ON_OUTLINE: f64 = 1e-6;

/// Most pieces [`roots`] halves one polynomial into: past it the roots are [`Unresolved`].
pub(crate) const ROOT_PIECES: usize = 1 << 12;

/// Most halvings of one piece of a polynomial: a piece halved this often is within rounding of a
/// point, and one still unsettled there is [`Unresolved`].
const ROOT_HALVINGS: u32 = 60;

/// Bisections of a piece that holds one root: enough to reach rounding.
const ROOT_BISECTIONS: u32 = 64;

/// How small, relative to the curves' size, two pieces of curves grow before they are where the
/// curves meet.
pub(crate) const CROSSING_FINE: f64 = 1e-12;

/// Most pairs of pieces two curves are halved into: past it (curves that run along each other)
/// their crossings are [`Unresolved`].
pub(crate) const CROSSING_PAIRS: usize = 1 << 12;

/// Newton steps that follow a crossing onto both segments.
const NEWTON_STEPS: usize = 20;

/// Where two runs of segments cross or touch: segment `ia` of the first at parameter `u`,
/// segment `ib` of the second at `v`, and the point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Crossing {
    pub(crate) ia: usize,
    pub(crate) u: f64,
    pub(crate) ib: usize,
    pub(crate) v: f64,
    pub(crate) at: Point2,
}

/// A search that reached its limit before it settled: a polynomial's roots, two curves'
/// crossings, or the call's [`Budget`]. The answer is not given; the caller refuses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Unresolved;

/// One unit of work charged to `budget`.
fn charge(budget: &mut Budget) -> Result<(), Unresolved> {
    budget.charge(1).map_err(|_| Unresolved)
}

/// A homogeneous point `(x w, y w, w)`.
type H = [f64; 3];

/// The homogeneous point `x` of the way from `p` to `q`.
fn toward(p: H, q: H, x: f64) -> H {
    let [a, b, c] = p;
    let [d, e, f] = q;
    [a + (d - a) * x, b + (e - b) * x, c + (f - c) * x]
}

/// The point of a homogeneous point; `None` where its weight is not above 0.
fn point_of(h: H) -> Option<Point2> {
    let [x, y, w] = h;
    (w > 0.0).then(|| Point2::new(x / w, y / w))
}

/// A segment's rational Bézier spans as homogeneous points, in the order it runs
/// ([`crate::seg::spans`]): a line one span of degree 1, an arc or an ellipse arc its conic
/// pieces of at most a quarter turn each, any other curve its own control points.
fn spans(s: &Segment) -> Vec<Vec<H>> {
    crate::seg::spans(s)
        .into_iter()
        .map(|span| span.into_iter().map(|h| [h.xy.x, h.xy.y, h.w]).collect())
        .collect()
}

/// Halvings of one span before [`loop_holds`] leaves its point undecided (the pin's).
const HOLD_HALVINGS: u32 = 48;

/// Whether the closed loop `segs` holds `p` by the even-odd rule, decided exactly (the pin's
/// `Loop2::holds` and `spans_hold`): the ray from `p` along `+x` crosses the loop's spans, and the
/// straight joins between spans that do not meet, an odd number of times. `None` when a span
/// cannot be decided: `p` on the loop or within rounding of it.
pub(crate) fn loop_holds(segs: &[Segment], p: Point2) -> Option<bool> {
    let all: Vec<Vec<H>> = segs.iter().flat_map(spans).collect();
    let mut odd = false;
    for (here, next) in all.iter().zip(all.iter().cycle().skip(1)) {
        odd ^= crossings_odd(here.clone(), p)?;
        let end = point_of(*here.last()?)?;
        let start = point_of(*next.first()?)?;
        if end != start {
            odd ^= crossings_odd(vec![[end.x, end.y, 1.0], [start.x, start.y, 1.0]], p)?;
        }
    }
    Some(odd)
}

/// Whether the ray from `p` along `+x` crosses `span` an odd number of times, by the half-open
/// rule (a point is above the ray when its `y > p.y`): the span halved until each piece is proved
/// off the ray's line, wholly left of `p`, or wholly right of it, where it crosses an odd number
/// of times exactly when its ends lie on opposite sides. The ends are the points the neighbouring
/// spans share, so a level end is classified once and the count telescopes round the loop.
fn crossings_odd(span: Vec<H>, p: Point2) -> Option<bool> {
    let mut odd = false;
    let mut todo = vec![(span, 0_u32)];
    while let Some((c, depth)) = todo.pop() {
        if c.iter()
            .any(|q| !(q[2] > 0.0 && q.iter().all(|x| x.is_finite())))
        {
            return None;
        }
        let pts: Vec<Point2> = c.iter().map(|&q| point_of(q)).collect::<Option<_>>()?;
        let (first, last) = (*pts.first()?, *pts.last()?);
        let scale = pts.iter().fold(p.x.abs().max(p.y.abs()), |m, q| {
            m.max(q.x.abs()).max(q.y.abs())
        });
        // The rounding of the control points and of the hull they bound the span by.
        let margin = gamma(32) * scale;
        if pts.iter().all(|q| q.y > p.y + margin)
            || pts.iter().all(|q| q.y < p.y - margin)
            || pts.iter().all(|q| q.x < p.x - margin)
        {
            continue;
        }
        if pts.iter().all(|q| q.x > p.x + margin) {
            odd ^= (first.y > p.y) != (last.y > p.y);
            continue;
        }
        if depth >= HOLD_HALVINGS {
            return None;
        }
        let (l, r) = split(&c, |a, b| toward(a, b, 0.5));
        todo.push((l, depth + 1));
        todo.push((r, depth + 1));
    }
    Some(odd)
}

/// Pieces one span of a curve may be halved into before [`extent_along`] gives up on its reach
/// (the pin's `MAX_EXTENT_PIECES`).
const EXTENT_PIECES: usize = 4096;

/// How far the closed loop `segs` reaches along the unit `d` and against it: the least and the
/// greatest `d · p` over its points (the pin's `Region2::extent_along`). Lines and arcs exactly;
/// any other curve to within `eps`, by halving its spans until their control points' projections
/// bound the extreme that tightly. `None` for an `eps` that is not finite and above 0, an empty
/// loop, or a span that will not tighten within [`EXTENT_PIECES`].
pub(crate) fn extent_along(segs: &[Segment], d: Vec2, eps: f64) -> Option<(f64, f64)> {
    if !(eps.is_finite() && eps > 0.0) || segs.is_empty() {
        return None;
    }
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for s in segs {
        hi = hi.max(seg_max_along(s, d, eps)?);
        lo = lo.min(-seg_max_along(s, -d, eps)?);
    }
    (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
}

/// The greatest `d · p` over the points of `s`: a line's ends; an arc's ends, or its circle's
/// point along `d` where the arc passes it; any other curve's spans by [`span_max_along`].
fn seg_max_along(s: &Segment, d: Vec2, eps: f64) -> Option<f64> {
    let along = |p: Point2| d.x * p.x + d.y * p.y;
    match *s {
        Segment::Line { start, end } => Some(along(start).max(along(end))),
        Segment::Arc { centre, .. } => Some(if arc_miss(s, d) == 0.0 {
            along(centre) + arc_radius(s)[0]
        } else {
            along(s.start()).max(along(s.end()))
        }),
        _ => spans(s).into_iter().try_fold(f64::NEG_INFINITY, |best, c| {
            Some(best.max(span_max_along(c, d, eps)?))
        }),
    }
}

/// The greatest `d · p` over a rational span, within `eps`: the span lies in its control points'
/// hull, so their greatest projection bounds it above and its ends' bound it below; halved until
/// the two meet.
fn span_max_along(span: Vec<H>, d: Vec2, eps: f64) -> Option<f64> {
    let along = |q: &H| point_of(*q).map(|p| d.x * p.x + d.y * p.y);
    let ends = |c: &[H]| Some(along(c.first()?)?.max(along(c.last()?)?));
    if span.len() < 2 || !span.iter().all(|q| q.iter().all(|x| x.is_finite())) {
        return None;
    }
    let mut best = ends(&span)?;
    let mut todo = vec![span];
    let mut pieces = 0_usize;
    while let Some(c) = todo.pop() {
        pieces += 1;
        if pieces > EXTENT_PIECES {
            return None;
        }
        best = best.max(ends(&c)?);
        let hull = c
            .iter()
            .map(along)
            .try_fold(f64::NEG_INFINITY, |m, a| Some(m.max(a?)))?;
        if hull <= best + eps {
            continue;
        }
        let (l, r) = split(&c, |a, b| toward(a, b, 0.5));
        todo.push(l);
        todo.push(r);
    }
    best.is_finite().then_some(best)
}

/// The parameter of the arc or ellipse arc `s` at its point `at`: from the angle of `at` round
/// its centre (an ellipse's in its own axes, the angle its parameter runs evenly with). A point
/// a little before its start or past its end is taken onto the nearer end.
fn arc_param(s: &Segment, at: Point2) -> f64 {
    let (a0, sweep, angle) = if let Some((c, m, n, a0, sweep)) = crate::seg::ellipse_frame(s) {
        let d = at - c;
        let angle = fmath::atan2(d.dot(n) / n.dot(n), d.dot(m) / m.dot(m));
        (a0, sweep, angle)
    } else if let Segment::Arc {
        centre,
        start,
        end,
        sense,
    } = *s
    {
        let [_, a0, sweep] = arc_angles(centre, start, end, sense);
        let d = at - centre;
        (a0, sweep, fmath::atan2(d.y, d.x))
    } else {
        return 0.0;
    };
    let turn = ((angle - a0) * sweep.signum()).rem_euclid(TAU);
    let span = sweep.abs();
    if turn <= span {
        if span > 0.0 { turn / span } else { 0.0 }
    } else if TAU - turn < turn - span {
        0.0
    } else {
        1.0
    }
}

/// How far (radians) past its ends the way `d` from an arc's centre lies: 0 within the arc.
fn arc_miss(s: &Segment, d: Vec2) -> f64 {
    let Segment::Arc {
        centre,
        start,
        end,
        sense,
    } = *s
    else {
        return f64::INFINITY;
    };
    let [_, a0, sweep] = arc_angles(centre, start, end, sense);
    let turn = ((fmath::atan2(d.y, d.x) - a0) * sweep.signum()).rem_euclid(TAU);
    let span = sweep.abs();
    if span >= TAU || turn <= span {
        0.0
    } else {
        (turn - span).min(TAU - turn)
    }
}

/// The parameter on `s` of its point `at`, `x` along its span `k` (see [`spans`]): the span's own
/// where `s` is one span, an arc's or an ellipse arc's from the angle of `at`.
fn seg_param(s: &Segment, x: f64, at: Point2) -> f64 {
    match s {
        Segment::Arc { .. } | Segment::Ellipse { .. } => arc_param(s, at),
        _ => x,
    }
}

/// The point at `x` of a span of homogeneous points.
fn span_point(c: &[H], x: f64) -> Option<Point2> {
    point_of(*split(c, |p, q| toward(p, q, x)).0.last()?)
}

/// A Bézier's control points (or a Bernstein polynomial's coefficients) split by de Casteljau,
/// `lerp(p, q)` the point the split's way from `p` to `q`: the part before and the part after.
fn split<T: Copy>(c: &[T], lerp: impl Fn(T, T) -> T) -> (Vec<T>, Vec<T>) {
    let mut q = c.to_vec();
    let (mut before, mut after) = (Vec::new(), Vec::new());
    while let (Some(&first), Some(&last)) = (q.first(), q.last()) {
        before.push(first);
        after.push(last);
        q = q
            .iter()
            .zip(q.iter().skip(1))
            .map(|(p, r)| lerp(*p, *r))
            .collect();
    }
    after.reverse();
    (before, after)
}

/// The product of two Bernstein polynomials on [0, 1], on the Bernstein basis of the sum of
/// their degrees.
fn bern_mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (Some(m), Some(n)) = (a.len().checked_sub(1), b.len().checked_sub(1)) else {
        return Vec::new();
    };
    let mut out = vec![0.0; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            if let Some(o) = out.get_mut(i + j) {
                *o += binomial(m, i) * binomial(n, j) / binomial(m + n, i + j) * x * y;
            }
        }
    }
    out
}

/// A Bernstein polynomial's derivative on [0, 1], one degree less.
fn bern_rate(a: &[f64]) -> Vec<f64> {
    let n = a.len().saturating_sub(1) as f64;
    a.iter()
        .zip(a.iter().skip(1))
        .map(|(x, y)| n * (y - x))
        .collect()
}

/// A rational span's rate numerator `D = N' W - N W'` (the curve's derivative times `W²`), each
/// coordinate on the Bernstein basis, with the size of the terms it is worked from.
fn rate_numerator(c: &[H]) -> ([Vec<f64>; 2], f64) {
    let coord = |k: usize| {
        c.iter()
            .map(|h| h.get(k).copied().unwrap_or(0.0))
            .collect::<Vec<_>>()
    };
    let (x, y, w) = (coord(0), coord(1), coord(2));
    let (dx, dy, dw) = (bern_rate(&x), bern_rate(&y), bern_rate(&w));
    let sub = |p: Vec<f64>, q: Vec<f64>| p.iter().zip(&q).map(|(a, b)| a - b).collect::<Vec<_>>();
    let size = c
        .iter()
        .map(|h| h.iter().map(|v| v.abs()).sum::<f64>())
        .fold(0.0, f64::max);
    let n = c.len() as f64;
    (
        [
            sub(bern_mul(&dx, &w), bern_mul(&x, &dw)),
            sub(bern_mul(&dy, &w), bern_mul(&y, &dw)),
        ],
        2.0 * n * size * size,
    )
}

/// Where the Bernstein polynomial `b` on [0, 1] is zero, in order: every root isolated by the
/// coefficients themselves (Descartes' rule for the Bernstein basis). A piece whose coefficients
/// keep one sign beyond rounding holds none; one whose coefficients are all zero to rounding of
/// `size` (the terms they were worked from) is zero along it, and its ends are given; one whose
/// coefficients change sign once holds one, found by bisection; an end whose coefficient is zero
/// is one; any other piece is halved, each halving charged to `budget`.
///
/// # Errors
/// [`Unresolved`] past [`ROOT_PIECES`] halvings, a piece halved [`ROOT_HALVINGS`] times still
/// unsettled, or the budget spent.
pub(crate) fn roots(b: &[f64], size: f64, budget: &mut Budget) -> Result<Vec<f64>, Unresolved> {
    let zero = ROUNDING * size * (b.len() as f64 + 1.0);
    let mut out = Vec::new();
    let mut todo = vec![(b.to_vec(), 0.0, 1.0, 0u32)];
    let mut halved = 0usize;
    while let Some((c, lo, hi, depth)) = todo.pop() {
        let (Some(&first), Some(&last)) = (c.first(), c.last()) else {
            continue;
        };
        if !c.iter().all(|x| x.is_finite()) {
            return Err(Unresolved);
        }
        if c.iter().all(|x| x.abs() <= zero) {
            out.extend([lo, hi]);
            continue;
        }
        if c.iter().all(|x| *x > zero) || c.iter().all(|x| *x < -zero) {
            continue;
        }
        if first == 0.0 {
            out.push(lo);
        }
        if last == 0.0 {
            out.push(hi);
        }
        let signs: Vec<bool> = c.iter().filter(|x| **x != 0.0).map(|x| *x > 0.0).collect();
        let changes = signs
            .iter()
            .zip(signs.iter().skip(1))
            .filter(|(p, q)| p != q)
            .count();
        if changes == 0 {
            continue;
        }
        if changes == 1 && first != 0.0 && last != 0.0 {
            out.push(lo + (hi - lo) * bisect(&c));
            continue;
        }
        halved += 1;
        charge(budget)?;
        if depth >= ROOT_HALVINGS || halved > ROOT_PIECES {
            return Err(Unresolved);
        }
        let mid = 0.5 * (lo + hi);
        let (left, right) = split(&c, |p, q| 0.5 * (p + q));
        todo.push((right, mid, hi, depth + 1));
        todo.push((left, lo, mid, depth + 1));
    }
    out.sort_by(f64::total_cmp);
    out.dedup();
    Ok(out)
}

/// The root inside (0, 1) of a Bernstein polynomial whose coefficients change sign once, its end
/// coefficients of opposite signs: by bisection, to rounding.
fn bisect(c: &[f64]) -> f64 {
    let rising = c.first().is_some_and(|x| *x < 0.0);
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for _ in 0..ROOT_BISECTIONS {
        let mid = 0.5 * (lo + hi);
        if !(lo < mid && mid < hi) {
            break;
        }
        let Some(&f) = split(c, |p, q| p + (q - p) * mid).0.last() else {
            break;
        };
        if f == 0.0 {
            return mid;
        }
        if (f < 0.0) == rising {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// A parameter a hair past `[0, 1]` taken onto it; `None` further out.
fn on(r: f64) -> Option<f64> {
    (-1e-9..=1.0 + 1e-9).contains(&r).then(|| r.clamp(0.0, 1.0))
}

/// Where the line `p0` to `p1` meets the circle about `c` of radius `r`: the line's parameters,
/// in closed form. A line that grazes the circle within rounding touches it once.
fn line_circle(p0: Point2, p1: Point2, c: Point2, r: f64) -> Vec<f64> {
    let d = p1 - p0;
    let f = p0 - c;
    let (a, b, k) = (d.dot(d), 2.0 * f.dot(d), f.dot(f) - r * r);
    if a.is_nan() || a <= 0.0 {
        return Vec::new();
    }
    let disc = b * b - 4.0 * a * k;
    let slack = ROUNDING * 16.0 * (b * b + (4.0 * a * (f.dot(f) + r * r)));
    if disc < -slack {
        return Vec::new();
    }
    let root = disc.max(0.0).sqrt();
    if root == 0.0 {
        return vec![-b / (2.0 * a)];
    }
    vec![(-b - root) / (2.0 * a), (-b + root) / (2.0 * a)]
}

/// Where segments `sa` and `sb` cross or touch: pairs of their parameters. Two lines, a line and
/// an arc, two arcs: in closed form, a hair past an end taken onto it. A line and a curve: the
/// curve's distance from the line on each of its spans, a Bernstein polynomial ([`roots`]). An arc
/// and a curve: the curve put into the arc's circle, `|N - c W|² - r² W²`, likewise. Two curves:
/// pieces of their spans halved until their hulls part or both are within [`CROSSING_FINE`] of
/// the curves' size.
fn meetings(
    sa: &Segment,
    sb: &Segment,
    budget: &mut Budget,
) -> Result<Vec<(f64, f64)>, Unresolved> {
    let swap = |v: Vec<(f64, f64)>| v.into_iter().map(|(x, y)| (y, x)).collect();
    Ok(match (sa, sb) {
        (&Segment::Line { start: p0, end: p1 }, &Segment::Line { start: q0, end: q1 }) => {
            let (d1, d2) = (p1 - p0, q1 - q0);
            let den = d1.cross(d2);
            if den.abs() <= 1e-15 * d1.length() * d2.length() {
                return Ok(Vec::new());
            }
            let (s, r) = ((q0 - p0).cross(d2) / den, (q0 - p0).cross(d1) / den);
            on(s).zip(on(r)).into_iter().collect()
        }
        (&Segment::Line { start, end }, &Segment::Arc { centre, .. }) => {
            let [r, ..] = arc_radius(sb);
            line_circle(start, end, centre, r)
                .into_iter()
                .filter_map(|s| {
                    let x = start + (end - start) * s;
                    let miss = arc_miss(sb, x - centre) * r;
                    (miss <= ON_OUTLINE).then(|| Some((on(s)?, arc_param(sb, x))))?
                })
                .collect()
        }
        (&Segment::Arc { centre: c1, .. }, &Segment::Arc { centre: c2, .. }) => {
            let ([r1, ..], [r2, ..]) = (arc_radius(sa), arc_radius(sb));
            let e = c2 - c1;
            let d = e.length();
            if d.is_nan() || d <= 0.0 {
                return Ok(Vec::new());
            }
            let a = (r1 * r1 - r2 * r2 + d * d) / (2.0 * d);
            let h2 = r1 * r1 - a * a;
            let slack = ROUNDING * 16.0 * (r1 * r1 + r2 * r2 + d * d);
            if h2 < -slack {
                return Ok(Vec::new());
            }
            let h = h2.max(0.0).sqrt();
            let u = e * (1.0 / d);
            let base = c1 + u * a;
            let pts = if h == 0.0 {
                vec![base]
            } else {
                vec![base + u.perp() * h, base - u.perp() * h]
            };
            pts.into_iter()
                .filter(|x| {
                    arc_miss(sa, *x - c1) * r1 <= ON_OUTLINE
                        && arc_miss(sb, *x - c2) * r2 <= ON_OUTLINE
                })
                .map(|x| (arc_param(sa, x), arc_param(sb, x)))
                .collect()
        }
        (&Segment::Line { start, end }, _) => line_meetings(start, end, sb, budget)?
            .into_iter()
            .filter_map(|(r, v)| Some((on(r)?, v)))
            .collect(),
        (_, Segment::Line { .. }) => swap(meetings(sb, sa, budget)?),
        (&Segment::Arc { centre, .. }, _) => circle_meetings(sa, centre, sb, budget)?,
        (_, Segment::Arc { .. }) => swap(meetings(sb, sa, budget)?),
        _ => {
            let (ka, kb) = (spans(sa), spans(sb));
            let size = |h: &H| match point_of(*h) {
                Some(p) => p.x.abs().max(p.y.abs()),
                None => 0.0,
            };
            let scale = ka.iter().chain(&kb).flatten().map(size).fold(1.0, f64::max);
            let mut out = Vec::new();
            for ca in &ka {
                for cb in &kb {
                    for (x, y) in span_crossings(ca, cb, scale, budget)? {
                        if let (Some(pa), Some(pb)) = (span_point(ca, x), span_point(cb, y)) {
                            out.push((seg_param(sa, x, pa), seg_param(sb, y, pb)));
                        }
                    }
                }
            }
            out
        }
    })
}

/// An arc's radius, start angle and sweep ([`arc_angles`]); NaNs for any other segment.
fn arc_radius(s: &Segment) -> [f64; 3] {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => arc_angles(centre, start, end, sense),
        _ => [f64::NAN; 3],
    }
}

/// Where the line from `a` to `b` meets the curve `s`: each place's parameter on the line's own
/// line and on `s`.
fn line_meetings(
    a: Point2,
    b: Point2,
    s: &Segment,
    budget: &mut Budget,
) -> Result<Vec<(f64, f64)>, Unresolved> {
    let d = b - a;
    let len2 = d.dot(d);
    if len2.is_nan() || len2 <= 0.0 {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for c in spans(s) {
        // Each control point's distance from the line times its weight and the line's length.
        let g: Vec<f64> = c
            .iter()
            .map(|&[x, y, w]| d.cross(Vec2::new(x - a.x * w, y - a.y * w)))
            .collect();
        let size = d.length()
            * c.iter()
                .map(|&[x, y, w]| x.abs() + y.abs() + (a.x.abs() + a.y.abs()) * w.abs())
                .fold(0.0, f64::max);
        for x in roots(&g, size, budget)? {
            if let Some(p) = span_point(&c, x) {
                out.push(((p - a).dot(d) / len2, seg_param(s, x, p)));
            }
        }
    }
    Ok(out)
}

/// Where the arc `arc` about `centre` meets the curve `s`: the curve's spans put into the
/// circle's equation, `(X - cx W)² + (Y - cy W)² - r² W²`, and each root kept where it lies on
/// the arc.
fn circle_meetings(
    arc: &Segment,
    centre: Point2,
    s: &Segment,
    budget: &mut Budget,
) -> Result<Vec<(f64, f64)>, Unresolved> {
    let [r, ..] = arc_radius(arc);
    let mut out = Vec::new();
    for c in spans(s) {
        let dx: Vec<f64> = c.iter().map(|&[x, _, w]| x - centre.x * w).collect();
        let dy: Vec<f64> = c.iter().map(|&[_, y, w]| y - centre.y * w).collect();
        let w: Vec<f64> = c.iter().map(|&[_, _, w]| w * r).collect();
        let g: Vec<f64> = bern_mul(&dx, &dx)
            .iter()
            .zip(bern_mul(&dy, &dy))
            .zip(bern_mul(&w, &w))
            .map(|((a, b), k)| a + b - k)
            .collect();
        let size = c
            .iter()
            .map(|&[x, y, w]| {
                let far = x.abs() + y.abs() + (centre.x.abs() + centre.y.abs() + r) * w.abs();
                far * far
            })
            .fold(0.0, f64::max);
        for x in roots(&g, size, budget)? {
            if let Some(p) = span_point(&c, x)
                && arc_miss(arc, p - centre) * r <= ON_OUTLINE
            {
                out.push((arc_param(arc, p), seg_param(s, x, p)));
            }
        }
    }
    Ok(out)
}

/// Where spans `a` and `b` cross or touch: pairs of their parameters. A span lies within the
/// hull of its control points, so two pieces are apart where their boxes are, or where one lies
/// wholly to one side of the band the other's control points take across its chord ([`apart`]).
/// Pieces not apart are halved, the larger first, each pair charged to `budget`, until both are
/// within [`CROSSING_FINE`] of the curves' size (`scale`): their middles are where they meet.
///
/// # Errors
/// [`Unresolved`] past [`CROSSING_PAIRS`] pairs (curves that run along each other) or the budget.
fn span_crossings(
    a: &[H],
    b: &[H],
    scale: f64,
    budget: &mut Budget,
) -> Result<Vec<(f64, f64)>, Unresolved> {
    let fine = CROSSING_FINE * scale;
    let margin = ROUNDING * scale;
    let points = |c: &[H]| {
        c.iter()
            .map(|h| point_of(*h))
            .collect::<Option<Vec<Point2>>>()
    };
    let mid = |r: [f64; 2]| 0.5 * (r[0] + r[1]);
    let half = |p: H, q: H| toward(p, q, 0.5);
    let mut out = Vec::new();
    let mut todo = vec![(a.to_vec(), [0.0, 1.0], b.to_vec(), [0.0, 1.0])];
    let mut looked = 0usize;
    while let Some((pa, ra, pb, rb)) = todo.pop() {
        let (Some(qa), Some(qb)) = (points(&pa), points(&pb)) else {
            return Err(Unresolved);
        };
        if apart(&qa, &qb, margin) || apart(&qb, &qa, margin) {
            continue;
        }
        let size =
            |q: &[Point2]| Extent2d::hull(q.iter().copied()).map_or(0.0, |e| e.size().length());
        let (sa, sb) = (size(&qa), size(&qb));
        looked += 1;
        charge(budget)?;
        if looked > CROSSING_PAIRS {
            return Err(Unresolved);
        }
        if sa <= fine && sb <= fine {
            out.push((mid(ra), mid(rb)));
            continue;
        }
        if sa >= sb {
            let (before, after) = split(&pa, half);
            todo.push((after, [mid(ra), ra[1]], pb.clone(), rb));
            todo.push((before, [ra[0], mid(ra)], pb, rb));
        } else {
            let (before, after) = split(&pb, half);
            todo.push((pa.clone(), ra, after, [mid(rb), rb[1]]));
            todo.push((pa, ra, before, [rb[0], mid(rb)]));
        }
    }
    Ok(out)
}

/// Whether the piece of a curve whose control points are `qb` lies apart from the one whose
/// control points are `qa`: their boxes apart, or every point of `qb` past the band the points of
/// `qa` take across the chord of `qa`, on one side. `margin` (mm) allows for rounding.
fn apart(qa: &[Point2], qb: &[Point2], margin: f64) -> bool {
    let (Some(&s), Some(&e), Some(ba), Some(bb)) = (
        qa.first(),
        qa.last(),
        Extent2d::hull(qa.iter().copied()),
        Extent2d::hull(qb.iter().copied()),
    ) else {
        return true;
    };
    if ba.x_min() - margin > bb.x_max()
        || bb.x_min() > ba.x_max() + margin
        || ba.y_min() - margin > bb.y_max()
        || bb.y_min() > ba.y_max() + margin
    {
        return true;
    }
    let Some(chord) = (e - s).normalized() else {
        return false;
    };
    let across = (*chord).perp();
    let side = |p: &Point2| (*p - s).dot(across);
    let (lo, hi) = qa
        .iter()
        .map(side)
        .fold((0.0_f64, 0.0_f64), |(lo, hi), x| (lo.min(x), hi.max(x)));
    qb.iter().all(|p| side(p) > hi + margin) || qb.iter().all(|p| side(p) < lo - margin)
}

/// The boxes of `segs`, each widened by [`ON_OUTLINE`], with the places of those that have one.
fn boxes(segs: &[Segment]) -> (Vec<usize>, Vec<Extent2d>) {
    segs.iter()
        .enumerate()
        .filter_map(|(i, s)| Some((i, s.bounds()?.expanded(ON_OUTLINE)?)))
        .unzip()
}

/// Where the edges of `a` cross those of `b`: each crossing's edges, parameters and point. The
/// pairs of edges to test are those whose boxes meet, from a [`BoxTree`] of each run's boxes;
/// each pair is charged to `budget`. Every place two edges meet is found on the edges
/// ([`meetings`]), followed onto both by Newton's method, and kept once where they meet within
/// [`ON_OUTLINE`].
///
/// # Errors
/// [`Unresolved`] where a pair's meetings are, or the budget is spent.
pub(crate) fn crossings(
    a: &[Segment],
    b: &[Segment],
    budget: &mut Budget,
) -> Result<Vec<Crossing>, Unresolved> {
    let ((ia_of, ea), (ib_of, eb)) = (boxes(a), boxes(b));
    let pairs = BoxTree::new(&ea).pairs(&BoxTree::new(&eb), 0.0);
    let mut out: Vec<Crossing> = Vec::new();
    for (i, k) in pairs {
        let (Some(&ia), Some(&ib)) = (ia_of.get(i), ib_of.get(k)) else {
            continue;
        };
        let (Some(sa), Some(sb)) = (a.get(ia), b.get(ib)) else {
            continue;
        };
        charge(budget)?;
        for (mut u, mut v) in meetings(sa, sb, budget)? {
            // Onto the edges themselves: Newton on a(u) = b(v).
            for _ in 0..NEWTON_STEPS {
                let f = sa.at(u) - sb.at(v);
                let (du, dv) = (sa.derivative_at(u), sb.derivative_at(v));
                let det = du.cross(-dv);
                if f.length() <= 1e-13 || det.abs() <= 1e-300 {
                    break;
                }
                let (step_u, step_v) = ((-f).cross(-dv) / det, du.cross(-f) / det);
                (u, v) = ((u + step_u).clamp(0.0, 1.0), (v + step_v).clamp(0.0, 1.0));
            }
            let x = sa.at(u);
            let fresh = out.iter().all(|c| c.at.distance(x) > ON_OUTLINE);
            if x.distance(sb.at(v)) <= ON_OUTLINE && fresh {
                out.push(Crossing {
                    ia,
                    u,
                    ib,
                    v,
                    at: x,
                });
            }
        }
    }
    Ok(out)
}

/// The parameters of `s` where it runs square to `way`: where it reaches furthest along `way` or
/// against it between its ends. The roots of `D · way`, `D = N' W - N W'` its rate times `W²`.
/// None for a line; an arc's are its circle's ([`extremes`]).
///
/// # Errors
/// As [`roots`].
pub(crate) fn square_to(
    s: &Segment,
    way: Vec2,
    budget: &mut Budget,
) -> Result<Vec<f64>, Unresolved> {
    if matches!(s, Segment::Line { .. } | Segment::Arc { .. }) {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for c in spans(s) {
        let ([dx, dy], size) = rate_numerator(&c);
        let g: Vec<f64> = dx
            .iter()
            .zip(&dy)
            .map(|(x, y)| x * way.x + y * way.y)
            .collect();
        for x in roots(&g, size * way.length(), budget)? {
            out.push(match span_point(&c, x) {
                Some(at) => seg_param(s, x, at),
                None => x,
            });
        }
    }
    Ok(out)
}

/// The parameter of `s` nearest `p`, and how far it lies: a line's foot, an arc's from the angle,
/// any other curve's among its ends and the roots of `(N - p W) · D` ([`square_to`]'s `D`).
///
/// # Errors
/// As [`roots`].
pub(crate) fn nearest(
    s: &Segment,
    p: Point2,
    budget: &mut Budget,
) -> Result<(f64, f64), Unresolved> {
    let t = match *s {
        Segment::Line { start, end } => {
            let d = end - start;
            let l2 = d.dot(d);
            if l2 > 0.0 {
                ((p - start).dot(d) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            }
        }
        Segment::Arc { .. } => arc_param(s, p),
        _ => {
            let mut best = (0.0, s.start().distance(p));
            let mut consider = |t: f64| {
                let d = s.at(t).distance(p);
                if d < best.1 {
                    best = (t, d);
                }
            };
            consider(1.0);
            for c in spans(s) {
                let ([dx, dy], size) = rate_numerator(&c);
                let ex: Vec<f64> = c.iter().map(|&[x, _, w]| x - p.x * w).collect();
                let ey: Vec<f64> = c.iter().map(|&[_, y, w]| y - p.y * w).collect();
                let g: Vec<f64> = bern_mul(&ex, &dx)
                    .iter()
                    .zip(bern_mul(&ey, &dy))
                    .map(|(a, b)| a + b)
                    .collect();
                let far = c
                    .iter()
                    .map(|&[x, y, w]| x.abs() + y.abs() + (p.x.abs() + p.y.abs()) * w.abs())
                    .fold(0.0, f64::max);
                for x in roots(&g, size * far, budget)? {
                    // an ellipse's spans are its conic pieces: the root's point read back as
                    // the segment's own parameter
                    match span_point(&c, x) {
                        Some(at) => consider(seg_param(s, x, at)),
                        None => consider(x),
                    }
                }
            }
            return Ok(best);
        }
    };
    Ok((t, s.at(t).distance(p)))
}

/// Where `p` lies on a loop, within `tol`: its segment's place in the loop plus the parameter
/// along it ([`nearest`]), so that places compare along the loop. `None` where it is further.
///
/// # Errors
/// As [`roots`].
pub(crate) fn place_on(
    segs: &[Segment],
    p: Point2,
    tol: f64,
    budget: &mut Budget,
) -> Result<Option<f64>, Unresolved> {
    let mut best: Option<(f64, f64)> = None;
    for (k, s) in segs.iter().enumerate() {
        if s.bounds().and_then(|h| h.expanded(tol)).is_none_or(|h| {
            p.x < h.x_min() || p.x > h.x_max() || p.y < h.y_min() || p.y > h.y_max()
        }) {
            continue;
        }
        let (t, d) = nearest(s, p, budget)?;
        if d <= tol && best.is_none_or(|b| d < b.1) {
            best = Some((k as f64 + t, d));
        }
    }
    Ok(best.map(|b| b.0))
}

/// The points of `s` furthest along each of `ways` and against them, with its ends: a line's
/// ends; an arc's ends and its circle's points along each way that it passes; any other curve's
/// control points, which reach at least as far as it does.
pub(crate) fn extremes(s: &Segment, ways: &[Vec2]) -> Vec<Point2> {
    match *s {
        Segment::Line { start, end } => vec![start, end],
        Segment::Arc { centre, .. } => {
            let [r, ..] = arc_radius(s);
            let mut pts = vec![s.start(), s.end()];
            for w in ways.iter().filter_map(|w| w.normalized()) {
                pts.extend(
                    [*w, -*w]
                        .into_iter()
                        .filter(|d| arc_miss(s, *d) == 0.0)
                        .map(|d| centre + d * r),
                );
            }
            pts
        }
        _ => s.control_points(),
    }
}

/// How long `s` is at the most: an arc's length, an ellipse arc's [`Segment::length_bound`],
/// any other segment's control polygon.
pub(crate) fn reach(s: &Segment) -> f64 {
    if let Segment::Arc { .. } = s {
        let [r, _, sweep] = arc_radius(s);
        r * sweep.abs()
    } else if let Segment::Ellipse { .. } = s {
        s.length_bound()
    } else {
        let c = s.control_points();
        c.iter()
            .zip(c.iter().skip(1))
            .map(|(p, q)| p.distance(*q))
            .sum()
    }
}

/// The part of `s` from parameter `t0` to `t1`; `None` where that is no part.
pub(crate) fn part(s: &Segment, t0: f64, t1: f64) -> Option<Segment> {
    if t1.is_nan() || t0.is_nan() || t1 <= t0 {
        return None;
    }
    // A line's part is made from its points at the two parameters: splitting twice rounds its
    // ends (the pin's #18650 fix).
    if let Segment::Line { .. } = s {
        return Some(Segment::Line {
            start: s.at(t0),
            end: s.at(t1),
        });
    }
    let right = if t0 > 0.0 { s.split_at(t0)?.1 } else { *s };
    let t = if t0 > 0.0 { (t1 - t0) / (1.0 - t0) } else { t1 };
    if t >= 1.0 {
        Some(right)
    } else {
        Some(right.split_at(t)?.0)
    }
}

/// The stretch of a loop from place `from` to place `to` the way it runs (see [`place_on`]), each
/// piece with the index of the segment it is of; nothing where they are one place.
pub(crate) fn portion(segs: &[Segment], from: f64, to: f64) -> Vec<(Segment, usize)> {
    let n = segs.len();
    let total = n as f64;
    let snap = |x: f64| {
        if (x - x.round()).abs() < 1e-9 {
            x.round()
        } else {
            x
        }
    };
    let (from, mut to) = (snap(from).rem_euclid(total), snap(to).rem_euclid(total));
    if (to - from).abs() < 1e-9 {
        return Vec::new();
    }
    if to < from {
        to += total;
    }
    let mut out = Vec::new();
    let mut x = from;
    while to - x > 1e-9 {
        let k = x.floor();
        let end = (k + 1.0).min(to);
        let i = (k as usize).checked_rem(n).unwrap_or(0);
        if let Some(piece) = segs.get(i).and_then(|s| part(s, x - k, end - k)) {
            out.push((piece, i));
        }
        x = end;
    }
    out
}

/// A line along `frame`'s way at `level` across it, long enough to pass every point of `s`.
pub(crate) fn line_past(
    s: &Segment,
    origin: Point2,
    along: Vec2,
    toward: Vec2,
    level: f64,
) -> Segment {
    let b = s.bounds();
    let far = b.map_or(1.0, |b| {
        (b.min() - origin).length() + b.size().length() + 1.0
    });
    let o = origin + toward * level;
    Segment::Line {
        start: o - along * far,
        end: o + along * far,
    }
}

#[cfg(test)]
mod tests {
    #![allow(
        clippy::unwrap_used,
        clippy::indexing_slicing,
        clippy::cast_precision_loss
    )]
    use super::*;

    /// A zigzag of `n` lines from `(0, y)` rising and falling by `h` every `step`.
    fn zigzag(n: usize, y: f64, h: f64, step: f64) -> Vec<Segment> {
        (0..n)
            .map(|i| {
                let (x0, x1) = (i as f64 * step, (i + 1) as f64 * step);
                let (y0, y1) = if i % 2 == 0 { (y, y + h) } else { (y + h, y) };
                Segment::Line {
                    start: Point2::new(x0, y0),
                    end: Point2::new(x1, y1),
                }
            })
            .collect()
    }

    /// The box tree's crossings are those of every pair of edges, and it tests far fewer pairs.
    #[test]
    fn the_box_tree_finds_every_pairs_crossings() {
        let (n, step) = (64, 1.0);
        let a = zigzag(n, 0.0, 1.0, step);
        let mut b = zigzag(n, 0.5, -1.0, step * 0.97);
        let c = Point2::new(30.0, 0.5);
        for (s, e) in [
            (c + Vec2::new(3.0, 0.0), c - Vec2::new(3.0, 0.0)),
            (c - Vec2::new(3.0, 0.0), c + Vec2::new(3.0, 0.0)),
        ] {
            b.push(Segment::Arc {
                centre: c,
                start: s,
                end: e,
                sense: scx_num::frame::Sense::Forward,
            });
        }
        b.push(Segment::cubic(
            Point2::new(5.0, -2.0),
            Point2::new(15.0, 4.0),
            Point2::new(25.0, -3.0),
            Point2::new(45.0, 2.0),
        ));
        let mut budget = Budget::new(1 << 24);
        let found = crossings(&a, &b, &mut budget).unwrap();
        let tested = budget.used();
        let mut brute: Vec<Point2> = Vec::new();
        let mut every = Budget::new(1 << 24);
        for sa in &a {
            for sb in &b {
                for (u, _) in meetings(sa, sb, &mut every).unwrap() {
                    let x = sa.at(u);
                    if brute.iter().all(|c| c.distance(x) > ON_OUTLINE) {
                        brute.push(x);
                    }
                }
            }
        }
        assert!(!brute.is_empty());
        assert_eq!(found.len(), brute.len());
        for c in &found {
            assert!(brute.iter().any(|p| p.distance(c.at) <= 1e-9));
        }
        let all = (a.len() * b.len()) as u64;
        assert!(tested < all / 8, "{tested} units against {all} pairs");
    }

    /// Two unit circles a unit apart (each drawn as two half arcs) cross at `(1/2, +-sqrt 3 / 2)`,
    /// twice and no more; each crossing's parameters reach that point on both.
    #[test]
    fn two_circles_cross_where_they_should() {
        let circle = |c: Point2| {
            let (e, w) = (c + Vec2::new(1.0, 0.0), c - Vec2::new(1.0, 0.0));
            [(e, w), (w, e)].map(|(start, end)| Segment::Arc {
                centre: c,
                start,
                end,
                sense: scx_num::frame::Sense::Forward,
            })
        };
        let (a, b) = (circle(Point2::new(0.0, 0.0)), circle(Point2::new(1.0, 0.0)));
        let found = crossings(&a, &b, &mut Budget::new(1 << 20)).unwrap();
        let h = 3.0_f64.sqrt() / 2.0;
        assert_eq!(found.len(), 2, "{found:?}");
        for want in [Point2::new(0.5, h), Point2::new(0.5, -h)] {
            let c = found.iter().find(|c| c.at.distance(want) < 1e-12).unwrap();
            assert!(a[c.ia].at(c.u).distance(want) < 1e-12, "{c:?}");
            assert!(b[c.ib].at(c.v).distance(want) < 1e-12, "{c:?}");
        }
    }
}
