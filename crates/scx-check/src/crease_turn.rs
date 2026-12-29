// Written for solidcorex. Apache-2.0.
//! The corner a crossing turns where it runs over a crease of one of its two surfaces (row
//! PF11407), and which readings of tests 8, 13 and 14 it explains.
//!
//! A net with a crease (a tent's ridge) crossed by a wall: the crossing itself has a corner `X`
//! on the crease, and an edge within `a` of it turns there as sharply. The check names the
//! crease on its face ([`Flaw::Crease`](scx_surface::Flaw::Crease)); the edge's turn is no
//! second fault.
//!
//! **How far from the corner.** Let the crossing's arms leave `X` along `d-` and `d+`, a turn
//! of `theta`. The gentlest way round within `a` is the arc that touches both arms moved out by
//! `a` and passes `a` inside `X`: `R (sec(theta/2) - 1) = a + a sec(theta/2)`, so `R = a
//! cot^2(theta/4)`. It joins the moved arm `R tan(theta/2)` from the moved corner, which lies `a
//! tan(theta/2)` behind `X` along the arm, so `L = (R - a) tan(theta/2) = 2 a cot(theta/4)` from
//! `X`, about `8 a / theta`. Past `L` a curve within `a` can run as straight as the arm: nothing
//! sharp there is the crease's. Within it the curve has to turn by `theta`, on a radius of `R`
//! at the most somewhere, and a sharper turn is only nearer the true corner.
//!
//! A reading is the crease's only where all of these hold:
//!
//! 1. the edge is a recorded crossing of its two faces ([`reads_knees`], or one the Boolean traced
//!    owing [`Owed::ScxRetry`], whose debt is the way it was found, not how near it lies; it is
//!    then listed as unchecked owing that) and both faces' points at `t` are within its accuracy
//!    ([`crate::knee`], condition 2);
//! 2. `X` is a common point of the crease's iso line and the other surface, solved from the two
//!    surfaces; the surface's own check calls the knot line creased
//!    ([`scx_surface::creased_at`]); and `theta` is over the half degree that test asks of a
//!    crease;
//! 3. the place read is within `hypot(L, a)` of `X`. `a` is the edge's accuracy (for a trim's
//!    image with the use's own bound), and no more than the body's resolution: a loosely
//!    recorded edge is not excused over a longer stretch (nor less than the rounding of its
//!    place). At the least turn and the resolution
//!    `1e-5` the window is `9.2e-3` mm, the longest there is;
//! 4. the curve passes `X` from one arm to the other, both its ends further away than the window;
//! 5. `theta` is under a right angle, and the curve, and a trim's image where one is judged, heads
//!    along the crossing all over the window: the angles to `d-` and to `d+` add up to `2 theta` at
//!    the most. Inside the turn they add up to `theta`; a cubic span from one arm to the other heads
//!    past an arm by a third of `theta` (`5/3 theta`). Such a direction is within `theta` of the
//!    line half way between the arms, so both go forward along that line everywhere, and a hook or a
//!    fold back is a fault within the window too. From a right angle up directions that go back would
//!    pass, and the finding stays;
//! 6. the arms are shown straight over the window: the edge's curve, which is within `a` of the
//!    crossing, stays within `1.5 a` of the two straight arms from `X`. (Where the crossing's
//!    curvature `k` at `X` has `8 k L > theta` that is not tried.);
//! 7. over the stretch neither face's trim, nor as much again of its box to every side, meets
//!    another full knot line of its surface or leaves the net.
//!
//! **Basis.** As a knee's: the record and the surfaces' own jets, rounding aside. Conditions 5 to 7
//! are bounds over the whole stretch, not readings of samples: a piece between knots is within its
//! Taylor terms' magnitudes of its middle, the trim's image by [`scx_surface::certify_heading`]. A
//! piece that does not settle is halved, [`HEADING_PIECES`] at the most. What is not settled so,
//! and a rational curve or trim, keeps its finding. (A turn that stays within the cone of condition
//! 5 is not told from the corner's, however sharp: within the window it is no further from the
//! crossing than the corner is.)
//!
//! **Work.** Asked only of a failed reading that is no true knee, on an edge with a net beside it.
//! Paid for before it is done: a unit for each knot, weight or control point gone over, for each
//! piece enclosed and for each bounded step. A cut-off is no answer ([`Halted`]).

use scx_brep::{Edge, EdgeShape};
use scx_curve::{Curve, Curve2, PropertyError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath::{hypot, tan};
use scx_num::interval::{Ivl, round_up};
use scx_num::tol::rounding_of_copies;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, MAX_ORDER, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::one_to_one::Halted;
use scx_surface::{
    HEADING_PIECES, Surface, certify_heading, creased_at, heads_within, meet_curvature,
};

use crate::knee::{Foot, feet, reads_knees};

/// The least turn of a crossing that counts as a corner: the half degree by which test 4 asks a
/// crease's tangents to turn ([`scx_surface::creased_at`]).
const LEAST_TURN_DEG: f64 = 0.5;

/// A crossing's corner on a crease (module docs).
struct Corner {
    at: Point3,
    /// The unit directions of the crossing before and after the crease, across it.
    arms: [Vec3; 2],
    turn: f64,
    /// The arms' greater curvature.
    bend: f64,
}

/// The stretch of an edge that rounds a corner: its ends' parameters, outside the window, and
/// whether the edge runs from the first arm to the second.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Stretch {
    pub(crate) over: [f64; 2],
    forward: bool,
}

/// A reading to judge: at the edge's parameter `at`, of a curve that is at `place` there:
/// the edge's curve, or the image of `trim`, a trim and its surface, within `slack` of it.
pub(crate) struct Reading<'a> {
    pub(crate) at: f64,
    pub(crate) place: Point3,
    pub(crate) trim: Option<(&'a NurbsCurve<2>, &'a Surface)>,
    pub(crate) slack: f64,
}

/// A cut-off, as an error of the curve's shape check.
pub(crate) fn cut_off(h: Halted) -> PropertyError {
    match h {
        Halted::Exhausted(e) => PropertyError::Exhausted(e),
        Halted::Stopped => PropertyError::Stopped,
    }
}

/// Charges `units` before the work they stand for (module docs, the work).
fn pay(units: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halted> {
    stop.check().map_err(|_| Halted::Stopped)?;
    budget.charge(units as u64).map_err(Halted::Exhausted)
}

/// The stretch of `edge` round the corner that explains `reading`, on a body of resolution
/// `res`, mm; `None` where no crease does (module docs).
///
/// # Errors
///
/// [`Halted`], before the work that `budget` cannot pay for or once `stop` is set: no answer.
pub(crate) fn round(
    edge: Edge<'_>,
    reading: &Reading<'_>,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Stretch>, Halted> {
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        return Ok(None);
    };
    let Some(basis) = edge.accuracy().map(|a| &a.basis) else {
        return Ok(None);
    };
    let retried = matches!(
        basis.lead(),
        Basis::Sampled {
            owed: Owed::ScxRetry,
        }
    );
    if !retried && !reads_knees(basis) {
        return Ok(None);
    }
    let Some(([a, b], acc)) = feet(edge, reading.at) else {
        return Ok(None);
    };
    let rounding = rounding_of_copies(reading.place.max_dimension()).mm();
    let slack = (acc + reading.slack).max(rounding).min(res);
    for (on, by) in [(a, b), (b, a)] {
        let Surface::Nurbs(net) = on.surface else {
            continue;
        };
        for axis in [ParamAxis::U, ParamAxis::V] {
            let from = if axis == ParamAxis::U {
                on.uv.x
            } else {
                on.uv.y
            };
            let near = |k: f64| (k - from).abs();
            pay(net.knots(axis).len(), budget, stop)?;
            let Some(knot) = full_knots(net, axis).min_by(|&p, &q| near(p).total_cmp(&near(q)))
            else {
                continue;
            };
            // each of the two below is a bounded number of readings
            pay(2, budget, stop)?;
            let Some(corner) = corner(net, on, by, axis, knot, slack) else {
                continue;
            };
            let long = 2.0 * slack / tan(corner.turn / 4.0);
            let window = hypot(long, slack);
            let within = |p: Point3| p.distance(corner.at) <= window;
            if !within(reading.place)
                || !within(curve.point(reading.at))
                || 8.0 * corner.bend * long > corner.turn
            {
                continue;
            }
            let Some(found) = stretch(edge, reading.at, &corner, window) else {
                continue;
            };
            if !alone(
                on.surface,
                on.trim,
                Some((axis, knot)),
                found.over,
                budget,
                stop,
            )? || !alone(by.surface, by.trim, None, found.over, budget, stop)?
                || !along(curve, &corner, &found, slack, budget, stop)?
            {
                continue;
            }
            if let Some((trim, surface)) = reading.trim {
                let (arms, spread) = (corner.arms_of(&found), 2.0 * corner.turn);
                if certify_heading(trim, surface, found.over, arms, spread, budget, stop)?.is_err()
                {
                    continue;
                }
            }
            // last, as it reads iso lines of the whole net
            pay(net.points().points().len(), budget, stop)?;
            if creased_at(net, axis, knot) {
                return Ok(Some(found));
            }
        }
    }
    Ok(None)
}

/// The interior knots of `axis` repeated at least the degree: where a net may crease.
fn full_knots(s: &NurbsSurface<3>, axis: ParamAxis) -> impl Iterator<Item = f64> + '_ {
    let p = s.degree(axis);
    let ends = s.knot_vector(axis).domain();
    s.knot_vector(axis)
        .breakpoints()
        .filter(move |&(k, m)| m >= p && k > ends.min() && k < ends.max())
        .map(|(k, _)| k)
}

/// Whether `trim`, on `surface`, over `over`, and as much again of its box to every side, meets no full
/// knot line of its surface's net but `but`, and stays on the net: `false` where that is not proved.
fn alone(
    surface: &Surface,
    trim: &Curve2,
    but: Option<(ParamAxis, f64)>,
    over: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let Some(net) = surface.net() else {
        return Ok(true);
    };
    // the spans whose control points the enclosure reads
    let spans = match trim {
        Curve2::Nurbs(n) => {
            let below = |t: f64| n.knots().partition_point(|&k| k < t);
            1 + below(over[1]).saturating_sub(below(over[0]))
        }
        Curve2::OnChart(on) => on.spans_over(over[0], over[1]),
        _ => 1,
    };
    pay(spans, budget, stop)?;
    let held = trim.enclose_over(over[0], over[1]);
    for (axis, x) in [(ParamAxis::U, held.x), (ParamAxis::V, held.y)] {
        let wide = x.hi - x.lo;
        let (lo, hi) = (x.lo - wide, x.hi + wide);
        let ends = net.knot_vector(axis).domain();
        // (written to accept: a NaN fails)
        let inside = ends.min() < lo && hi < ends.max();
        if !inside {
            return Ok(false);
        }
        let knots = net.knots(axis);
        let (i, j) = (
            knots.partition_point(|&k| k < lo),
            knots.partition_point(|&k| k <= hi),
        );
        pay(j - i, budget, stop)?;
        let met = knots.get(i..j).unwrap_or_default();
        let full = |run: &[f64]| run.len() >= net.degree(axis);
        let mut runs = met.chunk_by(|a, b| a == b).filter(|run| full(run));
        if runs.any(|run| run.first().is_some_and(|&k| but != Some((axis, k)))) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The corner at the crossing of the iso line `knot` of `axis` of `net` (the surface of `on`)
/// with `by`'s surface, solved from the two feet to well within `slack`.
fn corner(
    net: &NurbsSurface<3>,
    on: Foot<'_>,
    by: Foot<'_>,
    axis: ParamAxis,
    knot: f64,
    slack: f64,
) -> Option<Corner> {
    let across_u = axis == ParamAxis::U;
    let line = |w: f64| {
        if across_u {
            Point2::new(knot, w)
        } else {
            Point2::new(w, knot)
        }
    };
    let other = if across_u { ParamAxis::V } else { ParamAxis::U };
    let ends = net.knot_vector(other).domain();
    // the iso line and the other surface, by Newton steps: `A dw - B du - C dv = gap`
    let mut w = if across_u { on.uv.y } else { on.uv.x };
    let mut uv = by.uv;
    let mut met = false;
    for _ in 0..8 {
        if !(ends.min()..=ends.max()).contains(&w) {
            return None;
        }
        let jet = on.surface.jet::<1>(line(w), [Approach::Below; 2]);
        let a = if across_u {
            jet.get(0, 1)?
        } else {
            jet.get(1, 0)?
        };
        let jet = by.surface.jet::<1>(uv, [Approach::Below; 2]);
        let (b, c) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let gap = by.surface.point(uv) - on.surface.point(line(w));
        // well below the accuracy, or as near as two readings of one place are
        let rounding = rounding_of_copies(on.surface.point(line(w)).max_dimension()).mm();
        met = gap.length() <= rounding.max(slack / 64.0);
        let n = b.cross(c);
        let dw = gap.dot(n) / a.dot(n);
        let left = a * dw - gap;
        let du = left.dot(c.cross(n)) / b.dot(c.cross(n));
        let dv = left.dot(b.cross(n)) / c.dot(b.cross(n));
        if !(dw.is_finite() && du.is_finite() && dv.is_finite()) {
            return None;
        }
        if met {
            break;
        }
        w += dw;
        uv = Point2::new(uv.x + du, uv.y + dv);
    }
    if !met {
        return None;
    }
    let at = line(w);
    let square = by.surface.normal(uv, [Approach::Below; 2])?.as_vec();
    let mut bend = 0.0_f64;
    let mut arm = |side: Approach| -> Option<Vec3> {
        let sides = if across_u {
            [side, Approach::Below]
        } else {
            [Approach::Below, side]
        };
        let jet = on.surface.jet::<1>(at, sides);
        let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let (out, other) = if across_u { (su, sv) } else { (sv, su) };
        let n = su.cross(sv).normalized()?.as_vec();
        let d = n.cross(square).normalized()?.as_vec();
        // the way over the crease from below: `d = p out + q other` with `p > 0`
        let p = d.dot(other.cross(n)) / out.dot(other.cross(n));
        bend = bend.max(meet_curvature(on.surface, at, by.surface, uv, sides)?);
        if p > 0.0 {
            Some(d)
        } else if p < 0.0 {
            Some(-d)
        } else {
            None
        }
    };
    let arms = [arm(Approach::Below)?, arm(Approach::Above)?];
    let turn = arms[0].angle_between(arms[1]).ok()?;
    let turns = turn > LEAST_TURN_DEG.to_radians() && turn < core::f64::consts::FRAC_PI_2;
    turns.then_some(Corner {
        at: on.surface.point(at),
        arms,
        turn,
        bend,
    })
}

impl Corner {
    /// The arms as a curve on `round` heads along them, either way round.
    fn arms_of(&self, round: &Stretch) -> [Vec3; 2] {
        self.arms.map(|d| if round.forward { d } else { -d })
    }
}

/// The stretch of `curve` about `t` within `window` of the corner, its ends just outside;
/// `None` where it reaches an end of the edge first, or does not pass from one arm to the other
/// (condition 4).
fn stretch(edge: Edge<'_>, t: f64, corner: &Corner, window: f64) -> Option<Stretch> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let ends = [interval.min(), interval.max()];
    let outside = |s: f64| curve.point(s).distance(corner.at) > window;
    // the first place outside on the way to `end`, steps doubled, then halved between
    let out = |end: f64| {
        let mut step = (end - t) * f64::EPSILON;
        // it would never grow
        if step == 0.0 {
            return None;
        }
        let mut inside = t;
        let mut s = t + step;
        while !outside(s) {
            if s == end {
                return None;
            }
            inside = s;
            step *= 2.0;
            s = if step.abs() < (end - t).abs() {
                t + step
            } else {
                end
            };
        }
        for _ in 0..52 {
            let mid = 0.5 * inside + 0.5 * s;
            if outside(mid) {
                s = mid;
            } else {
                inside = mid;
            }
        }
        Some(s)
    };
    if !(ends[0] < t && t < ends[1]) {
        return None;
    }
    let over = [out(ends[0])?, out(ends[1])?];
    let [from, to] = over.map(|s| curve.point(s) - corner.at);
    let [back, on] = corner.arms;
    let forward = to.dot(on) > 0.0 && from.dot(back) < 0.0;
    let reversed = from.dot(on) > 0.0 && to.dot(back) < 0.0;
    (forward != reversed).then_some(Stretch { over, forward })
}

/// Whether `curve` is proved, all over `round`, to head along the crossing and to stay within `1.5
/// slack` of the corner's two straight arms (conditions 5 and 6; module docs, the basis).
fn along(
    curve: &Curve,
    corner: &Corner,
    round: &Stretch,
    slack: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let Curve::Nurbs(c) = curve else {
        return Ok(false);
    };
    if let Some(w) = c.weights() {
        pay(w.len(), budget, stop)?;
        if w.iter().any(|&x| x != 1.0) {
            return Ok(false);
        }
    }
    let Some(mut pieces) = spans_in(c.knots(), round.over, budget, stop)? else {
        return Ok(false);
    };
    let arms = corner.arms_of(round);
    let mut enclosed = 0;
    while let Some([a, b]) = pieces.pop() {
        enclosed += 1;
        let m = 0.5 * (a + b);
        // a middle strictly inside: the span above it is the piece's own
        if enclosed + pieces.len() > HEADING_PIECES || !(a < m && m < b) {
            return Ok(false);
        }
        pay(1, budget, stop)?;
        let piece = Piece::of(c, m, round_up((b - m).max(m - a)));
        let held = piece
            .heading()
            .is_some_and(|(middle, lean)| heads_within(middle, lean, arms, 2.0 * corner.turn))
            && piece.near(corner, 1.5 * slack);
        if !held {
            pieces.extend([[a, m], [m, b]]);
        }
    }
    Ok(true)
}

/// `over` cut at the knots inside it; `None` where that makes more than [`HEADING_PIECES`]. A unit is
/// charged for each knot before it is looked at, and none is looked at past that.
fn spans_in(
    knots: &[f64],
    [lo, hi]: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<[f64; 2]>>, Halted> {
    let inside = knots.partition_point(|&k| k <= lo)..knots.partition_point(|&k| k < hi);
    let mut spans = Vec::new();
    let mut from = lo;
    for &k in knots.get(inside).unwrap_or_default() {
        pay(1, budget, stop)?;
        if k > from {
            spans.push([from, k]);
            from = k;
        }
        // with the last one, up to `hi`
        if spans.len() >= HEADING_PIECES {
            return Ok(None);
        }
    }
    spans.push([from, hi]);
    Ok(Some(spans))
}

/// A piece of a polynomial curve about its middle `m`: the point there and the terms `D_j gap^j /
/// j!`, `D_j` the derivatives at `m` on the span above it, `gap` at least how far the piece reaches
/// from `m`. Its points are the point less or plus the terms times powers of numbers up to 1.
struct Piece {
    point: [Ivl; 3],
    terms: Vec<[Ivl; 3]>,
}

impl Piece {
    fn of(c: &NurbsCurve<3>, m: f64, gap: f64) -> Self {
        fn jet<const K: usize>(c: &NurbsCurve<3>, m: f64) -> ([Ivl; 3], Vec<[Ivl; 3]>) {
            let (p, d) = c.jet_over::<Ivl, K>(Ivl::from(m), Approach::Above);
            (p, d.into_iter().take(c.degree()).collect())
        }
        let (point, mut terms) = match c.degree() {
            0..=3 => jet::<3>(c, m),
            4..=7 => jet::<7>(c, m),
            _ => jet::<MAX_ORDER>(c, m),
        };
        let mut scale = Ivl::from(1.0);
        for (j, d) in terms.iter_mut().enumerate() {
            // usize to f64: a degree, exact
            #[allow(clippy::cast_precision_loss)]
            let order = (j + 1) as f64;
            scale = scale * Ivl::from(gap) / Ivl::from(order);
            *d = d.map(|x| x * scale);
        }
        Self { point, terms }
    }

    /// The first derivative in the middle, and how far, as the tangent of an angle, it turns from that
    /// on the piece; `None` where it may vanish there. It is off by less than the sum of `j |terms_j|`,
    /// `j` from 2 (both times `gap`).
    fn heading(&self) -> Option<(Vec3, f64)> {
        let (first, rest) = self.terms.split_first()?;
        let middle = first.map(Ivl::mid);
        let mut off = size(&first.map(|x| x - Ivl::from(x.mid())));
        for (j, d) in rest.iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let order = (j + 2) as f64;
            off = off + size(d) * Ivl::from(order);
        }
        let middle = Vec3::from_array(middle);
        // within `off` of it, a direction leans by the sine `off / length` at the most
        let sine = off.hi / middle.length();
        (sine < 1.0).then(|| (middle, sine / (1.0 - sine * sine).sqrt()))
    }

    /// Whether the piece stays within `far` of one of the corner's straight arms: the rays from it
    /// back along the first and on along the second.
    fn near(&self, corner: &Corner, far: f64) -> bool {
        let at = corner.at.to_array().map(Ivl::from);
        let from = zipped(&self.point, &at, |p, x| p - x);
        let [back, on] = corner.arms;
        [-back, on].into_iter().any(|ray| {
            let ray = ray.to_array().map(Ivl::from);
            // along the ray, and what is left square to it
            let split = |v: &[Ivl; 3]| {
                let parts = zipped(v, &ray, |a, b| a * b);
                let s = parts.into_iter().fold(Ivl::from(0.0), |s, x| s + x);
                (s, size(&zipped(v, &ray, |a, b| a - s * b)))
            };
            let (s, mut aside) = split(&from);
            let mut least = s;
            for d in &self.terms {
                let (s, off) = split(d);
                aside = aside + off;
                least = least - Ivl::from(s.mag());
            }
            let short = Ivl::from((-least.lo).max(0.0));
            (aside * aside + short * short).sqrt().hi <= far
        })
    }
}

/// `f` of each pair of coordinates.
fn zipped(a: &[Ivl; 3], b: &[Ivl; 3], f: impl Fn(Ivl, Ivl) -> Ivl) -> [Ivl; 3] {
    let ([a0, a1, a2], [b0, b1, b2]) = (*a, *b);
    [f(a0, b0), f(a1, b1), f(a2, b2)]
}

/// An upper bound of the length of `v`.
fn size(v: &[Ivl; 3]) -> Ivl {
    let square = v.iter().fold(Ivl::from(0.0), |s, x| {
        let x = Ivl::from(x.mag());
        s + x * x
    });
    Ivl::from(square.sqrt().hi)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_curve::{Chart, ChartKind, Curve, Curve2, OnChart};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::one_to_one::Halted;
    use scx_surface::{HEADING_PIECES, Surface};

    use super::{alone, spans_in};

    /// The clamped degree-one knots over `[0, 1]` with `spans` spans.
    fn even(spans: usize) -> Vec<f64> {
        #[allow(clippy::cast_precision_loss)]
        let at = |k: usize| k as f64 / spans as f64;
        let mut knots = vec![0.0];
        knots.extend((0..=spans).map(at));
        knots.push(1.0);
        knots
    }

    /// A trim through a plane's chart on a flat net of the same coordinates: the enclosure reads the
    /// hull of the 3-D curve, whose 1000 spans are paid for before it is taken.
    #[test]
    fn a_trim_through_a_chart_pays_for_its_curves_hull() {
        let spans = 1000;
        let knots = even(spans);
        let points = knots[1..=spans + 1]
            .iter()
            .map(|&t| [t, 0.5, 0.0])
            .collect();
        let line = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let chart = Chart::new(Frame::WORLD, Sense::Forward, ChartKind::Plane).unwrap();
        let trim = OnChart::new(
            Curve::Nurbs(Arc::new(line)),
            chart,
            Extent1d::new(0.0, 1.0).unwrap(),
            [Point2::new(0.0, 0.5), Point2::new(1.0, 0.5)],
        )
        .unwrap();
        let trim = Curve2::OnChart(Arc::new(trim));
        let ends = || KnotVector::new(1, vec![-9.0, -9.0, 9.0, 9.0]).unwrap();
        let corners = [[-9.0, -9.0], [-9.0, 9.0], [9.0, -9.0], [9.0, 9.0]];
        let corners = corners.map(|[x, y]| [x, y, 0.0]).to_vec();
        let net = Net::new(2, 2, corners).unwrap();
        let net = NurbsSurface::new(ends(), ends(), net, None).unwrap();
        let flat = Surface::Nurbs(Arc::new(net));
        assert!(
            flat.point(Point2::new(0.3, 0.5))
                .distance(Point3::new(0.3, 0.5, 0.0))
                < 1e-12
        );
        let ask = |grant: u64| {
            let mut budget = Budget::new(grant);
            let got = alone(&flat, &trim, None, [0.0, 1.0], &mut budget, &Stop::new());
            (got, budget.used())
        };
        let (got, used) = ask(u64::MAX);
        assert_eq!(got, Ok(true));
        assert!(used >= spans as u64, "{used}");
        // short of the hull: halted at the charge for it
        let (short, used) = ask(spans as u64 - 1);
        assert!(matches!(short, Err(Halted::Exhausted(_))), "{short:?}");
        assert_eq!(used, spans as u64);
    }

    /// The cuts stop at the span past the cap, however many knots follow.
    #[test]
    fn the_cuts_stop_at_the_cap() {
        let ask = |spans: usize| {
            let mut budget = Budget::unlimited();
            let got = spans_in(&even(spans), [0.0, 1.0], &mut budget, &Stop::new());
            (got.unwrap().map(|s| s.len()), budget.used())
        };
        let most = HEADING_PIECES as u64;
        assert_eq!(ask(HEADING_PIECES), (Some(HEADING_PIECES), most - 1));
        assert_eq!(ask(HEADING_PIECES + 1), (None, most));
        assert_eq!(ask(100_000), (None, most));
    }
}
