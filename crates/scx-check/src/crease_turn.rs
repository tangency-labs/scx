// Written for solidcorex. Apache-2.0.
//! The corner a crossing turns where it runs over a crease of one of its two surfaces (row
//! PF11407), and which readings of tests 13 and 14 it explains. A corner of the edge's own curve
//! (test 8) is judged at its one point, in [`kink`].
//!
//! A net with a crease (a tent's ridge) crossed by a wall: the crossing itself has a corner `X` on
//! the crease, and an edge within `a` of it turns there as sharply. The check names the crease on
//! its face ([`Flaw::Crease`](scx_surface::Flaw::Crease)) where it is sharp enough for that; the
//! edge's turn is no second fault, and no fault either where the crease is too slight to be named
//! (#3219).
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
//! 2. `X` is a common point of the iso line at a full knot and the other surface, solved from the
//!    two surfaces, and their normals beside it make the crossing turn there, by any `theta`
//!    but none: whether the surface's own check calls the line a crease is not asked;
//! 3. the place read is within `hypot(L, a)` of `X`. `a` is the edge's accuracy (for a trim's image
//!    with the use's own bound), and no more than the body's resolution: a loosely recorded edge is
//!    not excused over a longer stretch (nor less than the rounding of its place). The slighter the
//!    turn, the longer the window, `2.3e3 a` at a fifth of a degree: condition 5 holds the curve to
//!    a cone as slight all over it, and 4 and 7 end it at the edge's ends and the next knot line;
//! 4. the curve passes `X` from one arm to the other, both its ends further away than the window;
//! 5. `theta` is under a right angle, and the curve, and a trim's image where one is judged, heads
//!    along the crossing all over the window: the angles to `d-` and to `d+` add up to `2 theta` at
//!    the most. Inside the turn they add up to `theta`; a cubic span from one arm to the other
//!    heads past an arm by a third of `theta` (`5/3 theta`). Such a direction is within `theta` of
//!    the line half way between the arms, so both go forward along that line everywhere, and a hook
//!    or a fold back is a fault within the window too. From a right angle up directions that go
//!    back would pass, and the finding stays;
//! 6. the arms are shown straight over the window: the edge's curve, which is within `a` of the
//!    crossing, stays within `1.5 a` of the two straight arms from `X`. (Where the crossing's
//!    curvature `k` at `X` has `8 k L > theta` that is not tried.);
//! 7. over the stretch neither face's trim, nor as much again of its box to every side, meets a
//!    full knot line of its surface that does not pass through `X`, or leaves the net. Where
//!    several lines pass there, of one surface or of both, their own places on the two surfaces are
//!    within `a / 64` or a rounding of each other, and each arm is the direction on the sides it
//!    runs on.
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
use scx_surface::{HEADING_PIECES, Surface, certify_heading, heads_within, meet_curvature_on};

use crate::knee::{Foot, feet, reads_knees};

pub(crate) mod kink;

/// A crossing's corner on a crease (module docs).
struct Corner {
    at: Point3,
    /// The unit directions of the crossing before and after the crease, across it.
    arms: [Vec3; 2],
    turn: f64,
    /// The arms' greater curvature, each read on the pieces its arm runs on.
    bend: f64,
    /// The full knot lines that meet at it, of the creased surface and of the other, by axis.
    lines: [[Option<f64>; 2]; 2],
}

/// The full knot of `axis` within `far`, mm, of the parameter `t` of `surface`, whose partial along
/// `axis` is `along`: found by search.
fn line_near(surface: &Surface, axis: ParamAxis, t: f64, along: Vec3, far: f64) -> Option<f64> {
    let net = surface.net()?;
    let far = far / along.length();
    let (knots, ends) = (net.knots(axis), net.knot_vector(axis).domain());
    let first = knots.partition_point(|&k| k < t - far);
    let k = knots.get(first).copied().filter(|&k| k <= t + far)?;
    let held = knots.partition_point(|&x| x <= k) - first;
    (held >= net.degree(axis) && ends.min() < k && k < ends.max()).then_some(k)
}

/// A surface at a corner of a crossing: its parameters there, and by axis the full knot line on
/// them.
struct Beside<'a> {
    surface: &'a Surface,
    uv: Point2,
    lines: [Option<f64>; 2],
}

impl Beside<'_> {
    /// The sides on which its parts beside the corner lie: either of each line, one where there is
    /// none.
    fn sides(&self) -> impl Iterator<Item = [Approach; 2]> + use<'_> {
        let [u, v] = self.lines.map(|line| 1 + usize::from(line.is_some()));
        let both = [Approach::Below, Approach::Above];
        let along = move |many| both.into_iter().take(many);
        along(u).flat_map(move |a| along(v).map(move |b| [a, b]))
    }

    /// Its partials on `sides`.
    fn partials(&self, sides: [Approach; 2]) -> Option<[Vec3; 2]> {
        let jet = self.surface.jet::<1>(self.uv, sides);
        Some([jet.get(1, 0)?, jet.get(0, 1)?])
    }

    /// Whether the direction `away` from the corner, in the tangent plane of the partials `su` and
    /// `sv` on `sides`, leads to those sides of its lines.
    fn leads(&self, away: Vec3, [su, sv]: [Vec3; 2], sides: [Approach; 2]) -> bool {
        // `away = (p su + q sv) / n . n`
        let n = su.cross(sv);
        let parts = [away.dot(sv.cross(n)), away.dot(n.cross(su))];
        (parts.into_iter().zip(self.lines).zip(sides)).all(|((x, line), side)| {
            line.is_none()
                || if side == Approach::Below {
                    x < 0.0
                } else {
                    x > 0.0
                }
        })
    }
}

/// The unit direction, over the line of `axis` of the first surface from below, in which the
/// crossing of the two runs on the side `arm` of that line, and its curvature there. `None` where
/// it runs on no part of the two, or could on more than one.
fn arm_at(here: &[Beside<'_>; 2], axis: ParamAxis, arm: Approach) -> Option<(Vec3, f64)> {
    let [on, by] = here;
    let mut found = None;
    for sides in on.sides() {
        let [u, v] = sides;
        if arm != if axis == ParamAxis::U { u } else { v } {
            continue;
        }
        let mine = on.partials(sides)?;
        let n = mine[0].cross(mine[1]).normalized()?.as_vec();
        for others in by.sides() {
            let its = by.partials(others)?;
            let m = its[0].cross(its[1]).normalized()?.as_vec();
            let d = n.cross(m).normalized()?.as_vec();
            for d in [d, -d] {
                let away = if arm == Approach::Below { -d } else { d };
                if on.leads(away, mine, sides) && by.leads(away, its, others) {
                    let bend = meet_curvature_on(
                        [on.surface, by.surface],
                        [on.uv, by.uv],
                        [sides, others],
                    )?;
                    if found.replace((d, bend)).is_some() {
                        return None;
                    }
                }
            }
        }
    }
    found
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
    stop.check().map_err(|_| Halted::Stopped)?;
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
            let lines = full_lines(net, axis, budget, stop)?;
            let nearest = lines
                .into_iter()
                .min_by(|&p, &q| near(p).total_cmp(&near(q)));
            let Some(knot) = nearest else {
                continue;
            };
            // each of the two below is a bounded number of readings, of four parts of either surface at
            // the most and by search
            pay(2, budget, stop)?;
            let Some(corner) = corner(on, by, axis, knot, slack) else {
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
            let [but, beside] = corner.lines;
            if !alone(on.surface, on.trim, but, found.over, budget, stop)?
                || !alone(by.surface, by.trim, beside, found.over, budget, stop)?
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
            return Ok(Some(found));
        }
    }
    Ok(None)
}

/// The interior knots of `axis` repeated at least the degree, where a net may crease. A unit is
/// charged, and the stop asked, for each different knot; its copies are passed by a search.
fn full_lines(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, Halted> {
    let ends = net.knot_vector(axis).domain();
    let mut out = full_runs(net.knots(axis), net.degree(axis), budget, stop)?;
    out.retain(|&k| ends.min() < k && k < ends.max());
    Ok(out)
}

/// The values that the sorted `knots` hold at least `least` times; paid as [`full_lines`].
fn full_runs(
    knots: &[f64],
    least: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, Halted> {
    let mut out = Vec::new();
    let mut left = knots;
    while let Some(&k) = left.first() {
        pay(1, budget, stop)?;
        let held = left.partition_point(|&x| x <= k);
        if held >= least {
            out.push(k);
        }
        // (a NaN, which no net holds, would hold nothing)
        left = left.get(held.max(1)..).unwrap_or_default();
    }
    Ok(out)
}

/// Whether `trim`, on `surface`, over `over`, and as much again of its box to every side, meets no
/// full knot line of its surface's net but `but`, one for each axis, and stays on the net: `false`
/// where that is not proved.
fn alone(
    surface: &Surface,
    trim: &Curve2,
    but: [Option<f64>; 2],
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
    for ((axis, x), but) in [(ParamAxis::U, held.x), (ParamAxis::V, held.y)]
        .into_iter()
        .zip(but)
    {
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
        let met = knots.get(i..j).unwrap_or_default();
        let full = full_runs(met, net.degree(axis), budget, stop)?;
        if full.into_iter().any(|k| but != Some(k)) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The parameter along the iso line `knot` of `axis` of `on`'s surface, and those of `by`'s, where
/// the two meet, by Newton steps from the two feet until they are within `slack / 64` or a
/// rounding: a reading.
fn near_line(
    on: Foot<'_>,
    by: Foot<'_>,
    axis: ParamAxis,
    knot: f64,
    slack: f64,
) -> Option<(f64, Point2)> {
    let across_u = axis == ParamAxis::U;
    let line = |w: f64| {
        if across_u {
            Point2::new(knot, w)
        } else {
            Point2::new(w, knot)
        }
    };
    let other = if across_u { ParamAxis::V } else { ParamAxis::U };
    let ends = on.surface.net()?.knot_vector(other).domain();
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
    Some((w, uv))
}

/// The corner at the crossing of the iso line `knot` of `axis` of `on`'s surface with `by`'s,
/// solved from the two feet to well within `slack`.
fn corner(on: Foot<'_>, by: Foot<'_>, axis: ParamAxis, knot: f64, slack: f64) -> Option<Corner> {
    let across_u = axis == ParamAxis::U;
    let line = |w: f64| {
        if across_u {
            Point2::new(knot, w)
        } else {
            Point2::new(w, knot)
        }
    };
    let other = if across_u { ParamAxis::V } else { ParamAxis::U };
    let (w, uv) = near_line(on, by, axis, knot, slack)?;
    // the other lines through it: where one passes, the corner is on it to the bit
    let rounding = rounding_of_copies(on.surface.point(line(w)).max_dimension()).mm();
    let far = rounding.max(slack / 64.0);
    let own = on.surface.jet::<1>(line(w), [Approach::Below; 2]);
    let across = if across_u { (0, 1) } else { (1, 0) };
    let meets = line_near(on.surface, other, w, own.get(across.0, across.1)?, far);
    let at = line(meets.unwrap_or(w));
    let jet = by.surface.jet::<1>(uv, [Approach::Below; 2]);
    let beside = [
        line_near(by.surface, ParamAxis::U, uv.x, jet.get(1, 0)?, far),
        line_near(by.surface, ParamAxis::V, uv.y, jet.get(0, 1)?, far),
    ];
    let uv = Point2::new(beside[0].unwrap_or(uv.x), beside[1].unwrap_or(uv.y));
    // moved onto their lines, the two are still at one place
    // (written to accept: a NaN fails)
    let together = by.surface.point(uv).distance(on.surface.point(at)) <= far;
    if !together {
        return None;
    }
    let lines = if across_u {
        [Some(knot), meets]
    } else {
        [meets, Some(knot)]
    };
    let here = [
        Beside {
            surface: on.surface,
            uv: at,
            lines,
        },
        Beside {
            surface: by.surface,
            uv,
            lines: beside,
        },
    ];
    let (before, bent) = arm_at(&here, axis, Approach::Below)?;
    let (after, more) = arm_at(&here, axis, Approach::Above)?;
    let arms = [before, after];
    let turn = arms[0].angle_between(arms[1]).ok()?;
    let turns = turn > 0.0 && turn < core::f64::consts::FRAC_PI_2;
    turns.then_some(Corner {
        at: on.surface.point(at),
        arms,
        turn,
        bend: bent.max(more),
        lines: [lines, beside],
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
    use scx_nurbs::{Approach, KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::one_to_one::Halted;
    use scx_surface::{HEADING_PIECES, Surface};

    use super::{Beside, alone, arm_at, full_runs, spans_in};

    /// The clamped degree-one knots over `[0, 1]` with `spans` spans.
    fn even(spans: usize) -> Vec<f64> {
        #[allow(clippy::cast_precision_loss)]
        let at = |k: usize| k as f64 / spans as f64;
        let mut knots = vec![0.0];
        knots.extend((0..=spans).map(at));
        knots.push(1.0);
        knots
    }

    /// `z = rise (y - g(x))` with `g = m |x| + c x^2`, `c` one number before `x = 0` and another
    /// after, its `u` along `x` or against it.
    fn bent_roof(rise: f64, m: f64, [before, after]: [f64; 2], back: bool) -> Surface {
        // the control values of `g` over `[-1, 0]` and `[0, 1]`
        let g = [m + before, 0.5 * m, 0.0, 0.5 * m, m + after];
        let mut at: Vec<_> = [-1.0, -0.5, 0.0, 0.5, 1.0].into_iter().zip(g).collect();
        if back {
            at.reverse();
        }
        let rows = (at.iter())
            .flat_map(|&(x, g)| [-1.0, 2.0].map(|y| [x, y, rise * (y - g)]))
            .collect();
        let along = vec![-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let along = KnotVector::new(2, along).unwrap();
        let across = KnotVector::new(1, vec![-1.0, -1.0, 2.0, 2.0]).unwrap();
        let net = Net::new(5, 2, rows).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(along, across, net, None).unwrap(),
        ))
    }

    /// Two nets creased at one line and bent otherwise before it than after it: the crossing is `y
    /// = g(x)`, and each arm has its own curvature `2 |c| / (1 + m^2)^(3/2)`, whichever way either
    /// net runs.
    #[test]
    fn each_arm_is_read_on_its_own_side_of_both_creases() {
        let (m, c) = (0.3, [0.5, -2.0]);
        let long = (1.0 + m * m) * (1.0_f64 + m * m).sqrt();
        let want = c.map(|c: f64| 2.0 * c.abs() / long);
        for (one, two) in [(false, false), (false, true), (true, false), (true, true)] {
            let nets = [bent_roof(1.0, m, c, one), bent_roof(-0.4, m, c, two)];
            let [a, b] = &nets;
            let beside = |surface| Beside {
                surface,
                uv: Point2::new(0.0, 0.0),
                lines: [Some(0.0), None],
            };
            for here in [[beside(a), beside(b)], [beside(b), beside(a)]] {
                let arms = [Approach::Below, Approach::Above]
                    .map(|side| arm_at(&here, ParamAxis::U, side).unwrap());
                // over the first net's line from below: against `x` where it runs back
                let first_back = if core::ptr::eq(here[0].surface, a) {
                    one
                } else {
                    two
                };
                let want = if first_back { [want[1], want[0]] } else { want };
                for ((_, bend), want) in arms.into_iter().zip(want) {
                    assert!((bend - want).abs() < 1e-9, "{one} {two}: {bend} {want}");
                }
            }
        }
    }

    /// Copies of a knot are one unit whatever their number, different knots one each, and the
    /// stop is asked at each.
    #[test]
    fn different_knots_are_paid_for_and_copies_passed() {
        for n in [100, 400] {
            let copies = vec![0.5; n];
            let mut budget = Budget::unlimited();
            let got = full_runs(&copies, 3, &mut budget, &Stop::new()).unwrap();
            assert_eq!((got, budget.used()), (vec![0.5], 1));
            let knots = even(n);
            let used = n as u64 + 1;
            let mut exact = Budget::new(used);
            let got = full_runs(&knots, 2, &mut exact, &Stop::new()).unwrap();
            assert_eq!(got, [0.0, 1.0]);
            let short = full_runs(&knots, 2, &mut Budget::new(used - 1), &Stop::new());
            assert!(matches!(short, Err(Halted::Exhausted(_))));
            let stop = Stop::new();
            stop.set();
            let stopped = full_runs(&knots, 2, &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(Halted::Stopped)));
        }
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
            let got = alone(
                &flat,
                &trim,
                [None; 2],
                [0.0, 1.0],
                &mut budget,
                &Stop::new(),
            );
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
