// Written for solidcorex. Apache-2.0.
//! The laws of a path: the analytic curves it follows, whatever pieces it comes in.
//!
//! A law is a line, a conic or the polynomial of one spline span. Two neighbouring stretches
//! follow one law where the longer one, continued over the whole of the shorter one, gives its
//! points to the rounding of both, all along and whatever their degrees and weights. So a law does not depend on
//! where the path is cut, on its parameters or on its direction, and its longest stretch, the best
//! known, tells for all of it.
//!
//! How far a law stays in the zone past a place is a length along it, given as a bracket: up to
//! the first the control points prove it within the zone, at the second a point of it is proved
//! out. The search ends at the length asked, not after a number of steps.

use core::cmp::Ordering;

use scx_algo::bernstein::binomial;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::super::{Path, PathKind, TAU, Target, nurbs_curve};
use super::joint::{Side, Through};
use super::{Off, ReadPiece, Reading};
use crate::certificate::{curve_spans, local_point};
use crate::error::SurfaceError;
use crate::nurbs_invert::{Hb, up};
use nurbs_curve::{blossom, restrict};

const EPS: f64 = f64::EPSILON;

/// The work a call may do: each step is charged and asks whether to stop.
pub(super) struct Work<'a> {
    pub(super) budget: &'a mut Budget,
    pub(super) stop: &'a Stop,
}

impl Work<'_> {
    pub(super) fn step(&mut self) -> Result<(), SurfaceError> {
        self.stop.check().map_err(|_| SurfaceError::Stopped)?;
        self.budget.charge(1).map_err(SurfaceError::Exhausted)
    }
}

/// One stretch of a law. Its own parameter is `0..1` over a line's piece or a spline's span, and
/// the curve's on another curve.
pub(super) struct Law<'a> {
    curve: &'a Curve,
    /// The curve's parameters the stretch runs over.
    over: [f64; 2],
    /// Its homogeneous Bézier points in the plane's axes, each with its rounding; none on a
    /// conic, whose own form tells more.
    /// Its end weights are 1 ([`balance`]), so it is the figure's own and not of how it was weighted.
    net: Option<Vec<Hb>>,
    /// The rate of the net's parameter to the span's, `u / (1 - u) = rate v / (1 - v)`.
    rate: f64,
    /// Its length, about: which of two is the longer is all it says.
    length: f64,
}

/// What a law's points say of its direction at a place.
pub(super) enum Direction {
    Side(Side),
    /// None there, as at an end whose control leg has no length.
    Still,
}

impl Direction {
    pub(super) fn side(self) -> Option<Side> {
        match self {
            Self::Side(side) => Some(side),
            Self::Still => None,
        }
    }
}

impl Law<'_> {
    pub(super) const fn length(&self) -> f64 {
        self.length
    }

    /// The law's own parameter at the curve's `t`; not finite where the law does not reach.
    pub(super) fn own(&self, t: f64) -> f64 {
        let [lo, hi] = self.over;
        if self.net.is_none() {
            return t;
        }
        let u = (t - lo) / (hi - lo);
        let share = u + self.rate * (1.0 - u);
        if share > 0.0 { u / share } else { f64::NAN }
    }

    /// The law's point and velocity there, in the plane's axes.
    fn at(&self, target: &Target, own: f64) -> Option<(Vec3, Vec3)> {
        if let Some(net) = &self.net {
            return net_at(net, own);
        }
        let jet = self.curve.jet::<1>(own, Approach::Above);
        let ax = &target.axes;
        let (x, y, z) = ax.local(jet.point);
        let d = jet.d[0];
        Some((
            Vec3::new(x, y, z),
            Vec3::new(d.dot(ax.x), d.dot(ax.y), d.dot(ax.z)),
        ))
    }

    /// The law's direction at its place `at`, whose rounding is `off`, for the side of a place; none
    /// where that is not told.
    pub(super) fn side(&self, target: &Target, at: f64, off: Off) -> Option<Direction> {
        let Some(net) = &self.net else {
            let (_, velocity) = self.at(target, at)?;
            let speed = velocity.length();
            if !(speed > 0.0 && speed.is_finite()) {
                return Some(Direction::Still);
            }
            let direction = velocity / speed;
            let length = speed.min(self.length);
            return Some(Direction::Side(Side::of(
                direction,
                direction.z,
                length,
                off,
            )));
        };
        // The last two points of the net's construction at `at` stand on its tangent there. How
        // far apart they are is a length of the figure: no change of weights that keeps the curve
        // moves them, as it would its speed.
        let (_, first) = net.split_last()?;
        let (_, last) = net.split_first()?;
        let ((p, ep), (q, eq)) = (
            placed(&blossom(first, |_| at))?,
            placed(&blossom(last, |_| at))?,
        );
        let leg = (q - p).length();
        // Each error stands for one rounding of a place, as `off` does.
        let e = (ep + eq) * 0.5;
        let off = off.max(Off {
            height: e.z,
            point: e.max_dimension(),
        });
        if !leg.is_finite() {
            return None;
        }
        if leg <= off.point {
            return Some(Direction::Still);
        }
        let direction = (q - p) / leg;
        let side = Side::of(direction, direction.z, leg, off);
        Some(Direction::Side(side.within(self.length)))
    }

    /// The law's own parameter of its point `p`, a point at or beyond one of its ends whose rounding
    /// is `off`; none where no point of it as near is found.
    pub(super) fn locate(&self, target: &Target, p: Point3, off: f64) -> Option<f64> {
        let (x, y, z) = target.axes.local(p);
        let p = Vec3::new(x, y, z);
        let ends = if self.net.is_some() {
            [0.0, 1.0]
        } else {
            self.over
        };
        let far = |u: f64| {
            self.at(target, u)
                .map_or(f64::INFINITY, |(q, _)| (q - p).length())
        };
        let from = if far(ends[0]) <= far(ends[1]) {
            ends[0]
        } else {
            ends[1]
        };
        let at = nearest(|u| self.at(target, u), p, from)?;
        // The search may stall short of the point.
        let error = if let Some(net) = &self.net {
            placed(&blossom(net, |_| at))?.1.length()
        } else {
            let over = Extent1d::new(self.over[0], self.over[1])?;
            Off::of(
                target,
                rounding(&Path::of(self.curve, &over)?.kind, at.abs()),
            )
            .point
        };
        (far(at) <= 4.0 * (error + off)).then_some(at)
    }

    /// The law's net on the side of its place `at` that the path arrives by (`before`) or leaves
    /// by, and the place's parameter in it. A conic's is made for the place, a radian at most.
    fn net_beside(&self, target: &Target, at: f64, before: bool) -> Option<(Vec<Hb>, f64)> {
        if let Some(net) = &self.net {
            return Some((net.clone(), at));
        }
        let [lo, hi] = self.over;
        let long = (hi - lo).min(1.0);
        let (over, u) = if before {
            (Extent1d::new(at - long, at)?, 1.0)
        } else {
            (Extent1d::new(at, at + long)?, 0.0)
        };
        let kind = Path::of(self.curve, &over)?.kind;
        let off = rounding(&kind, at.abs() + long);
        let ax = &target.axes;
        let axes = [ax.x, ax.y, ax.z];
        let mut net = if let PathKind::Conic { centre, a, b } = kind {
            // One quadratic wherever on the turn the place is; the curve's own form starts a new span
            // at each quarter. Its middle point is where the end tangents meet.
            let point = |t: f64, w: f64| {
                let c = Vec3::new(centre.x, centre.y, centre.z);
                let p = c * w + a * fmath::cos(t) + b * fmath::sin(t);
                local_point(&([p.x, p.y, p.z, w], [0.0; 4]), ax.o, axes)
            };
            let (lo, hi) = (over.min(), over.max());
            let half = 0.5 * (hi - lo);
            vec![
                point(lo, 1.0),
                point(lo + half, fmath::cos(half)),
                point(hi, 1.0),
            ]
        } else {
            let n = self.curve.nurbs_over(over).ok()?;
            let mut spans = curve_spans(&n, ax.o, axes);
            let (_, _, net) = spans.pop().filter(|_| spans.is_empty())?;
            net
        };
        let off = Off::of(target, off);
        for p in &mut net {
            widen(p, off);
        }
        // At an end, which no change of rate moves.
        balance(&mut net)?;
        Some((net, u))
    }

    /// How far along the law from its place `at` it stays in the zone, ahead or back: at least
    /// the first, at most the second. A law that stays there for `limit` is not followed on. `off` is
    /// the rounding of the place's height.
    pub(super) fn stays(
        &self,
        target: &Target,
        (at, ahead): (f64, bool),
        (tol, off): (f64, f64),
        limit: f64,
        work: &mut Work<'_>,
    ) -> Result<[f64; 2], SurfaceError> {
        let Some(net) = &self.net else {
            return Ok(self.conic_stays(target, (at, ahead), (tol, off)));
        };
        let mut net = net.clone();
        for (p, e) in &mut net {
            e[2] = up(e[2] + off * p[3].abs());
        }
        let way = if ahead { 1.0 } else { -1.0 };
        let part = |a: f64, b: f64| restrict(&net, at + way * a, at + way * b);
        // What is behind: its length, and whether all of it is proved within the zone.
        let (mut a, mut step, mut behind, mut sure) = (0.0, 1.0, [0.0, 0.0], true);
        let mut least = 0.0;
        loop {
            work.step()?;
            let b: f64 = a + step;
            if !b.is_finite() {
                return Ok([least, f64::INFINITY]);
            }
            let all = part(a, b);
            let mut out = None;
            if !all.iter().all(|p| within(p, tol)) {
                // By halving, the nearest first.
                let mut cells = vec![(a, b, 40_u32)];
                while let Some((c, d, depth)) = cells.pop() {
                    work.step()?;
                    let here = part(c, d);
                    if here.iter().all(|p| within(p, tol)) {
                        continue;
                    }
                    let mid = 0.5 * (c + d);
                    let open = here.iter().any(|p| beyond(p, tol));
                    if open && depth > 0 && c < mid && mid < d {
                        cells.push((mid, d, depth - 1));
                        cells.push((c, mid, depth - 1));
                        continue;
                    }
                    if sure {
                        sure = false;
                        least = down_by(behind[0], length(&part(a, c), work)?[0]);
                    }
                    if here.last().is_some_and(|p| beyond(p, tol)) {
                        out = Some(d);
                        break;
                    }
                }
            }
            if let Some(d) = out {
                return Ok([least, up(behind[1] + length(&part(a, d), work)?[1])]);
            }
            let more = length(&all, work)?;
            behind = [down_by(behind[0], more[0]), up(behind[1] + more[1])];
            if sure {
                least = behind[0];
            }
            // Past here the error alone is as large as the zone, or the length asked is behind.
            let blind = all.iter().all(|(p, e)| e[2] > tol * p[3] || p[3] <= e[3]);
            if behind[0] >= limit || blind {
                return Ok([least, f64::INFINITY]);
            }
            (a, step) = (b, 2.0 * step);
        }
    }

    /// [`Self::stays`] of a conic: its heights are solved for in closed form.
    fn conic_stays(
        &self,
        target: &Target,
        (at, ahead): (f64, bool),
        (tol, off): (f64, f64),
    ) -> [f64; 2] {
        const UNKNOWN: [f64; 2] = [0.0, f64::INFINITY];
        let over = Extent1d::new(self.over[0], self.over[1]);
        let Some(path) = over.and_then(|e| Path::of(self.curve, &e)) else {
            return UNKNOWN;
        };
        let turning = matches!(path.kind, PathKind::Conic { .. });
        let along = |to: f64| {
            let d = if ahead { to - at } else { at - to };
            if turning { d.rem_euclid(TAU) } else { d }
        };
        let exit = |level: f64| {
            [level, -level]
                .into_iter()
                .flat_map(|h| path.meets(target, [0.0, 0.0, 1.0], h))
                .flatten()
                .map(along)
                .filter(|d| *d > 0.0)
                .min_by(f64::total_cmp)
        };
        let far = |d: f64| {
            let over = if ahead {
                Extent1d::new(at, at + d)
            } else {
                Extent1d::new(at - d, at)
            };
            over.and_then(|e| self.curve.length_bracket(e, 1e-9 * self.length).ok())
                .map_or(UNKNOWN, |l| [l.lower, l.upper])
        };
        let start = self
            .at(target, at)
            .map_or(f64::INFINITY, |(p, _)| p.z.abs());
        let least = if start >= tol - off {
            0.0
        } else {
            exit(tol - off).map_or(f64::INFINITY, |d| far(d)[0])
        };
        [least, exit(tol + off).map_or(f64::INFINITY, |d| far(d)[1])]
    }
}

/// The largest coordinates of what gives a conic's points up to `|t| = s`.
pub(super) fn rounding(kind: &PathKind, s: f64) -> Vec3 {
    let point = |p: Point3| abs(Vec3::new(p.x, p.y, p.z));
    match *kind {
        PathKind::Line { origin, direction } => point(origin) + abs(direction) * s,
        PathKind::Conic { centre, a, b } => point(centre) + abs(a) + abs(b),
        PathKind::Parabola { vertex, a, b } => point(vertex) + abs(a) * (s * s) + abs(b) * s,
        PathKind::Hyperbola { centre, a, b } => point(centre) + (abs(a) + abs(b)) * fmath::cosh(s),
    }
}

fn abs(v: Vec3) -> Vec3 {
    Vec3::new(v.x.abs(), v.y.abs(), v.z.abs())
}

impl Reading<'_> {
    /// The law of the curve on its side of `t`; none on a point or a net with no direction.
    pub(super) fn law<'a>(&self, r: &'a ReadPiece<'a>, t: f64, side: Approach) -> Option<Law<'a>> {
        let whole = [r.extent.min(), r.extent.max()];
        let ax = &self.target.axes;
        let (over, net) = match r.curve {
            Curve::Line(_) => {
                let point = |p: Point3| {
                    let (x, y, z) = ax.local(p);
                    let mut q = ([x, y, z, 1.0], [0.0; 4]);
                    widen(&mut q, Off::of(self.target, abs(Vec3::new(p.x, p.y, p.z))));
                    q
                };
                (whole, Some(r.ends.map(point).to_vec()))
            }
            Curve::Nurbs(n) => {
                let (lo, hi, poles) = nurbs_curve::poles_beside(n, t, side)?;
                let net = poles
                    .iter()
                    .map(|&(p, h)| {
                        let (x, y, z) = ax.local(p);
                        let mut q = ([x * h, y * h, z * h, h], [0.0, 0.0, 0.0, 4.0 * EPS * h]);
                        widen(&mut q, Off::of(self.target, abs(Vec3::new(p.x, p.y, p.z))));
                        q
                    })
                    .collect();
                ([lo, hi], Some(net))
            }
            _ => (whole, None),
        };
        let mut net = net;
        let rate = match &mut net {
            Some(net) => balance(net)?,
            None => 1.0,
        };
        let length = if let Some(net) = &net {
            polygon(net)[1]
        } else {
            r.curve.length_bracket(r.extent, f64::MAX).ok()?.upper
        };
        (length > 0.0 && over[0] < over[1]).then_some(Law {
            curve: r.curve,
            over,
            net,
            rate,
            length,
        })
    }

    /// The rounding of the law's point nearest to `p`, a point of a stretch that follows it.
    pub(super) fn law_off(&self, law: &Law<'_>, p: Point3, off: f64) -> Option<Off> {
        let size = match law.curve {
            Curve::Nurbs(n) => {
                let [lo, hi] = law.over;
                let (_, _, poles) = nurbs_curve::poles_beside(n, 0.5 * (lo + hi), Approach::Above)?;
                nurbs_curve::size_of(&poles, p)
            }
            Curve::Line(_) => return None,
            c => {
                let at = law.locate(self.target, p, off)?;
                let over = Extent1d::new(law.over[0], law.over[1])?;
                rounding(&Path::of(c, &over)?.kind, at.abs())
            }
        };
        Some(Off::of(self.target, size))
    }

    /// Whether `a` up to its place `at_a` and `b` from its place `at_b`, the same point, are one law:
    /// the longer, continued over the shorter, is it, to rounding and to their points moved by
    /// `slack`. None where neither that nor a point apart is shown.
    pub(super) fn one_law(
        &self,
        (a, at_a): (&Law<'_>, f64),
        (b, at_b): (&Law<'_>, f64),
        slack: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>, SurfaceError> {
        // perf: two extents of one conic.
        if a.net.is_none() && at_a == at_b && a.curve == b.curve {
            return Ok(Some(true));
        }
        let side = |law: &Law<'_>, at: f64| law.side(self.target, at, Off::default())?.side();
        let sides = if slack == 0.0 {
            side(a, at_a).zip(side(b, at_b))
        } else {
            None
        };
        // One law has one direction at a place.
        let turned = |by: f64| {
            sides
                .as_ref()
                .is_some_and(|(p, q)| p.through(q) == Through::Corner && p.turns_far(q, by))
        };
        // perf: a corner no rounding makes, told without the nets.
        if turned(self.tol) {
            return Ok(Some(false));
        }
        let nets = (
            a.net_beside(self.target, at_a, true),
            b.net_beside(self.target, at_b, false),
        );
        let (Some(a_net), Some(b_net)) = nets else {
            return Ok(None);
        };
        let ((mut long, from), (mut short, _), way) = if a.length >= b.length {
            (a_net, b_net, 1.0)
        } else {
            (b_net, a_net, -1.0)
        };
        // perf: two extents of one span have one net.
        if long == short {
            return Ok(Some(true));
        }
        // The slack is what each point may have been moved by, so it grows as the law goes on.
        for q in long.iter_mut().chain(&mut short).filter(|_| slack > 0.0) {
            widen(
                q,
                Off {
                    height: slack,
                    point: slack,
                },
            );
        }
        if follows(&long, from, &short) == Some(true) {
            return Ok(Some(true));
        }
        // The longer law is known at the place to its own points' rounding, more than a short one's.
        let known = placed(&blossom(&long, |_| from)).map(|(_, e)| e.length());
        if known.is_some_and(turned) {
            return Ok(Some(false));
        }
        // Were they one, the longer would come to each point of the shorter within the length up to it.
        // A closed curve's net goes on for a part of its turn only, over a third of its length at
        // least, and the shorter may be as long as the turn: so a point at a quarter of it too.
        for share in [1.0, 0.5, 0.25] {
            let (over, u) = if way > 0.0 {
                ((0.0, share), share)
            } else {
                ((1.0 - share, 1.0), 1.0 - share)
            };
            let most = polygon(&restrict(&short, over.0, over.1))[1];
            let p = placed(&blossom(&short, |_| u));
            if let Some((p, e)) = p
                && misses(&long, (from, way), (p, e), most, work)?
            {
                return Ok(Some(false));
            }
        }
        Ok(None)
    }
}

/// Whether the net `long`, continued past its place `from`, is `short` over all of it, to their
/// errors; none where the continuation is not found or not told.
fn follows(long: &[Hb], from: f64, short: &[Hb]) -> Option<bool> {
    let (start, speed) = net_at(long, from)?;
    let place = |p: Option<&Hb>| p.and_then(placed).map(|(p, _)| p);
    let (p, q) = (place(short.first())?, place(short.last())?);
    let on = |p: Vec3, back: f64| {
        let guess = from + back * (p - start).length() / speed.length();
        nearest(|u| net_at(long, u), p, guess)
    };
    let (lo, hi) = (on(p, -1.0)?, on(q, 1.0)?);
    if lo.partial_cmp(&hi) != Some(Ordering::Less) {
        return None;
    }
    let mut over = restrict(long, lo, hi);
    // Two nets of one curve between the same ends differ by a rate at most, and at end weights
    // of 1 by nothing.
    balance(&mut over)?;
    same_curve(&over, short)
}

/// Whether the net, continued from its place `from` the way `way`, is proved to pass the point
/// `p`, known to `error`, by more than their errors, for a length of `most` at least.
///
/// Each part of it lies in the hull of its points, and so within a tube about their chord and
/// between their heights, which are known better than the points. The parts are halved, the nearest
/// first, until either leaves `p` out.
fn misses(
    net: &[Hb],
    (from, way): (f64, f64),
    (p, error): (Vec3, Vec3),
    most: f64,
    work: &mut Work<'_>,
) -> Result<bool, SurfaceError> {
    let Some((start, speed)) = net_at(net, from) else {
        return Ok(false);
    };
    let first = 2.0 * (p - start).length() / speed.length();
    let (mut a, mut step, mut behind) = (0.0, first, 0.0);
    // Each time twice as far: past any figure before these end.
    for _ in 0..64 {
        let b: f64 = a + step;
        if !(b.is_finite() && b > a) {
            return Ok(false);
        }
        let mut cells = vec![(a, b, 40_u32)];
        while let Some((c, d, depth)) = cells.pop() {
            work.step()?;
            let part = restrict(net, from + way * c, from + way * d);
            let apart = tube(&part, p).is_some_and(|off| off > error.length());
            if apart || beside(&part, p.z, error.z) {
                behind = down_by(behind, polygon(&part)[0]);
                if behind >= most {
                    return Ok(true);
                }
                continue;
            }
            let mid = 0.5 * (c + d);
            if depth == 0 || !(c < mid && mid < d) || blurred(&part) {
                return Ok(false);
            }
            cells.push((mid, d, depth - 1));
            cells.push((c, mid, depth - 1));
        }
        (a, step) = (b, 2.0 * step);
    }
    Ok(false)
}

/// Whether every point of the net's curve is higher than `z`, known to `error`, or every one lower.
fn beside(net: &[Hb], z: f64, error: f64) -> bool {
    let all = |sign: f64| {
        net.iter().all(|q| {
            placed(q).is_some_and(|(q, e)| sign * (q.z - z) - 4.0 * EPS * z.abs() > e.z + error)
        })
    };
    all(1.0) || all(-1.0)
}

/// Whether the net is no longer than its points' errors: halving it tells no more.
fn blurred(net: &[Hb]) -> bool {
    let places: Option<Vec<(Vec3, Vec3)>> = net.iter().map(placed).collect();
    let Some(places) = places else { return false };
    let Some((p, _)) = places.first() else {
        return true;
    };
    let far = places.iter().map(|(q, _)| (*q - *p).length());
    let error = places.iter().map(|(_, e)| e.length()).fold(0.0, f64::max);
    far.fold(0.0, f64::max) <= error
}

/// How far `p` is at least from every point of the net's curve; none where a weight may be zero, or
/// where a length or its square is past the largest double.
fn tube(net: &[Hb], p: Vec3) -> Option<f64> {
    let places: Vec<(Vec3, Vec3)> = net.iter().map(placed).collect::<Option<_>>()?;
    let (a, b) = (places.first()?.0, places.last()?.0);
    let chord = b - a;
    let square = chord.length_squared();
    // From `a`, not from the nearest point itself: the shares of rounding below are of lengths along
    // the net, not of its place. `None` where the nearest point isn't known: a distance to another is
    // no least one, and the greatest of some would pass over one that is no number.
    let from_chord = |q: Vec3| {
        if !(square.is_finite() && (q - a).dot(chord).is_finite()) {
            return None;
        }
        let (_, u) = scx_num::line::nearest_on_run(q.to_point(), a.to_point(), chord);
        let off = (q - a - chord * u).length();
        off.is_finite().then_some(off)
    };
    let radius = places.iter().try_fold(0.0_f64, |most, (q, e)| {
        let off = from_chord(*q)? + e.length();
        off.is_finite().then(|| most.max(off))
    })?;
    Some(from_chord(p)? * (1.0 - 8.0 * EPS) - radius * (1.0 + 8.0 * EPS))
}

/// Weights the net so that its first and last weights are 1, each point `i` by `r^i`: the same
/// curve between the same ends at another rate, which is returned. Of all the nets of one degree
/// that give the curve these are the same points. None where a weight may be zero.
fn balance(net: &mut [Hb]) -> Option<f64> {
    let p = net.len().checked_sub(1).filter(|p| *p > 0)?;
    let end = |q: Option<&Hb>| q.map(|(p, e)| (p[3], e[3]));
    let ((v, ev), (w, ew)) = (end(net.first())?, end(net.last())?);
    if !(v - ev > 0.0 && w - ew > 0.0 && v.is_finite() && w.is_finite()) {
        return None;
    }
    let ratio = v / w;
    // What the end weights' errors leave open of the rate.
    let loose = if ratio == 1.0 {
        ev / v + ew / w
    } else {
        ev / (v - ev) + ew / (w - ew) + 16.0 * EPS
    };
    for (i, (x, e)) in net.iter_mut().enumerate() {
        let share = i as f64 / p as f64;
        let by = if ratio == 1.0 || i == 0 {
            v.recip()
        } else {
            fmath::powf(ratio, share) / v
        };
        for (x, e) in x.iter_mut().zip(e) {
            *x *= by;
            *e = up(*e * by + share * loose * x.abs());
        }
        if !x[3].is_finite() {
            return None;
        }
    }
    Some(if ratio == 1.0 {
        1.0
    } else {
        fmath::powf(ratio, 1.0 / p as f64)
    })
}

/// Whether two nets give one point at each parameter, to their errors: `P w - Q v` is zero of the
/// homogeneous curves `(P, v)` and `(Q, w)`. Neither their degrees nor a common factor of a
/// curve's coordinates count.
///
/// None where the products leave the range of a number.
fn same_curve(a: &[Hb], b: &[Hb]) -> Option<bool> {
    let (p, q) = (a.len().checked_sub(1)?, b.len().checked_sub(1)?);
    let binomials = |n: usize| -> Vec<f64> { (0..=n).map(|k| binomial(n, k)).collect() };
    let (cp, cq) = (binomials(p), binomials(q));
    // Per coefficient of the product, its difference in each direction and what that may be.
    let mut sums = vec![([0.0; 3], [0.0; 3]); p + q + 1];
    for (i, ((x, ex), c)) in a.iter().zip(&cp).enumerate() {
        for (j, ((y, ey), d)) in b.iter().zip(&cq).enumerate() {
            let (sum, most) = sums.get_mut(i + j)?;
            let share = c * d;
            let ([.., v], [.., ev], [.., w], [.., ew]) = (x, ex, y, ey);
            let points = x.iter().zip(ex).zip(y.iter().zip(ey));
            for ((s, m), ((x, ex), (y, ey))) in sum.iter_mut().zip(most).zip(points) {
                *s += share * (x * w - y * v);
                let size = (x * w).abs() + (y * v).abs();
                let error = ex * (w + ew) + x.abs() * ew + ey * (v.abs() + ev) + y.abs() * ev;
                *m += share * (error + 64.0 * EPS * size);
            }
        }
    }
    let mut each = sums.iter().flat_map(|(sum, most)| sum.iter().zip(most));
    if !each.clone().all(|(s, m)| s.is_finite() && m.is_finite()) {
        return None;
    }
    Some(each.all(|(s, m)| s.abs() <= *m))
}

/// The parameter nearest to `p` on a law, by Newton's steps along its tangent from `u`, each halved
/// until it comes nearer.
fn nearest(at: impl Fn(f64) -> Option<(Vec3, Vec3)>, p: Vec3, u: f64) -> Option<f64> {
    let step = |(q, d): (Vec3, Vec3)| (p - q).dot(d) / d.length_squared();
    let here = at(u)?;
    let (mut best, mut far, mut by) = (u, (p - here.0).length(), step(here));
    for _ in 0..60 {
        let to = best + by;
        if to == best || !to.is_finite() {
            break;
        }
        match at(to).map(|here| ((p - here.0).length(), here)) {
            Some((now, here)) if now < far => (best, far, by) = (to, now, step(here)),
            _ => by *= 0.5,
        }
    }
    Some(best)
}

/// The net's point and velocity at `u`.
fn net_at(net: &[Hb], u: f64) -> Option<(Vec3, Vec3)> {
    let mut d: Vec<[f64; 4]> = net.iter().map(|(p, _)| *p).collect();
    let p = d.len().checked_sub(1).filter(|p| *p > 0)?;
    let mix = |a: &[f64; 4], b: &[f64; 4]| {
        let mut out = [0.0; 4];
        for ((o, a), b) in out.iter_mut().zip(a).zip(b) {
            *o = (1.0 - u) * a + u * b;
        }
        out
    };
    while d.len() > 2 {
        d = d
            .windows(2)
            .filter_map(|w| Some(mix(w.first()?, w.get(1)?)))
            .collect();
    }
    let (a, b) = (d.first()?, d.get(1)?);
    let [x, y, z, h] = mix(a, b);
    if h.is_nan() || h <= 0.0 {
        return None;
    }
    let at = Vec3::new(x / h, y / h, z / h);
    let side = |q: &[f64; 4]| Vec3::new(q[0], q[1], q[2]) - at * q[3];
    Some((at, (side(b) - side(a)) * (p as f64 / h)))
}

/// Adds a point's rounding to its error.
fn widen((p, e): &mut Hb, off: Off) {
    let h = p[3].abs();
    for (e, off) in e.iter_mut().zip([off.point, off.point, off.height]) {
        *e = up(*e + off * h);
    }
}

/// A homogeneous point's place and its error there; none where its weight may be zero.
fn placed(&([x, y, z, h], [ex, ey, ez, eh]): &Hb) -> Option<(Vec3, Vec3)> {
    let least = h - eh;
    if least.is_nan() || least <= 0.0 {
        return None;
    }
    let one = |x: f64, e: f64| {
        let q = x / h;
        (q, up((e + q.abs() * eh) / least + 2.0 * EPS * q.abs()))
    };
    let ((x, ex), (y, ey), (z, ez)) = (one(x, ex), one(y, ey), one(z, ez));
    Some((Vec3::new(x, y, z), Vec3::new(ex, ey, ez)))
}

/// Whether the point is within the zone whatever its error.
fn within(&([_, _, z, h], [_, _, ez, eh]): &Hb, tol: f64) -> bool {
    h > eh && z.abs() + ez <= tol * (h - eh)
}

/// A length known from below with one more such length after it, still from below however many are
/// added: the sum is rounded down, but where either is zero it is the other.
pub(super) fn down_by(behind: f64, more: f64) -> f64 {
    let sum = behind + more;
    if behind == 0.0 || more == 0.0 {
        sum
    } else {
        sum.next_down()
    }
}

/// Whether the point is out of the zone whatever its error.
fn beyond(&([_, _, z, h], [_, _, ez, eh]): &Hb, tol: f64) -> bool {
    h > eh && z.abs() - ez > tol * (h + eh)
}

/// The length of the curve of a net: the chord bounds it from below and the polygon from above.
fn polygon(net: &[Hb]) -> [f64; 2] {
    let apart = |a: &Hb, b: &Hb| {
        let ((p, ep), (q, eq)) = (placed(a)?, placed(b)?);
        let (d, e) = ((p - q).length(), (ep + eq).length());
        Some([(d - e) * (1.0 - 8.0 * EPS), (d + e) * (1.0 + 8.0 * EPS)])
    };
    let most = net
        .iter()
        .zip(net.iter().skip(1))
        .map(|(a, b)| apart(a, b).map_or(f64::INFINITY, |d| d[1]))
        .fold(0.0, |s, d| up(s + d));
    let least = net.first().zip(net.last()).and_then(|(a, b)| apart(a, b));
    [least.map_or(0.0, |d| d[0].max(0.0)), most]
}

/// [`polygon`], halved until the two agree to 1e-9 of the length, or no longer come nearer.
fn length(net: &[Hb], work: &mut Work<'_>) -> Result<[f64; 2], SurfaceError> {
    let whole = polygon(net);
    let width = 1e-9 * whole[1];
    let mut cells = vec![(net.to_vec(), whole, width, 12_u32)];
    let mut sum = [0.0, 0.0];
    while let Some((net, [lo, hi], width, depth)) = cells.pop() {
        if hi - lo <= width || depth == 0 || !hi.is_finite() {
            sum = [sum[0] + lo, up(sum[1] + hi)];
            continue;
        }
        work.step()?;
        let halves = [(0.0, 0.5), (0.5, 1.0)].map(|(a, b)| {
            let net = restrict(&net, a, b);
            let l = polygon(&net);
            (net, l)
        });
        let [(_, l), (_, r)] = &halves;
        if l[1] - l[0] + r[1] - r[0] > 0.5 * (hi - lo) {
            // The error of the points, not the bend, holds them apart.
            sum = [
                sum[0] + lo.max(l[0] + r[0]),
                up(sum[1] + hi.min(l[1] + r[1])),
            ];
            continue;
        }
        cells.extend(halves.map(|(net, l)| (net, l, 0.5 * width, depth - 1)));
    }
    Ok([sum[0] * (1.0 - 1e-12), sum[1]])
}

#[cfg(test)]
mod tests;
