// Written for solidcorex. Apache-2.0.
//! One radius law for the two rounds between parallel cylinders. Its parameter is axial
//! distance from one end of the overlap. The vertex picks that end before any union.
//! Station planes locate the centres. The circles of contact on the balls generally lie
//! in different planes (see the station in the track module).

use core::f64::consts::TAU;

use scx_brep::Brep;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Law, LawRound, Measure};

use super::blocks::{blocks, price};
use super::track::root;
use super::wall::Seat;
use super::{BetweenAsk, BetweenError, LEAST_ZONES, Pair, Size};

/// The radius for the initial wall read and, for a varying ball, the start of the law.
/// A constant law follows the existing analytic route even if passed directly in `Size::Law`.
pub(super) fn read(
    body: &Brep,
    request: &BetweenAsk,
    ask: usize,
) -> Result<(Length, Option<Point3>), BetweenError> {
    match &request.size {
        Size::Radius(r) | Size::ChordWidth(r) => Ok((*r, None)),
        Size::Law(law) if law.measure() == Measure::Radius => {
            if let Some(r) = law.constant() {
                return Ok((Length::from_mm(r), None));
            }
            if law.round() != LawRound::RollingBall || law.pieces() != 1 || request.near.is_some() {
                return Err(BetweenError::SizeKind { ask });
            }
            let start = body
                .vertex(law.from())
                .ok_or(BetweenError::LawStart { ask })?;
            Ok((Length::from_mm(law.largest()), Some(start.point())))
        }
        _ => Err(BetweenError::SizeKind { ask }),
    }
}

/// Place the polynomial on the common height and check the whole run before fitting.
/// In the seat, x = a + b r and y² = (R + r)² - x². The ball in front stays clear
/// of the midplane by d if y² - (r + d)² > 0. This is concave in r, so it suffices to
/// check the two extremes of the radius. Even two balls at different heights are then
/// separated. At equality at an interior minimum, r' vanishes and the two arcs touch.
pub(super) fn place(
    pair: Pair,
    size: &Size,
    ask: usize,
    start: f64,
    [lo, hi]: [f64; 2],
    zone: f64,
) -> Result<Law, BetweenError> {
    let Size::Law(input) = size else {
        return Err(BetweenError::Definition);
    };
    if pair.gap() <= LEAST_ZONES * zone {
        return Err(BetweenError::WallsCross);
    }
    if !hi.is_finite() {
        return Err(BetweenError::Apart);
    }
    let (from, to) = if (start - lo).abs() <= zone {
        (lo, hi)
    } else if (start - hi).abs() <= zone {
        (hi, lo)
    } else {
        return Err(BetweenError::LawStart { ask });
    };
    let law = Law::new(
        input.measure(),
        input.round(),
        input.values(0),
        from,
        1.0 / (to - from),
    )
    .map_err(|_| BetweenError::Definition)?;
    check(pair, &law, ask, [lo, hi], zone)?;
    Ok(law)
}

/// Apply the same clearance test to the working interval of the fitted net.
/// Its margin is outside the ask, so failure there makes the extension unsupported.
pub(super) fn check(
    pair: Pair,
    law: &Law,
    ask: usize,
    [lo, hi]: [f64; 2],
    zone: f64,
) -> Result<(), BetweenError> {
    for z in extrema(law, lo, hi) {
        let r = law.at(z);
        if !crate::radius_supported(r, zone) {
            return Err(BetweenError::Size {
                size: Length::from_mm(r),
            });
        }
        let ball = pair.ball(r, false).ok_or(BetweenError::TooSmall {
            ask,
            gap: Length::from_mm(pair.gap()),
            fits: None,
        })?;
        // Keep both contacts on the facing halves of the walls.
        if !(ball.centre.x > 0.0 && ball.centre.x < pair.apart)
            || r * f64::EPSILON * 64.0 > zone
            || ball.bow() <= zone
        {
            return Err(BetweenError::TooLarge { ask });
        }
        if 2.0 * (ball.centre.y - r) <= LEAST_ZONES * zone {
            return Err(BetweenError::RollsThroughAt {
                ask,
                height: Length::from_mm((z - law.origin()).abs()),
            });
        }
    }
    Ok(())
}

/// Endpoints and stationary radii. A cubic's rate is quadratic. Split at its turning
/// point so each sign change brackets one root, including two between adjacent samples.
fn extrema(law: &Law, lo: f64, hi: f64) -> Vec<f64> {
    let mut places = vec![lo, hi];
    let mut split = lo;
    if let &[a, b, c, d] = law.values() {
        let (u, v, w) = (b - a, c - b, d - c);
        let turn = law.origin() + (u - v) / ((u - v) + (w - v)) / law.scale();
        if lo < turn && turn < hi {
            split = turn;
            places.push(turn);
        }
    }
    for (a, b) in [(lo, split), (split, hi)] {
        let (da, db) = (law.rate(a), law.rate(b));
        if da.is_sign_positive() != db.is_sign_positive() {
            let sign = db.signum();
            if let Some(z) = root(|z| Some(sign * law.rate(z)), a, b) {
                places.push(z);
            }
        }
    }
    places
}

/// How many pieces an edge beside a round is read in before it counts as under it.
const PIECES: usize = 4096;

/// A wall that a varying ball rolls on, between the heights its law is placed on.
pub(super) struct Rolled<'a, F> {
    pub(super) law: &'a Law,
    pub(super) heights: [f64; 2],
    pub(super) seat: &'a Seat,
    /// The wall's axis in the seat's plane, its radius, and the way along x to the other wall.
    pub(super) centre: Point2,
    pub(super) radius: f64,
    pub(super) toward: f64,
    /// The contacts in front and behind at a height, as directions from the axis.
    pub(super) contacts: F,
    pub(super) zone: f64,
}

/// A piece of an edge: its middle's place across the axis, how far it strays from there
/// that way, and its heights.
struct Piece {
    middle: Vec2,
    stray: f64,
    heights: [f64; 2],
}

impl<F: Fn(f64) -> Option<[Vec2; 2]>> Rolled<'_, F> {
    /// The heights at which an edge of the wall lies under the filling, or may: `None` is proved
    /// over the whole edge, not at stations. The wall's contacts spread as the radius grows, so
    /// over any stretch of heights they stand widest at an end or a stationary radius of the
    /// law. A straight edge is a ruling and is judged once by that. Any other is halved until
    /// each piece is clear of the widest contacts at its heights; one that is not at the size of
    /// the zone, or in [`PIECES`], counts as under the filling. The first pieces are the
    /// [`blocks`] of the edge, and each is paid for by its spans before it is read.
    pub(super) fn under(
        &self,
        curve: &Curve,
        over: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<[f64; 2]>, BetweenError> {
        let (lo, hi) = (over.min(), over.max());
        let mut pay = |units: u64| {
            stop.check()?;
            budget.charge(units).map_err(BetweenError::Exhausted)
        };
        pay(1)?;
        // a hair within the slack of a zone
        let line = curve.line_within_paid(over, self.zone / 64.0, || pay(1))?;
        if line.is_some() {
            return Ok(self.meets(&self.straight([lo, hi].map(|t| curve.point(t)))));
        }
        let mut halves = Vec::new();
        // the pieces read, but for the first of each block after the first
        let mut read = 1;
        for block in blocks(curve, [lo, hi]) {
            let mut next = Some(block);
            while let Some([a, b]) = next {
                pay(price(curve, [a, b]))?;
                let piece = self.boxed(curve, [a, b]);
                if let Some(met) = self.meets(&piece) {
                    let mid = f64::midpoint(a, b);
                    let whole = piece.stray <= self.zone || read >= PIECES || mid <= a || mid >= b;
                    // a point under it settles the edge
                    let point = || self.meets(&self.straight([curve.point(mid); 2]));
                    if let Some(met) = if whole { Some(met) } else { point() } {
                        return Ok(Some(met));
                    }
                    halves.extend([[mid, b], [a, mid]]);
                }
                next = halves.pop();
                read += usize::from(next.is_some());
            }
        }
        Ok(None)
    }

    /// The straight piece between two points.
    fn straight(&self, ends: [Point3; 2]) -> Piece {
        let [p, q] = ends.map(|p| self.across(p));
        let [z, w] = ends.map(|p| self.seat.height(p));
        Piece {
            middle: (p + q) * 0.5,
            stray: 0.5 * (q - p).length(),
            heights: [z.min(w), z.max(w)],
        }
    }

    /// The piece of `curve` over `[a, b]` by the box round it.
    fn boxed(&self, curve: &Curve, [a, b]: [f64; 2]) -> Piece {
        let near = curve.enclose_over(a, b);
        let sides = [near.x, near.y, near.z];
        let middle = Point3::from_array(sides.map(|s| f64::midpoint(s.lo, s.hi)));
        let half = Vec3::from_array(sides.map(|s| 0.5 * (s.hi - s.lo)));
        let along = |v: Vec3| half.x * v.x.abs() + half.y * v.y.abs() + half.z * v.z.abs();
        let tall = along(self.seat.z);
        let z = self.seat.height(middle);
        Piece {
            middle: self.across(middle),
            stray: fmath::hypot(along(self.seat.x), along(self.seat.y)),
            heights: [z - tall, z + tall],
        }
    }

    /// A point's place across the axis, `x` towards the other wall.
    fn across(&self, p: Point3) -> Vec2 {
        let d = p - self.seat.origin;
        let x = d.dot(self.seat.x) - self.centre.x;
        Vec2::new(x * self.toward, d.dot(self.seat.y) - self.centre.y)
    }

    /// The heights of `piece` at which it may lie between the contacts.
    fn meets(&self, piece: &Piece) -> Option<[f64; 2]> {
        let [from, to] = piece.heights;
        let [low, high] = self.heights;
        if from > high + self.zone || to < low - self.zone {
            return None;
        }
        let (from, to) = (from.max(low - self.zone), to.min(high + self.zone));
        let met = Some([from, to]);
        let off = piece.middle.length();
        // not told: as wide as its distance from the axis, or no number at all
        if !(piece.stray < off && from <= to) {
            return met;
        }
        let half = fmath::asin(piece.stray / off) + self.zone / self.radius;
        let at = fmath::atan2(piece.middle.y, piece.middle.x);
        for z in extrema(self.law, from, to) {
            let Some(contacts) = (self.contacts)(z) else {
                return met;
            };
            let [front, behind] = contacts.map(|c| fmath::atan2(c.y, c.x * self.toward));
            // round the far side as well
            for turn in [0.0, TAU, -TAU] {
                if at + turn - half <= front && at + turn + half >= behind {
                    return met;
                }
            }
        }
        None
    }
}

/// Cut a characteristic arc by a cap. Its middle may meet the plane on a ball
/// a little beyond the overlap. Walk the same polynomial from the plane to the first place
/// where the arc's point has crossed it: a longer step can pass over balls that touch both
/// walls to a height where none does. `None` where they end before that.
pub(super) fn at_level(above: impl Fn(f64) -> Option<f64>, z: f64, radius: f64) -> Option<f64> {
    /// The steps to a radius, and how many radii are walked.
    const STEPS: u32 = 32;
    const RADII: u32 = 2;
    let offset = above(z)?;
    if offset == 0.0 {
        return Some(z);
    }
    let step = -offset.signum() * radius / f64::from(STEPS);
    let mut from = z;
    for k in 1..=STEPS * RADII {
        let to = z + step * f64::from(k);
        if above(to)?.is_sign_positive() != offset.is_sign_positive() {
            return root(above, from.min(to), from.max(to));
        }
        from = to;
    }
    None
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use core::sync::atomic::{AtomicU32, Ordering};

    use super::super::blocks::tests::circle;
    use super::*;

    /// A round of 10 to 12 beside a wall of radius 15, the other wall along `x`, read against an
    /// edge that is a circle in `n` spans about `centre`, square to `x`. `stop` is set when the
    /// contacts are asked for the `at`th time. The answer, and the units used of `limit`.
    fn read(
        (centre, n): (Point3, u32),
        over: [f64; 2],
        limit: u64,
        at: Option<u32>,
    ) -> (Result<Option<[f64; 2]>, BetweenError>, u64) {
        let edge = circle(centre, [Vec3::Y, Vec3::Z], 2.0, n);
        let values = [10.0, 12.0];
        let law = Law::new(
            Measure::Radius,
            LawRound::RollingBall,
            &values,
            0.0,
            1.0 / 30.0,
        )
        .unwrap();
        let seat = Seat {
            origin: Point3::new(0.0, 0.0, 0.0),
            x: Vec3::X,
            y: Vec3::Y,
            z: Vec3::Z,
        };
        let (stop, asked) = (Stop::new(), AtomicU32::new(0));
        let contacts = |z: f64| {
            let nth = asked.fetch_add(1, Ordering::Relaxed) + 1;
            if Some(nth) == at {
                stop.set();
            }
            let a = 0.5 + z / 300.0;
            let (s, c) = fmath::sin_cos(a);
            Some([Vec2::new(c, s), Vec2::new(c, -s)])
        };
        let rolled = Rolled {
            law: &law,
            heights: [0.0, 30.0],
            seat: &seat,
            centre: Point2::new(0.0, 0.0),
            radius: 15.0,
            toward: 1.0,
            contacts,
            zone: 1e-5,
        };
        let mut budget = Budget::new(limit);
        let over = Extent1d::new(over[0], over[1]).unwrap();
        let met = rolled.under(&edge, over, &mut budget, &stop);
        (met, budget.used())
    }

    /// An edge in many spans, clear of the round on the wall's far side, costs its spans, and none
    /// is read that is not paid for: a small grant ends at the first block and a stop set inside
    /// it at the next, however long the edge is, and a short trim costs its own spans.
    #[test]
    fn an_edge_in_many_spans_is_paid_for_and_polls_the_stop_block_by_block() {
        let whole = [0.0, TAU];
        for n in [64, 10_000] {
            let far = (Point3::new(-15.0, 0.0, 15.0), n);
            // two for the straight test: before the edge, and before its ends
            let (met, used) = read(far, whole, u64::MAX, None);
            assert_eq!(met.unwrap(), None);
            assert_eq!(used, 2 + u64::from(n));
            let (short, used) = read(far, whole, 3, None);
            assert!(matches!(short, Err(BetweenError::Exhausted(_))));
            assert_eq!(used, 2 + 16);
            // a block that is clear asks for the contacts at its two ends
            for (at, blocks) in [(1, 1), (3, 2), (5, 3)] {
                let (stopped, used) = read(far, whole, u64::MAX, Some(at));
                assert!(matches!(stopped, Err(BetweenError::Stopped)));
                assert_eq!(used, 2 + 16 * blocks, "{n}");
            }
            // one pole more: it is off the trim's chord
            let span = TAU / f64::from(n);
            let trim = [30.5 * span, 32.5 * span];
            let (met, used) = read(far, trim, u64::MAX, None);
            assert_eq!(met.unwrap(), None);
            assert_eq!(used, 3 + 3);
        }
    }

    /// Beside the contacts the answer does not hang on the number of spans: an edge under the round
    /// is met, one that only comes near is clear.
    #[test]
    fn an_edge_is_met_or_clear_in_any_number_of_spans() {
        for n in [4, 64, 10_000] {
            // the contacts stand at 0.5 to 0.6; at the height 15 at 0.55
            for (angle, under) in [(0.0, true), (0.6, true), (0.75, false), (3.0, false)] {
                let (s, c) = fmath::sin_cos(angle);
                let at = Point3::new(15.0 * c, 15.0 * s, 15.0);
                let (met, _) = read((at, n), [0.0, TAU], u64::MAX, None);
                assert_eq!(met.unwrap().is_some(), under, "{n} {angle}");
            }
        }
    }

    /// The arc's point is at the plane for the centre 3 below it, and the balls end 4 below:
    /// twice the distance to the plane is past them. Mirrored, the same.
    #[test]
    fn the_cut_is_found_short_of_the_last_ball() {
        for way in [1.0, -1.0] {
            let above = |h: f64| (h * way >= -4.0).then_some(h + 3.0 * way);
            let at = at_level(above, 0.0, 10.0).unwrap();
            assert!((at + 3.0 * way).abs() < 1e-12, "{at}");
            let short = |h: f64| (h * way >= -2.0).then_some(h + 3.0 * way);
            assert_eq!(at_level(short, 0.0, 10.0), None);
        }
    }
}
