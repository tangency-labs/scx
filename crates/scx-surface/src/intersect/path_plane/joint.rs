// Written for solidcorex. Apache-2.0.
//! How a path goes through a joint of two curves, or through one curve's interior knot: in a
//! corner, or on in one direction.
//!
//! Nothing here is an angle chosen beforehand. Each side's direction carries the rounding of the
//! points that gave it, spread over the length it was given by: a line's length, a control leg, a
//! circle's radius. Two sides agree where they differ by no more; and as only the height above
//! the plane is read, a jump of the slope towards the plane past the rounding of the heights is a
//! corner too, however large the coordinates along the plane are.

use scx_curve::Curve;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::super::{Kind, nurbs_curve};
use super::{Off, PathPlaneError, Place, ReadPiece, Reading, Run, Zero, segments, undecided};
use crate::nurbs_invert::up;

const EPS: f64 = f64::EPSILON;

/// How the path goes through a place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Through {
    /// Neither a joint nor a knot, or off the plane.
    Unasked,
    /// The direction jumps by more than its rounding, or a side has none.
    Corner,
    /// The path runs on in one direction, to rounding.
    On {
        /// The largest jump of the slope towards the plane that may stand there: the one computed
        /// and the rounding of both sides.
        hidden: f64,
    },
}

/// One side of a place.
pub(super) struct Side {
    /// How long the figure beside the place is: points moved by `d` turn it by about `d / extent`.
    extent: f64,
    direction: Vec3,
    direction_off: f64,
    /// The slope towards the plane, per length.
    pub(super) rise: f64,
    pub(super) rise_off: f64,
}

impl Side {
    /// Of a direction given by points `length` apart, each with the rounding `off`.
    pub(super) fn of(direction: Vec3, rise: f64, length: f64, off: Off) -> Self {
        let direction_off = off.point / length + 64.0 * EPS;
        Self {
            extent: length,
            direction,
            direction_off,
            rise,
            // A point moved along the path moves its height by the slope's share.
            rise_off: off.height / length + 64.0 * EPS + rise.abs() * direction_off,
        }
    }

    /// The side of a figure `extent` long, however short the leg its direction was given by.
    pub(super) const fn within(self, extent: f64) -> Self {
        Self { extent, ..self }
    }

    /// How the path goes on from this side to the side `to`.
    pub(super) fn through(&self, to: &Self) -> Through {
        let turn = (self.direction - to.direction).length();
        let (jump, off) = ((self.rise - to.rise).abs(), self.rise_off + to.rise_off);
        if turn > self.direction_off + to.direction_off || jump > off {
            return Through::Corner;
        }
        Through::On { hidden: jump + off }
    }

    /// Whether the sides part by more than points moved by `slack`, and the rounding, make them.
    pub(super) fn turns_far(&self, to: &Self, slack: f64) -> bool {
        let turn = (self.direction - to.direction).length();
        let off = self.direction_off + to.direction_off;
        (turn - off) * self.extent.min(to.extent) > 16.0 * slack
    }
}

impl Reading<'_> {
    /// How the path goes through each place of the run.
    pub(super) fn ways(&self, run: &Run<'_>) -> Vec<Through> {
        let places = run.all.get(run.near()).unwrap_or(&[]);
        let count = |f: fn(&Place) -> bool| places.iter().filter(|p| f(p)).count();
        // perf: two zeros need an extremum between them, and a leg in the zone two breaks or an
        // open end: where neither can be, no way is asked for.
        if run.far == [true, true]
            && count(|p| p.joint || p.knot) <= 1
            && count(|p| p.arrive.kind == Kind::Turn) == 0
            && count(|p| p.arrive.kind == Kind::Root) <= 1
        {
            return Vec::new();
        }
        let near = run.near();
        run.all
            .iter()
            .enumerate()
            .map(|(i, p)| {
                if near.contains(&i) && (p.joint || p.knot) {
                    self.through(p)
                } else {
                    Through::Unasked
                }
            })
            .collect()
    }

    /// How the path goes through a joint or knot: as the laws it stands between do, where these are
    /// known by longer stretches than the curves beside it.
    pub(super) fn through(&self, p: &Place) -> Through {
        if let Some((way, _)) = p.way {
            return way;
        }
        self.both(p)
            .map_or(Through::Corner, |(from, to)| from.through(&to))
    }

    /// The two sides of a joint or knot.
    pub(super) fn both(&self, p: &Place) -> Option<(Side, Side)> {
        self.sides_of(p).and_then(|((a, ta), (b, tb))| {
            self.side(a, ta, Approach::Below, p.off)
                .zip(self.side(b, tb, Approach::Above, p.off))
        })
    }

    /// The curve that arrives at the place, a joint or a knot, and the one that leaves it, each
    /// with its parameter there; none across a gap.
    #[expect(
        clippy::type_complexity,
        reason = "two curves, each with its parameter"
    )]
    pub(super) fn sides_of(
        &self,
        p: &Place,
    ) -> Option<((&ReadPiece<'_>, f64), (&ReadPiece<'_>, f64))> {
        if !p.joint {
            let r = self.read.get(p.arrive.piece)?;
            return Some(((r, p.arrive.t), (r, p.arrive.t)));
        }
        let b = p.leave.as_ref()?;
        let (from, to) = (self.before(p.arrive.piece)?, self.after(b.piece)?);
        Some(((from, from.extent.max()), (to, to.extent.min())))
    }

    /// The curve that arrives at the end of `piece`: `piece`, or where that is a point the one
    /// that arrives there.
    fn before(&self, piece: usize) -> Option<&ReadPiece<'_>> {
        let n = self.read.len();
        (0..n)
            .map(|k| (piece + n - k) % n)
            .take_while(|&k| k == piece || self.joined.get(k) == Some(&true))
            .filter_map(|k| self.read.get(k))
            .find(|r| !self.still(r))
    }

    /// As [`Self::before`], the curve that leaves the start of `piece`.
    fn after(&self, piece: usize) -> Option<&ReadPiece<'_>> {
        let n = self.read.len();
        (0..n)
            .map(|k| (piece + k) % n)
            .take_while(|&k| k == piece || self.joined.get((k + n - 1) % n) == Some(&true))
            .filter_map(|k| self.read.get(k))
            .find(|r| !self.still(r))
    }

    /// Whether the curve is one point, to its own rounding.
    fn still(&self, r: &ReadPiece<'_>) -> bool {
        let off = |t: f64| r.off(self.target, t).point;
        let off = off(r.extent.min()).max(off(r.extent.max()));
        let [a, b] = r.ends;
        a.distance(b) <= off && r.reach() <= off
    }

    /// The curve's side of its point at `t`, whose rounding is `off`.
    pub(super) fn side(&self, r: &ReadPiece<'_>, t: f64, side: Approach, off: Off) -> Option<Side> {
        let mut extent = None;
        let (direction, length) = if let Curve::Nurbs(n) = r.curve {
            let (a, b, poles) = nurbs_curve::poles_beside(n, t, side)?;
            let legs = poles.iter().zip(poles.iter().skip(1));
            extent = Some(legs.map(|((p, _), (q, _))| p.distance(*q)).sum());
            let leg = leg_at(&poles, (t - a) / (b - a), r.curve.point(t))?;
            let length = leg.length();
            if !(length > 0.0 && length.is_finite()) {
                return None;
            }
            (leg / length, length)
        } else {
            let jet = r.curve.jet::<2>(t, side);
            let speed = jet.d[0].length();
            if !(speed > 0.0 && speed.is_finite()) {
                return None;
            }
            let direction = jet.d[0] / speed;
            let length = if let Curve::Line(_) = r.curve {
                speed * r.extent.length()
            } else {
                let bend = (jet.d[1] - direction * jet.d[1].dot(direction)) / (speed * speed);
                let turn = bend.length();
                if turn > 0.0 { turn.recip() } else { speed }.min(speed)
            };
            (direction, length)
        };
        let rise = direction.dot(self.target.axes.z);
        let side = Side::of(direction, rise, length, off);
        Some(side.within(extent.unwrap_or(length)))
    }

    /// That the path between two zeros, no corner told between them, turns back smoothly there.
    ///
    /// Each joint and knot between them may hide a corner within its rounding. Were every one of
    /// these taken away, the height at a place would fall by no more than the jump times the
    /// path's length from there to the nearer zero, summed. While the largest height stays above
    /// that, the path still leaves the plane and comes back, so a smooth turn stands between the
    /// two whatever is hidden.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`](crate::error::SurfaceError::Undecided) where that is not so. It is given from half the height on
    /// already: the turn is then as much a corner's as a curve's.
    pub(super) fn smooth_between(
        &self,
        run: &Run<'_>,
        ways: &[Through],
        a: &Zero,
        b: &Zero,
    ) -> Result<(), PathPlaneError> {
        let hidden = |i: usize| match ways.get(i) {
            Some(Through::On { hidden }) => Some(*hidden),
            _ => None,
        };
        let inside = a.to + 1..b.from;
        if inside.clone().all(|i| hidden(i).is_none()) {
            return Ok(());
        }
        // How far along the path each place stands from either zero, no less than it does, each
        // summed from its own end: a long way on one side takes nothing from a short one.
        let mut ways: Vec<f64> = segments(run.all.get(a.to..=b.from).unwrap_or(&[]))
            .iter()
            .map(|s| {
                let r = self.read.get(s.piece);
                r.map_or(0.0, |r| r.travel(s.from, s.to))
            })
            .collect();
        let sums = |ways: &[f64]| -> Vec<f64> {
            let sum = |s: &mut f64, d: &f64| {
                *s = up(*s + d);
                Some(*s)
            };
            ways.iter().scan(0.0, sum).collect()
        };
        let before = sums(&ways);
        ways.reverse();
        let after = sums(&ways);
        let (mut moved, mut height) = (0.0_f64, 0.0_f64);
        let mut most: Option<(f64, &Place)> = None;
        for i in inside {
            // `inside` starts one past the first zero and ends one short of the other.
            let ends = before.get(i - a.to - 1).zip(after.get(b.from - i - 1));
            let (Some(p), Some((&s, &t))) = (run.all.get(i), ends) else {
                continue;
            };
            height = height.max(p.at().abs() - p.off.height);
            if let Some(hidden) = hidden(i) {
                let by = hidden * s.min(t);
                moved += by;
                if most.is_none_or(|(m, _)| by > m) {
                    most = Some((by, p));
                }
            }
        }
        match most {
            Some((_, p)) if 2.0 * moved >= height => Err(undecided(p)),
            _ => Ok(()),
        }
    }

    /// That a zero of several places, each on the plane to rounding, is one meeting: no two roots
    /// in it farther apart than the zone, the path crossing at both, have a corner between them,
    /// or a joint that may hide one for as much as half the turn from the one to the other.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Undecided`](crate::error::SurfaceError::Undecided) at that corner: its side of the plane, and so whether the path
    /// crosses twice or touches, is hidden by rounding.
    pub(super) fn one_meeting(
        &self,
        run: &Run<'_>,
        ways: &[Through],
        zero: &Zero,
    ) -> Result<(), PathPlaneError> {
        let way = |i: usize| ways.get(i).copied().unwrap_or(Through::Unasked);
        // perf: most zeros are one or two places, or hold no joint or knot.
        if zero.to < zero.from + 2 || (zero.from..=zero.to).all(|i| way(i) == Through::Unasked) {
            return Ok(());
        }
        // The last crossing root, and the joints and knots since: the worst of them, and the
        // jumps they may hide.
        let mut last: Option<(Point3, f64)> = None;
        let mut since: Option<(f64, &Place)> = None;
        let mut hidden = 0.0;
        for i in zero.from..=zero.to {
            let Some(p) = run.all.get(i) else { break };
            let jump = match way(i) {
                Through::Unasked => 0.0,
                Through::Corner => f64::INFINITY,
                Through::On { hidden } => hidden,
            };
            if jump > 0.0 {
                hidden += jump;
                if since.is_none_or(|(most, _)| jump > most) {
                    since = Some((jump, p));
                }
            }
            if p.arrive.kind != Kind::Root {
                continue;
            }
            let rise = self
                .curve(&p.arrive)
                .and_then(|r| self.side(r, p.arrive.t, Approach::Above, p.off))
                .filter(|s| s.rise.abs() > s.rise_off)
                .map(|s| s.rise);
            let Some((at, rise)) = self.position(&p.arrive).zip(rise) else {
                continue;
            };
            if let (Some((from, before)), Some((_, q))) = (last, since)
                && before * rise < 0.0
                && from.distance(at) > self.tol
                && 2.0 * hidden >= (before - rise).abs()
            {
                return Err(undecided(q));
            }
            (last, since, hidden) = (Some((at, rise)), None, 0.0);
        }
        Ok(())
    }
}

/// The leg of a span's net along its tangent at `u`: between the last two points of the curve's
/// construction there, each a point of the figure. The derivative is as long as the weights make
/// it, and rounded by as much more. The points are taken from `about`, the curve's point.
fn leg_at(poles: &[(Point3, f64)], u: f64, about: Point3) -> Option<Vec3> {
    let mut d: Vec<(Vec3, f64)> = poles.iter().map(|&(p, w)| ((p - about) * w, w)).collect();
    while d.len() > 2 {
        d = d
            .iter()
            .zip(d.iter().skip(1))
            .map(|(&(p, v), &(q, w))| (p * (1.0 - u) + q * u, v * (1.0 - u) + w * u))
            .collect();
    }
    let &[(p, v), (q, w)] = d.as_slice() else {
        return None;
    };
    Some(q / w - p / v)
}
