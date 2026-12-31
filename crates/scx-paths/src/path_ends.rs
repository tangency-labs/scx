// Written for solidcorex. Apache-2.0.
//! The ends of a path sweep that shrink to a point ([`SweepEnd`], issue 3252): a weld bead's
//! run-out.
//!
//! The section at the distance `d` from the path's end is the sweep's own section there, shrunk
//! about the path by `s(d)`: with the end's length `L`, `d / L` for a taper and
//! `sqrt(1 - (1 - d / L)^2)`, a quarter ellipse, for a rounded one. At the path's end it is a point
//! on the path, where the walls close with no cap.
//!
//! **The point.** An ellipse meets the path at a right angle: near its end `d` goes by the square of
//! the angle, so a corner of the section that lies on the path (a bead's root) would come to a stop
//! there, and its edge have no tangent. A rounded end is therefore a cone over its last step, the
//! last 1 / 1868 of its length, up to the ellipse's own section there. Of [`LEAST`] steps the cone is
//! inside the ellipse by at most `(pi / 2 / 48)^2 / 8`, 1 / 7470 of the length, along the path.
//!
//! **Short ends.** A loft's point must lie past its last section's plane by more than the resolution.
//! The cone's first row is `length (pi / 2 / n)^2 / 8` from the point with `n` steps, so an end shorter
//! than 14976 zones (0.15 mm) has fewer steps, for two zones there: 12 at the least length there is
//! ([`SHORTEST`]), its cone the last 1 / 116 of that. The cone is then inside the ellipse by some two
//! zones.
//!
//! **Volume.** The sections of a square profile sweep `integral of the area ds` where the path runs
//! through their centroid (Pappus), and the area goes by `s^2`: over the end that is a third of the
//! length for a taper and two thirds for a rounded end.
//!
//! **Folding.** A shrunk section lies in the plane of the whole one and reaches no farther from the
//! path. The bend rule (module `bend`) holds a point `w` off the path to `1 - kappa . w > 0`, which
//! holds for `s w`, `0 <= s <= 1`, wherever it does for `w`: a sweep it lets through has ends that
//! do not turn back either. The walls' slope inward moves a point within its section's plane, and
//! so changes nothing in that.
//!
//! **Beside the path.** Where the path runs through the section or along its outline the walls close
//! round the point. A section wholly beside it moves over to the path as it shrinks, and a rounded end's
//! tip is all but square to the path: the near side of the wall and the far one then run into each other in a needle
//! thinner than the resolution. Each wall of an end is asked for that as the full check asks it
//! ([`NurbsSurface::curved_fold`](scx_nurbs_surface::NurbsSurface::curved_fold)), and one that is proved
//! to is refused ([`SweepEndFault::Folded`]). What that search leaves open is built and
//! owes [`Owed::WallsFold`](scx_num::cert::Owed::WallsFold), and the full check says so too. A round section of radius 1 whose centre is 3 off the path folds with a rounded end of 2 and not with one of 8.
//!
//! **Edges.** The wall is cut where an end begins. A taper starts there with a crease. A rounded end
//! runs on smoothly, but a loft closes on a point at its far end only, so a sweep with two rounded
//! ends is cut anyway, and one with one is cut alike. It is cut at its creases too, within an end as
//! between them: the loft to the point starts at the crease nearest to it. Within an end a joint of
//! the path where its curvature jumps turns the wall of a square section too, as it shrinks there
//! ([`Ends::rate`]): the section's point `w` moves on at `(1 - kappa . s w) t + s' w`.

use scx_make::MakeError;
use scx_num::fmath;
use scx_num::units::Length;

use crate::kink::Meter;

/// The least stations of a shrinking end. The rows across a rounded one are a cubic spline through
/// a quarter ellipse at this many even angles: a bead of radius 1 with two such ends of 5 mm and
/// nothing between is off its volume by 1.7e-7 of it, and by 7e-7 with 32 of them.
const LEAST: usize = 48;
/// The even steps on that cone. A cubic spline's ripple from a change of step falls to about a
/// quarter with each row: after four the rows at the point run evenly to a hundredth.
const CONE: usize = 4;
/// The least length of a shrinking end, in zones: 0.01 mm.
const SHORTEST: f64 = 1000.0;
/// How many zones of an end's length go to the square of its steps: `16 / (pi / 2)^2`, for two zones
/// from the point to the cone's first row.
const SQUARED: f64 = 6.5;
/// How near, in zones, an end begins to a joint or to where the other one does to begin there.
const BESIDE: f64 = 4.0;
/// The least sections of the wall between two ends: as many as its degree across them needs.
const BETWEEN: usize = 4;

/// How a sweep ends ([`crate::sweep_point_path_ended`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum SweepEnd {
    /// On the whole section, with a cap.
    #[default]
    Square,
    /// In a point on the path: the section shrinks evenly over `length` of the path. An end that would
    /// begin within 4 times the resolution of a joint of the path, or of where the other end begins,
    /// begins there.
    Taper {
        /// How far along the path the end reaches.
        length: Length,
    },
    /// In a point on the path: the section shrinks as a quarter ellipse over `length` of the path,
    /// closed at the point by a cone over the last 1 / 1868 of it: a corner of the section on the path
    /// would stop there without. The cone is inside the ellipse by at most 1 / 7470 of the length,
    /// measured along the path. An end shorter than 0.15 mm at the usual resolution of 0.00001 has a
    /// longer cone, up to 1 / 116 of it, inside by some two times the resolution.
    Round {
        /// How far along the path the end reaches.
        length: Length,
    },
}

impl SweepEnd {
    /// Its length, `None` for a square one.
    #[must_use]
    pub const fn length(self) -> Option<Length> {
        match self {
            Self::Square => None,
            Self::Taper { length } | Self::Round { length } => Some(length),
        }
    }

    /// How large the section is at the share `x` of the end's length from its point, a rounded end a
    /// cone up to the share `tip`.
    fn scale(self, x: f64, tip: f64) -> f64 {
        let x = x.clamp(0.0, 1.0);
        match self {
            Self::Square => 1.0,
            Self::Taper { .. } => x,
            // `1 - (1 - x)^2`, with no difference of near numbers at the point
            Self::Round { .. } => {
                let round = |x: f64| (x * (2.0 - x)).sqrt();
                if x < tip {
                    round(tip) * (x / tip)
                } else {
                    round(x)
                }
            }
        }
    }

    /// By how much [`Self::scale`] grows with `x`.
    fn slope(self, x: f64, tip: f64) -> f64 {
        match self {
            Self::Square => 0.0,
            Self::Taper { .. } => 1.0,
            Self::Round { .. } if x < tip => self.scale(tip, tip) / tip,
            Self::Round { .. } => (1.0 - x) / self.scale(x, tip),
        }
    }

    /// The share of the end's length from its point of its station `i` of `n`: even for a taper, at
    /// even angles of the ellipse for a rounded one.
    fn share(self, i: usize, n: usize) -> f64 {
        let x = i as f64 / n as f64;
        match self {
            Self::Square | Self::Taper { .. } => x,
            Self::Round { .. } => quarter(x),
        }
    }
}

/// How far from a quarter ellipse's point, as a share of its length, it is at `x` quarter turns:
/// `1 - cos`, as twice a sine squared.
fn quarter(x: f64) -> f64 {
    let half = fmath::sin(core::f64::consts::FRAC_PI_4 * x);
    2.0 * half * half
}

/// Why a sweep has no shrinking end ([`crate::PathSweepCause::End`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SweepEndFault {
    /// The end's length (`end` 0 at the path's start, 1 at its end) is not a number, or less than
    /// `least`.
    Length {
        /// Which end.
        end: usize,
        /// The length asked for.
        length: Length,
        /// The least length there is.
        least: Length,
    },
    /// The two ends are together longer than the path, or one leaves nothing of it to the other.
    TooLong {
        /// Their lengths together.
        ends: Length,
        /// The path's.
        path: Length,
    },
    /// A wall of the end would lie on itself near its point: two sheets of it nearer to each other than the
    /// resolution over a disc wider than it. A short rounded end does that where the section lies
    /// wholly beside the path. Another length, or a taper, may not; it need not be so at every length
    /// below one that does.
    Folded {
        /// Which end.
        end: usize,
    },
    /// The path is closed: it has no ends.
    Closed,
    /// The path turns a corner after its segment `piece`.
    Corner {
        /// The segment before the corner.
        piece: usize,
    },
    /// The region has a hole, which would meet its outline at the point.
    Hole,
    /// Guide rails size the section.
    Rails,
    /// The sweep twists.
    Twist,
    /// The sweep has an end scale.
    Scale,
}

impl SweepEndFault {
    /// Its stable name.
    pub(crate) const fn name(&self) -> &'static str {
        match self {
            Self::Length { .. } => "end_length",
            Self::TooLong { .. } => "ends_too_long",
            Self::Folded { .. } => "end_folded",
            Self::Closed => "end_closed_path",
            Self::Corner { .. } => "end_corner",
            Self::Hole => "end_hole",
            Self::Rails => "end_rails",
            Self::Twist => "end_twist",
            Self::Scale => "end_scale",
        }
    }

    /// Whether another length would do, as against a sweep that has no such ends yet.
    pub(crate) const fn by_length(&self) -> bool {
        matches!(
            self,
            Self::Length { .. } | Self::TooLong { .. } | Self::Folded { .. }
        )
    }
}

/// The two ends of an open path of the length `total`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Ends {
    kinds: [SweepEnd; 2],
    total: f64,
    /// The fractions of the path the ends begin at: 0 and 1 where they are square.
    pub(crate) cuts: [f64; 2],
    /// The least steps of each end, and the last of them a rounded one's cone.
    steps: [usize; 2],
}

impl Ends {
    /// `kinds` on a path of the length `total` with its joints at the fractions `joints`. An end that
    /// begins within [`BESIDE`] zones of a joint or of the path's other end begins there, and two that
    /// leave no more than that between them meet: a piece of wall so short is a sliver, or no step.
    pub(crate) fn new(
        kinds: [SweepEnd; 2],
        total: f64,
        joints: &[f64],
        zone: f64,
    ) -> Result<Self, SweepEndFault> {
        let least = SHORTEST * zone;
        let (mut lengths, mut steps) = ([0.0; 2], [LEAST; 2]);
        for (end, (kind, slot)) in kinds.iter().zip(&mut lengths).enumerate() {
            if let Some(length) = kind.length() {
                let long = length.mm();
                // not a number is refused too
                if long.is_nan() || long < least {
                    let least = Length::from_mm(least);
                    return Err(SweepEndFault::Length { end, length, least });
                }
                *slot = long;
                if let Some(n) = steps.get_mut(end) {
                    *n = LEAST.min((long / (SQUARED * zone)).sqrt() as usize).max(1);
                }
            }
        }
        let [a, b] = lengths;
        let long = SweepEndFault::TooLong {
            ends: Length::from_mm(a + b),
            path: Length::from_mm(total),
        };
        if (a + b).partial_cmp(&(total + zone)) != Some(core::cmp::Ordering::Less) {
            return Err(long);
        }
        let beside = BESIDE * zone / total;
        let near = |u: f64| {
            let off = |j: f64| (j - u).abs();
            let joint = joints
                .iter()
                .copied()
                .min_by(|&a, &b| off(a).total_cmp(&off(b)));
            joint.filter(|&j| off(j) <= beside).unwrap_or(u)
        };
        let snapped = |u: f64| {
            if u <= beside {
                0.0
            } else if 1.0 - u <= beside {
                1.0
            } else {
                near(u)
            }
        };
        let (from, to) = (snapped(a / total), snapped(1.0 - b / total));
        let to = if to - from <= beside { from } else { to };
        let ends = Self {
            kinds,
            total,
            cuts: [from, to],
            steps,
        };
        // an end on all of the path but a few zones leaves the other none
        if (ends.shrinks(0) && from == 0.0) || (ends.shrinks(1) && to == 1.0) {
            return Err(long);
        }
        Ok(ends)
    }

    /// Whether the end `end` closes on a point.
    pub(crate) fn shrinks(&self, end: usize) -> bool {
        self.kinds.get(end).is_some_and(|k| *k != SweepEnd::Square)
    }

    /// How large the section at the fraction `u` is.
    pub(crate) fn scale(&self, u: f64) -> f64 {
        let ([first, last], [from, to]) = (self.kinds, self.cuts);
        let [a, b] = self.steps.map(|n| quarter(1.0 / n as f64));
        // each end over its own stretch as cut, so that it is whole where it begins
        let head = if u < from {
            first.scale(u / from, a)
        } else {
            1.0
        };
        let tail = if u > to {
            last.scale((1.0 - u) / (1.0 - to), b)
        } else {
            1.0
        };
        head * tail
    }

    /// How large the section within an end at the fraction `u` is, and by how much it grows per unit of
    /// the path's length; `None` outside the ends and where one begins.
    pub(crate) fn rate(&self, u: f64) -> Option<[f64; 2]> {
        let ([first, last], [from, to]) = (self.kinds, self.cuts);
        let [a, b] = self.steps.map(|n| quarter(1.0 / n as f64));
        let (kind, x, tip, long) = if self.shrinks(0) && u < from {
            (first, u / from, a, from * self.total)
        } else if self.shrinks(1) && u > to {
            (last, (1.0 - u) / (1.0 - to), b, (to - 1.0) * self.total)
        } else {
            return None;
        };
        Some([kind.scale(x, tip), kind.slope(x, tip) / long])
    }

    /// The stations `at` of the sweep, in order from 0 to 1, with each shrinking end's own in place
    /// of those that lay in it; the path's `joints` stay, and the stretch between the ends has
    /// [`BETWEEN`] at least. `whole` is how many the sweep has over the path: an end has no fewer to
    /// its length. What is gone over and what is made is paid for on `meter` before.
    ///
    /// # Errors
    ///
    /// `meter`'s.
    pub(crate) fn place(
        &self,
        at: &mut Vec<f64>,
        joints: &[f64],
        whole: usize,
        zone: f64,
        meter: &mut Meter<'_>,
    ) -> Result<(), MakeError> {
        let [from, to] = self.cuts;
        meter.spend(at.len() + 2 * joints.len() + BETWEEN)?;
        // the path's ends, its joints and where an end begins stay whatever is beside them
        let mut firm = vec![0.0, from, to, 1.0];
        firm.extend(joints);
        firm.sort_by(f64::total_cmp);
        firm.dedup();
        let within = |u: f64| (self.shrinks(0) && u < from) || (self.shrinks(1) && u > to);
        let apart = zone / self.total;
        at.retain(|&u| !within(u) && clear(&firm, u, apart));
        for (end, (kind, least)) in self.kinds.into_iter().zip(self.steps).enumerate() {
            if !self.shrinks(end) {
                continue;
            }
            let long = if end == 0 { from } else { 1.0 - to };
            // a rounded end's widest step is `pi / 2` times its even one
            let n = (long * whole as f64 * core::f64::consts::FRAC_PI_2).ceil() as usize;
            let n = n.max(least);
            meter.spend(n + CONE)?;
            let tip = match kind {
                SweepEnd::Round { .. } => quarter(1.0 / least as f64),
                SweepEnd::Square | SweepEnd::Taper { .. } => 0.0,
            };
            let cone = (1..=CONE).map(|i| tip * (i as f64 / CONE as f64));
            let mut own = vec![0.0];
            own.extend(cone.filter(|&x| x > 0.0));
            own.extend((1..n).map(|i| kind.share(i, n)).filter(|&x| x > tip));
            own.push(1.0);
            // one nearer than half its step to a firm one is left to that
            at.extend(own.windows(3).filter_map(|w| {
                let [a, x, b] = *w else { return None };
                let half = 0.5 * long * (x - a).min(b - x);
                let u = if end == 0 { long * x } else { 1.0 - long * x };
                clear(&firm, u, half).then_some(u)
            }));
        }
        at.extend(&firm);
        at.sort_by(f64::total_cmp);
        at.dedup();
        let inside = at.iter().filter(|&&u| u > from && u < to).count();
        if inside + 2 < BETWEEN && to > from {
            let share = |k: usize| from + (to - from) * (k as f64 / (BETWEEN - 1) as f64);
            let step = (to - from) / (BETWEEN - 1) as f64;
            at.retain(|&u| {
                !(u > from && u < to) || firm.binary_search_by(|f| f.total_cmp(&u)).is_ok()
            });
            at.extend(
                (1..BETWEEN - 1)
                    .map(share)
                    .filter(|&u| clear(&firm, u, 0.25 * step)),
            );
            at.sort_by(f64::total_cmp);
        }
        Ok(())
    }
}

/// Whether `u` is farther than `apart` from each of `firm`, which are in order.
fn clear(firm: &[f64], u: f64, apart: f64) -> bool {
    let next = firm.partition_point(|&f| f < u);
    let before = next.checked_sub(1).and_then(|i| firm.get(i));
    let beside = [before, firm.get(next)];
    beside.into_iter().flatten().all(|&f| (f - u).abs() > apart)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::budget::{Budget, Stop};

    /// [`Ends::place`] on `grant` units.
    fn place(
        ends: &Ends,
        joints: &[f64],
        grant: u64,
        stop: &Stop,
    ) -> (Result<Vec<f64>, MakeError>, u64) {
        let mut at: Vec<f64> = (0..=10).map(|i| f64::from(i) / 10.0).collect();
        let budget = &mut Budget::new(grant);
        let made = ends.place(&mut at, joints, 10, 1e-5, &mut Meter { budget, stop });
        (made.map(|()| at), budget.used())
    }

    fn mm(l: f64) -> Length {
        Length::from_mm(l)
    }

    #[test]
    fn an_end_is_whole_where_it_begins_and_a_point_at_its_end() {
        let kinds = [
            SweepEnd::Taper { length: mm(2.0) },
            SweepEnd::Round { length: mm(4.0) },
        ];
        let ends = Ends::new(kinds, 10.0, &[], 1e-5).unwrap();
        let near = |u: f64, s: f64| assert!((ends.scale(u) - s).abs() < 1e-12, "{u}");
        near(0.0, 0.0);
        near(0.05, 0.25);
        near(0.2, 1.0);
        near(0.5, 1.0);
        near(0.6, 1.0);
        // 3 of 4 from where it begins
        near(0.9, (1.0_f64 - 0.75 * 0.75).sqrt());
        near(1.0, 0.0);
        // the cone at its point: half as wide halfway up it
        let step = 1.0 / LEAST as f64;
        let tip = 0.4 * quarter(step);
        near(1.0 - tip, fmath::sin(core::f64::consts::FRAC_PI_2 * step));
        near(1.0 - tip / 2.0, ends.scale(1.0 - tip) / 2.0);
        // how fast it grows along the path, on the taper, the ellipse and the cone
        assert_eq!(ends.rate(0.2), None);
        assert_eq!(ends.rate(0.4), None);
        for u in [0.1, 0.7, 0.9, 1.0 - tip / 2.0] {
            let h = 1e-8;
            let want = (ends.scale(u + h) - ends.scale(u - h)) / (2.0 * h * 10.0);
            let [size, grows] = ends.rate(u).unwrap();
            assert_eq!(size, ends.scale(u));
            assert!((grows - want).abs() < 1e-6 * want.abs().max(1.0), "{u}");
        }
        let (at, spent) = place(&ends, &[0.1], u64::MAX, &Stop::new());
        let at = at.unwrap();
        // the stations there were and those of the two ends, before they are made
        assert!(spent >= 11 + 2 * LEAST as u64, "{spent}");
        for grant in [0, 11, spent - 1] {
            assert!(place(&ends, &[0.1], grant, &Stop::new()).0.is_err());
        }
        let stop = Stop::new();
        stop.set();
        let (stopped, spent) = place(&ends, &[0.1], u64::MAX, &stop);
        assert!(stopped.is_err() && spent == 0);
        assert!(at.windows(2).all(|w| w[0] < w[1]));
        assert!(
            [0.0, 0.1, 0.2, 0.3, 0.5, 0.6, 1.0]
                .iter()
                .all(|u| at.contains(u))
        );
        assert!(!at.contains(&0.7));
        assert!(at.iter().filter(|&&u| u < 0.2).count() >= LEAST);
        assert!(at.iter().filter(|&&u| u > 0.6).count() >= LEAST);
    }

    #[test]
    fn ends_meet_on_a_joint_or_are_refused() {
        let taper = |l: f64| SweepEnd::Taper { length: mm(l) };
        let new = |a, b| Ends::new([a, b], 10.0, &[0.4], 1e-5);
        assert_eq!(new(taper(4.000_03), taper(3.0)).unwrap().cuts, [0.4, 0.7]);
        assert_eq!(new(taper(3.999_97), taper(3.0)).unwrap().cuts, [0.4, 0.7]);
        assert_eq!(new(taper(4.0), taper(6.0)).unwrap().cuts, [0.4, 0.4]);
        assert_eq!(new(taper(3.0), taper(6.999_97)).unwrap().cuts, [0.3; 2]);
        assert_eq!(new(taper(10.0), SweepEnd::Square).unwrap().cuts, [1.0; 2]);
        assert_eq!(new(SweepEnd::Square, taper(10.0)).unwrap().cuts, [0.0; 2]);
        let long = new(taper(4.0), taper(6.001)).unwrap_err();
        assert!(matches!(long, SweepEndFault::TooLong { .. }));
        for bad in [0.0, -1.0, 1e-5, 0.009_9, f64::NAN] {
            let e = new(SweepEnd::Square, taper(bad)).unwrap_err();
            let SweepEndFault::Length { end: 1, least, .. } = e else {
                panic!("{bad}: {e:?}")
            };
            assert!((least.mm() - 0.01).abs() < 1e-15);
        }
        assert_eq!(new(SweepEnd::Square, taper(0.01)).unwrap().steps, [48, 12]);
        // the first end leaves the other nothing
        let path = |a, b| Ends::new([taper(a), taper(b)], 0.02, &[], 1e-5);
        assert!(path(0.01, 0.01).is_ok());
        assert!(path(0.01, 0.010_02).is_err());
        // an endless one is no length, or too long
        assert!(new(taper(f64::INFINITY), SweepEnd::Square).is_err());
    }

    /// The stretch between two ends has sections enough for a cubic wall, and an end's own stations
    /// keep off a joint in it.
    #[test]
    fn a_short_stretch_between_two_ends_has_its_own_stations() {
        let kinds = [
            SweepEnd::Round { length: mm(4.55) },
            SweepEnd::Taper { length: mm(4.55) },
        ];
        let joints = [0.2];
        let ends = Ends::new(kinds, 10.0, &joints, 1e-5).unwrap();
        let at = place(&ends, &joints, u64::MAX, &Stop::new()).0.unwrap();
        let [from, to] = ends.cuts;
        assert!(at.windows(2).all(|w| w[0] < w[1]));
        assert!(at.contains(&0.2) && at.contains(&from) && at.contains(&to));
        assert!(at.iter().filter(|&&u| u >= from && u <= to).count() >= BETWEEN);
        let k = at.iter().position(|&u| u == 0.2).unwrap();
        let (before, after) = (at[k] - at[k - 1], at[k + 1] - at[k]);
        assert!(before > 0.003 && after > 0.003, "{before} {after}");
    }
}
