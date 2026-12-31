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
//! last 1 / 1868 of its length ([`TIP`]), up to the ellipse's own section there.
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
//! **Edges.** The wall is cut where an end begins. A taper starts there with a crease. A rounded end
//! runs on smoothly, but a loft closes on a point at its far end only, so a sweep with two rounded
//! ends is cut anyway, and one with one is cut alike.

use scx_num::fmath;
use scx_num::units::Length;

/// The least stations of a shrinking end. The rows across a rounded one are a cubic spline through
/// a quarter ellipse at this many even angles: a bead of radius 1 with two such ends of 5 mm and
/// nothing between is off its volume by 1.7e-7 of it, and by 7e-7 with 32 of them.
const LEAST: usize = 48;
/// Where a rounded end turns from its cone to its ellipse, in quarter turns: one of [`LEAST`] steps.
/// The cone is inside the ellipse by at most `(pi / 2 / 48)^2 / 8`, 1 / 7470 of the end's length.
const TIP: f64 = 1.0 / LEAST as f64;
/// The even steps on that cone. A cubic spline's ripple from a change of step falls to about a
/// quarter with each row: after four the rows at the point run evenly to a hundredth.
const CONE: usize = 4;
/// Stations nearer than this many zones to each other are one.
const APART: f64 = 4.0;

/// How a sweep ends ([`crate::sweep_point_path_ended`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum SweepEnd {
    /// On the whole section, with a cap.
    #[default]
    Square,
    /// In a point on the path: the section shrinks evenly over `length` of the path.
    Taper {
        /// How far along the path the end reaches.
        length: Length,
    },
    /// In a point on the path: the section shrinks as a quarter ellipse over `length` of the path.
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

    /// How large the section is at the share `x` of the end's length from its point.
    fn scale(self, x: f64) -> f64 {
        let x = x.clamp(0.0, 1.0);
        match self {
            Self::Square => 1.0,
            Self::Taper { .. } => x,
            // `1 - (1 - x)^2`, with no difference of near numbers at the point
            Self::Round { .. } => {
                let round = |x: f64| (x * (2.0 - x)).sqrt();
                let tip = quarter(TIP);
                if x < tip {
                    round(tip) * (x / tip)
                } else {
                    round(x)
                }
            }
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
    /// The end's length (`end` 0 at the path's start, 1 at its end) is not a number, or no more than
    /// the resolution.
    Length {
        /// Which end.
        end: usize,
        /// The length asked for.
        length: Length,
    },
    /// The two ends are together longer than the path.
    TooLong {
        /// Their lengths together.
        ends: Length,
        /// The path's.
        path: Length,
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
        matches!(self, Self::Length { .. } | Self::TooLong { .. })
    }
}

/// The two ends of an open path of the length `total`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Ends {
    kinds: [SweepEnd; 2],
    total: f64,
    /// The fractions of the path the ends begin at: 0 and 1 where they are square.
    pub(crate) cuts: [f64; 2],
}

impl Ends {
    /// `kinds` on a path of the length `total` with its joints at the fractions `joints`. An end that
    /// begins within `zone` of a joint begins there, and two that leave no more than that between
    /// them meet.
    pub(crate) fn new(
        kinds: [SweepEnd; 2],
        total: f64,
        joints: &[f64],
        zone: f64,
    ) -> Result<Self, SweepEndFault> {
        let mut lengths = [0.0; 2];
        for (end, (kind, slot)) in kinds.iter().zip(&mut lengths).enumerate() {
            if let Some(length) = kind.length() {
                // not a number is refused too
                if length.mm().partial_cmp(&zone) != Some(core::cmp::Ordering::Greater) {
                    return Err(SweepEndFault::Length { end, length });
                }
                *slot = length.mm();
            }
        }
        let [a, b] = lengths;
        if (a + b).partial_cmp(&(total + zone)) != Some(core::cmp::Ordering::Less) {
            return Err(SweepEndFault::TooLong {
                ends: Length::from_mm(a + b),
                path: Length::from_mm(total),
            });
        }
        let near = |u: f64| {
            let joint = joints.iter().find(|&&j| (j - u).abs() * total <= zone);
            joint.copied().unwrap_or(u)
        };
        let snapped = |u: f64| {
            if u * total <= zone {
                0.0
            } else if (1.0 - u) * total <= zone {
                1.0
            } else {
                near(u)
            }
        };
        let (from, to) = (snapped(a / total), snapped(1.0 - b / total));
        let to = if (to - from) * total <= zone {
            from
        } else {
            to
        };
        Ok(Self {
            kinds,
            total,
            cuts: [from, to],
        })
    }

    /// Whether the end `end` closes on a point.
    pub(crate) fn shrinks(&self, end: usize) -> bool {
        self.kinds.get(end).is_some_and(|k| *k != SweepEnd::Square)
    }

    /// How large the section at the fraction `u` is.
    pub(crate) fn scale(&self, u: f64) -> f64 {
        let ([first, last], [from, to]) = (self.kinds, self.cuts);
        // each end over its own stretch as cut, so that it is whole where it begins
        let head = if u < from { first.scale(u / from) } else { 1.0 };
        let tail = if u > to {
            last.scale((1.0 - u) / (1.0 - to))
        } else {
            1.0
        };
        head * tail
    }

    /// The stations `at` of the sweep, in order from 0 to 1, with each shrinking end's own in place
    /// of those that lay in it; the path's `joints` stay. `whole` is how many the sweep has over the
    /// path: an end has no fewer to its length.
    pub(crate) fn place(&self, at: &mut Vec<f64>, joints: &[f64], whole: usize, zone: f64) {
        let [from, to] = self.cuts;
        let mut own = vec![from, to];
        for (end, kind) in self.kinds.into_iter().enumerate() {
            if !self.shrinks(end) {
                continue;
            }
            let long = if end == 0 { from } else { 1.0 - to };
            // a rounded end's widest step is `pi / 2` times its even one
            let n = (long * whole as f64 * core::f64::consts::FRAC_PI_2).ceil() as usize;
            let n = n.max(LEAST);
            let round = matches!(kind, SweepEnd::Round { .. });
            let cone = (1..=CONE).map(|i| quarter(TIP) * (i as f64 / CONE as f64));
            let shares = (1..n)
                .map(|i| kind.share(i, n))
                .filter(|&x| !round || x > quarter(TIP));
            let shares = shares.chain(cone.filter(|_| round));
            own.extend(shares.map(|x| {
                let d = long * x;
                if end == 0 { d } else { 1.0 - d }
            }));
        }
        let within = |u: f64| (self.shrinks(0) && u < from) || (self.shrinks(1) && u > to);
        let kept = |u: f64| u == 0.0 || u == 1.0 || joints.contains(&u);
        at.retain(|&u| kept(u) || !within(u));
        let apart = APART * zone / self.total;
        // the path's ends, its joints and where an end begins stay whatever is beside them
        let firm = |u: f64| kept(u) || u == from || u == to;
        at.extend(own);
        at.sort_by(f64::total_cmp);
        at.dedup();
        let all = at.clone();
        at.retain(|&u| firm(u) || !all.iter().any(|&v| firm(v) && (u - v).abs() <= apart));
        at.dedup_by(|b, a| !firm(*b) && *b - *a <= apart);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
        let tip = 0.4 * quarter(TIP);
        near(1.0 - tip, fmath::sin(core::f64::consts::FRAC_PI_2 * TIP));
        near(1.0 - tip / 2.0, ends.scale(1.0 - tip) / 2.0);
        let mut at: Vec<f64> = (0..=10).map(|i| f64::from(i) / 10.0).collect();
        ends.place(&mut at, &[0.1], 10, 1e-5);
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
        assert_eq!(new(taper(4.000_005), taper(3.0)).unwrap().cuts, [0.4, 0.7]);
        assert_eq!(new(taper(4.0), taper(6.0)).unwrap().cuts, [0.4, 0.4]);
        assert_eq!(new(taper(10.0), SweepEnd::Square).unwrap().cuts, [1.0; 2]);
        assert_eq!(new(SweepEnd::Square, taper(10.0)).unwrap().cuts, [0.0; 2]);
        let long = new(taper(4.0), taper(6.001)).unwrap_err();
        assert!(matches!(long, SweepEndFault::TooLong { .. }));
        for bad in [0.0, -1.0, 1e-5, f64::NAN] {
            let e = new(SweepEnd::Square, taper(bad)).unwrap_err();
            assert!(matches!(e, SweepEndFault::Length { end: 1, .. }), "{bad}");
        }
        // an endless one is no length, or too long
        assert!(new(taper(f64::INFINITY), SweepEnd::Square).is_err());
    }
}
