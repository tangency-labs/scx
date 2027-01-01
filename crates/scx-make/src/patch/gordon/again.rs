// Written for solidcorex. Apache-2.0.
//! Where a network's curves are placed a second time (issue #4531).
//!
//! A network runs its curves by their length and stands its sections at the mean of their shares
//! along the curves across. Between the sections it is blended by cubics, and for some networks that
//! place makes the blend turn back on itself though another doesn't. The curves are met from any
//! place, so such a network is placed again before it is refused ([`super::surface_face`]). Neither
//! way reads how a curve is written: both start from its shape.
//!
//! - **[`nearest`].** The cubic through a curve's crossings is what the sections alone give there,
//!   and what the curve has over it is carried along every section. Where the two are far apart, a
//!   swing of the curve is laid over sections that do not have it. So the sections stand where that
//!   cubic comes nearest to the curves across, and a curve runs along it at the cubic's pace.
//! - **[`ends_shorter`].** A cubic through uneven sections swings out most in the first and last
//!   interval. At half the width each, it swings less, and no side of a narrow surface is carried
//!   over the other.

use super::super::monotone::Monotone;
use super::super::pace::{self, Pace};
use super::super::{PatchError, at as at_param, defect};
use super::{CROSS_DEGREE, Strand, samples};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::matrix::Matrix;
use scx_num::vector3d::Point3;
use scx_nurbs::fit::{self, End};
use scx_nurbs::{Approach, NurbsCurve};

/// The steps between two sections the search measures at.
const SEARCH_STEPS: usize = 16;
/// The rounds of the search at most.
const SEARCH_ROUNDS: usize = 60;
/// The points on the curves across the search reads at most: a round that would pass them is not
/// begun, and the sections stay where the last one left them.
const SEARCH_POINTS: usize = 2_000_000;
/// The steps the search solves a round in at most, each damped ten times as much as the one before.
const SEARCH_DAMPINGS: usize = 10;
/// The damping of the first step, over the largest of the squares' own, and the least.
const DAMPING: [f64; 2] = [1e-3, 1e-9];
/// The step of a difference the search takes its slopes from, in the logarithm of an interval.
const SLOPE_STEP: f64 = 1e-4;
/// The search ends where a round moves no logarithm of an interval by more.
const SEARCH_END: f64 = 1e-9;
/// The least interval between two sections, over the mean one.
const LEAST_INTERVAL: f64 = 0.05;
/// The steps between two sections a curve's pace is stated at.
const PACE_STEPS: usize = 64;

/// Where the sections stand, and each curve across on its way there.
pub(super) struct Placing {
    /// The common parameters of the sections, from 0 to 1.
    pub(super) at: Vec<f64>,
    /// For each curve across, its unit parameter by the common one.
    pub(super) maps: Vec<Monotone>,
}

/// The ways a network is placed again, in the order they are tried.
#[derive(Clone, Copy)]
pub(super) enum Way {
    /// [`nearest`].
    Nearest,
    /// [`ends_shorter`].
    EndsShorter,
}

impl Way {
    pub(super) const ALL: [Self; 2] = [Self::Nearest, Self::EndsShorter];

    /// The sections, now at `at` along the curves `strands`, placed this way; `None` where it says
    /// nothing for them.
    pub(super) fn place(
        self,
        strands: &[Strand],
        at: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Placing>, PatchError> {
        match self {
            Self::Nearest => nearest(strands, at, budget, stop),
            Self::EndsShorter => ends_shorter(strands, at, budget, stop),
        }
    }
}

/// The sections at `at` with the first and the last interval at half their width, `None` where there
/// are fewer than four sections: with three both are end intervals.
fn ends_shorter(
    strands: &[Strand],
    at: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placing>, PatchError> {
    let &[_, first, .., last, _] = at else {
        return Ok(None);
    };
    pace::pay(budget, stop, (strands.len() + 1) * at.len())?;
    let (a, b) = (0.5 * first, 1.0 - 0.5 * (1.0 - last));
    let inner = at.iter().skip(1).take(at.len() - 2);
    let mut out = vec![0.0];
    out.extend(inner.map(|x| a + (b - a) * ((x - first) / (last - first))));
    out.push(1.0);
    let maps = strands
        .iter()
        .map(|s| Monotone::new(&out, if s.point { &out } else { &s.own }))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Some(Placing { at: out, maps }))
}

/// A curve across as the search reads it.
struct Across<'s> {
    strand: &'s Strand,
    /// Its points at its crossings.
    points: Vec<[f64; 3]>,
    /// Its length.
    pace: Pace,
    /// Its shares of its length at its crossings.
    share: Vec<f64>,
}

/// The sections, now at `at`, where the cubics through the crossings of `strands` are nearest to
/// those curves. `None` with fewer than three sections, whose cubic is a line at any place, and for
/// a curve that has no pace there: a point, one that stands still, or one whose crossings are
/// at one place.
fn nearest(
    strands: &[Strand],
    at: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Placing>, PatchError> {
    if at.len() < 3 || strands.iter().any(|s| s.point || s.own.len() != at.len()) {
        return Ok(None);
    }
    let mut across = Vec::with_capacity(strands.len());
    for strand in strands {
        pace::pay(budget, stop, 2 * at.len())?;
        let pace = Pace::new(&strand.rail, &strand.own, budget, stop)?;
        let points = strand
            .own
            .iter()
            .map(|&s| Ok(strand.point(s)?.to_array()))
            .collect::<Result<Vec<_>, PatchError>>()?;
        let share = strand
            .own
            .iter()
            .map(|&s| pace.share_of(&strand.rail, s))
            .collect::<Result<Vec<_>, PatchError>>()?;
        if !rises(&share) {
            return Ok(None);
        }
        across.push(Across {
            strand,
            points,
            pace,
            share,
        });
    }
    let Some(found) = search(&across, at, budget, stop)? else {
        return Ok(None);
    };
    let mut maps = Vec::with_capacity(across.len());
    for c in &across {
        let Some(map) = c.map(&found, budget, stop)? else {
            return Ok(None);
        };
        maps.push(map);
    }
    Ok(Some(Placing { at: found, maps }))
}

fn rises(xs: &[f64]) -> bool {
    xs.windows(2).all(|w| matches!(w, [a, b] if a < b))
}

/// The intervals between sections by their logarithms, of which only the differences count: every
/// value is a place with no interval below [`LEAST_INTERVAL`].
fn placed(logs: &[f64]) -> Vec<f64> {
    let n = logs.len() as f64;
    let most = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let parts: Vec<f64> = logs.iter().map(|q| fmath::exp(q - most)).collect();
    let whole: f64 = parts.iter().sum();
    let mut out = Vec::with_capacity(logs.len() + 1);
    let mut sum = 0.0;
    out.push(0.0);
    for p in &parts {
        sum += LEAST_INTERVAL / n + (1.0 - LEAST_INTERVAL) * p / whole;
        out.push(sum);
    }
    if let Some(last) = out.last_mut() {
        *last = 1.0;
    }
    out
}

/// The sections from `at` to where the cubics are nearest to the curves, by damped least squares
/// (Levenberg and Marquardt): a round moves every interval at once, so the order the sections
/// are counted in does not turn the search one way. `None` where a cubic stands still at `at`.
fn search(
    across: &[Across<'_>],
    at: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<f64>>, PatchError> {
    let count = at.len() - 1;
    let once = across.len() * SEARCH_STEPS * at.len();
    let least = LEAST_INTERVAL / count as f64;
    let mut logs: Vec<f64> = at
        .windows(2)
        .map(|w| match w {
            [a, b] => fmath::ln((b - a - least).max(0.1 * least)),
            _ => 0.0,
        })
        .collect();
    let off = |logs: &[f64], budget: &mut Budget| -> Result<Option<Vec<f64>>, PatchError> {
        let at = placed(logs);
        let mut out = Vec::new();
        for c in across {
            pace::pay(budget, stop, 2 * SEARCH_STEPS * at.len())?;
            if !c.off(&at, &mut out)? {
                return Ok(None);
            }
        }
        Ok(Some(out))
    };
    let squares = |off: &[f64]| off.iter().map(|d| d * d).sum::<f64>();
    let Some(mut now) = off(&logs, budget)? else {
        return Ok(None);
    };
    let mut damping = DAMPING[0];
    let mut read = once;
    for _ in 0..SEARCH_ROUNDS {
        read += (2 * count + SEARCH_DAMPINGS) * once;
        if read > SEARCH_POINTS {
            break;
        }
        let mut slopes = Vec::with_capacity(count);
        for i in 0..count {
            let beside = |by: f64, budget: &mut Budget| {
                let mut to = logs.clone();
                if let Some(q) = to.get_mut(i) {
                    *q += by;
                }
                off(&to, budget)
            };
            let (Some(a), Some(b)) = (beside(-SLOPE_STEP, budget)?, beside(SLOPE_STEP, budget)?)
            else {
                return Ok(Some(placed(&logs)));
            };
            let slope = |(a, b): (&f64, &f64)| (b - a) / (2.0 * SLOPE_STEP);
            slopes.push(a.iter().zip(&b).map(slope).collect::<Vec<f64>>());
        }
        // every slope by every slope
        pace::pay(budget, stop, count * count * now.len())?;
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
        let most = slopes.iter().map(|s| squares(s)).fold(0.0, f64::max);
        if most.is_nan() || most <= 0.0 {
            break;
        }
        let normal: Vec<f64> = slopes
            .iter()
            .flat_map(|a| slopes.iter().map(move |b| dot(a, b) / most))
            .collect();
        let down: Vec<f64> = slopes.iter().map(|s| -dot(s, &now) / most).collect();
        let mut moved = 0.0;
        for _ in 0..SEARCH_DAMPINGS {
            pace::pay(budget, stop, count * count * count)?;
            let mut a = normal.clone();
            for d in a.iter_mut().step_by(count + 1) {
                *d += damping;
            }
            let Some(by) = Matrix::from_row_major(count, count, a)
                .and_then(|a| a.solve_linear_system(&down))
                .ok()
                .map(|s| s.x)
            else {
                break;
            };
            let to: Vec<f64> = logs.iter().zip(&by).map(|(q, d)| q + d).collect();
            let nearer = off(&to, budget)?.filter(|o| squares(o) < squares(&now));
            if let Some(there) = nearer {
                moved = by.iter().fold(0.0, |m: f64, d| m.max(d.abs()));
                (logs, now) = (to, there);
                damping = (0.1 * damping).max(DAMPING[1]);
                break;
            }
            damping *= 10.0;
        }
        if moved <= SEARCH_END {
            break;
        }
    }
    Ok(Some(placed(&logs)))
}

impl Across<'_> {
    /// The cubic through the crossings, the sections at `at`.
    fn cubic(&self, at: &[f64]) -> Result<NurbsCurve<3>, PatchError> {
        let degree = CROSS_DEGREE.min(at.len() - 1);
        fit::interpolate(&self.points, at, degree, &End::Point, &End::Point)
            .map_err(|_| defect("a cubic through crossings"))?
            .into_curve()
            .map_err(PatchError::Compatible)
    }

    /// How far the curve is from its cubic at the same common parameters, the curve between two
    /// crossings at the cubic's share of its length there, by coordinate into `out`; their squares
    /// add up to the mean square. Whether the cubic runs on between all crossings.
    fn off(&self, at: &[f64], out: &mut Vec<f64>) -> Result<bool, PatchError> {
        let cubic = self.cubic(at)?;
        let xs = samples(at, SEARCH_STEPS);
        let mut points: Vec<Point3> = Vec::with_capacity(xs.len());
        let mut long = Vec::with_capacity(xs.len());
        let mut sum = 0.0;
        for &x in &xs {
            let p = at_param(&cubic, x)?;
            if let Some(q) = points.last() {
                sum += p.distance(*q);
            }
            points.push(p);
            long.push(sum);
        }
        let Some(map) = self.shares(
            &long
                .iter()
                .copied()
                .step_by(SEARCH_STEPS)
                .collect::<Vec<_>>(),
        )?
        else {
            return Ok(false);
        };
        let share = 1.0 / (points.len() as f64).sqrt();
        for (p, l) in points.iter().zip(&long) {
            let own = self.pace.own_at(map.at(*l));
            let d = (self.strand.point(own)? - *p) * share;
            out.extend([d.x, d.y, d.z]);
        }
        Ok(out.iter().all(|d| d.is_finite()))
    }

    /// The curve's share of its length by the cubic's length, which is `long` at the crossings.
    fn shares(&self, long: &[f64]) -> Result<Option<Monotone>, PatchError> {
        if !rises(long) {
            return Ok(None);
        }
        Monotone::new(long, &self.share).map(Some)
    }

    /// The curve's unit parameter by the common one, the sections at `at`: its speed is stated with
    /// every value, so the map bends only as the cubic's length does.
    fn map(
        &self,
        at: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Monotone>, PatchError> {
        let cubic = self.cubic(at)?;
        let length = Pace::new(&cubic, at, budget, stop)?;
        let long = at
            .iter()
            .map(|&x| length.share_of(&cubic, x))
            .collect::<Result<Vec<_>, PatchError>>()?;
        let Some(shares) = self.shares(&long)? else {
            return Ok(None);
        };
        let xs = samples(at, PACE_STEPS);
        pace::pay(budget, stop, PACE_STEPS * xs.len())?;
        let (mut ys, mut slopes) = (Vec::with_capacity(xs.len()), Vec::with_capacity(xs.len()));
        let rail = &self.strand.rail;
        for (i, &x) in xs.iter().enumerate() {
            pace::poll(stop)?;
            let [share, by_long, _] = shares.jet(length.share_of(&cubic, x)?);
            // a crossing is where it was found
            let own = match (i % PACE_STEPS, self.strand.own.get(i / PACE_STEPS)) {
                (0, Some(&own)) => own,
                _ => self.pace.own_of(rail, share)?,
            };
            let slope = |side: Approach| -> Result<f64, PatchError> {
                let cubic = pace::speed(&cubic, x, side)? / length.length();
                Ok(cubic * by_long * self.pace.length() / pace::speed(rail, own, side)?)
            };
            let end = i + 1 == xs.len();
            let after = slope(if end {
                Approach::Below
            } else {
                Approach::Above
            })?;
            let before = if i == 0 {
                after
            } else {
                slope(Approach::Below)?
            };
            if !(before.is_finite() && after.is_finite()) {
                return Ok(None);
            }
            ys.push(own);
            slopes.push([before, after]);
        }
        if !rises(&ys) {
            return Ok(None);
        }
        Monotone::with_slopes(&xs, &ys, slopes).map(Some)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::patch::{homogeneous, unit};
    use scx_nurbs::KnotVector;

    /// The cubic through four points, at a third each of its own parameter, on the weights
    /// `1, f, f^2, f^3`: one curve at any `f`, run at another pace.
    fn swinging(f: f64) -> Strand {
        let poles = [
            [0.0, 0.0, 0.0],
            [9.0, 0.0, -11.0],
            [-4.0, 0.0, 28.0],
            [3.0, 0.0, 16.0],
        ];
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let weights = vec![1.0, f, f * f, f * f * f];
        let rail = NurbsCurve::new(kv, poles.to_vec(), Some(weights)).unwrap();
        // the point at `t` of the plain cubic is at `t / (t + f (1 - t))` of this one
        let own = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0].map(|t: f64| t / (t + f * (1.0 - t)));
        Strand {
            work: unit(&homogeneous(&rail).unwrap()).unwrap(),
            rail,
            own: own.to_vec(),
            point: false,
            given: None,
        }
    }

    /// Where the curve across is a cubic through the sections, they stand where it meets them on its
    /// own parameter, from any first place, and it runs there as that cubic, however it is
    /// written.
    #[test]
    fn sections_stand_where_their_cubic_is_the_curve() {
        let stop = Stop::new();
        let plain = swinging(1.0);
        for f in [1.0, 0.5, 3.0] {
            let strand = swinging(f);
            let mut budget = Budget::new(1 << 24);
            let one = core::slice::from_ref(&strand);
            let found = nearest(one, &[0.0, 0.25, 0.75, 1.0], &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert!((found.at[1] - 1.0 / 3.0).abs() < 1e-3, "{:?}", found.at);
            assert!((found.at[2] - 2.0 / 3.0).abs() < 1e-3, "{:?}", found.at);
            for i in 0..=40 {
                let x = f64::from(i) / 40.0;
                let off = strand
                    .point(found.maps[0].at(x))
                    .unwrap()
                    .distance(plain.point(x).unwrap());
                assert!(off < 0.05, "{f}: {off} at {x}");
            }
        }
    }

    /// The search asks for the stop and pays before it reads.
    #[test]
    fn the_search_stops_and_pays() {
        let strand = swinging(1.0);
        let one = core::slice::from_ref(&strand);
        let at = [0.0, 0.25, 0.75, 1.0];
        let stop = Stop::new();
        let mut free = Budget::new(1 << 24);
        nearest(one, &at, &mut free, &stop).unwrap().unwrap();
        for grant in [0, free.used() / 2, free.used() - 1] {
            let got =
                nearest(one, &at, &mut Budget::new(grant), &stop).map(|found| found.is_some());
            assert!(matches!(got, Err(PatchError::Exhausted(_))), "{grant}");
        }
        stop.set();
        let got = nearest(one, &at, &mut free, &stop).map(|found| found.is_some());
        assert!(matches!(got, Err(PatchError::Stopped)));
    }

    /// The end intervals are halved and the inner sections keep their proportions; three sections
    /// have no inner interval to widen.
    #[test]
    fn end_intervals_are_halved() {
        let at = [0.0, 0.2, 0.5, 0.6, 1.0];
        let (mut free, stop) = (Budget::new(1 << 10), Stop::new());
        let mut strand = swinging(1.0);
        strand.own = at.to_vec();
        let one = core::slice::from_ref(&strand);
        let found = ends_shorter(one, &at, &mut free, &stop).unwrap().unwrap();
        for (x, want) in found.at.iter().zip([0.0, 0.1, 0.625, 0.8, 1.0]) {
            assert!((x - want).abs() < 1e-15, "{:?}", found.at);
        }
        for (x, own) in found.at.iter().zip(at) {
            assert!((found.maps[0].at(*x) - own).abs() < 1e-15);
        }
        let three = ends_shorter(one, &[0.0, 0.5, 1.0], &mut free, &stop);
        assert!(three.unwrap().is_none());
        let got = ends_shorter(one, &at, &mut Budget::new(0), &stop).map(|found| found.is_some());
        assert!(matches!(got, Err(PatchError::Exhausted(_))));
    }
}
