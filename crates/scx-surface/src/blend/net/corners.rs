// Written for solidcorex. Apache-2.0.
//! Where a blend's rail turns a corner though both its faces are smooth (row `PF9437`, the pin's
//! `ProceduralBlend::rail_creases`).
//!
//! Across a line of a support where its curvature jumps (a simple knot of a quadratic, [`breaks`])
//! the ball's centre goes on smoothly, since the normal does, but the contact is `C + r n`: its
//! direction reads the normal's derivative, so it turns unless the ball crosses the line square.
//! By `r` times the jump, to the first order: 3.5 degrees for a ball of 1 crossing at 20 degrees
//! from level onto a radius of 5.3. A chamfer held by offsets turns so too; the feet of one held
//! by distances from the edge go on smoothly, since they read no normal.
//!
//! The pin reads the turn off the net's rows at its stations; here it is read at the station
//! itself, before there is a net.

use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use super::{How, breaks, crease_station, feet_x, jumps_beside, one_station_by, station};
use crate::blend::spine::Scales;
use crate::blend::walk::BATCH;
use crate::blend::{Blend, Spine, Support};
use crate::one_to_one::Halted;

/// The parts a run is read in for a foot that passes a crease: a foot that passes one and comes
/// back within a part is not seen.
const PARTS: u32 = 64;

/// How far off a line, as a share of the run, a rail's direction is read: past the margin a foot
/// counts as on a line by ([`super::station::on_knot`]), where which piece holds it is rounding,
/// and so near that a rail bending at a radius of a thousandth of the run turns by 1e-3 at most.
const BESIDE: f64 = 5e-7;

/// The units a crossing is charged for the stations tried at it, some ten, and a corner for those
/// its line and its two sides are read at.
const TRIED: u64 = 16;

/// A place on the run and the four unknowns of its feet there.
type Place = (f64, [f64; 4]);

/// A line a foot passes and the pairs of places to look for the station on it between.
type Crossing = (f64, Vec<(Place, Place)>);

/// The feet's `i`th unknown at `p`.
fn read(p: &Place, i: usize) -> f64 {
    p.1.get(i).copied().unwrap_or(f64::NAN)
}

/// Charges a batch of `n` items of a walk ([`BATCH`]), and answers the caller's stop.
fn walked(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halted> {
    spend((n / BATCH).max(1) as u64, budget, stop)
}

/// Charges `work`, and answers the caller's stop.
fn spend(work: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halted> {
    budget.charge(work).map_err(Halted::Exhausted)?;
    stop.check().map_err(|_| Halted::Stopped)
}

impl Blend {
    /// Where between `lo` and `hi`, clear of both by `tolerance`, a rail turns by an angle whose
    /// cosine is under `cosine`, its direction in space read just before and just after the
    /// station: where a foot passes a line at which its support is at most `C1`, or the spine a knot.
    /// Increasing. A station that is not found, or whose sides are not
    /// read, is passed over, and a foot that jumps at the line has no direction there
    /// (`jumps_beside`). Sampled, as the places are read off the rails in [`PARTS`].
    ///
    /// # Errors
    ///
    /// [`Halted`]: a unit a place, [`TRIED`] a crossing and a corner, one a pair of corners compared,
    /// and one a [`BATCH`] of knots and of the legs of the spine's polygon, as they are read.
    // perf: PF9437: the rails at 65 places, and at each line passed or knot some ten stations; the
    // spine's polygon once
    pub fn rail_corners(
        &self,
        [lo, hi]: [f64; 2],
        cosine: f64,
        tolerance: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<f64>, Halted> {
        spend(u64::from(PARTS) + 1, budget, stop)?;
        let scales = self.spine().scales(|n| walked(n, budget, stop))?;
        let knots = (self.spine()).breaks_walked(lo, hi, |n| walked(n, budget, stop))?;
        let by = (tolerance, Some(scales));
        let mut passed = Vec::new();
        let places: Vec<Place> = (0..=PARTS)
            .map(|i| lo + (hi - lo) * f64::from(i) / f64::from(PARTS))
            .map(|t| {
                let [p, q] = self.supports().each_ref().map(|s| s.rail().point(t));
                (t, [p.x, p.y, q.x, q.y])
            })
            .collect();
        for i in 0..4 {
            for (line, brackets) in self.crossings(i, &places, budget, stop)? {
                spend(TRIED, budget, stop)?;
                let how = How::Sampled;
                let found = brackets
                    .iter()
                    .find_map(|&ends| crease_station(self, ends, (i, line), by, how));
                let (Some(t), Some(&(a, b))) = (found, brackets.last()) else {
                    continue;
                };
                let jumps = |end: f64| jumps_beside(self, (t, end), (i, line), by, how);
                if !jumps(a.0) && !jumps(b.0) {
                    passed.push(self.onto_line(t, (i, line), (hi - lo) / f64::from(PARTS)));
                }
            }
        }
        let one = |a: f64, b: f64| one_station_by(self.spine(), Some(scales), a, b, tolerance);
        let mut out = Vec::new();
        let mut last = None;
        passed.sort_by(f64::total_cmp);
        let (mut knots, mut passed) = (knots.into_iter().peekable(), passed.into_iter().peekable());
        // the two lists in order; of those that are one station the first stands for all
        let mut next = || {
            let crossing = match (knots.peek(), passed.peek()) {
                (Some(k), Some(p)) => p < k,
                (k, _) => k.is_none(),
            };
            if crossing {
                passed.next()
            } else {
                knots.next()
            }
        };
        while let Some(t) = next() {
            spend(1, budget, stop)?;
            if last.is_some_and(|a| one(a, t)) {
                continue;
            }
            last = Some(t);
            spend(TRIED, budget, stop)?;
            let turns = || self.rail_turns(t, hi - lo, cosine, scales);
            if !one(t, lo) && !one(t, hi) && turns().unwrap_or(false) {
                out.push(t);
            }
        }
        Ok(out)
    }

    /// The crease lines the feet's `i`th unknown passes along `places`, each with the pairs of places
    /// to look for it between, the nearest first: the two it is passed between, then one more to each
    /// side, for a line passed so near a place that it is one station with it. A line a place
    /// stands on is passed where the nearest places clear of it, before and after, stand on its two
    /// sides. The lines of each part are listed once.
    fn crossings(
        &self,
        i: usize,
        places: &[Place],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Crossing>, Halted> {
        let clear = |p: &Place, k: f64| (read(p, i) - k).abs() > station::on_knot(k);
        let lines = |a: f64, b: f64, budget: &mut Budget| -> Result<Vec<f64>, Halted> {
            breaks::creases_passed(self, i, [a.min(b), a.max(b)], |n| walked(n, budget, stop))
        };
        let mut out = Vec::new();
        for (n, ends) in places.windows(2).enumerate() {
            let &[a, b] = ends else { continue };
            let wide = (
                places.get(n.saturating_sub(1)).copied().unwrap_or(a),
                places.get(n + 2).copied().unwrap_or(b),
            );
            for k in lines(read(&a, i), read(&b, i), budget)? {
                if clear(&a, k) && clear(&b, k) {
                    out.push((k, vec![(a, b), wide]));
                }
            }
            // the lines the later place stands on, where it is the first to
            let x = read(&b, i);
            let near = 2.0 * station::on_knot(x);
            for k in lines(x - near, x + near, budget)? {
                if clear(&b, k) || !clear(&a, k) {
                    continue;
                }
                spend(1, budget, stop)?;
                let past = places.iter().skip(n + 2).find(|p| clear(p, k));
                if let Some(&c) = past
                    && (read(&a, i) < k) != (read(&c, i) < k)
                {
                    out.push((k, vec![(a, c)]));
                }
            }
        }
        Ok(out)
    }

    /// `t`, where the foot's `i`th unknown stands on the line `k` to a part of the margin, moved
    /// to where it stands on it to the rounding ([`onto`]): an edge cut there leaves two runs whose
    /// ends each read as on the line, and so on its own side of it, where one a hair before it
    /// reads as on the piece before. `part` is a step the foot goes on evenly over.
    fn onto_line(&self, t: f64, (i, k): (usize, f64), part: f64) -> f64 {
        let off = |t: f64| {
            let x = feet_x(&super::station_as(self, t, How::Sampled).ok()?);
            x.get(i).map(|x| x - k)
        };
        onto(off, t, BESIDE * part).unwrap_or(t)
    }

    /// Where the blend of these supports along `spine` has the corner this one has at `t`
    /// ([`Blend::rail_corners`]), near `at`: a run on its balls' centres holds the same balls as
    /// one on their edge by another parameter, and to its own curve's fit. `None` where no foot
    /// stands on a line at `t`, or the other blend's is not found.
    ///
    /// # Errors
    ///
    /// [`Halted`]: [`TRIED`], and a unit a [`BATCH`] of the legs of `spine`'s polygon.
    // perf: PF9437: some ten stations
    pub fn corner_along(
        &self,
        t: f64,
        spine: Spine,
        at: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halted> {
        spend(TRIED, budget, stop)?;
        let scales = spine.scales(|n| walked(n, budget, stop))?;
        Ok(self.corner_by(t, spine, at, BESIDE * scales.unit))
    }

    /// [`Self::corner_along`], its rate read `step` to each side.
    fn corner_by(&self, t: f64, spine: Spine, at: f64, step: f64) -> Option<f64> {
        let here = super::station_as(self, t, How::Sampled).ok()?;
        let near = breaks::knots_near(self, t, feet_x(&here));
        let (i, k) = near
            .iter()
            .enumerate()
            .find_map(|(i, n)| n.filter(|&(_, crease)| crease).map(|(k, _)| (i, k)))?;
        let on = Self::new(
            self.supports().clone(),
            spine,
            self.size().clone(),
            self.section(),
        )
        .ok()?;
        let off = |t: f64| {
            let x = feet_x(&on.feet_from(t, here.uv).ok()?);
            x.get(i).map(|x| x - k)
        };
        onto(off, at, step)
    }

    /// Whether a rail's direction in space turns at `t` by more than the angle of `cosine`,
    /// between the stations [`BESIDE`] of the run `length` before it and after it; `None` where
    /// one of them is not read, or a rail stands still there.
    fn rail_turns(&self, t: f64, length: f64, cosine: f64, scales: Scales) -> Option<bool> {
        let ways = |t: f64, side: Approach| -> Option<[Vec3; 2]> {
            let seed = self.supports().each_ref().map(|s| s.rail().point(t));
            let ([u1, v1, u2, v2], [du1, dv1, du2, dv2]) =
                self.feet_jet_by(t, seed, side, Some(scales.unit)).ok()?;
            let [p, q] = self.supports();
            let way = |s: &Support, uv: Point2, [du, dv]: [f64; 2]| {
                let jet = s.surface().jet::<1>(uv, [Approach::Above; 2]);
                Some(jet.get(1, 0)? * du + jet.get(0, 1)? * dv)
            };
            Some([
                way(p, Point2::new(u1, v1), [du1, dv1])?,
                way(q, Point2::new(u2, v2), [du2, dv2])?,
            ])
        };
        let h = BESIDE * length;
        let (before, after) = (ways(t - h, Approach::Below)?, ways(t + h, Approach::Above)?);
        let cos = |i: usize| {
            let (a, b) = (before.get(i)?, after.get(i)?);
            Some(a.dot(*b) / (a.length() * b.length())).filter(|c| c.is_finite())
        };
        Some(cos(0)? < cosine || cos(1)? < cosine)
    }
}

/// The zero of `off` near `t`, by Newton's steps at the rate read `h` to each side, while each
/// comes nearer; `None` where it is not read at `t` or beside it.
// perf: up to ten stations, only where a line is passed
fn onto(off: impl Fn(f64) -> Option<f64>, t: f64, h: f64) -> Option<f64> {
    let (d, below, above) = (off(t)?, off(t - h)?, off(t + h)?);
    let rate = (above - below) / (2.0 * h);
    let mut best = (d, t);
    for _ in 0..6 {
        let next = best.1 - best.0 / rate;
        match off(next) {
            Some(d) if d.abs() < best.0.abs() => best = (d, next),
            _ => break,
        }
    }
    Some(best.1)
}
