// Written for solidcorex. Apache-2.0.
//! How far a skin through a swept wall's sections runs from the wall beside a joint it is not
//! cut at (PF6801; [`Walk::stations`](crate::path_sweep) places the stations by it).
//!
//! Where the wall's velocity steps at a joint by less than a face's edge takes, the skin runs
//! across it: one cubic on knots averaged from the stations. It is linear in its sections, so
//! what it misses there is the step times what the same fit misses of a line that turns by one
//! at the joint. That is computed on the stations themselves with the skin's own fitter
//! ([`scx_nurbs::fit::interpolate`]). No fixed share of the spacing holds it: on averaged knots
//! a spacing that doubles away from the joint lets the miss grow outwards (0.56 of the nearest
//! spacing where that is a fiftieth of the ordinary one, 2.1 at a five hundredth; 0.085 on even
//! stations).
//!
//! An estimate, and no bound of the finished loft: read at [`READS`] places a cell over
//! [`WINDOW`] stations, by the path's length for the skin's own parameter; part of what [`Owed::PathSkin`](scx_num::cert::Owed::PathSkin) owes.

use scx_make::MakeError;
use scx_make::loft::LoftError;
use scx_num::budget::{Budget, Stop};
use scx_nurbs::Approach;
use scx_nurbs::fit::{End, interpolate};

/// Places read inside each cell between two stations.
const READS: usize = 8;
/// The stations read either side of a joint: beside even stations the miss falls to a quarter a
/// station, and it does not grow over [`GROWS`] ones.
const WINDOW: usize = 40;
/// Each spacing's most over the one nearer the joint.
const GROWS: f64 = 1.5;
/// The least share of the spacing beside a joint the skin misses (even stations, 0.085), rounded
/// up: where the spacing is first tried.
const FIRST: f64 = 0.125;
/// The skin's degree across its sections.
const DEGREE: usize = 3;

/// A joint the skin runs across: its fraction of the path and its length along it, and the step of
/// the wall's velocity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Kink {
    pub(crate) u: f64,
    pub(crate) at: f64,
    pub(crate) step: f64,
}

/// The stations of a skin by the path's length, increasing, what it is cut at, and the path's
/// length where it runs on through its start.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Line<'a> {
    pub(crate) at: &'a [f64],
    pub(crate) cuts: &'a [f64],
    pub(crate) round: Option<f64>,
}

impl Line<'_> {
    /// The stations and cuts, three times round where it runs on.
    fn unrolled(&self) -> (Vec<f64>, Vec<f64>) {
        let Some(total) = self.round else {
            return (self.at.to_vec(), self.cuts.to_vec());
        };
        let thrice = |x: &[f64]| {
            let mut out: Vec<f64> = [-total, 0.0, total]
                .iter()
                .flat_map(|by| x.iter().map(move |u| u + by))
                .collect();
            out.sort_by(f64::total_cmp);
            // the start is the end once more
            out.dedup_by(|b, a| *b - *a <= 1e-9 * total);
            out
        };
        (thrice(self.at), thrice(self.cuts))
    }
}

/// What the stations of a path may cost, and the caller's stop.
#[derive(Debug)]
pub(crate) struct Meter<'a> {
    pub(crate) budget: &'a mut Budget,
    pub(crate) stop: &'a Stop,
}

impl Meter<'_> {
    /// Charges `stations` placed or read, unless the caller stopped.
    pub(crate) fn spend(&mut self, stations: usize) -> Result<(), MakeError> {
        self.stop.check()?;
        self.budget
            .charge(stations as u64)
            .map_err(|e| MakeError::Loft(LoftError::Exhausted(e)))
    }
}

/// How far the skin is found to miss the wall beside each of `kinks`, all of them added up: the
/// most over the places where that one's own share is the greatest. `None` where a fit is refused.
pub(crate) fn missed(
    line: Line<'_>,
    kinks: &[Kink],
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<f64>>, MakeError> {
    // each kink's fit is over its window
    meter.spend(line.at.len() + kinks.len() * (2 * WINDOW).min(line.at.len()))?;
    Ok(misses(line, kinks))
}

fn misses(line: Line<'_>, kinks: &[Kink]) -> Option<Vec<f64>> {
    let (at, cuts) = line.unrolled();
    let period = if line.round.is_some() {
        (at.len() - 1) / 3
    } else {
        at.len()
    };
    // at each place read, the sum and the greatest share with whose it is
    let mut sums = vec![(0.0_f64, 0.0_f64, 0_usize); period * READS];
    for (j, kink) in kinks.iter().enumerate() {
        let k = nearest(&at, kink.at)?;
        let is_cut = |i: usize| at.get(i).is_some_and(|u| cuts.contains(u));
        let first = k.saturating_sub(WINDOW);
        let lo = (first..k).rev().find(|&i| is_cut(i)).unwrap_or(first);
        let last = (k + WINDOW).min(at.len() - 1);
        let hi = (k + 1..last).find(|&i| is_cut(i)).unwrap_or(last);
        let t = at.get(lo..=hi)?;
        let centre = *at.get(k)?;
        let turned = |u: f64| (u - centre).max(0.0);
        let data: Vec<[f64; 1]> = t.iter().map(|&u| [turned(u)]).collect();
        let degree = DEGREE.min(t.len().checked_sub(1)?);
        let skin = interpolate(&data, t, degree, &End::Point, &End::Point)
            .ok()?
            .into_curve()
            .ok()?;
        for (i, cell) in t.windows(2).enumerate() {
            let [a, b] = cell else { continue };
            for r in 0..READS {
                let u = a + (b - a) * ((r as f64 + 0.5) / READS as f64);
                let [y] = skin.point(u, Approach::Below).ok()?;
                let own = kink.step * (y - turned(u)).abs();
                let place = ((lo + i) % period) * READS + r;
                let (sum, most, whose) = sums.get_mut(place)?;
                *sum += own;
                if own > *most {
                    (*most, *whose) = (own, j);
                }
            }
        }
    }
    let mut out = vec![0.0_f64; kinks.len()];
    for (sum, most, whose) in sums {
        if most > 0.0
            && let Some(x) = out.get_mut(whose)
        {
            *x = x.max(sum);
        }
    }
    Some(out)
}

/// The index of the station of `at`, increasing, nearest `u`; round a path, of its middle turn.
fn nearest(at: &[f64], u: f64) -> Option<usize> {
    let next = at.partition_point(|&x| x < u);
    let off = |i: usize| at.get(i).map(|x| (x - u).abs());
    let before = next.checked_sub(1);
    match (before.and_then(off), off(next)) {
        (Some(a), Some(b)) if b < a => Some(next),
        (Some(_), _) => before,
        (None, b) => b.map(|_| next),
    }
}

/// How the stations of a [`Line`] change: those added, by the path's length, and the places in it
/// of those the added ones stand for.
#[derive(Debug, Clone, PartialEq, Default)]
pub(crate) struct Change {
    pub(crate) added: Vec<f64>,
    pub(crate) dropped: Vec<usize>,
}

/// What [`held`] finds.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Held {
    /// Every kink is, by the stations so changed.
    By(Change),
    /// The kinks no station holds, by index, to cut the skin at.
    Not(Vec<usize>),
}

/// A joint the stations are graded away from: where it is, the spacing beside it, and the cuts
/// either side, which its miss does not pass.
#[derive(Debug, Clone, Copy)]
struct Graded {
    at: f64,
    near: f64,
    within: [f64; 2],
}

impl Graded {
    /// The most the step from `u` onwards may be: each spacing [`GROWS`] times the one nearer the
    /// joint at most, so `near + (GROWS - 1) d` at `d` from it, by the step's nearer end.
    fn step_from(&self, u: f64) -> f64 {
        let [lo, hi] = self.within;
        if u < lo || u >= hi {
            return f64::INFINITY;
        }
        if u >= self.at {
            self.near + (GROWS - 1.0) * (u - self.at)
        } else {
            ((self.near + (GROWS - 1.0) * (self.at - u)) / GROWS).max(self.near)
        }
    }
}

/// The stations inside the cell from `a` to `b`, no further apart than each of `graded` lets
/// them be: the steps walked from `a`, then all shrunk by one share so the last ends at `b`.
fn split(a: f64, b: f64, graded: &[Graded], meter: &mut Meter<'_>) -> Result<Vec<f64>, MakeError> {
    let mut out = Vec::new();
    let mut d = 0.0;
    loop {
        meter.spend(1)?;
        let step = graded
            .iter()
            .map(|g| g.step_from(a + d))
            .fold(f64::INFINITY, f64::min);
        // the walk ends: a step is never under twice the floor
        if step.is_nan() || d + step >= b - a {
            let share = if step.is_finite() {
                (b - a) / (d + step)
            } else {
                1.0
            };
            return Ok(out.into_iter().map(|d: f64| a + d * share).collect());
        }
        d += step;
        out.push(d);
    }
}

/// How the stations of `line` change for a skin found to run within `limit` of the wall beside
/// `kinks` ([`missed`], an estimate). Beside a kink that is not held they are graded: the nearest close enough,
/// each spacing at most [`GROWS`] times the one nearer the kink, through every station there is on
/// the way (PF6801: a ladder that stopped at the next station left a whole cell beside a tiny one
/// where that station stood close to the joint, and there the miss grows whatever stands between).
/// A station crowding a kink, and not one of `fixed`, gives way to the graded ones. Where all that
/// takes stations closer than twice `floor`, the kinks no station holds ([`Held::Not`]).
pub(crate) fn held(
    line: Line<'_>,
    fixed: &[f64],
    kinks: &[Kink],
    limit: f64,
    floor: f64,
    meter: &mut Meter<'_>,
) -> Result<Held, MakeError> {
    let all = || Held::Not((0..kinks.len()).collect());
    let short = |m: f64| m.is_nan() || m > limit;
    let Some(first) = missed(line, kinks, meter)? else {
        return Ok(all());
    };
    let mut near: Vec<Option<f64>> = kinks
        .iter()
        .zip(&first)
        .map(|(k, &m)| short(m).then(|| (limit / (FIRST * k.step)).max(2.0 * floor)))
        .collect();
    if near.iter().all(Option::is_none) {
        return Ok(Held::By(Change::default()));
    }
    let (around, cuts) = line.unrolled();
    // the gaps either side of a kink in the stations `at`
    let gaps = |at: &[f64], u: f64| -> [f64; 2] {
        let k = nearest(at, u).unwrap_or(0);
        let here = at.get(k).copied().unwrap_or(u);
        let gap = |i: Option<usize>| {
            i.and_then(|i| at.get(i))
                .map_or(f64::INFINITY, |x| (x - here).abs())
        };
        [gap(k.checked_sub(1)), gap(Some(k + 1))]
    };
    let widest = |u: f64| {
        gaps(&around, u)
            .into_iter()
            .filter(|g| g.is_finite())
            .fold(0.0, f64::max)
    };
    let turns: &[f64] = if line.round.is_some() {
        &[-1.0, 0.0, 1.0]
    } else {
        &[0.0]
    };
    let total = line.round.unwrap_or(0.0);
    // each pass grades beside a kink more or halves some spacing, none below twice the floor
    loop {
        let mut graded: Vec<Graded> = Vec::new();
        for (kink, near) in kinks.iter().zip(&near) {
            let Some(near) = *near else { continue };
            for turn in turns {
                let at = kink.at + turn * total;
                let before = cuts.iter().copied().filter(|&c| c < at);
                let after = cuts.iter().copied().filter(|&c| c > at);
                graded.push(Graded {
                    at,
                    near,
                    within: [
                        before.fold(f64::NEG_INFINITY, f64::max),
                        after.fold(f64::INFINITY, f64::min),
                    ],
                });
            }
        }
        // the stations crowding a kink
        let last = line.at.len().saturating_sub(1);
        let reach: Vec<(f64, f64)> = graded
            .iter()
            .map(|g| (g.at, 0.5 * g.near.min(widest(kinks_place(g.at, line)))))
            .collect();
        let crowds = |i: usize, u: f64| {
            i > 0
                && i < last
                && reach.iter().any(|&(at, by)| (u - at).abs() < by)
                && !fixed.contains(&u)
        };
        let crowded: Vec<bool> = line
            .at
            .iter()
            .enumerate()
            .map(|(i, &u)| crowds(i, u))
            .collect();
        // what is left there still, a fixed one, is graded away from as well
        let kept = Line {
            at: &line
                .at
                .iter()
                .zip(&crowded)
                .filter(|(_, c)| !**c)
                .map(|(u, _)| *u)
                .collect::<Vec<_>>(),
            ..line
        };
        let (left, _) = kept.unrolled();
        for g in &mut graded {
            let [a, b] = gaps(&left, kinks_place(g.at, line));
            g.near = g.near.min(a).min(b).max(2.0 * floor);
        }
        let mut change = Change::default();
        for w in kept.at.windows(2) {
            let [a, b] = *w else { continue };
            let inside: Vec<(usize, f64)> = line
                .at
                .iter()
                .copied()
                .enumerate()
                .filter(|&(_, u)| u > a && u < b)
                .collect();
            let new = split(a, b, &graded, meter)?;
            if new.len() >= inside.len() {
                change.added.extend(new);
                change.dropped.extend(inside.iter().map(|&(i, _)| i));
            } else {
                // no fewer stations than there were
                let ends: Vec<f64> = core::iter::once(a)
                    .chain(inside.iter().map(|&(_, u)| u))
                    .chain(core::iter::once(b))
                    .collect();
                for w in ends.windows(2) {
                    if let [a, b] = *w {
                        change.added.extend(split(a, b, &graded, meter)?);
                    }
                }
            }
        }
        let mut at: Vec<f64> = line
            .at
            .iter()
            .enumerate()
            .filter(|(i, _)| change.dropped.binary_search(i).is_err())
            .map(|(_, u)| *u)
            .chain(change.added.iter().copied())
            .collect();
        at.sort_by(f64::total_cmp);
        let Some(missed) = missed(Line { at: &at, ..line }, kinks, meter)? else {
            return Ok(all());
        };
        if !missed.iter().any(|&m| short(m)) {
            return Ok(Held::By(change));
        }
        let mut lost = Vec::new();
        for (j, ((&m, near), kink)) in missed.iter().zip(&mut near).zip(kinks).enumerate() {
            if !short(m) {
                continue;
            }
            let next = match *near {
                None => (limit / (FIRST * kink.step)).max(2.0 * floor),
                Some(near) => 0.5 * near.min(widest(kink.at)),
            };
            if next.is_nan() || next < 2.0 * floor {
                lost.push(j);
            }
            *near = Some(next);
        }
        if !lost.is_empty() {
            return Ok(Held::Not(lost));
        }
    }
}

/// The place `u` of a graded joint in the middle turn of a path that runs on through its start.
fn kinks_place(u: f64, line: Line<'_>) -> f64 {
    match line.round {
        Some(total) if u < 0.0 => u + total,
        Some(total) if u >= total => u - total,
        _ => u,
    }
}

#[cfg(test)]
mod tests {
    use super::{held as held_by, missed as missed_by, *};

    const ZONE: f64 = 1e-5;

    fn missed(line: Line<'_>, kinks: &[Kink]) -> Vec<f64> {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        missed_by(line, kinks, &mut Meter { budget, stop })
            .unwrap()
            .unwrap()
    }

    fn held(line: Line<'_>, fixed: &[f64], kinks: &[Kink], limit: f64) -> Held {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        held_by(line, fixed, kinks, limit, ZONE, &mut Meter { budget, stop }).unwrap()
    }

    /// PF6801: a bar of 8 whose walls step by 0.0087 (0.499 degrees) half way, on 16 even
    /// spacings: stations doubling away from the joint, the nearest where even ones would hold
    /// the zone, miss the wall by over three zones, as its body did (3.8e-5 mm). The stations
    /// chosen hold it, also beside uneven ones, with a second joint near, and round a path.
    #[test]
    fn a_step_is_held_by_the_stations_chosen_and_not_by_doubled_ones() {
        let even: Vec<f64> = (0..=16).map(|i| 0.5 * f64::from(i)).collect();
        let kink = Kink {
            u: 0.5,
            at: 4.0,
            step: 0.0087,
        };
        let line = |at| Line {
            at,
            cuts: &[],
            round: None,
        };
        let near = ZONE / (FIRST * kink.step);
        let mut doubled = even.clone();
        let mut d = near;
        while 2.0 * d <= 0.5 {
            doubled.extend([4.0 - d, 4.0 + d]);
            d *= 2.0;
        }
        doubled.sort_by(f64::total_cmp);
        let m = missed(line(&doubled), &[kink]);
        assert!(m[0] > 3.0 * ZONE && m[0] < 6.0 * ZONE, "{m:?}");

        let uneven = [0.0, 0.5, 1.0, 1.5, 2.7, 3.75, 4.0, 4.4, 4.9, 6.0, 7.0, 8.0];
        let second = Kink {
            u: 0.5625,
            at: 4.5,
            step: 0.004,
        };
        let with_second: Vec<f64> = even.clone();
        for (at, kinks, round) in [
            (&even[..], &[kink][..], None),
            (&uneven[..], &[kink][..], None),
            (&with_second[..], &[kink, second][..], None),
            (
                &even[..],
                &[Kink {
                    u: 0.0,
                    at: 0.0,
                    ..kink
                }][..],
                Some(8.0),
            ),
        ] {
            let line = Line {
                at,
                cuts: &[],
                round,
            };
            let all = changed(line, kinks);
            assert!(all.len() < at.len() + 80, "{}", all.len());
            let m = missed(Line { at: &all, ..line }, kinks);
            assert!(m.iter().all(|&m| m <= ZONE), "{m:?}");
        }
        // a step no stations as far apart as the floor hold is given up, to be cut
        let steep = Kink {
            u: 0.5,
            at: 4.0,
            step: 40.0,
        };
        assert_eq!(held(line(&even), &[], &[steep], ZONE), Held::Not(vec![0]));
    }

    /// The stations of `line` once changed.
    fn changed(line: Line<'_>, kinks: &[Kink]) -> Vec<f64> {
        let fixed: Vec<f64> = kinks.iter().map(|k| k.at).collect();
        let Held::By(change) = held(line, &fixed, kinks, ZONE) else {
            panic!()
        };
        let mut all = line.at.to_vec();
        for &i in change.dropped.iter().rev() {
            all.remove(i);
        }
        all.extend(change.added);
        all.sort_by(f64::total_cmp);
        all
    }

    /// PF6801: a station close to the joint, however close, and whether or not it may go, costs
    /// neither the zone nor a cut. Stations placed up to it alone left a whole cell beside a tiny
    /// one: four joints of a fitted helix were cut so in Prove.
    #[test]
    fn a_station_crowding_the_joint_is_graded_through() {
        for gap in [0.2, 0.03, 1e-3, 1e-4, 1.1e-5] {
            let kink = Kink {
                u: 0.5,
                at: 4.0,
                step: 0.0016,
            };
            let mut at: Vec<f64> = (0..=8).map(f64::from).collect();
            at.insert(5, 4.0 + gap);
            for fixed in [&[4.0][..], &[4.0, 4.0 + gap][..]] {
                let line = Line {
                    at: &at,
                    cuts: &[],
                    round: None,
                };
                let Held::By(change) = held(line, fixed, &[kink], 0.5 * ZONE) else {
                    panic!()
                };
                let mut all: Vec<f64> = (0..at.len())
                    .filter(|i| !change.dropped.contains(i))
                    .map(|i| at[i])
                    .chain(change.added.iter().copied())
                    .collect();
                all.sort_by(f64::total_cmp);
                assert!(fixed.iter().all(|u| all.contains(u)), "{gap}: {all:?}");
                let m = missed(Line { at: &all, ..line }, &[kink]);
                assert!(m[0] <= 0.5 * ZONE, "{gap}: {m:?}");
                assert!(all.len() < 80, "{gap}: {}", all.len());
                assert!(all.windows(2).all(|w| w[1] - w[0] > ZONE), "{gap}: {all:?}");
            }
        }
    }

    /// A joint the stations there are already hold changes nothing.
    #[test]
    fn a_joint_already_held_takes_no_station() {
        let at: Vec<f64> = (0..=16).map(|i| 0.5 * f64::from(i)).collect();
        let kink = Kink {
            u: 0.5,
            at: 4.0,
            step: 1e-9,
        };
        let line = Line {
            at: &at,
            cuts: &[],
            round: None,
        };
        assert_eq!(held(line, &[], &[kink], ZONE), Held::By(Change::default()));
    }

    /// The search is charged as it goes, and ends where the budget does or the caller stops.
    #[test]
    fn the_search_for_stations_ends_with_the_budget_and_on_a_stop() {
        let at: Vec<f64> = (0..=16).map(|i| 0.5 * f64::from(i)).collect();
        let kink = Kink {
            u: 0.5,
            at: 4.0,
            step: 0.0087,
        };
        let line = Line {
            at: &at,
            cuts: &[],
            round: None,
        };
        let go = |budget: &mut Budget, stop: &Stop| {
            held_by(line, &[], &[kink], ZONE, ZONE, &mut Meter { budget, stop })
        };
        let mut all = Budget::unlimited();
        assert!(go(&mut all, &Stop::new()).is_ok());
        for limit in [0, all.used() / 2, all.used() - 1] {
            let e = go(&mut Budget::new(limit), &Stop::new()).unwrap_err();
            assert!(
                matches!(e, MakeError::Loft(LoftError::Exhausted(_))),
                "{limit}: {e:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        assert!(go(&mut Budget::unlimited(), &stop).is_err());
    }
}
