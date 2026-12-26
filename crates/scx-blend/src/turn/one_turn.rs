// Written for solidcorex. Apache-2.0.
//! One turn of a blend's net whose spine closes on itself (row `PF1992`).
//!
//! A joined spine has no period: a rim's edges are joined with their own speeds, so the second
//! time round a place may take another length of the spine's parameter than the first
//! (`Piece::scale`). So the turn is held by its two ends, one place of the rim read twice, and what
//! is left out is read against what is kept, place by place.

use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, Size, Spine};

/// Places along a spine at which a return is looked for, and at which what a turn leaves out is
/// read: closer together than a rim's own bends, each found place then followed to its foot.
const PLACES: u32 = 256;

/// Newton steps to a foot on the spine: it settles in a few from a neighbouring place.
const FOOT_STEPS: u32 = 32;

/// The stretch of `over`, a run of the blend's spine, that passes each place of a closed rim once
/// and holds `at`, about half a turn of it either side where the run allows. `None` where the run is no longer than a
/// turn, its spine does not come back, or what the stretch leaves out is not shown to repeat what it
/// keeps: a place passed twice with one tangent is a turn only where the spine goes on as it did
/// ([`repeats`]). A size that varies along the spine, or narrows into an end, makes the second lap
/// another blend, and is not cut.
pub(super) fn one_turn(b: &Blend, over: Extent1d, at: f64, zone: f64) -> Option<Extent1d> {
    if matches!(b.size(), Size::Law(_)) || b.narrows() != [false; 2] {
        return None;
    }
    let spine = b.spine();
    if let Some(turn) = spine.single().and_then(|c| c.domain().period()) {
        if over.length() <= turn {
            return None;
        }
        let from = (at - 0.5 * turn).clamp(over.min(), over.max() - turn);
        return Extent1d::new(from, from + turn);
    }
    cut_to_turn(spine, over, at, zone)
}

/// [`one_turn`] of a spine that states no period.
fn cut_to_turn(spine: &Spine, over: Extent1d, at: f64, zone: f64) -> Option<Extent1d> {
    // a net carried on past the last curve's end stands on nothing there
    let [first, last] = spine.ends();
    let run = Extent1d::new(
        first.map_or_else(|| over.min(), |t| t.max(over.min())),
        last.map_or_else(|| over.max(), |t| t.min(over.max())),
    )?;
    // two copies of one edge stand apart by what its joints allow
    let zone = spine.gaps().into_iter().fold(zone, f64::max);
    let on = |t: f64| back_at(spine, run, t, true, zone);
    let back = |t: f64| back_at(spine, run, t, false, zone);
    // the run's first turn and its last
    let first = Extent1d::new(run.min(), on(run.min())?.min(run.max()))?;
    let last = Extent1d::new(back(run.max())?.max(run.min()), run.max())?;
    // one end stands half a turn on from `at`, or back from it where the run stops short of a turn
    // on, and that place's other pass is the other end; past the run's own ends, its end turns
    let turn = if let Some(next) = on(at) {
        let end = 0.5 * (at + next);
        match back(end) {
            Some(start) if start > run.min() => Extent1d::new(start, end)?,
            _ => first,
        }
    } else {
        let start = back(at).map_or_else(|| at - 0.5 * last.length(), |before| 0.5 * (before + at));
        if start <= run.min() {
            first
        } else {
            // a pass past the run's end is no end of a whole turn within it
            match on(start) {
                Some(end) if end < run.max() => Extent1d::new(start, end)?,
                _ => last,
            }
        }
    };
    if !(turn.min() <= at
        && at <= turn.max()
        && repeats(spine, [turn.max(), run.max()], turn.min(), zone)
        && repeats(spine, [turn.min(), run.min()], turn.max(), zone))
    {
        return None;
    }
    Some(with_end(spine, over, run, turn, at))
}

/// `turn`, a turn of `run`, with the net's continuation past the spine's end where it ends there and
/// `at` stands in that half of it: a mitre may run on over the net's end. The continuation passes
/// again, near enough, what the turn's other end starts with, so that much is left out there.
fn with_end(spine: &Spine, over: Extent1d, run: Extent1d, turn: Extent1d, at: f64) -> Extent1d {
    let speed = |t: f64| spine.jet::<1>(t, Approach::Above).d[0].length();
    let high = at > turn.mid();
    let (end, limit, start) = if high {
        (run.max(), over.max(), turn.min())
    } else {
        (run.min(), over.min(), turn.max())
    };
    let reached = if high { turn.max() } else { turn.min() };
    let from = start + (limit - end) * speed(end) / speed(start);
    let grown = if high {
        Extent1d::new(from, limit).filter(|g| g.min() <= at)
    } else {
        Extent1d::new(limit, from).filter(|g| at <= g.max())
    };
    grown.filter(|_| reached == end).unwrap_or(turn)
}

/// Whether the spine from `left[0]` to `left[1]` passes again, in order and the same way, what it
/// passes from `kept` on: each of its places, [`PLACES`] to a run's length at most, within `zone` of
/// its foot there, each foot followed from the last. Sampled: it picks where a mitre is searched
/// for, and what is found there is held to both nets and the rails as any other.
fn repeats(spine: &Spine, left: [f64; 2], kept: f64, zone: f64) -> bool {
    let step = (left[1] - left[0]) / f64::from(PLACES);
    if step == 0.0 {
        return true;
    }
    let mut near = kept;
    (1..=PLACES).all(|k| {
        let t = left[0] + step * f64::from(k);
        // at one speed the foot moves as the place does, over the ratio of the two
        let ahead = |t: f64| spine.jet::<1>(t, Approach::Above).d[0].length();
        let by = step * ahead(t) / ahead(near);
        let foot = by
            .is_finite()
            .then(|| foot(spine, t, near + by, 4.0 * by.abs()))
            .flatten();
        foot.is_some_and(|f| {
            // it goes on, and does not stay or turn back
            let on = (f - near) * step > 0.0;
            near = f;
            on && same_place(spine, t, f, zone)
        })
    })
}

/// Whether the spine passes one place at `t` and `s`, the same way, within `zone`.
fn same_place(spine: &Spine, t: f64, s: f64, zone: f64) -> bool {
    let [a, b] = [t, s].map(|t| spine.jet::<1>(t, Approach::Above));
    a.point.distance(b.point) <= zone && a.d[0].dot(b.d[0]) > 0.0
}

/// The foot of the spine's point at `of` on the spine near `near`, no step longer than `most`.
fn foot(spine: &Spine, of: f64, near: f64, most: f64) -> Option<f64> {
    let p = spine.point(of);
    let mut t = near;
    for _ in 0..FOOT_STEPS {
        let j = spine.jet::<1>(t, Approach::Above);
        let by = (p - j.point).dot(j.d[0]) / j.d[0].length_squared();
        if !by.is_finite() {
            return None;
        }
        t += by.clamp(-most, most);
        if by.abs() <= 4.0 * f64::EPSILON * (1.0 + t.abs()) {
            break;
        }
    }
    Some(t)
}

/// Where the spine first passes its place at `from` again within `run`, `on` along it or back: read at
/// [`PLACES`] places, each one nearer the place than its neighbours followed to its foot.
fn back_at(spine: &Spine, run: Extent1d, from: f64, on: bool, zone: f64) -> Option<f64> {
    let p = spine.point(from);
    let end = if on { run.max() } else { run.min() };
    let step = (end - from) / f64::from(PLACES);
    let place = |k: u32| from + step * f64::from(k);
    let far = |k: u32| spine.point(place(k)).distance(p);
    // the first places are the place itself, going away
    let mut read = [far(1), far(2)];
    for k in 2..=PLACES {
        let next = if k < PLACES {
            far(k + 1)
        } else {
            f64::INFINITY
        };
        let [before, here] = read;
        read = [here, next];
        if here > before || here > next {
            continue;
        }
        if let Some(t) = foot(spine, from, place(k), step.abs())
            && (t - from).abs() > step.abs()
            && same_place(spine, from, t, zone)
        {
            return Some(t);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const ZONE: f64 = 1e-6;

    fn circle(centre: [f64; 2]) -> Curve {
        let o = Point3::new(centre[0], centre[1], 0.0);
        let f = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap())
    }

    /// The bottom of the rim, from `(0, -1)` to `(4, -1)` in unit time, its speed 2 at its start
    /// and 6 at its end.
    fn quickening() -> Curve {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[0.0, -1.0, 0.0], [1.0, -1.0, 0.0], [4.0, -1.0, 0.0]];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// A slot's rim, two straights and two half circles, gone round nearly twice from its bottom's
    /// start: the bottom's end is three times as fast as its start, so each lap takes a third of the
    /// parameter the lap before it did. The parameter where each piece starts, too.
    fn slot() -> (Spine, Vec<f64>) {
        use core::f64::consts::FRAC_PI_2;
        let top = Line::new(Point3::new(4.0, 1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        // each piece: its curve, where it starts on it and how long it runs
        let lap = [
            (quickening(), 0.0, 1.0),
            (circle([4.0, 0.0]), -FRAC_PI_2, 2.0 * FRAC_PI_2),
            (Curve::Line(top), 0.0, 4.0),
            (circle([0.0, 0.0]), FRAC_PI_2, 2.0 * FRAC_PI_2),
        ];
        let mut spine = Spine::from(quickening());
        let (mut joint, mut starts) = (1.0, vec![0.0]);
        for (curve, at, long) in lap[1..].iter().chain(&lap[..3]) {
            starts.push(joint);
            spine = spine
                .joined(true, joint, curve.clone(), *at, true, 1e-9)
                .unwrap();
            joint += long / spine.after().last().unwrap().scale;
        }
        starts.push(joint);
        (spine, starts)
    }

    /// Row `PF1992` (t2 1245D): a rim whose laps take different lengths of the spine's parameter is
    /// cut at one place read twice, not at half a turn either side. The stretch passes each place
    /// once: its ends are one place, and every place it leaves out is one it keeps.
    #[test]
    fn a_rim_of_unequal_speeds_is_cut_to_one_lap() {
        let (spine, starts) = slot();
        let end = *starts.last().unwrap();
        let over = Extent1d::new(0.0, end).unwrap();
        // the second lap starts at the fifth piece; it takes a third of the first
        let lap = starts[4];
        assert!(((starts[5] - lap) - 1.0 / 3.0).abs() < 1e-12);
        let mut widths = Vec::new();
        for k in 0..=20 {
            let at = end * (f64::from(k) / 20.0);
            let kept = cut_to_turn(&spine, over, at, ZONE).unwrap_or_else(|| panic!("{at}"));
            assert!(kept.min() <= at && at <= kept.max(), "{at}: {kept:?}");
            let ends = [kept.min(), kept.max()].map(|t| spine.point(t));
            assert!(ends[0].distance(ends[1]) <= ZONE, "{at}: {kept:?}");
            // the slot is 8 + 2 pi round, whatever the parameter
            let n = 20_000;
            let t = |i: i32| kept.min() + kept.length() * f64::from(i) / f64::from(n);
            let round: f64 = (0..n)
                .map(|i| spine.point(t(i)).distance(spine.point(t(i + 1))))
                .sum();
            let want = 8.0 + 2.0 * core::f64::consts::PI;
            assert!((round - want).abs() < 1e-3, "{at}: {round}");
            widths.push(kept.length());
        }
        let [least, most] = widths
            .iter()
            .fold([f64::INFINITY, 0.0], |[a, b]: [f64; 2], &w| {
                [a.min(w), b.max(w)]
            });
        assert!((most - lap).abs() < 1e-6, "{most}");
        assert!(least < 0.8 * most, "{least} {most}");
        // no more than a lap is left as it is
        let short = Extent1d::new(0.0, 0.99 * lap).unwrap();
        assert_eq!(cut_to_turn(&spine, short, 1.0, ZONE), None);
    }

    /// Row `PF1992`: on a run of a turn and a half the corner stands well inside the stretch wherever it
    /// stands in the run, so a mitre that starts there and runs either way is not cut: a corner just
    /// under a turn in had the first turn, which ends beside it. At the run's own end the net's
    /// continuation past the spine is kept, and the stretch is no longer for it.
    #[test]
    fn a_corner_stands_inside_its_turn_and_keeps_the_nets_continuation() {
        let (spine, starts) = slot();
        let run = Extent1d::new(0.0, *starts.last().unwrap()).unwrap();
        for k in 1..20 {
            let at = run.max() * (f64::from(k) / 20.0);
            let kept = cut_to_turn(&spine, run, at, ZONE).unwrap();
            // a tenth of a turn's length either side, or the run's own end
            let along = |a: f64, b: f64| {
                (0..2000)
                    .map(|i| {
                        let t = |i: i32| a + (b - a) * f64::from(i) / 2000.0;
                        spine.point(t(i)).distance(spine.point(t(i + 1)))
                    })
                    .sum::<f64>()
            };
            let tenth = 0.1 * (8.0 + 2.0 * core::f64::consts::PI);
            assert!(
                kept.min() == run.min() || along(kept.min(), at) > tenth,
                "{at}: {kept:?}"
            );
            assert!(
                kept.max() == run.max() || along(at, kept.max()) > tenth,
                "{at}: {kept:?}"
            );
        }
        // the first lap of a run whose spine ends with it, its net carried 0.05 past the end
        let turn = Extent1d::new(1.0, 3.0).unwrap();
        let run = Extent1d::new(0.0, 3.0).unwrap();
        let over = Extent1d::new(-0.05, 3.05).unwrap();
        let line = Line::new(Point3::ORIGIN, Vec3::X).unwrap();
        let line = Spine::from(Curve::Line(line));
        let kept = |at: f64| with_end(&line, over, run, turn, at);
        assert_eq!(
            (kept(2.9).min(), kept(2.9).max()),
            (1.0 + (3.05 - 3.0), 3.05)
        );
        assert_eq!(kept(1.5), turn);
    }

    /// Row `PF1992`: an end of the stretch whose other pass lies just past the run's end is no whole
    /// turn within the run, and the run's end turn is taken; ended at the run's end instead, it was
    /// short of a turn and the net was left whole. Every corner of the run has a whole turn.
    #[test]
    fn a_turn_that_would_pass_the_runs_end_is_the_end_turn() {
        let (spine, starts) = slot();
        let run = Extent1d::new(0.0, *starts.last().unwrap()).unwrap();
        for k in 0..=1000 {
            let at = run.max() * (f64::from(k) / 1000.0);
            let kept = cut_to_turn(&spine, run, at, ZONE).unwrap_or_else(|| panic!("{at}"));
            assert!(kept.min() <= at && at <= kept.max(), "{at}: {kept:?}");
            let ends = [kept.min(), kept.max()].map(|t| spine.point(t));
            assert!(ends[0].distance(ends[1]) <= ZONE, "{at}: {kept:?}");
        }
    }

    /// Row `PF1992` (t2 1245D): a line that goes round a circle touching it and on passes the touch
    /// twice with one tangent, a circle's length of the parameter apart, and closes nothing: it
    /// is left whole, from the line's start and from the touch.
    #[test]
    fn a_spine_that_touches_itself_and_goes_on_is_not_cut() {
        use core::f64::consts::{FRAC_PI_2, TAU};
        let line = |x: f64| {
            let o = Point3::new(x, -1.0, 0.0);
            Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap())
        };
        let spine = Spine::from(line(-5.0))
            .joined(true, 5.0, circle([0.0, 0.0]), -FRAC_PI_2, true, 1e-9)
            .unwrap()
            .joined(true, 5.0 + TAU, line(0.0), 0.0, true, 1e-9)
            .unwrap();
        assert!(same_place(&spine, 5.0, 5.0 + TAU, ZONE));
        for from in [0.0, 5.0] {
            let over = Extent1d::new(from, 10.0 + TAU).unwrap();
            for at in [5.0, 6.0, 5.0 + TAU] {
                assert_eq!(cut_to_turn(&spine, over, at, ZONE), None, "{from} {at}");
            }
        }
    }
}
