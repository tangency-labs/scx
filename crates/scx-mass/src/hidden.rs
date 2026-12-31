// Written for solidcorex. Apache-2.0.
//! Where a trim passes a break line between two samples of it, and neither shows it.
//!
//! The integrals over a face are cut where its trims cross the knot lines of its net. The
//! crossings are found from sign changes between samples, so a trim that runs over a line and
//! back between two of them hides both, and the outer rule can miss the bump too: its samples
//! then agree with each other, and the error it states is that of a face without the bump. No
//! finer sampling ends that. Here a stretch of a trim is left alone only once its enclosure says
//! that it hides nothing: no line lies inside its range, or it goes one way, so that its ends show
//! every line it crosses. Any other stretch is halved, until the area it can hide is too small to
//! matter; that area is told, for the stated error.

use std::collections::VecDeque;

use scx_num::interval::Ivl;

/// The range of each coordinate of a trim over a stretch, and of its derivative there.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Over {
    pub(crate) at: [Ivl; 2],
    pub(crate) slope: [Ivl; 2],
}

/// A parameter of a trim and its `[u, v]` there.
pub(crate) type At = (f64, [f64; 2]);

/// What a trim may pass a line by and still be left.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Least {
    /// How far, along each coordinate: what the coordinate rounds.
    pub(crate) far: [f64; 2],
    /// The area between a whole trim and the lines it passes unseen, in `u v`.
    pub(crate) area: f64,
}

/// Where a trim passes its lines unseen.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Hidden {
    /// The places that show it, in order.
    pub(crate) at: Vec<At>,
    /// What is left: no more than this area lies between the trim and the lines it passes with
    /// no sample to show it. Infinite where a stretch has no finite enclosure however short.
    pub(crate) left: f64,
    /// Whether the search ended with a stretch that can hide more than asked: one with no finite
    /// enclosure, or those left after [`MOST_CUTS`].
    pub(crate) open: bool,
}

/// The most places one trim is halved at between its samples. A trim turns past a line a few times;
/// one that wanders over a line by more than the area asked allows is told instead. The pairs of
/// samples share them in order, so an early pair can spend what a later one would need: the later one
/// is still enclosed, and what it may hide is told too. So with [`MOST_UNKNOWN`].
pub(crate) const MOST_CUTS: usize = 1 << 14;
/// The most stretches of one trim with no finite enclosure that are halved. Halving gets away from a
/// single place with none, as deep as a parameter has bits, in fewer.
pub(crate) const MOST_UNKNOWN: usize = 256;

fn wide(x: Ivl) -> f64 {
    x.hi - x.lo
}

/// The least and the most of the coordinate `d` of these places.
fn extent<'a>(places: impl IntoIterator<Item = &'a At>, d: usize) -> [f64; 2] {
    places
        .into_iter()
        .filter_map(|p| p.1.get(d))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], &x| {
            [lo.min(x), hi.max(x)]
        })
}

/// How far a stretch in the finite range `at` may run past one of the ascending `lines` where its
/// known places, all within `seen`, don't show it.
///
/// Past a line that no known place is beyond, that is what the range has beyond it: on the side the
/// places are on they show it. A line with known places on both sides is passed, and how often is
/// not known, nor on which side the stretch is between them: the whole range.
fn depth(lines: &[f64], at: Ivl, seen: [f64; 2]) -> f64 {
    let [lo, hi] = seen;
    let below = lines.partition_point(|&l| l <= lo);
    let above = lines.partition_point(|&l| l < hi);
    if below < above {
        return wide(at);
    }
    let under = below.checked_sub(1).and_then(|i| lines.get(i));
    let under = under.map_or(0.0, |l| l - at.lo);
    let over = lines.get(above).map_or(0.0, |l| at.hi - l);
    under.max(over)
}

/// What may lie between a stretch and the lines it passes unseen.
#[derive(Clone, Copy)]
struct Unseen {
    /// The area; infinite where it is not known.
    area: f64,
    /// Whether it is no farther past any line than the coordinate rounds.
    rounds: bool,
}

/// What may lie between the stretch `o`, `long` in its parameter, and a line of either kind it passes
/// with none of its known places, all within `seen`, to show it. Nothing along a coordinate that goes
/// one way there.
///
/// The area is at most the depth times how far the trim runs along the line in all, back and forth.
fn unseen(o: &Over, long: f64, lines: [&[f64]; 2], seen: [[f64; 2]; 2], far: [f64; 2]) -> Unseen {
    let one_way = |slope: Ivl| slope.lo >= 0.0 || slope.hi <= 0.0;
    let run = |at: Ivl, slope: Ivl| {
        let run = slope.mag() * long;
        if one_way(slope) && at.is_finite() {
            wide(at).min(run)
        } else {
            run
        }
    };
    let [u, v] = o.at;
    let [du, dv] = o.slope;
    let of = |at: Ivl, slope: Ivl, lines: &[f64], seen, far: f64, across: f64| {
        let (mut area, mut rounds) = (0.0, true);
        if lines.is_empty() || one_way(slope) {
            return Unseen { area, rounds };
        }
        let deep = if at.is_finite() {
            depth(lines, at, seen)
        } else {
            f64::INFINITY
        };
        if deep > 0.0 {
            area = deep * across;
            rounds = deep <= far;
        }
        if !area.is_finite() {
            (area, rounds) = (f64::INFINITY, false);
        }
        Unseen { area, rounds }
    };
    let a = of(u, du, lines[0], seen[0], far[0], run(v, dv));
    let b = of(v, dv, lines[1], seen[1], far[1], run(u, du));
    Unseen {
        area: a.area + b.area,
        rounds: a.rounds && b.rounds,
    }
}

/// The range of the trim through the `samples`, found from shorter stretches where the whole has no
/// finite enclosure, and whether it is all of it: not where [`MOST_UNKNOWN`] of them have none, or one
/// that cannot be halved. It is then that of the samples and the stretches read, the long ones first.
///
/// # Errors
///
/// `pay`'s, asked before each enclosure with the samples it may run over.
pub(crate) fn range<E>(
    samples: &[At],
    mut over: impl FnMut(f64, f64) -> Over,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<([Ivl; 2], bool), E> {
    let mut all = [0, 1].map(|d| {
        let [lo, hi] = extent(samples, d);
        Ivl::new(lo, hi)
    });
    let mut known = true;
    let mut unknown = 0;
    let ends = samples.first().zip(samples.last());
    let mut left: VecDeque<(f64, f64)> = ends.map(|(a, b)| (a.0, b.0)).into_iter().collect();
    while let Some((s, t)) = left.pop_front() {
        pay(samples.len())?;
        let at = over(s, t).at;
        if at.iter().all(|x| x.is_finite()) {
            for (all, x) in all.iter_mut().zip(at) {
                *all = all.hull(x);
            }
            continue;
        }
        unknown += 1;
        let m = 0.5 * (s + t);
        if s < m && m < t && unknown < MOST_UNKNOWN {
            left.extend([(s, m), (m, t)]);
        } else {
            known = false;
        }
        if unknown >= MOST_UNKNOWN {
            return Ok((all, false));
        }
    }
    Ok((all, known))
}

/// What [`search`] finds of one trim.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Found {
    /// The places that show it, in order.
    pub(crate) at: Vec<At>,
    /// At most the area between the trim and the lines it passes unseen, as far as it was enclosed.
    pub(crate) unseen: f64,
    /// `whole` where a part of the trim was not enclosed, so that what it passes there is not known,
    /// nor bounded by this; else zero.
    pub(crate) unknown: f64,
    /// Whether anything is left that can hide more than asked.
    pub(crate) open: bool,
}

/// Where a trim passes the lines that `lines` gives for its range along each coordinate, with no
/// sample to show it: [`range`], then [`hidden`] on those lines.
///
/// Where the range is not all known the lines are those of the part that is, which can be none. They
/// serve to find places to cut at. That nothing more is found among them says nothing of the rest, so
/// `whole` is told beside it.
///
/// # Errors
///
/// `pay`'s, given the units before each part of the work: one for an enclosure and one for 64 samples
/// it runs over, and what `lines` asks.
pub(crate) fn search<E, P: FnMut(u64) -> Result<(), E>>(
    samples: &[At],
    mut lines: impl FnMut(usize, Ivl, &mut P) -> Result<Vec<f64>, E>,
    (least, whole): (Least, f64),
    mut over: impl FnMut(f64, f64) -> Over,
    point: impl FnMut(f64) -> [f64; 2],
    pay: &mut P,
) -> Result<Found, E> {
    let units = |n: usize| 1 + n as u64 / 64;
    let ([u, v], known) = range(samples, &mut over, |n| pay(units(n)))?;
    let (u, v) = (lines(0, u, pay)?, lines(1, v, pay)?);
    let found = hidden(samples, [&u, &v], least, over, point, |n| pay(units(n)))?;
    let told = found.left.is_finite();
    Ok(Found {
        at: found.at,
        unseen: if told { found.left } else { 0.0 },
        unknown: if known && told { 0.0 } else { whole },
        open: found.open || !known,
    })
}

/// The parameters between the `samples` of a trim (in order) that show, with them, where it passes
/// the `lines` (across `u` and across `v`, ascending, all in the trim's range); none where the
/// samples show it all.
///
/// `over` encloses a stretch. What is passed by less than `least` is left with the area it may hide,
/// and so is a stretch no wider than the enclosure of one point. A stretch with no finite enclosure
/// is halved as any other, to [`MOST_UNKNOWN`] of them.
///
/// # Errors
///
/// `pay`'s, asked before each enclosure with the samples it runs over, and before the places of a
/// pair of samples are held against the lines with how many they are.
pub(crate) fn hidden<E>(
    samples: &[At],
    lines: [&[f64]; 2],
    least: Least,
    mut over: impl FnMut(f64, f64) -> Over,
    mut point: impl FnMut(f64) -> [f64; 2],
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Hidden, E> {
    let mut out = Hidden::default();
    let (Some(first), Some(last)) = (samples.first(), samples.last()) else {
        return Ok(out);
    };
    if lines.iter().all(|l| l.is_empty()) {
        return Ok(out);
    }
    let share = least.area / (last.0 - first.0);
    let small = |u: &Unseen, long: f64| u.rounds || u.area <= share * long;
    let mut todo = vec![(0, samples.len() - 1)];
    // Of one pair of samples: the stretches left and the parameters it was halved at.
    let (mut left, mut cuts): (Vec<[At; 2]>, Vec<At>) = (Vec::new(), Vec::new());
    let (mut halved, mut unknown) = (0, 0);
    while let Some((i, j)) = todo.pop() {
        let Some(own) = samples.get(i..=j) else {
            continue;
        };
        let (Some(&a), Some(&b)) = (own.first(), own.last()) else {
            continue;
        };
        if a.0.partial_cmp(&b.0) != Some(core::cmp::Ordering::Less) {
            continue;
        }
        if j - i > 1 {
            pay(own.len())?;
            let o = over(a.0, b.0);
            let seen = [0, 1].map(|d| extent(own, d));
            let u = unseen(&o, b.0 - a.0, lines, seen, least.far);
            if small(&u, b.0 - a.0) {
                out.left += u.area;
            } else {
                let m = i + (j - i) / 2;
                todo.extend([(m, j), (i, m)]);
            }
            continue;
        }
        left.push([a, b]);
        while let Some([s, t]) = left.pop() {
            pay(1)?;
            let o = over(s.0, t.0);
            let long = t.0 - s.0;
            let seen = [0, 1].map(|d| extent([&s, &t], d));
            let u = unseen(&o, long, lines, seen, least.far);
            if small(&u, long) {
                out.left += u.area;
                continue;
            }
            unknown += usize::from(!u.area.is_finite());
            if halved >= MOST_CUTS || unknown >= MOST_UNKNOWN {
                out.open = true;
                out.left += u.area;
                continue;
            }
            let m = 0.5 * (s.0 + t.0);
            let end = !(s.0 < m && m < t.0);
            if end || narrow(&o) && all_rounding(&o, m, &mut over, &mut pay)? {
                out.open |= !u.area.is_finite();
                out.left += u.area;
                continue;
            }
            halved += 1;
            let m = (m, point(m));
            cuts.push(m);
            left.extend([[m, t], [s, m]]);
        }
        if !cuts.is_empty() {
            pay(cuts.len())?;
            cuts.sort_by(|x, y| x.0.total_cmp(&y.0));
            let more = |d: usize, lines: &[f64]| more_changes(a, &cuts, b, d, lines);
            if more(0, lines[0]) || more(1, lines[1]) {
                out.at.append(&mut cuts);
            }
            cuts.clear();
        }
    }
    Ok(out)
}

/// Whether a coordinate of the stretch `o` stays within a 2^30th of its place, so that its range may
/// be all rounding.
fn narrow(o: &Over) -> bool {
    let narrow = |x: &Ivl| wide(*x) * (1_u64 << 30) as f64 <= x.lo.abs().max(x.hi.abs());
    o.at.iter().all(|x| x.is_finite()) && o.at.iter().any(narrow)
}

/// Whether the range of the stretch `o` about `m` is no more than what its enclosure rounds: as
/// wide, to four times, as that of one point. Not where that one is not finite, which tells nothing.
fn all_rounding<E>(
    o: &Over,
    m: f64,
    over: &mut impl FnMut(f64, f64) -> Over,
    pay: &mut impl FnMut(usize) -> Result<(), E>,
) -> Result<bool, E> {
    pay(1)?;
    let point = over(m, m.next_up());
    let rounds = |(x, p): (&Ivl, &Ivl)| p.is_finite() && wide(*x) <= 4.0 * wide(*p);
    Ok(o.at.iter().zip(&point.at).all(rounds))
}

/// Whether the coordinate `d` changes sides of one of the `lines` more often over `a`, `cuts` and
/// `b` than over `a` and `b` alone: whether a place is past a line that places before it and after it
/// are both on the other side of, or on.
// perf: a search of the lines for each place, whatever lies between them
fn more_changes(a: At, cuts: &[At], b: At, d: usize, lines: &[f64]) -> bool {
    let of = |p: &At| p.1.get(d).copied().unwrap_or(f64::NAN);
    let ends = core::iter::once(&a).chain(cuts);
    let all: Vec<f64> = ends.chain(core::iter::once(&b)).map(of).collect();
    // The least and the most from each place on.
    let mut after = vec![[f64::INFINITY, f64::NEG_INFINITY]; all.len() + 1];
    for (i, x) in all.iter().enumerate().rev() {
        let [lo, hi] = after.get(i + 1).copied().unwrap_or_default();
        if let Some(on) = after.get_mut(i) {
            *on = [lo.min(*x), hi.max(*x)];
        }
    }
    let mut before = [f64::INFINITY, f64::NEG_INFINITY];
    all.iter().zip(after.iter().skip(1)).any(|(&x, after)| {
        // A line that both others lie on is passed as well: the curve leaves it and comes back.
        let (low, high) = (before[0].max(after[0]), before[1].min(after[1]));
        let up = lines.partition_point(|&l| l < low) < lines.partition_point(|&l| l < x);
        let down = lines.partition_point(|&l| l <= x) < lines.partition_point(|&l| l <= high);
        before = [before[0].min(x), before[1].max(x)];
        up || down
    })
}

#[cfg(test)]
mod tests {
    use super::{At, Found, Hidden, Least, MOST_CUTS, MOST_UNKNOWN, Over, hidden, range, search};
    use scx_num::interval::Ivl;

    /// `way (1 - (t - top)^2)` along both coordinates, as [`hidden`] reads it, `samples` even steps
    /// over `[0, 1]`: what is found for a line at `line` across `u`, and the enclosures taken.
    fn found(line: f64, top: f64, way: f64, area: f64) -> (Hidden, usize) {
        let at = |t: f64| way * (1.0 - (t - top) * (t - top));
        let samples: Vec<_> = (0..=16)
            .map(|i| f64::from(i) / 16.0)
            .map(|t| (t, [at(t); 2]))
            .collect();
        let over = |a: f64, b: f64| {
            let t = Ivl::new(a, b) - Ivl::from(top);
            let most = a.max(top.min(b));
            let ends = Ivl::from(at(a)).hull(Ivl::from(at(b)));
            Over {
                at: [ends.hull(Ivl::from(at(most))); 2],
                slope: [t * Ivl::from(-2.0 * way); 2],
            }
        };
        let mut looks = 0;
        let pay = |_| {
            looks += 1;
            Ok::<_, ()>(())
        };
        let lines = [&[way * line][..], &[]];
        let far = [1e-15; 2];
        let out = hidden(
            &samples,
            lines,
            Least { far, area },
            over,
            |t| [at(t); 2],
            pay,
        );
        let out = out.unwrap();
        (out, looks)
    }

    /// PF12234: a parabola's top between two samples, midway or beside one, and on either side. A
    /// place past the line is given; none where it stays short of the line, passes it by a rounding
    /// or by less area than asked, which is then told. No enclosure but the first where no line is
    /// near.
    #[test]
    fn a_turn_past_a_line_between_two_samples_is_found() {
        for way in [1.0, -1.0] {
            for top in [0.53125, 0.51] {
                let (out, looks) = found(0.99999, top, way, 1e-12);
                assert!(
                    out.at.iter().any(|(_, [u, _])| u * way > 0.99999),
                    "{out:?}"
                );
                assert!(
                    out.at.is_sorted_by(|a, b| a.0 < b.0) && looks < 60,
                    "{looks}"
                );
                assert!(out.left <= 1e-12);
                // 1e-5 deep, over 1e-5 of the other coordinate: 6.7e-11 and what encloses it
                let (out, _) = found(0.99999, top, way, 1e-2);
                assert!(out.at.is_empty() && 6.7e-11 < out.left && out.left < 1e-2);
                assert!(found(1.0 - 1e-16, top, way, 0.0).0.at.is_empty());
                assert_eq!(found(1.00001, top, way, 0.0), (Hidden::default(), 1));
            }
        }
    }

    /// The curve `(way (t - r0) (t - r1) .., t)` over `[0, 1]`, seen at its ends only, and what is
    /// found for the line at 0 across `u`.
    fn roots(way: f64, r: &[f64], area: f64, finite: impl Fn(f64, f64) -> bool) -> Hidden {
        let u = |t: Ivl| {
            r.iter()
                .fold(Ivl::from(way), |x, &r| x * (t - Ivl::from(r)))
        };
        let slope = |t: Ivl| {
            let without = |i| r.iter().enumerate().filter(move |(j, _)| *j != i);
            (0..r.len())
                .map(|i| without(i).fold(Ivl::from(way), |x, (_, &r)| x * (t - Ivl::from(r))))
                .fold(Ivl::from(0.0), |x, y| x + y)
        };
        let point = |t: f64| [r.iter().fold(way, |x, &r| x * (t - r)), t];
        let over = |a: f64, b: f64| {
            let t = Ivl::new(a, b);
            if finite(a, b) {
                let slope = [slope(t), Ivl::from(1.0)];
                Over {
                    at: [u(t), t],
                    slope,
                }
            } else {
                let at = [Ivl::whole(), t];
                Over { at, slope: at }
            }
        };
        let samples = [0.0, 1.0].map(|t| (t, point(t)));
        let least = Least {
            far: [0.0; 2],
            area,
        };
        let free = |_| Ok::<_, ()>(());
        hidden(&samples, [&[0.0], &[]], least, over, point, free).unwrap()
    }

    /// How often the places change sides of 0 across `u`, with the curve's ends.
    fn changes(way: f64, r: &[f64], out: &Hidden) -> usize {
        let end = |t: f64| (t, [r.iter().fold(way, |x, &r| x * (t - r)), t]);
        let all: Vec<At> = [vec![end(0.0)], out.at.clone(), vec![end(1.0)]].concat();
        let past: Vec<bool> = all.iter().map(|(_, q)| q[0] > 0.0).collect();
        past.windows(2).filter(|w| w[0] != w[1]).count()
    }

    /// Two samples a hair short of the line and the whole turn between them past it: what no
    /// sample shows is on the other side, however near the samples are.
    #[test]
    fn a_turn_whose_ends_only_just_miss_the_line_is_found() {
        for way in [4.0, -4.0] {
            for short in [1e-9, 1e-12, 0.0] {
                // -4 (t - a) (t - b) = 4 t (1 - t) - short
                let half = (0.25_f64 - 0.25 * short).sqrt();
                let r = [0.5 - half, 0.5 + half];
                for area in [1e-2, 1e-8] {
                    let out = roots(-way, &r, area, |_, _| true);
                    let far = |(_, [u, _]): &At| u * way > 0.5;
                    assert!(out.at.iter().any(far), "{way} {short:e}: {out:?}");
                    assert!(!out.open && out.left <= area, "{out:?}");
                }
            }
        }
    }

    /// Ends on different sides show one crossing, and there may be three, or five.
    #[test]
    fn turns_between_ends_on_different_sides_are_found() {
        for way in [1.0, -1.0] {
            for r in [&[0.3, 0.45, 0.8][..], &[0.1, 0.2, 0.41, 0.7, 0.9]] {
                let out = roots(way, r, 1e-7, |_, _| true);
                assert_eq!(changes(way, r, &out), r.len(), "{way}: {out:?}");
                assert!(!out.open && out.left <= 1e-7);
            }
            let one = roots(way, &[0.4], 0.0, |_, _| true);
            assert_eq!(one, Hidden::default());
        }
    }

    /// Where the whole has no finite enclosure shorter stretches are read. One place that never has
    /// is told, with no area for it, and what is beside it found; so is a curve that has none at all,
    /// after no more than so many looks.
    #[test]
    fn a_stretch_with_no_finite_enclosure_is_halved_or_told() {
        let r = [0.2, 0.7];
        let out = roots(1.0, &r, 1e-6, |a, b| b - a < 0.1);
        assert!(!out.open && changes(1.0, &r, &out) == 2, "{out:?}");
        let pole = |a: f64, b: f64| b < 0.9 || a > 0.9;
        let out = roots(1.0, &r, 1e-6, pole);
        assert!(out.open && out.left == f64::INFINITY);
        assert_eq!(changes(1.0, &r, &out), 2);
        let out = roots(1.0, &r, 1e-6, |_, _| false);
        assert!(out.open && out.left == f64::INFINITY);
        assert!(out.at.len() <= MOST_UNKNOWN);
    }

    /// A trim whose enclosure stays as wide as it is however short the stretch is halved only so
    /// often, whatever the grant, and what it may hide is told.
    #[test]
    fn a_search_that_finds_no_end_is_given_up() {
        let samples: Vec<At> = (0..=64).map(|i| (f64::from(i) / 64.0, [0.0; 2])).collect();
        let over = |_, _| Over {
            at: [Ivl::new(-1.0, 1.0); 2],
            slope: [Ivl::new(-1.0, 1.0); 2],
        };
        let least = Least {
            far: [0.0; 2],
            area: 1e-3,
        };
        let mut looks = 0;
        let pay = |_| {
            looks += 1;
            Ok::<_, ()>(())
        };
        let lines = [&[0.5][..], &[]];
        let out = hidden(&samples, lines, least, over, |_| [0.0; 2], pay).unwrap();
        // half the range is past the line, over a run of at most the whole
        assert!(out.open && out.at.is_empty() && 0.4 < out.left && out.left <= 0.5 + 1e-9);
        assert!(looks < 3 * MOST_CUTS, "{looks}");
    }

    /// A narrow range is all rounding where one place's is as wide. One place with no finite range
    /// says nothing of that.
    #[test]
    fn a_place_with_no_finite_range_proves_no_rounding() {
        let run = |place: Ivl| {
            let samples = [(0.0, [1.0; 2]), (1.0, [1.0; 2])];
            let narrow = Ivl::new(1.0, 1.0 + 1e-12);
            let over = |a: f64, b: f64| Over {
                at: [if b <= a.next_up() { place } else { narrow }; 2],
                slope: [Ivl::new(-1.0, 1.0); 2],
            };
            let least = Least {
                far: [0.0; 2],
                area: 0.0,
            };
            let lines = [&[1.0 + 1e-13][..], &[]];
            let pay = |_| Ok::<_, ()>(());
            let out = hidden(&samples, lines, least, over, |_| [1.0; 2], pay).unwrap();
            (out.open, out.left)
        };
        let (open, left) = run(Ivl::new(1.0, 1.0 + 1e-12));
        assert!(!open && 0.0 < left && left < 1e-12);
        assert!(run(Ivl::whole()).0);
    }

    /// `(8 t (1 - t) - 1, t)` seen at its ends, both at -1: a lobe of area `sqrt(2) / 3` past the line
    /// at 0, which is one of its lines where its range holds it. The range, the choice of the line and
    /// what is told go together: where a part of the trim is not enclosed the whole is told, though the
    /// lines of the part that is hide nothing, or there are none.
    #[test]
    fn a_range_known_in_part_tells_the_whole() {
        let u = |t: f64| 8.0 * t * (1.0 - t) - 1.0;
        let run = |finite: &dyn Fn(f64, f64) -> bool| {
            let over = |a: f64, b: f64| {
                let ends = Ivl::from(u(a)).hull(Ivl::from(u(b)));
                let top = if a <= 0.5 && 0.5 <= b {
                    ends.hull(Ivl::from(1.0))
                } else {
                    ends
                };
                Over {
                    at: [
                        if finite(a, b) { top } else { Ivl::whole() },
                        Ivl::new(a, b),
                    ],
                    slope: [Ivl::new(8.0 - 16.0 * b, 8.0 - 16.0 * a), Ivl::from(1.0)],
                }
            };
            let mut chosen = 0;
            let lines = |d: usize, x: Ivl, _: &mut _| {
                let on = d == 0 && x.lo <= 0.0 && 0.0 <= x.hi;
                chosen += usize::from(on);
                Ok(if on { vec![0.0] } else { Vec::new() })
            };
            let samples = [0.0, 1.0].map(|t| (t, [u(t), t]));
            let least = Least {
                far: [0.0; 2],
                area: 1e-10,
            };
            let point = |t| [u(t), t];
            let mut pay = |_| Ok::<_, ()>(());
            let found = search(&samples, lines, (least, 2.0), over, point, &mut pay).unwrap();
            (found, chosen)
        };
        let past = |found: &Found| found.at.iter().any(|(_, [u, _])| *u > 0.5);
        let (found, chosen) = run(&|_, _| true);
        assert!(chosen == 1 && past(&found) && !found.open, "{found:?}");
        assert!(found.unknown == 0.0 && found.unseen <= 1e-10);
        // no enclosure at the left end alone: the line is chosen and the lobe found
        let (found, chosen) = run(&|a, _| a > 0.0);
        assert!(chosen == 1 && past(&found) && found.open, "{found:?}");
        assert_eq!(found.unknown, 2.0);
        // none but for stretches shorter than are looked at: no line, and a finite nothing beside it
        let (found, chosen) = run(&|a, b| b - a < 1e-6);
        let nothing = Found {
            unknown: 2.0,
            open: true,
            ..Found::default()
        };
        assert_eq!((found, chosen), (nothing, 0));
    }

    /// The range is read from the stretches that have one, and says where that is not all.
    #[test]
    fn a_range_is_read_from_shorter_stretches() {
        let samples = [(0.0, [0.0; 2]), (1.0, [0.0; 2])];
        let of = |finite: &dyn Fn(f64, f64) -> bool| {
            let mut looks = 0;
            let over = |a: f64, b: f64| {
                let t = Ivl::new(a, b);
                let at = if finite(a, b) { t } else { Ivl::whole() };
                Over {
                    at: [at; 2],
                    slope: [at; 2],
                }
            };
            let pay = |_| {
                looks += 1;
                Ok::<_, ()>(())
            };
            let ([u, _], known) = range(&samples, over, pay).unwrap();
            (u, known, looks)
        };
        let all = Ivl::new(0.0, 1.0);
        assert_eq!(of(&|_, _| true), (all, true, 1));
        assert_eq!(of(&|a, b| b - a < 0.3), (all, true, 7));
        let (u, known, looks) = of(&|a, b| b < 0.9 || a > 0.9);
        assert!(u == all && !known && looks < 200, "{u:?} {looks}");
        let (_, known, looks) = of(&|_, _| false);
        assert!(!known && looks == MOST_UNKNOWN);
    }

    /// `pay` ends the search.
    #[test]
    fn an_unpaid_search_ends() {
        let samples = [(0.0, [0.0; 2]), (1.0, [0.0; 2])];
        let over = |_, _| Over {
            at: [Ivl::new(-1.0, 1.0); 2],
            slope: [Ivl::new(-1.0, 1.0); 2],
        };
        let mut left = 3;
        let pay = |_| {
            left -= 1;
            if left == 0 { Err(()) } else { Ok(()) }
        };
        let lines = [&[0.5][..], &[]];
        let least = Least {
            far: [0.0; 2],
            area: 0.0,
        };
        assert!(hidden(&samples, lines, least, over, |_| [0.0; 2], pay).is_err());
    }
}
