// Written for solidcorex. Apache-2.0.
//! Two rounds, in front of the gap and behind it, proved to stay apart between two heights
//! (row PF9893).
//!
//! Every point of a round lies on a ball that touches both walls, so at the place `(x, z)` the
//! round in front is no nearer to the plane through both axes than the nearest of its balls: the
//! least over the centres' heights `h` of `y(h) - sqrt(r^2 - (x - x(h))^2 - (z - h)^2)`, with
//! `(x(h), y(h))` the centre. The round behind is the same on the other side, and the material
//! between them is at least the sum of the two.
//!
//! The strip between the contacts and the two levels is read piece by piece, from one piece that
//! is all of it. On a piece both nearest balls are bounded in intervals, over stretches of `h`
//! that are halved where the bound is least. A piece whose bound does not leave the thickness
//! asked for is halved across its longer side, and the pieces shrink onto the thinnest place.
//! It ends there, for rounds that meet as for rounds closer than a few resolutions to it: the
//! middle of a piece whose own bound leaves too little is the place named, and nothing is built.
//!
//! **Over a stretch of heights.** With `S` and `d` the sum and the difference of the centre's
//! distances from the axes, `D` apart, `4 D^2 y^2 = (S - D)(S + D)(D - d)(D + d)`. Both are linear
//! in `h`, so the logarithm is concave where the ball is there, and `y` is least at an end of the
//! stretch. Beside a flat wall `y^2 = (S - D)(D + d)`, or `D - d` where that is side A's, and the
//! same holds. The point's own height below its centre is at least the higher contact's: the arc
//! between the contacts is less than half a turn and turned downwards, for walls whose falls sum
//! to no less than zero, as a gap's seat has them.

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;

use super::BetweenError;
use super::track::{Flank, Track};

/// The most stretches of heights one bound of the nearest ball is read over.
const STRETCHES: usize = 400;

/// How near a bound of the nearest ball is read: as a share of the piece's longer side, and at
/// one place as a share of the resolution.
const SHARE: f64 = 0.1;
const FINE: f64 = 0.01;

/// Where, across and in height, the rounds of `tracks` in front and behind are not proved more
/// than `least` apart between the heights `levels`; `None` where they are proved so everywhere.
/// `zone` is the resolution. The budget is charged a unit for each stretch read.
pub(super) fn meet(
    tracks: &[Track; 2],
    [low, high]: [f64; 2],
    (least, zone): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, BetweenError> {
    let [front, behind] = tracks;
    let mut thick = |x: Ivl, z: Ivl, aim: f64| -> Result<f64, BetweenError> {
        stop.check()?;
        let mut nearest = |t: &Track, enough: f64| {
            let (near, read) = nearest(t, [x, z], enough, aim);
            budget.charge(read).map_err(BetweenError::Exhausted)?;
            Ok::<f64, BetweenError>(near)
        };
        // where both rounds stay in front of the plane neither has to be read to `aim`
        let mut near = nearest(front, 0.5 * least)?;
        if near == f64::INFINITY {
            return Ok(near);
        }
        let other = nearest(behind, least - near)?;
        if near + other <= least {
            // one past the plane needs the other as much farther from it
            near = nearest(front, least - other)?;
        }
        Ok((Ivl::from(near) + Ivl::from(other)).lo)
    };
    let whole = Ivl::new(low, high);
    let mut open = vec![(between(front, whole), whole)];
    while let Some((x, z)) = open.pop() {
        // only what lies between the contacts of both rounds
        let ([a, b], [c, d]) = (contacts(front, z), contacts(behind, z));
        let x = Ivl::new(x.lo.max(a).max(c), x.hi.min(b).min(d));
        if x.lo > x.hi {
            continue;
        }
        let (across, up) = (x.hi - x.lo, z.hi - z.lo);
        let size = across.max(up);
        if thick(x, z, (SHARE * size).max(FINE * zone))? > least {
            continue;
        }
        let [mx, mz] = [x, z].map(|i| f64::midpoint(i.lo, i.hi));
        // a bound that is no number is no proof
        let apart = thick(Ivl::from(mx), Ivl::from(mz), FINE * zone)? > least;
        if !apart || size.is_nan() || size < zone {
            return Ok(Some([mx, mz]));
        }
        open.extend(if across > up {
            [(Ivl::new(mx, x.hi), z), (Ivl::new(x.lo, mx), z)]
        } else {
            [(x, Ivl::new(mz, z.hi)), (x, Ivl::new(z.lo, mz))]
        });
    }
    Ok(None)
}

/// The places across between the axes over the heights `h`: from the wall itself where it is flat.
fn between(t: &Track, h: Ivl) -> Ivl {
    let ([a, b], apart) = (t.flanks, Ivl::from(t.apart));
    let at = |radius: f64, fall: f64| Ivl::from(radius) - Ivl::from(fall) * h;
    let from = if a.flat { at(a.radius, a.fall).lo } else { 0.0 };
    let to = if b.flat {
        (apart - at(b.radius, b.fall)).hi
    } else {
        t.apart
    };
    Ivl::new(from.min(to), to)
}

/// The sum and the difference of the centre's distances from the axes over the heights `h`.
fn reaches(t: &Track, h: Ivl) -> [Ivl; 2] {
    let slant = |fall: f64| (Ivl::from(1.0) + Ivl::from(fall).square()).sqrt();
    let ([a, b], r) = (t.flanks, Ivl::from(t.size));
    let [ra, rb, fa, fb] = [a.radius, b.radius, a.fall, b.fall].map(Ivl::from);
    let [sa, sb] = [a.fall, b.fall].map(slant);
    [
        ra + rb + r * (sa + sb) - (fa + fb) * h,
        ra - rb + r * (sa - sb) - (fa - fb) * h,
    ]
}

/// The centre's place between the axes, from A's, over the heights `h`.
fn centre(t: &Track, h: Ivl) -> Ivl {
    let ([sum, dif], apart) = (reaches(t, h), Ivl::from(t.apart));
    let half = Ivl::from(0.5);
    match t.flat() {
        Some(0) => (sum + dif) * half,
        Some(_) => apart - (sum - dif) * half,
        None => apart * half + (sum * dif).div_ulp(Ivl::from(2.0) * apart),
    }
}

/// No more than the centre's distance from the plane through both axes over the heights
/// `[a, b]`; `None` where no ball touches both walls at any of them.
fn off_plane(t: &Track, [a, b]: [f64; 2]) -> Option<f64> {
    let apart = Ivl::from(t.apart);
    let flat = t.flat();
    // `4 D^2 y^2`, or `y^2` beside a flat wall; `None` where a ball is not proved to be there
    let square = |h: f64| {
        let [sum, dif] = reaches(t, Ivl::from(h));
        let over = sum - apart;
        let (room, wide) = match flat {
            Some(0) => (apart - dif, Ivl::from(1.0)),
            Some(_) => (apart + dif, Ivl::from(1.0)),
            None => (apart.square() - dif.square(), sum + apart),
        };
        (over.lo >= 0.0 && room.lo >= 0.0).then(|| (over * wide * room).lo.max(0.0))
    };
    if let (Some(p), Some(q)) = (square(a), square(b)) {
        let y = Ivl::from(p.min(q)).sqrt();
        return Some(match flat {
            Some(_) => y.lo,
            None => y.div_ulp(Ivl::from(2.0) * apart).lo,
        });
    }
    let [sum, dif] = reaches(t, Ivl::new(a, b));
    // a flat wall has no far side for the ball to stand on
    let none = sum.hi < t.apart
        || (flat != Some(1) && dif.lo > t.apart)
        || (flat != Some(0) && dif.hi < -t.apart);
    (!none).then_some(0.0)
}

/// No more than the distance from the plane through both axes of the ball of `t` nearest to it,
/// over the places `x` and the heights `z`, without end where none reaches them; and how many
/// stretches were read. It is read to `aim`, or until it is more than `enough`.
fn nearest(t: &Track, [x, z]: [Ivl; 2], enough: f64, aim: f64) -> (f64, u64) {
    let r = Ivl::from(t.size);
    let least = |[a, b]: [f64; 2]| {
        let h = Ivl::new(a, b);
        let Some(y) = off_plane(t, [a, b]) else {
            return f64::INFINITY;
        };
        let [aside, below] = [x - centre(t, h), h - z].map(|d| Ivl::from(d.mig()).square());
        let deep = r.square() - aside - below;
        if deep.hi <= 0.0 {
            return f64::INFINITY;
        }
        (Ivl::from(y) - Ivl::from(deep.hi).sqrt()).lo
    };
    // the contact's height below the centre is read in roundings
    let [a, b] = t.flanks;
    let sine = Ivl::from(a.sine().min(b.sine()) - 4.0 * f64::EPSILON);
    let whole = [(z + r * sine).lo, (z + r).hi];
    let mut open = vec![(least(whole), whole)];
    for read in 1..=STRETCHES as u64 {
        let lowest = open.iter().enumerate();
        let Some((k, &(low, [a, b]))) = lowest.min_by(|p, q| p.1.0.total_cmp(&q.1.0)) else {
            break;
        };
        let mid = f64::midpoint(a, b);
        if low > enough || least([mid, mid]) - low <= aim {
            return (low, read);
        }
        open.swap_remove(k);
        open.extend([[a, mid], [mid, b]].map(|part| (least(part), part)));
    }
    let low = open.iter().map(|o| o.0).fold(f64::INFINITY, f64::min);
    (low, STRETCHES as u64)
}

/// The places across at which the round of `t` leaves A and B over the heights `z`: no more than
/// the one and no less than the other.
fn contacts(t: &Track, z: Ivl) -> [f64; 2] {
    let ([a, b], r, apart) = (t.flanks, Ivl::from(t.size), Ivl::from(t.apart));
    let half = Ivl::from(0.5);
    let flat = |f: Flank| f.flat.then(|| Ivl::from(f.radius) - Ivl::from(f.fall) * z);
    let share = |sine: f64, radius: f64, fall: f64, first: bool| {
        let sine = Ivl::new(sine - 4.0 * f64::EPSILON, sine + 4.0 * f64::EPSILON);
        let h = z + r * sine;
        let [sum, dif] = reaches(t, h);
        let reach = if first { sum + dif } else { sum - dif } * half;
        let wall = Ivl::from(radius) - Ivl::from(fall) * z;
        (centre(t, h), wall.div_ulp(reach))
    };
    let from = flat(a).unwrap_or_else(|| {
        let (at, part) = share(a.sine(), a.radius, a.fall, true);
        at * part
    });
    let to = if let Some(off) = flat(b) {
        // a side's own radius is told from its axis, and B's lies `apart` from A's
        apart - off
    } else {
        let (at, part) = share(b.sine(), b.radius, b.fall, false);
        apart - (apart - at) * part
    };
    [from.lo, to.hi]
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::super::track::Run;
    use super::*;

    const ZONE: f64 = 1e-5;

    fn track(walls: [[f64; 2]; 2], apart: f64, size: f64) -> Track<'static> {
        Track {
            law: None,
            flanks: walls.map(|[radius, fall]| Flank {
                radius,
                fall,
                flat: false,
            }),
            apart,
            size,
        }
    }

    fn told(tracks: &[Track; 2], high: f64, work: u64) -> Result<Option<[f64; 2]>, BetweenError> {
        let mut budget = Budget::new(work);
        meet(tracks, [0.0, high], (ZONE, ZONE), &mut budget, &Stop::new())
    }

    /// Two rounds of two sizes meet at one height: just below it they are proved apart, and just
    /// above it the place is near that height.
    #[test]
    fn rounds_up_to_where_they_meet() {
        let one = [8.0, 9.0].map(|r| track([[16.0, 0.2]; 2], 40.0, r));
        let two = [11.0, 13.0].map(|r| track([[22.0, 0.15], [15.0, 0.25]], 48.0, r));
        let halves = [false, true].map(|behind| Run::Half { behind });
        for (tracks, high) in [(one, 12.291_399), (two, 16.077_369)] {
            let [front, behind] = &tracks;
            let thin = |z: f64| front.thickness(behind, halves, z).unwrap()[0];
            assert!(thin(high - 0.01) > ZONE && thin(high + 0.01) < 0.0);
            assert_eq!(told(&tracks, high - 0.01, 100_000).unwrap(), None);
            let [_, z] = told(&tracks, high + 0.01, 100_000).unwrap().unwrap();
            assert!((z - high).abs() < 0.02, "{z}");
        }
    }

    /// Beside a flat wall that leans away, named first or second: two rounds of 8 between a boss
    /// of 15 and a wall 27 from its axis meet at 11.4331, under the low point of the round over the
    /// saddle at 12.792 (both worked out apart from this code, from the balls themselves).
    #[test]
    fn rounds_beside_a_flat_wall_up_to_where_they_meet() {
        let boss = Flank {
            radius: 15.0,
            fall: 0.0,
            flat: false,
        };
        let wall = Flank {
            radius: 0.0,
            fall: 0.2,
            flat: true,
        };
        let high = 11.433_057;
        for flanks in [[boss, wall], [wall, boss]] {
            let tracks = [8.0; 2].map(|size| Track {
                law: None,
                flanks,
                apart: 27.0,
                size,
            });
            assert_eq!(told(&tracks, high - 0.01, 100_000).unwrap(), None);
            for over in [0.01, 0.567, 1.3] {
                let [_, z] = told(&tracks, high + over, 100_000).unwrap().unwrap();
                assert!(z > high - 0.02 && z <= high + over, "{z}");
            }
        }
    }

    /// The smaller ball reaches past the plane through both axes and the larger one stays farther
    /// from it: they are 5 mm apart.
    #[test]
    fn a_round_past_the_plane() {
        let walls = [[23.05, 0.184], [19.0, 0.1045]];
        let [large, small] = [43.7, 21.86].map(|r| track(walls, 66.73, r));
        for tracks in [[large, small], [small, large]] {
            assert_eq!(told(&tracks, 26.6, 100_000).unwrap(), None);
        }
    }

    /// A large ball between a thin boss and a thick one leans mostly along the plane, not
    /// towards it: a bound that lets it lean any way does not tell these rounds apart.
    #[test]
    fn a_large_ball_beside_a_thin_boss() {
        let high = 7.7;
        let tracks = [track([[8.076, 0.6929], [24.532, -0.0684]], 59.803, 66.46); 2];
        assert_eq!(told(&tracks, high, 100_000).unwrap(), None);
        // the work is charged
        assert!(matches!(
            told(&tracks, high, 1),
            Err(BetweenError::Exhausted(_))
        ));
    }
}
