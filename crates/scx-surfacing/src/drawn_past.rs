// Written for solidcorex. Apache-2.0.
//! The four sides of a boundary surface cut to run from crossing to crossing, where they are drawn
//! on past the corners.
//!
//! The pin asks where each u-curve crosses each v-curve (`nurbs::network`, `closest`) and lets
//! every curve run from its first crossing to its last, so it does not matter how far a curve runs
//! on. `scx_make::gordon` does so for three curves or more in a direction. Two each way are a loop
//! of four sides here, which has to meet at its ends: it is cut to its crossings first.
//!
//! Two curves have to meet in exactly one run, as the pin asks (`CrossTwice`) and as `gordon`
//! does: of two neither is the corner more than the other, wherever the ends lie. A run is a
//! connected stretch along which the two stay within the tolerance of each other, so two roots
//! with no more than that between the curves are one meeting (an arc that dips through a line by
//! less than the resolution), and what is proved is that there is one run, not one root. Curves
//! that touch meet once, at a place refined from the meeting found. A run with some length is no
//! one crossing.

use scx_curve::{Curve, CurveError, Meeting};
use scx_make::{PatchError, PatchRefusal, PatchSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

use crate::bridge::{BridgeError, is_point};

/// What the sides of a loop of four are that does not close at its ends.
pub(crate) enum Drawn {
    /// Drawn on past the corners.
    Past(Cut),
    /// No loop: the pairs that never come within the zone of each other, each a u-curve and a
    /// v-curve, counted in their own direction. None where the sides are not asked, two points
    /// among them being a corner.
    Apart(Vec<[usize; 2]>),
}

/// The sides from crossing to crossing.
pub(crate) struct Cut {
    /// The u-curves.
    pub(crate) us: Vec<PatchSide>,
    /// The v-curves.
    pub(crate) vs: Vec<PatchSide>,
    /// [`Owed::InnerMeetings`] where a crossing was found and the run it lies in is not proved to
    /// be the only one along which its two curves are within the tolerance, as where they touch.
    pub(crate) owes: Option<Basis>,
}

/// In how many runs two sides are within the zone of each other.
enum Crossed {
    Never,
    /// In one run, met at this parameter of each, refined; whether that is proved to be the only run.
    Once([f64; 2], bool),
    /// In more than one.
    Times(usize),
    /// Along a stretch.
    Along,
}

/// The sides `us` and `vs`, two each way, whose ends don't close a loop within the `zone`, cut to
/// run between their crossings. Where a side ends within the zone of the crossing it keeps its end,
/// if the two sides then still meet within the zone. Where they don't, each near the crossing and
/// too far from the other, both are cut at the crossing: neither side goes first, so the answer is
/// the same whichever of them is named first.
///
/// # Errors
///
/// [`PatchRefusal::Crossings`] for two sides that cross more than once, [`PatchRefusal::Touching`]
/// for two that run together, [`PatchRefusal::Order`] for a side that crosses both others at one
/// point; the budget and the stop.
pub(crate) fn drawn_past(
    us: [&PatchSide; 2],
    vs: [&PatchSide; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Drawn, BridgeError> {
    cut_by(us, vs, zone, budget, stop, crossed)
}

/// [`drawn_past`], each pair of sides asked of `search` in turn ([`crossed`]).
fn cut_by(
    us: [&PatchSide; 2],
    vs: [&PatchSide; 2],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
    mut search: impl FnMut(
        &PatchSide,
        &PatchSide,
        f64,
        &mut Budget,
        &Stop,
    ) -> Result<Crossed, CurveError>,
) -> Result<Drawn, BridgeError> {
    let mut apart = Vec::new();
    let mut unclear = None;
    let mut all = true;
    let mut at = [[[0.0; 2]; 2]; 2];
    for ((i, u), row) in us.into_iter().enumerate().zip(&mut at) {
        for ((j, v), corner) in vs.into_iter().enumerate().zip(row) {
            if is_point(u, zone) && is_point(v, zone) {
                return Ok(Drawn::Apart(Vec::new()));
            }
            let found = search(u, v, zone, budget, stop).map_err(|e| failed(i, e, stop))?;
            match found {
                Crossed::Never => apart.push([i, j]),
                Crossed::Once(t, proved) => {
                    *corner = t;
                    all &= proved;
                }
                Crossed::Times(count) => {
                    unclear.get_or_insert(PatchRefusal::Crossings { u: i, v: j, count });
                }
                Crossed::Along => {
                    unclear.get_or_insert(PatchRefusal::Touching { u: i, v: j });
                }
            }
        }
    }
    if !apart.is_empty() {
        return Ok(Drawn::Apart(apart));
    }
    if let Some(why) = unclear {
        return refused(why);
    }
    // Where `u` and `v` meet, each at its own end if it ends there: `t` the crossing's parameters,
    // `others` each side's at its other crossing.
    let joint = |u: &PatchSide, v: &PatchSide, t: [f64; 2], others: [f64; 2]| {
        let kept = |s: &PatchSide, t: f64, other: f64| {
            let e = if t < other {
                s.interval.min()
            } else {
                s.interval.max()
            };
            let near = s.curve.point(e).distance(s.curve.point(t)) <= zone;
            if near { e } else { t }
        };
        let ends = [kept(u, t[0], others[0]), kept(v, t[1], others[1])];
        if apart_at(u, v, ends) <= zone {
            ends
        } else {
            t
        }
    };
    let ([u0, u1], [v0, v1]) = (us, vs);
    let [[c00, c01], [c10, c11]] = at;
    let k00 = joint(u0, v0, c00, [c01[0], c10[1]]);
    let k01 = joint(u0, v1, c01, [c00[0], c11[1]]);
    let k10 = joint(u1, v0, c10, [c11[0], c00[1]]);
    let k11 = joint(u1, v1, c11, [c10[0], c01[1]]);
    let cut = |k: usize, s: &PatchSide, a: f64, b: f64| {
        if is_point(s, zone) {
            return Ok(s.clone());
        }
        match Extent1d::new(a.min(b), a.max(b)) {
            Some(over) if a != b => Ok(PatchSide::new(s.curve.clone(), over)),
            _ => refused(PatchRefusal::Order(k)),
        }
    };
    Ok(Drawn::Past(Cut {
        us: vec![cut(0, u0, k00[0], k01[0])?, cut(1, u1, k10[0], k11[0])?],
        vs: vec![cut(2, v0, k00[1], k10[1])?, cut(3, v1, k01[1], k11[1])?],
        owes: (!all).then_some(Basis::Sampled {
            owed: Owed::InnerMeetings,
        }),
    }))
}

fn refused<T>(why: PatchRefusal) -> Result<T, BridgeError> {
    Err(BridgeError::Patch(PatchError::Refused(why)))
}

/// A search's refusal, for curve `curve`.
pub(crate) fn failed(curve: usize, cause: CurveError, stop: &Stop) -> BridgeError {
    match (cause, stop.check()) {
        (CurveError::Exhausted(e), _) => BridgeError::Exhausted(e),
        (CurveError::Stopped, Err(e)) => BridgeError::Stopped(e),
        (cause, _) => BridgeError::Inner { curve, cause },
    }
}

/// In how many runs `u` and `v` are within the `zone` of each other.
fn crossed(
    u: &PatchSide,
    v: &PatchSide,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossed, CurveError> {
    if is_point(u, zone) {
        return Ok(match through(v, u, zone, budget, stop)? {
            Crossed::Once([t, s], all) => Crossed::Once([s, t], all),
            other => other,
        });
    }
    if is_point(v, zone) {
        return through(u, v, zone, budget, stop);
    }
    let met = u
        .curve
        .meetings(u.interval, &v.curve, v.interval, zone, budget, stop)?;
    Ok(match met.meets.as_slice() {
        [] => Crossed::Never,
        &[Meeting::Point { t, .. }] => {
            let t = nearest_from(u, v, t, budget, stop)?;
            Crossed::Once(t, met.proved && met.owed.is_none())
        }
        [_] => Crossed::Along,
        more => Crossed::Times(more.len()),
    })
}

/// How far apart `u` and `v` are at the parameters `t`.
fn apart_at(u: &PatchSide, v: &PatchSide, [a, b]: [f64; 2]) -> f64 {
    u.curve.point(a).distance(v.curve.point(b))
}

/// The most steps of a refinement ([`nearest_from`]).
const NEARER: u32 = 100;

/// The meeting `t` of `u` and `v` refined by damped Newton steps, each of which brings the two closer.
/// It is not shown to be the nearest place of their run.
/// [`Curve::meetings`] gives a meeting beside an end of a range as that end, up to its reach from
/// the crossing and on whichever curve it looks at first. Here the two sides count alike.
fn nearest_from(
    u: &PatchSide,
    v: &PatchSide,
    mut t: [f64; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[f64; 2], CurveError> {
    // a parameter that a step would take past its end stays there
    let held = |t: f64, e: Extent1d, g: f64| (t <= e.min() && g > 0.0) || (t >= e.max() && g < 0.0);
    let mut gap = apart_at(u, v, t);
    let mut damp = 0.0_f64;
    for _ in 0..NEARER {
        stop.check().map_err(|_| CurveError::Stopped)?;
        budget.charge(1).map_err(CurveError::Exhausted)?;
        let p = u.curve.jet::<1>(t[0], Approach::Above);
        let q = v.curve.jet::<1>(t[1], Approach::Above);
        let ([du], [dv]) = (p.d, q.d);
        let w = p.point - q.point;
        let (gu, gv) = (du.dot(w), -dv.dot(w));
        let (uu, vv) = (du.dot(du) * (1.0 + damp), dv.dot(dv) * (1.0 + damp));
        let uv = -du.dot(dv);
        let step = match (held(t[0], u.interval, gu), held(t[1], v.interval, gv)) {
            (true, true) => break,
            (true, false) => [0.0, gv / vv],
            (false, true) => [gu / uu, 0.0],
            (false, false) => {
                let det = uu * vv - uv * uv;
                [(vv * gu - uv * gv) / det, (uu * gv - uv * gu) / det]
            }
        };
        let to = [
            u.interval.clamp_value(t[0] - step[0]),
            v.interval.clamp_value(t[1] - step[1]),
        ];
        let nearer = apart_at(u, v, to);
        if to.iter().all(|t| t.is_finite()) && nearer < gap {
            (t, gap) = (to, nearer);
            damp = if damp < 1e-11 { 0.0 } else { damp * 0.1 };
        } else if damp > 1e6 || to == t {
            break;
        } else {
            damp = (damp * 10.0).max(1e-6);
        }
    }
    Ok(t)
}

/// How often `c` runs through the side `apex` that is one point: once at its nearest, and again
/// where it comes back within the `zone` after it was two zones away.
fn through(
    c: &PatchSide,
    apex: &PatchSide,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossed, CurveError> {
    let p = apex.curve.point(apex.interval.min());
    let mut near = |over: Extent1d| {
        stop.check().map_err(|_| CurveError::Stopped)?;
        budget.charge(1).map_err(CurveError::Exhausted)?;
        let found = c.curve.invert_within(p, Some(&over), budget, stop)?;
        let foot = c.curve.foot_within_metered(&over, p, found, budget, stop)?;
        Ok::<_, CurveError>((foot.distance <= zone).then_some(foot.at))
    };
    let (lo, hi) = (c.interval.min(), c.interval.max());
    let Some(at) = near(c.interval)? else {
        return Ok(Crossed::Never);
    };
    let mut count = 1;
    for end in [lo, hi] {
        // where it has left the point, on the way to this end
        let away = (0..=40)
            .rev()
            .map(|k| at + (end - at) * fmath::powi(0.5, k))
            .find(|&t| c.curve.point(t).distance(p) > 2.0 * zone);
        let Some(rest) = away.and_then(|t| Extent1d::new(t.min(end), t.max(end))) else {
            continue;
        };
        if near(rest)?.is_some() {
            count += 1;
        }
    }
    Ok(if count == 1 {
        // a line and an arc short of a turn run through a point once; another curve could go away
        // and come back between two of the places looked at
        let once = match &c.curve {
            Curve::Line(_) => true,
            Curve::Circle(_) | Curve::Ellipse(_) => hi - lo < core::f64::consts::TAU,
            _ => false,
        };
        Crossed::Once([at, apex.interval.min()], once)
    } else {
        Crossed::Times(count)
    })
}

/// The places a side is looked at from for how near another comes ([`nearest_apart`]).
const LOOKS: u32 = 8;

/// The steps from one side to the other and back that follow each.
const STEPS: u32 = 16;

/// How near `u` and `v` are found to come: the least distance between points of them met going
/// from one to its nearest on the other and back, from places along `u` and from the ends of
/// `v`. It is the distance of two of their points, so an upper bound of how near they come, and
/// no more than that: they may come much nearer where the search did not go.
pub(crate) fn nearest_apart(
    u: &PatchSide,
    v: &PatchSide,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, CurveError> {
    let mut on = |s: &PatchSide, p: Point3| {
        stop.check().map_err(|_| CurveError::Stopped)?;
        budget.charge(1).map_err(CurveError::Exhausted)?;
        let found = s.curve.invert_within(p, Some(&s.interval), budget, stop)?;
        let foot = s
            .curve
            .foot_within_metered(&s.interval, p, found, budget, stop)?;
        Ok::<_, CurveError>((foot.point, foot.distance))
    };
    let (lo, hi) = (u.interval.min(), u.interval.max());
    let mut starts: Vec<Point3> = (0..=LOOKS)
        .map(|k| {
            u.curve
                .point(lo + (hi - lo) * f64::from(k) / f64::from(LOOKS))
        })
        .collect();
    for t in [v.interval.min(), v.interval.max()] {
        starts.push(on(u, v.curve.point(t))?.0);
    }
    let mut least = f64::INFINITY;
    for mut p in starts {
        let mut before = f64::INFINITY;
        for _ in 0..STEPS {
            let (q, _) = on(v, p)?;
            let (next, gap) = on(u, q)?;
            least = least.min(gap);
            if gap >= before {
                break;
            }
            (p, before) = (next, gap);
        }
    }
    Ok(least)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Line;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::*;

    const ZONE: f64 = 1e-5;

    /// The side from `a` along `d` for 10, from 1 before it.
    fn side(a: [f64; 3], d: Vec3) -> PatchSide {
        let line = Line::new(Point3::from_array(a), d).unwrap();
        PatchSide::new(Curve::Line(line), Extent1d::new(-1.0, 9.0).unwrap())
    }

    /// A stop that comes when some of the four pairs are searched ends the search of the next one
    /// and is told as a stop; no pair is asked after it.
    #[test]
    fn a_stop_between_the_pairs_ends_the_search() {
        let us = [side([0.0; 3], Vec3::X), side([0.0, 8.0, 0.0], Vec3::X)];
        let vs = [side([0.0; 3], Vec3::Y), side([8.0, 0.0, 0.0], Vec3::Y)];
        for last in 0..5 {
            let (stop, mut asked) = (Stop::new(), 0);
            let mut budget = Budget::unlimited();
            let got = cut_by(
                us.each_ref(),
                vs.each_ref(),
                ZONE,
                &mut budget,
                &stop,
                |u, v, zone, budget, stop| {
                    if asked == last {
                        stop.set();
                    }
                    asked += 1;
                    crossed(u, v, zone, budget, stop)
                },
            );
            if last == 4 {
                assert!(matches!(got, Ok(Drawn::Past(_))));
                continue;
            }
            assert!(matches!(got, Err(BridgeError::Stopped(_))), "{last}");
            assert_eq!(asked, last + 1, "asked on after the stop");
        }
    }

    /// A stop that comes while one pair is searched: a wave of many spans that goes back and forth
    /// through a line, which takes far longer than the stop.
    #[test]
    fn a_stop_within_a_pair_ends_its_search() {
        let n = 6000_u32;
        let at = |k: u32| f64::from(k) * 10.0 / f64::from(n) - 1.0;
        let points: Vec<[f64; 3]> = (0..=n)
            .map(|k| [at(k), f64::from(k % 2) - 0.4, 0.0])
            .collect();
        let mut knots = vec![-1.0];
        knots.extend((0..=n).map(at));
        knots.push(9.0);
        let wave = NurbsCurve::<3>::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let over = wave.domain();
        let wave = PatchSide::new(Curve::Nurbs(Arc::new(wave)), over);
        let line = side([0.0; 3], Vec3::X);
        let (stop, mut budget) = (Stop::new(), Budget::unlimited());
        let got = std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(core::time::Duration::from_millis(20));
                stop.set();
            });
            crossed(&wave, &line, ZONE, &mut budget, &stop)
        });
        assert!(matches!(got, Err(CurveError::Stopped)));
        assert!(budget.charged() > 0, "stopped before the search began");
    }
}
