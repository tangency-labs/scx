// Written for solidcorex. Apache-2.0.
//! A round along the edges of a rib's ridge where the ridge steepens twice and the rib's side leans.
//!
//! The angle between ridge and side then differs from one stretch to the next, so two rounds that meet
//! have no mirror plane, and each runs on past the other's wall to the plane the two cross in. The
//! slighter the turn, the farther that is.
//!
//! **Truth.** Cut the rib by planes parallel to its side, at the distance `s` from it. The ridge is a
//! line for each stretch there, and each round lowers its own by `d(s) = (r + a (r - s) - g q(s)) / b`,
//! with `(., b, a)` the ridge's normal along the cut's upright and across the cuts, `g^2 = 1 - a^2` and
//! `q(s) = sqrt(r^2 - (r - s)^2)`. The ridge is hollow, so the part lies under any one of the lines, and
//! what is taken is the area between the highest of the lines before and after, over the rib's foot.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::Size;
use scx_brep::Brep;
use scx_num::fmath;

use scx_surface::blend::Section;

use crate::sc::{
    Chamfer, blended, cut, edges_at, extrude_in, frame, mm, polygon, round, sound, vol,
};

/// The round's radius, the rib's half length, its height at the first joint and its far side.
const R: f64 = 3.0;
const HALF: f64 = 16.0;
const HIGH: f64 = 11.0;
const FAR: f64 = 12.0;
/// The side's plane is `y = LEAN z`.
const LEAN: f64 = 0.03;

/// A ridge: a line for each stretch, `[c, m]` for `z = c + m x`, steeper and steeper.
type Ridge = Vec<[f64; 2]>;

/// How high the ridge stands at `x`.
fn top(ridge: &[[f64; 2]], x: f64) -> f64 {
    ridge
        .iter()
        .map(|l| l[0] + l[1] * x)
        .fold(f64::MIN, f64::max)
}

/// Where the ridge's stretches meet.
fn joints(ridge: &[[f64; 2]]) -> Vec<f64> {
    let meet = |w: &[[f64; 2]]| (w[0][0] - w[1][0]) / (w[1][1] - w[0][1]);
    ridge.windows(2).map(meet).collect()
}

/// The rib under `ridge`, its side's plane `y = lean z`.
fn rib(ridge: &[[f64; 2]], lean: f64) -> Brep {
    let upright = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let mut outline = vec![[-HALF, 0.0], [HALF, 0.0], [HALF, top(ridge, HALF)]];
    outline.extend(joints(ridge).iter().rev().map(|x| [*x, top(ridge, *x)]));
    outline.push([-HALF, top(ridge, -HALF)]);
    let whole = extrude_in(&upright, polygon(&outline), vec![], -FAR, 1.0);
    let square = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let off = [
        [-3.0, -5.0],
        [-5.0 * lean, -5.0],
        [40.0 * lean, 40.0],
        [-3.0, 40.0],
    ];
    cut(
        &whole,
        &extrude_in(&square, polygon(&off), vec![], -HALF - 1.0, HALF + 1.0),
    )
}

/// The middle of each edge between the ridge and the side.
fn middles(ridge: &[[f64; 2]], lean: f64) -> Vec<[f64; 3]> {
    let mut corners = vec![-HALF];
    corners.extend(joints(ridge));
    corners.push(HALF);
    let middle = |w: &[f64]| {
        let x = 0.5 * (w[0] + w[1]);
        [x, lean * top(ridge, x), top(ridge, x)]
    };
    corners.windows(2).map(middle).collect()
}

/// The area between the highest of the lines `was` and that of `now`, neither under `foot`.
fn between(was: &[[f64; 2]], now: &[[f64; 2]], foot: f64) -> f64 {
    let lines: Vec<_> = was
        .iter()
        .chain(now)
        .copied()
        .chain([[foot, 0.0]])
        .collect();
    let mut stops = vec![-HALF, HALF];
    for (i, p) in lines.iter().enumerate() {
        for q in &lines[..i] {
            let x = (q[0] - p[0]) / (p[1] - q[1]);
            if x > -HALF && x < HALF {
                stops.push(x);
            }
        }
    }
    stops.sort_by(f64::total_cmp);
    let high = |x: f64| top(was, x).max(foot) - top(now, x).max(foot);
    let part = |w: &[f64]| 0.5 * (high(w[0]) + high(w[1])) * (w[1] - w[0]);
    stops.windows(2).map(part).sum()
}

/// What the rounds take.
fn by_hand(ridge: &[[f64; 2]]) -> f64 {
    let c = 1.0 / fmath::hypot(LEAN, 1.0);
    // each ridge's normal: along the cut's upright, across the cuts, and `g`
    let part = |m: &[f64; 2]| {
        let l = fmath::hypot(m[1], 1.0);
        let a = -LEAN * c / l;
        (c / l, a, (1.0 - a * a).sqrt())
    };
    let parts: Vec<_> = ridge.iter().map(part).collect();
    let taken = |t: f64| {
        let s = R * (1.0 - fmath::cos(t));
        let was: Ridge = ridge
            .iter()
            .map(|l| [(l[0] + s * LEAN * c) / c, l[1] / c])
            .collect();
        let mut now = was.clone();
        for (line, &(b, a, g)) in now.iter_mut().zip(&parts) {
            // past its rail on the ridge a round takes nothing
            if s < R * (1.0 + a) {
                line[0] -= (R + a * (R - s) - g * R * fmath::sin(t)) / b;
            }
        }
        between(&was, &now, s * LEAN) * R * fmath::sin(t)
    };
    let mut ends = vec![0.0];
    ends.extend(parts.iter().map(|(_, a, _)| fmath::acos(-a)));
    ends.sort_by(f64::total_cmp);
    // Simpson's rule up to each round's rail
    let n = 4000_i32;
    let over = |from: f64, to: f64| {
        let h = (to - from) / f64::from(n);
        let at = |i: i32| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            // just inside, where the round that ends there still takes its own
            let t = (from + h * f64::from(i)).clamp(from + 1e-13, to - 1e-13);
            w * taken(t)
        };
        (0..=n).map(at).sum::<f64>() * h / 3.0
    };
    ends.windows(2).map(|w| over(w[0], w[1])).sum()
}

/// Two turns, the second a slight one: each round ends at its own two joints.
#[test]
fn a_ridge_that_steepens_twice_is_rounded() {
    // the second joint is at `x = 6`
    let ridge = vec![[HIGH, 0.5], [HIGH, 0.95], [HIGH - 0.015 * 6.0, 0.965]];
    let body = rib(&ridge, LEAN);
    let by = by_hand(&ridge);
    let done = round(&body, &edges_at(&body, &middles(&ridge, LEAN)), R);
    let done = done.unwrap_or_else(|e| panic!("by hand {by}: {e:?}"));
    sound("rounded", &done);
    let off = vol(&body) - vol(&done) - by;
    assert!(off.abs() < 1e-7, "by hand {by}: off {off:e}");
}

/// What chamfers take that go `down` the side and `back` along the ridge. A chamfer lowers its
/// stretch's line by `down` square to it at the side, by nothing at its foot on the ridge, and
/// evenly between; what is between two feet is a square in `s`, which Simpson's rule has exactly but
/// where lines cross.
fn by_hand_chamfered(ridge: &[[f64; 2]], lean: f64, [down, back]: [f64; 2]) -> f64 {
    let c = 1.0 / fmath::hypot(lean, 1.0);
    let part = |m: &[f64; 2]| {
        let a = lean * c / fmath::hypot(m[1], 1.0);
        let foot = back * (1.0 - a * a).sqrt();
        (foot, down * fmath::hypot(1.0, m[1] / c))
    };
    let parts: Vec<_> = ridge.iter().map(part).collect();
    let taken = |s: f64| {
        let was: Ridge = (ridge.iter())
            .map(|l| [(l[0] + s * lean * c) / c, l[1] / c])
            .collect();
        let mut now = was.clone();
        for (line, &(foot, drop)) in now.iter_mut().zip(&parts) {
            line[0] -= drop * (1.0 - s / foot).max(0.0);
        }
        between(&was, &now, s * lean)
    };
    let far = parts.iter().map(|p| p.0).fold(0.0, f64::max);
    let n = 20_000_i32;
    let h = far / f64::from(n);
    let strip = |i: i32| {
        let s = h * f64::from(i);
        (taken(s) + 4.0 * taken(s + 0.5 * h) + taken(s + h)) * h / 6.0
    };
    (0..n).map(strip).sum()
}

/// Two turns half a millimetre apart, the second a slight one, chamfered evenly and unevenly.
#[test]
fn a_ridge_that_steepens_twice_is_chamfered() {
    let lean = 0.3;
    let ridge = vec![[HIGH, 0.5], [HIGH, 0.95], [HIGH - 0.005 * 0.5, 0.955]];
    let body = rib(&ridge, lean);
    let edges = edges_at(&body, &middles(&ridge, lean));
    let of =
        |e: scx_brep::EdgeId| -> Vec<_> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let side = (of(edges[0]).into_iter())
        .find(|f| edges.iter().all(|e| of(*e).contains(f)))
        .unwrap();
    for [down, back] in [[2.0, 2.0], [2.0, 3.0], [1.5, 3.0]] {
        let size = Chamfer::Distances {
            first: mm(down),
            second: mm(back),
            along: side,
        };
        let by = by_hand_chamfered(&ridge, lean, [down, back]);
        let done = blended(&body, &edges, Size::Chamfer(size), Section::Chord)
            .unwrap_or_else(|e| panic!("{down} {back}, by hand {by}: {e:?}"));
        sound("chamfered", &done);
        let off = vol(&body) - vol(&done) - by;
        assert!(off.abs() < 1e-6, "{down} {back}, by hand {by}: off {off:e}");
    }
}
