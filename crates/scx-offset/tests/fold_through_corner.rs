// Written for solidcorex. Apache-2.0.
//! A face moved beside an inside corner that a fold of the roof runs straight through (solidcraft#44375): five
//! faces meet there, two of them pieces of one plane. Offset Face refused it.
//!
//! **The part.** An L, 40 x 20 with 20 x 20 more below its right half, so that the walls y = 0 and x = 20 meet at
//! (20, 0). Its roof lies at 60 where x + y <= 20, in two pieces
//! that touch at the corner alone and are moved together, and at `60 - s (x + y - 20)` past that: a ridge for `s > 0`, a
//! valley for `s < 0`. The same part as a hole in a block.
//!
//! **Truth.** By hand: the plan's area times the flat roof's height, less `s` times the integral of
//! `x + y - 20` over what of the plan lies past the fold ([`Shape::volume`]). A wall that moves takes the plan's side
//! along. A roof that rises by `h` moves the fold by `h / s`, back for the flat one and on for the sloping one.
//!
//! **Beside the corner.** The fold also passes it by a zone, and by a hair less and more, on either side: no way of
//! rounding may choose between two bodies. And as a control it runs through an outside corner, where four faces meet.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_local::{LocalError, LocalRefusal, MoveRefusal, PastEnd};
use scx_num::Proofs;
use scx_num::budget::Stop;
use scx_num::fmath::hypot;
use scx_offset::{Join, OffsetError, OffsetUnsupported, offset_faces, offset_faces_with};

use crate::sc_b12::{
    block, cut, extrude_in, extrude_xy, face_at, frame, mm, polygon, rel, sound, vol, with_cx,
};

/// A plan under a folded roof: `high` where `way . (x, y) <= fold`, and lower by `s` for each unit past that.
#[derive(Debug, Clone)]
struct Shape {
    plan: Vec<[f64; 2]>,
    way: [f64; 2],
    high: f64,
    fold: f64,
    s: f64,
    /// Whether [`RAMP`] stands against the wall x = 0.
    ramp: bool,
}

/// Where the block with the ramp stands along y. It is 20 deep, and its top goes up by 0.5 along y, through the height
/// of the flat roof in the middle: there that roof, the ramp and two pieces of the wall x = 0 meet.
const RAMP: [f64; 2] = [3.0, 13.0];

/// The L, its fold past the inside corner by `past`.
fn ell(s: f64, past: f64) -> Shape {
    Shape {
        plan: vec![
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, -20.0],
            [40.0, -20.0],
            [40.0, 20.0],
            [0.0, 20.0],
        ],
        way: [1.0, 1.0],
        high: 60.0,
        fold: 20.0 + past * 2.0_f64.sqrt(),
        s,
        ramp: false,
    }
}

impl Shape {
    /// How far `p` lies past the fold.
    fn past(&self, p: [f64; 2]) -> f64 {
        self.way[0] * p[0] + self.way[1] * p[1] - self.fold
    }

    fn volume(&self) -> f64 {
        let next = |of: &[[f64; 2]], i: usize| of[(i + 1) % of.len()];
        // what of the plan lies past the fold (one piece, or two that the fold's line joins)
        let mut low = Vec::new();
        for (i, &p) in self.plan.iter().enumerate() {
            let q = next(&self.plan, i);
            let (a, b) = (self.past(p), self.past(q));
            if a >= 0.0 {
                low.push(p);
            }
            if a * b < 0.0 {
                let t = a / (a - b);
                low.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
            }
        }
        // by triangles from the first corner: area, and area times the mean of `f`
        let sum = |of: &[[f64; 2]], f: &dyn Fn([f64; 2]) -> f64| -> f64 {
            (1..of.len().saturating_sub(1))
                .map(|i| {
                    let (a, b, c) = (of[0], of[i], of[i + 1]);
                    let twice = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
                    twice / 2.0 * (f(a) + f(b) + f(c)) / 3.0
                })
                .sum()
        };
        let ramp = if self.ramp { 20.0 * 10.0 * 60.0 } else { 0.0 };
        ramp + self.high * sum(&self.plan, &|_| 1.0) - self.s * sum(&low, &|p| self.past(p))
    }

    fn body(&self) -> Brep {
        let long = hypot(self.way[0], self.way[1]);
        let [x, y] = self.way.map(|w| w / long);
        let fall = |far: f64| self.high - self.s * long * far;
        let air = [
            [-90.0, self.high],
            [0.0, self.high],
            [90.0, fall(90.0)],
            [90.0, 250.0],
            [-90.0, 250.0],
        ];
        let at = self.fold / long;
        let f = frame([at * x, at * y, 0.0], [y, -x, 0.0], [x, y, 0.0]);
        let air = extrude_in(&f, polygon(&air), Vec::new(), -120.0, 120.0);
        let one = cut(&extrude_xy(polygon(&self.plan), 0.0, 160.0), &air);
        if !self.ramp {
            return one;
        }
        // as (y, z), along x
        let [y0, y1] = RAMP;
        let side = [[y0, 0.0], [y1, 0.0], [y1, 62.5], [y0, 57.5]];
        let on = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let ramp = extrude_in(&on, polygon(&side), Vec::new(), -20.0, 0.0);
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let both = boolean(&one, &ramp, BooleanOp::Union, &mut cx);
        both.unwrap().body
    }

    /// With the corners `on` moved by `by`.
    fn plan_moved(&self, on: [usize; 2], by: [f64; 2]) -> Self {
        let mut it = self.clone();
        for i in on {
            it.plan[i] = [it.plan[i][0] + by[0], it.plan[i][1] + by[1]];
        }
        it
    }

    /// With the flat roof `h` higher, or the sloping one.
    fn roof_up(&self, h: f64, flat: bool) -> Self {
        let mut it = self.clone();
        if flat {
            it.high += h;
            it.fold -= h / self.s;
        } else {
            it.fold += h / self.s;
        }
        it
    }
}

/// What a move is to come to.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Due {
    Right,
    /// Stopping at the neighbour's end and cutting through give two bodies, and which one is a choice (#3737). Refused:
    /// the flat roof raised at a valley, a wall moved past a valley, a wall moved out past a ridge.
    Open,
    /// The sloping one: the same in the pocket. On the body it cuts through, by a route of its own.
    OpenInPocket,
    /// Right, or refused: the fold passes the corner within the zone, and what is left there is neither kept nor
    /// dropped.
    Owed,
    /// The same, in the pocket alone.
    OwedInPocket,
}

impl Due {
    /// Whether the move may be refused, and whether it has to be.
    fn refused(self, pocket: bool) -> (bool, bool) {
        match self {
            Self::Right => (false, false),
            Self::Open => (true, true),
            Self::OpenInPocket => (pocket, pocket),
            Self::Owed => (true, false),
            Self::OwedInPocket => (pocket, false),
        }
    }
}

/// Points on the faces to move, how far, the shape they make, and whether it is made.
type Case = (&'static str, Vec<[f64; 3]>, f64, Shape, Due);

/// `it` and the same as a hole in a block, each of `cases` moved both ways: right, on a clean body.
/// `bar` is how much of the volume may be missing. Gives what is not.
fn wrong(told: &str, it: &Shape, cases: &[Case], bar: f64) -> Vec<String> {
    let both = both(told, it, bar);
    let mut wrong = Vec::new();
    for (what, at, by, then, due) in cases {
        let asks: Vec<_> = at.iter().map(|&p| (p, *by)).collect();
        let more = then.volume() - it.volume();
        let told = format!("{told}, {what} by {by}");
        wrong.extend(tried(&told, &both, &asks, more, *due, bar));
        // Over a ridge nothing is left past an end, so to stop there is the same: the two pieces of the flat roof take the whole strip.
        if it.s > 0.0 {
            let due = (more, *due, bar);
            wrong.extend(tried_as(PastEnd::Stop, &told, &both, &asks, due));
        }
    }
    wrong
}

/// `it`, and the same as a hole in a block.
fn both(told: &str, it: &Shape, bar: f64) -> [Brep; 2] {
    let one = it.body();
    let was = it.volume();
    assert!(rel(vol(&one), was) < bar, "{told}: {} for {was}", vol(&one));
    let hole = cut(&block([-30.0, -50.0, -30.0], [100.0, 100.0, 210.0]), &one);
    [one, hole]
}

/// The faces at the points of `asks` moved in one go, each by its distance, on the body and on the hole, as before there was a
/// choice past an end: what is not as `due` says. The shape gets `more` larger.
fn tried(
    told: &str,
    both: &[Brep; 2],
    asks: &[([f64; 3], f64)],
    more: f64,
    due: Due,
    bar: f64,
) -> Vec<String> {
    tried_as(PastEnd::AsBefore, told, both, asks, (more, due, bar))
}

/// The same with the choice `past`.
fn tried_as(
    past: PastEnd,
    told: &str,
    [one, hole]: &[Brep; 2],
    asks: &[([f64; 3], f64)],
    (more, due, bar): (f64, Due, f64),
) -> Vec<String> {
    let mut wrong = Vec::new();
    for (b, sign) in [(one, 1.0), (hole, -1.0)] {
        // the flat roof is one face where the fold passes the corner on the far side
        let faces: BTreeMap<_, _> = asks.iter().map(|&(p, by)| (face_at(b, p), by)).collect();
        let asks: Vec<_> = faces
            .into_iter()
            .map(|(f, by)| (f, mm(sign * by)))
            .collect();
        let want = vol(b) + sign * more;
        let (may, must) = due.refused(sign < 0.0);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let told = format!("{told}, {sign} {proofs:?}");
            match offset_faces_with(b, &asks, Join::Extend, past, &mut cx) {
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })) if may => {
                }
                Ok(m) if must => {
                    wrong.push(format!("{told}: {} and not refused", vol(&m.body)));
                }
                Err(e) => wrong.push(format!("{told}: {e:?}")),
                Ok(m) => {
                    if rel(vol(&m.body), want) > bar {
                        wrong.push(format!("{told}: {} for {want}", vol(&m.body)));
                    }
                    sound(&told, &m.body);
                }
            }
        }
    }
    wrong
}

fn none(wrong: &[String]) {
    let n = wrong.len();
    assert!(wrong.is_empty(), "{n} wrong\n{}", wrong.join("\n"));
}

const STEPS: [f64; 6] = [-3.0, -1.5, -0.2, 0.2, 1.5, 3.0];

/// The walls and the roofs of `it`, an [`ell`], moved: what is not right. `zone` is how much of the resolution the
/// fold passes the corner by, where it is within it and not zero.
fn check(told: &str, it: &Shape, by: &[f64], bar: f64, zone: Option<f64>) -> Vec<String> {
    let tilt = (1.0 + 2.0 * it.s * it.s).sqrt();
    let mut cases: Vec<Case> = Vec::new();
    for &by in by {
        let flat = vec![[5.0, 5.0, 60.0], [30.0, -15.0, 60.0]];
        let slope = vec![[35.0, 5.0, 60.0 - it.s * it.past([35.0, 5.0])]];
        let low = it.plan_moved([0, 1], [0.0, -by]);
        let left = it.plan_moved([1, 2], [-by, 0.0]);
        let up = by > 0.0;
        let (walls, flats, slopes) = match (it.s < 0.0, zone) {
            (true, _) if up => (Due::Right, Due::Open, Due::OpenInPocket),
            (true, _) => (Due::Open, Due::Right, Due::Right),
            (false, Some(k)) if up && k > 0.9 => (Due::Owed, Due::Right, Due::OwedInPocket),
            (false, Some(k)) if k > 0.9 => (Due::Owed, Due::Right, Due::Right),
            (false, Some(_)) if up => (Due::Right, Due::Right, Due::OwedInPocket),
            _ => (Due::Right, Due::Right, Due::Right),
        };
        cases.push(("wall y = 0", vec![[10.0, 0.0, 30.0]], by, low, walls));
        cases.push(("wall x = 20", vec![[20.0, -10.0, 30.0]], by, left, walls));
        // (the valley's roofs beside the corner are another matter: #3183, #3682)
        if it.s > 0.0 || zone.is_none() {
            cases.push(("flat roof", flat, by, it.roof_up(by, true), flats));
            cases.push((
                "sloping roof",
                slope,
                by,
                it.roof_up(by * tilt, false),
                slopes,
            ));
        }
    }
    wrong(told, it, &cases, bar)
}

#[test]
fn a_face_beside_a_ridge_through_an_inside_corner_moves() {
    none(&check("ridge", &ell(0.5, 0.0), &STEPS, 1e-9, None));
}

#[test]
fn a_face_beside_a_valley_through_an_inside_corner_moves() {
    none(&check("valley", &ell(-0.5, 0.0), &STEPS, 1e-9, None));
}

/// A wall moved out, and the flat roof raised with it so that a ridge comes back past where the corner was: the wall's
/// new strip could run on at the flat roof's height or fall with the sloping one (#3737), so it is refused. That is so
/// wherever the corner comes to: at a slope of 0.5 the ridge comes back past it too, at 1.4 it doesn't. Moved in and
/// lowered, the wall gives nothing new.
#[test]
fn a_wall_and_the_roof_moved_past_a_ridge_together() {
    // the ridge comes back by 1.5 / s, the corner by 1.5
    for s in [0.5, 1.4] {
        let it = ell(s, 0.0);
        let roof = [[5.0, 5.0, 60.0], [30.0, -15.0, 60.0]];
        let mut cases: Vec<Case> = Vec::new();
        for (by, due) in [(1.5, Due::Open), (-1.5, Due::Right)] {
            let up = it.roof_up(by, true);
            for (what, wall, then) in [
                (
                    "wall y = 0",
                    [10.0, 0.0, 30.0],
                    up.plan_moved([0, 1], [0.0, -by]),
                ),
                (
                    "wall x = 20",
                    [20.0, -10.0, 30.0],
                    up.plan_moved([1, 2], [-by, 0.0]),
                ),
            ] {
                cases.push((what, vec![wall, roof[0], roof[1]], by, then, due));
            }
        }
        none(&wrong(&format!("with the roof {s}"), &it, &cases, 1e-9));
    }
}

/// A wall moved out and the flat roof lowered with it at a valley, which comes back by 1 or 3 past where the corner
/// was, and the corner by 1.5: refused, whether the corner ends before the valley or past it.
#[test]
fn a_wall_moved_out_and_the_roof_lowered_past_a_valley_is_refused() {
    let it = ell(-0.5, 0.0);
    let bodies = both("valley", &it, 1e-9);
    for down in [-0.5, -1.5] {
        let roof = [([5.0, 5.0, 60.0], down), ([30.0, -15.0, 60.0], down)];
        for wall in [[10.0, 0.0, 30.0], [20.0, -10.0, 30.0]] {
            let asks = [(wall, 1.5), roof[0], roof[1]];
            let told = format!("{wall:?} out, roof by {down}");
            none(&tried(&told, &bodies, &asks, 0.0, Due::Open, 1e-9));
        }
    }
}

/// One wall moved in by 5 and the other out by 1, the roof at rest: the corner goes over the fold, and what is new lies
/// before it. At a ridge that is one body; at a valley what the first wall leaves is a choice.
#[test]
fn one_wall_moved_in_and_the_other_out() {
    for (s, due) in [(0.5, Due::Right), (-0.5, Due::Open)] {
        let it = ell(s, 0.0);
        let bodies = both("walls", &it, 1e-9);
        for (low, left) in [(-5.0, 1.0), (1.0, -5.0)] {
            let then = it
                .plan_moved([0, 1], [0.0, -low])
                .plan_moved([1, 2], [-left, 0.0]);
            let asks = [([10.0, 0.0, 30.0], low), ([20.0, -10.0, 30.0], left)];
            let told = format!("walls {s} by {low} and {left}");
            let more = then.volume() - it.volume();
            none(&tried(&told, &bodies, &asks, more, due, 1e-9));
        }
    }
}

/// The L under a roof that falls by `s` past the fold through the corner and by `t` more past a second one, at
/// x + y = 22: the shape under the first fold alone, the body, and the same as a hole in a block.
fn two_folds(s: f64, t: f64) -> (Shape, [Brep; 2]) {
    let (long, it) = (2.0_f64.sqrt(), ell(s, 0.0));
    let knee = (SECOND - it.fold) / long;
    let at = |d: f64| it.high - long * (s * d + t * (d - knee).max(0.0));
    let air = [
        [-90.0, 60.0],
        [0.0, 60.0],
        [knee, at(knee)],
        [90.0, at(90.0)],
        [90.0, 350.0],
        [-90.0, 350.0],
    ];
    let f = frame(
        [10.0, 10.0, 0.0],
        [1.0 / long, -1.0 / long, 0.0],
        [1.0 / long, 1.0 / long, 0.0],
    );
    let air = extrude_in(&f, polygon(&air), Vec::new(), -120.0, 120.0);
    let one = cut(&extrude_xy(polygon(&it.plan), 0.0, 160.0), &air);
    let volume = under_two(&it, t);
    assert!(
        rel(vol(&one), volume) < 1e-9,
        "{s} {t}: {} for {volume}",
        vol(&one)
    );
    let hole = cut(&block([-30.0, -50.0, -30.0], [100.0, 100.0, 210.0]), &one);
    (it, [one, hole])
}

/// Where the second fold of [`two_folds`] lies: x + y.
const SECOND: f64 = 22.0;

/// The volume of `p` where its roof falls by `t` more past the second fold.
fn under_two(p: &Shape, t: f64) -> f64 {
    let more = Shape {
        high: 0.0,
        fold: SECOND,
        s: t,
        ..p.clone()
    };
    p.volume() + more.volume()
}

/// Each of the two walls of [`two_folds`] moved in by each of `by`, on the body and as a pocket: what is not as due.
/// Past a valley what rises beyond is a choice (#3737), so there it is to be refused.
fn past_two(s: f64, t: f64, by: &[f64]) -> Vec<String> {
    let (it, bodies) = two_folds(s, t);
    let mut wrong = Vec::new();
    for &by in by {
        let due = if t < 0.0 && by > 2.0 {
            Due::Open
        } else {
            Due::Right
        };
        for (wall, then) in [
            ([10.0, 0.0, 30.0], it.plan_moved([0, 1], [0.0, by])),
            ([20.0, -10.0, 30.0], it.plan_moved([1, 2], [by, 0.0])),
        ] {
            let told = format!("folds {s} and {t}, {wall:?} in by {by}");
            let more = under_two(&then, t) - under_two(&it, t);
            wrong.extend(tried(&told, &bodies, &[(wall, -by)], more, due, 1e-9));
        }
    }
    wrong
}

/// A ridge through the corner and a second fold past it. A wall moved in by 1 stays before that one, by 2 the corner
/// ends on it and doesn't pass it, by 3 and by 5 the corner goes past both. Past a second ridge it is one body; past a
/// valley it was built with what rises beyond left standing.
#[test]
fn a_wall_moved_in_past_a_second_fold() {
    let mut bad = Vec::new();
    for (s, t) in [(0.5, 0.4), (0.2, 0.6), (0.5, -0.3)] {
        bad.extend(past_two(s, t, &[1.0, 2.0, 3.0, 5.0]));
    }
    none(&bad);
}

/// The first fold so shallow that a corner millimetres past it lies less than the resolution under the plane before it.
/// It has come to the second fold all the same: past a valley there the move is refused, where it was built with a
/// corner on the first slope's plane run on, clean and 0.05 too much at 3. Shallow ridges and shallow valleys, and as
/// controls the same with a ridge second, with nothing second, and stopping before the second.
#[test]
fn a_shallow_first_fold_hides_no_valley_behind_it() {
    let mut bad = Vec::new();
    for (s, t, by) in [
        (4e-6, -0.3, &[2.0, 2.5, 3.0, 5.0][..]),
        (3e-6, -0.3, &[1.0, 2.0, 2.5, 3.0, 5.0]),
        (2e-6, -0.3, &[2.0, 3.0, 5.0]),
        (1e-7, -0.3, &[2.0, 3.0]),
        (-3e-6, -0.3, &[2.0, 3.0]),
        (3e-6, 0.2, &[2.0, 3.0, 5.0]),
        (2e-6, 0.2, &[3.0, 5.0]),
        (-3e-6, 0.2, &[2.0, 3.0]),
    ] {
        bad.extend(past_two(s, t, by));
    }
    for s in [4e-6, 3e-6, 2e-6] {
        let it = ell(s, 0.0);
        let mut cases: Vec<Case> = Vec::new();
        for by in [-2.0, -3.0, -5.0] {
            let (low, left) = (
                it.plan_moved([0, 1], [0.0, -by]),
                it.plan_moved([1, 2], [-by, 0.0]),
            );
            cases.push(("wall y = 0", vec![[10.0, 0.0, 30.0]], by, low, Due::Right));
            cases.push((
                "wall x = 20",
                vec![[20.0, -10.0, 30.0]],
                by,
                left,
                Due::Right,
            ));
        }
        bad.extend(wrong(&format!("fold {s} alone"), &it, &cases, 1e-9));
    }
    none(&bad);
}

/// The fold through the corner ends at (24, -4), where a third roof begins that falls along x. The walls' corner runs
/// along the fold, on it and half the resolution to either side. By 3 it stays before that end. By 5 it goes past it,
/// which is right or refused, and the same for all three.
#[test]
fn the_walls_corner_moved_past_the_end_of_the_fold() {
    let mut bad = Vec::new();
    for s in [0.5, 3e-6] {
        let it = ell(s, 0.0);
        let falling = over([-0.4, 0.0, 69.6]);
        let one = cut(&it.body(), &falling);
        let hole = cut(&block([-30.0, -50.0, -30.0], [100.0, 100.0, 210.0]), &one);
        let bodies = [one, hole];
        for by in [3.0, 5.0] {
            let mut made = Vec::new();
            for off in [0.0, 5e-6, -5e-6] {
                let then = it
                    .plan_moved([0, 1], [0.0, -by])
                    .plan_moved([1, 2], [by - off, 0.0]);
                let more = vol(&cut(&then.body(), &falling)) - vol(&bodies[0]);
                let asks = [([10.0, 0.0, 30.0], by), ([20.0, -10.0, 30.0], off - by)];
                let told = format!("{s}, along by {by} off {off:e}");
                let due = if by < 4.0 { Due::Right } else { Due::Owed };
                bad.extend(tried(&told, &bodies, &asks, more, due, 2e-9));
                made.push(tried(&told, &bodies, &asks, more, Due::Right, 2e-9).len());
            }
            if made.iter().any(|&n| n != made[0]) {
                bad.push(format!("{s}, along by {by}: {made:?}"));
            }
        }
    }
    none(&bad);
}

/// The space over the plane z = a x + b y + c.
fn over([a, b, c]: [f64; 3]) -> Brep {
    let on = frame([10.0, 0.0, 10.0 * a + c], [-a, -b, 1.0], [1.0, 0.0, a]);
    let square = [
        [-250.0, -250.0],
        [250.0, -250.0],
        [250.0, 250.0],
        [-250.0, 250.0],
    ];
    extrude_in(&on, polygon(&square), Vec::new(), 0.0, 400.0)
}

/// Past the ridge through the corner a second ridge along y = 3 and a valley along x + y = 23 meet in a vertex: on the
/// way of the corner as the wall y = 0 moves in, or beside it. A face of the roof that moves as well may bring the vertex
/// to the way's other side. By 1 the wall stays before all that.
#[test]
fn a_wall_moved_in_toward_a_vertex_of_the_roof() {
    let it = ell(0.5, 0.0);
    let all = extrude_xy(polygon(&it.plan), 0.0, 160.0);
    for beside in [0.0, 0.5, -0.5] {
        // the sloping roof is z = 70 - (x + y) / 2; past the ridge it falls by 0.4 more, past the valley it rises by 0.1
        let ridge = [-0.5, -0.9, 71.2];
        let valley = [0.1, 0.1, 56.2 - 0.6 * beside];
        let low = cut(&it.body(), &over(ridge));
        let high = cut(&all, &over(valley));
        let (doc, settings) = (Document::default(), Settings::new());
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let one = boolean(&low, &high, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
        let hole = cut(&block([-30.0, -50.0, -30.0], [100.0, 100.0, 210.0]), &one);
        let bodies = [one, hole];
        let (wall, rising) = ([10.0, 0.0, 30.0], [30.0, 10.0, 60.2 - 0.6 * beside]);
        let told = format!("vertex {beside} beside");
        let more = it.plan_moved([0, 1], [0.0, 1.0]).volume() - it.volume();
        none(&tried(
            &told,
            &bodies,
            &[(wall, -1.0)],
            more,
            Due::Right,
            1e-9,
        ));
        none(&tried(
            &told,
            &bodies,
            &[(wall, -5.0)],
            0.0,
            Due::Open,
            1e-9,
        ));
        for by in [-0.5, 0.5] {
            let asks = [(wall, -5.0), (rising, by)];
            let told = format!("{told}, the rising roof by {by}");
            none(&tried(&told, &bodies, &asks, 0.0, Due::Open, 1e-9));
        }
    }
}

/// The wall y = 0 moved in past the roof's far edge, where the face under it leans back: refused.
#[test]
fn a_wall_moved_in_past_a_face_that_leans_back() {
    let it = ell(0.5, 0.0);
    // y = 5 at the bottom, and 0.2 more for each unit up: the corner's way leaves the roof at y = 17 / 1.1
    let lean = cut(&it.body(), &{
        let side = [[5.0, 0.0], [40.0, 0.0], [40.0, 160.0], [37.0, 160.0]];
        let on = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        extrude_in(&on, polygon(&side), Vec::new(), -10.0, 60.0)
    });
    let hole = cut(&block([-30.0, -50.0, -30.0], [100.0, 100.0, 210.0]), &lean);
    let asks = [([10.0, 0.0, 30.0], -16.0)];
    none(&tried(
        "leans back",
        &[lean, hole],
        &asks,
        0.0,
        Due::Open,
        1e-9,
    ));
}

/// The flat roof has a corner of four faces as well, over the block with the ramp: its neighbours there lie on one
/// plane. As the roof rises or sinks the one corner runs along the ramp and the other parts round the fold.
#[test]
fn a_roof_with_a_corner_of_four_faces_and_one_of_five_moves() {
    for s in [0.5, -0.5] {
        let it = Shape {
            ramp: true,
            ..ell(s, 0.0)
        };
        none(&check(
            &format!("ramp {s}"),
            &it,
            &[-1.5, -0.2, 0.2, 1.5],
            1e-9,
            None,
        ));
    }
}

/// The fold passes the corner by the zone, within which two places are one, and by a hair less and more, on either
/// side. A corner put on the wrong side of the fold would be 0.28 off at 1.5 and 2.25 at 3; the zone itself moves
/// no more than a ten-millionth of the volume.
#[test]
fn a_fold_beside_the_corner_by_a_zone_is_no_other_fold() {
    let mut bad = Vec::new();
    for s in [0.5, -0.5] {
        for k in [0.5, 1.0 - 1e-6, 1.0, 1.0 + 1e-6, 1.5] {
            // (past the zone a valley's walls are #3636)
            if s < 0.0 && k > 1.0 {
                continue;
            }
            for past in [-k * 1e-5, k * 1e-5] {
                let told = format!("{s} past by {past:e}");
                let within = (k <= 1.0).then_some(k);
                let steps = [-3.0, -1.5, 1.5, 3.0];
                bad.extend(check(&told, &ell(s, past), &steps, 1e-7, within));
            }
        }
    }
    none(&bad);
}

/// The control: through an outside corner the fold parts the two walls, and four faces meet there.
#[test]
fn a_face_beside_a_fold_through_an_outside_corner_moves() {
    for s in [0.5, -0.5] {
        let it = Shape {
            plan: vec![[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
            way: [1.0, -1.0],
            high: 60.0,
            fold: 0.0,
            s,
            ramp: false,
        };
        let tilt = (1.0 + 2.0 * s * s).sqrt();
        let mut cases: Vec<Case> = Vec::new();
        for by in STEPS {
            let front = it.plan_moved([0, 1], [0.0, -by]);
            let left = it.plan_moved([3, 0], [-by, 0.0]);
            cases.push(("wall y = 0", vec![[20.0, 0.0, 20.0]], by, front, Due::Right));
            cases.push(("wall x = 0", vec![[0.0, 15.0, 20.0]], by, left, Due::Right));
            let slope = vec![[35.0, 5.0, 60.0 - 30.0 * s]];
            cases.push((
                "flat roof",
                vec![[5.0, 25.0, 60.0]],
                by,
                it.roof_up(by, true),
                Due::Right,
            ));
            cases.push((
                "sloping roof",
                slope,
                by,
                it.roof_up(by * tilt, false),
                Due::Right,
            ));
        }
        none(&wrong(&format!("outside {s}"), &it, &cases, 1e-9));
    }
}

/// The choice for a new move, to stop at the plane of the face beside the moved one, where the same move as before runs on to the next
/// roof. By hand: a wall moved in by `d` leaves what rises over its roof's plane, by `s` times `d^3 / 6`. The flat roof raised by `h` at a
/// valley stands out past the next wall of each outside corner on the fold, as a lip of `h^3 / (6 s^2)`. The warnings name the face that
/// each of these stands at, and no other: nothing stays at the inside corner.
#[test]
fn a_stop_at_the_fold_keeps_what_stands_past_it() {
    let s = 0.5;
    let outside = Shape {
        plan: vec![[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]],
        way: [1.0, -1.0],
        high: 60.0,
        fold: 0.0,
        s: -s,
        ramp: false,
    };
    let mut bad = Vec::new();
    for (told, it, lips) in [("outside", outside, 1.0), ("valley", ell(-s, 0.0), 2.0)] {
        let bodies = both(told, &it, 1e-9);
        for d in [0.2, 1.5, 3.0] {
            let was = it.volume();
            let left = s * d * d * d / 6.0;
            let front = it.plan_moved([0, 1], [0.0, d]).volume() - was + left;
            let (side, at) = if lips < 2.0 {
                (it.plan_moved([3, 0], [d, 0.0]), [0.0, 15.0, 20.0])
            } else {
                (it.plan_moved([1, 2], [d, 0.0]), [20.0, -10.0, 30.0])
            };
            let side = side.volume() - was + left;
            let lip = d * d * d / (6.0 * s * s);
            let up = it.roof_up(d, true).volume() - was + lips * lip;
            let flat = if lips < 2.0 {
                vec![([5.0, 25.0, 60.0], d)]
            } else {
                vec![([5.0, 5.0, 60.0], d), ([30.0, -15.0, 60.0], d)]
            };
            let (slope, past_front, past_up) = if lips < 2.0 {
                let slope = [35.0, 5.0, 75.0];
                (slope, [5.0, 25.0, 60.0], vec![[20.0, 0.0, 20.0]])
            } else {
                let slope = [35.0, 5.0, 70.0];
                (slope, slope, vec![[10.0, 20.0, 30.0], [40.0, 0.0, 30.0]])
            };
            for (what, asks, more, past) in [
                (
                    "front",
                    vec![([10.0, 0.0, 30.0], -d)],
                    front,
                    vec![past_front],
                ),
                ("side", vec![(at, -d)], side, vec![slope]),
                ("flat roof", flat, up, past_up),
            ] {
                for (b, sign) in [(&bodies[0], 1.0), (&bodies[1], -1.0)] {
                    let asks: Vec<_> = (asks.iter())
                        .map(|&(p, by)| (face_at(b, p), mm(sign * by)))
                        .collect();
                    let made = with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).unwrap();
                    let mut said: Vec<_> = (made.report.warnings.iter())
                        .filter_map(|w| match w.kind {
                            WarningKind::StoppedAtEnd { past, .. } => Some(past),
                            WarningKind::LeftStanding { passed, .. } => Some(passed),
                            _ => None,
                        })
                        .collect();
                    let mut due: Vec<_> = past.iter().map(|&p| face_at(b, p)).collect();
                    said.sort_unstable();
                    due.sort_unstable();
                    if said != due {
                        bad.push(format!(
                            "{told}, {what} by {d}, {sign}: {said:?}, due {due:?}"
                        ));
                    }
                }
                let told = format!("{told}, {what} by {d}");
                let due = (more, Due::Right, 1e-9);
                bad.extend(tried_as(PastEnd::Stop, &told, &bodies, &asks, due));
            }
        }
    }
    none(&bad);
}

/// The L under a ridge through its inside corner, with a slot in the lower wall x = 20 that ends past the fold: the second piece of the flat
/// roof ends early there, and a third lies behind the slot. The first piece, lowered with the second or with both, leaves nothing past the
/// inside corner. What lies behind the slot's end, between its sides, no piece has beside it: that stays, and so does the third where it is
/// not moved. By hand from the plan.
#[test]
fn a_roof_piece_that_ends_early_at_a_slot_takes_no_more_than_its_own() {
    let s = 0.5;
    let (mut bad, mut built) = (Vec::new(), 0);
    for (near, far, end, steps) in [
        (1.0, 2.0, 24.0, [0.5, 1.2, 3.0]),
        (5.0, 10.0, 32.0, [0.5, 2.0, 4.0]),
    ] {
        let mut it = ell(s, 0.0);
        it.plan.splice(
            2..2,
            [[20.0, -near], [end, -near], [end, -far], [20.0, -far]],
        );
        let bodies = both("slot", &it, 1e-9);
        let under = |x: f64, y: [f64; 2]| Shape {
            plan: vec![[x, y[0]], [40.0, y[0]], [40.0, y[1]], [x, y[1]]],
            ..it.clone()
        };
        let first = [5.0, 5.0, 60.0];
        let second = [20.0 + 0.3 * near, -0.6 * near, 60.0];
        let third = [21.0, -18.0, 60.0];
        for d in steps {
            let taken = |of: &Shape| of.volume() - of.roof_up(-d, true).volume();
            let between = taken(&under(end, [-far, -near]));
            let behind = taken(&under(20.0, [-20.0, -far]));
            for (picks, stays) in [
                (vec![first, second, third], between),
                (vec![third, second, first], between),
                (vec![first, second], between + behind),
            ] {
                for (b, sign) in [(&bodies[0], 1.0), (&bodies[1], -1.0)] {
                    let told = format!("slot to {end}, {} by {d}, {sign}", picks.len());
                    let asks: Vec<_> = (picks.iter())
                        .map(|&p| (face_at(b, p), mm(-sign * d)))
                        .collect();
                    let want = vol(b) - sign * (taken(&it) - stays);
                    match with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)) {
                        Ok(made) => {
                            sound(&told, &made.body);
                            built += 1;
                            if rel(vol(&made.body), want) > 1e-9 {
                                bad.push(format!("{told}: {} for {want}", vol(&made.body)));
                            }
                        }
                        Err(e) => bad.push(format!("{told}: {e:?}")),
                    }
                }
            }
        }
    }
    none(&bad);
    assert_eq!(built, 36);
}

/// The sloping roof raised at a valley comes over the flat one and past the walls beside that: to stop there leaves lips round two faces,
/// which is refused by name (#4108), and so is the cut through. The move as before builds it, with no lip.
#[test]
fn a_sloping_roof_over_a_valley_is_built_as_before_alone() {
    let it = ell(-0.5, 0.0);
    let (b, tilt) = (it.body(), 1.5_f64.sqrt());
    for d in [0.2, 1.5, 3.0] {
        let asks = [(face_at(&b, [35.0, 5.0, 70.0]), mm(d))];
        let go = |past| with_cx(|cx| offset_faces_with(&b, &asks, Join::Extend, past, cx));
        let made = go(PastEnd::AsBefore).unwrap();
        sound("sloping roof", &made.body);
        let want = it.roof_up(d * tilt, false).volume();
        assert!(rel(vol(&made.body), want) < 1e-9, "{d}");
        for chosen in [PastEnd::Stop, PastEnd::CutThrough] {
            let e = go(chosen).unwrap_err();
            assert!(
                matches!(&e, OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                    MoveRefusal::PastFold { way, .. }
                ))) if *way == chosen),
                "{d}: {e:?}"
            );
        }
    }
}

/// `b` turned and moved as a whole, so that no face lies square to an axis.
fn askew(b: &Brep) -> Brep {
    let at = frame([3.0, -7.0, 11.0], [0.3, -0.5, 0.7], [0.7, 0.7, 0.2]);
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&at.to_affine(), &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// The faces of `b` that hold the points `at`, by their place in the list, which a turned copy keeps.
fn places(b: &Brep, at: &[[f64; 3]]) -> Vec<usize> {
    let place = |p: &[f64; 3]| {
        let id = face_at(b, *p);
        b.faces().position(|f| f.id() == id).unwrap()
    };
    at.iter().map(place).collect()
}

/// The two walls moved by different distances, so that their corner runs along the fold and stays on it exactly, or ends
/// beside it by a tenth, a half and one and a half of the resolution: the corner is given by neither side of the fold.
/// In both orders of the picks, as drawn and turned.
#[test]
fn the_walls_corner_moved_along_the_fold() {
    let mut bad = Vec::new();
    for s in [0.5, -0.5] {
        let it = ell(s, 0.0);
        let at = [[10.0, 0.0, 30.0], [20.0, -10.0, 30.0]];
        for (what, b, sign) in [
            ("body", it.body(), 1.0),
            (
                "pocket",
                cut(
                    &block([-30.0, -50.0, -30.0], [100.0, 100.0, 210.0]),
                    &it.body(),
                ),
                -1.0,
            ),
        ] {
            let places = places(&b, &at);
            for (b, how) in [(askew(&b), "askew"), (b, "as drawn")] {
                for by in [1.5, -1.5] {
                    for off in [0.0, 1e-6, -1e-6, 5e-6, -5e-6, 1.5e-5, -1.5e-5] {
                        // (0, 0) goes down by `by`, and x = 20 to the right by as much less `off`
                        let then = it
                            .plan_moved([0, 1], [0.0, -by])
                            .plan_moved([1, 2], [by - off, 0.0]);
                        let want = vol(&b) + sign * (then.volume() - it.volume());
                        let mut asks: Vec<_> = (b.faces().enumerate())
                            .filter_map(|(i, f)| {
                                let k = places.iter().position(|&p| p == i)?;
                                Some((f.id(), mm(sign * [by, off - by][k])))
                            })
                            .collect();
                        for _ in 0..2 {
                            asks.reverse();
                            let told = format!("{s} {what} {how} by {by} off {off:e}");
                            match with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)) {
                                Err(e) => bad.push(format!("{told}: {e:?}")),
                                Ok(m) => {
                                    if (vol(&m.body) - want).abs() > 1e-4 {
                                        bad.push(format!("{told}: {} for {want}", vol(&m.body)));
                                    }
                                    sound(&told, &m.body);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    none(&bad);
}

/// The flat roof past the fold and the walls under the sloping one, which rises toward the corner of the walls. Both
/// walls out by the resolution draw that corner back from the fold by 1.4 of it, and by less than the resolution from
/// the flat roof's plane. Read as gone over the fold it gave a vertex where two sheets of the body touch, on a body
/// that is not square to the axes.
#[test]
fn a_corner_drawn_back_from_a_valley_by_a_hair() {
    let it = Shape {
        way: [-1.0, -1.0],
        fold: -20.0,
        ..ell(-0.5, 0.0)
    };
    let b = it.body();
    let at = places(&b, &[[10.0, 0.0, 30.0], [20.0, -10.0, 30.0]]);
    for b in [askew(&b), b] {
        for by in [1e-5, -1e-5, 2e-5, 3e-5] {
            let asks: Vec<_> = (b.faces().enumerate())
                .filter(|(i, _)| at.contains(i))
                .map(|(_, f)| (f.id(), mm(by)))
                .collect();
            let then = it
                .plan_moved([0, 1], [0.0, -by])
                .plan_moved([1, 2], [-by, 0.0]);
            match with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)) {
                Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })) => {}
                Err(e) => panic!("{by}: {e:?}"),
                Ok(m) => {
                    let want = vol(&b) + then.volume() - it.volume();
                    assert!((vol(&m.body) - want).abs() < 1e-4, "{by}");
                    sound(&format!("by {by}"), &m.body);
                }
            }
        }
    }
}
