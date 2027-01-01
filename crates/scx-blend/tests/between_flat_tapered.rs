// Written for solidcorex. Apache-2.0.
//! The round between a boss and a flat wall that share no edge (issue 610) where the boss is
//! tapered or the wall leans to its axis.
//!
//! What to expect is worked out here, apart from the code tested. The boss stands on `z = 0` with
//! the radius `R - t z`, the wall in the plane `x = D + l z`. A ball of radius `r` with its centre
//! at the height `h` touches the boss where the centre is `a = R - t h + r sqrt(1 + t^2)` from the
//! axis, and the wall where it stands at `x = D + l h - r sqrt(1 + l^2)`, so `y^2 = a^2 - x^2`
//! ([`Beside::centre`]). At a height `z` the filling ends, over each `x`, at the least `y` any ball
//! of the chain reaches down to ([`Beside::edge`]), and [`Beside::volume`] adds that up.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{
    BetweenAsk, BetweenError, BlendedBetween, EdgeLaw, MadeBetween, MadeBlend, Size, blend_between,
};
use scx_bodyq::{Tangency, nurbs_twin_of, tangent_all_along};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_surface::{Plane, Surface};

use crate::between_lids::moved;
use crate::between_tapered::{Pair, TURN, ask, ask_near, frustum, gauss, refused, run};
use crate::sc::b3::{
    block, close, cut, extrude_on, full_clean, mm, p3, plane_xz, polygon, shells, union, vol,
    with_cx,
};

/// The boss and the wall, as they stand on the plate's top at `z = 0`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Beside {
    /// The boss's radius there and how much it falls per height.
    pub(crate) radius: f64,
    pub(crate) fall: f64,
    /// The way from the boss's axis to the wall there, and how much it grows per height.
    pub(crate) apart: f64,
    pub(crate) lean: f64,
}

/// The lowest of `f` between `lo` and `hi`: the least of `n` places, then thirds about it.
fn lowest([lo, hi]: [f64; 2], n: u32, f: impl Fn(f64) -> f64) -> f64 {
    let step = (hi - lo) / f64::from(n);
    let least = (0..=n)
        .map(|k| lo + step * f64::from(k))
        .min_by(|a, b| f(*a).total_cmp(&f(*b)))
        .unwrap();
    let (mut a, mut b) = ((least - step).max(lo), (least + step).min(hi));
    for _ in 0..48 {
        let third = (b - a) / 3.0;
        if f(a + third) <= f(b - third) {
            b -= third;
        } else {
            a += third;
        }
    }
    0.5 * (a + b)
}

/// The place between `lo`, where `f` holds, and `hi`, where it does not, up to which it does.
fn up_to([mut lo, mut hi]: [f64; 2], f: impl Fn(f64) -> bool) -> f64 {
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if f(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// `f` over `[lo, hi]` by `rule`, whose places close up at both ends.
fn summed([lo, hi]: [f64; 2], rule: &[[f64; 2]], f: impl Fn(f64) -> f64) -> f64 {
    let part = rule.iter().map(|[t, w]| {
        let (s, ds) = (t * t * (3.0 - 2.0 * t), 6.0 * t * (1.0 - t));
        w * ds * f(lo + (hi - lo) * s)
    });
    part.sum::<f64>() * (hi - lo)
}

impl Beside {
    /// The boss's radius at the height `z`.
    fn boss(&self, z: f64) -> f64 {
        self.radius - self.fall * z
    }

    /// The wall's `x` at the height `z`.
    fn wall(&self, z: f64) -> f64 {
        self.apart + self.lean * z
    }

    /// How much the walls draw apart per height.
    fn opens(&self) -> f64 {
        self.fall + self.lean
    }

    /// How far the centre of the ball at the height `h` is from the axis, and its `x`.
    fn centre(&self, r: f64, h: f64) -> [f64; 2] {
        [
            self.boss(h) + r * fmath::hypot(1.0, self.fall),
            self.wall(h) - r * fmath::hypot(1.0, self.lean),
        ]
    }

    /// The height at which the centre crosses `y = 0`, in front of the wall and behind.
    fn saddle(&self, r: f64) -> f64 {
        let [a, x] = self.centre(r, 0.0);
        if self.opens() > 0.0 {
            (a - x) / self.opens()
        } else {
            f64::INFINITY
        }
    }

    /// How far below the centre the ball touches the boss and the wall.
    fn below(&self, r: f64) -> [f64; 2] {
        [self.fall, self.lean].map(|t| r * t / fmath::hypot(1.0, t))
    }

    /// The least `y` that a ball of the chain in front covers at `x` and the height `z`.
    fn edge(&self, r: f64, x: f64, z: f64) -> f64 {
        let from = self.centre(r, 0.0);
        let y = |h: f64| {
            let [a, cx] = [from[0] - self.fall * h, from[1] + self.lean * h];
            let deep = r * r - (h - z) * (h - z) - (x - cx) * (x - cx);
            // outside the ball the way to it stands in, past any place in it
            if deep < 0.0 {
                self.apart.abs() + 10.0 * r + self.radius - deep
            } else {
                ((a - cx) * (a + cx)).max(0.0).sqrt() - deep.sqrt()
            }
        };
        y(lowest([z - r, self.saddle(r).min(z + r)], 24, y))
    }

    /// Where the round in front comes nearest to `y = 0` at the height `z`, or farthest past it,
    /// and how far it stays off.
    fn waist(&self, r: f64, z: f64) -> (f64, f64) {
        let x = lowest([self.boss(z), self.wall(z)], 24, |x| self.edge(r, x, z));
        (x, self.edge(r, x, z))
    }

    /// The least height at which the rounds in front and behind meet: the lowest point over the
    /// saddle, or of the ridge where they cross below it.
    fn meets(&self, r: f64) -> f64 {
        let top = self.saddle(r) - r;
        if !top.is_finite() || self.waist(r, top - 1e-7 * r).1 >= 0.0 {
            return top;
        }
        let (mut lo, mut hi) = (top - 2.0 * r, top);
        while self.waist(r, lo).1 < 0.0 {
            (lo, hi) = (lo - 2.0 * r, lo);
        }
        up_to([lo, hi], |z| self.waist(r, z).1 >= 0.0)
    }

    /// The area at the height `z` between the boss, the wall, `y = 0` and the ball in front.
    fn area(&self, r: f64, z: f64, opens: f64, rule: &[[f64; 2]]) -> f64 {
        let (boss, wall) = (self.boss(z), self.wall(z));
        let deep = |x: f64| self.edge(r, x, z) - (boss * boss - x * x).max(0.0).sqrt();
        let [on_boss, on_wall] = self.below(r).map(|b| z + b);
        let [a, x] = self.centre(r, on_boss);
        let start = x * boss / a;
        if z <= opens {
            let whole = [[start, boss], [boss, wall]];
            return whole.iter().map(|over| summed(*over, rule, deep)).sum();
        }
        // the middle is open: a corner is left at each wall the ball has not left
        let (middle, _) = self.waist(r, z);
        let mut out = 0.0;
        if on_boss < self.saddle(r) {
            let end = up_to([start, middle], |x| deep(x) > 0.0);
            for over in [[start, boss.min(end)], [boss.min(end), end]] {
                out += summed(over, rule, |x| deep(x).max(0.0));
            }
        }
        if on_wall < self.saddle(r) {
            let end = up_to([wall, middle], |x| deep(x) > 0.0);
            for over in [[end, boss.max(end)], [boss.max(end), wall]] {
                out += summed(over, rule, |x| deep(x).max(0.0));
            }
        }
        out
    }

    /// The volume the ball of `r` leaves in front from the plate up to the height `to`, or up to
    /// where it leaves nothing; the middle opens at the height `opens`.
    fn half(&self, r: f64, opens: f64, to: f64) -> f64 {
        let rule = gauss(64);
        let left = self.below(r).map(|b| self.saddle(r) - b);
        let to = to.min(left[0].max(left[1]));
        let mut cuts = vec![0.0, opens, left[0], left[1], to];
        cuts.retain(|z| (0.0..=to).contains(z));
        cuts.sort_by(f64::total_cmp);
        let area = |z: f64| self.area(r, z, opens, &rule);
        cuts.windows(2)
            .map(|w| summed([w[0], w[1]], &rule, area))
            .sum()
    }

    /// The volume between the balls of `front` and `behind`, from the plate up to the height `to`.
    fn volume(&self, [front, behind]: [f64; 2], to: f64) -> f64 {
        let alike = front.to_bits() == behind.to_bits();
        // two sizes are filled only where they stay apart; and at a hair of a taper the rounds of
        // one meet a long way above the top
        let below = to < self.saddle(front) - front && self.waist(front, to).1 >= 0.0;
        let opens = if alike && !below {
            self.meets(front)
        } else {
            f64::INFINITY
        };
        self.half(front, opens, to) + self.half(behind, opens, to)
    }

    /// The wall up to `top`, `60` to either side: a bar that slants with it.
    fn slab(&self, top: f64) -> Brep {
        let drawn = [
            [self.apart, 0.0],
            [self.apart + 40.0, 0.0],
            [self.apart + 40.0, top],
            [self.wall(top), top],
        ];
        extrude_on(&plane_xz(), polygon(&drawn), Vec::new(), -60.0, 60.0)
    }

    /// The boss and the wall up to `tops`, on a plate, the boss's seam `seam` turns about its axis
    /// from the wall.
    pub(crate) fn body(&self, tops: [f64; 2], seam: f64) -> Brep {
        let plate = block([-60.0, -60.0, -10.0], [self.apart + 40.0, 60.0, 0.0]);
        let boss = frustum([0.0; 3], [self.radius, self.boss(tops[0])], tops[0], seam);
        union(&union(&plate, &self.slab(tops[1])), &boss)
    }

    /// The faces of the boss and of the wall.
    pub(crate) fn sides(&self, b: &Brep) -> [Vec<FaceId>; 2] {
        let on = |of: &dyn Fn(Point3) -> bool, round: bool| -> Vec<FaceId> {
            let found = b.faces().filter(|f| {
                round != matches!(f.surface(), Surface::Plane(_))
                    && f.uses().all(|u| of(u.edge().start().point()))
            });
            let found: Vec<FaceId> = found.map(scx_brep::Face::id).collect();
            assert!(!found.is_empty(), "{self:?}");
            found
        };
        let boss =
            |p: Point3| p.z >= -1e-6 && (fmath::hypot(p.x, p.y) - self.boss(p.z)).abs() < 1e-6;
        let wall = |p: Point3| p.z >= -1e-6 && (p.x - self.wall(p.z)).abs() < 1e-6;
        [on(&boss, true), on(&wall, false)]
    }
}

/// One ask for the ball in front and one for the one behind, or one for both.
fn asks(sides: &[Vec<FaceId>; 2], [front, behind]: [f64; 2], x: f64) -> Vec<BetweenAsk> {
    if front.to_bits() == behind.to_bits() {
        return vec![ask(sides, front)];
    }
    vec![
        ask_near(sides, front, p3(x, 5.0, 3.0)),
        ask_near(sides, behind, p3(x, -5.0, 3.0)),
    ]
}

/// The round is the ball's, and tangent to the boss and to the wall along each edge it has there.
fn tangent_to_walls(b: &Brep, m: &MadeBetween, sides: &[Vec<FaceId>; 2], r: f64, what: &str) {
    let MadeBlend::Rolled(rolled) = m.blend() else {
        panic!("{what}: {:?}", m.blend());
    };
    assert_eq!(rolled.section(), Section::Circle, "{what}");
    assert_eq!(rolled.size().length(), mm(r), "{what}");
    let mut met = [0; 2];
    for e in b.face(m.face()).unwrap().uses().map(scx_brep::Use::edge) {
        let over = e.fins().map(|f| f.face).find(|f| *f != m.face()).unwrap();
        let Some(i) = sides.iter().position(|s| s.contains(&over)) else {
            continue;
        };
        let t = tangent_all_along(b, e.id(), TURN, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(matches!(t, Tangency::Tangent { .. }), "{what}: {t:?}");
        met[i] += 1;
    }
    assert!(met.iter().all(|n| *n > 0), "{what}: {met:?}");
}

/// The filling adds what [`Beside::volume`] says, checks clean and is tangent to both walls;
/// `rounds` faces are made, or some more than two where that many are named.
fn built(
    (walls, tops): (&Beside, [f64; 2]),
    balls: [f64; 2],
    rounds: usize,
    what: &str,
) -> BlendedBetween {
    let b = walls.body(tops, 0.0);
    let sides = walls.sides(&b);
    let x = 0.5 * (walls.radius + walls.apart);
    let out = run(&b, &asks(&sides, balls, x)).unwrap_or_else(|e| panic!("{what}: {e} ({e:?})"));
    full_clean(out.body(), what);
    let want = walls.volume(balls, tops[0].min(tops[1]));
    close(vol(out.body()) - vol(&b), want, 2e-6, what);
    assert_eq!(shells(out.body()), 1, "{what}");
    assert!(out.made.len() == rounds || rounds > 2, "{what}");
    for (m, r) in out.made.iter().zip(balls) {
        assert!(sides[0].contains(&m.between()[0]), "{what}: {m:?}");
        assert!(sides[1].contains(&m.between()[1]), "{what}: {m:?}");
        if rounds <= 2 {
            tangent_to_walls(out.body(), m, &walls.sides(out.body()), r, what);
        }
    }
    out
}

/// A boss of 25 that tapers to 10 over a height of 30 beside an upright wall 45 from its axis.
const STD: Beside = Beside {
    radius: 25.0,
    fall: 0.5,
    apart: 45.0,
    lean: 0.0,
};

#[test]
fn a_tapered_boss_beside_a_flat_wall() {
    for (tops, r, rounds, what) in [
        // the ball leaves the boss at the height 13.0 and the wall at 19.3, the middle opens at 5.3
        ([30.0, 30.0], 14.0, 1, "over the middle"),
        ([30.0, 15.0], 14.0, 1, "the wall ends below its contact"),
        ([30.0, 8.0], 14.0, 1, "both end below their contacts"),
        ([4.0, 5.0], 14.0, 2, "apart"),
    ] {
        built((&STD, tops), [r; 2], rounds, what);
    }
}

/// The area between a straight boss and an upright wall and the ball in front, square to the
/// axis: the trapezoid under the ball's centre less the two sectors in it.
fn straight_area(radius: f64, apart: f64, r: f64) -> f64 {
    let (a, x) = (radius + r, apart - r);
    let y = ((a - x) * (a + x)).sqrt();
    let turn = fmath::atan2(y, x);
    x * y / 2.0 + r * y - (radius * radius * turn + r * r * (PI - turn)) / 2.0
}

/// As the taper goes to nothing the filling goes to that beside the straight boss: the volume's
/// difference to it falls with the taper, and at a hair of it the two are one to 1e-8.
#[test]
fn the_straight_boss_is_the_end_of_the_tapered_ones() {
    let (radius, apart, r, tall) = (15.0, 27.0, 14.0, 10.0);
    let straight = Beside {
        radius,
        fall: 0.0,
        apart,
        lean: 0.0,
    };
    let want = 2.0 * tall * straight_area(radius, apart, r);
    let filled = |walls: Beside| {
        let b = walls.body([tall; 2], 0.0);
        let sides = walls.sides(&b);
        let out = run(&b, &[ask(&sides, r)]).unwrap_or_else(|e| panic!("{walls:?}: {e:?}"));
        full_clean(out.body(), "a slight taper");
        assert_eq!(out.made.len(), 2);
        vol(out.body()) - vol(&b)
    };
    close(filled(straight), want, 1e-9, "no taper");
    for which in ["the boss", "the wall", "both", "side by side"] {
        let mut last = f64::INFINITY;
        for taper in [0.1, 0.01, 1e-3, 1e-4, 1e-6, 1e-8] {
            let (fall, lean) = match which {
                "the boss" => (taper, 0.0),
                "the wall" => (0.0, taper),
                "both" => (taper, taper),
                _ => (taper, -taper),
            };
            let walls = Beside {
                fall,
                lean,
                ..straight
            };
            let got = filled(walls);
            let what = format!("{which} at {taper}");
            close(got, walls.volume([r; 2], tall), 2e-6, &what);
            let off = (got - want).abs();
            assert!(off < 0.2 * last || off < 2e-6 * want, "{what}: {off}");
            assert!(off < 60.0 * taper * want + 2e-6 * want, "{what}: {off}");
            last = off;
        }
    }
}

/// A wall that leans away from the boss or over it, beside a tapered boss, a straight one and one
/// that widens upwards: rounds apart, one round, and walls that draw apart downwards, which are
/// read upside down.
#[test]
fn walls_that_lean() {
    for (radius, fall, apart, lean, tops, r, rounds) in [
        (15.0, 0.0, 27.0, 0.2, [12.0, 12.0], 14.0, 2),
        (15.0, 0.0, 32.0, 0.8, [40.0, 40.0], 12.0, 1),
        (15.0, 0.0, 40.0, -0.3, [20.0, 25.0], 16.0, 2),
        (25.0, 0.5, 38.0, 0.3, [20.0, 20.0], 12.0, 1),
        (25.0, 0.5, 40.0, -0.2, [25.0, 30.0], 20.0, 2),
        (25.0, 0.5, 40.0, -0.5, [30.0, 20.0], 18.0, 2),
        (25.0, 0.2, 45.0, -0.5, [20.0, 20.0], 18.0, 2),
        (15.0, -0.3, 40.0, 0.0, [20.0, 20.0], 17.0, 2),
        (15.0, -0.3, 40.0, 0.6, [20.0, 20.0], 25.0, 2),
        (12.0, -0.1, 30.0, -0.1, [10.0, 20.0], 13.0, 2),
    ] {
        let walls = Beside {
            radius,
            fall,
            apart,
            lean,
        };
        built((&walls, tops), [r; 2], rounds, &format!("{walls:?}, r {r}"));
    }
}

/// Where the path turns tighter over the saddle than the ball, the two rounds meet in a ridge over
/// the gap, which runs out in a point on the boss and on the wall, or ends on their tops.
#[test]
fn a_ridge_beside_a_flat_wall() {
    for (radius, fall, apart, lean, tops, r) in [
        (25.0, 0.5, 40.0, 0.0, [30.0, 30.0], 14.0),
        (25.0, 0.5, 40.0, 0.0, [30.0, 25.0], 14.0),
        (15.0, 0.0, 27.0, 0.2, [40.0, 40.0], 8.0),
        (20.0, 0.1, 33.0, 0.1, [40.0, 45.0], 10.0),
    ] {
        let walls = Beside {
            radius,
            fall,
            apart,
            lean,
        };
        built((&walls, tops), [r; 2], 3, &format!("{walls:?}, r {r}"));
    }
}

/// Both tops at 12, between the height 11.433 where the rounds of 8 meet and the low point 12.792
/// of the round over the saddle: they are cut off along a ridge, whichever side is named first and
/// wherever the boss's seam lies.
#[test]
fn a_ridge_below_the_saddle_under_the_tops() {
    let walls = Beside {
        radius: 15.0,
        fall: 0.0,
        apart: 27.0,
        lean: 0.2,
    };
    let (r, top) = (8.0, 12.0);
    assert!((walls.meets(r) - 11.433_057).abs() < 1e-3);
    assert!((walls.saddle(r) - r - 12.792_156).abs() < 1e-5);
    let want = walls.volume([r; 2], top);
    for seam in [0.0, 0.0976, 0.195, 0.25, 0.5] {
        let b = walls.body([top; 2], seam);
        let [boss, wall] = walls.sides(&b);
        for sides in [[boss.clone(), wall.clone()], [wall, boss]] {
            let what = format!("seam {seam}, {sides:?}");
            let out = run(&b, &[ask(&sides, r)]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), &what);
            close(vol(out.body()) - vol(&b), want, 2e-6, &what);
        }
    }
    // under the place they meet they stay two
    built((&walls, [11.3; 2]), [r; 2], 2, "under the ridge");
}

/// A spline copy of the boss, of the wall or of both gets the round the walls themselves get:
/// upright and leaning walls beside straight and tapered bosses, either side first.
#[test]
fn spline_copies_beside_a_flat_wall() {
    let straight = Beside {
        radius: 15.0,
        fall: 0.0,
        apart: 27.0,
        lean: 0.0,
    };
    let leaning = Beside {
        lean: 0.2,
        ..straight
    };
    for (walls, tops, r) in [
        (straight, [12.0; 2], 14.0),
        (leaning, [12.0; 2], 14.0),
        (leaning, [12.0; 2], 8.0),
        (STD, [30.0; 2], 14.0),
        (STD, [4.0, 5.0], 14.0),
    ] {
        let b = walls.body(tops, 0.0976);
        let sides = walls.sides(&b);
        let plain = run(&b, &[ask(&sides, r)]).unwrap();
        let want = walls.volume([r; 2], tops[0].min(tops[1]));
        close(vol(plain.body()) - vol(&b), want, 2e-6, "as they are");
        for (nets, which) in [
            (sides[0].clone(), "the boss"),
            (sides[1].clone(), "the wall"),
            (sides.concat(), "both"),
        ] {
            let copy = nurbs_twin_of(&b, &nets).unwrap().body;
            let [boss, wall] = sides.clone();
            for sides in [[boss.clone(), wall.clone()], [wall, boss]] {
                let what = format!("{walls:?}, r {r}: {which} a net, {sides:?}");
                let out = run(&copy, &[ask(&sides, r)]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                full_clean(out.body(), &what);
                close(vol(out.body()) - vol(&copy), want, 2e-6, &what);
                let count = |b: &Brep| b.faces().count();
                assert_eq!(count(out.body()), count(plain.body()), "{what}");
            }
        }
    }
}

/// A ball of its own size on each side, where the rounds stay apart; one round, and one ridge, has
/// one size.
#[test]
fn two_sizes_beside_a_flat_wall() {
    let low = [4.0, 5.0];
    for balls in [[14.0, 17.0], [17.0, 14.0]] {
        built((&STD, low), balls, 2, &format!("{balls:?}"));
    }
    let leans = Beside { lean: -0.5, ..STD };
    built((&leans, [20.0; 2]), [15.0, 18.0], 2, "side by side");
    let b = STD.body([30.0; 2], 0.0);
    let two = asks(&STD.sides(&b), [14.0, 14.5], 35.0);
    let e = refused(&b, &two);
    assert_eq!(e, BetweenError::AskedTwice { asks: [0, 1] });
}

/// The same body whichever wall is named first, wherever the boss's seam is, in one face or in
/// several, and however it stands.
#[test]
fn sides_seams_and_places() {
    let low = Beside {
        fall: 0.4,
        lean: 0.1,
        ..STD
    };
    let cases: [(Beside, [f64; 2], [f64; 2]); 3] = [
        (STD, [30.0, 30.0], [14.0; 2]),
        // the rounds of the ball of 14 stay apart up to the height 4.3
        (low, [4.0, 3.0], [14.0, 16.0]),
        (
            Beside {
                fall: -0.2,
                lean: -0.1,
                ..STD
            },
            [10.0; 2],
            [15.0, 16.0],
        ),
    ];
    for (walls, tops, balls) in cases {
        let want = walls.volume(balls, tops[0].min(tops[1]));
        let tilt = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
        for (seam, swapped, tilted) in [
            (0.0, true, false),
            (0.05, false, false),
            (0.25, true, true),
            (0.5, false, true),
            (0.95, true, false),
        ] {
            let what = format!("{walls:?}, seam {seam}, swapped {swapped}, tilted {tilted}");
            let b = walls.body(tops, seam);
            let sides = walls.sides(&b);
            let mut asks = asks(&sides, balls, 35.0);
            for a in asks.iter_mut().filter(|_| swapped) {
                a.sides.reverse();
            }
            let b = if tilted { moved(&b, &tilt) } else { b };
            for a in asks.iter_mut().filter(|_| tilted) {
                a.near = a.near.map(|p| tilt.apply(p));
            }
            let out = run(&b, &asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), &what);
            close(vol(out.body()) - vol(&b), want, 2e-6, &what);
            for m in &out.made {
                for (on, side) in m.between().iter().zip(&asks[m.ask()].sides) {
                    assert!(side.contains(on), "{what}: {m:?}");
                }
                let MadeBlend::Rolled(blend) = m.blend() else {
                    panic!("{what}: {:?}", m.blend());
                };
                let flat = |i: usize| matches!(blend.supports()[i].surface(), Surface::Plane(_));
                assert_eq!([flat(0), flat(1)], [swapped, !swapped], "{what}");
            }
        }
    }
}

/// A wall parted by lines on it is one wall, named whole; a part left out is named.
#[test]
fn a_wall_in_several_faces() {
    let b = STD.body([30.0; 2], 0.0);
    let [boss, wall] = STD.sides(&b);
    let level = Frame::new(p3(0.0, 0.0, 3.0), Vec3::Z, Vec3::X).unwrap();
    let across = Surface::Plane(Plane::new(level));
    let split = with_cx(|cx| split_faces(&b, &wall, &[Tool::Surface(&across)], cx)).unwrap();
    let parts = STD.sides(split.body())[1].clone();
    assert_eq!(parts.len(), 2);
    let sides = [boss.clone(), parts.clone()];
    let out = run(split.body(), &[ask(&sides, 14.0)]).unwrap();
    full_clean(out.body(), "a wall in two");
    let want = STD.volume([14.0; 2], 30.0);
    close(vol(out.body()) - vol(&b), want, 2e-6, "a wall in two");
    for part in &parts {
        let e = refused(split.body(), &[ask(&[boss.clone(), vec![*part]], 14.0)]);
        let BetweenError::RunsOn { face, .. } = e else {
            panic!("{e:?}");
        };
        assert!(parts.contains(&face) && face != *part);
    }
}

/// A ball too small to close the gap in the middle says from what size on it does, and that size
/// builds; so does one that rolls through between two tops.
#[test]
fn a_ball_that_rolls_through_names_the_one_that_fits() {
    let b = STD.body([30.0; 2], 0.0);
    let sides = STD.sides(&b);
    for (r, small) in [(11.5, false), (9.0, true)] {
        let fits = match refused(&b, &[ask(&sides, r)]) {
            BetweenError::RollsThrough { fits, .. } if !small => fits,
            BetweenError::TooSmall { fits, .. } if small => fits,
            e => panic!("{r}: {e:?}"),
        };
        let fits = fits.unwrap().mm();
        // the least ball whose filling stands on the plate over the middle
        let least = up_to([20.0, 9.5], |r| STD.meets(r) > 0.0);
        // rounded up to three digits
        assert!(fits > least && fits < least + 0.1, "{fits} {least}");
        let out = run(&b, &[ask(&sides, fits)]).unwrap();
        full_clean(out.body(), "the one that fits");
    }
}

/// A hole or a pin under the filling, a post in it, a plate that ends under it and a wall that ends
/// beside it are named, each with the face or the edge.
#[test]
fn what_stands_in_the_way_is_named() {
    let b = STD.body([30.0; 2], 0.0);
    let rod = |r: f64, y: f64, [lo, hi]: [f64; 2]| frustum([35.0, y, lo], [r, r], hi - lo, 0.0);
    let go = |b: &Brep| refused(b, &[ask(&STD.sides(b), 14.0)]);
    let through = cut(&b, &rod(1.5, 1.0, [-20.0, 5.0]));
    assert!(matches!(go(&through), BetweenError::NoFloor { .. }));
    let pin = union(&b, &rod(1.5, 1.0, [-1.0, 3.0]));
    let BetweenError::InTheWay { face } = go(&pin) else {
        panic!("{:?}", go(&pin));
    };
    let on_pin = |p: Point3| fmath::hypot(p.x - 35.0, p.y - 1.0) < 1.5 + 1e-6;
    let mut uses = pin.face(face).unwrap().uses();
    assert!(uses.all(|u| on_pin(u.edge().start().point())));
    // a post beside the filling is free
    let post = union(&b, &rod(1.0, STD.edge(14.0, 35.0, 0.0) + 1.5, [-1.0, 20.0]));
    let out = run(&post, &[ask(&STD.sides(&post), 14.0)]).unwrap();
    full_clean(out.body(), "a post beside it");
    // the ball touches the wall up to sqrt(37^2 - 31^2) = 20.2 aside of the axis
    let narrow = |y: f64| {
        let slab = block([45.0, -y, 0.0], [85.0, y, 30.0]);
        let plate = block([-60.0, -60.0, -10.0], [85.0, 60.0, 0.0]);
        let boss = frustum([0.0; 3], [25.0, 10.0], 30.0, 0.0);
        union(&union(&plate, &slab), &boss)
    };
    let foot = {
        let [a, x] = STD.centre(14.0, 0.0);
        ((a - x) * (a + x)).sqrt()
    };
    let wide = narrow(foot + 0.5);
    let out = run(&wide, &[ask(&STD.sides(&wide), 14.0)]).unwrap();
    full_clean(out.body(), "just wide enough");
    close(
        vol(out.body()) - vol(&wide),
        STD.volume([14.0; 2], 30.0),
        2e-6,
        "just wide enough",
    );
    let short = narrow(foot - 0.5);
    let e = go(&short);
    let BetweenError::WallCut { edge } = e else {
        panic!("{e:?}");
    };
    let y = short.edge(edge).unwrap().start().point().y.abs();
    assert!((y - foot + 0.5).abs() < 1e-9, "{y}");
}

/// Walls no ball stands between: one that faces away, one square to the axis, a tapered bore beside
/// a flat wall, and a wall that cuts the boss.
#[test]
fn walls_no_ball_stands_between_are_named() {
    let b = STD.body([30.0; 2], 0.0);
    let [boss, _] = STD.sides(&b);
    let plane = |of: &dyn Fn(Point3) -> bool| -> Vec<FaceId> {
        let found = b.faces().filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| of(u.edge().start().point()))
        });
        found.map(scx_brep::Face::id).collect()
    };
    let back = plane(&|p| (p.x - 85.0).abs() < 1e-9);
    let top = plane(&|p| (p.z - 30.0).abs() < 1e-9 && p.x > 44.0);
    for (face, what) in [(back, "the back"), (top, "a top")] {
        assert_eq!(face.len(), 1, "{what}");
        for sides in [[boss.clone(), face.clone()], [face.clone(), boss.clone()]] {
            let e = refused(&b, &[ask(&sides, 14.0)]);
            let named = matches!(e, BetweenError::Wall { face: f } if f == face[0])
                || e == BetweenError::NoBall;
            assert!(named, "{what}: {e:?}");
        }
    }
    // a bore that tapers, and the wall of a step beside it
    let bored = cut(
        &union(
            &block([-60.0, -60.0, -40.0], [85.0, 60.0, 0.0]),
            &block([45.0, -60.0, 0.0], [85.0, 60.0, 30.0]),
        ),
        &frustum([0.0, 0.0, -20.0], [10.0, 20.0], 25.0, 0.0),
    );
    let cone: Vec<FaceId> = bored
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .map(scx_brep::Face::id)
        .collect();
    let step: Vec<FaceId> = bored
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let p = u.edge().start().point();
                (p.x - 45.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    let e = refused(&bored, &[ask(&[cone.clone(), step], 30.0)]);
    assert_eq!(e, BetweenError::Wall { face: cone[0] });
    // a wall 20 from the axis stands in the boss's foot
    let near = Beside { apart: 20.0, ..STD };
    let b = near.body([30.0; 2], 0.0);
    let boss: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .map(scx_brep::Face::id)
        .collect();
    let e = refused(&b, &[ask(&[boss, wall_at(&b, 20.0)], 14.0)]);
    assert!(
        matches!(
            e,
            BetweenError::SharedEdge { .. } | BetweenError::WallsCross
        ),
        "{e:?}"
    );
}

/// The upright flat face `x` from the axis.
fn wall_at(b: &Brep, x: f64) -> Vec<FaceId> {
    let on = |p: Point3| (p.x - x).abs() < 1e-9 && p.z > -1e-9;
    let faces = b.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(_)) && f.uses().all(|u| on(u.edge().start().point()))
    });
    faces.map(scx_brep::Face::id).collect()
}

/// No size, however odd, ends in anything but a filling that checks or a refusal by name.
#[test]
fn odd_sizes_are_refused() {
    let b = STD.body([30.0; 2], 0.0);
    let sides = STD.sides(&b);
    for r in [
        f64::NAN,
        f64::INFINITY,
        -1.0,
        0.0,
        1e-300,
        1e-9,
        1e-3,
        1e3,
        1e6,
        1e300,
    ] {
        let e = refused(&b, &[ask(&sides, r)]);
        let named = matches!(
            e,
            BetweenError::Size { .. }
                | BetweenError::TooSmall { .. }
                | BetweenError::TooLarge { .. }
                | BetweenError::Ridge { .. }
                | BetweenError::WallCut { .. }
        );
        assert!(named, "{r}: {e:?}");
    }
}

/// A top that slants, of the boss or of the wall, is named where the filling would end on it. One
/// that leaves the wall in a level line ends the filling there, and one above the round does
/// nothing to it.
#[test]
fn a_slanting_top_is_named() {
    let b = STD.body([20.0; 2], 0.0);
    let slanted = |at: Point3, about: Vec3, half: f64| {
        let over = block([at.x - half, -70.0, at.z], [at.x + half, 70.0, at.z + 40.0]);
        let tilt = Affine::rotation(at, about, 0.1).unwrap();
        cut(&b, &moved(&over, &tilt))
    };
    let (boss, wall) = (p3(0.0, 0.0, 12.0), p3(65.0, 0.0, 6.0));
    // over the middle the ball touches the boss at 13.0 and the wall at 19.3
    for (at, about, half) in [
        (boss, Vec3::X, 25.5),
        (boss, Vec3::Y, 25.5),
        (wall, Vec3::X, 24.0),
    ] {
        let b = slanted(at, about, half);
        let e = refused(&b, &[ask(&STD.sides(&b), 14.0)]);
        assert!(
            matches!(e, BetweenError::EndNotSquare { .. }),
            "{at:?} about {about:?}: {e:?}"
        );
    }
    // over the boss the plane comes down to 13.2 only; the wall's top leaves it in a level line
    let line = 6.0 + 20.0 * fmath::tan(0.1);
    for (at, half, top) in [(p3(0.0, 0.0, 15.0), 25.5, 20.0), (wall, 24.0, line)] {
        let b = slanted(at, Vec3::Y, half);
        let out = run(&b, &[ask(&STD.sides(&b), 14.0)]).unwrap();
        let what = format!("a slant that does nothing, at {at:?}");
        full_clean(out.body(), &what);
        let want = STD.volume([14.0; 2], top);
        close(vol(out.body()) - vol(&b), want, 2e-6, &what);
    }
}

/// Two rounds that would meet right above the tops: they are made down to a hair under that place,
/// or refused as a graze, beside a wall as between two bosses.
#[test]
fn tops_right_under_the_place_the_rounds_meet() {
    let walls = Beside {
        radius: 12.5,
        fall: 0.45,
        apart: 21.75,
        lean: 0.68,
    };
    let r = 12.0;
    let floor = walls.saddle(r) - r;
    let pair = Pair::alike(25.0, 0.5, 60.0);
    let over = pair.saddle(10.0) - 10.0;
    let mut grazed = [0; 2];
    for under in [1e-5, 1e-3, 0.02, 0.1, 0.5] {
        let bosses = pair.body([over - under; 2], true);
        let tops = [floor - under; 2];
        let beside = walls.body(tops, 0.0);
        let tried = [
            (&bosses, pair.sides(&bosses), 10.0),
            (&beside, walls.sides(&beside), r),
        ];
        for (i, (b, sides, r)) in tried.into_iter().enumerate() {
            let what = format!("{i}: {under} under");
            match run(b, &[ask(&sides, r)]) {
                Ok(out) => {
                    full_clean(out.body(), &what);
                    let added = vol(out.body()) - vol(b);
                    if i == 0 {
                        assert!(added > 0.0, "{what}");
                    } else {
                        close(added, walls.volume([r; 2], tops[0]), 1e-5, &what);
                    }
                }
                Err(BetweenError::Grazes { ask: 0, at }) => {
                    assert!((at.z - [over, floor][i]).abs() < 1e-9, "{what}: {at:?}");
                    grazed[i] += 1;
                }
                Err(e) => panic!("{what}: {e:?}"),
            }
        }
    }
    assert!(grazed.iter().all(|n| (1..4).contains(n)), "{grazed:?}");
}

/// A radius that varies goes with two bosses, not with a flat wall, whether that leans or not.
#[test]
fn a_varying_ball_beside_a_flat_wall_is_named() {
    for lean in [0.0, 0.1] {
        let walls = Beside {
            radius: 15.0,
            fall: 0.0,
            apart: 27.0,
            lean,
        };
        let b = walls.body([10.0; 2], 0.0);
        let sides = walls.sides(&b);
        let from = b.vertices().next().unwrap().id();
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &[14.0, 15.0].map(mm),
            from,
        );
        let mut request = ask(&sides, 14.0);
        request.size = Size::Law(Arc::new(law.unwrap()));
        let e = refused(&b, &[request]);
        assert_eq!(e, BetweenError::Wall { face: sides[1][0] }, "{lean}");
    }
}

/// A spent budget and a stop end it as what they are: the least grant that builds is found, one unit
/// less is short, and no smaller grant gives another refusal.
#[test]
fn a_stop_and_a_budget_end_a_round_beside_a_leaning_wall() {
    let within = |b: &Brep, asks: &[BetweenAsk], limit: u64, stop: &Stop| {
        let (doc, settings) = (Document::default(), Settings::new().with_budget(limit));
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        blend_between(b, asks, &mut cx).map(|out| out.done.report.work)
    };
    let ridge = Beside {
        radius: 15.0,
        fall: 0.0,
        apart: 27.0,
        lean: 0.2,
    };
    for (walls, tops, r) in [(STD, [30.0; 2], 14.0), (ridge, [12.0; 2], 8.0)] {
        let b = walls.body(tops, 0.0);
        let asks = vec![ask(&walls.sides(&b), r)];
        let clear = Stop::new();
        let short = |limit: u64| match within(&b, &asks, limit, &clear) {
            Ok(_) => false,
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
                true
            }
        };
        let (mut lo, mut hi) = (0, 1_u64 << 26);
        assert!(short(lo) && !short(hi));
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if short(mid) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        for i in 0..40 {
            assert!(short(lo * i / 40), "{i} of 40 parts of {lo}");
        }
        let stop = Stop::new();
        stop.set();
        let e = within(&b, &asks, u64::MAX, &stop).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
        // and one set on the way, from another thread: a stop, or too late
        for i in 0..40 {
            let stop = Stop::new();
            let got = std::thread::scope(|on| {
                on.spawn(|| {
                    std::thread::sleep(std::time::Duration::from_micros(200 * i));
                    stop.set();
                });
                within(&b, &asks, u64::MAX, &stop)
            });
            if let Err(e) = got {
                assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
            }
        }
    }
}

/// Bosses and walls at random: what is built is what the ball leaves, the rest is refused for its
/// size or its ridge.
#[test]
fn walls_at_random() {
    let mut seed = 0x2545_f491_u64;
    let mut next = |lo: f64, hi: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * ((seed >> 11) as f64 / (1_u64 << 53) as f64)
    };
    let mut count = [0; 2];
    for i in 0..40 {
        let radius = next(6.0, 25.0);
        let walls = Beside {
            radius,
            fall: next(-0.4, 0.6),
            apart: radius + next(3.0, 20.0),
            lean: next(-0.4, 0.7),
        };
        let tops = [next(3.0, 9.0), next(3.0, 9.0)];
        let low = tops[0].min(tops[1]);
        // they stand apart up to their tops
        if walls.wall(tops[0].max(tops[1])) - walls.boss(tops[0].max(tops[1])) < 1.0 {
            continue;
        }
        let r = (walls.apart - radius) * next(0.55, 2.5);
        let what = format!("{i}: {walls:?} {tops:?} r {r}");
        let b = walls.body(tops, next(0.0, 1.0));
        match run(&b, &[ask(&walls.sides(&b), r)]) {
            Ok(out) => {
                full_clean(out.body(), &what);
                let want = walls.volume([r; 2], low);
                close(vol(out.body()) - vol(&b), want, 1e-5, &what);
                count[0] += 1;
            }
            Err(e) => {
                let named = matches!(
                    e,
                    BetweenError::TooSmall { .. }
                        | BetweenError::RollsThrough { .. }
                        | BetweenError::TooLarge { .. }
                        | BetweenError::Ridge { .. }
                        | BetweenError::Grazes { .. }
                        | BetweenError::WallCut { .. }
                        | BetweenError::NoFloor { .. }
                        | BetweenError::SharedEdge { .. }
                );
                assert!(named, "{what}: {e:?}");
                count[1] += 1;
            }
        }
    }
    assert!(count[0] >= 35, "{count:?}");
}
