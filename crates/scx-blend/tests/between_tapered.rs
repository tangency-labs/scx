// Written for solidcorex. Apache-2.0.
//! The round between two faces that share no edge (issue 610) where at least one boss is
//! tapered: parallel axes, with and without a plate.
//!
//! What to expect is worked out here, apart from the code tested. A ball of radius `r` that
//! touches a cone of radius `R - t z` has its centre `R - t h + r sqrt(1 + t^2)` from the cone's
//! axis at the height `h`, so its place is where two circles meet ([`Pair::centre`]). At a height
//! `z` the ball leaves what no ball of the chain covers: over a place `x` between the axes the
//! filling ends at the least `y` any of the balls reaches down to ([`Pair::edge`]).
//! [`Pair::volume`] adds that up over `x` and `z`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BetweenAsk, BetweenError, BlendedBetween, MadeBetween, MadeBlend, Size, blend_between,
};
use scx_bodyq::{Tangency, tangent_all_along};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Cone, Cylinder, Plane, Surface};

use crate::sc::b3::{
    blend, block, chain, close, cut, faces, full_clean, mm, p3, round_ask, shells, union, vol,
    with_cx,
};

/// The two walls as they stand on the plate's top at `z = 0`: radius there, and how much it
/// falls per height. Side A's axis is at the origin, side B's at `(apart, 0)`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Pair {
    pub(crate) radius: [f64; 2],
    pub(crate) fall: [f64; 2],
    pub(crate) apart: f64,
}

/// The nodes and weights of Gauss and Legendre's rule on `[0, 1]`, by Newton's steps.
fn gauss(n: usize) -> Vec<[f64; 2]> {
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 + 0.75) / (n as f64 + 0.5));
            let mut d = 1.0;
            for _ in 0..100 {
                let (mut p, mut q) = (1.0, 0.0);
                for k in 0..n {
                    let k = k as f64;
                    (p, q) = (((2.0 * k + 1.0) * x * p - k * q) / (k + 1.0), p);
                }
                d = n as f64 * (x * p - q) / (x * x - 1.0);
                x -= p / d;
            }
            [0.5 - 0.5 * x, 1.0 / ((1.0 - x * x) * d * d)]
        })
        .collect()
}

impl Pair {
    /// Two alike bosses.
    pub(crate) fn alike(radius: f64, fall: f64, apart: f64) -> Self {
        Self {
            radius: [radius; 2],
            fall: [fall; 2],
            apart,
        }
    }

    pub(crate) fn at(&self, i: usize, z: f64) -> f64 {
        self.radius[i] - self.fall[i] * z
    }

    /// How far the ball's centre at the height `h` is from axis `i`.
    fn reach(&self, i: usize, r: f64, h: f64) -> f64 {
        self.at(i, h) + r * (1.0 + self.fall[i] * self.fall[i]).sqrt()
    }

    /// The centre of the ball in front at the height `h`: `x` and the square of `y`.
    pub(crate) fn centre(&self, r: f64, h: f64) -> [f64; 2] {
        let [a, b] = [0, 1].map(|i| self.reach(i, r, h));
        let x = (self.apart * self.apart + a * a - b * b) / (2.0 * self.apart);
        [x, a * a - x * x]
    }

    /// The height at which the centre crosses the plane through both axes.
    pub(crate) fn saddle(&self, r: f64) -> f64 {
        let over = self.reach(0, r, 0.0) + self.reach(1, r, 0.0) - self.apart;
        over / (self.fall[0] + self.fall[1])
    }

    /// The height of the contact with wall `i` below the ball's centre.
    pub(crate) fn below(&self, i: usize, r: f64) -> f64 {
        r * self.fall[i] / (1.0 + self.fall[i] * self.fall[i]).sqrt()
    }

    /// The least `y` that a ball of the chain in front covers at `x` and the height `z`.
    pub(crate) fn edge(&self, r: f64, x: f64, z: f64) -> f64 {
        let top = if self.fall[0] + self.fall[1] > 0.0 {
            self.saddle(r).min(z + r)
        } else {
            z + r
        };
        let y = |h: f64| {
            let [cx, y2] = self.centre(r, h);
            let deep = r * r - (h - z) * (h - z) - (x - cx) * (x - cx);
            // outside the ball the way to it stands in, past any place in it, so that the search
            // finds it
            if deep < 0.0 {
                self.apart + r - deep
            } else {
                y2.max(0.0).sqrt() - deep.sqrt()
            }
        };
        // thirds about the lowest of a row of balls
        let (lo, n) = (z - r, 24);
        let step = (top - lo) / f64::from(n);
        let least = (0..=n)
            .map(|k| lo + step * f64::from(k))
            .min_by(|a, b| y(*a).total_cmp(&y(*b)))
            .unwrap();
        let (mut a, mut b) = ((least - step).max(lo), (least + step).min(top));
        for _ in 0..48 {
            let third = (b - a) / 3.0;
            if y(a + third) <= y(b - third) {
                b -= third;
            } else {
                a += third;
            }
        }
        y(0.5 * (a + b))
    }

    /// Where between the walls the ball in front comes nearest to the plane through both axes at
    /// the height `z`, or farthest past it, and how far it stays off.
    fn waist(&self, r: f64, z: f64) -> (f64, f64) {
        let (from, to) = (self.at(0, z), self.apart - self.at(1, z));
        let (n, y) = (24, |x: f64| self.edge(r, x, z));
        let step = (to - from) / f64::from(n);
        let least = (0..=n)
            .map(|k| from + step * f64::from(k))
            .min_by(|a, b| y(*a).total_cmp(&y(*b)))
            .unwrap();
        let (mut a, mut b) = ((least - step).max(from), (least + step).min(to));
        for _ in 0..40 {
            let third = (b - a) / 3.0;
            if y(a + third) <= y(b - third) {
                b -= third;
            } else {
                a += third;
            }
        }
        let x = 0.5 * (a + b);
        (x, y(x))
    }

    /// The least height at which the rounds in front and behind meet: the lowest point over the
    /// saddle, or of the ridge where they cross below it.
    pub(crate) fn lowest(&self, r: f64) -> f64 {
        if self.fall[0] + self.fall[1] <= 0.0 {
            return f64::INFINITY;
        }
        let top = self.saddle(r) - r;
        let (mut lo, mut hi) = (top - 2.0 * r, top);
        if self.waist(r, hi - 1e-7 * r).1 >= 0.0 {
            return top;
        }
        // a long ridge between walls that draw apart slowly begins far below the saddle
        while self.waist(r, lo).1 < 0.0 {
            (lo, hi) = (lo - 2.0 * r, lo);
        }
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if self.waist(r, mid).1 < 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        hi
    }

    /// The area at the height `z` between the walls, the plane through both axes and the ball
    /// in front, `opens` the height the middle opens at.
    fn area(&self, r: f64, z: f64, opens: f64, rule: &[[f64; 2]]) -> f64 {
        // how far the filling reaches in front of the walls and of the plane
        let deep = |x: f64| {
            let wall = [x, self.apart - x].into_iter().enumerate();
            let wall = wall.map(|(i, d)| (self.at(i, z) * self.at(i, z) - d * d).max(0.0).sqrt());
            self.edge(r, x, z) - wall.fold(0.0, f64::max)
        };
        // the contacts' places along x, and where the walls end
        let [e0, e1] = [0, 1].map(|i| {
            let h = z + self.below(i, r);
            let axis = [0.0, self.apart][i];
            let [x, _] = self.centre(r, h);
            axis + (x - axis) * self.at(i, z) / self.reach(i, r, h)
        });
        let [a, b] = [self.at(0, z), self.apart - self.at(1, z)];
        let (middle, waist) = self.waist(r, z);
        let open = waist < 0.0 && opens < z;
        let parts = if open {
            // the middle is open: a corner is left at each wall, up to where it runs out
            let out = |from: f64| {
                let (mut lo, mut hi) = (from, middle);
                for _ in 0..60 {
                    let mid = 0.5 * (lo + hi);
                    if deep(mid) > 0.0 {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                lo
            };
            let [o0, o1] = [out(e0), out(e1)];
            // a wall the ball has left is bare
            let stays = |i: usize| z + self.below(i, r) < self.saddle(r);
            let mut parts = Vec::new();
            if stays(0) {
                parts.extend([[e0, a.min(o0)], [a.min(o0), o0]]);
            }
            if stays(1) {
                parts.extend([[o1, b.max(o1)], [b.max(o1), e1]]);
            }
            parts
        } else {
            vec![[e0, a], [a, b], [b, e1]]
        };
        // Where the middle is closed, a round that reaches past the plane takes from the other
        // half what it leaves of its own. At the parts' ends the nodes close up.
        let least = if open { 0.0 } else { f64::NEG_INFINITY };
        parts
            .iter()
            .map(|[lo, hi]| {
                let part = rule.iter().map(|[t, w]| {
                    let (s, ds) = (t * t * (3.0 - 2.0 * t), 6.0 * t * (1.0 - t));
                    w * ds * deep(lo + (hi - lo) * s).max(least)
                });
                part.sum::<f64>() * (hi - lo)
            })
            .sum()
    }

    /// The volume the ball of `r` leaves in front between the heights `from` and `to`, or up to
    /// where it leaves nothing. The middle opens at the height `opens`.
    fn half(&self, r: f64, opens: f64, [from, to]: [f64; 2]) -> f64 {
        let rule = gauss(24);
        let mut cuts = vec![from];
        if self.fall[0] + self.fall[1] > 0.0 {
            // where the middle opens, and where each wall is left
            let s = self.saddle(r);
            cuts.extend([opens, s - self.below(0, r), s - self.below(1, r)]);
        }
        cuts.push(to);
        cuts.retain(|z| *z >= from && *z <= to);
        cuts.sort_by(f64::total_cmp);
        if self.fall[0] + self.fall[1] > 0.0 {
            let last = self.saddle(r) - self.below(0, r).min(self.below(1, r));
            cuts.retain(|z| *z <= last);
        }
        cuts.windows(2)
            .map(|w| {
                let part: f64 = rule
                    .iter()
                    .map(|[t, q]| {
                        let (s, ds) = (t * t * (3.0 - 2.0 * t), 6.0 * t * (1.0 - t));
                        q * ds * self.area(r, w[0] + (w[1] - w[0]) * s, opens, &rule)
                    })
                    .sum();
                part * (w[1] - w[0])
            })
            .sum()
    }

    /// The volume between the balls of `front` and `behind`, over `levels`.
    pub(crate) fn volume(&self, [front, behind]: [f64; 2], levels: [f64; 2]) -> f64 {
        // Two sizes are filled only where they stay apart, so the middle is closed all the way up,
        // also where one of them reaches past the plane.
        let opens = if front.to_bits() == behind.to_bits() {
            self.lowest(front)
        } else {
            f64::INFINITY
        };
        self.half(front, opens, levels) + self.half(behind, opens, levels)
    }

    /// The bosses from the plate up to `tops`, on a plate or, `None`, joined by a thin bar far
    /// below: without one they are two solids.
    pub(crate) fn body(&self, tops: [f64; 2], plate: bool) -> Brep {
        let foot = if plate { 0.0 } else { -40.0 };
        let mut out = if plate {
            block([-60.0, -60.0, -10.0], [self.apart + 60.0, 60.0, 0.0])
        } else {
            block([-2.0, -2.0, -45.0], [self.apart + 2.0, 2.0, -38.0])
        };
        for i in 0..2 {
            let x = [0.0, self.apart][i];
            if !plate {
                let r = 0.4 * self.radius[i];
                let post = frustum([x, 0.0, foot], [r, r], 40.0, 0.0);
                out = union(&out, &post);
            }
            let radii = [self.radius[i], self.at(i, tops[i])];
            out = union(&out, &frustum([x, 0.0, 0.0], radii, tops[i], 0.0));
        }
        out
    }

    /// The faces of the two walls.
    pub(crate) fn sides(&self, b: &Brep) -> [Vec<FaceId>; 2] {
        [0, 1].map(|i| {
            let axis = [0.0, self.apart][i];
            let on = |p: Point3| {
                let r = fmath::hypot(p.x - axis, p.y);
                p.z >= -1e-6 && (r - self.at(i, p.z)).abs() < 1e-6
            };
            let found: Vec<FaceId> = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_) | Surface::Cylinder(_)))
                .filter(|f| f.uses().all(|u| on(u.edge().start().point())))
                .map(scx_brep::Face::id)
                .collect();
            assert!(!found.is_empty(), "wall {i} of {self:?}");
            found
        })
    }
}

/// The frustum (or cylinder) from `base` up, its seam `seam` turns about the axis.
pub(crate) fn frustum(base: [f64; 3], radii: [f64; 2], height: f64, seam: f64) -> Brep {
    let turn = 2.0 * PI * seam;
    let frame = Frame::new(
        p3(base[0], base[1], base[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::cone(&frame, radii.map(mm), mm(height), cx))
        .unwrap()
        .body
}

pub(crate) fn ask(sides: &[Vec<FaceId>; 2], r: f64) -> BetweenAsk {
    BetweenAsk {
        sides: sides.clone(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
        near: None,
    }
}

pub(crate) fn ask_near(sides: &[Vec<FaceId>; 2], r: f64, near: Point3) -> BetweenAsk {
    BetweenAsk {
        near: Some(near),
        ..ask(sides, r)
    }
}

pub(crate) fn run(b: &Brep, asks: &[BetweenAsk]) -> Result<BlendedBetween, BetweenError> {
    with_cx(|cx| blend_between(b, asks, cx))
}

pub(crate) fn refused(b: &Brep, asks: &[BetweenAsk]) -> BetweenError {
    let before = scx_record::write_text(b).unwrap();
    let e = run(b, asks).unwrap_err();
    assert_eq!(before, scx_record::write_text(b).unwrap());
    assert!(!e.to_string().is_empty());
    e
}

/// The round is the ball's, and tangent to a wall along the whole of each edge it has there.
fn tangent_to_walls(b: &Brep, m: &MadeBetween, r: f64, edges: usize, what: &str) {
    let face = b.face(m.face()).unwrap();
    let MadeBlend::Rolled(rolled) = m.blend() else {
        panic!("{what}: {:?}", m.blend());
    };
    assert_eq!(rolled.section(), Section::Circle, "{what}");
    assert_eq!(rolled.size().length(), mm(r), "{what}");
    let mut smooth = 0;
    for e in face.uses().map(scx_brep::Use::edge) {
        let over = e.fins().map(|f| f.face).find(|f| *f != m.face()).unwrap();
        if matches!(b.face(over).unwrap().surface(), Surface::Plane(_)) {
            continue;
        }
        let t = tangent_all_along(b, e.id(), TURN, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(matches!(t, Tangency::Tangent { .. }), "{what}: {t:?}");
        smooth += 1;
    }
    assert_eq!(smooth, edges, "{what}");
}

/// The angle, in radians, the round and a wall may differ by along their edge: the round is a net
/// within a third of the resolution of the ball's.
pub(crate) const TURN: f64 = 1e-4;

/// The filling adds what [`Pair::volume`] says, checks clean and is tangent to both walls along
/// `edges` edges each round. `added` faces are new.
fn built(
    (pair, tops, plate): (&Pair, [f64; 2], bool),
    balls: [f64; 2],
    (added, edges): (usize, &[usize]),
    what: &str,
) -> BlendedBetween {
    let b = pair.body(tops, plate);
    let sides = pair.sides(&b);
    let asks = if balls[0] == balls[1] {
        vec![ask(&sides, balls[0])]
    } else {
        both(pair, &sides, balls)
    };
    let out = run(&b, &asks).unwrap_or_else(|e| panic!("{what}: {e} ({e:?})"));
    full_clean(out.body(), what);
    let want = pair.volume(balls, [0.0, tops[0].min(tops[1])]);
    close(vol(out.body()) - vol(&b), want, 2e-6, what);
    assert_eq!(faces(out.body()), faces(&b) + added, "{what}");
    assert_eq!(shells(out.body()), 1, "{what}");
    assert_eq!(out.made.len(), edges.len(), "{what}");
    for ((m, r), n) in out.made.iter().zip(balls).zip(edges) {
        tangent_to_walls(out.body(), m, r, *n, what);
    }
    out
}

/// One ask for the ball in front and one for the one behind.
pub(crate) fn both(
    pair: &Pair,
    sides: &[Vec<FaceId>; 2],
    [front, behind]: [f64; 2],
) -> Vec<BetweenAsk> {
    let x = 0.5 * pair.apart;
    vec![
        ask_near(sides, front, p3(x, 5.0, 3.0)),
        ask_near(sides, behind, p3(x, -5.0, 3.0)),
    ]
}

/// 25 to 10 over a height of 30, 60 apart: the bosses of the issue.
fn issue() -> Pair {
    Pair::alike(25.0, 0.5, 60.0)
}

#[test]
fn the_volume_of_the_issue() {
    // a ball of 14: added up two other ways, the filling is 1596.9088 mm^3 (issue 610 says
    // 1596.91)
    let want = issue().volume([14.0; 2], [0.0, 30.0]);
    close(want, 1_596.908_762, 2e-6, "the sum");
    // over the middle the two rounds are one: one new face, and A's seam parts its rail
    let out = built((&issue(), [30.0; 2], true), [14.0; 2], (1, &[3]), "14");
    assert_eq!(out.made[0].ask(), 0);
}

#[test]
fn bosses_of_different_sizes_and_tapers() {
    let pair = unlike();
    // the ball leaves the walls at the heights 10.7 and 11.7, and the middle opens at 3.4
    built((&pair, [30.0, 28.0], true), [15.0; 2], (1, &[3]), "high");
    // a top at 11.2 cuts the corner at side B alone, one at 9 at both, one at 3 parts the
    // two rounds
    built(
        (&pair, [30.0, 11.2], true),
        [15.0; 2],
        (1, &[4]),
        "one corner",
    );
    built(
        (&pair, [9.0, 28.0], true),
        [15.0; 2],
        (2, &[4]),
        "two corners",
    );
    built((&pair, [3.0, 3.0], true), [15.0; 2], (1, &[2, 2]), "apart");
}

#[test]
fn a_ball_that_leaves_one_wall_below_the_corner_of_the_other() {
    // Drawn at random. The ball leaves the falling wall at 3.9 and the straighter one at 5.4,
    // where the round only just touches that wall's circle.
    let pair = Pair {
        radius: [21.217_985_147_724_56, 10.408_762_027_142_14],
        fall: [0.530_673_075_386_177_1, -0.007_664_198_859_735_363],
        apart: 35.464_764_034_084_97,
    };
    let (tops, ball) = (
        [25.544_838_833, 6.187_366_995_842_363],
        3.116_935_779_230_351,
    );
    // added up on a grid of balls
    close(
        pair.volume([ball; 2], [0.0, tops[1]]),
        58.0373,
        2e-5,
        "the sum",
    );
    built((&pair, tops, true), [ball; 2], (1, &[3]), "low saddle");
}

#[test]
fn a_round_that_reaches_past_the_axes() {
    // Drawn at random. The smaller ball in front reaches 0.45 behind the plane through the axes,
    // the larger one behind it stays 2.26 clear.
    let pair = Pair {
        radius: [29.667_056_579_359_155, 11.490_431_352_693_623],
        fall: [0.039_224_651_850_822_89, 0.061_220_645_020_372_05],
        apart: 59.204_030_924_039_12,
    };
    let (tops, balls) = (
        [6.726_574_197, 9.166_421_071],
        [11.633_024_550, 14.427_154_902],
    );
    // added up on a grid of balls
    close(
        pair.volume(balls, [0.0, tops[0]]),
        756.2593,
        2e-6,
        "the sum",
    );
    built((&pair, tops, true), balls, (2, &[2, 2]), "past the axes");
}

#[test]
fn balls_far_larger_than_the_bosses() {
    // Drawn at random: balls of 36 and 49 between bosses of 9 and 15.
    let pair = Pair {
        radius: [9.400_963_529_027_736, 14.990_555_383_650_683],
        fall: [0.621_495_467_990_050_8, 0.413_736_260_536_831_7],
        apart: 41.440_185_979_238_194,
    };
    let (tops, balls) = (
        [12.857_405_099_857_456, 6.421_655_213_827_288],
        [35.844_026_384_691_88, 48.790_423_003_768_794],
    );
    let b = pair.body(tops, true);
    let out = run(&b, &both(&pair, &pair.sides(&b), balls)).unwrap();
    let want = pair.volume(balls, [0.0, tops[1]]);
    close(vol(out.body()) - vol(&b), want, 2e-6, "large balls");
    for (m, r) in out.made.iter().zip(balls) {
        tangent_to_walls(out.body(), m, r, 2, "large balls");
    }
    // The check leaves open whether such a round meets its wall beside their edge: it finds no
    // fault, and does not call the body clean.
    let found = with_cx(|cx| scx_check::check(out.body(), cx, Scope::Full)).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
}

#[test]
fn a_boss_that_widens_upwards() {
    let pair = Pair {
        radius: [22.0, 12.0],
        fall: [0.6, -0.05],
        apart: 45.0,
    };
    built((&pair, [6.0, 8.0], true), [16.0; 2], (2, &[2, 2]), "apart");
}

#[test]
fn a_tapered_boss_beside_a_straight_one() {
    let pair = Pair {
        radius: [25.0, 15.0],
        fall: [0.5, 0.0],
        apart: 50.0,
    };
    built(
        (&pair, [10.0, 20.0], true),
        [12.0; 2],
        (2, &[2, 2]),
        "alike",
    );
    built(
        (&pair, [10.0, 20.0], true),
        [12.0, 14.0],
        (2, &[2, 2]),
        "two sizes",
    );
}

/// The area between two straight walls of radius `a` and `b` and the balls, square to the axes:
/// the triangles of the centres less their sectors.
fn straight_area([a, b]: [f64; 2], d: f64, balls: [f64; 2]) -> f64 {
    let half = |r: f64| {
        let (p, q) = (a + r, b + r);
        let x = (p * p - q * q + d * d) / (2.0 * d);
        let y = (p * p - x * x).sqrt();
        let (at_a, at_b) = (fmath::atan2(y, x), fmath::atan2(y, d - x));
        d * y / 2.0 - (a * a * at_a + b * b * at_b + r * r * (PI - at_a - at_b)) / 2.0
    };
    half(balls[0]) + half(balls[1])
}

/// A lean of nothing, 2^-34: less than 1.1e-8 over a body of 180.
const HAIR: f64 = 5.820_766_091_346_741e-11;

/// `body` with every surface told from another origin of its own, the same shape: a cone's or a
/// cylinder's `up` farther along its axis, that axis turned over where `way` is -1, and a level
/// plane's `aside` along x, its normal leaned by `lean` towards x about the y axis.
pub(crate) fn told_from(body: &Brep, (up, way): (f64, f64), (aside, lean): (f64, f64)) -> Brep {
    let (doc, mut draft) = (Document::default(), body.clone().into_draft());
    for f in body.faces() {
        let surface = match f.surface() {
            Surface::Cone(c) => {
                let frame = c.frame();
                let z = Vec3::from(frame.z());
                let to = Frame::new(frame.origin() + z * up, z * way, frame.x().into()).unwrap();
                // near the tip a rounding below nothing is nothing
                let radius = (c.radius().mm() + c.slope() * up).max(0.0);
                Surface::Cone(Cone::new(to, mm(radius), c.half_angle() * way, c.sense()).unwrap())
            }
            Surface::Cylinder(c) => {
                let frame = c.frame();
                let z = Vec3::from(frame.z());
                let to = Frame::new(frame.origin() + z * up, z * way, frame.x().into()).unwrap();
                Surface::Cylinder(Cylinder::new(to, c.radius(), c.sense()).unwrap())
            }
            Surface::Plane(p) if Vec3::from(p.frame().z()).z.abs() > 0.5 => {
                let (o, z) = (p.frame().origin(), Vec3::from(p.frame().z()));
                let at = p3(aside, o.y, o.z + lean * aside);
                let n = Vec3::new(-lean, 0.0, 1.0) * z.z.signum();
                Surface::Plane(Plane::new(
                    Frame::new(at, n, Vec3::new(0.0, 1.0, 0.0)).unwrap(),
                ))
            }
            _ => continue,
        };
        let loops: Vec<Vec<_>> = f
            .loops()
            .map(|l| l.uses().map(|u| (u.edge().id(), u.sense())).collect())
            .collect();
        let loops = draft.exact_loops(&surface, &loops, &doc).unwrap();
        let record = draft.face_mut(f.id()).unwrap();
        (record.surface, record.loops, record.made_over) = (surface, loops, None);
    }
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The volume to 1e-10 of it: the 1e-12 of [`vol`] is refused on faces beside a wall told from
/// 65,536 away (`StepControl`); to 1e-11 and looser they measure as the same faces told from near.
fn vol_told(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The gap is the walls', not the origins' their surfaces are stored from: the same bosses told
/// from origins far along their axes, a cone's from its tip too, with the end planes told from far
/// aside, are filled alike, whichever wall is named first. No wall is told from farther than 65,536:
/// from 262,144 the fill is the same, but the check's search for the rail's gap from the cone does
/// not end (row `PF10321`).
#[test]
fn the_same_bosses_told_from_other_origins() {
    let far = f64::from(1_u32 << 21);
    let straight = Pair {
        radius: [16.0, 14.0],
        fall: [0.3, 0.0],
        apart: 40.0,
    };
    for (pair, balls, ups) in [
        (issue(), [14.0; 2], &[-65_536.0, 40.0][..]),
        (issue(), [30.0, 32.0], &[-65_536.0]),
        (straight, [12.0; 2], &[-65_536.0]),
    ] {
        let plain = pair.body([20.0; 2], true);
        let sides = pair.sides(&plain);
        let want = pair.volume(balls, [0.0, 20.0]);
        for (&up, aside) in ups.iter().zip([far, -far].into_iter().cycle()) {
            let b = told_from(&plain, (up, 1.0), (aside, HAIR));
            let what = format!("{pair:?} {balls:?} from {up}, planes from {aside}");
            full_clean(&b, &what);
            for turned in [false, true] {
                let mut asks = if balls[0] == balls[1] {
                    vec![ask(&sides, balls[0])]
                } else {
                    both(&pair, &sides, balls)
                };
                for a in asks.iter_mut().filter(|_| turned) {
                    a.sides.reverse();
                }
                let out = run(&b, &asks).unwrap_or_else(|e| panic!("{what}, {turned}: {e:?}"));
                full_clean(out.body(), &what);
                close(vol_told(out.body()) - vol_told(&b), want, 2e-6, &what);
            }
        }
    }
}

/// A cone stored from its tip, where its radius is nothing or a rounding, is the wall it was: with
/// its axis up or down, and tilted.
#[test]
fn cones_told_from_their_tips_are_the_same_walls() {
    let pair = issue();
    let plain = pair.body([20.0; 2], true);
    let sides = pair.sides(&plain);
    let want = pair.volume([14.0; 2], [0.0, 20.0]);
    let tilt = Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    for (way, tilted) in [(1.0, false), (-1.0, false), (-1.0, true), (1.0, true)] {
        let what = format!("axis {way}, tilted {tilted}");
        let b = told_from(&plain, (50.0, way), (0.0, 0.0));
        let b = if tilted { moved(&b, &tilt) } else { b };
        let out = run(&b, &[ask(&sides, 14.0)]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        full_clean(out.body(), &what);
        let got = vol(out.body()) - vol(&b);
        assert!((got - want).abs() < 5e-3, "{what}: {got} {want}");
    }
}

/// The pair's bosses 20 high on a plate, boss `i` mirrored in the plane through both axes before
/// it is joined: the same points, its cone of the other sense.
fn one_reversed(pair: &Pair, i: usize) -> Brep {
    let mirror = Affine::reflection(p3(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap();
    let mut out = block([-60.0, -60.0, -10.0], [pair.apart + 60.0, 60.0, 0.0]);
    for k in 0..2 {
        let radii = [pair.radius[k], pair.at(k, 20.0)];
        let boss = frustum([[0.0, pair.apart][k], 0.0, 0.0], radii, 20.0, 0.0);
        let boss = if k == i { moved(&boss, &mirror) } else { boss };
        out = union(&out, &boss);
    }
    out
}

/// The corners of the rounds' faces, in order: where they touch the walls at either end.
fn feet(out: &BlendedBetween, back: impl Fn(Point3) -> Point3) -> Vec<Point3> {
    let faces = out.made.iter().map(|m| out.body().face(m.face()).unwrap());
    let mut feet: Vec<Point3> = faces
        .flat_map(scx_brep::Face::uses)
        .flat_map(|u| [u.edge().start(), u.edge().end()])
        .map(|v| back(v.point()))
        .collect();
    feet.sort_by(|p, q| {
        (p.z.total_cmp(&q.z))
            .then(p.y.total_cmp(&q.y))
            .then(p.x.total_cmp(&q.x))
    });
    feet
}

/// Every foot of `got` is one of `want`, and the other way about.
fn same_feet(got: &[Point3], want: &[Point3], what: &str) {
    for (a, b) in [(got, want), (want, got)] {
        for p in a {
            let near = b
                .iter()
                .map(|q| (*p - *q).length())
                .fold(f64::INFINITY, f64::min);
            assert!(near < 1e-4, "{what}: {p:?} is {near} off");
        }
    }
}

fn reversed_cones(b: &Brep, faces: &[FaceId]) -> usize {
    let is = |f: &&FaceId| {
        let s = b.face(**f).unwrap().surface();
        matches!(s, Surface::Cone(c) if c.sense() == Sense::Reversed)
    };
    faces.iter().filter(is).count()
}

/// A wall's radius falls the way its frame's axis points, whichever way its own heights run: a
/// mirrored pair of bosses, whose cones are reversed, and a pair with one wall alone told so, with
/// one ball and with two, either side first, are filled as the plain pair.
#[test]
fn reversed_cones_are_the_same_walls() {
    let pair = issue();
    let plain = pair.body([20.0; 2], true);
    let sides = pair.sides(&plain);
    for balls in [[14.0; 2], [30.0, 32.0]] {
        let want = pair.volume(balls, [0.0, 20.0]);
        let asks = |sides: &[Vec<FaceId>; 2]| {
            if balls[0] == balls[1] {
                vec![ask(sides, balls[0])]
            } else {
                both(&pair, sides, balls)
            }
        };
        let done = |b: &Brep, mut asks: Vec<BetweenAsk>, turned: bool, what: &str| {
            full_clean(b, what);
            for a in asks.iter_mut().filter(|_| turned) {
                a.sides.reverse();
            }
            let out = run(b, &asks).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            full_clean(out.body(), what);
            close(vol(out.body()) - vol(b), want, 2e-6, what);
            for m in &out.made {
                let on_wall = |f: FaceId| {
                    let s = out.body().face(f).unwrap().surface();
                    f != m.face() && !matches!(s, Surface::Plane(_))
                };
                let round = out.body().face(m.face()).unwrap();
                let rails = round
                    .uses()
                    .filter(|u| u.edge().fins().any(|x| on_wall(x.face)))
                    .count();
                assert!(rails >= 2, "{what}: {rails}");
                tangent_to_walls(out.body(), m, balls[m.ask()], rails, what);
            }
            out
        };
        let stay = |p: Point3| p;
        let at = feet(&done(&plain, asks(&sides), false, "plain"), stay);
        // the picks are in front and behind along y, which this mirror leaves
        let over = p3(0.5 * pair.apart, 0.0, 0.0);
        let mirror = Affine::reflection(over, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let b = moved(&plain, &mirror);
        for turned in [false, true] {
            let what = format!("mirrored, {balls:?}, turned {turned}");
            assert!(
                sides.iter().all(|s| reversed_cones(&b, s) == s.len()),
                "{what}"
            );
            let out = done(&b, asks(&sides), turned, &what);
            same_feet(&feet(&out, |p| p3(pair.apart - p.x, p.y, p.z)), &at, &what);
            // one wall alone, either one, named first and second
            for i in 0..2 {
                let what = format!("wall {i} alone, {balls:?}, turned {turned}");
                let b = one_reversed(&pair, i);
                let sides = pair.sides(&b);
                assert_eq!(reversed_cones(&b, &sides[i]), sides[i].len(), "{what}");
                assert_eq!(reversed_cones(&b, &sides[1 - i]), 0, "{what}");
                let out = done(&b, asks(&sides), turned, &what);
                same_feet(&feet(&out, stay), &at, &what);
            }
        }
    }
}

/// A plate that leans by more than the resolution over how far it reaches from the axis is not
/// square to it, wherever the origins are; leaned by a hair, it is. It reaches 1000 along y and
/// leans towards x, so its edges stay on it.
#[test]
fn a_plate_that_leans_over_its_reach_is_not_square() {
    let pair = issue();
    let plate = block([-60.0, -1000.0, -10.0], [120.0, 1000.0, 0.0]);
    let bosses = [0.0, 60.0].map(|x| frustum([x, 0.0, 0.0], [25.0, 15.0], 20.0, 0.0));
    let plain = union(&union(&plate, &bosses[0]), &bosses[1]);
    let sides = pair.sides(&plain);
    let want = pair.volume([14.0; 2], [0.0, 20.0]);
    for up in [0.0, -100.0, -f64::from(1_u32 << 21)] {
        let b = told_from(&plain, (up, 1.0), (0.0, HAIR));
        let out = run(&b, &[ask(&sides, 14.0)]).unwrap_or_else(|e| panic!("{up}: {e:?}"));
        close(vol(out.body()) - vol(&b), want, 2e-6, "a hair");
        // 2e-5 over the reach, 2.4e-6 at the edges
        let b = told_from(&plain, (up, 1.0), (0.0, 2e-8));
        full_clean(&b, "the leaning plate");
        let e = refused(&b, &[ask(&sides, 14.0)]);
        assert!(
            matches!(e, BetweenError::EndNotSquare { .. }),
            "{up}: {e:?}"
        );
    }
}

/// A round plate leans by more than the resolution over its reach, and its one corner lies where
/// the lean does not show: the reach is the whole edge's, not the corner's.
#[test]
fn a_round_plates_reach_is_its_whole_edges() {
    let pair = issue();
    // the disc's edge starts and ends 40 off the first axis and runs out to 2040 along y
    let disc = frustum([0.0, 1000.0, -10.0], [1040.0; 2], 10.0, 0.75);
    let bosses = [0.0, 60.0].map(|x| frustum([x, 0.0, -5.0], [27.5, 15.0], 25.0, 0.0));
    // towards x: 1.02e-5 over its reach, 2e-7 over its corner's
    for lean in [0.0, 5e-9] {
        let turn = Affine::rotation(p3(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0), lean).unwrap();
        let plate = moved(&disc, &turn);
        let corners = plate.edges().map(|e| e.start().point());
        let corners: Vec<f64> = corners.map(|p| fmath::hypot(p.x, p.y)).collect();
        assert!(
            !corners.is_empty() && corners.iter().all(|&r| r < 100.0),
            "{corners:?}"
        );
        let b = union(&union(&plate, &bosses[0]), &bosses[1]);
        full_clean(&b, &format!("leaned by {lean}"));
        let asks = [ask(&pair.sides(&b), 14.0)];
        if lean > 0.0 {
            let e = refused(&b, &asks);
            assert!(matches!(e, BetweenError::EndNotSquare { .. }), "{e:?}");
        } else {
            let out = run(&b, &asks).unwrap();
            let want = pair.volume([14.0; 2], [0.0, 20.0]);
            close(vol(out.body()) - vol(&b), want, 2e-6, "level");
        }
    }
}

#[test]
fn no_taper_is_the_straight_boss() {
    let (r, d, balls) = ([15.0, 10.0], 35.0, [10.0, 9.0]);
    let straight = 20.0 * straight_area(r, d, balls);
    let pair = |fall: [f64; 2]| Pair {
        radius: r,
        fall,
        apart: d,
    };
    let filled = |fall: [f64; 2], balls: [f64; 2]| {
        let pair = pair(fall);
        let b = pair.body([20.0; 2], true);
        let sides = pair.sides(&b);
        let asks = if balls[0] == balls[1] {
            vec![ask(&sides, balls[0])]
        } else {
            both(&pair, &sides, balls)
        };
        run(&b, &asks).map(|out| {
            full_clean(out.body(), &format!("{fall:?}"));
            assert_eq!(faces(out.body()), faces(&b) + 1, "{fall:?}");
            assert_eq!(
                out.made.iter().map(MadeBetween::ask).collect::<Vec<_>>(),
                [0, 1]
            );
            vol(out.body()) - vol(&b)
        })
    };
    close(filled([0.0; 2], balls).unwrap(), straight, 1e-9, "straight");
    // the volume leaves the straight one in proportion to the taper, either way
    let by = |t: f64| (filled([t, 0.5 * t], balls).unwrap() - straight) / t;
    let slope = by(1e-3);
    for t in [1e-5, 1e-7, -1e-5, -1e-3] {
        assert!(
            (by(t) - slope).abs() < 0.03 * slope.abs(),
            "{t}: {} {slope}",
            by(t)
        );
    }
    let least = filled([1e-9, 0.0], balls).unwrap();
    assert!((least - straight).abs() < 1e-4, "{least} {straight}");
    // the refusals are the straight ones too, and name the same radius
    for size in [4.0, 6.0] {
        let e = [0.0, 1e-7].map(|t| filled([t; 2], [size; 2]).unwrap_err());
        let fits = |e: &BetweenError| match e {
            BetweenError::TooSmall { fits, .. } | BetweenError::RollsThrough { fits, .. } => *fits,
            e => panic!("{size}: {e:?}"),
        };
        assert_eq!(e[0].kind(), e[1].kind());
        assert_eq!(
            core::mem::discriminant(&e[0]),
            core::mem::discriminant(&e[1])
        );
        assert!(fits(&e[0]).is_some(), "{e:?}");
        assert_eq!(fits(&e[0]), fits(&e[1]), "{e:?}");
    }
}

#[test]
fn seams_anywhere() {
    let pair = issue();
    let plate = block([-60.0, -60.0, -10.0], [120.0, 60.0, 0.0]);
    let want = pair.volume([14.0; 2], [0.0, 30.0]);
    // a seam under the filling parts a rail, or two where it is off the middle
    for (seams, edges) in [
        ([0.0, 0.5], 4),
        ([0.5, 0.0], 2),
        ([0.1, 0.45], 4),
        ([0.25, 0.8], 2),
    ] {
        let what = format!("{seams:?}");
        let bosses = [0, 1].map(|i| {
            let x = [0.0, 60.0][i];
            frustum([x, 0.0, 0.0], [25.0, 10.0], 30.0, seams[i])
        });
        let b = union(&union(&plate, &bosses[0]), &bosses[1]);
        let out = run(&b, &[ask(&pair.sides(&b), 14.0)]).unwrap();
        full_clean(out.body(), &what);
        close(vol(out.body()) - vol(&b), want, 2e-6, &what);
        tangent_to_walls(out.body(), &out.made[0], 14.0, edges, &what);
    }
}

#[test]
fn without_a_plate_it_ends_flat() {
    let pair = issue();
    let floor = |b: &Brep| {
        let down = b.faces().filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses().all(|u| u.edge().start().point().z.abs() < 1e-7)
        });
        down.count()
    };
    let b = pair.body([30.0; 2], false);
    let out = run(&b, &[ask(&pair.sides(&b), 14.0)]).unwrap();
    full_clean(out.body(), "no plate");
    close(
        vol(out.body()) - vol(&b),
        pair.volume([14.0; 2], [0.0, 30.0]),
        2e-6,
        "no plate",
    );
    // the bosses' own ends and the filling's are one face
    assert_eq!((floor(&b), floor(out.body())), (2, 1));
}

pub(crate) fn moved(b: &Brep, map: &Affine) -> Brep {
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    draft.transform(map, &doc).unwrap();
    draft.finish(&doc).map_err(|u| u.cause).unwrap().0
}

#[test]
fn turned_far_and_upside_down() {
    let pair = unlike();
    let b = pair.body([30.0, 11.2], true);
    let sides = pair.sides(&b);
    let want = pair.volume([15.0; 2], [0.0, 11.2]);
    let turn = |axis: [f64; 3], by: f64| {
        Affine::rotation(p3(3.0, -2.0, 7.0), Vec3::new(axis[0], axis[1], axis[2]), by).unwrap()
    };
    for (what, map) in [
        ("turned", turn([1.0, 2.0, 3.0], 0.7)),
        ("upside down", turn([0.0, 1.0, 0.0], PI)),
        ("far", Affine::translation(Vec3::new(1e4, -2e4, 1.5e4))),
    ] {
        let b = moved(&b, &map);
        let out = run(&b, &[ask(&sides, 15.0)]).unwrap();
        full_clean(out.body(), what);
        let got = vol(out.body()) - vol(&b);
        assert!((got - want).abs() < 5e-3, "{what}: {got} {want}");
        tangent_to_walls(out.body(), &out.made[0], 15.0, 4, what);
    }
}

/// 26 and 20 at the foot with unlike tapers, 60 apart.
fn unlike() -> Pair {
    Pair {
        radius: [26.0, 20.0],
        fall: [0.6, 0.5],
        apart: 60.0,
    }
}

/// Each ask alone makes the same one round, between the faces in the order of its sides.
fn one_round_each(b: &Brep, asks: &[BetweenAsk]) {
    let want = vol(b) + unlike().volume([15.0; 2], [0.0, 28.0]);
    for a in asks {
        let out = run(b, core::slice::from_ref(a)).unwrap();
        full_clean(out.body(), "one round");
        assert_eq!(out.made.len(), 1);
        let [p, q] = out.made[0].between();
        assert!(a.sides[0].contains(&p) && a.sides[1].contains(&q));
        close(vol(out.body()), want, 1e-8, "one round");
    }
}

#[test]
fn swapped_sides() {
    let b = unlike().body([30.0, 28.0], true);
    let sides = unlike().sides(&b);
    let swapped = [sides[1].clone(), sides[0].clone()];
    one_round_each(&b, &[ask(&sides, 15.0), ask(&swapped, 15.0)]);
}

#[test]
fn a_point_has_nothing_to_choose_at_one_round() {
    let b = unlike().body([30.0, 28.0], true);
    let sides = unlike().sides(&b);
    let swapped = [sides[1].clone(), sides[0].clone()];
    one_round_each(
        &b,
        &[
            ask_near(&sides, 15.0, p3(30.0, 9.0, 1.0)),
            ask_near(&swapped, 15.0, p3(30.0, -9.0, 1.0)),
            ask_near(&sides, 15.0, p3(30.0, 0.0, 5.0)),
        ],
    );
}

#[test]
fn two_rounds_keep_their_sizes_when_the_sides_are_swapped() {
    // walls that draw apart upwards, and ones that draw apart downwards, which are read turned
    let widening = Pair {
        radius: [15.0, 12.0],
        fall: [-0.2, -0.1],
        apart: 44.0,
    };
    keep_their_sizes(&unlike(), 3.0);
    keep_their_sizes(&widening, 8.0);
}

fn keep_their_sizes(pair: &Pair, top: f64) {
    let b = pair.body([top; 2], true);
    let sides = pair.sides(&b);
    let swapped = [sides[1].clone(), sides[0].clone()];
    let radii = |sides: &[Vec<FaceId>; 2]| {
        let out = run(&b, &both(pair, sides, [15.0, 16.0])).unwrap();
        full_clean(out.body(), "two sizes");
        let sizes = out.made.iter().map(|m| match m.blend() {
            MadeBlend::Rolled(r) => r.size().length().mm(),
            m => panic!("{m:?}"),
        });
        let asks = out.made.iter().map(MadeBetween::ask);
        (
            sizes.collect::<Vec<_>>(),
            asks.collect::<Vec<_>>(),
            vol(out.body()),
        )
    };
    let (sizes, asks, v) = radii(&sides);
    assert_eq!((sizes, asks), (vec![15.0, 16.0], vec![0, 1]));
    let (sizes, asks, w) = radii(&swapped);
    assert_eq!((sizes, asks), (vec![16.0, 15.0], vec![1, 0]));
    close(w, v, 1e-10, "two sizes");
    close(
        v - vol(&b),
        pair.volume([15.0, 16.0], [0.0, top]),
        2e-6,
        "two sizes",
    );
}

/// A ball as large as four bosses rolls beside a steep wall: at some heights near the filling's no
/// ball touches both walls, and the search for a round's points must not go there.
#[test]
fn a_ball_beside_a_steep_wall_and_a_straighter_one() {
    let pair = Pair {
        radius: [15.0, 10.0],
        fall: [-0.1, 1.0],
        apart: 55.0,
    };
    built((&pair, [8.0; 2], true), [60.0; 2], (1, &[2, 2]), "steep");
}

/// Two rounds of two sizes that meet below the tops leave a ridge, named where they first meet:
/// at that place the balls in front and behind reach the same point.
#[test]
fn rounds_of_two_sizes_that_meet_name_where() {
    let pair = Pair::alike(16.0, 0.2, 40.0);
    let b = pair.body([12.6; 2], true);
    let e = refused(&b, &both(&pair, &pair.sides(&b), [8.0, 9.0]));
    let BetweenError::Ridge { at, .. } = e else {
        panic!("{e:?}")
    };
    let between = |z: f64| pair.edge(8.0, at.x, z) + pair.edge(9.0, at.x, z);
    assert!(between(at.z).abs() < 1e-3, "{at:?} {}", between(at.z));
    assert!(between(at.z - 0.1) > 0.1, "{at:?}");
}

/// Two whole cones, up to their tips: the ball leaves both walls far below those.
#[test]
fn cones_with_their_tips() {
    let pair = Pair::alike(20.0, 0.5, 50.0);
    built((&pair, [40.0; 2], true), [11.0; 2], (1, &[3]), "tips");
}

/// A flat wall goes with a straight boss, not with a tapered one, whichever is named first.
#[test]
fn a_flat_wall_beside_a_tapered_boss_is_named() {
    let plate = block([-60.0, -60.0, -10.0], [80.0, 60.0, 0.0]);
    let wall = block([45.0, -40.0, 0.0], [55.0, 40.0, 20.0]);
    let boss = frustum([0.0; 3], [25.0, 15.0], 20.0, 0.0);
    let b = union(&union(&plate, &wall), &boss);
    let on = |of: &dyn Fn(&scx_brep::Face<'_>) -> bool| -> Vec<FaceId> {
        b.faces()
            .filter(|f| of(f))
            .map(scx_brep::Face::id)
            .collect()
    };
    let cone = on(&|f| matches!(f.surface(), Surface::Cone(_)));
    let flat = on(&|f| {
        f.uses()
            .all(|u| (u.edge().start().point().x - 45.0).abs() < 1e-9)
    });
    assert_eq!((cone.len(), flat.len()), (1, 1));
    let named = BetweenError::Wall { face: flat[0] };
    let sides = [cone, flat];
    let swapped = [sides[1].clone(), sides[0].clone()];
    assert_eq!(refused(&b, &[ask(&sides, 14.0)]), named);
    assert_eq!(refused(&b, &[ask(&swapped, 14.0)]), named);
}

/// The names of a round follow its own ask: the faces of side A and side B in the asked body, and
/// the definition's supports in that order.
pub(crate) fn named_as_asked(m: &MadeBetween, asks: &[BetweenAsk], axes: [f64; 2]) {
    let ask = &asks[m.ask()];
    let MadeBlend::Rolled(blend) = m.blend() else {
        panic!("{:?}", m.blend());
    };
    for i in 0..2 {
        assert!(ask.sides[i].contains(&m.between()[i]), "{m:?}");
        let Surface::Cone(c) = blend.supports()[i].surface() else {
            panic!("{:?}", blend.supports()[i].surface());
        };
        assert!((c.frame().origin().x - axes[i]).abs() < 1e-9, "{m:?}");
    }
}

#[test]
fn each_ask_may_name_the_sides_in_its_own_order() {
    let pair = unlike();
    let b = pair.body([3.0; 2], true);
    let sides = pair.sides(&b);
    let swapped = [sides[1].clone(), sides[0].clone()];
    let near = |sides: &[Vec<FaceId>; 2], r: f64, y: f64| ask_near(sides, r, p3(30.0, y, 1.0));
    for front_swapped in [false, true] {
        let (one, two) = if front_swapped {
            (&swapped, &sides)
        } else {
            (&sides, &swapped)
        };
        let asks = [near(one, 15.0, 9.0), near(two, 16.0, -9.0)];
        let out = run(&b, &asks).unwrap();
        full_clean(out.body(), "either order");
        assert_eq!(out.made.len(), 2);
        for m in &out.made {
            let turned = (m.ask() == 0) == front_swapped;
            named_as_asked(m, &asks, if turned { [60.0, 0.0] } else { [0.0, 60.0] });
        }
    }
}

/// The first wall runs on below the second and is parted into three faces: the rounds start on
/// the middle one, at the second wall's lower end, also where it ends four zones above that.
#[test]
fn a_wall_parted_across_names_the_face_the_round_starts_on() {
    let pair = unlike();
    let whole = [
        frustum(
            [0.0, 0.0, -4.0],
            [pair.at(0, -4.0), pair.at(0, 3.0)],
            7.0,
            0.0,
        ),
        frustum([0.0, 0.0, -40.0], [8.0; 2], 40.0, 0.0),
        frustum(
            [60.0, 0.0, 0.0],
            [pair.at(1, 0.0), pair.at(1, 3.0)],
            3.0,
            0.0,
        ),
        frustum([60.0, 0.0, -40.0], [8.0; 2], 40.0, 0.0),
    ]
    .iter()
    .fold(block([-2.0, -2.0, -45.0], [62.0, 2.0, -38.0]), |b, part| {
        union(&b, part)
    });
    let walls = |b: &Brep, x: f64| -> Vec<FaceId> {
        b.faces()
            .filter(|f| match f.surface() {
                Surface::Cone(c) => (c.frame().origin().x - x).abs() < 1e-9,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect()
    };
    let zone = whole.resolution().zone().mm();
    for top in [1.0, 4.0 * zone] {
        let what = format!("parted at {top}");
        let b = [-2.0, top].iter().fold(whole.clone(), |b, &z| {
            let up = Vec3::new(0.0, 0.0, 1.0);
            let frame = Frame::new(p3(0.0, 0.0, z), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let plane = Surface::Plane(Plane::new(frame));
            with_cx(|cx| split_faces(&b, &walls(&b, 0.0), &[Tool::Surface(&plane)], cx))
                .unwrap()
                .body
        });
        full_clean(&b, &format!("{what}, before"));
        let sides = [walls(&b, 0.0), walls(&b, 60.0)];
        assert_eq!(sides.each_ref().map(Vec::len), [3, 1], "{what}");
        let out = run(&b, &both(&pair, &sides, [15.0, 16.0])).unwrap();
        full_clean(out.body(), &what);
        close(
            vol(out.body()) - vol(&b),
            pair.volume([15.0, 16.0], [0.0, 3.0]),
            2e-6,
            &what,
        );
        assert_eq!(out.made.len(), 2, "{what}");
        for m in &out.made {
            let on = b.face(m.between()[0]).unwrap();
            let heights: Vec<f64> = on.uses().map(|u| u.edge().start().point().z).collect();
            let [lo, hi] = [f64::min, f64::max].map(|f| heights.iter().copied().reduce(f).unwrap());
            assert!(
                (lo + 2.0).abs() < 1e-9 && (hi - top).abs() < 1e-9,
                "{what}: {lo} {hi}"
            );
        }
    }
}

/// What reads the walls is charged as it is done: a wall that would be refused for the edge it
/// ends on, a slanting one, is not read past the budget.
#[test]
fn reading_the_walls_is_within_the_budget() {
    let pair = unlike();
    let slant = {
        let way = Vec3::new(0.0, -0.1, 1.0);
        let frame = Frame::new(p3(0.0, 0.0, 10.0), way, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        with_cx(|cx| scx_make::cylinder(&frame, mm(50.0), mm(60.0), cx))
            .unwrap()
            .body
    };
    let [a, c] = [0, 1].map(|i| {
        let x = [0.0, 60.0][i];
        frustum(
            [x, 0.0, 0.0],
            [pair.at(i, 0.0), pair.at(i, 20.0)],
            20.0,
            0.0,
        )
    });
    let plate = block([-60.0, -60.0, -10.0], [120.0, 60.0, 0.0]);
    let b = union(&union(&plate, &cut(&a, &slant)), &c);
    let all = |x: f64| -> Vec<FaceId> {
        b.faces()
            .filter(|f| match f.surface() {
                Surface::Cone(c) => (c.frame().origin().x - x).abs() < 1e-9,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect()
    };
    let asks = [ask(&[all(0.0), all(60.0)], 15.0)];
    let within = |settings: Settings| {
        let (doc, stop) = (Document::default(), Stop::new());
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_between(&b, &asks, &mut cx).unwrap_err()
    };
    let e = within(Settings::new());
    assert!(matches!(e, BetweenError::EndNotSquare { .. }), "{e:?}");
    let e = within(Settings::new().with_budget(100));
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
}

/// The filling needs its floor, and nothing it would close or swallow unseen.
#[test]
fn a_hole_a_pin_and_a_short_plate_are_named() {
    let pair = issue();
    let b = pair.body([30.0; 2], true);
    let rod = |r: f64, [lo, hi]: [f64; 2]| frustum([30.0, 1.0, lo], [r, r], hi - lo, 0.0);
    let short = {
        let mut out = block([-60.0, -60.0, -10.0], [120.0, 0.0, 0.0]);
        for x in [0.0, 60.0] {
            out = union(&out, &frustum([x, 0.0, 0.0], [25.0, 10.0], 30.0, 0.0));
        }
        out
    };
    for (what, b) in [
        ("a hole through", cut(&b, &rod(1.5, [-20.0, 5.0]))),
        ("a blind hole", cut(&b, &rod(1.5, [-3.0, 5.0]))),
        ("the plate's end", short),
    ] {
        let e = refused(&b, &[ask(&pair.sides(&b), 14.0)]);
        assert!(matches!(e, BetweenError::NoFloor { .. }), "{what}: {e:?}");
    }
    // the filling is 7.3 high in the middle
    let pin = union(&b, &rod(1.5, [-1.0, 5.0]));
    let e = refused(&pin, &[ask(&pair.sides(&pin), 14.0)]);
    let BetweenError::InTheWay { face } = e else {
        panic!("{e:?}");
    };
    let on_pin = |p: Point3| fmath::hypot(p.x - 30.0, p.y - 1.0) < 1.5 + 1e-6;
    let mut uses = pin.face(face).unwrap().uses();
    assert!(uses.all(|u| on_pin(u.edge().start().point())));
}

/// A groove round a boss leaves two stretches of height to choose from.
#[test]
fn a_groove_is_named_where_the_ball_passes_it() {
    let pair = issue();
    let b = pair.body([30.0; 2], true);
    let groove = |x: f64, [lo, hi]: [f64; 2]| {
        let rod = |r: f64, lo: f64, hi: f64| frustum([x, 0.0, lo], [r, r], hi - lo, 0.0);
        cut(&b, &cut(&rod(30.0, lo, hi), &rod(8.0, lo - 1.0, hi + 1.0)))
    };
    for x in [0.0, 60.0] {
        // the ball leaves the walls 15.04 high
        let parted = groove(x, [6.0, 9.0]);
        let [one, two] = pair.sides(&parted);
        for sides in [[one.clone(), two.clone()], [two, one]] {
            let e = refused(&parted, &[ask(&sides, 14.0)]);
            let BetweenError::WallCut { edge } = e else {
                panic!("{x}: {e:?}");
            };
            let z = parted.edge(edge).unwrap().start().point().z;
            assert!((z - 6.0).abs() < 1e-9 || (z - 9.0).abs() < 1e-9, "{x}: {z}");
        }
        let above = groove(x, [18.0, 20.0]);
        let out = run(&above, &[ask(&pair.sides(&above), 14.0)]).unwrap();
        full_clean(out.body(), "a groove above");
        let want = pair.volume([14.0; 2], [0.0, 30.0]);
        close(vol(out.body()) - vol(&above), want, 2e-6, "a groove above");
    }
}

/// Three bosses in a row: the second gap starts from a wall the first filling has cut.
#[test]
fn two_gaps_in_one_call() {
    let pair = issue();
    let mut b = block([-60.0, -60.0, -10.0], [180.0, 60.0, 0.0]);
    for x in [0.0, 60.0, 120.0] {
        b = union(&b, &frustum([x, 0.0, 0.0], [25.0, 10.0], 30.0, 0.1));
    }
    let wall = |x: f64| -> Vec<FaceId> {
        let at = |f: &scx_brep::Face<'_>| match f.surface() {
            Surface::Cone(c) => (c.frame().origin().x - x).abs() < 1e-9,
            _ => false,
        };
        b.faces().filter(at).map(scx_brep::Face::id).collect()
    };
    let [p, q, s] = [0.0, 60.0, 120.0].map(wall);
    let asks = [
        ask(&[p.clone(), q.clone()], 14.0),
        ask(&[q.clone(), s.clone()], 13.0),
    ];
    let out = run(&b, &asks).unwrap();
    full_clean(out.body(), "a row of three");
    let want = pair.volume([14.0; 2], [0.0, 30.0]) + pair.volume([13.0; 2], [0.0, 30.0]);
    close(vol(out.body()) - vol(&b), want, 2e-6, "a row of three");
    let made: Vec<_> = out.made.iter().map(|m| (m.ask(), m.between())).collect();
    assert_eq!(made, [(0, [p[0], q[0]]), (1, [q[0], s[0]])]);
}

/// The volume, to first order in `size`, of an ordinary round of `size` along the rim of the
/// filling and both walls at the height `z`, by the angle the face makes with the plane there.
fn rim_volume(pair: &Pair, r: f64, z: f64, size: f64) -> f64 {
    let section = |out_of_plane: f64| {
        let half = 0.5 * (PI / 2.0 + fmath::asin(out_of_plane));
        size * size * (1.0 / fmath::tan(half) - (PI / 2.0 - half))
    };
    let mut sum = 0.0;
    let mut feet = [0.0; 2];
    for (i, foot) in feet.iter_mut().enumerate() {
        let h = z + pair.below(i, r);
        let [x, y2] = pair.centre(r, h);
        let axis = [0.0, pair.apart][i];
        let inward = if i == 0 { x } else { axis - x };
        // the wall's own arc, away from the gap
        let turn = 2.0 * (PI - fmath::atan2(y2.sqrt(), inward));
        *foot = axis + (x - axis) * pair.at(i, z) / pair.reach(i, r, h);
        let fall = pair.fall[i];
        sum += turn * pair.at(i, z) * section(fall / (1.0 + fall * fall).sqrt());
    }
    // both rounds, by the slopes of the face over the plane through the axes
    let (n, step) = (400, 1e-4);
    let dx = (feet[1] - feet[0]) / f64::from(n);
    for k in 0..n {
        let x = feet[0] + dx * (f64::from(k) + 0.5);
        let slope = |a: [f64; 2], b: [f64; 2]| {
            (pair.edge(r, b[0], b[1]) - pair.edge(r, a[0], a[1])) / (2.0 * step)
        };
        let along = slope([x - step, z], [x + step, z]);
        let up = slope([x, z - step], [x, z + step]);
        let level = (1.0 + along * along).sqrt();
        sum += 2.0 * dx * level * section(-up / fmath::hypot(level, up));
    }
    sum
}

/// An ordinary round goes on from the new edges: along the foot of the filling on the plate and
/// along its rim at the top, over both walls and both rounds.
#[test]
fn a_later_round_runs_along_the_new_edges() {
    let pair = issue();
    let b = pair.body([5.0; 2], true);
    let out = run(&b, &[ask(&pair.sides(&b), 14.0)]).unwrap();
    for (z, foot) in [(0.0, true), (5.0, false)] {
        // where the round in front crosses the middle between the bosses
        let on = p3(30.0, pair.edge(14.0, 30.0, z), z);
        let edges = chain(out.body(), &[on]);
        let later = blend(out.body(), &[round_ask(edges, 1.0)]).unwrap();
        full_clean(&later, &format!("the round at {z}"));
        let change = vol(&later) - vol(out.body());
        assert_eq!(change > 0.0, foot, "at {z}");
        // the rim's own turn, which the sum leaves out, is worth a few hundredths at most
        let want = rim_volume(&pair, 14.0, z, 1.0);
        assert!(
            (change.abs() / want - 1.0).abs() < 0.03,
            "{z}: {change} {want}"
        );
    }
}

#[test]
fn what_is_not_built_is_named() {
    let ridge = |e: &BetweenError| match e {
        BetweenError::Ridge { ask: 0, at, fits } => (*at, fits.map(scx_num::units::Length::mm)),
        e => panic!("{e:?}"),
    };
    let pair = issue();
    let b = pair.body([30.0; 2], true);
    let sides = pair.sides(&b);
    // up to t D / 2 = 15 the path turns wider than the ball: the radius named is below
    let (_, fits) = ridge(&refused(&b, &[ask(&sides, 15.1)]));
    let fits = fits.unwrap();
    assert!((13.0..15.0).contains(&fits), "{fits}");
    let out = run(&b, &[ask(&sides, fits)]).unwrap();
    assert_eq!(out.made.len(), 1);
    // two sizes over one round
    let e = refused(&b, &both(&pair, &sides, [14.0, 13.0]));
    assert_eq!(e, BetweenError::AskedTwice { asks: [0, 1] });
    // the lowest point over the middle is on the plate where the saddle, `2 (r sqrt(1.25) - 5)`
    // high, is one radius up
    let least = 10.0 / (2.0 * 1.25_f64.sqrt() - 1.0);
    for (r, small) in [(8.0, false), (4.9, true)] {
        let fits = match refused(&b, &[ask(&sides, r)]) {
            BetweenError::RollsThrough { fits, .. } if !small => fits,
            BetweenError::TooSmall { fits, .. } if small => fits,
            e => panic!("{r}: {e:?}"),
        };
        let fits = fits.unwrap().mm();
        assert!(fits > least && fits < least + 0.02, "{fits} {least}");
    }
    // the round's lowest point over the middle is the top's own height
    let top = pair.saddle(14.0) - 14.0;
    let b = pair.body([top, 30.0], true);
    let e = refused(&b, &[ask(&pair.sides(&b), 14.0)]);
    assert!(matches!(e, BetweenError::Grazes { ask: 0, .. }), "{e:?}");
    // walls that meet, and the inside of a tapered bore
    let near = Pair::alike(25.0, 0.5, 50.0);
    let b = near.body([30.0; 2], true);
    let e = refused(&b, &[ask(&near.sides(&b), 14.0)]);
    assert_eq!(e, BetweenError::WallsCross);
    let tool = |x: f64| frustum([x, 0.0, -20.0], [20.0, 5.0], 30.0, 0.0);
    let plate = block([-60.0, -60.0, -10.0], [120.0, 60.0, 0.0]);
    let b = cut(&cut(&plate, &tool(0.0)), &tool(60.0));
    let bores: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cone(_)))
        .map(scx_brep::Face::id)
        .collect();
    let e = refused(&b, &[ask(&[vec![bores[0]], vec![bores[1]]], 40.0)]);
    assert!(matches!(e, BetweenError::Wall { .. }), "{e:?}");
}

/// Balls several times larger than both walls, beside a steep thin one, whose rounds are not
/// fitted or not proved: the refusal says that the ball is too large, not that a net was not made.
#[test]
fn a_ball_too_large_to_fit_is_named() {
    for (radius, fall, apart, high, r) in [
        (
            [24.4352, 4.2298],
            [-0.073_365, 1.075_609],
            62.8788,
            0.6282,
            111.2409,
        ),
        (
            [5.4032, 35.1860],
            [1.031_036, 0.077_449],
            80.5415,
            3.9715,
            98.6811,
        ),
        (
            [7.0741, 14.8105],
            [1.070_357, 0.106_783],
            58.6794,
            5.4210,
            134.4465,
        ),
        (
            [16.7205, 27.5900],
            [1.014_673, 0.085_001],
            88.7282,
            13.2373,
            154.5369,
        ),
        (
            [7.9029, 21.6685],
            [0.830_100, -0.120_137],
            53.8841,
            7.3704,
            80.2680,
        ),
        (
            [9.0089, 25.7269],
            [1.122_617, -0.074_880],
            74.5653,
            5.8623,
            110.7225,
        ),
    ] {
        let pair = Pair {
            radius,
            fall,
            apart,
        };
        let b = pair.body([high; 2], true);
        let e = refused(&b, &[ask(&pair.sides(&b), r)]);
        assert_eq!(e, BetweenError::TooLarge { ask: 0 }, "{pair:?} {r}");
    }
}

#[test]
fn two_solids_one_round_alone_and_a_ball_past_a_tip() {
    // two bosses in one body, but of two solids
    let pair = issue();
    let loose = union(
        &frustum([0.0; 3], [25.0, 10.0], 30.0, 0.0),
        &frustum([60.0, 0.0, 0.0], [25.0, 10.0], 30.0, 0.0),
    );
    assert_eq!(shells(&loose), 2);
    let e = refused(&loose, &[ask(&pair.sides(&loose), 14.0)]);
    assert_eq!(e, BetweenError::TwoSolids);
    // one of two rounds, on either side, and a point that is near both
    let b = unlike().body([3.0; 2], true);
    let sides = unlike().sides(&b);
    for y in [5.0, -5.0] {
        let e = refused(&b, &[ask_near(&sides, 15.0, p3(30.0, y, 1.0))]);
        assert_eq!(e, BetweenError::OtherSideOpen { ask: 0 });
    }
    let e = refused(&b, &[ask_near(&sides, 15.0, p3(30.0, 0.0, 1.0))]);
    assert!(matches!(e, BetweenError::NearBoth { .. }), "{e:?}");
    // The ball crosses over 14.0 high and would touch the narrow boss at 5.38. Its tip, were it
    // not cut off at 4.5, is at 4.75 / 0.9 = 5.28. Such a ball always turns too sharply over the
    // gap, so it leaves a ridge.
    let narrow = Pair {
        radius: [4.75, 25.75],
        fall: [0.9; 2],
        apart: 40.0,
    };
    let b = narrow.body([4.5, 20.0], true);
    let e = refused(&b, &[ask(&narrow.sides(&b), 12.9)]);
    assert!(matches!(e, BetweenError::Ridge { ask: 0, .. }), "{e:?}");
}

#[test]
fn a_post_in_the_gap_is_named() {
    let pair = issue();
    let b = pair.body([30.0; 2], true);
    // over the middle the filling is 7.3 high: a post beside it is free, one under it is not
    let y = pair.edge(14.0, 30.0, 0.0);
    let post = |at: f64| union(&b, &frustum([30.0, at, 0.0], [1.0, 1.0], 20.0, 0.0));
    let free = post(y + 1.5);
    run(&free, &[ask(&pair.sides(&free), 14.0)]).unwrap();
    let hit = post(y);
    let e = refused(&hit, &[ask(&pair.sides(&hit), 14.0)]);
    let BetweenError::InTheWay { face } = e else {
        panic!("{e:?}")
    };
    assert!(matches!(
        hit.face(face).unwrap().surface(),
        Surface::Cylinder(_)
    ));
    // a ring round a boss above the filling is no matter
    let ring = union(&b, &frustum([0.0, 0.0, 22.0], [16.0, 16.0], 3.0, 0.0));
    let out = run(&ring, &[ask(&pair.sides(&ring), 14.0)]).unwrap();
    full_clean(out.body(), "a ring above");
}
